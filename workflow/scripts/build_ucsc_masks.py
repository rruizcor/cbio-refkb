#!/usr/bin/env python3
"""Build BED masks and arm intervals from pinned UCSC gap/cytoBand tables."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

PINNED = {
    "hg19_cytoBand": "f9b82309b2bca1eb9d91a5cb2c6aa0528351158e6e20b51d82cca36d01735cba",
    "hg19_gap": "e51a7d7bef5953f742daa5d3404422ab70531492a0a738517debbd0b768ed0ec",
    "hg38_cytoBand": "e514e48b0a12a516fd5231b44241a20a282f290bdd6131cadcddc6276ee26082",
    "hg38_gap": "c466135bf8553f007960b3bd7d747343d014143a0415c127d1452bbe484bf1c1",
}
CHROMS = [f"chr{i}" for i in range(1, 23)]
ACROCENTRIC = {"chr13", "chr14", "chr15", "chr21", "chr22"}


def rows(path):
    with gzip.open(path, "rt") as handle:
        yield from (line.rstrip("\n").split("\t") for line in handle)


def build(source, output):
    for name, expected in PINNED.items():
        path = source / (name + ".txt.gz")
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Unexpected SHA-256: {path}")
    output.mkdir(parents=True, exist_ok=True)
    manifest = {"coordinate_system": "0-based half-open", "sources": PINNED,
                "base_url": "https://hgdownload.soe.ucsc.edu/goldenPath/{assembly}/database/{table}.txt.gz",
                "policy": "all UCSC gaps, acen bands, and acrocentric p bands; autosomes"}
    for assembly, build_name in (("hg19", "GRCh37"), ("hg38", "GRCh38")):
        bands = {chrom: [] for chrom in CHROMS}
        masks = {chrom: [] for chrom in CHROMS}
        for chrom, start, end, name, stain in rows(source / f"{assembly}_cytoBand.txt.gz"):
            if chrom not in bands:
                continue
            start, end = int(start), int(end)
            bands[chrom].append((start, end, name, stain))
            if stain == "acen" or (chrom in ACROCENTRIC and name.startswith("p")):
                masks[chrom].append((start, end))
        for row in rows(source / f"{assembly}_gap.txt.gz"):
            if row[1] in masks:
                masks[row[1]].append((int(row[2]), int(row[3])))
        mask_lines, arm_lines = [], []
        for chrom in CHROMS:
            cent = [(s, e) for s, e, _, stain in bands[chrom] if stain == "acen"]
            if not cent:
                raise ValueError(f"Missing centromere: {assembly} {chrom}")
            chrom_end = max(e for _, e, _, _ in bands[chrom])
            cent_start = min(s for s, _ in cent)
            cent_end = max(e for _, e in cent)
            arm_lines += [f"{chrom}\t0\t{cent_start}\tp\n", f"{chrom}\t{cent_end}\t{chrom_end}\tq\n"]
            merged = []
            for start, end in sorted(masks[chrom]):
                if merged and start <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
                else:
                    merged.append((start, end))
            mask_lines.extend(f"{chrom}\t{s}\t{e}\n" for s, e in merged)
        for suffix, lines in (("mask", mask_lines), ("arms", arm_lines)):
            path = output / f"{build_name}.{suffix}.bed"
            path.write_text("".join(lines))
            manifest[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    (output / "ucsc_manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.source, args.output)
