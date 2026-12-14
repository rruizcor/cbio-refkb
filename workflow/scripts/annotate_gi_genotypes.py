#!/usr/bin/env python3
"""Append positive-only MC3 mutations and thresholded gene CN to annotations.

All input digests are required. Mutation calls require exact 16-character TCGA
sample/vial matches, FILTER=PASS, and a predeclared protein-altering consequence;
absence of a call is left missing because coverage is not established. This
script does not assert that a called missense variant is pathogenic.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re

GENES = ("TP53", "RB1", "CDKN2A", "CDKN2B", "PTEN", "NF1")
CONSEQUENCES = frozenset({"Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins", "Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Splice_Site", "Translation_Start_Site"})
VIAL = re.compile(r"^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]$")


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def verify(path, expected):
    if not re.fullmatch(r"[a-f0-9]{64}", expected):
        raise ValueError("Expected a lower-case SHA-256 for " + str(path))
    actual = sha256(path)
    if actual != expected:
        raise ValueError("SHA-256 mismatch for " + str(path))
    return actual


def text_open(path):
    return gzip.open(path, "rt", newline="", encoding="utf-8") if path.suffix == ".gz" else path.open(newline="", encoding="utf-8")


def load_records(annotations, manifest):
    lock = json.loads(manifest.read_text())
    selected = lock["files"]
    mapping = {}
    for record in selected:
        vial = record["sample"]
        if not VIAL.fullmatch(vial) or record["patient"] != vial[:12] or record["access"] != "open" or record["data_type"] != "Masked Copy Number Segment":
            raise ValueError("Invalid selected primary sample in manifest")
        if vial in mapping:
            raise ValueError("Duplicate manifest sample")
        mapping[vial] = record
    if len({r["patient"] for r in selected}) != len(selected):
        raise ValueError("Duplicate manifest patient")
    with annotations.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = list(reader.fieldnames or [])
        if not {"sample", "patient", "project"}.issubset(fields):
            raise ValueError("Annotations lack sample, patient, or project")
        if any(f"{g}_{suffix}" in fields for g in GENES for suffix in ("mutation", "cn")):
            raise ValueError("Refusing to overwrite existing genotype columns")
        rows = list(reader)
    by_sample = {}
    for row in rows:
        sample = row["sample"]
        if sample in by_sample or sample not in mapping or row["patient"] != mapping[sample]["patient"] or row["project"] != mapping[sample]["project"]:
            raise ValueError("Annotation/manifest identity mismatch or duplicate")
        by_sample[sample] = row
    if set(by_sample) != set(mapping):
        raise ValueError("Annotation and manifest sample sets differ")
    return fields, rows, by_sample


def annotate_mutations(path, by_sample):
    stats = {"source_rows": 0, "target_gene_rows": 0, "passing_consequence_rows": 0, "matched_rows": 0}
    called = {sample: set() for sample in by_sample}
    source_aliquots = set()
    by_vial_aliquots = {sample: set() for sample in by_sample}
    with text_open(path) as f:
        reader = csv.DictReader((line for line in f if not line.startswith("#")), delimiter="\t")
        needed = {"Hugo_Symbol", "Tumor_Sample_Barcode", "Variant_Classification", "FILTER"}
        if not needed.issubset(reader.fieldnames or []):
            raise ValueError("MAF lacks required fields")
        for row in reader:
            stats["source_rows"] += 1
            gene = row["Hugo_Symbol"]
            if gene not in GENES:
                continue
            stats["target_gene_rows"] += 1
            if row["FILTER"] != "PASS" or row["Variant_Classification"] not in CONSEQUENCES:
                continue
            stats["passing_consequence_rows"] += 1
            barcode = row["Tumor_Sample_Barcode"]
            vial = barcode[:16]
            if vial not in called or not VIAL.fullmatch(vial) or len(barcode) < 16:
                continue
            called[vial].add(gene)
            source_aliquots.add(barcode)
            by_vial_aliquots[vial].add(barcode)
            stats["matched_rows"] += 1
    for vial, genes in called.items():
        by_sample[vial]["mutation_source_aliquots"] = ";".join(sorted(by_vial_aliquots[vial]))
        for gene in GENES:
            by_sample[vial][gene + "_mutation"] = "PASS_protein_altering" if gene in genes else ""
    stats["matched_source_aliquots"] = len(source_aliquots)
    stats["positive_sample_gene_pairs"] = sum(map(len, called.values()))
    return stats


def annotate_cn(path, by_sample):
    calls = {sample: {} for sample in by_sample}
    aliquots = {sample: set() for sample in by_sample}
    gene_rows = 0
    with text_open(path) as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader, None)
        if not header or header[:3] != ["Gene Symbol", "Locus ID", "Cytoband"]:
            raise ValueError("Gene-level CN file schema is not the pinned PanCanAtlas matrix")
        selected = [(idx, col[:16], col) for idx, col in enumerate(header[3:], 3)
                    if col[:16] in by_sample and VIAL.fullmatch(col[:16])]
        for idx, vial, source_aliquot in selected:
            aliquots[vial].add(source_aliquot)
        for row in reader:
            if len(row) != len(header):
                raise ValueError("Malformed gene-level CN matrix row")
            gene = row[0]
            if gene not in GENES:
                continue
            gene_rows += 1
            for idx, vial, _ in selected:
                raw = row[idx].strip()
                if raw in ("", "NA", "NaN"):
                    continue
                if raw not in ("-2", "-1", "0", "1", "2"):
                    raise ValueError("Unexpected thresholded gene CN state")
                prior = calls[vial].get(gene)
                if prior is not None and prior != raw:
                    raise ValueError(f"Conflicting gene CN calls for {vial} {gene}")
                calls[vial][gene] = raw
    for vial, genes in calls.items():
        by_sample[vial]["gene_cn_source_aliquots"] = ";".join(sorted(aliquots[vial]))
        for gene in GENES:
            by_sample[vial][gene + "_cn"] = genes.get(gene, "")
    return {"matched_sample_vials": sum(bool(x) for x in aliquots.values()),
            "matched_source_aliquots": sum(map(len, aliquots.values())),
            "target_gene_rows": gene_rows,
            "sample_gene_calls": sum(map(len, calls.values()))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "annotations", "maf", "gene-cn", "output", "provenance"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--annotations-provenance", type=Path)
    for name in ("manifest", "annotations", "maf", "gene-cn"):
        parser.add_argument("--" + name + "-sha256", required=True)
    args = parser.parse_args()
    inputs = {"manifest": args.manifest, "annotations": args.annotations, "maf": args.maf, "gene_cn": args.gene_cn}
    hashes = {name: verify(path, getattr(args, name + "_sha256")) for name, path in inputs.items()}
    if args.annotations_provenance:
        source_provenance = json.loads(args.annotations_provenance.read_text())
        if (source_provenance.get("manifest_sha256") != hashes["manifest"] or
                source_provenance.get("output_sha256") != hashes["annotations"]):
            raise ValueError("Base annotation provenance does not match manifest and annotations")
    fields, rows, by_sample = load_records(args.annotations, args.manifest)
    mutation_stats = annotate_mutations(args.maf, by_sample)
    cn_stats = annotate_cn(args.gene_cn, by_sample)
    columns = fields + ["mutation_source_aliquots", "gene_cn_source_aliquots"] + [g + suffix for g in GENES for suffix in ("_mutation", "_cn")]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    provenance = {"source_sha256": hashes, "manifest_sha256": hashes["manifest"],
                  "base_annotation_provenance_sha256": sha256(args.annotations_provenance) if args.annotations_provenance else None,
                  "output_sha256": sha256(args.output), "genes": GENES,
                  "mutation_filter": {"FILTER": "PASS", "Variant_Classification": sorted(CONSEQUENCES),
                                      "negative_policy": "absence remains missing; no coverage assertion"},
                  "copy_number": "PanCanAtlas thresholded GISTIC calls -2,-1,0,1,2 preserved as ordinal; conflicting matching source records cause failure",
                  "identity_policy": "exact 16-character TCGA sample and vial; source aliquots recorded; no patient-only joins",
                  "mutation_counts": mutation_stats, "copy_number_counts": cn_stats}
    args.provenance.parent.mkdir(parents=True, exist_ok=True)
    args.provenance.write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
