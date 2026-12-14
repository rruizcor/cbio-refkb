#!/usr/bin/env python3
"""Compute staged GI rows from frozen GDC files via the shared GI implementation."""
from __future__ import annotations

import argparse
import csv
from dataclasses import replace
from decimal import Decimal, InvalidOperation
import hashlib
import json
import math
from pathlib import Path
import platform
import sys

import refkb.genomic_index as gi_core
from refkb.genomic_index import ArmInterval, GIConfig, MaskInterval, Segment, compute_genomic_index


def hash_file(path, algorithm="sha256"):
    digest = hashlib.new(algorithm)
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def number(value):
    if value is None or value.strip().lower() in ("", "na", "nan", "null"):
        return None
    result = float(value)
    if not math.isfinite(result):
        raise ValueError("Non-finite annotation value")
    return result


def read_masks(path):
    masks = []
    with path.open() as stream:
        for line in stream:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                raise ValueError("Malformed BED mask row")
            masks.append(MaskInterval(fields[0], int(fields[1]), int(fields[2])))
    if not masks:
        raise ValueError("Mask BED is empty")
    return masks


def coordinate(value):
    """Accept exact integral decimal/scientific notation, reject fractions."""
    try:
        number = Decimal(value)
    except InvalidOperation as exc:
        raise ValueError("Invalid GDC coordinate") from exc
    if not number.is_finite() or number != number.to_integral_value() or number < 1:
        raise ValueError("GDC coordinate must be a positive integer")
    return int(number)


def checked_segments(record, raw_dir, mode, qc=None):
    if record["access"] != "open" or record["genome_build"] != "GRCh38":
        raise ValueError("All segments must be open access and GRCh38")
    path = raw_dir / (record["file_id"] + ".seg.tsv")
    if path.stat().st_size != record["size"] or hash_file(path, "md5") != record["md5"]:
        raise ValueError("File checksum/size mismatch: " + str(path))
    rows = read_tsv(path)
    if not rows:
        raise ValueError("Empty segment file: " + str(path))
    result = []
    scientific = False
    for row in rows:
        if row["GDC_Aliquot"] != record["aliquot_id"]:
            raise ValueError("Segment aliquot does not match frozen manifest: " + str(path))
        # GDC segment positions are 1-based inclusive; shared package uses BED intervals.
        scientific |= any("e" in row[key].lower() for key in ("Start", "End"))
        kwargs = {"chrom": row["Chromosome"], "start": coordinate(row["Start"]) - 1, "end": coordinate(row["End"])}
        if mode == "absolute_cn":
            kwargs["total_cn"] = float(row["Copy_Number"])
            if float(row["Major_Copy_Number"]) + float(row["Minor_Copy_Number"]) != kwargs["total_cn"]:
                raise ValueError("ASCAT total CN disagrees with major + minor CN")
        else:
            kwargs["log2_ratio"] = float(row["Segment_Mean"])
            kwargs["probes"] = int(row["Num_Probes"])
        result.append(Segment(**kwargs))
    # Some GDC files repeat the same probe coordinate at an adjacent segment
    # boundary. After 1-based-inclusive -> BED conversion that is a one-base
    # overlap. Assign the shared coordinate to the earlier segment; reject all
    # larger overlaps rather than silently changing a segmentation.
    def chrom_key(segment):
        return segment.chrom.lower().removeprefix("chr")
    result.sort(key=lambda s: (chrom_key(s), s.start, s.end))
    normalized = []
    corrections = 0
    for segment in result:
        if normalized and chrom_key(normalized[-1]) == chrom_key(segment) and segment.start < normalized[-1].end:
            if normalized[-1].end - segment.start != 1 or normalized[-1].end >= segment.end:
                raise ValueError("GDC segments overlap by more than one shared endpoint")
            segment = replace(segment, start=normalized[-1].end, original_size=segment.end - segment.start)
            corrections += 1
        normalized.append(segment)
    if qc is not None and corrections:
        qc.append(f"{mode}_shared_endpoints_trimmed_{corrections}")
    if qc is not None and scientific:
        qc.append(f"{mode}_scientific_notation_coordinate")
    return normalized


def grid_name(mode, merge, size):
    return f"gi_{mode}_merge_{'on' if merge else 'off'}_minsize_{size}"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--provenance", required=True, type=Path)
    args = p.parse_args()
    config = json.loads(args.config.read_text())
    inputs = config["inputs"]
    if config["genome_build"] != "GRCh38":
        raise ValueError("This GDC adapter supports GRCh38 only")
    primary = config["primary"]
    if primary != {"mode": "log2", "merge": True, "min_probes": 10, "min_size": 0}:
        raise ValueError("Headline setting is pre-specified; modify workflow only with an explicit new analysis plan")
    mask_path = Path(inputs["mask_bed"])
    actual_mask_hash = hash_file(mask_path)
    if actual_mask_hash != inputs["mask_sha256"]:
        raise ValueError("Mask does not match pinned SHA-256 in config")
    masks = read_masks(mask_path)
    # Whole-arm / whole-chromosome rule (docs/gi_arm_rule.md). Absent from a config = the v1 behaviour exactly.
    arm_rule = config.get("arm_rule")
    arms, arm_kwargs = (), {}
    if arm_rule is not None:
        arms_path = Path(arm_rule["arms_bed"])
        if hash_file(arms_path) != arm_rule["arms_sha256"]:
            raise ValueError("Arms BED does not match pinned SHA-256 in config")
        arms = []
        for line in arms_path.read_text().splitlines():
            if line.strip() and not line.startswith(("#", "track", "browser")):
                chrom, start, end, arm = line.split("\t")[:4]
                arms.append(ArmInterval(chrom, int(start), int(end), arm))
        arm_kwargs = {"arm_collapse": arm_rule["arm_collapse"], "arm_fraction": arm_rule["arm_fraction"]}
    manifest_path = Path(inputs["manifest"])
    manifest = json.loads(manifest_path.read_text())
    raw_dir = Path(inputs.get("raw_dir", "data/gi/segments"))
    annotations_path = Path(inputs["annotations"])
    annotation_provenance_path = Path(inputs["annotation_provenance"])
    annotation_provenance = json.loads(annotation_provenance_path.read_text())
    if (annotation_provenance.get("manifest_sha256") != hash_file(manifest_path)
            or annotation_provenance.get("output_sha256") != hash_file(annotations_path)):
        raise ValueError("Annotation provenance does not match manifest and annotation bytes")
    annotations = {}
    for row in read_tsv(annotations_path):
        sample = row["sample"]
        if sample in annotations:
            raise ValueError("Duplicate annotation sample: " + sample)
        if row.get("histology", "") not in ("", "SS", "DDLPS", "LMS", "UPS", "MFS", "MPNST"):
            raise ValueError("Unexpected histology: " + row["histology"])
        annotations[sample] = row
    abs_path = inputs.get("absolute_manifest", "")
    absolute = {}
    if abs_path:
        for record in json.loads(Path(abs_path).read_text())["files"]:
            if record["sample"] in absolute:
                raise ValueError("Multiple ASCAT records for sample")
            if record["data_type"] != "Allele-specific Copy Number Segment":
                raise ValueError("ASCAT manifest contains a different data type")
            absolute[record["sample"]] = record
    canonical_config = json.dumps(config, sort_keys=True, separators=(",", ":"))
    core_hash = hash_file(Path(gi_core.__file__))
    rows, patients = [], set()
    for record in manifest["files"]:
        if (record["patient"] in patients or record["sample"][13:15] != "01"
                or record["data_type"] != "Masked Copy Number Segment"):
            raise ValueError("Primary manifest has duplicate patient or invalid tumour/type")
        patients.add(record["patient"])
        annotation = annotations.get(record["sample"], {})
        purity, ploidy = number(annotation.get("purity")), number(annotation.get("ploidy"))
        if purity is not None and not 0 < purity <= 1:
            raise ValueError("Purity must be in (0, 1]")
        if ploidy is not None and ploidy <= 0:
            raise ValueError("Ploidy must be positive")
        flags = []
        segments = checked_segments(record, raw_dir, "log2", flags)
        alt = absolute.get(record["sample"])
        if alt is not None and alt["patient"] != record["patient"]:
            raise ValueError("ASCAT patient mismatch")
        abs_segments = checked_segments(alt, raw_dir, "absolute_cn", flags) if alt else None
        if purity is None:
            flags.append("missing_purity")
        elif purity < config["thresholds"]["low_purity"]:
            flags.append("low_purity")
        if ploidy is None:
            flags.append("missing_ploidy")
        if alt is None:
            flags.append("missing_ascat")
        elif alt.get("aliquot_match") != "exact":
            flags.append("ascat_different_aliquot_same_vial")
        row = {"sample": record["sample"], "patient": record["patient"], "project": record["project"],
               "histology": annotation.get("histology", ""), "purity": purity, "ploidy": ploidy,
               "genome_build": "GRCh38", "gdc_file_id": record["file_id"],
               "ascat_file_id": alt["file_id"] if alt else "", "ascat_aliquot": alt.get("aliquot", "") if alt else "",
               "ascat_aliquot_match": alt.get("aliquot_match", "") if alt else "", "config_json": canonical_config,
               "gi_core_sha256": core_hash, "gdc_data_release": manifest.get("data_release", "")}
        for column in ("age", "OS", "OS.time", "PFI", "PFI.time", "DSS", "DSS.time", "DFI", "DFI.time",
                       "aneuploidy_score", "TP53", "RB1", "CDKN2A", "CDKN2B", "PTEN", "NF1",
                       "purity_match", "absolute_aliquot", "absolute_call_status", "histology_source",
                       "histology_original_code", "aneuploidy_match", "aneuploidy_aliquot",
                       *(gene + suffix for gene in ("TP53", "RB1", "CDKN2A", "CDKN2B", "PTEN", "NF1")
                         for suffix in ("_mutation", "_cn", "_status"))):
            row[column] = annotation.get(column, "")
        for mode in config["sensitivity"]["modes"]:
            for merge in config["sensitivity"]["merge"]:
                for size in config["sensitivity"]["min_sizes"]:
                    col = grid_name(mode, merge, size)
                    if (mode == "log2_purity_adjusted" and purity is None) or (mode == "absolute_cn" and (not alt or ploidy is None)):
                        row[col] = ""
                        continue
                    # ASCAT has no probe-count column. Do not imply it passes the SNP6 filter.
                    min_probes = config["sensitivity"]["absolute_cn_min_probes"] if mode == "absolute_cn" else primary["min_probes"]
                    opts = GIConfig(mode=mode, gain_threshold=config["thresholds"]["gain"],
                                    loss_threshold=config["thresholds"]["loss"], min_probes=min_probes,
                                    min_size=size, merge=merge, autosomes_only=config["mask"]["autosomes_only"],
                                    max_merge_gap=config["mask"]["max_merge_gap"],
                                    low_purity_threshold=config["thresholds"]["low_purity"], **arm_kwargs)
                    try:
                        result = compute_genomic_index(abs_segments if mode == "absolute_cn" else segments,
                                                       masks=masks, config=opts, purity=purity, ploidy=ploidy, arms=arms)
                    except ValueError as exc:
                        if str(exc) != "no callable unmasked bases after filtering" or (mode == "log2" and merge and size == 0):
                            raise
                        row[col] = ""
                        flags.append("no_callable_" + col)
                        continue
                    row[col] = result.GI
                    if mode == "log2" and merge and size == 0:
                        row.update({key: getattr(result, key) for key in ("A", "C", "GI", "n_gains", "n_losses", "fraction_genome_altered")})
                        flags.extend(result.qc_flags)
                        if arm_rule is not None:
                            row["arm_events_collapsed"] = result.arm_events_collapsed
                            # the primary setting again under each pre-specified alternative of the arm rule
                            # (never name this loop variable `alt`: that is the sample's ASCAT record, read below)
                            for variant_name, variant in arm_rule["sensitivity"].items():
                                alt_opts = replace(opts, arm_collapse=variant["arm_collapse"],
                                                   arm_fraction=variant.get("arm_fraction", opts.arm_fraction))
                                row["gi_log2_merge_on_minsize_0_" + variant_name] = compute_genomic_index(
                                    segments, masks=masks, config=alt_opts, purity=purity, ploidy=ploidy, arms=arms).GI
        row["qc_flags"] = ";".join(sorted(set(flags)))
        rows.append(row)
        if len(rows) % 250 == 0:
            print(f"GI samples processed: {len(rows)}/{len(manifest['files'])}", file=sys.stderr, flush=True)
    if not rows:
        raise ValueError("Empty primary cohort")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fields = sorted({key for row in rows for key in row})
    with args.output.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    provenance = {"config": config, "config_sha256": hash_file(args.config),
                  "gi_core_sha256": core_hash, "python_version": platform.python_version(),
                  "gdc_data_release": manifest.get("data_release"),
                  "primary_manifest_sha256": hash_file(manifest_path), "annotations_sha256": hash_file(annotations_path),
                  "annotation_provenance_sha256": hash_file(annotation_provenance_path),
                  "mask_sha256": actual_mask_hash, "samples": len(rows),
                  "absolute_manifest_sha256": hash_file(Path(abs_path)) if abs_path else None,
                  "warning": "Staged output; not reportable until the pre-specified SARC sanity gate passes."}
    args.provenance.write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
