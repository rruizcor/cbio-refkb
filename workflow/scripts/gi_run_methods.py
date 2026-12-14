#!/usr/bin/env python3
"""Record input counts and run provenance after the exact sanity gate passes."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("samples", "gate", "config", "provenance", "annotations-provenance", "output"):
        p.add_argument("--" + name, required=True, type=Path)
    a = p.parse_args()
    gate = json.loads(a.gate.read_text())
    if not gate.get("passed") or gate.get("sample_sha256") != sha(a.samples) or gate.get("config_sha256") != sha(a.config):
        raise ValueError("Failed or mismatched sanity gate")
    cfg = json.loads(a.config.read_text())
    run = json.loads(a.provenance.read_text())
    if run["config_sha256"] != sha(a.config):
        raise ValueError("Run provenance does not match config")
    annotations = json.loads(a.annotations_provenance.read_text())
    base_annotations = json.loads(Path(cfg["inputs"]["base_annotation_provenance"]).read_text())
    primary = json.loads(Path(cfg["inputs"]["manifest"]).read_text())
    absolute = json.loads(Path(cfg["inputs"]["absolute_manifest"]).read_text()) if cfg["inputs"]["absolute_manifest"] else {"files": []}
    with a.samples.open(newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != run["samples"]:
        raise ValueError("Output row count differs from run provenance")
    projects = Counter(r["project"] for r in rows)
    flag_counts = Counter(flag for r in rows for flag in r["qc_flags"].split(";") if flag)
    lines = ["# GI run provenance and filter counts", "", "The prespecified analysis plan is in `methods.md`.", "",
             f"- GDC release: {primary['data_release']}",
             f"- Primary query records: {primary['query_total']}; eligible files: {primary['eligible_file_count']}; selected one per patient: {len(primary['files'])}.",
             f"- Output samples: {len(rows)} across {len(projects)} projects; SARC samples: {projects.get('TCGA-SARC', 0)}.",
             f"- Locked ASCAT2 matches: {len(absolute['files'])}.",
             f"- SARC sanity gate: {'passed' if gate['passed'] else 'failed'}; subtype counts: {json.dumps(gate['n'], sort_keys=True)}.",
             f"- Sample QC flag counts: {json.dumps(flag_counts, sort_keys=True)}.",
             f"- Source annotation hashes: {json.dumps(annotations.get('source_sha256', {}), sort_keys=True)}.",
             f"- Clinical source hashes: {json.dumps(base_annotations.get('source_sha256', {}), sort_keys=True)}.",
             f"- Clinical join counts: {json.dumps(base_annotations.get('counts', {}), sort_keys=True)}.",
             f"- Config SHA-256: {sha(a.config)}; sample SHA-256: {sha(a.samples)}; core SHA-256: {run['gi_core_sha256']}.",
             f"- Frozen parameters: `{json.dumps(cfg, sort_keys=True, separators=(',', ':'))}`.",
             "", "Input clinical matches and missingness are recorded in the annotation provenance files. Missing genotype, purity, ploidy, ASCAT or outcomes are not zeros. TCGA sarcomas are predominantly malignant, so outcome models cannot establish benign/malignant discrimination.", ""]
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text("\n".join(lines))


if __name__ == "__main__":
    main()
