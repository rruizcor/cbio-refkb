#!/usr/bin/env python3
"""Block GI reporting unless the prespecified SARC subtype check passes."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import statistics
from pathlib import Path


def evaluate(samples: Path, config: dict) -> dict:
    settings = config["sanity"]
    minimum = int(settings["min_n_per_subtype"])
    high = list(settings["high_subtypes"])
    if minimum < 1 or set(high) != {"DDLPS", "LMS", "UPS", "MFS"}:
        raise ValueError("Invalid prespecified sanity configuration")
    groups = {name: [] for name in ["SS", *high, "MPNST"]}
    patients = set()
    with samples.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"project", "histology", "patient", "GI"} <= set(reader.fieldnames or []):
            raise ValueError("Sample table missing project, histology, patient or GI")
        for row in reader:
            if row["project"] not in ("TCGA-SARC", "SARC") or row["histology"] not in groups:
                continue
            patient = row["patient"].strip()
            if not patient or patient in patients:
                raise ValueError("Missing or duplicate SARC patient")
            patients.add(patient)
            try:
                value = float(row["GI"])
            except (TypeError, ValueError):
                continue
            if math.isfinite(value) and value >= 0:
                groups[row["histology"]].append(value)
    counts = {name: len(values) for name, values in groups.items()}
    medians = {name: statistics.median(values) if values else None for name, values in groups.items()}
    reasons = [f"{name}: n={counts[name]} below minimum {minimum}" for name in ["SS", *high] if counts[name] < minimum]
    if not reasons:
        reasons.extend(f"{name} median is not greater than SS median" for name in high if medians[name] <= medians["SS"])
        if counts["MPNST"] >= minimum and medians["MPNST"] <= medians["SS"]:
            reasons.append("MPNST median is not greater than SS median")
    return {"passed": not reasons, "sample_sha256": hashlib.sha256(samples.read_bytes()).hexdigest(), "criterion": "SS median strictly below each of DDLPS, LMS, UPS, MFS and MPNST when adequately sampled; minimum per required subtype", "minimum_per_subtype": minimum, "n": counts, "medians": medians, "reasons": reasons, "underpowered_optional_subtypes": ["MPNST"] if counts["MPNST"] < minimum else []}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    args.report.parent.mkdir(parents=True, exist_ok=True)
    # Remove an earlier success marker before any read or validation can fail.
    args.report.unlink(missing_ok=True)
    try:
        report = evaluate(args.samples, json.loads(args.config.read_text()))
        report["config_sha256"] = hashlib.sha256(args.config.read_bytes()).hexdigest()
    except (OSError, ValueError, KeyError, TypeError) as exc:
        report = {"passed": False, "reasons": [str(exc)]}
    args.report.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    if not report["passed"]:
        print("SARC sanity gate failed: " + "; ".join(report["reasons"]))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
