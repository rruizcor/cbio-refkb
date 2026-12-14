"""Recompute regression expectations from frozen files using the shared GI core.

Run deliberately after reviewing an intended algorithm/parameter change:
PYTHONPATH=src python tests/fixtures/tcga_gi/refresh_expected.py
"""
from dataclasses import asdict
import hashlib
import importlib.util
import json
from pathlib import Path

import refkb.genomic_index as gi_core
from refkb.genomic_index import GIConfig, compute_genomic_index

ROOT = Path(__file__).resolve().parents[3]
FIXTURE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("gi_samples", ROOT / "workflow/scripts/gi_samples.py")
gi_samples = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gi_samples)


def compute():
    manifest = json.loads((FIXTURE / "manifest.json").read_text())
    config = json.loads((ROOT / "workflow/config/gi.json").read_text())
    mask = ROOT / config["inputs"]["mask_bed"]
    mask_hash = hashlib.sha256(mask.read_bytes()).hexdigest()
    if mask_hash != manifest["mask_sha256"] or mask_hash != config["inputs"]["mask_sha256"]:
        raise ValueError("fixture mask differs from locked primary mask")
    p, t, m = config["primary"], config["thresholds"], config["mask"]
    cfg = GIConfig(mode=p["mode"], gain_threshold=t["gain"], loss_threshold=t["loss"],
                   min_probes=p["min_probes"], min_size=p["min_size"], merge=p["merge"],
                   autosomes_only=m["autosomes_only"], max_merge_gap=m["max_merge_gap"],
                   low_purity_threshold=t["low_purity"])
    masks = gi_samples.read_masks(mask)
    results = []
    for record in manifest["files"]:
        segments = gi_samples.checked_segments(record, FIXTURE / "segments", "log2")
        result = compute_genomic_index(segments, masks=masks, config=cfg)
        results.append({"sample": record["sample"], "file_id": record["file_id"], **asdict(result)})
    return {"mask_sha256": mask_hash, "parameters": asdict(cfg), "samples": results,
            "generated_with_core_sha256": hashlib.sha256(Path(gi_core.__file__).read_bytes()).hexdigest()}


if __name__ == "__main__":
    (FIXTURE / "expected.json").write_text(json.dumps(compute(), indent=2, sort_keys=True) + "\n")
