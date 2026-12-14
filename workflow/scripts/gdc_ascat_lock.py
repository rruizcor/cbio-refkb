#!/usr/bin/env python3
"""Lock open GDC ASCAT2 files matching the selected TCGA sample and vial."""
import argparse
import json
from pathlib import Path
import re
import sys
import urllib.parse
import urllib.request

API = "https://api.gdc.cancer.gov"
UUID = re.compile(r"^[0-9a-f]{8}-(?:[0-9a-f]{4}-){3}[0-9a-f]{12}$")
FIELDS = "file_id,file_name,md5sum,file_size,data_type,access,analysis.workflow_type,cases.submitter_id,cases.project.project_id,associated_entities.entity_type,associated_entities.entity_id,associated_entities.entity_submitter_id"


def get(url):
    with urllib.request.urlopen(url, timeout=120) as response:
        return json.load(response)


def query(primary):
    selected = {x["sample"]: x for x in primary["files"]}
    if len(selected) != len(primary["files"]):
        raise ValueError("Duplicate primary sample")
    status = get(API + "/status")["data_release"]
    if status != primary["data_release"]:
        raise ValueError("GDC release differs from the primary lock")
    filters = {"op": "and", "content": [
        {"op": "in", "content": {"field": "files.data_type", "value": ["Allele-specific Copy Number Segment"]}},
        {"op": "in", "content": {"field": "files.access", "value": ["open"]}},
        {"op": "in", "content": {"field": "cases.project.program.name", "value": ["TCGA"]}},
        {"op": "in", "content": {"field": "analysis.workflow_type", "value": ["ASCAT2"]}}]}
    offset, total, candidates = 0, None, []
    while total is None or offset < total:
        args = {"filters": json.dumps(filters), "fields": FIELDS, "format": "JSON", "size": 1000, "from": offset, "sort": "file_id:asc"}
        page = get(API + "/files?" + urllib.parse.urlencode(args))["data"]
        if total is not None and total != page["pagination"]["total"]:
            raise RuntimeError("GDC count changed while locking")
        total = page["pagination"]["total"]
        if not page["hits"]:
            raise RuntimeError("Unexpected empty page")
        for hit in page["hits"]:
            fid = hit.get("file_id", "")
            if hit.get("access") != "open" or hit.get("data_type") != "Allele-specific Copy Number Segment" or hit.get("analysis", {}).get("workflow_type") != "ASCAT2":
                raise ValueError("Unexpected non-open or non-ASCAT2 record")
            if not UUID.fullmatch(fid) or not re.fullmatch(r"[0-9a-f]{32}", hit.get("md5sum", "")):
                raise ValueError("Invalid file identifier or checksum")
            cases = hit.get("cases", [])
            tumour = [e for e in hit.get("associated_entities", []) if e.get("entity_type") == "aliquot" and e.get("entity_submitter_id", "")[:16] in selected]
            if len(cases) != 1 or len(tumour) != 1:
                continue
            entity = tumour[0]; barcode = entity["entity_submitter_id"]; vial = barcode[:16]; p = selected[vial]
            aid = entity.get("entity_id", "")
            if not UUID.fullmatch(aid) or cases[0].get("submitter_id") != p["patient"] or cases[0]["project"]["project_id"] != p["project"]:
                raise ValueError("ASCAT identity mismatch")
            if not hit["file_name"].endswith("." + aid + ".ascat2.allelic_specific.seg.txt"):
                raise ValueError("ASCAT filename and tumour aliquot disagree")
            candidates.append({"file_id": fid, "file_name": hit["file_name"], "md5": hit["md5sum"], "size": hit["file_size"],
                "access": "open", "data_type": hit["data_type"], "workflow": "ASCAT2", "genome_build": "GRCh38",
                "project": p["project"], "patient": p["patient"], "sample": vial, "aliquot_id": aid, "aliquot": barcode,
                "primary_aliquot": p["aliquot"], "aliquot_match": "exact" if barcode == p["aliquot"] else "same_sample_vial"})
        offset += len(page["hits"])
        print(f"ASCAT metadata: {offset}/{total}", file=sys.stderr, flush=True)
    if get(API + "/status")["data_release"] != status:
        raise RuntimeError("GDC release changed during query")
    result = {}
    for rec in sorted(candidates, key=lambda r: (r["sample"], r["aliquot_match"] != "exact", r["aliquot"], r["file_id"])):
        result.setdefault(rec["sample"], rec)
    return {"schema_version": 1, "source": API, "data_release": status, "query_total": total,
            "matching_candidate_count": len(candidates), "selection": "same sample-vial; exact SNP6 aliquot first, then lexical aliquot and file ID",
            "files": list(result.values())}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primary", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError("Refusing to overwrite locked manifest")
    locked = query(json.loads(args.primary.read_text()))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(locked, indent=2, sort_keys=True) + "\n")
