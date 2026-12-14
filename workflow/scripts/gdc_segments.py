#!/usr/bin/env python3
"""Lock SNP6 and fetch locked open TCGA GDC SNP6 or ASCAT2 segments."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
from pathlib import Path
import re
import sys
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request

API = "https://api.gdc.cancer.gov"
UUID = re.compile(r"^[0-9a-f]{8}-(?:[0-9a-f]{4}-){3}[0-9a-f]{12}$")
FIELDS = ("file_id,file_name,md5sum,file_size,data_type,access,platform,analysis.workflow_type,"
          "cases.submitter_id,cases.project.project_id,cases.samples.submitter_id,"
          "cases.samples.sample_type,cases.samples.portions.analytes.aliquots.aliquot_id,"
          "cases.samples.portions.analytes.aliquots.submitter_id")


def read_url(url):
    with urllib.request.urlopen(url, timeout=120) as response:
        return json.load(response)


def eligible(hit):
    """Return a record only for an unambiguous single-sample primary SNP6 GRCh38 file."""
    if (hit.get("access") != "open" or hit.get("data_type") != "Masked Copy Number Segment"
            or hit.get("platform") != "Affymetrix SNP 6.0"
            or hit.get("analysis", {}).get("workflow_type") != "DNAcopy"
            or not hit.get("file_name", "").endswith(".nocnv_grch38.seg.v2.txt")):
        return None
    fid = hit.get("file_id", "")
    if not UUID.fullmatch(fid) or not re.fullmatch(r"[0-9a-f]{32}", hit.get("md5sum", "")):
        raise ValueError("GDC returned invalid ID or MD5")
    cases = hit.get("cases", [])
    if len(cases) != 1 or len(cases[0].get("samples", [])) != 1:
        return None
    case = cases[0]
    sample = case["samples"][0]
    barcode = sample.get("submitter_id", "")
    patient = case.get("submitter_id", "")
    if (sample.get("sample_type") != "Primary Tumor"
            or not re.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]", barcode)
            or patient != barcode[:12]):
        return None
    aliquots = {(a.get("aliquot_id"), a.get("submitter_id"))
                for p in sample.get("portions", []) for an in p.get("analytes", [])
                for a in an.get("aliquots", [])}
    if len(aliquots) != 1:
        return None
    aliquot_id, aliquot_barcode = next(iter(aliquots))
    if not aliquot_id or not UUID.fullmatch(aliquot_id) or not aliquot_barcode:
        return None
    return {"file_id": fid, "file_name": hit["file_name"], "md5": hit["md5sum"],
            "size": hit["file_size"], "access": "open", "data_type": hit["data_type"],
            "workflow": "DNAcopy", "platform": hit["platform"], "genome_build": "GRCh38",
            "project": case["project"]["project_id"], "patient": patient,
            "sample": barcode, "aliquot_id": aliquot_id, "aliquot": aliquot_barcode}


def query():
    status_before = read_url(API + "/status")
    filters = {"op": "and", "content": [
        {"op": "in", "content": {"field": "files.data_type", "value": ["Masked Copy Number Segment"]}},
        {"op": "in", "content": {"field": "files.access", "value": ["open"]}},
        {"op": "in", "content": {"field": "cases.project.program.name", "value": ["TCGA"]}},
        {"op": "in", "content": {"field": "cases.samples.sample_type", "value": ["Primary Tumor"]}},
        {"op": "in", "content": {"field": "files.platform", "value": ["Affymetrix SNP 6.0"]}}]}
    offset, total, records = 0, None, []
    while total is None or offset < total:
        args = {"filters": json.dumps(filters), "fields": FIELDS, "format": "JSON",
                "size": 1000, "from": offset, "sort": "file_id:asc"}
        page = read_url(API + "/files?" + urllib.parse.urlencode(args))["data"]
        hits = page["hits"]
        current_total = page["pagination"]["total"]
        if total is not None and current_total != total:
            raise RuntimeError("GDC result count changed during pagination; retry snapshot")
        total = current_total
        if not hits:
            raise RuntimeError("Unexpected empty GDC page")
        records.extend(x for hit in hits if (x := eligible(hit)) is not None)
        offset += len(hits)
        print(f"GDC metadata: {offset}/{total} records inspected", file=sys.stderr, flush=True)
    ids = [x["file_id"] for x in records]
    if len(set(ids)) != len(ids):
        raise RuntimeError("Duplicate file IDs in query; retry snapshot")
    # Lexical sample, aliquot barcode, then file UUID is outcome-independent and deterministic.
    selected = {}
    for rec in sorted(records, key=lambda x: (x["patient"], x["sample"], x["aliquot"], x["file_id"])):
        selected.setdefault(rec["patient"], rec)
    if not selected:
        raise RuntimeError("No eligible primary tumour files; metadata schema may have changed")
    status = read_url(API + "/status")
    if status.get("data_release") != status_before.get("data_release"):
        raise RuntimeError("GDC data release changed during query; retry snapshot")
    return {"schema_version": 1, "source": API, "data_release": status.get("data_release"),
            "selection": "one patient: lexicographically smallest sample barcode, aliquot barcode, file UUID",
            "query_total": total, "eligible_file_count": len(records),
            "files": list(selected.values())}


def md5(path):
    digest = hashlib.md5()  # GDC provides MD5; this is integrity checking, not authentication.
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch(lock, output, batch_size=100, jobs=4):
    if not 1 <= batch_size <= 200 or not 1 <= jobs <= 8:
        raise ValueError("batch size must be 1..200 and jobs 1..8")
    output.mkdir(parents=True, exist_ok=True)
    pending = []
    seen = set()
    for record in lock["files"]:
        fid = record["file_id"]
        valid_type = ((record["data_type"] == "Masked Copy Number Segment" and record.get("workflow") == "DNAcopy"
                       and record["file_name"].endswith(".nocnv_grch38.seg.v2.txt")) or
                      (record["data_type"] == "Allele-specific Copy Number Segment" and record.get("workflow") == "ASCAT2"
                       and record["file_name"].endswith(".ascat2.allelic_specific.seg.txt")))
        if (record["access"] != "open" or not valid_type
                or not UUID.fullmatch(fid) or fid in seen
                or not re.fullmatch(r"[0-9a-f]{32}", record["md5"])
                or Path(record["file_name"]).name != record["file_name"]):
            raise ValueError("Refusing non-open or invalid manifest record")
        seen.add(fid)
        target = output / (fid + ".seg.tsv")
        if target.exists() and target.stat().st_size == record["size"] and md5(target) == record["md5"]:
            continue
        pending.append(record)

    def batch(records):
        wanted = {r["file_id"]: r for r in records}
        received = set()
        payload = json.dumps({"ids": list(wanted)}).encode()
        request = urllib.request.Request(API + "/data", data=payload, method="POST",
                                         headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(request, timeout=180) as response, tarfile.open(fileobj=response, mode="r|*") as archive:
            for member in archive:
                if member.name == "MANIFEST.txt" and member.isfile() and member.size < 1024 * 1024:
                    continue
                parts = member.name.split("/")
                if (not member.isfile() or len(parts) != 2 or parts[0] not in wanted
                        or parts[1] != wanted[parts[0]]["file_name"] or parts[0] in received
                        or member.size != wanted[parts[0]]["size"]):
                    raise ValueError("Unexpected member in GDC archive: " + member.name)
                rec = wanted[parts[0]]
                target = output / (rec["file_id"] + ".seg.tsv")
                tmp = target.with_suffix(".part")
                try:
                    src = archive.extractfile(member)
                    if src is None:
                        raise ValueError("Cannot read archive member: " + member.name)
                    with src, tmp.open("wb") as dst:
                        while chunk := src.read(1024 * 1024):
                            dst.write(chunk)
                    if tmp.stat().st_size != rec["size"] or md5(tmp) != rec["md5"]:
                        raise ValueError("Downloaded file fails GDC size/MD5: " + rec["file_id"])
                    tmp.replace(target)
                    received.add(rec["file_id"])
                finally:
                    tmp.unlink(missing_ok=True)
        missing = set(wanted) - received
        if missing:
            raise ValueError(f"GDC archive omitted {len(missing)} requested files")
        return len(received)

    def retry_batch(records):
        for attempt in range(5):
            missing = [r for r in records if not ((output / (r["file_id"] + ".seg.tsv")).exists()
                       and (output / (r["file_id"] + ".seg.tsv")).stat().st_size == r["size"]
                       and md5(output / (r["file_id"] + ".seg.tsv")) == r["md5"])]
            if not missing:
                return len(records)
            try:
                batch(missing)
                return len(records)
            except (urllib.error.URLError, TimeoutError, ConnectionError, EOFError, tarfile.ReadError) as exc:
                if isinstance(exc, urllib.error.HTTPError) and exc.code not in (429, 500, 502, 503, 504):
                    raise
                if attempt == 4:
                    raise
                print(f"GDC batch transient failure; retry {attempt + 1}/4: {type(exc).__name__}", file=sys.stderr, flush=True)
                time.sleep(2 ** (attempt + 1))

    groups = [pending[i:i + batch_size] for i in range(0, len(pending), batch_size)]
    complete, failures = 0, []
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for future in as_completed([pool.submit(retry_batch, group) for group in groups]):
            try:
                complete += future.result()
                print(f"GDC segment files fetched: {complete}/{len(pending)}", file=sys.stderr, flush=True)
            except Exception as exc:
                failures.append(str(exc))
                print(f"GDC batch failed: {exc}", file=sys.stderr, flush=True)
    if failures:
        raise RuntimeError(f"{len(failures)} GDC batches failed; rerun to resume: " + "; ".join(failures[:3]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    lock = sub.add_parser("lock")
    lock.add_argument("--output", required=True, type=Path)
    download = sub.add_parser("fetch")
    download.add_argument("--manifest", required=True, type=Path)
    download.add_argument("--output-dir", required=True, type=Path)
    download.add_argument("--batch-size", type=int, default=100)
    download.add_argument("--jobs", type=int, default=4)
    args = p.parse_args()
    if args.command == "lock":
        if args.output.exists():
            raise FileExistsError("Refusing to overwrite frozen manifest")
        result = query()
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    else:
        fetch(json.loads(args.manifest.read_text()), args.output_dir, args.batch_size, args.jobs)


if __name__ == "__main__":
    main()
