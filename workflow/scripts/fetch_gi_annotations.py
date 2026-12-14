#!/usr/bin/env python3
"""Fetch locked, open TCGA annotation inputs with SHA-256 verification."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import tempfile
import urllib.request

ROOT = Path(__file__).resolve().parents[2]
LOCK = ROOT / "workflow/config/annotation_sources.lock.json"

# A fixed allowlist ensures this helper cannot accidentally request controlled
# GDC files, even if a lock file is edited incorrectly. Expand it only after
# verifying the new source's access and content digest.
ALLOWED = {
    "tcga_cdr": "https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81",
    "sarc_histology": "https://media.githubusercontent.com/media/cBioPortal/datahub/d5f07cdbc33a25089222f91c6ec07a972da783a4/public/sarc_tcga_pan_can_atlas_2018/data_clinical_sample.txt",
    "absolute_purity_ploidy": "https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5",
    "aneuploidy": "https://api.gdc.cancer.gov/data/4c35f34f-b0f3-4891-8794-4840dd748aad",
    "gene_copy_number": "https://api.gdc.cancer.gov/data/7d64377f-2cea-4ee3-917f-8fcfbcd999e7",
}


def sha256_file(path: Path) -> str:
    checksum = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def read_lock(path: Path) -> list[dict]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("schema_version") != 1 or not isinstance(data.get("sources"), list):
        raise ValueError("invalid annotation source lock")
    sources = data["sources"]
    names = [source.get("name") for source in sources]
    if len(names) != len(ALLOWED) or set(names) != set(ALLOWED):
        raise ValueError("lock must contain each approved source exactly once")
    filenames = set()
    for source in sources:
        name, filename = source["name"], source.get("filename", "")
        if source.get("access") != "open" or source.get("url") != ALLOWED[name]:
            raise ValueError("source is not an approved open annotation URL: " + name)
        if (not filename or filename in (".", "..") or Path(filename).name != filename
                or filename in filenames):
            raise ValueError("unsafe or duplicated source filename")
        filenames.add(filename)
        if not re.fullmatch(r"[0-9a-f]{64}", source.get("sha256", "")):
            raise ValueError("invalid source SHA-256: " + name)
    return sources


def fetch_one(source: dict, destination: Path) -> str:
    """Return 'cached' or 'downloaded'; never replace destination with bad bytes."""
    if destination.is_file() and sha256_file(destination) == source["sha256"]:
        return "cached"
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with urllib.request.urlopen(source["url"], timeout=120) as response:
            with tempfile.NamedTemporaryFile(dir=destination.parent, prefix=".gi-annotation-", delete=False) as out:
                temporary = Path(out.name)
                digest = hashlib.sha256()
                for block in iter(lambda: response.read(1024 * 1024), b""):
                    digest.update(block)
                    out.write(block)
        if digest.hexdigest() != source["sha256"]:
            raise ValueError("SHA-256 mismatch for " + source["name"])
        os.replace(temporary, destination)
        temporary = None
        return "downloaded"
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("data/gi/source"), help="output directory")
    args = parser.parse_args()
    try:
        for source in read_lock(LOCK):
            status = fetch_one(source, args.out / source["filename"])
            print(f"{source['name']}: {status}")
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(2, f"Annotation fetch failed: {exc}\n")


if __name__ == "__main__":
    main()
