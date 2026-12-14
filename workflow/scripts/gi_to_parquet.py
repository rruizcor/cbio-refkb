#!/usr/bin/env python3
"""Convert the exact gate-approved GI TSV to Parquet with provenance metadata."""
import argparse
import hashlib
import json
from pathlib import Path
import pyarrow as pa
import pyarrow.csv as pc
import pyarrow.parquet as pq


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("samples", "config", "gate", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    gate = json.loads(a.gate.read_text())
    if not gate.get("passed") or gate.get("sample_sha256") != sha(a.samples) or gate.get("config_sha256") != sha(a.config):
        raise ValueError("Failed or mismatched sanity gate")
    table = pc.read_csv(a.samples, parse_options=pc.ParseOptions(delimiter="\t"),
                        convert_options=pc.ConvertOptions(strings_can_be_null=True))
    meta = dict(table.schema.metadata or {})
    meta.update({b"gi_config_sha256": sha(a.config).encode(), b"gi_sample_tsv_sha256": sha(a.samples).encode(),
                 b"gi_gate_sha256": sha(a.gate).encode(), b"gi_config_json": a.config.read_bytes(),
                 b"gi_pyarrow_version": pa.__version__.encode()})
    a.output.parent.mkdir(parents=True, exist_ok=True)
    temp = a.output.with_suffix(a.output.suffix + ".tmp")
    try:
        pq.write_table(table.replace_schema_metadata(meta), temp, compression="zstd")
        temp.replace(a.output)
    finally:
        temp.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
