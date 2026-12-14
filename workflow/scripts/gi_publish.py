#!/usr/bin/env python3
"""Promote staged GI rows only when the gate matches exact samples and config."""
import argparse
import hashlib
import json
from pathlib import Path


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--samples", type=Path, required=True)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--gate", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    args.output.unlink(missing_ok=True)
    gate = json.loads(args.gate.read_text())
    if (gate.get("passed") is not True or gate.get("sample_sha256") != sha256(args.samples)
            or gate.get("config_sha256") != sha256(args.config)):
        raise ValueError("SARC gate is failed or does not match the exact staged data and config")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temp = args.output.with_suffix(args.output.suffix + ".tmp")
    temp.write_bytes(args.samples.read_bytes())
    temp.replace(args.output)


if __name__ == "__main__":
    main()
