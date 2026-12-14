"""Frozen public TCGA examples catch changes in current GI behavior."""
import hashlib
import importlib.util
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests/fixtures/tcga_gi"
spec = importlib.util.spec_from_file_location("tcga_fixture", FIXTURE / "refresh_expected.py")
fixture = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fixture)


def test_frozen_tcga_primary_results():
    manifest = json.loads((FIXTURE / "manifest.json").read_text())
    records = manifest["files"]
    assert len(records) == 20
    assert len({record["patient"] for record in records}) == 20
    for record in records:
        assert record["access"] == "open"
        assert record["sample"][13:15] == "01"
        assert record["sample"].startswith(record["patient"] + "-")
        content = (FIXTURE / "segments" / (record["file_id"] + ".seg.tsv")).read_bytes()
        assert hashlib.sha256(content).hexdigest() == record["sha256"]
        # MD5, size, and per-row aliquot are also checked by checked_segments.
    observed = json.loads(json.dumps(fixture.compute()))  # normalize tuples for JSON comparison
    expected = json.loads((FIXTURE / "expected.json").read_text())
    # Preserve the generating source fingerprint for provenance, but allow
    # non-behavioral code edits without requiring new expected values.
    assert len(expected.pop("generated_with_core_sha256")) == 64
    observed.pop("generated_with_core_sha256")
    assert observed == expected
