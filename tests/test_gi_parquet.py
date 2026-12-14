import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pytest

pq = pytest.importorskip("pyarrow.parquet")
SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/gi_to_parquet.py"


def test_parquet_requires_matching_gate_and_preserves_rows(tmp_path):
    samples = tmp_path / "samples.tsv"
    samples.write_text("sample\tGI\nA\t2\nB\t0\n")
    config = tmp_path / "config.json"
    config.write_text('{}')
    gate = tmp_path / "gate.json"
    output = tmp_path / "samples.parquet"
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    gate.write_text(json.dumps({"passed": True, "sample_sha256": sha(samples), "config_sha256": sha(config)}))
    cmd = [sys.executable, str(SCRIPT), "--samples", str(samples), "--config", str(config), "--gate", str(gate), "--output", str(output)]
    subprocess.run(cmd, check=True)
    table = pq.read_table(output)
    assert table.num_rows == 2
    assert table.column("sample").to_pylist() == ["A", "B"]
    assert table.schema.metadata[b"gi_sample_tsv_sha256"].decode() == sha(samples)
    output.unlink()
    samples.write_text(samples.read_text() + "C\t1\n")
    assert subprocess.run(cmd, capture_output=True).returncode != 0
    assert not output.exists()
