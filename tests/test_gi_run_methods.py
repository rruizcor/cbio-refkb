import hashlib
import json
from pathlib import Path
import subprocess
import sys

SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/gi_run_methods.py"


def test_run_methods_requires_gate_for_exact_data(tmp_path):
    sample = tmp_path / "sample.tsv"
    sample.write_text("patient\tproject\tqc_flags\nP1\tTCGA-SARC\t\n")
    config = tmp_path / "config.json"
    config.write_text("{}")
    gate = tmp_path / "gate.json"
    gate.write_text(json.dumps({"passed": True, "sample_sha256": "0" * 64,
                                "config_sha256": hashlib.sha256(config.read_bytes()).hexdigest()}))
    output = tmp_path / "methods.md"
    result = subprocess.run([sys.executable, str(SCRIPT), "--samples", str(sample), "--gate", str(gate),
                             "--config", str(config), "--provenance", str(tmp_path / "prov.json"),
                             "--annotations-provenance", str(tmp_path / "anno.json"), "--output", str(output)],
                            capture_output=True, text=True)
    assert result.returncode != 0
    assert not output.exists()
