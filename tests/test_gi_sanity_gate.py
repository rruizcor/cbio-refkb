import importlib.util
import json
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/gi_sanity_gate.py"
spec = importlib.util.spec_from_file_location("gi_sanity_gate", SCRIPT)
gate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gate)


def write_samples(path, ss="1", ddlps="5", mpnst=None):
    rows = ["project\thistology\tpatient\tGI"]
    for subtype, value in [("SS", ss), ("DDLPS", ddlps), ("LMS", "6"), ("UPS", "7"), ("MFS", "8")]:
        rows += [f"TCGA-SARC\t{subtype}\t{subtype}{i}\t{value}" for i in range(3)]
    if mpnst is not None:
        rows += [f"TCGA-SARC\tMPNST\tMPNST{i}\t{mpnst}" for i in range(3)]
    path.write_text("\n".join(rows) + "\n")


def test_gate_requires_prespecified_order_and_minimum(tmp_path):
    path = tmp_path / "samples.tsv"
    settings = {"sanity": {"min_n_per_subtype": 3, "high_subtypes": ["DDLPS", "LMS", "UPS", "MFS"]}}
    write_samples(path)
    assert gate.evaluate(path, settings)["passed"]
    write_samples(path, ddlps="0")
    assert not gate.evaluate(path, settings)["passed"]
    write_samples(path, mpnst="0")
    assert not gate.evaluate(path, settings)["passed"]
    path.write_text("project\thistology\tpatient\tGI\n")
    assert not gate.evaluate(path, settings)["passed"]


def test_failure_overwrites_stale_success_report(tmp_path):
    report = tmp_path / "gate.json"
    report.write_text('{"passed": true}')
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"sanity": {"min_n_per_subtype": 3, "high_subtypes": ["DDLPS", "LMS", "UPS", "MFS"]}}))
    result = subprocess.run([sys.executable, str(SCRIPT), "--samples", str(tmp_path / "missing.tsv"), "--config", str(config), "--report", str(report)])
    assert result.returncode != 0
    assert json.loads(report.read_text())["passed"] is False
