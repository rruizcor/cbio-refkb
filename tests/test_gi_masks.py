import hashlib
import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_pinned_masks_rebuild_exactly(tmp_path):
    resources = ROOT / "workflow/resources"
    subprocess.run([sys.executable, str(ROOT / "workflow/scripts/build_ucsc_masks.py"), "--source", str(resources / "ucsc_sources"), "--output", str(tmp_path)], check=True)
    manifest = json.loads((resources / "ucsc_manifest.json").read_text())
    for build in ("GRCh37", "GRCh38"):
        for kind in ("mask", "arms"):
            name = f"{build}.{kind}.bed"
            assert (tmp_path / name).read_bytes() == (resources / name).read_bytes()
            assert hashlib.sha256((tmp_path / name).read_bytes()).hexdigest() == manifest[name]
        arms = (tmp_path / f"{build}.arms.bed").read_text().splitlines()
        assert len(arms) == 44
