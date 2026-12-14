import hashlib
import importlib.util
import io
import json
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("fetch_gi_annotations", ROOT / "workflow/scripts/fetch_gi_annotations.py")
fetch = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fetch)


def test_lock_contains_only_approved_open_inputs(tmp_path):
    sources = fetch.read_lock(fetch.LOCK)
    assert len(sources) == 5
    altered = json.loads(fetch.LOCK.read_text())
    altered["sources"][0]["access"] = "controlled"
    path = tmp_path / "lock.json"
    path.write_text(json.dumps(altered))
    with pytest.raises(ValueError, match="approved open"):
        fetch.read_lock(path)
    altered = json.loads(fetch.LOCK.read_text())
    altered["sources"][0]["filename"] = "../escape"
    path.write_text(json.dumps(altered))
    with pytest.raises(ValueError, match="unsafe"):
        fetch.read_lock(path)


def test_verified_cache_and_atomic_replacement(tmp_path, monkeypatch):
    source = {"name": "test", "url": "https://example.test/open", "sha256": hashlib.sha256(b"verified").hexdigest()}
    destination = tmp_path / "file"
    destination.write_bytes(b"old")
    monkeypatch.setattr(fetch.urllib.request, "urlopen", lambda *a, **k: io.BytesIO(b"bad"))
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        fetch.fetch_one(source, destination)
    assert destination.read_bytes() == b"old"
    assert list(tmp_path.iterdir()) == [destination]
    monkeypatch.setattr(fetch.urllib.request, "urlopen", lambda *a, **k: io.BytesIO(b"verified"))
    assert fetch.fetch_one(source, destination) == "downloaded"
    assert destination.read_bytes() == b"verified"
    monkeypatch.setattr(fetch.urllib.request, "urlopen", lambda *a, **k: pytest.fail("verified cache was not reused"))
    assert fetch.fetch_one(source, destination) == "cached"
