import hashlib
import io
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import urllib.error


ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("gdc_segments", ROOT / "workflow/scripts/gdc_segments.py")
gdc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gdc)


def hit():
    return {"file_id": "b73bb14b-410d-4841-bc03-8a1c6e3faa0e", "file_name": "one.nocnv_grch38.seg.v2.txt",
            "md5sum": "50092bb550e723080a6e133609dad761", "file_size": 4845,
            "access": "open", "data_type": "Masked Copy Number Segment", "platform": "Affymetrix SNP 6.0",
            "analysis": {"workflow_type": "DNAcopy"},
            "cases": [{"submitter_id": "TCGA-05-4384", "project": {"project_id": "TCGA-LUAD"},
                       "samples": [{"submitter_id": "TCGA-05-4384-01A", "sample_type": "Primary Tumor",
                                    "portions": [{"analytes": [{"aliquots": [{"aliquot_id": "95faa177-2bb5-43bb-b0fc-7f74fc57f7df",
                                                                             "submitter_id": "TCGA-05-4384-01A-01D-1752-01"}]}]}]}]}]}


def test_manifest_rejects_controlled_and_ambiguous_samples():
    record = hit()
    assert gdc.eligible(record)["sample"] == "TCGA-05-4384-01A"
    record["access"] = "controlled"
    assert gdc.eligible(record) is None
    record = hit()
    record["cases"][0]["samples"].append(record["cases"][0]["samples"][0])
    assert gdc.eligible(record) is None


def test_pipeline_rejects_unpinned_mask_before_reading_samples(tmp_path):
    mask = tmp_path / "mask.bed"
    mask.write_text("chr1\t100\t200\n")
    config = json.loads((ROOT / "workflow/config/gi.json").read_text())
    config["inputs"]["mask_bed"] = str(mask)
    config["inputs"]["mask_sha256"] = "0" * 64
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(config))
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"))
    proc = subprocess.run([sys.executable, str(ROOT / "workflow/scripts/gi_samples.py"),
                           "--config", str(config_path), "--output", str(tmp_path / "out.tsv"),
                           "--provenance", str(tmp_path / "prov.json")],
                          capture_output=True, text=True, env=env)
    assert proc.returncode != 0
    assert "Mask does not match pinned SHA-256" in proc.stderr
    assert not (tmp_path / "out.tsv").exists()


def test_open_file_integrity_detects_change(tmp_path):
    path = tmp_path / "segment"
    path.write_text("test")
    assert gdc.md5(path) == hashlib.md5(b"test").hexdigest()
    path.write_text("modified")
    assert gdc.md5(path) != hashlib.md5(b"test").hexdigest()


def test_batch_fetch_retries_server_error_and_verifies_file(tmp_path, monkeypatch):
    data = b"public-segment\n"
    record = {"file_id": "b73bb14b-410d-4841-bc03-8a1c6e3faa0e", "file_name": "one.nocnv_grch38.seg.v2.txt",
              "md5": hashlib.md5(data).hexdigest(), "size": len(data), "access": "open",
              "data_type": "Masked Copy Number Segment", "workflow": "DNAcopy"}
    content = io.BytesIO()
    with tarfile.open(fileobj=content, mode="w:gz") as tar:
        member = tarfile.TarInfo(record["file_id"] + "/" + record["file_name"])
        member.size = len(data)
        tar.addfile(member, io.BytesIO(data))
    attempts = []
    def open_fake(request, timeout):
        attempts.append(request)
        if len(attempts) == 1:
            raise urllib.error.HTTPError(request.full_url, 500, "server", {}, None)
        return io.BytesIO(content.getvalue())
    monkeypatch.setattr(gdc.urllib.request, "urlopen", open_fake)
    monkeypatch.setattr(gdc.time, "sleep", lambda _: None)
    gdc.fetch({"files": [record]}, tmp_path, batch_size=1, jobs=1)
    assert len(attempts) == 2
    assert (tmp_path / (record["file_id"] + ".seg.tsv")).read_bytes() == data


def test_gdc_shared_endpoint_trimmed_and_larger_overlap_rejected(tmp_path):
    import pytest
    spec2 = importlib.util.spec_from_file_location("gi_samples", ROOT / "workflow/scripts/gi_samples.py")
    samples = importlib.util.module_from_spec(spec2)
    spec2.loader.exec_module(samples)
    file_id = "b73bb14b-410d-4841-bc03-8a1c6e3faa0e"
    aliquot = "95faa177-2bb5-43bb-b0fc-7f74fc57f7df"
    path = tmp_path / (file_id + ".seg.tsv")
    def make(second_start):
        path.write_text("GDC_Aliquot\tChromosome\tStart\tEnd\tNum_Probes\tSegment_Mean\n" +
                        f"{aliquot}\t1\t1\t100\t10\t0.5\n{aliquot}\t1\t{second_start}\t200\t10\t0.5\n")
        return {"file_id": file_id, "aliquot_id": aliquot, "access": "open", "genome_build": "GRCh38",
                "size": path.stat().st_size, "md5": hashlib.md5(path.read_bytes()).hexdigest()}
    qc = []
    segments = samples.checked_segments(make(100), tmp_path, "log2", qc)
    assert segments[0].end == segments[1].start
    assert qc == ["log2_shared_endpoints_trimmed_1"]
    from refkb.genomic_index import GIConfig, compute_genomic_index
    assert compute_genomic_index(segments, config=GIConfig(min_probes=10, min_size=101)).GI > 0
    with pytest.raises(ValueError, match="more than one"):
        samples.checked_segments(make(99), tmp_path, "log2")
    assert samples.coordinate("1.4e+07") == 14000000
    with pytest.raises(ValueError, match="positive integer"):
        samples.coordinate("1.25")


def test_staged_process_preserves_missing_ascat_and_annotation(tmp_path):
    rec = gdc.eligible(hit())
    raw = tmp_path / "raw"
    raw.mkdir()
    segment = raw / (rec["file_id"] + ".seg.tsv")
    segment.write_text("GDC_Aliquot\tChromosome\tStart\tEnd\tNum_Probes\tSegment_Mean\n"
                       + rec["aliquot_id"] + "\t1\t1\t1000\t20\t0.5\n")
    rec["size"] = segment.stat().st_size
    rec["md5"] = gdc.md5(segment)
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps({"files": [rec], "data_release": "test"}))
    mask = tmp_path / "mask.bed"
    mask.write_text("chr1\t900\t1000\n")
    annotations = tmp_path / "annotations.tsv"
    annotations.write_text("sample\thistology\tpurity\tploidy\tTP53\n" + rec["sample"] + "\t\t\t\t\n")
    annotation_provenance = tmp_path / "annotations.provenance.json"
    annotation_provenance.write_text(json.dumps({"manifest_sha256": hashlib.sha256(manifest.read_bytes()).hexdigest(),
                                                  "output_sha256": hashlib.sha256(annotations.read_bytes()).hexdigest()}))
    config = json.loads((ROOT / "workflow/config/gi.json").read_text())
    config["inputs"].update({"mask_bed": str(mask), "mask_sha256": hashlib.sha256(mask.read_bytes()).hexdigest(),
                             "manifest": str(manifest), "raw_dir": str(raw), "annotations": str(annotations),
                             "annotation_provenance": str(annotation_provenance), "absolute_manifest": ""})
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(config))
    output, provenance = tmp_path / "out.tsv", tmp_path / "prov.json"
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"))
    proc = subprocess.run([sys.executable, str(ROOT / "workflow/scripts/gi_samples.py"), "--config", str(config_path),
                           "--output", str(output), "--provenance", str(provenance)],
                          capture_output=True, text=True, env=env)
    assert proc.returncode == 0, proc.stderr
    import csv
    with output.open() as f:
        result = next(csv.DictReader(f, delimiter="\t"))
    assert result["gi_absolute_cn_merge_on_minsize_0"] == ""
    assert result["gi_log2_purity_adjusted_merge_on_minsize_0"] == ""
    assert "missing_ascat" in result["qc_flags"]
    assert result["TP53"] == ""
    assert json.loads(provenance.read_text())["samples"] == 1
