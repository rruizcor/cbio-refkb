import importlib.util
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/gdc_ascat_lock.py"
spec = importlib.util.spec_from_file_location("gdc_ascat_lock", SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_lock_prefers_same_aliquot_and_excludes_other_vial(monkeypatch):
    sample = "TCGA-AA-0001-01A"
    primary = {"data_release": "release", "files": [{"sample": sample, "patient": sample[:12],
               "project": "TCGA-SARC", "aliquot": sample + "-01D-AAAA-01"}]}
    def hit(fid, aid, barcode):
        return {"file_id": fid, "file_name": "TCGA-SARC." + aid + ".ascat2.allelic_specific.seg.txt",
                "md5sum": "a" * 32, "file_size": 20, "access": "open",
                "data_type": "Allele-specific Copy Number Segment", "analysis": {"workflow_type": "ASCAT2"},
                "cases": [{"submitter_id": sample[:12], "project": {"project_id": "TCGA-SARC"}}],
                "associated_entities": [{"entity_type": "aliquot", "entity_id": aid, "entity_submitter_id": barcode}]}
    rows = [hit("00000000-0000-0000-0000-000000000001", "10000000-0000-0000-0000-000000000001", sample + "-02D-AAAA-01"),
            hit("00000000-0000-0000-0000-000000000002", "10000000-0000-0000-0000-000000000002", sample + "-01D-AAAA-01"),
            hit("00000000-0000-0000-0000-000000000003", "10000000-0000-0000-0000-000000000003", sample[:-1] + "B-01D-AAAA-01")]
    monkeypatch.setattr(module, "get", lambda url: {"data_release": "release"} if url.endswith("/status") else {"data": {"pagination": {"total": len(rows)}, "hits": rows}})
    result = module.query(primary)
    assert len(result["files"]) == 1
    assert result["files"][0]["aliquot_match"] == "exact"
    assert result["files"][0]["file_id"] == rows[1]["file_id"]
