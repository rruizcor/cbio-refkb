"""Synthetic end-to-end checks for the gated reporting step (no TCGA results)."""
import csv
import hashlib
import json
from pathlib import Path
import random
import shutil
import subprocess

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / 'workflow/scripts/gi_analysis.R'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture(scope='module')
def rscript():
    exe = shutil.which('Rscript')
    if not exe:
        pytest.skip('Rscript unavailable')
    check = subprocess.run([exe, '-e', 'stopifnot(all(vapply(c("jsonlite","digest","ggplot2","survival"), requireNamespace, logical(1), quietly=TRUE)))'], capture_output=True)
    if check.returncode:
        pytest.skip('R analysis packages unavailable')
    return exe


def inputs(tmp_path):
    samples = tmp_path / 'samples.tsv'
    fields = ['sample', 'patient', 'project', 'histology', 'purity', 'ploidy', 'GI', 'fraction_genome_altered', 'age', 'OS', 'OS.time', 'PFI', 'PFI.time', 'TP53', 'gi_log2_merge_off_minsize_0']
    rand = random.Random(178)
    with samples.open('w', newline='') as f:
        w = csv.DictWriter(f, fields, delimiter='\t'); w.writeheader()
        for i in range(100):
            gi = rand.uniform(0, 60)
            w.writerow({'sample': f'TCGA-XX-{i:04}-01', 'patient': f'TCGA-XX-{i:04}', 'project':'TCGA-SARC', 'histology':['SS','DDLPS','LMS','UPS','MFS'][i%5], 'purity':rand.uniform(.3,.9), 'ploidy':rand.uniform(1.7,4), 'GI':gi, 'fraction_genome_altered':rand.uniform(0,1), 'age':rand.randrange(21,85), 'OS':i%3 != 0, 'OS.time':rand.randrange(1,2000), 'PFI':i%4 != 0, 'PFI.time':rand.randrange(1,1700), 'TP53':['mutant','wildtype'][i%2], 'gi_log2_merge_off_minsize_0':gi})
    # Boolean strings are not valid event coding; exercise documented numeric 0/1.
    samples.write_text(samples.read_text().replace('\tTrue\t','\t1\t').replace('\tFalse\t','\t0\t'))
    config = tmp_path / 'config.json'; config.write_text(json.dumps({'analysis':{'min_cox_n':20,'min_cox_events':10}}))
    gate = tmp_path / 'gate.json'; gate.write_text(json.dumps({'passed':True, 'sample_sha256':sha(samples), 'config_sha256':sha(config)}))
    return samples, config, gate


def run(exe, samples, config, gate, out):
    return subprocess.run([exe, str(SCRIPT), '--samples', str(samples), '--gate', str(gate), '--outdir', str(out), '--config', str(config)], capture_output=True, text=True)


def test_gate_staleness_and_failure_block_all_outputs(rscript, tmp_path):
    samples, config, gate = inputs(tmp_path)
    out = tmp_path / 'blocked'
    config.write_text(config.read_text() + '\n')
    result = run(rscript, samples, config, gate, out)
    assert result.returncode != 0
    assert not out.exists()
    gate.write_text(json.dumps({'passed':False,'sample_sha256':sha(samples),'config_sha256':sha(config)}))
    assert run(rscript, samples, config, gate, out).returncode != 0
    assert not out.exists()


def test_synthetic_analysis_and_unavailable_comparators(rscript, tmp_path):
    samples, config, gate = inputs(tmp_path)
    out = tmp_path / 'results'
    result = run(rscript, samples, config, gate, out)
    assert result.returncode == 0, result.stderr
    with (out / 'gi_by_cancer_type.tsv').open() as f:
        groups = list(csv.DictReader(f, delimiter='\t'))
    assert any(r['group_type'] == 'project' and r['group'] == 'TCGA-SARC' and int(r['n']) == 100 for r in groups)
    with (out / 'gi_comparators.tsv').open() as f:
        comparators = {r['comparator']:r for r in csv.DictReader(f,delimiter='\t')}
    assert comparators['aneuploidy_score']['status'] == 'column unavailable'
    with (out / 'gi_category_robustness.tsv').open() as f:
        robustness = list(csv.DictReader(f,delimiter='\t'))
    assert int(robustness[0]['n_changed']) == 0
    assert any(r['setting'] == 'ANY_AVAILABLE_SETTING' and int(r['n_changed']) == 0 for r in robustness)
    with (out / 'gi_by_genotype.tsv').open() as f:
        genotypes = list(csv.DictReader(f, delimiter='\t'))
    assert any(r['gene'] == 'TP53' and r['annotation_type'] == 'copy_number' and r['status'] == 'unavailable' for r in genotypes)
    assert 'Uterine LMS was not identifiable' in (out / 'analysis_notes.md').read_text()
    with (out / 'gi_cox_status.tsv').open() as f:
        statuses = list(csv.DictReader(f,delimiter='\t'))
    assert any(r['cohort'] == 'SARC' and r['model'] == 'log1p' and r['status'] == 'ok' for r in statuses)
    assert (out / 'gi_km_sarc_os.pdf').exists()
    provenance = json.loads((out / 'analysis_provenance.json').read_text())
    assert provenance['sample_sha256'] == sha(samples)
    assert provenance['config_sha256'] == sha(config)
