"""Synthetic joins and integrity checks for clinical annotation harmonization."""
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

import pytest
openpyxl = pytest.importorskip('openpyxl')
ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / 'workflow/scripts/harmonize_gi_annotations.R'


def checksum(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


@pytest.fixture(scope='module')
def rscript():
    exe=shutil.which('Rscript')
    if not exe: pytest.skip('Rscript unavailable')
    result=subprocess.run([exe,'-e','stopifnot(all(vapply(c("readxl","jsonlite","digest"),requireNamespace,logical(1),quietly=TRUE)))'],capture_output=True)
    if result.returncode: pytest.skip('R dependencies unavailable')
    return exe


def tab(path, rows):
    with path.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerows(rows)


def create(tmp_path):
    ids=['TCGA-AA-0001','TCGA-AA-0002','TCGA-AA-0003']
    files=[{'patient':p,'sample':p+'-01A','aliquot':p+'-01A-01D-ABCD-01','project':'TCGA-SARC','access':'open','data_type':'Masked Copy Number Segment'} for p in ids]
    manifest=tmp_path/'manifest.json'; manifest.write_text(json.dumps({'files':files}))
    cdr=tmp_path/'cdr.xlsx'; workbook=openpyxl.Workbook(); sheet=workbook.active; sheet.title='TCGA-CDR'
    sheet.append(['bcr_patient_barcode','type','age_at_initial_pathologic_diagnosis','OS','OS.time','PFI','PFI.time','DFI','DFI.time','DSS','DSS.time'])
    for p in ids: sheet.append([p,'SARC',60,1,100,0,80,None,None,1,100])
    workbook.save(cdr)
    sarc=tmp_path/'sarc.tsv'; tab(sarc,[['PATIENT_ID','SAMPLE_ID','ONCOTREE_CODE'],*[ [p,p+'-01',v] for p,v in zip(ids,['SYNS','DDLS','MFH']) ]])
    absolute=tmp_path/'absolute.tsv';tab(absolute,[['sample','purity','ploidy','call status'],[files[0]['aliquot'],.8,2,'called'],[ids[1]+'-01A-02D-ABCD-01',.7,3,'called'],[ids[2]+'-01A-02D-ABCD-01',.4,4,'called'],[ids[2]+'-01A-03D-ABCD-01',.5,4,'called']])
    aneup=tmp_path/'aneup.tsv'; tab(aneup,[['Sample','Type','Aneuploidy Score'],*[ [p+'-01','SARC',2] for p in ids ]])
    return manifest,{'cdr':cdr,'sarc':sarc,'absolute':absolute,'aneuploidy':aneup}


def run(exe,manifest,sources,out,prov, bad_hash=False):
    args=[exe,str(SCRIPT),'--manifest',str(manifest),'--output',str(out),'--provenance',str(prov)]
    for k,p in sources.items(): args += ['--'+k,str(p),'--'+k+'-sha256', ('0'*64 if bad_hash and k=='cdr' else checksum(p))]
    return subprocess.run(args,capture_output=True,text=True)


def test_match_policy_and_ambiguous_purity(rscript,tmp_path):
    manifest,sources=create(tmp_path);out=tmp_path/'out.tsv';prov=tmp_path/'prov.json'
    result=run(rscript,manifest,sources,out,prov)
    assert result.returncode==0,result.stderr
    with out.open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
    assert [r['histology'] for r in rows]==['SS','DDLPS','UPS']
    assert [r['purity_match'] for r in rows]==['exact_aliquot','unique_sample_vial','ambiguous_sample_vial']
    assert rows[2]['purity']=='' and rows[2]['ploidy']==''
    assert rows[1]['absolute_aliquot'] != json.loads(manifest.read_text())['files'][1]['aliquot']
    p=json.loads(prov.read_text()); assert p['counts']['ambiguous_vial_unmatched']==1
    assert p['output_sha256']==checksum(out)


def test_source_hash_and_duplicate_histology_fail_closed(rscript,tmp_path):
    manifest,sources=create(tmp_path);out=tmp_path/'out.tsv';prov=tmp_path/'prov.json'
    assert run(rscript,manifest,sources,out,prov,bad_hash=True).returncode != 0
    assert not out.exists()
    with sources['sarc'].open('a') as f:f.write('TCGA-AA-0001\tTCGA-AA-0001-01\tSYNS\n')
    result=run(rscript,manifest,sources,out,prov)
    assert result.returncode != 0 and 'Ambiguous duplicate SARC sample' in result.stderr
    assert not out.exists()
