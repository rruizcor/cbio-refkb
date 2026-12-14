"""Synthetic checks for coverage-conservative genotype harmonization."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

SCRIPT = Path(__file__).resolve().parents[1] / 'workflow/scripts/annotate_gi_genotypes.py'


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()


def tab(path, rows):
    with path.open('w',newline='') as f: csv.writer(f,delimiter='\t').writerows(rows)


def create(tmp):
    samples=['TCGA-AA-0001-01A','TCGA-AA-0002-01A']
    manifest=tmp/'manifest.json'; manifest.write_text(json.dumps({'files':[{'sample':s,'patient':s[:12],'project':'TCGA-SARC','access':'open','data_type':'Masked Copy Number Segment'} for s in samples]}))
    annotation=tmp/'annotations.tsv';tab(annotation,[['sample','patient','project'],*[ [s,s[:12],'TCGA-SARC'] for s in samples ]])
    maf=tmp/'maf.tsv';tab(maf,[['Hugo_Symbol','Tumor_Sample_Barcode','Variant_Classification','FILTER'],['TP53',samples[0]+'-02D-ABCD-01','Missense_Mutation','PASS'],['RB1',samples[0]+'-02D-ABCD-01','Silent','PASS'],['PTEN',samples[1]+'-02D-ABCD-01','Nonsense_Mutation','FAIL'],['TP53','TCGA-AA-0002-01B-01D-ABCD-01','Nonsense_Mutation','PASS']])
    cn=tmp/'cn.tsv'; tab(cn,[['Gene Symbol','Locus ID','Cytoband',samples[0]+'-02D-ABCD-01',samples[1]+'-01D-ABCD-01'],['TP53','1','17p','-2','0'],['PTEN','2','10q','1','']])
    return {'manifest':manifest,'annotations':annotation,'maf':maf,'gene-cn':cn}


def run(inputs,tmp,invalid=False):
    cmd=[sys.executable,str(SCRIPT),'--output',str(tmp/'out.tsv'),'--provenance',str(tmp/'out.json')]
    for name,path in inputs.items(): cmd += ['--'+name,str(path),'--'+name+'-sha256','0'*64 if invalid and name=='maf' else sha(path)]
    return subprocess.run(cmd,capture_output=True,text=True)


def test_join_unknowns_and_thresholded_calls(tmp_path):
    inputs=create(tmp_path);r=run(inputs,tmp_path);assert r.returncode==0,r.stderr
    with (tmp_path/'out.tsv').open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
    assert rows[0]['TP53_mutation']=='PASS_protein_altering'
    assert rows[0]['RB1_mutation']=='' and rows[1]['TP53_mutation']==''
    assert rows[0]['TP53_cn']=='-2' and rows[1]['TP53_cn']=='0'
    assert rows[1]['PTEN_cn']==''
    assert rows[0]['mutation_source_aliquots'].startswith(rows[0]['sample'])
    assert json.loads((tmp_path/'out.json').read_text())['output_sha256']==sha(tmp_path/'out.tsv')


def test_bad_checksum_or_conflicting_duplicate_cn_stops(tmp_path):
    inputs=create(tmp_path); assert run(inputs,tmp_path,invalid=True).returncode != 0
    assert not (tmp_path/'out.tsv').exists()
    cn=inputs['gene-cn']; cn.write_text(cn.read_text()+'TP53\t1\t17p\t2\t0\n')
    r=run(inputs,tmp_path); assert r.returncode != 0 and 'Conflicting gene CN' in r.stderr
    assert not (tmp_path/'out.tsv').exists()
