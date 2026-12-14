# Frozen TCGA GI regression fixtures

These are 20 open-access GDC Masked Copy Number Segment files (SNP6,
`*.nocnv_grch38.seg.v2.txt`). They are public tumour profiles; no controlled
data were requested. `manifest.json` records the source file UUID, original
filename, patient/sample/aliquot mapping, GDC metadata, MD5, SHA-256 and size.
GDC's status endpoint reported Data Release 46.0 on verification. Each file's
access status, metadata and MD5/size were checked against the GDC API, and the
aliquot in every segment row was checked against the associated GDC metadata.

Selection was outcome-independent: among the existing CancerPhylogeny pilot's
sample-level selected masked files for primary-tumour sample code `01` that had
local data, take the first 20 in sample-barcode lexical order, one per patient.
This subset is a convenience set, not a representative TCGA cohort or a
selection under the full-workflow replicate rule. The segment bytes have not
been changed. Original source URLs are `https://api.gdc.cancer.gov/data/<file_id>`.

`expected.json` was computed by `refresh_expected.py` using the shared GI
implementation, the workflow's primary settings and pinned GRCh38 mask; its
parameters, mask checksum and generating core checksum are recorded alongside
the results. The test validates source integrity and reruns the shared code.
These are **regression expectations, not independently verified truth**: they
cannot establish correctness of the implementation or calibrate clinical
cutoffs. The 20 samples are not subject to the SARC cohort sanity gate and must
not be presented as reference distributions or outcome findings.

After an intentional and reviewed change to the primary definition, inspect
changes before accepting a new baseline:

```bash
PYTHONPATH=src python tests/fixtures/tcga_gi/refresh_expected.py
PYTHONPATH=src python -m pytest tests/test_tcga_gi_regression.py
```

The bundled data are a narrow exception to the repository's general no-data
policy for this explicit regression-test requirement; preserve their source and
terms when redistributing.
