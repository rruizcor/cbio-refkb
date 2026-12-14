# Locked public GI annotation inputs

`workflow/config/annotation_sources.lock.json` records exact URLs, filenames,
open access status and SHA-256 digests for five inputs:

| Name | Source | Intended use |
| --- | --- | --- |
| `tcga_cdr` | GDC `TCGA-CDR-SupplementalTableS1.xlsx` | OS, PFI, DFI and DSS endpoints |
| `sarc_histology` | cBioPortal SARC PanCanAtlas `data_clinical_sample.txt`, pinned to a datahub commit | SARC subtype calls |
| `absolute_purity_ploidy` | GDC `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` | ABSOLUTE purity and ploidy |
| `aneuploidy` | GDC `PANCAN_ArmCallsAndAneuploidyScore_092817.txt` | Arm-level aneuploidy comparator |
| `gene_copy_number` | GDC `all_thresholded.by_genes_whitelisted.tsv` | Thresholded gene-level CN |

From the repository root, download the five files to the git-ignored
`data/gi/source` directory:

```bash
python workflow/scripts/fetch_gi_annotations.py
```

Use `--out PATH` for another directory. The helper reads the frozen lock,
accepts only its explicitly allowlisted public URLs, streams each file to
a temporary file, verifies its SHA-256 and atomically replaces the destination.
A cached file is reused only if its digest matches. A failure returns a nonzero
status and leaves any existing destination untouched; already verified earlier
files may remain in the directory. Do not treat a partially populated directory
as complete. The SARC URL resolves the file's LFS content at the specified
datahub commit, rather than an LFS pointer.

This helper acquires inputs; the workflow joins them with the public MC3 MAF
and selected segments. Source versions, endpoint definitions, sample and
aliquot mapping, missingness and the prespecified SARC sanity gate remain part
of the full workflow's validation.
