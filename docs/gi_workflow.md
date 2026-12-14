# TCGA GI workflow: current implementation and prerequisites

This is a research workflow. The primary and ASCAT2 manifests are locked to GDC release 46.0, clinical inputs are checksum-pinned, and a 20-sample regression fixture is included. Dataset acquisition and the full run must complete before the outputs can be treated as a reference. The clinical WES adapter is standalone because no WES CNV pipeline was found in this workspace.

## Open GDC primary segment acquisition

From the repository root, using Python 3.10 or later and network access:

```sh
python workflow/scripts/gdc_segments.py fetch --manifest workflow/manifests/gdc_masked_primary.release46.json --output-dir data/gi/segments
```

The checked-in lock selects only TCGA open-access `Masked Copy Number Segment` DNAcopy Affymetrix SNP6 `*.nocnv_grch38.seg.v2.txt` records, and requires an unambiguous single case, sample and aliquot. It excludes files with ambiguous metadata, normal or non-primary samples. Per patient it picks the lexicographically smallest sample barcode, then aliquot barcode, then GDC file UUID, before examining outcomes. The resulting JSON records source, release when provided, query and eligible counts, selected identifiers, sizes and GDC MD5s. To query a new release, run `python workflow/scripts/gdc_segments.py lock --output NEW_FILE`; it refuses to overwrite an existing lock. Fetch revalidates access/type and size/MD5 and uses UUID-based paths. Retry the lock if GDC changes the query count mid-pagination. This is a pinned file manifest, not proof that every TCGA sample is represented; exclusions need explicit audit.

Download the matched open ASCAT2 files with the same helper:

```sh
python workflow/scripts/gdc_segments.py fetch --manifest workflow/manifests/gdc_ascat2.release46.json --output-dir data/gi/segments
python workflow/scripts/fetch_gi_annotations.py
```

The ASCAT lock requires the same sample and vial, preferring the same aliquot; it records the match. Segment files are stored as `<file_id>.seg.tsv` in `raw_dir` and are verified against the locked MD5 and size. The ASCAT parser checks that `Copy_Number` equals `Major_Copy_Number` + `Minor_Copy_Number`; ASCAT has no comparable probe column, so its grid uses no probe filter. This is a methodological difference, not a passing 10-probe filter. The TCGA-CDR, SARC, ABSOLUTE, aneuploidy and gene-level CN files are fetched using the pinned annotation source lock. The public `mc3.v0.2.8.PUBLIC.maf.gz` must be present at the configured path and match its pinned SHA-256. The cBioPortal fallback is not implemented and is not assumed to have uniform genome builds.

## Inputs, execution and gate

`workflow/config/gi.json` is a JSON configuration and pre-specifies the primary setting and sensitivity grid. It pins the checked-in GRCh38 mask SHA-256. GDC coordinates are converted from 1-based inclusive to BED 0-based half-open; BED and all segments must have the same build. Some GDC neighbours share one endpoint: the shared base is assigned to the earlier segment and the correction is flagged; larger overlaps fail. Filtering uses original segment size/probe count before masking and merging. FGA is the fraction of covered, retained, unmasked autosomal segment bases called altered, excluding the probe gaps; it is not the fraction of the whole reference genome. With merging on, consecutive same-state retained segments merge across inter-probe gaps; intervening neutral or excluded unmasked segments break a run. Missing purity, ploidy or ASCAT yields empty sensitivity cells, not zero. Other invalid or empty primary inputs fail.

The workflow harmonizes the pinned annotations and then adds gene statuses. CDR is matched by patient; SARC histology and aneuploidy use a unique primary sample identifier; ABSOLUTE prefers the exact aliquot then a unique sample-vial match. Source aliquots and match methods are retained. MC3 mutations require PASS, a prespecified protein-altering consequence, and the same sample-vial; absence of a call is missing because coverage is unknown. Gene CN retains the thresholded GISTIC state. Recognized SARC labels are `SS`, `DDLPS`, `LMS`, `UPS`, `MFS`, `MPNST`; unknown histology remains missing. UCS/UCEC uterine LMS was not identifiable from the clinical sources.

After providing the inputs, install the package in the analysis environment and run `snakemake -c 1`. The observed direct dependency versions are listed in `workflow/environment.yml`; this is not a fully solved, validated or locked environment and transitive dependencies/platforms are not pinned. The local tests used Python 3.13.9, R 4.5.2 with the listed R packages, and Snakemake 9.23.1 in a separate environment. Before reproducible deployment, solve and lock the environment and validate it end to end. Set `GI_CONFIG=/path/to/config.json` to select a separately versioned config. The workflow computes staged rows and a provenance record first. It then runs the pre-specified SARC sanity gate, which requires a minimum of three samples each for SS, DDLPS, LMS, UPS and MFS, with SS median strictly less than all four; sufficiently sampled MPNST must also exceed SS. Failure blocks promotion. The promotion script verifies hashes of the exact config and staged data against the successful gate. Do not use staged rows as results. Deleting or changing inputs requires rerunning the workflow and gate.

## Limitations before reporting

PFI and OS outcome models are pre-specified in `methods.md` and run only after the sanity gate; none have been run on TCGA in this workflow yet. Cut-off optimization is not permitted. TCGA sarcomas are overwhelmingly malignant, so eventual outcome work would examine prognosis within malignancy; it cannot calibrate benign/malignant discrimination. The Croce array-CGH cut-offs are transferred to SNP6 as exploratory benchmarks, not validated diagnostic thresholds.
