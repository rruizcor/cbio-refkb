# TCGA genomic index: prespecified methods

**Status:** Analysis plan, frozen before fitting any outcome model. The primary
file manifest and selected clinical sources are locked, but cohort GI and
validation outcomes have not yet been produced; this file is not evidence that
the study has run. Exploratory additions must be
labeled and must not change the primary setting after seeing outcomes.

## Inputs and identity

The primary source is open GDC DNAcopy masked SNP6 segments on GRCh38. The
frozen manifest must record the GDC release, UUID, filename, access, size, MD5,
and sample and aliquot identifiers for every file. Select primary tumour sample
code 01, one file per patient: order sample barcode, aliquot barcode and file
UUID lexically; choose the first eligible record. Report all exclusion counts.
Files and sample-to-aliquot assignments require validation against the actual
GDC data. See `docs/gi_source_inventory.md` for candidate resources. Where a
source cannot be verified, do not invent data or substitute zeros.

The locked GDC Data Release 46.0 primary query returned 10,737 eligible files;
the outcome-independent selection retained 10,489 patients across 32 TCGA
projects, including 260 SARC patients. The matched ASCAT2 lock contains 10,177
files, all from the exact selected SNP6 aliquot. These are input counts, not
analysis counts; retain run provenance and the gate report for final counts.

The planned annotations are TCGA-CDR OS, PFI, DSS and DFI, TCGA-SARC histology,
PanCanAtlas ABSOLUTE purity/ploidy and aneuploidy score, public MC3 mutations,
and gene-level CN. Match patient and sample identities explicitly; record source
versions, hashes, mappings and missingness. Wild type cannot be inferred from
absence of a mutation without adequate assay coverage. ASCAT and ABSOLUTE are
separate estimates; report their provenance and any matching uncertainty.
The MC3 annotations retain only PASS protein-altering calls and require an exact
sample-vial match; a missing mutation remains unknown, rather than wild type.
Gene-level CN uses the supplied thresholded GISTIC states and the same vial.
Source aliquots are recorded; status is not a claim of pathogenicity. This
paragraph was added after the interim outcome run to document filters already
implemented before that run; it did not change an outcome model or threshold.

## Primary GI and sensitivity

The core implementation is `src/refkb/genomic_index.py`, imported by the
reference workflow and assay adapters. GI = A²/C, where A is the number of
altered segments and C the number of affected chromosomes; if A and C are both
zero, GI is zero. Primary setting: autosomes, log2 gain >= 0.25 and loss < -0.25,
minimum 10 SNP6 probes per original segment, minimum size 0, mask enabled and
same-state neighbour merging enabled. This selection is fixed independently of
outcomes. Coordinates are converted from one-based inclusive GDC intervals to
zero-based half-open BED coordinates. `workflow/config/gi.json` records the
parameters, including the full sensitivity grid.
When two GDC segments share a single endpoint, that base is assigned to the
earlier segment and the sample receives a QC flag; larger overlaps fail. The
primary source validation found 300 files with at least one such boundary.
After an interim primary outcome run, the implementation was corrected to
retain the original segment length when applying the 1 Mb and 5 Mb sensitivity
filters at those boundaries. The primary minimum size remains zero; the final
run repeats the gate and outcome analysis using the corrected core.
Some ASCAT coordinates use scientific notation; they are interpreted as the
integer represented in the source and flagged because source rounding cannot
be ruled out. Nonintegral coordinates fail validation.

The hg19/GRCh37 and hg38/GRCh38 masks use pinned UCSC gap and cytoband snapshots;
they include gaps, `acen` centromere bands and acrocentric p arms. Arm intervals,
source checksums and mask hashes are under `workflow/resources/`. Match build to
source. Filter size and probe count on the original segment, before clipping;
probe locations are not available for redistributing probe counts after masking.
A mask-split original segment counts once. On a chromosome, consecutive retained
same-state source segments merge across the unmeasured inter-probe space;
neutral or filtered segments break a run. This operational definition can
merge across a large unmeasured gap, so assess its effect in the merge-off grid.
Fraction genome altered is altered divided by covered, retained, unmasked bases,
excluding inter-segment gaps; it is not the fraction of the full reference.

The grid crosses log2, purity-adjusted log2 and absolute CN with merge on/off
and minimum segment sizes of 0, 1 Mb and 5 Mb. Purity adjustment scales each
0.25 magnitude by the expected gain or loss amplitude at purity p relative to
its amplitude at p=1; gain and loss are asymmetric. Flag purity < 0.3. Absolute
CN compares integer ASCAT total CN to Python `round(ploidy)`, including ties to
even; ASCAT's missing SNP6 probe counts mean its probe filter is disabled and
the modes are not directly equivalent. Missing purity, ploidy, ASCAT or callable
coverage gives a missing sensitivity result and a QC flag, never zero.

## Sanity gate and planned analyses

Before releasing sample tables, distributions, comparisons or outcome results,
the primary GI values must pass a subtype sanity gate. Require at least three
samples each in SS, DDLPS, LMS, UPS and MFS; the SS median must be strictly
lower than each of the other four. Compare MPNST as well when at least three
samples are available and report it as underpowered otherwise. This operational
criterion specifies the requested qualitative check; a failure or missing
required subtype stops reporting and is reported as a failed gate. The check is
not tuned on outcome data.

If the gate passes, summarize n, median, quartiles and proportions above the
published 10 and 35 cutoffs by project and SARC subtype. Plot distributions,
purity and ploidy; compare GI with covered-base fraction altered and the
PanCanAtlas aneuploidy score. Report category changes across the grid using
<10, 10–<35 and >=35; unavailable cells remain missing.

For SARC OS and PFI, plan Cox models using log1p(GI), prespecified 10 and 35
indicators separately, and within-SARC quartiles, adjusting for age, histology
and purity where estimable. Use complete cases and report sample and event
counts, uncertainty and model failures; require at least 20 complete cases and
10 events per model and for KM plots. Do not tune thresholds to outcomes.
KM plots are descriptive. Investigate uterine LMS in UCS/UCEC only when a
verifiable histologic identification exists; otherwise explicitly report that
it could not be identified. Describe GI by TP53, RB1, CDKN2A/B, PTEN and NF1
status only where assay coverage and status are established. Other endpoints
and analyses are exploratory.

These TCGA sarcomas are predominantly malignant: associations test prognosis
within malignancy and cannot calibrate benign versus malignant discrimination.
The original published thresholds and cutoffs arose from array-CGH uterine
smooth-muscle tumours ([Croce et al., 2018](https://doi.org/10.1038/modpathol.2017.185))
and are exploratory for SNP6 and sequencing platforms.
