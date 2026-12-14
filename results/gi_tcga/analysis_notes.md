# GI analysis notes

- All results are exploratory associations in an observational cohort; no cut-points are tuned to outcomes.
- TCGA sarcomas are almost all malignant; this assesses prognosis within malignancy and cannot calibrate a benign/malignant cut-off.
- Uterine LMS was not identifiable from supplied UCS/UCEC histology annotations.
- Cox models use complete cases; SARC models adjust for age, histology and purity, with Efron ties. Kaplan-Meier curves are unadjusted.
- Cox and Kaplan-Meier minima: 20 patients and 10 events. Quartile models are unavailable when boundaries are tied or any quartile empty.
- Gene status is accepted only when provided; an absent mutation or gene-level CN annotation is explicitly unavailable, never interpreted as wild type. Columns named GENE_mutation and GENE_cn are treated separately; GENE or GENE_status is unspecified.

Sample SHA-256: 7f2867cdf3a3c3e5345b8604697f321cb7f15bf01f5289b3385807cf7926d30c
Config SHA-256: adf7a8ec9f3daea6f8e88a5f2a57fffd72762247539e928c0d9f61043d7a9a28
