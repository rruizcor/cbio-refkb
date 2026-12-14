# GI analysis notes

- All results are exploratory associations in an observational cohort; no cut-points are tuned to outcomes.
- TCGA sarcomas are almost all malignant; this assesses prognosis within malignancy and cannot calibrate a benign/malignant cut-off.
- Uterine LMS was not identifiable from supplied UCS/UCEC histology annotations.
- Cox models use complete cases; SARC models adjust for age, histology and purity, with Efron ties. Kaplan-Meier curves are unadjusted.
- Cox and Kaplan-Meier minima: 20 patients and 10 events. Quartile models are unavailable when boundaries are tied or any quartile empty.
- Gene status is accepted only when provided; an absent mutation or gene-level CN annotation is explicitly unavailable, never interpreted as wild type. Columns named GENE_mutation and GENE_cn are treated separately; GENE or GENE_status is unspecified.

Sample SHA-256: 01d4201c2e59de08bfc75d57a9d2f0ba4570573aa4083f675f7d382ca87524c1
Config SHA-256: afdfc23a6cb6470d7a124b53c8c780c582f89ee8e2957821f7ff76cccf4deaf9
