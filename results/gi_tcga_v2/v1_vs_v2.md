# GI v1 vs v2 (whole-arm / whole-chromosome rule, docs/gi_arm_rule.md)

10489 samples, identical sample set. Primary setting (log2 +/-0.25, merge on, >= 10 probes); v2 adds the arm rule at 0.90.

- Samples whose GI changed: 7521 of 10489; any increase: 0 (the rule can only remove events).
- Samples changing category (<10, 10-<35, >=35): 1177 of 10489 (11.2%).
- Median GI, all samples: 94.2 -> 64.0.

| Group | n | Median GI v1 | Median GI v2 | >= 10 v1 | >= 10 v2 | >= 35 v1 | >= 35 v2 | Category changed |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| SARC histology DDLPS | 59 | 1860.5 | 1720.9 | 97% | 97% | 95% | 95% | 0 |
| SARC histology LMS | 100 | 252.5 | 195.2 | 98% | 97% | 92% | 86% | 6 |
| SARC histology MFS | 24 | 1035.2 | 732.6 | 96% | 96% | 92% | 92% | 0 |
| SARC histology MPNST | 9 | 640.8 | 476.2 | 89% | 89% | 78% | 78% | 0 |
| SARC histology SS | 10 | 16.0 | 9.1 | 60% | 40% | 30% | 10% | 4 |
| SARC histology UPS | 50 | 927.1 | 690.8 | 98% | 96% | 92% | 90% | 1 |
| project TCGA-ACC | 90 | 215.1 | 104.3 | 93% | 92% | 86% | 69% | 16 |
| project TCGA-BLCA | 412 | 204.8 | 155.5 | 95% | 94% | 83% | 81% | 13 |
| project TCGA-BRCA | 1096 | 201.7 | 153.0 | 92% | 89% | 80% | 75% | 97 |
| project TCGA-CESC | 295 | 93.1 | 60.1 | 96% | 94% | 83% | 72% | 37 |
| project TCGA-CHOL | 36 | 96.9 | 62.5 | 92% | 92% | 86% | 75% | 4 |
| project TCGA-COAD | 452 | 85.3 | 49.8 | 90% | 87% | 72% | 62% | 59 |
| project TCGA-DLBC | 48 | 54.5 | 48.5 | 81% | 81% | 62% | 56% | 3 |
| project TCGA-ESCA | 184 | 320.9 | 241.6 | 98% | 98% | 93% | 92% | 2 |
| project TCGA-GBM | 596 | 148.4 | 83.0 | 96% | 95% | 89% | 78% | 70 |
| project TCGA-HNSC | 522 | 99.8 | 76.1 | 91% | 90% | 80% | 75% | 27 |
| project TCGA-KICH | 66 | 123.4 | 33.1 | 91% | 86% | 86% | 47% | 29 |
| project TCGA-KIRC | 532 | 28.0 | 16.0 | 79% | 65% | 40% | 23% | 156 |
| project TCGA-KIRP | 290 | 20.2 | 8.2 | 75% | 42% | 32% | 17% | 126 |
| project TCGA-LGG | 515 | 24.0 | 16.0 | 76% | 61% | 38% | 33% | 103 |
| project TCGA-LIHC | 375 | 117.0 | 70.1 | 94% | 93% | 82% | 68% | 58 |
| project TCGA-LUAD | 518 | 115.9 | 93.1 | 92% | 90% | 78% | 73% | 34 |
| project TCGA-LUSC | 503 | 227.3 | 171.5 | 95% | 95% | 89% | 88% | 9 |
| project TCGA-MESO | 87 | 114.3 | 83.8 | 86% | 85% | 72% | 69% | 4 |
| project TCGA-OV | 587 | 780.0 | 597.3 | 99% | 99% | 99% | 98% | 7 |
| project TCGA-PAAD | 184 | 31.1 | 25.6 | 68% | 67% | 49% | 42% | 14 |
| project TCGA-PCPG | 178 | 30.9 | 18.2 | 87% | 63% | 45% | 31% | 64 |
| project TCGA-PRAD | 497 | 77.8 | 70.1 | 78% | 78% | 64% | 63% | 8 |
| project TCGA-READ | 165 | 138.1 | 90.8 | 95% | 94% | 87% | 75% | 21 |
| project TCGA-SARC | 260 | 502.9 | 448.4 | 95% | 93% | 89% | 85% | 11 |
| project TCGA-SKCM | 104 | 139.2 | 89.2 | 95% | 92% | 84% | 76% | 11 |
| project TCGA-STAD | 442 | 153.6 | 120.3 | 88% | 87% | 71% | 68% | 16 |
| project TCGA-TGCT | 150 | 84.5 | 45.8 | 91% | 89% | 73% | 59% | 25 |
| project TCGA-THCA | 505 | 2.0 | 2.0 | 10% | 7% | 3% | 1% | 23 |
| project TCGA-THYM | 124 | 3.0 | 3.0 | 27% | 21% | 12% | 7% | 13 |
| project TCGA-UCEC | 540 | 17.3 | 9.5 | 61% | 50% | 40% | 37% | 70 |
| project TCGA-UCS | 56 | 654.6 | 472.9 | 98% | 98% | 95% | 95% | 0 |
| project TCGA-UVM | 80 | 36.0 | 9.8 | 85% | 49% | 51% | 11% | 47 |

## SARC Cox models, GI terms

| Endpoint | Model | Term | HR (95% CI) v1 | p v1 | HR (95% CI) v2 | p v2 |
| --- | --- | --- | --- | --- | --- | --- |
| OS | categories | gi_term10-<35 | 0.23 (0.03-1.85) | 0.167 | - | - |
| OS | categories | gi_term>=35 | 0.54 (0.09-3.41) | 0.515 | - | - |
| OS | ge10 | gi_termTRUE | 0.40 (0.07-2.20) | 0.294 | 0.51 (0.17-1.52) | 0.228 |
| OS | ge35 | gi_termTRUE | 1.57 (0.51-4.82) | 0.43 | 2.23 (0.81-6.14) | 0.122 |
| OS | log1p | gi_term | 1.24 (1.05-1.47) | 0.0116 | 1.22 (1.04-1.43) | 0.014 |
| OS | quartiles | gi_term2 | 2.16 (1.01-4.60) | 0.0459 | 3.76 (1.63-8.67) | 0.00184 |
| OS | quartiles | gi_term3 | 3.63 (1.63-8.10) | 0.00163 | 5.50 (2.30-13.15) | 0.000123 |
| OS | quartiles | gi_term4 | 3.33 (1.49-7.48) | 0.0035 | 4.58 (1.93-10.88) | 0.000576 |
| PFI | categories | gi_term10-<35 | 2.43 (0.26-22.54) | 0.434 | 1.06 (0.30-3.80) | 0.93 |
| PFI | categories | gi_term>=35 | 3.51 (0.40-30.41) | 0.255 | 1.52 (0.48-4.81) | 0.477 |
| PFI | ge10 | gi_termTRUE | 3.10 (0.37-26.02) | 0.297 | 1.38 (0.45-4.21) | 0.568 |
| PFI | ge35 | gi_termTRUE | 1.65 (0.70-3.89) | 0.255 | 1.46 (0.73-2.90) | 0.282 |
| PFI | log1p | gi_term | 1.15 (1.00-1.33) | 0.0436 | 1.13 (0.99-1.28) | 0.0635 |
| PFI | quartiles | gi_term2 | 1.44 (0.85-2.44) | 0.172 | 1.66 (0.97-2.86) | 0.0644 |
| PFI | quartiles | gi_term3 | 1.74 (0.97-3.14) | 0.065 | 2.20 (1.22-3.97) | 0.00905 |
| PFI | quartiles | gi_term4 | 1.87 (1.00-3.49) | 0.0498 | 1.90 (1.03-3.52) | 0.0414 |
