#!/usr/bin/env python3
"""Remove only files owned by the GI report workflow before recomputation."""
import argparse
from pathlib import Path


OWNED = ("gi_tcga_samples.tsv", "gi_tcga_samples.parquet", "sanity_gate.passed", "sanity_gate.json", "gi_by_cancer_type.tsv",
         "gi_by_project.pdf", "gi_by_sarc_histology.pdf", "gi_vs_purity.pdf", "gi_vs_ploidy.pdf",
         "gi_comparators.tsv", "gi_category_robustness.tsv", "gi_category_transitions.tsv",
         "gi_by_genotype.tsv", "gi_cox_models.tsv", "gi_cox_status.tsv", "gi_km_sarc_pfi.pdf",
         "gi_km_sarc_os.pdf", "analysis_notes.md", "analysis_provenance.json", "run_methods.md")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("outdir", type=Path)
    args = p.parse_args()
    for name in OWNED:
        (args.outdir / name).unlink(missing_ok=True)


if __name__ == "__main__":
    main()
