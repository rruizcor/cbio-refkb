"""TCGA GI stage and required SARC sanity gate. See docs/gi_workflow.md."""
import json
import os
from pathlib import Path

GI_CONFIG = os.environ.get("GI_CONFIG", "workflow/config/gi.json")
configfile: GI_CONFIG

OUT = config["output_dir"]
MANIFEST = config["inputs"]["manifest"]
ANNOTATIONS = config["inputs"]["annotations"]
ANNOTATION_PROVENANCE = config["inputs"]["annotation_provenance"]
BASE_ANNOTATIONS = config["inputs"]["base_annotations"]
BASE_ANNOTATION_PROVENANCE = config["inputs"]["base_annotation_provenance"]
MASK = config["inputs"]["mask_bed"]
RAW = config["inputs"]["raw_dir"]
ABS = config["inputs"]["absolute_manifest"]
SOURCES = config["annotation_sources"]
GENOTYPES = config["genotype_sources"]
ANALYSIS_OUTPUTS = [
    "gi_by_cancer_type.tsv", "gi_by_project.pdf", "gi_by_sarc_histology.pdf",
    "gi_vs_purity.pdf", "gi_vs_ploidy.pdf", "gi_comparators.tsv",
    "gi_category_robustness.tsv", "gi_category_transitions.tsv", "gi_by_genotype.tsv",
    "gi_cox_models.tsv", "gi_cox_status.tsv", "gi_km_sarc_pfi.pdf", "gi_km_sarc_os.pdf",
    "analysis_notes.md", "analysis_provenance.json",
]


def segment_files(wildcards):
    paths = []
    for manifest in (MANIFEST, ABS):
        if manifest:
            with open(manifest) as f:
                paths.extend(str(Path(RAW) / (record["file_id"] + ".seg.tsv"))
                             for record in json.load(f)["files"])
    return paths


rule all:
    input:
        f"{OUT}/gi_tcga_samples.tsv",
        f"{OUT}/gi_tcga_samples.parquet",
        f"{OUT}/sanity_gate.passed",
        f"{OUT}/provenance.json",
        f"{OUT}/run_methods.md",
        expand(f"{OUT}/{{name}}", name=ANALYSIS_OUTPUTS)


rule gi_stage:
    input:
        config=GI_CONFIG,
        manifest=MANIFEST,
        annotations=ANNOTATIONS,
        annotation_provenance=ANNOTATION_PROVENANCE,
        mask=MASK,
        absolute=([ABS] if ABS else []),
        segments=segment_files
    output:
        samples=f"{OUT}/staged/gi_tcga_samples.tsv",
        provenance=f"{OUT}/provenance.json"
    params:
        outdir=OUT
    shell:
        "python workflow/scripts/gi_invalidate.py {params.outdir:q}; "
        "python workflow/scripts/gi_samples.py --config {input.config:q} "
        "--output {output.samples:q} --provenance {output.provenance:q}"


rule harmonize_gi_annotations:
    input:
        manifest=MANIFEST,
        cdr=SOURCES["cdr"],
        sarc=SOURCES["sarc"],
        absolute=SOURCES["absolute"],
        aneuploidy=SOURCES["aneuploidy"],
        script="workflow/scripts/harmonize_gi_annotations.R"
    output:
        annotations=BASE_ANNOTATIONS,
        provenance=BASE_ANNOTATION_PROVENANCE
    params:
        cdr_sha=SOURCES["cdr_sha256"],
        sarc_sha=SOURCES["sarc_sha256"],
        absolute_sha=SOURCES["absolute_sha256"],
        aneuploidy_sha=SOURCES["aneuploidy_sha256"]
    shell:
        "Rscript {input.script:q} --manifest {input.manifest:q} --cdr {input.cdr:q} "
        "--sarc {input.sarc:q} --absolute {input.absolute:q} --aneuploidy {input.aneuploidy:q} "
        "--cdr-sha256 {params.cdr_sha:q} --sarc-sha256 {params.sarc_sha:q} "
        "--absolute-sha256 {params.absolute_sha:q} --aneuploidy-sha256 {params.aneuploidy_sha:q} "
        "--output {output.annotations:q} --provenance {output.provenance:q}"


rule annotate_gi_genotypes:
    input:
        manifest=MANIFEST,
        annotations=BASE_ANNOTATIONS,
        base_provenance=BASE_ANNOTATION_PROVENANCE,
        maf=GENOTYPES["maf"],
        gene_cn=GENOTYPES["gene_cn"],
        script="workflow/scripts/annotate_gi_genotypes.py"
    output:
        annotations=ANNOTATIONS,
        provenance=ANNOTATION_PROVENANCE
    params:
        maf_sha=GENOTYPES["maf_sha256"],
        cn_sha=GENOTYPES["gene_cn_sha256"]
    shell:
        "python {input.script:q} --manifest {input.manifest:q} "
        "--manifest-sha256 $(python -c 'import json,sys; print(json.load(open(sys.argv[1]))[\"manifest_sha256\"])' {input.base_provenance:q}) "
        "--annotations {input.annotations:q} --annotations-provenance {input.base_provenance:q} "
        "--annotations-sha256 $(python -c 'import json,sys; print(json.load(open(sys.argv[1]))[\"output_sha256\"])' {input.base_provenance:q}) "
        "--maf {input.maf:q} --maf-sha256 {params.maf_sha:q} --gene-cn {input.gene_cn:q} "
        "--gene-cn-sha256 {params.cn_sha:q} --output {output.annotations:q} --provenance {output.provenance:q}"


rule sarc_sanity_gate:
    input:
        samples=f"{OUT}/staged/gi_tcga_samples.tsv",
        config=GI_CONFIG
    output:
        marker=f"{OUT}/sanity_gate.passed"
    params:
        report=f"{OUT}/sanity_gate.json",
        outdir=OUT
    shell:
        "python workflow/scripts/gi_invalidate.py {params.outdir:q}; "
        "python workflow/scripts/gi_sanity_gate.py --samples {input.samples:q} "
        "--config {input.config:q} --report {params.report:q} && touch {output.marker:q}"


rule publish_samples:
    input:
        staged=f"{OUT}/staged/gi_tcga_samples.tsv",
        marker=f"{OUT}/sanity_gate.passed",
        config=GI_CONFIG
    params:
        gate=f"{OUT}/sanity_gate.json"
    output:
        samples=f"{OUT}/gi_tcga_samples.tsv"
    shell:
        "python workflow/scripts/gi_publish.py --samples {input.staged:q} --gate {params.gate:q} "
        "--config {input.config:q} --output {output.samples:q}"


rule gi_analysis:
    input:
        samples=f"{OUT}/gi_tcga_samples.tsv",
        marker=f"{OUT}/sanity_gate.passed",
        config=GI_CONFIG,
        script="workflow/scripts/gi_analysis.R"
    output:
        expand(f"{OUT}/{{name}}", name=ANALYSIS_OUTPUTS)
    params:
        gate=f"{OUT}/sanity_gate.json",
        outdir=OUT
    shell:
        "Rscript {input.script:q} --samples {input.samples:q} --gate {params.gate:q} "
        "--config {input.config:q} --outdir {params.outdir:q}"


rule gi_run_methods:
    input:
        samples=f"{OUT}/gi_tcga_samples.tsv",
        marker=f"{OUT}/sanity_gate.passed",
        config=GI_CONFIG,
        provenance=f"{OUT}/provenance.json",
        annotations=ANNOTATION_PROVENANCE,
        script="workflow/scripts/gi_run_methods.py"
    output:
        f"{OUT}/run_methods.md"
    params:
        gate=f"{OUT}/sanity_gate.json"
    shell:
        "python {input.script:q} --samples {input.samples:q} --gate {params.gate:q} "
        "--config {input.config:q} --provenance {input.provenance:q} "
        "--annotations-provenance {input.annotations:q} --output {output:q}"


rule gi_parquet:
    input:
        samples=f"{OUT}/gi_tcga_samples.tsv",
        marker=f"{OUT}/sanity_gate.passed",
        config=GI_CONFIG,
        script="workflow/scripts/gi_to_parquet.py"
    output:
        f"{OUT}/gi_tcga_samples.parquet"
    params:
        gate=f"{OUT}/sanity_gate.json"
    shell:
        "python {input.script:q} --samples {input.samples:q} --config {input.config:q} "
        "--gate {params.gate:q} --output {output:q}"
