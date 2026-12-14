# Rule 12 — gene-context rescue of ISO1-derived guides absent from BL54591.
# Single source of truth for Ubx, fru and vg. Include after reference, Liftoff,
# assembly and discovery rules. Do not include legacy ubx_mega/ubx_projection.

VALIDATION_GENES = {
    "Ubx": {"fbgn": "FBgn0003944", "n": 30},
    "fru": {"fbgn": "FBgn0004652", "n": 124},
    "vg":  {"fbgn": "FBgn0003975", "n": 9},
}

wildcard_constraints:
    gene="Ubx|fru|vg"

rule export_candidate_gene:
    input:
        ref_fasta=rules.prepare_canonical_reference.output.fasta,
        query_fasta=rules.extract_main_scaffolds.output.main_fasta,
        ref_gtf=rules.filter_canonical_reference_gtf.output.gtf,
        liftoff=rules.liftoff_bl54591_annotation.output.gff3,
        candidates="results/08_cfd_sensitivity/ISO1_release6_BL54591/candidate_gene_portability.tsv",
        discovery="results/03_pam_discovery/ISO1_release6.masked.euchromatic.PAMs.fa"
    output:
        ref="results/12_candidate_validation/{gene}/{gene}_ISO1.fasta",
        query="results/12_candidate_validation/{gene}/{gene}_BL54591.fasta",
        combined="results/12_candidate_validation/{gene}/{gene}_ISO1_BL54591_for_MEGA.fasta",
        ref_bed="results/12_candidate_validation/{gene}/{gene}_ISO1.bed",
        query_bed="results/12_candidate_validation/{gene}/{gene}_BL54591.bed",
        intervals="results/12_candidate_validation/{gene}/{gene}_intervals.tsv",
        guides="results/12_candidate_validation/{gene}/{gene}_original_guides.fasta",
        guides_bed="results/12_candidate_validation/{gene}/{gene}_original_guides.bed"
    params:
        fbgn=lambda wc: VALIDATION_GENES[wc.gene]["fbgn"],
        n=lambda wc: VALIDATION_GENES[wc.gene]["n"],
        outdir=lambda wc: f"results/12_candidate_validation/{wc.gene}"
    log:
        "logs/12_candidate_validation/export_{gene}.log"
    threads: 1
    container:
        "workflow/containers/images/12_candidate_validation.sif"
    shell:
        r"""
        set -euo pipefail
        mkdir -p logs/12_candidate_validation {params.outdir:q}
        python3 workflow/scripts/export_candidate_gene.py \
          --ref-fasta {input.ref_fasta:q} --query-fasta {input.query_fasta:q} \
          --ref-gtf {input.ref_gtf:q} --liftoff {input.liftoff:q} \
          --candidate-tsv {input.candidates:q} --discovery-fasta {input.discovery:q} \
          --gene-id {params.fbgn:q} --gene-name {wildcards.gene:q} \
          --expected-guides {params.n} --outdir {params.outdir:q} \
          > {log:q} 2>&1
        """

rule align_candidate_gene:
    input:
        ref=rules.export_candidate_gene.output.ref,
        query=rules.export_candidate_gene.output.query
    output:
        sam="results/12_candidate_validation/{gene}/{gene}_alignment.sam"
    threads: 2
    log:
        "logs/12_candidate_validation/align_{gene}.log"
    container:
        "workflow/containers/images/12_candidate_validation.sif"
    shell:
        r"""
        set -euo pipefail
        mkdir -p logs/12_candidate_validation
        minimap2 -ax asm5 --secondary=no -t {threads} {input.ref:q} {input.query:q} \
          2> {log:q} > {output.sam:q}
        test -s {output.sam:q}
        """

rule recover_candidate_guides:
    input:
        sam=rules.align_candidate_gene.output.sam,
        ref=rules.export_candidate_gene.output.ref,
        query=rules.export_candidate_gene.output.query,
        ref_bed=rules.export_candidate_gene.output.ref_bed,
        query_bed=rules.export_candidate_gene.output.query_bed,
        guides=rules.export_candidate_gene.output.guides,
        guides_bed=rules.export_candidate_gene.output.guides_bed,
        candidates="results/08_cfd_sensitivity/ISO1_release6_BL54591/candidate_gene_portability.tsv"
    output:
        report="results/12_candidate_validation/{gene}/{gene}_local_alignments.txt",
        tsv="results/12_candidate_validation/{gene}/{gene}_homologous_targets.tsv",
        summary="results/12_candidate_validation/{gene}/{gene}_projection_summary.txt"
    params:
        n=lambda wc: VALIDATION_GENES[wc.gene]["n"]
    log:
        "logs/12_candidate_validation/recover_{gene}.log"
    threads: 1
    container:
        "workflow/containers/images/12_candidate_validation.sif"
    shell:
        r"""
        set -euo pipefail
        python3 workflow/scripts/recover_guides_from_sam.py \
          --gene-name {wildcards.gene:q} --expected-guides {params.n} \
          --sam {input.sam:q} --ref-fasta {input.ref:q} --query-fasta {input.query:q} \
          --ref-bed {input.ref_bed:q} --query-bed {input.query_bed:q} \
          --guides-fasta {input.guides:q} --guides-bed {input.guides_bed:q} \
          --candidate-tsv {input.candidates:q} \
          --out-report {output.report:q} --out-tsv {output.tsv:q} \
          --out-summary {output.summary:q} > {log:q} 2>&1
        """
