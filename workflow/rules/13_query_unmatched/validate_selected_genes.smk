# Rule 13 follow-up: BL54591 unmatched targets at dpp/Antp/fru -> ISO1 homologs.
# Include AFTER query_unmatched.smk, reference/scaffold and Liftoff rules.
rule validate_query_unmatched_genes:
    input:
        sites=rules.report_query_unmatched_targets.output.sites,
        gene_summary=rules.report_query_unmatched_targets.output.genes,
        iso1_gtf=rules.filter_canonical_reference_gtf.output.gtf,
        iso1_fasta=rules.prepare_canonical_reference.output.fasta,
        bl54591_fasta=rules.extract_main_scaffolds.output.main_fasta
    output:
        summary='results/13_query_unmatched/selected_genes/summary.txt',
        dpp='results/13_query_unmatched/selected_genes/dpp/homologous_targets.tsv',
        antp='results/13_query_unmatched/selected_genes/Antp/homologous_targets.tsv',
        fru='results/13_query_unmatched/selected_genes/fru/homologous_targets.tsv',
        dpp_report='results/13_query_unmatched/selected_genes/dpp/local_alignments.txt',
        antp_report='results/13_query_unmatched/selected_genes/Antp/local_alignments.txt',
        fru_report='results/13_query_unmatched/selected_genes/fru/local_alignments.txt'
    threads: 2
    params:
        flank=5000,
        outdir='results/13_query_unmatched/selected_genes'
    log:
        'logs/13_query_unmatched/selected_genes.log'
    container:
        'workflow/containers/images/12_candidate_validation.sif'
    shell:
        r"""
        set -euo pipefail
        mkdir -p logs/13_query_unmatched
        python3 workflow/scripts/validate_unmatched_genes.py \
          --sites {input.sites:q} --gene-summary {input.gene_summary:q} \
          --iso1-gtf {input.iso1_gtf:q} --iso1-fasta {input.iso1_fasta:q} \
          --bl54591-fasta {input.bl54591_fasta:q} \
          --threads {threads} --flank {params.flank} --outdir {params.outdir:q} \
          > {log:q} 2>&1
        """
