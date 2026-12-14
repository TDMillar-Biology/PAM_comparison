# Companion summary using existing per-guide CFD threshold counts.
# This is a guide-level portability summary, NOT the paired-site delta-CFD analysis.
rule summarize_cfd_portability:
    input:
        guide_counts = rules.cfd_threshold_sensitivity.output.guide_counts,
        candidate_guides = rules.audit_candidate_gene_pams.output.guides
    output:
        summary = f"results/08_cfd_sensitivity/{config['ref_name']}_{config['query_name']}/query_target_availability.tsv",
        zero_ids = f"results/08_cfd_sensitivity/{config['ref_name']}_{config['query_name']}/no_high_cfd_query_target_ids.txt",
        candidates = f"results/08_cfd_sensitivity/{config['ref_name']}_{config['query_name']}/candidate_gene_portability.tsv"
    params:
        thresholds = config.get('cfd_sensitivity_thresholds', [0.2, 0.5, 0.8])
    log:
        f"logs/08_cfd_sensitivity/{config['ref_name']}_{config['query_name']}_portability.log"
    container:
        "workflow/containers/images/python_analysis.sif"
    threads: 1
    resources:
        mem_mb = 1024,
        runtime = 60
    shell:
        """
        python3 workflow/scripts/summarize_cfd_portability.py \
            --guide-counts {input.guide_counts:q} \
            --candidates {input.candidate_guides:q} \
            --thresholds {params.thresholds} \
            --summary {output.summary:q} \
            --zero-query-ids {output.zero_ids:q} \
            --candidate-table {output.candidates:q} \
            > {log:q} 2>&1
        """
