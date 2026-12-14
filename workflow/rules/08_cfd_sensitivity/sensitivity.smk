# Standalone analysis of existing Rule 07 target-site data.
# Does not modify the mapper, and retains the same guide denominator at every CFD threshold.
rule cfd_threshold_sensitivity:
    input:
        sites = rules.map_pam_orthology.output.target_sites
    output:
        summary = f"results/08_cfd_sensitivity/{config['ref_name']}_{config['query_name']}/threshold_summary.tsv",
        synteny_completeness = f"results/08_cfd_sensitivity/{config['ref_name']}_{config['query_name']}/synteny_completeness.tsv",
        synteny_enrichment = f"results/08_cfd_sensitivity/{config['ref_name']}_{config['query_name']}/synteny_enrichment.tsv",
        mismatch_table = f"results/08_cfd_sensitivity/{config['ref_name']}_{config['query_name']}/mismatch_table.tsv",
        guide_counts = f"results/08_cfd_sensitivity/{config['ref_name']}_{config['query_name']}/guide_counts.tsv.gz"
    params:
        ref = config['ref_name'],
        qry = config['query_name'],
        thresholds = config.get('cfd_sensitivity_thresholds', [0.2, 0.5, 0.8])
    log:
        f"logs/08_cfd_sensitivity/{config['ref_name']}_{config['query_name']}.log"
    container:
        "workflow/containers/images/python_analysis.sif"
    threads: 1
    resources:
        mem_mb = 1024,
        runtime = 120
    shell:
        """
        python3 workflow/scripts/cfd_threshold_sensitivity.py \
            --sites {input.sites:q} \
            --ref {params.ref:q} \
            --query {params.qry:q} \
            --thresholds {params.thresholds} \
            --summary {output.summary:q} \
            --guide-counts {output.guide_counts:q} \
            --synteny-completeness {output.synteny_completeness:q} \
            --synteny-enrichment {output.synteny_enrichment:q} \
            --mismatch-table {output.mismatch_table:q} \
            --sort-memory 256M \
            > {log:q} 2>&1
        """
