# workflow/rules/14_figures/figures.smk

rule manuscript_summary:
    input:
        guides=rules.map_pam_orthology.output.guide_summary,
        completeness=rules.cfd_threshold_sensitivity.output.synteny_completeness,
        enrichment=rules.cfd_threshold_sensitivity.output.synteny_enrichment,
        thresholds=rules.cfd_threshold_sensitivity.output.summary,
        analysis="workflow/scripts/manuscript_summary.py"
    output:
        table=f"results/14_figures/{config['ref_name']}_{config['query_name']}/manuscript_summary.tsv"
    params:
        ref=config["ref_name"]
    resources:
        mem_mb=2048
    container:
        "workflow/containers/images/python_analysis.sif"
    shell:
        """
        python3 {input.analysis:q} --thresholds {input.thresholds:q} --guides {input.guides:q} --ref {params.ref:q}           --completeness {input.completeness:q} --enrichment {input.enrichment:q}           --out {output.table:q}
        """
