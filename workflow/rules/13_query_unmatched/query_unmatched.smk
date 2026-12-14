# Rule 13: query-unmatched high-CFD targets of ISO1-discovered guides.
# Include after Rule 07 and the existing BL54591 Liftoff rule.

rule report_query_unmatched_targets:
    input:
        sites=rules.map_pam_orthology.output.target_sites,
        liftoff=rules.liftoff_bl54591_annotation.output.gff3
    output:
        sites=f"results/13_query_unmatched/{config['ref_name']}_{config['query_name']}/high_cfd_query_unmatched_sites.tsv.gz",
        genes=f"results/13_query_unmatched/{config['ref_name']}_{config['query_name']}/gene_summary.tsv",
        shortlist=f"results/13_query_unmatched/{config['ref_name']}_{config['query_name']}/top_genes.tsv",
        summary=f"results/13_query_unmatched/{config['ref_name']}_{config['query_name']}/summary.txt",
        source_summary=f"results/13_query_unmatched/{config['ref_name']}_{config['query_name']}/source_summary.tsv",
        sites_by_source=f"results/13_query_unmatched/{config['ref_name']}_{config['query_name']}/sites_by_source.tsv.gz",
        gene_summary_assigned=f"results/13_query_unmatched/{config['ref_name']}_{config['query_name']}/gene_summary_assigned.tsv",
        top_genes_assigned=f"results/13_query_unmatched/{config['ref_name']}_{config['query_name']}/top_genes_assigned.tsv",
        gene_summary_unresolved=f"results/13_query_unmatched/{config['ref_name']}_{config['query_name']}/gene_summary_unresolved.tsv",
        top_genes_unresolved=f"results/13_query_unmatched/{config['ref_name']}_{config['query_name']}/top_genes_unresolved.tsv"
    params:
        ref_name=config['ref_name'],
        query_name=config['query_name'],
        min_cfd=config.get('rule13', {}).get('min_cfd', 0.8),
        max_dist=config.get('rule13', {}).get('max_gene_distance', 5000),
        top_n=config.get('rule13', {}).get('top_genes', 20)
    log:
        f"logs/13_query_unmatched/{config['ref_name']}_{config['query_name']}.log"
    threads: 1
    container:
        'workflow/containers/images/12_candidate_validation.sif'  # Python standard library only
    shell:
        r"""
        set -euo pipefail
        mkdir -p logs/13_query_unmatched
        python3 workflow/scripts/report_query_unmatched.py \
          --sites {input.sites:q} --genes-gff3 {input.liftoff:q} \
          --split-sources --ref-name {params.ref_name:q} \
          --query-name {params.query_name:q} --min-cfd {params.min_cfd} \
          --max-gene-distance {params.max_dist} --top-genes {params.top_n} \
          --out-sites {output.sites:q} --out-genes {output.genes:q} \
          --out-shortlist {output.shortlist:q} --out-summary {output.summary:q} \
          > {log:q} 2>&1
        """
