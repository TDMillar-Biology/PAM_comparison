# Reporting-only candidate validation. Inputs are EXISTING files, not rules.* references.
# Run with --allowed-rules audit_candidate_gene_pams to isolate this stage.
CANDIDATE_DIR = 'results/11_candidate_gene_audit'
CANDIDATE_SITES = f"results/07_summary/{config['ref_name']}_{config['query_name']}/target_sites.tsv.gz"
CANDIDATE_NEAREST = 'results/10_gene_proximity/unmatched_nearest_genes_extended.tsv'

rule audit_candidate_gene_pams:
    input:
        nearest = CANDIDATE_NEAREST,
        sites = CANDIDATE_SITES
    output:
        guides = CANDIDATE_DIR + '/candidate_guides.tsv',
        selected = CANDIDATE_DIR + '/selected_gene_sites.tsv',
        alignments = CANDIDATE_DIR + '/all_target_alignments.tsv',
        counts = CANDIDATE_DIR + '/audit_counts.tsv'
    params:
        outdir = CANDIDATE_DIR,
        reference = config['ref_name'],
        query = config['query_name']
    log:
        CANDIDATE_DIR + '/audit.log'
    threads: 1
    resources:
        mem_mb = 2048
    shell:
        """
        mkdir -p {params.outdir:q}
        python3 workflow/scripts/audit_candidate_genes.py \
            --nearest {input.nearest:q} --sites {input.sites:q} \
            --outdir {params.outdir:q} \
            --reference {params.reference:q} --query {params.query:q} \
            > {log:q} 2>&1
        """
