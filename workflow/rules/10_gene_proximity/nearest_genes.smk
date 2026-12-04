# Nearest-gene reporting, kept separate from the memory-intensive synteny mapper.

wildcard_constraints:
    gene_assembly = f"{config['ref_name']}|{config['query_name']}",
    gene_status = "unmatched|unresolved"


# (1a) Prepare native reference gene intervals.
rule prepare_ref_gene_bed:
    input:
        annotation = rules.filter_canonical_reference_gtf.output.gtf
    output:
        bed = f"results/10_gene_proximity/genes/{config['ref_name']}.bed"
    log:
        f"results/10_gene_proximity/logs/genes_{config['ref_name']}.log"
    threads: 1
    resources:
        mem_mb = 1024
    shell:
        """
        mkdir -p results/10_gene_proximity/logs
        python3 workflow/scripts/prepare_gene_intervals.py \
            --input {input.annotation:q} \
            --output {output.bed:q} \
            > {log:q} 2>&1
        """


# (1b) Prepare lifted query gene intervals.
rule prepare_query_gene_bed:
    input:
        annotation = rules.liftoff_bl54591_annotation.output.gff3
    output:
        bed = f"results/10_gene_proximity/genes/{config['query_name']}.bed"
    log:
        f"results/10_gene_proximity/logs/genes_{config['query_name']}.log"
    threads: 1
    resources:
        mem_mb = 1024
    shell:
        """
        mkdir -p results/10_gene_proximity/logs
        python3 workflow/scripts/prepare_gene_intervals.py \
            --input {input.annotation:q} \
            --output {output.bed:q} \
            > {log:q} 2>&1
        """


# (2) Extract four BED7 files in ONE sequential pass through 25M records.
rule extract_gene_proximity_sites:
    input:
        sites = rules.map_pam_orthology.output.target_sites
    output:
        beds = expand(
            "results/10_gene_proximity/sites/{gene_assembly}.{gene_status}.bed",
            gene_assembly=[config["ref_name"], config["query_name"]],
            gene_status=["unmatched", "unresolved"],
        )
    params:
        folder = "results/10_gene_proximity/sites",
        ref = config["ref_name"],
        query = config["query_name"]
    log:
        "results/10_gene_proximity/logs/extract_sites.log"
    threads: 1
    resources:
        mem_mb = 2048
    shell:
        """
        set -euo pipefail
        mkdir -p {params.folder:q} results/10_gene_proximity/logs

        python3 workflow/scripts/extract_gene_proximity_sites.py \
            --input {input.sites:q} \
            --output-dir {params.folder:q} \
            --reference {params.ref:q} \
            --query {params.query:q} \
            > {log:q} 2>&1

        for assembly in {params.ref:q} {params.query:q}; do
          for status in unmatched unresolved; do
            LC_ALL=C sort -T {params.folder:q} -k1,1 -k2,2n -k3,3n -k4,4 \
              "{params.folder}/$assembly.$status.unsorted.bed" \
              > "{params.folder}/$assembly.$status.bed"
            rm "{params.folder}/$assembly.$status.unsorted.bed"
          done
        done
        """


# (3) One bedtools job for each assembly/status pair.
rule find_nearest_gene:
    input:
        sites = "results/10_gene_proximity/sites/{gene_assembly}.{gene_status}.bed",
        genes = "results/10_gene_proximity/genes/{gene_assembly}.bed"
    output:
        closest = "results/10_gene_proximity/closest/{gene_assembly}.{gene_status}.tsv"
    log:
        "results/10_gene_proximity/logs/closest_{gene_assembly}_{gene_status}.log"
    container:
        "workflow/containers/images/02_preprocessing.sif"
    threads: 1
    resources:
        mem_mb = 2048
    shell:
        """
        mkdir -p results/10_gene_proximity/closest results/10_gene_proximity/logs
        bedtools closest -a {input.sites:q} -b {input.genes:q} -d -t first \
            > {output.closest:q} 2> {log:q}
        """


# (4) Primary unmatched and separate secondary unresolved gene tables.
rule report_nearest_genes:
    input:
        ref = f"results/10_gene_proximity/closest/{config['ref_name']}.{{gene_status}}.tsv",
        query = f"results/10_gene_proximity/closest/{config['query_name']}.{{gene_status}}.tsv"
    output:
        table = "results/10_gene_proximity/{gene_status}_nearest_genes.tsv",
        extended = "results/10_gene_proximity/{gene_status}_nearest_genes_extended.tsv",
        counts = "results/10_gene_proximity/{gene_status}_nearest_genes_counts.tsv"
    params:
        ref = config["ref_name"],
        query = config["query_name"],
        distance = config.get("gene_proximity_max_distance", 5000)
    log:
        "results/10_gene_proximity/logs/report_{gene_status}.log"
    threads: 1
    resources:
        mem_mb = 1024
    shell:
        """
        python3 workflow/scripts/report_nearest_genes.py \
            --inputs {input.ref:q} {input.query:q} \
            --strains {params.ref:q} {params.query:q} \
            --status {wildcards.gene_status:q} \
            --max-distance {params.distance} \
            --table {output.table:q} \
            --extended {output.extended:q} \
            --stats {output.counts:q} \
            > {log:q} 2>&1
        """