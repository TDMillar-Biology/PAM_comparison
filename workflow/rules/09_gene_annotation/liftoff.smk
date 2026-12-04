# Import the Liftoff approach from dlpd_rna/workflow/rules/00_annotation.smk.
# Source ISO1 annotation is GTF; Liftoff produces a target-assembly GFF3.
# Restrict annotation features to six canonical chromosome sequences.

rule filter_canonical_reference_gtf:
    input:
        gtf = config["reference_gtf"],
        reference = rules.prepare_canonical_reference.output.fasta
    output:
        gtf = "results/09_gene_annotation/ISO1_r6.58.canonical.filtered.gtf"
    params:
        chromosomes = ",".join(str(x) for x in config["main_chromosomes"])
    log:
        "logs/09_gene_annotation/filter_canonical_reference_gtf.log"
    shell:
        r"""
        set -euo pipefail
        mkdir -p results/09_gene_annotation logs/09_gene_annotation
        awk -F '\t' -v allowed='{params.chromosomes}' '
            BEGIN {{
                OFS="\t"; n=split(allowed, names, ",");
                for (i=1; i<=n; i++) keep[names[i]]=1;
            }}
            /^#/ {{ print; next }}
            ($1 in keep) && $3 ~ /^(gene|transcript|exon|CDS|5UTR|3UTR|start_codon|stop_codon)$/ {{ print }}
        ' {input.gtf:q} > {output.gtf:q}
        test -s {output.gtf:q}
        awk -F '\t' '$3=="gene" {{n++}} END {{if (n==0) exit 1; print "Retained",n,"gene features"}}' \
            {output.gtf:q} > {log:q}
        """

rule liftoff_bl54591_annotation:
    input:
        target_fasta = rules.extract_main_scaffolds.output.main_fasta,
        ref_fasta = rules.prepare_canonical_reference.output.fasta,
        ref_gtf = rules.filter_canonical_reference_gtf.output.gtf
    output:
        gff3 = f"results/09_gene_annotation/{config['query_name']}.liftoff.gff3",
        unmapped = f"results/09_gene_annotation/{config['query_name']}.liftoff.unmapped.txt"
    params:
        tempdir = f"results/09_gene_annotation/liftoff_tmp_{config['query_name']}",
        sequence_coverage = config.get("liftoff_sequence_coverage", 0.95)
    log:
        f"logs/09_gene_annotation/liftoff_{config['query_name']}.log"
    threads: 8
    resources:
        mem_mb = 16000,
        runtime = 180
    container:
        "workflow/containers/images/09_liftoff.sif"
    shell:
        r"""
        set -euo pipefail
        mkdir -p results/09_gene_annotation logs/09_gene_annotation
        liftoff \
            -g {input.ref_gtf:q} \
            -o {output.gff3:q} \
            -u {output.unmapped:q} \
            -dir {params.tempdir:q} \
            -sc {params.sequence_coverage} \
            -p {threads} \
            {input.target_fasta:q} \
            {input.ref_fasta:q} \
            > {log:q} 2>&1
        test -s {output.gff3:q}
        """
