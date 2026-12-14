# workflow/rules/06_cfd_scores/score.smk

rule compute_cfd_ref:
    input:
        sam = rules.bowtie_align_ref.output.sam,
        ref = rules.prepare_canonical_reference.output.fasta,
        mismatch_scores = config["cfd"]["mismatch_scores"],
        pam_scores = config["cfd"]["pam_scores"]
    output:
        cfd = f"results/06_cfd_scores/{config['ref_name']}_raw_cfd.csv"
    log:
        f"logs/06_cfd_scores/compute_cfd_{config['ref_name']}.log"
    container:
        "workflow/containers/images/python_analysis.sif"
    threads: config.get("threads", 16)
    resources:
        mem_mb = 16000,
        runtime = 60
    shell:
        """
        python3 workflow/scripts/compute_CFD.py \
            --sam {input.sam} \
            --fasta {input.ref} \
            --out {output.cfd} \
            --mismatch-scores {input.mismatch_scores} \
            --pam-scores {input.pam_scores} \
            --threads {threads} > {log} 2>&1
        """

rule compute_cfd_qry:
    input:
        sam = rules.bowtie_align_qry.output.sam,
        ref = rules.extract_main_scaffolds.output.main_fasta,
        mismatch_scores = config["cfd"]["mismatch_scores"],
        pam_scores = config["cfd"]["pam_scores"]
    output:
        cfd = f"results/06_cfd_scores/{config['query_name']}_raw_cfd.csv"
    log:
        f"logs/06_cfd_scores/compute_cfd_{config['query_name']}.log"
    container:
        "workflow/containers/images/python_analysis.sif"
    threads: config.get("threads", 16)
    resources:
        mem_mb = 16000,
        runtime = 60
    shell:
        """
        python3 workflow/scripts/compute_CFD.py \
            --sam {input.sam} \
            --fasta {input.ref} \
            --out {output.cfd} \
            --mismatch-scores {input.mismatch_scores} \
            --pam-scores {input.pam_scores} \
            --threads {threads} > {log} 2>&1
        """

rule filter_differential_suppression:
    input:
        ref = rules.compute_cfd_ref.output.cfd,
        qry = rules.compute_cfd_qry.output.cfd,
        differential = rules.compare_suppressed_pams.output.diff
    output:
        ref = f"results/06_cfd_scores/{config['ref_name']}_filtered_cfd.csv",
        qry = f"results/06_cfd_scores/{config['query_name']}_filtered_cfd.csv"
    log:
        "logs/06_cfd_scores/filter_differential_suppression.log"
    container:
        "workflow/containers/images/python_analysis.sif"
    threads: 1
    resources:
        mem_mb = 2048
    shell:
        """
        python3 workflow/scripts/filter_differential_suppression.py \
            --ref {input.ref:q} \
            --qry {input.qry:q} \
            --differential {input.differential:q} \
            --ref-out {output.ref:q} \
            --qry-out {output.qry:q} \
            > {log:q} 2>&1
        """