# Rule 08 mismatch table

Apply after the December 14 Rule 08 synteny patch. Extract at the project root. Replaces workflow/scripts/cfd_threshold_sensitivity.py and workflow/rules/08_cfd_sensitivity/sensitivity.smk. Adds test/test_rule08_mismatches.py. Existing Rule 07 target_sites.tsv.gz must include wt, sg and pam. Temporary files now include those three plain-text columns.

    snakemake -s workflow/Snakefile --cores 1 --use-singularity results/08_cfd_sensitivity/ISO1_release6_BL54591/mismatch_table.tsv --allowed-rules cfd_threshold_sensitivity

Each row counts BL54591 alignment records by CFD cutoff, query synteny status and ISO1 design-source status. Matched includes alternative partners. The all category pools matched, unmatched and unresolved hits. Thresholds are cumulative. mm0 through mm3 and mm_gt3 count differences between the two oriented 20-mers in wt and sg. non_GG_hits is an overlapping count for the PAM dinucleotide, excluded from the mismatch calculation. mm0_pct uses total_hits for that row. NA marks empty groups. Every row is checked against the corresponding enrichment count. Use the all threshold first because CFD itself depends on mismatches. A perfect sequence match cannot establish positional homology.

Run python3 test/test_rule08_mismatches.py for a synthetic check.
