# Rule 08 synteny audit and Rule 14 figures

For the December 14 archive. Extract from the pipeline root. This replaces workflow/Snakefile, workflow/rules/08_cfd_sensitivity/sensitivity.smk and workflow/scripts/cfd_threshold_sensitivity.py. Back these up first if locally edited. It adds workflow/rules/14_figures/figures.smk and test/test_source_synteny.py. The old 08_figures rules file is ignored. Previous figures and logs stay in place. New figures and logs go under results/14_figures and logs/14_figures. Rule 14 keeps the existing plots.

Run only the updated step with an existing Rule 07 target_sites.tsv.gz from this workflow.

    snakemake -s workflow/Snakefile --cores 1 --use-singularity results/08_cfd_sensitivity/ISO1_release6_BL54591/synteny_enrichment.tsv --allowed-rules cfd_threshold_sensitivity

Omit the allowed-rules option for normal dependency resolution. The default target also requests both audits. No container rebuild is needed. Allow space in temporary storage for two readable TSVs plus GNU sort scratch. The script honors TMPDIR inside the container. It reads the compressed input once. Standalone callers can omit both audit flags to use just the original three input columns.

## Reading the tables

- synteny_completeness.tsv counts each distinct retained guide once in the design_sources row, including guides with no observed design source in missing_source. The two all_alignments rows count each retained alignment on its own genome. Neither denominator represents every genomic NGG motif.
- synteny_enrichment.tsv groups BL54591 rows by Rule 07 synteny_status. For the recalled estimate, use threshold=all, query_class=unmatched, unit=hits. Compare against matched and all with the same threshold and unit. Also inspect threshold=0.8 for high-CFD hits. No gene proximity restriction is applied. This table reports rates, not formal enrichment tests.
- hits counts alignment rows. guides counts each protospacerID once within each category. A guide may contribute to several categories, but only once to all. Source status is determined before applying CFD thresholds.
- Both percentages use 100 × unresolved / (assigned + unresolved) and report NA for zero denominators. Missing design-source records are reported separately and excluded from percentages. Duplicate design-source rows cause an error to prevent silently choosing a source.
- The original threshold_summary.tsv and guide_counts.tsv.gz retain their definitions. No observations are filtered out of those outputs by the audit.

## Manuscript wording

We classified a site as lacking an unambiguous syntenic block assignment when its alignment midpoint overlapped zero or at least two indexed syntenic intervals. A chromosome absent from the interval index contributed zero hits. Possible explanations include structural variation, repetitive or duplicated sequence, alignment gaps, and block boundaries. The available output pools these cases. We separately recorded guides for which the retained alignment table contained no ISO1 design-source record.

An unresolved ISO1 design source can limit correspondence analysis. For a guide with multiple hits, its design source can differ from the ISO1 homolog of a BL54591 hit. An association alone cannot establish why individual hits were unmatched or demonstrate sequence gain.

## Test

    python3 test/test_source_synteny.py

This uses synthetic data and GNU sort. No project results are included.
