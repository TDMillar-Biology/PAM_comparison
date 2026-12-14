# Rule 13 source-stratified gene reports

Extract at the PAM_snakemake project root. This replaces workflow/scripts/report_query_unmatched.py and workflow/rules/13_query_unmatched/query_unmatched.smk. The analysis stays in the existing script. The test is optional.

    snakemake -s workflow/Snakefile --cores 1 --use-singularity results/13_query_unmatched/ISO1_release6_BL54591/source_summary.tsv --allowed-rules report_query_unmatched_targets

Use this targeted invocation with the existing Rule 07 site table and Rule 09 annotation. The ordinary workflow can resolve upstream dependencies if the allowed-rules restriction is removed. No container rebuild is needed.

The original four combined reports are regenerated. Six additional files appear beside them.

- source_summary.tsv counts hits and distinct guides before gene proximity filtering, plus hits near genes and distinct annotated genes.
- sites_by_source.tsv.gz appends source_status to the combined site table. The nearest gene is only one annotation. Use the gene summaries for overlapping genes.
- gene_summary_assigned.tsv and top_genes_assigned.tsv rank hits from guides with an unambiguous reference design-source block.
- gene_summary_unresolved.tsv and top_genes_unresolved.tsv rank hits from guides whose reference design source lacks an unambiguous block.

The report scans Rule 07 twice, keeping only qualifying query rows and their guide IDs in memory. Source status comes from the reference design_source row for that protospacerID, regardless of the reference CFD. Block zero is valid. Missing source records stay in the combined table and summary as missing and are excluded from both rankings. Duplicate source records stop the report.

Each ranking orders genes by distinct guides, hit rows and maximum CFD (descending), then gene ID. One hit may count toward several genes. The default gene window is 5 kb and the default query cutoff is CFD >= 0.8. In this dataset expect 4196 assigned hits, 17850 unresolved and zero missing. These counts are checks, not hardcoded filters. An assigned source does not establish positional homology at an alternative hit.

The existing validate_selected_genes.smk still reads combined inputs. This patch does not rerun minimap2 during reporting. Later requests for selected-gene validation may trigger a rerun because the combined reports were regenerated. Local alignment results are in results/13_query_unmatched/selected_genes/{gene}/local_alignments.txt and homologous_targets.tsv.

Run python3 test/test_rule13_sources.py for a synthetic test.
