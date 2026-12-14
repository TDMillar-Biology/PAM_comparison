# Rule 13 — BL54591 query-unmatched high-CFD targets

This rule works **only on previously detected Bowtie/CFD alignments** in Rule 07 `target_sites.tsv.gz`. It does not discover BL54591-derived guides, remap reads, re-score CFD, or infer new insertions.

**Selection:** `assembly == config['query_name']`, `site_class == query_unmatched`, `CFD >= 0.8` (configurable). `query_unmatched` is an alignment with a resolved syntenic block but no qualifying ISO1 alignment partner under Rule 07. Other unmatched relationships and unresolved synteny are deliberately not conflated. This is NOT a strict assertion that the genomic site is absent in ISO1. The original `protospacerID` identifies an ISO1-discovered guide.

**Gene proximity:** BL54591 Liftoff GFF3 gene features. The `ref_chr`, `ref_start`, and `ref_end` columns for BL54591 site rows refer to the BL54591 alignment coordinates despite the generic `ref_` prefix. Gene overlap is distance 0; default proximity is 5 kb. GFF3 1-based starts are converted to 0-based BED coordinates. `high_cfd_query_unmatched_sites.tsv.gz` shows the **nearest** gene (and number of genes in proximity). `gene_summary.tsv` counts each alignment against **every** nearby gene; these counts should not be summed across genes. It also reports distinct guides and distinct genomic hit intervals.

**Install:** from the project root, extract the archive, then add to `workflow/Snakefile`, after the Liftoff include and the existing Rule 07:

```python
include: "rules/13_query_unmatched/query_unmatched.smk"
```

The Snakemake rule references the existing `rules.liftoff_bl54591_annotation.output.gff3` and `rules.map_pam_orthology.output.target_sites`; confirm these names remain unchanged locally. Container `12_candidate_validation.sif` is reused and requires only Python stdlib.

**Run:**

```bash
snakemake -s workflow/Snakefile --cores 2 --use-singularity \
  results/13_query_unmatched/ISO1_release6_BL54591/summary.txt
```

Optional `config/config.yaml` overrides:

```yaml
rule13:
  min_cfd: 0.8
  max_gene_distance: 5000
  top_genes: 20
```

**Outputs:**
- `high_cfd_query_unmatched_sites.tsv.gz`: every qualifying alignment, original guide and source coordinates, query target sequence, CFD, and nearest gene fields.
- `gene_summary.tsv`: gene-ranked association table with counts and representative guide/alignment.
- `top_genes.tsv`: top 20 genes by number of distinct ISO1 guide IDs with qualifying BL54591 sites, convenient for manual review.
- `summary.txt`: threshold, counts, and limitations.

A high-CFD hit is a predicted candidate; `query_unmatched` is defined by Rule 07 positional criteria, not proof that a target arose de novo. Related PAMs may share underlying genomic loci, and multiple guides may hit the same interval.
