# Rule 13 follow-up: inspect unmatched BL54591 targets near dpp, Antp and fru

This is **an add-on to Rule 13**, not a replacement for the existing Rule 13 gene summary.

Purpose: recover the **homologous ISO1 sequence** at each high-CFD (`>=0.8`) BL54591 `query_unmatched` alignment within 5 kb of the selected BL54591 Liftoff genes. This is the inverse of the Rule 12 guide-loss case study. The guides were **originally designed in ISO1**; these are NOT BL54591-specific discovered guides.

It extracts gene bodies + 5-kb flanks in **genomic forward orientation**, from ISO1 canonical GTF and BL54591 gene_summary coordinates (originally from Liftoff). It aligns the **ISO1 genomic window (query)** to the **BL54591 genomic window (reference)** with `minimap2 -ax asm5 --secondary=no`. It uses SAM CIGAR to project each **23-bp BL54591 target interval** to homologous ISO1 bases. Supplementary segments are supported individually; targets in segment gaps/ambiguous alignments remain unresolved. Alignments on the reverse genomic strand are not automatically projected. PAM columns mean bases opposite the three BL54591 PAM positions, not necessarily a functional ISO1 PAM.

## Install

Extract from the pipeline root and add this **additional include** after the original Rule 13 include in `workflow/Snakefile`:

```python
include: "rules/13_query_unmatched/validate_selected_genes.smk"
```

Requires the same `12_candidate_validation.sif` used in Rule 12, containing `python3`, `pysam`, `minimap2`, and `samtools`. No new image build.

```bash
snakemake -s workflow/Snakefile --cores 2 --use-singularity \
  results/13_query_unmatched/selected_genes/summary.txt
```

## Outputs

For each of `dpp`, `Antp`, `fru`:

- `results/13_query_unmatched/selected_genes/{gene}/local_alignments.txt`: human-readable BL54591 vs ISO1 alignments.
- `results/13_query_unmatched/selected_genes/{gene}/homologous_targets.tsv`: evidence, sequences, PAM columns, mismatch/indel counts, status.
- `results/13_query_unmatched/selected_genes/{gene}/summary.txt`: status totals.
- `results/13_query_unmatched/selected_genes/{gene}/BL54591_to_ISO1.sam`: audit trail.

Combined `results/13_query_unmatched/selected_genes/summary.txt`.

**Limitations:** This is evidence of positional noncorrespondence *under the existing Rule 07 matching criteria*, not proof of a new sequence. The CFD shown is the already-computed BL54591 score, not a score calculated for the projected ISO1 sequence. Repeats may cause ambiguous gap placement. Genes overlapping within 5 kb may share some hit records. No full pipeline data was available here to execute end-to-end.
