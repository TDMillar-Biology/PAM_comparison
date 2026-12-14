# Rule 12 extension — fru and vg

This package reuses the same extraction and guide-projection logic as the completed Ubx validation, but parameterizes the gene. It **does not modify the existing Ubx rules or files**.

## Install

Extract into the PAM_snakemake repository root, preserving `workflow/...` paths, then add to `workflow/Snakefile` **after** upstream rule definitions:

```python
include: "rules/12_candidate_validation/candidate_genes.smk"
```

This adds three readable rules: `export_candidate_gene`, `align_candidate_gene`, and `project_candidate_gene`.

## Container prerequisites

`01_scaffolding.sif` must have `samtools` and `clustalo`. If not, use an image containing these programs for the appropriate rule. The projection uses plain Python 3.

## Run

```bash
snakemake -s workflow/Snakefile --cores 4 --use-singularity -n \
  results/12_candidate_validation/fru/fru_local_alignments.txt \
  results/12_candidate_validation/vg/vg_local_alignments.txt

snakemake -s workflow/Snakefile --cores 4 --use-singularity \
  results/12_candidate_validation/fru/fru_local_alignments.txt \
  results/12_candidate_validation/vg/vg_local_alignments.txt
```

Expected guide counts are fixed from the existing candidate screen: `fru=124`, `vg=9`. Counts are checked strictly. Outputs include the text report, a detailed TSV, a projection summary, original guides, gene BED intervals, and per-guide local FASTA pairs. The full-gene Clustal alignment is input to the projection.

**Coordinate/orientation checks:** GTF/Liftoff provides each gene interval; extraction reverse-complements negative-strand genes. Projection confirms the ungapped alignment equals the exported gene FASTAs and verifies each discovery guide matches its ISO1 locus in one orientation. The projected query sequence may include indels; do not interpret `not 23nt` as necessarily a disrupted PAM.

**Important:** This is the ISO1-derived guide analysis near fru and vg, *not* reciprocal BL54591 guide discovery. We have not calculated CFD here.

The report names omit the guide count to make the rule generic: `fru_local_alignments.txt` and `vg_local_alignments.txt` (same content format as `Ubx_30_local_alignments.txt`).
