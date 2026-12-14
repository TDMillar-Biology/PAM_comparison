# Canonical guide-level CFD target availability and candidate-gene join

This adds a reporting-only companion to the existing `cfd_threshold_sensitivity` rule. It reads the existing suppression-filtered wide per-guide counts (`guide_counts.tsv.gz`) and the regenerated Rule 11 `candidate_guides.tsv`. No Bowtie mapping, CFD rescoring, or synteny mapping is necessary.

## Install

Extract the bundle from your PAM_snakemake project root:

```bash
tar xzf cfd_portability_addon.tar.gz
```

Add to `workflow/Snakefile` **after** the existing CFD sensitivity and candidate audit includes:

```python
include: "rules/08_cfd_sensitivity/portability.smk"
```

The new rule is named `summarize_cfd_portability`. The existing CFD sensitivity and candidate audit rules must already be loaded in the Snakefile.

## Run (without rerunning upstream)

```bash
snakemake -s workflow/Snakefile --cores 2 --use-singularity \
  --allowed-rules summarize_cfd_portability -n -p \
  results/08_cfd_sensitivity/ISO1_release6_BL54591/query_target_availability.tsv
```

Remove `-n -p` to run. No upstream rules should appear in the isolated dry run. If upstream files are missing, restore them first.

## Outputs

- `query_target_availability.tsv`: number of guides with >=1 CFD-qualifying hit in each genome, in either and both, zero-query target count and percentage at each threshold. All values share the same `total_guides` denominator.
- `no_high_cfd_query_target_ids.txt`: one PAM ID per line with zero query hits at the **highest configured threshold** (currently 0.8). Guide sequences are not included.
- `candidate_gene_portability.tsv`: joins each current Ubx, vg, fru and ey candidate-guide association to its ISO1/query counts at all thresholds, with original source coordinates and audit class for candidate prioritization.

At 0.8 the expected guide count with no BL54591 qualifying hit is **698,372**, based on the independently run AWK check. The script will reproduce this from the complete per-guide dataset. `CFD >=0.8` is an analytical threshold, not an experimentally validated on/off cutoff.

**Interpretation:** The zero-query result is *guide-level absence of high-scoring detected targets anywhere in BL54591*, not a paired-site delta-CFD score and not necessarily a loss of the intended homologous target. It belongs alongside the existing delta-CFD result, without replacing it. The summary includes all four candidate genes; high-priority source-site cases should subsequently be inspected against the corresponding genome sequence and synteny intervals.

## Test

```bash
python3 -m unittest discover -s test -p test_cfd_portability.py -v
```
