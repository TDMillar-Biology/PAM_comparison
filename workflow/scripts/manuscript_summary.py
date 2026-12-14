"""Manuscript counts from the Rule 07 guide summary and Rule 08 synteny tables."""
import argparse
import pandas as pd

parser = argparse.ArgumentParser()
for name in ['guides', 'completeness', 'enrichment', 'thresholds', 'ref', 'out']:
    parser.add_argument('--' + name, required=True)
args = parser.parse_args()

# Rule 07 stores the maximum query CFD among qualifying design-source partners.
df = pd.read_csv(args.guides, sep='\t', usecols=[
    'design_source_CFD_ref', 'corresponding_source_CFD_query',
    'n_ref', 'n_ref_unmatched', 'n_qry', 'n_qry_unmatched', 'max_unmatched_qry_CFD'])
sources = pd.read_csv(args.completeness, sep='\t', index_col='population')
source = sources.loc[args.ref + '_design_sources']
audit = pd.read_csv(args.enrichment, sep='\t', dtype={'threshold': str})
unmatched = audit[audit['query_class'] == 'unmatched'].set_index(['threshold', 'unit'])

# A. How many guides have a corresponding target? A zero score is still detected.
total = len(df)
detected = df['corresponding_source_CFD_query'].notna()
n_detected = detected.sum()
assigned = source['assigned']
if source['total'] != total or source['missing_source'] or assigned < n_detected:
    raise ValueError('Check Rule 07/08 guide totals and missing design sources.')
if not df['design_source_CFD_ref'].eq(1).all():
    raise ValueError('Expected a reference CFD of 1 for every design source.')

rows = []
def report(panel, metric, count, denominator, population):
    pct = 100 * count / denominator if denominator else None
    rows.append([panel, metric, count, denominator, population, pct])

report('A', 'source_assigned', assigned, total, 'all_guides')
report('A', 'source_unresolved', source['unresolved'], total, 'all_guides')
report('A', 'corresponding_detected', n_detected, total, 'all_guides')
report('A', 'assigned_without_counterpart', assigned - n_detected, total, 'all_guides')
report('A', 'no_counterpart', (~detected).sum(), total, 'all_guides')
report('A', 'no_query_alignment', (df['n_qry'] == 0).sum(), total, 'all_guides')
report('A', 'corresponding_detected', n_detected, assigned, 'assigned_guides')
report('A', 'assigned_without_counterpart', assigned - n_detected, assigned, 'assigned_guides')

# B. Among detected counterparts, how many have unchanged or reduced CFD?
delta_cfd = df.loc[detected, 'corresponding_source_CFD_query'] - df.loc[detected, 'design_source_CFD_ref']
report('B', 'unchanged', (delta_cfd == 0).sum(), n_detected, 'detected_guides')
report('B', 'decreased', (delta_cfd < 0).sum(), n_detected, 'detected_guides')
report('B', 'increased', (delta_cfd > 0).sum(), n_detected, 'detected_guides')

# How many dropped by at least 0.5? Include exactly -0.5. Repeat for each cutoff.
for cutoff in [0.1, 0.25, 0.5, 0.9, 1.0]:
    count = (delta_cfd <= -cutoff).sum()
    report('B', f'drop_at_least_{cutoff}', count, n_detected, 'detected_guides')

# C. How many query alignments lack a qualifying partner?
n_unmatched = df['n_qry_unmatched'].sum()
report('C', 'unmatched_hits', n_unmatched, df['n_qry'].sum(), 'all_query_hits')

# How many of those hits pass each CFD threshold? Which have assigned sources?
if unmatched.loc[('all', 'hits'), 'total'] != n_unmatched:
    raise ValueError('Rule 07 and Rule 08 disagree on unmatched hits.')
if unmatched.loc[('0.8', 'guides'), 'total'] != (df['max_unmatched_qry_CFD'] >= 0.8).sum():
    raise ValueError('Rule 07 and Rule 08 disagree on high-CFD unmatched guides.')
for threshold, row in unmatched.xs('hits', level='unit').iterrows():
    report('C', 'hits_' + threshold, row['total'], n_unmatched, 'all_unmatched_hits')
    for status in ['assigned', 'unresolved']:
        report('C', status + '_hits_' + threshold, row['source_' + status],
               row['total'], 'unmatched_hits_' + threshold)

# How many distinct guides contribute high-scoring unmatched hits?
guides = unmatched.loc[('0.8', 'guides')]
report('C', 'guides_with_unmatched_CFD_ge_0.8', guides['total'], total, 'all_guides')
report('C', 'assigned_guides_with_unmatched_CFD_ge_0.8', guides['source_assigned'],
       assigned, 'assigned_guides')

# C. Across all retained alignments, how often do the two genomes differ in hit count?
changed = df['n_ref'] != df['n_qry']
any_unmatched = (df['n_ref_unmatched'] > 0) | (df['n_qry_unmatched'] > 0)
report('C', 'unmatched_in_either_genome', any_unmatched.sum(), total, 'all_guides')
report('C', 'equal_counts_with_unmatched_hit', (~changed & any_unmatched).sum(), total, 'all_guides')

# Does the count difference persist when we require a minimum CFD in both genomes?
# Rule 08 keeps the same guide denominator, including guides with zero qualifying hits.
thresholds = pd.read_csv(args.thresholds, sep='\t', index_col='threshold')
baseline = thresholds.loc['all']
if (baseline['unequal'] != changed.sum() or baseline['ref_sites'] != df['n_ref'].sum()
        or baseline['qry_sites'] != df['n_qry'].sum()):
    raise ValueError('Rule 07 and Rule 08 disagree on baseline counts.')
for cutoff, row in thresholds.iterrows():
    more = row['query_enriched']
    fewer = row['query_depleted']
    if row['total_guides'] != total or row['equal'] + row['unequal'] != total or more + fewer != row['unequal']:
        raise ValueError(f'Inconsistent count totals at {cutoff}')
    report('C', f'equal_hits_{cutoff}', row['equal'], total, 'all_guides')
    report('C', f'more_query_hits_{cutoff}', more, total, 'all_guides')
    report('C', f'fewer_query_hits_{cutoff}', fewer, total, 'all_guides')
    report('C', f'different_hit_count_{cutoff}', row['unequal'], total, 'all_guides')
    if cutoff != 'all':
        # Were these unequal counts already unequal without a cutoff?
        persistent = row['persistent_unequal_from_baseline']
        new = row['newly_unequal_from_baseline']
        if persistent + new != row['unequal']:
            raise ValueError(f'Inconsistent baseline transitions at {cutoff}')
        report('C', f'already_unequal_{cutoff}', persistent, row['unequal'], f'unequal_guides_{cutoff}')
        report('C', f'newly_unequal_{cutoff}', new, row['unequal'], f'unequal_guides_{cutoff}')

# B+C. Among guides with a detected design-source counterpart, which outcomes overlap?
# Use all retained hits, including CFD = 0. Missing counterparts are excluded here.
different = changed.loc[detected]
lower = delta_cfd < 0
same = delta_cfd == 0
if (delta_cfd > 0).any():
    raise ValueError('Unexpected positive delta CFD. Check the four-way partition.')

# These four groups are mutually exclusive.
report('B+C', 'decreased_CFD_only', (lower & ~different).sum(), n_detected, 'detected_guides')
report('B+C', 'decreased_CFD_and_different_count', (lower & different).sum(), n_detected, 'detected_guides')
report('B+C', 'unchanged_CFD_and_different_count', (same & different).sum(), n_detected, 'detected_guides')
report('B+C', 'unchanged_CFD_and_equal_count', (same & ~different).sum(), n_detected, 'detected_guides')

# How many distinct guides showed either change? The OR counts each guide once.
either = lower | different
report('B+C', 'decreased_CFD_or_different_count', either.sum(), n_detected, 'detected_guides')
report('B+C', 'different_count', different.sum(), n_detected, 'detected_guides')
report('B+C', 'different_count', (same & different).sum(), same.sum(), 'unchanged_CFD_guides')
report('B+C', 'unchanged_CFD', (same & different).sum(), changed.sum(), 'all_count_changed_guides')

summary = pd.DataFrame(rows, columns=['panel', 'metric', 'count', 'denominator', 'population', 'percent'])
summary[['count', 'denominator']] = summary[['count', 'denominator']].astype('int64')
summary.to_csv(args.out, sep='\t', index=False, float_format='%.6f', na_rep='NA')
