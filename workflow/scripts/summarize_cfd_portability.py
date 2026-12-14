#!/usr/bin/env python3
"""Summarize loss of suprathreshold query targets from existing per-guide counts.

Uses the already filtered guide population. No remapping, re-scoring or synteny.
These are guide-level *target-detection* metrics, not paired-locus delta-CFD.
"""
import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path


def open_table(path):
    return gzip.open(path, 'rt', newline='') if str(path).endswith('.gz') else open(path, newline='')


def label(value):
    return f'{value:g}'


def read_candidates(path):
    with open_table(path) as file:
        reader = csv.DictReader(file, delimiter='\t')
        required = {'gene', 'protospacer_id', 'audit_class'}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f'Candidate table requires {sorted(required)}')
        by_id = {}
        for r in reader:
            if r['gene'] in {'Ubx', 'vg', 'fru', 'ey'}:
                by_id.setdefault(r['protospacer_id'], []).append(r)
        return by_id


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--guide-counts', type=Path, required=True)
    p.add_argument('--candidates', type=Path, required=True)
    p.add_argument('--thresholds', type=float, nargs='+', default=[0.2, 0.5, 0.8])
    p.add_argument('--summary', type=Path, required=True)
    p.add_argument('--zero-query-ids', type=Path, required=True, help='One ID per line at maximum threshold')
    p.add_argument('--candidate-table', type=Path, required=True)
    return p.parse_args()


def main():
    args = parse_args()
    thresholds = sorted(set(args.thresholds))
    if not thresholds or any(not 0 < t <= 1 for t in thresholds):
        raise ValueError('Thresholds must be in (0,1]')
    candidate_lookup = read_candidates(args.candidates)
    for path in (args.summary, args.zero_query_ids, args.candidate_table):
        path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    stats = {label(t): Counter() for t in thresholds}
    highest = label(thresholds[-1])
    high_qry_zero = 0
    matched_candidates = set()

    with open_table(args.guide_counts) as guide_in, open(args.zero_query_ids, 'w') as zero_out, open(args.candidate_table, 'w', newline='') as c_out:
        reader = csv.DictReader(guide_in, delimiter='\t')
        needed = {'protospacerID', 'n_ref_all', 'n_qry_all'}
        for t in thresholds:
            needed.update({f'n_ref_{label(t)}', f'n_qry_{label(t)}'})
        missing = needed - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f'Guide counts missing columns: {sorted(missing)}')
        candidate_fields = ['gene', 'protospacer_id', 'audit_class', 'source_chr', 'source_start', 'source_end', 'source_status', 'source_CFD', 'n_ref_all', 'n_qry_all']
        for t in thresholds:
            candidate_fields.extend([f'n_ref_{label(t)}', f'n_qry_{label(t)}'])
        candidate_fields += ['max_threshold', 'has_query_target_at_max_threshold']
        writer = csv.DictWriter(c_out, fieldnames=candidate_fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        for row in reader:
            n += 1
            gid = row['protospacerID']
            for t in thresholds:
                key = label(t)
                r = int(row[f'n_ref_{key}'])
                q = int(row[f'n_qry_{key}'])
                s = stats[key]
                s['ref_has_target'] += int(r > 0)
                s['qry_has_target'] += int(q > 0)
                s['either_has_target'] += int(r > 0 or q > 0)
                s['both_have_target'] += int(r > 0 and q > 0)
                s['no_query_target'] += int(q == 0)
                s['ref_yes_qry_no'] += int(r > 0 and q == 0)
                s['ref_no_qry_yes'] += int(r == 0 and q > 0)
            if int(row[f'n_qry_{highest}']) == 0:
                zero_out.write(gid + '\n')
                high_qry_zero += 1
            if gid in candidate_lookup:
                matched_candidates.add(gid)
                for cand in candidate_lookup[gid]:
                    out = {field: cand.get(field, '') for field in candidate_fields}
                    out['n_ref_all'] = row['n_ref_all']
                    out['n_qry_all'] = row['n_qry_all']
                    for t in thresholds:
                        key = label(t)
                        out[f'n_ref_{key}'] = row[f'n_ref_{key}']
                        out[f'n_qry_{key}'] = row[f'n_qry_{key}']
                    out['max_threshold'] = highest
                    out['has_query_target_at_max_threshold'] = int(row[f'n_qry_{highest}']) > 0
                    writer.writerow(out)

    absent = set(candidate_lookup) - matched_candidates
    if absent:
        raise ValueError(f'{len(absent)} candidate IDs absent from guide counts; example: {sorted(absent)[:3]}')
    with open(args.summary, 'w', newline='') as f:
        cols = ['threshold', 'total_guides', 'ref_has_target', 'qry_has_target', 'either_has_target', 'both_have_target', 'no_query_target', 'no_query_target_pct_all', 'ref_yes_qry_no', 'ref_no_qry_yes']
        writer = csv.DictWriter(f, fieldnames=cols, delimiter='\t')
        writer.writeheader()
        for t in thresholds:
            key = label(t)
            s = stats[key]
            writer.writerow({'threshold': key, 'total_guides': n, **{c: s[c] for c in cols if c not in {'threshold', 'total_guides', 'no_query_target_pct_all'}}, 'no_query_target_pct_all': f'{100*s["no_query_target"]/n:.6f}'})
    print(f'Processed {n:,} guide IDs; {high_qry_zero:,} have no query target at CFD >= {highest}.')
    print(f'Joined {len(matched_candidates):,} shortlisted PAM IDs across selected genes.')


if __name__ == '__main__':
    main()
