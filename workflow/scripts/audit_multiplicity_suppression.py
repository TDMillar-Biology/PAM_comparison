#!/usr/bin/env python3
"""Audit per-guide target multiplicity after excluding differential Bowtie -m suppression."""
import argparse
import csv
import gzip
from pathlib import Path


def read_ids(path):
    with open(path, encoding='utf-8') as handle:
        return {line.strip() for line in handle if line.strip()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--summary', type=Path, required=True, help='guide_targeting_summary.tsv or .tsv.gz')
    parser.add_argument('--differential', type=Path, required=True, help='One PAM ID per line, suppressed in exactly one assembly')
    parser.add_argument('--output', type=Path, default=Path('results/05_alignment/suppression_audit/multiplicity_audit.tsv'))
    args = parser.parse_args()

    excluded = read_ids(args.differential)
    groups = {'original': [0, 0, 0], 'clean': [0, 0, 0], 'differential': [0, 0, 0], 'both_detected': [0, 0, 0]}
    found_excluded = set()
    suspicious = 0
    opener = gzip.open if args.summary.suffix == '.gz' else open
    with opener(args.summary, 'rt', newline='', encoding='utf-8') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        required = {'protospacerID', 'n_ref', 'n_qry'}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f'Missing columns: {sorted(required - set(reader.fieldnames or []))}')
        for row in reader:
            pam = row['protospacerID']
            n_ref, n_qry = int(float(row['n_ref'])), int(float(row['n_qry']))
            idx = 0 if n_ref == n_qry else (1 if n_qry > n_ref else 2)
            groups['original'][idx] += 1
            is_excluded = pam in excluded
            groups['differential' if is_excluded else 'clean'][idx] += 1
            if is_excluded:
                found_excluded.add(pam)
                if n_ref > 0 and n_qry > 0:
                    suspicious += 1
            elif n_ref > 0 and n_qry > 0:
                groups['both_detected'][idx] += 1

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['population', 'total_guides', 'equal', 'query_enriched', 'query_depleted', 'unequal', 'unequal_pct'])
        for name, (equal, enriched, depleted) in groups.items():
            total = equal + enriched + depleted
            unequal = enriched + depleted
            writer.writerow([name, total, equal, enriched, depleted, unequal, f'{100 * unequal / total:.6f}' if total else 'NA'])
            print(f'{name:>16}: {total:>10,} guides | {unequal:>9,} unequal | {100 * unequal / total:>7.3f}%' if total else f'{name:>16}: empty')

    print(f'Input differential IDs:       {len(excluded):,}')
    print(f'Differential IDs in summary:  {len(found_excluded):,}')
    print(f'Differential IDs absent:      {len(excluded - found_excluded):,}')
    print(f'Differential IDs with hits in both assemblies (unexpected): {suspicious:,}')
    print(f'Wrote: {args.output}')


if __name__ == '__main__':
    main()
