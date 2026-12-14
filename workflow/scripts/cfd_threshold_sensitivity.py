#!/usr/bin/env python3
"""Compare per-guide target multiplicity at CFD cutoffs, without loading sites into RAM.

Requires GNU sort; one temporary per-alignment file is externally sorted by guide ID.
The baseline (all) counts every retained alignment, including CFD == 0.
"""

import argparse
import csv
import gzip
import math
import os
from pathlib import Path
import subprocess
import tempfile


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sites', type=Path, required=True, help='Filtered Rule 07 target_sites.tsv.gz')
    parser.add_argument('--ref', required=True, help='Exact reference assembly label')
    parser.add_argument('--query', required=True, help='Exact query assembly label')
    parser.add_argument('--thresholds', nargs='+', type=float, default=[0.2, 0.5, 0.8])
    parser.add_argument('--summary', type=Path, required=True)
    parser.add_argument('--guide-counts', type=Path, required=True, help='Wide per-guide TSV(.gz)')
    parser.add_argument('--sort-memory', default='256M', help='GNU sort RAM budget, e.g. 256M')
    parser.add_argument('--temp-dir', type=Path, default=None, help='Temporary directory parent')
    return parser.parse_args()


def validate_thresholds(values):
    if len(values) != len(set(values)) or any(not math.isfinite(v) or not 0 <= v <= 1 for v in values):
        raise ValueError('Thresholds must be distinct finite values in [0, 1]')
    if len(values) > 30:
        raise ValueError('Too many thresholds for integer bitmask')
    return sorted(values)


def open_text(path, mode):
    if str(path).endswith('.gz'):
        return gzip.open(path, mode, encoding='utf-8', newline='')
    return open(path, mode, encoding='utf-8', newline='')


def stage_sites(path, stage_path, ref, query, cutoffs):
    """Convert each alignment to (guide, assembly code, passed-cutoff bitmask)."""
    rows = [0, 0]
    with open_text(path, 'rt') as source, open(stage_path, 'w', encoding='utf-8') as dest:
        reader = csv.DictReader(source, delimiter='\t')
        required = {'protospacerID', 'assembly', 'CFD'}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f'Missing columns: {sorted(required - set(reader.fieldnames or []))}')
        for line, row in enumerate(reader, 2):
            guide = row['protospacerID']
            assembly = row['assembly']
            if not guide or any(c in guide for c in '\t\n\r'):
                raise ValueError(f'Invalid guide ID on line {line}')
            if assembly == ref:
                side = 0
            elif assembly == query:
                side = 1
            else:
                raise ValueError(f'Unexpected assembly on line {line}: {assembly!r}')
            try:
                score = float(row['CFD'])
            except ValueError as exc:
                raise ValueError(f'Invalid CFD on line {line}: {row["CFD"]!r}') from exc
            if not math.isfinite(score) or not 0 <= score <= 1:
                raise ValueError(f'CFD outside [0,1] on line {line}: {score}')
            mask = sum((1 << idx) for idx, cutoff in enumerate(cutoffs) if score >= cutoff)
            dest.write(f'{guide}\t{side}\t{mask}\n')
            rows[side] += 1
    return rows


def update_summary(bucket, ref_count, query_count):
    bucket['total_guides'] += 1
    bucket['ref_sites'] += ref_count
    bucket['qry_sites'] += query_count
    if ref_count == query_count:
        bucket['equal'] += 1
    elif query_count > ref_count:
        bucket['query_enriched'] += 1
    else:
        bucket['query_depleted'] += 1


def analyze_sorted(sorted_path, guide_output, cutoffs):
    labels = ['all'] + [f'{cutoff:g}' for cutoff in cutoffs]
    summaries = {label: dict(total_guides=0, equal=0, query_enriched=0,
                             query_depleted=0, ref_sites=0, qry_sites=0) for label in labels}
    transitions = {label: {'persistent_unequal': 0, 'newly_unequal': 0}
                   for label in labels[1:]}
    guide_output.parent.mkdir(parents=True, exist_ok=True)

    with open_text(guide_output, 'wt') as dest, open(sorted_path, encoding='utf-8') as source:
        writer = csv.writer(dest, delimiter='\t', lineterminator='\n')
        header = ['protospacerID']
        for label in labels:
            header.extend([f'n_ref_{label}', f'n_qry_{label}'])
        writer.writerow(header)

        current_guide = None
        counts = None

        def flush(guide, counts_for_guide):
            if guide is None:
                return
            baseline_unequal = counts_for_guide[0][0] != counts_for_guide[0][1]
            record = [guide]
            for index, label in enumerate(labels):
                ref_n, query_n = counts_for_guide[index]
                update_summary(summaries[label], ref_n, query_n)
                record.extend((ref_n, query_n))
                if index:
                    unequal = ref_n != query_n
                    if baseline_unequal and unequal:
                        transitions[label]['persistent_unequal'] += 1
                    if not baseline_unequal and unequal:
                        transitions[label]['newly_unequal'] += 1
            writer.writerow(record)

        for lineno, line in enumerate(source, 1):
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 3:
                raise ValueError(f'Malformed sorted record {lineno}: {line!r}')
            guide, side_string, mask_string = fields
            if guide != current_guide:
                flush(current_guide, counts)
                current_guide = guide
                counts = [[0, 0] for _ in labels]
            side, mask = int(side_string), int(mask_string)
            if side not in (0, 1):
                raise ValueError('Invalid assembly side')
            counts[0][side] += 1  # All retained alignment rows, including CFD 0.
            for i in range(len(cutoffs)):
                if mask & (1 << i):
                    counts[i + 1][side] += 1
        flush(current_guide, counts)

    return labels, summaries, transitions


def write_summary(path, labels, summaries, transitions):
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = ['threshold', 'total_guides', 'equal', 'query_enriched', 'query_depleted',
               'unequal', 'unequal_pct', 'ref_sites', 'qry_sites',
               'persistent_unequal_from_baseline', 'newly_unequal_from_baseline']
    with open(path, 'w', newline='', encoding='utf-8') as dest:
        writer = csv.DictWriter(dest, fieldnames=columns, delimiter='\t')
        writer.writeheader()
        for label in labels:
            row = summaries[label]
            unequal = row['query_enriched'] + row['query_depleted']
            writer.writerow({**row, 'threshold': label, 'unequal': unequal,
                             'unequal_pct': f'{100 * unequal / row["total_guides"]:.6f}' if row['total_guides'] else '0',
                             'persistent_unequal_from_baseline': transitions.get(label, {}).get('persistent_unequal', 0),
                             'newly_unequal_from_baseline': transitions.get(label, {}).get('newly_unequal', 0)})


def main():
    args = parse_args()
    cutoffs = validate_thresholds(args.thresholds)
    if args.ref == args.query:
        raise ValueError('Reference and query labels must differ')
    with tempfile.TemporaryDirectory(prefix='cfd_sensitivity_', dir=args.temp_dir) as temporary:
        temporary = Path(temporary)
        raw = temporary / 'unsorted.tsv'
        ordered = temporary / 'sorted.tsv'
        expected_sites = stage_sites(args.sites, raw, args.ref, args.query, cutoffs)
        env = dict(os.environ, LC_ALL='C')
        with open(ordered, 'w', encoding='utf-8') as dest:
            subprocess.run(['sort', '-k1,1', '-S', args.sort_memory, '-T', str(temporary), str(raw)],
                           check=True, stdout=dest, env=env)
        raw.unlink()
        labels, summaries, transitions = analyze_sorted(ordered, args.guide_counts, cutoffs)
        assert [summaries['all']['ref_sites'], summaries['all']['qry_sites']] == expected_sites
        write_summary(args.summary, labels, summaries, transitions)
    print(f'Processed ISO1/ref alignments: {expected_sites[0]:,}')
    print(f'Processed query alignments: {expected_sites[1]:,}')
    for label in labels:
        row = summaries[label]
        unequal = row['query_enriched'] + row['query_depleted']
        print(f'CFD {label:>4}: {row["total_guides"]:,} guides; {unequal:,} unequal '
              f'({100 * unequal / row["total_guides"]:.3f}%)')
    print(f'Wrote {args.summary} and {args.guide_counts}')


if __name__ == '__main__':
    main()
