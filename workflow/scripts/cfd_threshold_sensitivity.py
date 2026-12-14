#!/usr/bin/env python3
"""Compare per-guide target multiplicity at CFD cutoffs, without loading sites into RAM.

Requires GNU sort; one temporary per-alignment file is externally sorted by guide ID.
The baseline (all) counts every retained alignment, including CFD == 0.
"""

import argparse
import csv
import gzip
from collections import Counter
from itertools import groupby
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
    parser.add_argument('--synteny-completeness', type=Path)
    parser.add_argument('--synteny-enrichment', type=Path)
    parser.add_argument('--mismatch-table', type=Path)
    args = parser.parse_args()
    if args.mismatch_table and not args.synteny_enrichment:
        parser.error('Mismatch table requires both synteny outputs')
    if bool(args.synteny_completeness) != bool(args.synteny_enrichment):
        parser.error('Supply both synteny output paths together')
    for path in (args.summary, args.guide_counts, args.synteny_completeness, args.synteny_enrichment, args.mismatch_table):
        if path:
            path.parent.mkdir(parents=True, exist_ok=True)
    return args


def validate_thresholds(values):
    if len(values) != len(set(values)) or any(not math.isfinite(v) or not 0 <= v <= 1 for v in values):
        raise ValueError('Thresholds must be distinct finite values in [0, 1]')
    if len({f'{t:g}' for t in values}) != len(values):
        raise ValueError('Threshold labels overlap')
    return sorted(values)


def open_text(path, mode):
    if str(path).endswith('.gz'):
        return gzip.open(path, mode, encoding='utf-8', newline='')
    return open(path, mode, encoding='utf-8', newline='')


def stage_sites(path, stage_path, ref, query, audit, mismatch_table):
    """Keep readable fields for the external sort. No threshold filtering here."""
    rows = [0, 0]
    fields = ['protospacerID', 'assembly', 'CFD']
    if audit:
        fields += ['site_role', 'syntenic_block', 'synteny_status']
    if mismatch_table:
        fields += ['wt', 'sg', 'pam']
    with open_text(path, 'rt') as source, open(stage_path, 'w', newline='') as dest:
        reader = csv.DictReader(source, delimiter='\t')
        missing = set(fields) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f'Missing columns: {sorted(missing)}')
        writer = csv.DictWriter(dest, fields, delimiter='\t', extrasaction='ignore', lineterminator='\n')
        for line, row in enumerate(reader, 2):
            guide = row['protospacerID']
            if not guide or any(c in guide for c in '\t\n\r'):
                raise ValueError(f'Invalid guide ID on line {line}')
            if row['assembly'] not in (ref, query):
                raise ValueError(f'Unexpected assembly on line {line}')
            score = float(row['CFD'])
            if not 0 <= score <= 1:
                raise ValueError(f'CFD outside [0,1] on line {line}')
            if audit:
                if not row['site_role'] or row['syntenic_block'] is None:
                    raise ValueError(f'Incomplete site data on line {line}')
                if row['synteny_status'] not in ('matched', 'unmatched', 'unresolved'):
                    raise ValueError(f'Invalid synteny status on line {line}')
                if (row['synteny_status'] == 'unresolved') != (row['syntenic_block'] in ('NA', '')):
                    raise ValueError(f'Inconsistent block and status on line {line}')
            writer.writerow(row)
            rows[0 if row['assembly'] == ref else 1] += 1
    return fields, rows


def percent(n, total):
    return f'{100 * n / total:.6f}' if total else 'NA'


def source_status(ref_sites):
    sources = [r for r in ref_sites if r['site_role'] == 'design_source']
    if not sources:
        return 'missing'
    if len(sources) > 1:
        raise ValueError("Multiple design sources for " + sources[0]['protospacerID'])
    return 'unresolved' if sources[0]['syntenic_block'] in ('', 'NA') else 'assigned'


def write_audit(args, completeness, enrichment):
    with open_text(args.synteny_completeness, 'wt') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['population', 'total', 'assigned', 'unresolved', 'missing_source',
                         'unresolved_pct'])
        for population, counts in completeness.items():
            observed = counts['assigned'] + counts['unresolved']
            writer.writerow([population, observed + counts['missing'], counts['assigned'],
                             counts['unresolved'], counts['missing'], percent(counts['unresolved'], observed)])

    with open_text(args.synteny_enrichment, 'wt') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['threshold', 'query_class', 'unit', 'total', 'source_assigned',
                         'source_unresolved', 'source_missing', 'source_unresolved_pct'])
        for key, counts in enrichment.items():
            observed = counts['assigned'] + counts['unresolved']
            writer.writerow([*key, observed + counts['missing'], counts['assigned'],
                             counts['unresolved'], counts['missing'], percent(counts['unresolved'], observed)])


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


def annotate_mismatches(hit):
    # Rule 06 writes oriented 20-mers in wt and sg. Its "mismatches"
    # column also counts non-G bases in the final two PAM positions.
    guide, target, pam = hit['wt'].upper(), hit['sg'].upper(), hit['pam'].upper()
    if len(guide) != 20 or len(target) != 20 or len(pam) != 2 or set(guide + target + pam) - set('ACGT'):
        raise ValueError("Invalid Rule 06 sequences for " + hit['protospacerID'])
    hit['mm'] = sum(a != b for a, b in zip(guide, target))
    hit['non_GG'] = pam != 'GG'


def write_mismatches(path, tables, enrichment):
    with open_text(path, 'wt') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['threshold', 'query_class', 'source_status', 'total_hits',
                         'mm0', 'mm1', 'mm2', 'mm3', 'mm_gt3', 'mm0_pct', 'non_GG_hits'])
        for (label, category, status), counts in tables.items():
            bins = [counts[i] for i in range(5)]
            total = sum(bins)
            if total != enrichment[label, category, 'hits'][status]:
                raise ValueError(f'Mismatch counts disagree with audit for {label} {category} {status}')
            writer.writerow([label, category, status, total, *bins,
                             percent(counts[0], total), counts['non_GG']])


def analyze_sorted(sorted_path, fields, args, cutoffs):
    thresholds = {'all': 0.0, **{f'{t:g}': t for t in cutoffs}}
    summaries = {label: Counter(total_guides=0, equal=0, query_enriched=0, query_depleted=0,
                                ref_sites=0, qry_sites=0) for label in thresholds}
    transitions = {label: Counter() for label in thresholds if label != 'all'}
    completeness = {name: Counter() for name in
                    (args.ref + '_design_sources', args.ref + '_all_alignments', args.query + '_all_alignments')}
    classes = ('all', 'matched', 'unmatched', 'unresolved')
    enrichment = {(label, category, unit): Counter() for label in thresholds
                  for category in classes for unit in ('hits', 'guides')}

    tables = {(label, category, status): Counter() for label in thresholds
              for category in classes for status in ('assigned', 'unresolved', 'missing')}

    with open_text(args.guide_counts, 'wt') as dest, open(sorted_path, newline='') as source:
        writer = csv.writer(dest, delimiter='\t', lineterminator='\n')
        header = ['protospacerID']
        for label in thresholds:
            header.extend([f'n_ref_{label}', f'n_qry_{label}'])
        writer.writerow(header)

        reader = csv.DictReader(source, fieldnames=fields, delimiter='\t')
        for guide, rows in groupby(reader, key=lambda row: row['protospacerID']):
            ref_sites, query_sites = [], []
            for row in rows:
                row['CFD'] = float(row['CFD'])
                if row['assembly'] == args.ref:
                    ref_sites.append(row)
                else:
                    if args.mismatch_table:
                        annotate_mismatches(row)
                    query_sites.append(row)
                if args.synteny_completeness:
                    block = 'unresolved' if row['synteny_status'] == 'unresolved' else 'assigned'
                    completeness[row['assembly'] + '_all_alignments'][block] += 1

            # Determine source once, even when the source CFD falls below a cutoff.
            if args.synteny_completeness:
                status = source_status(ref_sites)
                completeness[args.ref + '_design_sources'][status] += 1

            record = [guide]
            baseline_unequal = len(ref_sites) != len(query_sites)
            for label, cutoff in thresholds.items():
                ref_n = sum(r['CFD'] >= cutoff for r in ref_sites)
                hits = [r for r in query_sites if r['CFD'] >= cutoff]
                update_summary(summaries[label], ref_n, len(hits))
                record.extend((ref_n, len(hits)))
                if label != 'all' and ref_n != len(hits):
                    change = 'persistent_unequal' if baseline_unequal else 'newly_unequal'
                    transitions[label][change] += 1

                if args.synteny_enrichment and hits:
                    if args.mismatch_table:
                        for hit in hits:
                            for category in ('all', hit['synteny_status']):
                                bucket = tables[label, category, status]
                                bucket[min(hit['mm'], 4)] += 1
                                if hit['non_GG']:
                                    bucket['non_GG'] += 1
                    counts = Counter(r['synteny_status'] for r in hits)
                    counts['all'] = len(hits)
                    for category, count in counts.items():
                        enrichment[label, category, 'hits'][status] += count
                        enrichment[label, category, 'guides'][status] += 1
            writer.writerow(record)

    if args.synteny_completeness:
        write_audit(args, completeness, enrichment)
    if args.mismatch_table:
        write_mismatches(args.mismatch_table, tables, enrichment)
    return list(thresholds), summaries, transitions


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
        fields, expected_sites = stage_sites(args.sites, raw, args.ref, args.query, args.synteny_completeness, args.mismatch_table)
        env = dict(os.environ, LC_ALL='C')
        with open(ordered, 'w', encoding='utf-8') as dest:
            subprocess.run(['sort', '-t', '\t', '-k1,1', '-S', args.sort_memory, '-T', str(temporary), str(raw)],
                           check=True, stdout=dest, env=env)
        raw.unlink()
        labels, summaries, transitions = analyze_sorted(ordered, fields, args, cutoffs)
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
