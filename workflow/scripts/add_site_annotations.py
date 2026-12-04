#!/usr/bin/env python3
"""Append independent site-role and synteny-status annotations to target_sites TSV.

Streaming converter for existing reports: preserves every original column and
record; does not rerun Bowtie, NUCmer, CFD, or the memory-intensive mapper.

Usage:
    python workflow/scripts/add_site_annotations.py \
      --input results/07_summary/ISO1_release6_BL54591/target_sites.tsv.gz \
      --output results/07_summary/ISO1_release6_BL54591/target_sites_annotated.tsv.gz \
      --reference ISO1_release6 --query BL54591
"""
import argparse
import csv
import gzip
import sys
from collections import Counter
from contextlib import contextmanager
from pathlib import Path

MISSING_BLOCK = {'', 'NA', 'NaN', 'nan', 'None', 'null', 'NULL'}
REQUIRED = {'assembly', 'site_class', 'has_syntenic_partner',
            'matches_design_source', 'syntenic_block'}


def site_annotations(row, reference, query):
    assembly = row['assembly']
    legacy_class = row['site_class']
    partner = row['has_syntenic_partner']
    if partner not in {'True', 'False'}:
        raise ValueError(f"Invalid has_syntenic_partner={partner!r}")
    has_partner = partner == 'True'
    resolved = row['syntenic_block'].strip() not in MISSING_BLOCK
    if has_partner and not resolved:
        raise ValueError('Site cannot have a qualifying syntenic partner without a block')
    status = 'matched' if has_partner else ('unmatched' if resolved else 'unresolved')

    if assembly == reference:
        role = 'design_source' if legacy_class == 'design_source' else 'alternative'
        # Original reference flags are always False in the legacy output,
        # so we compute the corrected unified flag from source provenance.
        source_match = role == 'design_source'
    elif assembly == query:
        source_match = row['matches_design_source'] == 'True'
        if row['matches_design_source'] not in {'True', 'False'}:
            raise ValueError(f"Invalid matches_design_source={row['matches_design_source']!r}")
        role = 'corresponding_source' if source_match else 'other_target'
    else:
        raise ValueError(f'Unexpected assembly label: {assembly!r}')
    return role, status, source_match


@contextmanager
def open_text(path, mode):
    if str(path).endswith('.gz'):
        with gzip.open(path, mode + 't', newline='') as f:
            yield f
    else:
        with open(path, mode, newline='') as f:
            yield f


def annotate_file(input_path, output_path, reference, query):
    if input_path.resolve() == output_path.resolve():
        raise ValueError('Output must be a NEW path; overwriting the original is forbidden')
    output_path.parent.mkdir(parents=True, exist_ok=True)
    counts = Counter()
    with open_text(input_path, 'r') as src, open_text(output_path, 'w') as dst:
        reader = csv.DictReader(src, delimiter='\t')
        if reader.fieldnames is None:
            raise ValueError('Empty input')
        missing = REQUIRED - set(reader.fieldnames)
        if missing:
            raise ValueError(f'Missing columns: {sorted(missing)}')
        if any(x in reader.fieldnames for x in ('site_role', 'synteny_status')):
            raise ValueError('Input already contains the annotation fields')
        # Preserve existing fields, except correct matches_design_source on ISO1.
        fields = list(reader.fieldnames) + ['site_role', 'synteny_status']
        writer = csv.DictWriter(dst, delimiter='\t', fieldnames=fields, lineterminator='\n')
        writer.writeheader()
        for i, row in enumerate(reader, start=2):
            role, status, source_match = site_annotations(row, reference, query)
            row['site_role'] = role
            row['synteny_status'] = status
            row['matches_design_source'] = str(source_match)
            writer.writerow(row)
            counts[(row['assembly'], role, status)] += 1
    for (assembly, role, status), count in sorted(counts.items()):
        print(f'{assembly}\t{role}\t{status}\t{count}', file=sys.stderr)
    print(f'[INFO] Wrote {sum(counts.values()):,} annotated sites to {output_path}', file=sys.stderr)
    return counts


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input', required=True, type=Path)
    ap.add_argument('--output', required=True, type=Path)
    ap.add_argument('--reference', required=True)
    ap.add_argument('--query', required=True)
    args = ap.parse_args()
    annotate_file(args.input, args.output, args.reference, args.query)


if __name__ == '__main__':
    main()
