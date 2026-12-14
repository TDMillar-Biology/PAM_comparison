#!/usr/bin/env python3
"""Stream annotated sites to four BED8 files without materializing a DataFrame."""
import argparse
import csv
import gzip
from contextlib import ExitStack
from pathlib import Path

def main(source, out_dir, reference, query):
    outdir = Path(out_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    keys = [(assembly, status) for assembly in (reference, query)
            for status in ('unmatched', 'unresolved')]
    counts = {k: 0 for k in keys}
    with ExitStack() as stack:
        source_handle = stack.enter_context(gzip.open(source, 'rt', newline='') if source.endswith('.gz') else open(source, newline=''))
        reader = csv.DictReader(source_handle, delimiter='\t')
        needed = {'assembly', 'synteny_status', 'site_role', 'ref_chr', 'ref_start', 'ref_end',
                  'protospacerID', 'name', 'CFD'}
        if missing := needed - set(reader.fieldnames or []):
            raise ValueError(f'Missing site fields: {sorted(missing)}')
        outputs = {key: stack.enter_context(open(outdir / f'{key[0]}.{key[1]}.unsorted.bed', 'w')) for key in keys}
        for r in reader:
            key = (r['assembly'], r['synteny_status'])
            if key not in outputs:
                continue
            start, end = int(r['ref_start']), int(r['ref_end'])
            if start < 0 or end <= start:
                raise ValueError(f'Invalid target site: {r}')
            # source_strand is the ORIGINAL GUIDE strand; it is not necessarily
            # the orientation of a secondary target alignment. Never substitute it.
            target_strand = next((r[field] for field in ('target_strand', 'ref_strand', 'strand')
                                  if r.get(field) in ('+', '-')), '.')
            values = [r['ref_chr'], str(start), str(end), r['protospacerID'],
                      r['name'], r['CFD'], r['site_role'], target_strand]
            if any('\t' in v or '\n' in v for v in values):
                raise ValueError('Site field contains tab/newline')
            outputs[key].write('\t'.join(values) + '\n')
            counts[key] += 1
    for (assembly, status), n in counts.items():
        print(assembly, status, n, sep='\t')

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', required=True)
    ap.add_argument('--output-dir', required=True)
    ap.add_argument('--reference', required=True)
    ap.add_argument('--query', required=True)
    a = ap.parse_args()
    main(a.input, a.output_dir, a.reference, a.query)
