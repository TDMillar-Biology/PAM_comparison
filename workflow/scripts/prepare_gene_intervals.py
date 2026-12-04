#!/usr/bin/env python3
"""Extract all gene features from GTF-style annotation to sorted BED6+1."""
import argparse
import gzip
import re
from pathlib import Path

PATTERN = re.compile(r'([A-Za-z_][\w.-]*)\s+"([^"]*)"')

def parse_attributes(value):
    attrs = dict(PATTERN.findall(value))
    for part in value.split(';'):
        if '=' in part:
            key, val = part.strip().split('=', 1)
            attrs.setdefault(key, val.strip('"'))
    return attrs

def main(input_path, output_path):
    opener = gzip.open if str(input_path).endswith('.gz') else open
    genes = []
    with opener(input_path, 'rt') as reader:
        for number, line in enumerate(reader, 1):
            if not line.strip() or line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9 or f[2] != 'gene':
                continue
            meta = parse_attributes(f[8])
            gene_id = meta.get('gene_id') or meta.get('ID')
            if not gene_id:
                raise ValueError(f'No gene ID on line {number}')
            symbol = meta.get('gene_symbol') or meta.get('gene_name') or meta.get('Name') or gene_id
            start, end = int(f[3]) - 1, int(f[4])
            if start < 0 or end <= start:
                raise ValueError(f'Invalid gene interval on line {number}')
            genes.append((f[0], start, end, gene_id, 0, f[6], symbol))
    if not genes:
        raise ValueError(f'No genes found in {input_path}')
    genes.sort(key=lambda x: (x[0], x[1], x[2], x[3], x[6]))
    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, 'w') as writer:
        for gene in genes:
            writer.write('\t'.join(map(str, gene)) + '\n')
    print(f'Extracted {len(genes)} gene records')

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', required=True)
    ap.add_argument('--output', required=True)
    a = ap.parse_args()
    main(a.input, a.output)
