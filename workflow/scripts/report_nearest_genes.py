#!/usr/bin/env python3
"""Combine two assembly-specific bedtools-closest files and filter to <=5 kb."""
import argparse
import csv
from pathlib import Path

SIMPLE = ['chr', 'start', 'end', 'protospacer_id', 'gene', 'distance', 'strain']
EXTENDED = SIMPLE + ['gene_id', 'alignment_name', 'CFD', 'site_role', 'synteny_status', 'target_strand', 'gene_chr', 'gene_start', 'gene_end', 'gene_strand']

def main(inputs, strains, status, max_distance, table, extended, counts_file):
    for file in (table, extended, counts_file):
        Path(file).parent.mkdir(parents=True, exist_ok=True)
    with open(table, 'w', newline='') as main_out, open(extended, 'w', newline='') as ext_out, open(counts_file, 'w', newline='') as counts_out:
        a = csv.writer(main_out, delimiter='\t')
        b = csv.writer(ext_out, delimiter='\t')
        c = csv.writer(counts_out, delimiter='\t')
        a.writerow(SIMPLE)
        b.writerow(EXTENDED)
        c.writerow(['strain', 'status', 'sites', 'within_distance', 'beyond_distance', 'no_gene_on_chromosome'])
        for path, strain in zip(inputs, strains):
            total = kept = beyond = no_gene = 0
            with open(path) as source:
                for line_no, line in enumerate(source, 1):
                    fields = line.rstrip('\n').split('\t')
                    if len(fields) != 16:  # target BED8 + gene BED7 + distance
                        raise ValueError(f'Expected 16 fields in {path}:{line_no}; got {len(fields)}')
                    (chrom, start, end, guide, align_id, cfd, role, target_strand,
                     gene_chr, gene_start, gene_end, gene_id, score,
                     gene_strand, gene_name, d) = fields
                    total += 1
                    distance = int(d)
                    if distance < 0 or gene_chr == '.' or gene_id == '.':
                        no_gene += 1
                    elif distance > max_distance:
                        beyond += 1
                    else:
                        kept += 1
                        basic = [chrom, start, end, guide, f'{gene_name} ({gene_id})', distance, strain]
                        a.writerow(basic)
                        b.writerow(basic + [gene_id, align_id, cfd, role, status, target_strand, gene_chr, gene_start, gene_end, gene_strand])
            c.writerow([strain, status, total, kept, beyond, no_gene])
            print(strain, status, total, kept, beyond, no_gene, sep='\t')

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--inputs', nargs=2, required=True)
    ap.add_argument('--strains', nargs=2, required=True)
    ap.add_argument('--status', choices=['unmatched', 'unresolved'], required=True)
    ap.add_argument('--max-distance', type=int, default=5000)
    ap.add_argument('--table', required=True)
    ap.add_argument('--extended', required=True)
    ap.add_argument('--stats', required=True)
    a = ap.parse_args()
    main(a.inputs, a.strains, a.status, a.max_distance, a.table, a.extended, a.stats)
