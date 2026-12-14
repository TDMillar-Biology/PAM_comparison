#!/usr/bin/env python3
"""Export a gene from reference + Liftoff query annotations for MEGA.

No alignments are inferred. Uses samtools faidx for indexed sequence extraction.
"""
import argparse
import csv
import gzip
import re
import subprocess
from pathlib import Path


def attributes(field):
    """Parse GTF key \"value\" and GFF3 key=value attributes."""
    result = {}
    for item in field.strip().strip(';').split(';'):
        item = item.strip()
        if not item:
            continue
        m = re.match(r'^([^\s=]+)\s+"([^"]*)"$', item)
        if m:
            result[m.group(1)] = m.group(2)
        elif '=' in item:
            k, v = item.split('=', 1)
            result[k.strip()] = v.strip()
    return result


def find_gene(path, gene_id, gene_name):
    matches = []
    with open(path, encoding='utf-8') as handle:
        for line in handle:
            if not line.strip() or line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 9 or fields[2] != 'gene':
                continue
            attr = attributes(fields[8])
            # Match stable FlyBase ID rather than gene symbol alone.
            identifiers = {attr.get(x, '') for x in ('gene_id', 'ID', 'gene', 'Dbxref')}
            if not (gene_id in identifiers or gene_id in attr.get('Dbxref', '').split(',') or
                    attr.get('gene_name') == gene_name or attr.get('Name') == gene_name):
                continue
            chrom, start, end, strand = fields[0], int(fields[3]), int(fields[4]), fields[6]
            if not (start >= 1 and end >= start and strand in ('+', '-')):
                raise ValueError(f'Invalid gene feature in {path}: {line}')
            matches.append((chrom, start, end, strand))
    matches = list(dict.fromkeys(matches))
    if len(matches) != 1:
        raise ValueError(f'Expected exactly one gene record for {gene_id} in {path}, found {len(matches)}: {matches}. Inspect Liftoff annotations before choosing a locus.')
    return matches[0]


def faidx(fasta, locus):
    p = subprocess.run(['samtools', 'faidx', str(fasta), locus], text=True, capture_output=True)
    if p.returncode:
        raise RuntimeError(f'samtools faidx failed for {fasta} {locus}: {p.stderr.strip()}')
    lines = p.stdout.splitlines()
    if not lines or not lines[0].startswith('>'):
        raise ValueError(f'No sequence returned for {fasta} {locus}')
    return ''.join(lines[1:]).upper()


def revcomp(sequence):
    return sequence.translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))[::-1]


def write_fasta(path, records, wrap=80):
    with open(path, 'w') as out:
        for header, seq in records:
            out.write(f'>{header}\n')
            for start in range(0, len(seq), wrap):
                out.write(seq[start:start+wrap] + '\n')


def read_fasta(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        header, seq = None, []
        for line in handle:
            line = line.strip()
            if line.startswith('>'):
                if header is not None:
                    yield header, ''.join(seq)
                header, seq = line[1:], []
            elif line:
                if header is None:
                    raise ValueError('Invalid discovery FASTA: sequence before header')
                seq.append(line)
        if header is not None:
            yield header, ''.join(seq)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--ref-fasta', required=True)
    ap.add_argument('--query-fasta', required=True)
    ap.add_argument('--ref-gtf', required=True)
    ap.add_argument('--liftoff', required=True)
    ap.add_argument('--candidate-tsv', required=True)
    ap.add_argument('--discovery-fasta', required=True)
    ap.add_argument('--gene-id', default='FBgn0003944')
    ap.add_argument('--gene-name', default='Ubx')
    ap.add_argument('--expected-guides', type=int, default=30)
    ap.add_argument('--outdir', required=True)
    args = ap.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    ref = find_gene(args.ref_gtf, args.gene_id, args.gene_name)
    query = find_gene(args.liftoff, args.gene_id, args.gene_name)
    print(f'ISO1 {args.gene_name}: {ref}')
    print(f'Query {args.gene_name}: {query}')

    records = []
    for label, fasta, (chrom, start, end, strand) in (
        ('ISO1', args.ref_fasta, ref), ('BL54591', args.query_fasta, query)
    ):
        sequence = faidx(fasta, f'{chrom}:{start}-{end}')
        if len(sequence) != end - start + 1:
            raise ValueError(f'Unexpected FASTA length for {label}: {len(sequence)}')
        # Reverse-complement minus-strand genes so both records are 5'->3' in gene orientation.
        oriented = revcomp(sequence) if strand == '-' else sequence
        records.append((f'{args.gene_name}_{label} {chrom}:{start}-{end} strand={strand} orientation=gene_5to3', oriented))
        write_fasta(outdir / f'{args.gene_name}_{label}.fasta', records[-1:])
    write_fasta(outdir / f'{args.gene_name}_ISO1_BL54591_for_MEGA.fasta', records)

    with open(outdir / f'{args.gene_name}_intervals.tsv', 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['assembly', 'gene_id', 'gene_name', 'chrom', 'start_1based', 'end_1based', 'strand', 'bed_start_0based', 'bed_end_exclusive', 'sequence_orientation'])
        for name, (chrom, start, end, strand) in [('ISO1', ref), ('BL54591', query)]:
            writer.writerow([name, args.gene_id, args.gene_name, chrom, start, end, strand, start - 1, end, 'gene_5to3'])
    for label, locus in [('ISO1', ref), ('BL54591', query)]:
        chrom, start, end, strand = locus
        with open(outdir / f'{args.gene_name}_{label}.bed', 'w') as handle:
            handle.write(f'{chrom}\t{start - 1}\t{end}\t{args.gene_name}\t0\t{strand}\n')

    with open(args.candidate_tsv, newline='') as handle:
        rows = [row for row in csv.DictReader(handle, delimiter='\t')
                if row['gene'] == args.gene_name
                and row['audit_class'] == 'UNMATCHED_DESIGN_SOURCE_NEAR_GENE'
                and row['source_status'] == 'unmatched'
                and abs(float(row['source_CFD']) - 1.0) < 1e-9
                and int(row['n_ref_all']) == 1
                and int(row['n_qry_0.8']) == 0]
    ids = {r['protospacer_id'] for r in rows}
    if len(ids) != len(rows) or len(ids) != args.expected_guides:
        raise ValueError(f'Expected {args.expected_guides} unique candidate IDs; got {len(ids)} from {len(rows)} rows')
    original_records = {}
    for header, sequence in read_fasta(args.discovery_fasta):
        identifier = header.split()[0]
        if identifier in ids:
            if identifier in original_records:
                raise ValueError(f'Duplicate discovery FASTA ID {identifier}')
            original_records[identifier] = (header, sequence)
    missing = ids - original_records.keys()
    if missing:
        raise ValueError(f'Cannot find {len(missing)} discovery FASTA records: {sorted(missing)[:15]}')
    rows.sort(key=lambda r: (r['source_chr'], int(r['source_start']), r['protospacer_id']))
    write_fasta(outdir / f'{args.gene_name}_30_original_guides.fasta',
                [original_records[r['protospacer_id']] for r in rows])
    with open(outdir / f'{args.gene_name}_30_original_guides.bed', 'w') as handle:
        for row in rows:
            handle.write(f"{row['source_chr']}\t{row['source_start']}\t{row['source_end']}\t{row['protospacer_id']}\t0\t.\n")
    print(f'Exported {len(ids)} original discovery guide sequences and gene FASTAs to {outdir}')
    print('NOTE: MEGA FASTAs have gene orientation; BED/TSV coordinates remain genomic.')
    print('NOTE: The FASTAs are NOT pre-aligned; no homology or cleavage has been inferred.')


if __name__ == '__main__':
    main()
