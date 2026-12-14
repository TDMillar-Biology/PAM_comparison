#!/usr/bin/env python3
"""Project ISO1 discovery-target BED intervals onto a two-genome gene alignment.

All genomic BEDs are 0-based half-open; aligned gene FASTAs must be in gene
orientation (reverse-complemented when gene strand is '-'). No CFD recomputation.
"""
import argparse
import csv
from pathlib import Path
import re
import sys

COMP = str.maketrans('ACGTNacgtn-', 'TGCANtgcan-')


def rc(seq):
    return seq.translate(COMP)[::-1]


def parse_fasta(path):
    records = {}
    label = None
    chunks = []
    with open(path, encoding='utf-8') as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if label is not None:
                    if label in records:
                        raise ValueError(f'Duplicate FASTA ID: {label}')
                    records[label] = ''.join(chunks).upper().replace('U', 'T')
                label = line[1:].split()[0]
                chunks = []
            elif label is None:
                raise ValueError(f'FASTA sequence before header in {path}')
            else:
                chunks.append(line)
    if label is not None:
        if label in records:
            raise ValueError(f'Duplicate FASTA ID: {label}')
        records[label] = ''.join(chunks).upper().replace('U', 'T')
    if not records:
        raise ValueError(f'Empty FASTA: {path}')
    return records


def read_bed(path):
    rows = []
    with open(path, encoding='utf-8') as fh:
        for line in fh:
            if not line.strip() or line.startswith('#') or line.startswith('track'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 3:
                raise ValueError(f'Bad BED row: {line.strip()}')
            rows.append(dict(chrom=f[0], start=int(f[1]), end=int(f[2]),
                             name=f[3] if len(f) > 3 else '.',
                             strand=f[5] if len(f) > 5 else '.'))
    return rows


def reference_columns(aln):
    offsets = []
    ref_base = -1
    for c, base in enumerate(aln):
        if base not in '-.':
            ref_base += 1
            offsets.append(c)
    return offsets


def render_fasta_record(name, seq, width=100):
    return '>' + name + '\n' + '\n'.join(seq[i:i + width] for i in range(0, len(seq), width)) + '\n'


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--alignment', required=True, help='MEGA-exported two-sequence aligned FASTA')
    ap.add_argument('--ref-fasta', required=True, help='Unaligned exported ISO1 gene FASTA for identity checking')
    ap.add_argument('--query-fasta', required=True, help='Unaligned exported BL54591 gene FASTA for identity checking')
    ap.add_argument('--ref-bed', required=True, help='ISO1 gene interval BED')
    ap.add_argument('--query-bed', required=True, help='BL54591 Liftoff gene interval BED')
    ap.add_argument('--guides-bed', required=True, help='Original candidate-guide BED')
    ap.add_argument('--guides-fasta', required=True, help='Original discovery guide FASTA (candidate records)')
    ap.add_argument('--candidate-tsv', required=True, help='Gene candidate portability metadata')
    ap.add_argument('--out-tsv', required=True)
    ap.add_argument('--out-report', required=True)
    ap.add_argument('--out-alignments', required=True, help='Directory of local two-sequence aligned FASTAs')
    ap.add_argument('--out-log', required=True)
    ap.add_argument('--ref-record', help='Exact record ID in MEGA aligned FASTA (auto-detect ISO1 otherwise)')
    ap.add_argument('--query-record', help='Exact record ID in MEGA aligned FASTA (auto-detect BL54591 otherwise)')
    ap.add_argument('--expected-guides', type=int, required=True)
    ap.add_argument('--gene-name', required=True)
    args = ap.parse_args()

    alignment = parse_fasta(args.alignment)
    if len(alignment) != 2:
        raise ValueError(f'Expected exactly 2 aligned gene records, got {len(alignment)}; do NOT include short guides in the MEGA alignment')

    def pick(key, explicit):
        if explicit:
            if explicit not in alignment:
                raise ValueError(f'--{key}-record {explicit} not in {list(alignment)}')
            return explicit
        term = 'ISO1' if key == 'ref' else 'BL54591'
        matches = [k for k in alignment if term.lower() in k.lower()]
        if len(matches) != 1:
            raise ValueError(f'Cannot identify {term} record uniquely from {list(alignment)}; pass --{key}-record')
        return matches[0]

    ref_id, qry_id = pick('ref', args.ref_record), pick('query', args.query_record)
    if ref_id == qry_id:
        raise ValueError('Same FASTA record selected for both genomes')
    ref_aln, qry_aln = alignment[ref_id], alignment[qry_id]
    if len(ref_aln) != len(qry_aln):
        raise ValueError('The two aligned FASTA records have different alignment lengths')
    if not re.fullmatch('[ACGTN.-]+', ref_aln) or not re.fullmatch('[ACGTN.-]+', qry_aln):
        raise ValueError('Unexpected symbols in aligned FASTA (expected ACGTN and gaps)')
    ref_raw = parse_fasta(args.ref_fasta)
    qry_raw = parse_fasta(args.query_fasta)
    if len(ref_raw) != 1 or len(qry_raw) != 1:
        raise ValueError('Each original gene FASTA must have exactly one record')
    ref_seq = next(iter(ref_raw.values()))
    qry_seq = next(iter(qry_raw.values()))
    if ref_aln.replace('-', '').replace('.', '') != ref_seq:
        raise ValueError('MEGA ISO1 aligned sequence differs from original ISO1 gene FASTA. Check orientation, order, truncation or FASTA selection.')
    if qry_aln.replace('-', '').replace('.', '') != qry_seq:
        raise ValueError('MEGA BL54591 aligned sequence differs from original BL54591 gene FASTA. Check orientation or export.')

    ref_gene_rows = read_bed(args.ref_bed)
    qry_gene_rows = read_bed(args.query_bed)
    if len(ref_gene_rows) != 1 or len(qry_gene_rows) != 1:
        raise ValueError('Expected one gene BED row per genome')
    gene, query_gene = ref_gene_rows[0], qry_gene_rows[0]
    if gene['strand'] not in ('+', '-') or query_gene['strand'] not in ('+', '-'):
        raise ValueError('Gene BED strand must be + or -')
    if gene['end'] - gene['start'] != len(ref_seq):
        raise ValueError('ISO1 BED interval length != extracted ungapped gene sequence length')
    if query_gene['end'] - query_gene['start'] != len(qry_seq):
        raise ValueError('BL54591 BED interval length != extracted ungapped gene sequence length')

    guides = parse_fasta(args.guides_fasta)
    guide_beds = read_bed(args.guides_bed)
    if len(guide_beds) != args.expected_guides or len(guides) != args.expected_guides:
        raise ValueError(f'Expected {args.expected_guides} guide BED/FASTA records; got {len(guide_beds)} / {len(guides)}')
    if {r['name'] for r in guide_beds} != set(guides):
        raise ValueError('Guide FASTA IDs and guide BED IDs differ')

    with open(args.candidate_tsv, newline='', encoding='utf-8') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        candidates = {r['protospacer_id']: r for r in reader
                      if r['gene'] == args.gene_name and int(r['n_ref_all']) == 1
                      and r['audit_class'] == 'UNMATCHED_DESIGN_SOURCE_NEAR_GENE'
                      and int(r['n_qry_0.8']) == 0}
    if set(candidates) != set(guides):
        raise ValueError(f'Candidate table IDs not identical to guide IDs: missing {sorted(set(guides)-set(candidates))[:10]}, unexpected {sorted(set(candidates)-set(guides))[:10]}')

    positions = reference_columns(ref_aln)
    outdir = Path(args.out_alignments)
    outdir.mkdir(parents=True, exist_ok=True)
    result = []
    details = []
    for r in sorted(guide_beds, key=lambda x: (x['chrom'], x['start'], x['name'])):
        pid = r['name']
        if r['chrom'] != gene['chrom'] or r['start'] < gene['start'] or r['end'] > gene['end']:
            raise ValueError(f'{pid} is not contained in ISO1 gene BED interval')
        if r['end'] - r['start'] != 23:
            raise ValueError(f'{pid} BED length is not 23 nt')
        cand = candidates[pid]
        if cand['source_chr'] != r['chrom'] or int(cand['source_start']) != r['start'] or int(cand['source_end']) != r['end']:
            raise ValueError(f'{pid} candidate coordinates do not match guide BED')
        if gene['strand'] == '+':
            first, last_exclusive = r['start'] - gene['start'], r['end'] - gene['start']
        else:
            first, last_exclusive = gene['end'] - r['end'], gene['end'] - r['start']
        col_start = positions[first]
        col_end = positions[last_exclusive - 1] + 1
        iso_local = ref_aln[col_start:col_end].replace('.', '-')
        qry_local = qry_aln[col_start:col_end].replace('.', '-')
        ungapped_iso = iso_local.replace('-', '')
        if len(ungapped_iso) != 23:
            raise ValueError(f'{pid} ISO1 local extraction did not return 23 bases')
        original = guides[pid]
        if len(original) not in (20, 23):
            raise ValueError(f'{pid} original discovery sequence length {len(original)}, expected 20 or 23')
        # In the 23-mer convention, NGG is at the end, with 20-nt protospacer preceding.
        forward_23 = ungapped_iso
        reverse_23 = rc(ungapped_iso)
        def matches(window):
            if len(original) == 23:
                return original == window
            return original == window[:20]
        orientations = [direction for direction, window in (('gene_forward', forward_23), ('gene_reverse', reverse_23)) if matches(window)]
        if not orientations:
            raise ValueError(f'{pid}: original discovery FASTA {original} does not match either strand of its ISO1 23-bp source BED interval (ISO1 gene-orientation: {ungapped_iso}). Check source FASTA conventions.')
        direction = orientations[0]
        if direction == 'gene_reverse':
            iso_local, qry_local = rc(iso_local), rc(qry_local)
        iso_target = iso_local.replace('-', '')
        qry_target = qry_local.replace('-', '')
        # Query genome coordinate coverage for the target alignment columns (not a guaranteed continuous orthologous 23-mer).
        qry_before = sum(c not in '-.' for c in qry_aln[:col_start])
        qry_covered = sum(c not in '-.' for c in qry_aln[col_start:col_end])
        if qry_covered:
            if query_gene['strand'] == '+':
                qry_bed_start = query_gene['start'] + qry_before
                qry_bed_end = qry_bed_start + qry_covered
            else:
                qry_bed_end = query_gene['end'] - qry_before
                qry_bed_start = qry_bed_end - qry_covered
        else:
            qry_bed_start = qry_bed_end = ''
        comparison_bases = [(a, b) for a, b in zip(iso_local, qry_local) if a != '-' and b != '-']
        substitutions = sum(a != b for a, b in comparison_bases)
        query_gaps = qry_local.count('-')
        iso_gaps = iso_local.count('-')
        if qry_covered == 0:
            finding = 'no_homologous_bases_in_alignment'
        elif query_gaps or iso_gaps:
            finding = 'indel_or_alignment_gap'
        elif substitutions:
            finding = 'substitutions'
        else:
            finding = 'identical_homologous_sequence'
        pam_iso = iso_target[-3:] if len(iso_target) == 23 else ''
        pam_query = qry_target[-3:] if len(qry_target) == 23 else ''
        q_has_ngg = bool(re.fullmatch('[ACGTN]GG', pam_query)) if pam_query else False
        out_local = outdir / f'{pid}.aligned.fasta'
        with open(out_local, 'w', encoding='utf-8') as fh:
            fh.write(render_fasta_record(pid + '_ISO1', iso_local))
            fh.write(render_fasta_record(pid + '_BL54591_homolog', qry_local))
        row = dict(protospacer_id=pid, ref_chrom=r['chrom'], ref_bed_start=r['start'], ref_bed_end=r['end'],
                   source_gene_strand=gene['strand'], guide_orientation_relative_to_gene=direction,
                   discovery_sequence=original, discovery_sequence_length=len(original),
                   reference_target_23nt=iso_target, reference_PAM=pam_iso,
                   query_homolog_ungapped=qry_target, query_homolog_length=len(qry_target),
                   query_homolog_PAM_if_23nt=pam_query, query_PAM_is_NGG_if_23nt=str(q_has_ngg) if pam_query else 'NA',
                   aligned_ISO1=iso_local, aligned_BL54591=qry_local,
                   alignment_column_start_1based=col_start+1, alignment_column_end_1based=col_end,
                   paired_base_substitutions=substitutions, query_gaps=query_gaps,
                   reference_gaps=iso_gaps, category=finding,
                   query_chrom=query_gene['chrom'], query_bed_start=qry_bed_start,
                   query_bed_end=qry_bed_end, n_qry_all=cand['n_qry_all'], n_qry_0_8=cand['n_qry_0.8'])
        result.append(row)
        details.append(f"{pid}  ISO1 {r['chrom']}:{r['start']}-{r['end']} (BED), query {query_gene['chrom']}:{qry_bed_start}-{qry_bed_end} (BED)  {finding}\nISO1     {iso_local}\nBL54591  {qry_local}\nOriginal {original}  [guide orientation: {direction}; ISO1-PAM: {pam_iso}; BL54591-PAM: {pam_query or 'not 23nt'}]\n")

    Path(args.out_tsv).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out_tsv, 'w', newline='', encoding='utf-8') as fh:
        writer = csv.DictWriter(fh, fieldnames=list(result[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(result)
    Path(args.out_report).write_text('\n'.join(details) + '\n', encoding='utf-8')
    from collections import Counter
    summary = Counter(r['category'] for r in result)
    lines = [f'ISO1 aligned record: {ref_id}', f'BL54591 aligned record: {qry_id}',
             f'Alignment columns: {len(ref_aln)}', f'ISO1 ungapped bp: {len(ref_seq)}',
             f'BL54591 ungapped bp: {len(qry_seq)}', f'Projected guides: {len(result)}',
             'Categories:'] + [f'  {k}: {v}' for k, v in sorted(summary.items())]
    Path(args.out_log).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_log).write_text('\n'.join(lines) + '\n', encoding='utf-8')
    print('\n'.join(lines), file=sys.stderr)


if __name__ == '__main__':
    main()
