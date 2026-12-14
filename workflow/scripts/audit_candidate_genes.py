#!/usr/bin/env python3
"""Trace nearest-gene unmatched sites to complete guide-level target evidence.

Streaming two-pass procedure over target_sites.tsv.gz:
  pass 1: collect site rows for the selected guide IDs, preserving all assemblies
  pass 2: not required; the gene table supplies the guide IDs in advance.

Input sites must contain the new site_role / synteny_status columns.
The script never infers homologous DNA absence from an undetected Bowtie hit.
"""
import argparse
import csv
import gzip
import re
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path

GENE_IDS = {
    'Ubx': 'FBgn0003944',
    'vg': 'FBgn0003975',
    'fru': 'FBgn0004652',
    'ey': 'FBgn0005558',
}
# Gene symbols are accepted as fallback, but gene IDs take precedence.
GENE_SYMBOL = {name.lower(): name for name in GENE_IDS}


def open_text(path):
    return gzip.open(path, 'rt', newline='') if str(path).endswith('.gz') else open(path, newline='')


def require_columns(reader, fields, path):
    missing = set(fields) - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f'{path}: missing columns {sorted(missing)}; found {reader.fieldnames}')


def get_guide(row):
    return row.get('protospacer_id') or row.get('protospacerID') or ''


def get_gene(row):
    identifier = row.get('gene_id', '')
    combo = row.get('gene', '')
    if not identifier:
        match = re.search(r'\((FBgn\d+)\)', combo)
        identifier = match.group(1) if match else ''
    for symbol, gene_id in GENE_IDS.items():
        if identifier == gene_id:
            return symbol
    short = re.sub(r'\s*\(FBgn\d+\).*$', '', combo).strip().lower()
    return GENE_SYMBOL.get(short)


def read_associations(path):
    data = {}
    with open_text(path) as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        require_columns(reader, ['chr', 'start', 'end', 'strain', 'distance', 'gene',
                                 'alignment_name', 'gene_chr', 'gene_start', 'gene_end',
                                 'gene_strand', 'target_strand', 'site_role', 'synteny_status'], path)
        if 'protospacer_id' not in reader.fieldnames and 'protospacerID' not in reader.fieldnames:
            raise ValueError(f'{path}: missing protospacer ID; apply the previous reporting patch')
        for row in reader:
            if row['synteny_status'] != 'unmatched':
                raise ValueError(f"Expected unmatched nearest-gene input; got {row['synteny_status']}")
            gene = get_gene(row)
            if gene is None:
                continue
            guide = get_guide(row)
            if not guide:
                raise ValueError('Blank guide ID in nearest-gene row')
            key = (gene, guide, row['strain'], row['alignment_name'], row['chr'], row['start'], row['end'], row['target_strand'])
            # A site can have multiple nearest-gene associations; don't conflate them.
            data[key] = {
                'gene': gene, 'gene_id': GENE_IDS[gene], 'protospacer_id': guide,
                'strain': row['strain'], 'site_chr': row['chr'],
                'site_start': row['start'], 'site_end': row['end'],
                'distance': row['distance'], 'alignment_name': row['alignment_name'],
                'target_strand': row['target_strand'], 'gene_chr': row['gene_chr'],
                'gene_start': row['gene_start'], 'gene_end': row['gene_end'],
                'gene_strand': row['gene_strand'], 'site_role': row['site_role'],
                'synteny_status': row['synteny_status'],
            }
    return sorted(data.values(), key=lambda x: (x['gene'], x['protospacer_id'], x['strain'], x['site_chr'], int(x['site_start']), x['alignment_name']))


def site_strand(r):
    for name in ('strand', 'ref_strand', 'target_strand'):
        if r.get(name) in ('+', '-'):
            return r[name]
    return ''


def score_number(value):
    try:
        return float(value)
    except (ValueError, TypeError):
        return float('-inf')


def main(args):
    if args.reference == args.query:
        raise ValueError('Reference and query names must differ')
    associations = read_associations(args.nearest)
    if not associations:
        raise ValueError('No Ubx, vg, fru or ey rows found in nearest-gene table')
    guides = {r['protospacer_id'] for r in associations}
    by_guide = defaultdict(list)
    for a in associations:
        by_guide[a['protospacer_id']].append(a)

    summary = {}
    if args.summary:
        with open_text(args.summary) as fh:
            reader = csv.DictReader(fh, delimiter='\t')
            require_columns(reader, ['protospacerID'], args.summary)
            for r in reader:
                if r['protospacerID'] in guides:
                    summary[r['protospacerID']] = r

    wanted = defaultdict(list)
    with open_text(args.sites) as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        require_columns(reader, ['protospacerID', 'name', 'assembly', 'ref_chr', 'ref_start',
                                 'ref_end', 'site_role', 'synteny_status', 'CFD'], args.sites)
        for r in reader:
            if r['protospacerID'] in guides:
                wanted[r['protospacerID']].append(r)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    assoc_columns = ['gene', 'gene_id', 'protospacer_id', 'strain', 'site_chr',
                     'site_start', 'site_end', 'distance', 'alignment_name', 'target_strand',
                     'gene_chr', 'gene_start', 'gene_end', 'gene_strand',
                     'alignment_found', 'site_role', 'synteny_status', 'CFD', 'mismatches']
    site_columns = ['protospacer_id', 'genes_from_nearest_table', 'assembly', 'alignment_name',
                    'chr', 'start', 'end', 'strand', 'site_role', 'synteny_status',
                    'CFD', 'mismatches', 'protospacer', 'genome_target', 'pam',
                    'source_chr', 'source_start', 'source_end',
                    'design_source_CFD_ref', 'corresponding_source_CFD_query']
    guide_columns = ['gene', 'gene_id', 'protospacer_id', 'associated_unmatched_sites',
                     'reference_gene_associations', 'query_gene_associations',
                     'reference_design_source_found', 'source_chr', 'source_start', 'source_end',
                     'source_status', 'source_CFD', 'source_mismatches',
                     'query_corresponding_source_count', 'query_corresponding_source_statuses',
                     'query_corresponding_source_max_CFD', 'source_delta_CFD_ref_minus_query',
                     'ref_unmatched_count', 'qry_unmatched_count',
                     'reference_sites', 'query_sites', 'guide_summary_n_ref', 'guide_summary_n_qry',
                     'guide_summary_n_ref_unmatched', 'guide_summary_n_qry_unmatched',
                     'audit_class', 'audit_priority', 'audit_note']

    def write_table(name, fields, rows):
        with (outdir / name).open('w', newline='') as f:
            w = csv.DictWriter(f, delimiter='\t', fieldnames=fields, extrasaction='ignore')
            w.writeheader()
            w.writerows(rows)

    genes_by_guide = {g: ','.join(sorted({a['gene'] for a in aa})) for g, aa in by_guide.items()}
    site_rows = []
    for guide in sorted(guides):
        for r in wanted.get(guide, []):
            site_rows.append({
                'protospacer_id': guide, 'genes_from_nearest_table': genes_by_guide[guide],
                'assembly': r['assembly'], 'alignment_name': r['name'],
                'chr': r['ref_chr'], 'start': r['ref_start'], 'end': r['ref_end'],
                'strand': site_strand(r), 'site_role': r['site_role'],
                'synteny_status': r['synteny_status'], 'CFD': r['CFD'],
                'mismatches': r.get('mismatches', ''),
                'protospacer': r.get('protospacer', ''), 'genome_target': r.get('genome_target', ''),
                'pam': r.get('pam', ''), 'source_chr': r.get('source_chr', ''),
                'source_start': r.get('source_start', ''), 'source_end': r.get('source_end', ''),
                'design_source_CFD_ref': r.get('design_source_CFD_ref', ''),
                'corresponding_source_CFD_query': r.get('corresponding_source_CFD_query', ''),
            })
    write_table('all_target_alignments.tsv', site_columns, site_rows)

    association_rows = []
    not_found = 0
    for a in associations:
        # Join on the alignment identifier rather than reconstructing identity by coordinates.
        matches = [r for r in wanted.get(a['protospacer_id'], [])
                   if r['assembly'] == a['strain'] and r['name'] == a['alignment_name']
                   and r['ref_chr'] == a['site_chr']
                   and r['ref_start'] == a['site_start'] and r['ref_end'] == a['site_end']
                   and r['synteny_status'] == 'unmatched'
                   and (a['target_strand'] == '.' or site_strand(r) == a['target_strand'])]
        if len(matches) > 1:
            raise ValueError(f"Ambiguous alignment join for {a['protospacer_id']} / {a['alignment_name']}")
        if not matches:
            not_found += 1
            association_rows.append({**a, 'alignment_found': 'no', 'alignment_name': '',
                                     'site_role': '', 'synteny_status': '', 'CFD': '', 'mismatches': ''})
        for r in matches:
            association_rows.append({**a, 'alignment_found': 'yes', 'alignment_name': r['name'],
                                     'site_role': r['site_role'], 'synteny_status': r['synteny_status'],
                                     'CFD': r['CFD'], 'mismatches': r.get('mismatches', '')})
    write_table('selected_gene_sites.tsv', assoc_columns, association_rows)

    ranked = []
    for gene in GENE_IDS:
        gene_associations = [a for a in associations if a['gene'] == gene]
        for guide in sorted({a['protospacer_id'] for a in gene_associations}):
            associated = [a for a in gene_associations if a['protospacer_id'] == guide]
            records = wanted.get(guide, [])
            sources = [r for r in records if r['assembly'] == args.reference and r['site_role'] == 'design_source']
            corresponding = [r for r in records if r['assembly'] == args.query and r['site_role'] == 'corresponding_source']
            ref_unmatched = sum(r['assembly'] == args.reference and r['synteny_status'] == 'unmatched' for r in records)
            qry_unmatched = sum(r['assembly'] == args.query and r['synteny_status'] == 'unmatched' for r in records)
            source = sources[0] if len(sources) == 1 else None
            source_assoc = bool(source and any(
                a['strain'] == args.reference and a['site_chr'] == source['ref_chr']
                and a['site_start'] == source['ref_start'] and a['site_end'] == source['ref_end']
                and a['alignment_name'] == source['name']
                for a in associated))
            max_qry_cfd = max((score_number(r['CFD']) for r in corresponding), default=float('-inf'))
            src_cfd = score_number(source['CFD']) if source else float('-inf')
            delta = src_cfd - max_qry_cfd if source and corresponding else None
            if len(sources) != 1:
                cls, priority, note = 'SOURCE_RECORD_MISSING_OR_DUPLICATED', 9, f'{len(sources)} design_source rows; check schema/provenance'
            elif source_assoc and source['synteny_status'] == 'unmatched':
                cls, priority, note = 'UNMATCHED_DESIGN_SOURCE_NEAR_GENE', 1, 'Strongest positional candidate; validate homologous sequence and gene/exon overlap'
            elif source_assoc:
                cls, priority, note = 'DESIGN_SOURCE_NEAR_GENE_NOT_UNMATCHED', 2, 'Source overlaps nearest table but does not classify unmatched; investigate'
            elif source['synteny_status'] == 'unmatched':
                cls, priority, note = 'UNMATCHED_DESIGN_SOURCE_ELSEWHERE', 3, 'Design source unmatched but not the site associated with this gene'
            elif delta is not None and delta >= args.min_cfd_drop:
                cls, priority, note = 'MATCHED_SOURCE_CFD_DROP', 4, 'Syntenically matched source shows predicted CFD decrease; source may be outside selected gene'
            else:
                cls, priority, note = 'ALTERNATIVE_SITE_ASSOCIATION', 5, 'Unmatched alignment(s) near gene are not the ISO1 design source'
            if not corresponding and source is not None:
                note += '; no confirmed query corresponding_source record'
            if source and source['synteny_status'] == 'unresolved':
                note += '; source itself unresolved'
            guide_summary = summary.get(guide, {})
            ranked.append({
                'gene': gene, 'gene_id': GENE_IDS[gene], 'protospacer_id': guide,
                'associated_unmatched_sites': len(associated),
                'reference_gene_associations': sum(a['strain'] == args.reference for a in associated),
                'query_gene_associations': sum(a['strain'] == args.query for a in associated),
                'reference_design_source_found': len(sources),
                'source_chr': source['ref_chr'] if source else '',
                'source_start': source['ref_start'] if source else '',
                'source_end': source['ref_end'] if source else '',
                'source_status': source['synteny_status'] if source else '',
                'source_CFD': source['CFD'] if source else '',
                'source_mismatches': source.get('mismatches', '') if source else '',
                'query_corresponding_source_count': len(corresponding),
                'query_corresponding_source_statuses': ','.join(sorted({r['synteny_status'] for r in corresponding})),
                'query_corresponding_source_max_CFD': max_qry_cfd if corresponding else '',
                'source_delta_CFD_ref_minus_query': round(delta, 8) if delta is not None else '',
                'ref_unmatched_count': ref_unmatched, 'qry_unmatched_count': qry_unmatched,
                'reference_sites': sum(r['assembly'] == args.reference for r in records),
                'query_sites': sum(r['assembly'] == args.query for r in records),
                'guide_summary_n_ref': guide_summary.get('n_ref', ''),
                'guide_summary_n_qry': guide_summary.get('n_qry', ''),
                'guide_summary_n_ref_unmatched': guide_summary.get('n_ref_unmatched', ''),
                'guide_summary_n_qry_unmatched': guide_summary.get('n_qry_unmatched', ''),
                'audit_class': cls, 'audit_priority': priority, 'audit_note': note,
            })
    ranked.sort(key=lambda r: (int(r['audit_priority']), r['gene'],
                               -int(r['associated_unmatched_sites']), r['protospacer_id']))
    write_table('candidate_guides.tsv', guide_columns, ranked)
    counts = Counter((r['gene'], r['audit_class']) for r in ranked)
    with (outdir / 'audit_counts.tsv').open('w', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t')
        writer.writerow(['gene', 'audit_class', 'unique_guides'])
        for (gene, classification), count in sorted(counts.items()):
            writer.writerow([gene, classification, count])
    if not_found:
        raise ValueError(f'{not_found} nearest-gene associations not present as unmatched sites; '
                         f'check table/schema: {outdir}/selected_gene_sites.tsv')
    missing_guides = sorted(guides - set(wanted))
    if missing_guides:
        raise ValueError(f'{len(missing_guides)} guide IDs absent from target sites, e.g. {missing_guides[:5]}')
    print(f'{len(associations)} unmatched nearest-gene rows; {len(guides)} unique PAM IDs; '
          f'{len(site_rows)} full target alignment records; {len(ranked)} gene-guide pairs')
    for key, count in sorted(counts.items()):
        print(*key, count, sep='\t')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--nearest', required=True, help='unmatched_nearest_genes.tsv (7-column or extended)')
    p.add_argument('--sites', required=True, help='target_sites.tsv.gz with site_role/synteny_status')
    p.add_argument('--summary', help='Optional guide_targeting_summary.tsv.gz')
    p.add_argument('--outdir', required=True)
    p.add_argument('--reference', default='ISO1_release6')
    p.add_argument('--query', default='BL54591')
    p.add_argument('--min-cfd-drop', type=float, default=0.25)
    main(p.parse_args())
