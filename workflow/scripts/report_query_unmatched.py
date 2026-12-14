#!/usr/bin/env python3
"""Report high-scoring query-unmatched alignments of reference-discovered guides.

All positions in output are 0-based half-open in the query assembly. A query
unmatched site is NOT evidence of a novel sequence or a confirmed off-target.
"""
import argparse
import bisect
import collections
import csv
import gzip
import math
from pathlib import Path
from urllib.parse import unquote


def opener(path, mode='rt'):
    return gzip.open(path, mode, newline='') if str(path).endswith('.gz') else open(path, mode, newline='')


def attributes(s):
    a = {}
    for field in s.split(';'):
        field = field.strip()
        if not field:
            continue
        if '=' in field:
            k, v = field.split('=', 1)  # GFF3
            a[k.strip()] = unquote(v.strip().strip('"'))
        else:
            parts = field.split(None, 1)  # GTF / Liftoff: key "value"
            if len(parts) == 2:
                a[parts[0]] = parts[1].strip().strip('"')
    return a


def load_genes(path):
    """Use gene features only, avoiding multiplying transcript/isoform rows."""
    genes = collections.defaultdict(list)
    with opener(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 9 or cols[2] != 'gene':
                continue
            attr = attributes(cols[8]); gid = attr.get('ID') or attr.get('gene_id', '')
            if not gid:
                continue
            name = attr.get('Name') or attr.get('gene_symbol') or attr.get('gene_name') or attr.get('gene') or gid
            # GFF3 is 1-based inclusive. Output/queries are BED-like 0-based half-open.
            start, end = int(cols[3]) - 1, int(cols[4])
            genes[cols[0]].append((start, end, gid, name, cols[6]))
    for chrom in genes:
        genes[chrom].sort()
    if not genes:
        raise ValueError('No gene features with recognized gene identifiers found in BL54591 Liftoff annotation')
    return genes


def build_indices(genes):
    # Start-sorted gene intervals. Prefix max end ensures overlap search is correct
    # even for deeply nested genes; no interval-tree dependency.
    result = {}
    for chrom, arr in genes.items():
        starts = [g[0] for g in arr]
        maxends = []
        maximum = -1
        for g in arr:
            maximum = max(maximum, g[1]); maxends.append(maximum)
        result[chrom] = (arr, starts, maxends)
    return result


def vicinity(index, chrom, start, end, max_dist):
    if chrom not in index:
        return []
    genes, starts, maxends = index[chrom]
    # Distance=0 when intervals overlap, otherwise gap between them.
    hi = bisect.bisect_right(starts, end + max_dist)
    lo = bisect.bisect_left(maxends, start - max_dist, 0, hi)
    hits = []
    for gs, ge, gid, name, strand in genes[lo:hi]:
        dist = max(gs - end, start - ge, 0)
        if dist <= max_dist:
            hits.append((dist, gid, name, gs, ge, strand))
    hits.sort(key=lambda r: (r[0], r[1]))
    return hits


def parse_float(value):
    try:
        v = float(value)
        return v if math.isfinite(v) else None
    except (ValueError, TypeError):
        return None


def source_assignments(path, ref_name, guides):
    """Resolve only the qualifying guides. Input order is irrelevant."""
    states = dict.fromkeys(guides, 'missing')
    with opener(path) as f:
        rows = csv.reader(f, delimiter='\t')
        header = next(rows)
        assembly = header.index('assembly')
        role = header.index('site_role')
        guide = header.index('protospacerID')
        block = header.index('syntenic_block')
        for row in rows:
            if row[assembly] != ref_name or row[role] != 'design_source':
                continue
            gid = row[guide]
            if gid not in states:
                continue
            if states[gid] != 'missing':
                raise ValueError(f'Duplicate design source for {gid}')
            states[gid] = 'unresolved' if row[block] in ('', 'NA') else 'assigned'
    return states


def new_gene():
    return dict(n_sites=0, guides=set(), loci=set(), best_cfd=-1., best_row=None, in_gene_sites=0)


def add_gene_hits(agg, r, matches):
    chrom, start, end = r['ref_chr'], int(r['ref_start']), int(r['ref_end'])
    cfd = float(r['CFD'])
    # One target may associate with >1 gene; count it once per gene,
    # but never sum gene-specific counts as genome-wide unique sites.
    for distance, gene_id, gene_name, gene_start, gene_end, gene_strand in matches:
        key = (chrom, gene_id, gene_name, gene_start, gene_end, gene_strand)
        acc = agg[key]
        acc['n_sites'] += 1
        acc['guides'].add(r['protospacerID'])
        acc['loci'].add((start, end))
        if distance == 0: acc['in_gene_sites'] += 1
        if cfd > acc['best_cfd']:
            acc['best_cfd'] = cfd
            acc['best_row'] = (r['protospacerID'], r['name'], start, end, distance)


def write_rankings(agg, genes, shortlist, limit):
    gene_cols = ['rank','gene_id','gene_name','chrom','gene_start','gene_end','gene_strand',
                 'n_unmatched_hit_rows','n_distinct_guides','n_distinct_hit_intervals',
                 'n_gene_body_hit_rows','max_cfd','example_guide','example_alignment',
                 'example_hit_start','example_hit_end','example_gene_distance_bp']
    ranking = sorted(agg.items(), key=lambda it: (-len(it[1]['guides']),
                     -it[1]['n_sites'], -it[1]['best_cfd'], it[0][1]))
    def formatted(k, v, rank):
        chrom,gid,name,start,end,strand = k
        pg, alignment, hs, he, distance = v['best_row']
        return dict(rank=rank, gene_id=gid, gene_name=name, chrom=chrom,
                    gene_start=start, gene_end=end, gene_strand=strand,
                    n_unmatched_hit_rows=v['n_sites'],n_distinct_guides=len(v['guides']),
                    n_distinct_hit_intervals=len(v['loci']),
                    n_gene_body_hit_rows=v['in_gene_sites'],max_cfd=f"{v['best_cfd']:.6g}",
                    example_guide=pg,example_alignment=alignment,
                    example_hit_start=hs,example_hit_end=he,example_gene_distance_bp=distance)
    for path, entries in ((genes, ranking), (shortlist, ranking[:limit])):
        with open(path,'w',newline='') as fh:
            w = csv.DictWriter(fh, delimiter='\t',fieldnames=gene_cols,lineterminator='\n')
            w.writeheader()
            for i,(k,v) in enumerate(entries,1): w.writerow(formatted(k,v,i))
    return len(ranking)


def split_report(a, index):
    # The combined output is small. Keep it unchanged for existing validators.
    with opener(a.out_sites) as f:
        reader = csv.DictReader(f, delimiter='\t')
        sites = list(reader)
        columns = reader.fieldnames + ['source_status']
    states = source_assignments(a.sites, a.ref_name, (s['protospacerID'] for s in sites))
    folder = Path(a.out_genes).parent
    groups = ('assigned', 'unresolved', 'missing')
    summaries = []
    with opener(folder / 'sites_by_source.tsv.gz', 'wt') as f:
        writer = csv.DictWriter(f, fieldnames=columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for site in sites:
            site['source_status'] = states[site['protospacerID']]
            writer.writerow(site)
    for status in groups:
        subset = [s for s in sites if s['source_status'] == status]
        agg = collections.defaultdict(new_gene)
        for site in subset:
            matches = vicinity(index, site['ref_chr'], int(site['ref_start']),
                               int(site['ref_end']), a.max_gene_distance)
            add_gene_hits(agg, site, matches)
        if status != 'missing':
            write_rankings(agg, folder / f'gene_summary_{status}.tsv',
                           folder / f'top_genes_{status}.tsv', a.top_genes)
        summaries.append([status, len(subset), len({r['protospacerID'] for r in subset}),
                          sum(int(r['genes_within_window']) > 0 for r in subset), len(agg)])
    if sum(row[1] for row in summaries) != len(sites):
        raise ValueError('Source status counts do not reconcile')
    with open(folder / 'source_summary.tsv', 'w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['source_status', 'hits', 'distinct_guides', 'hits_near_genes', 'genes'])
        writer.writerows(summaries)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sites', required=True)
    p.add_argument('--genes-gff3', required=True)
    p.add_argument('--query-name', default='BL54591')
    p.add_argument('--min-cfd', type=float, default=0.8)
    p.add_argument('--max-gene-distance', type=int, default=5000)
    p.add_argument('--top-genes', type=int, default=20)
    p.add_argument('--out-sites', required=True)
    p.add_argument('--out-genes', required=True)
    p.add_argument('--out-shortlist', required=True)
    p.add_argument('--out-summary', required=True)
    p.add_argument('--ref-name', default='ISO1_release6')
    p.add_argument('--split-sources', action='store_true')
    a = p.parse_args()
    if a.ref_name == a.query_name:
        p.error('Reference and query must have distinct labels')
    if not 0 <= a.min_cfd <= 1 or a.max_gene_distance < 0:
        p.error('invalid CFD threshold or gene distance')
    index = build_indices(load_genes(a.genes_gff3))
    site_cols = ['protospacerID', 'name', 'assembly', 'ref_chr', 'ref_start', 'ref_end',
                 'CFD', 'mismatches', 'pam', 'protospacer', 'genome_target', 'site_class',
                 'source_chr', 'source_start', 'source_end', 'source_strand',
                 'source_pam', 'design_source_CFD_ref', 'corresponding_source_CFD_query',
                 'nearest_gene_id', 'nearest_gene_name', 'distance_to_gene_bp',
                 'nearest_gene_start', 'nearest_gene_end', 'nearest_gene_strand',
                 'genes_within_window', 'gene_body_overlap']
    counts = collections.Counter()
    agg = collections.defaultdict(new_gene)
    seen_alignments = set()
    for path in (a.out_sites, a.out_genes, a.out_shortlist, a.out_summary):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
    with opener(a.sites) as src, opener(a.out_sites, 'wt') as dst:
        reader = csv.DictReader(src, delimiter='\t')
        required = {'protospacerID','name','assembly','ref_chr','ref_start','ref_end','CFD','site_class'}
        if not reader.fieldnames or not required <= set(reader.fieldnames):
            raise ValueError(f'Missing required columns in target_sites: {sorted(required-set(reader.fieldnames or []))}')
        writer = csv.DictWriter(dst, fieldnames=site_cols, delimiter='\t', extrasaction='ignore', lineterminator='\n')
        writer.writeheader()
        for r in reader:
            counts['all_alignment_rows'] += 1
            if r['assembly'] != a.query_name:
                continue
            counts['query_alignment_rows'] += 1
            if r['site_class'] != 'query_unmatched':
                continue
            counts['query_unmatched_rows'] += 1
            cfd = parse_float(r['CFD'])
            if cfd is None or cfd < a.min_cfd:
                continue
            counts['qualifying_rows'] += 1
            # Alignment names are unique within an assembly; guard duplicate rows.
            if r['name'] in seen_alignments:
                raise ValueError(f"Duplicate query alignment name: {r['name']}")
            seen_alignments.add(r['name'])
            chrom = r['ref_chr']; start = int(r['ref_start']); end = int(r['ref_end'])
            if end <= start:
                raise ValueError(f"Invalid BED interval: {r['name']}")
            matches = vicinity(index, chrom, start, end, a.max_gene_distance)
            record = dict(r)
            if matches:
                d, gid, gname, gs, ge, strand = matches[0]
                record.update(nearest_gene_id=gid, nearest_gene_name=gname,
                              distance_to_gene_bp=d, nearest_gene_start=gs,
                              nearest_gene_end=ge, nearest_gene_strand=strand,
                              genes_within_window=len(matches), gene_body_overlap=int(d == 0))
                counts['rows_near_gene'] += 1
                if d == 0: counts['rows_overlapping_gene'] += 1
                add_gene_hits(agg, r, matches)
            else:
                record.update(nearest_gene_id='NA', nearest_gene_name='NA',
                              distance_to_gene_bp='NA', nearest_gene_start='NA',
                              nearest_gene_end='NA', nearest_gene_strand='NA',
                              genes_within_window=0, gene_body_overlap=0)
            writer.writerow({k:record.get(k, 'NA') for k in site_cols})
    write_rankings(agg, a.out_genes, a.out_shortlist, a.top_genes)
    if a.split_sources:
        split_report(a, index)
    with open(a.out_summary,'w') as fh:
        fh.write(f'Rule 13: reference-derived guide alignments unmatched in {a.query_name}\n')
        fh.write(f'Input: {a.sites}\nCFD threshold: >= {a.min_cfd}\n')
        fh.write(f'Gene proximity: overlap or within {a.max_gene_distance} bp of BL54591 Liftoff gene\n\n')
        for key in ['all_alignment_rows','query_alignment_rows','query_unmatched_rows',
                    'qualifying_rows','rows_near_gene','rows_overlapping_gene']:
            fh.write(f'{key}\t{counts[key]}\n')
        fh.write(f'annotated_genes_with_hits\t{len(agg)}\n')
        fh.write('\nInterpretation: these are detectable BL54591 target alignments of ISO1-derived guides\n')
        fh.write('without a qualifying ISO1 syntenic partner under Rule 07. They are NOT\n')
        fh.write('necessarily lineage-specific sites, absent ISO1 sequences, experimentally\n')
        fh.write('validated cleavage sites, or independently discovered BL54591 guides.\n')
        fh.write('Coordinates: 0-based, half-open on BL54591 main scaffolds (not ISO1 coordinates).\n')
        fh.write('Gene counts can overlap because each alignment may be near multiple genes.\n')
    print(f'Wrote {counts["qualifying_rows"]} qualifying BL54591 sites and {len(agg)} gene summaries')


if __name__ == '__main__':
    main()
