#!/usr/bin/env python3
"""Recover homologous BL54591 sequences for ISO1 guide intervals via minimap2 SAM.

Gene FASTAs are in gene orientation; original guide BED positions are genomic.
The script reports all selected guides, including those not covered by an alignment.
No CFD scores are inferred for gapped targets.
"""
import argparse
import csv
from collections import Counter
from pathlib import Path

import pysam

COMP = str.maketrans("ACGTNacgtn-", "TGCANtgcan-")


def revcomp(s):
    return s.translate(COMP)[::-1]


def fasta_one(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    raise ValueError(f"Expected one sequence in {path}")
                name = line[1:].split()[0]
            else:
                seq.append(line.upper())
    if name is None:
        raise ValueError(f"Empty FASTA: {path}")
    return name, "".join(seq)


def fasta_dict(path):
    d = {}
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    if name in d:
                        raise ValueError(f"Duplicate FASTA ID {name}")
                    d[name] = "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            elif line:
                parts.append(line)
    if name is not None:
        if name in d:
            raise ValueError(f"Duplicate FASTA ID {name}")
        d[name] = "".join(parts).upper()
    return d


def bed_one(path):
    with open(path) as fh:
        rows = [ln.strip().split("\t") for ln in fh if ln.strip() and not ln.startswith("#")]
    if len(rows) != 1 or len(rows[0]) < 3:
        raise ValueError(f"Expected a single BED interval in {path}")
    r = rows[0]
    return r[0], int(r[1]), int(r[2]), r[5] if len(r) > 5 else "+"


def guide_bed(path):
    d = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                raise ValueError(f"Guide BED requires >= 4 columns: {line}")
            chrom, start, end, guide = f[:4]
            if guide in d:
                raise ValueError(f"Duplicate guide {guide} in BED")
            d[guide] = (chrom, int(start), int(end))
    return d


def read_alignments(path, ref_name, query_name, ref_seq, query_seq):
    alignments = []
    with pysam.AlignmentFile(path, "r") as sam:
        for aln in sam.fetch(until_eof=True):
            if aln.is_unmapped or aln.is_secondary:
                continue
            if aln.reference_name != ref_name or aln.query_name != query_name:
                raise ValueError(f"Unexpected SAM pair {aln.query_name} -> {aln.reference_name}")
            if aln.is_reverse:
                raise ValueError("Reverse minimap2 gene alignment: review gene strand orientation")
            # Supplementary SAM records may HARD-clip their unaligned flanks.
            # Positions in the original query gene therefore include the leading
            # hard-clipped sequence, even though it is absent from SAM SEQ.
            cigar = aln.cigartuples or []
            left_hard = cigar[0][1] if cigar and cigar[0][0] == 5 else 0
            right_hard = cigar[-1][1] if cigar and cigar[-1][0] == 5 else 0
            if left_hard + aln.query_length + right_hard != len(query_seq):
                raise ValueError("SAM query length (including hard clips) differs from query FASTA")
            if aln.query_sequence.upper() != query_seq[left_hard:len(query_seq)-right_hard if right_hard else None]:
                raise ValueError("SAM query bases differ from corresponding gene FASTA segment")
            # Build 0-based reference-to-query coordinate mapping directly from CIGAR.
            # Insertions are stored at their reference-coordinate boundary.
            posmap = {}
            insertions = {}
            r, q = aln.reference_start, left_hard
            for op, n in aln.cigartuples or []:
                if op in (0, 7, 8):  # M, =, X
                    for i in range(n):
                        posmap[r + i] = q + i
                    r += n
                    q += n
                elif op == 1:  # query insertion relative to ISO1
                    insertions.setdefault(r, []).append(query_seq[q:q+n])
                    q += n
                elif op == 2:  # query deletion relative to ISO1
                    for i in range(n):
                        posmap[r + i] = None
                    r += n
                elif op == 3:  # skipped reference bases: do not infer DNA homology
                    r += n
                elif op == 4:  # soft-clipped sequence
                    q += n
                elif op in (5, 6):  # hard clip, padding
                    pass
                else:
                    raise ValueError(f"Unsupported CIGAR op {op}")
            if r != aln.reference_end:
                raise ValueError("CIGAR / alignment reference-end disagreement")
            alignments.append((aln, posmap, insertions))
    return alignments


def project(ref_seq, query_seq, lo, hi, alignments):
    # Require one alignment segment to cover all 23 ISO1 bases; no splicing across
    # disjoint chains or guessing from gene length.
    candidates = [(a, m, ins) for a, m, ins in alignments
                  if a.reference_start <= lo and a.reference_end >= hi and
                  all(p in m for p in range(lo, hi))]
    if not candidates:
        return None, "not_covered_by_single_alignment"
    if len(candidates) > 1:
        return None, "ambiguous_multiple_alignments"
    aln, mapping, insertions = candidates[0]
    ref_chars, qry_chars, qry_pos = [], [], []
    for p in range(lo, hi):
        ref_chars.append(ref_seq[p])
        q = mapping[p]
        qry_chars.append("-" if q is None else query_seq[q])
        if q is not None:
            qry_pos.append(q)
        # Insertion after position p occurs at reference boundary p+1.
        # Do not attach insertions on either outside boundary of the 23 bp interval.
        if lo < p+1 < hi:
            ins = "".join(insertions.get(p+1, []))
            if ins:
                ref_chars.extend("-" * len(ins))
                qry_chars.extend(ins)
                # CIGAR mapping ensures the insertions are from this alignment.
    return ("".join(ref_chars), "".join(qry_chars), qry_pos, aln.mapping_quality), "ok"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("sam", "ref-fasta", "query-fasta", "ref-bed", "query-bed",
                "guides-fasta", "guides-bed", "candidate-tsv", "out-report",
                "out-tsv", "out-summary", "gene-name"):
        p.add_argument("--" + arg, required=True)
    p.add_argument("--expected-guides", type=int, required=True)
    return p.parse_args()


def main():
    a = parse_args()
    ref_name, ref = fasta_one(a.ref_fasta)
    query_name, query = fasta_one(a.query_fasta)
    ref_chrom, ref_start, ref_end, ref_strand = bed_one(a.ref_bed)
    qry_chrom, qry_start, qry_end, qry_strand = bed_one(a.query_bed)
    if ref_end - ref_start != len(ref) or qry_end - qry_start != len(query):
        raise ValueError("Gene BED length does not match FASTA; cannot project coordinates")
    if ref_strand not in ("+", "-") or qry_strand not in ("+", "-"):
        raise ValueError("Strand missing from gene BED")
    if ref_strand != qry_strand:
        raise ValueError("Gene orientations differ; inspect Liftoff annotations")
    guides = fasta_dict(a.guides_fasta)
    coords = guide_bed(a.guides_bed)
    if set(guides) != set(coords) or len(guides) != a.expected_guides:
        raise ValueError(f"Expected {a.expected_guides} matching guide BED and FASTA IDs; "
                         f"found FASTA={len(guides)}, BED={len(coords)}")
    with open(a.candidate_tsv) as handle:
        cd = csv.DictReader(handle, delimiter="\t")
        candidate_rows = {r["protospacer_id"]: r for r in cd if r["gene"] == a.gene_name}
    alignments = read_alignments(a.sam, ref_name, query_name, ref, query)
    if not alignments:
        raise ValueError("No minimap2 alignments available")

    records = []
    counts = Counter()
    for guide_id in sorted(guides, key=lambda g: (coords[g][1], coords[g][2], g)):
        chrom, start, end = coords[guide_id]
        original = guides[guide_id]
        # Candidate discovery used a near-gene window, not gene-body containment.
        # Keep flanking guides in the output, but do not manufacture a projection
        # from gene FASTAs that do not contain their reference interval.
        if chrom != ref_chrom or not (ref_start <= start < end <= ref_end):
            status = "outside_iso1_gene_interval"
            counts[status] += 1
            metadata = candidate_rows.get(guide_id, {})
            records.append(dict(
                protospacer_id=guide_id, gene=a.gene_name, status=status,
                ref_bed=f"{chrom}:{start}-{end}", query_bed="",
                orientation="not_determined", original=original,
                iso1_aligned="", query_aligned="",
                substitutions="", inserted_query_bases="",
                deleted_query_bases="", iso1_pam=original[-3:],
                homologous_query_pam_columns="", mapq="",
                n_ref_all=metadata.get("n_ref_all", ""),
                n_qry_all=metadata.get("n_qry_all", ""),
                n_qry_0_8=metadata.get("n_qry_0.8", "")
            ))
            continue
        if end - start != 23 or len(original) != 23:
            raise ValueError(f"Expected full 23-nt source target for {guide_id}; "
                             f"BED={end-start}, FASTA={len(original)}")
        if ref_strand == "+":
            lo, hi = start - ref_start, end - ref_start
        else:
            lo, hi = ref_end - end, ref_end - start
        source_gene = ref[lo:hi]
        if original == source_gene:
            orientation = "gene_forward"
        elif original == revcomp(source_gene):
            orientation = "gene_reverse"
        else:
            raise ValueError(f"Discovery sequence does not match reference for {guide_id}")
        result, status = project(ref, query, lo, hi, alignments)
        iso_aln, qry_aln, qbed, mapq = "", "", "", ""
        mismatches, insertions, deletions, pam_iso, pam_query = "", "", "", original[-3:], ""
        if result is not None:
            iso_aln, qry_aln, qp, mapq = result
            if orientation == "gene_reverse":
                iso_aln, qry_aln = revcomp(iso_aln), revcomp(qry_aln)
            if iso_aln.replace("-", "") != original:
                raise ValueError(f"Orientation/sequence mismatch in projected guide {guide_id}")
            mismatches = sum(x != y for x, y in zip(iso_aln, qry_aln) if x != "-" and y != "-")
            insertions = sum(x == "-" and y != "-" for x, y in zip(iso_aln, qry_aln))
            deletions = sum(x != "-" and y == "-" for x, y in zip(iso_aln, qry_aln))
            # query PAM bases aligned to the last three original reference bases.
            ref_idx, pseq = 0, []
            for x, y in zip(iso_aln, qry_aln):
                if x != "-":
                    if ref_idx >= 20:
                        pseq.append(y)
                    ref_idx += 1
            pam_query = "".join(pseq)
            if qp:
                # Query gene FASTA is in gene orientation. Convert min/max to
                # chromosome BED regardless of genomic strand.
                qlo, qhi = min(qp), max(qp) + 1
                if qry_strand == "+":
                    qbed = f"{qry_chrom}:{qry_start + qlo}-{qry_start + qhi}"
                else:
                    qbed = f"{qry_chrom}:{qry_end - qhi}-{qry_end - qlo}"
            status = "indel_or_alignment_gap" if insertions or deletions else ("substitutions" if mismatches else "identical")
        counts[status] += 1
        metadata = candidate_rows.get(guide_id, {})
        records.append(dict(
            protospacer_id=guide_id, gene=a.gene_name, status=status,
            ref_bed=f"{chrom}:{start}-{end}", query_bed=qbed,
            orientation=orientation, original=original,
            iso1_aligned=iso_aln, query_aligned=qry_aln,
            substitutions=mismatches, inserted_query_bases=insertions,
            deleted_query_bases=deletions, iso1_pam=pam_iso,
            homologous_query_pam_columns=pam_query,
            mapq=mapq, n_ref_all=metadata.get("n_ref_all", ""),
            n_qry_all=metadata.get("n_qry_all", ""),
            n_qry_0_8=metadata.get("n_qry_0.8", "")
        ))

    Path(a.out_report).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out_report, "w") as fh:
        for r in records:
            fh.write(f'{r["protospacer_id"]}  ISO1 {r["ref_bed"]} (BED), query '
                     f'{r["query_bed"] or "unresolved"} (BED)  {r["status"]}\n')
            if r["iso1_aligned"]:
                fh.write(f'ISO1     {r["iso1_aligned"]}\nBL54591  {r["query_aligned"]}\n')
            fh.write(f'Original {r["original"]}  [guide orientation: {r["orientation"]}; '
                     f'ISO1-PAM: {r["iso1_pam"]}; '
                     f'BL54591 homologous PAM columns: {r["homologous_query_pam_columns"] or "unresolved"}]\n\n')
    with open(a.out_tsv, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(records[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(records)
    with open(a.out_summary, "w") as fh:
        fh.write(f"gene\t{a.gene_name}\nselected_guides\t{len(records)}\n")
        fh.write(f"sam_segments\t{len(alignments)}\n")
        for k, v in sorted(counts.items()):
            fh.write(f"{k}\t{v}\n")
    print(f"{a.gene_name}: {len(records)} guides; " + ", ".join(f"{k}={v}" for k, v in sorted(counts.items())))


if __name__ == "__main__":
    main()
