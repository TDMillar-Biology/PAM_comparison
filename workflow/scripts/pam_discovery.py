#!/usr/bin/env python3
"""Discover ISO1-derived 23-mers from a masked reference genome.

Input sequences must retain their original chromosome lengths.
All coordinates are genomic, zero-based, and half-open.

Outputs include guide sequences (FASTA), genomic intervals (BED6),
and guide provenance (TSV), linked by a shared protospacerID.
"""

import re
import argparse
import csv

from Bio import SeqIO
from Bio.Seq import Seq

# Overlapping matches: lookahead does not consume the 23-mer, so adjacent PAMs
# are not accidentally skipped. Lowercase masked bases are intentionally rejected.
FWD_PATTERN = re.compile(r'(?=([ACGT]{21}GG))')
REV_PATTERN = re.compile(r'(?=(CC[ACGT]{21}))')

def discover_pams(fasta_path):
    """
    Generator to yield each 23-mer with genomic coordinates and its orientation.
    """
    with open(fasta_path) as fasta_handle:
        for record in SeqIO.parse(fasta_handle, "fasta"): # iterate over fasta entries
            chrom = record.id
            seq = str(record.seq)  # Do not .upper(): that would undo soft masking.

            for m in FWD_PATTERN.finditer(seq):
                yield {"chrom": chrom, "start": m.start(1), "end": m.end(1),
                       "sequence": m.group(1), "strand": "+"}
                
            for m in REV_PATTERN.finditer(seq):
                # On '-' strand the source interval is CCN+20nt; its reverse
                # complement is the usual 20nt-spacer + NGG guide orientation.
                oriented = str(Seq(m.group(1)).reverse_complement())
                yield {"chrom": chrom, "start": m.start(1), "end": m.end(1),
                       "sequence": oriented, "strand": "-"}


def write_outputs(pam_generator, prefix):
    """
    Write FASTA, genomic-coordinate BED and a joined provenance TSV.
    """
    fasta_path, bed_path, manifest_path = (
        f"{prefix}.fa", f"{prefix}.bed", f"{prefix}.tsv"
    )
    fields = ["protospacerID", "source_chr", "source_start", "source_end",
              "source_strand", "guide_23mer", "guide_20mer", "source_pam"]
    count = 0

    # Write all three outputs in a single pass over the generator.
    with (open(fasta_path, "w") as fa,
          open(bed_path, "w") as bed,
          open(manifest_path, "w", newline="") as manifest):
        # manifest header
        writer = csv.DictWriter(manifest, fieldnames=fields, delimiter="\t")
        writer.writeheader()

        for p in pam_generator:
            count += 1
            name = f"PAM_{count}" # original assignment of PAM_ID
            seq = p["sequence"]

            if len(seq) != 23:
                raise AssertionError(f"Unexpected {len(seq)}-nt guide for {name}")
            
            # Write this PAM to fasta, bed, tsv
            fa.write(f">{name}\n{seq}\n")
            bed.write(f"{p['chrom']}\t{p['start']}\t{p['end']}\t{name}\t0\t{p['strand']}\n")
            writer.writerow({
                "protospacerID": name, "source_chr": p["chrom"],
                "source_start": p["start"],
                "source_end": p["end"],
                "source_strand": p["strand"],
                "guide_23mer": seq, "guide_20mer": seq[:20],
                "source_pam": seq[21:23],
            })

    print(f"Wrote {fasta_path}")
    print(f"Wrote {bed_path}")
    print(f"Wrote {manifest_path}")
    return count


def main():
    parser = argparse.ArgumentParser(description="Discover masked-aware Cas9 PAM-adjacent 23mers")
    parser.add_argument("-i", "--input", required=True,
                        help="Full-length ISO1 FASTA with non-euchromatin hard-masked")
    parser.add_argument("-o", "--outprefix", required=True)
    args = parser.parse_args()

    pams = discover_pams(args.input) # pam generator from regex search
    total = write_outputs(pams, args.outprefix)
    
    print(f"[INFO] Discovered {total:,} PAM sites")


if __name__ == "__main__":
    main()
