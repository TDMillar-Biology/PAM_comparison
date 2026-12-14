## using bowties -m supresses the outputs for PAMs that hit more than (int) times in the mapping
## if you pair that with --max, you write a fasta of these supressed mappings to PATH as .fasta
## because both genomes have ~150k supressed hits, I want to compare the overlap. 

from Bio import SeqIO
import argparse
from pathlib import Path

def jaccard_similarity(set_a, set_b):
    if not set_a and not set_b:
        return 1.0  # Both sets are empty
    intersection = len(set_a & set_b)
    union = len(set_a | set_b)
    return intersection / union

def get_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--ref_suppressed_fasta", type=Path, required=True,
                        help="Supressed PAMs from reference (--max PATH from bowtie)")
    parser.add_argument("--qry_suppressed_fasta", type=Path, required=True,
                        help="Supressed PAMs from query (--max PATH from bowtie)")
    parser.add_argument(
    "--output",
    type=Path,
    required=True,
    help="Output file containing differentially suppressed PAM IDs"
    )
    args = parser.parse_args()
    return args

def main():
    args = get_args()
    ref_set = set()
    qry_set = set()

    with open(args.ref_suppressed_fasta) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            ref_set.add(record.id)

    with open(args.qry_suppressed_fasta) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            qry_set.add(record.id)

    symmetric_difference = ref_set ^ qry_set

    args.output.parent.mkdir(parents=True, exist_ok=True)

    with args.output.open("w") as out:
        for pam_id in sorted(symmetric_difference):
            out.write(f"{pam_id}\n")

    print(f"ISO1 suppressed: {len(ref_set):,}")
    print(f"BL54591 suppressed: {len(qry_set):,}")
    print(f"Suppressed in both: {len(ref_set & qry_set):,}")
    print(f"Differentially suppressed: {len(symmetric_difference):,}")
    print(f"Jaccard similarity: {jaccard_similarity(ref_set, qry_set):.6f}")



if __name__ == '__main__':
    main()