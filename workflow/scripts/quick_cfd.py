#!/usr/bin/env python3
"""Score an original SpCas9 guide against an ungapped genomic target using CFD.

Uses the same mismatch-key convention and PAM lookup as the project's
alignment-scoring script. Writes one TSV record (with header) to stdout.
"""
import argparse
import csv
import pickle
import sys
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(
        description="Calculate Doench CFD for one sgRNA and genomic DNA target.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("sgrna", help="Original guide, 20-nt spacer or 23-nt spacer+PAM (5' to 3').")
    parser.add_argument("dna", help="Homologous genomic DNA target, 23 nt (20-nt protospacer + 3-nt PAM), in guide orientation.")
    parser.add_argument("label", nargs="?", default=".", help="Optional record or PAM ID.")
    parser.add_argument("--mismatch-scores", type=Path, default=Path("mismatch_score.pkl"),
                        help="Mismatch-score pickle (Doench et al. 2016).")
    parser.add_argument("--pam-scores", type=Path, default=Path("pam_scores.pkl"),
                        help="PAM-score pickle (Doench et al. 2016).")
    return parser.parse_args()


def revcom(sequence):
    complements = {"A": "T", "C": "G", "G": "C", "T": "A", "U": "A", "N": "N"}
    return "".join(complements.get(base, "N") for base in reversed(sequence))


def calc_cfd(wt, sg, pam, mismatch_scores, pam_scores):
    """Mirror original pipeline: wt=original guide; sg=genomic protospacer."""
    score = 1.0
    wt_u = wt.replace("T", "U")
    sg_u = sg.replace("T", "U")
    for i, (w, s) in enumerate(zip(wt_u, sg_u), start=1):
        if w != s:
            key = f"r{w}:d{revcom(s)},{i}"
            score *= mismatch_scores[key]
    score *= pam_scores[pam]
    return score


def main():
    args = parse_args()
    guide = args.sgrna.upper().replace("U", "T")
    target = args.dna.upper().replace("U", "T")
    if len(guide) not in (20, 23):
        raise SystemExit("ERROR: sgrna must be 20 nt or 23 nt (20-nt spacer plus PAM).")
    if len(guide) == 23:
        guide = guide[:20]  # source PAM is not part of the CFD mismatch comparison
    if not set(guide) <= set("ACGT"):
        raise SystemExit("ERROR: sgrna spacer must contain only A/C/G/T.")
    if "-" in target or len(target) != 23 or not set(target) <= set("ACGT"):
        raise SystemExit("ERROR: dna must be an ungapped 23-nt A/C/G/T target. Indels require separate treatment.")

    protospacer = target[:20]
    pam = target[20:23]
    mismatch_count = sum(g != t for g, t in zip(guide, protospacer))
    try:
        with args.mismatch_scores.open("rb") as handle:
            mismatch_scores = pickle.load(handle)
        with args.pam_scores.open("rb") as handle:
            pam_scores = pickle.load(handle)
    except (OSError, pickle.UnpicklingError) as exc:
        raise SystemExit(f"ERROR: Cannot load CFD parameters: {exc}") from exc

    pam_key = pam[1:3]  # matches original script's genomic_seq[21:23]
    status = "scored"
    try:
        score = calc_cfd(guide, protospacer, pam_key, mismatch_scores, pam_scores)
    except KeyError as exc:
        status = f"missing_parameter:{exc.args[0]}"
        score = "NA"

    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["label", "sgrna", "dna", "protospacer_mismatches", "pam", "canonical_NGG", "CFD", "status"])
    writer.writerow([args.label, guide, target, mismatch_count, pam, str(pam[1:] == "GG"), score, status])


if __name__ == "__main__":
    main()
