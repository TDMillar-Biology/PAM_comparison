#!/usr/bin/env python3
"""Exact mean CFD by substitution count, with an intact NGG PAM.

Uniformly choose k distinct positions of a 20-nt protospacer and, at each
position, one of the three different DNA bases. Default: also average uniformly
over the four possible reference bases at every position. --guide instead
conditions on one specific 20-nt ISO1 guide (or 23-nt target with PAM).

This is a theoretical, sequence-uniform expectation, not a genomic estimate.
"""
import argparse
import csv
import math
import pickle
import sys
from pathlib import Path

COMPLEMENT = str.maketrans('ACGT', 'TGCA')
BASES = 'ACGT'

def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mismatch-scores', type=Path,
                   default=Path('mismatch_score.pkl'))
    p.add_argument('--pam-scores', type=Path,
                   default=Path('pam_scores.pkl'))
    p.add_argument('--guide', help='Optional 20-nt guide (or 23-nt guide+PAM)')
    p.add_argument('--max-mismatches', type=int, default=10)
    p.add_argument('--pam', default='GG',
                   help='Genomic PAM suffix used by the existing CFD model (default GG)')
    return p.parse_args()

def main():
    args = parse_args()
    if not 0 <= args.max_mismatches <= 20:
        raise SystemExit('--max-mismatches must be between 0 and 20')
    guide = args.guide.upper().replace('U', 'T') if args.guide else None
    if guide is not None:
        if len(guide) == 23:
            guide = guide[:20]
        if len(guide) != 20 or any(b not in BASES for b in guide):
            raise SystemExit('--guide must contain 20 A/C/G/T bases (or 23 with PAM)')
    with args.mismatch_scores.open('rb') as f:
        mm = pickle.load(f)
    with args.pam_scores.open('rb') as f:
        pam_scores = pickle.load(f)
    pam = args.pam.upper()
    if pam not in pam_scores:
        raise SystemExit(f'PAM suffix {pam!r} not in scoring dictionary')
    position_means = []
    for pos in range(1, 21):
        reference_bases = [guide[pos-1]] if guide else BASES
        penalties = []
        for reference in reference_bases:
            for target in BASES:
                if target == reference:
                    continue
                key = f'r{reference.replace("T", "U")}:d{target.translate(COMPLEMENT)},{pos}'
                if key not in mm:
                    raise SystemExit(f'Missing mismatch weight: {key}')
                penalties.append(mm[key])
        position_means.append(sum(penalties) / len(penalties))
    # Elementary symmetric-polynomial DP, O(20 * max_mismatches).
    # dp[k] sums products across all unordered sets of k distinct positions.
    dp = [1.0] + [0.0] * args.max_mismatches
    for j, mean in enumerate(position_means, 1):
        for k in range(min(j, args.max_mismatches), 0, -1):
            dp[k] += mean * dp[k - 1]
    writer = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    writer.writerow(['substitutions', 'mean_CFD', 'pam_suffix', 'population'])
    for k in range(args.max_mismatches + 1):
        expected = dp[k] / math.comb(20, k) * pam_scores[pam]
        writer.writerow([k, f'{expected:.10f}', pam,
                         'fixed_guide' if guide else 'uniform_reference_bases'])

if __name__ == '__main__':
    main()
