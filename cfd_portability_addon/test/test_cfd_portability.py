import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / 'workflow/scripts/summarize_cfd_portability.py'


class TestPortability(unittest.TestCase):
    def test_outputs(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            counts = d / 'counts.tsv'
            counts.write_text('protospacerID\tn_ref_all\tn_qry_all\tn_ref_0.2\tn_qry_0.2\tn_ref_0.5\tn_qry_0.5\tn_ref_0.8\tn_qry_0.8\nPAM_1\t1\t1\t1\t1\t1\t1\t1\t0\nPAM_2\t1\t1\t1\t1\t1\t1\t1\t1\nPAM_3\t1\t0\t1\t0\t1\t0\t1\t0\n')
            cand = d / 'candidate.tsv'
            cand.write_text('gene\tprotospacer_id\taudit_class\tsource_chr\tsource_start\tsource_end\nUbx\tPAM_1\tUNMATCHED_DESIGN_SOURCE_NEAR_GENE\t3R\t100\t123\nvg\tPAM_2\tALTERNATIVE_SITE_ASSOCIATION\t2R\t200\t223\n')
            summary, ids, output = (d / n for n in ('summary.tsv', 'ids.txt', 'candidates.tsv'))
            subprocess.run([sys.executable, SCRIPT, '--guide-counts', counts, '--candidates', cand, '--summary', summary, '--zero-query-ids', ids, '--candidate-table', output], check=True, capture_output=True)
            with open(summary) as f:
                r = list(csv.DictReader(f, delimiter='\t'))
            self.assertEqual([int(x['no_query_target']) for x in r], [1, 1, 2])
            self.assertEqual(ids.read_text().splitlines(), ['PAM_1', 'PAM_3'])
            with open(output) as f:
                got = list(csv.DictReader(f, delimiter='\t'))
            self.assertEqual(len(got), 2)
            self.assertEqual(got[0]['has_query_target_at_max_threshold'], 'False')


if __name__ == '__main__':
    unittest.main()
