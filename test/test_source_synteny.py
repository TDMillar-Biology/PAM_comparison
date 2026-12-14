"""Regression test for Rule 08. All records are synthetic."""
import csv
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'workflow/scripts/cfd_threshold_sensitivity.py'
SITES = """protospacerID assembly CFD site_role syntenic_block synteny_status
a BL54591 0.8 other_target 10 unmatched
b BL54591 1 corresponding_source 11 matched
a ISO1_release6 0 design_source NA unresolved
c BL54591 1 other_target 12 unmatched
a BL54591 0.1 other_target 13 unmatched
b ISO1_release6 1 design_source 0 matched
b BL54591 0.9 other_target 14 unmatched
b BL54591 0.3 other_target NA unresolved
c ISO1_release6 1 alternative 11 unmatched
d ISO1_release6 1 design_source 15 unmatched
""".replace(' ', '\t')


class SourceTest(unittest.TestCase):
    def test_audit(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with gzip.open(root/'sites.gz', 'wt') as out:
                out.write(SITES)
            subprocess.run([sys.executable, SCRIPT, '--sites', 'sites.gz', '--ref', 'ISO1_release6',
                            '--query', 'BL54591', '--summary', 'summary', '--guide-counts', 'counts',
                            '--synteny-completeness', 'complete', '--synteny-enrichment', 'enrich'],
                           cwd=root, check=True, capture_output=True)
            with open(root/'complete') as f:
                rows = list(csv.reader(f, delimiter='\t'))
            self.assertEqual(rows[1][1:], ['4', '2', '1', '1', '33.333333'])
            self.assertEqual(rows[2][1:5], ['4', '3', '1', '0'])
            self.assertEqual(rows[3][1:5], ['6', '5', '1', '0'])
            with open(root/'enrich') as f:
                data = {tuple(r[:3]): r[3:] for r in csv.reader(f, delimiter='\t')}
            self.assertEqual(data['all','unmatched','hits'], ['4','1','2','1','66.666667'])
            self.assertEqual(data['all','unmatched','guides'], ['3','1','1','1','50.000000'])
            self.assertEqual(data['0.8','unmatched','hits'], ['3','1','1','1','50.000000'])
            self.assertEqual(data['0.8','unresolved','hits'][-1], 'NA')
            self.assertEqual(data['all','all','guides'][0], '3')


if __name__ == '__main__':
    unittest.main()
