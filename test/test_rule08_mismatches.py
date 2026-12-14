import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / 'workflow/scripts/cfd_threshold_sensitivity.py'


class TestMismatchCounts(unittest.TestCase):
    def test_mismatches(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with open(root/'sites', 'w') as stream:
                w = csv.writer(stream, delimiter='\t')
                w.writerow('protospacerID assembly CFD site_role syntenic_block synteny_status wt sg pam'.split())
                for gid, block, state in [('a','NA','unresolved'), ('b','1','matched')]:
                    w.writerow([gid,'ref',1,'design_source',block,state,'A'*20,'A'*20,'GG'])
                for gid, state, score, mm, pam in [
                    ('a','unmatched',0.8,0,'AG'), ('a','unmatched',0.1,2,'GG'),
                    ('b','matched',1,0,'GG'), ('b','unmatched',0.9,1,'GG'),
                    ('c','unmatched',0,3,'GG'), ('c','unresolved',0,4,'GG')]:
                    w.writerow([gid,'qry',score,'other_target','NA' if state=='unresolved' else '2',
                                state,'A'*20,'C'*mm+'A'*(20-mm),pam])
            subprocess.run([sys.executable,SCRIPT,'--sites','sites','--ref','ref','--query','qry',
                            '--summary','summary','--guide-counts','counts','--synteny-enrichment','enrich',
                            '--synteny-completeness','complete','--mismatch-table','mm'],cwd=root,check=True)
            with open(root/'mm') as table:
                rows = {tuple(r[:3]): r[3:] for r in csv.reader(table, delimiter='\t')}
            self.assertEqual(rows['0.8','unmatched','unresolved'], ['1','1','0','0','0','0','100.000000','1'])
            self.assertEqual(rows['all','unmatched','unresolved'][:6], ['2','1','0','1','0','0'])
            self.assertEqual(rows['0.8','unmatched','assigned'][2], '1')
            self.assertEqual(rows['all','unmatched','missing'][4], '1')
            self.assertEqual(rows['all','unresolved','missing'][5], '1')
            self.assertEqual(rows['0.8','matched','assigned'][1], '1')


if __name__ == '__main__':
    unittest.main()
