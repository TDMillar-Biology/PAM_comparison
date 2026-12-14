import csv
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'workflow/scripts/cfd_threshold_sensitivity.py'


class SensitivityTest(unittest.TestCase):
    def test_baseline_thresholds_and_transitions(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sites = root / 'sites.tsv.gz'
            with gzip.open(sites, 'wt') as handle:
                handle.write('protospacerID\tassembly\tCFD\tother\n')
                for guide, side, value in [
                    ('PAM_1', 'ISO1', '1.0'), ('PAM_1', 'ISO1', '0.1'),
                    ('PAM_1', 'BL', '1.0'),
                    ('PAM_2', 'ISO1', '0.95'), ('PAM_2', 'BL', '0.4'),
                    ('PAM_3', 'ISO1', '0.0'),
                    ('PAM_4', 'BL', '0.8'), ('PAM_4', 'ISO1', '0.8'),
                ]:
                    handle.write(f'{guide}\t{side}\t{value}\tx\n')
            summary = root / 'summary.tsv'
            guides = root / 'guides.tsv.gz'
            subprocess.run([sys.executable, str(SCRIPT), '--sites', str(sites), '--ref', 'ISO1',
                            '--query', 'BL', '--thresholds', '0.2', '0.5', '0.8',
                            '--summary', str(summary), '--guide-counts', str(guides)], check=True, capture_output=True)
            with open(summary) as f:
                rows = {r['threshold']: r for r in csv.DictReader(f, delimiter='\t')}
            self.assertEqual(set(rows), {'all', '0.2', '0.5', '0.8'})
            self.assertEqual({t: int(r['total_guides']) for t, r in rows.items()}, {t: 4 for t in rows})
            self.assertEqual(int(rows['all']['unequal']), 2)  # PAM_1, PAM_3
            self.assertEqual(int(rows['0.2']['unequal']), 0)  # Low-scoring hits drop out
            self.assertEqual(int(rows['0.5']['unequal']), 1)  # PAM_2 now differs
            self.assertEqual(int(rows['0.8']['unequal']), 1)  # PAM_2 now differs
            self.assertEqual(int(rows['0.5']['persistent_unequal_from_baseline']), 0)
            self.assertEqual(int(rows['0.5']['newly_unequal_from_baseline']), 1)
            with gzip.open(guides, 'rt') as f:
                data = {r['protospacerID']: r for r in csv.DictReader(f, delimiter='\t')}
            self.assertEqual(data['PAM_3']['n_ref_all'], '1')
            self.assertEqual(data['PAM_3']['n_ref_0.2'], '0')
            self.assertEqual(data['PAM_4']['n_qry_0.8'], '1')


if __name__ == '__main__':
    unittest.main()
