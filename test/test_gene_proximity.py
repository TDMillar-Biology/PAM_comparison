import csv
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow' / 'scripts'))
from prepare_gene_intervals import main as genes
from extract_gene_proximity_sites import main as sites
from report_nearest_genes import main as report

class GeneProximityTest(unittest.TestCase):
    def test_gene_gtf_and_liftoff_attributes(self):
        with tempfile.TemporaryDirectory() as d:
            base = Path(d)
            source = base/'genes.gtf'
            source.write_text('2L\tFlyBase\tgene\t11\t20\t.\t+\t.\tgene_id "FBgn1"; gene_name "abc";\n'
                              '2L\tLiftoff\tgene\t101\t150\t.\t-\t.\tgene_id "FBgn2"; gene_symbol "xyz"; coverage "1.0";\n')
            out = base/'genes.bed'
            genes(str(source), str(out))
            self.assertEqual(out.read_text().splitlines(), ['2L\t10\t20\tFBgn1\t0\t+\tabc', '2L\t100\t150\tFBgn2\t0\t-\txyz'])

    def test_extraction_and_tables(self):
        with tempfile.TemporaryDirectory() as d:
            base = Path(d)
            src = base/'sites.tsv'
            cols = ['assembly','synteny_status','site_role','ref_chr','ref_start','ref_end','protospacerID','name','CFD','target_strand']
            with src.open('w') as fh:
                writer = csv.DictWriter(fh, fieldnames=cols, delimiter='\t')
                writer.writeheader()
                writer.writerows([
                    dict(zip(cols, ['ISO1','unmatched','design_source','2L','10','33','PAM_1','PAM_1_1','1.0','+'])),
                    dict(zip(cols, ['QRY','unresolved','other_target','3R','51','74','PAM_2','PAM_2_1','0.4','-'])),
                    dict(zip(cols, ['QRY','matched','corresponding_source','2L','11','34','PAM_1','PAM_1_1','1.0','+'])),
                ])
            sites(str(src), str(base/'out'), 'ISO1','QRY')
            self.assertEqual(len((base/'out/ISO1.unmatched.unsorted.bed').read_text().splitlines()),1)
            self.assertEqual((base/'out/QRY.unmatched.unsorted.bed').read_text(),'')
            a,b=base/'iso.tsv',base/'qry.tsv'
            a.write_text('2L\t10\t33\tPAM_1\tPAM_1_1\t1.0\tdesign_source\t+\t2L\t10\t20\tFBgn1\t0\t+\tabc\t0\n')
            b.write_text('3R\t51\t74\tPAM_2\tPAM_2_1\t0.4\tother_target\t-\t3R\t100\t150\tFBgn2\t0\t-\txyz\t27\n')
            report([str(a),str(b)],['ISO1','QRY'],'unmatched',5000, str(base/'pi.tsv'),str(base/'extended.tsv'),str(base/'counts.tsv'))
            self.assertEqual(len((base/'pi.tsv').read_text().splitlines()),3)
            with (base/'pi.tsv').open(newline='') as fh:
                rows = list(csv.DictReader(fh, delimiter='\t'))
            self.assertEqual([r['protospacer_id'] for r in rows], ['PAM_1', 'PAM_2'])
            with (base/'extended.tsv').open(newline='') as fh:
                extended_rows = list(csv.DictReader(fh, delimiter='\t'))
            self.assertEqual([r['protospacer_id'] for r in extended_rows], ['PAM_1', 'PAM_2'])
            self.assertIn('abc (FBgn1)',(base/'pi.tsv').read_text())
            self.assertIn('other_target',(base/'extended.tsv').read_text())
            self.assertEqual(extended_rows[0]['target_strand'], '+')
            self.assertEqual(extended_rows[0]['gene_start'], '10')
            self.assertEqual(extended_rows[1]['gene_end'], '150')

if __name__ == '__main__': unittest.main()
