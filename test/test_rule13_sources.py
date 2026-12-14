"""Synthetic Rule 13 regression. Run from project root with Python 3."""
import csv
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile

script = Path(__file__).resolve().parents[1] / 'workflow/scripts/report_query_unmatched.py'

def fixture(root):
    (root/'genes.gff3').write_text(
        'X\ttest\tgene\t1\t100\t.\t+\t.\tID=g1;Name=outer\n'
        'X\ttest\tgene\t1\t50\t.\t+\t.\tID=g2;Name=inner\n')
    with gzip.open(root/'sites.gz','wt') as f:
        w = csv.writer(f,delimiter='\t')
        w.writerow('protospacerID name assembly ref_chr ref_start ref_end CFD site_class site_role syntenic_block'.split())
        for i,(guide,start,score) in enumerate([('a',1,.8),('a',2,.9),('b',70,1),('c',9000,.9),('d',1,.79)]):
            w.writerow([guide,i,'BL54591','X',start,start+23,score,'query_unmatched','other_target',2])
        for guide,role,block in [('b','alternative',14),('a','design_source',0),('b','design_source','NA')]:
            w.writerow([guide,guide,'ISO1_release6','X',10,33,1,role,role,block])

def run(script,root,out,split):
    args = [sys.executable, script,'--genes-gff3',root/'genes.gff3','--sites',root/'sites.gz',
            '--out-sites',out/'all.tsv.gz','--out-genes',out/'genes.tsv',
            '--out-shortlist',out/'top.tsv','--out-summary',out/'summary.txt']
    subprocess.run(args+(['--split-sources'] if split else []),check=True)

def table(path):
    with open(path) as f:
        return list(csv.DictReader(f,delimiter='\t'))

if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        fixture(root)
        run(script,root,root,True)
        assert [r['hits'] for r in table(root/'source_summary.tsv')] == ['2','1','1']
        assert [(r['gene_id'],r['n_unmatched_hit_rows'],r['n_distinct_guides']) for r in
                table(root/'gene_summary_assigned.tsv')] == [('g1','2','1'),('g2','2','1')]
        assert table(root/'top_genes_unresolved.tsv')[0]['example_guide']=='b'
        with gzip.open(root/'sites_by_source.tsv.gz','rt') as f:
            assert [r['source_status'] for r in csv.DictReader(f,delimiter='\t')] == ['assigned','assigned','unresolved','missing']
        print('Rule 13 source checks passed')
