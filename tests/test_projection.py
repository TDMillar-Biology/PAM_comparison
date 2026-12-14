import csv
from pathlib import Path
import subprocess
import sys
import tempfile

SCRIPT = Path(__file__).resolve().parents[1] / 'workflow/scripts/project_guides_onto_gene_alignment.py'

def rc(s):
    return s.translate(str.maketrans('ACGT','TGCA'))[::-1]

def test_projection():
    with tempfile.TemporaryDirectory() as t:
        d=Path(t)
        seq=('ACGT' * 15)
        ref_aln=seq[:10]+'-'+seq[10:40]+seq[40]+seq[41:]
        qry_aln=seq[:10]+'A'+seq[10:40]+'-'+seq[41:]
        assert len(ref_aln)==len(qry_aln)==61
        assert len(qry_aln.replace('-',''))==60
        def write(name, body):
            f=d/name; f.write_text(body); return str(f)
        alignment=write('aligned.fa',f'>ISO1_Ubx\n{ref_aln}\n>BL54591_Ubx\n{qry_aln}\n')
        ref=write('ref.fa',f'>ISO1_Ubx\n{seq}\n')
        qry=write('qry.fa',f'>BL54591_Ubx\n{qry_aln.replace("-", "")}\n')
        refbed=write('ref.bed','3R\t100\t160\tUbx\t0\t-\n')
        qrybed=write('qry.bed','3R\t200\t260\tUbx\t0\t-\n')
        bed=write('guides.bed','3R\t100\t123\tPAM_1\t0\t.\n3R\t135\t158\tPAM_2\t0\t.\n')
        w1=seq[160-123:160-100]
        w2=seq[160-158:160-135]
        guides=write('guides.fa',f'>PAM_1\n{w1}\n>PAM_2\n{rc(w2)}\n')
        fields=['gene','protospacer_id','n_ref_all','audit_class','n_qry_0.8','source_chr','source_start','source_end','n_qry_all']
        candidates=write('candidates.tsv','\t'.join(fields)+'\n'+
            '\t'.join(['Ubx','PAM_1','1','UNMATCHED_DESIGN_SOURCE_NEAR_GENE','0','3R','100','123','0'])+'\n'+
            '\t'.join(['Ubx','PAM_2','1','UNMATCHED_DESIGN_SOURCE_NEAR_GENE','0','3R','135','158','0'])+'\n')
        cmd=[sys.executable,str(SCRIPT),'--alignment',alignment,'--ref-fasta',ref,'--query-fasta',qry,
             '--ref-bed',refbed,'--query-bed',qrybed,'--guides-bed',bed,'--guides-fasta',guides,
             '--candidate-tsv',candidates,'--expected-guides','2','--out-tsv',str(d/'out.tsv'),
             '--out-report',str(d/'out.txt'),'--out-alignments',str(d/'locals'),
             '--out-log',str(d/'summary.txt')]
        subprocess.run(cmd, check=True, capture_output=True, text=True)
        with open(d/'out.tsv') as fh:
            rows=list(csv.DictReader(fh, delimiter='\t'))
        assert len(rows)==2
        assert rows[0]['reference_target_23nt']==w1
        assert rows[1]['reference_target_23nt']==rc(w2)
        assert rows[1]['guide_orientation_relative_to_gene']=='gene_reverse'
        assert len(list((d/'locals').glob('*.aligned.fasta')))==2
        assert int(rows[0]['alignment_column_start_1based'])>0
        print('PASS: negative-strand gene, reverse-oriented guides, insertion/deletion alignment, 2 FASTAs')

if __name__=='__main__':
    test_projection()
