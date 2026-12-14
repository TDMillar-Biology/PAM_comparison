#!/usr/bin/env python3
"""Reverse Rule-12: project BL54591 unmatched target sites onto ISO1 using minimap2 SAM.

Read-only downstream of Rule 13. BL54591 gene windows are SAM references, ISO1
windows are queries. No read/guide remapping and no new CFD calculations.
"""
import argparse, csv, gzip, re, subprocess
from pathlib import Path
from collections import Counter
import pysam

GENES = {'dpp':'FBgn0000490', 'Antp':'FBgn0260642', 'fru':'FBgn0004652'}
COMP = str.maketrans('ACGTNacgtn-', 'TGCANtgcan-')
def rc(s): return s.translate(COMP)[::-1]
def attrs(s):
    out={}
    for item in s.split(';'):
        item=item.strip()
        if not item: continue
        if '=' in item:
            k,v=item.split('=',1); out[k.strip()]=v.strip().strip('"')
        else:
            m=re.match(r'([^\s]+)\s+"([^"]*)"',item)
            if m:out[m.group(1)]=m.group(2)
    return out

def gene_gtf(path, gid):
    out=[]
    with open(path) as f:
        for line in f:
            if line.startswith('#'):continue
            t=line.rstrip('\n').split('\t')
            if len(t)!=9 or t[2]!='gene':continue
            a=attrs(t[8]); ids=(a.get('gene_id'),a.get('ID'))
            if gid in ids:out.append((t[0],int(t[3])-1,int(t[4]),t[6]))
    out=list(dict.fromkeys(out))
    if len(out)!=1:raise ValueError(f'Expected one ISO1 gene {gid}, found {out}')
    return out[0]

def faidx(fasta,chrom,start,end):
    cmd=['samtools','faidx',str(fasta),f'{chrom}:{start+1}-{end}']
    p=subprocess.run(cmd,check=True,capture_output=True,text=True)
    seq=''.join(p.stdout.splitlines()[1:]).upper()
    if len(seq)!=end-start:raise ValueError(f'Invalid extracted sequence length {chrom}:{start}-{end}')
    return seq

def write_fa(path,name,seq):
    with open(path,'w') as out:
        out.write(f'>{name}\n')
        for i in range(0,len(seq),80):out.write(seq[i:i+80]+'\n')

def sam_segments(path, refseq, qryseq):
    segs=[]
    with pysam.AlignmentFile(str(path)) as sam:
        for a in sam.fetch(until_eof=True):
            if a.is_unmapped or a.is_secondary:continue
            if a.reference_name!='BL54591_window' or a.query_name!='ISO1_window':
                raise ValueError('Unexpected sequence names in SAM')
            if a.is_reverse:
                # Real rearrangements need explicit orientation-aware projection.
                # Never silently assert positional homology from reversed segments.
                continue
            cigar=a.cigartuples or []
            lh=cigar[0][1] if cigar and cigar[0][0]==5 else 0
            rh=cigar[-1][1] if cigar and cigar[-1][0]==5 else 0
            if lh + a.query_length + rh != len(qryseq):
                raise ValueError('Query SAM length differs from FASTA, including hard clips')
            if a.query_sequence.upper()!=qryseq[lh:len(qryseq)-rh if rh else None]:
                raise ValueError('SAM aligned query sequence inconsistent with extracted ISO1')
            mapping={}; inserts={}; r=a.reference_start; q=lh
            for op,n in cigar:
                if op in (0,7,8):
                    for i in range(n):mapping[r+i]=q+i
                    r+=n;q+=n
                elif op==1:inserts.setdefault(r,[]).append(qryseq[q:q+n]);q+=n
                elif op==2:
                    for i in range(n):mapping[r+i]=None
                    r+=n
                elif op==3:r+=n
                elif op==4:q+=n
                elif op in (5,6):pass
                else:raise ValueError(f'Unexpected CIGAR op {op}')
            if r!=a.reference_end:raise ValueError('Invalid CIGAR reference end')
            segs.append((a,mapping,inserts))
    return segs

def project(ref,query,lo,hi,segs):
    candidates=[(a,m,ins) for a,m,ins in segs if a.reference_start<=lo and a.reference_end>=hi and all(p in m for p in range(lo,hi))]
    if not candidates:return None,'not_covered_by_single_alignment'
    if len(candidates)>1:return None,'ambiguous_multiple_alignments'
    a,m,ins=candidates[0];r=[];q=[];qp=[]
    for p in range(lo,hi):
        r.append(ref[p]);k=m[p];q.append(query[k] if k is not None else '-')
        if k is not None:qp.append(k)
        if lo<p+1<hi:
            b=''.join(ins.get(p+1,[]))
            if b:r.extend('-'*len(b));q.extend(b)
    return (''.join(r),''.join(q),qp,a.mapping_quality),'ok'

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for x in ('sites','gene-summary','iso1-gtf','iso1-fasta','bl54591-fasta','outdir'):ap.add_argument('--'+x,required=True)
    ap.add_argument('--flank',type=int,default=5000)
    ap.add_argument('--threads',type=int,default=2)
    args=ap.parse_args()
    if args.flank<0:ap.error('flank must be >= 0')
    outroot=Path(args.outdir);outroot.mkdir(parents=True,exist_ok=True)
    with open(args.gene_summary) as f:
        genes={r['gene_name']:r for r in csv.DictReader(f,delimiter='\t') if r['gene_name'] in GENES and r['gene_id']==GENES[r['gene_name']]}
    if set(genes)!=set(GENES):raise ValueError(f'Missing/ambiguous selected gene summaries: {set(GENES)-set(genes)}')
    data={g:[] for g in GENES}
    with gzip.open(args.sites,'rt') if args.sites.endswith('.gz') else open(args.sites) as f:
        rows=csv.DictReader(f,delimiter='\t'); required={'assembly','site_class','CFD','ref_chr','ref_start','ref_end','protospacerID','name','genome_target'}
        if not required<=set(rows.fieldnames or []):raise ValueError(f'Missing sites columns: {required-set(rows.fieldnames or [])}')
        for r in rows:
            if r['assembly']!='BL54591' or r['site_class']!='query_unmatched' or float(r['CFD'])<0.8:continue
            for g,gr in genes.items():
                s,e=int(r['ref_start']),int(r['ref_end']);gs,ge=int(gr['gene_start']),int(gr['gene_end'])
                if r['ref_chr']==gr['chrom'] and s<ge+args.flank and e>gs-args.flank:
                    data[g].append(r)
    summary=[]
    for gene,gid in GENES.items():
        gd=outroot/gene;gd.mkdir(exist_ok=True)
        gr=genes[gene];chrom=gr['chrom'];gs=int(gr['gene_start']);ge=int(gr['gene_end'])
        iso_chrom,iso_gs,iso_ge,iso_strand=gene_gtf(args.iso1_gtf,gid)
        if iso_strand!=gr['gene_strand']:raise ValueError(f'Gene strand differs for {gene}: investigate')
        # Always use genomic forward orientation, so BED-to-window transformation
        # and SAM CIGAR are unambiguous, even for negative-strand genes.
        bs=max(0,gs-args.flank);be=ge+args.flank
        is_=max(0,iso_gs-args.flank);ie=iso_ge+args.flank
        bseq=faidx(args.bl54591_fasta,chrom,bs,be)
        iseq=faidx(args.iso1_fasta,iso_chrom,is_,ie)
        bf=gd/'BL54591_window.fasta';inf=gd/'ISO1_window.fasta';sam=gd/'BL54591_to_ISO1.sam'
        write_fa(bf,'BL54591_window',bseq);write_fa(inf,'ISO1_window',iseq)
        with open(sam,'w') as dest,open(gd/'minimap2.log','w') as log:
            subprocess.run(['minimap2','-ax','asm5','--secondary=no','-t',str(args.threads),str(bf),str(inf)],stdout=dest,stderr=log,check=True)
        segs=sam_segments(sam,bseq,iseq)
        records=[];cnt=Counter()
        for r in sorted(data[gene],key=lambda v:(int(v['ref_start']),v['name'])):
            start=int(r['ref_start']);end=int(r['ref_end']);target=r['genome_target'].upper()
            status='';res=None;strand='?'
            if end-start!=23 or len(target)!=23:status='invalid_target_length'
            elif not(bs<=start<end<=be):status='outside_extracted_window'
            else:
                actual=bseq[start-bs:end-bs]
                if target==actual:strand='+'
                elif target==rc(actual):strand='-'
                else:strand='?';status='target_sequence_mismatch'
                if not status:res,status=project(bseq,iseq,start-bs,end-bs,segs)
            baln=ialn=iso_coords=iso_pam='';mm=ins=dele=mapq=''
            if res:
                baln,ialn,positions,mapq=res
                if strand=='-':baln=rc(baln);ialn=rc(ialn)
                if baln.replace('-','')!=target:raise ValueError(f'Target sequence discrepancy {r["name"]}')
                mm=sum(x!=y for x,y in zip(baln,ialn) if x!='-' and y!='-')
                ins=sum(x=='-' and y!='-' for x,y in zip(baln,ialn))
                dele=sum(x!='-' and y=='-' for x,y in zip(baln,ialn))
                idx=0;pam=[]
                for x,y in zip(baln,ialn):
                    if x!='-':
                        if idx>=20:pam.append(y)
                        idx+=1
                iso_pam=''.join(pam)
                if positions:iso_coords=f'{iso_chrom}:{is_+min(positions)}-{is_+max(positions)+1}'
                status='indel_or_alignment_gap' if ins or dele else ('substitutions' if mm else 'identical')
            # Unresolved alignment keeps the strand inferred from the actual BL54591 sequence, if available.
            distance=max(gs-end,start-ge,0)
            out=dict(gene=gene,gene_id=gid,protospacerID=r['protospacerID'],alignment_name=r['name'],CFD=r['CFD'],
                     bl54591_bed=f'{chrom}:{start}-{end}',iso1_homolog_bed=iso_coords,
                     distance_to_gene_bp=distance,status=status,bl54591_target=target,
                     bl54591_aligned=baln,iso1_aligned=ialn,bl54591_pam=target[-3:],iso1_homolog_pam_columns=iso_pam,
                     substitutions=mm,iso1_inserted_bases=ins,iso1_deleted_bases=dele,
                     strand_relative_to_genome=strand,mapq=mapq)
            records.append(out);cnt[status]+=1
        if not records:raise ValueError(f'No selected sites near {gene}; check inputs')
        with open(gd/'homologous_targets.tsv','w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(records[0]),delimiter='\t');w.writeheader();w.writerows(records)
        with open(gd/'local_alignments.txt','w') as f:
            for v in records:
                f.write(f'{v["alignment_name"]} ({v["protospacerID"]})  BL54591 {v["bl54591_bed"]}  ISO1 {v["iso1_homolog_bed"] or "unresolved"}  CFD {v["CFD"]}  {v["status"]}\n')
                if v['bl54591_aligned']:
                    f.write(f'BL54591  {v["bl54591_aligned"]}\nISO1     {v["iso1_aligned"]}\n')
                f.write(f'Original BL54591 target {v["bl54591_target"]}; PAM {v["bl54591_pam"]}; ISO1 homologous PAM columns {v["iso1_homolog_pam_columns"] or "unresolved"}\n\n')
        with open(gd/'summary.txt','w') as f:
            f.write(f'gene\t{gene}\nselected_site_alignments\t{len(records)}\ndistinct_guides\t{len(set(v["protospacerID"] for v in records))}\nsam_segments\t{len(segs)}\n')
            for k,n in sorted(cnt.items()):f.write(f'{k}\t{n}\n')
        summary.append((gene,len(records),len(set(v['protospacerID'] for v in records)),dict(cnt)))
    with open(outroot/'summary.txt','w') as f:
        f.write('Rule 13 targeted reverse validation: BL54591 unmatched hits -> ISO1 homology\n')
        f.write('No reciprocal guide discovery; no new CFD scores. 0-based half-open coordinates.\n')
        for g,n,ng,c in summary:f.write(f'{g}\tsite_alignments={n}\tdistinct_guides={ng}\tclassifications={c}\n')
    print(summary)

if __name__=='__main__':main()
