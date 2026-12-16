#!/usr/bin/env python3
"""Yoldia ORFan from seven original coordinate-sorted RNA-seq BAMs.
Requires Python stdlib, numpy, pandas, biopython, matplotlib. Avoids pysam where installation unavailable.
Does not implement genotype calling for indels: masks positions around supported indels.
"""
import gzip,struct,os,glob,collections,time,sys,json
import numpy as np
import pandas as pd
from Bio.Seq import Seq
from Bio import SeqIO
from pathlib import Path

BAMDIR=Path(sys.argv[1])
OUT=Path('build/orfan')
OUT.mkdir(parents=True,exist_ok=True)
REF=Path('optional/mapping/both_genomes.fa')
REFNAME='yoldia_male_cleaned_without_N'
START,END=19030,19391 # annotated gene 1-based inclusive
ORF_START=19032 # empirically +3 frame start (19032-19391 = 360nt, final TAA/TAG in 5th mitochondrial code)

CODES=b'=ACMGRSVTWYHKDBN'
BASE_I={1:0,2:1,4:2,8:3}
ALL_BASES='ACGT'
MAPQ=20; BQ=30; DEPTH=10; FRAC=0.9

def read_exact(f,n):
    d=f.read(n)
    if len(d)!=n: raise EOFError('Unexpected BAM end')
    return d

def fetch_region(filename):
    # {template ID: {genomic_pos: (read_qual, base)}} -- mate overlaps collapsed
    templates={}
    indels=collections.defaultdict(set)
    stats=collections.Counter()
    with gzip.open(filename,'rb') as f:
        assert read_exact(f,4)==b'BAM\1'
        headerlen=struct.unpack('<i',read_exact(f,4))[0]
        header=read_exact(f,headerlen).decode('utf8','replace')
        assert '@HD' in header
        n_refs=struct.unpack('<i',read_exact(f,4))[0]
        refs=[]
        for _ in range(n_refs):
            nlen=struct.unpack('<i',read_exact(f,4))[0]
            rname=read_exact(f,nlen).rstrip(b'\0').decode()
            rlen=struct.unpack('<i',read_exact(f,4))[0]
            refs.append((rname,rlen))
        rid=next(i for i,(r,_) in enumerate(refs) if r==REFNAME)
        while True:
            size=f.read(4)
            if not size: break
            blen=struct.unpack('<i',size)[0]
            block=read_exact(f,blen)
            refid,pos,ln,mapq,binv,ncig,flag,lseq,_,_,_=struct.unpack_from('<iiBBHHHiiii',block,0)
            if refid>rid or (refid==rid and pos>=END): break
            if refid<rid: continue
            stats['records_ref_m_before_ORFan_end']+=1
            if pos < 0 or flag&(0x4|0x100|0x200|0x400|0x800) or mapq<MAPQ or not ncig: continue
            opoffset=32+ln
            # quick overlapping read check using CIGAR reference length
            cigars=struct.unpack_from('<'+'I'*ncig,block,opoffset)
            rlen=sum(x>>4 for x in cigars if (x&15) in (0,2,3,7,8))
            if pos+rlen<=START-1: continue
            if any((x&15)==3 for x in cigars):continue
            stats['selected_primary_reads']+=1
            name=bytes(block[32:opoffset-1])
            seqoff=opoffset+ncig*4
            packed=memoryview(block)[seqoff:seqoff+(lseq+1)//2]
            qoffset=seqoff+(lseq+1)//2
            qualities=memoryview(block)[qoffset:qoffset+lseq]
            t=templates.setdefault(name,{})
            p=pos
            q=0
            for x in cigars:
                op=x&15; lnop=x>>4
                if op in (0,7,8):
                    lo=max(START-1,p)
                    hi=min(END,p+lnop)
                    if lo<hi:
                        for rp in range(lo,hi):
                            ri=q+(rp-p)
                            if ri>=lseq:continue
                            b=packed[ri//2]
                            bc=(b>>4) if ri%2==0 else (b&15)
                            if bc not in BASE_I:continue
                            qual=qualities[ri]
                            if qual<BQ:continue
                            prev=t.get(rp)
                            if prev is None or qual>prev[0]:t[rp]=(qual,BASE_I[bc])
                    q+=lnop;p+=lnop
                elif op in (1,4):
                    if op==1 and START-1 <= p-1 <END:indels[name].add(p-1)
                    q+=lnop
                elif op in (2,3):
                    if op==2 and START-1 <= p-1 < END:indels[name].add(p-1)
                    p+=lnop
                elif op in (5,6):
                    pass
                else: stats['unknown_CIGAR_'+str(op)]+=1
    a=np.zeros((END-START+1,4),dtype=np.int32)
    idepth=np.zeros(END-START+1,dtype=np.int32)
    for name,pos_base in templates.items():
        for rp,(qual,baseidx) in pos_base.items():
            a[rp-(START-1),baseidx]+=1
        for rp in indels.get(name,()):
            idepth[rp-(START-1)]+=1
    stats['unique_templates']=len(templates)
    stats['coverage_bases']=int(np.sum(a))
    return a,idepth,dict(stats)

def call_consensus(a,indel,reference):
    dp=a.sum(axis=1)
    major=a.max(axis=1)
    frac=np.divide(major,dp,out=np.zeros_like(dp,dtype=float),where=dp>0)
    good=(dp>=DEPTH)&(frac>=FRAC)
    ind=np.where((indel>=3)&(indel>=dp*0.2))[0]
    for j in ind:good[max(0,j-3):min(len(good),j+5)]=False
    seq=np.array(list('ACGT'))[a.argmax(axis=1)]
    seq[~good]='N'
    seq=''.join(seq)
    # NOTE: unknown codons are translated to X; never fill with reference bases
    orf_nt=seq[ORF_START-START:]
    orf_nt=orf_nt[:len(orf_nt)//3*3]
    proteins=[]
    for k in range(0,len(orf_nt),3):
        codon=orf_nt[k:k+3]
        proteins.append('X' if 'N' in codon else str(Seq(codon).translate(table=5)))
    if proteins and proteins[-1]=='*':proteins=proteins[:-1]
    return seq,orf_nt,''.join(proteins),dp,frac,good,ind


def main():
    seqs={r.id:str(r.seq).upper() for r in SeqIO.parse(REF,'fasta')}
    mref=seqs[REFNAME][START-1:END]
    ref_orf=mref[ORF_START-START:]
    ref_aa=str(Seq(ref_orf).translate(table=5)).removesuffix('*')
    metadata=[]
    recs_nt=[('M_reference',ref_orf)];recs_aa=[('M_reference',ref_aa)]
    for bam in sorted(BAMDIR.glob('*.bam')):
        start_time=time.time()
        sm=bam.name.replace('_sorted.bam','')
        print('processing',sm,flush=True)
        counts, indels, mapping=fetch_region(bam)
        seq,orf_nt,protein,dp,frac,good,ind=call_consensus(counts,indels,mref)
        # calculate stop positions (except last triplet) and raw reliable positions
        stop=[i+1 for i,s in enumerate(protein[:-1]) if s=='*']
        called=sum(c!='N' for c in orf_nt)
        callable_codons=sum(orf_nt[i:i+3].count('N')==0 for i in range(0,len(orf_nt),3))
        namediff=sum(q!=r for q,r in zip(orf_nt,ref_orf) if q in 'ACGT' and r in 'ACGT')
        usable=sum(q in 'ACGT' and r in 'ACGT' for q,r in zip(orf_nt,ref_orf))
        rows={
          'sample':sm,'source_file':bam.name,'nucleotides_callable':called,
          'nucleotide_fraction_callable':called/len(orf_nt),'codons_callable':callable_codons,
          'median_depth_full_gene':float(np.median(dp)),'mean_depth_full_gene':float(np.mean(dp)),
          'depth_ge10':int(np.sum(dp>=10)),'indel_affected_sites':len(ind),
          'internal_stops':','.join(map(str,stop)),'distance_to_M_ref': (namediff/usable if usable else None),
          'comparable_nt_to_M_ref':usable,'major_allele_mean':float(np.mean(frac[dp>=10])) if np.any(dp>=10) else None,
          'unique_templates':mapping['unique_templates'],'reads_overlapping_ORFan':mapping.get('selected_primary_reads',0),
          'time_s':round(time.time()-start_time,1)}
        metadata.append(rows)
        recs_nt.append((sm,orf_nt));recs_aa.append((sm,protein))
        np.savez_compressed(OUT/f'{sm}_orfan_counts.npz',ACGT=counts,indel=indels,depth=dp)
        print(sm,rows,flush=True)
    with open(OUT/'orfan_all7_M_orf_nt.fasta','w') as o:
        for nm,s in recs_nt:o.write(f'>{nm}\n{s}\n')
    with open(OUT/'orfan_all7_M_orf_proteins.fasta','w') as o:
        for nm,s in recs_aa:o.write(f'>{nm}\n{s}\n')
    pd.DataFrame(metadata).to_csv(OUT/'orfan_all7_QC.csv',index=False)
    print('Finished: ',OUT,flush=True)

if __name__=='__main__':main()
