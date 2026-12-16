"""Reproduce the observed read tracks in S10 and the gene counts in S5B."""
from common import DATA, OUT, F, M, plt, pd, np, save, fasta

def mapping_table():
    base=DATA/'mapping'
    expected=pd.read_csv(base/'S5.tsv',sep='\t',index_col=0)
    result=expected.iloc[:8-1].copy()
    counts={}
    for library in expected.columns:
        df=pd.read_csv(base/(library+'.counts'),sep='\t',names=['ref','gene','n'])
        counts[library]={('F' if 'female' in s.ref else 'M',s.gene):s.n for s in df.itertuples()}
        assert int(result.loc['Unique reads',library])==sum(int(result.loc['Unique to '+t,library]) for t in 'FM')
    for label in expected.index[7:]:
        g={'cytb':'cob0','cytb1':'cob1','ORFan':'orfan_male'}.get(label,label)
        result.loc[label]=[' / '.join(str(counts[l].get((t,g),'–')) for t in 'FM') for l in expected.columns]
    pd.testing.assert_frame_equal(result,expected)
    result.to_csv(OUT/'S5B.tsv',sep='\t')

def mapping():
    mapping_table()
    base=DATA/'mapping'
    bases=pd.read_csv(base/'S10_alleles.csv')
    tracks=pd.read_csv(base/'window_counts.csv')
    displayed=pd.read_csv(base/'S10_displayed.csv')
    d=fasta(DATA/'codons/cox1.fasta')
    ref={t:d[t+'-type'] for t in 'FM'}
    def valid(i,t):
        for pair in [('647','648'),('664','665')]:
            called={d[k+'_'+t][i] for k in pair} & set('ACGT')
            if called!={ref[t][i]}:return False
        return True
    candidates=[i for i,(f,m) in enumerate(zip(ref['F'],ref['M'])) if f!=m and f+m not in ('','--')
                and f in 'ACGT' and m in 'ACGT' and valid(i,'F') and valid(i,'M')]
    windows=[a for a in range(len(ref['F'])-499) if all('-' not in s[a:a+500] for s in ref.values())]
    a=max(windows,key=lambda x:sum(x<=i<x+500 for i in candidates))
    sites=[i for i in candidates if a<=i<a+500]
    assert len(sites)==60 and len(bases)==240
    fig,axes=plt.subplots(5,1,figsize=(12,7.2),height_ratios=[.9,1,1,1,1],layout='constrained')
    color={'A':'#168045','C':'#2269b3','G':'#ae7200','T':'#c03c45'}
    axes[0].set_title('COX1   |   500 homologous nucleotides',loc='left',weight='bold')
    for j,t in enumerate('FM'):
        last=-30
        for i in sites:
            nt=ref[t][i]
            axes[0].plot(i-a,j,'|',color=color[nt],ms=9,mew=1.6)
            if i-last>=21:
                axes[0].text(i-a,j+.22,nt,color=color[nt],ha='center',va='bottom',size=7)
                last=i
    axes[0].set(yticks=[0,1],yticklabels=['F allele','M allele'],ylim=(-.7,1.7))
    captions=[]
    for ax,tr in zip(axes[1:],tracks.itertuples()):
        l,t,lo=tr.library,tr.type,tr.start1
        v=bases[(bases.library==l)&(bases.type==t)]
        assert list(v.aln_col)==[i+1 for i in sites]
        assert list(v.genome_pos)==[lo+i-a for i in sites]
        assert list(v.reference)==[ref[t][i] for i in sites]
        if len(captions)<2:captions.append(f'{t} {lo}–{tr.end1}')
        lanes=[-500]*12
        for read in displayed[(displayed.library==l)&(displayed.type==t)].itertuples():
            start=read.pos1-lo
            x=max(0,start)
            seq=read.aligned_seq_Q30
            y=next(j for j,z in enumerate(lanes) if z+1<x)
            end=min(500,start+len(seq))
            lanes[y]=end
            ax.plot([x,end],[y,y],lw=3,color='#c5cbd0',solid_capstyle='butt')
            for i in sites:
                q=i-a-start
                if 0<=q<len(seq) and seq[q] in color:
                    ax.plot(i-a,y,'|',ms=4,color=color[seq[q]],mew=1.7)
        sex='Male' if l=='XZ7648_1' else 'Female'
        ax.set(ylim=(-1,13.4),yticks=[])
        ax.set_ylabel(f'{sex} gonad\n{l} · {t}',rotation=0,ha='right',va='center')
        ax.text(1,1,f'{tr.overlapping_reads:,} overlapping reads',transform=ax.transAxes,ha='right',va='top',size=8)
    for ax in axes:
        ax.set_xlim(-3,502)
        ax.spines['left'].set_visible(False)
    axes[-1].set_xlabel('Offset (nt) from the start of the window   ·   '+'   ·   '.join(captions)+' (BAM reference coordinates)')
    save(fig,'S10')
