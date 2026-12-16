"""Reconcile model reports and QC decisions, then draw Figure S12."""
from common import DATA, OUT, plt, pd, np, save, fasta
import itertools

BASE=DATA/'omega'
CODE=dict(zip((''.join(x) for x in itertools.product('TCAG',repeat=3)),
              'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG',strict=True))

def identity(gene):
    d=fasta(DATA/'codons'/(gene+'.fasta'))
    f,m=d['F-type'],d['M-type']
    pairs=[(CODE.get(f[k:k+3]),CODE.get(m[k:k+3])) for k in range(0,len(f),3)]
    return np.mean([a==b for a,b in pairs if a and b and '*' not in (a,b)])

def estimates():
    inputs=[]
    for path in sorted(BASE.glob('XZ*.csv')):
        df=pd.read_csv(path)
        for t in 'FM':
            for _,r in df.iterrows():
                inputs.append([r.Gene,t,path.stem[3:6],r['omega '+t],r['dS '+t]])
    for r in pd.read_csv(BASE/'Yoldia_reference_model1.csv').itertuples():
        inputs.append(['cob0' if r.Gene=='cob' else r.Gene,r.Gender[0].upper(),'Species',r.dN_dS,np.nan])
    keys=['gene','mitotype','sample']
    raw=pd.DataFrame(inputs,columns=keys+['omega','dS'])
    qc=pd.read_csv(BASE/'yoldia_omega_all_with_QC.csv')
    audit=raw.merge(qc,on=keys,validate='one_to_one',suffixes=('','_reported'))
    assert len(raw)==len(qc)==len(audit)==128
    for v in ['omega','dS']:
        np.testing.assert_allclose(audit[v],audit[v+'_reported'],equal_nan=True)
    flag=audit.qc.str.contains('DS_NEAR_ZERO|OMEGA_BOUNDARY',na=False)
    keep=audit.omega.notna() & ~flag & ~((audit.omega>.5)&(audit.dS<.02))
    assert (keep==audit.include_plot).all()
    audit.drop(columns=['omega_reported','dS_reported']).to_csv(OUT/'S12_QC.csv',index=False)
    layout=pd.read_csv(BASE/'yoldia_omega_plot_positions.csv')
    plotted=audit[keep].merge(layout[keys+['x','omega']],on=keys,validate='one_to_one',suffixes=('','_layout'))
    assert len(plotted)==len(layout)==keep.sum()==84 and plotted.is_reference.sum()==22
    np.testing.assert_allclose(plotted.omega,plotted.omega_layout)
    return plotted

def omega():
    p=estimates()
    poly=pd.read_csv(BASE/'yoldia_omega_violin_polygons.csv')
    orig=list(p.sort_values('x').gene.unique())
    genes=sorted(orig,key=identity,reverse=True)
    pd.Series({g:identity(g) for g in genes},name='aa_identity').to_csv(OUT/'S12_order.csv')
    fig,ax=plt.subplots(figsize=(12,4.8),layout='constrained')
    cols={'F':'#bc626a','M':'#786597'}
    for (g,t),s in poly.groupby(['gene','mitotype']):
        assert len(p[(p.gene==g)&(p.mitotype==t)&~p.is_reference])>=3
        ax.fill(s.x_poly.to_numpy()-orig.index(g)+genes.index(g),s.omega_poly.to_numpy(),
                color=cols[t],alpha=.32,edgecolor=cols[t])
    for (t,ref),s in p.groupby(['mitotype','is_reference']):
        x=[v-orig.index(g)+genes.index(g) for v,g in zip(s.x,s.gene)]
        ax.scatter(x,s.omega,s=24,marker='D' if ref else 'o',color=cols[t],edgecolors='#262626',
                   linewidths=.55,label=t+(' reference' if ref else ' specimen'))
    ax.set_yscale('log')
    ax.set_xticks(range(1,14),[p[p.gene==g].gene_label.iloc[0] for g in genes])
    ax.set_ylabel('Branch ω (dN/dS)')
    ax.set_xlabel('Decreasing amino acid identity between F and M reference sequences →')
    ax.legend(ncol=4,fontsize=8)
    save(fig,'S12')
