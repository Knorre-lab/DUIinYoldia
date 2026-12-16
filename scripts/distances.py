"""Figures 5 and S11. Updated project plotting code, with aligned CDS as inputs."""
from common import DATA, OUT, ASSETS, plt, pd, np, save, fasta
from PIL import Image
from matplotlib.patches import Circle, Rectangle
import itertools
def distances():
    rows=[]
    thresholds=pd.read_csv(DATA/'codons/thresholds.csv').set_index('Gene')['Threshold nt']
    for gene,threshold in thresholds.items():
        sequences=fasta(DATA/'codons'/(gene+'.fasta'))
        assert len(sequences)==10 and len(set(map(len,sequences.values())))==1
        for a,b in itertools.combinations_with_replacement(sequences,2):
            valid=[x!=y for x,y in zip(sequences[a],sequences[b]) if x in 'ACGT' and y in 'ACGT']
            n=len(valid)
            differences=sum(valid)
            rows.append([gene,a,b,n,differences,threshold,'YES' if n>=threshold else 'NO',
                         differences/n if n>=threshold else np.nan])
    frame=pd.DataFrame(rows,columns=['Gene','Seq A','Seq B','Comparable nt','Differences',
                                     'Threshold nt','Accepted','Used p-distance'])
    frame.to_csv(OUT/'pairwise.csv',index=False)
    return frame

def figures():
    R=OUT
    det=distances()
    order=['F-type','M-type']+[f'{i}_{t}' for i in [647,648,664,665] for t in 'FM']
    def matrix(g):
     a=pd.DataFrame(np.nan,index=order,columns=order)
     for _,s in det[det.Gene==g].iterrows():a.loc[s['Seq A'],s['Seq B']]=a.loc[s['Seq B'],s['Seq A']]=s['Used p-distance']
     return a
    core=['cox1','cox2','cox3']; main=sum(matrix(g) for g in core)/3
    def heat(ax,a,title,small):
     cm=plt.get_cmap('Blues').copy();cm.set_bad('#dedad6');im=ax.imshow(a*100,cmap=cm,vmin=0,vmax=24)
     labels=['Ref F','Ref M']+[f'{i} {t}' for i in [647,648,664,665] for t in 'FM'];ax.set_xticks(range(10),labels,rotation=65,ha='right',fontsize=7 if small else 9);ax.set_yticks(range(10),labels,fontsize=7 if small else 9);ax.tick_params(length=0);ax.set_title(title,loc='left',fontsize=10 if small else 13,fontweight='bold');ax.spines[:].set_visible(False)
     if not small:
      for i in range(10):
       for j in range(10):
        v=a.iloc[i,j]*100;ax.text(j,i,'–' if np.isnan(v) else f'{v:.2f}',fontsize=7,ha='center',va='center',color='white' if v>11 else '#143550')
     return im
    extra=['atp6','cob0']
    fig=plt.figure(figsize=(12,9),layout='constrained');gs=fig.add_gridspec(3,4,width_ratios=[1.3,1.3,1,1]);im=heat(fig.add_subplot(gs[:,:2]),main,'Mean of COX1, COX2 and COX3',False)
    for k,g in enumerate(core+extra):heat(fig.add_subplot(gs[k//2,2+k%2]),matrix(g),{'cob0':'CYTB'}.get(g,g.upper()),True)
    ax=fig.add_subplot(gs[2,3]);ax.axis('off');fig.colorbar(im,cax=ax.inset_axes([.08,.5,.85,.08]),orientation='horizontal',label='p-distance (%)');ax.text(.08,.1,'Grey: insufficient overlap',transform=ax.transAxes,fontsize=8)
    save(fig,'S11')
    # Figure 5. Ordered groups female F, female M, male F, male M.
    groups=[['664_F','665_F'],['664_M','665_M'],['647_F','648_F'],['647_M','648_M']]
    orig=pd.read_csv(DATA/'comparative/original_pairs.csv')[core].to_numpy()
    names=['Female F','Female M','Male F','Male M'];rows=[];pairs=[]
    for (i,j),v in zip(itertools.combinations(range(4),2),orig):
     obs=[np.mean(v)];pairs.append([i,j,'original','original',*v,obs[0]])
     for a,b in itertools.product(groups[i],groups[j]):
      if i//2==j//2 and a[:3]!=b[:3]:continue
      vals=[matrix(g).loc[a,b] for g in core];val=np.mean(vals);pairs.append([i,j,a,b,*vals,val])
      if np.isfinite(val):obs.append(val)
     rows.append([names[i],names[j],len(obs),np.mean(obs),min(obs),max(obs)])
    pd.DataFrame(pairs,columns=['i','j','A','B',*core,'mean']).to_csv(R/'Figure5_pairs.csv',index=False)
    stats=pd.DataFrame(rows,columns=['A','B','n','mean','min','max']);stats.to_csv(R/'Figure5_summary.csv',index=False)
    r=R
    im=np.asarray(Image.open(ASSETS/'figure5_template.png').convert('RGB'))
    s=pd.read_csv(r/'Figure5_summary.csv')
    fig=plt.figure(figsize=(10.04,9.9)); ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,1004);ax.set_ylim(990,0);ax.axis('off')
    ax.imshow(im[:532],extent=(0,1004,532,0),interpolation='lanczos')
    ax.imshow(im[535:,540:],extent=(540,1004,827,535),interpolation='lanczos')
    nodes=[(103,620),(103,904),(462,904),(462,620)]
    for x in (103,462):ax.add_patch(Rectangle((x-80,554),160,421,facecolor='#fff9ed',edgecolor='#eba99b',ls=':',lw=.9))
    for i,j in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]:
     ax.plot([nodes[i][0],nodes[j][0]],[nodes[i][1],nodes[j][1]],lw=1,color='#585858',zorder=2)
    for (x,y),name,col in zip(nodes,'FMFM',['#52bca4','#f2b786','#91d9be','#f38b35']):
     ax.add_patch(Circle((x,y),39,facecolor='white',edgecolor=col,lw=3.8,zorder=3));ax.text(x,y,name+'-',ha='center',va='center',fontsize=19,zorder=4)
    # Place the two diagonal labels on opposite sides of their crossing.
    loc=[(103,768,0),(345,812,-38.35),(282,618,0),(282,903,0),(345,711,38.35),(462,768,0)]
    for k,((x,y,angle),row) in enumerate(zip(loc,s.itertuples())):
     color={1:'#288d74',4:'#b65913'}.get(k,'#1535b9')
     ax.text(x,y,f'{row.mean:.4f}\n({row.min:.4f}–{row.max:.4f})',ha='center',va='center',fontsize=10.5,fontweight='bold',color=color,rotation=angle,linespacing=1.15,zorder=5,bbox=dict(fc='#fff9ed' if k in [0,5] else 'white',ec='none',pad=1.1))
    save(fig,'5',False)

    plt.close(fig)

