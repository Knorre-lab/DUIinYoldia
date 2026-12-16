"""Draw the three supplied, branch-length annotated Newick trees and alignment panels."""
import re
from collections import Counter, defaultdict
from functools import lru_cache
from matplotlib.textpath import TextPath
from matplotlib.patches import PathPatch
from matplotlib.transforms import Affine2D
from matplotlib import colors
from common import DATA, OUT, plt, pd, np, save, panel, fasta

def parse(path):
    # Minimal reader for the bundled Newick subset (unquoted labels, internal supports).
    tokens=iter(re.findall(r"[^(),:;\s]+|[(),:;]",path.read_text()))
    edges=defaultdict(list)
    tips={}
    def branch():
        token=next(tokens)
        node=len(edges)
        edges[node]=[]
        support=None
        if token=='(':
            while True:
                child,length,bs=branch()
                edges[node].append((child,length,bs))
                edges[child].append((node,length,bs))
                sep=next(tokens)
                if sep==')':break
                assert sep==','
            token=next(tokens)
            if token not in (':',';'):
                support=float(token)
                token=next(tokens)
        else:
            tips[node]=token
            token=next(tokens)
        if token==';':return node,0,None
        assert token==':'
        return node,float(next(tokens)),support
    branch()
    out=next(k for k,v in tips.items() if v=='Lottia_goshimai')
    (parent,length,bs),=edges[out]
    edges[parent]=[e for e in edges[parent] if e[0]!=out]
    edges[out]=[]
    root=-1
    edges[root]=[(parent,length/2,None),(out,length/2,None)]
    return edges,tips,root

def tree(ax,name):
    edges,tips,root=parse(DATA/'trees'/(name+'.nwk'))
    large=name=='cox1'
    assert len(tips)==(53 if large else 20)
    taxa=pd.read_csv(DATA/'comparative'/'concatenated_omega.csv').set_index('Species').Taxa.to_dict()
    colorset=plt.get_cmap('tab20')
    families=sorted(set(taxa.values()))
    points=[]
    segments=[]
    labels=[]
    def visit(node,parent,x):
        if node in tips:
            y=len(labels)
            labels.append((x,y,tips[node]))
            return y
        ys=[]
        for child,w,support in edges[node]:
            if child==parent:continue
            y=visit(child,node,x+w)
            ys.append(y)
            segments.append([(x,y),(x+w,y)])
            if support is not None:
                points.append((x+w,y,support))
        segments.append([(x,min(ys)),(x,max(ys))])
        return np.mean(ys)
    visit(root,None,0)
    xmax=max(x for x,_,_ in labels)
    for x,y,key in labels:
        label=key.replace('_',' ')
        species=' '.join(label.split()[:2])
        group=taxa.get(species,'')
        if group:
            ax.axhspan(y-.5,y+.5,fc=colorset(families.index(group)%20),alpha=.145,lw=0)
        color='#213c8f' if '_M' in key else '#9c302a' if '_F' in key else '#222'
        ax.plot([x,xmax*1.018],[y,y],ls=':',lw=.45,color='#9a9a9a')
        ax.text(xmax*1.025,y,label,va='center',fontsize=8 if large else 6.6,color=color,fontstyle='italic')
        if large:ax.text(xmax*1.39,y,group,va='center',fontsize=7.6)
    from matplotlib.collections import LineCollection
    ax.add_collection(LineCollection(segments,colors='#424851',linewidths=.75))
    for x,y,s in points:
        if large:
            ax.text(x,y-.07,str(round(s*100)),ha='center',va='bottom',fontsize=5.5,color='#343742',
                    bbox=dict(fc='white',ec='none',pad=.06,alpha=.75))
        else:
            ax.scatter(x,y,s=17,fc='white',ec='k',lw=.45,zorder=3)
            if s:ax.scatter(x,y,s=17,marker=PathWedge(s),color='black',lw=0,zorder=4)
    ax.set(xlim=(-.015*xmax,xmax*(1.6 if large else 1.77)),ylim=(len(labels)-.4,-.7),yticks=[],xlabel='Substitutions per site')
    ax.spines['left'].set_visible(False)
    ax.spines['bottom'].set_bounds(0,xmax)
    ax.set_xticks(np.linspace(0,xmax,5),[f'{x:.3g}' for x in np.linspace(0,xmax,5)])

def PathWedge(s):
    from matplotlib.path import Path
    a=np.linspace(0,2*np.pi*s,60)
    return Path(np.vstack(([0,0],np.column_stack((np.sin(a),np.cos(a))),[0,0])))

@lru_cache(None)
def glyph(c):
    return TextPath((0,0),c,size=1)
def alignment(ax,records,start,end,mode='aa',logo=True,fontsize=5):
    rows=[s[start:end] for s in records.values()]
    n=len(rows)
    width=end-start
    assert all(len(s)==width for s in rows)
    palette={'A':'#71bd99','T':'#ed7377','G':'#f1be5a','C':'#659fd0','N':'#d7dce1'}
    if mode=='aa':
        palette={c:col for group,col in [('IVLMAFYW','#f8ca62'),('STNQ','#86c7b1'),('HKR','#7bb3de'),
              ('DE','#ee9297'),('GP','#c0b9dc'),('C','#f5e797'),('X','#e3e5e9')] for c in group}
    grid=np.array([[colors.to_rgb(palette.get(c,'white')) for c in row] for row in rows])
    ax.imshow(grid,interpolation='nearest',aspect='auto')
    for j,row in enumerate(rows):
        for i,c in enumerate(row):
            ax.text(i,j,c,fontsize=fontsize,va='center',ha='center',color='#25313b' if c not in '-XN' else '#84919c')
    high=3.5 if n>15 else 2.3
    if logo:
        for i in range(width):
            counts=Counter(r[i] for r in (rows[1:] if mode=='aa' and n==8 else rows) if r[i] not in 'XN-*?')
            y=-.59
            for char,freq in sorted(counts.items(),key=lambda z:z[1]):
                height=high*freq/sum(counts.values())
                p=glyph(char)
                b=p.get_extents()
                transform=Affine2D().translate(-b.x0,-b.y0).scale(.88/b.width,-height/b.height).translate(i-.44,y)
                ax.add_patch(PathPatch(p,transform=transform+ax.transData,fc=palette.get(char,'#586374'),ec='none'))
                y-=height
    ax.set_ylim(n-.5,-(high+1 if logo else .5))
    ax.set_yticks(range(n),[x.replace('_',' ') if not x.startswith('XZ') else x for x in records],fontsize=min(8,fontsize+1))
    steps=10 if width>75 else 5
    ticks=[i for i in range(width) if (start+i+1)%steps==0]
    ax.set_xticks(ticks,[str(start+i+1) for i in ticks],fontsize=7)
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)

def phylogeny():
    fig,ax=plt.subplots(figsize=(13,11.3),layout='constrained')
    tree(ax,'cox1')
    save(fig,'6')
    fig=plt.figure(figsize=(15,10.5),layout='constrained')
    gs=fig.add_gridspec(2,2)
    a=fig.add_subplot(gs[0,:])
    alignment(a,fasta(DATA/'alignments/cytb.fa'),89,149,fontsize=8)
    panel(a,'A')
    for i,typ in enumerate(['syn','nonsyn']):
        ax=fig.add_subplot(gs[1,i])
        tree(ax,typ)
        ax.set_title(['B   Synonymous substitutions','C   Nonsynonymous substitutions'][i],loc='left',weight='bold')
    save(fig,'2')
    fig,ax=plt.subplots(figsize=(19,10),layout='constrained')
    records=fasta(DATA/'alignments/nd2_orfan.fa')
    alignment(ax,records,26,146,fontsize=6)
    save(fig,'S1')
    for k,mode,segment in [(8,'nt',60),(9,'proteins',40)]:
        records=fasta(DATA/'orfan'/f'orfan_all7_M_orf_{mode}.fasta')
        size=len(records['M_reference'])
        blocks=list(range(0,size,segment))
        fig,axes=plt.subplots(len(blocks),1,figsize=(13,2.1*len(blocks)),layout='constrained')
        for ax,i in zip(axes,blocks):
            j=min(i+segment,size)
            alignment(ax,records,i,j,'nt' if k==8 else 'aa',k==9,8)
            ax.set_title(f'ORFan · {i+1}–{j}',loc='left',weight='bold',size=10)
        save(fig,'S'+str(k))
