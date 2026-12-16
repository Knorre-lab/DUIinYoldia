"""Circular reference maps, linear synteny and COX2 null distributions."""
import re
from matplotlib.patches import Polygon, Rectangle, Patch
from common import DATA, F, M, plt, np, pd, save, panel, fasta
BASE=DATA/'maps'
titles={'male':'Y. hyperborea\nM-mtDNA','female':'Y. hyperborea\nF-mtDNA','nuculana':'N. pernula\nmtDNA'}

def annotate(stem):
    seq=next(iter(fasta(BASE/(stem+'.fa')).values()))
    feats=[]
    for line in (BASE/(stem+'.gff')).read_text().splitlines():
        if line.startswith('#') or not line: continue
        _,_,kind,x,y,_,strand,_,attr,*_=line.split('\t')
        if kind not in ['gene','tRNA','rRNA']:continue
        fields=dict(z.split('=',1) for z in attr.split(';') if '=' in z)
        name=fields.get('gene',fields.get('product',attr)).strip().split('(')[0]
        if kind=='rRNA':name='rrnL' if name.startswith(('16','rrnL','large')) else 'rrnS'
        if kind=='tRNA':name=name.replace('tRNA-','trn')
        assert 1<=int(x)<=int(y)<=len(seq)
        feats.append((int(x)-1,int(y),kind,name,1 if strand=='+' else -1))
    return seq,sorted(feats)

def spaced(values,sep):
    v=np.array(values)
    for i in range(1,len(v)):v[i]=max(v[i],v[i-1]+sep)
    for i in range(len(v)-2,-1,-1):v[i]=min(v[i],v[i+1]-sep)
    return v

def circle(ax,stem,rna=False):
    seq,features=annotate(stem)
    n=len(seq)
    ax.set_theta_zero_location('N')
    ax.set_theta_direction(-1)
    ax.set_ylim(0,1.45)
    ax.axis('off')
    angle=2*np.pi/n
    labels=spaced([(x+y)*angle/2 for x,y,*_ in features],.049)
    for (x,y,k,name,direction),a in zip(features,labels):
        col={'gene':F,'tRNA':'#465673','rRNA':M}[k]
        u,v=(x*angle,y*angle) if direction==1 else (y*angle,x*angle)
        head=v-np.sign(v-u)*min(.026,abs(v-u)*.45)
        ax.fill([u,head,v,head,u],[.946,.946,.978,1.01,1.01],fc=col,ec='#253449',lw=.45)
        mid=(u+v)/2
        ax.plot([mid,mid,a,a],[1.015,1.04,1.09,1.12],color='.45',lw=.38)
        flip=a>np.pi
        ax.text(a,1.13,name,fontsize=6.4,rotation=90-np.degrees(a)+180*flip,
                ha='right' if flip else 'left',va='center',rotation_mode='anchor')
    if rna:
        depths=pd.read_csv(BASE/(stem+'.depth.tsv'),sep='\t',header=None)
        assert np.array_equal(depths[1],np.arange(1,n+1))
        x=np.arange(n)*angle
        ax.fill_between(x,.47,.47+np.log10(1+depths[2].values)*.41/np.log10(1+depths[2].max()),color='#cc847c')
        ax.text(0,.27,'RNA depth\nlog₁₀(1 + depth)',ha='center',va='center',fontsize=7)
    else:
        centers=np.arange(100,n+1,100)
        windows=[(seq+seq)[i-100:i+100] for i in centers]
        a,t,g,c=np.array([[w.count(b) for w in windows] for b in 'ATGC'])
        gc=(g+c)/(a+t+g+c)
        x=centers*angle
        ax.bar(x,.34*gc,bottom=.675,width=100*angle,color=np.where(gc<=np.quantile(gc,.1),'#79c8ef','#243b86'))
        for b,h,rad,col in [(g,c,.56,'#d83d3d'),(a,t,.38,'#f1a111')]:
            ax.plot(x,rad+.095*(b-h)/np.maximum(1,b+h),color=col,lw=.8)
            ax.plot(x,np.full(len(x),rad),lw=.32,color='.5')
    ax.text(0,0,titles[stem]+f'\n{n:,} bp',va='center',ha='center',weight='bold',size=8)

def maps():
    fig,axes=plt.subplots(2,2,subplot_kw={'projection':'polar'},figsize=(12,12))
    fig.subplots_adjust(hspace=0,wspace=0,left=.02,right=.98,top=.98,bottom=.02)
    for k,stem,label in [(0,'nuculana','A'),(2,'male','B'),(3,'female','C')]:
        ax=axes.flat[k]
        circle(ax,stem)
        ax.text(.02,.95,label,transform=ax.transAxes,weight='bold',size=15)
    ax=axes.flat[1]
    ax.axis('off')
    ax.legend(handles=[Patch(color=c,label=v) for c,v in [(F,'Protein-coding gene or ORFan'),(M,'rRNA'),('#465673','tRNA'),('#243b86','GC content · 200 bp windows'),('#79c8ef','Lowest GC decile'),('#d83d3d','GC skew'),('#f1a111','AT skew')]],loc='center',frameon=False,fontsize=12,labelspacing=1.3)
    save(fig,'1')
    for num,sex in [(2,'male'),(3,'female')]:
        fig,ax=plt.subplots(subplot_kw={'projection':'polar'},figsize=(8,8))
        circle(ax,sex,True)
        save(fig,'S'+str(num))
    fig,(ax,bx)=plt.subplots(2,1,figsize=(11,8),layout='constrained')
    for x,y,u,v in pd.read_csv(BASE/'blocks.tsv',sep='\t').values:
        ax.add_patch(Polygon([(x,.91),(y,.91),(v,.09),(u,.09)],fc='#d3dbd1',ec='white',lw=.55))
    for stem,y in [('male',1),('female',0)]:
        seq,features=annotate(stem)
        ax.plot([0,len(seq)],[y,y],color='.3',lw=.65,zorder=0)
        for x,e,k,name,d in features:
            ax.arrow(x if d>0 else e,y,d*(e-x),0,width=.034,head_width=.05,head_length=min(120,(e-x)*.35),length_includes_head=True,
                fc={'gene':F,'rRNA':M,'tRNA':'#465673'}[k],ec='#273441',lw=.45)
            if k!='tRNA':
                ax.text((x+e)/2,y+.04,name,fontsize=8,rotation=48,va='bottom',ha='left')
            if name=='COX2' and stem=='male':region=(x,e)
        ax.text(0,y-.045,'Y. hyperborea · '+stem,va='top',fontstyle='italic')
    ax.add_patch(Rectangle((region[0]-60,-.1),region[1]-region[0]+120,1.29,ec='firebrick',fc='none',lw=1))
    ax.set(xlim=(-250,26000),ylim=(-.18,1.34),yticks=[],xlabel='Position (bp)')
    ax.spines['left'].set_visible(False)
    panel(ax,'A')
    sims=[np.loadtxt(BASE/(f+'.txt')) for f in ('shuffled','generated')]
    assert all(len(s)==999 for s in sims)
    bx.hist(sims,bins=np.arange(36.75,50.76,.5),color=[F,'#8894b5'],alpha=.7,label=['Shuffled sequence','Random sequence'])
    bx.axvline(49.64,ls=':',color='firebrick',label='Observed · 49.64%')
    bx.set(xlabel='Similarity (%)',ylabel='Frequency')
    bx.legend(frameon=False,loc='upper left',bbox_to_anchor=(1,1))
    panel(bx,'B')
    save(fig,'3')
