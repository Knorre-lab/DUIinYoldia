"""Figures 4, 7, 8 and S4–S7 from the selected workbook columns."""
from common import ASSETS, DATA, OUT, F, M, plt, pd, np, save, panel
from scipy.stats import linregress, t
from PIL import Image

def table(name):
    df=pd.read_csv(DATA/'comparative'/f'{name}.csv')
    if 'Species' in df:
        df.Species=df.Species.str.strip().str.replace('_',' ')
    return df

def expression():
    df=table('trimmed_counts')
    assert len(df)==32
    df['gene']=df.Gene_name.replace({'LSU rRNA':'rRNA LSU','SSU rRNA':'rRNA SSU'})
    for sex,factor in [('female',.9006),('male',1.)]:
        depth=df['library_'+sex]*150/df.Gene_length/factor
        df['depth_'+sex]=depth
        df['log_'+sex]=np.log10(depth.clip(lower=1))
    df.to_csv(OUT/'expression.csv',index=False)
    genes=sorted(df.gene.unique())
    fig=plt.figure(figsize=(9,9),layout='constrained')
    top,ax,bx=fig.subplots(3,1,gridspec_kw={'height_ratios':[1.45,1,1]})
    # Retain only the pre-existing workflow drawing (panel A).
    artwork=np.asarray(Image.open(ASSETS/'figure4.png'))
    top.imshow(artwork[:int(len(artwork)*.411)])
    top.axis('off')
    for axis,sex in [(ax,'female'),(bx,'male')]:
        for group,offset,color in [('female',-.2,F),('male',.2,M)]:
            v=df[df.Gender==group].set_index('gene')['log_'+sex].reindex(genes)
            axis.bar(np.arange(len(genes))+offset,v,.4,color=color,edgecolor='#31353b',lw=.7,label=group[0].upper())
        axis.set(ylim=(0,5.55),xticks=range(len(genes)),ylabel='log₁₀(read depth)')
        axis.set_axisbelow(True)
        axis.grid(axis='y',color='.92')
        axis.text(.53,.87,sex.capitalize()+' specimen',ha='center',transform=axis.transAxes,fontsize=13)
    ax.set_xticklabels([])
    bx.set_xticklabels(genes,rotation=70,ha='right',fontstyle='italic')
    ax.legend(loc='upper left',bbox_to_anchor=(1,1),title='Reference',frameon=False)
    panel(ax,'B')
    save(fig,'4')
    fig,axes=plt.subplots(1,2,figsize=(11,5),layout='constrained')
    fits=[]
    for axis,sex,other,color in zip(axes,['female','male'],['male','female'],[F,M]):
        v=df[df.Gender==sex]
        x,y=v['log_'+sex].values,v['log_'+other].values
        fit=linregress(x,y)
        fits.append([sex,fit.intercept,fit.slope,fit.rvalue**2])
        xx=np.linspace(x.min(),x.max())
        yy=fit.intercept+fit.slope*xx
        residual=y-fit.intercept-fit.slope*x
        se=np.sqrt(sum(residual**2)/(len(x)-2)*(1/len(x)+(xx-x.mean())**2/sum((x-x.mean())**2)))
        band=t.ppf(.975,len(x)-2)*se
        axis.fill_between(xx,yy-band,yy+band,color='.91')
        axis.plot(xx,yy,color='#4464ac')
        axis.scatter(x,y,c=color,edgecolor='k',lw=.45,zorder=3)
        axis.set(xlim=(-.28,5.95),ylim=(-.31,3.98 if sex=='female' else 2.85),
                 xlabel=f'{sex.capitalize()} gonad · log₁₀(depth)',ylabel=f'{other.capitalize()} gonad · log₁₀(depth)')
        axis.set_title(sex[0].upper()+'-type genes',loc='left',weight='bold')
        axis.text(.04,.94,f'y = {fit.intercept:.1f} + {fit.slope:.2f}x\nR² = {fit.rvalue**2:.2f}',transform=axis.transAxes,va='top',color='#9a352d')
        # Label endpoints in data coordinates. These do not modify any point.
        positions={
            'female':[(3.52,1.10),(4.38,1.91),(3.75,1.59),(1.05,.26),(2.80,2.77),(4.48,2.37),
                      (3.60,2.64),(1.82,1.98),(1.53,1.55),(3.19,.67),(1.44,.95),(1.10,-.13),
                      (.96,.63),(3.52,.88),(4.57,3.55),(2.20,2.30)],
            'male':[(3.31,1.52),(4.46,1.41),(1.87,.38),(4.21,.29),(4.76,1.11),(4.59,.66),
                    (3.80,-.13),(2.69,-.20),(1.83,.78),(1.68,.22),(.64,.13),(1.12,-.16),
                    (3.28,.14),(3.02,1.00),(4.58,2.26),(2.60,.54)]
        }
        for a,b,g,loc in zip(x,y,v.gene,positions[sex],strict=True):
            axis.annotate(g,(a,b),loc,fontsize=8,ha='center',va='center',
                color='firebrick' if g in ('CYTB1','ORFan') else '#252934',
                arrowprops=dict(arrowstyle='-',lw=.5,color='.45'))
    pd.DataFrame(fits,columns=['mitotype','intercept','slope','R2']).to_csv(OUT/'S4_fits.csv',index=False)
    save(fig,'S4')

def comparative():
    w=table('concatenated_omega')
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    assert len(w)==53
    names=['female','male','uniparental']
    for i,(name,col) in enumerate(zip(names,['#bc626a','#716d99','#854e94'])):
        v=w[w.Sex==name].w
        body=ax.violinplot(v,[i],widths=.8,showextrema=False)['bodies'][0]
        body.set(facecolor=col,edgecolor=col,alpha=.58)
        ax.scatter(np.full(len(v),i),v,s=7,color=col)
    for name,z in w.groupby('Species'):
        if set(z.Sex)=={'female','male'}:
            ax.plot([0,1],z.set_index('Sex').loc[['female','male'],'w'],color='.45',lw=.7,alpha=.46)
        if name in ['Yoldia hyperborea','Nuculana pernula']:
            for row in z.itertuples():
                i=names.index(row.Sex)
                ax.annotate(name,(i,row.w),xytext=((-55 if i!=1 else 18),13),textcoords='offset points',
                            color='firebrick' if i!=2 else 'black',fontsize=8,fontstyle='italic',
                            arrowprops={'arrowstyle':'->','lw':.7})
    ax.set(xticks=range(3),xticklabels=names,ylabel='Omega (dN/dS)',xlim=(-.64,2.52))
    save(fig,'7')
    palette={'Unionidae':'#347cb1','Mytilidae':'#a34aa5','Veneridae':'#d68459','Yoldidae':'#13735c'}
    for mode,n in [('nt',5),('aa',6)]:
        df=table('divergence_'+mode)
        assert len(df)==168
        order=df.groupby('Species').Divergence.mean().sort_values().index.tolist()
        fig,ax=plt.subplots(figsize=(10,6),layout='constrained')
        for k,(g,q) in enumerate(df.groupby('Gene')):
            ax.scatter(q.Divergence,[order.index(x) for x in q.Species],label=g.upper().replace('COB','CYTB'),
                       color=plt.cm.tab20(k),s=58,edgecolors='k',lw=.5,alpha=.85)
        ax.set(yticks=range(len(order)),yticklabels=order,xlabel=('Nucleotide' if n==5 else 'Amino acid')+' divergence (fraction)')
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='.9')
        for name,lab in zip(order,ax.get_yticklabels()):
            lab.set_color(palette.get(df.loc[df.Species==name,'Taxa'].iloc[0],'black'))
            lab.set_fontstyle('italic')
        ax.legend(loc='center left',bbox_to_anchor=(1, .5),frameon=False)
        save(fig,'S'+str(n))
    # The published x coordinates match the COX1 rows rather than a 12-gene average.
    nt=table('divergence_nt')
    points=w.merge(nt[nt.Gene=='cox1'][['Species','Divergence']],on='Species',validate='many_to_one')
    assert len(points)==28
    points.to_csv(OUT/'S7_points.csv',index=False)
    fig,axes=plt.subplots(1,2,figsize=(9,4.3),sharey=True,layout='constrained')
    for ax,sex in zip(axes,names):
        for tax,z in points[points.Sex==sex].groupby('Taxa'):
            ax.scatter(z.Divergence,z.w,label=tax,color=palette.get(tax,'#13735c'),edgecolor='black',lw=.6)
        ax.set(title=sex.capitalize(),xlabel='COX1 nucleotide divergence')
        ax.grid(color='.93')
        ax.set_axisbelow(True)
    axes[0].set_ylabel('Concatenated ω (dN/dS)')
    axes[1].legend(loc='center left',bbox_to_anchor=(1,.5),frameon=False)
    save(fig,'S7')
