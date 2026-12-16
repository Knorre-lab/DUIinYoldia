from pathlib import Path
import zipfile,numpy as np,pandas as pd,matplotlib.pyplot as plt,matplotlib as mpl,random,csv
from collections import Counter
from matplotlib.collections import LineCollection
R=Path('build/remap'); libs=sorted(x.stem for x in R.glob('*.counts')); ts=['F','M'];geneorder=['cox1','cox2','cox3','atp6','atp8','cob0','cob1','nad1','nad2','nad3','nad4','nad4l','nad5','nad6','orfan_male']
table=[['Library']+libs,['Specimen sex']+['Male' if l[4:6] in ['47','48'] else 'Female' for l in libs],['Tissue']+['Gonad' if l.endswith('_1') else 'Gill' for l in libs]]
D={};meta={}
for l in libs:
 data=pd.read_csv(R/(l+'.counts'),sep='\t',names=['ref','gene','n']);D[l]={(('F' if 'female' in row.ref else 'M'),row.gene):row.n for row in data.itertuples()}
 meta[l]=list(map(int,(R/(l+'.meta')).read_text().split('COUNTS ')[-1].split()))
for j,s in enumerate(['Total reads','Mapped reads','Unique reads']):table.append([s]+[str(meta[l][j]) for l in libs])
for t in ts:
 table.append(['Unique to '+t]+[next(x.split()[-1] for x in (R/(l+'.meta')).read_text().splitlines() if x.startswith('UNIQUE ') and ('female' in x)==(t=='F')) for l in libs])
for g in geneorder:table.append([{'cob0':'cytb','cob1':'cytb1','orfan_male':'ORFan'}.get(g,g)]+[' / '.join(str(D[l].get((t,g),'–')) for t in ts) for l in libs])
pd.DataFrame(table).to_csv(R/'S5.tsv',sep='\t',index=False,header=False)
def fa(s):return {c.splitlines()[0]:''.join(c.splitlines()[1:]) for c in s.split('>') if c}
d=fa(Path('data/codons/cox1.fasta').read_text());gen=fa(Path('optional/mapping/both_genomes.fa').read_text()); starts={'F':54,'M':39};coords={};rev={}
for t in ts:
 s=d[t+'-type'];ung=s.replace('-','');target=next(v for k,v in gen.items() if ('female' in k)==(t=='F'));assert target[starts[t]:].startswith(ung)
 coords[t]=np.cumsum([c!='-' for c in s])+starts[t]-1;rev[t]={int(x):i for i,x in enumerate(coords[t]) if s[i]!='-'}
def valid(i,t):
 groups=[ [d[k+'_'+t][i] for k in ks] for ks in [['647','648'],['664','665']]]
 return all(any(c in 'ACGT' for c in ls) for ls in groups) and all(c==d[t+'-type'][i] for ls in groups for c in ls if c in 'ACGT')
markers=[i for i,(f,m) in enumerate(zip(d['F-type'],d['M-type'])) if f in 'ACGT' and m in 'ACGT' and f!=m and all(valid(i,t) for t in ts)]
windows=[(sum(a<=i<a+500 for i in markers),a) for a in range(len(d['M-type'])-499) if all('-' not in d[t+'-type'][a:a+500] for t in ts)]
_,a=max(windows,key=lambda k:(k[0],-k[1]));sites=[i for i in markers if a<=i<a+500];tracks=[(l,t) for l in ['XZ7648_1','XZ7664_1'] for t in ts];rng=random.Random(76)
fig,axs=plt.subplots(5,1,figsize=(12,7.2),sharex=True,gridspec_kw={'height_ratios':[.9,1,1,1,1]},layout='constrained');col={'A':'#168045','C':'#2269b3','G':'#ae7200','T':'#c03c45'}; axs[0].set_title('COX1   |   500 homologous nucleotides',loc='left',weight='bold')
for j,t in enumerate(ts):
 last=-30
 for i in sites:
  nt=d[t+'-type'][i];axs[0].plot(i-a,j,'|',color=col[nt],ms=9,mew=1.6)
  if i-last>=21:
   axs[0].text(i-a,j+.22,nt,color=col[nt],ha='center',va='bottom',size=7);last=i
axs[0].set_yticks([0,1],['F allele','M allele']);axs[0].set_ylim(-.7,1.7)
rows=[];displayed=[]
for ax,(l,t) in zip(axs[1:],tracks):
 lo=coords[t][a];hi=lo+500;readlist=[];counts={i:Counter() for i in sites}
 for line in open(R/(l+'.reads')):
  ref,pos,seq,name,mate=line.rstrip().split('\t');pos=int(pos)
  if ('female' in ref)!=(t=='F') or pos>=hi or pos+len(seq)<=lo:continue
  readlist.append((pos,seq,name,mate))
  for i in sites:
   q=int(coords[t][i])-pos
   if 0<=q<len(seq) and seq[q] in 'ACGT':counts[i][seq[q]]+=1
 for i,c in counts.items():rows.append([l,t,i+1,int(coords[t][i])+1,d[t+'-type'][i],*[c[b] for b in 'ACGT']])
 lanes=[-500]*12;rng.shuffle(readlist)
 for pos,seq,name,mate in sorted(readlist[:min(500,len(readlist))],key=lambda x:x[0]):
  x=max(0,pos-lo);y=next((j for j,z in enumerate(lanes) if z+1<x),None)
  if y is None:continue
  end=min(500,pos+len(seq)-lo);lanes[y]=end;ax.plot([x,end],[y,y],lw=3,color='#c5cbd0',solid_capstyle='butt');displayed.append([l,t,name,mate,pos+1,seq])
  for i in sites:
   q=int(coords[t][i])-pos
   if 0<=q<len(seq) and seq[q] in col:ax.plot(i-a,y,'|',ms=4,color=col[seq[q]],mew=1.7)
 ax.set_ylim(-1,12);ax.set_yticks([]);ax.set_ylabel(('Male' if '648' in l else 'Female')+' gonad\n'+l+' · '+t,rotation=0,ha='right',va='center');ax.text(1,.99,f'{len(readlist):,} overlapping reads',transform=ax.transAxes,ha='right',va='top',size=8)
for ax in axs:ax.spines[['top','right','left']].set_visible(False);ax.set_xlim(-3,502)
axs[-1].set_xlabel(f'Offset (nt) from the start of the window   ·   F {coords["F"][a]+1}–{coords["F"][a+499]+1}   ·   M {coords["M"][a]+1}–{coords["M"][a+499]+1} (BAM reference coordinates)')
fig.savefig(R/'S10.png',dpi=240);pd.DataFrame(rows,columns=['library','type','aln_col','genome_pos','reference','A','C','G','T']).to_csv(R/'S10_alleles.csv',index=False);pd.DataFrame(displayed,columns=['library','type','read','mate_flag128','pos1','aligned_seq_Q30']).to_csv(R/'S10_displayed.csv',index=False);print('window',a,len(sites), 'extra',[(t,coords[t][a]+1,coords[t][a+499]+1) for t in ts])
