"""Check the supplied branch-model inputs, or launch codeml in isolated output folders."""
import argparse, csv, re, shutil, subprocess
from pathlib import Path
src=Path(__file__).resolve().parent
repo=src.parents[1]
arg=argparse.ArgumentParser(description=__doc__)
arg.add_argument('--execute',action='store_true',help='Run the locally installed codeml')
arg.add_argument('--gene')
arg.add_argument('--sample')
args=arg.parse_args()
jobs=[]
for report in sorted((repo/'data/omega').glob('XZ*.csv')):
    sample=report.name[:6]
    for row in csv.DictReader(report.open()):
        gene=row['Gene']
        if (args.gene and gene!=args.gene) or (args.sample and sample!=args.sample): continue
        folder=src/sample/gene
        lines=(folder/'input.phy').read_text().splitlines()
        n,L=map(int,lines[0].split())
        vals=[x.strip() for x in lines[1:] if x.strip()]
        assert len(vals)==n*2 and n==int(row['Taxa'])==53 and L==int(row['Codons'])*3,folder
        assert all(len(s)==L and set(s)<=set('ACGT') for s in vals[1::2])
        tree=(folder/'tree.nwk').read_text()
        assert set(vals[::2])==set(re.findall(r'[(,]\s*([A-Za-z0-9_]+)',tree)),folder
        assert tree.count('#1')==tree.count('#2')==1
        ctl=dict(re.findall(r'(?m)^([a-zA-Z_]+)\s*=\s*(\S+)',(folder/'codeml.ctl').read_text()))
        assert ctl['model']=='2' and ctl['seqfile']=='input.phy' and ctl['treefile']=='tree.nwk'
        jobs.append((folder,float(row['lnL'])))
if not jobs:arg.error('No matching model inputs')
print(len(jobs),'model-2 fits validated')
if args.execute:
    exe=shutil.which('codeml')
    if not exe:arg.error('Install PAML and put codeml on PATH')
    for folder,ll in jobs:
        dest=repo/'build'/'paml'/folder.relative_to(src)
        dest.mkdir(parents=True,exist_ok=True)
        for name in ['input.phy','tree.nwk','codeml.ctl']:shutil.copyfile(folder/name,dest/name)
        result=dest/'result.mlc'
        result.unlink(missing_ok=True)
        with (dest/'run.log').open('w') as log:
            subprocess.run([exe,'codeml.ctl'],cwd=dest,stdout=log,stderr=subprocess.STDOUT,check=True)
        value=float(re.findall(r'lnL\([^\n]*?\):\s*([-0-9.]+)',result.read_text())[-1])
        print(folder.relative_to(src),'lnL',value,'difference from saved fit',value-ll)
