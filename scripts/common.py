"""Shared offline plotting primitives."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
OUT = ROOT / 'build'
ASSETS = ROOT / 'assets'
OUT.mkdir(exist_ok=True)
plt.rcParams.update({'svg.fonttype':'none', 'svg.hashsalt':'yoldia',
                     'font.family':'DejaVu Sans', 'font.size':9,
                     'axes.spines.right':False, 'axes.spines.top':False})
F, M = '#52b69d', '#ed924b'

def fasta(path):
    records = {}
    for block in path.read_text().split('>')[1:]:
        key, *seq = block.splitlines()
        assert key not in records
        records[key] = ''.join(seq).upper()
    return records

def save(fig, name, tight=True):
    kwargs = {'bbox_inches':'tight','pad_inches':.12} if tight else {}
    for ext in ('svg','png'):
        fig.savefig(OUT / f'Fig{name}.{ext}', dpi=220, facecolor='white', **kwargs)
    plt.close(fig)
    print(f'Fig{name}',flush=True)

def panel(ax, letter):
    ax.text(-.025,1.04,letter,transform=ax.transAxes,weight='bold',size=14,va='bottom')
