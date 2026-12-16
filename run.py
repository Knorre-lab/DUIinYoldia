#!/usr/bin/env python3
"""Offline entry point. See README.md for figure groups."""
import argparse, sys, shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'scripts'))
from common import OUT, ASSETS
from comparative import comparative, expression
from distances import figures
from maps import maps
from mapping import mapping
from omega import omega
from phylogeny import phylogeny
from verify import verify

def scheme():
    # The authors' conceptual diagram is a static illustration.
    shutil.copyfile(ASSETS/'figure8.png',OUT/'Fig8.png')
    print('Fig8 (artwork)',flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O so validation stays enabled.')
    jobs={'maps':maps,'trees':phylogeny,'expression':expression,'distances':figures,
          'comparative':comparative,'mapping':mapping,'omega':omega,'scheme':scheme}
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('group',nargs='?',default='all',choices=['all','check',*jobs])
    group=parser.parse_args().group
    if group=='all':
        for job in jobs.values():job()
        verify()
    elif group=='check':verify()
    else:jobs[group]()
