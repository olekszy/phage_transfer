#!/usr/bin/env python3
"""Reproduce the approved figures-only revision from copied, frozen inputs."""
import argparse
from figure_common import *
p=argparse.ArgumentParser()
p.add_argument('--figures',nargs='+',default=['1','2','5','6','7','S1','S2','S6','S7','S11','S12','S13'])
p.add_argument('--finalize',action='store_true')
args=p.parse_args()
if args.finalize:
    from finalize_figures import finalize
    finalize()
else:
    for n in args.figures:
        print('RENDERING',n,flush=True)
        if n.startswith('S'):
            import supplementary_figures as s
            getattr(s,'figure'+n)()
        else:
            import main_figures as m
            getattr(m,'figure'+n)()
