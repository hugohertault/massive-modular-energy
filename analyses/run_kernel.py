"""Compute one modular kernel and store it in double precision in results/kernels/.
usage: python analyses/run_kernel.py geometry n mass R/L dps NT [l] [layout]
       geometry = ball | interval ; R/L = 0 for flat spacetime
       mass     = lattice mass m a (e.g. 0.6), or mR=24 to fix m R exactly (R = n + 1/2 for the ball)
       layout   = centre | end (interval only: n sites at the Dirichlet end of the chain, R = n + 1/2)"""
import sys, os, json, time
import numpy as np
from mpmath import mp, mpf
from modular.lattice import compute_kernel

g, n, ms, x, dps, NT = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], int(sys.argv[5]), int(sys.argv[6])
ell = int(sys.argv[7]) if len(sys.argv) > 7 else 0
layout = sys.argv[8] if len(sys.argv) > 8 else 'centre'
mp.dps = dps
if ms.startswith('mR='):
    R = mpf(n) + mpf(1)/2 if (g == 'ball' or layout == 'end') else mpf(n)/2
    m = mpf(ms[3:])/R; tag = 'mR' + ms[3:]
else:
    m = mpf(ms); tag = 'm' + ms
t0 = time.time()
ker = compute_kernel(n, m, dps, NT, geometry=g, ell=ell, RoverL=x, layout=layout)
ker['seconds'] = time.time() - t0
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'kernels')
os.makedirs(out, exist_ok=True)
name = f'{g}_n{n}_{tag}_x{x}_l{ell}' + ('' if layout == 'centre' else '_' + layout)
np.savez_compressed(os.path.join(out, name + '.npz'), **ker)
print(name, 'log10 gap', round(ker['log10_min_gap'], 1), 'seconds', round(ker['seconds']))
