"""Run one lattice computation and store it in results/.
usage: python analyses/run_lattice.py geometry n m R/L dps NT s[,s2,...] [l]
       geometry = ball | interval ; R/L = 0 for flat spacetime."""
import sys, json, os
from modular.lattice import beta_profile
g, n, m, x, dps, NT, s = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
ell = int(sys.argv[8]) if len(sys.argv) > 8 else 0
ss = s.split(',')
out = beta_profile(n, m, dps, NT, ss[0], geometry=g, ell=ell, RoverL=x, s_list=ss)
name = f'{g}_n{n}_m{m}_x{x}_l{ell}.json'
os.makedirs(os.path.join(os.path.dirname(__file__), '..', 'results'), exist_ok=True)
json.dump(out, open(os.path.join(os.path.dirname(__file__), '..', 'results', name), 'w'), indent=1)
print(name)
for w_, pr in out['probes'].items():
    print('# probe width', w_)
    for r, b, c, w in zip(pr['r'], pr['beta'], pr['conformal'], pr['bound']):
        print(f'{r:.3f}  {b:.5f}  conformal {c:.5f}  bound {w:.5f}')
