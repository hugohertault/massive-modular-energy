"""The bound on the modular energy of comoving dust in a de Sitter diamond: min over static patches = R - r.
Checks the affine formula against a direct minimisation in the embedding space and a random scan."""
import json, os, warnings
import numpy as np
from modular.desitter import weight_affine, contains_diamond, min_weight_embedding
warnings.filterwarnings('ignore')
rng = np.random.default_rng(1); out = {'embedding': [], 'scan': []}
print('# R/L   r/R   min (embedding)/(R - r)')
for R in (0.2, 0.6, 0.9, 0.99):
    for fr in (0.1, 0.3, 0.6, 0.9):
        w = min_weight_embedding(fr*R, R)
        out['embedding'].append([R, fr, w/(R - fr*R)]); print(R, fr, round(w/(R - fr*R), 6))
print('# random scan of admissible patches: smallest value of L E_P/(R - r), must be >= 1')
for R in (0.2, 0.6, 0.9, 0.99):
    worst = np.inf
    for _ in range(200000):
        u = rng.normal(size=3); x1 = u/np.linalg.norm(u)*(1 - R)*rng.uniform()**(1/3)
        v = rng.normal(size=3); x2 = v/np.linalg.norm(v)*(1 + R)*(1 + rng.exponential(0.5))
        y = rng.normal(size=3); x = y/np.linalg.norm(y)*R*rng.uniform()**(1/3)
        assert contains_diamond(x1, x2, R)
        worst = min(worst, weight_affine(x, x1, x2)/(R - np.linalg.norm(x)))
    out['scan'].append([R, worst]); print(R, round(worst, 6))
json.dump(out, open(os.path.join(os.path.dirname(__file__), '..', 'results', 'desitter_bound.json'), 'w'), indent=1)
