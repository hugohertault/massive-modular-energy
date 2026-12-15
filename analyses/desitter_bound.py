"""The bound on the modular energy of comoving dust in a de Sitter diamond: min over static patches = R - r.
Checks the affine formula against a direct minimisation in the embedding space and a random scan."""
import json, os, warnings
import numpy as np
from modular.desitter import weight_affine, contains_diamond, min_weight_embedding, witness, weight_of_frame, _constraints, _dot
warnings.filterwarnings('ignore')
rng = np.random.default_rng(1); out = {'embedding': [], 'scan': [], 'witness': []}
print('# witness wedge: R/L, r/R, charge/(R - r), smallest margin at the edge and tips (>= 0)')
for R in (0.2, 0.6, 0.9, 0.99):
    a, b = witness(R)
    assert abs(_dot(a, a) - 1) < 1e-12 and abs(_dot(b, b) + 1) < 1e-12 and abs(_dot(a, b)) < 1e-12
    for fr in (0.0, 0.1, 0.3, 0.6, 0.9):
        X = np.array([(fr*R)**2/2, fr*R, 1 - (fr*R)**2/2])
        margins = [min(_dot(Y, a + b), _dot(Y, a - b)) for Y in (np.array([R*R/2, R, 1 - R*R/2]), np.array([R*R/2, -R, 1 - R*R/2]))]
        for sgn in (1.0, -1.0):
            e = 1/(1 + sgn*R); Y = np.array([(e - 1/e)/2, 0.0, (e + 1/e)/2]); margins.append(min(_dot(Y, a + b), _dot(Y, a - b)))
        w = weight_of_frame(a, b, fr*R)
        out['witness'].append([R, fr, w/(R - fr*R), min(margins)]); print(R, fr, round(w/(R - fr*R), 12), f'{min(margins):.2e}')
print('# R/L   r/R   min (embedding)/(R - r)')
for R in (0.2, 0.6, 0.9, 0.99):
    for fr in (0.0, 0.1, 0.3, 0.6, 0.9):
        w = min_weight_embedding(fr*R, R, starts=400, seed=1)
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
