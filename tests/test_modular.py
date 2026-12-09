"""Regression tests (small lattices, a few seconds each)."""
import numpy as np
from modular.lattice import beta_profile
from modular.desitter import weight_affine, min_weight_embedding


def test_flat_ball_massive_follows_bound():
    o = beta_profile(20, '0.6', 100, 80, 2)
    assert abs(o['beta'][0] - 0.64014) < 2e-5
    assert all(b <= w for b, w in zip(o['beta'], o['bound']))          # the bound
    assert all(b > c + 0.03 for b, c in zip(o['beta'], o['conformal']))  # far from the conformal weight


def test_flat_ball_massless_is_conformal():
    o = beta_profile(20, '0.001', 100, 80, 2)
    assert max(abs(b - c) for b, c in zip(o['beta'], o['conformal'])) < 0.03


def test_de_sitter_ball():
    o = beta_profile(20, '0.6', 100, 80, 2, RoverL='0.5')
    assert abs(o['beta'][0] - 0.63812) < 2e-5
    assert all(b <= w for b, w in zip(o['beta'], o['bound']))


def test_de_sitter_bound():
    assert abs(weight_affine([0.3, 0, 0], [0, 0, 0], [1e9, 0, 0]) - 1.0) < 1e-6     # central patch: uniform weight L
    R, r = 0.7, 0.2
    assert abs(weight_affine([r, 0, 0], [-(1 - R), 0, 0], [1 + R, 0, 0]) - (R - r)) < 1e-12
    assert abs(min_weight_embedding(r, R) - (R - r)) < 1e-6


def test_affine_formula_matches_embedding():
    """Boost charge of a static patch computed in the 5d embedding space, for random patches and points."""
    L = 1.3
    def emb(eta, x):
        return np.concatenate([[(L*L - eta*eta + x@x)/(-2*eta)], -L*x/eta, [(L*L + eta*eta - x@x)/(-2*eta)]])
    def dot(a, b): return -a[0]*b[0] + a[1:]@b[1:]
    def normal(y):            # dot(n, X) is proportional to (x - y)^2 - eta^2
        return np.concatenate([[-(1 + y@y/L**2)], -2*y/L, [-1 + y@y/L**2]])
    rng = np.random.default_rng(3); h = 1e-6
    for _ in range(200):
        x1 = rng.normal(size=3)*0.3; x2 = x1 + rng.normal(size=3)*3
        x = x1 + (x2 - x1)*rng.uniform(-0.3, 0.45) + rng.normal(size=3)*0.2
        X = emb(-L, x); U = (emb(-L + h, x) - emb(-L - h, x))/(2*h)
        p, q = -normal(x1), normal(x2)
        Q = (dot(X, p)*dot(U, q) - dot(X, q)*dot(U, p))/dot(p, q)
        assert abs(Q - weight_affine(x, x1, x2, L)) < 1e-6
