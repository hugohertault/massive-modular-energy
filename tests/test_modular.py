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
