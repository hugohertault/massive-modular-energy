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


def test_witness_wedge_symbolic():
    """The wedge a = (-R, -1, R), b = (1 + R^2/2, R, -R^2/2) (units L = 1) realises the minimum R - r."""
    import sympy as sp
    R, r = sp.symbols('R r', positive=True)
    dot = lambda x, y: -x[0]*y[0] + x[1]*y[1] + x[2]*y[2]
    a = (-R, -1, R); b = (1 + R**2/2, R, -R**2/2)
    assert sp.simplify(dot(a, a) - 1) == 0 and sp.simplify(dot(b, b) + 1) == 0 and sp.simplify(dot(a, b)) == 0
    X = (r**2/2, r, 1 - r**2/2); U = (1 + r**2/2, r, -r**2/2)
    assert sp.simplify(dot(X, a)*(-dot(U, b)) + dot(U, a)*dot(X, b) - (R - r)) == 0
    # the two null normals admit the diamond: zero margin on one of them at the edge point on the axis and at
    # the tips, non-negative elsewhere
    for sign in (1, -1):
        edge = (R**2/2, sign*R, 1 - R**2/2)
        e = 1/(1 + sign*R); tip = ((e - 1/e)/2, 0, (e + 1/e)/2)
        for Y in (edge, tip):
            for s2 in (1, -1):
                n = tuple(ai + s2*bi for ai, bi in zip(a, b))
                val = sp.simplify(dot(Y, n))
                assert val == 0 or all(val.subs(R, v) > 0 for v in (sp.Rational(1, 10), sp.Rational(1, 2), sp.Rational(9, 10)))


def test_minimum_both_central_positions():
    from modular.desitter import witness, weight_of_frame
    for R in (0.2, 0.6, 0.9, 0.99):
        a, b = witness(R)
        for fr in (0.0, 0.1):
            assert abs(weight_of_frame(a, b, fr*R)/(R - fr*R) - 1) < 1e-12


def test_flat_fast_path_and_phase_average():
    """Stored kernel (n x n path for C = 0) reproduces the multiprecision probe of beta_profile."""
    from modular.lattice import compute_kernel
    from modular.response import gaussian, phase_resolved
    ker = compute_kernel(20, '0.6', 100, 80)
    o = beta_profile(20, '0.6', 100, 80, 2)
    p = phase_resolved(ker, gaussian(ker, 7, 2.0), r=7.0)
    assert abs(p['mean']*(20.5 - 7)/20.5 - o['beta'][0]) < 1e-10
    assert p['C'] == 0


def test_de_sitter_mixed_block():
    """General path: phase average equals beta_profile, and the mixed block is not zero in de Sitter space."""
    from modular.lattice import compute_kernel
    from modular.response import gaussian, phase_resolved
    ker = compute_kernel(20, '0.6', 100, 80, RoverL='0.5')
    o = beta_profile(20, '0.6', 100, 80, 2, RoverL='0.5')
    p = phase_resolved(ker, gaussian(ker, 7, 2.0), r=7.0)
    assert abs(p['mean']*(20.5 - 7)/20.5 - o['beta'][0]) < 1e-10
    assert abs(p['C']) > 1e-3
    assert p['min'] < p['mean'] < p['max']


def test_half_chain_coefficient():
    """Momentum weights of a massive harmonic half-chain next to the cut: 2 pi (distance) (2/pi) K(-mu^2/4)."""
    from modular.lattice import compute_kernel
    from modular.response import half_chain_coefficient
    ker = compute_kernel(16, '0.6', 120, 32, geometry='interval', layout='end')
    d = np.diag(ker['kpp'])[-3:]/(2*np.pi*np.array([2.5, 1.5, 0.5]))
    assert np.max(np.abs(d - half_chain_coefficient(0.6))) < 5e-5
    assert abs(half_chain_coefficient(0.6) - (1 - 0.36/16 + 9*0.6**4/1024)) < 1e-4     # next order


def test_odd_sector_of_interval_is_half_line():
    """Kernel of the first n sites of a Dirichlet chain = odd projection of the kernel of the 2n+1 central sites
    of the doubled chain (radial reduction of the l = 0 mode, lattice version)."""
    from modular.lattice import compute_kernel
    n, M = 8, 24
    half = compute_kernel(n, '0.5', 80, M, geometry='interval', layout='end')
    full = compute_kernel(2*n + 1, '0.5', 80, 2*M + 1, geometry='interval')
    O = np.zeros((2*n + 1, n))                      # odd vectors: site n is the centre
    for j in range(1, n + 1):
        O[n + j, j - 1] = 1/np.sqrt(2); O[n - j, j - 1] = -1/np.sqrt(2)
    for blk in ('kpp', 'kff'):
        odd = O.T@full[blk]@O
        assert np.max(np.abs(odd - half[blk]))/np.max(np.abs(half[blk])) < 1e-12
    E_ = np.zeros((2*n + 1, n + 1)); E_[n, 0] = 1    # even vectors decouple
    for j in range(1, n + 1):
        E_[n + j, j] = E_[n - j, j] = 1/np.sqrt(2)
    assert np.max(np.abs(O.T@full['kpp']@E_)) < 1e-12


def test_uniform_momentum_whole_ball():
    """Whole-ball response to a uniform momentum, small lattice: between the conformal value and 5/4."""
    from modular.lattice import compute_kernel
    from modular.response import uniform_momentum, half_chain_coefficient
    ker = compute_kernel(20, '0.6', 100, 80)
    u = uniform_momentum(ker)
    assert 1.15 < u['f'] < 1.25
    assert abs(u['f'] - 1.22083) < 1e-4


def test_packets_three_dimensions():
    """Gaussian packet localised in 3D from the stored kernels l = 0..32 (flat, n = 40, ma = 0.6)."""
    import json, os, subprocess, sys
    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
    subprocess.run([sys.executable, os.path.join(root, 'analyses', 'packets.py'), '40', '0.6', '0'], check=True,
                   capture_output=True)
    d = json.load(open(os.path.join(root, 'results', 'packets_n40_m0.6_x0.json')))
    assert d['lmax'] == 32
    p = next(q for q in d['packets'] if q['r0'] == 20.0 and q['s'] == 4.0)
    assert abs(p['norm_captured'] - 1) < 1e-6 and abs(p['ratio_triangular'] - 0.95100) < 2e-5
    c = next(q for q in d['cold_limit'] if q['r0'] == 20.0)
    assert abs(c['quadratic'] - d['half_chain']) < 1.5e-3
