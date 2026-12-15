"""Responses of a stored modular kernel (double precision): quadratic forms Delta K = (1/2) xi^T k xi.

Conventions: xi = (phi, pi) on the sites of the region, k = [[kff, kfp], [kfp^T, kpp]], W the matrix of squared
frequencies restricted to the region. Ball: site j = 1..n at radius j, R = n + 1/2, and (phi_j, pi_j) are the
radial variables (r times the field, r times its momentum, up to the factor sqrt(4 pi))."""
import numpy as np
from scipy.special import ellipk


def load_kernel(path):
    d = np.load(path, allow_pickle=False)
    return {k: (d[k] if d[k].ndim else d[k].item()) for k in d.files}


def positions(ker):
    n = ker['n']
    if ker['geometry'] == 'ball':
        return np.arange(1, n + 1, dtype=float)
    return np.arange(n, dtype=float) - (n - 1)/2


def gaussian(ker, centre, s):
    return np.exp(-(positions(ker) - centre)**2/(2.0*s*s))


def phase_resolved(ker, b, r=None):
    """Equal-energy family delta phi = b cos(theta), delta pi = -omega b sin(theta), omega^2 = b.W.b/b.b.

    Returns A, B, C with Delta K/(F E) = (A + B)/2 + (A - B)/2 cos(2 theta) - C sin(2 theta), F = 2 pi (R - r),
    r the centre of the probe (default: centroid of b^2), and the rms momentum of the profile divided by m."""
    R = ker['R']; pos = np.abs(positions(ker))
    bb = b@b; bWb = b@ker['W']@b
    r = (pos*b*b).sum()/bb if r is None else r
    F = 2*np.pi*(R - r)
    A = (b@ker['kff']@b)/bWb/F
    B = (b@ker['kpp']@b)/bb/F
    C = (b@ker['kfp']@b)/np.sqrt(bWb*bb)/F
    m = ker['m']
    return {'r': r, 'r_over_R': r/R, 'A': A, 'B': B, 'C': C, 'mean': (A + B)/2,
            'min': (A + B)/2 - np.hypot((A - B)/2, C), 'max': (A + B)/2 + np.hypot((A - B)/2, C),
            'omega': np.sqrt(bWb/bb), 'p_rms_over_m': np.sqrt(max(bWb/bb - m*m, 0.0))/m}


def damped_mean(ker, b, gamma):
    """Ratio of the phase averages of Delta K and E for delta pi = -b [gamma cos + sqrt(omega^2 - gamma^2) sin]:
    (A + B)/2 - gamma C/omega. One-frequency sensitivity test of the damping by the expansion (gamma = 3/2L)."""
    p = phase_resolved(ker, b)
    return p['mean'] - gamma*p['C']/p['omega']


def uniform_momentum(ker):
    """Whole-ball response to a uniform physical momentum (delta phi = 0, radial variable pi_j = j).

    The initial energy density is uniform. Returns Delta K divided by the conformal weight applied to the same
    density, the same ratio for the triangular weight 2 pi (R - r) on the same sites, and (D+1)/D = 5/4."""
    assert ker['geometry'] == 'ball' and ker['ell'] == 0
    R = ker['R']; j = positions(ker); v = j
    dK = 0.5*v@ker['kpp']@v
    conf = 2*np.pi*R*0.5*(v*v*(1 - j*j/R**2)/2).sum()
    tri = 2*np.pi*0.5*(v*v*(R - j)).sum()
    return {'f': dK/conf, 'f_triangular_same_sites': tri/conf, 'f_continuum': 1.25}


def half_chain_coefficient(mu):
    """Momentum coefficient of the entanglement Hamiltonian of a massive harmonic half-chain, in units of the
    linear weight 2 pi (j - 1/2): c(mu) = (2/pi) K(-mu^2/4) = 1 - mu^2/16 + 9 mu^4/1024 + ...  (mu = m a)."""
    return 2/np.pi*ellipk(-mu*mu/4.0)
