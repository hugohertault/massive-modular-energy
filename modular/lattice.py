"""Modular Hamiltonian of a ball (or an interval) for a free massive scalar on a lattice.

The state is Gaussian, with correlators X = <phi phi>, P = <pi pi>, C = <{phi, pi}>/2 restricted to the region.
With sigma = [[X, C], [C^T, P]] and J the symplectic form, the modular Hamiltonian is K = (1/2) xi^T k xi,
xi = (phi, pi),
    k = sigma^{-1/2} h(-A^2) sigma^{-1/2},   A = sigma^{1/2} J sigma^{1/2},
    h(y) = sqrt(y) ln[(sqrt(y) + 1/2)/(sqrt(y) - 1/2)].
For C = 0 this reduces to the formulas of Casini and Huerta. The symplectic eigenvalues approach 1/2
exponentially fast, so the computation needs multiprecision arithmetic (mpmath); the number of digits must
grow with the number of sites (about 6.5 digits per site of the region in 3+1 dimensions).

Geometries
  ball      3+1 dimensions, angular momentum l, radial lattice j = 1..NT, region = sites 1..n, R = n + 1/2
            H = 1/2 sum_j [pi_j^2 + (j+1/2)^2 (phi_{j+1}/(j+1) - phi_j/j)^2 + (l(l+1)/j^2 + m^2) phi_j^2]
  interval  1+1 dimensions, chain of NT sites, region = n central sites, half-length R = n/2

States
  flat      Minkowski vacuum
  de Sitter Bunch-Davies state on the slice eta = -L of the flat slicing (a = 1, lattice comoving):
            each lattice mode of wavenumber k is f_k ~ (-eta)^{3/2} H^{(1)}_nu(-k eta), nu = sqrt(9/4 - m^2 L^2)
            (ball only)

Probe
  A lump of cold matter at rest, of profile b (Gaussian of width s sites), oscillating at its own frequency.
  Averaged over the phase, Delta K / E = beta = [b k_pp b / b.b + b k_ff b / b.W.b] / 2, with W the matrix of
  squared frequencies. beta(r) is the local inverse temperature seen by cold matter at r.
  The lump is cold only if its momentum spread 1/s is small compared with m: use m s >= 3.

Stored kernels
  compute_kernel() returns the three blocks of k in double precision, with the restricted matrix W of squared
  frequencies. All the responses of modular/response.py (phase-resolved probes, uniform profile) are quadratic
  forms of these blocks and are evaluated in double precision afterwards."""
import numpy as np
from mpmath import mp, mpf, mpc, matrix, sqrt, pi, log, eigsy, exp, hankel1, re, im, conj


def _ball_matrix(NT, ell):
    K = matrix(NT, NT)
    for j in range(1, NT + 1):
        i = j - 1
        K[i, i] += (mpf(j) + mpf(1)/2)**2/mpf(j)**2 + mpf(ell*(ell + 1))/mpf(j)**2
        if j > 1:
            K[i, i] += (mpf(j) - mpf(1)/2)**2/mpf(j)**2
        if j < NT:
            K[i, i+1] = K[i+1, i] = -(mpf(j) + mpf(1)/2)**2/(mpf(j)*(j + 1))
    return K


def _chain_matrix(NT):
    K = matrix(NT, NT)
    for i in range(NT):
        K[i, i] = 2
        if i < NT - 1:
            K[i, i+1] = K[i+1, i] = -1
    return K


def _diag(v):
    D = matrix(len(v), len(v))
    for i, x in enumerate(v):
        D[i, i] = x
    return D


def modular_kernel(X, P, C):
    """k (2n x 2n) from the restricted correlators. Raises if the precision is too low."""
    n = X.rows
    N2 = 2*n
    sig = matrix(N2, N2)
    for i in range(n):
        for j in range(n):
            sig[i, j] = X[i, j]; sig[n+i, n+j] = P[i, j]; sig[i, n+j] = C[i, j]; sig[n+j, i] = C[i, j]
    es, Os = eigsy(sig)
    sh = Os*_diag([sqrt(e) for e in es])*Os.T
    shi = Os*_diag([1/sqrt(e) for e in es])*Os.T
    J = matrix(N2, N2)
    for i in range(n):
        J[i, n+i] = 1; J[n+i, i] = -1
    A = sh*J*sh
    B = -(A*A); B = (B + B.T)/2
    eb, Ob = eigsy(B)
    if min(eb) <= mpf(1)/4:
        raise ArithmeticError('precision too low: raise dps')
    def h(y):
        v = sqrt(y)
        return v*log((v + mpf(1)/2)/(v - mpf(1)/2))
    k = shi*Ob*_diag([h(e) for e in eb])*Ob.T*shi
    return k, min(sqrt(e) for e in eb) - mpf(1)/2


def beta_profile(n, m, dps, NT, s, geometry='ball', ell=0, RoverL=0, step=None, s_list=None):
    """Local inverse temperature beta(r) seen by cold matter at rest.

    Returns a dict with r/R, beta/(2 pi R), the conformal weight (R^2 - r^2)/(2 R^2) and the bound (R - r)/R."""
    mp.dps = dps
    m = mpf(m); s = mpf(s); x = mpf(RoverL)
    if isinstance(RoverL, str) and float(RoverL) == 0: x = mpf(0)
    if geometry == 'ball':
        Km = _ball_matrix(NT, ell); first = 0; R = mpf(n) + mpf(1)/2
    else:
        Km = _chain_matrix(NT); first = (NT - n)//2; R = mpf(n)/2
    ek, Ok = eigsy(Km)
    if x == 0:
        xs = [1/(2*sqrt(e + m*m)) for e in ek]; ps = [sqrt(e + m*m)/2 for e in ek]; cs = [mpf(0)]*NT
    else:
        if geometry != 'ball':
            raise ValueError('de Sitter: ball only')
        L = R/x; nu = sqrt(mpc(mpf(9)/4 - m*m*L*L))
        xs, ps, cs = [], [], []
        for e in ek:
            z = sqrt(e)*L
            H = hankel1(nu, z); dH = hankel1(nu - 1, z) - nu/z*H
            f = L**1.5*H; df = -mpf(3)/2*sqrt(L)*H - sqrt(e)*L**1.5*dH
            w = abs(2*im(f*conj(df)))
            xs.append(abs(f)**2/w); ps.append(abs(df)**2/w); cs.append(re(conj(f)*df)/w)
    def restrict(v):
        return (Ok*_diag(v)*Ok.T)[first:first+n, first:first+n]
    k, gap = modular_kernel(restrict(xs), restrict(ps), restrict(cs))
    widths = [mpf(w) for w in (s_list if s_list else [s])]
    out = {'n': n, 'm': float(m), 'mR': float(m*R), 'RoverL': float(x), 'ell': ell, 'geometry': geometry,
           'dps': dps, 'NT': NT, 's': float(widths[0]), 'log10_min_gap': float(log(gap, 10)), 'probes': {}}
    for w in widths:
        pr = _probe(k, Km, n, first, m, R, w, geometry, step)
        out['probes'][str(float(w))] = pr
    out.update(out['probes'][str(float(widths[0]))])
    return out


def _probe(k, Km, n, first, m, R, s, geometry, step):
    out = {'r': [], 'beta': [], 'conformal': [], 'bound': [], 'beta_pi': [], 'beta_phi': []}
    step = step or max(1, n//14)
    for r0 in range(int(3*s) + 1, n - int(3*s) + 1, step):
        if geometry == 'ball':
            pos = [mpf(j) for j in range(1, n + 1)]; r = mpf(r0)
        else:
            pos = [mpf(j) - (mpf(n) - 1)/2 for j in range(n)]; r = pos[r0 - 1]
        centre = mpf(r0) if geometry == 'ball' else r
        b = [exp(-(p - centre)**2/(2*s*s)) for p in pos]
        bb = sum(v*v for v in b)
        kpp = sum(b[i]*k[n+i, n+j]*b[j] for i in range(n) for j in range(n))
        kff = sum(b[i]*k[i, j]*b[j] for i in range(n) for j in range(n))
        bWb = sum(b[i]*Km[first+i, first+j]*b[j] for i in range(n) for j in range(max(0, i-1), min(n, i+2))) + m*m*bb
        beta = (kpp/bb + kff/bWb)/2
        a = abs(r)
        out['r'].append(float(a/R)); out['beta'].append(float(beta/(2*pi*R)))
        out['beta_pi'].append(float(kpp/bb/(2*pi*R))); out['beta_phi'].append(float(kff/bWb/(2*pi*R)))
        out['conformal'].append(float((R*R - a*a)/(2*R*R))); out['bound'].append(float((R - a)/R))
    return out


# ---- kernels stored in double precision ---------------------------------------------------------------------
def modular_kernel_flat(X, P):
    """Blocks k_phiphi and k_pipi when C = 0 (state invariant under time reversal). Uses n x n matrices only:
    X^{1/2} P X^{1/2} = V c^2 V^T,  k_pipi = X^{1/2} V [ln((c+1/2)/(c-1/2))/c] V^T X^{1/2},
    k_phiphi = X^{-1/2} V [c ln((c+1/2)/(c-1/2))] V^T X^{-1/2}. Same result as modular_kernel(X, P, 0)."""
    ex, Ox = eigsy(X)
    xh = Ox*_diag([sqrt(e) for e in ex])*Ox.T
    xhi = Ox*_diag([1/sqrt(e) for e in ex])*Ox.T
    B = xh*P*xh; B = (B + B.T)/2
    eb, V = eigsy(B)
    if min(eb) <= mpf(1)/4:
        raise ArithmeticError('precision too low: raise dps')
    cs = [sqrt(e) for e in eb]
    lg = [log((c + mpf(1)/2)/(c - mpf(1)/2)) for c in cs]
    kpp = xh*V*_diag([l/c for l, c in zip(lg, cs)])*V.T*xh
    kff = xhi*V*_diag([l*c for l, c in zip(lg, cs)])*V.T*xhi
    return kff, kpp, min(cs) - mpf(1)/2


def restricted_correlators(n, m, NT, geometry='ball', ell=0, RoverL=0, layout='centre'):
    """X, P, C restricted to the region, the matrix of the full lattice, the first site of the region and R.

    layout (interval only): 'centre' puts the n sites in the middle of the chain, 'end' at its Dirichlet end
    (half-chain when NT = 2n and m NT >> 1)."""
    m = mpf(m); x = mpf(RoverL)
    if geometry == 'ball':
        Km = _ball_matrix(NT, ell); first = 0; R = mpf(n) + mpf(1)/2
    else:
        Km = _chain_matrix(NT); first = (NT - n)//2 if layout == 'centre' else 0
        R = mpf(n)/2 if layout == 'centre' else mpf(n) + mpf(1)/2
    ek, Ok = eigsy(Km)
    if x == 0:
        xs = [1/(2*sqrt(e + m*m)) for e in ek]; ps = [sqrt(e + m*m)/2 for e in ek]; cs = None
    else:
        if geometry != 'ball':
            raise ValueError('de Sitter: ball only')
        L = R/x; nu = sqrt(mpc(mpf(9)/4 - m*m*L*L))
        xs, ps, cs = [], [], []
        for e in ek:
            z = sqrt(e)*L
            H = hankel1(nu, z); dH = hankel1(nu - 1, z) - nu/z*H
            f = L**1.5*H; df = -mpf(3)/2*sqrt(L)*H - sqrt(e)*L**1.5*dH
            w = abs(2*im(f*conj(df)))
            xs.append(abs(f)**2/w); ps.append(abs(df)**2/w); cs.append(re(conj(f)*df)/w)
    def restrict(v):
        return (Ok*_diag(v)*Ok.T)[first:first+n, first:first+n]
    return restrict(xs), restrict(ps), (restrict(cs) if cs is not None else None), Km, first, R


def _to_numpy(M):
    return np.array([[float(M[i, j]) for j in range(M.cols)] for i in range(M.rows)])


def compute_kernel(n, m, dps, NT, geometry='ball', ell=0, RoverL=0, layout='centre'):
    """Modular kernel of the region in double precision.

    Returns a dict of numpy arrays kff, kpp, kfp (blocks of k for xi = (phi, pi)), W (restriction to the region
    of the matrix of squared frequencies, mass term included) and the parameters. m and RoverL may be strings or
    mpmath numbers (use strings for values that are not exact in binary)."""
    mp.dps = dps
    m = mpf(m); x = mpf(RoverL)
    X, P, C, Km, first, R = restricted_correlators(n, m, NT, geometry, ell, x, layout)
    if C is None:
        kff, kpp, gap = modular_kernel_flat(X, P)
        kfp = np.zeros((n, n)); kff = _to_numpy(kff); kpp = _to_numpy(kpp)
    else:
        k, gap = modular_kernel(X, P, C)
        kff = _to_numpy(k[0:n, 0:n]); kpp = _to_numpy(k[n:2*n, n:2*n]); kfp = _to_numpy(k[0:n, n:2*n])
    W = _to_numpy(Km[first:first+n, first:first+n]) + float(m*m)*np.eye(n)
    return {'kff': kff, 'kpp': kpp, 'kfp': kfp, 'W': W, 'n': n, 'm': float(m), 'R': float(R), 'mR': float(m*R),
            'RoverL': float(x), 'ell': ell, 'geometry': geometry, 'layout': layout, 'dps': dps, 'NT': NT,
            'log10_min_gap': float(log(gap, 10))}
