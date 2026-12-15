"""Killing energy of comoving dust in the static patches of de Sitter space, and the bound on its modular energy.

Conformal coordinates: ds^2 = (L/eta)^2 (-d eta^2 + dx^2); the dust is at rest in x; slice eta = -L (a = 1).
A static patch is labelled by two points x1, x2 of the future boundary eta = 0: the interior of the past light
cone of x1 outside the past light cone of x2. In the Bunch-Davies state its modular Hamiltonian is 2 pi L times
the Killing energy. For a particle of unit mass at rest at x on the slice,

    L E_P(x) = L (x_m - x).d / |d|^2,   x_m = (x1 + x2)/2,   d = (x2 - x1)/2        (affine in x).

The patch contains the diamond of the ball |x| <= R exactly when |x1| <= L - R and |x2| >= L + R, and the
minimum of L E_P over these patches is R - |x|.

The same quantity in the embedding space (hyperboloid X.X = L^2 in 5d Minkowski space): a patch is the wedge
{X.(a+b) > 0, X.(a-b) > 0}, a spacelike, b timelike, a.b = 0, and L E_P = (X.a)(-U.b) + (U.a)(X.b)."""
import numpy as np
from scipy.optimize import minimize


def weight_affine(x, x1, x2, L=1.0):
    x, x1, x2 = map(np.asarray, (x, x1, x2))
    d = (x2 - x1)/2; xm = (x1 + x2)/2
    return L*np.dot(xm - x, d)/np.dot(d, d)


def contains_diamond(x1, x2, R, L=1.0):
    return np.linalg.norm(x1) <= L - R and np.linalg.norm(x2) >= L + R


# ---- embedding space, components (X0, X1, X4); enough for points on one axis -------------------------------
def _dot(x, y): return -x[0]*y[0] + x[1]*y[1] + x[2]*y[2]

def _frame(p):
    u, ph, ps = p
    b = np.array([np.cosh(u), np.sinh(u)*np.cos(ph), np.sinh(u)*np.sin(ph)])
    eA = np.array([np.sinh(u), np.cosh(u)*np.cos(ph), np.cosh(u)*np.sin(ph)])
    eB = np.array([0.0, -np.sin(ph), np.cos(ph)])
    return np.cos(ps)*eA + np.sin(ps)*eB, b

def _point(r, L): return np.array([r*r/(2*L), r, L - r*r/(2*L)])
def _vel(r, L): return np.array([1 + r*r/(2*L*L), r/L, -r*r/(2*L*L)])

def weight_embedding(p, r, L=1.0):
    a, b = _frame(p); X, U = _point(r, L), _vel(r, L)
    return _dot(X, a)*(-_dot(U, b)) + _dot(U, a)*_dot(X, b)

def _constraints(p, R, L):
    a, b = _frame(p); out = []
    for c in (1.0, -1.0):                       # edge of the ball
        X = np.array([R*R/(2*L), R*c, L - R*R/(2*L)])
        out += [_dot(X, a + b), _dot(X, a - b)]
    for sgn in (1.0, -1.0):                     # tips of the diamond, conformal times -L -+ R
        e = L/(L + sgn*R); X0 = np.array([L*(e - 1/e)/2, 0.0, L*(e + 1/e)/2])
        out += [_dot(X0, a + b), _dot(X0, a - b)]
    return np.array(out)

def witness(R, L=1.0):
    """The wedge that realises the minimum for a point on the positive X1 axis. In units L = 1,
    a = (-R, -1, R), b = (1 + R^2/2, R, -R^2/2): a.a = 1, b.b = -1, a.b = 0, and the boost charge of a comoving
    particle at radius r is R - r. It is the patch x1 = -(L - R) x/r, x2 = (L + R) x/r."""
    R = R/L
    return np.array([-R, -1.0, R]), np.array([1 + R*R/2, R, -R*R/2])

def weight_of_frame(a, b, r, L=1.0):
    X, U = _point(r, L), _vel(r, L)
    return _dot(X, a)*(-_dot(U, b)) + _dot(U, a)*_dot(X, b)

def min_weight_embedding(r, R, L=1.0, starts=60, seed=0):
    """Numerical minimum over the static patches that contain the diamond (no use of the affine formula)."""
    rng = np.random.default_rng(seed); best = np.inf
    p0s = [np.array([0.0, np.pi/2, 0.0]), np.array([0.0, np.pi/2, np.pi])] + [np.array([rng.normal(0, 0.7), rng.uniform(0, 2*np.pi), rng.uniform(0, 2*np.pi)]) for _ in range(starts)]
    for p0 in p0s:
        if np.any(_constraints(p0, R, L) < -1e-9): continue
        best = min(best, weight_embedding(p0, r, L))
        res = minimize(weight_embedding, p0, args=(r, L), constraints=[{'type': 'ineq', 'fun': _constraints, 'args': (R, L)}],
                       method='SLSQP', bounds=[(-4, 4), (-1, 8), (-1, 8)], options={'maxiter': 300, 'ftol': 1e-12})
        if res.success and np.all(_constraints(res.x, R, L) > -1e-7): best = min(best, res.fun)
    return best
