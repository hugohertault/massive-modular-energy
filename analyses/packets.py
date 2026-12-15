"""Response of a packet localised in three dimensions, from the kernels of the sectors l = 0 .. lmax.

A Gaussian of width s centred at distance r0 from the centre of the ball, exp(-|x - x0|^2 / 2 s^2), is axially
symmetric: only m = 0 contributes, with radial functions
    f_l(r) = sqrt(4 pi (2l+1)) exp(-(r^2 + r0^2)/2 s^2) i_l(r r0 / s^2)        (i_l: modified spherical Bessel).
The radial variable of the sector l is b_l(j) = j f_l(j), and both the modular energy and the energy are sums over l
of the quadratic forms of each sector. The same profile is given to the field and to the momentum
(delta phi = b cos(theta), delta pi = -omega b sin(theta), omega^2 = sum_l b_l.W_l.b_l / sum_l b_l.b_l).

usage: python analyses/packets.py n mass R/L        (kernels results/kernels/ball_n{n}_m{mass}_x{R/L}_l{l}.npz)
output: results/packets_n{n}_m{mass}_x{R/L}.json

The ratio to the triangular-weight integral is extrapolated to cold packets as a polynomial in 1/(m s)^2."""
import sys, os, json, glob, re
import numpy as np
from scipy.special import ive
from modular.response import load_kernel, half_chain_coefficient

HERE = os.path.dirname(os.path.abspath(__file__)); KER = os.path.join(HERE, '..', 'results', 'kernels')
n, ms, x = int(sys.argv[1]), sys.argv[2], sys.argv[3]
kers = {}
for f in glob.glob(os.path.join(KER, f'ball_n{n}_m{ms}_x{x}_l*.npz')):
    kers[int(re.search(r'_l(\d+)\.npz$', f).group(1))] = load_kernel(f)
lmax = 0
while lmax + 1 in kers: lmax += 1
R = n + 0.5; j = np.arange(1, n + 1.0); m = kers[0]['m']; gamma = 1.5*float(x)/R


def radial(l, r0, s):
    z = j*r0/s**2
    return j*np.sqrt(4*np.pi*(2*l + 1))*np.exp(-(j - r0)**2/(2*s*s))*np.sqrt(np.pi/(2*z))*ive(l + 0.5, z)


def packet(r0, s):
    bb = bWb = kff = kpp = kfp = tri = triW = conf = confW = 0.0; share = []
    for l in range(lmax + 1):
        k = kers[l]; b = radial(l, r0, s); Wb = k['W']@b
        bb += b@b; bWb += b@Wb; share.append(b@b)
        kff += b@k['kff']@b; kpp += b@k['kpp']@b; kfp += b@k['kfp']@b
        tri += ((R - j)*b*b).sum(); triW += ((R - j)*b*Wb).sum()
        conf += ((R*R - j*j)/(2*R)*b*b).sum(); confW += ((R*R - j*j)/(2*R)*b*Wb).sum()
    w2 = bWb/bb; share = np.array(share)/bb
    # norm of the continuum Gaussian: pi^{3/2} s^3 ; fraction carried by l <= lmax on the lattice
    captured = bb/(np.pi**1.5*s**3)
    E = 0.5*bWb                                            # energy at every phase
    dK = 0.25*(kff + w2*kpp)                               # phase average
    Etri = 2*np.pi*0.25*(triW + w2*tri); Econf = 2*np.pi*0.25*(confW + w2*conf)
    amp = 0.5*np.hypot(0.5*(kff - w2*kpp), np.sqrt(w2)*kfp)
    return {'r0': r0, 's': s, 'ms': m*s, 'lmax': lmax, 'norm_captured': captured, 'share_last_l': float(share[-1]),
            'mean_l': float((share*np.arange(lmax + 1)).sum()), 'p_rms_over_m': float(np.sqrt(max(w2 - m*m, 0))/m),
            'ratio_point': dK/(2*np.pi*(R - r0)*E), 'ratio_triangular': dK/Etri, 'ratio_conformal': dK/Econf,
            'triangular_over_conformal': Etri/Econf, 'field_over_momentum': kff/(w2*kpp),
            'phase_amplitude': amp/dK, 'mixed_over_gamma_kpp': (kfp/(gamma*kpp) if gamma else None)}


out = {'n': n, 'm': m, 'mR': m*R, 'RoverL': float(x), 'lmax': lmax, 'half_chain': float(half_chain_coefficient(m)),
       'packets': [], 'cold_limit': []}
print(f'# n={n} m={m} mR={m*R:.1f} R/L={x} lmax={lmax} half-chain c={out["half_chain"]:.5f}')
print('# r0    s   ms  (p/m)^2  captured  last-l share  ratio to triangular  to conformal  phase amplitude')
for r0 in (16.0, 20.0, 24.0):
    xs, ys = [], []
    for s in (3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5):
        if r0 - 3*s <= 0 or r0 + 3*s > n: continue
        p = packet(r0, s); out['packets'].append({k: (float(v) if v is not None else None) for k, v in p.items()})
        xs.append(1/(m*s)**2); ys.append(p['ratio_triangular'])
        print(f"{r0:4.0f} {s:4.1f} {p['ms']:4.1f}  {p['p_rms_over_m']**2:.4f}  {p['norm_captured']:.6f}  {p['share_last_l']:.1e}   "
              f"{p['ratio_triangular']:.5f}   {p['ratio_conformal']:.5f}   {p['phase_amplitude']:.4f}")
    # cold limit: polynomial extrapolation of the ratio in 1/(m s)^2
    lin, quad = float(np.polyfit(xs, ys, 1)[-1]), float(np.polyfit(xs, ys, 2)[-1])
    out['cold_limit'].append({'r0': r0, 'widths': len(xs), 'linear': lin, 'quadratic': quad})
    print(f'#   r0={r0:.0f}: extrapolation to 1/(ms)^2 -> 0: linear {lin:.5f}, quadratic {quad:.5f}  (half-chain {out["half_chain"]:.5f})')
json.dump(out, open(os.path.join(HERE, '..', 'results', f'packets_n{n}_m{ms}_x{x}.json'), 'w'), indent=1)
