"""Derived quantities and the tables of the paper, from the archived runs.

Reads results/*.json (probe profiles) and results/kernels/*.npz (stored kernels); writes results/derived.json and
paper/tables/*.tex. No interpolation: every number is evaluated at a probe position, r/R = j/(n + 1/2)."""
import os, json, glob
import numpy as np
from modular.response import (load_kernel, gaussian, phase_resolved, damped_mean, uniform_momentum,
                              half_chain_coefficient)

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'results'); KER = os.path.join(RES, 'kernels'); TAB = os.path.join(HERE, '..', 'paper', 'tables')
os.makedirs(TAB, exist_ok=True)
out = {}


def run(name):
    return json.load(open(os.path.join(RES, name + '.json')))


def probes(d):
    return d['probes'] if 'probes' in d else {str(float(d['s'])): d}


def at(pr, n, j):
    """Value of beta/(2 pi R) of a probe list at site j (exact position)."""
    i = int(np.argmin(np.abs(np.array(pr['r'])*(n + 0.5) - j)))
    assert abs(pr["r"][i]*(n + 0.5) - j) < 0.03          # some archived abscissae were rounded to three decimals
    return pr['beta'][i], pr['bound'][i], pr['conformal'][i]


def write(name, lines):
    open(os.path.join(TAB, name + '.tex'), 'w').write('\n'.join(lines) + '\n')


def f3(x): return f'${x:.3f}$'
def f4(x): return f'${x:.4f}$'


# ---- Table 1 (flat survey) and Table 4 (de Sitter survey): s = 3, n = 40, sites j = 12, 18, 24, 30 -----------
J40 = [12, 18, 24, 30]
def survey_row(label, name):
    pr = probes(run(name))['3.0']
    return label + ' & ' + ' & '.join(f3(at(pr, 40, j)[0]) for j in J40) + r' \\'
d0 = probes(run('ball_n40_m0.6_x0_l0'))['3.0']
head = ['$r/R$ & ' + ' & '.join(f3(j/40.5) for j in J40) + r' \\', r'\midrule',
        r'conformal weight, $(R^2-r^2)/2R^2$ & ' + ' & '.join(f3(at(d0, 40, j)[2]) for j in J40) + r' \\',
        r'tangent-wedge weight, $(R-r)/R$ & ' + ' & '.join(f3(at(d0, 40, j)[1]) for j in J40) + r' \\', r'\midrule']
write('tab_flat', head + [
    survey_row(r'$mR=0.04$', 'ball_n40_m0.001_x0_l0'), survey_row(r'$mR=6.1$', 'ball_n40_m0.15_x0_l0'),
    survey_row(r'$mR=12.2$', 'ball_n40_m0.3_x0_l0'), survey_row(r'$mR=24.3$', 'ball_n40_m0.6_x0_l0'), r'\midrule',
    survey_row(r'$mR=24.3$, $\ell=2$', 'ball_n40_m0.6_x0_l2'), survey_row(r'$mR=24.3$, $\ell=6$', 'ball_n40_m0.6_x0_l6')])
write('tab_ds', head + [
    survey_row(r'$R=L/2$, $mR=12.2$', 'ball_n40_m0.3_x0.5_l0'), survey_row(r'$R=L/2$, $mR=24.3$', 'ball_n40_m0.6_x0.5_l0'),
    survey_row(r'$R=0.9\,L$, $mR=24.3$', 'ball_n40_m0.6_x0.9_l0'), r'\midrule',
    survey_row(r'$R=L$, $mL=6.1$', 'ball_n40_m0.15_x1.0_l0'), survey_row(r'$R=L$, $mL=12.2$', 'ball_n40_m0.3_x1.0_l0'),
    survey_row(r'$R=L$, $mL=24.3$', 'ball_n40_m0.6_x1.0_l0'), r'\midrule',
    survey_row(r'$R=L$, $mL=24.3$, $\ell=2$', 'ball_n40_m0.6_x1.0_l2'), survey_row(r'$R=L$, $mL=24.3$, $\ell=6$', 'ball_n40_m0.6_x1.0_l6')])

# ---- Table 2: phase-averaged response of wide probes, n = 60, s = 5, sites j = 20, 28, 36, 44 ----------------
J60 = [20, 28, 36, 44]
rows = ['$r/R$ & ' + ' & '.join(f3(j/60.5) for j in J60) + r' \\', r'\midrule']
out['wide_probes'] = {}
for item in [(r'flat, $mR=24.2$ ($ma=0.4$)', 'ball_n60_m0.4_x0_l0'), (r'flat, $mR=36.3$ ($ma=0.6$)', 'ball_n60_m0.6_x0_l0'), None,
                    (r'de Sitter, $R=L$, $mL=24.2$', 'ball_n60_m0.4_x1.0_l0'), (r'de Sitter, $R=L$, $mL=36.3$', 'ball_n60_m0.6_x1.0_l0')]:
    if item is None: rows.append(r'\midrule'); continue
    label, name = item
    pr = probes(run(name))['5.0']
    v = [at(pr, 60, j)[0]/at(pr, 60, j)[1] for j in J60]
    out['wide_probes'][name] = v
    rows.append(label + ' & ' + ' & '.join(f4(x) for x in v) + r' \\')
write('tab_wide', rows)

# ---- plateau and half-chain coefficient ----------------------------------------------------------------------
out['plateau'] = []
rows = []
for name, n, ma in [('ball_n40_m0.3_x0_l0', 40, 0.3), ('ball_n60_m0.4_x0_l0', 60, 0.4), ('ball_n60_m0.6_x0_l0', 60, 0.6)]:
    d = run(name)
    rec = {'run': name, 'ma': ma, 'half_chain': half_chain_coefficient(ma)}
    for s, pr in probes(d).items():
        if not pr['r']:
            continue
        ra = np.array(pr['beta'])/np.array(pr['bound'])
        rec['s' + s] = {'min': ra.min(), 'max': ra.max(), 'sites': [round(r*(n + 0.5)) for r in pr['r']], 'ms': ma*float(s)}
    out['plateau'].append(rec)
    r5 = rec['s5.0']
    rows.append(f"${ma}$ & ${n}$ & ${ma*(n+0.5):.1f}$ & ${ma*5:.1f}$ & {f4(r5['min'])} to {f4(r5['max'])} & {f4(rec['half_chain'])} \\\\")
write('tab_plateau', rows)

# ---- whole-ball response to a uniform momentum, m R fixed ----------------------------------------------------
def series(mR, x):
    rec = []
    for f in sorted(glob.glob(os.path.join(KER, f'ball_n*_mR{mR}_x{x}_l0.npz'))):
        k = load_kernel(f); u = uniform_momentum(k)
        rec.append({'n': int(k['n']), 'ma': k['m'], 'f': u['f'], 'f_over_c': u['f']/half_chain_coefficient(k['m']),
                    'triangular_same_sites': u['f_triangular_same_sites'], 'log10_min_gap': k['log10_min_gap'], 'dps': int(k['dps'])})
    return sorted(rec, key=lambda r: r['n'])

def extrapolate(rec, nmin=0, order=1):
    rr = [r for r in rec if r['n'] >= nmin]
    if len(rr) < order + 1: return None
    x = np.array([r['ma']**2 for r in rr]); y = np.array([r['f'] for r in rr])
    return float(np.polyfit(x, y, order)[-1])

out['uniform'] = {}
for mR in ('6', '12', '24', '36', '48'):
    for x in ('0', '1.0'):
        rec = series(mR, x)
        if not rec: continue
        e = {'runs': rec, 'fit_linear_all': extrapolate(rec)}
        if len(rec) >= 5:
            e['fit_linear_three_finest'] = extrapolate(rec[-3:]); e['fit_quadratic_all'] = extrapolate(rec, order=2)
        out['uniform'][f'mR{mR}_x{x}'] = e
if 'mR24_x0' in out['uniform'] and 'mR24_x1.0' in out['uniform']:
    fl = {r['n']: r for r in out['uniform']['mR24_x0']['runs']}; ds = {r['n']: r for r in out['uniform']['mR24_x1.0']['runs']}
    rows = []
    for n in sorted(fl):
        d = ds.get(n)
        rows.append(f"${n}$ & ${fl[n]['ma']:.4f}$ & ${fl[n]['f']:.5f}$ & ${fl[n]['f_over_c']:.5f}$ & " +
                    (f"${d['f']:.5f}$ & ${d['f_over_c']:.5f}$" if d else '-- & --') + r' \\')
    rows.append(r'\midrule')
    for key, lab in [('fit_linear_all', r'linear in $(ma)^2$, all lattices'), ('fit_linear_three_finest', r'linear in $(ma)^2$, three finest'),
                     ('fit_quadratic_all', r'quadratic in $(ma)^2$, all lattices')]:
        a, b = out['uniform']['mR24_x0'].get(key), out['uniform']['mR24_x1.0'].get(key)
        if a is None: continue
        rows.append(f"\\multicolumn{{2}}{{l}}{{{lab}}} & ${a:.5f}$ & & ${b:.5f}$ & \\\\")
    write('tab_uniform', rows)
rows = []
for mR in ('6', '12', '24', '36', '48'):
    e = out['uniform'].get(f'mR{mR}_x0')
    if not e: continue
    rr = [r for r in e['runs'] if r['n'] in (30, 40, 60)]
    if len(rr) < 3: continue
    e['fit_linear_30_40_60'] = extrapolate(rr)
    e['fit_f_over_c_30_40_60'] = float(np.polyfit([r['ma']**2 for r in rr], [r['f_over_c'] for r in rr], 1)[-1])
    rows.append(f"${mR}$ & " + ' & '.join(f"${r['f']:.5f}$" for r in rr) + ' & & '
                + ' & '.join(f"${r['f_over_c']:.5f}$" for r in rr) + f" & ${e['fit_f_over_c_30_40_60']:.5f}$" + r' \\')
write('tab_mass', rows)

# ---- phase-resolved response -----------------------------------------------------------------------------------
out['phase'] = []
rows = []
for name, j, s in [('ball_n60_m0.4_x1.0_l0', 28, 5.0), ('ball_n60_m0.6_x1.0_l0', 28, 5.0),
                   ('ball_n60_m0.4_x0_l0', 28, 5.0), ('ball_n60_m0.6_x0_l0', 28, 5.0)]:
    f = os.path.join(KER, name + '.npz')
    if not os.path.exists(f): continue
    k = load_kernel(f)
    for jj in ([20, 28, 36, 44] if 'x1.0' in name else [28]):
        p = phase_resolved(k, gaussian(k, jj, s)); p = {a: float(b) for a, b in p.items()}
        p.update(run=name, site=jj, s=s, mR=k['mR'])
        if k['RoverL'] > 0:
            p['damped_mean'] = float(damped_mean(k, gaussian(k, jj, s), 1.5*k['RoverL']/k['R']))
        out['phase'].append(p)
        if jj == j:
            rows.append((f"de Sitter, $mL={k['mR']:.1f}$" if k['RoverL'] > 0 else f"flat, $mR={k['mR']:.1f}$") +
                        f" & ${p['A']:.5f}$ & ${p['B']:.5f}$ & ${p['C']:.5f}$ & ${p['min']:.4f}$ & ${p['mean']:.4f}$ & ${p['max']:.4f}$ & " +
                        (f"${p['damped_mean']:.4f}$" if 'damped_mean' in p else '--') + r' \\')
write('tab_phase', rows)

# ---- width of the probe: s = 8 against s = 5 at the same sites (n = 60), and s = 3 against s = 5 (n = 40) -------------
out['width'] = {}
for name in ('ball_n60_m0.4_x0_l0', 'ball_n60_m0.6_x0_l0', 'ball_n60_m0.4_x1.0_l0', 'ball_n60_m0.6_x1.0_l0'):
    f = os.path.join(KER, name + '.npz')
    if not os.path.exists(f): continue
    k = load_kernel(f)
    out['width'][name] = float(max(abs(phase_resolved(k, gaussian(k, j, 8.0), r=j)['mean'] - phase_resolved(k, gaussian(k, j, 5.0), r=j)['mean'])
                                   for j in (25, 29, 33)))
pr = probes(run('ball_n40_m0.3_x1.0_l0'))
out['width']['ds_mL12_site16'] = {s: at(pr[s], 40, 16)[0]/at(pr[s], 40, 16)[1] for s in ('3.0', '5.0')}
for p in out['phase']:
    if 'damped_mean' in p:
        k = load_kernel(os.path.join(KER, p['run'] + '.npz'))
        p['C_predicted'] = float(1.5*k['RoverL']/k['R']/p['omega'])        # 3/(2 omega L)

# ---- mixed block in de Sitter space: symmetric part against (3/2L) k_pipi on smooth probes ---------------------
out['mixed'] = []
rows = []
for name in ('ball_n60_mR12_x1.0_l0', 'ball_n60_m0.4_x1.0_l0', 'ball_n60_m0.6_x1.0_l0', 'ball_n60_mR48_x1.0_l0'):
    f = os.path.join(KER, name + '.npz')
    if not os.path.exists(f): continue
    k = load_kernel(f); gam = 1.5*k['RoverL']/k['R']; rec = {'run': name, 'mL': k['mR']}
    for s_ in (5.0, 8.0):
        b = gaussian(k, 36, s_); p = phase_resolved(k, b, r=36.0)
        rec[f's{s_:.0f}'] = {'C': float(p['C']), 'gammaB_over_omega': float(gam*p['B']/p['omega']),
                             'ratio': float((b@k['kfp']@b)/(gam*(b@k['kpp']@b))), 'min': float(p['min']), 'mean': float(p['mean']), 'max': float(p['max'])}
    A_ = (k['kfp'] - k['kfp'].T)/2; S_ = (k['kfp'] + k['kfp'].T)/2
    jj = k['n'] - 6; rec['antisym_edge_weight'] = float(2*A_[jj, jj - 1]/(2*np.pi)); rec['edge_patch_weight'] = float((k['R'] - (jj + 0.5))**2/(2*k['R']/k['RoverL']))
    rec['antisym_over_sym_norm'] = float(np.linalg.norm(A_)/np.linalg.norm(S_))
    out['mixed'].append(rec)
    a5, a8 = rec['s5'], rec['s8']
    rows.append(f"${k['mR']:.1f}$ & ${a5['C']:.5f}$ & ${a5['gammaB_over_omega']:.5f}$ & ${a5['ratio']:.4f}$ & ${a8['C']:.5f}$ & ${a8['gammaB_over_omega']:.5f}$ & ${a8['ratio']:.4f}$ & ${a8['min']:.3f}$ to ${a8['max']:.3f}$" + r' \\')
write('tab_mixed', rows)

# ---- packets localised in three dimensions (analyses/packets.py) -------------------------------------------------
out['packets'] = {}
for x in ('0', '1.0'):
    fn = os.path.join(RES, f'packets_n40_m0.6_x{x}.json')
    if os.path.exists(fn): out['packets']['x' + x] = json.load(open(fn))
if out['packets']:
    pk = {x: {(q['r0'], q['s']): q for q in v['packets']} for x, v in out['packets'].items()}
    cell = lambda x, r0, s_: (f"${pk[x][(r0, s_)]['ratio_triangular']:.4f}$" if x in pk and (r0, s_) in pk[x] else '--')
    rows = []
    for s_ in (3.0, 4.0, 5.0, 6.0):
        q = pk['x0'][(20.0, s_)]
        rows.append(f"${q['ms']:.1f}$ & ${q['p_rms_over_m']**2:.3f}$ & " + ' & '.join(cell(x, r0, s_) for x in ('x0', 'x1.0') for r0 in (16.0, 20.0, 24.0)) + r' \\')
    cold = lambda x, r0: next((f"${c['quadratic']:.4f}$" for c in out['packets'].get(x, {}).get('cold_limit', []) if c['r0'] == r0), '--')
    rows.append(r'\midrule')
    rows.append(r'$\infty$ & $0$ & ' + ' & '.join(cold(x, r0) for x in ('x0', 'x1.0') for r0 in (16.0, 20.0, 24.0)) + r' \\')
    write('tab_packets', rows)

# ---- same probe in units of R on five lattices (m R = 24, r/R = 0.46, s/R = 1/8) ----------------------------
out['fixed_shape'] = {}
for x in ('0', '1.0'):
    rec = []
    for f in sorted(glob.glob(os.path.join(KER, f'ball_n*_mR24_x{x}_l0.npz'))):
        k = load_kernel(f); R = k['R']
        p = phase_resolved(k, gaussian(k, 0.46*R, R/8))
        F = (R - 0.46*R)/(R - p['r'])                       # refer to the nominal centre
        rec.append({'n': int(k['n']), 'ma': k['m'], 'mean': float(p['mean']/F), 'min': float(p['min']/F), 'max': float(p['max']/F),
                    'half_chain': float(half_chain_coefficient(k['m']))})
    rec.sort(key=lambda r: r['n'])
    if len(rec) >= 3:
        xx = np.array([r['ma']**2 for r in rec]); yy = np.array([r['mean'] for r in rec])
        out['fixed_shape'][f'x{x}'] = {'runs': rec, 'fit_linear_all': float(np.polyfit(xx, yy, 1)[-1]),
                                       'fit_linear_three_finest': float(np.polyfit(xx[-3:], yy[-3:], 1)[-1])}

# ---- smooth extended profile with both phases: b_j = j (1 - j^2/R^2)^2 ------------------------------------------
def smooth_profile(k):
    R = k['R']; j = np.arange(1, k['n'] + 1.0); b = j*(1 - j*j/R**2)**2
    Wb = k['W']@b; w2 = (b@Wb)/(b@b)
    a = 0.5*b@k['kff']@b; q = 0.5*w2*(b@k['kpp']@b); c = 0.5*np.sqrt(w2)*(b@k['kfp']@b)
    tri = 2*np.pi*0.5*(((R - j)*b*Wb).sum() + w2*((R - j)*b*b).sum())
    conf = 2*np.pi*0.5*(((R*R - j*j)/(2*R)*b*Wb).sum() + w2*((R*R - j*j)/(2*R)*b*b).sum())
    mean = a + q
    return {'n': int(k['n']), 'ma': k['m'], 'ratio_triangular': float(mean/tri), 'ratio_conformal': float(mean/conf),
            'triangular_over_conformal': float(tri/conf), 'phase_amplitude': float(np.hypot(a - q, 2*c)/mean),
            'field_part_over_triangular': float(a/(2*np.pi*0.5*((R - j)*b*Wb).sum())),
            'momentum_part_over_triangular': float(q/(2*np.pi*0.5*w2*((R - j)*b*b).sum())),
            'half_chain': float(half_chain_coefficient(k['m']))}
out['smooth_profile'] = {}
for x in ('0', '1.0'):
    out['smooth_profile'][f'x{x}'] = sorted([smooth_profile(load_kernel(f)) for f in glob.glob(os.path.join(KER, f'ball_n*_mR24_x{x}_l0.npz'))], key=lambda r: r['n'])

# ---- homogeneous chain with a Dirichlet end (odd sector of the interval) versus the radial lattice --------------
out['half_line_chain'] = []
for f in sorted(glob.glob(os.path.join(KER, 'interval_n*_mR24_x0_l0_end.npz'))):
    k = load_kernel(f); n = int(k['n']); R = n + 0.5; j = np.arange(1, n + 1.0)
    fch = (j@k['kpp']@j)/(2*np.pi*R*(j*j*(1 - j*j/R**2)/2).sum())
    fb = os.path.join(KER, f'ball_n{n}_mR24_x0_l0.npz')
    out['half_line_chain'].append({'n': n, 'ma': k['m'], 'f_chain': float(fch), 'f_chain_over_c': float(fch/half_chain_coefficient(k['m'])),
                                   'f_radial': float(uniform_momentum(load_kernel(fb))['f']) if os.path.exists(fb) else None})
out['half_line_chain'].sort(key=lambda r: r['n'])

# ---- table of runs --------------------------------------------------------------------------------------------
groups = {}
def _add(kind, geom, x, n, dps, gap):
    g_ = groups.setdefault((kind, geom, 'flat' if x == 0 else 'de Sitter', int(n)), {'dps': [], 'gap': []})
    g_['dps'].append(int(dps)); g_['gap'].append(float(gap))
for fn in glob.glob(os.path.join(RES, '*.json')):
    if os.path.basename(fn) in ('derived.json', 'desitter_bound.json') or os.path.basename(fn).startswith('packets_'): continue
    dd = json.load(open(fn)); _add('probes', dd['geometry'], dd['RoverL'], dd['n'], dd['dps'], dd['log10_min_gap'])
for fn in glob.glob(os.path.join(KER, '*.npz')):
    k = load_kernel(fn)
    _add('kernels', 'half-line chain' if k.get('layout', 'centre') == 'end' else k['geometry'], k['RoverL'], k['n'], k['dps'], k['log10_min_gap'])
rng = lambda v, f: (f.format(min(v)) if f.format(min(v)) == f.format(max(v)) else f.format(min(v)) + ' to ' + f.format(max(v)))
rows = []
for key in sorted(groups, key=lambda t: (t[0] != 'probes', t[1], t[2] != 'flat', t[3])):
    g_ = groups[key]
    rows.append(f"{key[0]} ({len(g_['dps'])}) & {key[1]}, {key[2]} & ${key[3]}$ & {rng(g_['dps'], '${}$')} & {rng(g_['gap'], '${:.0f}$')}" + r' \\')
write('tab_runs', rows)
out['runs'] = {' '.join(map(str, k)): v for k, v in groups.items()}

# ---- other numbers quoted in the text --------------------------------------------------------------------------
d = probes(run('ball_n40_m0.001_x0_l0'))['3.0']
out['massless_max_dev_conformal'] = float(np.max(np.abs(np.array(d['beta'])/np.array(d['conformal']) - 1)))
dev = 0
for name in ('ball_n40_m0.3_x0_l0', 'ball_n40_m0.6_x0_l0'):
    pr = probes(run(name))['3.0']
    dev = max(dev, max(abs(b/w - 1) for r, b, w in zip(pr['r'], pr['beta'], pr['bound']) if r >= 0.3))
out['flat_s3_mR12_max_dev'] = float(dev)
two = {'ms>=1.5': 0, 'ms>=3': 0}
for fn in glob.glob(os.path.join(RES, 'ball_*.json')):
    dd = json.load(open(fn))
    for s, pr in probes(dd).items():
        for a, b in zip(pr['beta_pi'], pr['beta_phi']):
            ms = dd['m']*float(s); rel = abs(a - b)/((a + b)/2)
            if ms >= 1.5 - 1e-9: two['ms>=1.5'] = max(two['ms>=1.5'], rel)
            if ms >= 3 - 1e-9: two['ms>=3'] = max(two['ms>=3'], rel)
out['two_terms_max_rel_diff'] = two
iv = run('interval_n60_m0.4_x0_l0')
ra = np.array(iv['beta'])/np.array(iv['bound']); rr = np.array(iv['r'])
out['interval'] = {'max_dev_outside_quarter': float(np.max(np.abs(ra[rr > 0.25] - 1))), 'central_deficit': float(1 - ra[np.argmin(rr)]),
                   'first_point': float(rr.min())}
ds = out['wide_probes']; fl = np.array(ds['ball_n60_m0.4_x0_l0'] + ds['ball_n60_m0.6_x0_l0']); de = np.array(ds['ball_n60_m0.4_x1.0_l0'] + ds['ball_n60_m0.6_x1.0_l0'])
out['wide_summary'] = {'ds_min': float(de.min()), 'ds_max': float(de.max()), 'n_ds_above_flat': int((de > fl).sum()), 'max_rel_excess': float((de/fl - 1).max())}

# ---- macros for the numbers quoted in the text -------------------------------------------------------------------
def g(path, fmt, default='??'):
    v = out
    try:
        for key in path: v = v[key]
        return fmt.format(v)
    except (KeyError, IndexError, TypeError):
        return default
mac = {}
for tag, key in (('Flat', 'mR24_x0'), ('dS', 'mR24_x1.0')):
    e = out['uniform'].get(key, {})
    fits = [e.get(q) for q in ('fit_linear_all', 'fit_linear_three_finest', 'fit_quadratic_all') if e.get(q) is not None]
    mac[f'f{tag}Lin'] = g(('uniform', key, 'fit_linear_all'), '{:.3f}')
    mac[f'f{tag}Lo'] = f'{min(fits):.4f}' if fits else '??'; mac[f'f{tag}Hi'] = f'{max(fits):.4f}' if fits else '??'
foc = [r['f_over_c'] for r in out['uniform'].get('mR24_x0', {}).get('runs', [])]
mac['focMin'] = f'{min(foc):.4f}' if foc else '??'; mac['focMax'] = f'{max(foc):.4f}' if foc else '??'
mac['focGap'] = f'{1.25 - np.mean(foc):.4f}' if foc else '??'
ph = {(p['run'], p['site']): p for p in out['phase']}
pa = ph.get(('ball_n60_m0.4_x1.0_l0', 28)); pb = ph.get(('ball_n60_m0.6_x1.0_l0', 28))
mac['phaseCa'] = f"{pa['C']:.3f}" if pa else '??'; mac['phaseMinA'] = f"{pa['min']:.3f}" if pa else '??'; mac['phaseMaxA'] = f"{pa['max']:.3f}" if pa else '??'
mac['phaseCb'] = f"{pb['C']:.3f}" if pb else '??'
mac['phaseCpredA'] = f"{pa['C_predicted']:.3f}" if pa else '??'; mac['phaseCpredB'] = f"{pb['C_predicted']:.3f}" if pb else '??'
mac['shapeFlatLin'] = g(('fixed_shape', 'x0', 'fit_linear_all'), '{:.4f}'); mac['shapeFlatFine'] = g(('fixed_shape', 'x0', 'fit_linear_three_finest'), '{:.4f}')
mac['shapedSLin'] = g(('fixed_shape', 'x1.0', 'fit_linear_all'), '{:.4f}'); mac['shapedSFine'] = g(('fixed_shape', 'x1.0', 'fit_linear_three_finest'), '{:.4f}')
for tag, x in (('Flat', 'x0'), ('dS', 'x1.0')):
    mac[f'smoothTri{tag}'] = g(('smooth_profile', x, -1, 'ratio_triangular'), '{:.4f}')
    mac[f'smoothConf{tag}'] = g(('smooth_profile', x, -1, 'ratio_conformal'), '{:.4f}')
    mac[f'smoothAmp{tag}'] = g(('smooth_profile', x, -1, 'phase_amplitude'), '{:.3f}')
mac['smoothN'] = g(('smooth_profile', 'x0', -1, 'n'), '{}'); mac['smoothC'] = g(('smooth_profile', 'x0', -1, 'half_chain'), '{:.4f}')
mac['triLo'] = f"{min(r['triangular_same_sites'] for r in out['uniform']['mR24_x0']['runs']):.4f}"
fd = [r['f_over_c'] for r in out['uniform'].get('mR24_x1.0', {}).get('runs', [])]
mac['focdSMax'] = f'{max(fd):.4f}'; mac['focdSMin'] = f'{min(fd):.4f}'
mac['chainF'] = g(('half_line_chain', -1, 'f_chain'), '{:.5f}'); mac['ballF'] = g(('half_line_chain', -1, 'f_radial'), '{:.5f}')
mac['chainN'] = g(('half_line_chain', -1, 'n'), '{}')
for tag, x in (('Flat', 'x0'), ('dS', 'x1.0')):
    q = out['packets'].get(x, {})
    cl = [c['quadratic'] for c in q.get('cold_limit', [])]; rt = [c['ratio_triangular'] for c in q.get('packets', [])]
    mac[f'pkCold{tag}Lo'] = f'{min(cl):.4f}' if cl else '??'; mac[f'pkCold{tag}Hi'] = f'{max(cl):.4f}' if cl else '??'
    mac[f'pk{tag}Lo'] = f'{min(rt):.3f}' if rt else '??'; mac[f'pk{tag}Hi'] = f'{max(rt):.3f}' if rt else '??'
    mac[f'pkAmp{tag}'] = f"{max(c['phase_amplitude'] for c in q['packets']):.3f}" if rt else '??'
mac['pkC'] = g(('packets', 'x0', 'half_chain'), '{:.4f}'); mac['pkLmax'] = g(('packets', 'x0', 'lmax'), '{}')
open(os.path.join(TAB, 'numbers.tex'), 'w').write(''.join(f'\\newcommand{{\\{k}}}{{{v}}}\n' for k, v in mac.items()))
json.dump(out, open(os.path.join(RES, 'derived.json'), 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k not in ('mixed', 'uniform', 'phase', 'plateau', 'fixed_shape', 'wide_probes', 'runs', 'smooth_profile')}, indent=1))
