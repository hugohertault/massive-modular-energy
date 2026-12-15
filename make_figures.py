"""Paper figures.
fig1_beta           phase-averaged inverse temperature of a spherical probe in a ball, flat and de Sitter space
fig2_phase_uniform  phase dependence of the response in de Sitter space; whole-ball response to a uniform momentum
Reads results/ball_*.json and results/derived.json (run analyses/derive.py first). Output: figures/*.{pdf,png}"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES, FIG = os.path.join(HERE, 'results'), os.path.join(HERE, 'figures')
os.makedirs(FIG, exist_ok=True)
SEQ = ['#a9cdf5', '#5b9fe9', '#1f6fd0', '#0b3d86']           # one hue, light to dark: increasing mass
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6,
                     'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                     'figure.dpi': 150, 'savefig.bbox': 'tight'})

def load(m, x):
    f = os.path.join(RES, f'ball_n40_m{m}_x{x}_l0.json')
    return json.load(open(f)) if os.path.exists(f) else None

fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3), sharey=True)
rr = np.linspace(0, 1, 200)
panels = [('flat spacetime', '0', [('0.001', r'$mR\simeq0$'), ('0.15', r'$mR=6$'), ('0.3', r'$mR=12$'), ('0.6', r'$mR=24$')]),
          ('de Sitter, Hubble-size ball ($R=L$)', '1.0', [(None, None), ('0.15', r'$mL=6$'), ('0.3', r'$mL=12$'), ('0.6', r'$mL=24$')])]
for ax, (title, x, series) in zip(axes, panels):
    ax.plot(rr, 1 - rr, color=INK, lw=1.3)
    ax.plot(rr, (1 - rr**2)/2, color=INK, lw=1.3, ls='--')
    ax.text(0.09, 0.95, r'tangent wedge $(R-r)/R$', fontsize=7.5, color=INK2, ha='left', va='center')
    ax.text(0.03, 0.40, r'conformal $(R^2-r^2)/2R^2$', fontsize=7.5, color=INK2, ha='left', va='center')
    for (m, lab), col, mk in zip(series, SEQ, ['o', 's', '^', 'D']):
        if m is None: continue
        d = load(m, x)
        if d is None: continue
        ax.plot(d['r'], d['beta'], ls='none', marker=mk, ms=4.5, mfc=col, mec='white', mew=0.6, label=lab)
    ax.set_title(title, fontsize=9, color=INK, loc='left')
    ax.set_xlabel(r'$r/R$'); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.legend(loc='upper right', fontsize=8, handletextpad=0.2)
axes[0].set_ylabel(r'$\beta(r)/2\pi R$')
fig.tight_layout()
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(FIG, f'fig1_beta.{ext}'))
print('figure fig1_beta')


# ---- figure 2 ---------------------------------------------------------------------------------------------------
D = json.load(open(os.path.join(RES, 'derived.json')))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.3))
th = np.linspace(0, np.pi, 400)
for (run, lab), col in zip([('ball_n60_m0.4_x1.0_l0', r'$mL=24.2$'), ('ball_n60_m0.6_x1.0_l0', r'$mL=36.3$')], [SEQ[1], SEQ[3]]):
    p = [q for q in D['phase'] if q['run'] == run and q['site'] == 28]
    if not p: continue
    p = p[0]
    a1.plot(th/np.pi, (p['A'] + p['B'])/2 + (p['A'] - p['B'])/2*np.cos(2*th) - p['C']*np.sin(2*th), color=col, lw=1.5, label=lab)
    a1.axhline(p['mean'], color=col, lw=0.9, ls=':')
a1.axhline(1, color=INK, lw=0.8)
a1.set_xlabel(r'phase $\theta/\pi$'); a1.set_ylabel(r'$\Delta\langle K\rangle/2\pi(R-r)E$'); a1.set_xlim(0, 1)
a1.set_title('de Sitter, $R=L$: response at fixed phase', fontsize=9, color=INK, loc='left'); a1.legend(loc='lower right', fontsize=8)
for key, lab, col, mk in [('mR24_x0', 'flat', SEQ[3], 'o'), ('mR24_x1.0', 'de Sitter, $R=L$', SEQ[1], 's')]:
    e = D['uniform'].get(key)
    if not e: continue
    x = np.array([r['ma']**2 for r in e['runs']]); y = np.array([r['f'] for r in e['runs']]); yc = np.array([r['f_over_c'] for r in e['runs']])
    a2.plot(x, y, ls='none', marker=mk, ms=5, mfc=col, mec='white', mew=0.6, label=lab + ', $f_n$')
    a2.plot(x, yc, ls='none', marker=mk, ms=5, mfc='white', mec=col, mew=1.0, label=lab + ', $f_n/c(ma)$')
    if len(x) > 1:
        c = np.polyfit(x, y, 1); xx = np.linspace(0, x.max(), 50); a2.plot(xx, np.polyval(c, xx), color=col, lw=0.9, ls='--')
a2.axhline(1.25, color=INK, lw=0.8)
a2.set_xlabel(r'$(ma)^2$'); a2.set_ylabel('ratio to the conformal value'); a2.set_xlim(0, None)
a2.set_title('whole ball, uniform momentum, $mR=24$', fontsize=9, color=INK, loc='left'); a2.legend(loc='lower left', fontsize=7.5)
fig.tight_layout()
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(FIG, f'fig2_phase_uniform.{ext}'))
print('figure fig2_phase_uniform')
