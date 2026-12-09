"""Paper figure: local inverse temperature seen by cold matter at rest in a ball, flat and de Sitter space.
Reads results/ball_*.json. Output: figures/fig1_beta.{pdf,png}"""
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
    ax.text(0.09, 0.95, r'bound $(R-r)/R$', fontsize=7.5, color=INK2, ha='left', va='center')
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
