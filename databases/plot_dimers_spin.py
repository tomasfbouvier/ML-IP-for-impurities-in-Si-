# Binding curves of X2 and X-Si dimers: spin-polarised vs non-spin-polarised DFT (supplemental figure).
# usage (from databases/): plot_dimers_spin.py out_prefix X:spin_db:nonspin_db [...]
# Binding energy E_b = E(dimer) - E(atom A) - E(atom B), atoms = frames 0 (Si) and 451 (X) of the same db.
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from ase.io import read
plt.style.use('/home/fernbouv/Desktop/ML_IP_impurities/mystyle.mplstyle')
col = {'P': 'C0', 'Sb': 'C1', 'Bi': 'C2'}
plt.rcParams.update({'font.size': 10, 'axes.labelsize': 10, 'legend.fontsize': 10, 'xtick.labelsize': 9,
                     'ytick.labelsize': 9, 'axes.linewidth': 0.6, 'xtick.direction': 'in', 'ytick.direction': 'in',
                     'xtick.major.size': 3, 'ytick.major.size': 3, 'xtick.major.width': 0.6,
                     'ytick.major.width': 0.6, 'axes.spines.top': False, 'axes.spines.right': False,
                     'lines.linewidth': 1.2, 'svg.fonttype': 'none'})
E = lambda a: a.info.get('Energy', a.info.get('energy'))

def curve(db, cfg, pair):
    at = {'Si': E(db[0]), pair[0]: E(db[451])}
    d = [(a.get_distance(0, 1), E(a) - at[pair[0]] - at[pair[1]]) for a in db if a.info.get('config_type') == cfg]
    return np.array(sorted(set(d)))            # drops the duplicated frames

jobs = [a.split(':') for a in sys.argv[2:]]
W, H, L, B, wg, hg = 7.0, 2.0, 0.55, 0.45, 0.45, 0.15     # inches: figure width, panel height, margins, gaps
w = (W - L - 0.1 - wg) / 2
fig = plt.figure(figsize=(W, B + len(jobs) * H + (len(jobs) - 1) * hg + 0.1))
fh = fig.get_figheight()
k = 0
for r, (X, spin, nonspin) in enumerate(jobs):
    dbs = {s: read(f, ':', format='extxyz') for s, f in [('spin', spin), ('nonspin', nonspin)]}
    for c, (cfg, pair, lab) in enumerate([(f'{X}_{X}_dimer', (X, X), f'{X}$_2$'),
                                          (f'{X}_Si_dimer', (X, 'Si'), f'{X}–Si')]):
        y0 = fh - 0.1 - (r + 1) * H - r * hg
        ax = fig.add_axes([(L + c * (w + wg)) / W, y0 / fh, w / W, H / fh])
        ns, sp = curve(dbs['nonspin'], cfg, pair), curve(dbs['spin'], cfg, pair)
        ax.plot(ns[:, 0], ns[:, 1], 'x', ms=3.5, mew=0.7, c=col[X])
        ax.plot(sp[:, 0], sp[:, 1], 'o', ms=2.5, c=col[X])
        ax.axhline(0, c='k', lw=0.5)
        ax.set_xlim(0.8, 5.1); ax.set_ylim(-10, 4)
        ax.text(0.95, 0.92, lab, transform=ax.transAxes, ha='right', va='top')
        ax.text(0.03, 0.95, f'({"abcdefgh"[k]})', transform=ax.transAxes, va='top',
                bbox=dict(fc='w', ec='none', alpha=0.7, pad=1)); k += 1
        if c == 0: ax.set_ylabel(r'$E_\mathrm{b}$ (eV)')
        if r == len(jobs) - 1: ax.set_xlabel(r'$r$ (Å)')
        else: ax.tick_params(labelbottom=False)
        if r == 0 and c == 0:
            ax.plot([], [], 'o', ms=2.5, c='k', label='spin-polarised')
            ax.plot([], [], 'x', ms=3.5, mew=0.7, c='k', label='non-spin-polarised')
            ax.legend(frameon=False, loc='lower right', handletextpad=0.3)
for ext in ('pdf', 'png', 'svg'): fig.savefig(f'{sys.argv[1]}.{ext}', dpi=300)
