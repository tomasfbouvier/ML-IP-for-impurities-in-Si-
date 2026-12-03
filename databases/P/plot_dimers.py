# Old (non-spin) vs new (spin) binding curves of P2 and P-Si, from cmp_lowdens.py output
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
rows = [l.split() for l in open(sys.argv[1]) if l.split()[0].isdigit()]
old = {'Si': -0.05638802, 'P': -0.06365082}   # non-spin atoms
new = {'Si': -0.82969808, 'P': -1.88720896}   # spin-polarised atoms
plt.rcParams.update({'font.family': 'serif', 'font.size': 8, 'xtick.direction': 'in', 'ytick.direction': 'in',
                     'xtick.top': True, 'ytick.right': True, 'mathtext.fontset': 'dejavuserif'})
fig, axs = plt.subplots(2, 1, figsize=(3.4, 4.2), sharex=True)
for ax, cfg, (a, b), lab in [(axs[0], 'P_P_dimer', ('P', 'P'), r'P$_2$'), (axs[1], 'P_Si_dimer', ('P', 'Si'), 'P–Si')]:
    d = np.array([[float(r[3]), float(r[4]), float(r[5]), float(r[7])] for r in rows if r[2] == cfg])
    d = d[np.argsort(d[:, 0])]
    ax.plot(d[:, 0], d[:, 1] - old[a] - old[b], 'o-', ms=2.5, lw=1, c='0.55', label='old (non-spin)')
    ax.plot(d[:, 0], d[:, 2] - new[a] - new[b], 's-', ms=2.5, lw=1, c='C3', label='new (spin)')
    ax.axhline(0, c='k', lw=0.5)
    ax.set_ylabel(r'$E_\mathrm{b}$ (eV)'); ax.set_ylim(-10, 4)
    ax.text(0.95, 0.9, lab, transform=ax.transAxes, ha='right', va='top')
axs[0].legend(frameon=False, loc='lower right')
axs[1].set_xlabel(r'$r$ (Å)'); axs[1].set_xlim(0.8, 5.1)
fig.tight_layout(h_pad=0.3)
for ext in ('pdf', 'png'): fig.savefig(f'{sys.argv[2]}.{ext}', dpi=300)
