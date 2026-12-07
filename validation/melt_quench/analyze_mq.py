# Coordination distribution and diamond nucleation along a melt-quench (OVITO).
# usage: uv run --no-project --with ovito --with matplotlib python analyze_mq.py <dump> <out_prefix> <log> [<log> ...]
#   logs: LAMMPS logs with thermo "step temp pe ke press vol density"; later logs override earlier ones per step.
# Writes <out_prefix>.dat (per frame) and <out_prefix>_final_gr.dat, plot <out_prefix>.{pdf,png}.
import sys, numpy as np
from ovito.io import import_file
from ovito.modifiers import (CoordinationAnalysisModifier, IdentifyDiamondModifier, ExpressionSelectionModifier,
                             ClusterAnalysisModifier)

RC = 2.85  # first minimum of g(r) in liquid/amorphous Si
dump, out, logs = sys.argv[1], sys.argv[2], sys.argv[3:]

thermo = {}
for log in logs:
    for l in open(log):
        w = l.split()
        if len(w) == 7:
            try: thermo[int(w[0])] = (float(w[1]), float(w[2]))
            except ValueError: pass

p = import_file(dump)
p.modifiers.append(CoordinationAnalysisModifier(cutoff=RC, number_of_bins=200))
p.modifiers.append(IdentifyDiamondModifier())
# diamond-like = cubic/hex diamond incl. 1st/2nd neighbour types (StructureType 1..6)
p.modifiers.append(ExpressionSelectionModifier(expression='StructureType >= 1 && StructureType <= 6'))
p.modifiers.append(ClusterAnalysisModifier(cutoff=RC, only_selected=True, sort_by_size=True))

rows = []
for f in range(p.source.num_frames):
    d = p.compute(f); s = d.attributes['Timestep']; n = d.particles.count
    cn = np.bincount(d.particles['Coordination'], minlength=9)[:9] / n
    st = np.bincount(d.particles['Structure Type'], minlength=7) / n
    cl = [d.attributes.get('ClusterAnalysis.largest_size', 0)]
    T, pe = thermo.get(s, (np.nan, np.nan))
    rows.append([s, T, pe / n] + list(cn[2:7]) + [cn[7:].sum(), st[1:4].sum(), st[4:7].sum(), cl[0] / n])
    if f % 25 == 0: print(f'frame {f} step {s}', flush=True)
rows = np.array(rows)
hdr = 'step T_K pe_per_atom cn2 cn3 cn4 cn5 cn6 cn7plus f_cubic f_hex largest_diamond_cluster_frac'
np.savetxt(f'{out}.dat', rows, fmt='%9d %8.1f %10.5f' + ' %7.4f' * 9, header=hdr)
p.modifiers.clear(); p.modifiers.append(CoordinationAnalysisModifier(cutoff=6.0, number_of_bins=300))  # g(r) to 6 A, last frame
rdf = p.compute(p.source.num_frames - 1).tables['coordination-rdf'].xy()
np.savetxt(f'{out}_final_gr.dat', rdf, fmt='%8.4f %10.5f', header='r_A g(r) of last frame')

# ---- plot (PRL full width, conventions in repo CLAUDE.md)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.style.use(__file__.rsplit('/validation/', 1)[0] + '/mystyle.mplstyle')
plt.rcParams.update({'font.size': 9, 'axes.labelsize': 10, 'legend.fontsize': 8, 'xtick.labelsize': 9,
                     'ytick.labelsize': 9, 'axes.linewidth': 0.6, 'xtick.major.size': 3, 'ytick.major.size': 3,
                     'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'lines.linewidth': 1.2,
                     'svg.fonttype': 'none'})
c = rows[rows[:, 0] >= 10000]          # cooling part only
T = c[:, 1]
fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.3), constrained_layout=True)
for k, lab in zip(range(4, 9), ['3', '4', '5', '6', '≥7']):
    ax[0].plot(T, c[:, k], lw=1, label=f'CN {lab}')
ax[0].set(xlabel='T (K)', ylabel='fraction of atoms', xlim=(3000, 0), ylim=(0, 1))
ax[0].legend(frameon=False, ncol=2, loc='upper left', bbox_to_anchor=(0.12, 0.9))
ax[1].plot(T, c[:, 9], 'C0', lw=1, label='cubic diamond')
ax[1].plot(T, c[:, 10], 'C1', lw=1, label='hex. diamond')
ax[1].plot(T, c[:, 11], 'k', lw=1, label='largest cluster')
ax[1].set(xlabel='T (K)', ylabel='fraction of atoms', xlim=(3000, 0))
ax[1].legend(frameon=False, loc='upper left', bbox_to_anchor=(0.1, 1.0))
last = rows[-1]
ax[2].bar(range(2, 8), last[3:9], color='C7')
ax[2].set(xlabel='coordination number', ylabel='fraction (final, 1 K)', xticks=range(2, 8),
          xticklabels=['2', '3', '4', '5', '6', '≥7'])
ins = ax[2].inset_axes([0.6, 0.5, 0.38, 0.45]); ins.plot(rdf[:, 0], rdf[:, 1], 'k', lw=0.8)
ins.axvline(RC, color='C7', lw=0.6, ls='--'); ins.set_xlabel('r (Å)', fontsize=8); ins.set_ylabel('g(r)', fontsize=8)
ins.tick_params(labelsize=8)
for a, l in zip(ax, 'abc'):
    a.text(0.03, 0.97, f'({l})', transform=a.transAxes, va='top', ha='left', fontsize=10,
           bbox=dict(fc='white', ec='none', alpha=0.7, pad=1))
fig.savefig(f'{out}.pdf'); fig.savefig(f'{out}.png', dpi=200)
print('final:', dict(zip(hdr.split(), last)))
