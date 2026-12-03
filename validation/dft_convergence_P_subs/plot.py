import os
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap, LogNorm
from ase.io import read

# ENCUT x KSPACING convergence of VASP (PBE, database settings) for one 16-atom P_subs frame
# (P/db.xyz frame 211). Data from Roihu /scratch/project_2019925/validation_ab_initio_md/convergence_P_subs:
# conv_grid.out (KSPACING 0.25, 0.20, 0.12) + conv.out (KSPACING 0.15; its 900/0.20 run duplicates the grid one).
# Errors relative to the densest calculation (ENCUT 1000 eV, KSPACING 0.12 1/Å). -> convergence.svg/.pdf/.png
STYLE = "/home/fernbouv/Desktop/ML_IP_impurities/mystyle.mplstyle"
if os.path.exists(STYLE):  # heatmaps hide spines/ticks anyway, so the figure is the same without it
    plt.style.use(STYLE)
FL, FT, FS = 10, 9, 8
plt.rcParams.update({"svg.fonttype": "none", "font.size": FL, "axes.labelsize": FL,
                     "xtick.labelsize": FT, "ytick.labelsize": FT, "xtick.major.size": 3, "ytick.major.size": 3,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.linewidth": 0.6})

runs = {}
for fn in ["conv_grid.out", "conv.out"]:
    for row in np.loadtxt(fn):
        runs[(int(row[0]), round(row[1], 2))] = (row[3], row[4:].reshape(-1, 3))
ENC = sorted({e for e, _ in runs})
KSP = sorted({k for _, k in runs}, reverse=True)  # coarse -> fine
e_ref, f_ref = runs[(max(ENC), min(KSP))]

# Monkhorst-Pack/Gamma mesh VASP builds from KSPACING: N_i = max(1, ceil(|b_i| / KSPACING)), b incl. 2π
atoms = read("conv_P_subs.xyz")
b = 2 * np.pi * np.linalg.norm(atoms.cell.reciprocal(), axis=1)
mesh = {k: "×".join(str(max(1, int(np.ceil(bi / k - 1e-9)))) for bi in b) for k in KSP}

dE = np.array([[abs(runs[(e, k)][0] - e_ref) * 1e3 for e in ENC] for k in KSP])               # meV/atom
dF = np.array([[np.sqrt(np.mean((runs[(e, k)][1] - f_ref) ** 2)) * 1e3 for e in ENC] for k in KSP])  # meV/Å RMSE
dFmax = np.array([[np.abs(runs[(e, k)][1] - f_ref).max() * 1e3 for e in ENC] for k in KSP])   # meV/Å max
print("k-meshes:", mesh)
for name, M in [("|dE| meV/atom", dE), ("F RMSE meV/A", dF), ("max |dF| meV/A", dFmax)]:
    print(f"\n{name}\n{'KSPACING':>9}" + "".join(f"{e:>9}" for e in ENC))
    for k, r in zip(KSP, M):
        print(f"{k:>9.2f}" + "".join(f"{x:9.3f}" for x in r))

cmap = ListedColormap(plt.get_cmap("plasma")(np.linspace(0, 0.85, 256)))
fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.35), constrained_layout=True)
titles = ["|ΔE| (meV/atom)", "Force RMSE (meV/Å)", "max |ΔF$_i$| (meV/Å)"]
for ax, M, t, s in zip(axs, [dE, dF, dFmax], titles, "abc"):
    pos = M[M > 0]
    norm = LogNorm(vmin=pos.min() / 2, vmax=M.max())
    im = ax.imshow(np.where(M > 0, M, np.nan), cmap=cmap, norm=norm, aspect="auto")
    for i in range(len(KSP)):
        for j in range(len(ENC)):
            v = M[i, j]
            txt = "ref" if v == 0 else (f"{v:.2f}" if v < 10 else f"{v:.0f}")
            col = "white" if v > 0 and norm(v) < 0.55 else "black"
            ax.text(j, i, txt, ha="center", va="center", fontsize=FS, color=col)
    ax.set_xticks(range(len(ENC)), ENC)
    ax.set_yticks(range(len(KSP)), [f"{k:.2f}\n{mesh[k]}" for k in KSP], fontsize=FS)
    ax.set_xlabel("ENCUT (eV)")
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(f"({s}) {t}", fontsize=FL)
    cb = fig.colorbar(im, ax=ax, shrink=0.9, pad=0.02)
    cb.ax.tick_params(labelsize=FS, length=2, width=0.6)
    cb.outline.set_linewidth(0.6)
axs[0].set_ylabel("KSPACING (1/Å)\nk-mesh")
for ext in ["svg", "pdf", "png"]:
    fig.savefig(f"convergence.{ext}", dpi=300)
