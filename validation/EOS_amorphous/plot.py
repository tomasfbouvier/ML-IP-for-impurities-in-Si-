# Quasi-equilibrium EOS of a-Si (protocol of Vazquez & Djurabekova, PRMaterials 5, 065603 (2021), Fig. 2/S2):
# density vs T at 0, 1, 2 GPa: heating 0.002 K/fs (solid), then from the melt cooling at 0.002 K/fs (dotted) and 0.02 K/fs (dash-dot).
# (a) NEP with the GAP curves of Fig. 2 (grey; GAP heated and cooled at 0.02 K/fs), (b) SW with those of Fig. S2 (grey).  Data: results/{heat,coolslow,coolfast}_{nep,sw}_{P}GPa.dat
# (cols: step T P(bar) density pe/atom), from in.eos run on Roihu (job 3687184).  -> eos_amorphous.{pdf,svg,png}
import numpy as np, matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.style.use("/home/fernbouv/Desktop/ML_IP_impurities/mystyle.mplstyle")
FL, FT, FS = 10, 9, 8
plt.rcParams.update({"svg.fonttype": "none", "font.size": FL, "axes.labelsize": FL, "legend.fontsize": FS,
                     "xtick.labelsize": FT, "ytick.labelsize": FT, "xtick.major.size": 3, "ytick.major.size": 3,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.linewidth": 0.6})
PRESS = [0, 1, 2]
COL = dict(zip(PRESS, plt.get_cmap("plasma")([0.0, 0.45, 0.85])))  # plasma truncated to [0, 0.85]
REF = {"nep": np.loadtxt("fig2_GAP_pixels.dat"), "sw": np.loadtxt("figS2_SW_pixels.dat")}

# fixed layout (inches), PRL single column 3.4 in
PW, PH, L, GAP, R, B, T = 1.22, 1.55, 0.5, 0.42, 0.04, 0.42, 0.58
W, H = L + 2 * PW + GAP + R, B + PH + T
fig = plt.figure(figsize=(W, H))
axes = [fig.add_axes([(L + k * (PW + GAP)) / W, B / H, PW / W, PH / H]) for k in range(2)]
letter = lambda ax, s: ax.text(0.96, 0.97, s, transform=ax.transAxes, ha="right", va="top", fontsize=FS,
                               bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1))

for ax, pot, lab, ylim in zip(axes, ["nep", "sw"], ["(a) NEP", "(b) SW"], [(1.95, 2.8), (2.2, 2.6)]):
    ref = REF[pot]
    ax.plot(ref[:, 1], ref[:, 2], ".", ms=0.6, color="0.8", rasterized=True, zorder=0)
    for P in PRESS:
        for name, ls in [("heat", "-"), ("coolslow", ":"), ("coolfast", "-.")]:
            c = np.loadtxt(f"results/{name}_{pot}_{P}GPa.dat")
            ax.plot(c[:, 1], c[:, 3], ls=ls, lw=1.2, color=COL[P])
    ax.set(xlim=(300, 3500), ylim=ylim, xticks=[1000, 2000, 3000], xlabel="Temperature (K)")
    letter(ax, lab)
axes[0].set_ylabel("Density (g/cm$^3$)")

hd = [Line2D([], [], color=COL[P], lw=1.2, label=f"{P} GPa") for P in PRESS]
hd += [Line2D([], [], color="k", ls="-", lw=1.2, label="heat 0.002 K/fs"),
       Line2D([], [], color="k", ls=":", lw=1.2, label="cool 0.002 K/fs"),
       Line2D([], [], color="k", ls="-.", lw=1.2, label="cool 0.02 K/fs"),
       Line2D([], [], color="0.75", marker=".", ls="", ms=3, label="Ref.: GAP (a), SW (b)")]
hd = [hd[i] for i in (0, 3, 6, 1, 4, 2, 5)]  # legend fills column-wise: 0/1/2 GPa on row 1, styles below
fig.legend(handles=hd, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.0), frameon=False,
           handlelength=1.6, columnspacing=0.8, handletextpad=0.4, fontsize=FS - 1)
for ext in ("pdf", "svg", "png"):
    fig.savefig(f"eos_amorphous.{ext}", dpi=300)
