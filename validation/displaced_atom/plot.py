import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from matplotlib.colors import ListedColormap
from ase.io import read

# Full paper figure -> dimer_displacement.svg/.pdf: path images (path_{dir}.png from render_paths.py, OVITO)
# on the left, 2x2 panels (rows: direction 1, 2; cols: E, F) on the right.
# Predictions: energy_{X}_{dir}.dat from `lmp -in in.displace -var X {X} -var dir {dir}`.
# DFT: {X}_hard.xyz (frames 0:40 -> dir 1, 40: -> dir 2); Si from Ham21 Fig. 4 (Si_DFT_Ham21/).
plt.style.use("/home/fernbouv/Desktop/mystyle.lorenzo.mplstyle")
COLORS = {"P": "C0", "Sb": "C1", "Bi": "C2", "Si": "C7"}  # Si grey: host, and avoids red/green (Bi) clash
FRAMES = {1: "0:40", 2: "40:"}
DFT_KW = {"o": dict(markersize=2.5, linestyle="None"),                       # hard: small filled circles
          "x": dict(markeredgewidth=0.7, markersize=3.5, linestyle="None")}  # soft: thin crosses


def plot_dft(X, d, col):
    if X == "Si":  # digitized from paper: hard = circles, soft = crosses
        for kind, m in [("hard", "o"), ("soft", "x")]:
            ds, y = np.loadtxt(f"Si_DFT_Ham21/Si_{kind}_{'EF'[col]}_{d}.dat", unpack=True)
            ok = ds <= 8.3  # paper goes to 8.8 A; scans stop at 8.25 A
            plt.plot(ds[ok], y[ok], m, color=COLORS[X], **DFT_KW[m])
        return
    atomss = read(f"{X}_hard.xyz", index=FRAMES[d])
    x0 = atomss[0].positions[atomss[0].numbers != 14][0]
    e0 = atomss[0].get_potential_energy()
    ds, y = [], []
    for atoms in atomss:
        n = atoms.numbers != 14
        ds.append(np.linalg.norm(atoms.positions[n][0] - x0))
        y.append(atoms.get_potential_energy() - e0 if col == 0 else np.linalg.norm(atoms.arrays["force"][n]))
    plt.plot(ds, y, "o", color=COLORS[X], **DFT_KW["o"])


# Built at final size: PRL full width (17.8 cm = 7.0 in). Fonts in pt as printed.
FL, FT, FS = 10, 9, 8                 # axis labels + legends, tick labels, small text
plt.rcParams.update({"svg.fonttype": "none",  # keep text editable in Inkscape
                     "xtick.labelsize": FT, "ytick.labelsize": FT, "xtick.major.size": 3, "ytick.major.size": 3,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.linewidth": 0.6})
# Fixed layout in inches so all four panels have identical size; images match the plot rows.
S, PW, PH = 1.55, 2.05, 1.55          # image side, panel width, panel height
GAP_E, GAP_F, GAP_ROW = 0.58, 0.6, 0.42  # room for y tick labels + y label (E, F columns), between rows
L, B, T, R = 0.02, 0.42, 0.17, 0.15   # outer margins (bottom holds x tick labels + x label)
W = L + S + GAP_E + PW + GAP_F + PW + R
H = B + 2 * PH + GAP_ROW + T
fig = plt.figure(figsize=(W, H))
box = lambda x, y, w, h: fig.add_axes([x / W, y / H, w / W, h / H])
x_E = L + S + GAP_E
x_F = x_E + PW + GAP_F
y_row = {1: B + PH + GAP_ROW, 2: B}
letter = lambda ax, s, extra="": ax.text(0.03, 0.97, f"({s}){extra}", transform=ax.transAxes, ha="left", va="top",
                                          fontsize=FL, bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1))

# left: rendered paths with a distance colorbar between them (same colormap as path_gradient.png)
for d, s_, lab in zip([1, 2], "ad", ["[−0.8 0.2 1.8]", "[−2 1 −3]"]):  # actual scan directions
    ax = box(L, y_row[d], S, PH)
    ax.imshow(plt.imread(f"path_{d}.png"))
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():  # full square frame (the style hides top/right spines)
        sp.set_visible(True); sp.set_linewidth(0.8)
    letter(ax, s_, " " + lab)
cmap = ListedColormap(plt.get_cmap("plasma")(np.linspace(0, 0.85, 256)))
cax = box(L + 0.1, B + PH + 0.25, S - 0.35, 0.07)
cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, 8.25)), cax=cax, orientation="horizontal",
                  ticks=[0, 2, 4, 6, 8])
cax.tick_params(labelsize=FS, length=2, width=0.6, direction="out")
cax.text(1.04, 0.5, "Å", transform=cax.transAxes, ha="left", va="center", fontsize=FS)

# right: ΔE and |F| panels, one shared y label per column and one shared x label
axs = np.array([[box(x, y_row[d], PW, PH) for x in (x_E, x_F)] for d in (1, 2)])
for col, ylabel in enumerate(["ΔE (eV)", "|F| (eV/Å)"]):
    x_lab = (x_E, x_F)[col] - 0.36  # just left of the tick labels
    fig.text(x_lab / W, (B + PH + GAP_ROW / 2) / H, ylabel, rotation=90, ha="center", va="center", fontsize=FL)
    for d in [1, 2]:
        plt.sca(axs[d - 1, col])
        for X in COLORS:
            ds, e, f = np.loadtxt(f"energy_{X}_{d}.dat", unpack=True)
            plt.plot(ds, e - e[0] if col == 0 else f, color=COLORS[X], linewidth=1.2, label=X)
            plot_dft(X, d, col)
        plt.ticklabel_format(axis="y", style="sci", scilimits=(2, 2), useMathText=True)  # y in units of 10^2
        plt.gca().yaxis.get_offset_text().set_fontsize(FS)
        letter(plt.gca(), "bcef"[2 * (d - 1) + col])
fig.text((x_E + x_F + PW) / 2 / W, 0.05 / H, "Distance along given direction (Å)", ha="center", va="bottom", fontsize=FL)
k = dict(color="k", markeredgewidth=0.9, markersize=5, linestyle="None")
extra = [Line2D([], [], marker="o", label="DFT hard", **{**k, "markersize": 3.5}),
         Line2D([], [], marker="x", label="DFT soft", **k),
         Line2D([], [], color="k", linewidth=1.2, label="Prediction")]
# legends in the empty upper-right corners of the bottom panels, same size as the axis labels
kw = dict(fontsize=FL, loc="upper right", frameon=False, handlelength=1.3, handletextpad=0.4, borderaxespad=0.2,
          labelspacing=0.3)
axs[1, 0].legend(ncol=2, columnspacing=1.0, **kw)  # species
axs[1, 1].legend(handles=extra, **kw)              # marker/line meaning
for ext in ["svg", "pdf"]:
    plt.savefig(f"dimer_displacement.{ext}", dpi=600)
plt.show()
