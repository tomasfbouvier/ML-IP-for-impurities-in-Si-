"""Migration barriers (vacancy + interstitial) with the migration path as an inset.

1. Plot both barrier panels with matplotlib (data handling mirrors
   validation/1NN_vacancy_jump/run_neb.py and validation/interstitial_jump/run_neb.py),
   leaving empty room for the insets.
2. Copy the original path depictions (embedded 700x700 images + vector labels/arrows)
   from migration_barriers.svg into that room, unresampled, and write
   migration_barriers_insets.svg (editable in Inkscape) + .pdf/.png via Inkscape.
"""
import copy
import os
import subprocess
import xml.etree.ElementTree as ET

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.style.use("/home/fernbouv/Desktop/mystyle.lorenzo.mplstyle")
plt.rcParams["svg.fonttype"] = "none"  # keep text editable in Inkscape

HERE = os.path.dirname(os.path.abspath(__file__))
VAL = os.path.join(HERE, "..", "validation")
SOURCE_SVG = os.path.join(HERE, "migration_barriers.svg")
OUT = os.path.join(HERE, "migration_barriers_insets")

IMPURITIES = ["P", "Sb", "Bi"]
MARKERS = ["s-", "D-", "^-"]
COLORS = ["C0", "C1", "C2"]

# ---- inset geometry (inches) -------------------------------------------------
VAC_CROP = (0.20, 0.025, 0.79, 0.765)  # crop around the ring, fractions (x0, y0, x1, y1)
VAC_DATA = (0.74, 1.975, 1.06)  # vacancy inset: left x, top y, bottom y in DATA units
INT_INSET = 1.0           # side of each interstitial snapshot
INT_GAP = 0.05
PAD = 0.06                # distance of the insets from the axes frame


# ============================== plotting ======================================
def read_neb(folder, impurity, initial, final):
    data = np.loadtxt(os.path.join(folder, f"{impurity}_{initial}_{final}.txt"), delimiter=",")
    return data[:, 0], data[:, 1]


def plot_neb(ax, folder, states, points, shift):
    """shift='global': subtract running min (vacancy); 'first': min of 1st segment."""
    for imp, mk, c in zip(IMPURITIES, MARKERS, COLORS):
        min_y = 0.0
        for j in range(1, len(states)):
            x, y = read_neb(folder, imp, states[j - 1], states[j])
            x = np.linspace(points[j - 1], points[j], len(x))
            if shift == "global":
                min_y = min(min_y, y.min())
            elif j == 1:
                min_y = y.min()
            ax.plot(x, y - min_y, mk, color=c, label=imp, linewidth=3)


def vacancy(ax):
    folder = os.path.join(VAL, "1NN_vacancy_jump")
    points = [0.0, 1.0, 3.0, 4.0]
    plot_neb(ax, folder, ["0NN", "1NN", "3NN", "4NN"], points, "global")

    # literature values
    x = np.array([0., 0.25, 0.5, 0.75, 1.0, 1.5, 2., 2.5, 3.])
    P = np.array([0.0, 0.70833, 1.345898, 0.700, 0.0, 0.8355222340301367,
                  0.7053983328316675, 0.8473717834524023, 0.8])
    ax.plot(x, P, "s-", c="black", markersize=7)
    Si = np.array([-1162.6083, -1162.4903, -1162.4036, -1162.49, -1162.6083,
                   -1162.4036, -1162.6083, -1162.4036, -1162.6083])
    ax.plot(x, Si - Si[0], "o-", c="C3", label="Si")
    Sb = np.array([0.0, 0.154, 0.249, 0.150, 0.0, 0.944, 0.903, 1.083, 0.992])
    ax.plot(x, Sb, "D-", c="black", label="DFT")
    Si = np.array([0.0, 0.2, 0.3, 0.2, 0.0, 0.3, 0.0, 0.3, 0.0])
    ax.plot(x, Si, "o-", c="black", markersize=7)

    # our DFT
    x = np.array([0.0, 0.5, 1.0, 2.5, 3.0, 3.5, 4.0])
    Bi = np.array([-1161.19, -1161.34, -1161.18, -1159.76, -1159.61, -1159.50, -1159.53])
    Sb = np.array([-1161.64, -1161.67, -1161.64, -1160.71, -1160.57964122, -1160.37, -1160.51])
    P = np.array([-1163.33264132, -1162.19756723, -1163.33392446, -1162.86021026,
                  -1162.61115714, -1162.48749253, -1162.55255395])
    for arr, mk in [(P, "s--"), (Sb, "D--"), (Bi, "^--")]:
        ax.plot(x, arr - arr[0], mk, mfc="none", markersize=7, color="black", label="OUR")

    ax.set_xticks(points, ["A", "A'", "C", "D"])
    ax.set_ylim(0, 2.0)
    ax.set_yticks([0, 0.5, 1.0, 1.5, 2.0])
    ax.set_xlim(-0.15, 4.15)
    ax.set_xlabel("Reaction coordinate")
    ax.set_ylabel("Energy (eV)")


def interstitial(ax):
    folder = os.path.join(VAL, "interstitial_jump")
    points = [0.0, 1.0, 2.0, 4.0]
    plot_neb(ax, folder, ["0NN", "1NN", "2NN", "3NN"], points, "first")

    x = np.array([0.0, 0.75, 1.0, 1.25, 2.0, 3.0, 4.0])
    P = np.array([-1173.87133525, -1173.88941904, -1173.94525876, -1173.88941904,
                  -1173.87133525, -1173.87133525, -1173.87133525])
    Sb = np.array([-1171.20017128, -1169.35530386, -1169.97592997, -1169.27117777,
                   -1171.25066641, -1170.69875198, -1171.27993963])
    Bi = np.array([-1170.2776458, -1168.58565725, -1168.64329067, -1168.65746428,
                   -1170.31712972, -1169.94805559, -1170.31943924])
    for arr, mk in [(P, "s--"), (Sb, "D--"), (Bi, "^--")]:
        ax.plot(x, arr - arr[0], mk, mfc="none", markersize=7, color="black", label="OUR")

    ax.set_xticks(points, ["A", "B", "C", "D"])
    ax.set_ylim(-0.95, 3.9)
    ax.set_xlim(-0.15, 4.15)
    ax.set_xlabel("Reaction coordinate")


def axes_box_in(fig, ax):
    """Axes bbox in inches measured from the figure's top-left corner."""
    b = ax.get_position()
    W, H = fig.get_size_inches()
    return b.x0 * W, (1 - b.y1) * H, b.width * W, b.height * H


def make_plot():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.6))
    vacancy(ax1)
    interstitial(ax2)
    for ax in (ax1, ax2):
        ax.grid(False)
    ax1.text(-0.17, 1.0, "a)", transform=ax1.transAxes, fontweight="bold", va="top")
    ax2.text(-0.12, 1.0, "b)", transform=ax2.transAxes, fontweight="bold", va="top")

    by_label = {}
    for ax in (ax1, ax2):
        h, l = ax.get_legend_handles_labels()
        by_label.update(zip(l, h))
    ax2.legend(by_label.values(), by_label.keys(), ncols=2, loc="upper left",
               labelspacing=0.1, columnspacing=0.5, handletextpad=0.1,
               fontsize="small", borderaxespad=0.2, framealpha=1)
    fig.tight_layout()

    # inset rectangles (inches, from top-left of figure): (x, y, w, h)
    rects = {}
    x, y, w, h = axes_box_in(fig, ax1)
    cx0, cy0, cx1, cy1 = VAC_CROP
    H_fig = fig.get_size_inches()[1]
    (px, py_top), (_, py_bot) = ax1.transData.transform(
        [(VAC_DATA[0], VAC_DATA[1]), (VAC_DATA[0], VAC_DATA[2])]) / fig.dpi
    vac_h = py_top - py_bot
    rects["vacancy"] = (px, H_fig - py_top, vac_h * (cx1 - cx0) / (cy1 - cy0), vac_h)
    x, y, w, h = axes_box_in(fig, ax2)
    gx = x + w - PAD - 2 * INT_INSET - INT_GAP
    gy = y + PAD
    for k, n in enumerate("ABCD"):
        r, c = divmod(k, 2)
        rects[n] = (gx + c * (INT_INSET + INT_GAP), gy + r * (INT_INSET + INT_GAP),
                    INT_INSET, INT_INSET)

    fig.savefig(OUT + "_plot.svg")  # no bbox_inches: keep the figure geometry
    return fig.get_size_inches(), rects


# ============================== assembly ======================================
NS = {"svg": "http://www.w3.org/2000/svg",
      "xlink": "http://www.w3.org/1999/xlink",
      "inkscape": "http://www.inkscape.org/namespaces/inkscape",
      "sodipodi": "http://sodipodi.sourceforge.net/DTD/sodipodi-0.dtd"}
for p, u in NS.items():
    ET.register_namespace("" if p == "svg" else p, u)
SVG = "{%s}" % NS["svg"]
INK = "{%s}" % NS["inkscape"]

# source elements (ids in migration_barriers.svg); the first one is the image
VAC_IDS = ["image140", "path1184", "path6862", "path10674", "path10674-5",
           "text356-6", "text356-3-7", "text356-3", "text356"]
INT_IDS = {"A": ["image37602", "text38065"], "B": ["image37614", "text38065-9"],
           "C": ["image37626", "text38065-2"], "D": ["image37638", "text38065-0"]}


def clean(el, suffix):
    """Drop Inkscape path-effect references (d is already baked) and make ids unique."""
    for e in el.iter():
        for k in (INK + "path-effect", INK + "original-d"):
            e.attrib.pop(k, None)
        if "id" in e.attrib:
            e.set("id", e.get("id") + suffix)
    return el


def assemble(size_in, rects):
    src = ET.parse(SOURCE_SVG).getroot()
    by_id = {e.get("id"): e for e in src.iter() if e.get("id")}
    layer1_tf = by_id["layer1"].get("transform", "")

    plot = ET.parse(OUT + "_plot.svg").getroot()
    vb = [float(v) for v in plot.get("viewBox").split()]
    pt_per_in = vb[2] / size_in[0]

    W_mm, H_mm = size_in[0] * 25.4, size_in[1] * 25.4
    root = ET.Element(SVG + "svg", {
        "width": f"{W_mm:.4f}mm", "height": f"{H_mm:.4f}mm",
        "viewBox": plot.get("viewBox"), "version": "1.1"})
    g_plot = ET.SubElement(root, SVG + "g", {"id": "plots", INK + "label": "plots",
                                             INK + "groupmode": "layer"})
    for child in list(plot):
        (root if child.tag == SVG + "defs" else g_plot).append(child)
    g_ins = ET.SubElement(root, SVG + "g", {"id": "insets", INK + "label": "insets",
                                            INK + "groupmode": "layer"})

    defs = root.find(SVG + "defs")

    def place(name, ids, outer_tf="", crop=(0, 0, 1, 1), extra=()):
        img = by_id[ids[0]]
        ix, iy = float(img.get("x")), float(img.get("y"))
        iw, ih = float(img.get("width")), float(img.get("height"))
        # visible window in source units
        sx, sy = ix + crop[0] * iw, iy + crop[1] * ih
        sw, sh = (crop[2] - crop[0]) * iw, (crop[3] - crop[1]) * ih
        x, y, w, h = (v * pt_per_in for v in rects[name])
        s = w / sw
        # outer_tf (layer translate) is applied to the content, so undo it for the anchor
        dx = dy = 0.0
        if outer_tf.startswith("translate("):
            dx, dy = (float(v) for v in outer_tf[10:-1].split(","))
        g = ET.SubElement(g_ins, SVG + "g", {
            "id": f"inset_{name}", INK + "label": f"inset {name}",
            "transform": f"translate({x:.4f},{y:.4f}) scale({s:.6f}) "
                         f"translate({-(sx + dx):.6f},{-(sy + dy):.6f})"})
        inner = ET.SubElement(g, SVG + "g", {"transform": outer_tf}) if outer_tf else g
        if crop != (0, 0, 1, 1):
            cp = ET.SubElement(defs, SVG + "clipPath", {"id": f"clip_{name}"})
            ET.SubElement(cp, SVG + "rect", {"x": f"{sx}", "y": f"{sy}",
                                             "width": f"{sw}", "height": f"{sh}"})
            content = ET.SubElement(inner, SVG + "g", {"clip-path": f"url(#clip_{name})"})
        else:
            content = inner
        for i in ids:
            content.append(clean(copy.deepcopy(by_id[i]), f"_{name}"))
        for el in extra:
            content.append(el)
        ET.SubElement(inner, SVG + "rect", {   # thin frame, 0.6 pt wide
            "id": f"frame_{name}", "x": f"{sx}", "y": f"{sy}", "width": f"{sw}",
            "height": f"{sh}",
            "style": f"fill:none;stroke:#4d4d4d;stroke-width:{0.6 / s:.5f}"})

    # extra label "D" on the orange first-nearest neighbour of C (same style as "C")
    lab = clean(copy.deepcopy(by_id["text356-3-7"]), "_D")
    for e in lab.iter():
        if "x" in e.attrib:
            e.set("x", "29.23")
            e.set("y", "11.40")
        if e.text and e.text.strip():
            e.text = "D"
    # these elements live inside the translated layer1
    place("vacancy", VAC_IDS, layer1_tf, crop=VAC_CROP, extra=[lab])
    for n, ids in INT_IDS.items():
        place(n, ids)

    ET.ElementTree(root).write(OUT + ".svg", xml_declaration=True, encoding="UTF-8")
    os.remove(OUT + "_plot.svg")

    for ext, extra in (("pdf", []), ("png", ["--export-dpi=300", "--export-background=white"])):
        subprocess.run(["inkscape", OUT + ".svg", f"--export-filename={OUT}.{ext}",
                        "--export-area-page", *extra], check=True,
                       stderr=subprocess.DEVNULL)


if __name__ == "__main__":
    size, rects = make_plot()
    assemble(size, rects)
    print("wrote", OUT + ".svg/.pdf/.png")
