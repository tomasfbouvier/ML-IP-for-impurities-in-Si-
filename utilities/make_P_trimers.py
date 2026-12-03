#!/usr/bin/env python3
"""Isolated trimers (15 A vacuum box) that put one triplet in each empty bin of the P training data.

Holes = empty bins enclosed by data (theta = 180 deg and r = cutoff count as closed edges), as in
dd_P_holes_coarse.png:
  (a) Si-Si-P empty pixels of the (r_ij, r_ik) map (80x80); theta = median of training data in nearby pixels
  (g) P-Si-Si empty pixels of the (r, theta) map (80x80); other leg = median of training data in nearby pixels
  (f, h) P-Si-Si empty 3D bins (0.15 A x 0.15 A x 0.1 in cos theta), bin centre
  (hex) P-Si-Si gap of the hexagonal interstitial: both legs ~2.5 A at 60-80 and 170-180 deg, ~3.7 A at 135-150 deg
Triplet (c, j, k): centre c, neighbours j and k. Output: P_trimers.xyz, config_type=P_trimer.
"""
import numpy as np
from ase import Atoms
from ase.io import read, write
from scipy.ndimage import binary_fill_holes

import descriptor_density as dd

R = "/home/fernbouv/Desktop/ML_IP_impurities/P/"
RMAX, BOX, DJK = 4.5, 15.0, 1.9  # triplet cutoff, box edge, minimum j-k distance (A)


def holes(occ, walls):
    """Empty bins enclosed by data; walls = (axis, side) edges that count as closed, other edges open."""
    p = np.pad(occ, 1, constant_values=False)
    for ax, side in walls:
        sl = [slice(None)] * occ.ndim
        sl[ax] = -1 if side else 0
        p[tuple(sl)] = True
    return (binary_fill_holes(p) & ~p)[tuple(slice(1, -1) for _ in range(occ.ndim))]


def nearby_median(x, y, z, x0, y0, w):
    """Median of z over training points within w of (x0, y0), growing w until some are found."""
    while True:
        m = (abs(x - x0) < w) & (abs(y - y0) < w * (180 / RMAX if y.max() > RMAX + 1 else 1))
        if m.sum() >= 5:
            return np.median(z[m])
        w *= 1.5


def trimer(t, rij, rik, th):
    c, j, k = t
    a = np.radians(th)
    pos = np.array([[0, 0, 0], [rij, 0, 0], [rik * np.cos(a), rik * np.sin(a), 0]])
    at = Atoms(f"{c}{j}{k}", positions=pos + BOX / 2, cell=[BOX] * 3, pbc=True)
    return at


tri = dd.read_tabgap_triplets(R + "P-Si.tabgap")
el, rf, rg, rc2, _ = dd.read_eamfs(R + "P-Si.eam.fs")
_, _, d3 = dd.descriptors(read(R + "train.xyz", ":"), tri, el, rf, rg, rc2)
targets = []  # (panel, triplet, rij, rik, theta)

v = d3[("Si", "Si", "P")]  # (a)
h, xe, ye = np.histogram2d(v[:, 0], v[:, 1], 80, [(0, RMAX)] * 2)
for i, j in zip(*np.where(holes(h > 0, [(0, 1), (1, 1)]))):
    x0, y0 = (xe[i] + xe[i + 1]) / 2, (ye[j] + ye[j + 1]) / 2
    targets.append(("a", ("Si", "Si", "P"), x0, y0, nearby_median(v[:, 0], v[:, 1], v[:, 2], x0, y0, 0.06)))

t = ("P", "Si", "Si")
v = d3[t]
r, other, th = np.r_[v[:, 0], v[:, 1]], np.r_[v[:, 1], v[:, 0]], np.r_[v[:, 2], v[:, 2]]
h, xe, ye = np.histogram2d(r, th, 80, [(0, RMAX), (0, 180)])  # (g)
for i, j in zip(*np.where(holes(h > 0, [(0, 1), (1, 1)]))):
    x0, y0 = (xe[i] + xe[i + 1]) / 2, (ye[j] + ye[j + 1]) / 2
    targets.append(("g", t, x0, nearby_median(r, th, other, x0, y0, 0.06), y0))

nb = int(round(RMAX / 0.15))  # (f, h): 3D bins
h, e = np.histogramdd(np.c_[v[:, 0], v[:, 1], np.cos(np.radians(v[:, 2]))], [nb, nb, 20],
                      [(0, RMAX), (0, RMAX), (-1, 1)])
cen = [(x[1:] + x[:-1]) / 2 for x in e]
seen = set()
for i, j, k in zip(*np.where(holes(h > 0, [(0, 1), (1, 1), (2, 0)]))):
    key = (min(i, j), max(i, j), k)  # j and k are both Si: (r1, r2) and (r2, r1) are the same triplet
    if key not in seen:
        seen.add(key)
        targets.append(("fh", t, cen[0][i], cen[1][j], np.degrees(np.arccos(cen[2][k]))))

# (hex) P-Si-Si gap of the hexagonal interstitial (dd_defects/dd_P_hexagonal_gap.png): both legs fixed together
for legs, ths in [([(2.45, 2.45), (2.55, 2.55), (2.65, 2.65), (2.45, 2.65)], [62, 67, 72, 77]),
                  ([(2.5, 2.5), (2.6, 2.6), (2.5, 2.7)], [170, 175, 180]),
                  ([(3.6, 3.6), (3.8, 3.8), (3.6, 3.8)], [136, 143, 150])]:
    targets += [("hex", t, r1, r2, th) for r1, r2 in legs for th in ths]

out = []
for panel, t, rij, rik, th in targets:
    at = trimer(t, rij, rik, th)
    djk = at.get_distance(1, 2)
    if djk < DJK:
        print(f"skip {panel} {'-'.join(t)} {rij:.2f} {rik:.2f} {th:.1f}: r_jk {djk:.2f} A")
        continue
    at.info = {"config_type": "P_trimer", "panel": panel, "triplet": "-".join(t),
               "rij": round(rij, 3), "rik": round(rik, 3), "theta": round(th, 2), "rjk": round(djk, 3)}
    out.append(at)
    print(f"{panel:2s} {'-'.join(t):8s} r_ij {rij:.2f} r_ik {rik:.2f} th {th:6.1f}  r_jk {djk:.2f}")
write("P_trimers.xyz", out)
print(f"wrote P_trimers.xyz ({len(out)} trimers)")
