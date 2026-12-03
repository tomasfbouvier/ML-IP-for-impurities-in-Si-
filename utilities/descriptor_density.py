#!/usr/bin/env python3
"""Density of a training database in the descriptor space of a tabGAP (eam/fs + tabgap) potential.

Usage:
    python descriptor_density.py ../Sb/train.xyz ../Sb/Sb-Si.tabgap ../Sb/Sb-Si.eam.fs [-o out.pdf]
    python descriptor_density.py ../P/train.xyz ../P/P-Si.tabgap ../P/P-Si.eam.fs --test failing.xyz

Panels: (a) 2b pair distances, (b) per-atom EAM density rho (computed with the tabulated rho(r) of the
.eam.fs, i.e. as LAMMPS sees it), then for every 3b triplet (centre-j-k, as listed in the .tabgap)
log-density maps of (r_ij, r_ik) and (r, theta). Dotted lines/boxes = tabulation range of the potential.
--test: overlay the descriptors of a structure (red; Si-Si and Si-Si-Si left out, they are bulk-like) and
list its atoms whose 2b, 3b (full 3D bin) or rho descriptors fall in training bins with < --nmin counts.
No quippy needed (ASE neighbour lists).
"""
import argparse
from itertools import combinations_with_replacement

import matplotlib.pyplot as plt
import numpy as np
from ase.io import read
from ase.neighborlist import neighbor_list
from matplotlib.colors import LogNorm
from scipy.ndimage import gaussian_filter

plt.style.use("/home/fernbouv/Desktop/mystyle.lorenzo.mplstyle")
plt.rcParams.update({"font.size": 9, "axes.labelsize": 10, "legend.fontsize": 8, "xtick.labelsize": 9,
                     "ytick.labelsize": 9, "axes.linewidth": 0.6, "lines.linewidth": 1.2,
                     "xtick.major.size": 3, "ytick.major.size": 3, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "svg.fonttype": "none"})
COLORS = {"P": "C0", "Sb": "C1", "Bi": "C2", "Si": "C7"}
TEST = dict(color="red", s=0.15, lw=0, alpha=0.6, rasterized=True)
RING = dict(s=40, facecolors="none", edgecolors="red", linewidths=0.4, zorder=5)  # sparse test descriptors (1D)


def outline(ax, x, y, rng, bins=60, sigma=1.0):
    """Thin red contour around the region(s) covered by points (x, y): smoothed 2D histogram,
    contoured at the level of ~2 coincident points (isolated single points are not outlined)."""
    if len(x) == 0:
        return
    h, xe, ye = np.histogram2d(x, y, bins=bins, range=rng)
    h = gaussian_filter(h, sigma)
    xc, yc = 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1])
    ax.contour(xc, yc, h.T, levels=[2 / (2 * np.pi * sigma**2)], colors="red", linewidths=0.4)


def read_tabgap_triplets(fname):
    """{(centre, j, k): (rmin, rmax)} from the 3b header lines of a .tabgap file."""
    with open(fname) as f:
        lines = f.readlines()
    n2b, n3b = map(int, lines[3].split())
    assert n2b == 0, "2b terms in .tabgap not supported (expected in .eam.fs)"
    trip = {}
    for line in lines[4:]:
        w = line.split()
        if len(w) == 12:
            trip[tuple(w[:3])] = (float(w[3]), float(w[6]))
    assert len(trip) == n3b
    return trip


def read_eamfs(fname):
    """Elements, rho(r) functions {(centre, neighbour): array}, r grid, cutoff, max tabulated rho."""
    with open(fname) as f:
        lines = f.readlines()
    elements = lines[3].split()[1:]
    nrho, drho, nr, dr, rcut = map(float, lines[4].split())
    nrho, nr = int(nrho), int(nr)
    tok = " ".join(lines[5:]).split()
    rho, p = {}, 0
    for a in elements:  # section of element a: header (4 tokens), F(rho), then rho_{a->b}(r) for each b
        p += 4 + nrho
        for b in elements:
            # LAMMPS eam/fs: density at an atom of type b due to a neighbour of type a
            rho[(b, a)] = np.array(tok[p:p + nr], float)
            p += nr
    return elements, rho, np.arange(nr) * dr, rcut, (nrho - 1) * drho


def descriptors(frames, triplets, elements, rho_fun, rgrid, rc2):
    """Rows with the (global) atom index in the last column(s):
    dist[pair] = (r, i, j), rho[element] = (rho, i), d3[triplet] = (r_ij, r_ik, theta, centre)."""
    rc3 = max(r[1] for r in triplets.values())
    pairs = list(combinations_with_replacement(elements, 2))
    dist = {p: [np.empty((0, 3))] for p in pairs}
    rho = {e: [np.empty((0, 2))] for e in elements}
    d3 = {t: [np.empty((0, 4))] for t in triplets}
    off = 0
    for atoms in frames:
        sym = np.array(atoms.get_chemical_symbols())
        i, j, d, D = neighbor_list("ijdD", atoms, max(rc2, rc3))
        for a, b in pairs:  # each pair once
            m = (i < j) & (d < rc2) & (((sym[i] == a) & (sym[j] == b)) | ((sym[i] == b) & (sym[j] == a)))
            dist[(a, b)].append(np.column_stack([d[m], i[m] + off, j[m] + off]))
        r_at = np.zeros(len(atoms))
        for a in elements:
            for b in elements:
                m = (sym[i] == a) & (sym[j] == b) & (d < rc2)
                np.add.at(r_at, i[m], np.interp(d[m], rgrid, rho_fun[(a, b)]))
        for a in elements:
            idx = np.where(sym == a)[0]
            rho[a].append(np.column_stack([r_at[idx], idx + off]))
        for c in range(len(atoms)):  # 3b: all neighbour pairs (j, k) of each centre
            n = np.where((i == c) & (d < rc3))[0]
            if len(n) < 2:
                continue
            p, q = np.triu_indices(len(n), 1)
            p, q = n[p], n[q]
            th = np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", D[p], D[q]) / d[p] / d[q], -1, 1)))
            sj, sk = sym[j[p]], sym[j[q]]
            for (tc, tj, tk), (rmin, rmax) in triplets.items():
                if sym[c] != tc:
                    continue
                # ordered (j, k): if tj != tk each pair matches in at most one order; if tj == tk both are kept
                for x, y, sx, sy in [(p, q, sj, sk), (q, p, sk, sj)]:
                    m = (sx == tj) & (sy == tk) & (d[x] < rmax) & (d[y] < rmax)
                    d3[(tc, tj, tk)].append(np.column_stack([d[x][m], d[y][m], th[m], np.full(m.sum(), c + off)]))
        off += len(atoms)
    cat = lambda dd: {k: np.concatenate(v) for k, v in dd.items()}
    return cat(dist), cat(rho), cat(d3)


def sparse_report(train, test, test_sym, triplets, rc2, rho_hi, nmin):
    """Per test atom: training counts in the bins of its descriptors (2b and rho: same bins as the plots;
    3b: full 3D, 0.1 A x 0.1 A x 0.05 in cos theta). Pure-Si terms are skipped (zero in this potential: Si is NEP).
    Prints atoms with any descriptor in a bin with < nmin counts; returns the sparse rows per term."""
    sparse = {}  # atom -> list of (count, description)

    def look(x, edges, ref, owners, label):
        H, _ = np.histogramdd(ref, bins=edges)
        idx = tuple(np.clip(np.digitize(x[:, k], edges[k]) - 1, 0, len(edges[k]) - 2) for k in range(len(edges)))
        cnt = H[idx]
        print(f"  {label.split('=')[0].strip():32s} sparse {np.sum(cnt < nmin):5d} / {len(cnt)}")
        for row, c in enumerate(cnt):
            if c < nmin:
                desc = label + " ".join(f"{v:.2f}" for v in x[row])
                for a in owners[row]:
                    sparse.setdefault(int(a), []).append((int(c), desc))
        return cnt < nmin

    out = ({}, {}, {})
    imp =lambda k: any(s != "Si" for s in (k if isinstance(k, tuple) else (k,)))
    for k, v in test[0].items():
        if imp(k):
            m = look(v[:, :1], [np.linspace(0, rc2, 201)], train[0][k][:, :1], v[:, 1:], f"2b {'-'.join(k)} r = ")
            out[0][k] = v[m]
    for k, v in test[1].items():
        if imp(k):
            m = look(v[:, :1], [np.linspace(0, rho_hi, 101)], train[1][k][:, :1], v[:, 1:], f"rho({k}) = ")
            out[1][k] = v[m]
    for k, v in test[2].items():
        if imp(k):
            rmax = triplets[k][1]
            # bins uniform in cos(theta), like the tabgap grid (equal-theta bins are always empty near 0/180)
            e = [np.linspace(0, rmax, int(round(rmax / 0.1)) + 1)] * 2 + [np.linspace(-1, 1, 41)]
            cosd = lambda w: np.column_stack([w[:, :2], np.cos(np.radians(w[:, 2]))])
            m = look(cosd(v), e, cosd(train[2][k]), v[:, 3:], f"3b {'-'.join(k)} (rij rik cos) = ")
            out[2][k] = v[m]

    print(f"\nTest atoms with descriptors in training bins with < {nmin} counts:")
    for a in sorted(sparse, key=lambda a: (min(c for c, _ in sparse[a]), -len(sparse[a]))):
        items = sorted(sparse[a])
        print(f" atom {a} ({test_sym[a]}): {len(items)} sparse descriptors, worst:")
        for c, desc in items[:3]:
            print(f"    count {c:3d}  {desc}")
    if not sparse:
        print(" none")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("xyz")
    ap.add_argument("tabgap")
    ap.add_argument("eamfs")
    ap.add_argument("-o", default="descriptor_density.pdf")
    ap.add_argument("--test", help="structure (all frames) to overlay and check")
    ap.add_argument("--vmax", type=float, default=100, help="upper limit of the 3b colour scale")
    ap.add_argument("--nmin", type=int, default=1, help="training count below which a bin is 'sparse'")
    args = ap.parse_args()

    triplets = read_tabgap_triplets(args.tabgap)
    elements, rho_fun, rgrid, rc2, rho_max = read_eamfs(args.eamfs)
    pairs = list(combinations_with_replacement(elements, 2))
    pot = (triplets, elements, rho_fun, rgrid, rc2)
    dist, rho, d3 = descriptors(read(args.xyz, ":"), *pot)

    print(f"{'pair':8s}{'N':>10s}{'r_min (A)':>12s}")
    for k, v in dist.items():
        print(f"{'-'.join(k):8s}{len(v):10d}{(v[:, 0].min() if len(v) else np.nan):12.3f}")
    print(f"{'element':8s}{'N':>10s}{'rho_max':>12s}   (tabulated up to {rho_max:.3f})")
    for k, v in rho.items():
        print(f"{k:8s}{len(v):10d}{(v[:, 0].max() if len(v) else np.nan):12.3f}"
              f"   above grid: {(v[:, 0] > rho_max).sum()}")
    print("3b descriptors per triplet:", {"-".join(k): len(v) for k, v in d3.items()})

    rho_hi = max(rho_max, max(v[:, 0].max() for v in rho.values() if len(v)))
    test = None
    if args.test:
        tframes = read(args.test, ":")
        test = descriptors(tframes, *pot)
        rho_hi = max(rho_hi, max(v[:, 0].max() for v in test[1].values() if len(v)))
        tsym = [s for at in tframes for s in at.get_chemical_symbols()]
        sp = sparse_report((dist, rho, d3), test, tsym, triplets, rc2, rho_hi, args.nmin)

    # pure-Si triplets are zero here; triplets with 2+ impurities are not of interest
    d3 = {t: v for t, v in d3.items() if sum(s != "Si" for s in t) == 1}
    # --- plot: row 0 = 2b + EAM, then two triplets per row (rij-rik, r-theta)
    nrow = 1 + int(np.ceil(len(d3) / 2))
    fig = plt.figure(figsize=(7.0, 1.75 * nrow), layout="constrained")
    gs = fig.add_gridspec(nrow, 4)
    ax = fig.add_subplot(gs[0, :2])
    for a, b in pairs:
        if len(dist[(a, b)]) and "Si" in (a, b):
            x = a if a != "Si" else b
            ax.hist(dist[(a, b)][:, 0], bins=200, range=(0, rc2), histtype="step", color=COLORS.get(x, "k"),
                    ls="--" if a == b != "Si" else "-", label=f"{a}–{b}")
    ax.axvline(rc2, color="k", ls=":", lw=0.8)
    ax.set(yscale="log", xlabel="$r$ (Å)", ylabel="Count")
    ax.legend(frameon=False)

    ax2 = fig.add_subplot(gs[0, 2:])
    for e, v in rho.items():
        if len(v):
            ax2.hist(v[:, 0], bins=100, range=(0, rho_hi), histtype="step", color=COLORS.get(e, "k"), label=e)
    ax2.axvline(rho_max, color="k", ls=":", lw=0.8)
    ax2.set(yscale="log", xlabel=r"EAM density $\rho$", ylabel="Count")
    ax2.legend(frameon=False)
    axes = [ax, ax2]
    if test:  # red rug of test values, leaving out bulk-like Si-Si and Si
        for (a, b), v in test[0].items():
            if (a, b) != ("Si", "Si") and "Si" in (a, b):
                ax.plot(v[:, 0], np.full(len(v), 0.03), "|", color="red", ms=6, mew=0.6,
                         transform=ax.get_xaxis_transform())
        for e, v in test[1].items():
            if e != "Si":
                ax2.plot(v[:, 0], np.full(len(v), 0.03), "|", color="red", ms=6, mew=0.6,
                         transform=ax2.get_xaxis_transform())
        for a_, s_ in [(ax, sp[0]), (ax2, sp[1])]:  # circle sparse 2b / rho values
            for v in s_.values():
                a_.scatter(v[:, 0], np.full(len(v), 0.03), transform=a_.get_xaxis_transform(), **RING)

    # 3b maps (pure-Si triplets left out: zero in this potential), absolute counts per bin,
    # one log colour scale shared by all panels
    H = {}
    for t, v in d3.items():
        rmax = triplets[t][1]
        H[t] = (np.histogram2d(v[:, 0], v[:, 1], bins=80, range=[(0, rmax), (0, rmax)]),
                np.histogram2d(np.r_[v[:, 0], v[:, 1]], np.r_[v[:, 2], v[:, 2]], bins=80,
                               range=[(0, rmax), (0, 180)]))
    norm = LogNorm(vmin=1, vmax=args.vmax, clip=True)  # bins above vmax saturate
    axes3 = []
    for n, (t, v) in enumerate(d3.items()):
        rmin, rmax = triplets[t]
        r0, c0 = 1 + n // 2, 2 * (n % 2)
        a1 = fig.add_subplot(gs[r0, c0])
        a2 = fig.add_subplot(gs[r0, c0 + 1])
        for a_, (h, xe, ye) in zip((a1, a2), H[t]):
            mesh = a_.pcolormesh(xe, ye, np.ma.masked_less(h.T, 1), norm=norm, cmap="viridis", rasterized=True)
        axes3 += [a1, a2]
        if test and len(test[2][t]):
            w = test[2][t]
            a1.scatter(w[:, 0], w[:, 1], **TEST)
            a2.scatter(np.r_[w[:, 0], w[:, 1]], np.r_[w[:, 2], w[:, 2]], **TEST)
            w = sp[2][t]  # outline the regions of triplets in sparse 3D bins
            outline(a1, w[:, 0], w[:, 1], [(0, rmax), (0, rmax)])
            outline(a2, np.r_[w[:, 0], w[:, 1]], np.r_[w[:, 2], w[:, 2]], [(0, rmax), (0, 180)])
        a1.add_patch(plt.Rectangle((rmin, rmin), rmax - rmin, rmax - rmin, fill=False, ls=":", lw=0.8))
        a2.axvline(rmin, color="k", ls=":", lw=0.8)
        a1.set(xlabel=r"$r_{ij}$ (Å)", ylabel=r"$r_{ik}$ (Å)", aspect="equal")
        a2.set(xlabel=r"$r$ (Å)", ylabel=r"$\theta$ (°)", yticks=[0, 60, 120, 180])
        a1.set_title(f"{'–'.join(t)} ({len(v)})", fontsize=8)
        axes += [a1, a2]

    fig.colorbar(mesh, ax=axes3, label="Counts per bin", extend="max", shrink=0.5, aspect=30, pad=0.01)
    for k, a in enumerate(axes):
        a.text(0.03, 0.97, f"({chr(97 + k)})", transform=a.transAxes, va="top", ha="left", fontsize=10,
               bbox=dict(facecolor="white", alpha=0.7, edgecolor="none", pad=1))
    fig.savefig(args.o, dpi=300)
    print("saved", args.o)


if __name__ == "__main__":
    main()
