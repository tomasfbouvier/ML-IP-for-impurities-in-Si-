#!/usr/bin/env python3
"""Embed small (16 +- 1 atom, 2x2x2 primitive FCC) training cells into a 2x2x2 supercell (~128 atoms).

Copy 0 of the supercell = the original atoms; the other 7 copies = the same cell healed into a defect-free
lattice (see embed()), so the P environment within the cutoff is identical to the training frame while the P
and its defect are no longer repeated every 7.7 A. Each output frame comes in a pair: with P, and the same
positions with P deleted (for the E(with P) - E(without P) labels). Test of the cell-size effect: compare the
DFT label of the big cell with the small-cell training label.
Output: embed_P_test.xyz
"""
import os
import subprocess
import tempfile

import numpy as np
from ase import Atoms
from ase.io import read, write

R = "/home/fernbouv/Desktop/ML_IP_impurities"
POT = f"""pair_style hybrid/overlay eam/fs tabgap nep
pair_coeff * * eam/fs {R}/P/P-Si.eam.fs Si P
pair_coeff * * tabgap {R}/P/P-Si.tabgap Si P no yes
pair_coeff * * nep {R}/validation/interstitial_jump/nep.txt Si NULL"""
PICK = {"P_vac_migration": 2, "P_int": 2, "P_subs": 1}
rng = np.random.default_rng(0)
N = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)])  # the 8 primitive cells / copies


def lammps(atoms, frozen=(), relax=False):
    """Energy (and relaxed atoms) with the hybrid potential; `frozen` atom indices are kept fixed."""
    with tempfile.TemporaryDirectory() as d:
        write(f"{d}/in.data", atoms, format="lammps-data", specorder=["Si", "P"], masses=True)
        fix = f"group core id {' '.join(str(i + 1) for i in frozen)}\nfix f core setforce 0 0 0" if frozen else ""
        run = f"{fix}\nmin_style cg\nminimize 0 1e-3 5000 50000" if relax else "run 0"
        open(f"{d}/in.lmp", "w").write(f"""units metal
atom_style atomic
boundary p p p
read_data {d}/in.data
{POT}
{run}
print "EPOT $(pe:%.8f)"
write_dump all custom {d}/out.dump id x y z modify sort id format float %.10f
""")
        subprocess.run(["lmp", "-in", f"{d}/in.lmp", "-log", "none", "-screen", f"{d}/scr"], check=True)
        e = float(open(f"{d}/scr").read().split("EPOT")[-1].split()[0])
        out = atoms.copy()
        out.positions = np.loadtxt(f"{d}/out.dump", skiprows=9)[:, 1:4]
    return e, out


def register(a):
    """Ideal diamond sites (fractional, small cell) best matching the Si atoms away from P."""
    f = a.get_scaled_positions()
    ip = np.where(a.numbers == 15)[0][0]
    far = [i for i in range(len(a)) if a.numbers[i] == 14 and a.get_distance(i, ip, mic=True) > 3.0]
    best = None
    for b in (0.25, 0.75):  # orientation of the 2-atom basis
        base = np.r_[N, N + b] / 2  # 16 sites in small-cell fractional coordinates
        for anchor in far:
            for s0 in base[:1]:
                t = f[anchor] - s0
                sites = (base + t) % 1
                dv = f[far][:, None] - sites[None]
                dv -= np.round(dv)
                d = np.linalg.norm(dv @ a.cell, axis=2).min(1)
                if best is None or d.sum() < best[0]:
                    best = (d.sum(), sites, d.max())
    return best[1], best[2]


def embed(a, on_site=0.8):
    """Copy 0 = the original cell; copies 1-7 = the same cell healed into a defect-free (but distorted) lattice:
    an atom within on_site (A) of an ideal site keeps its position (P there -> Si), empty sites get Si at the ideal
    position, atoms on no site (interstitials, P mid-hop) are dropped. Copies are >= 7.7 A away, so everything
    within the 5 A cutoff of the original P is exactly as in the training frame.
    The cell is first translated so the P is at its centre: the defect and the atoms relaxed around it then stay
    inside copy 0 instead of straddling the boundary to a healed copy."""
    a = a.copy()
    fP = a.get_scaled_positions()[a.numbers == 15][0]
    a.set_scaled_positions((a.get_scaled_positions() - fP + 0.5) % 1)
    sites, worst = register(a)
    f = a.get_scaled_positions()
    dv = f[:, None] - sites[None]
    dv -= np.round(dv)
    dist = np.linalg.norm(dv @ a.cell, axis=2)
    big = 2 * a.cell[:]
    core = Atoms(a.numbers, scaled_positions=f / 2, cell=big, pbc=True)
    if worst > 1.0:  # no lattice to heal to (disordered frame): copies = the cell without P
        heal = f[a.numbers != 15]
    else:
        heal, filled = [], []
        for s in range(len(sites)):
            i = dist[:, s].argmin()
            ok = dist[i, s] < on_site and dist[i].argmin() == s
            heal.append(f[i] if ok else sites[s])  # same wrapped coordinate as in copy 0 -> exact translation
            if not ok:
                filled.append(s)
        heal = np.array(heal)
        for s in filled:  # neighbours relaxed into a re-filled site go back to their ideal site
            dv = heal - sites[s]
            dv -= np.round(dv)
            near = np.linalg.norm(dv @ a.cell, axis=1) < 2.0
            near[s] = False
            heal[near] = sites[near]
    fill = np.concatenate([(heal + n) / 2 for n in N[1:]])
    b = core + Atoms(f"Si{len(fill)}", scaled_positions=fill % 1, cell=big, pbc=True)
    return b, worst


def expand_all(src=f"{R}/databases/P/db.xyz", dst=f"{R}/databases/P/db_embedded.xyz", nmax=20):
    """Copy of the training set with every cell of < nmax atoms embedded (2x2x2, healed copies).
    Expanded frames lose their energy/force labels (they belonged to the small cell); the others are unchanged."""
    out, rep = [], []
    for i, a in enumerate(read(src, ":")):
        if len(a) >= nmax or len(a) < 3:
            out.append(a)
            continue
        b, worst = embed(a)
        d = b.get_all_distances(mic=True)
        np.fill_diagonal(d, 99)
        b.info = dict(a.info, embedded_from=i, n_small=len(a))
        for k in ("virial", "Energy", "energy"):
            b.info.pop(k, None)
        out.append(b)
        rep.append((a.info["config_type"], i, len(a), len(b), worst, d.min(), (a.numbers == 15).sum(), (b.numbers == 15).sum()))
    write(dst, out)
    return rep


if __name__ == "__main__":
    import sys
    if "--all" in sys.argv:
        rep = expand_all()
        for r in rep:
            if r[5] < 1.75 or r[6] != r[7]:
                print("check:", r)
        from collections import Counter
        print("expanded:", dict(Counter((r[0], r[2], r[3]) for r in rep)))
        print(f"registration worst {max(r[4] for r in rep):.2f} A, smallest distance {min(r[5] for r in rep):.2f} A")
        sys.exit()
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    train = read(f"{R}/P/train.xyz", ":")
    out = []
    print(f"{'type':16s}{'idx':>5s}{'n':>4s}{'reg':>6s}{'dmin':>6s}{'dE_label':>10s}{'dE_pot small':>13s}{'dE_pot big':>11s}")
    for ct, k in PICK.items():
        cand = [i for i, a in enumerate(train) if a.info["config_type"] == ct and len(a) < 20]
        for i in sorted(rng.choice(cand, k, replace=False)):
            a = train[i]
            b, worst = embed(a)
            ncore = len(a)
            d = b.get_all_distances(mic=True)
            np.fill_diagonal(d, 99)
            noP = lambda x: x[[s != "P" for s in x.get_chemical_symbols()]]
            de_small = lammps(a)[0] - lammps(noP(a))[0]
            de_big = lammps(b)[0] - lammps(noP(b))[0]
            print(f"{ct:16s}{i:5d}{ncore:4d}{worst:6.2f}{d.min():6.2f}{a.get_potential_energy():10.3f}"
                  f"{de_small:13.3f}{de_big:11.3f}")
            for withP, x in [(True, b), (False, noP(b))]:
                x = x.copy()
                x.info = {"config_type": "P_embed_test", "src_index": int(i), "src_type": ct, "with_P": withP,
                          "E_label_small": round(a.get_potential_energy(), 6), "n_core": ncore}
                out.append(x)
    write("embed_P_test.xyz", out)
    print(f"wrote embed_P_test.xyz ({len(out)} frames = {len(out) // 2} pairs)")
