#!/usr/bin/env python3
"""Graft target triplets into 65-atom training structures, relax the surroundings, write DFT candidates.

For each region drawn on the descriptor plot (regions_P_target.json, ellipses inscribed in the drawn boxes;
kind "rr" = (r_ij, r_ik), kind "rtheta" = (one leg r, theta)), NPER times:
  1. pick a random seed (P_int / P_disordered, 65 atoms) and a random target point inside the ellipse;
     coordinates the region does not fix are kept at the seed's values
  2. among the seed's triplets of the right species (centre-j-k), take the one needing the smallest move
  3. keep the centre fixed, put j and k exactly on the target (r_ij, r_ik, theta)
  4. relax all other atoms with the hybrid potential (LAMMPS, trimer frozen, fixed cell)
  5. reject if any distance < DMIN; report energy above the relaxed seed
Output: grafted_P_target.xyz (config_type=P_graft), to be computed with DFT as single points.
"""
import json
import os
import subprocess
import tempfile

import numpy as np
from ase.io import read, write
from ase.neighborlist import neighbor_list

R = "/home/fernbouv/Desktop/ML_IP_impurities"
POT = f"""pair_style hybrid/overlay eam/fs tabgap nep
pair_coeff * * eam/fs {R}/P/P-Si.eam.fs Si P
pair_coeff * * tabgap {R}/P/P-Si.tabgap Si P no yes
pair_coeff * * nep {R}/validation/interstitial_jump/nep.txt Si NULL"""
NPER, DMIN, RC3, MAXTRY = 10, 1.9, 4.5, 400
rng = np.random.default_rng(0)


def relax(atoms, frozen):
    """Minimise with the trimer frozen; returns relaxed atoms and potential energy."""
    with tempfile.TemporaryDirectory() as d:
        write(f"{d}/in.data", atoms, format="lammps-data", specorder=["Si", "P"], masses=True)
        ids = " ".join(str(i + 1) for i in frozen) if frozen else ""
        fix = f"group tri id {ids}\nfix f tri setforce 0 0 0" if frozen else ""
        open(f"{d}/in.lmp", "w").write(f"""units metal
atom_style atomic
boundary p p p
read_data {d}/in.data
{POT}
{fix}
min_style cg
minimize 0 1e-3 2000 20000
variable e equal pe
print "EPOT $e"
write_dump all custom {d}/out.dump id type x y z modify sort id format float %.10f
""")
        out = subprocess.run(["lmp", "-in", f"{d}/in.lmp", "-log", "none", "-screen", f"{d}/screen"],
                             capture_output=True, text=True)
        txt = open(f"{d}/screen").read()
        if out.returncode or "EPOT" not in txt:
            return None, None
        e = float(txt.split("EPOT")[-1].split()[0])
        pos = np.loadtxt(f"{d}/out.dump", skiprows=9)[:, 2:5]
    b = atoms.copy()
    b.positions = pos
    b.wrap()
    return b, e


def ellipse_point(reg):
    (x0, x1), (y0, y1) = reg["x"], reg["y"]
    while True:
        u, v = rng.uniform(-1, 1, 2)
        x, y = (x0 + x1) / 2 + u * (x1 - x0) / 2, (y0 + y1) / 2 + v * (y1 - y0) / 2
        if u * u + v * v <= 1 and not (reg["kind"] == "rtheta" and y > 180):  # drawn boxes overshoot 180 deg
            return x, y


def inside(x, y, reg):
    (x0, x1), (y0, y1) = reg["x"], reg["y"]
    return ((x - (x0 + x1) / 2) / ((x1 - x0) / 2)) ** 2 + ((y - (y0 + y1) / 2) / ((y1 - y0) / 2)) ** 2 <= 1 + 1e-9


def graft(seed, reg, target):
    """Move one triplet of seed onto target; returns (atoms, (c, j, k), achieved (rij, rik, th)) or None."""
    tc, tj, tk = reg["triplet"].split("-")
    sym = np.array(seed.get_chemical_symbols())
    i, j, D = neighbor_list("ijD", seed, RC3)
    best = None
    for c in np.where(sym == tc)[0]:
        n = np.where(i == c)[0]
        for a in n:
            for b in n:
                if a == b or sym[j[a]] != tj or sym[j[b]] != tk:
                    continue
                va, vb = D[a], D[b]
                ra, rb = np.linalg.norm(va), np.linalg.norm(vb)
                th = np.degrees(np.arccos(np.clip(va @ vb / ra / rb, -1, 1)))
                if reg["kind"] == "rr":
                    want = (target[0], target[1], th)
                else:  # one leg in the box: try putting either leg there, keep the other
                    want = min([(target[0], rb, target[1]), (ra, target[0], target[1])],
                               key=lambda w: abs(w[0] - ra) + abs(w[1] - rb))
                cost = abs(want[0] - ra) + abs(want[1] - rb) + np.radians(abs(want[2] - th)) * (ra + rb) / 2
                if best is None or cost < best[0]:
                    best = (cost, c, j[a], j[b], va, vb, want)
    if best is None:
        return None
    _, c, ja, kb, va, vb, (rij, rik, th) = best
    if ja == kb:
        return None
    ea = va / np.linalg.norm(va)
    perp = vb - (vb @ ea) * ea  # in-plane direction perpendicular to the c-j bond
    if np.linalg.norm(perp) < 1e-3:
        perp = np.cross(ea, rng.normal(size=3))
    perp /= np.linalg.norm(perp)
    t = np.radians(th)
    out = seed.copy()
    pc = seed.positions[c]
    out.positions[ja] = pc + rij * ea
    out.positions[kb] = pc + rik * (np.cos(t) * ea + np.sin(t) * perp)
    return out, (int(c), int(ja), int(kb)), (rij, rik, th)


def triplet_now(atoms, c, ja, kb):
    v1, v2 = atoms.get_distance(c, ja, mic=True, vector=True), atoms.get_distance(c, kb, mic=True, vector=True)
    r1, r2 = np.linalg.norm(v1), np.linalg.norm(v2)
    return r1, r2, np.degrees(np.arccos(np.clip(v1 @ v2 / r1 / r2, -1, 1)))


def min_dist(atoms):
    d = atoms.get_all_distances(mic=True)
    np.fill_diagonal(d, 99)
    return d.min()


if __name__ == "__main__":
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    regions = json.load(open("regions_P_target.json"))
    seeds = [a for a in read(f"{R}/P/train.xyz", ":") if a.info["config_type"] in ("P_int", "P_disordered")
             and len(a) == 65]
    e_seed = {}
    out = []
    for ir, reg in enumerate(regions):
        got, tries = 0, 0
        while got < NPER and tries < MAXTRY:
            tries += 1
            s = int(rng.integers(len(seeds)))
            target = ellipse_point(reg)
            g = graft(seeds[s], reg, target)
            if g is None:
                continue
            atoms, tri, want = g
            pre = atoms.get_all_distances(mic=True)[list(tri)]
            pre[[0, 1, 2], list(tri)] = 99
            if pre.min() < 1.6:  # moved atoms land on top of others: relaxation can't fix that sensibly
                continue
            relaxed, e = relax(atoms, list(tri))
            if relaxed is None or min_dist(relaxed) < DMIN:
                continue
            rij, rik, th = triplet_now(relaxed, *tri)
            ok = inside(rij, rik, reg) if reg["kind"] == "rr" else inside(rij, th, reg) or inside(rik, th, reg)
            if not ok:
                continue
            if s not in e_seed:
                e_seed[s] = relax(seeds[s], [])[1]
            de = (e - e_seed[s]) / len(relaxed)
            relaxed.info = {"config_type": "P_graft", "region": reg["id"], "triplet": reg["triplet"],
                            "seed_index": s, "seed_type": seeds[s].info["config_type"],
                            "graft_atoms": " ".join(map(str, tri)), "rij": round(rij, 3), "rik": round(rik, 3),
                            "theta": round(th, 2), "dE_pot_per_atom": round(de, 4)}
            out.append(relaxed)
            got += 1
            print(f"{reg['id']} {reg['triplet']:8s} seed {s:3d}  r_ij {rij:.2f} r_ik {rik:.2f} th {th:6.1f}  "
                  f"dmin {min_dist(relaxed):.2f}  dE {de*1000:6.1f} meV/atom", flush=True)
        print(f"region {reg['id']}: {got}/{NPER} grafts in {tries} tries", flush=True)
    write("grafted_P_target.xyz", out)
    print(f"wrote grafted_P_target.xyz ({len(out)} structures)")
