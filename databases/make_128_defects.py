# Small defect frames of X/db.xyz (all 14/15/17-atom frames: X_vac, X_vac_migration, X_int, X_double) ->
# 128-site cells (2x2x2 repeat of the 16-site fcc-primitive cell) with ONE copy of the defect.
# The geometry of these frames is identical for X = P, Sb, Bi (checked), so one healed geometry serves all four sets:
#   {P,Sb,Bi}_128/db_128_def_input.xyz   with X (X atoms last)
#   X_removed_128/db_def_input.xyz       the same Si atoms in the same order, X removed (as for X_removed/db.xyz)
# Each of the 16 sites keeps its original atom(s) (with X) only in its periodic image nearest the defect centre, so the
# whole defect, including neighbours pushed across the small cell's edge, stays together. The 7 other images of every
# site are healed to perfect crystal, all Si: empty site -> Si at the ideal site; multiply occupied site or atom
# > 0.6 A from its site (mid-jump, split interstitial) or first neighbour of a vacant/multiply occupied site -> one Si
# exactly at the site; otherwise the original (thermal) displacement.
# Check (OVITO Wigner-Seitz vs the ideal 128-site lattice): the vacant and multiply occupied sites of the 128-atom
# cell are exactly those of the small frame, once each (one defect copy); no new pair shorter than
# min(DMIN, shortest pair of the small frame).
# The 16-atom frames (X_subs and the two 16-atom X_vac frames, which are perfect lattices with X substitutional)
# are in db_128_input.xyz from make_128.py, not here.
# usage: uv run --no-project --with ase --with numpy --with ovito python make_128_defects.py
import os, numpy as np
from ase import Atoms
from ase.io import read, write
from ase.neighborlist import neighbor_list

B = np.array([[0, 0, 0], [.25, .25, .25]])
SITES = np.array([(np.array(n) + b) / 2 for n in np.ndindex(2, 2, 2) for b in B])   # 16-site cell, fractional
Z = {'P': 15, 'Sb': 51, 'Bi': 83}
RHEAL = 0.6
RNN = 2.7        # first-neighbour shell of a site
DMIN = 1.9       # new pairs may not be shorter than this (or than the small frame's shortest)


SHIFTS = np.array(list(np.ndindex(3, 3, 3))) - 1


def mic(d, C):
    """fractional displacement(s) d -> the periodic image with the shortest Cartesian length (the cells are sheared,
    ~60 deg fcc-primitive, so rounding the fractional coordinates alone is not the minimum image)"""
    d = np.asarray(d, float); d0 = d - np.round(d)
    cand = d0[..., None, :] + SHIFTS                          # (..., 27, 3)
    k = np.linalg.norm(cand @ C, axis=-1).argmin(-1)
    return np.take_along_axis(cand, k[..., None, None], axis=-2)[..., 0, :]


def fit(a):
    """offset o (fractional) of the ideal sites, site of each atom, distance to it"""
    f = a.get_scaled_positions(wrap=False); C = a.cell[:]
    best = None
    for k in range(len(a)):
        for s in SITES:
            o = f[k] - s
            dc = np.linalg.norm(mic(f[:, None] - (SITES[None] + o), C) @ C, axis=2)
            sc = np.median(dc.min(1))
            if best is None or sc < best[0]: best = (sc, o)
    o = best[1]
    for _ in range(3):
        d = mic(f[:, None] - (SITES[None] + o), C); dc = np.linalg.norm(d @ C, axis=2)
        j = dc.argmin(1); ok = dc.min(1) < 0.5
        o = o + d[np.arange(len(a)), j][ok].mean(0)
    dc = np.linalg.norm(mic(f[:, None] - (SITES[None] + o), C) @ C, axis=2)
    return o, dc.argmin(1), dc.min(1)


def defect_center(a, o, j, r):
    """fractional centre of the defect: vacant sites, atoms on multiply occupied sites, atoms > RHEAL from their site"""
    f = a.get_scaled_positions(wrap=False); occ = np.bincount(j, minlength=16); C = a.cell[:]
    items = [SITES[s] + o for s in np.where(occ == 0)[0]]
    items += [f[k] for k in range(len(a)) if occ[j[k]] > 1 or r[k] > RHEAL]
    items = np.array(items); c = items[0]
    return c + mic(items - c, C).mean(0)                     # periodic mean around the first item


def build(a):
    """128-site cell: each site keeps its original atom(s) only in its periodic image nearest the defect centre;
    its 7 other images are healed (empty -> Si at the site; multiply occupied or > RHEAL off -> one Si at the site;
    otherwise the original thermal displacement), all Si. Returns atoms (X last) and site labels for the check."""
    o, j, r = fit(a)
    C = a.cell[:]; f = a.get_scaled_positions(wrap=False); c = defect_center(a, o, j, r)
    occ = np.bincount(j, minlength=16)
    # sites in the first shell (<= RNN) of a vacant or multiply occupied site: healed images go exactly on the site
    # (e.g. the migrating atom 0.5 A towards the vacancy would otherwise sit 1.7 A from the refilled vacancy)
    dsite = np.linalg.norm(mic((SITES[:, None] - SITES[None]), C) @ C, axis=2)
    bad = np.where(occ != 1)[0]
    near = (dsite[:, bad] < RNN).any(1) if len(bad) else np.zeros(16, bool)
    pos, num = [], []
    for s in range(16):
        site = SITES[s] + o
        home = c + mic(site - c, C)                               # the site's image nearest the defect
        on = np.where(j == s)[0]
        for k in on:                                           # original atoms, image n = 0
            pos.append(home + mic(f[k] - site, C)); num.append(a.numbers[k])
        k = on[np.argmin(r[on])] if len(on) else None
        heal = home if (k is None or len(on) > 1 or r[k] > RHEAL or near[s]) else home + mic(f[k] - site, C)
        for n in list(np.ndindex(2, 2, 2))[1:]:
            pos.append(heal + np.array(n)); num.append(14)
    big = Atoms(num, scaled_positions=np.array(pos) / 2, cell=2 * C, pbc=True)   # fractional of the big cell
    big.wrap()
    isX = big.numbers != 14
    big = big[list(np.where(~isX)[0]) + list(np.where(isX)[0])]          # X last, as in make_128.py
    small_vac = sorted(np.where(occ == 0)[0]); small_int = sorted(np.where(occ > 1)[0])
    return big, o, small_vac, small_int


def ws_check(big, o, small_vac, small_int):
    """OVITO Wigner-Seitz analysis against the ideal 128-site lattice. One defect copy = the vacant and multiply
    occupied sites of the 128-site cell are exactly those of the small frame, each in one image only."""
    from ovito.io.ase import ase_to_ovito
    from ovito.pipeline import StaticSource, Pipeline
    from ovito.modifiers import WignerSeitzAnalysisModifier
    C = big.cell[:] / 2
    lab = [s for n in np.ndindex(2, 2, 2) for s in range(16)]            # small-cell site of each reference site
    ref_f = np.array([(SITES[s] + o + np.array(n)) for n in np.ndindex(2, 2, 2) for s in range(16)])
    ref = Atoms('Si128', positions=ref_f @ C, cell=big.cell[:], pbc=True); ref.wrap()
    pipe = Pipeline(source=StaticSource(data=ase_to_ovito(big)))
    ws = WignerSeitzAnalysisModifier(per_type_occupancies=False, output_displaced=False)
    ws.reference = StaticSource(data=ase_to_ovito(ref))
    pipe.modifiers.append(ws)
    d = pipe.compute()
    occ = np.asarray(d.particles['Occupancy'])          # per reference site (output_displaced=False)
    vac = sorted(lab[s] for s in np.where(occ == 0)[0]); itl = sorted(lab[s] for s in np.where(occ > 1)[0])
    dd = neighbor_list('d', big, 2.5)
    return vac == list(small_vac) and itl == list(small_int), vac, itl, dd.min()


if __name__ == '__main__':
    db = {X: read(f'{X}/db.xyz', ':849') for X in Z}
    xr = read('X_removed/db.xyz', ':849')
    idx = [i for i, a in enumerate(db['Bi']) if len(a) in (14, 15, 17)]
    for X in Z: os.makedirs(f'{X}_128', exist_ok=True)
    out = {X: [] for X in Z}; out_si = []; bad = []
    for i in idx:
        a = db['Bi'][i].copy()
        for X in ('P', 'Sb'):                                  # same geometry for all species
            assert np.allclose(db[X][i].positions, a.positions, atol=1e-4)
        big, o, svac, sint = build(a)
        one, vac, itl, dmin = ws_check(big, o, svac, sint)
        dsmall = neighbor_list('d', a, 2.5).min()
        ok = one and dmin >= min(dsmall, DMIN) - 1e-3       # no pair shorter than in the small frame or DMIN
        print(f'{i:4d} {a.info["config_type"]:18s} {len(a):2d} -> {len(big):3d}  vac sites {vac} (small {list(svac)})'
              f'  int sites {itl} (small {list(sint)})  dmin {dmin:.2f} (small {dsmall:.2f})  {"OK" if ok else "FAIL"}',
              flush=True)
        if not ok: bad.append(i); continue
        for X in Z:
            b = big.copy(); b.numbers[b.numbers == 83] = Z[X]
            b.info = {'config_type': db[X][i].info['config_type'], 'db_index': i}
            out[X].append(b)
        s = big[big.numbers == 14]; s.info = {'config_type': xr[i].info.get('config_type'), 'db_index': i}
        out_si.append(s)
    for X in Z: write(f'{X}_128/db_128_def_input.xyz', out[X], format='extxyz')
    write('X_removed_128/db_def_input.xyz', out_si, format='extxyz')
    print(f'{len(out_si)} frames written, {len(bad)} failed: {bad}')
