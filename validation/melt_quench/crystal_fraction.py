# Diamond-like fraction vs temperature along a melt-quench run (OVITO "Identify diamond structure").
# usage: python crystal_fraction.py <run_dir> [<run_dir> ...]   (each dir has traj.dump + log.lammps)
# Writes <run_dir>/crystal_fraction.dat: step, T (thermo), fraction cubic+hex diamond (incl. 1st/2nd neighbours).
import sys, numpy as np
from ovito.io import import_file
from ovito.modifiers import IdentifyDiamondModifier

def thermo(log):
    T = {}
    for l in open(log):
        w = l.split()
        if len(w) == 7:
            try: T[int(w[0])] = float(w[1])
            except ValueError: pass
    return T

for d in sys.argv[1:]:
    T = thermo(f'{d}/log.lammps')
    p = import_file(f'{d}/traj.dump'); p.modifiers.append(IdentifyDiamondModifier())
    rows = []
    for f in range(p.source.num_frames):
        data = p.compute(f); s = data.attributes['Timestep']
        n = data.particles.count; a = data.attributes
        cub = sum(a[f'IdentifyDiamond.counts.{k}'] for k in ('CUBIC_DIAMOND', 'CUBIC_DIAMOND_FIRST_NEIGHBOR', 'CUBIC_DIAMOND_SECOND_NEIGHBOR'))
        hexa = sum(a[f'IdentifyDiamond.counts.{k}'] for k in ('HEX_DIAMOND', 'HEX_DIAMOND_FIRST_NEIGHBOR', 'HEX_DIAMOND_SECOND_NEIGHBOR'))
        rows.append((s, T.get(s, np.nan), cub / n, hexa / n))
    rows = np.array(rows)
    np.savetxt(f'{d}/crystal_fraction.dat', rows, fmt='%8d %9.1f %7.4f %7.4f', header='step T_K f_cubic f_hex')
    print(f'== {d} ({n} atoms)')
    for s, t, c, h in rows:
        if s % 5000 == 0 or s >= rows[-1, 0]: print(f'{int(s):7d} {t:8.0f} K  cubic {c:6.3f}  hex {h:6.3f}')
