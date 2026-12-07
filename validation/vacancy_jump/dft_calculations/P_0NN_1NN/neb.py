# DFT CI-NEB for the P-vacancy exchange 0NN -> 1NN (215 atoms, cubic 3x3x3 cell a = 5.471 A).
#   python neb.py relax 0NN    relax an endpoint at fixed cell (VASP IBRION=2) -> 0NN_relaxed.xyz
#   python neb.py neb          5-image NEB between the relaxed endpoints: stage 1 plain NEB to fmax 0.1,
#                              stage 2 climbing image to fmax 0.05. Restarts from neb1/neb2.traj if present.
#   python neb.py neb --test   cheap settings, 1 image, potential-relaxed endpoints (not computed), 1 step:
#                              checks the pipeline only.
import sys, os
import numpy as np
from ase.io import read, write
from ase.calculators.vasp import Vasp
from ase.optimize import FIRE
try:
    from ase.mep import NEB
except ImportError:
    from ase.neb import NEB

test = '--test' in sys.argv
params = {'xc': 'pbe', 'pp': 'potpaw_PBE.64', 'encut': 700, 'kspacing': 0.20,   # 2x2x2 in this cell
          'ismear': 0, 'sigma': 0.03, 'ediff': 1.0e-06, 'nelmin': 2, 'nelm': 150, 'ispin': 1,
          'lasph': False, 'ncore': 8, 'kpar': 4, 'prec': 'Accurate', 'lcharg': False,
          'algo': 'Fast', 'gga': 'PE', 'lreal': False,
          'isym': 0}   # no symmetry: 3671905 died in RHOSYG when image4 became nearly symmetric (k-points 6 -> 4)
if test:
    params.update(encut=300, kspacing=0.5, ediff=1.0e-04, kpar=1)                # Gamma only
NIMG = 1 if test else 5

if sys.argv[1] == 'relax':
    name = sys.argv[2]
    a = read(f'{name}.xyz')
    a.calc = Vasp(directory=f'relax_{name}', ibrion=2, isif=2, nsw=300, ediffg=-0.01, lwave=False, **params)
    a.get_potential_energy()
    r = read(f'relax_{name}/vasprun.xml', -1)        # final ionic step, with its energy and forces
    write(f'{name}_relaxed.xyz', r, format='extxyz')
    print(name, 'E =', r.get_potential_energy(), 'max F =', np.abs(r.get_forces()).max())

elif sys.argv[1] == 'neb':
    tag = 'test_' if test else ''
    ends = ('0NN.xyz', '1NN.xyz') if test else ('0NN_relaxed.xyz', '1NN_relaxed.xyz')
    initial, final = read(ends[0]), read(ends[1])
    if test:   # NEB needs endpoint energies; placeholders are enough to check the pipeline
        from ase.calculators.singlepoint import SinglePointCalculator
        for e in (initial, final):
            e.calc = SinglePointCalculator(e, energy=0.0, forces=np.zeros((len(e), 3)))
    stage = 2 if os.path.exists(f'{tag}neb2.traj') else 1
    if os.path.exists(f'{tag}neb{stage}.traj'):
        images = read(f'{tag}neb{stage}.traj', f'-{NIMG + 2}:')
        images[0], images[-1] = initial, final
        print('restart from', f'{tag}neb{stage}.traj')
    else:
        images = [initial] + [initial.copy() for _ in range(NIMG)] + [final]
    for i, im in enumerate(images[1:-1], 1):
        im.calc = Vasp(directory=f'{tag}image{i}', lwave=True, **params)   # WAVECAR reused between steps
    for st in (1, 2):
        if st < stage:
            continue
        neb = NEB(images, climb=(st == 2), method='improvedtangent')
        if st == 1 and not os.path.exists(f'{tag}neb1.traj'):
            neb.interpolate('idpp', mic=True)
        FIRE(neb, trajectory=f'{tag}neb{st}.traj', logfile=f'{tag}neb{st}.log').run(
            fmax=0.1 if st == 1 else 0.05, steps=1 if test else 10000)
        if test:
            break
    write(f'{tag}neb_final.xyz', images, format='extxyz')
    if test:
        print('test ok: image energies', [im.get_potential_energy() for im in images[1:-1]])
        sys.exit()
    E = np.array([im.get_potential_energy() for im in images])
    with open(f'{tag}neb.out', 'w') as f:
        for i, e in enumerate(E):
            print(i, e, e - E[0], file=f)
        print('# barrier', E.max() - E[0], 'eV', file=f)
