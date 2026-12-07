# DFT relaxation (fixed cell) of one P interstitial configuration, 217 atoms, cubic a = 5.471 A.
#   python3 relax.py <name> [--qn]   name = Psubs_hex | P_dumbbell | P_hex | P_dumbbell_s44 (input <name>.xyz, P last)
#   default: VASP conjugate gradient (IBRION 2). --qn: quasi-Newton RMM-DIIS (IBRION 1, POTIM 0.2), for restarts
#   close to the minimum.
# Restartable: if relax_<name>/CONTCAR exists, start from it (atom order is unchanged because P is already last).
# CAUTION: relax_P_dumbbell/CONTCAR is the blown-up geometry of 3667629 (the CG line search threw P 7 A at steps 45-56).
#   Its restart is P_dumbbell_s44.xyz = XDATCAR ionic step 44 (E0 -1174.1494), run with --qn in relax_P_dumbbell_s44/.
# ISYM 0 since 12-07: with symmetry on (3667629), VASP symmetrises the forces and a relaxation cannot leave a
#   symmetric configuration, so P_hex (R-3m) and Psubs_hex (R3m) from 3667629 may be saddles, not minima.
# Settings: same as the DFT NEB (validation_ab_initio_md/neb_P_0NN_1NN/neb.py); the ENCUT x KSPACING test
# (validation/dft_convergence_P_subs) supports ENCUT 700, KSPACING 0.20 (= 2x2x2 here). PBE.64, ISPIN 1, LASPH F.
import os, sys
import numpy as np
from ase.io import read, write
from ase.calculators.vasp import Vasp

name = sys.argv[1]
opt = dict(ibrion=1, potim=0.2) if '--qn' in sys.argv else dict(ibrion=2)
d = f'relax_{name}'
a = read(f'{name}.xyz')
if os.path.exists(f'{d}/CONTCAR') and os.path.getsize(f'{d}/CONTCAR') > 0:
    a.positions = read(f'{d}/CONTCAR', format='vasp').positions
    print(name, 'restart from CONTCAR', flush=True)
a.calc = Vasp(directory=d, xc='pbe', pp='potpaw_PBE.64', encut=700, kspacing=0.20, ismear=0, sigma=0.03,
              ediff=1.0e-6, nelmin=2, nelm=150, ispin=1, lasph=False, prec='Accurate', algo='Fast', lreal=False,
              ncore=8, kpar=4, lcharg=False, lwave=False, isif=2, nsw=300, ediffg=-0.01, isym=0, **opt)
E = a.get_potential_energy()               # ASE updates a.positions from CONTCAR after the run
write(f'{name}_relaxed.xyz', a, format='extxyz')
print(name, 'E =', E, 'max F =', np.abs(a.get_forces()).max(), flush=True)
