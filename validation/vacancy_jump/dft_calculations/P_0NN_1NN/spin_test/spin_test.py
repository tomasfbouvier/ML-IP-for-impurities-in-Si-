# Spin-polarisation test of the P 0NN->1NN barrier: single points (no relaxation) on the converged CI-NEB band
# (../neb_final.xyz), same settings as neb.py (ISYM 0).
# 861 valence electrons (214 Si x 4 + P 5) = odd, so the neutral E-centre is a doublet: ISPIN 2 with the total
# moment fixed to 1 muB (NUPDOWN 1), initial moment on P.
#   min_nospin : image 0, ISPIN 1  (the endpoint energy in neb.out came from the relaxation with symmetry on)
#   min_spin   : image 0, ISPIN 2, NUPDOWN 1
#   sad_spin   : image 3 (climbing image), ISPIN 2, NUPDOWN 1
# The non-spin saddle energy is E(image 3) in neb_final.xyz, computed with these exact settings.
import numpy as np
from ase.io import read
from ase.calculators.vasp import Vasp

params = {'xc': 'pbe', 'pp': 'potpaw_PBE.64', 'encut': 700, 'kspacing': 0.20,
          'ismear': 0, 'sigma': 0.03, 'ediff': 1.0e-06, 'nelmin': 2, 'nelm': 200,
          'lasph': False, 'ncore': 8, 'kpar': 4, 'prec': 'Accurate', 'lcharg': False, 'lwave': False,
          'algo': 'Fast', 'gga': 'PE', 'lreal': False, 'isym': 0}

band = read('neb_final.xyz', ':')
E_sad_nospin = band[3].get_potential_energy()
res = {}
for name, i, spin in (('min_spin', 0, True), ('sad_spin', 3, True), ('min_nospin', 0, False)):
    a = band[i].copy()
    p = dict(params, ispin=2, nupdown=1) if spin else dict(params, ispin=1)
    if spin:
        m = np.zeros(len(a)); m[a.numbers == 15] = 1.0
        a.set_initial_magnetic_moments(m)
    a.calc = Vasp(directory=name, **p)
    e = a.get_potential_energy()
    mag = a.calc.get_magnetic_moment() if spin else 0.0
    res[name] = e
    with open('spin_test.out', 'a') as f:
        print(f'{name:11s} image {i}  E = {e:.8f} eV  total moment {mag:.3f}', file=f, flush=True)

with open('spin_test.out', 'a') as f:
    print(f'sad_nospin  image 3  E = {E_sad_nospin:.8f} eV  (from neb_final.xyz)', file=f)
    print(f'# barrier non-spin (min ISYM 0)  {E_sad_nospin - res["min_nospin"]:.4f} eV', file=f)
    print(f'# barrier spin (doublet)         {res["sad_spin"] - res["min_spin"]:.4f} eV', file=f)
    print(f'# spin stabilisation: min {res["min_spin"] - res["min_nospin"]:.4f} eV, '
          f'saddle {res["sad_spin"] - E_sad_nospin:.4f} eV', file=f)
