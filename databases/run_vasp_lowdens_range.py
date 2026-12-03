#!/usr/bin/env python3
# Spin-polarised VASP for the low-density frames (isolated atoms, dimers) in db_lowdens.xyz.
# Every allowed total moment M (NUPDOWN) is computed and the lowest-energy one is kept, so the
# result does not depend on where the SCF happens to land (e.g. P2 singlet vs high-spin, SiP doublet).
# M runs over 0..sum of free-atom moments in steps of 2 (parity of the electron count).
# The starting moments add up to M: the atom with the larger free-atom moment gets it in full,
# the other gets the rest (P2, M=0 -> [3, -3]: broken-symmetry singlet).
import numpy as np
import ase.io
import shutil
import os
import sys
from ase.calculators.vasp import Vasp
from run_vasp_db_loop import write_quip_xyz

FREE_ATOM_MOMENT = {'Si': 2, 'P': 3, 'Sb': 3, 'Bi': 3}   # PBE ground state, in mu_B

params = {'xc': 'pbe', 'pp': 'potpaw_PBE.64',  # same POTCAR set as the existing database
          'encut': 900, 'kpts': (1, 1, 1), 'gamma': True,
          'ismear': 0, 'sigma': 0.03, 'ediff': 1.0e-06, 'nelmin': 2, 'nelm': 150,
          'lasph': False, 'ispin': 2, 'isym': 0, 'lorbit': 10,
          'ncore': 64,   # = number of MPI ranks (single k-point: all parallelism on the FFT)
          'kpar': 1, 'prec': 'Accurate', 'lwave': False, 'algo': 'Fast', 'gga': 'PE', 'lreal': False}

xyz_in = 'db_lowdens.xyz'
index, end_index = int(sys.argv[1]), int(sys.argv[2])   # frame range, so jobs can run in parallel
out_xyz = f'db_lowdens_spin_{index}.xyz'
vasp_save = 'out_vasp_lowdens'
outdir = f'vasp_{index}'

os.makedirs(vasp_save, exist_ok=True)
log = open('lowdens.out', 'a')
calc = Vasp(directory=outdir, **params)
frames = ase.io.read(xyz_in, ':')

for i in range(index, min(end_index + 1, len(frames))):
    atoms = frames[i]
    mom = np.array([FREE_ATOM_MOMENT[s] for s in atoms.get_chemical_symbols()])
    big = int(np.argmax(mom))
    best = None
    for M in range(int(mom.sum()) % 2, int(mom.sum()) + 1, 2):
        m = np.zeros(len(atoms))
        m[big] = mom[big]
        if len(atoms) > 1:
            m[1 - big] = M - mom[big]
        else:
            m[0] = M
        a = atoms.copy()
        a.set_initial_magnetic_moments(m)
        calc.set(nupdown=M)
        a.calc = calc
        try:
            e = a.get_potential_energy(force_consistent=True)
            conv = 'aborting loop because EDIFF is reached' in open(f'{outdir}/OUTCAR').read()
        except Exception:
            e, conv = np.nan, False
        print(f'{i:<5} M={M} start={list(m)} E={e} converged={conv}', file=log, flush=True)
        for f in ('OUTCAR', 'INCAR', 'vasp.out'):
            if os.path.exists(f'{outdir}/{f}'):
                shutil.copyfile(f'{outdir}/{f}', f'{vasp_save}/{f}-{i}-M{M}')
        if conv and (best is None or e < best[0]):
            best = (e, M, a.get_forces(), -a.get_stress(voigt=False) * a.get_volume())
            for f in ('OUTCAR', 'INCAR', 'CONTCAR', 'vasprun.xml', 'vasp.out'):
                shutil.copyfile(f'{outdir}/{f}', f'{vasp_save}/{f}-{i}')
    if best is None:
        print(f'{i:<5} # no converged spin state', file=log, flush=True)
        continue
    print(f'{i:<5} BEST M={best[1]} E={best[0]} db_index={atoms.info["db_index"]}', file=log, flush=True)
    write_quip_xyz(out_xyz, atoms, best[0], best[2], best[3], writemode='a',
                   config_type=f'{atoms.info["config_type"]} db_index={atoms.info["db_index"]} nupdown={best[1]}')
