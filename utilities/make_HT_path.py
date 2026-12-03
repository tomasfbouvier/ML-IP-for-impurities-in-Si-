#!/usr/bin/env python3
"""Training structures for a Si interstitial next to a substitutional impurity, H site -> T-adjacent.

Frames along the (wrong) relaxation path of the potential, plus rattled copies of the H start, so
the 3b descriptors X-Si-Si (X-Si 2.4 A, X-Si_i 2.6-3.1 A, ~73 deg) get DFT data.
Writes <out>.xyz (with X) and <out>_removed.xyz (X deleted, same order) for the X_removed subtraction.

Usage: python make_HT_path.py start.data relax.lammpstrj X out [--npath 6 --nrattle 6 --sigma 0.05]
"""
import argparse
import numpy as np
from ase.io import read, write

ap = argparse.ArgumentParser()
ap.add_argument('start')            # LAMMPS data file of the H configuration (type 2 = X)
ap.add_argument('traj')             # LAMMPS dump of its relaxation with the potential
ap.add_argument('X')
ap.add_argument('out')
ap.add_argument('--npath', type=int, default=6)
ap.add_argument('--nrattle', type=int, default=6)
ap.add_argument('--sigma', type=float, default=0.05)
args = ap.parse_args()


def symbols(a, types):
    a.set_chemical_symbols([args.X if t == 2 else 'Si' for t in types])
    a.calc = None
    return a


start = read(args.start, format='lammps-data', atom_style='atomic')   # Z guessed from the masses
start = symbols(start, np.where(start.numbers == 14, 1, 2))
traj = [symbols(a, a.arrays.get('type', a.numbers)) for a in read(args.traj, ':', format='lammps-dump-text')]

# path frames evenly spaced in the X - Si_i distance (Si_i = the extra Si, last Si index)
iX = [s.symbol for s in start].index(args.X)
iI = max(i for i, s in enumerate(start) if s.symbol == 'Si')
d = np.array([a.get_distance(iX, iI, mic=True) for a in traj])
targets = np.linspace(d[0], d[-1], args.npath)
path = [traj[int(np.argmin(abs(d - t)))] for t in targets]

rng = np.random.default_rng(0)
rattled = []
for _ in range(args.nrattle):
    a = start.copy()
    a.positions += rng.normal(0, args.sigma, a.positions.shape)
    rattled.append(a)

frames = path + rattled
for a in frames:
    a.info = {'config_type': f'{args.X}_int_HT'}
    a.arrays.pop('type', None)
    a.pbc = True
write(f'{args.out}.xyz', frames, format='extxyz')
write(f'{args.out}_removed.xyz', [a[[s.symbol == 'Si' for s in a]] for a in frames], format='extxyz')
print(f'{len(path)} path frames (X-Si_i = {", ".join(f"{a.get_distance(iX, iI, mic=True):.2f}" for a in path)} A) '
      f'+ {len(rattled)} rattled H -> {args.out}.xyz, {args.out}_removed.xyz')
