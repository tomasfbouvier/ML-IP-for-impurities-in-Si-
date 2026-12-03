"""TDE along one direction, repeated over several PKAs.

Usage: python3 run_tde.py dx dy dz [n_atoms]   (n_atoms = 4 by default)

The direction refers to the reference sublattice, defined as the one whose four bonds
have prod(b_x b_y b_z) < 0, i.e. bonds along -[111], -[1-1-1], -[-11-1], -[-1-11]
(the sublattice of the old PKAs 2611, 1452, 671, 3505). There [-1-1-1] points at a
nearest neighbour and [111] into the open channel. A PKA on the other sublattice is
equivalent by inversion, so it is shot along -d.

All runs are appended to results_tde_sites.txt; the maximum TDE is printed.
"""
import sys
import os
import subprocess
import numpy as np
from ovito.io import import_file
from ovito.data import CutoffNeighborFinder
from ovito.modifiers import IdentifyDiamondModifier, ExpressionSelectionModifier, DeleteSelectedModifier

BATCHES = [6, 16]  # E0 of each batch of 10 energies (E0 .. E0+9 eV); the next batch runs only if no defect
NO_DEFECT = 60     # returned when no energy produced a defect


def pick_pkas(n):
    """n atoms closest to the box centre, with their sublattice sign (+1 reference, -1 other)."""
    data = import_file('start.lammps').compute()
    cell = np.array(data.cell[...])
    centre = cell[:, 3] + cell[:, :3].sum(axis=1) / 2
    pos = np.array(data.particles.positions[...])
    idx = np.argsort(np.linalg.norm(pos - centre, axis=1))[:n]
    finder = CutoffNeighborFinder(2.8, data)
    pkas = []
    for i in idx:
        s = sum(np.sign(np.prod(nb.delta)) for nb in finder.find(i))
        assert abs(s) == 4, f"atom {data.particles.identifiers[i]} is not a clean diamond site"
        pkas.append((int(data.particles.identifiers[i]), -int(np.sign(s))))
    return pkas


def simulate(direction, pka, E0):
    subprocess.run("rm -f end.* log* screen*", shell=True)
    with open('lammps.stdout', 'w') as f:
        subprocess.run(f"srun lmp_g++_openmpi -partition 10x38 -in shoot_recoil.lammps -var dx {direction[0]} -var dy {direction[1]} -var dz {direction[2]} -var PKA {pka} -var E0 {E0}", shell=True, stdout=f, stderr=f)

    pipeline = import_file("end.*", multiple_frames=True)
    pipeline.modifiers.append(IdentifyDiamondModifier())
    pipeline.modifiers.append(ExpressionSelectionModifier(expression='StructureType == 1'))
    pipeline.modifiers.append(DeleteSelectedModifier())

    energies = []
    for frame in range(pipeline.source.num_frames):
        data = pipeline.compute(frame)
        if data.particles.count > 0:
            energies.append(int(os.path.basename(data.attributes['SourceFile']).split('.')[-1]))
    return min(energies) if energies else NO_DEFECT


if __name__ == "__main__":
    direction = np.array([float(v) for v in sys.argv[1:4]])
    direction /= np.linalg.norm(direction)
    n_atoms = int(sys.argv[4]) if len(sys.argv) > 4 else 4

    tdes = []
    for pka, site in pick_pkas(n_atoms):
        shot = site * direction
        for E0 in BATCHES:
            tde = simulate(shot, pka, E0)
            if tde != NO_DEFECT:
                break
        tdes.append(tde)
        with open('results_tde_sites.txt', 'a') as f:
            f.write("{:.4f} {:.4f} {:.4f} {} {:+d} {:.4f} {:.4f} {:.4f} {}\n".format(*direction, pka, site, *shot, tde))

    print("TDE in direction {} is {} eV (max over {} atoms: {})".format(direction, max(tdes), len(tdes), tdes), flush=True)
    subprocess.run("rm -rf log* screen* end*", shell=True)
