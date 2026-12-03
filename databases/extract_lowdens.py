# Write frames of <db>/db.xyz with density < 0.01 atoms/A^3 to <db>/db_lowdens.xyz,
# in a 20x20x20 A cubic cell with the atoms centred, storing the original frame index
# as db_index. Old energies/forces/virials are dropped (they belong to the old cell).
# Empty (0-atom) frames are skipped.
import ase.io, sys
from ase import Atoms
from collections import Counter
L = 20.0
for d in sys.argv[1:]:
    out = []
    for i, a in enumerate(ase.io.read(f'{d}/db.xyz', ':')):
        if len(a) > 0 and len(a) / a.get_volume() < 0.01:
            b = Atoms(a.get_chemical_symbols(), positions=a.positions, cell=[L, L, L], pbc=True)
            b.center()
            b.info = {'config_type': a.info.get('config_type'), 'db_index': i}
            out.append(b)
    ase.io.write(f'{d}/db_lowdens.xyz', out, format='extxyz')
    print(d, len(out), dict(Counter(a.info['config_type'] for a in out)))
