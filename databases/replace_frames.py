# Replace frames of <db>/db.xyz in place with spin-polarised VASP results, keeping the db.xyz format.
# Usage: python3 replace_frames.py <db> <db_index>:<OUTCAR path> [...]
import ase.io, numpy as np, sys
d = sys.argv[1]
repl = {int(s.split(':')[0]): s.split(':', 1)[1] for s in sys.argv[2:]}
L = open(f'{d}/db.xyz').read().split('\n')
out, i, k = [], 0, 0
while i < len(L) and L[i].strip():
    n = int(L[i]); frame = L[i:i + n + 2]
    if k in repl:
        a = ase.io.read(repl[k])
        old_sym = [l.split()[0] for l in frame[2:]]
        assert old_sym == a.get_chemical_symbols(), (k, old_sym)
        ct = frame[1].split('config_type=')[1].split()[0]
        E = a.get_potential_energy(force_consistent=True)
        F = a.get_forces(); vir = (-a.get_stress(voigt=False) * a.get_volume()).flatten()
        c = ' '.join(str(x) for x in a.cell.flatten())
        hdr = (f'Lattice="{c}" Properties=species:S:1:pos:R:3:force:R:3:Z:I:1 pbc="T T T" '
               f'config_type={ct} Energy={E} virial="{" ".join(str(v) for v in vir)}"')
        frame = [str(n), hdr] + [f'{s.symbol} {p[0]} {p[1]} {p[2]} {f[0]} {f[1]} {f[2]} {s.number}'
                                 for s, p, f in zip(a, a.positions, F)]
        print(f'{d} frame {k}: {ct} {a.get_chemical_formula()}  E -> {E}')
    out += frame; i += n + 2; k += 1
out += L[i:]
open(f'{d}/db.xyz', 'w').write('\n'.join(out))
