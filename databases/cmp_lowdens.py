# Compare spin runs <db>/<outdir>/OUTCAR-<i> (frame i of db_lowdens.xyz) with the old
# values in <db>/db.xyz at db_index. Usage: python3 cmp_lowdens.py <db> <outdir>
import ase.io, numpy as np, os, re, sys

def old_EF(a):  # some db.xyz frames (isolated atoms) have no calculator attached
    if a.calc: return a.calc.results['energy'], a.calc.results['forces']
    return float(a.info.get('energy', a.info.get('Energy'))), a.arrays.get('force', a.arrays.get('forces'))
d, outdir = sys.argv[1], sys.argv[2]
low = ase.io.read(f'{d}/db_lowdens.xyz', ':'); db = ase.io.read(f'{d}/db.xyz', ':')
idx = sorted(int(f[7:]) for f in os.listdir(f'{d}/{outdir}') if re.fullmatch(r'OUTCAR-\d+', f))
print(f"{'i':>3} {'db_i':>5} {'config':<14} {'r (A)':>6} {'E_old':>10} {'E_new':>10} {'dE (eV)':>9} {'mag':>6} {'maxF_old':>8} {'maxF_new':>8} conv")
for i in idx:
    f = f'{d}/{outdir}/OUTCAR-{i}'; txt = open(f).read()
    n = ase.io.read(f); l = low[i]; o = db[l.info['db_index']]
    ok = n.get_chemical_symbols() == l.get_chemical_symbols() and np.allclose(n.positions, l.positions, atol=1e-4)
    if not ok: print(i, 'STRUCTURE MISMATCH'); continue
    En = n.get_potential_energy(force_consistent=True); Eo, Fo = old_EF(o)
    mag = float(re.findall(r'number of electron\s+\S+\s+magnetization\s+(\S+)', txt)[-1])
    conv = 'ok' if 'aborting loop because EDIFF' in txt else 'NOT CONVERGED'
    r = f"{n.get_distance(0, 1):.2f}" if len(n) == 2 else '-'
    print(f"{i:>3} {l.info['db_index']:>5} {l.info['config_type']:<14} {r:>6} {Eo:>10.4f} {En:>10.4f} {En-Eo:>+9.4f} {mag:>6.2f} "
          f"{np.abs(Fo).max():>8.3f} {np.abs(n.get_forces()).max():>8.3f} {conv}")
