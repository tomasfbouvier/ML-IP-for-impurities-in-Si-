# 16-atom frames of X/db.xyz (X_subs 211-290, X_vac 11, 16; same geometry for X = P, Sb, Bi) -> 2x2x2 repeats with one X:
#   X_128/db_128_input.xyz      XSi127: 127 Si (the 7 other X copies -> Si) then X last
#   X_removed_128/db_127_input.xyz  Si127: the same 127 Si, same order (X removed; shared by P, Sb, Bi)
# info['db_index'] = index of the 16-atom frame in db.xyz; config_type kept.
import os, numpy as np
from ase.io import read, write
import sys
X = sys.argv[1] if len(sys.argv) > 1 else 'P'   # P, Sb or Bi
Z = {'P': 15, 'Sb': 51, 'Bi': 83}[X]
db = read(f'{X}/db.xyz', ':')
idx = [i for i, a in enumerate(db) if len(a) == 16]
os.makedirs(f'{X}_128', exist_ok=True); os.makedirs('X_removed_128', exist_ok=True)
withP, noP = [], []
for i in idx:
    a = db[i].copy(); a.calc = None
    for k in ('Energy', 'energy', 'virial'): a.info.pop(k, None)
    for k in list(a.arrays): 
        if k not in ('numbers', 'positions'): del a.arrays[k]
    assert (a.numbers == Z).sum() == 1
    b = a.repeat((2, 2, 2))
    isP = np.where(b.numbers == Z)[0]
    b.numbers[isP] = 14                       # all P copies -> Si
    p = isP[0]                                # keep the copy in the original cell as P
    order = [j for j in range(len(b)) if j != p] + [p]
    b = b[order]; b.numbers[-1] = Z
    b.info = {'config_type': a.info['config_type'], 'db_index': i}
    withP.append(b)
    s = b[:-1].copy(); s.info = dict(b.info); noP.append(s)
write(f'{X}_128/db_128_input.xyz', withP, format='extxyz')
write('X_removed_128/db_127_input.xyz', noP, format='extxyz')
print(len(withP), withP[0].get_chemical_formula(), noP[0].get_chemical_formula(), idx[:3], idx[-1])
