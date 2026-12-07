# DFT vacancy-jump barriers (VASP via ASE)

One subdirectory per species and jump, `<X>_<from>_<to>` (e.g. `P_0NN_1NN`), same layout in each:

- `neb.py`, `run_neb.sh`: the ASE CI-NEB script and its Roihu job (`python neb.py relax 0NN`, `python neb.py neb`).
  5 images, improved-tangent NEB, FIRE: stage 1 plain NEB to fmax 0.1 eV/A, stage 2 climbing image to 0.05.
- `0NN.xyz`, `1NN.xyz`: starting endpoints; `*_relaxed.xyz`: DFT-relaxed endpoints (fixed cell).
- `neb1.traj/.log`, `neb2.traj/.log`: FIRE trajectories of the two stages; `neb_final.xyz`: final band with energies.
- `neb.out`: image, energy, energy relative to the initial state, and the barrier.
- `vasp_inputs/`: INCAR of the NEB images and endpoint relaxations, IBZKPT of the NEB.

VASP settings: PBE, ENCUT 700 eV, KSPACING 0.2, ISMEAR 0 / SIGMA 0.03, EDIFF 1e-6, ISYM 0 (symmetry off: with
symmetry on, images that become nearly symmetric crash in RHOSYG). Cell: 3x3x3 cubic, a = 5.471 A, 215 atoms
(214 Si + X, one vacancy).

## Results

| jump | barrier (eV) | job | notes |
|---|---|---|---|
| P 0NN -> 1NN | 1.274 | 3671905 + 3716222 | symmetric profile 0, 0.185, 0.744, 1.274, 0.744, 0.185, 0; CI fmax 0.043 |

`P_0NN_1NN/neb1.*.bak_3671905`: stage-1 trajectory of the first run, which crashed at step 11 (RHOSYG, ISYM on);
3716222 restarted from its step-10 band with ISYM 0.
