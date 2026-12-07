# validation/ — context for Claude sessions

Validation tests of the Si + impurity (X = P, Sb, Bi) interatomic potentials. Each subdirectory is
one test, run with LAMMPS; figures are assembled in Inkscape (SVG) and exported to PDF for the paper.

## Potential setup (shared by all tests)

- Pure Si: NEP model `../../Si/nep.txt` (single shared copy in the repo-root `Si/`, md5 4dcfc9c7…, since
  2026-12-02). All LAMMPS inputs (`in.*`, `potential.mod`) point there; the per-dir `nep.txt` copies are stale.
- Si + X: `hybrid/overlay` of three parts, files in `../../X/` relative to a test dir:
  ```
  pair_style hybrid/overlay eam/fs tabgap nep
  pair_coeff * * eam/fs ../../${X}/${X}-Si.eam.fs Si ${X}
  pair_coeff * * tabgap ../../${X}/${X}-Si.tabgap Si ${X} no yes
  pair_coeff * * nep ../../Si/nep.txt Si NULL
  ```
  Type 1 = Si, type 2 = X. NEP acts only on Si (`NULL` for X); eam/fs + tabgap carry Si–X and X–X.
- Si–Si in eam/fs + tabgap is exactly zero (checked 2026-11-17: pure-Si energies identical with
  bare NEP and with the hybrid using P, Sb or Bi files). So a pure-Si run with bare
  `pair_style nep` is equivalent to the hybrid.
- `../X/` holds only the current potential files (the `*_old/_new/_good/_newest` variants were removed 2026-12-03; the eam.fs variants are in git history, the .tabgap ones were never tracked and are gone).
- Usual pattern: input takes `-var X P|Sb|Bi|Si`, e.g. `lmp -in in.displace -var X Sb -var dir 1`.

## NEP file format / LAMMPS build (important)

- `lmp` = `~/.local/bin/lmp`, rebuilt 2026-11-10 with current NEP_CPU (`~/NEP_CPU`, build recipe
  `~/cmake_compile_lammps.sh`). It reads only the new header `nep 1 Si` / `format_version 1`.
  Old `nep4_zbl 1 Si` files fail with "expected first line: nep <num_types> <elements...>".
  Converter: GPUMD `nep_model_converter.py` (a copy is in `~/Downloads`).
- History (superseded 2026-12-02 by `Si/nep.txt`): 2026-11-17 the new-format `nep.txt` (md5 65f69501…) was in displaced_atom, defect_energies,
  vacancy_jump, interstitial_jump. Still OLD format (md5 914f0a4e…): dimer, reconstruction,
  test_smoothness, weird_test1/2, displaced_atom_delete, defect_energies/small_defects_for_dft.
- The new NEP is not identical to the old one (e.g. displaced-atom ΔE peaks shift by a few eV),
  so results computed before 2026-11-17 are not directly comparable to new ones.

## DFT reference data

- `X_hard.xyz` (extxyz, `force` array): our own hard-pseudopotential DFT for Si + X.
- Pure-Si DFT (hard and soft PAW) comes from Hamedani et al. 2021, `displaced_atom/Ham21preprint.pdf`
  (Fig. 2: isolated Si–Si dimer; Fig. 4: displaced atom in bulk Si). Figures are raster images, so data
  must be digitized (see `displaced_atom/Si_DFT_Ham21/`).
- Plot conventions (colours, markers, PRL sizes): see `../CLAUDE.md`.

## displaced_atom/

- Atom 1 (at the origin) of the 64-atom diamond cell (`Sb_subs.data` = impurity on atom 1, `dia.data`
  = pure Si, same positions) is placed at d·u, with d from 0 to 8.25 Å in 100 points, and no relaxation.
- `dir 1`: u ∝ −[0.8 −0.2 −1.8]; `dir 2`: u ∝ −[2 −1 3]. These are the paths in rows 1 and 2 of Ham21
  Fig. 4 (opposite sign, but the profiles match).
- `X_hard.xyz`: frames 0:40 = dir 1, frames 40: = dir 2 (Sb has only 33 frames for dir 2). The impurity
  index changes after frame 0, so select it by `numbers != 14` per frame.
- Outputs: `energy_{X}_{dir}.dat` (disp, E_pot, |F| on atom 1) and `predict_{X}_{dir}.dump`.
  `energy_{X}.dat`/`predict_{X}.dump` without suffix are older runs (old NEP, dir 2 only).
- Figure (`dimer_displacement.svg`/`.pdf`) is built entirely by `python plot.py`: path images on the left,
  2×2 panels on the right (rows dir 1/2, cols E/F). Layout is fixed in inches (S, PW, PH, GAP_* at the
  top of the figure block) so all panels are identical; edit those to resize. No manual Inkscape step needed.
- Path images `path_{1,2}.png` come from `~/Desktop/ovito-pro-3.14.1-x86_64/bin/ovitos render_paths.py [res]`
  (OVITO's python has no matplotlib; colormap is stored in `path_gradient.png`, plasma[0:0.85], which matches
  the colorbar in plot.py). View is along a lattice direction ⊥ path ([2 −1 1] for dir 1, [1 2 0] for dir 2):
  slab ±2.5 Å, atoms in front of the path plane semi-transparent, displaced atom teal.
- `render_paths.py` also saves OVITO sessions `path_{1,2}.ovito` (pipeline + camera + Tachyon settings) to open in
  OVITO Pro. They have no tripod; add it in the GUI if needed.
- OVITO gotchas (3.14.1): `SliceModifier(slab_width=w)` already keeps only the slab, and `inverse=True` deletes it.
  Python function modifiers are saved to `.ovito` without their code, so use `PythonModifier(script=...)`.
  Headless `ovitos` segfaults in `scene.save()` if a viewport has a `CoordinateTripodOverlay`.
- `dimer_displacement_old.svg` = hand-made Inkscape version before 2026-11-17 (backup).

## interstitial_jump/

- `python run_neb.py`: interstitial path 0NN→1NN→2NN→3NN→4NN (`{state}.data`, type 2 = impurity), relax each
  end point (`in.relax2`), then climbing-image NEB (`in.neb`, 17 images) per step. Results cached in
  `{X}_{a}_{b}.txt` (delete to recompute); X = P, Sb, Bi, Si. Figure `interstitial_barriers.svg/.pdf`
  (PRL single column, style as in `../CLAUDE.md`), DFT (ours, hard) hard-coded in the script.
- Potential is in `potential.mod` (included by both inputs): X = Si → bare NEP on both types, else the hybrid.
- `old_9images/`: earlier results with 9 images. `interstitial_jump.svg` is an older hand-made figure.

## vacancy_jump/

- `dft_calculations/<X>_<from>_<to>/`: DFT (VASP via ASE) CI-NEB barriers, one subdir per species and jump, same layout;
  see `dft_calculations/README.md` (settings, results table). P 0NN->1NN: 1.274 eV (2026-12-06). Old name `dft_neb/`.

## General notes

- Use the OVITO MCP to inspect atomistic output visually.
- Many dirs contain scratch files (`jjj`, `kkk.*`, `min`, `dsad.xyz`, …); don't assume they're current.

## EOS_amorphous/

- qEOS of a-Si after Vazquez & Djurabekova, PRMaterials 5, 065603 (2021) (PDFs in the dir): `in.eos` (+ `setup.mod`, `Si.sw`),
  `lmp -in in.eos -var pot sw|nep -var P 0|1|2 [-var nepfile ...]`. NPT at P: 300 K 20 ps on `amorphous.data` (NEP melt-quench,
  4096 atoms) → heat 300→3500 K at 0.002 K/fs → from the melt restart, cool at 0.02 and at 0.002 K/fs. Roihu: `run_roihu.sh`
  (job 3687184, 2026-12-04; NEP ~1.2 h per pressure on 96 ranks; SW 0 GPa on 2 test nodes: 8.5 min).
- Results in `results/`; figure `plot.py` → `eos_amorphous.{pdf,svg,png}` (PRL single column), with the paper's curves as grey
  reference pixels digitised from the PDFs (`fig2_GAP_pixels.dat`, `figS2_SW_pixels.dat`; axes calibrated from tick marks).
- SW reproduces Fig. S2 (liquid and both coolings, all pressures; heating differs below melting only because the start structure
  is the NEP a-Si, not an SW one). `compare_sw.py` + `sw_test/` = the first 0 GPa check.
