# Session notes 2026-12-04

## PENDING cluster tasks (check these whenever the user asks anything involving Roihu)

- **128-site one-defect cells (submitted 12-04 ~18:20, medium, 1 node, 36 h each, ~26 min per frame).**
  `databases/make_128_defects.py` (log `make_128_defects.log`): all 288 small defect frames of db.xyz
  (X_vac 14/15 atoms, X_vac_migration 15, X_int 17, X_double 17; identical geometry for P/Sb/Bi) -> 128-site cells
  with one defect copy (checked with OVITO Wigner-Seitz; no pair shorter than in the small frame). Inputs
  `{P,Sb,Bi}_128/db_128_def_input.xyz`, Si partners (X removed, same Si order) `X_removed_128/db_def_input.xyz`;
  `info['db_index']` = index in db.xyz. Roihu `validation_ab_initio_md/data_creation_{P,Sb,Bi,Si}_128_def/`,
  ranges 0-57, 58-115, 116-173, 174-231, 232-287 (`db_<first>.xyz`, `db_<first>.out`, `out_vasp/OUTCAR-<i>`):
  P 3716316 3716318 3716319 3716326 3716327 · Sb 3716328-3716332 · Bi 3716334-3716338 · Si 3716339-3716343.
  When done: check `db_*.out` for failed frames, download, pair with the Si partners by index.
  Inputs verified 1:1 (same order, identical cells, identical Si positions/order, X last). But `db_<first>.xyz`
  skips failed frames and has no db_index, so assemble the final databases from `out_vasp/OUTCAR-<i>`
  (i = input index) and drop a frame index from both sets if it failed in either.
- Separate from the 82 substitutional 128-atom frames already running (`db_128_input.xyz`, `make_128.py`; jobs
  P128/Si127/Sb128/Bi128 _0 and _41, 3687988-3688024). The two 16-atom "X_vac" frames 11 and 16 in that set are
  perfect lattices with X substitutional, so their 2x2x2 repeat is correct.
- **neb_P 3716222 DONE 12-06 19:58.** Climbing-image stage converged (fmax 0.043). Barrier 1.274 eV, profile
  symmetric (0, 0.185, 0.744, 1.274, 0.744, 0.185, 0.000). Results `neb.out`, `neb_final.xyz` on Roihu
  `validation_ab_initio_md/neb_P_0NN_1NN/` downloaded 12-07 to `validation/vacancy_jump/dft_calculations/P_0NN_1NN/` (was `dft_neb/`).
- **spin_P 3742030** (submitted 12-07 11:30, medium, 1 node, 10 h): spin-polarisation test of the P 0NN->1NN barrier,
  single points on the converged band, no relaxation. Runs min_spin and sad_spin (ISPIN 2, NUPDOWN 1 doublet: 861
  electrons is odd) and min_nospin (ISYM 0, because the endpoint energy came from the relaxation with symmetry on).
  Roihu `neb_P_0NN_1NN/spin_test/`, local `validation/vacancy_jump/dft_calculations/P_0NN_1NN/spin_test/`.
  Result goes in `spin_test.out`; the non-spin saddle is image 3 of neb_final.xyz (-1162.26307162 eV).
- Status 12-07 10:40: 128_def jobs 0, 232 (all species) and Si 174 done, no gaps; the 11 others at 2-10 frames
  from the end, within the 36 h limit (~15:50). Note the Si set's config_type labels are Sb_* (copied from X_removed/db.xyz).
- **relax_P_int 3667629 checked 12-07** (Roihu `validation_ab_initio_md/relax_P_int/`). Converged: P_hex E -1174.03782
  (max F 0.003, barely moved from the potential geometry), Psubs_hex -1173.38566 (max F 0.006; Si_i moved 0.5 A).
  Both `*_relaxed.xyz` downloaded to `validation/interstitial_jump/dft_relax/`. P_dumbbell CRASHED: IBRION 2 descended
  slowly to step 44 (E0 -1174.1494, P moved 0.6 A, not converged), then the CG line search went wrong (E rises 45-50,
  negative curvature, P thrown 7 A, dmin 0.83 A at step 56, NELM not reached). Its CONTCAR is the blown-up geometry, so
  do NOT restart relax.py from it; restart from XDATCAR step 44 (local `dft_relax/relax_P_dumbbell/`). Relative to
  P_hex: DFT Psubs_hex +0.652, dumbbell <= -0.112 (so far); potential +0.471 / +0.154.
  **relax_db44 3743844** (submitted 12-07 ~12:35, medium, 1 node 384 ranks, 24 h): `relax.py P_dumbbell_s44 --qn`
  (IBRION 1, POTIM 0.2, ISYM 0) from `P_dumbbell_s44.xyz` (= XDATCAR step 44); log `relax_P_dumbbell_s44.log`,
  dir `relax_P_dumbbell_s44/`. relax.py now has ISYM 0 (the 3667629 runs had symmetry on).
  Symmetry caveat: P_hex relaxed in R-3m, Psubs_hex in R3m, with symmetry on, so VASP could not break it. Residual
  forces are fine (max |F| 0.004 / 0.0095 eV/A < EDIFFG 0.01), but they are stationary points within that symmetry and
  could be saddles. Test if needed: rattle (~0.05 A) and re-relax with ISYM 0. Not done; user did not ask.
- **HT_SbBi 3672778 checked 12-07: produced nothing.** Goal: the 12 P_int_HT frames (P/db.xyz 849-860, H->T Si
  interstitial next to substitutional X) with P->Sb/Bi, for Sb/Bi db.xyz 849-860. Sb: frames 0-9 all FAILED within 24 min
  (db.out), then hung on frame 10 until the 12 h limit. Bi: frame 0 failed (VASP "ERROR FEXCP: supplied
  Exchange-correlation table is too small", after "Sub-Space-Matrix is not hermitian in DAV" from SCF step 1), then hung.
  Geometry fine (dmin 2.35 A, same as P). Difference from the working P run (data_creation_P_642, 64 ranks, NCORE 64):
  here 192 ranks per species, two sruns side by side, NCORE 864 -> 192 for a 65-atom cell. Probable cause: parallel
  setup (NCORE/ranks), not physics.
  **Resubmitted 12-07 12:20 with P's exact run.sh** (one job per species, 64 tasks, plain srun, medium, 36 h):
  Sb 3743780 in `data_creation_Sb_HT2/`, Bi 3743781 in `data_creation_Bi_HT2/` (fresh dirs, the failed ones are kept).
  Script and inputs identical to P's (checked). Local copies `databases/HT_SbBi/{run.sh,run_vasp_db_loop.py}`.
  When done: check db.out (12 frames, no "failed"), then append as Sb/Bi db.xyz 849-860 as for P (see 12-01 notes).
