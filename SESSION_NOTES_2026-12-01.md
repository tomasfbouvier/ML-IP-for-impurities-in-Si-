# Session notes 2026-11-30 / 12-01 (spin polarisation, P H→T interstitial)

Handoff for the next agent. Paths are relative to the repo root `ML_IP_impurities/`.

## PENDING cluster tasks (check these whenever the user asks anything involving Roihu)
- **NOT YET SUBMITTED (Roihu SSH 504s on 12-04 afternoon): segregation test, SW workflow check.** Local `validation/segregation/` (`in.seg`, `pot.mod`, `SiX.sw` = toy SW impurity, `run_sw.sh`, `analyze.py`). To do: upload in.seg, pot.mod, SiX.sw, run_sw.sh to `/scratch/project_2019925/segregation/sw_test/`, submit run_sw.sh (medium, 1 node, 12 h; T = 1525/1575/1625/1665 K, 96 ranks each). Afterwards: fetch grow_*.dat, X_*.dump, info_*.txt, log.* (not snap dumps unless needed) and run `analyze.py <tags>`. Goal: k'(v) vs White et al. JAP 51, 738 (1980) Table II (Sb 0.7 @ ~2.7 m/s, Bi 0.4 @ ~4.5 m/s); the NEP runs need a Roihu LAMMPS with eam/fs + tabgap + nep (check the build).
- **128-atom versions of the 16-atom P frames, submitted 12-03 ~18:20.** All 82 frames with 16 atoms in `P/db.xyz` (P_vac 11, 16, which have no vacancy, all 4-coordinated; P_subs 211–290) were repeated 2×2×2, keeping 1 P (the 7 other P copies → Si), P last. The X_removed partner is the same 127 Si in the same order. Built by `databases/make_128.py` → `databases/P_128/db_128_input.xyz`, `databases/X_removed_128/db_127_input.xyz` (info `db_index` = 16-atom frame index). DFT = 12-02 settings (PBE.64, ENCUT 900, KSPACING 0.15 with no kpts, so a 4×4×4 mesh; ISYM 0, ISPIN 1, LASPH F), each run in its own `vasp_<first>/`. Roihu `validation_ab_initio_md/data_creation_P_128/` jobs 3687988 (frames 0–40), 3687989 (41–81); `data_creation_Si_127/` jobs 3687990 (0–40), 3687991 (41–81); medium, 1 node, 384 ranks (kpar 4, ncore 16), 36 h. Outputs `db_<first>.xyz/.out`, `out_vasp/`. Sb/Bi have exactly the same geometry at those indices (checked), so the Si127 runs are shared by all three. Sb and Bi submitted too: `make_128.py Sb|Bi` → `{Sb,Bi}_128/db_128_input.xyz`; Roihu `data_creation_Sb_128/` jobs 3688021 (0–40), 3688022 (41–81); `data_creation_Bi_128/` 3688023 (0–40), 3688024 (41–81); same settings. Still to do: merge into `{P,Sb,Bi}/db.xyz` + `X_removed/db.xyz` at the `db_index` positions (back up first).
- SW qEOS check (job 3687480, test partition, 0 GPa) done 12-03: liquid + slow/fast cooling match Fig. S2 (300 K: slow 2.420, fast 2.484 vs ~2.42/~2.48); `validation/EOS_amorphous/compare_sw.py`, `sw_test/`.
- **DONE 12-04: a-Si qEOS job 3687184 finished (all 6 runs); results in `validation/EOS_amorphous/results/`, figure `eos_amorphous.*` (`plot.py`). NEP: a→l on heating at ~1200 K (0 GPa), 1150 (1 GPa), 1050 (2 GPa); with NEP c-Si Tm ~1500 K (user: matches DFT/GAP) the c–a gap ~300 K vs exp ~250 K (1687 vs ~1420–1480 K), i.e. the same overall downward shift as c-Si, not an a-Si-specific flaw (concluded 12-04). Slow-cooled 0 GPa has one ~1 nm diamond-like patch (core atoms 3490, 3617, 324), not a nucleus. RDFs fine (user); liquid close to GAP; after cooling under pressure NEP stays dense, 5-fold rich (300 K: 1 GPa fast 2.43, <CN> 4.29; 2 GPa slow 2.55, fast 2.69, <CN> 4.73) while GAP recovers ~2.3–2.4.** Original entry: a-Si qEOS (Vazquez & Djurabekova PRMater 2021, Fig. 2/S2), submitted 12-03 ~17:55 as job 3687184 (medium, 1 node, 6 h): Roihu `/scratch/project_2019925/EOS_amorphous_Si/`, local `validation/EOS_amorphous/` (`in.eos` + `setup.mod`, `run_roihu.sh`). NEP and SW at P = 0, 1, 2 GPa run concurrently in the job. Each run: 300 K NPT for 20 ps on the given `amorphous.data` (NEP melt-quench, 4096 atoms) → heat to 3500 K at 0.002 K/fs (`heat_*.dat`) → from the melt, cool at 0.02 (`coolfast_*`) and at 0.002 K/fs (`coolslow_*`). To do: fetch the `.dat`/`log.*` (not the restarts) and plot density vs T as in Fig. S2. Caveat: the SW start structure is the NEP a-Si, not an SW-optimised WWW one as in the paper.
  - Later 12-03: 4096-atom run (n 8, 300k cooling steps) in `validation/melt_quench/n8_c300k/`: final −5.229 eV/atom, 2.267 g/cm³, diamond fraction ≈ 0 (`crystal_fraction.py`, OVITO).
- **neb_P relaunched 12-03 ~10:40** as job **3671905** (medium, 1 node, 36 h, same neb.py). 3621531 started 09:14 and died 10:03 with "Disk quota exceeded" writing image3 WAVECAR (each WAVECAR 6.4 GB; no NEB step finished, no traj). User then raised the scratch quota to 2.5 TB. Broken image3/WAVECAR deleted; image1/2 WAVECARs kept (same IDPP start). Endpoint check: DFT-relaxed 0NN has P at 0.064 of the jump (0.16 Å towards the vacancy), i.e. in the displaced basin that the potential also has as its minimum (LAMMPS replica 4, f 0.094, 0.12 eV below the on-site LAMMPS endpoint) → compare DFT barrier with LAMMPS barrier from the lowest image (1.03 eV), not from the endpoint (0.90 eV). ~80 min per NEB step for the first step (5 images sequential, ~16.5 min each).
- GAP jobs 3649072 (`P`) and 3649793 (`P_HTweight`) from 12-02: both fits finished; they only crashed afterwards on a missing test.xyz. 12-03: the HT-weighted fit (config_type_sigma P_int_HT 0.0002:0.02:0.05) is better on the 12 HT frames than the unweighted one: energy-error spread 0.25 vs 0.60 eV, force RMSE 0.095 vs 0.117 eV/A (`P_HT/fit_check/`). Moved into Roihu `P/` as gap_P-Si.xml + its sparseX files, input_gap_fit.py, out-train/, quip.out, job-3649793.*; the unweighted fit is kept as `*_HT_unweighted`. The leftover `P_HTweight` (only duplicates and .idx files) still needs deleting: the auto-mode classifier blocked rm. Not yet tabulated to eam.fs/tabgap, and not downloaded.

## Update 12-03

- Sb low-density spin (job 3637885) done: `Sb/out_vasp_spin` (1174 files), `Sb/cmp_lowdens_Sb.txt` (all 77 match and converged), merged into `Sb/db.xyz` frames 0, 451, 572–646 (backup `Sb/db.xyz.bak_nonspin_dimers`, 849 frames unchanged). Merge command:
  `args=$(awk 'NR>1{print $2":Sb/out_vasp_spin/OUTCAR-"$1}' Sb/cmp_lowdens_Sb.txt); python replace_frames.py Sb $args`
- Sb atom M=3 −1.43019 eV; Bi atom M=3 −1.32468 eV (M=1 −0.19252).
- Convergence grid (job 3620703) finished: vs 1000 eV/K0.12, K0.20 → −0.8 meV/atom, K0.25 → −1.0 meV/atom; force error ~0.02 eV/Å at K0.20 (eyeballed, not tabulated yet).
- Bi low-density spin (job 3637886) done 12-03: `Bi/out_vasp_spin` (1174 files; first extracted as `out_vasp_lowdens_spin`, renamed after the user had the old LASPH run in `Bi/out_vasp_spin` deleted on 12-03), `Bi/cmp_lowdens_Bi.txt` (all 77 match and converged), merged into `Bi/db.xyz` frames 0, 451, 572–646 (backup `Bi/db.xyz.bak_nonspin_dimers`, 856 frames unchanged). Full Bi log `Bi/lowdens.out`. All three databases (P, Sb, Bi) and X_removed now have spin atoms + spin dimers.
- **Databases restructured 12-03:**
  - Deleted the 7 obsolete Bi-only P_vac_migration frames 849–855 from `Bi/db.xyz` and `X_removed/db.xyz` (backups `*.bak_vacmig7`; kept files are exact byte prefixes).
  - P_int_HT merged: the 12 with-P 4×4×4 reruns (Roihu `data_creation_P_642/out_vasp`, job 3612176, 12-02, ISYM 0) → `P/db.xyz` frames 849–860, OUTCARs `P/out_vasp/OUTCAR-849…860`; the 12 Si-only partners (Roihu `data_creation_Si_64/out_vasp`, job 3586917, 12-01, ISYM 2, same KSPACING 0.15 mesh) → `X_removed/db.xyz` 849–860, `X_removed/out_vasp/OUTCAR-849…860`. Backups `*.bak_preHT`. Subtraction reproduces the P_int_HT frames of `train_P_HT.xyz` (E exact, F 1e-6, virial 1e-5).
  - Frame counts now: P 861, X_removed 861, Sb 849, Bi 849. generatetrain pairs by index, so Sb/Bi never reach X_removed 849–860.
  - The k444 fix itself (12-02 16:19: `P_HT/db_output_k444.xyz`, rebuilt `train_P_HT.xyz`, `P_HT/train_HT_frames.xyz`) predates this; `train_P_HT.xyz` = what the Roihu `P_HTweight` fit used (checked identical). So `P/out_int_HT/` holds only the bad Γ-only runs.
- Supplemental figure (user wants it in the paper's supplemental): `databases/plot_dimers_spin.py` → `databases/dimers_spin_vs_nonspin.{pdf,png,svg}`; rows P, Sb, Bi (complete); labels "spin-polarised" / "non-spin-polarised".
- **Caveat for that figure:** the non-spin X–Si frames 606–619 were in 10×5×5 Å cells and 630–646 in 10 Å cubes, and the non-spin X atom (451) in a 10 Å cube. The non-spin tails at 4–5 Å (−0.6 to −0.8 eV) therefore partly reflect periodic images, not only the missing spin. Spin runs are all 20 Å cubes. User decided (12-03): do NOT rerun; state the caveat in the supplemental caption instead (draft caption given in chat on 12-03). Non-spin X₂ frames are in 30 Å cubes, so only X–Si and the X atom are affected.

## 1. Spin polarisation of the DFT database

- Condensed frames: spin changes nothing. Only isolated atoms and stretched dimers matter.
- Free-atom ground states (PBE, potpaw_PBE.54): Si 2 μB, P/Sb/Bi 3 μB.
  - Si atom −0.82970124 eV (non-spin was 0.773 eV higher).
  - P atom −1.88720965 eV (non-spin −0.06365082).
- Already merged into the databases with `databases/replace_frames.py`:
  - `P/db.xyz` frame 0 (Si atom) and frame 451 (P atom; cell 10 → 20 Å).
  - `X_removed/db.xyz` frame 0 (Si atom).
  - Backups: `*.bak_nonspin_atoms`.
- **Not yet done:** frame 0 (Si atom) in `Sb/db.xyz` and `Bi/db.xyz`.
  - The subtraction pairs frames with X_removed by index, and X_removed frame 0 has already changed.
- The empty 0-atom frames in `X_removed/db.xyz` must not be touched: they are needed for the subtraction.

### Low-density spin rerun (ongoing on the cluster)

- `databases/extract_lowdens.py` writes `<db>/db_lowdens.xyz`.
  - It keeps frames with ρ < 0.01 Å⁻³, puts them in a 20 Å cube, and stores `info['db_index']` (the index in db.xyz).
  - For P: frame 0 is the Si atom, 1 the P atom, 2–35 P₂ (1.90–5.00 Å), 36–76 P–Si (0.82–5.00 Å).
- `databases/run_vasp_lowdens.py` scans every NUPDOWN M and keeps the lowest converged state.
  - Output: `out_vasp_lowdens` (the user renamed it to `P/out_vasp_spin`), file names `{f}-{i}-M{M}` per state and `{f}-{i}` for the best.
- Status (12-01): P frames 0–32 done (frame 32 had only M=0 finished).
  - All checked: geometry, cell, Γ, ISPIN=2, NUPDOWN consistent. Only 15-M2 is unconverged, and it is irrelevant.
- **P₂ result:**
  - ≤2.29 Å: closed-shell singlet, identical to non-spin.
  - Beyond that: an antiparallel state with M=0 is the lowest state at every distance. It lies below non-spin by 0.02 eV at 2.34 Å, 0.37 eV at 2.62 Å, 1.08 eV at 3.0 Å and 2.44 eV at 3.8 Å.
  - Binding energies (vs free atoms):

    | r (Å) | old, non-spin (eV) | new, spin (eV) |
    |---|---|---|
    | 1.90 | −8.92 | −5.27 |
    | 3.0 | −3.66 | −1.09 |
    | 3.8 | −1.40 | −0.19 |

  - The old P–P dimers are badly over-bound and must be replaced.
  - Earlier "same as non-spin at 2.63 Å" runs were wrong: they started ferromagnetic and got trapped in M=4.
- **Update 12-01 evening:** frames 0–55 fetched via firecrest from Roihu `/scratch/project_2019925/validation_ab_initio_md/data_creation_P_64/out_vasp_lowdens` into `P/out_vasp_spin` (also `P/lowdens.out`, `P/db_lowdens_spin.xyz`). P₂ complete to 5 Å (M=0 → −0.01 eV at 5 Å). P–Si: M=1 lowest at every r so far (0.82–2.38 Å), binding −3.97 eV at ~2.0 Å vs old −6.39. Old P–Si frames also have bad cells: db 606–619 10×5×5 Å, 626–646 10 Å (chain at 5 Å; old tail −0.65 eV at 5 Å). Replace all. Remaining: frames 56–76.
- **Update 12-02:** frames 56–76 fetched; all 77 converged, structures match (`cmp_lowdens.py P out_vasp_spin`, now skips `-M` files). P–Si: M=1 lowest up to 4.72 Å, M=5 from 4.86 Å (~15 meV lower); P–Si E_b min −3.96 eV (old −6.39), tail −0.05 eV at 5 Å (old −0.63). Duplicates in db: 635/636 identical (3.76 Å), 645/646 (5.00/4.99 Å). Plot: `P/dimers_old_vs_new.{pdf,png}`. No ASE in system python: use `uv run --no-project --with ase --with matplotlib python ...`.
- **Merged 12-02:** `P/db.xyz` frames 572–646 (spin P₂ + P–Si, 20 Å cube; backup `P/db.xyz.bak_nonspin_dimers`). `X_removed/db.xyz` frames 606–646 (Si atom) → spin Si atom from `P/out_vasp_spin/OUTCAR-0`, E −0.82969808, 20 Å (backup `X_removed/db.xyz.bak_nonspin_dimers`). X_removed is shared: Sb–Si/Bi–Si dimers (Sb, Bi frames 606–646) are now inconsistent until rerun with spin (planned 12-02).
- **Sb/Bi low-density spin runs submitted 12-02** (same settings as P; Bi/db.xyz is non-spin LASPH F like P; the old LASPH rerun was deleted 12-03 at the user's request). Roihu dirs `validation_ab_initio_md/lowdens_{Sb,Bi}/`, script `databases/run_vasp_lowdens_range.py <first> <last>` (PBE.64, own `vasp_<first>` dir and `db_lowdens_spin_<first>.xyz`; shared `lowdens.out`, `out_vasp_lowdens/`). Jobs (final): Sb 3637885, Bi 3637886 — medium, 1 node, six ranges (0–10, 11–21, 22–32, 33–46, 47–61, 62–76) run concurrently via `ASE_VASP_COMMAND="srun --exact -n 64 -c 1 --mem-per-cpu=1000M vasp_std"` (tested in `lowdens_partest/`, job 3636603: with 1500M only 4 steps ran at once; no slowdown from sharing the node, ~4 min per spin state). Earlier split jobs 3635938–41 cancelled. Tests (frame 1 = X atom, test partition): Bi 3635931, Sb 3635932. Bi POTCAR on Roihu = PAW_PBE Bi 08Apr2002 (same as db). Sb frame 0 (Si atom) can also just take `P/out_vasp_spin/OUTCAR-0`.
  - firecrest now reads its config from the Claude Code start folder: `databases/.firecrest-mcp.toml` is a symlink to `~/.firecrest-mcp.toml`; local paths are relative to `databases/`.
- **Dropped:** "minimum M only" for dimers — P–Si switches to M=5 beyond 4.8 Å, so keep the full scan.
- **Still to do (P is done, see 12-02 lines above):**
  - When Sb 3637885 / Bi 3637886 finish: fetch `out_vasp_lowdens/` (compress remotely first, the dir has ~1200 files; no POTCARs inside), copy into `Sb/out_vasp_spin`, `Bi/out_vasp_spin` (done 12-03, see top), run `cmp_lowdens.py`, back up and merge with `replace_frames.py <db> <db_index>:<OUTCAR> ...` (db_index from cmp output; frames 0 and 451 included). X_removed already done.
  - Plot: `databases/P/plot_dimers.py <cmp output> <out prefix>` (atom energies hard-coded for P/Si; edit for Sb/Bi).
  - Sanity: Sb atom spin M=3 E −1.43018547 (non-spin −0.0586); Bi M=1 −0.19251687 (M=3 not yet seen).

## 2. Si interstitial next to substitutional P: H relaxes to T with the potential

- Test case: `validation/defect_energies/weird.data` (65 atoms; P = atom 64, Si_i = atom 63 at the H site, P–Si_i 3.08 Å).
  - DFT keeps H; T is not a minimum. The potential slides to T.
- **Diagnosis** (see also the memory file `p-interstitial-h-to-t-diagnosis`):
  - NEP sees P as NULL (i.e. a vacancy) and pulls Si_i into it (ΔE_NEP −0.63 eV); eam/fs + tabgap counteract only +0.33 eV.
  - The P-centred 3-body triplets along the path (P–Si 2.4 Å, P–Si_i 2.6–3.1 Å, θ≈73°) have zero training counts (`utilities/descriptor_density.py`).
  - The bad dimers are NOT the cause: a potential trained without P–Si dimers does the same.
- Existing frames 745–795 of `P/db.xyz` (Si added near P_s, rattled ≈0.08 Å per component) cover H/T next to P, but mostly with P *in* the hexagonal ring (d 2.1–2.6 Å).
  - Only frame 745 has the weird.data geometry (P outside the ring, ≈3 Å).
- **Fix attempt:** `utilities/make_HT_path.py` → `databases/P_HT/db_HT_input.xyz` (+ `_removed`).
  - 12 frames: 6 along the potential's H→T path, 6 rattled H (σ 0.05 Å).
  - Caveat: this data targets the test case directly, so passing the test afterwards is a fit, not a prediction.
  - Better (proposed, not done): relax the un-rattled 745–795 starting positions with the potential and run DFT single points along those trajectories.
- **Built `train_P_HT.xyz` (root):** `train.xyz` (808 frames) + 12 subtracted P_int_HT frames, 820 in total.
  - Verified byte-identical to the output of `generatetrain.py`.
  - `P_HT/db_output.xyz` contains the 12 frames twice; only the first 12 were used.
- **Problem found:** training on it gave a P_int_HT energy RMSE of 51.7 meV/atom (≈3.4 eV per frame), and the dumbbell became ~1.5 eV too low.
  - Cause: the with-P runs (`P/out_int_HT/OUTCAR-*`) used a **Γ-only mesh**, from a stale ASE `KPOINTS` left in `P/vasp/` by `run_vasp_lowdens.py`. VASP reads KPOINTS over KSPACING.
  - The without-P runs used 4×4×4 (user confirmed), which is the database setting for these cells.
  - Subtracted energies came out −3.5 to −2.5 eV, against −6 to −8.5 eV for comparable P_int frames.
- **Status:** do NOT use the potential trained on `train_P_HT.xyz`.
  - The user will rerun the 12 with-P frames after deleting `P/vasp/KPOINTS`, writing to a fresh output file.
  - Then rebuild: copy `train.xyz` and append the subtraction, exactly as `generatetrain.py` does (Si first, then X with its full DFT force; energy, force and virial differences).
  - Sanity check: the subtracted energies should be ≈ −6 to −8 eV.
- Recommended: give `run_vasp_lowdens.py` its own `outdir` (e.g. `vasp_lowdens`), so the two scripts never share `vasp/`.

## 3. ENCUT / KSPACING convergence test (running at session end, 12-01 evening)

- Roihu dir: `/scratch/project_2019925/validation_ab_initio_md/convergence_P_subs/`. Structure `conv_P_subs.xyz` = P/db.xyz frame 211 (PSi15, max F 1.9 eV/Å). Database settings otherwise (PBE.64, ISPIN 1, LASPH F, PREC Accurate, EDIFF 1e-6).
- Quantity: absolute energy per atom + forces (user's choice).
- Done (`conv.out`, KSPACING 0.15): E/atom vs 1000 eV: 700 +0.006, 800 +0.025, 900 +0.016 meV; max |ΔF| ≤ 2e-4 eV/Å → ENCUT converged from 700 eV.
- Running: job **3620703** (medium, 1 node, 36 h), `conv_grid.py` → `conv_grid.out`, dirs `grid_E*_K*`: ENCUT 700/800/900/1000 × KSPACING 0.25/0.20/0.12 (0.15 row is in `conv.out`). To do: fetch the two .out files (NOT the run dirs, they contain POTCARs), make the 4×4 table + plot vs the 1000 eV / 0.12 reference.
- `run_E900_K0.20/` is an incomplete leftover from the test-partition job killed at 15 min; ignore.
- Jobs are submitted with firecrest `submit` using an inline script (copy of `data_creation_P_64/run.sh` env: `module load python-data`, `ASE_VASP_COMMAND="srun /projappl/project_2019925/vasp-env/view/bin/vasp_std"`, `VASP_PP_PATH=/scratch/project_2019925`, `#!/bin/bash -l`, env `CSC_ENV_INIT_NON_INTERACTIVE=yes`). Local copies of the scripts: `/home/fernbouv/example_project/conv*.py`.
- No notification when remote jobs finish: check with firecrest `job_info`.

## 3b. DFT CI-NEB, P–vacancy exchange 0NN → 1NN (submitted 12-01 evening)

- Roihu dir: `/scratch/project_2019925/validation_ab_initio_md/neb_P_0NN_1NN/`; local copies in `/home/fernbouv/example_project/neb_P/`.
- Endpoints: `validation/vacancy_jump/{0NN,1NN}.data` (215 atoms, potential-relaxed; same atom order, only P (atom 214) moves 2.57 Å), mapped to a cubic 16.413 Å cell (a = 5.471 Å, the P_HT value; the database has no single DFT lattice constant) → `0NN.xyz`, `1NN.xyz`.
- `neb.py`: `relax <name>` (VASP IBRION=2, ISIF=2, EDIFFG −0.01) → `<name>_relaxed.xyz`; `neb` = ASE NEB, 5 images, IDPP (mic), improved tangent, FIRE; stage 1 plain to fmax 0.1 (`neb1.traj`), stage 2 climb to 0.05 (`neb2.traj`); restartable; output `neb.out`, `neb_final.xyz`. `--test`: ENCUT 300, Γ, 1 step, unrelaxed endpoints, files prefixed `test_`.
- Settings: ENCUT 700, KSPACING 0.20 (= 2×2×2 here), PBE.64, ISPIN 1 (as the database; note 861 electrons, odd), PREC Accurate. **Check the 2×2×2 choice against the convergence grid (job 3620703).**
- Jobs (all 1 full node, 384 ranks): relax_0NN 3621525, relax_1NN 3621526 (medium, 36 h); neb_P 3621531 (medium, 36 h, afterok on both). Test 3621535 (test partition, `--test` = 1 image, placeholder endpoint energies). Earlier 64-rank jobs 3621017–3621020 and test 3621518 were cancelled/failed (the test failure showed ASE NEB needs endpoint energies; production endpoints get them from vasprun).
- Speed reference: 215 atoms, ENCUT 300, Γ, 64 ranks = ~108 s per SCF; ASE NEB evaluates images one after another. If NEB hits 36 h, resubmit `python3 neb.py neb`: it restarts from the trajectory.
- Compare with the potential: `validation/vacancy_jump/P_0NN_1NN.txt` (barrier ≈ 1.0 eV).

## 4. Other facts

- Database DFT settings (`run_vasp_db_loop.py`, P and X_removed): potpaw_PBE.54, ENCUT 900, KSPACING 0.15, ISPIN 1, LASPH F, PREC Accurate, ISMEAR 0 / SIGMA 0.03.
  - `Bi/run_vasp_db_loop.py` has PBE.64, LASPH, spin settings from an abandoned LASPH rerun (deleted 12-03, user: "Bi LASPH is bs"); the Bi database itself is LASPH F.
  - On Roihu only `potpaw_PBE.64` exists (`VASP_PP_PATH=/scratch/project_2019925`). For Si and P the POTCARs are identical (OUTCAR TITEL: Si 05Jan2001, P 06Sep2000), so scripts must say `.64` there. Never read or download POTCARs.
  - Job setup: see `run.sh` in `/scratch/project_2019925/validation_ab_initio_md/data_creation_P_64/`.
- `generatetrain.py -d <dir>`:
  - pairs `<dir>/db.xyz[i]` with `databases/X_removed/db.xyz[i]`;
  - deletes `train.xyz` first;
  - rewrites `energy` → `Energy` in its inputs in place.
- Potential files in `P/`: `P-Si.eam.fs/.tabgap` = `_new` (11-30, no P–Si dimers, spin atom energies); `_old` (10-23); `_good` (10-21).
- `P/out_vasp` OUTCAR-0,1,2 / stdout-0,1 were overwritten by the user. The numbers survive in db.xyz.
- User preferences: ask before acting on ambiguous or physically questionable requests; keep scripts few and short.
  - Figures follow the PRL conventions in `CLAUDE.md`.

## 5. Handoff 12-02: new P fit with spin dimers looks odd (open)

- User trained a tabGAP on Roihu `/scratch/project_2019925/P` (job 3636093, test partition) with the new `train.xyz` (uploaded 11:59, after the 12-02 merge). `gap_fit` finished (`gap_P-Si.xml` 12:14); the script then crashed in validation: `test.xyz` missing. `run_tabgap.py` has NOT been run there, so no `.eam.fs` in that dir.
- User reports the `P-Si.eam.fs` curves (plotted with `utilities/visualise.py`) look odd vs the older potential. Neither `utilities/` nor `P/P-Si.eam.fs` is on this machine (repo root here has only `databases/`) — **ask the user for the files/paths**; compare with the old/good potential side by side.
- Diagnosis so far (from `out-train/{db,gap}_P_{Si,P}_dimer.xyz`, local copies in `databases/P/fit_check/`):
  - P–P dimers fit well (|ΔE| ≤ 0.02 eV, 1.90–5.00 Å).
  - P–Si dimers fit badly: GAP − DFT oscillates −2.2…+3.0 eV for 0.82–1.50 Å and is +0.4–0.5 eV (under-bound) at 2.4–3.0 Å.
  - Likely cause: the Glue core `pairpot_Si_P.xml` (10-21). Si–P block (type1=1 Si, type2=2 P) runs to **1.7 Å** (last nonzero 1.696; user believed 1.5 — that is the P–P block). Below 1.5 Å it tracks the OLD dimer curve (old−core within ~±1 eV), while the new spin data (20 Å cells) is 2–8 eV more repulsive at 0.87–1.50 Å (new−core +8.1 eV at 1.03 Å, −2.0 at 0.82). The 2b Si–P GAP (n_sparse 20 over 0–5 Å, delta 1.0) cannot represent that → wiggly pair function. User was not yet convinced; verify against the actual eam.fs curves.
  - Likely fix: rebuild the Si–P core from the new dimer curve (ask how the original was made), refit. Also consider tightening `config_type_sigma` for `P_Si_dimer` (now E 0.01, F 4.0, V 1.0).
- `accuracy.out` (new) vs `accuracy_old` in that dir: P_Si_dimer columns 447/425/9.955/720 vs 470/173/3.2/37.5.
