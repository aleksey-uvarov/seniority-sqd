# Bug ledger

Read this before you change code. It lists the defects and limitations that exist, which are still open, and which stored
results they can change.

Verified against `main` at `437cf4b8d` on 2026-12-16 (HEAD was `437cf4b8d`). The working tree then held uncommitted changes in
`sqdlab/` (figure modules, `config.py`, `plots.py`, `figure_legends.py`), `docs/20_CODE__ARCHITECTURE.md`, three study files and
two tests; the `sqdlab/` figure code was read from that working tree. Rebased on 2026-12-18 onto `main` at `f1d23ddaf` and its
uncommitted changes: O-70 (thread count, 2026-12-17) and the singlet penalty λ = 0.2 Ha (2026-12-17) were added.

## How to read it

- **Ids.** `O-n` is an item that is open or was once open. `R-n` is a defect that was already fixed when it was recorded. Ids are
  permanent and never reused. The next free ids are O-76 and R-64.
- **Status words.** OPEN: not fixed. FIXED: the commit is given. CLOSED: no fix will come (the code was removed, or the owner
  decided). DISPUTED: the records disagree on the cause or on the intended value.
- **Evidence rule.** An item is a bug only with evidence: a commit, a measurement, a failing test or a reproduction. Design limits
  are in §3, unproven suspicions in §4.
- **"Affects"** names the stored results an item can change. "The three reports" are the tracked reports
  `results/n2/rounds_and_shots_decided_during_the_run_grid_fixed_conditions_in_caption`,
  `results/fe2s2/rounds_and_shots_decided_during_the_run_grid_fixed_conditions_in_caption` and
  `results/n2_14o/rounds_and_shots_decided_during_the_run_fixed_conditions_in_caption` (studies
  `studies/n2_10o_rounds_and_shots_decided_during_the_run_grid.toml`, `studies/fe2s2_10o_rounds_and_shots_decided_during_the_run_grid.toml`,
  `studies/n2_14o_window0-13_rounds_and_shots_decided_during_the_run.toml`). All three use spin targeting, π/5 angle caps, the
  Fermi-distance pair order and sector admission.
- **Paths.** "Local only" means on the owner's disk, not in git. Pages removed in the 2026-12-16 docs reorganisation are in git at
  commit `437cf4b8d`; pages removed earlier are on the tag `investigations-2026-09-30`. `docs/investigations/README.md` has one
  entry per investigation.
- **Tests.** Run the suite yourself (`.venv/bin/python -m pytest -q test_suite`, from `README.md`). `test_suite/README.md` gives the
  reason for every test. No known failures (2026-12-20). Test files cited in dated pages before 2026-12-20 are at commit `3f90238c6`.

## Terms

- **Seniority**: the number of singly occupied spatial orbitals of a Slater determinant (SD). **Sector**: all M_s = 0 SDs with
  one set of singly occupied orbitals (one open-shell pattern).
- **CSF**: a spin-adapted configuration state function. **UCSF**: a CSF after a product of pair-excitation rotations
  exp(θ_k G_k), where G_k moves an electron pair between two orbitals. It emulates the state a circuit would prepare and sample;
  there is one UCSF per sector.
- **EN-CSF angle** (`en-csf`): θ = arctan(c2/c1), where c1 and c2 are the Epstein–Nesbet first-order coefficients of a CSF and of
  its pair-excited partner with respect to a reference psi_ref. Every angle is capped: π/4 is the code default, the current studies
  pass π/5.
- **Bag**: the SDs sampled so far. **psi_0**: the lowest eigenvector of H in the bag at a round (the lowest singlet under spin
  targeting). psi_0-referenced angles are EN-CSF angles rebuilt with psi_0 as the reference.
- **Sector admission**: each round, a sector joins when the norm of its part of the residual H psi_0 outside the bag,
  sqrt(D_res), exceeds ε₂ (Ha).
- **Exact PT**: the allocation score of a state is the Epstein–Nesbet second-order energy of its unseen SDs with respect to
  psi_0. It needs ⟨D|H|psi_0⟩ for every SD D outside the bag; that residual is the costly step of a round.
- **Spin targeting**: `main.py --enforce_spin_symmetry`. Every solve returns the lowest root of H + λS² (λ = 0.2 Ha since
  2026-12-17, 1 Ha before) on a set closed under S².
- **b_max / b_min**: shots-per-round policies; the highest-scored (b_max) or lowest-scored (b_min) state gets b shots, the others
  in proportion to their scores.

---

## 1. Open

### 1.1 Items that touch the numbers of the method

### O-22 Exact PT assumes E0 is the bag's lowest root; spin targeting breaks that — OPEN, owner decision (2026-10-15)

- **What.** Under spin targeting psi_0 is the lowest singlet, which need not be the bag's lowest root, so some SDs have
  h_dd = ⟨D|H|D⟩ below E0. An M_s = 0 open-shell SD often lies an exchange integral below its singlet. `make_en_scorer` drops an
  outside SD whose denominator h_dd − E0 is below `DIV_GUARD` = 1e-13 and counts it as `skipped_by_guard`. The deflated-LOO and
  Good-Turing scorers clamp max(h_dd − E0, 0) on bag SDs.
- **Evidence.** H8 at 1.9 Å: 2-10 bag SDs and 54-154 of about 2,200 coupled outside SDs had h_dd < E0 (hostile review
  2026-10-15). Pool-path runs of 2026-10-18 at ε₂ = 1e-3 Ha dropped none at [2Fe-2S] {10}, N2 10o or N2 14o, and 2,524–3,742 per
  run in the [2Fe-2S] {0} stress test (`experiments/spin_targeted_allocation_scorers_2026-10-16/README.md`).
- **Checked 2026-12-16** on the stored `scorer_diagnostics_*` files (local only). N2 (10e,10o) grid of 2026-11-20: for each admission
  threshold, 99 of the 756 exact-PT b_min runs drop candidates, all in round 2: 4,374 in total, at most 95 in one run, 86 % of
  them at 2.50 Å. The 252 exact-PT b_max runs per threshold and every [2Fe-2S] grid run drop none. N2 (10e,14o): 380 in 4 of 42
  b_min first runs; 54 in 9 of 66 runs of the 2026-11-29 ablation, all in its flat-draws arm; none in the b_max runs.
- **Affects.** The b_min level of the grids' decision tables and the 14o flat-draws ablation arm; size not measured. The b_max
  exact-PT headline curves of the three reports are not affected.
- **Do.** The denominator policy under targeting is the owner's choice (`docs/unsolved/spin_targeting_and_spin_traps.md`).
  `en_config` (two-state score, ≥ 0 by construction) exists. Its scorer keeps every configuration's dense H block for the whole
  run (`make_en_config_scorer`, `blocks_by_uid`): about 7.5 GB estimated at full N2 14o. Store the blocks sparse before such runs.

### O-33 Scores without amplitude access count SDs a state can never return — OPEN, owner decision (2026-10-22)

- **What.** A UCSF's SD list is its whole pair-excitation space; `utilcsf.make_Uvec_full` keeps zero coefficients. Without
  amplitude access `make_en_scorer` gives every unseen support SD weight 1 (`p_min` is not applied) and `make_residual_norm_scorer`
  sums over all of them. SDs of exactly zero amplitude are never drawn, so they score forever.
- **Evidence.** [2Fe-2S] (10e,10o) end-to-end cache at π/4: 3,500 of the 25,200 seniority-6 support SDs (13.9 %, in 94 of 210
  states) have |c| < 1e-14. N2 (10e,14o) fixed-reference angles: 93,790 of 867,542 cached coefficients at 2.50 Å
  (`docs/solved/2026-10-18_psi0_referenced_angles.md` § 2). At fixed caps other than π/4, 33 exact zeros remain (O-36).
- **Two readings.** (a) "No amplitude access" means the support known from the circuit's structure: the code is right and the
  method text must define the support that way. (b) The support is {d : p(d) > 0}: both scorers should drop p = 0, as the
  amplitude-access variant does through `P_MIN` = 1e-16.
- **Affects.** Every run with exact PT or `residual_norm` without amplitude access, including the headline of the three reports;
  size not measured. Admission's D_res scores the whole sector on purpose and is not affected.

### O-23 EN-CSF direct angles from couplings at SCF-noise level — OPEN (2026-10-15)

- **What.** The direct tier needs only |c1|, |c2| > `THETA_COEF_THRSH` = 1e-12 (`per_csf_thetas.py`), and θ uses only their ratio.
  Couplings at the SCF-residual level become O(1) rotations.
- **Evidence.** Exported `csf_pair_selection.csv` files (hostile review 2026-10-15). N2 2.50 Å, HF reference: 24 of 58 direct
  angles have |c1| or |c2| < 1e-6; these are single excitations that Brillouin's theorem sets to zero (c1 = c2 = 5.7e-9 gives
  π/4). [2Fe-2S]: 294 of 885 direct angles involve |c| < 1e-6, 201 of them with |θ| > 0.3 rad. Since O-31 each such row
  rotates by at most the cap.
- **Affects.** Every en-csf run; the measured cases are HF-referenced, as is the N2 seed of the three reports. Energy effect not
  measured; no test asserts that noise-level couplings get no direct angle. Related: `docs/unsolved/pt_angles_reference_choice.md`.

### O-24 A warm-started round solve can stay in the previous psi_0's spatial symmetry — OPEN (2026-10-15)

- **What.** Each round starts the eigensolver from the previous psi_0, padded with zeros. With symmetry-adapted orbitals H is
  block-diagonal by irrep, so when the lowest root changes irrep the start has no overlap with it.
- **Without spin targeting** (PyCI `op.solve(c0=...)`): on H8, 15 of 50 checkpoint solves trapped (5 to 120 mHa); synthetic N2 10o
  bag sequences up to 936 mHa. No stored round summary shows the signature (E0 rising between rounds; 11,409 files scanned).
- **With spin targeting** (every current study): `singlet_ground_state` adds a fixed random vector of equal weight
  (`SINGLET_SOLVE_START_PERTURBATION` = 1); 0 of 120 solves trapped across geometries. This makes a trap unlikely, not impossible,
  and a trapped singlet passes the ⟨S²⟩ check. Tests in `test_suite/test_spin.py` (the warm start in another block is a long test). A block-wise warm start was tried on
  2026-10-19 and withdrawn: ARPACK's tolerance is relative, and it still trapped 386 mHa high.
- **Affects.** psi_0 steers admission, allocation and rebuilt angles, so a trap would change the sampled set. The final solve is
  cold, so its own energy is not trapped.

### O-21 The CSF-span screen keeps weights below its solver's accuracy — OPEN (2026-10-08)

- **What.** Fixed-sector runs may drop CSFs whose weight in the CSF-span ground state is below a cut
  (`--csf_span_weight_threshold`; refused with admission). The production screen (`csf_span_screen.py`) solves with ARPACK
  `eigsh(tol=1e-10)`, a relative eigenvalue tolerance never measured against a 1e-12 weight cut (amplitudes of 1e-6).
- **Evidence.** The notebook screen (`hamiltonians/N2_at_different_stretch_distances/14o/gs_seniority_14o.ipynb`, Davidson residual
  1e-5) gives sharply different 1e-10 and 1e-12 rows at 1.50 Å: 1,135 → 1,544 CSFs kept, floor 1.50 → 0.047 mHa. On 2026-10-29 the
  1e-12 screen dropped 237 / 152 CSFs with real FCI weight at N2 14o 1.50 / 2.50 Å.
- **Affects.** Fixed-sector N2 (10e,14o) runs screened at 1e-12, including the fixed-sector ablation arms drawn in the 14o report
  (declared in git cf8677c80 `studies/n2_14o_window0-13_ablation_and_hyperparameter_tuning.toml`; its blocks are now in `studies/n2_14o_window0-13_rounds_and_shots_decided_during_the_run.toml`). Admission runs are not screened.
- **Fix.** Solve to a residual well below sqrt(cut), then recompute. The weights file is named by its tolerance
  (`csf_span_weights_tol1e-10.npy`), so a new tolerance writes a new file.

### O-26 The EN-CSF "intruder" count is sign-only — OPEN, owner decision (2026-10-15)

- **What.** `[THETA]` `intruders_direct` / `intruders_donor` and the `intruder` column of `csf_pair_selection.csv`
  (`per_csf_thetas.intruder_coefficients`) flag a coefficient whose state lies below E_ref, whatever the gap. In multireference PT
  an intruder is a near-degenerate state (small |denominator| of either sign; Roos and Andersson, Chem. Phys. Lett. 245, 215 (1995)).
- **Evidence.** With the Ω_max reference the count saturates (H6 at 1.2 Å: 42 of 42 direct, 40 of 40 donor angles) and misses
  near-degenerate states just above E_ref (N2 2.50 Å HF row (2,7): c2 = −0.95, 0.22 Ha above, not flagged).
- **Affects.** Diagnostics only. **Options:** rename it (e.g. `below_reference`) and/or add a small-|denominator| count.

### 1.2 Baselines

### O-44 Random-CR baseline: protocol choices not checked against a reference — OPEN, owner decision (2026-11-20)

- **What.** `random_cr_sqd.py`: uniform random bitstrings, qiskit-addon-sqd's `recover_configurations`, lowest root in a product
  of strings. Environment, lock and the recovery convention are checked and committed (`b6109c4d`, `f73d5104`; tests in
  `test_suite/test_baselines.py`).
- **Open choices.** Carryover off; five iterations with the last one reported (the package reports its best iteration and stops
  early). The third choice, the appended aufbau determinant on [2Fe-2S] in the CASSCF frame, is answered for the [2Fe-2S] grid:
  `--reference_determinant` (`9c7623173`) and the AF-reference reruns
  (`experiments/latest_figure_refresh_2026-12-15/baseline_runs_with_fe2s2_af_reference.csv`, local only).
- **Affects.** The random-CR curves of the three reports. Closes when the owner confirms the two remaining choices.

### O-47, O-52 SQD baselines: what is left of the product-space and spin fixes — OPEN (2026-11-25/26)

- **Done.** Pooled strings U × U, the published closed-shell space (`--pool_alpha_and_beta_strings` in both scripts, `b6109c4d`). One
  split-spin solve, `standard_sqd.lowest_root_in_product_of_strings`. The soft singlet penalty λ(S²)², λ = 0.2 by default
  (`standard_sqd.DEFAULT_SOFT_SINGLET_PENALTY`, `a7a4d420a`); `--soft_singlet_penalty none` reproduces the any-spin rows.
- **Penalty form.** S² is projected into the space, (P S² P)² as in PySCF's `fix_spin`, not P S⁴ P (0.85 mHa higher ⟨H⟩ on the
  pooled N2 2.50 Å test strings). qiskit-addon-sqd 0.14.1 adds PySCF's linear shift instead. Other spins are penalized, not
  excluded: read the `S2` column.
- **Open.** (1) `sqdlab/baseline_states.ucj_sqd_state` does not rebuild a pooled UCJ-SQD state; it is listed as an issue (state
  analyses only). (2) sqdlab has no UCJ knob for the penalty: a UCJ run that `sqdlab.sweep` launches gets `standard_sqd.py`'s
  λ = 0.2 under an any-spin name. Current studies read penalized runs as `dir` entries. (3) `main.py --split_spins` solves in
  A × B; no reported QSENSE run uses it. (4) Which other differences from the package's workflow to remove (batches, best iteration,
  carryover, one random stream, dimension cap; `experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/NOTES.md`)
  is the owner's choice.
- **Affects.** The UCJ-SQD and random-CR curves of the three reports are penalized at λ = 0.2.

### O-48 Stored any-spin UCJ-SQD rows at N2 (10e,10o) 2.50 Å lie above the lowest root of their own space — OPEN, data (2026-11-25)

- **Evidence.** The stored split-spin calls of `experiments/N2_sweep_important_reruns/n2_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none`
  (local only), rerun on current code, give the same spaces. At 2.50 Å the stored one-root rows (2026-10-20) lie up to 3.7 mHa above
  the eight-root result (two repetitions), 13 µHa in the three-repetition curve
  (`experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/ucj_reproduction_check/`, local only). R-52's claim that
  a converged one-root solve finds the lowest root does not hold for these rows.
- **Affects.** Any-spin `ucj_variants.csv` rows of old reports. Nothing in the three reports: they draw the penalized reruns.
- **Fix, if wanted.** Rerun those rows with the current solve into a new folder.

### O-70 The UCJ preparation's SCF and unconverged CCSD depend on the thread count — OPEN; pinned in the (22e,16o) preparation (2026-12-17)

- **What.** With several BLAS/OpenMP threads, floating-point sums change order from run to run. An iteration that converges tightly
  does not notice. An iteration that wanders for hundreds of cycles, or stops at its cycle cap without converging, ends at a point
  that depends on that rounding. The code is `sqdlab.prepare_ucj` and `make_fcidump_and_ccsd.run_ccsd`.
- **Evidence** (2026-12-17, login node, `venv`; recipe `hf` = PySCF RHF, then `make_fcidump_and_ccsd.run_ccsd`, 300 cycles):
  - [2Fe-2S] (22e,16o) CASSCF dump, RHF DIIS with `max_cycle = 500` (the owner's choice for the UCJ baseline,
    `experiments/fe2s2_22e16o_baselines_ucj_hci_2026-12-17/README.md`; that folder is not on this disk). At 8 threads, 8 of 11 runs end at
    -116.13005390 Ha and 3 at -116.13080018 Ha, a different stationary point, after 215-399 cycles. At 1 thread, 6 of 6 runs give
    -116.1300539809 Ha after 308 cycles, bit for bit.
  - Same dump, Newton RHF, then CCSD: one run converged (-116.38831053 Ha, |T2| 1.965); a rerun did not converge within 300 cycles
    (-116.38836171 Ha, |T2| 1.986).
  - [2Fe-2S] (10e,10o) CASSCF dump (`fe2s2_10e10o_casscf_FCIDUMP_20260805`), the (10e,10o) UCJ baseline's recipe. The RHF is
    reproducible (-116.154924707682 Ha, 32 cycles, every run). The CCSD, unconverged at 300 cycles as in the baseline, is not: three
    8-thread runs give three different T2 (|T2| 1.06697, 1.07190, 1.07230; E spread 4.7e-5 Ha). Two 1-thread runs are bit-identical
    (|T2| 1.06852).
- **Affects.** Unknown, probably small. Each stored UCJ study used one cached bundle (`prepare` caches by FCIDUMP hash and reference),
  so its replicates share amplitudes. A bundle rebuilt elsewhere has different amplitudes and does not reproduce the stored draws:
  `standard_sqd.read_sample` refuses such a draw, because the sample identity holds the bundle's sha256. Converged and unconverged
  (10e,10o) CCSD gave the same SQD errors within seed noise (`docs/solved/2026-10-02_ucj_support_and_preparation_report.md` §7), which
  bounds the effect there. Not checked for N2.
- **Mitigation present.** `experiments/fe2s2_22e16o_baselines_ucj_hci_2026-12-17/prepare_ucj_rhf.py` sets every thread pool to 1 before
  importing numpy. Two rebuilds gave byte-identical bundles.
- **Proposed fix.** Pin the SCF and CCSD in `sqdlab.prepare_ucj.prepare` (and `make_fcidump_and_ccsd`) to one thread; both take seconds
  at these sizes. Existing cached bundles stay valid, since they are files. Not done: it changes what a fresh preparation returns, so
  it is the owner's decision.

### O-71 `prepare_ucj` accepts a frozen reference with an inverted occupied-virtual gap — OPEN, owner decision (2026-12-16)

- **What.** `sqdlab/prepare_ucj.prepare(reference='input')` freezes the FCIDUMP's orbitals as the CCSD reference. It does not check
  that occupied orbitals lie below virtual ones or that the CCSD correlation energy is negative. Every localized-orbital dump fails
  both.
- **Evidence.** `docs/solved/2026-10-02_ucj_support_and_preparation_report.md` § 9, change 3, never made. The `input` + CASSCF UCJ
  curve (3.6 to 0.7 Ha) samples the aufbau SD of a 10-electron-on-one-iron configuration.
- **Affects.** Nothing in the three reports: their [2Fe-2S] UCJ-SQD rows are in the RHF-basis frame `reopt` (checked in the
  baseline table). **Fix:** refuse `input` in those two cases.

### O-73 A rerun into a stored folder appends the cells the driver's resume key does not find there — FIXED (2026-12-20; corrected 2026-12-21; fix committed 2026-12-22)

- **What.** A generated block with `dir` (`sqdlab/config.py`, since `33daea8f8`) writes into the stored folder. `sqdlab/sweep.execute`
  launches every planned `sample`, `pp` and `full` call; the driver (`experiments/parameter_sweep_naive_grid_search.py`) then runs only the
  cells without a `success` row in the call's results directory (`load_completed_configs`, `filter_pending_configs`; key `config_to_key`
  with the seed, since sqdlab passes `--match-seed`) and appends their rows. The record of 2026-12-20 said every planned cell runs again;
  it does not. The `ucj` stage archives a failed call's folder and reruns the whole call.
- **Key.** A sample row's `sds_file` (in `sqdlab.columns.IDENTITY`) changes at every draw: `main_command` ends the name with
  `uuid4().hex[:8]`, and a redraw with the same seed gives the same determinants under another name. The driver's key leaves it out; a
  post-processing key keeps the name of the sample it read (`read_from`), which is stable while that sample stands.
- **Measured (2026-12-21).** Scratch N2 (10e,10o) block, one call of 4 cells, sample and pp stages: a plain rerun launched no `main.py`
  and left every line and sample file byte-identical; with one sample row deleted, only that cell was redrawn and only its new sample
  processed; with one pp row deleted, only that post-processing ran, from the same sample, to the same energy. Every generated block of the
  three studies, run read-only against the stored folders (1,340 driver calls; `joblib.Parallel` replaced by a counter, writes
  intercepted), would run only: (i) 50 N2 (10e,14o) sample cells the study declares and never ran (values of b and epsilon_1, and two
  blocks without a folder); (ii) the 25 sample cells of [2Fe-2S] `af_reference_uniform_spin_targeted_final_solve`, whose rows name
  `fe2s2_10e10o_casscf_FCIDUMP_20260805` while the study plans its byte-identical copy `fe2s2_10e10o_casscf_FCIDUMP` (the key holds the
  file name; sqdlab's frame holds both); (iii) 57 post-processing cells of the nine first N2 (10e,14o) blocks (`first_runs_of_the_new_loop`),
  whose samples are symlinks to the arms' `sampled_sds.txt`: that folder's `records_for_sqdlab.py` (2026-11-19) wrote the rows with the
  link's name, while the driver keys the resolved file (`couples_therapist`: `read_from = sd_file_path.resolve()`, since 2026-02-25).
  (i) and (iii) are in the extended cut, which whole-study runs skip since 2026-12-21 (`extended_cut = true`); (ii) is the
  manuscript's [2Fe-2S] fixed-sector list. A knob edited in a pinned block is a new key, so its cells are appended
  next to the old ones (at lambda = 0.2 since 2026-12-17, O-2 follow-up).
- **Fixed (2026-12-21; committed in 517de4051).** The post-processing call took every sample record whose file existed, failed ones
  included (`matchmaker`). A failed record names its sample file, and `main.write_sampled_sds` writes in place, so a `main.py` killed while
  writing leaves a truncated file. Reproduced: a sample row marked failed, with half its determinants kept, was post-processed next to its
  rerun (-109.04416 Ha against -109.04627 Ha), a second sample of one cell that `load._dedupe` keeps (different `sds_file`). `matchmaker`
  now skips records whose status is not `success`. No stored result changes: none of the 354 failed sample records of the three studies
  has its file. `sqdlab.load.load_runs` now refuses a cell and replicate with two sample files (it had averaged them as two replicates);
  the three studies have none (checked 2026-12-21).
- **Not changed.** A sample row deleted by hand leaves the post-processing row of the old sample next to the new one, which `load`
  now refuses: delete both, or leave a failed cell to the rerun. A `success` sample whose file is gone is neither
  redrawn nor post-processed (the pp call prints "SD file not found"); in stored data only a warm-up record, which writes no sample, lacks
  its file. A skipped cell does not gain outputs a rerun newly asks for (`--export-subspace-ground-states`, `--export-round-history` are
  not in the key). A failed sample call stops the sweep before any post-processing. The UCJ stage reruns whole calls (its driver writes
  one CSV per molecule when the call ends). A failed round solve counted as a success: O-75.
- **Fixed (2026-12-21, owner; committed 2026-12-22).** The key held no code version, and mapped rows written before a setting
  existed onto its current default (growth before 2026-10-07, the growth schedule of sector admission until 2026-11-17, booleans added
  later, the en-csf cap rule, references and donor sources, the cap magnitude, the pair order, the default rounds and shots policies), so
  rows of older code counted as done. Every row now records `code_fingerprint` (`code_fingerprint.py`: SHA-256 of the syntax trees,
  without docstrings, of `main.py`, the driver and every repository module they import; comments, spacing and docstrings do not change
  it), and `load_completed_configs` exits when the results directory holds a row of another fingerprint or none. The mappings, and the
  cap-rule directory check they made necessary, are removed; the studies in `studies/legacy_reference_runs/` and
  `studies/old_adhoc_and_neg/` name `7dde400c6`, the last pushed commit that has them. The loader still reads old rows
  (`sqdlab.registry`).

### O-74 Parallel cells of one grid call renamed each other's round files — FIXED (2026-12-21; committed in 517de4051)

- **What.** `main.py` (since `f1d23ddaf`, 2026-12-18) wrote the per-round files of a threshold-rounds run into `<output_dir>/rounds_so_far/`
  and swapped that folder in with `os.replace`. The cells of one driver call (`experiments/parameter_sweep_naive_grid_search.py`,
  `--n-jobs` > 1) share `output_dir`, so two cells ending a round together renamed each other's folder.
- **Failure.** Seen 2026-12-21 in the lambda 0.2 rerun of the [2Fe-2S] grid: one of 36 cells per call ended with `FileNotFoundError:
  rounds_so_far.writing -> rounds_so_far`, the call exited 1 and the sweep stopped before post-processing. The run's own outputs of the
  other cells were complete; a failed cell has none. Single-cell calls and `--n-jobs 1` cannot hit it. Stored runs predate `f1d23ddaf`.
- **Fix.** One folder per cell, `<output_dir>/rounds_so_far/<export stem>/` (`main.rounds_so_far_dir`), removed with its cell. Check: a 4-cell
  [2Fe-2S] grid call with `--n-jobs 2` and `--n-jobs 1` succeeds and writes identical CSV and npz outputs apart from the `rebuild_seconds_*`
  timing columns. The first version also removed the shared parent with the last cell; the review of 2026-12-21 found that this can race
  another cell's first write (its `makedirs` creates the parent, then the cell's folder), so the empty `rounds_so_far/` now stays.
  Check: the 4-cell N2 (10e,10o) scratch call of O-73 with `--n-jobs 2` leaves only the empty `rounds_so_far/`, at the same energies; the
  long resume test (`test_main_end_to_end._outputs`) asserts that the folder is empty.

### O-75 A failed round solve ended the run as a success — FIXED (2026-12-21; committed in 517de4051)

- **What.** `utils_sample_reallocation_optimized.adaptive_sample` caught any exception of a round's solve (`MemoryError` included) as a
  "diag hiccup". Under the threshold policies the run then ended with `stop_reason` `no_ground_state`, wrote its outputs and exited 0, so
  the driver recorded a success and no rerun redid it; under a fixed number of rounds the next round's adaptation silently fell back to
  uniform shots.
- **Fix (owner, 2026-12-21: no silent failures).** A failed solve raises: `main.py` exits non-zero and the cell is recorded as failed,
  which a rerun redoes. `NO_GROUND_STATE` is gone, and a later round without a ground state to score against raises too.
  `test_a_round_whose_solve_fails_stops_the_run_with_its_error` checks the raise. No stored run ended so: none of 38,025 stored
  `round_summary_*` files has `no_ground_state`, and no `diag hiccup` line is in the stored `.log`, `.out`, `.jsonl`, `.stdout` and `.err`
  files (2026-12-21).

### 1.3 Owner decisions on code

### O-67 The default cap of kept couplings is per process, not per machine — OPEN, owner decision (2026-12-10)

- **What.** The fix (§2) keeps each bag SD's couplings to the outside across rounds, bit-identically, up to
  `--residual_couplings_kept_across_rounds_gib` (default 4). The cap bounds one process. Several runs at the default can pass the
  laptop's 24 GB.
- **Evidence.** N2 (10e,14o) 2.50 Å, default against off, run together: peak footprint 10.5 GB against 4.1 GB. Keeping every
  coupling at 2.50 Å needs about 4.8 GiB (20.6 kB per bag SD). The Trillium sweep keeps 64 GiB per run (`42fe2cae1`).
- **Do.** Pass the value explicitly. When running several processes, budget cap × processes.

### O-40, O-61 The legacy energy-loop pair order (R0, `global_energy_lowering`) — OPEN, owner decision (2026-11-17)

- **What.** main.py's default order is `fermi_level_distance` since `eab826b9d` (2026-11-19). R0 stays by name so stored records
  rerun bit for bit; a record or UCSF cache key without an order means R0 (`csf_ucsf_cache.ucsf_cache_key`). Its secular-equation
  twin `global_energy_lowering_from_secular_equation` is fast but not bit-identical: N2 10o 0 of 512 states differ; [2Fe-2S] 10o
  at π/5 2 of 512 (smallest overlap 0.960), at π/4 226 of 512 (0.917); N2 14o screened 2-5 per geometry (0.9977).
- **Cost of R0.** Warm-ups of 575-581 s (N2 10o) and 667 s ([2Fe-2S] 10o) on one core; 11,697-20,267 s per screened N2 (10e,14o)
  geometry on 5 cores. `select_ia_pairs_parallel._process_one_csf` still builds a θ = 0 UCSF per (CSF, pair) that it does not
  need (O-61; the sector-local workers no longer do, O-60).
- **Trap.** The sweep driver and sqdlab fall back to R0 when a study declares no `pair_order` (one warning per study). Every study
  must declare its order.
- **Owner decision.** Whether R0's slow solver goes (owner, 2026-11-17: keep only the fast one). Replacing it under the same name
  and key would change the states whenever an entry is rebuilt. Also unreachable from `main.py`: the builder's
  reorder-against-psi_0 options (`psi0_referenced_angles.py`).

### O-51 The estimated-error stop is parked on a branch, yet sqdlab and two studies on `main` declare it — OPEN, owner decision (2026-11-25)

- **What.** The stop on the estimated error δ (`--rounds_policy_estimated_error_threshold`) lives in commit `e2a081ec` on branch
  `estimated-error-stop-and-second-order-energy` (worktree `../seniority-sqd-estimated-error-stop`). Owner, 2026-11-25: a promising
  future direction, not current development. Plan:
  `docs/unsolved/extensions_and_future_plans/plan_2026-11-24_stop_on_the_estimated_error_and_second_order_corrected_energy.md`.
- **Defect.** `sqdlab/registry.py` declares the knob (token `E2le`) and `studies/old_adhoc_and_neg/{n2,fe2s2}_10o_stop_on_the_estimated_error.toml` are on
  `main` (`9c7623173`), but neither `main.py` nor the sweep driver has the flag. The registry test that failed for that
  reason (`test_sqdlab_registry.py`, run 2026-12-16) was removed with the suite on 2026-12-20 (O-72); those studies still cannot be
  sampled on `main`.
- **Owner decision.** Merge the branch, or move the knob to the legacy registry until then.
- **Why promising** (one seed, no verdict): the estimate over the true error before rotation is 0.90-1.09 on N2 and 0.68-0.82 on
  [2Fe-2S]; the [2Fe-2S] underestimate must be understood before δ is trusted there.

### 1.4 Engineering

### O-27, O-30, O-42, O-62 Review leftovers of sector admission and psi_0-referenced angles — OPEN (2026-10-15 to 2026-12-06)

None of these changes a stored number.
- O-30: a kept pair selection is checked against the run's CSF list (fingerprint, `psi0_referenced_angles.py`), not against the
  cached UCSF supports, so a mismatch raises at the first admission round instead of before round 1.
- O-30 memory: `InterleavedDeterminantVector` copies the bag's occupations in every EN-scored round (about 0.9 GB at 4M SDs);
  the `per_csf_thetas._diagonal_energy` memo is never freed. The dense `make_Uvec_full` scratch is gone (O-59).
- O-27: an exception in admission scoring (e.g. `MemoryError`) ends the run, while a failed round solve only degrades it (read
  2026-10-15, not rechecked). Spin targeting rebuilds S² from the whole bag at every singlet solve (2.9 s, about 3.7 GB peak at
  4.0M SDs) and runs ARPACK through a Python `LinearOperator`, about 2× slower than PyCI's `op.solve` on 63.5k SDs.
- O-27: `sqdlab/figures_diagnostics.error_vs_funded_ucsf_states` and `sector_rounds` take each system's largest budget without the
  study's selection, so an arm not run at that budget is left out silently.
- O-42 (2): the sweep driver does not refuse what `main.validate_arguments` refuses under admission (a pair order not computed from
  the sector alone, a pair window wider than the CSF window). Each fails fast in `main.py`.
- O-42 (4): the `residual_norm` and `en_config` scorers do not read the round's residual (`round_residual_outside_bag`);
  `residual_norm` builds a second PyCI operator over the bag (same numbers to 5e-13; cost only).
- O-42 (6): the phase check of `sqdlab/preparation_states.py` uses rows with a recorded capture fraction, which runs without a pool
  never record, so it checks 0 states there without saying so.
- O-42 (7): only seed states are checked to list their sector's whole SD set; states built at admission are not, though D_res sums
  over the whole set (it held in every case run).
- O-62 (= O-42 (5)): the psi_0 rebuild computes ⟨U|H|U⟩ of every rebuilt state with one PyCI operator each
  (`csf_span_screen.ucsf_diagonal_energies`) and stores it in the rebuild cache (`energies`); nothing reads it. Dropping it changes
  every new rebuild file, and `test_psi0_referenced_angles.py` read the field (removed on 2026-12-20; at `3f90238c6`).

### O-38 The UCSF emulation builds a dense U from dense matrix exponentials — OPEN, stretch goal (2026-11-16)

- **What.** `utilcsf.make_and_apply_U_matrix` forms U = Π_k exp(θ_k G_k) as a dense M × M matrix with `scipy.linalg.expm`, cost
  O(P·M³) for P pairs; M is the number of pair placements (2,002 at the N2 (10e,14o) seed, 4,368 for a (22e,16o) seniority-0 sector).
- **Evidence.** Review 2026-12-04 (D6): G³ = −G held exactly on 6e/7o at seniority 0 and 2, and the closed form
  Π(1 + sin θ G + (1 − cos θ) G²) v matched the dense product to 0.0. 225 `expm` at M = 2,002 took 11.8 s.
- **Why open.** The closed form changes last bits, so the bit-identical work of O-60 left it out.
- **Test, if taken up.** Reproduce today's UCSF caches to round-off. O-8 applies: a code change does not invalidate stored caches.

### O-68, O-69 The residual's operator builds: one core, and growth copies — OPEN, stretch goal (2026-12-10/12)

- **What.** `residual_outside_bag` and `ResidualOutsideBagAcrossRounds` build PyCI operators block after block in one process.
  PyCI threads change the order of the generated SDs: with 8 threads D_res differs by 3.7e-15 relative on 6,495 of 7,828 sectors
  (N2 (10e,14o) 1.10 Å, round 17). These operators, and those of `pyci_coupling_to_bag` and `configuration_hamiltonian_blocks`,
  still grow by copies (about 0.3 GB per 4,096-row block at (22e,16o)); only the subspace solves use reserved room (O-69, §2).
- **Proposed.** Build the blocks' (destination, value) arrays in worker processes and add them in block order with the same SciPy
  loop. It helps one run's wall time only, not a sweep that already fills the cores.
- **Acceptance.** Byte comparison on stored round bags at 1 and N workers
  (`experiments/residual_couplings_across_rounds_o67_2026-12-10/check_against_residual_outside_bag.py`, local only).

### O-66 The final `[SPIN]` line's memory grows with the subspace and precedes the printed energy — OPEN, low (2026-12-07)

- **What.** `main.py` computes `[SPIN]` with `spin_expectation_of_pyci_state` after the final solve: about 640 B and 10-20 µs per SD
  (297,664 random (22e,16o) SDs: 6.6 s, 190 MB). The final energy is printed after it, so a failure there loses the printed energy.
- **Why not fixed.** Post-processing only; moving the energy line changes the stdout order the driver parses.

### O-34 Report plotting review items — OPEN, stretch goal (2026-10-26)

None changes a number.
- Legend entries are built as strings and parsed back (`plots.label_parts`, `part_kind`, `COMMA_NAMES`). A wrong guess moves a part
  that tells curves apart into the box above the figure, silently. Proposed: entries carry their parts as data (name, family,
  parts keyed by column); acceptance is a zero-difference dump of every legend, box and caption.
- Module state: `figures_shared._STUDY`, `_SPIN_TARGETED`, `_SECTOR_KINDS`, `_REPORT_PREFIX` and `plots.UNNAMED_ANGLES` are module
  globals set and reset by `figures.run`.
- Replicate counts are formatted in three places (`plots.replicates_text`, `figures_shared.count_lines`, `seed_lines`).
- A log axis spanning one decade tick shows one label (`loglog` sets `NullFormatter` on minor ticks); a fix would change every such
  axis and waits for the owner.

### O-35 Ablation "Result" sentences pool rows that differ only in a panel-row knob — OPEN, report text (2026-10-28)

- **What.** `sqdlab/provenance.paired_result_text` writes one sentence per `curves_by` value. The N2 (10e,14o) `rounds` ablation of
  `studies/old_adhoc_and_neg/n2_14o_window0-13_end_to_end.toml` has `sector_selection` as a panel row, so its sentence mixed two arms (12 admission rows
  give a geometric mean of 0.905, the 21 rows of both arms 0.923; the sentence said 0.92).
- **Affects.** Caption text of the old fixed-round ablations. Nothing in the three reports: their ablation tables are empty.
- **Fix.** Group effects and tests by every panel-row knob as well as `curves_by`.

### O-16 Paired statistics count ties wrongly — OPEN, analysis (2026-10-06)

- **What.** `sqdlab.stats.paired_effect`: a contrast whose pairs are all tied gets p = 1.0 and stays in the Benjamini-Hochberg family;
  `win_rate` is `(d < 0).mean()`, so ties count as losses.
- **Affects.** The fixed-round ablations (`sqdlab/ablate.py`); every [2Fe-2S] MP2 contrast of the important reruns is all ties
  (O-3). Nothing in the three reports: their `ablation_tests.csv` are empty, and the grid analysis
  (`rounds_decided_during_the_run.paired_effect_of_levels`) counts ties apart.

### O-50 No report mode recomputes one analysis's tables — OPEN, stretch goal (2026-11-25)

`python -m sqdlab.report --only figures_and_tables` redraws from stored csv files (about 80 s for the N2 grid) and refuses when an
input is newer. A change to one table needs the full report (about 10 min for the N2 grid's 17,920 runs). If taken up: recompute
only the analyses whose inputs or keys changed; test that the output equals the full report, file by file.

### O-54 The by-round baseline figures fail with baseline states but no UCJ-SQD state — OPEN (2026-11-27)

`sqdlab/figures_subspace_states_and_round_scores.draw_baselines` selects `ucj[ucj.shots == shots]`. When only HCI states were
rebuilt the frame has no `shots` column, and the report stops with `AttributeError` after removing the earlier report's outputs.
Hit by `studies/old_adhoc_and_neg/fe2s2_10o_end_to_end.toml` on 2026-11-27. Fix: an empty selection when the column is missing, and a test with
HCI-only baseline states.

### O-12 Small sqdlab items — OPEN (2026-09-30)

- `sqdlab.store.read` returns an empty frame for a misspelt csv name.
- `sqdlab.sweep.cache_key` uses the cache module's key functions but repeats `main.py`'s resolution of knob values into key fields.
- `report._remove_earlier_outputs` deletes the generated folders of whatever directory it is given, with no check that a report
  wrote them.
- The FCI cache lives under the study's `output_dir` (`references.study_references`), whatever `--output-dir` the report gets.

### 1.5 Tests that fail

### O-53 Tests read stored π/4 runs whose UCSF cache entries are in quarantine — RESOLVED 2026-12-19 (opened 2026-11-26)

- **What.** The cache cleanup of 2026-11-26 moved the π/4 UCSF entries to `experiments/_ucsf_cache_quarantine_2026-11-26/` (local
  only; `experiments/ucsf_cache_cleanup_2026-11-26/restore.py` restores them).
- **Status.** Three state tests were repointed to the π/5 run of 2026-11-18 (`c2d786bbf`). Twelve tests of
  `test_suite/test_but_why_lib.py` still fail with `StateCacheMiss` (run 2026-12-16): they read
  `experiments/N2_sweep_end_to_end_2026-10-22`, whose entries are in quarantine.
- **Owner decision.** Restore those entries or repoint the tests. Do not weaken the tests.
- **Resolved 2026-12-19 (owner).** Neither: the first pass on QSENSE that these tests served became frozen tables in the merged
  `notebooks/but_why.ipynb` (`notebooks/but_why/first_pass_tables_2026-10-30/`), because its adaptive runs cannot be regenerated
  (options removed on 2026-11-18). `test_but_why_lib.py` and `notebooks/but_why_lib.py` left Git (local copies kept); since
  2026-12-20 the test file is in `experiments/but_why_2026-12-18/` (local only), where pytest does not collect it. The quarantined
  entries are untouched.

### 1.6 Gotchas

### O-8 The UCSF cache does not invalidate on code changes — OPEN, gotcha (2026-09-29)

The UCSF key encodes inputs, not the implementation of `per_csf_thetas.py`, `utilcsf.py` or the pair orders. `CACHE_VERSION` = 2
(`970c2eaa`) is bumped by hand; angle-rule changes add key fields instead (`en_csf_angle_cap`, `en_csf_angle_cap_magnitude`,
`en_csf_angle_donors`, `seed_reference`, `ucsf_pair_excitation_order`). When you change how a UCSF is built, add a key field or bump
the version; otherwise stored entries are read as if built by the new code (R-40, O-38).

### O-9 The rotation's variational assertion fails at loose eigensolver tolerance — OPEN, avoided (2026-09-14)

`orbital_rotation_utils.run_rotation_and_report` asserts E_rot ≤ E_before + 1e-8. 3 of 24 configurations at tol 1e-4 / 1e-6 raised
`AssertionError`, and 5 more at 1e-4 in the rerun (`docs/reference/adaptive_scorer_gauge_and_floors.md` § 6). Keep
`--eigensolver_tol` at 1e-8 or tighter; the current studies pass 1e-8.

### O-37 An unconverged orbital rotation ends at a point that depends on SD order — OPEN, reproducibility caveat (2026-11-02)

`micro_casscf` stops at `--rotation_max_macro 20` unconverged in most cells (444 of 504 in the FCI-sampling study,
`experiments/sampling_from_fci_and_sector_projected_fci_2026-10-30/README.md`). 5 of 17 control cells differed from the record by
4e-7 to 3e-6 Ha; one traced cell lands 2.9e-8 Ha from the record in the record's SD order and 1.5e-6 Ha in sorted order. At most
about 0.003 mHa on any after-rotation energy; before-rotation energies agree to 9e-14 Ha. Compare after-rotation energies across
codes at 1e-5 Ha, or in the same SD order.

### O-19 `--nparal 15` deadlocked the pair selection at 14 orbitals — OPEN, gotcha (2026-10-06)

The warm-up call with `--nparal 15` deadlocked the forkserver pool of `select_ia_pairs_parallel` twice at N2 (10e,14o), under R0.
Cause not investigated. The 14o studies set `cores = 6` (`docs/investigations/README.md`, the N2 14o window-floor entry).

### O-15 `_distribute_uniform` gives every remainder to the same lowest-index states — OPEN, minor (2026-10-06)

`utils_sample_reallocation_optimized._distribute_uniform` hands extra shots to the first states in fixed index order (ordered by
seniority), the same states every round. With the retired spread exploration, at 1e4 shots, N2, R = 9: one shot to 278 of 466
states every round (commit `437cf4b8d`, `docs/solved/2026-10-04_exploration_share.md`). Left unfixed on purpose: a change moves
round 1 of all stored data. Since 2026-11-17 a round with fewer shots than active states is refused where known at setup, and
`adaptive_sample` stops when admission makes it so.

### O-4 Occupations assume M_S = 0 in `main.py` — OPEN, acknowledged limitation (2026-09-29)

`occs = (NELEC // 2, NELEC − NELEC // 2)` with the comment "this is lo-key a bug, we shouldn't just assume spin zero". The rotation
path refuses MS2 ≠ 0 (`NotImplementedError`). Every shipped system has MS2 = 0, so no data are known to be affected.

### O-10 Stale help text — OPEN, documentation (2026-10-06)

`--en_bandit_window` and `--en_bandit_beta` say they apply to `en_bandit_loo` and `en_bandit_block` only; `main.py` passes both to
`en_bandit_loo_goodturing` too, which uses the window. (The other stale texts were fixed in `8b0a618b` and `f688d8f5e`.)

### 1.7 Old data, retired scorers and disputed records

### O-6, O-7 EN-bandit scorers: zero is absorbing, and the block leave-out signal is below float64 — OPEN, design (2026-09-14)

- O-6: a state with zero shots has no new SDs, its score is exactly 0 (early returns in the `g_hat_fn` of the three bandit scorers),
  so it never gets shots again at β = 0. At round 9, 99.2 % (LOO) and 99.6 % (block) of scores were exactly zero. Mitigations
  `--en_bandit_skip_unfunded` and the Good–Turing scorer (`447ad428`) were never shown to beat uniform
  (`docs/31_RESULTS__NEGATIVE_RESULTS.md`).
- O-7: removing 1-10 SDs changes the energy by about 1e-13 Ha or less at every tolerance from 1e-4 to 1e-14 (tag
  `investigations-2026-09-30`, `docs/old_investigations/adaptive_scorer_investigation_handoff.md`, table 1b).
- **Affects.** Nothing in the three reports; these scorers are refused under the threshold rounds policy.

### O-3 Every [2Fe-2S] MP2 (`--orbene_source broken`) run lands on one energy — DISPUTED cause (2026-09-14)

Every MP2-RHF record reports −116.501403315 Ha although the sampled sets differ tenfold
(`docs/reference/adaptive_scorer_gauge_and_floors.md` § 6). In the reruns of 2026-10-01..03 every [2Fe-2S] MP2 run, uniform
included, sits 15.78 mHa above the singlet FCI with ⟨S²⟩ = 30, so every MP2 contrast is exactly 1. Explained as convergence to a
high-spin eigenstate (no spin targeting then), not as a post-processing error; no root-cause test recorded. Nothing in the three
reports.

### O-5 MP2 near-degeneracy clip threshold: the records disagree — DISPUTED, owner decision (2026-09-30)

`b5916a3a` changed `near_degenerate_thrsh` from 1e-4 to 1e-5 Ha. The code (`utilcsf.py`) and
`docs/reference/mp2_orbital_energy_policy.md` say 1e-5 is intended. `sqdlab/legacy/history.py` `CODE_CHANGES["mp2_clip_threshold"]`
calls it a regression ("1e-4 is the intended value") and still tags affected MP2 rows as stale. One record must be changed. MP2
angles are not used in the three reports.

---

## 2. Fixed and closed

One row per item. Pitfalls an agent could repeat are spelled out. Dates are fix dates; commits are on `main`.

| id | bug | fix | stored data it can affect |
|---|---|---|---|
| R-1 | UCSF pair order was a random draw: ARPACK started from a random vector, and near-tied lowerings reordered non-commuting pair rotations ([2Fe-2S]: 144-153 of 512 states differed between cold runs) | `970c2eaa` (`select_ia_pairs_parallel.lowest_eigenpair`, `order_by_improvement`, `CACHE_VERSION` = 2) | every UCSF result before 2026-09-25 is one random draw of the order |
| R-2 | PyCI and Helm determinant sign conventions were mixed in exact PT and `en_bandit_loo` (max \|Hc − E0c\| = 0.159 Ha; 84 % of couplings² off by more than 10 %). Pitfall: convert with `pyci_to_interleaved_phase` before mixing PyCI vectors with interleaved SDs | `802f1d7a`; `test_determinant_conventions.py`; `docs/reference/adaptive_scorer_gauge_and_floors.md` § 1 | `en` and `en_bandit_loo` runs before 2026-09-14 |
| R-3 | R-2 was first misread as a float64 round-off floor | docs corrected | conclusions about `_sigma_d` round-off on the tag `investigations-2026-09-30` are wrong |
| R-4 | N2 1.50/2.50 Å FCIDUMPs were built on an internally unstable RHF (at 2.50 Å the stable RHF lies 253 mHa lower) | `af853509` (`--stabilize`) | old and new 1.50/2.50 Å files are different Hamiltonians (active-space FCI +3.1 / +30.3 mHa): never pool them |
| R-5 to R-9 | en-csf reference and donor table, 2026-09-19..24: psi_ref searched in a larger CSF space than sampled (R-5); donor table built with `l_pair_ex=True` (R-6); psi_ref's own angles missing from the donor pool (R-7), then seeded up to about 2.08 rad (R-8, clipped at ±π/4); `connected_donor_seniorities` one-directional (R-9) | `d5f0eabf`, `752b740b`, `447ad428` | en-csf runs before 2026-09-24 |
| R-10 | en-csf pool pruned by MP2 amplitude magnitude | `1080cab1`; a nonzero `--mp2_ampld_thrsh` is refused | none known |
| R-11 | seniority-2 spin enrichment dropped the sampled SD (`recursive_flips` returned only the last flip generation; 214 of 813 Ω = 2 occupations spin-incomplete) | `caf1c0ae` | every result with `--enrich_samples` before 2026-09-24 |
| R-12 | `--enrich_samples` was silently skipped on the read-only and adaptive paths | `a8c58069`, `1d0c236b` | runs between 2025-12-01 / 2026-03-10 and 2026-05-20 |
| R-13 | clairvoyant allocation: a key mismatch gave one sample per state and ignored the cutoff | `2c88d515`; the clairvoyant allocations were removed in `ccb4dcf8` | results before 2026-02-19 |
| R-14 | the adaptive round-0 fallback used the prior instead of uniform | `e7fba64a` | adaptive runs before 2026-03-29 |
| R-15 | a failed round solve left a stale, wrong-length ground state for the next round | `ac2d81ad`; test in `test_scorer_gauge.py` at `3f90238c6` (since 2026-12-20 a failed solve ends the run, `test_sampling_and_rounds.py`) | unknown |
| R-16 | the `en_bandit_block` leave-out solve ignored the eigensolver tolerance | `ce8462eb` | block runs before 2026-09-14 |
| R-17, R-35 | SD keys. R-17: the read-path key `int(np.sum(sd))` collided for every SD with the same electron count. R-35: the read-path key (α << norb) \| β differed from the interleaved keys of sampling and enrichment: duplicates (13 % inflated dimension on one N2 2.50 Å file) and collisions (316 of 20,293 dropped, energy up to +0.016 mHa). Pitfall: use one key, `main._sd_to_decimal` (interleaved), everywhere | `_sd_to_decimal` (before 2026-07-18); `6efe9a0d` (`test_determinant_conventions.py`) | results reprocessed from stored samples with `--enrich_samples` before 2026-09-29 |
| R-18 | orbital energies came from a closed-shell HF reconstruction, wrong for open-shell or active-space FCIDUMPs ([2Fe-2S]) | `879a9ade` (`fcidump_orbene.py`, sidecar first), `1eef9732`, `bcfcd8bf` (fail loud) | [2Fe-2S] MP2 before 2026-06-04; the old path survives as `--orbene_source broken` (O-3) |
| R-19, R-20 | `make_fcidump_and_ccsd.py` reran `mf.kernel()` on FCIDUMP input, so UCJ was built in a new HF basis (R-19); `--freeze_orbitals` then raised `NameError` (R-20) | `1d0c236b`, `af853509`; UCJ rotated to the input basis (`sqdlab/prepare_ucj.py`, `d42d5eb8`) | [2Fe-2S] UCJ data built on the reoptimized FCIDUMP |
| R-21 | two `Helm_between_CSFs` implementations, chosen by call path | `79635540` | stated equivalent for `lrdm=False` |
| R-22 | `parse_csfs_from_stdout` read the last "Total # of CSF states" line, a donor sector's size | `447ad428` | `num CSFs` of en-csf JSONL rows before 2026-09-19 |
| R-23 | output names omitted bandit window, β, tol, enrichment and amplitude access, so runs overwrote each other's exports | `1d0c236b` | ambiguous joins in old notebooks |
| R-26 | resume-key drift reran [2Fe-2S] MP2-RHF `block` and `uniform` cells | old files archived (that archive folder is gone) | mixed regimes in that sweep |
| R-27 | a notebook compared the pre-enrichment round E0 with uniform's final energy | notebook fixed | an early "`en` behind uniform" reading was wrong |
| R-28 | the [2Fe-2S] FCI reference was a spin-contaminated `direct_spin1` root, 4.6 µHa too high | `direct_spin0` reference −116.5171803042 Ha | errors quoted before understated by 4.6 µHa |
| R-29 | DMRG energy was the Davidson value, not ⟨MPS\|H\|MPS⟩; SZ-mode DMRG converged to a quintet or septet at 2.50 Å | notebook uses ⟨H⟩ and SU2 mode | reference-state notebook only |
| R-36 | psi_ref's own pair angles used the raw first-order ratio c2 (up to 1.37 rad at N2 2.50 Å): the SQD ground state was a triplet at every budget up to 1e7 shots | `d599f783` (`clip_to_quarter_pi`); superseded by O-31 | en-csf runs before 2026-09-29 whose reference's own angles exceed π/4 |
| R-37 | `--orbene_source auto` fell back silently to diag(H1) eigenvalues, which are not orbital energies | `22c2bbba` (`auto` and `sidecar` stop without a sidecar; `diag_h1` only on request, deprecated); `docs/reference/mp2_orbital_energy_policy.md` | MP2/EN runs on FCIDUMPs without a sidecar |
| R-38, R-52, R-57, O-49 | split-spin solver (product of alpha and beta strings). R-38: PySCF `SelectedCI` stopped silently at 100 Davidson iterations ([2Fe-2S] `reopt` UCJ 3.7 to 9.4 mHa too high). R-52: one root does not converge when the lowest roots of a spin-mixed space lie a fraction of a mHa apart (16 of 60 configurations failed). R-57/O-49: eight roots of a 16-SD space do not converge (pyscf reported a spurious root 29.7 Ha too low), and the first dense fallback passed a strided view to PySCF (⟨H⟩ = −84.52 Ha against −108.163535 Ha). Pitfall: lowest of `SPLIT_SPIN_DAVIDSON_NROOTS` = 8 roots, 1,000 cycles, raise when not converged, dense up to `DENSE_SOLVE_MAX_DIMENSION` = 400, contiguous vectors | `78587940f`, `05041e76`, `a7a4d420a` (`standard_sqd.lowest_root_in_product_of_strings`) | [2Fe-2S] `reopt` split-spin rows before 2026-10-07 (not re-solved); one-root rows can sit above the lowest root (O-48) |
| R-39 | ffsim's `BitstringType.STRING` is beta then alpha; `standard_sqd.py`, `revert_and_interleave` and `pretty_print_bitstring` read alpha first | `78587940f` (`ffsim_string_to_alpha_beta`) | none for the spin-free (5,5) systems (the swap gives the spin-flipped set, same energy); `--sample_only` files written before hold spin-flipped SDs |
| R-40 | `utilcsf.make_pair_ex_space_fast` applied the sign of a reverse (vmo → dmo) pair move once per SD, (−1)^n instead of −1 | `78587940f`; `test_csfs_and_ucsfs.py` | latent: 0 reverse rows in stored data; the cache key does not encode this code (O-8) |
| R-41, R-42 | sqdlab: the cache warm-up sampled a fixed 1,000 shots (fails with more states); the report's FCI reference built an explicit sparse H (killed at 4,008,004 SDs, 109 GB) | `3de808b8` (smallest declared budget; matrix-free `direct_spin1` above `MATRIX_FREE_MIN_DETS` = 1,000,000) | none |
| R-43 | `--exploration` was spread over all rounds, and its slices went to the same states every round | retired 2026-10-07 (accepts only 0; the round-1 share is `--first_round_uniform_frac`) | the narrow-grid exploration results (deleted) |
| R-44 to R-46, O-17 | gradual sector growth: phantom initial sectors opened their neighbours early; approximate scorers never sampled sectors opened later; `_step<k>` was missing from old file names | 2026-10-07 (branch `sector-growth`); growth itself removed in `36eededbb` (2026-11-18). Successors: `SCORERS_BLIND_TO_NEVER_SAMPLED_STATES`, `sqdlab.layout.parse_round_file` reads old `_expand` names as step 2 | growth runs only |
| R-47 | `main.py` passed `adaptation` twice, so every adaptive run raised `TypeError`; unit tests missed it | `ae2ba4d05`; `test_main_runs_an_adaptive_sample_end_to_end` | none |
| R-48 to R-50 | the 14o notebook helper (`hamiltonians/N2_at_different_stretch_distances/14o/utils_gs_sector_seclection_cheating.py`) returned ECORE and a NaN vector for a mask without SD 0, stalled without the S² shift in its preconditioner, and never checked Davidson convergence | `75f73bfe` | none found (N2 truncated energies rechecked) |
| R-51 | `ucsf_support_residuals` built the whole support × support block (700 candidates: 193M stored entries, 5 % used, about 10 GB). Pitfall: put the smaller side (usually the bag) in the operator's rows | `36785f52` (residuals identical) | none (cost) |
| R-53 | score-driven rounds: the float split of `_distribute_weighted` misplaces shots from about 2^52 and fails past 2^63 | `_shots_of_round` refuses past 2^63 − 1; exact integer split above 2^40 (`a7a4d420a`, threshold lowered in `ae205a2b5`) | none: no stored run total above 4.6e10 shots |
| R-54, O-63 | export file names passed 255 bytes and `main.py` failed after the last round | `validate_arguments` refuses before any work (`export_file_names_over_the_limit`, `a7a4d420a`); token `res_norm`; the seed's short name `--seed_reference_name` (`ae205a2b5`) | none. With the canonical (22e,16o) FCIDUMP name a seed name may have at most 22 characters |
| R-55, R-56 | the sweep driver passed `--shots None` under the threshold rounds policy and launched configurations `main.py` refuses (R-55); `random_cr_sqd.py` appended rows under another header and recorded no seed (R-56) | `a7a4d420a` (`adaptive_round_policies.round_policy_option_errors`; `append_rows` refuses; the seed column records `SeedSequence(seed).entropy`) | none |
| R-58, R-59 | `sqdlab/benchmark_after_every_round`: merged `E_ref` and `tol` twice; read a knob of an experiment arm without runs (both `KeyError`) | `c2d786bbf` | none |
| R-60 | `sqdlab/error_bound.subspace_ground_energy` used `pyscf.lib.davidson`, which drops the convergence flag | `ae205a2b5` (`davidson1`, raise; `SUBSPACE_SOLVER_MAX_CYCLE` = 300) | stored error-bound scalars were not recomputed |
| R-61 | O-55's cache guard refused current-rule seed entries with donor angles, so every warm run of a multi-CSF seed with pairs stopped | `ae205a2b5` (skips `donors=seed_states`) | none (every stored such entry has donor = 0) |
| R-62 | `sqdlab/setting_diagnostics` took `bool()` of a per-state array (`ValueError` with more than one state) | `ae205a2b5` | none |
| R-63 | the open-shell HCI seed `af` added two determinants, `aaaaabbbbb` and its spin flip `bbbbbaaaaa`, where the architecture page and the manuscript (`docs/SQuAD_audited_RRF_answers.tex`, HCI paragraph) name one; the HCI cache keys name the seed, not its determinants, so a changed seed would have come back from the cache | `34d57ae30` (2026-12-23, owner): `af` is `aaaaabbbbb` alone, the reference of Random-CR and of the fixed-sector angles; the pair is kept as `af_pair` in `experiments/fe2s2_hci_seed_comparison.py`; HCI `CACHE_VERSION` 3 → 4, also in the keys of the HCI state caches of `baseline_states.py` and `setting_diagnostics.py`; the [2Fe-2S] AF thresholds 8.069768e-5 and 8.069719e-5, which bracketed the two-determinant jump of the converged dimension, replaced by 8.06e-5 and 8.0e-5 (7,706 and 15,177 determinants); test `test_hci_open_shell_seed.py` | the plain AF HCI curve of [2Fe-2S] (Fig. 5 and every figure or table drawing it; the spin-completed curve is unchanged, both seeds complete to the same 252 determinants); `notebooks/but_why/` switched to the one determinant too (owner, 2026-12-23), with a new cache folder, `cache_af_seed_one_determinant/` (its tables are cached by name only, so every derived table would otherwise have mixed the two seeds; `cache/` kept); not rerun |
| R-24, R-25, R-30 to R-34 | small fixes: sweep passed a bare flag (R-24, `a8a00f3c`); sweep crashed on a complete geometry, nested replicate dirs, resume window (R-25, `8bf00e53`, `64369688`); nested multiprocessing deadlock in pair selection (R-30, `ba0f65c2`, `db4e0979`); `construct_Hmat_CSFs_paral_triu` hung at seniority ≥ 6 (R-31, `f249ffd8`); `env/` ignored by a case-insensitive rule (R-32, `0c34529b`); a system `python3` without numpy (R-33, `af853509`); older fixes known by subject only (R-34: `162098bc`, `9e552d7f`, `a987fae2`, `53fcd366`, `ceacd85d`, `05cee8fb`, `c543de2a`, `92184144`) | same commits | none recorded (R-34: unknown) |
| O-2 | no spin targeting: every solve returned the lowest root of any spin; every 2.50 Å en-csf SQD energy of the important reruns was a wrong-spin state (89 triplets, 9 quintets, 2 septets of 100; `docs/solved/2026-09-24_n2_stretched_wrong_spin_and_mp2.md`) | `--enforce_spin_symmetry` (`36785f52`, 2026-10-15); off by default so old runs replicate; every current study passes it. λ changed from 1 to 0.2 Ha on 2026-12-17; stored states re-diagonalized at 0.2 agree, the runs were not re-run (below) | untargeted stored runs (important reruns of 2026-10-01..03) stay wrong-spin; not in the three reports |
| O-11 | `format_fci_as_dataframe` set bit 0 spuriously for nα ≠ nβ | CLOSED: helper deleted in `8edc45113` (2026-12-16) | none (all systems nα = nβ) |
| O-14 | fixes left uncommitted in the shared tree | RESOLVED 2026-09-30 (`09266bee`..`f270c921`) | none |
| O-18 | a test depended on the cache state on disk | `7a8db146` | none |
| O-20, O-45 | tests failed instead of skipping without the sweep data, and a sweep test sent SIGTERM to its own process | CLOSED 2026-12-20: those tests were removed with the suite (O-72); the new suite passes in a copy without run data (164 passed, 10 long tests skipped, before the 31 `but_why` tests were put back) | none |
| O-25 | admission dropped candidates not connected to psi_0 before the two-state score saw them | CLOSED: `connected_to_psi0` and the two-state admission score were removed with the pool path (`36eededbb`) | none |
| O-28 | psi_0-referenced angles did not check psi_0's spin; a triplet psi_0 discards every angle | psi_0 angles require spin targeting (`5a9e7f66`; `en_csf_angle_options.en_csf_angle_option_errors`) | psi_0-angle runs before 2026-10-20 were untargeted |
| O-29 | the donor tier of psi_0 angles left out psi_0's own seniorities | donors from the round's candidates (`5a9e7f66`); the option was removed in `36eededbb`, admission uses its admitted candidates (token `donorsadm`) | none measured (no admitted angle moved by more than 0.027 rad) |
| O-31 | only psi_ref's own rows were capped at π/4; other direct angles reached 1.56 rad | every angle capped after the donor mean (`5a9e7f66`); key field `en_csf_angle_cap` | every en-csf run before 2026-10-20 (records without `en_csf_angle_cap` follow the old rule) |
| O-32 | the default pair order (R0) made UCSF warm-ups take hours | default `fermi_level_distance` (`eab826b9d`, 2026-11-19); R0 kept by name (O-40) | stored entries keep R0 keys |
| O-36 | the π/4 cap makes whole configurations unreachable by exact cancellation of rotation routes ([2Fe-2S], R = 3: 1,460 SDs, 1.04e-3 of the FCI weight, 0.245 of the 0.247 mHa between the solve space and all admitted sectors) | `--en_csf_angle_cap_magnitude` (`ee3f0f520`). CLOSED by the owner on 2026-11-23: π/4 stays the code default so old runs replicate; every current study passes `fifth_pi` | π/4 [2Fe-2S] en-csf runs (2026-10-20 to 2026-11-11); the three reports use π/5 |
| O-39 | sqdlab rebuilt a non-default pair order's states from R0's cache entry | `d1a008f8a` | none recorded |
| O-41 | sqdlab could not rebuild states built at admission | `50b67baa0` (checked by redrawing every run's draws: 12,096 grid runs and the N2 14o runs) | none |
| O-43 | H psi_0 on the generated SDs held one operator over the whole bag: 9.7 GB at 14 orbitals and 1e5 shots | `3943c7d7` (`RESIDUAL_ROWS_PER_OPERATOR` = 4,096, bit-identical) | none (memory) |
| O-46 | sqdlab's reading of runs that end by a threshold was uncommitted | `50b67baa0`, merged in `b5901a683` | none |
| O-55 | seed angles under admission built a dense Ω_max reference and donor lists nobody read ((22e,16o): 336,336 CSFs, about 900 GB) | psi_ref only when a seed CSF has a pair, seed donors only (`ae205a2b5`) | none (byte-identical replications) |
| O-56 | a seed could only be a whole sector (about 2.0M SDs at (22e,16o)) | `--seed_reference_determinant` with `--seed_reference_name` (`ae205a2b5`) | none |
| O-58 | the UCSF key lacked the seed-donor rule; no seed-stage warm-up; sqdlab solved the CSF span on a cache miss; `pyci_coupling_to_bag` used one operator; dead code | key field `en_csf_angle_donors`, `--build_the_ucsf_cache_entry_only`, `StateCacheMiss`, 4,096-row blocks (`ae205a2b5`) | new admission entries get a key that differs by the field; content identical |
| O-59 | `make_Uvec_full` built dense arrays nobody read; `[SPIN]` embedded the state in an FCI-length vector | `build_full_space_matrices`, `spin_expectation_of_pyci_state` (`ae205a2b5`) | printed `<S^2>=-0.000000` became `0.000000` (483 stored states; parsed values equal) |
| O-60 | slow seed stage and rounds | bit-identical speed-ups (`ae205a2b5`): N2 14o seed 652 → 18 s, (22e,16o) seed 1,497 → 53 s | none |
| O-64 | concurrent processes built one cache entry several times | `csf_ucsf_cache.CacheEntryLock` (`ae205a2b5`) | none |
| O-65 | admitted sectors' pair selections are computed again in every run | CLOSED, not worth it (owner, 2026-12-12: 1-2.4 % of 14o sampling). `sector_pair_selection_cache.py` was committed in `e7a79d305` but nothing calls it; its tests were removed on 2026-12-20 | none |
| O-67 | every round evaluated every bag SD's couplings to the outside again (79 % of 14o sampling) | `ResidualOutsideBagAcrossRounds` with a keep-what-fits cap (`e7a79d305`), bit-identical; the default cap is open (§1.3) | none |
| O-69 | PyCI operator builds held 3-4× the operator (7.7 GB for a 2.49 GB operator) | reserved room (`new_pyci_operator_without_growth_copies`, `6c3ccd5e1`) for the subspace solves; the rest is open (O-68, O-69) | none |
| O-72 | the test suite was too large to read and maintain (about 1,450 tests, 14 min, 18 standing failures) | FIXED 2026-12-20, committed in `ba33328a2` (2026-12-21): 174 tests in 10 files by subsystem, 164 by default (about 46 s); 31 dense checks of the `but_why` notebook library put back in 7 files the same day (197 by default, about 45 s, with one 2-case orbital-energy test restored) and 10 long ones behind `--include-long-tests` (about 110 s); `test_suite/README.md` gives each test's reason and time. The old suite is at `3f90238c6`. The untracked `test_but_why_lib.py` and `test_determinant_set_comparison.py` moved to their local experiment folders | none |

### O-2 follow-up: the singlet penalty λ went from 1 to 0.2 Ha (2026-12-17) — stored states re-diagonalized; the manuscript's runs repeated at λ = 0.2 (2026-12-21..22)

- **What changed.** `SPIN_PENALTY_HA` is 0.2 Ha. The singlet-targeted solve and the baselines' soft singlet constraint
  (`standard_sqd.DEFAULT_SOFT_SINGLET_PENALTY` = 0.2) now share λ. They are different problems. A SQuAD bag is closed under Ŝ²,
  where H and Ŝ² commute and λ only selects the lowest singlet; its energy does not depend on λ. A baseline's sampled strings are
  not closed, so λ is a physical knob there (N2 2.50 Å, 1e7 shots: error 5.5 → 55.6 mHa at 0.2).
- **Check on S²-closed sets.** [2Fe-2S] (10e,10o) truncations of 31,752 and 63,252 determinants, λ = 0.05 to 1: the same energy to
  10 digits. The any-spin root was S = 1 and S = 4 (80 mHa lower). λ = 0.2 solved the 63,252-determinant set in 12.7 s against 21 s at λ = 1.
- **Saved states re-diagonalized at λ = 0.2 in their stored bags** (`experiments/singlet_penalty_0.2_resolve_2026-12-16/`, `resolve_saved_states.py`; local, not in Git). Every
  `round_psi0_*.npz` and `final_state_*.npz` under the experiment folders the three reports read was solved as `main.py` solves it:
  each round's bag by the incremental operator with a warm start, the final bag before the rotation, and the final bag in the stored
  rotated orbitals. The control at λ = 1 reproduces the stored energies to 1e-13 Ha.

  | system | files | solves | errors | max \|ΔE\| (Ha) | min overlap with the stored state | max ⟨S²⟩ |
  |---|---|---|---|---|---|---|
  | N2 (10e,10o) | 27,528 | 150,403 | 0 | 2.8e-13 | 1.0000000000 | 3.8e-14 |
  | [2Fe-2S] (10e,10o) | 9,217 | 37,314 | 0 | 2.3e-13 | 1.0000000000 | 1.0e-13 |
  | N2 (10e,14o) | 764 | 6,103 | 0 | 1.1e-12 | 1.0000000000 | 2.4e-14 |

  So each stored bag, re-diagonalized at λ = 0.2, gives back its stored state and energy. The runs were not re-run: the solve after
  each round feeds the next round's admission, angles and shot allocation, and none of that was recomputed at λ = 0.2. Whether a run
  at λ = 0.2 takes the same rounds is therefore not tested here; the rerun below (2026-12-21..22) is that test.
- **Runs repeated at λ = 0.2 (2026-12-21..22; `results/spin_penalty_0.2_rerun_2026-12-21/`, local).** Every generated block of the
  [2Fe-2S] study and the N2 blocks of manuscript Figs. 2, 3, 6 and 9 ran again from scratch with empty UCSF caches (188 units, all exit 0).
  Of 5,527 cells matched to the stored λ = 1 runs, 4,460 take the same trajectory (rounds, determinants, shots): before the rotation
  |ΔE| ≤ 1e-12 Ha, after it ≤ 1e-10 Ha when converged and ≤ 1.3e-5 Ha when not. The other 1,068 diverge discretely from round 2-6
  (shot rounding, another sampled determinant, a round more or fewer) with no systematic sign; the largest change is +9.3e-5 Ha
  (14o headline, 2.50 Å, replicate 2, 21 → 17 rounds). Plotted means move by less than one standard deviation for N2 (10o and 14o)
  and by at most 1.7e-6 Ha for [2Fe-2S]. Every final state is a singlet (|⟨S²⟩| ≤ 5e-14 before and after the rotation). Three
  [2Fe-2S] and N2 10o cells that today's code reproduces bit for bit at λ = 1 change at λ = 0.2, so λ is the cause there; the 14o
  cells were not replayed at λ = 1, so code changes since the stored 14o runs are not excluded. Comparison:
  `comparison_lambda_1_vs_0.2/` (`compare.py`, `summary.md`, `changed_cells.csv`).
- **Manuscript figures redrawn from the rerun (2026-12-22).** Figs. 2-9 in the three caption reports under `results/` (each report's
  README lists them). Figs. 4, 5 and 6 are pixel-identical to the λ = 1 versions; in the others a mean moves by less than one SD
  (N2) or at most 1.7e-6 Ha ([2Fe-2S]). Every other figure, csv file and table of the [2Fe-2S] and 14o reports still comes from the
  λ = 1 runs; the N2 10o report was regenerated whole on 2026-12-23 (next item). The 14o blocks outside the manuscript (226 cells)
  were not rerun.
- **N2 10o completed, report regenerated (2026-12-23).** The nine N2 10o blocks outside the manuscript (12,702 cells, 61 units) ran at
  λ = 0.2 on 2026-12-22..23, all exit 0. Over all 13,578 N2 10o cells, 11,072 take the same trajectory and pass the tolerances; 2,400
  diverge discretely (largest 5.3e-5 Ha) and 106 keep the trajectory but their unconverged rotation lands up to 4.5e-5 Ha away, above
  the 1e-5 Ha tolerance. Of 1,944 plotted conditions none moves by more than one SD (largest 0.26 SD, 8.8e-6 Ha). The tracked caption
  report `results/n2/rounds_and_shots_decided_during_the_run_grid_fixed_conditions_in_caption/` was regenerated whole from the rerun.
- **Run folders swapped, [2Fe-2S] report regenerated (2026-12-23, owner).** The 32 repeated blocks (13 [2Fe-2S], 13 N2 10o, 6 N2 14o)
  swapped places with their stored folders: the λ = 0.2 runs now sit at the paths the three studies name, the λ = 1.0 runs in local
  `experiments/old_adhoc_and_neg/singlet_penalty_lambda_1.0_runs_2026-12-23/` (README, `moves_applied_2026-12-23.log`) and the λ = 1.0
  reports in local `results/{n2,fe2s2}/old_adhoc_and_neg/*_lambda_1.0_2026-12-23`. The [2Fe-2S] report was regenerated whole from the
  tracked study (exit 0; every caption names rerun commits only; Figs. 4, 5, 7 and 8 byte-identical to 2026-12-22). N2 14o: the
  b = 1e5 cells of `headline_exact_pt_b_1e5_1e6` exist only at λ = 1.0, in the old folder, and 13 blocks outside the manuscript were not
  repeated, so its report keeps λ = 1.0 outside Figs. 2, 3 and 9 and cannot be regenerated whole until those cells run at λ = 0.2.
- **N2 14o study set up for a λ = 0.2 run (2026-12-23, owner).** λ is `SPIN_PENALTY_HA`, a constant (0.2), not a knob, so every run the
  study generates is at 0.2; its header says so and lists which blocks hold λ = 0.2 runs. The 13 blocks not repeated had their λ = 1.0
  folders moved to the old folder above, since the sweep driver stops in a folder holding rows of other code (fingerprint). The headline
  block now declares only its λ = 0.2 cells (b = 1e6, ε2 = 1e-3 Ha); two new blocks, `headline_exact_pt_b_1e5_epsilon_2_1e-3_and_1e-4`
  and `headline_exact_pt_b_1e6_epsilon_2_1e-4` (same seeds, `extended_cut`), hold its other 27 cells, and the three analyses that read
  the headline read them too. The queue command in the header queues 44 units over the 15 empty blocks and none of the six done ones
  (checked); a dry run of the b = 1e5 block plans the stored call's seed (2.50 Å, replicate 1). The 14o report cannot be regenerated from the study until they run.
- **N2 10o reports rebuilt from the tracked study (2026-12-23).** They had been built from the rerun's study copy, so their run tables
  (`csv/*_runs.csv`, column `jsonl`) named the rerun folder, which moved; rebuilt after the swap, they name the study's paths.
- **The orbital optimization is not λ-independent step by step, though the singlet is.** ARPACK stops at its tolerance (1e-8), so a
  different λ returns the state with an error of about 5e-8 (‖Δψ‖ in two [2Fe-2S] bags). The energy, second order, agrees to 1e-13, and
  1 − overlap is about 1e-15, which hides it. The rotation takes the vector's RDMs at first order, and its macro-iterations (20; most
  runs unconverged) feed each re-diagonalization's vector into the next rotation, so that 5e-8 grows. Another ARPACK start or tolerance
  at λ = 1 would do the same; neither rotation is more right. Worst 14o file (27,966 determinants, 20 macro-iterations, unconverged,
  |ΔE| = 7.1e-6 Ha at λ = 0.2): λ = 1 with the tolerance tightened to 1e-9 and nothing else changed gives the same divergence (2e-10 Ha
  after iteration 2, 2.6e-6 after iteration 3, 7.1e-6 after iteration 20). The stored run is still lowering the energy by 46 µHa per
  macro-iteration at iteration 20. So an unconverged rotation's final energy has path noise of a few µHa from any perturbation at the
  1e-10 level, whatever λ is.
- **Full `micro_casscf` replay from the saved before-rotation vectors** (`rerun_rotations_sample.py`, `rerun_rotations_all.py`; the λ = 1
  control reproduces the stored U and energy exactly). In 15 files per system: N2 10o max |ΔE| 5.1e-10 Ha, max |ΔU| 3.5e-7; [2Fe-2S]
  max |ΔE| 1.5e-6 Ha, max |ΔU| 3.5e-3, in the smallest bags (2,732 and 3,292 determinants) and only in runs that did not converge in 20
  macro-iterations (converged runs and bags above 15k determinants: ≤ 1e-11 Ha). Iteration counts and convergence flags never changed.
  - **[2Fe-2S] (10e,10o), all 4,621 rotated final states** (`rotation_replay_fe2s2_10o_lambda_0.2.csv`; 29 CPU-h; 0 errors). Iteration
    counts and convergence flags identical in every file. 876 runs converged in the stored run (|ΔE| ≤ 4e-12 Ha, |ΔU| ≤ 5e-8). |ΔE|:
    median 9e-12, 90 % 2.9e-9, 99 % 5.1e-7, max 8.4e-6 Ha. 937 files above 1e-9, 31 above 1e-6, none above 1e-5. The replayed energy
    is higher than the stored one in 568 files and lower in 369 (worst +7.1e-6 and −8.4e-6), so the λ change is not a systematic shift.
    The differences sit in the two smallest bag quartiles (bags up to 17,870 determinants: max 8.4e-6 and 6.1e-6, |ΔU| up to 1.4e-2);
    above 17,870 determinants |ΔE| ≤ 1.7e-10.
  - **N2 (10e,14o), all 412 rotated final states** (`rotation_replay_n2_14o_lambda_0.2_part*of3.csv`, merged in
    `rotation_replay_n2_14o_lambda_0.2_merged.csv`; 121 CPU-h; 0 errors). Iteration counts and convergence flags identical in every file.
    47 runs converged in the stored run (all in bags above 300k determinants; |ΔE| ≤ 2.3e-11 Ha, |ΔU| ≤ 5e-7). |ΔE|: median 5e-11,
    90 % 5.9e-10, 99 % 4.7e-6, max 8.2e-6 Ha. 38 files above 1e-9, 17 above 1e-8, 8 above 1e-6, none above 1e-5. The replayed energy is
    higher in 19 files and lower in 19 by more than 1e-9 (worst +8.2e-6, −5.8e-6), so again no systematic shift. By bag size: up to
    150k determinants (164 files, none converged) max 8.2e-6 Ha, |ΔU| up to 1.1e-2; 150-300k (119 files) max 2.8e-9; above 300k (129
    files) max 2.6e-8.
  - Both systems alike: the stored rotated energy of an unconverged run is a point on a slowly descending path, good to a few µHa.
- **Memory note.** The first process stack of the re-solve overloaded the laptop (3-7 GB per 14o worker, swap 33 of 34 GB; `ps` RSS
  leaves out compressed memory). 14o workers need up to 7 GB each at 780k determinants.

---

## 3. Known limitations (not bugs)

Documented choices or approximations; the code does what was intended.

- Without `--enforce_spin_symmetry` every solve returns the lowest root of any spin (O-2). The flag targets singlets only
  (`main.TOTAL_SPIN` = 0), needs `--enrich_samples` (and `--enrich_between_rounds` with adaptive sampling), and is refused with
  `--split_spins` and `en_bandit_block`. With λ = 0.2 Ha (`SPIN_PENALTY_HA`; 1 Ha before 2026-12-17) a spin-S root more than λS(S+1) below the lowest singlet
  raises `SpinTargetingError`; there is no retry.
- O-57: under sector admission an omitted angle reference resolves to Ω_max (`main.py`, comment "code smell"). A seed CSF with a pair
  then builds a dense H over every Ω_max CSF (N2 (10e,14o) seed "0": 42,042 CSFs, 14.1 GB; (22e,16o): 905 GB). `main.py` warns once;
  `--seed_reference_determinant` avoids it. Owner, 2026-12-06: the configuration is the fix, the old path keeps working.
- A fixed seniority set sets an energy floor. Older N2 (10e,10o) studies (important reruns) build seniorities 0-6 only: floor 0.340
  and 0.163 mHa at 1.50 and 2.50 Å (`docs/31_RESULTS__NEGATIVE_RESULTS.md`, the seniority-cap entry). The admission arms of the
  three reports allow 0-10.
- The 14o CSF-span solve (PyCI operator over about 4M SDs) peaks at 15-21 GB per geometry: never run several such warm-ups at once
  on the 24 GB laptop.
- MP2 amplitudes are used directly as rotation angles; degenerate pairs get π/4 (`utilcsf.prepare_mp2_amplitudes_actmo`).
- Multi-pair over-rotation, ∏cos θ (`per_csf_thetas.py` docstring, "Known limitation").
- Exact PT skips candidates with h_dd − E0 < `DIV_GUARD`; the 2×2 formula is documented and not implemented
  (`docs/reference/adaptive_scorer_gauge_and_floors.md` § 4; see O-22).
- `diag_h1` indexes sorted H1 eigenvalues by unrotated orbital index; deprecated, harmless only when angles do not read orbital
  energies (`fcidump_orbene.py` docstring).
- Every `main.py` run needs an orbital-energy sidecar (or the deprecated `--orbene_source diag_h1`), also when the angles never read
  orbital energies and when it only reprocesses stored samples.
- `--rotate_orbitals` is not implemented for `--split_spins` or MS2 ≠ 0 (`NotImplementedError`).
- Under `fixed_shots_to_highest_scored_state` (b_max) the top state can get b + 1 shots in a round (the total is
  ⌈b Σ s_i / s_max⌉ and the largest-remainder split may give it the extra shot): 1,406 of 9,651 stored b_max runs have such a round.
  Owner, 2026-11-26: left as it is. `fixed_shots_to_highest_scored_state_only` gives exactly b.
- UCJ has no spin completion, following the IBM recipe.
- Round-file names hold no seed; the seed is in the directory (`sqdlab/layout.py`). A replicate folder with two samples of
  different seeds gives ambiguous round files, which sqdlab lists and skips (O-13: old N2 EN-CSF round files; the three reports
  list none).
- `--exploration` is retired and accepts only 0.

## 4. Suspicious, not established as bugs

- `utilcsf.make_pair_ex_space_fast`: when a pair combination is skipped ("MO … is not doubly occupied or empty"), the loop breaks but
  the partly modified SDs are still appended to the excitation space. Not traced to any result.
- `pyci.sparse_op.get_element(i, j)` returns only the stored triangle. The repo calls it on the diagonal only (`standard_sqd.py`,
  `op.get_element(i, i)`), which is safe (`docs/reference/adaptive_scorer_gauge_and_floors.md` § 1).
- Without `--enrich_between_rounds` the per-round E0 in `round_summary_*.csv` is that of the raw sampled bag, not comparable with
  the final energy (R-27). With it, the bag is spin-completed before the round solve.
- `notebooks/on_picking_a_good_reference_state_v2.ipynb` still prints the psi_ref chosen before `d5f0eabf` (2202220000, overlap
  0.002 with FCI); print only.
