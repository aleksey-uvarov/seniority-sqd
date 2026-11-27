# NOTES: UCJ-SQD and random-CR baselines at 10 orbitals (benchmark agent, 2026-11-25)

Running log. Each step and finding is appended as it happens.

## 0. Start (2026-11-25)

- Read TASK.md in full. Order: step 1 install, step 2 verify, step 3 random-CR runs, step 4 UCJ-SQD extension,
  table + read-out, step 5 stretch last.

## 1. Step 1: install (2026-11-25, ~01:37)

- `.venv` has no pip; uv 0.12.3 (Homebrew) is used as `uv pip ... --python .venv/bin/python` (no uv run/sync/add/lock).
- `environment_before.txt`: `uv pip freeze --python .venv/bin/python` (153 lines).
- Dry run `uv pip install --python .venv/bin/python --dry-run qiskit-addon-sqd`: "Would install 1 package: + qiskit-addon-sqd==0.14.1",
  nothing else changed (its dependencies qiskit 2.5.2, numpy 2.5.2, scipy, pyscf 2.14.0, jax 0.11.0 already satisfied).
- Installed `qiskit-addon-sqd==0.14.1`. `environment_after.txt` differs from before by exactly that one line (diff checked).
- `pyproject.toml`: one dependency line added, `"qiskit-addon-sqd==0.14.1"`. `uv.lock` NOT updated.
- No main.py sweep processes were running at 01:37 (ps); memory 23 GB used of 24 GB, mostly VS Code / WebKit / kernel.
- Test suite (without test_sqdlab_sweep.py) launched in the background, log `logs/test_suite_after_install.log`.

## Reading done before step 2

- Stored UCJ seeds: N2 = sqdlab `seed_for("n2", system, rep)` (study name "n2" is the default salt), Fe2S2 = `seed_for("fe2s2", "fe2s2", rep)`
  (explicit seed_salt). Checked on 1.10/1.50/2.50 rep 1, 2.50 rep 5, fe2s2 reps 1 and 5: all equal the manifest seeds. The grid's QSENSE runs use the
  same salts, so UCJ replicate k already shares its seed with QSENSE replicate k. New study files must set seed_salt explicitly (their names differ).
- The UCJ driver (`experiments/parameter_sweep_standard_sqd.py`) gives every config of one call (all shots, reps, split_spins) the same `--seed`;
  standard_sqd.py draws `rng.choice(..., size=shots)` from `default_rng(seed)`, so a row does not depend on the other configs of its call.
- Stored calls: N2 `--reps 1,2,3 --eigensolver-tol 1e-08 --shots 1e4..1e7 --split-spins true --rotate-orbitals false --n-jobs 2` (commit a6198f6e);
  Fe2S2 (frame reopt) `--reps 1,2,3 --ccsd-reference input --allow-nonconverged-ccsd true --eigensolver-tol 1e-08 --shots 1e4..1e7
  --split-spins false,true --rotate-orbitals false --n-jobs 2` (commit 089967b9). The CCSD bundle of the reopt FCIDUMP is cached in
  results/ucj_ccsd (sha 9e2487...), so prepare() only reads it.
- Fe2S2 CASSCF frame: the grid reads a copy (sha256 a8cf4205... equal to hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805).
- qiskit-addon-sqd 0.14.1 conventions (configuration_recovery.py): bitstring rows `[b_{N-1}..b_0 | a_{N-1}..a_0]` (beta left, alpha right);
  `recover_configurations(bitstring_matrix, probabilities, avg_occupancies=(occ_a, occ_b) orbital 0 first, num_elec_a, num_elec_b, rand_seed)`;
  internally `occs_array = np.flip(avg_occupancies).flatten()` = [b_{N-1}..b_0, a_{N-1}..a_0], i.e. column order; alpha weight checked on the right half
  (`hamming_right = num_elec_a`). A row with both halves at the right weight is returned unchanged.
- Its loop (`fermion.diagonalize_fermionic_hamiltonian`) in 0.14.1: `symmetrize_spin=False` by default (pooled set off by default in this version);
  StandardPolicy subsamples `num_batches` batches of `samples_per_batch` (weighted, without replacement), carryover threshold 1e-4 by default,
  returns the best (lowest) result over iterations, stops on |dE| < 1e-8 and max |d occ| < 1e-5; `solve_sci` takes the energy from the RDMs,
  one root, pyscf default max_cycle, optional `spin_sq` via `fix_spin_` (no penalty by default). Older API `solve_fermion(open_shell=False)` /
  `bitstring_matrix_to_ci_strs(open_shell=False)` pools the strings (U x U) by default.

## 1b. Test suite after the install (01:38-01:42)

- `OMP_NUM_THREADS=2 PYTHONPATH=. .venv/bin/python -m pytest test_suite -q -p no:cacheprovider --deselect test_suite/test_sqdlab_sweep.py`:
  **989 passed, 3 skipped, 23 deselected** (the sweep tests), 221.8 s. 989 + 23 = 1,012, the 2026-11-24 count with the sweep tests.
  Log: `logs/test_suite_after_install.log`.

## Choices for the random-CR arguments (made explicit; flagged for the owner)

- Exact energies (E_ref of the grid round_runs CSVs, full precision): 1.10 -109.0482316438802, 1.50 -108.92301971830987,
  2.50 -108.75703369194126, fe2s2 (CASSCF) -116.51718030417176 Ha.
- Seeds: grid replicate seeds (seed_for salt "n2"/"fe2s2"), replicates 1-7; equal to the stored UCJ seeds for replicates 1-5.
- Reference determinant: aufbau, orbitals 0-4 doubly occupied (`--ref_orbitals 0,1,2,3,4`), the script's committed default, which is also
  PyCI's `add_hartreefock_det` = the HCI benchmark's "hf" seed. In the N2 HF frame this is the RHF determinant; in the Fe2S2 CASSCF
  (localized) frame it is not an RHF determinant (the 2026-10-22 study note: this frame's aufbau reference puts all 10 electrons on one
  iron, 11.2 Ha above FCI). Kept as the committed default and the HCI "hf" seed; flagged.
- Recovery iterations 5 and carryover off: the script's committed defaults, made explicit. Davidson: tol 1e-8 (= the UCJ runs'
  --eigensolver_tol), max_cycle 1000 (= SPLIT_SPIN_DAVIDSON_MAX_CYCLE).

## 2. Step 2: verification of random_cr_sqd.py (started ~01:55)

- Refactor of random_cr_sqd.py (no change of behaviour): the body of main() moved into
  `run_random_configuration_recovery(fcidump, *, shots, seed, cr_iterations, carryover_threshold, include_reference, ref_orbitals,
  fci_energy, davidson_tol, davidson_max_cycle, keep_strings=False)` (returns the rows, and with keep_strings each iteration's strings,
  for the checks), and one recovery step into `recovered_configurations(pool_bits, pool_probs, occupancies_alpha_beta, nelec, norb, rng)`,
  which also raises if a recovered configuration has the wrong (n_alpha, n_beta) (checked, not assumed). main() parses, calls, writes.
  Regression: the committed script (copy of the pre-edit file in the scratchpad) and the refactored one on H4, seed 7, 3/20/200 shots,
  4 iterations: 15 rows, all 21 columns but `seconds` identical (pandas equals).
- Exact energies of any spin (`verification/exact_energies_any_spin.py`, output beside it): in every system the lowest M_S = 0 root of
  any spin is the singlet E_ref (to 1e-13 Ha; fe2s2 reopt -3.7e-11). The product spaces are therefore variational against E_ref, and
  the error column cannot go negative. Next roots: 2.50 A triplet +1.56 mHa; [2Fe-2S] triplet +0.98 mHa, quintet +3.0 mHa.
- Verification script `verification/verify_random_cr_sqd.py` running (output `verification/verify_random_cr_sqd_output.txt`).
- Verification script finished 02:05 (2 min 49 s, OMP 2): **0 failed checks**. Output `verification/verify_random_cr_sqd_output.txt`.
  1a packing PASS; 1b pinned occupancies (one determinant alpha {0,1}, beta {1,3,4}, nelec (2,3)) PASS: every wrong half is replaced
  by its pinned string, right halves unchanged; the same call with spins swapped raises in the package, with the orbital order
  reversed it lands on other strings, so the check tells the layouts apart. 2 particle numbers PASS (99,770 recovered configurations,
  random and integral occupancies, nelec (5,5), (3,2), (2,3); and 4,558 strings of the N2 2.50 loop). 3 H4 and H6 (dense FCI) PASS:
  min(E - E_FCI) -8.9e-16 (H4), +1.5e-10 (H6) over 180 / 150 rows; every row with the whole space and every saturated run gives FCI
  (8.9e-16 / 1.5e-10 Ha). 4 N2 1.10 and 2.50 at 10/30/100/300 shots PASS: same seed same rows (two CLI calls, 22 columns),
  every iteration's pyscf energy within 5e-10 Ha of PyCI's sparse_op in the same product space.
- New test file `test_suite/test_random_cr_sqd.py`: 10 passed in 8.8 s.
- Seen: the product space grows from iteration 0 to 1 by about a factor of shots/valid draws: at 10 shots dim 1 -> 100, 100 shots
  81 -> 5,500, 300 shots 552 -> 23,000 (N2 1.10): every recovered draw contributes its own alpha and beta string, and the product squares
  them. At N2 2.50 the lowest product-space root has <S^2> 2-7 from iteration 1 on (spin-mixed; still variational vs the singlet).
  pyscf prints "WARN: Not enough eigenvectors (len(x0)=7, nroots=8)" for a few small spaces (fewer initial guesses than roots); the
  lowest root still matched PyCI there.
- Script change 2: `--carryover_threshold` accepts `none` (= off, the default it already had) so the commands can state it explicitly;
  a float parses as before.

## 3. Step 3: random-CR probe (06:53 UTC = 01:53 EST, after the run agent's 5 main.py processes started at ~06:45; memory free 43 %, AC power)

- Launcher `run_random_cr.py` (one process per run, 2 workers, OMP/OPENBLAS/VECLIB/PYCI threads 2, every argument explicit, seeds and
  E_ref checked against the grid's round_runs CSVs before any run, manifest with git commit/dirty, versions, sha256 of script and FCIDUMP).
  First launch stopped before any run: my check compared the CSV's system column as "1.1" (it is "1.10" read as text); fixed.
- Probe: replicate 1, 4 systems, shots 10, 20, 30, 50, 100, 200, 300, 500, 1000, 2000, 5000, 10000 -> `random_cr_probe/`.

## 4. Step 4 prepared: UCJ generator studies + dry run (~01:56 EST)

- `studies/n2_10o_ucj_sqd_baseline_more_seeds_and_fewer_shots.toml`, `studies/fe2s2_10o_ucj_sqd_baseline_more_seeds_and_fewer_shots.toml`:
  each two experiments, (1) shots 1e2,1e3 replicates 1-7, (2) shots 1e4-1e7 replicates [6, 7]; seed_salt "n2"/"fe2s2"; resources
  max_concurrent 1, cores 2 (-> --n-jobs 2 as stored); sweep roots `ucj_sqd_sweep_root_{n2,fe2s2}` in this folder; output_dir set to a
  folder here that nothing writes (no report).
- Kept every stored token, including `--reps 1,2,3` and, for Fe2S2, `--split-spins false,true` (the table reads reps 3, split spins on;
  the other rows come with the same call at seconds of cost and do not change it: one seed per call, a fresh default_rng(seed) per row).
- `ucj_dry_run_check.py` (output `ucj_dry_run_check_output.txt`): 36 planned calls (N2 21 + 6, Fe2S2 7 + 2), every one equal to the
  stored call of its system token by token except --shots, --seed and --output_dir; seeds = seed_for(salt, system, replicate) and, for
  replicates 1-5, the stored seeds. 0 failures. Replicates 6/7 seeds equal the grid's QSENSE replicates 6/7 (round_runs CSV).
- Code difference to note: the stored N2 UCJ runs (2026-10-20, a6198f6e) predate R-52 (8 roots, 2026-10-22); the new calls solve the
  lowest of 8 roots. Plan: rerun stored replicate 1 of each system at the stored shots into this folder and compare energies.
- Probe done 06:57:45 UTC (48/48 exit 0, 4.3 min). Last-iteration dims ~100 (10 draws) .. 63,500 (10,000 draws) in every system; iteration 0
  dims 1 .. 54,000. Errors at the last iteration fall from 0.09-0.38 Ha (10 draws) to < 1e-8 Ha at 5,000-10,000 draws (full space).
  Longest run 40 s (2.50, 1,000 draws). [2Fe-2S] CASSCF frame: 1 mHa at about 1,000 draws (dim 52,000).
- Grid declared in README.md (01:58 EST = 06:58 UTC; the launcher logs print UTC; NOTES times are EST unless marked UTC): 10, 20, 30, 50, 100, 200, 300, 500, 1000, 2000, 5000, 10000; replicates 1-7; 336 runs, ~30 min.
- Production launched 01:58 EST (06:58 UTC): `random_cr/`, 336 runs, 2 workers.
- Production done 07:27:29 UTC: **336 of 336 runs exit 0**, 28.8 min wall with 2 workers (summed run time 3,456 s, longest run 49.5 s).
  Every run: git 4fada148 + dirty tree, random_cr_sqd.py sha256 cdecb98a6a5f..., qiskit-addon-sqd 0.14.1. No Davidson failure (the script
  raises on a non-converged lowest root). Replicate 1 of the production equals the probe in all 48 files (every column but `seconds`).

## 4b. Step 4: UCJ-SQD runs (from 02:28 EST)
- UCJ reproduction check (`ucj_reproduction_check.py`; outputs `ucj_reproduction_check_output.txt` (replicate 1 of every system) and
  `ucj_reproduction_check_output_n2_replicates_1_to_5_and_fe2s2_replicate_1.txt`; reruns and per-row CSVs in `ucj_reproduction_check/`):
  every stored call rerun token by token except --output_dir (into this folder), sweep-driver thread env (1). Every row has the same
  dimension and string count as stored (0 of 204 rows differ). Energies: 1.10 and 1.50 within 5.2e-9 Ha of the stored rows (all 5
  replicates); [2Fe-2S] replicate 1 bit-identical (stored after R-52). **N2 2.50: the stored rows (one Davidson root, 2026-10-20, before
  R-52) lie above the lowest root of their own space** in some rows: up to 3.73 mHa (replicate 1, 1e5, UCJ reps 2), 0.21 mHa (replicate 3,
  a reps-1/2 row); in the reps-3 curve up to 13.3 uHa (replicate 1, 1e4), 9.8 uHa (replicate 1, 1e5), 9.6 uHa (replicate 4, 1e4),
  2.5 uHa (replicate 3, 1e4), others <= 7e-8 Ha. Against reps-3 errors of 10-17 mHa that is <= 0.1 %. The table keeps the stored rows
  (TASK.md section 7: they go in, marked by their source file); the reruns are beside it. For the ledger (R-52): its "a solve that converged
  with one root gives the same lowest root" does not hold for the N2 (10e,10o) 2.50 A UCJ record.
- UCJ sweeps (`python -m sqdlab.sweep studies/<s>_10o_ucj_sqd_baseline_more_seeds_and_fewer_shots.toml <experiment>`, one experiment
  after another; log `logs/ucj_sqd_sweeps.log`), 07:33:20-07:40:29 UTC (7.2 min): N2 (1) 21 calls 2.0 min, N2 (2) 6 calls 1.2 min,
  Fe2S2 (1) 7 calls 1.4 min, Fe2S2 (2) 2 calls 2.5 min. No sqdlab import error. 32 calls exit 0, **4 exit 1**: N2 1.10 replicates 2, 3, 6, 7
  of the 1e2/1e3 experiment, each in one configuration outside the table (shots 1e3, UCJ reps 1, split spins on): "Split-spin Davidson
  did not converge in 1000 iterations (4 x 4 strings, lowest of 8 roots)" - standard_sqd.py's 8-root Davidson fails on a 16-dimensional
  space (a dense solve would be trivial; standard_sqd.py not edited, as instructed). Every other row of those calls succeeded (330 rows,
  4 failed); the sweep driver ran every call before raising. The table reads those calls' reps-3 rows (checked successful) and lists
  the failed rows in the read-out. For the ledger (R-52 follow-up): small split-spin spaces can fail with 8 roots.
- The UCJ CSVs do not record n_alpha / n_beta: the driver's SDs_pre_split is stdout line -3 of standard_sqd.py, the number of distinct
  sampled determinants (my first builder read it as n_alpha and stopped on 252 = 38 x ...; fixed). `ucj_alpha_beta_string_counts.py`
  reruns standard_sqd.py --sample_only (the row's command, threads 1) for every table row and counts the strings: **168 of 168 rows
  reproduced** (distinct determinants = SDs_pre_split, |A| x |B| = SDs_final), which also checks every seed and sample.
  Output `ucj_alpha_beta_string_counts.csv`, samples in `ucj_sampled_determinants/` (2.3 MB).
- `build_baseline_runs_table.py` -> `baseline_runs.csv` (2,184 rows: random_cr 504 per system = 7 seeds x 12 shots x 6 iterations;
  ucj_sqd 42 per system = 7 seeds x 6 shot levels) and `readout_baselines.md`.

Steps 1-4 done (02:45 EST). Step 5 next.

## 5. Step 5 (stretch): the published product space (from 02:47 EST)

- `random_cr_sqd.py`: `--pool_alpha_and_beta_strings` (store_true, off unless given; function argument `pool_alpha_and_beta_strings=False`):
  every iteration diagonalizes U x U, U = union of the iteration's alpha strings, beta strings and both carryovers; ValueError if
  n_alpha != n_beta; the rows get a column `pool_alpha_and_beta_strings = True` only when it is on.
- Old command lines give the same rows: 6 production commands (1.10 r1 10 and 100, 1.50 r7 50, 2.50 r3 1000, fe2s2 r2 300 and r5 5000)
  rerun with the edited script into the scratchpad: all 6 CSVs identical to production (every column but `seconds`).
- Tests (3 added to `test_suite/test_random_cr_sqd.py`): off = default rows and no new column; N2 2.50 100 draws: iteration 0 pooled
  strings = A | B for both spins, dim |U|^2, E_UU <= E_AB; every pooled iteration one set; H4 pooled saturated = FCI, variational.
  13 passed, 16.5 s.
- `run_random_cr.py --pool_alpha_and_beta_strings` adds the one flag (the first arm's commands unchanged, checked). Second arm launched:
  `random_cr_pooled_alpha_and_beta_strings/`, same 7 seeds x 12 shot levels x 4 systems (336 runs), 2 workers.

### 5a. Every way our product-space step differs from qiskit-addon-sqd 0.14.1's workflow (read in the installed source)

Ours: `random_cr_sqd.py` (`run_random_configuration_recovery` L117-221, `solve_product_space` L56-81, `carryover_strings` L93) and
`standard_sqd.py --split_spins` (L277-320: string sets L279-286, solve L301-316). Theirs: `qiskit_addon_sqd/fermion.py`,
`subsampling.py`, `configuration_recovery.py` (line numbers of 0.14.1).

1. **The string set (pooled U x U vs A x B).** Theirs: `bitstring_matrix_to_ci_strs(open_shell=False)` (fermion.py L1612-1643; the
   default) and `solve_fermion(open_shell=False)` (L1353, L1401) pool the distinct strings of both halves into one set used for both
   spins, U x U - the published recipe (Robledo-Moreno et al. 2025, "Conservation of spin"). The newer loop
   `diagonalize_fermionic_hamiltonian(symmetrize_spin=False)` (L454, L472) keeps them apart by default; `symmetrize_spin=True` merges
   them in `batch_to_ci_strings` (L890-949, merge L933-940), in `_apply_shape_constraints` (L952-979, L964-968) and the carryover
   (`_symmetrize_carryover` L1051-1063). Ours: A x B in both scripts (random_cr_sqd.py L196-197; standard_sqd.py L279-286).
   Implemented in random_cr_sqd.py as `--pool_alpha_and_beta_strings` (L193-195).
2. **Subsampling into batches.** Theirs: each iteration `StandardPolicy.prepare_subspaces` (L409-427) draws `num_batches` batches of
   `samples_per_batch` configurations from the (recovered) set, weighted by their frequencies, without replacement within a batch
   (`subsampling.subsample` L236-300), diagonalizes each batch's own subspace and keeps the lowest-energy batch (`select_result`
   L441-443); `samples_per_batch` sets the dimension, independently of the shots. Ours: every distinct configuration of the iteration in
   one subspace, one diagonalization; the dimension is set by the shots. (TrimPolicy, trim.py, is a further alternative schedule.)
3. **Spin penalty.** Theirs: `solve_sci(spin_sq=None)` (L1289, L1322-1323) and `solve_fermion(spin_sq=None, shift=0.1)` (L1412-1413)
   apply `pyscf.fci.addons.fix_spin_` (H + shift (S^2 - s(s+1))) when spin_sq is given; none by default (the deprecated
   `optimize_orbitals` uses spin_sq = 0.0, L1465, L1545). Ours: none in either script (the lowest root of any spin).
4. **The eigensolver.** Theirs: `solve_sci` one root at SelectedCI's defaults (nroots 1, max_cycle 100, conv_tol 1e-9, no convergence
   check), energy recomputed from the 1- and 2-RDMs without the core energy (L1329-1340). Ours: the lowest of 8 roots, 1000 iterations,
   an error if that root did not converge, the Davidson eigenvalue + ECORE (R-38, R-52); tol 1e-8 in these runs.
5. **Which iteration is reported, and when the loop stops.** Theirs: up to `max_iterations` = 100, stopping when |dE| < 1e-8 and max
   |d occupancy| < 1e-5 (`_process_sci_results` L1004-1013); returns the lowest-energy iteration (`best_result`, L1000-1001). Ours: a
   fixed 5 recovery iterations, every row kept; the benchmark curve takes the last (E_best_so_far in the rows is theirs).
6. **Carryover.** Theirs: on by default, threshold 1e-4 on |c| (StandardPolicy L400, L710; `_select_carryover` L1106-1209), strings
   ranked by marginal weight and put ahead of the sampled ones. Ours: off in these runs (random_cr_sqd.py's default); standard_sqd.py
   has no recovery loop at all (the UCJ state is sampled inside the (5, 5) sector, so nothing needs recovering).
7. **The reference determinant.** Theirs: none by default; `include_configurations` (L474, L693-700) adds strings to every subspace.
   Ours: the aufbau determinant appended as one raw draw of weight 1 (random_cr_sqd.py L150-168); its strings enter A and B.
8. **Random streams.** Theirs: one generator from `seed` for recovery and subsampling (L702). Ours: the draws and the recovery from two
   streams spawned from one SeedSequence (random_cr_sqd.py, so that recovery settings never change the draws).
9. **Spin-sector size cap.** Theirs: `max_dim` truncates each spin's strings by sampled frequency (L566-579, L973-974). Ours: none.
10. Same in both: iteration 0 postselects on the right (n_alpha, n_beta) (`_recover_or_postselect` L852-887 /
    random_cr_sqd.py L184-189); later iterations recover the whole raw set with the previous occupancies (alpha, beta), orbital 0 first;
    occupancies are the diagonal of the spin 1-RDM (theirs via make_rdm1s, ours from |c|^2 and the string bits: the same quantity).

### 5b. The same change for standard_sqd.py (a note; not made, as instructed)

- **What:** in the split-spin branch, pass one pooled list for both spins: after the sets are built (L279-286),
  `ci_strs_a = ci_strs_b = sorted(set(ci_strs_a) | set(ci_strs_b))` before `kernel_fixed_space` (L306-312), behind an explicit flag
  (e.g. `--pool_alpha_and_beta_strings`, off unless given; it needs nelec[0] == nelec[1], which the branch already requires, L154-155),
  and the driver `experiments/parameter_sweep_standard_sqd.py` / sqdlab's UCJ knobs would need the flag forwarded to be swept.
  The printed "unique single-spin SDs" and the dimension line (L288-290, L318-319) then report |U| |U| and |U|^2.
- **Where it matters:** the UCJ-SQD rows of every study (`*_ucj_variants.csv`); the numerics notes (docs/manuscript_numerics_2026-10-27/
  numerics_revision_notes.md section 7, item 0) already ask for it before submission.
- **Test:** in `test_suite/test_ucj_string_order_and_split_spin.py`, run standard_sqd.py on the N2 2.50 FCIDUMP at 1e4 shots, one seed,
  reps 3, with and without the flag: the flag's dimension is |A u B|^2 >= |A| |B| and its energy <= the unflagged one (U x U contains
  A x B for the same samples); without the flag, the stored row's energy and dimension are reproduced; on the full (5, 5) string set both
  give FCI.

### 5c. The pooled arm (run 07:49:48-08:26:15 UTC)

- `random_cr_pooled_alpha_and_beta_strings/`: **336 of 336 runs exit 0**, 36.4 min with 2 workers (summed 4,364 s, longest 54.5 s);
  random_cr_sqd.py sha256 2ef3a173... (the file with the flag; the first arm ran cdecb98a..., the file without it).
- Iteration 0 (same draws in both arms): E_UU <= E_AB + 1e-9 and dim_UU >= dim_AB in 336 of 336 cells, n_alpha = n_beta in every pooled
  row, as U x U contains A x B. Later iterations are not paired: the occupancies, so the recovered sets, differ.
- Seen (no verdict): at the last iteration the pooled arm diagonalizes 2-3.5x more determinants at <= 300 draws; its mean error is lower at
  every N2 level, but at [2Fe-2S] (CASSCF frame) higher at 30-300 draws (e.g. 200 draws: 1.6e-2 Ha at 36,900 dets against 4.4e-3 Ha at
  14,300 dets). Not investigated; one possible cause to test: a U x U space is closed under spin flip, so its lowest root (an AF state
  and its flipped partner mixed) has alpha and beta occupancies near equal, which removes the AF pattern recovery would otherwise use.
- `baseline_runs.csv` rebuilt: 4,200 rows (random_cr and random_cr_pooled_alpha_and_beta_strings 2,016 each, ucj_sqd 168).

## For the main session: what O-44 should now say

- Environment: qiskit-addon-sqd 0.14.1 installed into .venv (2026-11-25, nothing else changed; pyproject.toml lists it; uv.lock not updated).
- Checked: the convention (rows beta | alpha, MSB first; occupancies (alpha, beta), orbital 0 first) on a pinned-occupancy case; particle
  numbers after recovery; every recovery iteration variational and FCI with the whole space (H4, H6, dense FCI); N2 reproducible rows and
  every product-space solve within 5e-10 Ha of PyCI (verification/, test_suite/test_random_cr_sqd.py). Now runs; recovery checked.
- Still as before: carryover off and the reference appended by the script's choice; the pooled-set recipe is now an option
  (--pool_alpha_and_beta_strings) of random_cr_sqd.py only; standard_sqd.py unchanged (note in 5b).
- Also for the ledger: R-52's one-root statement does not hold for the stored N2 (10e,10o) 2.50 A UCJ rows (up to 3.7 mHa, 13 uHa in the
  reps-3 curve); standard_sqd.py's 8-root solve fails on a 4 x 4 split-spin space (N2 1.10, 1e3 shots, UCJ reps 1, 4 of 7 seeds).

## 6. Final checks (03:35 EST)

- Test suite after every change (same command, OMP 2): **1015 passed, 3 skipped, 23 deselected** in 262 s (`logs/test_suite_final.log`).
  13 of them are test_suite/test_random_cr_sqd.py; the other 1002 against 989 this morning (the 13 more were not added by me; other
  agents work in the tree, not investigated).
- git status of the allowed files: random_cr_sqd.py and pyproject.toml modified, the two study files and the test file new; standard_sqd.py,
  uv.lock, the stored UCJ folders and results/ucj_ccsd untouched (nothing newer than TASK.md there). main.py shows M from before this session.
- Left in this folder: `__pycache__/` (from importing build_baseline_runs_table in ucj_alpha_beta_string_counts.py); not deleted.

## 7. New step (coordinator, 2026-11-25 17:42 UTC): the pooled U x U for the UCJ-SQD samples, made and run

- Owner's words (relayed): "did you also do the union+cartesian prod diag for UCJ samples? if not, you should, and rerun the figures."
  The coordinator's brief: flag in standard_sqd.py and the UCJ driver, the sqdlab knob (registry; sweep/layout only if needed) and the
  loading side (load.py, columns.py, benchmark.py UCJ_VARIANT), tests, 168 pooled runs, the table's fourth baseline. No docs/, no report
  code (figures, tables, report, config, rounds_decided_during_the_run, plots, rounds, benchmark_curves), no report.
- 17:42 UTC: `pgrep -fl "main.py|sqdlab.sweep|standard_sqd|random_cr_sqd"` finds nothing running.

### 7a. Code (17:45-18:30 UTC)

- `standard_sqd.py`: `--pool_alpha_and_beta_strings` (store_true; `parser.error` unless `--split_spins`). In the split-spin branch, after
  the two sorted sets: `ci_strs_a = ci_strs_b = sorted(set(ci_strs_a) | set(ci_strs_b))`, so the printed string counts are |U| |U| and the
  dimension lines |U|^2. Solve unchanged (8 roots, 1000 iterations, the convergence error). `main.py`'s own split-spin solve is NOT touched.
- `experiments/parameter_sweep_standard_sqd.py`: `--pool-alpha-and-beta-strings {true,false}` (default false; parser.error unless
  `--split-spins true` only); `run_single_experiment(..., pool_alpha_and_beta_strings=False)` appends the flag (ValueError without
  split spins); every new record writes `pool_alpha_and_beta_strings` (after `split_spins`).
- `sqdlab/registry.py`: UCJ knob `pool_alpha_and_beta_strings` (between split_spins and pp_rot; flag `--pool-alpha-and-beta-strings`;
  listable False, choices {True} so it is declared only as true, default OMIT, skipped by `ucj_driver_args` when unset). Experiment name
  token `poolalphaandbetastrings` when declared. sweep.py / layout.py: not needed (the UCJ plan already passes every UCJ knob).
  Checked: the stored UCJ experiments of studies/n2_important_reruns.toml and studies/fe2s2_10o_end_to_end.toml keep their names and
  calls; `ucj_dry_run_check.py` (this morning's 36 calls against the stored calls) still 0 failures.
- Loading: `sqdlab/columns.py` UCJ_COLUMNS gains `pool_alpha_and_beta_strings` after `split_spins`; `sqdlab/load.py` `_parse_ucj_row`
  reads it with missing = False, and drops (note `pooled_strings_without_split_spins`) a record pooled without split spins;
  `sqdlab/benchmark.py` UCJ_VARIANT gains it after `split_spins`, so summarize/mark/replicate_points never pool the two.
- Tests added: test_ucj_string_order_and_split_spin.py (N2 1.10, seed 629624156, 1e4 shots, reps 3: without the flag 14 x 18 = 252 and
  the stored energy within 1e-8 Ha; with it |U| x |U| = |U|^2 >= 252, max(14,18) <= |U| <= 32, E_UU <= E_AB + 1e-9; the flag without
  --split_spins exits 2), test_sqdlab_registry.py (knob off unless declared; the flag the only argv difference; false refused; token),
  test_sqdlab_sweep.py (run_single_experiment forwards it, the only cmd difference; ValueError without split spins; the driver refuses it
  with split spins false,true; a real 1e4-shot driver call writes the field False/True), test_sqdlab_load.py (missing field = False,
  True read, pooled without split spins dropped). The related tests: 24 passed.
- Seen while writing the driver test: N2 1.10, seed 629624156, 1e2 shots, reps 3 pooled gives a 4 x 4 = 16-dimensional space where the
  8-root Davidson does not converge in 1000 iterations (the same failure as this morning's unpooled 4 x 4 rows): the pooled runs at 1e2
  shots will have failed rows. The test uses 1e4 shots.
- Old command lines (`old_ucj_command_lines_after_the_pooled_flag_check.py`, outputs in the scratchpad, printout beside the script): 4
  recorded calls rerun with the new code, exit 0: [2Fe-2S] stored replicate 2 (24 rows) and this morning's N2 1.10 replicate 6 and 2.50
  replicate 7 (12 rows each): dimensions, sampled determinants and energies bit-identical in every row; N2 1.50 stored replicate 2
  (one-root solve of 2026-10-20): dimensions identical, energies within 5.2e-9 Ha (as this morning's reproduction check). The new CSVs
  record pool_alpha_and_beta_strings = False. (The printout says "exit reused" because the comparison was rerun on the same outputs after
  a NaN-safe fix of the dimension comparison; the reruns themselves exited 0.)

### 7b. Pooled runs: studies, dry run, launch

- `studies/n2_10o_ucj_sqd_baseline_pooled_alpha_and_beta_strings.toml` (experiment
  `n2_10o_ucj_sqd_baseline_pooled_alpha_and_beta_strings_1.10+1.50+2.50_HF_ucj_reps3_tol1e-08_splitspins_poolalphaandbetastrings_pprot-none`)
  and `studies/fe2s2_10o_ucj_sqd_baseline_pooled_alpha_and_beta_strings.toml` (experiment
  `fe2s2_10o_ucj_sqd_baseline_pooled_alpha_and_beta_strings_fe2s2_reopt_ucj_reps3_ccsdreference-input_allownonconvergedccsd_tol1e-08_splitspins_poolalphaandbetastrings_pprot-none`):
  reps [3], shots 1e2-1e7, split spins [true], pool_alpha_and_beta_strings = true, replicates 7, seed_salt n2 / fe2s2, max_concurrent 2,
  cores 4 (-> --n-jobs 2; at most 4 processes); sweep roots `ucj_sqd_pooled_sweep_root_{n2,fe2s2}/`. 28 calls x 6 rows = 168 rows.
- `ucj_pooled_dry_run_check.py` (output beside it): 0 failures. Every call equals its twin without the knob token by token except
  `--pool-alpha-and-beta-strings true` and the paths; seeds = seed_for and = every recorded unpooled call of that system and replicate,
  whose tokens differ only in --reps / --shots / --split-spins (and the flag, paths).
- Launch 17:54:52 UTC: no sweep running (pgrep empty), memory free 52 %, **on battery** (100 %, 9:33 h remaining; the run is ~30 min, so launched).
- N2: 21 calls 17:54:52-17:55:58 UTC (66 s); 17 exit 0, 4 exit 1 (1.10 replicates 1, 2, 4, 6: the 1e2-shot row, |U| = 4, a 4 x 4 space whose 8-root Davidson did not converge). [2Fe-2S] started 17:55:58 UTC; projection far below 2 h (N2 took 1 min; Fe2S2's unpooled calls took 1-2.5 min each).

### 7c. Pooled runs: results and checks

- Sweeps (`logs/ucj_sqd_pooled_sweeps.log`): N2 21 calls 17:54:52-17:55:58 UTC, [2Fe-2S] 7 calls 17:55:58-17:58:09 UTC; 28 calls in 3 min 17 s,
  at most 4 processes. 24 calls exit 0, 4 exit 1. 168 rows: **164 succeeded, 4 failed**. The 4 are N2 1.10, 1e2 shots, replicates 1, 2,
  4 and 6, all with the same U (4 strings: 31, 47, 87, 103), a 16-determinant space: "Split-spin Davidson did not converge in 1000
  iterations (4 x 4 strings, lowest of 8 roots)". Diagnosed on that space: dense lowest root -109.0155608651 Ha; pyscf's Davidson with
  1 or 4 roots converges to it; with 8 roots it reports four roots unconverged and a "lowest" of -138.6758 Ha, 29.7 Ha below the true
  lowest root of the space. The convergence error is what keeps that spurious root out of the table (the same pathology as O-49).
- Per-cell checks (`ucj_pooled_cell_checks.py`, output beside it, `ucj_pooled_cell_checks.csv`), against the unpooled partner with the
  same seed and shots (its sample reproduced in `ucj_sampled_determinants/`): over the 164 successful rows, the same distinct sampled
  determinants 164/164; dimension = |A u B|^2 164/164; dimension >= unpooled 164/164; E_pooled <= E_unpooled + 1e-9 Ha 164/164
  (E_pooled - E_unpooled from -6.36e-2 to +3.7e-13 Ha). **No violation.** Dense check of every successful row with |U|^2 <= 2,500
  (112 rows): max |E_pooled - E_dense| = 2.8e-9 Ha, none above 1e-8. (At N2 2.50 the unpooled partners of replicates 1-5 at 1e4-1e7 are
  the stored one-root rows of O-48; that bias only widens the margin of check 4.)
- `baseline_runs.csv` rebuilt: 4,364 rows; the fourth baseline `ucj_sqd_pooled_alpha_and_beta_strings` has 164 rows (1.10 38, 1.50 42,
  2.50 42, fe2s2 42; the 4 failed rows are left out and listed in the read-out); the 4,200 existing rows are unchanged (compared as text,
  same order, against a copy taken before the rebuild). `readout_baselines.md` regenerated. Pooled rows' wall time: 593 s summed, 27.8 s
  the longest row.
- Full test suite after these changes: see 7d.

### What the report code would still need (not done here: the report agent's files)

- Stored report CSVs that gain the column `pool_alpha_and_beta_strings` on a regeneration (every study whose report draws UCJ-SQD,
  i.e. every [benchmark] report): `csv/<prefix>_ucj_variants.csv` (summarize by UCJ_SUMMARY), `csv/<prefix>_headline_comparison.csv`
  (it merges the chosen UCJ rows), `csv/<prefix>_replicates.csv` (the `curves = ucj` points, replicate_points by UCJ_SUMMARY). All False
  for the stored data. The run tables written by load_ucj callers (inventory) also carry it.
- `sqdlab/dimension_comparison.py`: the UCJ curve_id is `identity_name` over UCJ_VARIANT, so every UCJ curve_id gains
  `_pool_alpha_and_beta_strings-False` (e.g. `ucj_1.10_HF_source-..._reps-3_splitspins_pool_alpha_and_beta_strings-False_pprot-none_tol1e-08`)
  unless identity_name (plots.py) learns to leave False out or name it; its label `UCJ reps=..` does not say pooled.
- `sqdlab/baseline_states.py` (`ucj_runs` merges load_ucj with ucj_variants on UCJ_SUMMARY) and dimension_comparison (row[c] for c in
  UCJ_VARIANT) read the STORED ucj_variants.csv: on a report folder written before this change (no column) they raise KeyError until the
  benchmark stage rewrites it (a full report does; a `--only figures_and_tables` run on an old folder would not). `baseline_states.ucj_sqd_state`
  re-solves a UCJ-SQD state with `split_spins` only: it needs the pooled flag to rebuild a pooled curve's state.
- Curve choice: `[benchmark.ucj.curve]` now accepts `pool_alpha_and_beta_strings` (config's column check derives from UCJ_COLUMNS); without
  it, `headline_best` / `best_by_source` take the lowest geom_mean per budget over both, i.e. the pooled rows wherever they are lower. A
  study that adds the pooled experiment should pin it (false, true) or draw both.
- `sqdlab/tables.py` L315 groups UCJ rows by (system, frame, source, pp_rot, split_spins, tol, shots) and `sqdlab/figures.py` L747 by
  (reps, pp_rot, source, frame, tol) within a split_spins level: neither key has the new column (the pooled rows sit in their own `source`
  experiment, so they separate by source, but a mixed experiment would pool them); figure labels/captions (figures.py L433-434, L1594, L3437)
  say split spins but not pooled.

### Text for bug ledger O-47 (the main session writes it)

> **2026-11-25, UCJ-SQD side done.** `standard_sqd.py --pool_alpha_and_beta_strings` (off unless given; refused without `--split_spins`):
> one sorted list U = A | B for both spins, the solve otherwise unchanged (eight roots, 1,000 iterations, the convergence error); `main.py`'s
> own split-spin solve is not touched. The UCJ driver forwards `--pool-alpha-and-beta-strings true` (refused unless split spins are on only)
> and writes `pool_alpha_and_beta_strings` in every record; sqdlab declares it as a UCJ knob (true only; an experiment name gains
> `poolalphaandbetastrings`, no stored name or call changes) and loads it (a record without the field ran A × B), and `UCJ_VARIANT` keys it, so pooled
> and A × B rows never share a curve. Old command lines give their rows (4 recorded calls rerun: bit-identical, or within 5.2e-9 Ha where
> the stored rows predate R-52). Run: the 168 cells of the baseline table (four systems, seven seeds, 1e2-1e7 shots, three UCJ
> repetitions, split spins on), with each unpooled partner's samples: 164 solved; in all 164 the dimension is |A ∪ B|² and at least |A|·|B|
> and the energy is at most the A × B one + 1e-9 Ha (down to -63.6 mHa); every one with |U|² ≤ 2,500 (112) is the dense lowest root to
> 2.8e-9 Ha. The 4 others (N2 1.10 Å, 1e2 shots, one 4 × 4 space) fail the eight-root solve (O-49). Table:
> `experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/baseline_runs.csv`, baseline `ucj_sqd_pooled_alpha_and_beta_strings`.
> **Open.** The report's figures and tables for the pooled rows (curve choice, labels; the list in that folder's NOTES.md, section 7), and
> which of the other differences from the package's workflow the owner wants removed.

Suggested addition to O-49: the same 4 × 4 failure now hits four rows of the drawn curve (pooled UCJ-SQD, N2 1.10 Å, 1e2 shots, replicates
1, 2, 4, 6); on that space pyscf's eight-root Davidson reports a spurious lowest value of -138.68 Ha (the true lowest root is -109.0156 Ha;
one and four roots converge to it), so the convergence error is what keeps a wrong energy out.

### 7d. Final checks of the pooled step (18:10 UTC)

- Whole suite (`OMP_NUM_THREADS=2 PYTHONPATH=. .venv/bin/python -m pytest test_suite -q -p no:cacheprovider`, nothing else running):
  **1047 passed, 3 skipped** in 247 s (`logs/test_suite_after_pooled_ucj.log`): the coordinator's 1,041 plus my 6 new tests.
- Files changed in this step: standard_sqd.py, experiments/parameter_sweep_standard_sqd.py, sqdlab/registry.py, sqdlab/load.py,
  sqdlab/columns.py, sqdlab/benchmark.py, test_suite/test_ucj_string_order_and_split_spin.py, test_suite/test_sqdlab_registry.py,
  test_suite/test_sqdlab_sweep.py, test_suite/test_sqdlab_load.py; new: the two pooled study files; in this folder the check scripts,
  build_baseline_runs_table.py, baseline_runs.csv, readout_baselines.md, README.md, NOTES.md. Not touched: main.py, docs/, sqdlab/sweep.py,
  sqdlab/layout.py and the report files (their `M` in git status is other sessions' work). No report generated.

## 8. New step (coordinator, 22:55 UTC): UCJ-SQD and random-CR in the span of the sampled determinants only (no product of strings)

- Owner's words (relayed): "show for UCJ-SQD and random+CR with and without cartesian prod diagonalization (i.e, can we try actually just
  diagonalizing in the span of sampled determinants? I'm pretty sure there is already a coded function for that".
- Limits: nothing under sqdlab/, no grid study, nothing under docs/, no report. 22:55 UTC: pgrep finds nothing running; AC power, 57 % free.

### 8a. random_cr_sqd.py: the span option (23:00-23:15 UTC)

- New option `--diagonalize_in_the_span_of_the_configurations_only` (function argument
  `diagonalize_in_the_span_of_the_configurations_only=False`): each iteration diagonalizes the span of that iteration's configurations
  (after postselection or recovery, the reference included at iteration 0), with no product of their strings.
  New function `solve_span_of_configurations` solves as standard_sqd.py's non-split branch does: `pyci.fullci_wfn` + `add_det([a, b])`
  per configuration, `pyci.sparse_op(ham, wfn).solve(n=1, tol=...)` (Spectra Lanczos, one root; PyCI raises "did not converge"); tol =
  `--davidson_tol` (1e-9 when not given, standard_sqd.py's default there); `--davidson_max_cycle` unused. The next recovery reads the
  occupancies of that ground state (`occupancies_of_determinants`, |c|^2-weighted string bits). <S^2>: pyscf's spin_square on the state
  embedded in the product of its strings (PyCI's and pyscf's determinant signs agree: <H> of the embedded state equals the PyCI energy,
  to 6e-14 Ha on an H4 and an N2 2.50 subspace; a test checks it). Rows: SDs_pre_split = distinct alpha and beta strings, SDs_final =
  the number of configurations (the dimension); a column `diagonalize_in_the_span_of_the_configurations_only = True` only when on.
  Refused with `--pool_alpha_and_beta_strings` (parser.error / ValueError) and with a carryover threshold (a carryover carries strings).
- Old command lines: 8 production commands (4 of each existing arm: 1.10 r1 10, 1.50 r7 300, 2.50 r3 1000, fe2s2 r5 5000; pooled 1.10 r2 100,
  fe2s2 r6 500, 2.50 r4 2000, 1.50 r1 10000) rerun with the edited script into the scratchpad: 8 of 8 CSVs identical (all but `seconds`).
- Smoke test: H4 at 5,000 draws gives FCI at every iteration (36 configurations); N2 2.50 at 300 draws: dims 28, then about 297.

### 8b. UCJ-SQD in the span of the sampled determinants (existing code)

- standard_sqd.py without --split_spins (L241-266): `pyci.fullci_wfn` + `add_det([a, b])` per distinct sampled determinant,
  `pyci.sparse_op(ham, wfn).solve(n=1, tol=--eigensolver_tol or 1e-9)`. Solver: Spectra's implicitly restarted Lanczos (SymEigsSolver,
  SmallestAlge) for ONE root, ncv = min(n, 20) Lanczos vectors, at most 10 n iterations, its initial vector Spectra's default; tol is
  Spectra's relative tolerance on the Ritz values (tol x |E|); PyCI raises "did not converge" (pyci/src/sparseop.cpp, solve_ci); a
  one-determinant space returns its diagonal element. No spin targeting (the lowest root of any spin in the space). Energy = eigenvalue +
  ECORE. Against the split-spin solve (pyscf SelectedCI Davidson in A x B, the lowest of 8 roots, 1000 iterations, pyscf's energy-change
  tolerance 1e-8, an error when that root does not converge): a different method (Lanczos vs Davidson), one root vs eight, a relative
  vs an energy tolerance, a different space; both raise on non-convergence and neither targets spin.
- Studies `studies/{n2,fe2s2}_10o_ucj_sqd_baseline_sampled_determinants_only.toml` (experiments
  `..._1.10+1.50+2.50_HF_ucj_reps3_tol1e-08_nosplitspins_pprot-none`, `..._fe2s2_reopt_ucj_reps3_ccsdreference-input_allownonconvergedccsd_tol1e-08_nosplitspins_pprot-none`),
  sweep roots `ucj_sqd_sampled_determinants_only_sweep_root_{n2,fe2s2}/`: reps [3], shots 1e3-1e7, split spins [false], 7 replicates,
  seed_salt n2/fe2s2, max_concurrent 2, cores 4 (--n-jobs 2). 28 calls x 5 = 140 rows.
- Dry run (`ucj_sampled_determinants_only_dry_run_check.py`, output beside it): 0 failures; each call equals its split-spin twin token by
  token except `--split-spins false` and the paths; same seeds as every recorded split-spin call of its system and replicate.
- Launch 23:00:59 UTC (nothing else running, AC power).
- UCJ span runs: 28 calls 23:00:59-23:02:24 UTC (85 s), 28 exit 0, 140 rows all successful.
- Per-cell checks (`ucj_sampled_determinants_only_cell_checks.py`, output and CSV beside it): same sample (dim = distinct sampled
  determinants = the partner's SDs_pre_split) 140/140; dim <= A x B 140/140; E_span >= E_product - 1e-9 140/140 (E_span - E_product
  from +2.8e-4 to +1.07e-1 Ha); also against today's 8-root reruns of the 60 stored N2 partner rows: 60/60. Dense check of all 140 rows
  (|D| <= 3000 everywhere): max |E_span - E_dense| = 3.3e-13 Ha. [2Fe-2S]: all 35 rows equal bit for bit (energy, dimension) the
  split-spins-off rows the earlier [2Fe-2S] calls already held. **No violation.**
- Coordinator (23:05 UTC): random-CR grid for ~10 min of wall time with 4 processes, no extras; hand back when the table is rebuilt.

### 8c. random-CR span arm: probe, grid, production

- Probe (`random_cr_sampled_determinants_only_probe/`, replicate 1, 300 / 3,000 / 30,000 / 100,000 draws, 4 workers, 23:04:52-23:05:39 UTC,
  16/16 exit 0): last-iteration dims about 297 / 2,750 / 18,900 / 38,000; run time 2.5 / 2.4 / 10 / 28-31 s (about 2.3 s + 0.28 s per
  1,000 draws; the recovery of every draw dominates, the PyCI solve is small).
- Grid (in README.md before production): 100, 200, 500, 1e3, 2e3, 5e3, 1e4, 2e4, 5e4, 1e5 draws; 7 seeds x 4 systems = 280 runs;
  projected about 9 min at 4 processes; it stops at 1e5 draws (mean dim about 38,000 of 63,504) because 2e5 would add about 7 min.
- Production `random_cr_sampled_determinants_only/`: **280 of 280 runs exit 0**, 23:06:06-23:14:11 UTC (8 min 5 s with 4 workers; summed
  1,926 s; longest 31.5 s); random_cr_sqd.py sha256 2a32ebc5... (the file with the span option).
- Iteration-0 check (`random_cr_sampled_determinants_only_iteration_0_check.py`, output beside it): 196 cells (the 7 draw levels both grids
  hold, 100-10,000): same configurations 196/196, span dim <= |A| x |B| 196/196, E_span >= E_product - 1e-9 196/196 (from +0 to +0.61 Ha).
- Tests (test_suite/test_random_cr_sqd.py, 3 new, 19 in the file pass): off = default rows, no column; refused with pooling and with a
  carryover; H4 at 2/10/50/5000 draws x 3 seeds: every iteration variational, particle numbers right, energy and occupancies equal a dense
  solve in the span (pyscf, independent of PyCI) to 1e-8 / 1e-6, FCI whenever all 36 configurations are present; N2 2.50 at 300 draws:
  the same seed gives the same rows twice, iteration 0 has the A x B arm's configurations with dim <= and E >= - 1e-9, and its energy is
  the dense lowest root.

### 8d. Table

- `baseline_runs.csv` rebuilt: **6,184 rows**: random_cr 2,016, random_cr_pooled_alpha_and_beta_strings 2,016,
  **random_cr_sampled_determinants_only 1,680** (7 seeds x 10 levels x 6 iterations x 4 systems), ucj_sqd 168,
  ucj_sqd_pooled_alpha_and_beta_strings 164, **ucj_sqd_sampled_determinants_only 140**; the 4,364 earlier rows unchanged (as text, same
  order, against a copy taken before). `readout_baselines.md` regenerated.

### Text for bug ledger O-47 (the main session writes it)

> **2026-11-25, the span of the sampled determinants, no product.** UCJ-SQD: `standard_sqd.py` without `--split_spins` (its PyCI branch:
> one Lanczos root, Spectra, tolerance 1e-8 relative, an error on non-convergence) on the same samples as the split-spin rows, UCJ reps 3,
> 1e3-1e7 shots, 7 seeds, 4 systems (140 rows, no code change): in all 140 the dimension is the number of distinct sampled determinants
> and at most |A|·|B|, the energy at least the A × B one − 1e-9 Ha (and at least today's eight-root reruns of the stored N2 rows), and the
> dense lowest root of the span to 3.3e-13 Ha; the [2Fe-2S] rows equal the split-spins-off rows its earlier calls already held, bit for bit.
> random-CR: `random_cr_sqd.py --diagonalize_in_the_span_of_the_configurations_only` (off unless given; refused with
> `--pool_alpha_and_beta_strings` and with a carryover; old command lines give their rows, 8 checked), each iteration in the span of its
> configurations, solved as `standard_sqd.py`'s non-split branch, the next recovery reading that ground state's occupancies; 100 to 100,000
> draws, 7 seeds, 4 systems (280 runs, 8 min with 4 processes); at iteration 0, on the same draws, the dimension is at most and the energy
> at least the A × B arm's in 196 of 196 cells. Table: `experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/baseline_runs.csv`,
> baselines `ucj_sqd_sampled_determinants_only` and `random_cr_sampled_determinants_only`.
- Whole suite at the end (`PYTHONPATH=. .venv/bin/python -m pytest test_suite -q -p no:cacheprovider`, OMP 2): 1 failed, 1068 passed, 3 skipped, 79 warnings, 6 subtests passed in 269.26s (0:04:29) (logs/test_suite_after_span_arms.log).
  The one failure is `test_sqdlab_registry.py::test_registry_flags_and_methods_exist_in_the_driver_and_main`: the registry declares
  `--rounds-policy-estimated-error-threshold`, which the sweep driver does not have. Not from this step: sqdlab/registry.py was last
  written 18:28 UTC and main.py / experiments/parameter_sweep_naive_grid_search.py 23:08 UTC by another session (the estimated-error stop
  work); my registry change (17:47 UTC, the UCJ pooled knob) passed this test in the 18:10 UTC suite. Reported, not fixed. Every test of
  test_random_cr_sqd.py passed (19).
