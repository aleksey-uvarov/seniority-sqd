# UCJ-SQD and random-CR baselines at 10 orbitals (2026-11-25)

The two baselines of the new-loop benchmark figures (error against the diagonalized dimension, error against the shots) at N2 (10e,10o)
1.10, 1.50, 2.50 Å (HF frame) and [2Fe-2S] (10e,10o): random-CR in the grid's CASSCF frame, UCJ-SQD in the stored runs' frame `reopt`.
Task: `TASK.md`. Running log of every step and finding: `NOTES.md`. The table for the report agent: `baseline_runs.csv`
(built by `build_baseline_runs_table.py`), its read-out `readout_baselines.md` (same script).

## Systems, exact energies, seeds

| system | random-CR frame / FCIDUMP | UCJ-SQD frame / FCIDUMP | E_ref (Ha) |
|---|---|---|---:|
| 1.10 | HF / `hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_10o10e_FCIDUMP` | the same | -109.0482316438802 |
| 1.50 | HF / `.../n2_1_50_ccpvdz_10o10e_FCIDUMP` | the same | -108.92301971830987 |
| 2.50 | HF / `.../n2_2_50_ccpvdz_10o10e_FCIDUMP` | the same | -108.75703369194126 |
| fe2s2 | CASSCF / `hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805` (sha256 equal to the grid's copy) | reopt / `hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP` | -116.51718030417176 |

E_ref: the exact singlet energy of the grid reports (`E_ref` of `results/{n2,fe2s2}/rounds_and_shots_decided_during_the_run_grid/csv/*_round_runs.csv`).
In every system the lowest M_S = 0 root of any spin is that singlet (`verification/exact_energies_any_spin_output.txt`), so a product of
alpha and beta strings, which is not spin-adapted, is variational against E_ref.

Seeds: replicate k of every system uses sqdlab's `seed_for(seed_salt, system, k)` with the grid's salt (`n2`, `fe2s2`), k = 1..7: the seed
of the grid's QSENSE replicate k, and for k = 1..5 the seed of the stored UCJ-SQD replicate k (both checked against the records).

## random-CR (`random_cr_sqd.py`)

Uniform draws over {0,1}^20, the reference determinant appended, iteration 0 = the draws with 5 alpha and 5 beta electrons, iterations
1-5 = every draw corrected by qiskit-addon-sqd 0.14.1's `recover_configurations` with the occupancies of the iteration before; each
iteration diagonalizes the product of its distinct alpha and beta strings (lowest of 8 Davidson roots; the run stops with an error if
that root did not converge). The benchmark curve is the last iteration (5); every iteration's row is kept.

Arguments, explicit in every command (`run_random_cr.py` writes them; the manifest records each command):
`--cr_iterations 5 --carryover_threshold none --ref_orbitals 0,1,2,3,4 --fci_energy <E_ref> --davidson_tol 1e-08 --davidson_max_cycle 1000
--seed <seed> --shots <S>`. Reference determinant: orbitals 0-4 doubly occupied (PyCI's `add_hartreefock_det`, the HCI benchmark's "hf"
seed); in the N2 HF frame this is the RHF determinant, in the [2Fe-2S] CASSCF (localized) frame it is not. Carryover off and 5 iterations:
the script's committed defaults. Davidson tolerance = the UCJ-SQD runs' `--eigensolver-tol` (pyscf SelectedCI's own default is 1e-9); 1000 iterations = `SPLIT_SPIN_DAVIDSON_MAX_CYCLE`.
One process per run, at most 2 at once, 2 threads each.

**Shot grid (declared 2026-11-25 01:58 EST = 06:58 UTC, after the one-seed probe, before the production runs):** 10, 20, 30, 50, 100, 200, 300, 500,
1000, 2000, 5000, 10000 draws (12 levels), replicates 1-7, the four systems: 336 runs. The probe (replicate 1, `random_cr_probe/`,
48 runs, 4.3 min with 2 workers) gave last-iteration dimensions of about 100 (10 draws), 330, 700, 1,900, 5,500, 14,000, 23,000,
35,000, 52,000, 62,000, 63,250 and 63,500 of 63,504 (10,000 draws), in every system. Projection: about 30 min with 2 workers.

**Second arm (TASK.md step 5, the published product space):** `random_cr_pooled_alpha_and_beta_strings/`, the same commands plus
`--pool_alpha_and_beta_strings` (each iteration diagonalizes U x U, U = the iteration's alpha and beta strings pooled), the same 336
(system, seed, shots) cells; `baseline = random_cr_pooled_alpha_and_beta_strings` in the table. Without the flag the script gives the
rows it gave before the flag existed (checked on 6 production runs).

**Third arm (2026-11-25, NOTES.md section 8): the span of the configurations only, no product of strings.** The same commands plus
`--diagonalize_in_the_span_of_the_configurations_only` (each iteration diagonalizes its configurations themselves, PyCI's Lanczos as in
standard_sqd.py without --split_spins), 4 workers. **Draw grid (declared 2026-11-25 23:07 UTC, after a one-seed probe, before the
production runs): 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000 draws (10 levels), replicates 1-7, the four systems: 280
runs.** Why: the dimension is at most the number of distinct configurations (the probe's last iteration: about 297 at 300 draws, 2,750 at
3,000, 18,900 at 30,000, 38,000 at 100,000), so the first arm's grid would stop near 1e4; a run costs about 2.3 s plus 0.28 s per 1,000
draws (recovery dominates), so this grid is projected at about 9 min of wall time with 4 processes (the coordinator's budget: about 10
min). It stops at 1e5 draws, a mean dimension of about 38,000 of 63,504; 2e5 draws would add about 7 min. `baseline =
random_cr_sampled_determinants_only` in the table. Probe: `random_cr_sampled_determinants_only_probe/` (replicate 1, 300 to 100,000 draws).

## UCJ-SQD (`standard_sqd.py` through the sweep driver)

The stored runs (shots 1e4-1e7, replicates 1-5):
N2 `experiments/N2_sweep_important_reruns/n2_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none`,
[2Fe-2S] `experiments/Fe2S2_sweep_end_to_end_2026-10-21/fe2s2_10o_end_to_end_fe2s2_reopt_ucj_ccsdreference-input_allownonconvergedccsd_tol1e-08_pprot-none`.
Added here by the generator studies `studies/{n2,fe2s2}_10o_ucj_sqd_baseline_more_seeds_and_fewer_shots.toml` (copies of the stored
UCJ experiment blocks; sweep roots `ucj_sqd_sweep_root_{n2,fe2s2}/`): shots 1e2 and 1e3 for replicates 1-7, shots 1e4-1e7 for
replicates 6 and 7. Every planned call equals the stored call of its system token by token except `--shots`, `--seed` and `--output_dir`
(`ucj_dry_run_check.py`, output `ucj_dry_run_check_output.txt`). The table reads UCJ repetitions 3, split spins on (the owner's curve).

- Four calls (N2 1.10, replicates 2, 3, 6, 7, shots 1e2/1e3) exited 1 because one configuration outside the table failed (1e3 shots, UCJ
  reps 1: standard_sqd.py's 8-root Davidson did not converge on a 4 x 4 product space); their other rows succeeded and are read.
- The UCJ CSVs record no alpha/beta string counts (`SDs_pre_split` is the number of distinct sampled determinants):
  `ucj_alpha_beta_string_counts.py` reruns standard_sqd.py `--sample_only` for each table row and counts them (168 of 168 rows
  reproduced exactly: distinct determinants and |A| x |B| equal the CSV's); `ucj_alpha_beta_string_counts.csv`, `ucj_sampled_determinants/`.
- `ucj_reproduction_check.py` reruns the stored calls of N2 replicates 1-5 and [2Fe-2S] replicate 1 on today's code: same spaces in
  every row; energies within 5e-9 Ha at 1.10 and 1.50 Å, bit-identical for [2Fe-2S]; at 2.50 Å the stored rows (one Davidson root,
  before bug ledger R-52) are up to 3.7 mHa (UCJ reps 2) and 13 µHa (reps 3, the table's) above the lowest root of their own space.
  The table keeps the stored values (`source_file` marks them).

**Pooled UCJ-SQD (2026-11-25, NOTES.md section 7):** `standard_sqd.py --pool_alpha_and_beta_strings` (U x U, U = the sampled alpha and
beta strings pooled), through the generator studies `studies/{n2,fe2s2}_10o_ucj_sqd_baseline_pooled_alpha_and_beta_strings.toml` (sweep
roots `ucj_sqd_pooled_sweep_root_{n2,fe2s2}/`): UCJ reps 3, split spins on, shots 1e2-1e7, replicates 1-7, the seeds (so the samples) of
the unpooled rows; `baseline = ucj_sqd_pooled_alpha_and_beta_strings` in the table (164 of 168 rows; 4 failed solves, listed in the
read-out). Checks: `ucj_pooled_dry_run_check.py`, `ucj_pooled_cell_checks.py` (outputs beside them).

## Units of `baseline_runs.csv`

`energy`, `error`: Ha (`error` = energy − E_ref). `dim`: determinants in the diagonalized product space (= `n_alpha_strings` ×
`n_beta_strings`). `shots`: draws (random-CR: uniform draws over {0,1}^20, before postselection; UCJ-SQD: measurements of the UCJ state).
`wall_seconds`: s; random-CR: the summed time of iterations 0..k of the run (recovery and solve; not the FCIDUMP read, the draws or the
interpreter start, which the manifest's whole-run `wall_seconds` include); UCJ-SQD: the row's `execution_time` (the whole standard_sqd.py
process). `recovery_iteration`: 0 = postselection only. `source_file`: the raw CSV the row comes from, relative to the repository root.

## Folder

- `random_cr_probe/` (the one-seed probe), `random_cr/`, `random_cr_pooled_alpha_and_beta_strings/` (the second arm): `raw/<system>/replicate_<k>/random_cr_shots<S>.csv`,
  `logs/`, `runs_manifest.jsonl`.
- `ucj_sqd_sweep_root_{n2,fe2s2}/`: the sweep driver's output and manifests; `ucj_reproduction_check/`: stored replicate 1 rerun.
- `verification/`: the checks of `random_cr_sqd.py` (step 2) and their outputs; `test_suite/test_random_cr_sqd.py` holds the same as tests.
- `environment_before.txt`, `environment_after.txt`: `uv pip freeze` of `.venv` around the install of qiskit-addon-sqd 0.14.1.

## Since 2026-11-26: singlet baselines

Owner, 2026-11-26: "benchmarks should enforce singlet baseline. Delete the old runs which don't" (keeping what archives read). Every
baseline is now solved under the soft singlet penalty λ = 0.2 Ha (bug ledger O-52): UCJ-SQD in `ucj_sqd_soft_singlet_penalty_2026-11-26/` and
the `*_softsingletpenalty0.2` replays, random-CR in `soft_singlet_penalty_0.2/`; `baseline_runs.csv` holds only those rows. Deleted on
2026-11-27 (owner): the any-spin `ucj_sqd_sweep_root_*`, `ucj_sqd_pooled_sweep_root_*`, the any-spin span experiments, `random_cr`,
`random_cr_pooled_alpha_and_beta_strings`, `random_cr_sampled_determinants_only`, both probes and the first, stalled penalized arm
`random_cr_soft_singlet_penalty`. The sections above describe them as they were; the check scripts that read them cannot be rerun, their
recorded outputs stay. Kept: `ucj_reproduction_check/` (O-48) and `ucj_sampled_determinants/` (spin-independent samples).
