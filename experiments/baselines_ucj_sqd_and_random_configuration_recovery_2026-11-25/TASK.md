# Task: the UCJ-SQD and random-CR baselines at 10 orbitals, for the new-loop benchmark figures (owner, 2026-11-25)

Owner's words: "We are benchmarking against HCI right now, but I also want benchmarks against UCJ and against noise plus
configuration recovery. There's code for that already." And, as a stretch goal: "fix the Cartesian product diagonalization that
we're currently doing so it actually fits properly IBM's methods."

You install one package, verify one script, run the two baselines and hand back one table. Two other agents work in this
repository at the same time (section 8). Keep `NOTES.md` in this folder from your first tool calls on and append each step and
finding as you go.

## 1. Context

- The figures to serve: error against the diagonalized dimension, and error against the shots, for QSENSE's new loop at N2 (10e,10o)
  1.10, 1.50, 2.50 Å (HF frame) and [2Fe-2S] (10e,10o) (CASSCF frame). QSENSE's points span about 2e2 to 5e4 determinants and
  3e2 to 7e6 shots. The Hilbert space is 63,504 determinants at both systems. Systems, FCIDUMP files and exact energies: the grid
  studies `studies/{n2,fe2s2}_10o_rounds_and_shots_decided_during_the_run_grid.toml` and their reports
  `results/{n2,fe2s2}/rounds_and_shots_decided_during_the_run_grid/csv/` (`E_ref` in `*_round_runs.csv` is the exact singlet energy).
- **Random-CR** is `random_cr_sqd.py` (commit `4fada148`): uniform random bitstrings, qiskit-addon-sqd's `recover_configurations`,
  the lowest root in the product of the distinct alpha and beta strings. Bug ledger O-44 (`docs/21_CODE__BUG_LEDGER.md`): it does
  not run, because `qiskit-addon-sqd` is not installed in `.venv`; only iteration 0 was checked, with the recovery stubbed out;
  the recovery iterations and the occupancy convention passed to the package are unchecked. Read the entry.
- **UCJ-SQD** is `standard_sqd.py`, run through the sweep driver (`driver = "ucj"`). Stored runs, already read by the grid reports
  (`csv/*_ucj_variants.csv`): N2 `experiments/N2_sweep_important_reruns/n2_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none`
  and [2Fe-2S] `experiments/Fe2S2_sweep_end_to_end_2026-10-21/fe2s2_10o_end_to_end_fe2s2_reopt_ucj_ccsdreference-input_allownonconvergedccsd_tol1e-08_pprot-none`;
  shots 1e4 to 1e7, 5 seeds. The owner's rule for this baseline: split spins on (the product of alpha and beta strings), three
  UCJ repetitions for the curve, CCSD amplitudes not optimized, no orbital rotation. On [2Fe-2S] its errors are about 0.2 Ha
  (the RHF-based UCJ state does not reach the antiferromagnetic ground state); that is known, not a defect.
- A caveat already measured (O-44): at 10 orbitals 1e4 uniform draws give 52,650 of the 63,504 determinants before any recovery.
  The random-CR shot grid must therefore start very low.

## 2. Step 1: install `qiskit-addon-sqd` into `.venv` (owner's decision, 2026-11-25)

- Before: save the installed package list to `environment_before.txt` here.
- Dry run first. **Stop and report, installing nothing, if the install would change the version of any package already
  installed** (numpy, qiskit, pyscf, ffsim, pyci, block2 or any other): sweeps of another agent are running from this environment.
- Install only what is new. Do not run `uv run`, `uv sync`, `uv add` or `uv lock` (they re-resolve the environment); install into
  `.venv` directly (`uv pip install --python .venv/bin/python ...` or the venv's pip, whichever the environment supports).
- After: save the list to `environment_after.txt`, add `qiskit-addon-sqd` to the dependencies in `pyproject.toml`, and say in your
  hand-back that `uv.lock` was not updated.
- Then run the test suite once, without the sweep tests while sweeps are running:
  `PYTHONPATH=. .venv/bin/python -m pytest test_suite -q -p no:cacheprovider --deselect test_suite/test_sqdlab_sweep.py`
  (on 2026-11-24 the whole suite gave 1,012 passed, 3 skipped). Report the counts.

## 3. Step 2: verify `random_cr_sqd.py` before any production run (O-44's "Not checked")

Write the checks as a script here (and its output), and as tests in a new file `test_suite/test_random_cr_sqd.py`:

- **The convention.** Read the installed package's `recover_configurations` and state its bitstring layout and the layout of the
  occupancies it expects. Show on a constructed case (occupancies that pin chosen orbitals of one spin) that the script passes
  alpha, beta and the orbital order as the package reads them.
- **Particle numbers.** After recovery every configuration has the right numbers of alpha and beta electrons.
- **A system small enough to enumerate** (H4 or similar): the loop's energies are variational at every iteration, and with every
  configuration present the result is the FCI energy.
- **N2 (10e,10o), few shots:** the same seed gives the same rows twice; the product-space solve converges (bug ledger R-38, R-52).

If a check fails, fix the script if the defect is in it, record what you changed and why, and rerun every check. If the defect
is a question of method (what the baseline should be), stop and report.

## 4. Step 3: the random-CR runs

- Systems: the four above, the grid studies' FCIDUMP files and frames. Seeds: 7 per system, the grid's replicate seeds
  (`sqdlab`'s `seed_for(seed_salt, system, replicate)`, replicates 1 to 7), so that a replicate shares its seed with QSENSE's.
- Shots: a grid chosen so that the mean diagonalized dimension runs from about 1e2 to the whole space with at least 8 levels
  (probe one seed first; expect levels between about 10 and 1e4 draws). State the grid in `README.md` before the production runs.
- Every argument explicit in every command (the owner wants no silent default): the recovery iterations, the carryover threshold,
  the reference determinant, the Davidson settings, the seed, the exact energy.
- One process per run, at most 2 at once, `OMP_NUM_THREADS=2`. If the projection is above 4 hours, drop the largest shot levels
  (the space is saturated there) and say so.
- The benchmark curve is the last recovery iteration; keep every iteration's row.

## 5. Step 4: UCJ-SQD, more seeds and fewer shots

- Add what the stored runs lack for these figures: replicates up to 7 at the stored shot levels, and the shot levels 1e2 and 1e3
  for all 7 replicates. Three UCJ repetitions, split spins on, the stored runs' recipe otherwise: build the commands through the
  sweep driver from generator study files of your own (`studies/{n2,fe2s2}_10o_ucj_sqd_baseline_more_seeds_and_fewer_shots.toml`,
  copies of the UCJ experiment blocks of `studies/n2_important_reruns.toml` and `studies/fe2s2_10o_end_to_end.toml`), with sweep
  roots in this folder. Dry run: each call equals the stored call of its system token by token except the shots, the replicate,
  the seed and its own paths.
- Find out first how the stored UCJ runs' seeds were chosen, and keep the new replicates consistent with them. Never write into a
  stored experiment folder.
- Do not edit `standard_sqd.py`: `main.py` imports it and another agent's sweeps are running.

## 6. Step 5 (stretch, only after steps 1 to 4 are done and noted): the published product space

- The published SQD recipe (Robledo-Moreno et al. 2025; qiskit-addon-sqd) pools the alpha and beta strings into one set U for a
  closed-shell system and diagonalizes in U × U. `random_cr_sqd.py` and `standard_sqd.py --split_spins` use the product A × B of
  the two separate sets, which is contained in U × U (`docs/manuscript_numerics_2026-10-27/numerics_revision_notes.md`, the UCJ-SQD
  paragraph; O-44, "Left by the owner for later").
- From the installed package's source, list every way our product-space step differs from its workflow (the pooled set; the
  subsampling into batches; the spin penalty of its solver; anything else), each with the file and function on both sides.
- Implement the pooled set in `random_cr_sqd.py` only, behind an explicit argument that is off unless given (old command lines
  must give the same rows), with a test. Run it as a second arm on the same seeds and shots.
- For `standard_sqd.py`, write the change as a note (what, where, which test), and do not make it.

## 7. The table to hand back: `baseline_runs.csv` in this folder (script-generated; the report agent reads it)

One row per run and, for random-CR, per recovery iteration:

`baseline` (`random_cr`, `random_cr_pooled_alpha_and_beta_strings`, `ucj_sqd`), `system` (`1.10`, `1.50`, `2.50`, `fe2s2`),
`frame`, `replicate`, `seed`, `shots`, `ucj_repetitions` (UCJ only), `recovery_iteration` and `is_last_recovery_iteration`
(random-CR only), `n_alpha_strings`, `n_beta_strings`, `dim` (the diagonalized dimension), `energy` (Ha), `error` (Ha, above the
exact singlet energy), `wall_seconds`, `source_file`. The stored UCJ runs go in too (three repetitions, split spins on), marked
by their source file. Units in the README. Raw outputs stay beside it.

Also a script-generated `readout_baselines.md`: per baseline, system and shot level, the mean and one SD over the seeds of the
dimension and the error, and the number of seeds. State no verdict.

## 8. Limits, and the other two agents

- Python: `.venv/bin/python` with `PYTHONPATH=.` from the repository root. Never `uv run`.
- Git: no command that changes anything (no add, commit, stash, checkout, branch, worktree). Delete nothing.
- You may edit: `random_cr_sqd.py`, `pyproject.toml` (one dependency line), your new test file, your two new study files, this
  folder. Nothing else: not `standard_sqd.py`, not `main.py`, nothing under `sqdlab/`, `results/` or a stored experiment folder.
  Do not edit `docs/21_CODE__BUG_LEDGER.md`: report what should change in O-44 and the main session writes it.
- Do not write a file named `report.md`. Do not generate reports.
- A run agent has QSENSE sweeps going with 5 `main.py` processes; the laptop has 15 cores and 24 GB. Check `pmset -g batt` and free
  memory before launching, and stay at 2 processes.
- A report agent edits `sqdlab/` report code. If a sweep-driver call fails to start with an import error from `sqdlab`, wait a
  minute and retry once; if it persists, stop and report.

## 9. What to return

The install's outcome (what was added, that nothing else changed, the suite's counts); each verification check and its result,
and anything you changed in `random_cr_sqd.py`; the shot grids; run counts and wall times; the path of `baseline_runs.csv` and the
read-out's table; for the stretch step, the list of differences and what was implemented; anything that surprised you.
