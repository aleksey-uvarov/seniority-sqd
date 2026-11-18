# Task: make UCJ-SQD use the pooled-string subspace of Robledo-Moreno et al., then regenerate the UCJ-SQD baseline

Work in the `seniority-sqd` repository. Read `AGENTS.md` first and follow it. In particular: ask the owner before any commit,
branch, push, deletion or compute launch. Keep a flag rather than removing behaviour. Do not overwrite raw data or existing records.

## Why

The UCJ-SQD baseline's split-spin branch (`standard_sqd.py`, `else:` branch of `if not args.split_spins`, about L247–275) collects the
distinct sampled α strings 𝒜 and the distinct sampled β strings ℬ separately. It then diagonalizes in 𝒜×ℬ through
`pyscf.fci.selected_ci.kernel_fixed_space(..., (ci_strs_a, ci_strs_b))`, which builds exactly the product of the two lists it is given.

Robledo-Moreno et al. (Sci. Adv. 11, eadu9991 (2025), Materials and Methods, "Conservation of spin"; repo copy
`docs/sciadv.adu9991-2.pdf`, pp. 9–10) instead pool the unique strings of *both* halves into one set 𝒰. They then diagonalize in 𝒰×𝒰, so that
the determinant set is closed under spin inversion. qiskit-addon-sqd 0.14.0 does the same with `solve_fermion(open_shell=False)` (its default),
and exposes it as `symmetrize_spin=True` in `diagonalize_fermionic_hamiltonian`.

For N↑ = N↓, 𝒜×ℬ ⊆ 𝒰×𝒰, and it is strictly smaller whenever 𝒜 ≠ ℬ. That holds in at least 138 of the 155 stored UCJ runs, whose dimensions are not
perfect squares. So our baseline is not the published recipe, and the pooled version can only lower its energy for the same samples.

## Step 0: report before changing anything

1. Check whether the existing UCJ runs saved their sampled bitstrings or determinants anywhere: run folders, logs, the record JSONL,
   and the sample-export branch near `standard_sqd.py` L190–202 (it writes sampled strings and exits). If they did, the fix is a re-diagonalization of stored samples with no new
   sampling. Say which of the three sources below have samples on disk.
2. Confirm that a rerun from a record's command reproduces its samples exactly. Experiment inventory row 39 reports this for N₂ (14o,10e) at
   1e7. Name the seed and sampling path.
3. Estimate the cost: number of runs, sampling against diagonalization time, and the expected dimension growth. Report |𝒜|, |ℬ| and |𝒜∪ℬ| for a
   few existing runs if the logs print "unique single-spin SDs". Respect the local concurrency rule (handoffs: at most 5–6 processes at
   1e5–1e7, 2 at 1e8) and the 2026-10-20 memory guard.

Stop and report Step 0 to the owner before Step 1.

## Step 1: code (after the owner agrees)

- Add an opt-in flag to `standard_sqd.py`, e.g. `--pool_spin_strings`. When it is set together with `--split_spins`, use
  `U = sorted(set(A) | set(B))` and pass `(U, U)` to `kernel_fixed_space`. Refuse it when `nelec[0] != nelec[1]`; the script already refuses
  split spins in that case. Keep the current behaviour as the default, so existing records stay reproducible.
- Keep the R-52 solver conventions unchanged: `SPLIT_SPIN_DAVIDSON_MAX_CYCLE`, lowest of `SPLIT_SPIN_DAVIDSON_NROOTS` roots, and the
  convergence check.
- Print and record |𝒜|, |ℬ|, |𝒰| and the final dimension in the run record, so the sweep driver and sqdlab can read them.
- Thread the flag through the UCJ sweep driver and the run-record knobs, so a pooled run gets its own condition name (e.g. a `poolspin`
  token next to `splitspins`) and sqdlab never mixes pooled and unpooled runs in one curve. Check `sqdlab/baselines.py` and the
  `[benchmark.ucj]` / `[benchmark.ucj.curve]` handling (`reps`, `split_spins`) and add the knob there.
- Tests in `test_suite/`:
  - A tiny closed-shell case (e.g. H₄ or (2e,2o)) where 𝒜 ≠ ℬ. Check that the pooled space equals 𝒰×𝒰, that it contains 𝒜×ℬ, and that its energy is ≤ the unpooled energy.
  - The (2e,2o) example from the paper: sampling only |1001⟩ must yield a spin-inversion-closed set.
  - A regression test that the default path is unchanged.
- Add a bug-ledger / docs entry stating that UCJ-SQD records before this change use 𝒜×ℬ, not the published 𝒰×𝒰.

## Step 2: data (after the owner sets the budget)

Regenerate only the UCJ-SQD curve used in the manuscript: L = 3 (reps 3), split spins on, no post-sampling rotation, five replicates, same seeds and
budgets as the current curve, now with pooled strings:

- N₂ (10o,10e), 1.10 / 1.50 / 2.50 Å, 1e4–1e7. Source today: `n2_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none` (read by `studies/n2_10o_end_to_end.toml`).
- N₂ (14o,10e), same geometries, 1e5–1e8. Source: `n2_14o_sector_growth_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none`, including the 1e8 rows stitched by `experiments/manuscript_datapoints_queue_2026-10-26/stitch_ucj_1e8.py`.
- [2Fe–2S] (10o,10e), frame `reopt` (option A), 1e4–1e7. Source: `fe2s2_10o_end_to_end_fe2s2_reopt_ucj_ccsdreference-input_allownonconvergedccsd_tol1e-08_pprot-none`.

Use stored samples if Step 0 found them; otherwise rerun from the records' commands with the new flag into a new sweep root. Keep the old records.
Verify on one cell per system that the sampled determinants match the old record before trusting the rest.

## Step 3: reports

Point the three studies' `[benchmark.ucj]` curves at the pooled runs (or add a selector), regenerate the three end-to-end reports and their
`_fixed_conditions_in_caption` copies, and the Fe₂S₂ important-reruns report, which reads the end-to-end UCJ runs. Then write a short table per
system, geometry and budget giving the UCJ-SQD error and dimension, old against pooled, and the expanding-protocol / UCJ error ratio, old against
pooled. Put the table in a new doc under `docs/`.

## Do not

- Do not change Q-SENSE code or any non-UCJ result.
- Do not launch runs, commit or push without the owner's explicit go-ahead.
- Do not report the pooled baseline as "the published method" in prose unless every listed difference (truncated LUCJ on hardware, configuration recovery, batching) is also stated.

## Hand back

The Step 0 report, then (if approved) the code diff, test results, run inventory (cells, wall time, failures), and the old-vs-pooled table.
The manuscript text that depends on this (`docs/manuscript_numerics_2026-10-27/numerics_revised.tex`, the UCJ paragraph and every "× UCJ-SQD"
number) will be updated afterwards from that table with `numbers_from_csv.py`.
