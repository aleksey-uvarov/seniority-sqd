# Plan: a stop on the run's own estimate of its error, admission thresholds above 1e-3 Ha, and a second-order corrected energy (2026-11-24)

Status 2026-12-13: parked. Owner, 2026-11-25: a promising future direction, not current development. The code is `e2a081ec` on
branch `estimated-error-stop-and-second-order-energy`, not on `main`; arm B replicate 1 ran (144 runs), replicates 2-7 did not
(bug ledger O-51).

Status: **declared 2026-11-24, before any new run; nothing launched yet.** Later the same day the owner also asked for the grid
extended to three larger ε1 and two larger admission thresholds
(`docs/handoff_2026-11-24_three_larger_energy_lowering_thresholds_and_two_larger_admission_thresholds_on_the_grid.md`) and for both
to be done. That extension runs first and contains arm A's settings of section 5, so arm A is read from it and not run twice;
arm B starts with replicate 1 (144 runs) and the other six replicates wait for his word (this plan's handoff, top). Written by a planning session that implemented and ran nothing; the stored-run
numbers of section 1 are its only computation (scripts and read-outs:
`experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/estimated_error_stop_2026-11-24/replay_on_stored_rounds/`).
Handoff for the implementing session: `docs/handoff_2026-11-24_stop_on_the_estimated_error_and_second_order_corrected_energy.md`.
Nothing is committed. The shot policy (the highest-scored state gets b) and the allocation scorer (exact PT, no amplitude access) are the
owner's decisions of 2026-11-23 (`2026-11-22_final_verdicts_of_the_new_loop.md`, section 0) and are not reopened here.

Units: the admission threshold is a threshold on sqrt(D_res), in Ha (owner, 2026-11-23 and again 2026-11-24). The stored grid's levels
are 1e-3, 3.2e-4 and 1e-4 Ha; their records hold the squared values 1e-6, 1e-7, 1e-8.

## 0. The owner's decisions (2026-11-24)

| question | answer |
|---|---|
| What ends a run? | Test both as arms at 10 orbitals first: the current stop (last energy lowering below ε1) and a stop on the estimated error. |
| The target error | Chemical accuracy (1.6 mHa); a lower error is always better. |
| Among settings that reach it | The smallest dimension, then the fewest shots, then the fewest rounds. |
| A second-order corrected energy | "Sure, let's try it." |
| The second stop of the new rule (for a run that cannot reach δ) | The last energy lowering below ε1, and only that. |
| Admission threshold | New runs at 1e-3, 3.2e-3 and 1e-2 Ha, read together with the stored data at 1e-4 Ha. |
| b | 1e2, 1e3, 1e4, 1e5. |

## 1. Why: what the stored runs show

- **A run already holds an estimate of its own error.** The exact-PT allocation score of a state is the Epstein-Nesbet second-order
  energy of its determinants not yet in the bag, against the round's ψ0. Summed over the admitted states, plus the same sum over the
  sectors left out (the admission certificate of `sqdlab.error_bound`), it is the second-order energy of ψ0 over everything outside
  the bag. Against the true error of that ψ0 (before rotation; highest-scored policy, exact PT, every b and ε1):

  | system | estimate / true error, geometric mean (smallest to largest run) | runs | true errors (mHa) |
  |---|---|---|---|
  | N2 10 orbitals, 1.10 / 1.50 / 2.50 Å | 1.03 (1.00 to 1.07) / 1.00 (0.94 to 1.04) / 0.93 (0.88 to 0.99) | 252 each | 0.05 to 17 |
  | N2 14 orbitals, 1.10 / 1.50 / 2.50 Å | 1.00 (0.99 to 1.01) / 0.98 (0.97 to 0.99) / 0.93 (0.92 to 0.94) | 23 / 23 / 22 | 0.2 to 4.9 |
  | [2Fe-2S], admission at 1e-4 / 3.2e-4 / 1e-3 Ha | 0.90 (0.85 to 0.95) / 0.89 (0.86 to 0.91) / 0.82 (0.81 to 0.84) | 84 each | 0.001 to 0.26 |

  On [2Fe-2S] at 1e-3 Ha the scores alone are 0.03 of the error: the rest is the sectors left out, so the certificate is needed.
- **The current stop sets the number of rounds, not the error.** A run ends on one round whose lowering collapses: the same shots as
  the rounds before (0.55 to 1.5 of their median) and a lowering 4 to 500 times below the median of the three rounds before at 10
  orbitals, 2 to 19 times at 14 orbitals (medians per setting). Rounds at the stop, medians per setting, at
  ε1 = 1e-4 / 1e-5 / 1e-6 Ha: 5 to 13 / 8 to 24 / 12 to 29 at 10 orbitals and 8 to 11 / 17 to 54 / 51 to 80 at 14 orbitals, nearly the
  same at every b; a round draws 1.2 to 10 times b shots. So the total shots are about b times a number ε1 sets, and the error follows.
- **A stop on the scores, replayed on the stored rounds** (δ = 1.6 mHa, N2 10 orbitals, admission at 1e-3 Ha). Every seed gets there
  at b ≥ 1e3, and the true error where it fires is at most 1.1 δ in every seed (the estimate reads up to 7 % low at 1.50 and 2.50 Å).
  At b = 100 only 2.50 Å gets there, at up to 1.13 δ. At b = 1e3 it fires at 1.6e4, 3.8e4, 1.8e4 shots and 2,500, 4,860, 4,030
  determinants (1.10, 1.50, 2.50 Å). At 14 orbitals (b = 1e4, 6 seeds) it fires at 1.10 and 1.50 Å, at most 1.03 δ, and never at
  2.50 Å. The replay cannot follow a stored run past its own stop, which is why new runs are needed.
- **Dimension first, on the stored grids** (exact PT, error after rotation at most 1.6 mHa in every seed, smallest mean dimension):
  highest-scored 3,162 / 5,041 / 3,333 / 17,215 and lowest-scored with the high floor 1,979 / 5,452 / 3,865 / 7,378 (N2 1.10, 1.50,
  2.50 Å, [2Fe-2S]). Where the lowest-scored policy is smaller, no highest-scored run of the grid stops early enough: at N2 1.10 Å
  its b = 1e5 runs end at 6,900 determinants and 0.17 mHa or lower, and on [2Fe-2S] its smallest b ends at 0.16 mHa. The replay
  stops a highest-scored run at 1,120 determinants at N2 1.10 Å (b = 1e5, true error 0.69 mHa before rotation) and at about 7,600
  determinants and 1,000 shots on [2Fe-2S] (b = 100, 1.05 mHa).

## 2. Definitions

- **Estimated error of a round's ψ0** (Ha): E2(ψ0) = Σ over every determinant d outside the bag that H connects to ψ0 of
  ⟨d|H|ψ0⟩² / (H_dd − E0), with the exact-PT scorer's guard (a determinant whose denominator is below `DIV_GUARD` is skipped and
  counted). It has two parts, split by the sector of each determinant (the open-shell pattern the residual result already carries):
  the admitted sectors (with exact PT this part should equal the sum of the round's allocation scores, already computed; any
  difference is reported, not absorbed) and the sectors not admitted.
- **Stop on the estimated error**: in round r ≥ 2, after admission and scoring and before sampling, if E2 of the previous round's ψ0
  is at most δ, the round is not sampled and the run ends with the previous round's state (the same place and way as the existing end
  `no_score_left`). The existing test (last lowering below ε1, after a round's solve) stays as the second stop.
- **Second-order corrected energy**: E0 − E2(ψ0) for the final ψ0. Not variational.

## 3. Decisions the runs settle, and how each is read (declared before the runs)

Every count is "k of 7 seeds" per system, b and admission threshold. Better than a reference is never a miss. Picks are per system; a
pooled statement only when the same setting is picked at all four systems. Two means within a factor 0.9 to 1.11 count as equal.

| | decision | read | verdict rule | why, and what would refute it |
|---|---|---|---|---|
| D1 | Does the stop on the estimated error deliver the wanted error, and is it better than the current stop? | Arm B (stop at E2 ≤ δ; δ = 1.6, 0.5, 0.16 mHa; second stop ε1 = 1e-8 Ha) against arm A (ε1 = 1e-4, 1e-5, 1e-6 Ha alone). Per run: which stop ended it; error before and after rotation; dimension; shots; rounds. | **Delivers δ** in a cell: error after rotation at most δ in 7 of 7 seeds. **Better than A** at a system: among the cells that deliver 1.6 mHa, B's best cell has the smaller mean dimension than A's best; equal dimension, then fewer shots; equal shots, then fewer rounds. | Why: it ends a run at the wanted error instead of at the first collapsed round. Refuted if (a) the estimate over the true error before rotation, at the run's end, has a geometric mean outside 0.8 to 1.1 in a cell or any run below 0.7 or above 1.2; (b) where arm A at ε1 = 1e-6 Ha reaches δ in 7 of 7 seeds, arm B ends by its second stop before δ in 2 or more seeds; (c) B's best cell is not smaller than A's at any system. |
| D2 | How large can the admission threshold be at chemical accuracy? | The levels 1e-4 and 3.2e-4 (stored), 1e-3, 3.2e-3, 1e-2 Ha (new): per level, whether 1.6 mHa is delivered, and the dimension where it is. The part of E2 outside the admitted states, per round. | The pick per system: the level with the smallest mean dimension among those that deliver 1.6 mHa in 7 of 7 seeds (then shots, then rounds). | Why: a larger threshold admits fewer sectors, until what is left out costs more than δ. Predicted from the stored linear law on [2Fe-2S] (the sectors left out cost 70 to 95 Ha⁻¹ times the squared threshold): about 0.7 to 1.0 mHa at 3.2e-3 Ha (delivers, barely) and 7 to 9.5 mHa at 1e-2 Ha (cannot deliver; the run must end by the second stop with E2 above δ). N2 1.10 Å (stored fit): 0.07 mHa and about 4 mHa. Refuted if the measured cost of the sectors left out is off these by more than a factor 2. |
| D3 | Which b at chemical accuracy? | Arm B at δ = 1.6 mHa, b = 1e2 to 1e5: delivered or not, dimension, shots, rounds, and the overshoot (error after rotation over δ). | The pick per system by the owner's order. | Why: a small b stops close to δ with few shots and many rounds; a large b overshoots δ in two or three rounds of deeply sampled sectors (stored replay, N2 1.10 Å: 1,120 determinants at 0.69 mHa with b = 1e5 against 2,500 at 1.34 mHa with b = 1e3). Refuted for "a large b gives the smaller dimension" if the dimension at the stop does not fall from b = 1e3 to 1e5 at any system. |
| D4 | Is the second-order corrected energy worth reporting? | Signed error of E0 − E2 against the exact energy, per run, beside the variational error; the same correction on HCI (HF seed; AF seed too on [2Fe-2S]) at its stored thresholds; both before any rotation. | **Helps** in a cell: the absolute corrected error is below the variational error in 7 of 7 seeds. **Against HCI**: corrected QSENSE over corrected HCI at the same dimension (log-log interpolation of HCI's corrected curve), below 1 in 7 of 7 seeds, the rule of the verdict page. Also counted: runs whose corrected energy is below the exact one. | Why: ψ0 is already close to the exact state, so second order captures most of what is missing (section 1). Refuted as a reportable number if the corrected error changes sign between seeds of one cell in more than 2 of 7, or if corrected HCI is better at the same dimension at every system. |

D1 to D3 need the new runs of section 5. D4 needs no sampling for the stored runs and for HCI (section 6).

## 4. Code changes

No default changes; a run without the new argument must give byte-identical records (owner: never change a default old runs depend on).

1. **`utils_sample_reallocation_optimized.py`, `adaptive_sample`.** In every round r ≥ 2 the round's `round_residual_outside_bag`
   result (computed for admission at line 645 and reused by the exact-PT scorer) holds ⟨d|H|ψ0⟩ for every determinant outside the bag.
   Compute E2 from it and from H_dd (the scorer's `_make_hdiag_cache`), with the guard of `make_en_scorer` (lines 1281-1285), and its
   two parts. Record on the round-summary row **of the round whose ψ0 it describes**: the estimate, its part in the admitted states,
   its part outside them, the number of determinants skipped by the guard. After the last sampled round compute it once more for the
   final ψ0, so the last row is filled too. Suggested column names: `second_order_energy_outside_the_bag`,
   `second_order_energy_in_admitted_states`, `second_order_energy_outside_admitted_states`, `second_order_determinants_skipped_by_guard`.
2. **The stop.** One optional argument, `--rounds_policy_estimated_error_threshold` (Ha), valid only with
   `--rounds_policy until_energy_lowering_below_threshold` and only with the allocation scorer `en` without amplitude access
   (`adaptive_round_policies.round_policy_option_errors`). When given, the check of section 2 runs where `no_score_left` is decided;
   the new end reason is `estimated_error_below_threshold` (a constant beside `NO_SCORE_LEFT` in `adaptive_round_policies.py`). The
   file-name token of the rounds policy gains the threshold only when the argument is given (`rounds_file_tag`), so every earlier name
   is unchanged; mind the 255-character limit of the export names (`shots_file_tag`'s note).
3. **`main.py`**: the argument (near line 1175), its validation, `write_round_summary` (line 1426) for the new columns, the `[ROUNDS]`
   line with the new end reason.
4. **Driver and sqdlab**: the new argument as a grid dimension and a knob that reads None for old runs (the pattern of the five
   knobs added on 2026-11-19: `parameter_sweep_naive_grid_search.py`, `sqdlab/sweep.py`, `config.py`, `registry.py`, `columns.py`,
   `layout.py`, `load.py`; architecture §3.13 and §3.14). The round-summary columns into `round_metrics.csv`.
5. **Tests**: the estimate against a brute-force sum on a small case; with exact PT, its admitted-states part equals the sum of the
   round's scores; the stop fires before sampling and leaves the previous round's state; argument validation; an old command line
   gives the same file names.

Checks before any declared run (stop and report if one fails):
- The suite: `PYTHONPATH=. .venv/bin/python -m pytest test_suite -q -p no:cacheprovider` (999 passed, 3 skipped on 2026-11-24).
- Number neutrality: three stored grid runs per system rerun without the new argument from an empty cache into scratch: identical
  records (`experiments/final_policy_convergence_2026-11-16/rerun_final_study_cells_and_compare.py` shows the pattern).
- Prefix identity: a run with the new argument reproduces, round by round and exactly, the stored grid run of the same seed and
  setting over the rounds both ran (E0, shots, new determinants, admitted sectors).
- The recorded estimate of a rerun stored run equals the value of section 1's read-out for that run (scores part), and its
  outside part equals `E_adm_certificate` of `csv/error_bound_runs.csv` up to the guard's convention (the certificate takes
  |H_dd − E0|; report the difference, do not hide it).
- The not-squared admission scorer at 1e-3 Ha gives the stored run of the squared one at 1e-6 (as in 23 of 23 pairs on 2026-11-23).

## 5. Declared runs (10 orbitals; sampling and post-processing with the rotation, as the grid)

Fixed, passed explicitly in every command: `--shots_per_round_policy fixed_shots_to_highest_scored_state`, allocation scorer `en`
without amplitude access, `--sector_admission_scorer support_residual_norm_not_squared`, spin targeting on, angle cap π/5, every other
setting the grid's (`studies/{n2,fe2s2}_10o_rounds_and_shots_decided_during_the_run_grid.toml`). Systems: N2 1.10, 1.50, 2.50 Å and
[2Fe-2S]. Seeds: the grid's replicates 1 to 7 (the same `seed_salt`, so the prefix check applies). b = 1e2, 1e3, 1e4, 1e5.

| arm | admission threshold (Ha) | stop | runs |
|---|---|---|---|
| A, the current stop | 3.2e-3, 1e-2 (1e-4, 3.2e-4, 1e-3 are the stored grid's runs, not rerun) | ε1 = 1e-4, 1e-5, 1e-6 Ha | 2 × 3 × 4 b × 7 seeds × 4 systems = 672 |
| B, the estimated error | 1e-3, 3.2e-3, 1e-2 | E2 ≤ δ, δ = 1.6, 0.5, 0.16 mHa; second stop ε1 = 1e-8 Ha | 3 × 3 × 4 b × 7 seeds × 4 systems = 1,008 |

- 1,680 runs: 1,260 N2, 420 [2Fe-2S]. Estimated from the grids' pace (about 25 s per N2 run and 100 s per [2Fe-2S] run there; arm B's
  δ = 0.16 mHa runs go further): about 30 CPU-hours, 6 to 7 hours at 5 processes. Measure three runs per system first and re-estimate.
- Arm B at 1e-4 and 3.2e-4 Ha is read by replay on the stored rounds, before rotation, and marked as a replay in every table.
- The δ levels of one setting are prefixes of each other; each is still run, because the rotation acts on each stop's own state.
- The method has no cap (owner, 2026-11-19). The launch script, as an experiment safety only, ends any single run whose log passes
  3e7 total shots and lists it; such a run is "ended by the experiment's ceiling", never a result.
- Output: a new sweep root and study files of their own; nothing written into the stored grids' folders.

## 6. The corrected energy without sampling (D4)

- The stored runs: the 10-orbital grid runs of the highest-scored policy with exact PT, and the 14-orbital highest-scored runs. E2 of
  each final state from the kernel `sqdlab.error_bound_runs` already builds per run (H ψ0 on the full space and the diagonal), with
  this plan's guard convention. About 50 CPU-minutes at 10 orbitals and 20 s per 14-orbital run on 2026-11-23.
- HCI: the state at each stored threshold (`sqdlab.baselines.hci_state`), HF seed, and AF seed on [2Fe-2S]; E2 by the same function.
  Singlet enforcement off (the default since 2026-11-23); state it in the table.
- After the rotation the correction needs H in the rotated orbitals. First pass: before rotation only. Report whether the stored
  post-processing records hold what a later pass would need; write no new rotation code for it.

## 7. Results

One page, `docs/unsolved/2026-11-24_stop_on_the_estimated_error_and_second_order_corrected_energy.md`, opening with the four verdicts
(verdict, why, test, result), each read once on all seeds by section 3. Figures follow the owner's rules (mean and one-SD bars, no
replicates, units on every axis, the admission threshold in Ha). The owner picks any default afterwards; none is set here.

## 8. Not in this plan

- 14 orbitals: after the 10-orbital verdicts, with its cost estimated then (a 14-orbital run took 0.5 to 3 hours).
- The admission threshold derived from δ, and second stops other than the last lowering below ε1: offered, not chosen (2026-11-24).
- The shot policy and the allocation scorer: decided (2026-11-23). The evidence added on 2026-11-24, each run read along its own
  rounds at the same cumulative shots, is in the read-outs `readout_policy_and_scorer_at_matched_shots_and_dimension_*.txt`.
