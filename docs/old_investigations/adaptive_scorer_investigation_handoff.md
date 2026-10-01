# Investigation: why the approximate adaptive scorers lose to uniform sampling

> **Status (2026-09-30): closed.** Outcome: `docs/investigations/2026-09-15_adaptive_scorer_gauge_and_approximate_scorers.md`. Its
> float64 round-off diagnosis was superseded: the cause was the determinant phase convention (`docs/adaptive_scorer_gauge_and_floors.md`).

Repo: `/Users/rodrigo/Desktop/my_repos/seniority-sqd` (venv at `.venv`, activate before running).
Continuing a prior session. Everything below is measured, not assumed.

## The anomaly

In the Fe2S2 seniority-SQD/UCJ pipeline, `adaptive_sample` reallocates shots across UCSF
states over several rounds, guided by a scorer. Four scorers exist:

| scorer | what it is |
|---|---|
| `uniform` | no adaptation |
| `en` | exact Epstein-Nesbet PT oracle — walks the FULL unseen-determinant distribution |
| `en_bandit_loo` | "deflated PT" — estimates per-determinant q_d from the sampled batch |
| `en_bandit_block` | "exact batch leave-out" — re-diagonalizes H on S \ N_alpha, scores (E_alpha^- - E_0)/n_alpha |

Geometric-mean |dE| vs FCI (mHa), unrotated rows only, 5 replicates:

| sidecar | uniform | en | loo | block | loo/uni | blk/uni |
|---|---|---|---|---|---|---|
| EN_CSF | 0.292 | **0.244** | 0.542 | 0.411 | **1.85x** | **1.41x** |
| FFP | 2.687 | **1.203** | 2.961 | 2.957 | 1.10x | 1.10x |
| ROHF5 | 2.750 | **1.308** | 3.470 | 3.102 | 1.26x | 1.13x |

The exact oracle roughly HALVES the error, so the adaptive signal is real and worth ~2x.
Both practical estimators land WORSE THAN NOT ADAPTING AT ALL. A merely noisy estimator
should degrade toward uniform, not past it. `loo` also gets worse with more rounds
(9-round/3-round error ratio 1.60) while `en` gets better (0.85).

## What was already tested, and the answers

Diagnostics live in `notebooks/fe2s2_adaptive_scorer_investigation.ipynb` (21 cells, executed,
0 errors). It loads 6.1M round-history rows from 1,872 runs across all 7 Fe2S2 conditions.
Figures: `experiments/Figures_Fe2S2_adaptive_scorer_investigation/`.

**E1(a) — concentration.** "Effective number of states" = Hill number of order q,
D_q = (sum p_i^q)^(1/(1-q)), D_1 = exp(Shannon), computed on the per-round shot allocation.
Tunable via `HILL_Q` in the notebook; conclusions hold for q = 0, 1, 2. Out of 512 states,
EN_CSF / all_sectors / 10^7 shots / 9 rounds:

| round | en | block | loo |
|---|---|---|---|
| 1 | 512 | 512 | 512 |
| 4 | 149 | 512 | 26 |
| 9 | **136** | 206 | **2.5** |

`en` dips then recovers and stabilizes. `loo` collapses monotonically to 2.5 states.
`block` oscillates violently between 3.9 and 512.

**E1(b) — score persistence.** Spearman(score_r, score_{r+1}) across states:
en 0.83, loo 0.74, block 0.65. ALL HIGH. **This refutes the "noisy estimator" hypothesis** —
which was the leading hypothesis going in. The estimators are persistently, confidently
wrong, not noisy.

**E1(c) — the mechanism. Fraction of states scoring EXACTLY zero:**

| round | en | block | loo |
|---|---|---|---|
| 2 | 8.6% | 93.4% | 0% |
| 9 | 28% | **99.6%** | **99.2%** |

Distinct score values out of 512 at round 9: en **314**, loo **5**, block **3**.
Largest score in round 9: en 2.6e-11, loo 8.3e-13, block 2.8e-11.

Compare against `op.solve(tol=1.0e-9)` — the pyci tolerance the leave-out energy difference
is taken ACROSS. The signal has fallen below the solver's own convergence tolerance, so the
estimators return exact zeros and can no longer rank anything.

This is condition-independent: mean frac_zero is 0.96-0.98 (block), 0.73-0.76 (loo),
0.02-0.14 (en) across all six conditions.

**E2 — the decisive control.** `make_en_scorer` (oracle) never touches
`_make_en_bandit_core`; only the two approximations do. So `en` vs `loo`/`block` confounded
*score quality* with *allocation machinery*. E2 wraps the EXACT oracle score in a `g_hat_fn`
and pushes it through `_make_en_bandit_core` at the shipped settings (window=1, beta=0.0,
exploration=0.0, adaptation=1.0):

| round | en_direct | en_via_bandit | loo |
|---|---|---|---|
| 2 | 9.0 | **9.0** | 3.4 |
| 9 | 11.6 | **11.6** | 1.9 |

**Ratio 1.00 at every round.** At window=1, beta=0 the bandit core reduces algebraically to
proportional allocation on the last round's G_hat — which is exactly what the direct scorer
does. **The machinery is inert. The entire gap is the estimator.**

## Current best explanation

**Zero is an absorbing state.** A state scored 0 gets no shots -> reveals no new determinants
-> scores 0 again. With `beta=0` (no SW-UCB bonus) and `exploration=0`, nothing adds shots
independently of score, so nothing can ever resurrect it. `loo` bleeds states into the
absorbing set monotonically (hence worse with more rounds). `block` additionally hits rounds
where EVERY state scores identically (1 distinct value at rounds 4 and 7) -> allocation
degenerates to uniform -> eff=512 -> re-concentrates: that is the oscillation.

The rotting-bandit machinery (sliding window W, documented in the module as the remedy for
theta_alpha decaying as the unseen tail depletes) is designed for *decaying* rewards. It is
not designed for a reward that *quantizes to zero* beneath a solver tolerance.

## Follow-up experiment: does tightening the eigensolver tolerance fix it? TESTED, NO.

Hypothesis #1 above ("solver-tolerance hypothesis, cheapest, most likely") has been tested
directly and is **refuted** for both `loo` and `block`, by two independent methods. Details
below; this section supersedes hypothesis #1.

### What was built

`eigensolver_tol` is now a real, coherent parameter reaching every `pyci` diagonalization in
the pipeline (previously four call sites disagreed: `1e-8`/`1e-4` split by round, an
unparameterized hardcoded `1e-8` inside `block`'s own leave-out solve, `1e-9` for the final
energy). Also fixed in passing: `block`'s leave-out re-diagonalization
(`g_hat_fn`, `utils_sample_reallocation_optimized.py` ~1120) was calling
`args.diagonalize_fn(reduced)` with **no `tol=` kwarg at all** — it silently used whatever
`pyci` defaults to, ignoring the round loop's own tolerance policy entirely. Fixed to
`args.diagonalize_fn(reduced, tol=args.eigensolver_tol)`.

- `ReoptScorerArgs.eigensolver_tol: float = 1e-8` (new field), consumed at the round loop
  (~389, now uniform per round — interior rounds no longer loosen to `1e-4`) and at `block`'s
  leave-out solve (~1120, the fix above).
- `main.py --eigensolver_tol` (float, default `None` → each site keeps its old literal),
  threaded to `ReoptScorerArgs`, the final `op.solve`, and `run_rotation_and_report`.
- `orbital_rotation_utils.py`: `rediag_in_rotated_frame`/`micro_casscf`/
  `run_rotation_and_report` all gained an `eigensolver_tol`/`tol` passthrough parameter
  (previously hardcoded `1.0e-9`, no way to change it at all).
- `experiments/parameter_sweep_naive_grid_search.py --eigensolver-tol`: comma-list swept like
  `--shots`, added to `config_to_key`, NOT added to the `--from-samples` pp allow-list (tol
  genuinely changes what gets sampled for adaptive scorers, so it must replay through
  sample-only, same treatment as `shots`).
- New script: `experiments/ref_scripts/run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_tol_sensitivity_local.sh`
  — one consolidated script, no sample-only/pp split (nothing to replay: tol changes sampling,
  rotation is fixed on with no arm to compare).

Grid: EN_CSF condition only, both seniority branches (`all_sectors` = max-seniority 10,
`explicit` = `[[6,8,10]]`), 100k shots, scorers `en`/`en_bandit_loo`/`en_bandit_block`
(no `uniform`), rounds `3,9`, rotation on, 1 replicate. Main tolerance grid
`1e-8, 1e-10, 1e-12`; confirmatory grid `1e-4, 1e-6` added afterward (see Test 2).
36 + 24 = 60 configs total, 0 unhandled errors (3 assertion failures, see Test 2).

### Result 1 — production grid: nothing moves past round ~2

Round-9 frac_zero (fraction of states scoring exactly 0), `all_sectors` branch:

| scorer | tol=1e-12 | 1e-10 | 1e-8 | 1e-6 | 1e-4 |
|---|---|---|---|---|---|
| `en` (control) | 0.0059 | 0.0059 | 0.0059 | 0.0078 | 0.0039 |
| `en_bandit_loo` | 0.9844 | 0.9844 | 0.9844 | 0.9980 | 0.9863 |
| `en_bandit_block` | 0.9961 | 0.9961 | 0.9961 | 0.9980 | 0.9902 |

`block`, `all_sectors`, frac_zero per round × tol — shows exactly where tol stops mattering:

| round | tol=1e-8 | 1e-10 | 1e-12 |
|---|---|---|---|
| 2 | 0.0117 | 0.0098 | 0.0059 |
| 3 | 0.9414 | 0.9434 | 0.9414 |
| 4 | 0.9629 | 0.9629 | 0.9629 |
| 9 | 0.9961 | 0.9961 | 0.9961 |

Round 2 (every state still has fresh shots) shows a real, correctly-signed tol effect.
From round 3 on, values are bit-identical across three tolerances spanning 4 orders of
magnitude — the absorbing-zero mechanism (states with 0 shots never touch the diagonalizer
again) has already taken over; there's nothing left for tolerance to affect. Round-9 energies
agree to 8+ decimal places across `1e-8/1e-10/1e-12` for every (branch, scorer) cell —
chemically meaningless differences.

### Result 2 — Test 1, direct residual check (the discriminating test, no adaptive loop)

For any determinant `d` already in a fixed bag, an exact eigenvector satisfies
`<d|H|psi_0> = E0*c_d` exactly; the residual is the solver's own convergence error, measured
directly. Computed two ways on a fixed 6,552-determinant pool, 80 sampled `d`'s, same physical
determinants at every tol: (1) `_sigma_d_replica`, a faithful copy of `loo`'s own brute-force
summation (`utils_sample_reallocation_optimized.py:911-947`), (2) `pyci`'s own
`sparse_op.matvec` (a completely different numerical path; note `matvec` excludes `ecore` —
confirmed `vec @ matvec(vec) == E0 - Enuc` to within the solver's requested `tol`, not bit-exact
equality: this is the same `matvec` residual tabulated in 1a below, which tracks `tol` down to
~1e-16 at the tightest setting rather than vanishing outright — corrected for below).

**1a — `loo`'s `sigma_d`:**

| tol | median\|r\| (sigma_d, brute-force) | median\|r\| (matvec, pyci-native) |
|---|---|---|
| 1e-4 | 5.11e-04 | 1.00e-05 |
| 1e-6 | 6.63e-04 | 1.97e-08 |
| 1e-8 | 6.63e-04 | 1.07e-10 |
| 1e-10 | 6.63e-04 | 3.48e-13 |
| 1e-12 | 6.63e-04 | 2.43e-15 |
| 1e-14 | 6.63e-04 | 1.32e-16 |

`matvec`'s residual tracks `tol` almost exactly down to machine precision — the solver has no
problem at all. `_sigma_d` plateaus completely at ~6.6e-4 once tol reaches ~1e-6, ~4,000,000x
larger than what the solver achieves at 1e-12. **The floor is the brute-force summation over
thousands of `Helm_between_SDs` terms (float64 round-off accumulation), not the solver.**
Fix: read the residual via `op.matvec(vec) + Enuc*vec` instead of recomputing it from scratch.

**1b — `block`'s leave-out lift**, `lift = E_reduced - E0`, same pool, large arbitrary drops
vs. production-realistic small drops (production's actual per-state batch is often 1-10 newly
revealed determinants by later rounds, not a % of the pool):

| tol | drop 5% (n=327) | drop 15% (n=982) | drop n=1 | drop n=3 | drop n=10 |
|---|---|---|---|---|---|
| 1e-4 | -7.46e-05 | 3.44e-04 | -2.00e-04 | -2.03e-04 | 6.87e-04 |
| 1e-6 | 1.85e-07 | 4.09e-06 | -3.86e-11 | 7.84e-10 | -7.40e-11 |
| 1e-8 | 1.86e-07 | 4.09e-06 | 0.0 | 1.14e-13 | 1.63e-12 |
| 1e-10 | 1.86e-07 | 4.09e-06 | 0.0 | 1.85e-13 | 1.45e-12 |
| 1e-12 | 1.86e-07 | 4.09e-06 | 1.14e-13 | 1.85e-13 | 1.58e-12 |
| 1e-14 | 1.86e-07 | 4.09e-06 | 1.28e-13 | 2.27e-13 | 1.52e-12 |

Large drops do show a real, tol-independent lift once tol <= 1e-6 (columns 2-3 plateau
cleanly — a correct signal, just not the one production measures). At realistic batch sizes
(columns 4-6) the lift never resolves to anything but ~0 at ANY tol from 1e-4 to 1e-14: no
larger signal is hiding below tolerance. Removing a handful of low-amplitude determinants from
a thousands-large CI expansion has a true energy effect at or below float64 noise — this is a
genuine physical/numerical floor, not a convergence artifact. Fix: aggregate lift over a wider
window or larger batch before scoring — a structural change, not a tighter number.

### Result 3 — Test 2, confirmatory sweep (tol 1e-4, 1e-6 added to the real pipeline)

`en` bounces around noise regardless of tol, as expected. `loo`/`block` show small,
**non-monotonic** scatter relative to the clean 1e-8/1e-10/1e-12 plateau (not a resolving
trend) — consistent with a different, expected effect: at 1e-4/1e-6 the round loop's own `E0`
is itself imprecise, perturbing which determinants get sampled at all (a separate, known
effect, not evidence against the Test 1 conclusion).

**New finding: 3 of 24 confirmatory configs hit a hard failure**, all at the two loosest
tested tolerances, zero failures anywhere in 1e-8/1e-10/1e-12:

| branch | scorer | tol | rounds | result |
|---|---|---|---|---|
| all_sectors | `en_bandit_block` | 1e-6 | 3 | `AssertionError` in `run_rotation_and_report`'s variational-guarantee check |
| explicit | `en_bandit_block` | 1e-4 | 3 | same |
| explicit | `en_bandit_loo` | 1e-6 | 9 | same |

Loosening tolerance to save wall-clock is not just imprecise, it is unsafe (micro-CASSCF final
energy can end up above the unrotated start, violating the assert). Wall-clock cost of going
tight is real but modest: `block`/`all_sectors`/3 rounds went 494s (tol 1e-4) -> 753s (tol
1e-12).

### Updated mechanism (two different diseases, one shared amplifier)

- **`en_bandit_loo`**: `sigma_d = <d|H|psi_0>` computed as a brute-force Python sum over every
  connected bag determinant (`_sigma_d`, `utils_sample_reallocation_optimized.py:911-947`).
  Summing thousands of O(0.01-1) Ha terms in float64 accumulates ~6.6e-4 to 1.7e-2 Ha of
  round-off, regardless of solver tolerance. **Not fixable by tolerance.** Fix: replace with
  `op.matvec`-based residual.
- **`en_bandit_block`**: `lift = E_reduced - E0` for a leave-out re-diagonalization. For
  production's realistic 1-10-determinant batches, the true energy contribution is ~1e-13 Ha
  or smaller — genuinely at or below double-precision noise, not a convergence artifact.
  **Not fixable by tolerance.** Fix: structural — aggregate lift over a wider window/larger
  batch before scoring.
- **Shared amplifier, unrelated to either mechanism**: zero is an absorbing state. Once a
  state gets 0 shots in a round, `new_dets` is empty next round, and both scorers' code
  (`utils_sample_reallocation_optimized.py:953` for `loo`, `:1105-1108` for `block`) returns
  exactly `0.0` via an early return, without calling the diagonalizer or `_sigma_d` at all —
  pure bookkeeping, independent of the numerical floors above, and the reason the
  "states with 0 new determinants this round" population grows monotonically once it starts
  (notebook section 8, `TOL_RH`).

## Next steps, in priority order

1. **Fix `loo`'s residual**: replace `_sigma_d`'s brute-force summation with a residual read
   from `op.matvec(vec) + Enuc*vec` (Test 1a's method 2). Contained, low-risk, directly
   motivated by the ~4,000,000x gap measured above.
2. **Redesign `block`'s scoring window**: aggregate the leave-out lift over more determinants
   per measurement (wider window or larger batch) so the true signal clears the float64 floor
   Test 1b found at realistic batch sizes. Structural, needs its own design pass.
3. **Check `loo` for underflow in its OTHER formula** (still open, not touched by this
   experiment): `q_d = sigma_tilde_d^2/(h_dd - E_0)` with LOO deflation — separate from the
   `sigma_d` numerator characterized above.
4. **Escape the absorbing state** (still open, orthogonal to 1-2 above): `beta > 0` or
   `exploration > 0` are the only terms that add shots independently of score. `window=3` runs
   already exist in the data alongside `window=1`. Widening the window alone should NOT help
   (averaging zeros gives zero) — falsifiable prediction, not yet tested.
5. Consider a score floor / additive smoothing so zero stops being absorbing, once 1-2 land
   (no point smoothing a floor that's about to move).

## Where things are

- Investigation notebook: `notebooks/fe2s2_adaptive_scorer_investigation.ipynb` — sections 1-7
  are the original investigation; sections 8-10 (cells `f67c112b` onward) are the tolerance
  follow-up: zero-new-dets census, mechanism explainer, energy/blindness vs. tol.
- Summary CSV: `experiments/Figures_Fe2S2_adaptive_scorer_investigation/adaptive_scorer_diagnostics_summary.csv`
- Original raw data: `experiments/Fe2S2_sweep/<condition>/{all_sectors,explicit}/replicate_*/<scorer>/Results_unknown_stretch/`
  with `round_history_*.csv` (per round+state: score, shots_explore/wisdom/adapt) and
  `shot_allocation_*.txt` (cumulative per state). NOTE: these files predate the tol
  instrumentation and have NO `new_dets_this_round`/`seen_count` columns.
- Tolerance-sweep raw data: `experiments/Fe2S2_sweep/casscf_orbitals_en_per_csf_orbene_tol_sensitivity/{all_sectors,explicit}/replicate_1/<scorer>/Results_unknown_stretch/`
  — same file shapes, PLUS `new_dets_this_round`/`seen_count` columns (loaded as `TOL_RH` in
  the notebook, distinct from the original `RH`), plus `tol`/`rounds_cfg` parsed from the
  filename (`_tol{tol}`, `_rounds{n}` infix — see `main.py`'s
  `_adaptive_sampling_infix` construction).
- Test 1/2 scripts (not committed, ad hoc verification): `test1_residual_check.py` builds a
  fixed 6,552-det bag from EN_CSF UCSFs, replicates `_sigma_d` faithfully, compares against
  `pyci` `matvec`, and does the same for `block`'s leave-out lift at both arbitrary and
  realistic batch sizes. Re-derive from this doc's tables if needed; not checked into the repo.
- Scorer code: `utils_sample_reallocation_optimized.py` — `make_en_scorer` (~463),
  `_make_en_bandit_core` (~664), `make_en_bandit_loo_scorer` (~804) incl. `_sigma_d` (~911) and
  the absorbing-zero early return (~953), `make_en_bandit_block_scorer` (~1005) incl.
  `g_hat_fn`'s leave-out solve (~1120) and its early return (~1105-1108), `adaptive_sample`
  round loop (~389, now `eigensolver_tol`-driven, no interior/final split).
- New CLI surface: `main.py --eigensolver_tol`, `experiments/parameter_sweep_naive_grid_search.py --eigensolver-tol`.
- Shipped hyperparameters, every row: window=1, beta=0.0, exploration=0.0, adaptation=1.0.

## Do not redo

- Do not re-test "the estimators are noisy" — persistence is 0.65-0.83, it is refuted.
- Do not re-test "the greedy hyperparameters amplify error" — E2 shows the machinery is
  inert at these settings (ratio 1.00).
- Do not re-test "tightening eigensolver tolerance fixes `loo`/`block`" — refuted by two
  independent methods (production grid to 1e-12, direct residual check to 1e-14). The floors
  are `loo`'s brute-force summation round-off (~6.6e-4 Ha) and `block`'s true sub-float64
  leave-out signal at realistic batch sizes, neither of which is solver convergence.
- Do not loosen `eigensolver_tol` below 1e-8 as a speed optimization — 3/24 configs at
  1e-4/1e-6 hit a hard `AssertionError` in the rotation module's variational-guarantee check.
- The `en` oracle's advantage is not achievable in practice anyway: it reads the full unseen
  distribution {p_alpha,i}, which a real device never provides. The bar these estimators must
  clear is UNIFORM, not `en`.

## Unrelated but relevant

The same `op.solve(tol=1e-9)` floor explains a separate observation: the BROKEN sidecar's SQD
energy is constant to 2.8e-13 while its subspace grows 9,573 -> 15,639 determinants. Verified
that all determinants do enter the diagonalization (len(unique_sds) == len(wfn)); the added
determinants simply contribute below tolerance. BROKEN's real pathology is upstream — its
sampling finds 1 seniority-0 determinant out of 16,161 (ROHF5: 104, EN_CSF: 228), so it never
reaches the configurations carrying the correlation energy.
