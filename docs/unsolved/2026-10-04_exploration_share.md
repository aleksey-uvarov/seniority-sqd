# Explore vs exploit: the uniform share of the budget and the size of round 1 (2026-10-04 to 2026-10-06)

One note for the whole investigation. It merges the 2026-10-04 handoff (Appendix A, verbatim apart from its sections 2.A and 2.B, which are
section 1 here) with the investigation record (section 3 onwards, in the order it happened). Part 1 of the handoff, the main-text default
at exploration 0, has its own page: `2026-10-04_main_text_default_configuration.md`.

Wording: "exact PT" is the scorer `method = "en"`. Older text below calls it the "oracle"; that term is retired.

## 0. Status and summary (2026-10-06)

**Where things are**
- Studies: `studies/old_adhoc_and_neg/{n2,fe2s2}_exploration_first_round.toml` (the valid study). The spread-exploration study was invalid and deleted on 2026-10-06 (note below).
- Runs: `experiments/{N2,Fe2S2}_sweep_exploration_first_round/`.
- Reports: `results/{n2,fe2s2}/exploration_first_round/`.
- Analysis: `experiments/exploration_share_analysis_2026-10-04/`.
  - `exploration_share_analysis.py` produces `exploration_first_round/` (1e4 only, 10 units) and `exploration_first_round_reps1-3/` (1e4-1e6, replicates 1-3).
  - `confirm_R9_e025.py` produces `confirm_R9_e025_tests.csv` and `confirm_R9_e025_by_budget.csv` (the confirmation).
- Code: these runs used the opt-in `exploration_first_round`, replaced on 2026-10-07 by `first_round_uniform_frac` (branch `sector-growth`;
  `plan_2026-10-06_unify_first_round_share.md`, implemented); `--exploration` is retired (accepts only 0). The runs map exactly, round by
  round and draw for draw (golden fixtures, `test_first_round_uniform_frac.py`): u = e + (1 - e)/R with exploration 0 and adaptation 1.

  | old run (exploration e in round 1, adaptation 1 - e) | `first_round_uniform_frac` |
  |---|---|
  | e = 0.1, R = 3 | `0.4` |
  | e = 0.25, R = 3 | `0.5` |
  | e = 0.1, R = 9 | `0.2` |
  | e = 0.25, R = 9 (the confirmed setting) | `"1/3"` (round 1 exactly that of R = 3 unset) |
  | e = 0 | unset |

  The two studies' experiments are `dir` entries since 2026-10-07 (read in place; the recipes are kept as comments).
- The uncapped `exploration_share_analysis.py exploration_first_round` (no replicate limit) no longer runs: since the 1e5/1e6 budgets and
  the confirmation runs were added, Fe2S2 e = 0.1 has replicates 1-3 there and the other cells 1-10, and its finiteness assertion stops it.
  Its stored outputs (1e4, 2026-10-04) stand; the capped `... exploration_first_round 3` and `confirm_R9_e025.py` reproduce exactly.

**Main conclusions and their strength**

| claim | evidence | strength |
|---|---|---|
| At e = 0, more rounds look worse on N2 because round 1 shrinks (N/R) | N2 R = 9 penalty 1.30 (exact PT) and 1.53 (Good-Turing) at e = 0; it vanishes with round 1 held fixed | consistent, not shown: neither N2 contrast is significant (p 0.19, 0.32) |
| With round 1 fixed at 1/3 of the budget, R = 9 beats R = 3 on Fe2S2 | 10 units: exact PT 0.867 (9 of 10, q 0.008), Good-Turing 0.703 (10 of 10, q 0.008) | strong for Fe2S2 |
| ... and is neutral on N2 | exact PT 1.055 (worse in 8 of 10, q 0.31), Good-Turing 1.035 (q 1.0) | no detectable difference; ~70-120 units would be needed to detect effects this small |
| Pooled, R = 9 with 1/3 in round 1 meets the declared adoption rule | fold 0.903, 14 of 20, p 0.020 | Fe2S2-driven; the confirmation reuses the replicates (1-3) and 1e4 cells that selected the candidate, so it is not independent |
| The owner's hypothesis (more initial exploration makes more rounds pay off) | right direction in 3 of 4 (scorer, study) pairs | declared slope test not significant (q 0.49) |
| Best uniform share | mixed: N2 prefers about 0.1 to 1/3 of the budget in round 1, Fe2S2 larger | within bootstrap noise; no general optimum |
| N2 2.50 A spin trap | wrong-spin runs at R = 9: 17, 13, 9 of 20 at e = 0, 0.1, 0.25 (R = 3: about 7) | descriptive; 20 = 10 units x 2 scorers, not independent |

The contrast "R = 9, e = 0.25 in round 1 against R = 3, e = 0" holds round 1 fixed. It therefore measures what the extra later rounds add,
not an exploration effect.

**What changed on 2026-10-06**
- The spread-exploration data were deleted at the owner's request (the note at the top of section 3 lists them).
- A hostile review (four reviewers) of `exploration_first_round` and of sector growth found the round-1 allocation correct (default runs
  bit-identical; round 1 of R = 9, e = 0.25 identical to R = 3, e = 0 under per-state seeding). Several claims were reworded as a result:
  "adopted on the evidence" became "meets the declared rule, with caveats"; the N2 round-1 explanation became "consistent with, not
  shown"; the spin-trap counts are marked descriptive; "explore-then-commit" became "epsilon-first warm start followed by batched
  adaptation" (handoff theory paragraph, Appendix A).
- The draw-for-draw test in `test_exploration_first_round.py` was deleted as vacuous: it used single-determinant states, so it checked only
  budgets. The refactoring plan replaces it with a real one.
- Refactoring, approved and not yet implemented (`plan_2026-10-06_unify_first_round_share.md`, revision 7):
  - `exploration_first_round` and `first_round_share` (the sector-growth session's knob) become one knob, `first_round_uniform_frac`;
  - `--exploration` is retired (only 0 is accepted), so the round-1 share is the only uniform budget;
  - sector growth becomes an explicit mode, `--gradual_sector_growth`.
- The owner's question "what keeps the approximate scorers from going stale, if not `--exploration`?" became its own investigation:
  `2026-10-06_en_bandit_goodturing_ucb.md` (a Good-UCB scorer: optimism on the Good-Turing missing mass, which is a probability).
- On the 37 % rule: the secretary problem's 1/e rule does not apply here. It assumes one irrevocable pick and rank-only
  information; here every shot adds determinants, allocations are revisable, and exploration shots are not wasted. Bandit theory instead
  says the uniform fraction should shrink as the budget grows.

**Pending**
1. **Owner:** whether the headline becomes R = 9 with 1/3 of the budget uniform in round 1. If so, the benchmark needs a rerun at that setting (about 3 replicates); no benchmark runs exist there yet.
2. **Not tested at that setting:** W = 3, completion between rounds, the MLE scorer and the 1e7 budget. If 1e7 is added, it is declared beforehand as its own per-budget check, not folded into the confirmed mean over 1e4-1e6.
3. **The refactoring:** implemented 2026-10-07 (branch `sector-growth`); see the mapping above.
4. **Nothing of this investigation is committed;** raw run folders stay off main.
5. **2026-10-18, under sector admission and singlet targeting** (branch `sector-admission`; `experiments/spin_targeted_allocation_scorers_2026-10-16/README.md`):
   - R = 9 at an even round 1 beat R = 3 on N2 10o: ×0.87–1.00 at 1e5–1e6, with admission identical. The runs here, without
     admission or targeting, had shown a ×1.30 penalty that was not significant.
   - u ∈ {1/9, 1/3, 1/2} at R = 9 was tested there with en_config and the gradient (N2 10o, Fe2S2 {10}; 3 replicates,
     1e5–1e7; readout declared beforehand). A larger round 1 did not help:
     - u = 1/2 hurt on Fe2S2 (×1.085–1.105 pooled, 0 of 18 pairs better) and at N2 2.50 Å (×1.08–1.12).
     - It was neutral at N2 1.10 and 1.50 Å.
     - With round 1 held at R = 3's (u = 1/3), R = 9 was ×0.93–0.94 against R = 3 at 1e6 on N2.
   - These scorers (exact-PT family, no amplitude access) score from ψ0 and the supports, not from samples, so this says
     nothing about the approximate scorers this page studied.

## 1. The question and what was known (from the handoff, part 2)

### 1.1 The question (handoff 2.A)

Is there a way to find the optimal proportion of uniform against adaptive sampling, and is there evidence for it? At handoff: no closed
form, and the existing data cannot separate the uniform share from the number of rounds. This part measures it.

### 1.2 What was known on 2026-10-04 (handoff 2.B)

How the budget is split (`utils_sample_reallocation_optimized.adaptive_sample`): `exploration` (e) is spread evenly over every round and
given uniformly to all states; `adaptation` (a) is the scorer-driven pool; `1 - e - a` trusts the prior. With the uniform prior used here
the driver keeps only configurations with `e + a = 1` (`experiments/parameter_sweep_naive_grid_search.py`, the "Dropped ... redundant/invalid
adaptive config(s)" filter), and `adaptive_sample` raises if `e + a > 1`. Round 1 has no score yet, so its adaptive share is uniform too.
The uniform fraction of the whole budget is therefore

    u(e, R) = e + (1 - e) / R.

Every run so far has e = 0, so u = 1/R: 33 % at R = 3, 11 % at R = 9, 8 % at R = 12. "More rounds" has so far meant "less uniform
coverage", and the two cannot be told apart in the current data (the R rows of the table in Appendix A, 1.B).

- The other endpoint, u = 1 (uniform sampling, `method = "uniform"`): Fe2S2 uniform beats both bandit scorers at every R (bandit error over
  uniform 1.2 to 2.3); only exact PT beats it (about 0.5). N2 is the opposite (uniform added 2026-10-04, EN-CSF main experiment, 5
  replicates): every adaptive scorer beats uniform at every R, by far at 1.10 A (adaptive over uniform 0.09 to 0.28) and least at 2.50 A
  (0.54 to 0.97), and the margin shrinks as R grows. So the best uniform share also depends on the system.
- Mechanisms found by the rounds check (`docs/solved/handoff_2026-10-03_rounds_check_and_next_sweeps.md`, "Outcome"): after round 1 only 60 to
  110 of N2's 466 states are funded; R = 9 sits on or below the R = 3 error-against-dimension curve (the loss is a smaller subspace, not a
  worse one); the MLE bandit has an absorbing zero (W = 1, beta = 0, no exploration: a state whose round finds nothing new scores 0 and is
  never funded again). e > 0 funds every state every round, so it also removes the absorbing zero: for MLE, exploration acts on two things
  at once.
- Reading so far: the best uniform share depends on the scorer and the system: low for exact PT and for N2 near equilibrium, high for the
  bandits on Fe2S2 (perhaps close to 1).

Theory, for the write-up: a uniform first round followed by adaptive rounds is an epsilon-first warm start (Tran-Thanh et al., AAAI 2010)
followed by batched adaptation, not explore-then-commit: nothing is committed to, and later rounds keep reallocating. Explore-then-commit
results (Garivier, Lattimore & Kaufmann 2016; Lattimore & Szepesvari, Bandit Algorithms, ch. 6) and batched bandits (Perchet et al. 2016)
say the exploration fraction should shrink as the budget grows, which fits the R effects being largest at 1e4 shots. Here the arms rot (a
state's unseen tail is depleted) and are coupled through the shared ground state (all states' determinants, which are disjoint, enter one diagonalization), so no off-the-shelf formula applies. A
principled method, for after this study and only with the owner's go: estimate each round's energy gain per shot separately for the uniform
pool and the adaptive pool (both are observable from the round history) and move budget toward the better one (a two-pool bandit).


## 2. Part 1 of the handoff (the main-text default at exploration 0)

See `2026-10-04_main_text_default_configuration.md`: at e = 0 the declared regret rule picks R = 3, W = 1, completion off. The handoff text
for part 1 is in Appendix A.

## 3. Investigation record (2026-10-04 to 2026-10-05, as it happened)


> **Deleted 2026-10-06 (owner's request): the narrow-grid data with exploration spread over the rounds.** That run was invalid for the
> question (see "Defect found after the narrow run"). Removed: `experiments/{N2,Fe2S2}_sweep_exploration_share/`,
> `results/{n2,fe2s2}/exploration_share/`, `studies/{n2,fe2s2}_exploration_share.toml`,
> `experiments/exploration_share_analysis_2026-10-04/exploration_share/` and the `logs/*exploration_share*` launch, sweep, report and analysis
> logs. The narrow-grid tables below stay as text only and cannot be regenerated. The valid data, the exploration-first-round study and the
> confirmation, are untouched and did not depend on the deleted runs (their e = 0 reference is the important re-runs' main experiment).
> "Invalid" means invalid for the question asked (does a larger round 1 help?), and at 1e4 the per-round slice was also biased toward the
> first states in index order. Spreading a uniform slice over every round is itself a legitimate design (uniform mixing, as in Exp3, and
> the only per-round rescue from the bandit scorers' absorbing zero); the deleted runs were its only measurement.

Part 2 of the handoff (Appendix A). The design and analysis below were declared on 2026-10-04, before any run. They
change the handoff's design in one way, at the owner's request: the owner suspects that more initial exploration makes more rounds pay off.
So part 2 runs before the part-1 default is chosen (`2026-10-04_main_text_default_configuration.md`, which recommended R = 3, W = 1,
completion off at e = 0), and e is crossed with R = 3 and 9 instead of being run at one R.

Scope revision (owner, 2026-10-04, before launch): R = 12 dropped, both from the grid and as the fixed-share arm. W = 3 is not run, and every other knob
is pinned. The runs are a separate study so that their results do not mix with the important re-runs:
`studies/{n2,fe2s2}_exploration_share.toml`, runs in `experiments/{N2,Fe2S2}_sweep_exploration_share/`, reports in
`results/{n2,fe2s2}/exploration_share/`. Each study reads the existing e = 0 main experiment in place as a `generate = false` reference.
It uses `seed_salt` = n2 / fe2s2, so the seeds are those of the important re-runs, and the shared UCSF cache. The sections below already
reflect this revision.

**Scope revision 2 (owner, 2026-10-04 14:06, before any result; this is what ran).** The first launch (14:03, the grid below) was stopped
after about two minutes because it would have taken 12 to 15 h. The owner narrowed it to fit in under two hours:

- e in {0.1, 0.25} x R in {3, 9}.
- Exact PT without amplitude access and Good-Turing deflated PT only; MLE is dropped.
- N2 1.10 and 2.50 A at 1e4 and 1e5 shots, 5 replicates. Fe2S2 at 1e4 shots, 10 replicates.
- `max_concurrent = 4` driver calls per sweep.

The analyses below apply unchanged, restricted to what ran:
- e levels {0, 0.1, 0.25}; the slope in B.2 is fitted over these three.
- B.2 is 4 tests (2 scorers x 2 studies). B.3 uses the two e > 0 levels. C chooses among three e.
- D compares 6 configurations, (R, e) in {3, 9} x {0, 0.1, 0.25}, on the cells N2 1.10 and 2.50 x {1e4, 1e5} and Fe2S2 x {1e4}, for the two
  scorers.

The partial outputs of the stopped launch stay in the run folders (MLE calls and the e = 0.5 and 0.75 directories). They are excluded by the
report filters (scorer, e level, budget). Where a stopped call had already finished a configuration that is also in the narrow grid, the
resumed sweep reuses it. That configuration has the same knobs and the same seed, so the result is the same.

### Design

- Knob: exploration e is the share of the budget spread uniformly over every state in every round. Adaptation is a = 1 - e (the
  scorer-driven pool), and the prior is not used (e + a = 1). The uniform share of the whole budget is u(e, R) = e + (1 - e)/R, because round 1
  has no score yet and its adaptive pool is uniform too.
- Grid: e in {0.1, 0.25, 0.5, 0.75} x R in {3, 9}. e = 0 is the existing main experiment and e = 1 is uniform sampling; both are endpoints
  and are not rerun. Rounds at a fixed u = 1/3: (R, e) = (3, 0) existing against (9, 0.25) in the grid.

  | u(e, R) | e = 0 | 0.1 | 0.25 | 0.5 | 0.75 | 1 |
  |---|---|---|---|---|---|---|
  | R = 3 | 0.333 | 0.400 | 0.500 | 0.667 | 0.833 | 1 |
  | R = 9 | 0.111 | 0.200 | 0.333 | 0.556 | 0.778 | 1 |
  
- Fixed: W = 1, CSF completion between rounds off, EN-CSF angles, full seniority set, final analytical rotation (`analytical_max20`; Fe2S2 does
  not process the "none" rotation here), beta = 0, the same seeds as the main experiment (verified in the dry run: N2 1.10 A replicate 1 has
  seed 629624156 in both). Every new run therefore pairs with its e = 0 run.
- Scorers: exact PT without amplitude access, MLE and Good-Turing deflated PT (Good-Turing is about 8 % of the cost).
- Systems and replicates: N2 1.10 and 2.50 A (HF frame), 5 replicates each, 10 clusters; Fe2S2 (CASSCF frame), 10 replicates.
- Budgets: 1e4, 1e5, 1e6 (not 1e7).
- TOML: `studies/{n2,fe2s2}_exploration_share.toml`, four generated `[[experiment]]` blocks each (suffix `expl<e>_adapt<a>`, `rounds = [3, 9]`),
  plus the e = 0 reference read in place.

### Analysis (declared before the data; no picking afterwards)

The population everywhere: the configurations above plus their e = 0 runs, restricted to the systems and budgets of the new runs
(N2 1.10 and 2.50 A, Fe2S2; 1e4 to 1e6), with the error after the final rotation. A unit is (system, replicate): N2 10, Fe2S2 10.

#### A. Report declarations (sqdlab, `[[ablation]]`, in both exploration-share studies)

- `exploration_<scorer>` (exact_pt, mle, goodturing): factor exploration, reference 0, levels [0, 0.1, 0.25, 0.5, 0.75], interaction
  rounds, defined_by adaptation. Paired Wilcoxon per level against e = 0 (pooled over R) and the clustered OLS with the exploration x rounds
  interaction.
- `rounds_fixed_uniform_share_<scorer>`: factor rounds, reference 3, levels [3, 9], filtered to `uniform_budget_share = 0.3333`. This is
  a new derived run column, u rounded to 4 decimals (`sqdlab.analysis.prepare`). defined_by is exploration and adaptation, so R = 3 at e = 0
  pairs with R = 9 at e = 0.25.
- The important re-run studies are unchanged, and their reports do not see the new runs.

#### B. The owner's hypothesis: does exploration make more rounds pay off?

Rounds fold at fixed e: F(e) = exp of the mean over units of [mean over budgets of log err(9, e) - log err(3, e)]. It is paired, the same
seeds at both R.

1. Table: F(e) for every scorer, study and e in {0, 0.1, 0.25, 0.5, 0.75}, with the Wilcoxon p of each.
2. Primary test, per (scorer, study): per unit, the least-squares slope of log F_unit(e) on e over the five e levels. Wilcoxon signed-rank
   of the slopes against 0, BH over the 6 tests (3 scorers x 2 studies). The hypothesis is supported for a (scorer, study) when the slope
   is negative with q < 0.05: more exploration shrinks the cost of extra rounds or turns it into a gain.
3. "More rounds help" in the absolute sense: some e > 0 has F(e) < 1 with q < 0.05 (Wilcoxon, BH over the four e > 0 levels of that scorer
   and study).
4. The clustered OLS interaction terms of `exploration_<scorer>` are reported as a check on 2. They are not a separate decision.

#### C. The optimal exploration share, within the grid

Per scorer, system, budget and R: the e in {0, 0.1, 0.25, 0.5, 0.75} with the lowest geometric-mean error. Its uncertainty comes from 2000
bootstrap draws that resample replicates per system (paired: the same draw for every e), reported as the share of draws in which each e is
best. Uniform sampling (e = 1) is drawn in the figures as the endpoint but is not a candidate, and nothing is extrapolated beyond the grid.

#### D. Reopening the part-1 default (R and e jointly)

The step-1 regret rule of the part-1 document, applied to the 10 configurations (R, e), R in {3, 9} x e in {0, 0.1, 0.25, 0.5, 0.75}, at
W = 1 and completion off. R = 12 is not in this comparison; at e = 0 it lost to R = 3 in part 1.

- Cells: (system, scorer, budget), with systems N2 1.10, N2 2.50 and Fe2S2 and budgets 1e4 to 1e6: 27 cells.
- GMR pooled and per study; the same bootstrap and tie definition.
- Tie-break: smallest R, then smallest e (the closest to the existing data), then lowest GMR.

Adoption follows step 3 of part 1. The reference levels are R = 3 and e = 0. A non-reference level of R or e is adopted only if (i) it lowers
the pooled GMR, (ii) the pooled paired test against the reference level (20 units: N2 10, Fe2S2 10) is
significant after BH over the knobs tested, and (iii) no scorer is significantly worse in either study.

W and completion were measured only at e = 0. If the adopted e is not 0, their part-1 conclusions are carried over and flagged as untested
at that e.

The final recommendation then combines part 1 (W, completion) with D (R, e). It goes to the owner, and the headline is not changed without
their decision.

### Cost and launch (narrow grid, what ran)

Dry runs: 4 experiments, 20 sampling and 20 processing calls each, 160 calls in all, no cache warm-up. Estimate from per-run medians of the
e = 0 runs: about 15 CPU-h. Launched 2026-10-04 14:09 EDT on two chains, each running Fe2S2 and then N2 at one e:
- `logs/run_exploration_share_narrow_chain1.sh` (e = 0.1) and `..._chain2.sh` (e = 0.25).
- Logs: `logs/sweeps_2026-10-04_exploration_share_narrow_chain{1,2}.log`.
- Expected wall time: about 1.5 h.

Afterwards: `python -m sqdlab.report studies/{n2,fe2s2}_exploration_share.toml`, written to `results/{n2,fe2s2}/exploration_share/`. Then
analyses B to D (script to be written in `experiments/exploration_share_analysis_2026-10-04/`).

### Results (narrow grid; computed 2026-10-04 15:20)

Invalid (exploration spread over the rounds); the data were deleted 2026-10-06. Kept as text only.

All 160 calls exited 0 (14:09 to 15:17, 68 min). Every new run pairs with its e = 0 run: 20 runs per (study, scorer, R, e) for N2 and 10 for
Fe2S2, no unmatched cells. The reports are in `results/{n2,fe2s2}/exploration_share/`, and the B-D tables are in
`experiments/exploration_share_analysis_2026-10-04/*.csv`.

#### B. Does exploration make more rounds pay off?

Rounds fold F(e) = err(R = 9) / err(R = 3), paired; a value below 1 means R = 9 is better.

| | e = 0 | e = 0.1 | e = 0.25 | slope test (B.2), q |
|---|---|---|---|---|
| N2, exact PT | 1.30 (p 0.19) | 1.19 (0.16) | 1.11 (0.56) | 0.92 |
| N2, Good-Turing | 1.53 (0.06) | 1.11 (0.56) | 0.96 (0.70) | 0.92 |
| Fe2S2, exact PT | 0.82 (0.002) | 0.84 (0.004) | 0.84 (0.002) | 0.92 |
| Fe2S2, Good-Turing | 0.86 (0.49) | 0.91 (0.56) | 0.98 (0.85) | 0.92 |

- **Not supported at the declared level.** No slope test is significant (q = 0.92 for all four). The per-unit slopes are noisy: about half
  the units go each way, and the mean and median disagree in sign for N2 exact PT.
- **The direction on N2 matches the hypothesis.** The R = 9 penalty shrinks as e grows, for both scorers: exact PT 1.30 -> 1.11, Good-Turing
  1.53 -> 0.96. R = 9 is not significantly better than R = 3 at any e (B.3).
- **Fe2S2 does not move.** For exact PT, R = 9 is better than R = 3 at every e (fold about 0.83, significant), and exploration changes
  nothing. For Good-Turing, exploration if anything removes the small R = 9 advantage.
- N2 2.50 A spin trap (wrong-spin runs out of 20, exact PT and Good-Turing, 1e4 and 1e5): R = 3 has 7 at every e. R = 9 has 17, 18 and 12 at
  e = 0, 0.1 and 0.25. Exploration at 0.25 partly relieves the trap at R = 9, which is much of the N2 2.50 A improvement.

#### C. Best e within {0, 0.1, 0.25}

- **Exact PT:** e = 0 almost everywhere (Fe2S2 99 % of bootstrap draws; N2 1.10 A 75-100 %). The exception is N2 2.50 A at R = 9, where
  e = 0.25 helps (1e4: 0.0056 -> 0.0036 Ha; the spin trap).
- **Good-Turing:** e > 0 wins on N2, often by a lot (1.10 A, R = 9, 1e4: 0.021 -> 0.0086 Ha; R = 3, 1e5: 0.0014 -> 0.0009). On Fe2S2, e = 0 is
  best.

#### D. Joint (R, e) regret (10 cells)

| (R, e) | GMR pooled | N2 | Fe2S2 | vs best (95 %) |
|---|---|---|---|---|
| R3, e 0.1 | **1.156** | **1.125** | 1.289 | best |
| R3, e 0 | 1.191 | 1.192 | 1.188 | 0.96-1.15, tied |
| R3, e 0.25 | 1.194 | 1.183 | 1.243 | tied |
| R9, e 0.25 | 1.205 | 1.225 | 1.128 | tied |
| R9, e 0.1 | 1.258 | 1.295 | 1.123 | tied |
| R9, e 0 | 1.516 | 1.682 | **1.000** | 1.07-1.61, worse |

Everything except R = 9 at e = 0 is tied with the best. The declared tie-break (smallest R, then smallest e) gives **R = 3, e = 0**, the
existing default, so nothing is adopted. Exploration's effect is that R = 9 is no longer significantly worse than R = 3 once e > 0. The
studies still disagree: Fe2S2 alone is best at R = 9, e = 0, and N2 alone at R = 3, e = 0.1.

Limits: low budgets only (Fe2S2 1e4; N2 1e4 and 1e5), 10 units per study, two scorers.

### Defect found after the narrow run (owner's question, 2026-10-04 15:30): exploration was spread over the rounds

The owner suspected that the exploration was spread over the rounds rather than spent in round 1. It was.
`utils_sample_reallocation_optimized.adaptive_sample` splits the exploration budget evenly over the rounds
(`explore_per_round = _split_budget(explore_total, n_rounds)`, commented "same every round to keep rescuing zero-prior states"). There are two
consequences, both checked in the round histories:

1. Round 1 is N/R shots at every e (1e4 shots: 3334 at R = 3, 1112 at R = 9, at e = 0, 0.1 and 0.25 alike), and per-state seeding makes its
   draws essentially identical across e. So the runs above never tested more initial exploration. They tested a thin uniform slice added to
   every later round.
2. When a round's exploration slice is smaller than the number of states, `_distribute_uniform` gives one shot each to the first k states in
   fixed index order, the same states in every round (the order runs by seniority). At 1e4, N2 R = 9, e = 0.25: 278 of 466 states, every
   round. Fe2S2 R = 9: 111 (e = 0.1) and 278 (e = 0.25) of 512; Fe2S2 R = 3, e = 0.1: 333 of 512. At 1e5 every state is covered.

The narrow-grid results above are therefore invalid for the owner's question. They stand only as a record of the spread schedule.

### Rerun with the exploration in round 1 (owner's go, 2026-10-04 15:40)

- Code (opt-in; the default keeps the spread schedule, so every existing run stays reproducible):
  - `adaptive_sample(..., exploration_first_round=True)` makes round 1 one uniform pool of e*N + (1 - e)*N/R shots (the exploration plus
    round 1's score-less adaptation share); later rounds are purely scorer-driven.
  - Plumbing: main.py `--exploration_first_round` (file-name token `_explfirstround`); driver `--exploration-first-round`, forwarded and part
    of the resume key; sqdlab knob `exploration_first_round` (missing = false).
  - Tests: `test_suite/test_exploration_first_round.py` (8 tests); the related suites pass (241).
  - `_distribute_uniform` is unchanged. With the exploration in round 1 the pool is at least 1000 shots at 1e4, so every state is funded.
- Studies: `studies/old_adhoc_and_neg/{n2,fe2s2}_exploration_first_round.toml`, the same grid and declarations as the narrow exploration-share study (the
  defined_by of each ablation includes the flag, so e = 0 pairs with e > 0). Runs are in `experiments/{N2,Fe2S2}_sweep_exploration_first_round/`
  and reports in `results/{n2,fe2s2}/exploration_first_round/`.
- Analysis: B, C and D as declared above, unchanged
  (`exploration_share_analysis.py exploration_first_round`; outputs in `experiments/exploration_share_analysis_2026-10-04/exploration_first_round/`).
- Launched 15:54 on two chains (`logs/run_exploration_first_round_chain{1,2}.sh`).
- Check on the real output: Fe2S2 replicate 3, exact PT, R = 9, e = 0.25. Round 1 is 3334 shots over all 512 states, with every state's budget
  and draws identical to the R = 3, e = 0 run with the same seed. Rounds 2 to 9 are 833-834 scorer-driven shots each.

#### Results of the rerun (exploration in round 1; computed 2026-10-04 17:15)

All 160 calls exited 0 (15:54 to 17:11), with no unmatched pairs. Tables are in
`experiments/exploration_share_analysis_2026-10-04/exploration_first_round/`.

B. Rounds fold F(e) = err(R = 9) / err(R = 3), paired (below 1: R = 9 better):

| | e = 0 | e = 0.1 | e = 0.25 | slope test (B.2), q |
|---|---|---|---|---|
| N2, exact PT | 1.30 (p 0.19) | 1.07 (0.63) | 0.95 (0.38) | 0.49 |
| N2, Good-Turing | 1.53 (0.06) | 1.29 (0.08) | 0.89 (1.0) | 0.49 |
| Fe2S2, exact PT | 0.82 (0.002) | 0.82 (0.002) | 0.86 (0.002) | 0.49 |
| Fe2S2, Good-Turing | 0.86 (0.49) | 0.89 (0.77) | 0.74 (0.037; q 0.074) | 0.49 |

- Direction: three of the four (scorer, study) pairs move as the owner predicted, and on N2 strongly. The R = 9 penalty disappears at e = 0.25
  (exact PT 1.30 -> 0.95, Good-Turing 1.53 -> 0.89). Fe2S2 Good-Turing moves 0.86 -> 0.74. Fe2S2 exact PT, already better at R = 9, stays there.
- Declared test: the slope is not significant (q = 0.49 for all four; 10 units, about 60 % of slopes negative). On N2, R = 9 is not
  significantly better than R = 3 at any e (B.3).
- Rounds at the same round 1 (`rounds_fixed_uniform_share_*`: R = 3, e = 0 against R = 9, e = 0.25; round 1 identical by construction). N2 is
  neutral: exact PT 1.07 (p 0.32), Good-Turing 1.04 (p 0.92). Fe2S2 favours R = 9: exact PT 0.85 (p 0.002), Good-Turing 0.64 (p 0.004).
  This is consistent with the N2 "R = 9 worse" at e = 0 coming from its smaller round 1, but it is not shown: neither the e = 0 penalty
  (p 0.19) nor the fixed-round-1 contrast (p 0.32) is significant on N2. With round 1 held fixed, more rounds show no detectable cost on N2
  and help on Fe2S2.
- Spin trap (N2 2.50 A, wrong-spin runs out of 20 = 10 units x 2 scorers, which are not independent; descriptive, not tested): R = 3: 7, 6, 9;
  R = 9: 17, 13, 9 at e = 0, 0.1, 0.25. Front-loading appears to close the R = 9 excess.

C. Best e: mixed and mostly within the bootstrap noise. e = 0.25 is preferred at N2 2.50 A R = 9 (both scorers) and at Fe2S2 Good-Turing R = 9
(93 % of draws). e = 0 or 0.1 is preferred at N2 1.10 A.

D. Joint (R, e) regret (10 cells):

| (R, e) | GMR pooled | N2 | Fe2S2 | vs best (95 %) |
|---|---|---|---|---|
| R3, e 0.1 | **1.102** | **1.063** | 1.272 | best |
| R9, e 0.25 | 1.126 | 1.154 | **1.018** | 0.92-1.14, tied |
| R3, e 0 | 1.146 | 1.095 | 1.375 | 0.95-1.14, tied |
| R9, e 0.1 | 1.214 | 1.248 | 1.088 | tied |
| R3, e 0.25 | 1.258 | 1.255 | 1.271 | 1.04-1.28, worse |
| R9, e 0 | 1.458 | 1.545 | 1.158 | 1.11-1.59, worse |

The declared tie-break (smallest R, then smallest e) again gives R = 3, e = 0, and nothing is adopted. The studies split: N2 alone is best at
R = 3, e = 0.1, Fe2S2 alone at R = 9, e = 0.25. R = 9 at e = 0.25 is now the runner-up and is tied with the best pooled. With the exploration
spread over the rounds it was 1.205; front-loading moves it to 1.126.

#### Extension to 1e6 (owner, 2026-10-04; launched 19:50)

Both exploration-first-round studies now run 1e4, 1e5 and 1e6 shots (Fe2S2 adds 1e5 and 1e6, N2 adds 1e6), with the same experiments and
seeds. The sweep resumes at the configuration level: each call skips its finished budgets (checked: "Already completed: 2, running 4"). The
declarations' shot filters and the analysis script's budgets now cover 1e4 to 1e6. The B to D analysis is rerun on the full set once the
sweep ends. The 1e4-only results above stay as the low-budget record. Estimate: about 76 CPU-h, about 6 h of wall time on two chains
(logs `logs/sweeps_2026-10-04_exploration_first_round_1e6_chain{1,2}.log`).

Revision (owner, 20:00): 10 replicates at 1e5 and 1e6 were too slow (about 6 h, almost all of it Fe2S2 exact PT at about 3 CPU-h per replicate
per e). The 19:50 launch was stopped before any call finished. Since 20:00 it runs replicates 1-3 only (`--replicates 1,2,3`;
`logs/run_exploration_first_round_3reps_chain{1,2}.sh`), and the declarations are unchanged. The full-budget analysis uses replicates 1-3 at
every budget, so the units agree (`exploration_share_analysis.py exploration_first_round 3`). That is 3 units for Fe2S2 and 6 for N2: the
smallest possible two-sided Wilcoxon p is 0.25 with 3 units and 0.031 with 6. Fe2S2 is therefore descriptive only, and N2 has little power.


#### Results up to 1e6 (replicates 1-3 at every budget; computed 2026-10-04 21:45)

All calls exited 0 (20:00 to 21:37). Tables are in `experiments/exploration_share_analysis_2026-10-04/exploration_first_round_reps1-3/`. There
are 3 units for Fe2S2 and 6 for N2, so these numbers are descriptive; no test can reach q < 0.05 on Fe2S2.

R = 9 over R = 3 error ratio per budget (geometric mean over replicates 1-3, paired; below 1: R = 9 better):

| | e | 1e4 | 1e5 | 1e6 |
|---|---|---|---|---|
| N2 exact PT | 0 / 0.1 / 0.25 | 1.46 / 1.08 / 0.82 | 1.24 / 0.82 / 0.85 | 0.99 / 0.98 / 0.97 |
| N2 Good-Turing | 0 / 0.1 / 0.25 | 3.11 / 1.66 / 1.10 | 0.72 / 0.59 / 0.94 | 1.14 / 1.05 / 1.03 |
| Fe2S2 exact PT | 0 / 0.1 / 0.25 | 0.78 / 0.77 / 0.80 | 0.97 / 0.87 / 0.92 | 0.85 / 0.83 / 0.85 |
| Fe2S2 Good-Turing | 0 / 0.1 / 0.25 | 1.19 / 1.13 / 0.58 | 0.67 / 0.84 / 0.91 | 0.90 / 0.87 / 0.88 |

- The R = 9 penalty is a low-budget N2 effect (1e4 and 1e5 at e = 0), and front-loaded exploration removes it. At 1e6 the round count barely
  matters on N2 (0.97-1.14) at any e.
- Fe2S2: R = 9 is better at every budget and e for exact PT (0.77-0.97), and mostly better for Good-Turing at 1e5 and 1e6. Exploration changes
  little there.
- Joint (R, e) regret over 1e4 to 1e6 (30 cells): R9 e0.25 1.155, R9 e0.1 1.157, R3 e0 1.208 and R3 e0.1 1.223 are tied; R3 e0.25 (1.283) and
  R9 e0 (1.372) are worse. The declared tie-break again gives R = 3, e = 0, and the point best is now R = 9, e = 0.25. With 3 replicates the
  bootstrap is crude.

### Confirmation run for R = 9, e = 0.25 against R = 3, e = 0 (declared 2026-10-05, before the runs)

The owner prefers R = 9 for presentation, because nine rounds show the round-by-round behaviour more clearly (states with zero score, rounds
with no new determinants). Runs: the e = 0.25 exploration-first-round block, Fe2S2 replicates 4-10 and N2 replicates 4-5. These add 1e5 and
1e6 for Fe2S2 and 1e6 for N2; the smaller budgets of those replicates exist already. Then every budget, 1e4 to 1e6, has 10 Fe2S2 units and
10 N2 units (2 geometries x 5) for the contrast R = 9, e = 0.25 against R = 3, e = 0. The two arms share round 1 by construction. The R = 3,
e = 0.25 configurations of those replicates run too, as part of the same calls.

Analysis, declared now:
- Contrast: per scorer (exact PT, Good-Turing) and study, unit = (system, replicate), unit log difference = mean over 1e4, 1e5 and 1e6 of
  log err(R = 9, e = 0.25) - log err(R = 3, e = 0). Fold = exp of the mean over units. Wilcoxon signed-rank, BH over the 4 tests. Per-budget
  folds are reported descriptively.
- Original adoption rule (step 3 of part 1): R = 9, e = 0.25 is adopted on the evidence only if it is significantly better pooled and not
  significantly worse for any scorer in either study.
- Owner's criterion (presentation): R = 9, e = 0.25 may be chosen for presentation if no scorer is significantly worse in either study
  (fold > 1 with q < 0.05). If it is chosen this way, the manuscript says it was chosen for presentation, with the measured folds, and not as
  the best configuration. This test has limited power: about 1.14-1.3x per budget at 10 units, from the power table above.

Extension rule (owner, 2026-10-05, declared before the confirmation results): "if significance is borderline, increase replicates and run".
- Borderline: any of the 4 confirmation tests has 0.05 <= q < 0.15.
- Extension: for each study with a borderline test, double the units once. Fe2S2 goes to replicates 11-20; N2 goes to replicates 6-10 at both
  geometries.
- New runs for those replicates: the e = 0.25 block (R = 3 and 9) plus an R = 3, e = 0 block in the exploration-first-round study. With
  e = 0, round-1 exploration is the same algorithm as the main experiment (round 1 is the same uniform pool), so the reference arm needs no
  run in the important re-runs and their n stays as it is.
- One extension only. Testing again after more data inflates the false-positive rate, so there is no further round. The tests are reported
  at both n, and the decision uses the extended n.
- Cost: about 4.9 CPU-h per Fe2S2 replicate (about 49 for ten) and about 1.9 per N2 replicate pair of geometries (about 10 for five).

#### Confirmation results (computed 2026-10-05 03:50; runs 01:54 to 03:47, all calls exit 0)

10 units per scorer and study at every budget, 1e4 to 1e6. R = 9, e = 0.25 (in round 1) against R = 3, e = 0, paired:

| | fold (mean over budgets) | R = 9 better in | p | q | 1e4 | 1e5 | 1e6 |
|---|---|---|---|---|---|---|---|
| Fe2S2 exact PT | **0.867** | 9 of 10 | 0.004 | 0.008 | 0.85 | 0.90 | 0.85 |
| Fe2S2 Good-Turing | **0.703** | 10 of 10 | 0.002 | 0.008 | 0.64 | 0.71 | 0.77 |
| N2 exact PT | 1.055 | 2 of 10 | 0.23 | 0.31 | 1.08 | 1.05 | 1.03 |
| N2 Good-Turing | 1.035 | 6 of 10 | 1.0 | 1.0 | 1.09 | 1.00 | 1.02 |

- Extension rule: no test is in 0.05 <= q < 0.15, so there is no extension.
- Owner's criterion: no scorer is significantly worse in either study, so it is met.
- Original adoption rule: met. Pooled over both studies and both scorers (20 units, mean over budgets and scorers) the fold is 0.903, R = 9
  better in 14 of 20 units, p = 0.020. Fe2S2 is significantly better for both scorers, and nothing is significantly worse. The pooled GMR is
  lower as well (point best in D).
- So R = 9 with e = 0.25 spent in round 1 meets the declared adoption rule. Equivalently, it is R = 9 with one third of the budget spent
  uniformly in round 1: round 1 is the same as R = 3, e = 0, so this contrast changes the number of later rounds and measures no
  exploration effect. Three caveats limit the claim:
  - It is not an independent confirmation. The candidate was picked as the point best on replicates 1-3 (1e4 to 1e6) and as the runner-up
    on the 1e4 data of every replicate, and the confirmation's 10 units include those replicates and those 1e4 cells. A clean confirmation
    would use fresh replicates only.
  - The gain is Fe2S2's (0.70-0.87), one Hamiltonian whose units are seeds; the pooled p = 0.02 comes from it. On N2 the difference is not
    significant and leans slightly against R = 9 for exact PT (1.03-1.08; worse in 8 of 10 units).
  - Report it as "better on Fe2S2, no detectable difference on N2", not as a general improvement.
- Not tested at this setting: W = 3, completion between rounds, the MLE scorer and the 1e7 budget. They were measured only at e = 0, and the
  main benchmark has no runs at R = 9, e = 0.25 in round 1.

Everything regenerated 2026-10-05 (logs `logs/report_*_2026-10-05.log`, `logs/analysis_*_2026-10-05.log`):
- Reports: the important re-runs (both energies), exploration share and exploration first round.
- Analyses: part 1, exploration share, exploration first round (replicates 1-3) and the confirmation.
- The important re-run reports are unchanged apart from the new `exploration_first_round` column (false everywhere).


## Appendix A: the handoff as written on 2026-10-04 (verbatim; its sections 2.A and 2.B are section 1 above)

### Handoff: (1) the main-text default configuration, (2) the uniform share of the budget (written 2026-10-04)

#### Prompt for the new session (paste this)

> Read `docs/handoff_2026-10-04_exploration_share.md`. Do part 1 first: it is analysis of existing data only. Write the decision rule of
> section 1.C into a document before computing the full comparison, then run it, report the recommended default configuration (rounds,
> bandit window, CSF completion between rounds) and the replacements it implies for my manuscript's main-text tables and figures and its
> appendices (section 1.D), and wait for my decision before changing the headline. Then part 2: set up the
> exploration-share experiments at the default I chose, declare their analysis, print the dry-run call counts and a time estimate, and
> wait for my go before launching. Never delete anything. Do not commit raw data. Leave the uncommitted files of other sessions alone.

Both parts use EN-CSF angles only (the owner does not use the MP2 analyses). Both studies: `studies/n2_important_reruns.toml` (N2 1.10,
1.50, 2.50 A, HF frame, Omega 0-2-4-6, n = 5) and `studies/fe2s2_important_reruns.toml` (Fe2S2, CASSCF frame, full set and restricted sets,
n = 10 for EN-CSF). Reports: `python -m sqdlab.report studies/<s>_important_reruns.toml` (and `--energy before`); "rerun = reports only".

---

#### Part 1: which R, W and completion setting goes in the main text?

##### 1.A The question

The manuscript needs one default configuration of the knobs that are not the subject of a figure: the number of adaptive rounds R, the
bandit sliding window W, and CSF completion between rounds (on/off). The final analytical rotation stays the default. Two criteria, which
may disagree: (a) the configuration that is best overall, across systems and scorers; (b) the configuration that best shows the
differences between scorers and between systems. The current headline (W = 1, completion off, all R) was declared before the data; any
change is a decision of the owner, recorded as such. The default then decides what goes into the manuscript: if W = 3, or 3, 9 or 12
rounds, or completion on, is significantly better by the rule below, the main-text tables and figures should use it, and the other levels
move to the appendices as sensitivity results.

##### 1.B The data (no new runs needed)

For EN-CSF angles on the full seniority sets the factorial is complete in both studies (checked 2026-10-04): MLE and Good-Turing deflated
PT have R in {3, 9, 12} x W in {1, 3} x completion {off, on} (12 cells each); exact PT without amplitude access has R x completion (6
cells; it has no window); every cell has all four budgets (1e4 to 1e7), all systems and the full replicate count. Uniform sampling (no R, W
or completion) is the reference. All runs share seeds per (system, replicate) and per-state seeding, so any two configurations pair by
seed. The Fe2S2 restricted sets have R x W with completion off only (a secondary check).

What is already known (`csv/ablation_tests.csv` of both reports; fold = error ratio, paired Wilcoxon p):

| | N2 (15 pairs) | Fe2S2 (10 pairs) |
|---|---|---|
| exact PT, R = 9 / 12 against 3 | 1.09 / 1.09 (ns) | 0.86 / 0.85 (p 0.002) |
| MLE, R = 9 / 12 against 3 | 1.48 / 1.62 (p 0.0002) | 1.35 / 1.29 (p 0.002 / 0.004) |
| Good-Turing, R = 9 / 12 against 3 | 1.25 (p 0.06) / 1.42 (p 0.003) | 0.99 / 1.05 (ns) |
| MLE, W = 3 against 1 | 0.87 (p 0.0002) | 1.15 (p 0.014) |
| Good-Turing, W = 3 against 1 | 1.00 (ns) | 1.18 (p 0.002) |
| completion on against off, R = 9, W = 1 (all scorers) | 1.07 (p 0.67) | 0.84 (8 of 10, p 0.0098) |
| completion, R = 9, W = 3 (bandits) | 1.10 (p 0.14) | 0.79 (p 0.006) |

So the effects point in different directions by scorer and by system; no single knob setting is best everywhere. These results have
been seen; say so in the write-up, and declare the rule before computing the full table (only the R x W x completion interactions are
new).

##### 1.C Decision rule (write it down first, then compute)

Unit of comparison: a configuration c = (R, W, completion); W is ignored for exact PT. For every cell (system, scorer, budget) compute the
geometric-mean error over replicates, err(c).

1. Best overall, by regret: regret(c) = err(c) / min over configurations of err in that cell. Rank configurations by the geometric mean of
   the regret over all cells (systems x scorers x budgets), and report the worst-case regret too. Recommend the configuration with the
   lowest geometric-mean regret; if two are within the replicate uncertainty (bootstrap over replicates, paired by seed), prefer the
   cheaper one (smaller R; the runtime of exact PT grows about linearly with R, `csv/runtime_summary.csv`). Give the result per study as
   well as pooled: if N2 and Fe2S2 disagree, say so rather than average it away.
2. Showing the differences: for each configuration, (a) the separation of the scorers: the paired fold between each pair of scorers
   (same seeds) and how many pairs differ at p < 0.05 (Wilcoxon over replicates, BH over the pairs); (b) the gap to uniform sampling and
   to UCJ-SQD; (c) the stability of the scorer ranking across systems and budgets (Kendall's tau). A configuration that is best by 1
   but makes the scorers indistinguishable is not a good main-text default; report both and let the owner choose.
3. Adopting a level other than the current headline (W = 1, completion off; R: the headline shows all three): adopt it as the main-text
   default only if (i) it has the lower geometric-mean regret in step 1, (ii) its paired test against the current level (the
   `rounds_<scorer>`, `window_<scorer>` and `csf_completion_between_rounds*` ablations, or the same test on the new interactions) is
   significant after the BH correction (q < 0.05) pooled over the headline scorers, and (iii) it is not significantly worse for any headline
   scorer in either system. Otherwise keep the current level and report the other as a sensitivity result. For R, which the headline shows
   in full, the same rule picks the single R of the main-text tables (the figures may keep all three).
4. Secondary checks: the Fe2S2 restricted sets (R x W only); the before-rotation energies (`--energy before`); the spin trap at N2
   2.50 A, 1e4 to 1e5 shots (wrong-spin runs, `figures/diagnostics/spin_*`), which depends on R through the diagonalized dimension.

##### 1.D Output, including the manuscript replacements

A short document (`docs/investigations/`) with the rule, the regret table, the separation table, the recommendation and its runner-up, and
a manuscript section that turns the recommendation into replacements, starting from `docs/manuscript_outdated_items.md` (which maps every
draft label to a report file at the current headline):

- Main text (`docs/current_rough_draft.tex`, Results L1529-1976): for each item at L1594, L1601, L1629, L1657, L1691, L1725, L1754, L1817 and
  L1903 (the Fe2S2 round-scaling table), the report file at the recommended default and the caption it needs (R, W, completion, n). The H2O
  table (L1850) has no re-run data. If R moves to a single value, the round-scaling table becomes an appendix item.
- Appendices (from L2061): the levels not chosen become the sensitivity results: rounds (`tab:round-scaling`, `tab:fe2s2-round-scaling`,
  `fig:rounds-effect-combined` -> the `ablation_rounds_*` files and the forest), window (`tab:ols-window-all`, "Multi-Armed Bandit
  Optimizations" -> the `ablation_window_*` files), completion (new appendix item -> the `ablation_csf_completion_between_rounds*` files),
  plus the Extended-results items (N2 benchmark tables and figures, the duplicated Fe2S2 section, `tab:fe2s2-sen810`) at the default.
- If the default changes from the current headline, say which figures must be regenerated (the benchmark files follow the
  `[benchmark.qsense]` declaration) and give the exact TOML change (headline experiment and filters) for the owner to approve.

Do not change the headline declaration without the owner's decision; when it changes, the benchmark figures and tables are regenerated
under the same names (the W token in each name follows the data), and `docs/manuscript_outdated_items.md` is updated with the chosen R, W
and completion for the captions.

---

#### Part 2: how much of the budget should be uniform? (exploration share)

##### 2.C Experiments (at the default chosen in part 1)

The grid below is written for R = 9, W = 1, completion off (the current headline). If part 1 picks another default, run the grid at that
R, W and completion instead and recompute the e values of experiment 2.

1. Exploration grid at the default R: e in {0.1, 0.25, 0.5, 0.75}, a = 1 - e. e = 0 (existing runs) and e = 1 (uniform runs) are the
   endpoints and are not rerun. Scorers: exact PT without amplitude access (`method = "en"`, `amp_access = [false]`) and MLE deflated PT;
   Good-Turing optional (about 10 % of the cost). Systems: N2 1.10 and 2.50 A, Fe2S2. Replicates: Fe2S2 10; N2 5 (2 geometries x 5 = 10
   clusters, the minimum for the clustered OLS; the owner asked whether N2 should have 10 here: undecided, ask). Budgets 1e4, 1e5, 1e6 (1e7
   only if the owner wants it: the most expensive budget). Every other knob as the main experiments and the same seeds, so every run pairs
   with its e = 0 run.
2. Rounds at a fixed uniform share u = 1/3: e = (1/3 - 1/R) / (1 - 1/R), i.e. e = 0 at R = 3 (existing), 0.25 at R = 9 (shared with
   experiment 1), 3/11 = 0.2727 at R = 12 (new). The clean answer to "do more rounds help?" with coverage held fixed.

Cost estimate (2026-10-04, medians of the existing runs at R = 9 and 12, sampling plus processing): experiment 1 about 19 CPU-h for N2 and
107 for Fe2S2; experiment 2 (R = 12 arm) about 6 and 35. Total about 170 CPU-h: about 17 h on one chain, about 9 h on two (the last sweeps
ran at about 10x per chain, two chains in parallel). Fe2S2 processes two rotations ("none" and the final one); `pp_rot =
["analytical_max20"]` in the new Fe2S2 blocks saves a little. N2 at 10 replicates would add about 19 CPU-h.

Mechanics (checked 2026-10-04 unless stated):
- `[study] name_knobs` names an experiment by senset, angles, window, completion, enrich, split spins and rotation only; exploration and
  adaptation are not in it. A block that differs from an existing one only in e gets the same name and `load_study` refuses it (verified).
  Give every new block a `suffix`, e.g. `suffix = "expl0.25_R9"` (verified: it loads and names the directory `..._expl0.25_R9`). Do NOT add
  exploration to `name_knobs`: that renames every existing directory.
- Do not give `exploration` and `adaptation` as lists in one block: the driver crosses them, and the pairs with e + a > 1 crash at run
  time. One (e, a) pair per block.
- `rounds` is a list knob; use `rounds = [9]` for experiment 1 and `rounds = [12]` for the experiment-2 arm (or the default R of part 1).
- Dry-run first; the query must match exactly one experiment (use the full name).
- Swap: check `sysctl vm.swapusage` before launching; at most two sweeps at once; interrupting is safe, the same command resumes. The
  chain logs are block-buffered (Python stdout to a file): read progress from each experiment's `sweep_manifest.jsonl`.

##### 2.D Analysis to declare before the data (no picking afterwards)

- Per scorer, an `[[ablation]]` with factor `exploration`, reference 0, levels [0, 0.1, 0.25, 0.5, 0.75], filtered to the default R, W and
  completion, EN-CSF, final rotation (blocks: system). Paired by seed against the existing e = 0 runs. Filter by knobs, not by experiment
  names.
- The optimum: per scorer, system and budget, the e with the lowest geometric-mean error, with a bootstrap over replicates for its
  uncertainty; "within the grid", never extrapolated. Show e = 1 (uniform) as the endpoint in the figure.
- Rounds at fixed u: per scorer, an `[[ablation]]` on `rounds` (reference 3, levels [3, 9, 12]) filtered to the u = 1/3 runs (the R = 3
  level is the existing e = 0 data).
- Check that the new runs carry the `exploration` and `adaptation` columns in the run table (`registry.KNOBS` has both).

---

#### State at handoff

Commits: `c3c69f67` (R = 12, W = 3, uniform and Fe2S2 n = 10 sweeps), `2cfd409b` (report names carry angle source and window, uniform
reference curves, R and W ablations), `48ddf5e8` (short directory names, `[study] name_knobs`; old to new in each sweep root's
`RENAMED_2026-10-04.json`), `59f5b827` and later (N2 uniform, this handoff). N2 uniform ran 2026-10-04 10:01 to 10:09
(`logs/sweeps_2026-10-04_n2_uniform.log`), all 30 calls exit 0; reports regenerated. The manuscript replacement list is
`docs/manuscript_outdated_items.md`. N2 MP2 orbital energies: the sidecar and the "broken" (closed-shell HF reconstruction) pipelines give
the same one- and two-electron integrals exactly and orbital energies within 1.2e-7 Ha; end to end (3 geometries x MP2 and EN-CSF
angles x uniform and exact PT R = 3, 1e5 shots, the same seed) the energies and dimensions are identical to the last printed digit. Fe2S2 MP2 runs all land on one S = 5 energy (15.78 mHa); not investigated.

Uncommitted files that are not yours: the modified `docs/investigations/` files,
`docs/unsolved/2026-10-02_ucj_support_and_preparation_report.md`, `docs/solved/PT_angle_investigation*`,
`experiments/ucj_support_investigation_2026-10-02/`, `hamiltonians/.../14o/gs_seniority_14o.ipynb` and
`utils_gs_sector_seclection_cheating.py`. A separate session owns the N2 (10e,14o) pilot (`studies/old_adhoc_and_neg/n2_14o_pilot.toml`).

---

#### Outcome (2026-10-04 to 2026-10-05)

Part 1 (`docs/unsolved/2026-10-04_main_text_default_configuration.md`): at e = 0 the declared regret rule picks R = 3, W = 1, completion
off. Completion on is tied (better on Fe2S2, worse on N2, and it worsens the N2 2.50 A spin trap); every R = 9 and R = 12 configuration is
17-36 % worse.

Part 2 (`docs/unsolved/2026-10-04_exploration_share.md`), in order:
1. Narrow grid with the old exploration (e in {0.1, 0.25} x R in {3, 9}, exact PT and Good-Turing). Invalid for the question. Exploration was
   spread over every round, so round 1 stayed N/R at every e, and at 1e4 the per-round slice funded only the first k states in index order.
2. Fix: opt-in `exploration_first_round` (sampler `adaptive_sample`, main.py `--exploration_first_round`, driver
   `--exploration-first-round`, sqdlab knob; `test_suite/test_exploration_first_round.py`). Round 1 = e*N + (1 - e)*N/R uniform; the default is
   unchanged and existing runs reproduce.
3. Rerun with round-1 exploration, 1e4 to 1e6. Confirmation at 10 replicates: R = 9, e = 0.25 against R = 3, e = 0 has pooled fold 0.90,
   p = 0.02. Fe2S2 exact PT 0.87 and Good-Turing 0.70 (both q = 0.008); N2 1.05 and 1.04 (ns). It meets the declared rule, but the
   confirmation reuses the replicates that selected it and the gain is Fe2S2's alone (see the investigation's confirmation section).

Studies, separate from the important re-runs: `studies/{n2,fe2s2}_exploration_share.toml` (spread; invalid, its studies, runs, reports and logs deleted 2026-10-06) and
`studies/old_adhoc_and_neg/{n2,fe2s2}_exploration_first_round.toml`. Runs are in `experiments/{N2,Fe2S2}_sweep_exploration_{share,first_round}/` and reports in
`results/{n2,fe2s2}/exploration_{share,first_round}/`. Scripts are in `experiments/main_text_default_configuration_2026-10-04/` and
`experiments/exploration_share_analysis_2026-10-04/`. New derived run column: `uniform_budget_share` (`sqdlab.analysis.prepare`).

Open, for the owner:
- Whether to switch the headline to R = 9, W = 1, completion off, e = 0.25 in round 1. That requires a benchmark rerun at that setting: no
  benchmark runs exist there. Size it at about 3 replicates (the owner keeps exploratory compute small).
- W = 3, completion, MLE and 1e7 were never tested with round-1 exploration.
- Nothing from these sessions is committed: the code change, studies, tests, docs and scripts. Raw run folders stay off main.

