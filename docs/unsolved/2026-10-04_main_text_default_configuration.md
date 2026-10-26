# Main-text default configuration: rounds R, bandit window W, CSF completion between rounds (2026-10-04)

Part 1 of the 2026-10-04 handoff (now Appendix A of `2026-10-04_exploration_share.md`, where the handoff was merged on 2026-10-06). Analysis of existing data only (no new runs). The decision rule below was written on
2026-10-04 at 13:30 EDT, after the completeness check and before any part of the full comparison was computed. The results sections were
added afterwards and do not change the rule.

## What had been seen before the rule was written

The one-knob ablations of the two reports (`csv/ablation_tests.csv`) had been seen and are summarized in the handoff, section 1.B: R = 9 and 12
against 3 per scorer (W = 1, completion off), W = 3 against 1 per bandit scorer, and completion on against off at R = 9 (W = 1 and W = 3). They
point in different directions by scorer and by system. The R x W x completion interactions, the regret ranking and the separation tables
below are new.

## Data (checked 2026-10-04 13:25)

- Run tables: `results/{n2,fe2s2}/important_reruns/raw/*angles-en-csf*.csv` (the reports' run tables; not committed).
- Population: EN-CSF angles, the full seniority set (N2 0-2-4-6, HF frame, 1.10/1.50/2.50 A; Fe2S2 0-2-4-6-8-10, CASSCF frame), energy after the
  final analytical rotation (`pp_rot = analytical_max20`, column `err`), exact PT without amplitude access.
- Factorial, complete: exact PT (`en`, `amp_access = False`) R in {3, 9, 12} x completion {off, on}; MLE (`en_bandit_loo`) and Good-Turing
  (`en_bandit_loo_goodturing`) R x W in {1, 3} x completion; uniform sampling (no R, W or completion). Every cell has all four budgets
  (1e4 to 1e7), every system and every replicate (N2 5 per geometry, Fe2S2 10), one seed per (system, replicate), no missing and no
  nonpositive errors.
- UCJ-SQD reference: the declared benchmark curve, `csv/ucj_variants.csv` rows marked `headline_best` (until 2026-10-26: `csv/headline_ucj_best.csv`) (N2 reps = 3, split spins off, HF; Fe2S2 reps = 3, split
  spins on, CASSCF basis; 5 replicates, unrotated).

## Decision rule (declared before the computation)

Notation. A configuration is c = (R, W, completion) with R in {3, 9, 12}, W in {1, 3}, completion in {off, on}: 12 configurations. For exact
PT, which has no window, err(c) depends on (R, completion) only, and the two W levels share the same value. The headline scorers are exact PT
without amplitude access, MLE and Good-Turing deflated PT; uniform sampling is a reference, not a scorer of the rule. A cell is (system,
scorer, budget): 36 for N2 (3 geometries x 3 scorers x 4 budgets), 12 for Fe2S2, 48 pooled. err(c) in a cell is the geometric mean of
`err` over the replicates. A unit is (system, replicate): 15 for N2, 10 for Fe2S2, 25 pooled; the units are independent (distinct seeds and
systems), and within a unit every configuration and scorer shares the seed, so contrasts are paired.

### Step 1: best overall, by regret

1. regret(c, cell) = err(c, cell) / min over the 12 configurations of err(cell).
2. GMR(c) = geometric mean of regret(c, cell) over the cells: pooled (48 cells, every system weighted equally) and per study (N2 36,
   Fe2S2 12). Also report the worst-case regret, max over cells.
3. The point best c_best minimizes the pooled GMR.
4. Uncertainty: 2000 bootstrap draws (fixed seed); in each draw the replicates of each system are resampled with replacement, the same
   resampled replicates for every configuration and scorer of that system (paired by seed), and steps 1.1-1.2 are recomputed. A
   configuration c is tied with c_best when the 95 % percentile interval of log GMR(c) - log GMR(c_best) contains 0.
5. Recommendation c1: among c_best and the configurations tied with it, the smallest R (exact-PT runtime grows about linearly with R); among
   those, the headline levels (W = 1, then completion off: completion enlarges the diagonalized space, W is free); among those, the lowest
   pooled GMR. The runner-up is the best-ranked configuration by pooled GMR with a different (R, W, completion) than c1.
6. The same ranking per study. If the N2 and Fe2S2 bests differ, the document says so; the pooled ranking still gives c1.

### Step 2: showing the differences (per configuration, per study and pooled)

a. Scorer separation: for each of the three scorer pairs, the paired fold (unit log difference = mean over budgets of log err(scorer 1) -
   log err(scorer 2), fold = exp of the mean over units) and a Wilcoxon signed-rank test over the units (the permutation version of
   `sqdlab.stats.paired_effect`); Benjamini-Hochberg over the three pairs of one configuration and study. Count of pairs with q < 0.05.
b. Gap to uniform sampling: per scorer, the paired fold against uniform (same units and averaging). Gap to UCJ-SQD: per scorer, the
   geometric mean over (system, budget) of err(c) / err(UCJ curve) (UCJ is not seed-paired; a ratio of geometric means).
c. Ranking stability: in each (system, budget) the three scorers are ranked by err(c); the stability is the mean Kendall tau over all pairs
   of (system, budget) rankings (per study: N2 12 rankings, Fe2S2 4; pooled 16).
d. The configuration that best shows the differences: most separated pairs (summed over the two studies); ties broken by the larger mean
   |log fold| over the separated pairs, then by the larger pooled tau. Reported next to c1; the owner chooses if they differ.

### Step 3: adopting a level other than the current headline

The reference levels are W = 1, completion off and, for R (which the headline shows in full), R = 3 (the cheapest, and the reference of the
`rounds_<scorer>` ablations). For every knob k at which c1 is not at its reference level, compare c1 with c1 having k at its reference
level, c1^k. The knob applies to the three scorers for R and completion and to the two bandit scorers for W. Adopt c1's level of k as the
main-text default only if all three hold:

- (i) GMR(c1) < GMR(c1^k), pooled.
- (ii) Pooled paired test: unit log difference = mean over budgets and over the scorers k applies to of log err(c1) - log err(c1^k), over the 25
  units of both studies; Wilcoxon signed-rank; BH over the knobs tested; q < 0.05 with fold < 1. The same test per study is reported.
- (iii) No headline scorer significantly worse in either study: per (scorer, study) the same test with the scorer's own unit log
  differences; BH over the (scorer, study) tests of that knob; no test with fold > 1 and q < 0.05.

A level that fails is not adopted: the default keeps the reference level for that knob, and the other level is reported as a sensitivity
result in the appendices. The single R of the main-text tables is chosen by the same rule (the figures may keep all three R).

### Step 4: secondary checks (reported, not part of the decision)

1. Fe2S2 restricted sets 6-8-10 and 8-10 (R x W, completion off): steps 1.1-1.3 over the 6 configurations, cells (set, scorer, budget).
2. Energy before the rotation (`err_before`): steps 1 and 3 repeated.
3. Spin trap at N2 2.50 A, 1e4 and 1e5 shots: the number of wrong-spin runs (per run: `S2_headline` in `raw/<experiment>.csv`; per cell: `csv/spin_fractions.csv`; until 2026-10-26 also `csv/spin.csv`) per configuration, out of
   3 scorers x 5 replicates x 2 budgets.
4. Cost: geometric-mean `t_end_to_end` per configuration (`csv/runtime_summary.csv`), relative to (R = 3, W = 1, off).

## Results (computed 2026-10-04 after the rule; nothing in the rule was changed)

Script and tables: `experiments/main_text_default_configuration_2026-10-04/default_configuration_analysis.py` (run from the repository
root, about 5 s) and the `step*.csv` files beside it. Not committed (investigation scripts belong to the archive branch).

### Step 1: regret

GMR = geometric-mean regret (1 = best configuration in every cell); worst = largest regret in any cell. Bootstrap column: 95 % interval of
GMR(c) / GMR(c_best), pooled; "best in" = share of bootstrap draws in which c has the lowest pooled GMR.

| configuration (R, W, completion) | GMR pooled | GMR N2 | GMR Fe2S2 | worst pooled | vs best (95 %) | best in |
|---|---|---|---|---|---|---|
| R = 3, W = 1, on | **1.119** | 1.130 | **1.085** | 2.68 | 1 | 79 % |
| R = 3, W = 1, off | 1.131 | **1.061** | 1.368 | 2.23 | 0.985-1.034 (tied) | 21 % |
| R = 3, W = 3, on | 1.143 | 1.138 | 1.158 | 2.68 | 1.011-1.034 | 0 |
| R = 3, W = 3, off | 1.153 | 1.067 | 1.453 | 2.23 | 1.004-1.057 | 0 |
| R = 9, W = 3, off | 1.309 | 1.227 | 1.590 | 3.41 | 1.11-1.24 | 0 |
| R = 9, W = 3, on | 1.311 | 1.342 | 1.221 | 5.43 | 1.11-1.24 | 0 |
| R = 9, W = 1, off | 1.362 | 1.339 | 1.435 | 2.92 | 1.15-1.29 | 0 |
| R = 9, W = 1, on | 1.370 | 1.430 | 1.204 | 5.43 | 1.16-1.30 | 0 |
| R = 12, W = 3, off | 1.423 | 1.354 | 1.652 | 4.32 | 1.21-1.33 | 0 |
| R = 12, W = 1, off | 1.437 | 1.440 | 1.430 | 3.34 | 1.22-1.36 | 0 |
| R = 12, W = 3, on | 1.473 | 1.500 | 1.396 | 5.42 | 1.26-1.38 | 0 |
| R = 12, W = 1, on | 1.520 | 1.581 | 1.350 | 5.42 | 1.30-1.43 | 0 |

- Point best: R = 3, W = 1, completion on. Tied with it (interval contains 1): R = 3, W = 1, completion off. Every R = 9 and R = 12
  configuration is worse than the best by 17 to 36 % (point estimates), outside the replicate uncertainty.
- Recommendation by step 1.5 (tie set {R3 W1 on, R3 W1 off}; same R and W, so completion off, the headline level): **c1 = R = 3, W = 1,
  completion off.** Runner-up: **R = 3, W = 1, completion on**.
- **The studies disagree on completion.** N2 alone picks R = 3, W = 1, off (1.061; completion on 1.130). Fe2S2 alone picks R = 3, W = 1, on
  (1.085; completion off 1.368). Both studies put R = 3 first. They agree on W at R = 3 (W = 3 is a little worse in both).
- Per scorer (GMR, `step1_gmr_by_study_and_scorer_after.csv`), the one scorer that does not prefer R = 3 is exact PT on Fe2S2. It is best at
  R = 9 with completion on (1.054), and R = 3 with completion off is its worst configuration (1.690). This is the 0.86 fold of the handoff table
  combined with the completion effect. The bandits lose with R in both systems: MLE at R = 9 has GMR 1.70 on Fe2S2 and 1.54 on N2, against
  1.26 and 1.04 at R = 3.
- Where the two R = 3 candidates lose: completion off loses most on Fe2S2 exact PT (regret 2.22 at 1e5, 1.88 at 1e6) and on Fe2S2 MLE at
  1e4 (2.12). Completion on loses most on N2 2.50 A at 1e4 (regret 2.68, 2.39 and 2.02 for exact PT, MLE and Good-Turing). That is the spin trap
  (step 4.3).
- Disclosed sensitivity, not part of the rule: the rule weights every cell equally, so N2 (three geometries) carries three times the weight of
  Fe2S2. With each study weighted equally, the geometric mean of the two study GMRs is 1.107 for completion on and 1.205 for off, and
  completion on would lead clearly. The recommendation therefore depends on that weighting. It is the declared one, but the owner should know.

### Step 2: showing the differences

Scorer-pair folds (unit = system x replicate, mean over budgets; * = q < 0.05, BH over the three pairs). PT = exact PT without amplitude
access, MLE and GT = MLE and Good-Turing deflated PT; a fold < 1 means the first is better.

| configuration | Fe2S2 MLE/GT | Fe2S2 PT/GT | Fe2S2 PT/MLE | N2 MLE/GT | N2 PT/GT | N2 PT/MLE | separated (of 6) | mean abs log fold | tau N2 / Fe2S2 / pooled |
|---|---|---|---|---|---|---|---|---|---|
| R3 W1 off (c1) | 1.43* | 0.46* | 0.32* | 0.74* | 0.64* | 0.86* | 6 | 0.53 | 0.40 / 1.00 / 0.43 |
| R3 W1 on (runner-up) | 1.28* | 0.35* | 0.27* | 0.76* | 0.63* | 0.83* | 6 | 0.59 | 0.44 / 1.00 / 0.49 |
| R9 W1 off | 1.95* | 0.39* | 0.20* | 0.87 | 0.56* | 0.64* | 5 | 0.85 | 0.54 / 1.00 / 0.61 |
| R12 W1 off | 1.76* | 0.37* | 0.21* | 0.85 | 0.49* | 0.58* | 5 | 0.88 | 0.44 / 1.00 / 0.54 |
| R12 W3 off (step 2.d pick) | 2.09* | 0.33* | 0.16* | 0.69* | 0.48* | 0.70* | 6 | 0.86 | 0.33 / 1.00 / 0.46 |

All twelve configurations are in `step2_summary.csv`. Each of the four R = 3 configurations separates all six pairs, as do R = 9 and R = 12 with
W = 3. At W = 1, R = 9 and R = 12 lose the N2 MLE-against-Good-Turing separation.

- Step 2.d pick: R = 12, W = 3, completion off. It has six separated pairs and the largest mean |log fold| among the six-pair configurations.
  The larger gaps come from the bandits getting worse at high R, not from exact PT getting better: Fe2S2 MLE GMR is 2.19 there. Showing
  differences by degrading two of the three scorers is not a reason to put it in the main text. The default c1 makes no scorers
  indistinguishable: it separates all six pairs.
- Ranking: exact PT is first in every (system, budget) at every configuration. The bandit order is system-dependent. At c1, N2's modal
  ranking is exact PT < MLE < Good-Turing and Fe2S2's is exact PT < Good-Turing < MLE, so the pooled tau is low (0.43). That is a real
  finding about the bandits, not instability of the configuration.
- Gap to uniform sampling (paired fold, scorer/uniform) at c1: N2 exact PT 0.21, MLE 0.25, Good-Turing 0.34; Fe2S2 exact PT 0.55, MLE 1.72,
  Good-Turing 1.21. At R = 9, W = 1 off they are N2 0.23 / 0.37 / 0.42 and Fe2S2 0.47 / 2.33 / 1.20. The bandits fall further behind uniform as
  R grows.
- Gap to UCJ-SQD (ratio of geometric means) at c1: N2 exact PT 0.050, MLE 0.058, Good-Turing 0.078. On Fe2S2 every scorer is 1e-4 to 5e-5 of
  UCJ, because UCJ lands on a wrong state there, at every configuration. The gap to UCJ does not discriminate between configurations.

### Step 3: adoption

c1 is at the reference level of every knob (R = 3, W = 1, completion off), so nothing is adopted and no step-3 test applies. The default
keeps the headline W and completion and fixes the single R of the main-text tables at **R = 3**.

Descriptive only (not part of the decision): the step-3 test of the runner-up, completion on against off at R = 3, W = 1. The pooled fold
is 0.947 (25 units, p = 0.052), so (ii) fails. Per study: Fe2S2 0.79 (10 of 10, p = 0.002; exact PT 0.69, MLE 0.80, Good-Turing 0.90, each
q < 0.01); N2 1.07 (p 0.59), with MLE significantly worse (1.089, q = 0.009), so (iii) fails as well. Completion is a Fe2S2-only benefit and
an N2 cost.

### Step 4: secondary checks

1. Fe2S2 restricted sets (R x W, completion off; cells set x scorer x budget): every GMR is between 1.009 and 1.066, so the configuration
   barely matters there. W = 1 beats W = 3 at every R (R12 W1 1.009, R9 W1 1.016, R3 W1 1.021; the W = 3 rows are 1.035 to 1.066). This does
   not contradict c1.
2. Energy before the rotation (`err_before`): the point best is R = 3, W = 1, on (1.108), and R = 3, W = 1, off (1.142) is not tied this
   time, so c1 is R3 W1 on. Step 3 then rejects completion. Pooled fold 0.934, q = 0.026, so (ii) holds, but N2 MLE is significantly worse
   (1.033, q = 0.034), so (iii) fails. The resulting default is the same: R = 3, W = 1, off. R = 3 leads again (every R = 9 and 12 configuration
   is at 1.27 or above).
3. Spin trap, N2 2.50 A, 1e4 and 1e5 shots, wrong-spin runs out of 30: R3 off 10 (W = 1 and 3), R3 on 21, R9 off 26, R9 on 27, R12 off
   25-26, R12 on 30. c1 has the fewest. Completion between rounds makes the trap worse at R = 3, which is what drives completion's regret of
   2-2.7 at N2 2.50 A, 1e4. Not investigated further.
4. Cost (`t_end_to_end`, geometric mean, s per run). Exact PT is the expensive scorer and grows with R and with completion: Fe2S2 974 / 2375 /
   3286 s at R = 3 / 9 / 12, completion off (1268 / 3297 / 4100 on); N2 298 / 561 / 443 off (574 / 1240 / 1174 on). The bandits take 24 to 375 s
   and get slightly cheaper with R. c1 is the cheapest configuration for exact PT. The pooled per-configuration ratios in `step4_runtime.csv`
   mix runs made under different machine loads (the W = 3 experiments ran later), so read them only roughly.

## Recommendation

> **Update 2026-10-05: superseded by part 2.** This recommendation compares configurations at exploration e = 0 only. Part 2
> (`2026-10-04_exploration_share.md`) found that R = 9 with 25 % of the budget spent uniformly in round 1 (round 1 then equals that of R = 3,
> e = 0) beats R = 3, e = 0 on Fe2S2 and shows no detectable difference on N2 (pooled fold 0.90, p = 0.02, Fe2S2-driven). It meets that
> document's declared rule, with the caveats stated there (the confirmation reuses the selecting replicates). The
> headline has not been changed, and the owner decides. The W and completion results below were measured at e = 0 only.

**Main-text default: R = 3, W = 1, CSF completion between rounds off** (final analytical rotation, as before). This is the declared headline
with its single R fixed at 3. Runner-up: R = 3, W = 1, completion on. Its advantage is real on Fe2S2, where it is better for every scorer, but it
costs N2 MLE significantly and worsens the N2 2.50 A spin trap, and it is not significant pooled. It belongs in an appendix as the
completion sensitivity result, stated as a Fe2S2 benefit.

What changes against the handoff's reading: the R = 9 rows that the draft and the current ablation filters use are not the default. R = 9
and R = 12 lose to R = 3 for the bandit scorers in both systems and for exact PT on N2. They win only for exact PT on Fe2S2 (fold 0.86).

## Manuscript replacements (section 1.D)

The W token and the completion setting do not change, so every replacement file of `docs/manuscript_outdated_items.md` keeps its name
(`*_en_csf_W1*`). What changes is R: the main text uses R = 3, and the R = 9 pins of four analysis declarations move to R = 3 (TOML below,
for the owner to approve). Nothing below has been changed yet.

### Main text (`docs/current_rough_draft.tex`, Results)

Common caption text: "EN-CSF angles, final analytical orbital rotation (at most 20 macro-iterations), R = 3 adaptive rounds, bandit window
W = 1, no CSF completion between rounds"; N2: HF frame, Omega = {0, 2, 4, 6}, n = 5 replicates per geometry; Fe2S2: CASSCF frame, n = 10.

| Draft item (line) | Replacement at the default | Caption (beyond the common text) |
|---|---|---|
| N2 shots placeholder `fig:placeholder` (L1594) | N2 `figures/benchmark/error_vs_shots_headline_en_csf_W1` | new label; uniform sampling in grey; UCJ-SQD (reps = 3, unrotated) |
| N2 dimension placeholder (L1601) | N2 `figures/benchmark/error_vs_dimension_by_scorer_en_csf_W1` | new label |
| `fig:fe2s2-full-sen-shots` (L1629) | Fe2S2 `figures/benchmark/error_vs_shots_headline_en_csf_W1` | full set 0-2-4-6-8-10; uniform baseline; UCJ-SQD in the CASSCF basis |
| `fig:fe2s2-sen-8-10`, `-sen-6-8-10`, `-seniority-restriction` (L1657) | Fe2S2 `figures/ablations/ablation_seniority_set_en_csf_W1_vs_shots`, after the `seniority_set` filter moves to R = 3 | three scorers per panel; "R = 3" instead of R = 9 |
| `fig:fe2s2-dim-*`, `-seniority-dimension-comparison` (L1691) | Fe2S2 `figures/ablations/ablation_seniority_set_en_csf_W1_vs_dimension` (same change) | as above |
| `fig:fe2s2-seniority-full-comparison` (L1725) | no frame comparison in the re-runs. Closest: Fe2S2 `figures/ablations/ablation_rotation_en_csf_vs_shots`, after the `rotation` filter moves to R = 3; otherwise drop | "each run before and after its post-sampling rotation, exact PT" |
| `tab:fe2s2-rotated-headline` (L1754) | Fe2S2 `tables/headline_en_csf_W1`, R = 3 rows | both cost axes; adaptive against UCJ-SQD and uniform |
| `tab:fe2s2-rotated-scorers` (L1817) | Fe2S2 `tables/scorers_en_csf_mp2_W1` and `tables/scorer_dimensions_en_csf_mp2_W1`, EN-CSF R = 3 rows | drop the MP2 rows |
| `tab:fe2s2-round-scaling` (L1903) | **moves to the appendix** (R is now a single value): replace with one sentence pointing to the rounds appendix | |
| `tab:h2o-sen4` (L1850) | no re-run data | |

"R = 3 rows" applies under option B below. Under option A the tables have only R = 3.

### Appendices (sensitivity results: the levels not chosen)

| Appendix item (line) | Replacement | Caption |
|---|---|---|
| Rounds: `tab:round-scaling` (L2537), `tab:fe2s2-round-scaling` (L2566, and the main-text L1903 copy), `fig:rounds-effect-combined` / rounds forest (L2619) | N2 and Fe2S2 `tables/ablation_rounds_{exact_pt_en_csf,mle_en_csf_W1,goodturing_en_csf_W1}`, `figures/ablations/ablation_rounds_*_vs_shots` / `_vs_dimension`, folds in `tables/ablation_tests`, `figures/ablations/forest` | R = 9 and 12 against the default R = 3, per scorer, W = 1, completion off; say that exact PT on Fe2S2 is the one case where more rounds help |
| Window: `tab:ols-window-all` (L3320), "Multi-Armed Bandit Optimizations" (L3183); the undefined `tab:ols-window-n2-full` (L3328) | `tables/ablation_window_{mle,goodturing}_en_csf_W1_W3`, `figures/ablations/ablation_window_*` (blocked by R, so the R = 3 rows are the default's), Fe2S2 restricted sets `figures/diagnostics/comparison_bandit_window_restricted_sets_*` | W = 3 against the default W = 1; result differs by system |
| Completion (new item) | `tables/ablation_csf_completion_between_rounds_en_csf_W1` and `_window3_en_csf_W3`, figures under `figures/ablations/`, after the filters move to R = 3 | completion on against the default off: Fe2S2 benefit, N2 cost (MLE), worse N2 2.50 A spin trap |
| Extended results, N2: `tab:n2-dual-axis` (L2665), `fig:n2-convergence` (L2709), `fig:summary-all` (L2729), `fig:n2-sen6-*` (L2741, L2748), `tab:n2-sen6-dual-axis` (L2759), `tab:n2-sen6-scorers` (L2811), `tab:n2-sen6-dims` (L3087) | as in `docs/manuscript_outdated_items.md` (the `_W1` files), at R = 3 | R = 3, W = 1, off |
| The duplicated Fe2S2 section (L2855-3010) | keep one copy (the main-text one) | |
| `tab:fe2s2-sen810` (L3048) | Fe2S2 `tables/per_seniority_best_en_csf_mp2_W1` | this table picks the best configuration per set and budget, so it is not at the default; say so in the caption, or replace it with the R = 3 rows of `ablation_seniority_set_en_csf_W1` |
| Rotation (L3692, L3737, L3744) | `tables/ablation_rotation_en_csf`, `figures/ablations/ablation_rotation_en_csf_vs_shots`, after the filter moves to R = 3 | exact PT, R = 3 |

### TOML changes for the owner to approve (not applied)

The headline experiment and its W and completion filters do not change. Two options for R in the benchmark:

- **Option A (recommended): single R everywhere in the main text.** `[benchmark.qsense] rounds = [3]` in both studies. The benchmark figures
  and tables are regenerated under the same names with R = 3 only. R = 9 and 12 stay in the appendix through the `rounds_<scorer>`
  ablations, which already draw all three R per scorer.
- Option B: keep `rounds = [3, 9, 12]` in the benchmark. The figures keep all three R, and the main-text tables quote their R = 3 rows by
  hand. There is no tables-only R filter, and adding one is new code.

In both options, these analysis declarations move from R = 9 to R = 3, so that every sensitivity result varies one knob from the default:

| study | declaration | change |
|---|---|---|
| both | `[benchmark] label` | "Declared headline: EN-CSF angles, R = 3 in the main text (owner decision <date>, docs/unsolved/2026-10-04_main_text_default_configuration.md), W = 1, final analytical rotation (20), completion off." |
| both | `[[ablation]] csf_completion_between_rounds` | `rounds = [9]` -> `rounds = [3]` (and "R = 9" -> "R = 3" in the description) |
| both | `[[ablation]] csf_completion_between_rounds_window3` | `rounds = [9]` -> `rounds = [3]` |
| both | `[[ablation]] rotation` | `rounds = [9]` -> `rounds = [3]` |
| Fe2S2 | `[[ablation]] seniority_set` (and `seniority_set_mp2`, unused) | `rounds = [9]` -> `rounds = [3]` |
| Fe2S2 | `[[comparison]] bandit_window_restricted_sets` | `rounds = [9]` -> `rounds = [3]` |

Then `python -m sqdlab.report studies/<s>_important_reruns.toml` and `--energy before` for both studies, and update
`docs/manuscript_outdated_items.md` with R = 3, W = 1, completion off for the captions.

## Consequence for part 2 (exploration share)

At R = 3 and e = 0 the uniform share is already u = 1/3, so the grid of experiment 1 moves to R = 3: u(e, 3) = e + (1 - e)/3 is 0.40, 0.50,
0.67 and 0.83 for e = 0.1, 0.25, 0.5 and 0.75. Experiment 2 (rounds at fixed u = 1/3) is unchanged: e = 0 at R = 3 (existing), 0.25 at R = 9
and 0.2727 at R = 12. Its R = 9 arm is no longer shared with experiment 1, so it becomes a separate set of runs. Experiment 1 gets cheaper at
R = 3 (Fe2S2 exact PT is about 2.4 times faster than at R = 9). The call counts and time estimate wait for the owner's choice of default.
