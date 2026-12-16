# Plan: the analysis of the factorial grid of the new loop (2026-11-20)

Status: BUILT and READ 2026-11-21 (steps 1-4; nothing committed): the verdicts and picks are on
`docs/unsolved/2026-11-20_decisions_from_the_factorial_grid_of_the_new_loop.md`, read once on all seeds. The owner settled two readings on
2026-11-21 (its section 1): step 2's classical cost is the wall time with every state rebuild charged (the measured wall time depends on the
run order through the shared state cache), and the AF-seeded HCI counts in step 1 as section 3.6 declared; no pick changed against the draft.
Asked for by the owner on 2026-11-20; another session builds it
(`docs/handoff_2026-11-20_build_the_analysis_of_the_factorial_grid_of_the_new_loop.md`). The rules of section 3 are
declared before any effect of the grid was looked at; known so far: the run counts, the stop reasons, and that nine N2
cells used fewer than 1,000 shots. **2026-11-21 (owner), still before any effect was looked at: seeds 6 and 7 of the grid
and seeds 4 and 5 of the 10-orbital first runs were added** (run 00:16-04:39, none failed;
`experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/more_replicates_2026-11-21/README.md`). Every
verdict is read once, on all the seeds; none is read on the first five.

## 0. The point

**The analysis exists to make decisions.** Owner, 2026-11-20: "I want to make concrete decisions from the data: which
scorer function is better for allocation, for sector selection, which shot policy is better for energies, for dimension,
etc." Every table and figure built here serves one of the decisions of section 2, and the results page gives, for each
decision, a verdict read from the data by the rule of section 3: this option is better, that one is, or the data do not
separate them. A figure or table that serves no decision is not made.

Why new code is needed: the report of the grid (`results/n2/rounds_and_shots_decided_during_the_run_grid/`) draws only the
stored fixed-N, R = 5 final study and UCJ-SQD. None of the grid's runs is in a figure, and the boxes speak of N and of 5
rounds (owner: "they show info as if we had a definite set of rounds"). The analysis of the first runs
(`[rounds_decided_during_the_run]` in the first-runs studies, `sqdlab/rounds_decided_during_the_run.py`, the two figure
functions of that name in `sqdlab/figures.py`) works on arms named one by one with one setting varied at a time; the grid
crosses the settings, so it needs factors. That infrastructure is extended, not replaced.

## 1. The data

The grid: `experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/grid_2026-11-20/README.md` (design,
launch log). Studies `studies/{n2,fe2s2}_10o_rounds_and_shots_decided_during_the_run_grid.toml`, one experiment per rule.

| factor | levels | where it varies |
|---|---|---|
| shot policy and b (shots) | highest-scored state gets b: 1e2, 1e3, 1e4, 1e5; lowest-scored funded state gets b: 1, 10, 100, 1000 | b within a policy; the two policies do not share a b |
| allocation scorer | exact PT (Ha); residual norm (Ha²); residual norm not squared (Ha) | both policies |
| score floor | exact PT 1e-7, 1e-6, 1e-5 Ha; residual norm 1e-7, 1e-6, 1e-5 Ha²; not squared 0.000316, 0.001, 0.00316 Ha | lowest-scored policy only; a level means "low / middle / high", the values differ by scorer |
| ε1 (Ha) | 1e-4, 1e-5, 1e-6 | both policies |
| ε2 (D_res, Ha²) | 1e-6, 1e-7, 1e-8 | both policies |

- Two sub-designs: the highest-scored policy (4 × 3 × 3 × 3 = 108 configurations) and the lowest-scored policy (324).
- Systems: N2 (10e,10o) at 1.10, 1.50, 2.50 Å (9,072 runs) and [2Fe-2S] (10e,10o) (3,024 runs). Seeds 1-5 all done, none
  failed; seeds 6-7 run 2026-11-21 00:16-04:39, none failed.
- Seven replicates per configuration (five run 2026-11-20, two added 2026-11-21). A replicate is a seed, and a system's seven
  seeds are the same in every configuration:
  **the seed is the independent unit, and every comparison is paired by seed.**
- Outcomes of a run: error after the orbital rotation (Ha) and before it; shots used; rounds run; diagonalized dimension
  (determinants); sectors admitted; stop reason; wall time. sqdlab loads them (`shots_used`, `rounds_used`, `stop_reason`,
  the error and dimension columns of the run table); the per-round tables hold E0 and the shots of every round.
- Also on disk, one setting varied at a time: the first runs (19 arms; 10 orbitals 5 replicates, 380 runs, the seeds of the grid's replicates 1-5; N2 (10e,14o)
  1 replicate, 57 runs), `…/first_runs_of_the_new_loop/`. They hold the only runs with the admission scorer varied (arm D1
  against A2) and with no score floor (A7, A8), and the only runs at 14 orbitals.
- References, read not rerun: the stored fixed-N headline (R = 5; the grid studies declare it as their benchmark curve) and HCI.

## 2. The decisions

"Better" always means one of three things, each a number where lower is better (section 3): **better for the energy**
(the error for the shots spent), **better for the dimension** (the error for the determinants diagonalized), or lower raw
cost (shots, rounds, wall time). A decision gets a verdict on each criterion that applies; they can differ.

| # | decision | options | read from |
|---|---|---|---|
| D1 | Which allocation scorer | exact PT / residual norm / residual norm not squared | grid, both policies |
| D2 | Which sector admission scorer | D_res / its square root at the matching threshold | first runs, D1 against A2 (20 cells at 10 orbitals, 3 at 14): are the sampled determinants identical? If they are, the two are one rule and the choice is the owner's on other grounds; say so |
| D3 | Which shot policy | highest-scored state gets b / lowest-scored funded state gets b | grid; the lowest-scored policy at each floor level separately, so both sides have 108 configurations |
| D4 | Which b, for the policy chosen in D3 and for the other | the four levels of each policy | grid |
| D5 | Which score floor (lowest-scored policy) | low / middle / high; and none | grid; "none" from first-run arms A7, A8 against A4, A5 |
| D6 | Which ε1 | 1e-4 / 1e-5 / 1e-6 Ha | grid |
| D7 | Which ε2 | 1e-6 / 1e-7 / 1e-8 Ha² | grid |
| D8 | Which configuration for a target error | every configuration; targets 1.6 mHa, 0.1 mHa, 0.01 mHa | grid |
| D9 | Is the new loop better than the stored fixed-N loop (R = 5) | the grid's best configurations / the stored headline | grid against the reference curve |
| D10 | Do the 10-orbital verdicts hold at 14 orbitals | — | first runs at N2 (10e,14o): the direction of each one-setting comparison (one replicate: no test) |

D1 to D7 are also asked jointly where two settings interact (section 4): a verdict that holds only for part of the other
settings is reported as such ("exact PT better with the highest-scored policy, not separated with the lowest-scored").

## 3. How a decision is read from the data

**3.1 The three criteria (each: lower is better).**
- *Energy for the shots.* error after rotation / error of the stored fixed-N headline at the same number of shots (its
  curve interpolated in log-log between its stored budgets; a run outside them is not scored on this criterion and is
  counted). Below 1: the run is more accurate than the fixed-N loop for the same shots.
- *Energy for the dimension.* error after rotation / error of HCI at the same dimension (interpolated likewise). Second
  line: the same against the stored fixed-N headline at the same dimension.
- *Raw outcomes.* error after rotation, shots used, dimension, rounds run, wall time, each on its own.

**3.2 The comparison.** Option A against option B of a decision: matched pairs = the same seed and the same level of every
other factor. Per seed k, d_k = the mean over the matched combinations of log(criterion with A) − log(criterion with B).
Effect = exp(mean of d_k), written "A / B". 95 % interval: Student t on the d_k (grid: 7 seeds, 6 degrees of freedom;
first runs: 5 seeds, 4). An exact two-sided sign-flip p-value over the seeds, with its floor beside it (2/128 = 0.0156 with
7 seeds; 2/32 = 0.0625 with the first runs' 5, where one system cannot go below 0.05), Benjamini-Hochberg within a decision (`sqdlab.stats.bh_adjust`). Counts over the matched pairs: A lower /
equal / higher (ties are their own count; the `win_rate` of `stats.paired_effect` counts them as losses: do not reuse it,
do not change it). Per system and geometry first; N2 pooled over its three geometries (21 seeds) as a second, labelled
line. A criterion value that is not positive is not dropped: the run is listed and the cell reported as not computable.
- D3 compares policies that share no b: each policy's b levels trace a curve of error against shots used (and against
  dimension) for fixed other settings; the comparison is made on the two criteria of 3.1, which already put every run on a
  common scale, over all b of each policy and, separately, at each policy's best b by the across-seed median.
- D8 and D9 are not pairs of options: section 3.4.

**3.3 The verdict, per decision, criterion, system and geometry.**
- "A better": the interval of A / B lies below 1. "B better": above 1. "Not separated": it contains 1.
- Beside it, always, the size A / B and whether it is inside 0.9 to 1.11 ("within 10 %").
- Over the systems: "A better everywhere" (all four), "A better or not separated everywhere", "B …" likewise, or "depends
  on the system" with the list. No verdict is forced: seven seeds will leave some decisions not separated, and that is the
  result.
- How far a verdict depends on the other settings: the 10th, 50th and 90th percentile of A / B over the matched
  combinations (each combination's own geometric mean over the seeds), and the split by the interacting factor where
  section 4 names one.

**3.4 D8 and D9.**
- D8: per target, system and geometry, the configurations in which every seed but one (at least 6 of the 7) reaches the
  target after rotation (7 of 7 marked); among them the five with the fewest median shots used and the five with the smallest median
  dimension, with their levels, shots, dimension and rounds; then the configurations that are in that set for every system
  and geometry. Verdict: the cheapest configuration that serves every system, by shots and by dimension, or "none serves
  all".
- D9: per system and geometry, the configurations on the front (no other configuration has both fewer median shots and a
  lower geometric-mean error) with their "energy for the shots"; the same front against dimension with "energy for the
  dimension". Verdict: the share of the front below 1, and the smallest value, with the seeds' interval.

**3.5 From the verdicts to a pick: the owner's rule (2026-11-20, declared before any effect of the grid was looked at).**
Owner: "For 'not separated' in terms of energy, I want the cheapest one (both in terms of classical cost and in terms of
quantum cost, i.e., measurements). For 'not separated' in terms of cost and also energy, I want to go with the one that
requires introducing the fewest new formalism to my story."
1. The energy separates the options: the better one (implied by the rule).
2. The energy does not separate them: the cheapest, in quantum cost (shots used) and in classical cost (wall time), each
   read by the verdict rule of 3.3. (Owner, 2026-11-21, after the results page showed the measured wall time depends on the run order:
   the classical cost is the wall time with every state rebuild charged, results page section 1a.)
3. Neither the energy nor the cost separates them: the option that adds the least new formalism to the draft (table below).

The results page gives the pick beside every verdict, with the step that made it; the owner confirms it there. Nothing is set
in the code. Wall time (`t_end_to_end`) was measured with 5 grid processes and 3 N2 (10e,14o) processes on the laptop at once,
in a load that changed as runs finished; the memory guard never paused a run (it writes `memory_guard.log` only on a pause,
and there is none).

The owner's answers to the four questions the rule leaves open (2026-11-20, before the numbers):
- **Energy (step 1): both criteria must agree.** The energy separates A from B when one of "energy for the shots" and
  "energy for the dimension" separates them and the other does not point the other way. Opposite directions count as not
  separated: go to step 2.
- **Cost (step 2): a conflict is a tie.** A is cheaper when it is cheaper on one of shots used and wall time and not dearer
  on the other. Opposite directions count as not separated: go to step 3.
- **The levels of one setting (step 3 cannot choose): the least work.** The largest ε1, the largest ε2, the smallest b,
  the highest floor.
- **Systems: a pick per system and geometry.** The rule runs separately for N2 at 1.10, 1.50 and 2.50 Å and for [2Fe-2S];
  the page lists the four picks and makes no pooled pick.

More than two options (D1, D3 with its b, D4, D5, D6, D7): the rule is applied to every pair, and the pick is the option the
rule prefers to every other one. If no option is preferred to every other one, the page says so and lists the pairwise
picks. In D1, exact PT and the residual norm are both in the draft; if step 3 is reached between those two, the page says
so, and the owner chooses.

What each option adds to the draft (`docs/newest_manuscrip.tex`, Methods and Implementation Details, as of 2026-11-20):

| decision | option | in the draft? |
|---|---|---|
| D1 | exact PT | yes, Eq. `implementation-unweighted-pt` (the main score); it needs the denominator cutoff ε_den and, under spin targeting, the caveat of bug ledger O-22 |
| D1 | residual norm | yes, Eq. `shot-residual` ("a denominator-free alternative"); no cutoff |
| D1 | residual norm not squared | no: its square root, one line (the draft already derives the descent rate −2√R for sectors) |
| D2 | D_res | yes, Eq. `sector-residual` and its restriction to the sampling support |
| D2 | √D_res | no: one line, the same descent rate |
| D3 | highest-scored state gets b | no: it replaces Algorithm 1's N/R shots per round; one parameter, b |
| D3 | lowest-scored funded state gets b | no: one parameter, b, and in the grid always a score floor (D5), whose value differs by scorer |
| D5 | no floor | nothing new |
| D5 | a floor | one parameter in the allocation score's unit |
| D4, D6, D7 | the levels of one setting | the same formalism at every level |
| D6 | ε1 | new at every level: it replaces R. The draft names the admission threshold ε1; the code and this plan call it ε2 |

**3.6 The points the rules above leave open, as the analysis reads them (analysis session, 2026-11-21 01:10, before any effect of
seeds 1-7 was read; the owner may overturn any of them on the results page).**
- *[2Fe-2S], two HCI curves* (owner, 2026-11-20: "both HCI curves"): "energy for the dimension" is read against each, as two criteria.
  In step 1 of 3.5 each counts like the energy for the shots: the energy separates two options when one of the three separates them and
  none points the other way. N2 has only the HF-seeded curve.
- *D3 over every b*: every b of one policy against every b of the other, at the same seed, scorer, ε1 and ε2 (per seed, d = the mean
  over these pairs of the log ratio), on the reference scales only: the shots used and the wall time over every b compare the two b
  grids, not the policies. *D3 at the best b*: per system and combination of scorer, ε1 and ε2, each policy at the b with the lowest
  median over the seeds of the criterion; the shots used and the wall time at the b of the energy for the shots. The pick of 3.5 (which
  needs the cost) is read at the best b only. Step 3 between the policies: the highest-scored one (b only) before the lowest-scored one
  (b and a floor), as the table above says.
- *D8, the cheapest configuration that serves every system*: by the geometric mean over the four systems of its median shots used (and,
  separately, of its median dimension), each system counted once.
- *D9, "the share of the front below 1"*: two shares are given, of the front's configurations whose geometric mean over the seeds lies
  below 1 and of those whose 95 % interval does; the smallest value with its interval and configuration.
- *Ties in a verdict over the systems*: a system whose comparison is not computable or has no pair scored is listed with that word and
  makes the verdict "depends on the system".
- *Figures* (owner, 2026-11-20, after the D6 draft: absolute scales, geometric means only, no seed lines): figure family 1 of section 5 is
  error against shots used and against dimension, a curve per level through b; D4 (b) reads the D3 figure's curves; no figure of
  relative ratios with seed lines is made. The benchmark and diagnostics figures are not drawn for any study of these runs (first runs
  included): they hold only the stored references.

## 4. Supporting measures (they explain verdicts; they are not verdicts)

- **Which factor moves an outcome most.** Per outcome (log10), sub-design, system and geometry: least squares with the seed
  as a block, every main effect and every two-factor interaction; the share of the total sum of squares of each term, of
  the seed and of the rest. The design is balanced, so the shares do not depend on the order of the terms: check the
  balance and say so if a cell is missing. No p-values from it. It tells which decisions matter and which interactions to
  split a verdict by.
- **Two settings at a time.** The criteria of 3.1 for (policy and b, scorer), (scorer, floor), (b, floor), (b, ε1),
  (ε1, ε2), over the other factors.
- **Rounds and endings.** Rounds run and stop reasons by policy and ε1 (and ε2 where it changes them); the share of runs
  ended by `no_score_left`; wall time by ε2.

## 5. Figures and the results page

One figure family per decision; the owner's figure rules hold (lean; one figure per system family; a crowded figure split
by a natural factor; terms defined in the box or caption; units on every axis; reference lines labelled on the line; exact
replicate counts in the box and the caption; `font_scale` 1.4; the palettes of `sqdlab.plots`). The box of a figure of
these runs never states N or R: it states that a run ends when a round lowers the energy by less than ε1 and that the
shots used are an outcome.

1. D1, D5, D6, D7 (and D4 within a policy): growing out of the `paired` decision figure of the first runs. Rows = system
   and geometry; panels = energy for the shots, energy for the dimension, shots used; x = the options; y = option /
   reference option; the spread over the matched combinations (10th to 90th percentile), the seeds as thin lines, the
   effect with its interval thick.
2. D3, D4, D9: error against shots used, a panel per system and geometry, a point per configuration, colour by policy and
   b, marker by scorer, the front drawn, the stored fixed-N headline as a labelled line, chemical accuracy; the same
   against dimension with HCI.
3. Supporting: variance shares as stacked bars; the two-setting tables as small heat maps; rounds run by ε1 and policy.

The results page, `docs/unsolved/2026-11-20_decisions_from_the_factorial_grid_of_the_new_loop.md`: a first table with one
row per decision and criterion and its verdict over the systems; then one section per decision: the verdict line, the
table of effects per system and geometry (size, interval, counts, p with its floor), the figure, what it depends on, and
what seven seeds leave open. Beside every verdict, the pick by the rule of 3.5 and the step that made it. The owner makes the
final choices from that page; nothing is set in the code.

Draft figure 1 and its table for D6 (ε1) on N2 first and show them to the owner before making the others.

## 6. Infrastructure

- **Factors and decisions in the study file.** `[[rounds_decided_during_the_run.factor]]`: name, the run column, label, unit,
  the levels in order, the reference level; `[[rounds_decided_during_the_run.design]]`: a sub-design = an experiment and the
  factors that vary in it; the floor declared as low / middle / high with its values per scorer. The arms and decisions of
  the first-runs studies keep working unchanged.
- **`sqdlab/rounds_decided_during_the_run.py`** gets the measures as plain functions of the run table: the criteria of 3.1,
  the matched pairs and effects of 3.2, the verdicts of 3.3, the tables of 3.4, the variance shares. Figures beside the two
  existing figure functions in `sqdlab/figures.py`, tables in `sqdlab/tables.py`, CSVs only for what a figure or table reads
  and cannot be derived from another CSV. Reuse `stats.geometric_summary`, `stats.bh_adjust`, the statsmodels least squares
  as `ablate.fit_ols` uses it, `analysis.matched_units` if it fits, and the existing reference curves
  (`role_curves(…, 'headline')`, the `hci` table).
- **A run that ends by a threshold is never dropped for its shots.** `analysis.prepare` keeps `shots >= study.min_shots`, and
  these runs are placed at their cell's median shots used: nine N2 cells at 1.10 Å (median 798 to 986 shots; 45 runs) are
  missing from the grid report for that reason alone. `min_shots` is a rule for runs with a given N.
- **No figure of a study of these runs shows only fixed-N runs.** Today the headline figures and the `rounds3` / `rounds5`
  diagnostics of the grid report come from the reference experiments. The references appear inside the new figures; the
  figures that hold nothing else are not made for these studies.
- The 141 "Locator attempting to generate 1365 ticks" warnings of the grid report: find the figure that draws one tick per
  cell; do not make it for these studies, or give it a readable form.

## 7. Checks

- A synthetic factorial with planted effects and seeds: 3.2 returns the planted ratios and 3.3 the planted verdicts
  (better, not separated, depends on the system); a combination missing at one level is left out of the pairs and counted;
  ties are counted as ties; a non-positive value is reported, not dropped.
- One effect of one decision on one system recomputed from the records by a short independent script.
- D2's identity recomputed from the sampled-determinant files, not from energies.
- The first-runs reports regenerated: their CSVs differ only where this plan says so.
- The test suite fails only where it failed before; the neutrality rerun prints "11 of 11" if `main.py` or the sampler is
  touched (they should not be).
- Every table states the number of seeds and the smallest p-value its test can give.

## 8. Steps

| step | content | to the owner |
|---|---|---|
| 0 | start conditions (handoff) | — |
| 1 | factors in the two grid study files, the run table, the criteria, the matched pairs, effects and verdicts, with the tests of section 7 | D6 (ε1) on N2: its table, verdict and draft figure |
| 2 | every other decision; the supporting measures; `min_shots`; no reference-only figures | — |
| 3 | the two grid reports; the first-runs reports regenerated and compared | — |
| 4 | the results page of section 5 | the page |

## 9. Not in this plan

New runs; a grid at 14 orbitals; any change of the method or of `main.py`; setting defaults or a headline in the code (the
owner does that after reading the page).
