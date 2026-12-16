# Review of the final verdicts of the new loop, reviewer 1 (Opus 5.5), 2026-11-23

**This was a serial single-agent review, not the full `/hostile-review`.** One agent worked through the four hostile-review reviewer briefs
(`~/.claude/skills/hostile-review/references/reviewers.md`: 1 correctness and interfaces, 2 design and simplification, 3 numerical and
statistical validity, 4 execution and reproducibility) and the chemistry checks (`~/.claude/skills/quantum-chemistry-review/references/checks.md`)
one after another, under the common reviewer contract. No subagents, workflows or skills were started. Read-only: nothing in the repository
changed except this file. Scratch outputs (scripts, test runs, caches):
`/private/tmp/claude-501/-Users-rodrigo-Desktop-my-repos-seniority-sqd/f5d32297-a4e9-4748-a6a8-4ef1118772c3/scratchpad/review_opus/`.

Status: written as it went, 03:46 to 04:22; complete for the scope in "Coverage". The verdict page's section 5 was not filled or
judged. Briefs covered: 1 (correctness: the page's scripts and `sqdlab/rounds_decided_during_the_run.py`; the other sqdlab diffs only where
the page depends on them), 3 (statistics) and the chemistry checks in full; 2 (design) and 4 (execution, reproducibility) briefly. Not
finished: the line-by-line review of the presentation diffs (`sqdlab/tables.py`, most of `figures.py`, `config.py`, `registry.py`, `layout.py`,
`plots.py`, `report.py`, `sweep.py`, `store.py`, `columns.py`) and the `studies/` diffs other than the grid studies' factor declarations.

## Summary for the owner

- **Shot policy (the first thing the investigation is for).** N2: the evidence supports the highest-scored policy (3 to 69 times fewer
  shots at every geometry, δ and floor; at step 2 against the low and middle floors, at step 3 against the high floor, where the
  lowest-scored policy is 0.71-0.88 of the wall time; not threatened by the grid's edges, checked from the records, not rerun), at b = 100
  to 1e5, rising as δ falls (1e3, 1e4, 1e5 for 1.6, 0.5, 0.16 mHa at 1.10 and 1.50 Å). The scorer is not separated by the wanted-error view
  (the cheapest settings alternate between exact PT and the residual norm); the grid page's D1 picks stand, the 14o comparison is pending. [2Fe-2S]: the page's
  "lowest-scored at 1.6 and 0.5 mHa" does not hold: it rests on the highest-scored policy's cheapest setting being the grid's smallest b and
  largest ε1; one level past each edge (run here, 7 seeds, exact reproduction of the grid runs first) gives highest-scored at 1.6 mHa (b = 10,
  ε1 = 1e-3: 345 against 877 shots) and a tie at 0.5 mHa. So the evidence points to one policy, the highest-scored one, for both systems,
  with its [2Fe-2S] optimum still on an edge (R1-1). The page's mechanism for the split is refuted by the test the page itself proposes
  (R1-10).
- **ε1, ε2 and b against a wanted error δ (the second thing).** No rule gives a setting whose error is at most δ, in sample or out of sample:
  the declared tests check parts of the error (the stop, the admission floor, a coverage model), the b rule gives no b, and b sets most of
  the N2 error (R1-2). In sample the page's ε1 setting leaves more than δ1 in 2-3 of 7 seeds even one level below it; the ε2 rule holds on
  [2Fe-2S] for the highest-scored policy (c ≈ 75-96 Ha⁻¹) and is empty on N2; the 10o b-for-δ pattern shifts by a decade at 14 orbitals (one
  seed, a direction). In sample: the ε1 rule does not bound its part (above); the ε2 rule's [2Fe-2S] part is consistent at the grid level
  below its setting (E_out 0.096 mHa at 1e-6 Ha² against δ2 = 0.16 mHa) and says nothing on N2; b has no rule. Out of sample: not judged
  here (the run session's 14o tests; ε2 has no out-of-sample level by design); two of the ε1 test's 30 values are missing and counted as
  passes (R1-4).
- **The owner's doubt about ε1 prefixes:** the claim holds (code, algorithm, 12,096 grid pairs and 52 14o pairs, exact); it is ε2 that
  changes what each round admits, and no figure or table joins ε2 levels as one run.
- Findings: 17. 3 High (R1-1, R1-10, R1-2), 8 Medium (R1-3 Medium-High; R1-4, R1-5, R1-6, R1-11, R1-12, R1-13, R1-14), 6 Low (R1-7, R1-8,
  R1-9, R1-15, R1-16, R1-17).
- Explanation tests (table "Verdict · why · test · result", 20 rows): 14 rows backed by a test run here, 4 by the records only, 1 derived,
  1 not reviewed (the 14o scorer). Outcome of the why: 8 supported, 6 refuted, 5 split by system or policy, 1 not reviewed. Proposed, not
  run: the 14o b = 1e3 / 1e5 runs, the a-priori Δ, a converged rotation for every near miss, the full [2Fe-2S] edge extension.

## Files read, with the time read (local, 2026-11-23)

| file | mtime | read at |
|---|---|---|
| `docs/unsolved/2026-11-22_final_verdicts_of_the_new_loop.md` | 11-23 02:53 | 03:46 |
| `docs/unsolved/plan_2026-11-22_rules_for_b_epsilon_1_and_epsilon_2.md` | 11-22 15:13 | 03:47 |
| `docs/unsolved/2026-11-20_decisions_from_the_factorial_grid_of_the_new_loop.md` (sections 1-6) | 11-21 17:35 | 03:48 |
| `docs/handoff_2026-11-18_number_of_rounds_from_the_energy_lowering_per_round.md` (algorithm block) | | 03:49 |
| `adaptive_round_policies.py`, `main.py` 655-720, 850-900, `utils_sample_reallocation_optimized.py` 600-760 | | 03:49 |
| `sqdlab/rounds_decided_during_the_run.py` (untracked; 11-22 14:58) | 11-22 14:58 | 03:50 |
| `experiments/.../final_verdicts_2026-11-22/{readout_final_verdicts,rules_for_b_epsilon_1_and_epsilon_2,shot_policy_at_a_wanted_error}.py` and `shot_policy_at_a_wanted_error.md` | 11-22 15:40 / 15:41 / 11-23 02:52 | 03:50-03:52 |
| `experiments/.../n2_14o_more_seeds_2026-11-22/README.md`, `run.log`, the three 14o `sweep_manifest.jsonl` | 11-23 03:55 (run.log) | 03:51, 03:57 |
| `sqdlab/figures.py` 1940-2010, 2046-2140, 2160-2300 | 11-22 15:00 | 03:53 |
| `experiments/.../final_verdicts_2026-11-22/why_configurations_miss_chemical_accuracy.{py,md}` | 11-22 15:33 / 15:38 | 03:59 |
| `git diff` of `sqdlab/analysis.py`, `load.py`, `rounds.py`, `stats.py`; `sqdlab/rounds_decided_during_the_run.py` 520-810 | | 04:04-04:10 |
| `readout_final_verdicts.py` again (changed by the verdict session at 04:03) and the structure only of `readout_final_verdicts_with_14o.md`, `rules_for_b_epsilon_1_and_epsilon_2_test_14o.md` (04:02-04:03) | 11-23 04:03 | 04:04 |
| the grid reports' CSVs (`factorial_runs`, `round_metrics`, `round_runs`, `round_run_links`, `hci`, `cells`) and the 14o `round_runs`, `round_metrics` | 11-23 03:55 (14o) | 03:54-04:20 |

## Findings (ranked by consequence)

IDs are in the order found. By consequence: **High** R1-1, R1-10, R1-2; **Medium** R1-3, R1-11, R1-4, R1-6, R1-5, R1-14, R1-13, R1-12;
**Low** R1-7, R1-8, R1-15, R1-16, R1-9, R1-17.

### R1-1 (High; defect of the analysis, new). The [2Fe-2S] shot-policy pick at δ = 1.6 and 0.5 mHa sits on the grid's edge, and one level past it reverses it or ties it

- **Where.** Page section 6.1, table rows [2Fe-2S] δ = 1.6 and 0.5 ("lowest-scored (2): 0.32 / 1, 0.22 / 0.89, 0.34 / 0.45, ..."), the
  section 6 table ("the lowest-scored on [2Fe-2S] at 1.6 and 0.5 mHa (0.22 to 0.62 of the shots)"), and
  `shot_policy_at_a_wanted_error.md`: the highest-scored policy's cheapest configuration is `residual_norm_noamp, b = 100, ε1 = 1e-4 Ha,
  ε2 = 1e-6 Ha²`, i.e. **the smallest b and the largest ε1 the grid has for that policy**, and 108 of its 108 configurations reach both δ (106
  of 108 even reach 0.16 mHa). A minimum taken at the edge of the searched range is not a minimum.
- **Test run (T1, scratch `fe2s2_small_b/`).** The same setting at b = 10 and 30, the grid's 7 seeds, the grid's exact command line
  (reproduction check: b = 100 gives the stored shots and errors of all 7 grid runs exactly, e.g. replicate 1: 5,536 shots, 0.129 mHa after
  rotation). Results (7 of 7 seeds each):

  | highest-scored, residual norm, ε1 = 1e-4, ε2 = 1e-6 | worst error after rotation (mHa) | gm (mHa) | median shots | wall time, sampling + processing, measured (s) |
  |---|---|---|---|---|
  | b = 10 (not in the grid) | 0.465 | 0.296 | 1,181 | about 32 |
  | b = 30 (not in the grid) | 0.236 | 0.211 | 2,024 | about 31 |
  | b = 100 (grid's cheapest) | 0.171 | 0.143 | 5,508 | about 34 (grid record, charged: 37 to 43) |

  Against the page's lowest-scored cheapest configurations (1.19e3 shots middle floor, 1.74e3 low, 1.86e3 / 3.41e3 high at δ = 1.6 / 0.5),
  b = 10 gives the shot ratios lowest / highest = 1.01 (middle), 1.47 (low), 1.58 and 2.9 (high), with the wall time within about 10 % except
  against the high floor (0.47 and 0.71). By the page's own step-2/step-3 procedure all six [2Fe-2S] cells at 1.6 and 0.5 mHa become
  "highest-scored (2)" (low floor) or "tie at 2; highest-scored (3)" (middle and high floors). **Refutes** the [2Fe-2S] half of the
  section 6.1 verdict. Caveat: my wall times are measured, not charged, on a machine shared with one other process; the shot ratios decide
  these cells and do not depend on that.
- **Test run (T1b, scratch `fe2s2_eps1_1e-3/`): the other edge, ε1 = 1e-3 Ha, for both policies' cheapest settings.** Reproduction check:
  the lowest-scored cheapest grid setting (residual norm not squared, middle floor 1e-3, b = 1, ε1 = 1e-4, ε2 = 1e-7) gives the stored
  median 1,189 shots and worst seed 0.423 mHa. Medians over the 7 seeds; time = sampling + processing, measured, replicates 2-7:

  | setting | worst error after rotation (mHa) | median shots | time (s) | reaches 1.6 / 0.5 mHa in 7 of 7 |
  |---|---|---|---|---|
  | highest-scored, residual norm, ε2 1e-6, b = 3, ε1 = 1e-4 | 2.49 | 284 | 15 | no / no |
  | highest-scored, b = 3, ε1 = 1e-3 | 2.46 | 90 | 11 | no / no |
  | highest-scored, b = 10, ε1 = 1e-4 | 0.465 | 1,181 | 29-34 | yes / yes |
  | highest-scored, b = 10, ε1 = 1e-3 | 1.19 | 345 | 13 | yes / no |
  | lowest-scored, middle floor, b = 1, ε1 = 1e-4 (grid) | 0.423 | 1,189 | 32 (grid charged 35.6) | yes / yes |
  | lowest-scored, middle floor, b = 1, ε1 = 1e-3 | 0.684 | 877 | 23 | yes / no |

  With one level added at each edge: at **δ = 1.6 mHa** the highest-scored policy needs 345 shots and 13 s against 877 shots and 23 s
  (lowest / highest = 2.5 in shots, 1.8 in time): **highest-scored at step 2**. At **δ = 0.5 mHa** 1,181 against 1,189 shots and about the
  same time: **a tie at step 2** (step 3 to the highest-scored policy by the page's convention). The new cheapest highest-scored setting
  (b = 10, ε1 = 1e-3) is again on an edge (ε1), so even this is not the optimum.
- **Failure scenario.** The owner reads section 6 as "per system: highest-scored on N2, lowest-scored on [2Fe-2S]" and adopts two
  policies, when the [2Fe-2S] evidence favours the highest-scored policy or ties once the grid is extended by one level.
- **Fix / next check.** In section 6.1 flag every cell whose cheapest configuration lies on a grid edge (b, ε1 or ε2 at an end level) and
  call no pick there; or extend the [2Fe-2S] grid (highest-scored b = 3, 10, 30; ε1 = 1e-3 for both; every scorer and ε2; 7 seeds: under an
  hour here). N2 is unlikely to flip: its margins are 3 to 69 in shots, its highest-scored cheapest settings are on the edge only in the
  direction that would lower them further (b = 100, ε1 = 1e-4 at 2.50 Å), and one ε1 level cut the lowest-scored policy's shots by 26 % on
  [2Fe-2S]. Not run on N2.

### R1-2 (High; scientific gap, pre-existing in the plan). The rules for ε1, ε2 and b do not give a setting with error at most δ, in sample or out of sample; the page does not say so

- **What the owner asked** (handoff, "What the verdicts are for", 2): given δ, does each rule give a setting whose error is at most δ? The
  plan's three tests are not that test: the ε1 test counts L / (κ ε1) against T (a part of the error, before rotation, truncated at the run at
  1e-6 Ha); the ε2 test checks that a predicted floor stays below the run's own error (it fails only if the floor is too *high*); the b test
  checks a coverage model. None measures the error of a run set by the rules against δ, and the b rule gives no b at all (page section 4: "As a
  rule for b ... Open").
- **The total error is not split as the rules assume.** Section 3 attributes the misses to the shots (cause 3) and the stop (cause 1);
  section 5 of the grid page has b explaining 92-96 % of the N2 error. The rules cover the stop (ε1) and the admission (ε2) but not the term
  that dominates, so "ε1 = δ1 / κ, ε2 = δ2 / c" with δ1 + δ2 < δ does not bound the error.
- **In-sample check (`analysis/eps1_in_sample.py`).** At the 14o setting on the 10o grid, the page's setting for δ1 = 0.16 mHa is
  ε1 = δ1 / κ = 3.3e-5, 2.2e-5, 3.5e-5 Ha (N2 1.10, 1.50, 2.50 Å). Even at the smaller grid level 1e-5 Ha the lowering still to come exceeds
  0.16 mHa in 2 of 7, 2 of 7 and 3 of 7 seeds (L per seed at 1.10 Å: 0.013 to 0.194 mHa). The formula uses κ, a geometric mean (about a
  median), not the declared tolerance: ε1 = δ1 / (κ T) = 9.7e-6, 9.2e-6, 7.1e-6 Ha would be the bound the plan's T implies. The page's
  "Setting from the rule" line drops T.
- **[2Fe-2S]: L does not depend on ε1.** The per-seed L at ε1 = 1e-4 and at 1e-5 are the same values (0 to 0.002 mHa): both stop at the same
  round. "L / ε1 = 0.008 to 0.08" is therefore 1/ε1 times a constant, and κ is not a property of [2Fe-2S] runs.
- **Failure scenario.** The owner sets ε1 = 2e-5 Ha and ε2 = 2e-6 Ha² for δ = 0.32 mHa from section 4 and keeps the grid's b pick
  (b = 100, D4): the N2 errors are then 4.8, 4.3 and 1.4 mHa (geometric means at ε1 = 1e-6, highest-scored), because b sets most of the error.
- **Fix.** Say plainly in section 4 that the rules bound two parts of the error, before rotation, at a central value, and that no rule gives
  an error at most δ; the closest thing the page has is the post-hoc b pattern of section 6.1 (cheapest b that reaches δ in 7 of 7 seeds),
  which needs its own declared test (proposal in the table below).

### R1-3 (Medium-High; the "why" of the misses, new evidence). Cause 3 and cause 4 can be separated from the records, and for the lowest-scored policy at N2 1.50 and 2.50 Å the missing weight is not a shots problem

- **Where.** Page section 3: "Cause 3, the shots, everywhere"; "Cause 4 ... cannot be separated from cause 3 with these records"; section
  6.1's "why" (the lowest-scored policy's shots "land on states already exhausted").
- **Test T3 (`analysis/cause3_vs_model.py`, up to 40 missing runs per class).** Under the page's own sampling model (each funded state draws
  the exact ground state restricted to its sector, section 4), the exact weight its funded sectors leave unseen after their recorded shots
  is Σ w_sector · m_S(p_sector). The final subspace also holds spin-completed and enriched determinants, so if the model held, the measured
  missing funded weight (the page's column) would be at most this prediction.

  | class (missing runs) | measured missing funded weight (median) | model's unseen weight (median) | measured / model (median) | runs with measured > model |
  |---|---|---|---|---|
  | N2 1.10, highest-scored b = 100 / 1e3 | 0.0018 / 0.0007 | 0.0039 / 0.0011 | 0.41 / 0.70 | 0 % / 0 % |
  | N2 1.50, highest-scored b = 100 / 1e3 | 0.0032 / 0.0009 | 0.0066 / 0.0017 | 0.44 / 0.55 | 0 % / 0 % |
  | N2 2.50, highest-scored b = 100 | 0.0009 | 0.019 | 0.05 | 0 % |
  | N2 1.10, lowest-scored b = 1 / 10 / 100 | 0.0010 / 0.0012 / 0.0006 | 0.0012 / 0.0013 / 0.0007 | 0.80 / 1.03 / 0.84 | 15 / 62 / 33 % |
  | N2 1.50, lowest-scored b = 1 / 10 / 100 | 0.018 / 0.0012 / 0.0012 | 0.0009 / 0.0008 / 0.00002 | 20 / 2.1 / 68 | 100 / 70 / 100 % |
  | N2 2.50, lowest-scored b = 1 / 10 | 0.21 / 0.020 | 0.0013 / 0.0007 | 165 / 28 | 100 / 100 % |
  | [2Fe-2S], lowest-scored b = 1 | 0.0053 | 0.91 | 0.006 | 0 % |

  **Supports** cause 3 for the highest-scored policy (the weight it misses is within what its shots leave unseen) and for [2Fe-2S] b = 1.
  **Refutes** cause 3 for the lowest-scored policy at N2 1.50 and 2.50 Å: their shots should have seen 20 to 165 times more of the exact
  weight than they did, so the sampled states give those determinants far less than the exact probability (cause 4, or a state far from the
  exact one restricted to its sector). More shots to the same states would not find it quickly. The "next larger b rescues" column does not
  separate the two: a larger b also changes ψ₀ in every round and so the rebuilt states.
- **Failure scenario.** The page's explanation of why the lowest-scored policy loses on N2 (shots on exhausted states, which more or
  better-placed shots would fix) is taken as the mechanism, and a fix of the allocation is tried, when the records point at the states.
- **Fix.** Replace "cannot be separated" with this comparison; keep the classes apart in the "why".

### R1-4 (Medium; defect in the declared 14o test code, exposed by the stopped seed). The ε1 test counts two missing values as measured and as passes

- **Where.** `rules_for_b_epsilon_1_and_epsilon_2.py`, `test_14o`, lines 266-282: `L = run["E0_stop"] - smallest.get((system, seed), np.nan)`;
  `exceed = int((new["L / (kappa eps1)"] > new["T"]).sum())`; the warning fires only if `len(new) != 30`; the table's `values` uses `size`.
- **Reachable now.** B2 (ε1 = 1e-6 Ha) has no replicate 6 at 2.50 Å (`round_runs`: replicates 1-5), while A2 and B1 have 1-6. So two of the
  30 rows (A2 and B1, 2.50 Å, replicate 6) have L = NaN; `NaN > T` is False; `len(new)` is 30, so no warning. The read-out written at 04:02
  (`rules_for_b_epsilon_1_and_epsilon_2_test_14o.md`) says "Replicates 2-6: 30 values" and lists 5 values per level at 2.50 Å. (I did not
  read or report the verdict.)
- **Consequence.** The declared rule "fails if more than 6 of the 30 values exceed T" is applied to 28 measured values plus 2 unmeasured
  ones counted as passes. At a count near 6 this decides the verdict.
- **Fix.** Drop rows with L missing, report n = 28, and state how the declared threshold applies to 28 (the plan's p = 0.026 used 30). The same
  NaN-as-pass pattern is in the ε2 test (`floor above the error` is False for a missing S_out or err_before).

### R1-5 (Medium; the ε2 rule's constants). Δ_N2 rests on noise, and one of its 2.50 Å values is a floating-point artefact

- **Where.** `rules_for_b_epsilon_1_and_epsilon_2.py` lines 143-149 (`... if e_out > 0`), page section 4 (ε2 table: N2 Δ = 5.5, 0.58, 0.25 Ha).
- **Evidence.** At N2 2.50 Å, ε2 = 1e-6, the setting lowest-scored / residual norm / middle floor has E_out = 1.9e-15 Ha (the two runs agree to
  rounding), counted as positive, giving Δ = 3.7e8 Ha, one of the five values whose median is the page's 0.25 Ha (without it: 0.18 Ha). More
  broadly, the page says E_out on N2 is "zero within the seed scatter" and c "not identified", yet the 14o consistency test divides S_out by
  this Δ_N2 (the median over the settings whose noise happened to be positive). The declared test thus uses a constant the page itself calls
  unidentified. Size of what is tested: at 14 orbitals S_out is about 1.6e-4 Ha² (replicate 1, read before the declaration), so the predicted
  floor is about 0.03, 0.27 and 0.62 mHa at 1.10, 1.50, 2.50 Å; the result hinges on Δ.
- **Fix.** Treat |E_out| below a tolerance (the page's RELATIVE_TIE, or the seed scatter) as zero; report the 14o ε2 test as resting on an
  unidentified Δ_N2, whatever its count.

### R1-6 (Medium; the 14o counts, partly fixed during this review). The 14o arm counts add one-seed "beats" to six-seed ones

- **Where.** `readout_final_verdicts.py` `counts` / `per_configuration`: "beats" = every seed scored and below 1, so an arm with n = 1 and its
  one seed below 1 "beats" (sign-test p = 0.5).
- **History.** In the version I read at 03:50, `--with-14o` concatenated the 14o arm table with the 10o ones and counted them per `system`;
  the 14o study uses the same system names ("1.10", "1.50", "2.50"), so each N2 row would have mixed 19 10o and 19 14o arms. The verdict
  session changed the script at 04:03 to count the 14o arms on their own (comment in `main`). Still open: the 14o table written at 04:03
  (`readout_final_verdicts_with_14o.md`) has "seeds each 1/6" and "1/5/6", so its "beat ... k = n" cells count 15 one-seed arms with the 4
  six-seed arms.
- **Fix.** Count k = n only for n ≥ 2 (or report the 1-seed arms as directions in their own column), as the page's section 5 item 1 intends.

### R1-7 (Low; plan fidelity). κ leaves out the runs with L = 0, which the plan's wording includes

- `kappa_table` (`positive = e[e["L"] > 0]`): the plan says "the geometric mean of L / ε1 over the runs at ε1 = 1e-4 and 1e-5" (undefined with
  zeros, so some rule was needed, but none was declared). At the 14o setting 2 of 14 N2 2.50 Å runs have L = 0 (both at 1e-5); they are left
  out of κ_2.50 = 4.6 and of T_2.50 = 4.9; over every configuration 577, 351, 353 and 770 of 2,016 runs are left out, which inflates the
  "every configuration" κ. In the 14o test an L = 0 value counts as a pass (ratio 0 < T), which is consistent. State the rule on the page.

### R1-8 (Low; provenance). The declaration's precedence over the new 14o data is asserted, not recorded

- The first new 14o sample (A2, 1.10 Å, replicate 2; its round summary holds E0 for every round, which is all the ε1 test needs) ended at
  15:09 local (manifest `end` 20:09:25 UTC). The plan file was last modified at 15:13, `readout_final_verdicts.py` at 15:40 and
  `rules_for_b_epsilon_1_and_epsilon_2.py` at 15:41. The page and README say a wrapper dropped replicates 2-6 before anything was computed;
  nothing on disk shows what changed after 15:09. Not evidence of peeking; an owner question: was anything in the plan's section 2 edited
  after 15:09?

### R1-9 (Low; readout provenance). Section 3's "last round: shots / new determinants" column is not produced by the script the section cites

- The numbers are right (recomputed from `round_metrics`: e.g. N2 1.10 Å highest-scored b = 100: 130 / 4; 1.50 Å lowest-scored b = 100:
  111,716 / 7), but `why_configurations_miss_chemical_accuracy.py` and its read-out do not compute them. Add the column to the script.

### R1-10 (High; the "why" of the shot-policy verdict). The page's own proposed test of its explanation refutes it

- **Where.** Page 6.1, "Why (argued ... not shown by a record)": N2's weight is concentrated, so the lowest-scored policy's shots land on
  exhausted states; [2Fe-2S]'s is spread, so funding low-scored states covers it cheaply. "A test that could refute it: per round, the new
  determinants per shot of each policy at the same b, from `round_metrics`. The explanation predicts that the lowest-scored policy gets fewer
  per shot than the highest-scored one on N2 only; equal ratios on both systems, or the same direction on both, refute it."
- **Test run (`analysis/quick_tests.py`, V9).** New determinants per shot over rounds ≥ 2, per run, geometric mean; the two b levels the
  policies share (100, 1e3); ε1 = ε2 = 1e-6; every scorer (and floor):

  | system | b = 100: highest / lowest / ratio | b = 1e3: highest / lowest / ratio |
  |---|---|---|
  | N2 1.10 Å | 0.097 / 0.0024 / 0.025 | 0.024 / 0.0004 / 0.017 |
  | N2 1.50 Å | 0.072 / 0.0020 / 0.028 | 0.016 / 0.0004 / 0.025 |
  | N2 2.50 Å | 0.109 / 0.0033 / 0.030 | 0.031 / 0.0005 / 0.016 |
  | [2Fe-2S] | 0.229 / 0.026 / 0.112 | 0.149 / 0.0036 / 0.024 |

  The same direction on both systems: **refuted by the page's own criterion.** The lowest-scored policy finds 9 to 42 times fewer new
  determinants per shot on [2Fe-2S] too (33 to 62 on N2). What does differ on [2Fe-2S] is where each policy's cheapest configuration sits: the lowest-scored
  one at b = 1 or 10 (its own range), the highest-scored one at b = 100 (the bottom of its range), which is R1-1.
- **Consequence.** Section 6.1's per-system verdict has no supported mechanism; with R1-1 the [2Fe-2S] half has no support either.

### R1-11 (Medium; cause 5 and every "reaches δ" count). The rotation's 20-iteration cap decides near misses

- **Where.** Page section 3, cause 5: "Whether a converged rotation would lift some misses below the line cannot be read from the records."
- **Test T5 (`cause5/`, the stored processing calls of N2 grid near misses with `--rotation_max_macro 200`, outputs in scratch; E_before as stored, to the printed 1e-3 mHa).** Near misses picked as 1.6 < error after rotation ≤ 2.1 mHa, two distinct runs per geometry and policy, plus two
  N2 2.50 Å lowest-scored b = 1 runs at about 90 mHa (`cause5/picked.csv`, `analysis/cause5_read.py`). Error after rotation, 20 → 200
  macro-iterations (mHa):

  | run | 20 (stored) | 200 | converged |
  |---|---|---|---|
  | 1.10 Å highest-scored b = 1e3 (two runs) | 1.929, 1.934 | 1.516, 1.539 | no |
  | 1.50 Å highest-scored b = 1e3 (two) | 1.659, 1.660 | 1.471, 1.470 | no |
  | 2.50 Å highest-scored b = 100 (two) | 1.635, 1.636 | 1.343, 1.347 | no |
  | 1.10 Å lowest-scored b = 1 (two) | 2.047, 1.779 | 1.993, 1.777 | no, yes (96) |
  | 1.50 Å lowest-scored b = 10 (two) | 1.689, 1.689 | 1.493, 1.494 | no |
  | 2.50 Å lowest-scored b = 10 (two) | 1.653, 1.908 | 1.594, 1.889 | no |
  | 2.50 Å lowest-scored b = 1 (two) | 89.57, 89.47 | 65.11, 64.87 | yes (61, 62) |

  9 of the 12 near misses fall below 1.6 mHa; every highest-scored one does. The converged 1.10 Å run (1.78 mHa) and the 2.50 Å b = 1 runs
  (65 mHa) are true misses. **Refutes** "cannot be read from the records" (a processing-only rerun reads it) and shows the cap matters at
  the line: 0.2 to 0.4 mHa for near misses, 24 mHa for the 2.50 Å b = 1 class.
- **Scope.** In the grid, 187, 30, 69 and 9 missing runs lie within 1.6-2.0 mHa (N2 1.10, 1.50, 2.50 Å, [2Fe-2S]); 42 of the 65 N2 1.10 Å
  configurations that reach chemical accuracy in some seeds have their worst seed within 2.0 mHa, and 30 of the 102 that never reach it have
  their best seed there; all 9 [2Fe-2S] "some seeds" configurations are within 2.0 mHa. So the "every / some / no seed" counts of section 1,
  the classes of section 3 and the sets "reaching δ in 7 of 7 seeds" of section 6.1 depend on the cap. Both policies and the stored headline
  share the cap (max20), so the ratios to the headline compare like with like; the ratios to HCI (no rotation) do not.
- **Fix.** Report the counts as "with the 20-iteration rotation"; for the chemical-accuracy and wanted-error verdicts, rerun the processing
  of the runs within 0.5 mHa of each δ with a converged rotation (processing only, minutes at 10 orbitals).

### R1-12 (Medium; the "why" of "both at once: almost never"). The records do not show the trade the page names on N2

- **Where.** Page section 1: "A configuration that saves shots spends determinants, and the other way round."
- **Test (V4).** Over configurations, the Spearman correlation of log(ratio to the headline at the same shots) with log(ratio at the same
  dimension) is +0.11, +0.71, +0.54 at N2 1.10, 1.50, 2.50 Å and −0.27 on [2Fe-2S]. A trade predicts a negative correlation; N2 shows a
  positive one (part of it mechanical: both ratios share the run's error as numerator). **Refutes** the trade as the reason on N2; supports it
  weakly on [2Fe-2S]. On N2 "both" is rare because beating the headline at the same shots is rare (3, 13, 0 configurations).

### R1-13 (Medium; statistics of "beats the headline"). The k = n sign test ignores the reference's own error and the interpolation; at N2 1.10 Å the count is at the page's false-positive floor

- The headline curve has 4 points per N2 geometry (1e4 to 1e7 shots, 5 seeds each, geometric SEM factors 1.02 to 1.17) and is interpolated in
  log-log between points a decade apart. The N2 wins at the same shots have geometric means 0.77 to 0.86, which is 1.4 to 4.5 headline SEMs
  from 1 (SEM factors 1.06 to 1.11 at 1e4 to 1e6 shots), before the unquantified interpolation error. p = 1/2^7 treats the curve as exact. At 1.10 Å, 3 configurations "beat" it in all 7 seeds,
  which is the page's own expected count under the null (432 / 128 = 3.4). The page says "narrowly"; it should say "not distinguishable
  from the headline at 1.10 Å".

### R1-14 (Medium; counting). The "configurations" counted are settings, many with identical outcomes; the pooled "9 configurations" are 1 to 4 outcomes

- Of the 432 grid configurations, only 348, 320, 323 and 338 have distinct outcomes over their 7 seeds (error after rotation and shots,
  exact; N2 1.10, 1.50, 2.50 Å, [2Fe-2S]): ε1 levels that stop at the same round and ε2 levels that admit the same sectors are the same runs.
  The page's pooled verdict "9: one setting, lowest-scored policy, exact PT, b = 1e3, high floor, at all nine (ε1, ε2) pairs" is 1 distinct
  outcome at N2 1.50 and 2.50 Å (every one of the nine pairs gives the same runs: 4 rounds, the same error and shots in every seed), 4 at 1.10 Å
  and 2 on [2Fe-2S]. Every "a / b" count of sections 1 and 2 and the false-positive floor (432 / 128) count duplicates as independent.
- **Fix.** Count distinct outcomes (or say "settings"); for the floor, use the number of distinct outcomes.

### R1-15 (Low; units, chemistry). The score-floor levels equate Ha with Ha²

- `studies/fe2s2_10o_..._grid.toml` 270 (and the N2 grid): low / middle / high floor = 1e-7, 1e-6, 1e-5 for exact PT (Ha) **and** for the
  residual norm (Ha²), 3.16e-4, 1e-3, 3.16e-3 Ha for its square root. The two are the same physical floor only if the energy denominator is
  1 Ha (exact PT ≈ D_res / Δ); the page's own Δ is 0.25 to 5.5 Ha on N2 and 0.53 to 1.8 Ha on [2Fe-2S]. A comparison of scorers at "the same
  floor level" (D1 split by floor, and 6.1's "against the high floor") compares floors that differ by up to that factor. Say so where the
  floor levels are compared across scorers.

### R1-16 (Low; reference curve). The HF-seeded [2Fe-2S] HCI curve is not monotone

- `hci.csv`: 7,207 determinants 1.491 mHa, 8,493 determinants 1.555 mHa (and 2,169 → 2.164, 20,104 → 0.303 mHa). `log_log_interpolation` is
  fine with that, but a run near 8,000 determinants is scored against an HCI error that rises with dimension, and the jump from 0.88 mHa at
  16,009 to 0.30 mHa at 20,104 makes the ratio sensitive to where in that interval a run lands. The AF-seeded curve is monotone. It does not
  change the [2Fe-2S] verdict (geometric means 0.19 to 0.54; T4).

### R1-17 (Low; simplification). Three copies of the per-configuration aggregation

- `readout_final_verdicts.per_configuration`, `shot_policy_at_a_wanted_error.configurations` and `sqdlab.rounds_decided_during_the_run.configurations`
  each group the grid runs by configuration and aggregate seeds their own way (scored seeds, worst seed, medians). The 14o mixing of R1-6
  and the NaN counting of R1-4 are the kind of drift this invites. One helper in `sqdlab/rounds_decided_during_the_run.py` that returns per
  configuration n, scored n, k below 1, worst, medians, and distinct-outcome id (R1-14), used by the three, would remove two of them.

## The owner's doubt: "the ε1 levels of one setting are the same runs stopped at different rounds"

**The claim holds for ε1, as specified and as implemented; it does not hold for ε2, and no figure or table I found joins ε2 levels as one run.**

- **The algorithm.** In the owner's block (handoff of 2026-11-18, step 4) ε1 appears only in "While ΔE ≥ ε1"; ε2 appears only in "Allow
  sectors whose score G^sect is greater than ε2". So ε1 decides when the loop stops and nothing inside a round; ε2 decides what each round
  admits from round 2 on. The objection "ε must change what gets admitted at each round" is true of ε2, not of ε1.
- **The code.** `--rounds_policy_energy_lowering_threshold` reaches the loop only through `stop_reason_function` → `stop_reason_fn`
  (`main.py` 885, `adaptive_round_policies.py` `stop_reason_energy_lowering_below_threshold`), called after a round's solve
  (`utils_sample_reallocation_optimized.py` 955). Admission compares `admission_score_of(value) > sector_admission_threshold` (line 650), the
  shots come from `shots_of_round_fn` (scores, b, floor). The per-state seeds do not involve ε1. Nothing else reads ε1.
- **The records (`analysis/prefix_check.py`, independent of the page's check).** Every pair of grid runs that share system, seed, policy,
  scorer, b, floor and ε2 and differ in ε1: 9,072 of 9,072 N2 pairs and 3,024 of 3,024 [2Fe-2S] pairs have identical E0, shots, new
  determinants, cumulative determinants and admitted sectors (exact equality) in every round both ran. At 14 orbitals (A2, B1, B2, every
  replicate on disk at 04:08, across their two experiments): 52 of 52 pairs. Pairs that differ in ε2 only: on [2Fe-2S] all 3,024 first differ in
  round 2; on N2, 2,124 first differ in round 2, 6,057 in round 3, 249 in round 4, 2 in round 5, and 640 agree in every common round (no
  sector scored between the two thresholds).
- **Figures and tables.** The grey "same runs" lines of the factor figure are drawn only when the factor's column is ε1
  (`figures.py` 2261, `prefixes = factor['column'] == decided.EPSILON_1`); the figure-group curves join a seed's points only when ε1 is the only
  varying knob (`figures.py` 1977); the per-round figures hold ε2 at 1e-6 Ha² (`studies/n2_10o_..._grid.toml` 370, 377); the paired-arm figure
  names the join by `one_run_stopped_at_each_level`, which requires every other setting, ε2 included, to agree. The ε2 rule (`admission_floor`)
  pairs ε2 levels as different runs. None treats ε2 levels as one run.
- **What "the same run" does and does not mean.** The runs at the three ε1 levels are separate `main.py` calls that replay identical rounds
  (deterministic given the seed); their measured wall times differ because the rebuild cache is shared (grid page section 1a), which the
  charged wall time corrects. The last round's E0 is the run's final energy before rotation, and its cumulative determinants are the
  diagonalized dimension, in all 12,096 grid runs (no difference above 1e-9 Ha), so a prefix's stop is the state that is processed. The
  rotation is run separately on each stop, so the error after rotation of a prefix is its own number.

## Verdict · why · test · result

"Record" = the explanation is shown by a stored record; "argued" = stated after the fact without one. Tests marked "run" were run here
(scripts in the scratch `analysis/` folder, runs in `fe2s2_small_b/`, `fe2s2_eps1_1e-3/`, `cause5/`); "proposed" ones were not, with why.

| # | verdict (page section) | why (page, or mine where the page gives none) | test | result |
|---|---|---|---|---|
| 1 | Shot policy, N2: highest-scored at every geometry, δ and floor, 3 to 69 times fewer shots (6.1) | Page, argued: N2's weight is concentrated, so the lowest-scored policy's shots land on exhausted states | (a) The page's own test, run: new determinants per shot by policy at b = 100, 1e3 (R1-10). (b) T3, run: missing funded weight against the coverage model's unseen weight (R1-3). (c) Edge check (R1-1): N2 cheapest settings at grid edges only in the direction that favours the highest-scored policy | Verdict: **supported** (margins 3-69, edges do not threaten it; not run on N2). Why: **refuted** by (a) (the same direction on [2Fe-2S]); (b) says the lowest-scored N2 1.50/2.50 Å misses are the states (cause 4), not shot placement |
| 2 | Shot policy, [2Fe-2S]: lowest-scored at 1.6 and 0.5 mHa (6.1, 6) | Page, argued: [2Fe-2S]'s weight is spread (participation ratio 44), so funding low-scored states covers it cheaply | T1 and T1b, run: highest-scored b = 3, 10, 30 and ε1 = 1e-3 for both policies, 7 seeds, grid command (R1-1) | **Refuted.** One level past each edge: highest-scored at 1.6 mHa (345 against 877 shots, 13 against 23 s), a tie at 0.5 mHa. Why refuted by the page's own test (R1-10) |
| 3 | One policy for both systems: the rule gives none (6.1) | follows from 1 and 2 | as 2 | **Refuted as stated**: with 2 refuted, the evidence is "highest-scored on N2; highest-scored or tied on [2Fe-2S]", which points to one policy, not proven optimal on [2Fe-2S] (its new cheapest setting is again on an edge) |
| 4 | b against δ (post hoc): cheapest b 1e3, 1e4, 1e5 for 1.6, 0.5, 0.16 mHa at N2 1.10, 1.50 Å (6.1) | Page: 1/√shots of sampling noise | V10, run: slope of log(error after rotation) on log b, highest-scored, ε1 = 1e-6, all scorers and ε2. Proposed out of sample: the 14o A2 setting at b = 1e3 and 1e5, 3 geometries × 6 seeds (36 runs, about 15-20 h at 4 at a time; refuted if the 14o error falls by less than a factor 2 or more than 5 per decade of b) | In sample **supported at 1.10 and 1.50 Å** (slopes −0.64, −0.61) and **refuted at 2.50 Å and [2Fe-2S]** (−0.26, −0.18), which the page does not claim. Out of sample, one seed only (14o replicate 1, A2 setting, read before the declaration, a direction): error after rotation at b = 1e3 / 1e4 / 1e5 is 1.87 / 1.15 / 0.38 mHa (1.10 Å), 2.49 / 1.17 / 0.43 (1.50 Å), 4.48 / 3.35 / 1.77 (2.50 Å): slopes −0.35 and −0.38 per decade, and the b that reaches each δ is one decade larger than at 10 orbitals. **The 10o b-for-δ map does not transfer**; b has to scale with the system (the plan's "b with the dimension"), which no rule supplies yet |
| 5 | ε1 rule L = κ ε1 fails in sample: L ∝ ε1^0.5 on N2 (4) | Page: a fit, no mechanism. Mine: with b fixed the lowering per round decays as a power of the round, ΔE_r ∝ r^-(1+a), not geometrically, so L ∝ ε1^{a/(1+a)} | T6, run (`eps1_mechanism.py`): fit a from the per-round lowering of the ε1 = 1e-6 runs, predict the exponent, compare with the measured one from the two levels | Over the highest-scored N2 settings (84 runs per geometry) **supported**: predicted 0.72, 0.66, 0.77 against measured 0.71, 0.67, 0.66. At the 14o setting (7 runs) partly: 0.69-0.74 against 0.50, 0.59, 0.09. [2Fe-2S] **refuted**: L does not depend on ε1 (R1-2) |
| 6 | ε1 setting ε1 = δ1 / κ: 1e-5 to 3e-5 Ha for δ1 = 0.16 mHa (4, 6) | Page: the rule | In sample, run (`eps1_in_sample.py`): share of seeds with L ≤ 0.16 mHa at ε1 = 1e-5 (below the rule's value) | **Refuted as a bound**: L > 0.16 mHa in 2, 2, 3 of 7 seeds; the formula drops the declared T (R1-2). 14o test: the run session's, not read here |
| 7 | ε2, [2Fe-2S]: E_out = c ε2, c ≈ 90 Ha⁻¹; "at 1e-7 the floor is below the seed scatter for half the settings" (4) | Page: a left-out sector lowers E by about D_res / Δ (second-order estimate) | V7, run: E_out(1e-7) / E_out(1e-6) per setting at the largest b (linear: 0.1) | **Supported for the highest-scored policy**: 0.076, 0.076, 0.080 (c = 75 at 1e-7 against 96 at 1e-6; the stored headline's 0.0085 mHa at 1e-7 gives 85). The page's c = 45 at 1e-7 mixes in lowest-scored settings where the **score floor, not ε2, decides admission** (E_out exactly 0 at the high floor: identical runs). Δ ≈ 1 Ha "a priori": proposed, not run (compute E0 − H_xx over the left-out sectors' determinants from the stored ψ₀ and the FCIDUMP; refuted if the typical denominator is far from 0.5-2 Ha) |
| 8 | ε2, N2: no floor in 1e-8 to 1e-6; c not identified (4) | Page, record: E_out within seed scatter; the shots set the error (D7) | Records (rules read-out; R1-5) | **Supported**; but the 14o ε2 test still divides by a Δ_N2 fitted on that noise, one value of which is a 1e-15 artefact (R1-5) |
| 9 | b rule: the coverage model k(S) describes the sampled states (within 1.7, 1.2 on average) (4) | Page: the states are EN-CSF approximations of the exact ground state restricted to their sectors | T2, run (`coverage_uniform_model.py`): the same ratio under a uniform null p_i = 1/n | **Supported on N2** (uniform null: gm 0.32-0.38, 35-44 % of states in [0.5, 2], against 0.98-1.01 and 87-89 %). **Not discriminating on [2Fe-2S]** (uniform: gm 0.86, 99.9 % in range) |
| 10 | Against HCI at the same dimension: never on N2, almost always on [2Fe-2S] (1) | Page: **none given** (a finding by the brief's rule). Mine: not the rotation; [2Fe-2S]'s HF-seeded HCI is a weak reference (0.88 to 1.56 mHa from 7,207 to 16,009 determinants, `hci.csv`) | T4, run (`hci_before_rotation.py`): the same ratios with the error before rotation. T7, run (`hci_prune_test.py`, N2 mechanism): re-diagonalize 12 stored N2 final subspaces (highest-scored, exact PT, b = 1e3 and 1e4, ε1 = ε2 = 1e-6; 2 seeds × 2 b × 3 geometries) keeping only their determinants of largest exact weight; refuted if the dimension that keeps the error within 10 % stays far above HCI's at that error | T4 **supports "not the rotation"**: before rotation N2 still 0 of 408-432; [2Fe-2S] 263 of 276 beat HF-seeded HCI (276 after), 206 of 271 beat AF-seeded HCI (255 after: the rotation matters there). T7 (my recomputed energies match the stored ones to 1e-11 Ha) **supports dimension inflation as most of the N2 gap**: 47 to 66 % of each subspace's determinants have exact weight below 1e-8; 27 to 55 % of the dimension keeps the error within 10 %, which is 1.2 to 1.9 times HCI's dimension at that error (the full subspaces: 3 to 8 times). The remaining factor is weight the subspaces miss (6e-5 to 5e-4 of the exact weight) |
| 11 | Against the headline at the same shots: N2 1.10/1.50 narrowly, [2Fe-2S] widely (1) | Page, record: the headline's [2Fe-2S] plateau is its own ε2 = 1e-6 (2026-11-18). N2: none given | V2, run: [2Fe-2S] ratio to the headline at the same shots by ε2 | **Supported on [2Fe-2S]**: highest-scored 0.92 at ε2 = 1e-6 (the same plateau), 0.14 at 1e-7, 0.056 at 1e-8. N2 1.10 Å: the count (3) is at the false-positive floor and within the headline's SEM (R1-13) |
| 12 | Against the headline at the same dimension: often, nearly all lowest-scored (1) | Page, record: that policy reaches an error with fewer determinants and many more shots | Records (6.1 "fewest determinants" column; shots) | Supported by the records shown; the counts double-count identical outcomes (R1-14) |
| 13 | Both at once: almost never (1) | Page, argued: saving shots spends determinants, and the other way round | V4, run: rank correlation over configurations of the two headline ratios | **Refuted on N2** (+0.11, +0.71, +0.54), weakly supported on [2Fe-2S] (−0.27) (R1-12) |
| 14 | Misses, cause 1 (the stop) at the highest-scored larger b (3) | Page, record: the same run continued to 1e-6 reaches the line in 90-100 % | Prefix property re-verified (12,096 pairs, R1 section above) | **Supported** |
| 15 | Misses, cause 2 (admission) never (3) | Page, record: no weight in never-admitted sectors; a smaller ε2 rescues ≤ 2 % | Records | **Supported** |
| 16 | Misses, cause 3 (shots) everywhere; cause 4 not separable (3) | Page: the missing weight is in funded sectors; last rounds add 4-17 determinants for 1e2-1e5 shots | T3, run (`cause3_vs_model.py`; R1-3) | **Supported for the highest-scored policy and [2Fe-2S]; refuted for the lowest-scored policy at N2 1.50 and 2.50 Å** (measured missing weight 2-165 times the model's unseen weight): cause 4, which the records do separate |
| 17 | Misses, cause 5 (rotation) unconverged everywhere; effect unknown (3) | Page, record: `rotation_info.converged` | T5, run: the stored processing calls with 200 macro-iterations (R1-11) | **Refutes "unknown"**: 9 of 12 near misses fall below 1.6 mHa, all highest-scored ones; the 2.50 Å b = 1 class drops from 89 to 65 mHa at convergence |
| 18 | Never at chemical accuracy: 102, 120, 90 N2 configurations; 63 at all three geometries (1, 2, 3) | Page: the causes of their classes | T5 and the near-miss counts (R1-11) | **Cap-dependent**: 30 of the 102 at 1.10 Å have their best seed within 0.4 mHa of the line; the counts hold "with the 20-iteration rotation" |
| 19 | Allocation scorer at 14 orbitals (5, 6) | pending (section 5) | not mine (brief) | not reviewed |
| 20 | ε1 = 1e-4 / 1e-5 / 1e-6 prefix claim (figures, 4) | Page, record | Re-verified independently (above) | **Supported**, also at 14o (52 of 52) |

## Coverage

**Done.**
- *Correctness (brief 1).* `with_criteria` and `log_log_interpolation` (log-log between stored points, inclusive range, NaN outside: correct;
  R1-16 for the non-monotone curve); the charged wall time (logic read; consistency test: for prefix pairs where the ε1 = 1e-6 run has more
  rounds, the charged time of the shorter prefix is lower in 97.6 % of N2 and 92.7 % of [2Fe-2S] pairs, the measured one only in 62 % and
  51 %: **supports** the charged time as the cost); the prefix-joined lines (section above); the per-round geometric means (`mean_trajectories`:
  over the seeds still running, faded once some stopped: a survivorship the figure shows, acceptable); `readout_final_verdicts.py` (R1-6),
  `rules_for_b_epsilon_1_and_epsilon_2.py` (R1-4, R1-5, R1-7), `shot_policy_at_a_wanted_error.py` (R1-1), `why_configurations_miss_chemical_accuracy.py`
  (R1-3, R1-9, R1-11); the diffs of `sqdlab/analysis.py`, `load.py`, `rounds.py`, `stats.py` (`sign_flip_p`: exact, floor 2/2^n, correct);
  `arm_effects` and `arm_pairs` (the 14o scorer comparison's code: pairs by system and seed, as declared).
- *Statistics (brief 3).* Seeds and p floors (R1-13, R1-14), one-sidedness (as declared), rules declared before data (R1-8; the in-sample
  fits are on the 10o grid by design), NaN handling (R1-4).
- *Chemistry.* Units: ε1 (Ha), ε2 and D_res (Ha²), c (Ha⁻¹), Δ (Ha) are consistent throughout; the score floors are not (R1-15). E0 is
  non-increasing over rounds in every run with round tables (no rise above 1e-9 Ha in 12,402 runs; no L < 0 among 8,064 pairs), as a
  growing variational subspace requires. Δ = S_out / E_out uses S_out at ε2, not S_out(ε2) − S_out(1e-8); the difference is 0.6 % on [2Fe-2S] (S_out 5.2e-5 against 3.0e-7 Ha²), negligible. Rotation
  before/after for the HCI comparison (T4); subspace re-diagonalization from the FCIDUMP reproduces stored energies to 1e-11 Ha (T7).
- *Execution and reproducibility (brief 4).* The grid's command lines reproduce stored runs exactly (T1, T1b: shots and errors of 14 runs).
  Test suite: `PYTHONPATH=. .venv/bin/python -m pytest test_suite -q -p no:cacheprovider` at 04:01: **984 passed, 3 skipped**, 0 failed.
- *Design (brief 2).* R1-17 only.

**Compute used.** Under 1 CPU-hour: 10o sampling and processing for T1 (21 runs), T1b (42 runs) and T5 (14 processing calls), about 25
minutes of wall time, the test suite (4 minutes), and analyses of stored records; at most 2 of my processes at a time, all outputs and caches
in the scratch folder. One side effect in the repository: importing the page's scripts from my scratch scripts made Python write
bytecode caches into `experiments/.../final_verdicts_2026-11-22/__pycache__/` (`why_configurations_miss_chemical_accuracy.cpython-312.pyc`,
04:00, is new; the two others were refreshed) and into `sqdlab/__pycache__/` (as the test suite also does). Not deleted; nothing else
in the repository was written except this file.

**Not covered.** Section 5 and every 14o verdict (by the brief; I read 14o records only for counts, the prefix check and replicate 1).
The presentation diffs listed under Status. The grid page's D1, D2, D5 and D8 beyond what this page cites. Reviewer 2's recomputation of the
section 1 counts. The proposed experiments in the verdict table (14o b = 1e3 and 1e5; the a-priori Δ; a converged-rotation rerun of all
near misses; the full [2Fe-2S] edge extension).

**Owner questions (nothing needed tonight).**
1. R1-8: was the plan's section 2 or the 14o test code edited after 15:09 on 2026-11-22, when the first new 14o sample was on disk?
2. R1-4: with 28 measured ε1 values, which threshold should the declared test use?
3. R1-1: is a pick allowed where the cheapest configuration sits on a grid edge, or should the [2Fe-2S] grid be extended first?

## Scratch files

`/private/tmp/claude-501/-Users-rodrigo-Desktop-my-repos-seniority-sqd/f5d32297-a4e9-4748-a6a8-4ef1118772c3/scratchpad/review_opus/`:
`analysis/` (prefix_check.py, hci_before_rotation.py, coverage_uniform_model.py, cause3_vs_model.py, eps1_in_sample.py, eps1_mechanism.py,
quick_tests.py, cause5_read.py, hci_prune_test.py, t1_small_b.py, pick_cause5_runs.py, and their CSV outputs), `fe2s2_small_b/` (T1),
`fe2s2_eps1_1e-3/` (T1b), `cause5/` (T5), `pytest.out`.
