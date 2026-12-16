# Every figure of the three systems against the owner's figure decisions (2026-11-23)

Status: done 2026-11-23 (handoff `docs/handoff_2026-11-23_error_bound_with_probability_and_figure_update.md`, part B). Uncommitted.
Systems: N2 (10e,10o), [2Fe-2S] (10e,10o), N2 (10e,14o); the 14 studies in `studies/*.toml`.

## 1. What changed

**Why figures lagged the decisions.** Every report is drawn by the same sqdlab code, so a decision made in code reaches a report only
when the report is regenerated. Nine of the 14 reports were older than the decisions of 10-27 to 11-23:
- `important_reruns`: 10-27;
- the three `end_to_end` reports: 11-12;
- the two `final_improved` reports: 11-18.

Two studies had no report of their own. The five reports of the new loop were regenerated on 11-23 by the planning session.

**Regenerated in place, each backed up first** (backups: the session's scratchpad):

| study | before | now | PNG |
|---|---|---|---|
| n2_important_reruns | 10-27 | 11-23 | 67 |
| fe2s2_important_reruns | 10-27 | 11-23 | 83 |
| n2_10o_end_to_end | 11-12 | 11-23 | 76 |
| fe2s2_10o_end_to_end | 11-12 | 11-23 | 106 |
| n2_14o_window0-13_end_to_end | 11-12 | 11-23 | 62 |
| n2_10o_final_improved_supercharged_end_to_end | 11-18 | 11-23 | 28 |
| fe2s2_10o_final_improved_supercharged_end_to_end | 11-18 | 11-23 | 23 |
| n2_10o_final_improved_supercharged_end_to_end_fixed_sectors_allowed_by_symmetry | none | 11-23 (first report) | 24 |
| n2_14o_window0-13_final_improved_supercharged_end_to_end | none (the folder held only the 15 older nested reports, untouched) | 11-23 (first report) | 20 |

The seven `*_fixed_conditions_in_caption` copies (the box in the caption, owner 10-26) are rebuilt after them with
`experiments/manuscript_datapoints_queue_2026-10-26/report_fixed_conditions_in_caption.py` (section 4).

**Code (general, no per-figure patch):**
- `figures.hci_seeds` draws the Hilbert-space dimension. It was the one figure with the dimension on an axis that lacked it (owner,
  11-23).
- `analysis.ablation_grid`: a knob that applies only at some levels of the factor (registry `depends_on`) may differ between levels,
  never inside one. Both `important_reruns` reports failed without this: the EN-CSF angle cap magnitude (a knob since 11-11) is absent
  on MP2-angle runs, so their EN-CSF-vs-MP2 comparison stopped.
- `ucsf_states.RunStates` rebuilds the states of runs built at admission (bug ledger O-41, part A). No report draws state figures for
  those runs yet: they are off in the final studies' TOMLs.

Tests: section 5.

## 2. Decision × figure family

Families: **H** headline (benchmark error vs shots/dimension), **V** the other benchmark figures (variants, UCJ reps, HCI seeds), **A**
ablations and comparisons, **S** the per-round state figures (expected energy, infidelity), **D** the other diagnostics (round scores,
new determinants per sector, seniority weights, funded states), **N** the new loop's figures (`rounds_decided_during_the_run/`).
✓ applied · – not applicable · ✗ missing · ? ambiguous (section 3). The inventory of 87 decisions, with dates and sources, is in
section 6. The table lists the decisions made from 10-26 on (after the oldest report) and the older ones that a regeneration could have
broken. Every decision before 10-26 is in code and applied to every family it scopes. Checked by looking at a figure of each family in
each report group (sixteen figures), and in `sqdlab/figures.py` for the rest.

| decision (date) | H | V | A | S | D | N |
|---|---|---|---|---|---|---|
| F23 box: only facts shared by every QSENSE curve (10-22, 11-18) | **✗** 14o final (2) | **✗** HCI seeds (3) | ✓ | – (no box) | ✓ | ✓ |
| F40 reference lines named on the line (10-26) | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| F41/F42 legend tells curves apart; replicate counts in box and caption (10-26) | ✓ | ✓ | ✓ | ✓ (caption) | ✓ | ✓ |
| F46 geometric means keep values ≤ 0 as triangles (10-26) | ✓ | ✓ | ✓ | – | ✓ | ✓ |
| F47 font scale 1.4 (10-26) | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| F49/F50 headline palette; HCI pink (HF) and grey (AF) (10-26/27) | ✓ | ✓ | – | ✓ | – | ✓ |
| F51 "Fixed sectors Ω ∈ {0, 2, 4, 6}" (10-27) | ✓ | ✓ | ✓ | – | – | – |
| F53 one-panel legend 0.8×, multi-panel ≥ 2 columns (10-27) | ✓ | ✓ | – | – | – | – |
| F54 no UCJ-SQD point where no QSENSE arm runs (10-27) | ✓ | ✓ | – | – | – | – |
| F55 a new diagnostic goes into the existing figure (10-27, 11-23) | – | – | – | ✓ | ✓ | ✓ (the bound's lines: part A) |
| F56–F60 per-round states: pentagons, baselines beside R, no box, F defined (10-27/28) | – | – | – | ✓ | – | – |
| F64/F66 uniform vs adaptive named; relabelled uniform curves (11-02, 11-10) | ✓ | ✓ | ✓ | – | – | ✓ |
| F65/F68/F71 headline curves: R = 3 and 5; flat, fixed, uniform-over-active at R = 5 (11-10/12) | ✓ | – | – | – | – | – |
| F75 decision figures on absolute scales (11-20) | – | – | – | – | – | ✓ |
| F79 points of one run joined (11-22) | – | – | – | – | – | ✓ |
| F81 every shots axis says which shots (11-22) | ? (A6) | ? (A6) | ? (A6) | – | – | ✓ |
| F82 no per-seed lines in paired decisions (11-23) | – | – | – | – | – | ✓; ? (A2) first runs |
| F83 geometric mean for errors, arithmetic mean for shots and dimensions (11-23) | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| F84 Hilbert-space line on every dimension axis (11-23) | ✓ | ✓ (HCI seeds fixed) | ✓ | – | – | ✓; ? (A4) at 14o |
| F85 √ε lines in the ε1/ε2 figures (11-23) | – | – | – | – | – | ✓; ? (A9, part A) |
| F86 error over (b, ε1, ε2): heat maps and 3-D (11-23) | – | – | – | – | – | ✓ both; owner (A14) |

## 3. Findings and ambiguous decisions (for the owner)

1. **The 14o final report's box states arms that were not run.** "fixed sectors and uniform shot allocation over the sectors of
   Ω ∈ {0, 2, 4, 6} allowed by symmetry …, with fixed-reference angles" comes from its declared `fixed_conditions`. Its launch script
   queued the fixed-sector and uniform sweeps, but the sweep root holds only the admission arm, so no such curve is drawn. Two ways
   forward: remove the line from the declaration, or run the two arms. The declaration was not changed here.
2. **The 14o final and the 10o fixed-sectors study each declare an ablation with no data** (`ablation_exact_pt_vs_uniform_in_fixed_sectors`:
   0 rows) for the same reason. `n2_important_reruns` has an MP2 ablation with one of its two levels.
3. **HCI seeds figure:** its box carries "every EN-CSF angle capped at π/4", a QSENSE setting, on a figure that draws only HCI (F23).
   Minor; left as is.
4. **Ambiguous readings** (the inventory's numbering). Each changes many figures, so none was changed; one figure both ways on request:
   - **A1** "Draw the geometric mean only" (11-20): no replicate points and no 1-SD bands anywhere, or only no per-seed lines (the bands
     and points the benchmark and ablation figures draw stay)? The 11-23 "ghost lines" wording reads as the second.
   - **A2** "No ghost lines" (11-23): the paired decision figures only (applied), or also the per-replicate ε1 lines of the new loop's
     first-run figures?
   - **A4** "The Hilbert space on every dimension axis": at 14o it stretches the axis to 4e6, two decades past the data (headline
     above).
   - **A6** "Every shots axis says which shots": the benchmark's "Shots" is the declared budget N of each run. Relabel it "Total shots
     of the run (N)", or leave fixed-N figures alone?
   - **A9** The √ε1 lines: ε1 is in Ha, so √ε1 is not an error in Ha (part A, section 5).
   - **A14** The (b, ε1, ε2) figure: heat maps or 3-D.
   - The √ε lines against the bound's lines: `figures_2026-11-23_error_bound/epsilon_2_decision_both_ways_fe2s2.png` (part A).
5. **Conflicts** (the later decision wins; all resolved in code):
   - geometric mean only (11-20) against the arithmetic mean for shots (11-23): the geometric mean for errors, the arithmetic mean for
     shots and dimensions;
   - median against mean shots (11-22 against 11-23): the mean. The verdict page of 11-22 still quotes medians (its tables near lines
     177 and 293), as the handoff noted.
   - The others (uniform grey outside the headline, HCI pink and grey, font scale, legend references) are listed in section 6.

## 4. Box-free copies

The seven `*_fixed_conditions_in_caption` folders are made from the main reports by the script named above (with `--compile-tex`).
All seven were rebuilt after their main reports on 11-23 (14–126 s each, every one exit 0): important_reruns (N2, [2Fe-2S]), the three
`end_to_end` reports and the two 10o `final_improved` reports. The two new reports have no copy (none was asked for).

## 5. Tests

`PYTHONPATH=. .venv/bin/python -m pytest -q test_suite` after every change of this session (parts A and B): **996 passed, 3 skipped**
(984 + 3 before the two tests of 11-23; the 10 new ones are `test_sqdlab_error_bound.py`). Then one more test there, the admission
rebuild of `RunStates` on a real grid run redrawn draw for draw (skipped without the grid data): the file passes 11 of 11; the suite
stands at 997.

## 6. The inventory

`docs/solved/2026-11-23_figure_decisions_inventory.md`: 87 decisions (F1–F87) with date, source and scope; the conflicts; 18 ambiguous readings. Made by a read-only pass over the
memory files and the two handoffs named in part B. The decisions and their
sources are the memory files `feedback_lean_plots_and_precise_terms`, `feedback_legend_rule`, `feedback_headline_palette_and_labels`,
`feedback_report_naming_and_legend_conventions`, `project_preparation_quality_diagnostics`, `project_flat_draws_within_each_state` and
`project_uniform_sectors_headline_curve`, with the two handoffs.

## 7. Status of the session's chains

- Main reports: 11 of 11 exit 0. The two `important_reruns` first failed on the comparison above and were rerun after the fix in
  `analysis.ablation_grid`; the backups were restored in between, so no report was left half written.
- Box-free copies: 7 of 7 exit 0.
- Backups of the replaced reports: the session's scratchpad (`regenerate/backup/<study>`), not kept.

## 8. The owner's answers (2026-11-23, after this page) and what they change

| item | owner's answer | what changes in sqdlab |
|---|---|---|
| A14 / (b, ε1, ε2) | heat maps | done: `rounds_decided_during_the_run_surfaces` draws the heat maps only |
| √ε vs the bound | replace; draw both lines | done: the ε2 figures (grid factor decision, first-run and 14o paired decisions) draw the admission term (dotted; each level's runs' own certificate) and the bound E_adm + Q_{0.65} (dashed, open markers; the run's own estimate, union bound, γ = 0.35) instead of √ε2; `[rounds_decided_during_the_run] error_bound_lines = true` in the five new-loop studies |
| A1 | no replicate points, no bands: the mean with 1-SD error bars; the geometric mean, switchable to the arithmetic mean | done: one switch, `stats.FIGURE_ERROR_MEAN` (`'geometric'`); error bars replace the bands in every family; no replicate point, star, square or pentagon per seed; the `drop_replicate_points` key removed from code and studies. Kept: a triangle on the bottom axis for a seed at or below zero, where the geometric mean has a gap (F46) |
| A2, A3 | means only (same as A1); join the seed averages | done: the first-run figures draw no per-seed line or point; the by-round figures (lowering, shots, error vs shots so far) the mean over the seeds still running; the infidelity-vs-expected-energy figure a line through the per-round means |
| A4 | Hilbert line on every dimension axis, 14o included | already applied (section 2) |
| A5 | asked what it means | the HCI diamond of the per-round state figures (and the final-state table) is the converged HCI state nearest in size to our round-R subspace; that size was the median over the seeds, now the arithmetic mean (F83) |
| A6 | yes | done: "Total shots of the run (N)"; the sector figures' "Shots drawn in the round" |
| A7 | yes | done: "Diagonalized dimension (determinants)", the round scores' unit on the y axis, ε1 in Ha, the ratio colour bar names its numerator / denominator |
| A8 | yes; keep the box-free copies | captions checked: the ratios name both (HCI / ours, error / reference) |
| A9 | √ε1 stays, a heuristic | kept; the caption says it is a heuristic (ε1 is in Ha) |
| A10 | N2: every stretch in one figure; [2Fe-2S]: one figure | the new-loop families already do (a panel or a row per stretch). Five older diagnostics still draw one figure per stretch (F31, owner 10-24): funded UCSF states, wall time, seniority shares, spin heat map, seniority weights; not changed (section 9) |
| A11/A12 | no | lean-notebook rules stay in notebooks |
| A13 | box in the figures; generate both copies | all 14 reports regenerated, then a box-free copy of each (7 new: the five new-loop reports and the two new ones) |
| A15 | asked what it means | answered in the session |
| A16 | asked how much results change with the singlet enforced in HCI | recomputed (section 9) |
| A17 | yes | already so: every ratio against the headline or HCI is interpolated, never extrapolated, and blank outside the reference's points |
| A18 | π/5 always | A18 was a date question (F70: 11-11 or 11-12). Every current study passes π/5; the code default is still π/4 (`en_csf_angle_options.py:96`), left: a new default changes every π/4 run's rebuild fingerprint |

## 9. A15, A16 and A10

**A15 ("draw as is").** On 11-10 the owner said a flat-draw run that never draws the HF determinant is drawn "as is" (no mark, no
exclusion); no headline flat cell loses it. The reading asked whether that holds for flat cells outside the headline. Nothing marks or
drops such runs anywhere, so "as is" already holds in every figure.

**A16: HCI with the singlet enforced.** Recomputed by an agent (scratchpad `hci_singlet/`, NOTE.md; nothing in the repository changed).
- *Variant:* at every HCI iteration, spin completion of the determinant set (as main.py), the lowest root of H + S² on it (main.py's
  `ground_state(total_spin=0)`), then `pyci.add_hci` driven by that singlet vector.
- *Why the old points differ:* PyCI solves for the lowest root of any spin. Non-singlet points: N2 (10e,10o) 2.50 Å at ε = 1e-2 and 5e-3;
  N2 (10e,14o) 2.50 Å at ε = 1e-2, 3e-3, 1e-3 (a quintet, ⟨S²⟩ = 6.0, 6.0 mHa above the singlet); [2Fe-2S] every point with error ≥ 0.9
  mHa (⟨S²⟩ ≈ 1.5–2.6). The [2Fe-2S] plateau at 0.9–1.0 mHa is the triplet: FCI puts the lowest S ≥ 1 state 0.982 mHa above the singlet
  (checked here independently: lowest root with 6α/4β, CASSCF FCIDUMP).
- *Change of QSENSE error / HCI error at the same dimension* (geometric mean of after / before; dimension after spin completion):
  N2 (10e,10o) 0.58 (QSENSE still 20–40× behind HCI); N2 (10e,14o) 0.68 (4 headline points scored both ways), 0.59 on the new-loop runs;
  [2Fe-2S] up: HF seed ×1.45–1.87, AF seed ×1.09–1.24. QSENSE beats HF-seeded HCI at 7 of 9 end-to-end headline points (was 9 of 9).
- *Caveat on [2Fe-2S]:* from the HF seed at ε ≥ 1e-3 the singlet-driven selection stalls 183–187 mHa above FCI (it never reaches the
  open-shell AF configurations). The factors above leave those two runs out and add 14 thresholds outside the declared grid; on the
  declared grid alone the HF factors (0.39 / 0.93 / 0.45) come from interpolating across the stalled point.
- *Checks:* the 78 unenforced points reproduce csv/hci.csv exactly; on the 76 completed sets whose lowest root is a singlet, the targeted
  and untargeted energies agree to ≤ 2e-13 Ha; two solvers agree to ≤ 1.7e-13 Ha.
- *Why the singlet HCI can beat the any-spin HCI at equal dimension* (owner's objection, 11-23: enforcing the singlet can only raise the
  energy). True on one determinant set. The two HCI runs do not share a set: the singlet run spin-completes its set at every iteration
  (at ε = 1.5e-4 from HF: 20,631 determinants against 11,138) and selects with the singlet vector. The any-spin run's lowest root in a
  spin-incomplete set is a spin-contaminated state on the triplet plateau (0.9–1.0 mHa), and its vector steers the selection there.
  Completing the any-spin run's own converged set once and solving for its singlet drops 1.01 → 0.056 mHa (11,138 → 28,904
  determinants): the gain comes from the added determinants.
- *An option since 11-23, off* (owner first asked to show both, then: "keep spin enforcing as an option, off by default"):
  `[benchmark.hci] singlet = true` (default false; no study sets it); `baselines.hci(..., singlet=True)` runs `experiments.fe2s2_hci_seed_comparison.grow_pyci_hci_singlet` (the
  agent's variant, ported; it reproduces two of its points to ≤ 1.4e-14 Ha) into `csv/hci_singlet.csv`, its own cache identity, the
  any-spin keys unchanged. With it on, every figure that draws HCI draws both (any spin dotted, labelled by ε; singlet dashed, open
  markers); the reports were regenerated with it on once, then off.
  Every comparison with HCI (criteria, matched-dimension table, per-round HCI states) still reads `csv/hci.csv`, the any-spin HCI.

**A10.** The owner's answer (one figure per system, N2's stretches as panels) is followed by every new-loop family. Five older
diagnostics draw one figure per stretch, as decided on 10-24 (F31, "more figures, not more panels"); they were not changed.

## 10. Regeneration after the owner's answers (2026-11-23, evening)

- All 14 reports regenerated in place, each backed up first (scratchpad `regenerate/backup_2026-11-23_owner_answers/`), then a box-free
  copy of each: 28 of 28 exit 0. Four main reports were run a second time for one label fix (the round-score y label, too long for a
  row); their copies were made after the fix.
- The bound's lines: every run bounded, none left out (N2 grid 9,072; [2Fe-2S] grid 3,024; N2 first runs 285; [2Fe-2S] first runs 95;
  14o 116). The grid and 14o caches were seeded from this session's computation (the runs' JSON scalars, same keys); the first runs and
  27 more 14o runs were computed by the reports.
- Looked at: the ε2 decision of each new-loop report, a headline, a per-round state figure, the round scores, the 14o headline.
  Visible effects: in the pooled decision figures the horizontal error bars (SD of the total shots over the runs of a point) span
  decades, because a point pools the ε1 levels; on [2Fe-2S] the dashed bound of the highest-scored policy lies one to two decades above
  its error (the 46× of T3).
- Tests: 998 passed, 3 skipped (the suite after every change of this round).
- Second regeneration (both HCI curves): 14 reports and 14 box-free copies, 28 of 28 exit 0; tests 999 passed, 3 skipped.
- Third regeneration (the singlet HCI off again; owner, 11-23): 14 reports and 14 box-free copies, 28 of 28 exit 0; no report holds csv/hci_singlet.csv (its cached curves stay in each report's cache/hci).
- EN-CSF angle cap (owner, 11-23): π/4 stays the code default, because records without the field and cache keys read as π/4; π/5 is
  passed explicitly. Checked: every EN-CSF experiment of the nine current studies (final and new loop) declares `fifth_pi`, and the
  driver passes `--en_csf_angle_cap_magnitude` whenever the cap differs from π/4.

## 11. The owner's figure decisions of 2026-11-23 (night) and 11-24, from the verdict session

The verdict session applied these to the five new-loop reports, which it regenerated in place with their box-free copies on 11-24,
00:10-00:43. Every report exited 0. Tests: 999 passed, 3 skipped. Nothing is committed.

| owner's decision | what changed in sqdlab |
|---|---|
| The square of the residual norm goes, a score in Ha² (11-23: exact PT allocates; admission stated on √D_res in Ha; verdict page section 0) | A study key, `[rounds_decided_during_the_run] allocation_scorers_drawn = ["en_noamp", "residual_norm_not_squared_noamp"]`, set in the five new-loop studies. Every figure keeps only those runs (`rounds_decided_during_the_run.drawn`, `figure_factors`). A first-run decision drops a level whose arms are all left out. The caption says what is not drawn. Tables and CSVs keep every scorer. |
| No front line on the configurations figure ("distracting") | The black step line is gone. The figure is renamed `configurations_vs_{shots,dimension}`, until 11-23 `configurations_and_front_vs_...`. D9's front stays in its table. |
| Thresholds in Ha² also in Ha, as in the annotated Fable review | ε2 levels read `10⁻⁷ Ha² (3.2 × 10⁻⁴ Ha)`. This comes from a factor key, `square_root_unit = "Ha"`; heat-map ticks put the square root on a second line. The first-run labels read `D_res > 1e-6 Ha² (1e-3 Ha)`, and the scorer labels state floors in Ha. |
| "This one should be a bar plot", then every paired decision of different runs (11-24) | Bars from zero on a linear scale, one bar per series at each level, no Hilbert-space line. ε1 keeps its line on a log scale, because its levels are one run stopped at different rounds. |

Open, handed off to `docs/handoff_2026-11-24_report_speed_bar_plots_and_figure_parity.md`:
- the report's speed: the owner approved a figures-only mode and cached round metrics;
- two bar-plot defects: the chemical-accuracy label, and E_adm on a linear axis;
- the same figures for N2 and [2Fe-2S]: the owner sees differences; the new-loop reports' figure names match except for the two AF-seeded
  HCI heat maps;
- the cut colour-bar label of the one-row [2Fe-2S] heat map.

Waiting for the owner: whether the two final-verdicts figures that pool all three scorers change. These are
`where_configurations_beat_the_headline.py` and `policy_figure_both_ways.py`; the page's section 1 quotes the first one's counts.

## 12. The owner's figure decisions of 2026-11-25

Applied the same day. The five new-loop reports were redrawn with `--only figures_and_tables`, and their box-free copies too. Tests: 90 passed
in the four sqdlab figure test files. Nothing is committed.

| owner's decision | what changed |
|---|---|
| The extension runs are not hollow any more ("they have the same conditions now") | sqdlab draws the extension hollow only while its (system, seed) pairs differ from the grid's. Since the extension holds the grid's 7 seeds, its points are drawn like the grid's, and the caption says so. |
| Error bars on both axes in the configurations figures (they had none: an omission, never decided) | `figures.configuration_spreads` gives one-SD bars on the error (geometric mean ×/÷ geometric SD) and on the dimension or shots, for grid and extension points alike. The first-run configurations figures gained the bars along the x axis. |
| Redraw the verdict tables and plots | Bars on both axes in `policy_figure_both_ways`, `where_configurations_beat_the_headline` (its points are now the mean over the seeds; its tables still bin by the median) and `both_policies_energy_by_round_and_states_left_without_shots`. Every script in `final_verdicts_2026-11-22/` was rerun and so was `grid_2026-11-20/readout_decisions.py`. Every verdict md is identical. `readout_decisions.md` (not rerun since 11-21) changed in its numbers only; no verdict word moved (that folder's README, "Rerun 2026-11-25"). |
| Arm B figures in a standalone script | `arm_b_stop_on_the_estimated_error/figures_of_arm_b_and_the_second_order_corrected_energy.py` writes to `results/{n2,fe2s2}/stop_on_the_estimated_error_standalone_figures/` (captions in each README). Seed 1 only, so arm B's points have no bars yet. |
