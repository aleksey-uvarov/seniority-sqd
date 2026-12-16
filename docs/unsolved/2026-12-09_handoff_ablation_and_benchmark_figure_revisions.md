# Handoff, 2026-12-09: ablation and benchmark figure revisions (N2 10o, N2 14o, [2Fe-2S] 10o)

Scope: the `rounds_and_shots_decided_during_the_run` reports of the three systems, in both variants: the caption variant
(`*_fixed_conditions_in_caption`, the manuscript figures) and the box variant (the figure's giant text box; no suffix).
Nothing is committed. Raw data and CSVs were not touched; every redraw was made into a scratch folder from the stored CSVs
(`report.run(..., only='figures_and_tables')`) and then copied over the figure files.

## The three studies and their folders

| System | Study TOML | Box variant folder | Caption variant folder |
|---|---|---|---|
| N2 10o | `studies/n2_10o_rounds_and_shots_decided_during_the_run_grid.toml` | `results/n2/rounds_and_shots_decided_during_the_run_grid` | `results/n2/rounds_and_shots_decided_during_the_run_grid_fixed_conditions_in_caption` |
| [2Fe-2S] 10o | `studies/fe2s2_10o_rounds_and_shots_decided_during_the_run_grid.toml` | `results/fe2s2/rounds_and_shots_decided_during_the_run_grid` | `results/fe2s2/rounds_and_shots_decided_during_the_run_grid_fixed_conditions_in_caption` |
| N2 14o | `studies/n2_14o_window0-13_rounds_and_shots_decided_during_the_run.toml` | `results/n2_14o/rounds_and_shots_decided_during_the_run` | `results/n2_14o/rounds_and_shots_decided_during_the_run_fixed_conditions_in_caption` |

`results/n2/rounds_and_shots_decided_during_the_run` and its `_fixed_conditions_in_caption` twin belong to the older, non-grid
study `n2_10o_rounds_and_shots_decided_during_the_run.toml`; they were not touched (last written 2026-12-06).
Caption twins: one TOML, `[study] fixed_conditions_in_caption = true` (docs/20_CODE__ARCHITECTURE.md, around lines 749 and 1036);
the TOMLs above do not carry the flag, so a caption redraw is `dataclasses.replace(study, fixed_conditions_in_caption=True)`.

## State of the folders now

| Variant | Last written | What it holds |
|---|---|---|
| Caption, all three systems | 2026-12-09, `benchmark/` and `ablations/` redrawn | The fixed sectors + adaptive allocation arm is **drawn** (names `..._fixed_and_expandingsectors_ablation_of_the_method_...`); translucent bars; arrow where a baseline leaves the frame; no floor triangles; enlarged ablation text; `didnt_make_the_final_cut/` in `benchmark/` and `ablations/` |
| Box, all three systems | 2026-12-06 | Not regenerated this session: the arm is drawn (names `fixed_and_expandingsectors`), old thin bars, floor triangles on the baselines, no arrows, old typography, no `didnt_make_the_final_cut/` |

Manuscript figures (outside `didnt_make_the_final_cut/`) per caption folder: `benchmark/` `..._highest_scored_state_gets_b_exact_pt_admission_above_1e_3_ha_vs_dimension_no_inset_en_csf` and `..._vs_shots_en_csf`;
`ablations/` `..._fixed_and_expandingsectors_ablation_of_the_method_admission_above_1e_3_ha_vs_dimension_en_csf` and `..._vs_shots_en_csf` (png, pdf, tex each).
Inside: the with-inset benchmark, `sampled_and_admitted` sampling figures, scorer-comparison (`policies`) figures, `with_baselines` ablation figures.

## What was asked this session, in order, and where it stands

1. Is there ablation data for a smaller b than the headline's? The owner judged the "fixed sectors + adaptive allocation" arm uninteresting (round 1 funds everything, b sets the shots axis). Evidence: 14o round 1 draws 951 x 1e6 shots and finds 296,042 of 296,179 SDs; [2Fe-2S] b = 1e3 round 1 finds more than 99.5 % of the SDs.
2. Cut that arm from the manuscript figures of the three systems. Done, then **reversed in part** (see "Open now", item 1).
3. Larger text on the ablation figures: legends 20-30 %, x-axis label +5 %, "Chemical accuracy" +10 %. Done through `[benchmark.figures.caption_legends] ablation_of_the_method_larger_text = true` (caption variants only). Constants `ABLATION_X_LABEL_SCALE`, `ABLATION_REFERENCE_SCALE` in `sqdlab/figures_shared.py`.
4. Axis labels at least as big as the legend text, always. Implemented as a cap (see "Open now", item 3: the owner says it still fails on [2Fe-2S]).
5. Delete the old `fixed_and_expandingsectors...` files. Done (30 files, 2026-12-09 morning). The names came back when the arm was restored; the `expandingsectors` renames of the last pass were replaced by the `fixed_and_expandingsectors` ones.
6. One-SD bars visible in all ablation and benchmark figures; the hyperparameter figures keep their shaded bands. Done, but now judged too faint (item 2 below).
7. `didnt_make_the_final_cut/` subfolders of `benchmark/` and `ablations/` for N2 10o and [2Fe-2S], as in 14o (`with_baselines` ablations go inside). Done in the caption folders.
8. Baseline curves (UCJ-SQD, random-CR) below the error axis: no triangle markers; the line leaves the frame. Done, then an arrow in the curve's colour at the crossing; the owner called the arrow "perfect".
9. The `KeyError: 'ablation_sampling'` that ended every report run: the table family had no section title. Fixed (`TITLES['ablation_sampling']` in `sqdlab/tables.py`); the three redraws now end with "done".

## Open now (the owner's last message)

1. **The fixed sectors + adaptive allocation arm belongs only in the box variants, not in the caption variants** ("those should stay clean and lean"). Today both variants draw it, because the arm lines are in the shared study TOMLs (they are in HEAD; the only uncommitted TOML change is the `caption_legends` line). To do: the caption variants' ablation blocks (`ablation_of_the_method` and `_with_baselines`) must not draw it, the box variants must; the caption file names return to `..._expandingsectors_ablation_of_the_method_...`. No mechanism exists for an arm that depends on `fixed_conditions_in_caption`; the arm roles are read in `sqdlab/benchmark_after_every_round.py` (`policy_blocks`) and drawn through `figures_policies_after_every_round.arm_curve`. Then regenerate both variants and place the files (the caption folders now hold `fixed_and_expandingsectors` names that must be replaced, not duplicated). The arm's line style (dashed; fixed sectors + uniform allocation dash-dot) is `ROLE_LINESTYLES` in `figures_policies_after_every_round.py`; the test `test_an_arm_with_a_role_takes_the_headline_palette_and_a_block_has_its_own_figure_options` pins the arm list and that style.
2. **Error bars are too faint in the benchmarks.** Current: `plots.ERROR_BAR` alpha .35 (baselines, stars), `figures_benchmark_after_every_round.AFTER_EVERY_ROUND_BARS` alpha .35 and `CLUTTERED_CURVE_BARS` alpha .15 (curves of more than 12 rounds). The owner suggests trying alpha about .55, or the shaded-region style of the hyperparameter figures (`figures_hyperparameter_tuning.BAR_STYLE`, `BAND_ALPHA`). The owner's earlier wording was "85 % transparent, more transparent in the cluttered ones"; the dense SQuAD curves (about 20 to 100 rounds) are the cluttered ones.
3. **The legend still looks larger than the axis labels on [2Fe-2S].** The rule is: legend text at most as large as the axis labels, in every figure. Implementation: `figure_legends.grouped(..., at_most_the_axis_labels=True)` and `plots.legends_no_larger_than_the_axis_labels` (called at the end of `figures_shared.emit`), both cap at the smallest non-empty axis label. Measured earlier this session on the [2Fe-2S] ablation dimension figure: legend 17.0 pt, x label 17.90 pt, y label 17.04 pt, so by font size the legend equals the y label; on the page the legend and the x label look about equal. The [2Fe-2S] benchmark dimension figure (legend below the axis label) looks fine. Which [2Fe-2S] figure the owner means is not stated; check the rendered text heights of both ablation figures (dimension and shots) and the `with_baselines` ones, not only `get_fontsize`.

## Verification so far

- Focused tests (run 2026-12-09): `test_sqdlab_figures_of_the_two_algorithms.py`, `test_sqdlab_sweep.py`, `test_caption_figure_legends.py`: 45 passed; the two tests added for the legend cap and the arrow (in `test_caption_figure_legends.py`) pass.
- Figures inspected by eye: N2 10o ablation shots, N2 10o benchmark shots, [2Fe-2S] ablation dimension, [2Fe-2S] benchmark dimension (no inset), N2 14o benchmark shots. The other figures were redrawn by the same code and not opened.
- The arrow shows on random-CR (Cartesian product) in N2 10o and [2Fe-2S]; the 14o benchmark curves stay inside the frame, so it has none.

## Files changed this session

Code: `sqdlab/plots.py` (bar alpha, `curve_may_leave_the_frame`, `arrows_where_curves_leave`, `legends_no_larger_than_the_axis_labels`), `sqdlab/figures_shared.py` (`emit`, `ERROR_FLOOR_TEXT`, ablation text constants), `sqdlab/figure_legends.py` (`at_most_the_axis_labels`), `sqdlab/figures_benchmark_after_every_round.py` (bars), `sqdlab/figures_configurations.py` (`benchmark_curves_drawn`: no floor markers, arrow), `sqdlab/figures_policies_after_every_round.py` (`ROLE_LINESTYLES`), `sqdlab/config.py` (`ablation_of_the_method_larger_text`), `sqdlab/tables.py` (`TITLES`).
Studies: the three TOMLs above (`caption_legends` line only). Tests: `test_sqdlab_figures_of_the_two_algorithms.py`, `test_caption_figure_legends.py`. Docs: the "Ablation of the method (owner, 2026-12-09)" paragraph in `docs/20_CODE__ARCHITECTURE.md` (it currently says the arm stays in all variants; update it after item 1).
Several of these files already carried uncommitted changes before this session, so `git diff` mixes both.

## How the figures were redrawn and placed

Copy the caption folder's `csv/`, `raw/` and top-level files into a scratch folder, then
`report.run(dataclasses.replace(study, fixed_conditions_in_caption=True), output_dir=scratch, compile_tex=False, only='figures_and_tables')`
(about 4 minutes per system, the three in parallel); for a box variant copy the main folder and run `report.run(study, ...)` with the same arguments.
Run with `MPLCONFIGDIR=/tmp/sqd-mpl PYTHONPATH=. .venv/bin/python` (never `uv run`). Copy `png`, `pdf` and `tex` of `benchmark/` and `ablations/` over the existing names, wherever each sits (top level or `didnt_make_the_final_cut/`); a name that changed replaces its predecessor in the same place.

## Status after the next session (2026-12-09 night to 12-10)

All three "Open now" items are done in code and in all six folders (caption and box variants of the three systems); nothing committed.

1. Fixed sectors + adaptive allocation arm: an arm key `left_out_when_fixed_conditions_in_caption = true` (on that arm in the five
   ablation blocks of the three TOMLs) is dropped by `benchmark_after_every_round.policy_blocks` when `fixed_conditions_in_caption` is on;
   an arm's own `note` joins the block's notes only when the arm is kept (the 14o note on this arm moved onto it). Caption files are
   named `..._expandingsectors_ablation_of_the_method_...` again (the `fixed_and_expandingsectors` caption files were replaced, none
   remain); box files keep `fixed_and_expandingsectors`. Test: `test_the_caption_variant_leaves_out_the_fixed_sectors_adaptive_allocation_arm_and_its_note`.
2. Bars: `plots.ERROR_BAR` and `AFTER_EVERY_ROUND_BARS` alpha .55, `CLUTTERED_CURVE_BARS` alpha .35.
3. Legend size: measured by font size, legends were at most the axis labels already, but [2Fe-2S] reached 1.00 (ablation, dimension),
   0.95 (benchmark, shots) and 0.94 (with baselines, dimension) of the smallest label; N2 and 14o were at most 0.86 and 0.90. A legend
   at the label's size looked larger. Now every legend is capped at `plots.LEGEND_SHARE_OF_THE_SMALLEST_AXIS_LABEL` = .85 of the
   smallest axis label (in `legends_no_larger_than_the_axis_labels` and `figure_legends.grouped`). The cap function also missed every
   in-panel legend (added with `ax.add_artist`, so `ax.get_legend()` is None); it now uses `fig.findobj(Legend)`.
4. Owner, same night: shorter caption legends, `Adaptive sectors and allocation` and `Adaptive sectors and allocation + uniform
   sampling` (`figure_legends.short_label`); placed in the caption folders' ablation figures.

Box folders also gained the `sampled_and_admitted` ablation figures (6 files each, added, top-level `ablations/`), which the 12-06
box redraw predated. Known, not fixed: `test_sqdlab_extension_points.py` (2 tests) fails because the untracked
`sqdlab/ablation_sampling.py` (12-08) registers families the pinned list does not include; the "constrained_layout not applied"
warning in the [2Fe-2S] redraw predates this session. In the N2 10o caption ablation (dimension), the third legend entry still wraps
in the middle panel.

## 2026-12-10, later: family-only redraw, unused figures off, fewer draws

- `--families a,b` with `--only figures_and_tables` redraws only those figure families, in place (`report.redraw_families`; also in the caption twin script; skill `.claude/skills/redraw-figures/`). Figures moved into `didnt_make_the_final_cut/` are written there; the tables, README and `all_figures.tex` stay.
- Figures the owner does not use are off in the three studies, through switches that default to drawn:
  - the inset variants (`_no_inset` stays);
  - one hyperparameter at a time;
  - the lowest-scored policy's score floor;
  - the per-state diagnostics ranked by exact weight.
- The 58 such figures already in the six report folders were left in place; list in `experiments/redraw_speed_and_figure_placement_2026-12-10/identity_check/stale_figures.txt`.
- `plots.fit_colliding_texts` draws only after a font change. Full redraws are 25-42 % faster. 636 of 648 PNGs are byte-identical; 12 differ by anti-aliasing or a one-pixel shift (README of that folder). No figure in `results/` was redrawn for this.
- Tests: 260 passed, 4 failed. The failures are older than these changes: the two pinned family lists (`ablation_sampling`), the below-the-floor triangle test (arrows since 12-09) and the 14o design that now joins the replicates 4-5 folder.
