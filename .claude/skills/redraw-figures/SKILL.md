---
name: redraw-figures
description: Redraw only the sqdlab report figures a request or a code change reaches (both report variants), not the whole report. Use when the owner asks to redraw specific plots, or after editing figure code (sqdlab/figures_*.py, plots.py, figure_legends.py).
---

# Redraw only the families a change reaches

A full report redraw takes 4-15 min per report. Redrawing the figure families that make the asked plots takes 24-63 s and gives pixel-identical PNGs (2026-12-10).

## 1. Name the families

Each figure comes from one `@figure_family` function. For the studies of runs decided during the run:

| Figure files (after the system prefix) | Folder | Family |
|---|---|---|
| `..._highest_scored_state_gets_b_..._vs_{dimension_no_inset,shots}` | `benchmark/` | `rounds_decided_during_the_run_benchmark_after_every_round` |
| `..._ablation_of_the_method[_with_baselines]_...`, `..._policies_...`, `..._scorers_...` | `ablations/`, `hyperparameter_tuning/` | `rounds_decided_during_the_run_policies_after_every_round` |
| `..._sampled_and_admitted_...` | `ablations/` | `ablation_sampling_figures` |
| `stopping_points*`, `error_against_shots_and_dimension_by_*` | `hyperparameter_tuning/` | `hyperparameter_tuning` |
| `round_scores`, `sector_*_round`, `error_vs_funded_ucsf_states`, `seniority_weights_*` | `diagnostics/` | `rounds_decided_during_the_run_setting_diagnostics` |
| `configurations_vs_*` | `rounds_decided_during_the_run/` | `rounds_decided_during_the_run_configurations` |
| `variance_shares`, `two_settings_*`, `rounds_run_by_*` | `rounds_decided_during_the_run/` | `rounds_decided_during_the_run_supporting_measures` |
| `error_over_b_epsilon_1_and_epsilon_2_*` | `rounds_decided_during_the_run/` | `rounds_decided_during_the_run_surfaces` |
| `error_by_round_vs_*` / `error_by_round_smallest_and_largest_b_*` | `rounds_decided_during_the_run/` | `..._trajectories` / `..._smallest_and_largest_b` |
| `factor_decision_*` / `factor_bars_*` / `scorer_ratio_bars_*` / `policy_decision_*` | `rounds_decided_during_the_run/` | `..._factor_decisions` / `..._factor_bars` / `..._scorer_ratios` / `..._policy_decisions` |

Otherwise grep a distinctive stem of the file name in `sqdlab/*.py` to find its `emit(...)` call, then follow it up to the `@figure_family` function. An unknown name passed to `--families` fails and lists every family.

An edit to a shared module (`plots.py`, `figure_legends.py`, `figures_shared.py`, `figures_benchmark_after_every_round.py`) reaches every family whose figures carry the changed text or behaviour. List all of them, not just the family the request names.

## 2. Redraw both variants

Never `uv run`. Pass every family in one comma-separated list:

```bash
MPLCONFIGDIR=/tmp/sqd-mpl PYTHONPATH=. .venv/bin/python -m sqdlab.report studies/<s>.toml --only figures_and_tables --families <f1>,<f2>
MPLCONFIGDIR=/tmp/sqd-mpl PYTHONPATH=. .venv/bin/python experiments/manuscript_datapoints_queue_2026-10-26/report_fixed_conditions_in_caption.py studies/<s>.toml --only figures_and_tables --families <f1>,<f2>
```

The three studies are `n2_10o_rounds_and_shots_decided_during_the_run_grid`, `fe2s2_10o_rounds_and_shots_decided_during_the_run_grid` and `n2_14o_window0-13_rounds_and_shots_decided_during_the_run`. Up to six redraws can run at once.

The redraw happens in place:
- Nothing is removed, and the tables, README and `all_figures.tex` stay as they are.
- A figure the owner moved into `didnt_make_the_final_cut/` is written there.
- It refuses when the CSVs are older than the run records. Then the full report is needed; ask first.
- A full report, or a caption redraw without `--families`, deletes `figures/` and every `didnt_make_the_final_cut/` in it. Afterwards, move the non-manuscript figures back as the table in `docs/20_CODE__ARCHITECTURE.md` ("Manuscript figures and `didnt_make_the_final_cut/`") says.
- `ablation_sampling_figures` also rewrites its two `*_sampling_*.csv` files.

## 3. Check and report

- The command prints every file it wrote. Look at the PNGs the request was about.
- A renamed figure leaves its old file behind. Name it to the owner, and delete it only when asked.
- Report the families redrawn, the folders, and the wall time.
