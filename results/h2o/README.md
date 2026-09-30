# H$_2$O (cc-pVDZ, 6e,8o): analysis report

Configuration: `h2o.toml`.

Historical data: output test.

Loaded 7488 diagonalized rows and 0 sample-only rows. Analysis uses shots >= 1000.

These commands analyse existing results; UCJ reruns require `-f`. HCI calculations run only when a grid is declared.

## Benchmark qualifications

- QSENSE: 216 selected rows have unknown spin for the reported energy.

- Baseline coverage or replicate counts differ from QSENSE.

## Figures (29)

- [benchmark/error_vs_shots](figures/benchmark/error_vs_shots.pdf) ([png](figures/benchmark/error_vs_shots.png), [tex](figures/benchmark/error_vs_shots.tex)): Error of the declared headline scorers and best-reps UCJ-SQD against shots.

- [benchmark/error_vs_shots_all_scorers](figures/benchmark/error_vs_shots_all_scorers.pdf) ([png](figures/benchmark/error_vs_shots_all_scorers.png), [tex](figures/benchmark/error_vs_shots_all_scorers.tex)): Error of every scorer of the main-analysis subset and best-reps UCJ-SQD against shots.

- [benchmark/error_vs_dimension_all_scorers](figures/benchmark/error_vs_dimension_all_scorers.pdf) ([png](figures/benchmark/error_vs_dimension_all_scorers.png), [tex](figures/benchmark/error_vs_dimension_all_scorers.tex)): Error of every scorer of the main-analysis subset, best-reps UCJ-SQD and HCI against the diagonalized dimension, with the Hilbert-space and seniority-sector dimensions.

- [benchmark/dimension_vs_shots](figures/benchmark/dimension_vs_shots.pdf) ([png](figures/benchmark/dimension_vs_shots.png), [tex](figures/benchmark/dimension_vs_shots.tex)): Mean diagonalized dimension of the declared headline scorers against shots, with the Hilbert-space and seniority-sector dimensions.

- [benchmark/error_ratio_to_ucj](figures/benchmark/error_ratio_to_ucj.pdf) ([png](figures/benchmark/error_ratio_to_ucj.png), [tex](figures/benchmark/error_ratio_to_ucj.tex)): Best-reps UCJ error divided by the scorer error (above 1: the scorer is more accurate).

- [benchmark/ucj_reps](figures/benchmark/ucj_reps.pdf) ([png](figures/benchmark/ucj_reps.png), [tex](figures/benchmark/ucj_reps.tex)): Every UCJ-SQD reps, with and without the post-sampling rotation.

- [benchmark/error_by_method_bars](figures/benchmark/error_by_method_bars.pdf) ([png](figures/benchmark/error_by_method_bars.png), [tex](figures/benchmark/error_by_method_bars.tex)): Geometric-mean error of every scorer of the main-analysis subset and of UCJ-SQD at each shot budget.

- [convergence/error_vs_shots](figures/convergence/error_vs_shots.pdf) ([png](figures/convergence/error_vs_shots.png), [tex](figures/convergence/error_vs_shots.tex)): Error against shots for every scorer and round count of each experiment of the main-analysis subset (one panel per experiment and system).

- [convergence/error_vs_dimension](figures/convergence/error_vs_dimension.pdf) ([png](figures/convergence/error_vs_dimension.png), [tex](figures/convergence/error_vs_dimension.tex)): Error against the diagonalized dimension for every scorer and round count of each experiment of the main-analysis subset (one panel per experiment and system).

- [ablations/ablation_window](figures/ablations/ablation_window.pdf) ([png](figures/ablations/ablation_window.png), [tex](figures/ablations/ablation_window.tex)): Leave-out window W = 1 against W = 3.

- [ablations/ablation_window_vs_dimension](figures/ablations/ablation_window_vs_dimension.pdf) ([png](figures/ablations/ablation_window_vs_dimension.png), [tex](figures/ablations/ablation_window_vs_dimension.tex)): Leave-out window W = 1 against W = 3. Error against the diagonalized dimension.

- [ablations/ablation_window_dimension](figures/ablations/ablation_window_dimension.pdf) ([png](figures/ablations/ablation_window_dimension.png), [tex](figures/ablations/ablation_window_dimension.tex)): Leave-out window W = 1 against W = 3. Diagonalized dimension against shots.

- [ablations/ablation_beta](figures/ablations/ablation_beta.pdf) ([png](figures/ablations/ablation_beta.png), [tex](figures/ablations/ablation_beta.tex)): Leave-out inverse temperature beta = 0, 0.5, 1 and 2.

- [ablations/ablation_seniority_set](figures/ablations/ablation_seniority_set.pdf) ([png](figures/ablations/ablation_seniority_set.png), [tex](figures/ablations/ablation_seniority_set.tex)): Seniority sectors 0-2-4 against the restricted set 0-2.

- [ablations/ablation_seniority_set_vs_dimension](figures/ablations/ablation_seniority_set_vs_dimension.pdf) ([png](figures/ablations/ablation_seniority_set_vs_dimension.png), [tex](figures/ablations/ablation_seniority_set_vs_dimension.tex)): Seniority sectors 0-2-4 against the restricted set 0-2. Error against the diagonalized dimension.

- [ablations/ablation_seniority_set_dimension](figures/ablations/ablation_seniority_set_dimension.pdf) ([png](figures/ablations/ablation_seniority_set_dimension.png), [tex](figures/ablations/ablation_seniority_set_dimension.tex)): Seniority sectors 0-2-4 against the restricted set 0-2. Diagonalized dimension against shots.

- [ablations/ablation_spin_completion](figures/ablations/ablation_spin_completion.pdf) ([png](figures/ablations/ablation_spin_completion.png), [tex](figures/ablations/ablation_spin_completion.tex)): Spin completion of the processed sample (off against on).

- [ablations/effects_by_shots](figures/ablations/effects_by_shots.pdf) ([png](figures/ablations/effects_by_shots.png), [tex](figures/ablations/effects_by_shots.tex)): Fold change of the error of every declared ablation level against its reference, at each shot budget and row setting, by system, with the 95% interval over independent replicates.

- [ablations/forest](figures/ablations/forest.pdf) ([png](figures/ablations/forest.png), [tex](figures/ablations/forest.tex)): Every declared ablation: fold change of the error, OLS with replicate-clustered intervals and paired estimates.

- [ablations/residual_qq](figures/ablations/residual_qq.pdf) ([png](figures/ablations/residual_qq.png), [tex](figures/ablations/residual_qq.tex)): Normal Q-Q plots of each ablation OLS residuals.

- [diagnostics/comparison_rounds_by_scorer](figures/diagnostics/comparison_rounds_by_scorer.pdf) ([png](figures/diagnostics/comparison_rounds_by_scorer.png), [tex](figures/diagnostics/comparison_rounds_by_scorer.tex)): Error against shots at R = 3, 9 and 27 for each adaptive scorer.

- [diagnostics/comparison_rounds_by_scorer_vs_dimension](figures/diagnostics/comparison_rounds_by_scorer_vs_dimension.pdf) ([png](figures/diagnostics/comparison_rounds_by_scorer_vs_dimension.png), [tex](figures/diagnostics/comparison_rounds_by_scorer_vs_dimension.tex)): Error against shots at R = 3, 9 and 27 for each adaptive scorer. Error against the diagonalized dimension.

- [diagnostics/comparison_rounds_by_scorer_dimension](figures/diagnostics/comparison_rounds_by_scorer_dimension.pdf) ([png](figures/diagnostics/comparison_rounds_by_scorer_dimension.png), [tex](figures/diagnostics/comparison_rounds_by_scorer_dimension.tex)): Error against shots at R = 3, 9 and 27 for each adaptive scorer. Diagonalized dimension against shots.

- [diagnostics/comparison_adaptive_scorers](figures/diagnostics/comparison_adaptive_scorers.pdf) ([png](figures/diagnostics/comparison_adaptive_scorers.png), [tex](figures/diagnostics/comparison_adaptive_scorers.tex)): Exact PT, MLE deflated PT and block leave-out against shots, at each round count.

- [diagnostics/comparison_adaptive_scorers_vs_dimension](figures/diagnostics/comparison_adaptive_scorers_vs_dimension.pdf) ([png](figures/diagnostics/comparison_adaptive_scorers_vs_dimension.png), [tex](figures/diagnostics/comparison_adaptive_scorers_vs_dimension.tex)): Exact PT, MLE deflated PT and block leave-out against shots, at each round count. Error against the diagonalized dimension.

- [diagnostics/comparison_adaptive_scorers_dimension](figures/diagnostics/comparison_adaptive_scorers_dimension.pdf) ([png](figures/diagnostics/comparison_adaptive_scorers_dimension.png), [tex](figures/diagnostics/comparison_adaptive_scorers_dimension.tex)): Exact PT, MLE deflated PT and block leave-out against shots, at each round count. Diagonalized dimension against shots.

- [diagnostics/runtime_vs_shots](figures/diagnostics/runtime_vs_shots.pdf) ([png](figures/diagnostics/runtime_vs_shots.png), [tex](figures/diagnostics/runtime_vs_shots.tex)): Wall time of a sample plus its processing against shots (headline scorers).

- [diagnostics/lognormality](figures/diagnostics/lognormality.pdf) ([png](figures/diagnostics/lognormality.png), [tex](figures/diagnostics/lognormality.tex)): Pooled normal Q-Q of standardized within-cell errors and log errors (descriptive).

- [diagnostics/seniority_weights](figures/diagnostics/seniority_weights.pdf) ([png](figures/diagnostics/seniority_weights.png), [tex](figures/diagnostics/seniority_weights.tex)): Probability weight in each seniority sector of the FCI ground state and of the DMRG ground states at low bond dimension, per orbital frame (bars; linear scale above, logarithmic below).

## Tables (20)

[all tables: source](tables/all_tables.tex) / [compiled](tables/all_tables.pdf)

- [ablation_beta](tables/ablation_beta.tex)

- [ablation_effects_by_shots](tables/ablation_effects_by_shots.tex)

- [ablation_seniority_set](tables/ablation_seniority_set.tex)

- [ablation_spin_completion](tables/ablation_spin_completion.tex)

- [ablation_tests](tables/ablation_tests.tex)

- [ablation_window](tables/ablation_window.tex)

- [comparison_adaptive_scorers](tables/comparison_adaptive_scorers.tex)

- [comparison_rounds_by_scorer](tables/comparison_rounds_by_scorer.tex)

- [dimension_at_accuracy](tables/dimension_at_accuracy.tex)

- [dimension_growth](tables/dimension_growth.tex)

- [headline](tables/headline.tex)

- [power](tables/power.tex)

- [scorer_dimensions](tables/scorer_dimensions.tex)

- [scorers](tables/scorers.tex)

- [seniority_weights](tables/seniority_weights.tex)

- [shots_to_accuracy](tables/shots_to_accuracy.tex)

- [software](tables/software.tex)

- [spin](tables/spin.tex)

- [top_configurations](tables/top_configurations.tex)

- [ucj_reps](tables/ucj_reps.tex)

## Data

- `raw/<experiment>.csv`: every row the loader read from that experiment, before any filtering.

- `csv/`: the summaries every figure and table is drawn from (`ablation_by_shots.csv`, `ablation_pairs.csv`, `ablation_residuals.csv`, `ablation_tests.csv`, `cells.csv`, `curves.csv`, `dimension_at_accuracy.csv`, `figures_index.csv`, `hci.csv`, `hci_best.csv`, `hci_matched_dimension.csv`, `hci_trajectories.csv`, `headline_comparison.csv`, `headline_curves.csv`, `headline_ucj_best.csv`, `load_issues.csv`, `lognormality.csv`, `normality_qq_values.csv`, `round_issues.csv`, `round_metrics.csv`, `round_run_links.csv`, `runtime_by_rotation.csv`, `runtime_summary.csv`, `sector_shots.csv`, `sector_shots_summary.csv`, `seniority_weights.csv`, `spin.csv`, `state_allocation.csv`, `theta_tiers.csv`, `ucj_variants.csv`).
