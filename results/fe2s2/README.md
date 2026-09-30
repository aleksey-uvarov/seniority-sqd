# [2Fe--2S] (10e,10o): analysis report

Configuration: `fe2s2.toml`.

Historical data: output test.

Loaded 8445 diagonalized rows and 3559 sample-only rows. Analysis uses shots >= 10000.

These commands analyse existing results; UCJ reruns require `-f`. HCI calculations run only when a grid is declared.

## Benchmark qualifications

- QSENSE: 80 selected rows have unknown spin for the reported energy.

## Figures (44)

- [benchmark/error_vs_shots](figures/benchmark/error_vs_shots.pdf) ([png](figures/benchmark/error_vs_shots.png), [tex](figures/benchmark/error_vs_shots.tex)): Error of the declared headline scorers and best-reps UCJ-SQD against shots.

- [benchmark/error_vs_shots_all_scorers](figures/benchmark/error_vs_shots_all_scorers.pdf) ([png](figures/benchmark/error_vs_shots_all_scorers.png), [tex](figures/benchmark/error_vs_shots_all_scorers.tex)): Error of every scorer of the main-analysis subset and best-reps UCJ-SQD against shots.

- [benchmark/error_vs_dimension_all_scorers](figures/benchmark/error_vs_dimension_all_scorers.pdf) ([png](figures/benchmark/error_vs_dimension_all_scorers.png), [tex](figures/benchmark/error_vs_dimension_all_scorers.tex)): Error of every scorer of the main-analysis subset, best-reps UCJ-SQD and HCI against the diagonalized dimension, with the Hilbert-space and seniority-sector dimensions.

- [benchmark/error_vs_dimension_exact_pt_no_amplitude_access](figures/benchmark/error_vs_dimension_exact_pt_no_amplitude_access.pdf) ([png](figures/benchmark/error_vs_dimension_exact_pt_no_amplitude_access.png), [tex](figures/benchmark/error_vs_dimension_exact_pt_no_amplitude_access.tex)): Error of exact PT without amplitude access, best-reps UCJ-SQD and HCI against the diagonalized dimension, with the Hilbert-space and seniority-sector dimensions.

- [benchmark/dimension_vs_shots](figures/benchmark/dimension_vs_shots.pdf) ([png](figures/benchmark/dimension_vs_shots.png), [tex](figures/benchmark/dimension_vs_shots.tex)): Mean diagonalized dimension of the declared headline scorers against shots, with the Hilbert-space and seniority-sector dimensions.

- [benchmark/error_ratio_to_ucj](figures/benchmark/error_ratio_to_ucj.pdf) ([png](figures/benchmark/error_ratio_to_ucj.png), [tex](figures/benchmark/error_ratio_to_ucj.tex)): Best-reps UCJ error divided by the scorer error (above 1: the scorer is more accurate).

- [benchmark/ucj_reps](figures/benchmark/ucj_reps.pdf) ([png](figures/benchmark/ucj_reps.png), [tex](figures/benchmark/ucj_reps.tex)): Every UCJ-SQD reps, with and without the post-sampling rotation.

- [benchmark/hci_seeds](figures/benchmark/hci_seeds.pdf) ([png](figures/benchmark/hci_seeds.png), [tex](figures/benchmark/hci_seeds.tex)): HCI error against dimension for each seed and orbital frame; points are the declared thresholds.

- [benchmark/error_by_method_bars](figures/benchmark/error_by_method_bars.pdf) ([png](figures/benchmark/error_by_method_bars.png), [tex](figures/benchmark/error_by_method_bars.tex)): Geometric-mean error of every scorer of the main-analysis subset and of UCJ-SQD at each shot budget.

- [convergence/error_vs_shots](figures/convergence/error_vs_shots.pdf) ([png](figures/convergence/error_vs_shots.png), [tex](figures/convergence/error_vs_shots.tex)): Error against shots for every scorer and round count of each experiment of the main-analysis subset (one panel per experiment and system).

- [convergence/error_vs_dimension](figures/convergence/error_vs_dimension.pdf) ([png](figures/convergence/error_vs_dimension.png), [tex](figures/convergence/error_vs_dimension.tex)): Error against the diagonalized dimension for every scorer and round count of each experiment of the main-analysis subset (one panel per experiment and system).

- [ablations/ablation_amplitude_access](figures/ablations/ablation_amplitude_access.pdf) ([png](figures/ablations/ablation_amplitude_access.png), [tex](figures/ablations/ablation_amplitude_access.tex)): Exact PT with and without amplitude access.

- [ablations/ablation_seniority_set](figures/ablations/ablation_seniority_set.pdf) ([png](figures/ablations/ablation_seniority_set.png), [tex](figures/ablations/ablation_seniority_set.tex)): All seniority sectors against the restricted sets 6-8-10 and 8-10.

- [ablations/ablation_seniority_set_vs_dimension](figures/ablations/ablation_seniority_set_vs_dimension.pdf) ([png](figures/ablations/ablation_seniority_set_vs_dimension.png), [tex](figures/ablations/ablation_seniority_set_vs_dimension.tex)): All seniority sectors against the restricted sets 6-8-10 and 8-10. Error against the diagonalized dimension.

- [ablations/ablation_seniority_set_dimension](figures/ablations/ablation_seniority_set_dimension.pdf) ([png](figures/ablations/ablation_seniority_set_dimension.png), [tex](figures/ablations/ablation_seniority_set_dimension.tex)): All seniority sectors against the restricted sets 6-8-10 and 8-10. Diagonalized dimension against shots.

- [ablations/ablation_rotation](figures/ablations/ablation_rotation.pdf) ([png](figures/ablations/ablation_rotation.png), [tex](figures/ablations/ablation_rotation.tex)): Post-sampling orbital rotation (none, analytical 20 macro-iterations); exact PT, R = 9, MP2 angles.

- [ablations/ablation_window](figures/ablations/ablation_window.pdf) ([png](figures/ablations/ablation_window.png), [tex](figures/ablations/ablation_window.tex)): Leave-out window W = 1 against W = 3 (DMRG frame, full mode, no rotation).

- [ablations/ablation_window_vs_dimension](figures/ablations/ablation_window_vs_dimension.pdf) ([png](figures/ablations/ablation_window_vs_dimension.png), [tex](figures/ablations/ablation_window_vs_dimension.tex)): Leave-out window W = 1 against W = 3 (DMRG frame, full mode, no rotation). Error against the diagonalized dimension.

- [ablations/ablation_window_dimension](figures/ablations/ablation_window_dimension.pdf) ([png](figures/ablations/ablation_window_dimension.png), [tex](figures/ablations/ablation_window_dimension.tex)): Leave-out window W = 1 against W = 3 (DMRG frame, full mode, no rotation). Diagonalized dimension against shots.

- [ablations/effects_by_shots](figures/ablations/effects_by_shots.pdf) ([png](figures/ablations/effects_by_shots.png), [tex](figures/ablations/effects_by_shots.tex)): Fold change of the error of every declared ablation level against its reference, at each shot budget and row setting, by system, with the 95% interval over independent replicates.

- [ablations/forest](figures/ablations/forest.pdf) ([png](figures/ablations/forest.png), [tex](figures/ablations/forest.tex)): Every declared ablation: fold change of the error, OLS with replicate-clustered intervals and paired estimates.

- [ablations/residual_qq](figures/ablations/residual_qq.pdf) ([png](figures/ablations/residual_qq.png), [tex](figures/ablations/residual_qq.tex)): Normal Q-Q plots of each ablation OLS residuals.

- [diagnostics/comparison_rounds_by_scorer](figures/diagnostics/comparison_rounds_by_scorer.pdf) ([png](figures/diagnostics/comparison_rounds_by_scorer.png), [tex](figures/diagnostics/comparison_rounds_by_scorer.tex)): Error against shots at R = 3 and R = 9 for each adaptive scorer.

- [diagnostics/comparison_rounds_by_scorer_vs_dimension](figures/diagnostics/comparison_rounds_by_scorer_vs_dimension.pdf) ([png](figures/diagnostics/comparison_rounds_by_scorer_vs_dimension.png), [tex](figures/diagnostics/comparison_rounds_by_scorer_vs_dimension.tex)): Error against shots at R = 3 and R = 9 for each adaptive scorer. Error against the diagonalized dimension.

- [diagnostics/comparison_rounds_by_scorer_dimension](figures/diagnostics/comparison_rounds_by_scorer_dimension.pdf) ([png](figures/diagnostics/comparison_rounds_by_scorer_dimension.png), [tex](figures/diagnostics/comparison_rounds_by_scorer_dimension.tex)): Error against shots at R = 3 and R = 9 for each adaptive scorer. Diagonalized dimension against shots.

- [diagnostics/comparison_adaptive_scorers](figures/diagnostics/comparison_adaptive_scorers.pdf) ([png](figures/diagnostics/comparison_adaptive_scorers.png), [tex](figures/diagnostics/comparison_adaptive_scorers.tex)): Exact PT, MLE deflated PT and block leave-out against shots, at each round count.

- [diagnostics/comparison_adaptive_scorers_vs_dimension](figures/diagnostics/comparison_adaptive_scorers_vs_dimension.pdf) ([png](figures/diagnostics/comparison_adaptive_scorers_vs_dimension.png), [tex](figures/diagnostics/comparison_adaptive_scorers_vs_dimension.tex)): Exact PT, MLE deflated PT and block leave-out against shots, at each round count. Error against the diagonalized dimension.

- [diagnostics/comparison_adaptive_scorers_dimension](figures/diagnostics/comparison_adaptive_scorers_dimension.pdf) ([png](figures/diagnostics/comparison_adaptive_scorers_dimension.png), [tex](figures/diagnostics/comparison_adaptive_scorers_dimension.tex)): Exact PT, MLE deflated PT and block leave-out against shots, at each round count. Diagonalized dimension against shots.

- [diagnostics/comparison_good_turing](figures/diagnostics/comparison_good_turing.pdf) ([png](figures/diagnostics/comparison_good_turing.png), [tex](figures/diagnostics/comparison_good_turing.tex)): Good-Turing against maximum-likelihood deflation, over rounds, window and skipping unfunded states.

- [diagnostics/comparison_good_turing_vs_dimension](figures/diagnostics/comparison_good_turing_vs_dimension.pdf) ([png](figures/diagnostics/comparison_good_turing_vs_dimension.png), [tex](figures/diagnostics/comparison_good_turing_vs_dimension.tex)): Good-Turing against maximum-likelihood deflation, over rounds, window and skipping unfunded states. Error against the diagonalized dimension.

- [diagnostics/comparison_good_turing_dimension](figures/diagnostics/comparison_good_turing_dimension.pdf) ([png](figures/diagnostics/comparison_good_turing_dimension.png), [tex](figures/diagnostics/comparison_good_turing_dimension.tex)): Good-Turing against maximum-likelihood deflation, over rounds, window and skipping unfunded states. Diagonalized dimension against shots.

- [diagnostics/comparison_angle_source](figures/diagnostics/comparison_angle_source.pdf) ([png](figures/diagnostics/comparison_angle_source.png), [tex](figures/diagnostics/comparison_angle_source.tex)): EN-CSF, MP2 (FFP orbital energies) and EN pair-source angles for exact PT.

- [diagnostics/comparison_mp2_orbital_energies](figures/diagnostics/comparison_mp2_orbital_energies.pdf) ([png](figures/diagnostics/comparison_mp2_orbital_energies.png), [tex](figures/diagnostics/comparison_mp2_orbital_energies.tex)): MP2 angles from the FFP, ROHF and closed-shell (broken) orbital energies. Historical: the FFP energies are now forbidden.

- [diagnostics/comparison_orbital_frame](figures/diagnostics/comparison_orbital_frame.pdf) ([png](figures/diagnostics/comparison_orbital_frame.png), [tex](figures/diagnostics/comparison_orbital_frame.tex)): CASSCF against DMRG-rotated orbitals (MP2 angles, analytical rotation, R = 9).

- [diagnostics/comparison_orbital_frame_vs_dimension](figures/diagnostics/comparison_orbital_frame_vs_dimension.pdf) ([png](figures/diagnostics/comparison_orbital_frame_vs_dimension.png), [tex](figures/diagnostics/comparison_orbital_frame_vs_dimension.tex)): CASSCF against DMRG-rotated orbitals (MP2 angles, analytical rotation, R = 9). Error against the diagonalized dimension.

- [diagnostics/comparison_orbital_frame_dimension](figures/diagnostics/comparison_orbital_frame_dimension.pdf) ([png](figures/diagnostics/comparison_orbital_frame_dimension.png), [tex](figures/diagnostics/comparison_orbital_frame_dimension.tex)): CASSCF against DMRG-rotated orbitals (MP2 angles, analytical rotation, R = 9). Diagonalized dimension against shots.

- [diagnostics/round_shares](figures/diagnostics/round_shares.pdf) ([png](figures/diagnostics/round_shares.png), [tex](figures/diagnostics/round_shares.tex)): Per adaptive round: zero-score states and funded states that add no determinants (headline scorers).

- [diagnostics/state_allocation](figures/diagnostics/state_allocation.pdf) ([png](figures/diagnostics/state_allocation.png), [tex](figures/diagnostics/state_allocation.tex)): Score and cumulative shots of each state after the last round of the largest budget (states ranked, geometric mean / mean over replicates), against the uniform share.

- [diagnostics/seniority_shot_share](figures/diagnostics/seniority_shot_share.pdf) ([png](figures/diagnostics/seniority_shot_share.png), [tex](figures/diagnostics/seniority_shot_share.tex)): Share of the final cumulative shots per seniority sector, against uniform-over-states.

- [diagnostics/theta_tiers](figures/diagnostics/theta_tiers.pdf) ([png](figures/diagnostics/theta_tiers.png), [tex](figures/diagnostics/theta_tiers.tex)): EN-CSF angle assignments by tier (direct, donor, pool, discarded) per experiment.

- [diagnostics/runtime_vs_shots](figures/diagnostics/runtime_vs_shots.pdf) ([png](figures/diagnostics/runtime_vs_shots.png), [tex](figures/diagnostics/runtime_vs_shots.tex)): Wall time of a sample plus its processing against shots (headline scorers).

- [diagnostics/rotation_runtime](figures/diagnostics/rotation_runtime.pdf) ([png](figures/diagnostics/rotation_runtime.png), [tex](figures/diagnostics/rotation_runtime.tex)): Mean processing time per diagonalization against shots for each post-sampling rotation (pooled over scorers, rounds and experiments).

- [diagnostics/lognormality](figures/diagnostics/lognormality.pdf) ([png](figures/diagnostics/lognormality.png), [tex](figures/diagnostics/lognormality.tex)): Pooled normal Q-Q of standardized within-cell errors and log errors (descriptive).

- [diagnostics/seniority_weights](figures/diagnostics/seniority_weights.pdf) ([png](figures/diagnostics/seniority_weights.png), [tex](figures/diagnostics/seniority_weights.tex)): Probability weight in each seniority sector of the FCI ground state and of the DMRG ground states at low bond dimension, per orbital frame (bars; linear scale above, logarithmic below).

## Tables (29)

[all tables: source](tables/all_tables.tex) / [compiled](tables/all_tables.pdf)

- [ablation_amplitude_access](tables/ablation_amplitude_access.tex)

- [ablation_effects_by_shots](tables/ablation_effects_by_shots.tex)

- [ablation_rotation](tables/ablation_rotation.tex)

- [ablation_seniority_set](tables/ablation_seniority_set.tex)

- [ablation_tests](tables/ablation_tests.tex)

- [ablation_window](tables/ablation_window.tex)

- [comparison_adaptive_scorers](tables/comparison_adaptive_scorers.tex)

- [comparison_angle_source](tables/comparison_angle_source.tex)

- [comparison_good_turing](tables/comparison_good_turing.tex)

- [comparison_mp2_orbital_energies](tables/comparison_mp2_orbital_energies.tex)

- [comparison_orbital_frame](tables/comparison_orbital_frame.tex)

- [comparison_rounds_by_scorer](tables/comparison_rounds_by_scorer.tex)

- [dimension_at_accuracy](tables/dimension_at_accuracy.tex)

- [dimension_growth](tables/dimension_growth.tex)

- [headline](tables/headline.tex)

- [per_seniority_best](tables/per_seniority_best.tex)

- [power](tables/power.tex)

- [rotation_logs](tables/rotation_logs.tex)

- [runtime_by_rotation](tables/runtime_by_rotation.tex)

- [scorer_dimensions](tables/scorer_dimensions.tex)

- [scorers](tables/scorers.tex)

- [sector_shots](tables/sector_shots.tex)

- [seniority_weights](tables/seniority_weights.tex)

- [shots_to_accuracy](tables/shots_to_accuracy.tex)

- [software](tables/software.tex)

- [spin](tables/spin.tex)

- [theta_tiers](tables/theta_tiers.tex)

- [top_configurations](tables/top_configurations.tex)

- [ucj_reps](tables/ucj_reps.tex)

## Data

- `raw/<experiment>.csv`: every row the loader read from that experiment, before any filtering.

- `csv/`: the summaries every figure and table is drawn from (`ablation_by_shots.csv`, `ablation_pairs.csv`, `ablation_residuals.csv`, `ablation_tests.csv`, `cells.csv`, `curves.csv`, `dimension_at_accuracy.csv`, `figures_index.csv`, `hci.csv`, `hci_best.csv`, `hci_matched_dimension.csv`, `hci_trajectories.csv`, `headline_comparison.csv`, `headline_curves.csv`, `headline_ucj_best.csv`, `load_issues.csv`, `lognormality.csv`, `normality_qq_values.csv`, `parity_Fe2S2_CASSCF_orbs_pp_rot_summary.csv`, `round_issues.csv`, `round_metrics.csv`, `round_run_links.csv`, `runtime_by_rotation.csv`, `runtime_summary.csv`, `sector_shots.csv`, `sector_shots_summary.csv`, `seniority_weights.csv`, `spin.csv`, `state_allocation.csv`, `theta_tiers.csv`, `ucj_variants.csv`).
