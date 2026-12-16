# The owner's figure decisions: inventory (2026-11-23)

Made for part B of `docs/handoff_2026-11-23_error_bound_with_probability_and_figure_update.md` by a read-only pass over the memory folder
(M/ = `~/.claude/projects/-Users-rodrigo-Desktop-my-repos-seniority-sqd/memory/`) and the handoffs of 11-10 and 11-22 (section 1). Line
numbers are from 11-23. The check against the reports: `2026-11-23_figure_decisions_and_reports.md`.

| id | decision | date | source | scope |
|---|---|---|---|---|
| F1 | Families have readable names, no hashes; Gini/Spearman round metrics and the method×shots heat map dropped | 09-28 | M/project_sqdlab_rerun_decisions | all |
| F2 | `[[ablation]]` = one knob on/off; categorical variants are `[[comparison]]` (diagnostics/comparison_*, no tests); no forest plot | 09-29, 10-06 | M/project_sqdlab_figure_revision; M/project_sqdlab_pairing_and_captions_2026-10-06 | ablations, comparisons |
| F3 | Every figure has a .tex caption with provenance, a "Result" sentence, a contrast sentence for ablations | 09-29, 10-06 | same | all |
| F5 | Dimension lines: Hilbert space dotted black; each seniority set's full sectors dashed in its colour | 09-29 | M/project_sqdlab_rerun_decisions; figures.dimension_lines | dimension axes |
| F6 | Seniority-weight bars from DMRG (BD 10) | 09-29 | M/project_sqdlab_figure_revision | seniority_weights |
| F8 | UCJ-SQD reported unrotated, QSENSE after its rotation; captions say both | 09-29, 10-01 | M/feedback_reruns_and_deletion | benchmark |
| F9 | Benchmark exact PT without amplitude access | 10-01 | same | benchmark |
| F10 | Benchmark split per angle source, per scorer only on request | 10-01 | same | benchmark |
| F11 | HCI legend says what ε is | 10-03 | M/project_sqdlab_next_sweeps_2026-10-03 | HCI |
| F12 | R by line style (solid, dashed, dash-dot); dotted reserved for HCI and dimension lines | 10-03 | M/project_rounds_check_2026-10-03; plots.LINESTYLES | R curves |
| F13 | Names carry angle source and window; contrasts end _vs_shots/_vs_dimension; uniform grey (headline: F49) | 10-04 | same | contrasts |
| F14 | Errors clamped at the eigensolver tolerance (1e-8 Ha) | 10-06 | M/project_sqdlab_pairing_and_captions_2026-10-06 | error axes |
| F15 | Cuts: angles as curves; convergence, bars, dimension growth, sector shots dropped; statistical figures behind a flag | 10-06 | same | all |
| F16 | Non-adaptive uniform in every benchmark error figure; variants pair from `[benchmark.variants]` | 10-07 | M/project_n2_14o_benchmark | benchmark |
| F17 | UCJ split spins on; no "CCSD angles" in UCJ legends | 10-07/08 | same; M/feedback_ucj_split_spins_on | UCJ curves |
| F18 | Error against funded UCSF states, per-round E0, final as a star | 10-13 | M/project_energy_vs_funded_ucsf_states | funded-states figure |
| F19 | Notebook figures lean (frames overlaid, no explanatory markers, no DMRG) | 10-13..15 | M/feedback_lean_plots_and_precise_terms; M/project_local_seniority_sectors | notebooks |
| F20 | Coined terms defined; labels fact-checked | 10-08..15 | M/feedback_lean_plots_and_precise_terms; M/feedback_explain_shorthand | labels, captions |
| F21 | Never "oracle"; "exact PT (with/without amplitude access)" | 10-06 | M/feedback_no_oracle_for_exact_pt | all |
| F22 | With admission runs, line style tells the admission score | 10-16 | plots.ADMISSION_LINESTYLES (code only) | admission figures |
| F23 | Settings shared by every QSENSE curve once in the box; only sourced facts | 10-22, 11-18 | M/feedback_lean_plots_and_precise_terms; M/project_final_orchestrator_handoff | boxes |
| F24 | Legends: "sector admission scorer: …" then "shot allocation scorer: …" | 10-22, 10-25 | M/feedback_report_naming_and_legend_conventions | adaptive curves |
| F25 | Uniform names its sectors Ω ∈ {…} | 10-22, 10-25 | same | uniform curves |
| F26 | [2Fe-2S] UCJ option A only (RHF-CCSD UCJ, reopt frame) | 10-22, 10-25 | M/project_end_to_end_extension_2026-10-22 | [2Fe-2S] benchmark |
| F27 | HCI points labelled by threshold in headline dimension figures ([2Fe-2S]: 1e-3, 1e-4 only) | 10-22, 10-27 | figures.py; M/project_fe2s2_hci_gap_matched_dimension | headline dimension |
| F28 | HCI: no interpolation unless dense; quote bracketing points | 10-22/23 | same | captions |
| F29 | Per-condition values, not min–max ranges | 10-22 | M/feedback_per_condition_values_not_ranges | captions, tables |
| F30 | Round-score figures show D_res, D_2state and the allocation score; expected energy first-order only | 10-24 | M/project_state_fidelity_round_plots | round figures |
| F31 | Diagnostics: one figure per system ("more figures, not more panels") | 10-24 | same | diagnostics |
| F32 | Expected energy by round: one figure per R, a panel per stretch, stars after rotation; mean and median only | 10-24 | same | per-round state |
| F33 | File names start `<molecule>_<norb>o<nelec>e`, then the sector kind | 10-25 | M/feedback_report_naming_and_legend_conventions | all files |
| F34 | Legends never name EN-CSF angles (the box does) | 10-25 | same | all |
| F35 | Headline calls exact PT without amplitude access "PT" | 10-25 | same | headline |
| F36 | [2Fe-2S] boxes state the Hamiltonian source and basis | 10-25 | same | [2Fe-2S] |
| F37 | Legends no wider than the figure | 10-25 | same; plots.legend_below | all |
| F38 | One colour per seniority set; 6-8-10 vermilion | 10-25 | same | headline by set |
| F39 | Headline R ∈ {3, 9}: R = 9 only if it beats R = 3 in error and size | 10-25 | same | important_reruns |
| F40 | Reference lines named on the line, never in the legend (HCI keeps a legend entry) | 10-26 | M/feedback_legend_rule | all |
| F41 | A legend names only what tells its curves apart; the allocation scorer always stays | 10-26 | same | all |
| F42 | Replicate counts never in legends; exact, in box and caption | 10-26 | same | all |
| F43 | `fixed_conditions_in_caption` off; box-free copies are separate folders made by script | 10-26..11-18 | same; M/project_fixed_sector_curve_2026-10-26 | reports |
| F44 | Not adopted: legend-entry limit, splitting to shorten legends, 3-line box cap | 10-26 | M/feedback_legend_rule | all |
| F45 | Crowded figures split along a natural factor | 10-26 | M/feedback_lean_plots_and_precise_terms | multi-panel |
| F46 | Geometric means keep values ≤ 0: gap, triangles on the bottom axis, counts in caption | 10-26 | same; figures.geometric | GM curves |
| F47 | One text size: font_scale 1.4 | 10-26 | same | all |
| F48 | 14o headline R = 3 and 5 coloured apart | 10-26 | M/project_report_naming_regeneration_2026-10-25 | 14o headline |
| F49 | Headline: one vivid colour + marker per curve (palette in plots.HEADLINE_STYLES) | 10-26/27 | M/feedback_headline_palette_and_labels | headline |
| F50 | HCI pink (HF seed) and grey (AF seed) | 10-27 | same | HCI |
| F51 | "Fixed sectors Ω ∈ {0, 2, 4, 6}" label | 10-26/27 | same | headline |
| F52 | No silent switch to wide panels | 10-26/27 | same | all |
| F53 | One-panel legend 0.8×; multi-panel ≥ 2 columns, long entries broken | 10-27 | same | headline |
| F54 | No UCJ-SQD point at a budget where no QSENSE arm runs | 10-27 | same | benchmark |
| F55 | A new diagnostic of a quantity goes into the existing figure, not a new family | 10-27, 11-23 | M/feedback_lean_plots_and_precise_terms; M/project_preparation_quality_diagnostics | all |
| F56 | Whole-run 1 − F_prep as open pentagons at R + 0.25 | 10-27 | M/project_preparation_quality_diagnostics | infidelity by round |
| F57 | By-round baselines: UCJ circuit line named on the line, UCJ-SQD squares, nearest HCI diamonds | 10-27 | M/project_baseline_states_in_round_figures | per-round state |
| F58 | Per-round state families: headline scorer and angle reference only | 10-27 | M/project_preparation_quality_diagnostics | per-round state |
| F59 | Those families: no box, conditions in the caption as "Held fixed" | 10-28 | same | per-round state |
| F60 | Definitions in the plot: y axis "1 − F, F = …"; F_prep defined in the legend | 10-28 | same | infidelity |
| F61 | [2Fe-2S] HCI grid of about 10 points per seed; dotted line kept | 10-27 | M/project_fe2s2_hci_gap_matched_dimension | [2Fe-2S] headline |
| F62 | Units in every table header | 10-30 | M/feedback_lean_plots_and_precise_terms | tables |
| F63 | Ratios state numerator / denominator | 11-02 | same | tables, prose |
| F64 | QSENSE labels say uniform or adaptive (both steps) | 11-02 | same | legends |
| F65 | Flat draws in the headline as headline curves (green), box defines the axes | 11-10 | M/project_flat_draws_within_each_state; handoff 11-10 | headline |
| F66 | Relabel: "Uniform shot allocation over the states of Ω ∈ {…} (non-adaptive)", "Uniform over the active states" | 11-10 | same | all |
| F67 | [2Fe-2S] headline caption note (O-36; flat draws reach FCI from 1e6) | 11-10 | same | [2Fe-2S] headline |
| F68 | Headline R = 3 and 5; other headline curves R = 5 only | 11-11 | same; M/project_uniform_sectors_headline_curve | headline |
| F69 | [2Fe-2S] headline from 1e3 shots; UCJ from 1e4 | 11-11 | M/project_flat_draws_within_each_state | [2Fe-2S] headline |
| F70 | Angle-cap ablation: R = 3 and 5 overlaid, one colour per cap | 11-11 | M/project_angle_cap_magnitudes | archived study |
| F71 | Uniform-over-active curve orange ▶ at R = 5 | 11-12 | M/project_uniform_sectors_headline_curve | headline |
| F72, F73 | Pair-order and FCI-sampling study figures (experiments only) | 11-02..17 | M/project_cheap_pair_excitation_orders; M/project_fci_state_sampling_study | experiments |
| F74 | Every table and figure serves one decision | 11-20 | M/feedback_analysis_plans_state_the_decisions | new loop |
| F75 | Decision figures on absolute scales, ratios in tables | 11-20 | M/feedback_lean_plots_and_precise_terms | new loop |
| F76 | "Draw the geometric mean only, no per-seed lines" | 11-20 | same | decision figures |
| F77 | Compare with the headline only where it has data | 11-20 | same | decision figures |
| F78 | Trajectory figure: page picks, mean over seeds still running, rotated point, headline | 11-21 | M/project_factorial_grid_analysis | trajectories |
| F79 | Points of the same run always joined | 11-22 | M/feedback_lean_plots_and_precise_terms; handoff 11-22 §1 | all |
| F80 | A line joining different runs is said so in the caption; lines through b kept (11-23) | 11-22/23 | handoff 11-22 §1; M/project_verdict_session_2026-11-22 | new loop |
| F81 | Every shots axis says which shots it counts | 11-22 | same | new loop |
| F82 | No per-seed lines in paired decision figures ("ghost lines") | 11-23 | handoff 11-23 | paired decisions |
| F83 | Geometric mean for errors, arithmetic mean for shots and dimensions ("a cost adds up") | 11-23 | handoff 11-23; M/feedback_lean_plots_and_precise_terms | seed averages |
| F84 | The Hilbert-space dimension on every dimension axis | 11-23 | same | dimension axes |
| F85 | √ε lines (ε = δ²) in the ε1/ε2 figures; candidate replacement: the bound's lines | 11-23 | same | ε figures |
| F86 | Error over (b, ε1, ε2): heat maps and 3-D, owner to choose | 11-23 | same | grid surface |
| F87 | Verdict figure of both policies: no floor, no ε curves | 11-23 | M/project_verdict_session_2026-11-22 | experiments |

Superseded and dropped from the table: F4 (legend content, by F34/F42), F7 (UCJ baseline, by F26).

**Conflicts (later wins):** F76 vs F83 (geometric mean for errors, arithmetic for shots and dimensions); median vs mean shots (mean); the
in-panel reference legend vs F40 (named on the line); F4 vs F34/F42; F7 vs F26; uniform grey vs F49 (red in the headline, grey
elsewhere); HCI dark grey vs F50; font scale 1.15 vs 1.4; the [2Fe-2S] HCI "markers only" vs F61 (line kept); flat and fixed at R 3+5 vs
F68 (R = 5); F39 vs F48/F68 (scoped, not contradictory); F55 vs F86 (the requested figure wins); F23/F42 vs F59 (no box only in the
per-round state families); F44 vs F45. Open: the √ε lines vs the bound's lines (owner).

**Ambiguous readings:** A1 F76 (no points and bands, or only no per-seed lines); A2 F82 (paired decisions only, or every new-loop
figure); A3 F79 (join each seed, or the seed averages); A4 F84 (every family; at 14o the line stretches the axis); A5 F83 (also the
"median" in the nearest-HCI choice); A6 F81 (also the benchmark's "Shots" = N); A7 F62 (also axis labels and colour bars); A8 F63 (also
captions); A9 √ε1 has no unit meaning; A10 one figure per system (F31) vs a panel per system (F32) for a new family; A11/A12 F19 beyond
notebooks; A13 F43 for the paper; A14 heat maps vs 3-D; A15 "draw as is" for flat cells beyond the headline; A16 non-singlet HCI points at
14o 2.50 Å; A17 F77 (also blank ratios outside the range); A18 the date of F70 (11-11 in code, 11-12 in memory).

Sources not found: `docs/sqdlab_handoff_2026-09-29.md` and `docs/handoff_2026-10-01_sqdlab_report_revisions.md` (the latter exists as
`docs/unsolved/handoff_2026-10-01_sqdlab_report_revisions.md`; not read).
