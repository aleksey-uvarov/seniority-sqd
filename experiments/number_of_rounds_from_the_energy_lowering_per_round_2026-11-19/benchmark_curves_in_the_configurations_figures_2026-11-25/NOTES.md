# Notes: benchmark curves in the configurations figures (report agent, 2026-11-25)

Running log of steps and findings, appended as the work goes. Task: `TASK.md` in this folder.

## Phase 1

- Step 0: read TASK.md in full. Started this file.
- Step 1 (01:40): read the 2026-11-24 README ("Reports"), architecture §3.12-3.14, the report-speed handoff, the benchmark agent's
  TASK.md (section 7: the `baseline_runs.csv` columns). Stored grid reports: CSVs written 2026-11-24 22:36-22:45, figures and tables
  redrawn 2026-11-25 01:01 (N2) / 01:04 (Fe2S2) after a `figures.py` edit at 01:00 (the extension drawn filled once its seeds equal the
  grid's). No `main.py` running at 01:37; the benchmark agent's pytest run was.
- Step 2: `scratch_report.py` (this folder): report + box-free twin into a scratch folder (`<scratch>/main`, `<scratch>/fixed_conditions_in_caption`;
  the twin as `report_fixed_conditions_in_caption.py --only figures_and_tables` makes it). Copied both caches (diff -rq identical) to
  `$SCRATCH/baseline/{n2,fe2s2}/main/cache` and started the BASELINE full reports (code unchanged), N2 then Fe2S2, one at a time.
  `$SCRATCH` = /private/tmp/claude-501/-Users-rodrigo-Desktop-my-repos-seniority-sqd/852d09a6-c438-46fe-b61c-22f522929c3d/scratchpad
- Step 3 (design, while the baseline runs; no sqdlab file edited until the Fe2S2 baseline process has imported its modules):
  - UCJ-SQD in phase 1 comes from the report's own `csv/ucj_variants.csv`, its `headline_best` rows (= `[benchmark.ucj.curve]`: reps 3,
    split spins on, declared frame; error before rotation): N2 5 seeds at 1e4-1e7 shots, dims 264-5,433, errors 5.5e-3-2.0e-2 Ha;
    [2Fe-2S] (reopt frame) dims 1,853-22,586, errors 0.14-0.23 Ha.
  - Found: `benchmark.run` picks `headline_best` per (system, shots) as the LOWEST-error source, it does not pool sources. So in phase 2,
    new UCJ experiment folders added as `driver = "ucj"` entries would NOT pool with the stored runs' seeds. Hence the source of each
    curve is declared explicitly and can be switched to the baseline agent's per-run table (which holds the stored UCJ runs too).
  - New module `sqdlab/benchmark_curves.py` (reader of `baseline_runs.csv` against the column list of the baseline agent's TASK.md §7,
    curve points, ratios). New test file `test_suite/test_sqdlab_benchmark_curves.py` + fixture `test_suite/data/baseline_runs_fixture.csv`:
    7 passed.
- Step 4: N2 baseline main report done (698 s, full report). `compare_reports.py` (this folder) stored vs baseline: 139 files identical
  (PDFs with their dates left out), 11 differ, none only on one side. The 11 (cells, normality_qq_values, round_runs, runtime_summary and
  the 8 `raw/` tables of QSENSE experiments) differ ONLY by one extra, all-empty column `rounds_policy_estimated_error_threshold` that the
  current tree adds (a registry knob; not my change: no sqdlab file had been edited); every other cell is identical (checked column by
  column on the parsed CSVs). So the stored reports predate that knob, and every later comparison of mine is against this scratch
  baseline from the current tree (which isolates my changes), with the stored-vs-baseline difference stated once.
- Step 5: Fe2S2 baseline done; stored vs baseline for Fe2S2 and both twins: the same single difference (the empty
  `rounds_policy_estimated_error_threshold` column) plus the twins' compiled `all_figures.pdf`/`all_tables.pdf` (tectonic output, not
  only dates). Everything else identical.
- Step 6 (code, after the Fe2S2 baseline process had imported its modules):
  - `config.py`: three new keys of `[rounds_decided_during_the_run]`, all off when absent: `benchmark_curves` (baseline -> "ucj_variants"
    or a table path; only ucj_sqd from "ucj_variants"; ucj_sqd needs `[benchmark.ucj.curve] reps`), `every_setting_table` (bool),
    `configurations_figures` ("one_figure" | "one_figure_per_system").
  - `rounds_decided_during_the_run.py`: `run` writes `csv/benchmark_curves.csv` + `csv/factorial_benchmark_ratios.csv` (with
    benchmark_curves; the table's errors checked against the report's E_ref) and `csv/factorial_every_setting.csv` (with
    every_setting_table; `every_setting`). Nothing new without the keys.
  - `figures.py`: `configuration_figures` reads `benchmark_curves.csv` when declared and draws each baseline
    (`benchmark_curves_drawn`), caption sentence + seed lines + box note (`benchmark_curves_text`); per-system figures and short
    epsilon_1 labels (`epsilon_1_text`) under `configurations_figures = "one_figure_per_system"`; a `{panels}` placeholder in both callers'
    captions (filled with the old words in the old layout).
  - `tables.py`: `rounds_decided_during_the_run_every_setting_table` (tables/.../every_setting.tex).
  - Tests: `test_sqdlab_figures.py` +3 (one end-to-end on the N2 grid study with a synthetic factorial), `test_sqdlab_rounds_decided_during_the_run.py`
    +2 (every_setting; the new keys' checks); all pass.
- Step 7: "no new keys" check: copies of the baseline main reports (no cache), `--only figures_and_tables` with the edited code and the
  UNCHANGED study files (scratch `nokeys/`), to compare with the baseline.
  Result: with the edited code and the unchanged studies, every figure (png, pdf without dates, tex), table and README of both reports and
  both twins is identical to the baseline; only the twins' tectonic-compiled `all_figures.pdf`/`all_tables.pdf` differ, as they already
  differ between the stored twins and the baseline twins (tectonic output is not byte-stable). "No default changes": holds for figures
  and tables; the csv files are untouched by construction (the new csv files are written only under the new keys) and are checked on
  the full "after" reports below.
- Step 8: study files edited (copies of both as they were: `study_files_before_2026-11-25/`): `configurations_figures =
  "one_figure_per_system"`, `every_setting_table = true`, `[rounds_decided_during_the_run.benchmark_curves]` ucj_sqd = "ucj_variants",
  random_cr = the baseline agent's `baseline_runs.csv` path (does not exist yet). `scratch_report.py --without-baseline-tables` reads no
  baseline table (in memory), so that the phase-1 "after" reports hold no baseline data whatever the baseline agent writes meanwhile.
  Started the full "after" reports (N2 then Fe2S2) into `$SCRATCH/after/`.
- Step 9 (legibility, prototyped on copies of the baseline csv files with `$SCRATCH/proto/proto_configurations.py`, which draws the
  configurations figures only): one figure per system (N2: three, a row of five sqrt(epsilon_2) panels each, panels 4.8 x 4.8 in) and
  the epsilon_1 labels by the power of ten alone were not enough: in the crowded N2 panels the labels still sat on other lines' points.
  Added `figures.place_labels_with_leaders` (only for these labels, gid `label_with_a_leader`; `plots.place_point_labels` untouched):
  each label tries rings of places around its point (6-85 pt, every 20 degrees), scored by the drawn points under the label (markers,
  line segments, error bars), the points its leader crosses, overlaps with texts, earlier labels and leaders, leaders that cross, and a
  small cost per distance; a thin leader joins it to its point. First attempt failed because an annotation's window extent includes
  its arrow (fixed: `Text.get_window_extent` of the text alone). Looked at the N2 1.10/2.50 and [2Fe-2S] figures: labels readable,
  leaders do not cross. The legend's thin-line entry says "(the same runs stopped later; the numbers on one line per panel: epsilon_1
  in Ha)" (inside the parentheses, so `plots.shared_legend_parts` keeps it in the legend).
- Tests: 358 passed across every `test_sqdlab_*` file except `test_sqdlab_sweep.py` (not run: sweeps running). New tests: 7 in
  `test_sqdlab_benchmark_curves.py`, 3 in `test_sqdlab_figures.py`, 2 in `test_sqdlab_rounds_decided_during_the_run.py`, 1 in
  `test_sqdlab_tables.py`.
- After N2 report (in progress) wrote `benchmark_curves.csv` (12 UCJ-SQD points, 5 seeds each), `factorial_benchmark_ratios.csv`
  (12,600 runs; UCJ-SQD ratio at the same dimension for 4,462, at the same shots for 9,111; random-CR none), `factorial_every_setting.csv`
  (828 rows = 3 systems x (108 grid + 168 extension) settings). Highest-scored policy over UCJ-SQD at the same dimension: max 1.24, 75th
  percentile 0.35; the lowest-scored policy reaches 15.5 (runs with 0.088 Ha errors at 2.50 A).
- Step 10: full "after" reports done (N2 main 12 min, Fe2S2 main 165 s; twins compiled with tectonic, exit 0). Figures and tables then
  redrawn (`--only figures_and_tables`) with the final figure code (the leader labels and a caption sentence on them came after the full
  run had imported its modules), and once more after shortening the every-setting table's headers (it overflowed the landscape page by
  296 pt; the report's existing tables overflow by up to 913 pt).
- Step 11: comparison baseline vs after (`compare_reports.py`, outputs `comparison_baseline_vs_after_{n2,fe2s2}_{main,fixed_conditions_in_caption}.txt`
  in this folder): EVERY existing csv and raw file identical, byte for byte; every other figure, table and note identical (PDFs without
  their dates). Differences: (a) the configurations figures: N2 the 2 figures (6 files) replaced by 6 per-geometry figures (18 files,
  `..._configurations_vs_{shots,dimension}_en_csf_{1_10,1_50,2_50}`); [2Fe-2S] the 2 figures redrawn under their names; (b) new:
  `csv/*_benchmark_curves.csv`, `csv/*_factorial_benchmark_ratios.csv`, `csv/*_factorial_every_setting.csv`,
  `tables/rounds_decided_during_the_run/*_every_setting.tex`; (c) the indexes that list them: README.md, `*_all_figures.tex`,
  `*_all_tables.tex`; (d) twins only: the compiled `all_figures.pdf`/`all_tables.pdf` and their `.log` (tectonic).
- Looked at all 16 PNGs (8 main, 8 twins): readable; the epsilon_1 labels sit off the crowd with leaders; UCJ-SQD black squares at
  1-2e-2 Ha (N2; at 1.50 A it runs through the light b = 100 points) and 0.14-0.23 Ha ([2Fe-2S], the axis reaches 0.3 Ha); the box says
  "UCJ-SQD and HCI: energies without orbital rotation" and "Seeds, UCJ-SQD: 5 at each shot budget"; the caption says Random-CR is not
  drawn (no data yet).
- Step 12 (preview of phase 2, scratch only): the baseline agent's random-CR production is complete on disk (336 runs x 6 iterations,
  2,016 rows; built with its own `random_cr_rows` into `$SCRATCH/preview/baseline_runs_preview.csv`, nothing written in its folder; its
  `ucj_rows()` stops today on a stored UCJ csv: "SDs_final 252 is not a multiple of n_alpha 38", its business). `benchmark_curves.curves`
  read it without change: errors equal energy - E_ref of the reports (the check passes; its E_REF equal the reports' E_ref digit for
  digit). Random-CR (7 seeds) reaches the whole space (63,504) at 5,000-10,000 draws, errors at the solver floor (1e-8 Ha, drawn at it,
  as every error of the reports); at the same dimension QSENSE's error over random-CR's: median 0.009 (N2); at the same shots the ratio
  is meaningless (median 1.7e4: random-CR diagonalizes the whole space after a few thousand draws). The preview figures
  (`$SCRATCH/preview/n2/figures/...`) draw it (green triangles, dash-dot); on the shots axis the y range then reaches 1e-8 and the
  QSENSE crowd gets thinner: a phase-2 legibility question.
  Code after the preview: the caption says "an error below the eigensolver tolerance (1e-8 Ha) drawn at it" when a drawn baseline
  point sits there; `report.redraw` also refuses when a declared baseline table is newer than the csv files (`why_not_redrawn(...,
  inputs=)`, test added in `test_sqdlab_reporting.py`). Neither changes the phase-1 outputs (no table read, UCJ never at the floor).
- Step 13 (final checks, 2026-11-25 ~02:50): every `test_sqdlab_*` file except the sweep tests: 358 passed (after the last edits). The
  whole suite without `test_sqdlab_sweep.py`: 1,012 passed, 3 skipped, 3 failed, all three in `test_random_cr_sqd.py` (the baseline
  agent's pooled-strings stretch arm in `random_cr_sqd.py`, not sqdlab). `import sqdlab.sweep, sqdlab.report` works. Nothing written
  under `results/`; no git command that changes anything.
- End of phase 1. Waiting for the main session.

## Phase 2 (main session's message, 2026-11-25)

- Step P0: phase 2 started on the main session's message: the 1e-12 runs (1,120, 7 seeds, both scorers) and `baseline_runs.csv`
  (4,200 rows: random_cr 2,016, pooled 2,016, ucj_sqd 168) are ready; no sweep running. To do: eps1 = 1e-12 as an extension level;
  ucj_sqd from the table; random_cr drawn, pooled arm in the CSVs only (not drawn); random-CR on the shots axis kept to the range of the
  other curves with an on-the-line label; scratch first, then in place; the "fixed sectors" title of the preview; by-round figures at up
  to 128 rounds; tests (whole suite).
- Step P1 (study files; copies as they were before phase 2: `study_files_before_phase_2/`): both grid studies get the two 1e-12
  experiments as `dir` entries (labels "Highest-scored state gets $b$, {exact PT | residual norm not squared}: $\epsilon_1$ = 1e-12 Ha
  (extension, 2026-11-25)"), `1e-12` appended to the epsilon_1 factor's `extension_levels`, both experiment names appended to the
  highest-scored design's `extension_experiments`; `ucj_sqd` and `random_cr` and `random_cr_pooled_alpha_and_beta_strings` read from
  `baseline_runs.csv`; new key `benchmark_curves_drawn = ["ucj_sqd", "random_cr"]` (the pooled arm in the csv files only).
- Step P2 (code): `config.py` accepts and checks `benchmark_curves_drawn` (a list of declared curves; every declared one when absent);
  `benchmark_curves.drawn(study)`; `figures.configuration_figures` draws only the drawn curves, draws random-CR last and, on the shots
  axis, keeps each row of panels to the range of everything else (`keep_the_frame`, 4 % log margin) and labels random-CR on the line
  where it leaves (`label_where_it_leaves`: "Random-CR: the whole Hilbert space (63,504 determinants) from 5,000 draws", the first budget
  whose mean dimension is within 0.1 % of the space); the caption names the csv-only curves and, on the shots axis, per system the
  mean random-CR dimension at 1,000 draws and where it reaches the whole space (`random_cr_text`). The every-setting table shows the
  drawn curves' ratios; the pooled arm's are in the csv. Tests: +2 in `test_sqdlab_figures.py`, +1 case in the rounds test.
- Step P3 ("fixed sectors" in my phase-1 preview titles): it came from my scratch scripts (`$SCRATCH/proto/proto_configurations.py`,
  `$SCRATCH/preview/preview_figures.py`), which called the figure function directly without the module state `figures.run` sets
  (`_SECTOR_KINDS`, from `analysis.sector_kind_by_condition`); with an empty map `analysis.sector_kinds` falls back to "fixed" for an
  experiment it does not know (an existing fallback, not changed: a default old reports depend on). No report path produced it: the
  phase-1 scratch reports (through `figures.run`) say "expanding sectors" and are named `expandingsectors`; no file named
  `*fixedsectors*` exists in the four stored grid report folders.
- Step P4: final scratch reports (full, from copies of the stored caches; no `--without-baseline-tables`) into `$SCRATCH/final/`, N2 and
  [2Fe-2S] in parallel (no sweep running).
- Step P5 (final scratch reports, `$SCRATCH/final/{n2,fe2s2}/{main,fixed_conditions_in_caption}`): full reports N2 682 s, [2Fe-2S] 139 s
  (in parallel, no sweep running). Both twins failed: my phase-2 edit of `report.redraw` named a local list `tables`, hiding the tables
  module (AttributeError in `--only figures_and_tables`). Fixed (`baseline_tables`), guard test added in `test_sqdlab_reporting.py`;
  `scratch_report.py --twin-only` added. After the last figure edits (the random-CR label beside its exit or in a bottom corner,
  wherever it covers the fewest points): N2 redraw 79 s + twin 78 s; [2Fe-2S] redraw about 70 s, twin 32 s.
- Step P6 (comparison with the stored reports; `phase2_comparison_stored_vs_regenerated_*.txt` by file and sha256,
  `phase2_csv_groups_stored_vs_regenerated_*.txt` by csv content, from `classify_csv_differences.py`), the same in all four folders:
  - identical csv: 17 (factorial_runs, factorial_decision_effects, error_bound_runs, hci, ucj_variants, replicates, ...);
  - the empty column only: the 7 `raw/` tables of the stored QSENSE experiments;
  - run ids renumbered only: `round_score_histogram`;
  - new rows (every stored row present): cells (+120 N2 / +40), dimension_at_accuracy, factorial_extension_runs (+840 / +280),
    normality_qq_values, round_metrics, round_run_links, round_runs, round_score_statistics, runtime_summary, sector_shots, spin_fractions;
    four of them (cells, normality_qq_values, round_runs, runtime_summary) also carry the empty column;
  - other: `factorial_extension_decision_effects` (every stored row's key present; p_bh differs in most rows: Benjamini-Hochberg over more
    rows; 360 N2 / 100 [2Fe-2S] rows of D7's unsplit pairs changed in pairs, effect and interval, because those rows pool over the
    epsilon_1 levels of the pairs that hold an extension run, now including 1e-12; 52 N2 / 3 [2Fe-2S] verdicts changed);
  - new files: benchmark_curves, factorial_benchmark_ratios, factorial_every_setting, the two raw tables of the 1e-12 experiments,
    tables/.../every_setting.tex; N2: 6 per-geometry configurations figures (18 files) replace the 2 (6 files);
  - other non-csv changes: README, `*_diagnostics.md` (load-issue counts; log-normality rejections N2 187 -> 157, [2Fe-2S] 39 -> 45),
    `*_all_figures.tex` (N2), `*_all_tables.tex`, `dimension_at_accuracy.tex` (+rows), the two `*_extension.tex` decision tables, the
    configurations figures; twins also their tectonic pdf/log. Every by-round figure is byte-identical to the stored one: the trajectory
    figures read the grid's own experiments, so the 1e-12 runs (up to 128 rounds) enter only the round tables.
- Step P7 (in place): `rsync -a` (no delete) of each scratch folder onto `results/{n2,fe2s2}/rounds_and_shots_decided_during_the_run_grid{,_fixed_conditions_in_caption}`
  (instead of running `sqdlab.report` in place, which removes the generated folders first and would delete the stale files); the
  copies compared equal to the scratch folders; new round-table cache entries added (N2 11,804, [2Fe-2S] 4,081 files), none changed.
  Stale files left in place (the regenerated reports no longer write them): in both N2 folders the six
  `figures/rounds_decided_during_the_run/n2_10o10e_expandingsectors_configurations_vs_{dimension,shots}_en_csf.{pdf,png,tex}`; none for
  [2Fe-2S]. `report.why_not_redrawn` accepts all four folders (a figures-only redraw would run).
- Step P8 (tests): the touched sqdlab test files (benchmark_curves, figures, tables, rounds_decided_during_the_run, reporting): 104
  passed. The whole suite (`pytest test_suite -q -p no:cacheprovider`, sweep tests included): 1,041 passed, 3 skipped, 0 failed.
- Step P9 (figures looked at, all PNGs of the four folders): every configurations figure has seven epsilon_1 levels (1e-1 .. 1e-12),
  UCJ-SQD from 1e2 shots (7 seeds) and random-CR (green, dash-dot); on the shots axis the panels keep the other curves' range and the
  random-CR label sits by its exit (bottom) or, where data crowd it ([2Fe-2S] sqrt(eps2) = 1e-4), in the panel's bottom-left corner
  with a leader. Against the dimension random-CR runs to the Hilbert-space line and down to 1e-8 Ha (the solver floor); there the y
  axis gains about two decades on [2Fe-2S] (not framed: the main session asked for the shots axis only). The epsilon_1 leaders get long
  in the crowded N2 dimension panels but stay readable.
- End of phase 2.

## Phase 3 (main session's message, 2026-11-25): diagnostic figures for one setting of the new-loop grid, shots and remaining exact weight per state

- Step D0: owner: "a set of diagnostic plots for these runs as well, like the previous sqdlab runs ... the number of shots per state per
  run and the remaining CI weight per state per run". Setting: highest-scored policy, exact PT, sqrt(D_res) > 1e-2 Ha, b = 1e4,
  epsilon_1 = 1e-2 Ha, 7 seeds, four systems (2026-11-24 extension runs). Remaining weight = the FCI vector's weight on each UCSF
  state's determinants that the run never diagonalized. Limits: do not edit standard_sqd.py, parameter_sweep_standard_sqd.py,
  sqdlab/{registry,sweep,layout,load,columns,benchmark}.py (another agent); no docs; scratch only; only the touched test files.
- Step D1 (what the older reports draw): `figures.diagnostics` (not called for a study with `[rounds_decided_during_the_run]`) draws spin,
  seniority_weights, error_vs_funded_ucsf_states, sector_rounds (shots and new determinants per round and sector), round_score_statistics
  and round_score_distribution (headline experiment, one figure per R), and, behind `[diagnostics]` flags, round_shares, seniority_shares,
  runtime, lognormality and the state analyses. Every round figure reads `store.read_rounds`, which drops the runs that end by a
  threshold, and selects by R and by the largest budget N: neither exists for these runs. round_score_histogram.csv keeps the headline
  experiment's runs only.
- Step D2 (code): new `sqdlab/setting_diagnostics.py` (selection by `held`, `FrameWeights` from the cached FCI vector, per run and state
  shots, exact weight, missing weight from the run's final_state npz via `error_bound_runs.run_files`, per-run checks, the round-score
  histogram of the setting's runs). `config.py` checks `[[rounds_decided_during_the_run.setting_diagnostics]]` (name, title, design,
  held: one declared or extension level per factor of the design, remaining_exact_weight bool). `rounds_decided_during_the_run.run`
  writes `csv/setting_diagnostics_{states,runs,score_histogram}.csv` when declared. `figures.rounds_decided_during_the_run_setting_diagnostics`
  draws per system: shots per state, remaining exact weight per state, round scores, round-score distribution, error against funded
  states (spin in the caption), sector shots and new determinants per round; then the FCI/DMRG seniority weights (existing function).
  Zeros go to a band at the bottom labelled 0 (`zero_band`), never as small values.
- Findings: every state list a run writes (ucsf_states) covers the patterns that carry FCI weight at N2 1.10 and 1.50 Å, but not all at
  N2 2.50 Å (unlisted weight 1.5e-7 to 7.9e-7 per run: the seniority-10 pattern, 1.2e-7, and two or three seniority-8 ones) and
  [2Fe-2S] (3.9e-6, 46 of 512 patterns unlisted); so "exact weights sum to 1 over the run's listed states" fails there by that much; the
  figure counts an unlisted state as no shots and all its weight missing. Every other check passes in every run (shots sum, funded
  states, partition, missing = 1 - inside - unlisted, every diagonalized determinant in a listed state, final state in the sampling
  frame). [2Fe-2S]: the 7 seeds are identical at this setting (57,002 shots, 2,732 determinants, weight inside 0.98706).
- A slip: for about a minute `sqdlab/figures.py` had a syntax error (an edit of a caption string), fixed at once; `import sqdlab.report`
  checked after.
- Step D3: the other agent's in-progress edits (`sqdlab/benchmark.py`, `load.py`, `columns.py`: a new UCJ column `pool_alpha_and_beta_strings`)
  make `--only figures_and_tables` fail on the stored csv files (KeyError in `dimension_comparison`); full reports work. Fe2S2 full
  scratch reports with and without the new key (`scratch_report.py --without-setting-diagnostics`): without vs with = only the 3 new csv,
  the 24 new figure files (8 figures) and the README/all_figures index; stored vs without = only the UCJ files the other agent's edits
  change (ucj_variants, replicates, headline_comparison, dimension_at_accuracy, the UCJ raw table, fairness_manifest).
- Step D4 (scratch reports `$SCRATCH/phase3/{n2,fe2s2}_{key,nokey}/{main,fixed_conditions_in_caption}`, full; then figures redrawn
  with the final code): wall time N2 561 s + twin 99 s (key), 550 + 92 s (no key); [2Fe-2S] 90 + 35 s, 87 + 33 s; redraws N2 95 + 92 s,
  [2Fe-2S] 72 s. Without vs with the key (`phase3_comparison_without_vs_with_the_key_*.txt`): identical except the 3 new csv files, the
  new figures (N2 24 figures = 72 files, [2Fe-2S] 8 = 24 files; seniority weights included) and the README / all_figures index (twins:
  also the tectonic pdf/log). Stored vs without the key: only the UCJ files the other agent's in-progress sqdlab edits change.
  CSV rows: N2 states 10,752 (21 runs x 512 patterns), runs 21, score histogram 2,020; [2Fe-2S] 3,584, 7, 616.
- Fixed after looking: zeros in a band labelled 0 at the bottom (not markers on the axis), one colour per seniority in every figure
  (viridis over 0..10), the listed-state count in the error-vs-funded figure from the ucsf_states files (round tables count the
  candidates of a round, not the states). All 40 PNGs (4 systems x 8, main and twin) looked at.
- Tests: touched sqdlab files 111 passed (new `test_sqdlab_setting_diagnostics.py`: 7). Whole suite not run (other agent mid-edit).
- End of phase 3.

## Phase 4 (main session's message, 2026-11-25): pooled baselines drawn, UCJ from 1e3 shots, the new UCJ column, regeneration in place

- Step Q0: owner: the UCJ samples diagonalized in the pooled product too, figures redrawn with it; the 1e2-shot UCJ-SQD point removed.
  To do: draw `ucj_sqd_pooled_alpha_and_beta_strings` and `random_cr_pooled_alpha_and_beta_strings` (legend names unchanged), A x B in
  the csv only; UCJ curves from 1e3 shots by an explicit study key; the column `pool_alpha_and_beta_strings` in the report code
  (absent = off; no id change when off; pooled and A x B never averaged; a study with both must pin it); regenerate in place.
- Step Q1 (code): `benchmark.py`: `POOLED`, `with_ucj_pooling` (a UCJ table without the column reads False; text read back as bool),
  `ucj_curve_name` (the token `poolalphaandbetastrings` only when on: no A x B curve id changes), `pooling_pinned` (a study whose UCJ
  rows hold both stops unless `[benchmark.ucj]` / `[benchmark.ucj.curve]` names the column), `ucj_role` and `role_points` apply the
  fill. `dimension_comparison.py`: curve ids by `ucj_curve_name`, label ", strings pooled". `tables.py` baseline_tables: pooled rows
  apart, a "Strings pooled" column only when some row is pooled. `figures.py`: `ucj_names` / `ucj_reps` keep pooled rows apart and
  name them. `baseline_states.py`: fills the column; a pooled run is listed as an issue and not rebuilt (ucj_sqd_state rebuilds A x B
  only). `benchmark_curves.py`: the fourth baseline `ucj_sqd_pooled_alpha_and_beta_strings`; names: the pooled arms "UCJ-SQD" and
  "Random-CR (uniform random bitstrings + configuration recovery)", the A x B arms "..., A x B (alpha and beta strings apart)";
  `smallest_shots` from the new key `benchmark_curves_smallest_shots` (applied in `curves`, so to the figures and ratios alike).
  `config.py` checks the key. Caption: per curve its product (U x U, the published recipe; or A x B), its shot range and the key.
- Step Q2 (studies; copies before: `study_files_before_phase_4/`): `ucj_sqd_pooled_alpha_and_beta_strings` declared from the table;
  `benchmark_curves_drawn = ["ucj_sqd_pooled_alpha_and_beta_strings", "random_cr_pooled_alpha_and_beta_strings"]`;
  `benchmark_curves_smallest_shots = { ucj_sqd = 1000, ucj_sqd_pooled_alpha_and_beta_strings = 1000 }`.
- Tests: 6 new in `test_sqdlab_benchmark_curves.py`; the phase-1/2 figure, table and key tests updated to the pooled names; the
  related files 147 passed. Scratch reports started into `$SCRATCH/phase4/`.
- Step Q3 (scratch reports `$SCRATCH/phase4/{n2,fe2s2}`, full, in parallel): N2 470 s + twin 92 s (564 s wall), [2Fe-2S] 90 s + 38 s
  (129 s). Then two figures-only redraws (the random-CR exit label: more places on the panel's sides; a curve that crosses the panel
  between two points is labelled where it leaves, one that passes outside it altogether in a corner saying so): N2 97 + 92 s,
  [2Fe-2S] 40 + 35 s. The figures-only redraws ran on the regenerated folders.
- Step Q4 (comparison with the stored reports; `phase4_comparison_stored_vs_regenerated_*.txt`, `phase4_csv_groups_stored_vs_regenerated_*.txt`;
  `classify_csv_differences.py` now also treats `pool_alpha_and_beta_strings` all False (empty where a QSENSE budget has no UCJ row) as
  "new column only"), the same in all four folders:
  - new UCJ column only: ucj_variants, replicates, headline_comparison, the UCJ raw table; fairness_manifest.json (4 / 12 lines: the
    column in the UCJ selection records);
  - new files: the three setting_diagnostics csv files and the diagnostics figures (N2 24 figures = 72 files, [2Fe-2S] 8 = 24 files;
    byte-identical to phase 3's);
  - other: benchmark_curves.csv (N2 90 -> 102 rows: 15 pooled UCJ rows added, the 3 A x B UCJ rows at 1e2 shots left out; [2Fe-2S] 30 ->
    34: 5 added, 1 left out); factorial_benchmark_ratios.csv and factorial_every_setting.csv (two / four new pooled UCJ columns; every
    existing column numerically identical except the A x B UCJ ratio at the same shots, missing now for the runs whose shots lie between
    the 1e2 and 1e3 budgets: N2 310 runs, [2Fe-2S] 230, and its geometric means over fewer seeds in the every-setting table: N2 28
    settings, [2Fe-2S] 4; the text of some numbers differs in the last digit's formatting only); the configurations figures (all 8);
    every_setting.tex; README and index files; twins: the tectonic pdf/log.
  - Every other csv identical byte for byte. No stale file: the six old single N2 configurations files of phase 2 are no longer in
    `results/` (removed by someone else after phase 2), and the regenerated reports write every file the stored ones held.
- Ratio movement (`ratio_movement_phase_4.py`, output `ratio_movement_phase_4.txt`): medians over the exact-PT settings of the
  every-setting table, QSENSE / baseline at the same dimension: drawn UCJ-SQD A x B (stored) -> pooled: N2 1.10 0.125 -> 0.106, 1.50
  0.202 -> 0.168, 2.50 0.304 -> 0.295, [2Fe-2S] 0.00287 -> 0.00287; drawn random-CR A x B -> pooled: 0.0134 -> 0.0157, 0.0102 -> 0.0117,
  0.0069 -> 0.0063, 0.0431 -> 0.0082. Removing the 1e2-shot UCJ point left the A x B UCJ ratio at the same dimension unchanged.
- Step Q5: copied onto `results/{n2,fe2s2}/rounds_and_shots_decided_during_the_run_grid{,_fixed_conditions_in_caption}` with `rsync -a`
  (no delete); all four equal the scratch folders; `report.why_not_redrawn` accepts all four. A figures-only redraw of copies of the
  in-place folders started (`$SCRATCH/phase4_check/`).
- Step Q6: figures-only redraw of copies of the four in-place folders (`$SCRATCH/phase4_check/`): exit 0 (N2 219 s with the twin,
  [2Fe-2S] 92 s), every file equal to the in-place one. Whole suite: 1,063 passed, 3 skipped, 0 failed (281 s).
- Left undone (for the bug ledger): `baseline_states.ucj_sqd_state` does not rebuild a pooled (U x U) UCJ-SQD state (such a run is listed
  as an issue and skipped); the benchmark figures' UCJ captions (`figures.py` round-state legend, ucj_reps caption) name split spins but
  not pooling beyond the curve label; `inventory.py` and other load_ucj callers not reviewed for the column.
- End of phase 4.

## Phase 5 (main session's message, 2026-11-25): remaining exact weight per state after every round, over all seeds

- Step R0: owner: "how about the remaining CI weight per state per round averaged over all replicates?". The setting is now epsilon_1 =
  1e-4 Ha (the main session edited both studies and regenerated into `$SCRATCH/phase5_eps1_1e-4/`; [2Fe-2S] already in results/). To do:
  per run, round and state the FCI weight not in that round's space (from `round_psi0_*.npz`); a csv; a figure per system (mean over
  all 7 seeds, an ended run keeps its final space); behind a key; checks; scratch, compare, copy (N2 only after the main session's copy
  points at roundsdE0.0001 runs).
- Step R1: the main session's N2 copy has landed (results' setting_diagnostics runs are roundsdE0.0001 ones; N2 1.10 shots mean 83,857).
  Code: `setting_diagnostics.states_by_round` (per run, round, every open-shell pattern: shots in the round and so far, dets seen so far
  from round_history; missing weight after the round from the round_psi0 export: the first bag_size[k] strings are exported round k's
  space; a round without an export keeps the space before it, column space_of_round) with per-run checks; `compute` returns it as a
  4th table; `rounds_decided_during_the_run.run` writes `csv/setting_diagnostics_states_by_round.csv` only with the new key
  `remaining_exact_weight_per_round` (config: bool, true only with remaining_exact_weight).
- Step R2 (checks, computed read-only from the in-place reports): N2 21 runs (1.10: 4-7 rounds, 1.50: 5-7, 2.50: 5-6), [2Fe-2S] 7
  runs (4 rounds, all seeds identical). Every per-round check passes in all 28 runs: the last round's missing weights equal the end of
  the run's (from final_state) exactly (0.0); no state's missing weight rises from one round to the next; per round, the listed states'
  missing weights = 1 - weight inside the round's space - weight on unlisted patterns to 4e-15 (N2) / 2e-15 ([2Fe-2S]); every round's
  space size equals the round summary's cumulative_unique_dets; every state's shots per round sum to its total. Rounds without an
  export: [2Fe-2S] round 4 in every seed (stop reason no_score_left: the round funded no state, so no solve was exported; the
  round summary repeats round 3's 2,732 determinants; the table carries round 3's space, `space_of_round = 3`); none at N2.
  CSV rows: N2 59,904 (21 runs x their rounds x 512 patterns), [2Fe-2S] 14,336.
- Mean total missing weight after each round (all 7 seeds, an ended seed at its last space) and seeds running:
  N2 1.10: r1 0.0292 (7), r2 7.8e-4 (7), r3 4.4e-4 (7), r4 3.9e-4 (7), r5 3.5e-4 (5), r6 3.3e-4 (4), r7 3.3e-4 (2);
  N2 1.50: 0.095, 2.0e-3, 6.9e-4, 5.5e-4, 5.1e-4 (7 running to r5), 4.8e-4 (5), 4.8e-4 (2);
  N2 2.50: 0.59, 6.5e-3, 7.4e-4, 5.4e-4, 5.2e-4 (7 to r5), 5.2e-4 (1);
  [2Fe-2S]: 0.0929, 0.0181, 0.0129, 0.0129 (7 in every round).
- Step R3 (form): drew both in scratch (`$SCRATCH/p5proto/*/figures/diagnostics/`): (a) points: per state (ranked by exact weight,
  log axes) and round, the mean missing weight with one-SD bars, one colour per round side by side within the state's rank, a state
  untouched in that round not drawn (it is on the grey exact-weight line), nothing left in the band labelled 0; (b) heat map: state
  against round, the log10 share of the state's exact weight still missing, white for nothing left, no bars. (b) shows the round
  structure at a glance (which states each round brings in) but has no SD and loses the magnitudes; (a) keeps the owner's mean-and-bars
  rule and the absolute weights but its later rounds overlap where little changes. Close: the key takes the form,
  `remaining_exact_weight_per_round = "points" | "heat_map"`; both studies declare "points".
- Step R4 (scratch reports `$SCRATCH/phase5/{n2,fe2s2}/{main,fixed_conditions_in_caption}`, full, cache copied from results): N2 572 s
  (main 475 s, twin 95 s), [2Fe-2S] 129 s (88 + 39 s). The key (R1 said bool; it now takes the form):
  `remaining_exact_weight_per_round = "points" | "heat_map"`, only with `remaining_exact_weight = true`; both studies declare "points".
- Step R5 (looking at the 8 PNGs, then figures-only redraws with the fixes; final redraws N2 190 s, [2Fe-2S] 77 s): (1) the band labelled
  0 repeated a state once per round after it was complete: now drawn once, at the first round after which less than 1e-12 of it is
  missing (colour: that round); the caption counts the states and the rises of the mean (0 everywhere); (2) at N2 the 384 (1.10, 1.50) and 385 (2.50)
  states with exact weight below 1e-12 (symmetry zeros, right of the dotted line) filled the band from round 1: not drawn now (nothing to miss), said
  in the caption; (3) a round with nothing to draw has no legend entry ([2Fe-2S] round 4), and the caption names the rounds without an
  export and their seeds (helper `rounds_without_an_export_text`, also in the heat map's caption). What the figures show: N2, no state
  complete at any round (0 states in the band); the closed-shell state (rank 1) misses 1e-4 to 4e-4 of its weight after round 1 and
  falls slowly over the rounds; most other diagonalized states miss 1e-9 to 1e-5, barely moving after round 2; states not drawn sit on
  the grey line (untouched state-rounds: 1.10 684, 1.50 555, 2.50 477). [2Fe-2S]: no partly diagonalized state; 19 states complete
  (rank 1 after round 1, 14 after round 2, 4 after round 3), every other state untouched (1,994 state-rounds); round 4 draws nothing.
- Step R6 (stored vs regenerated, `phase5_comparison_stored_vs_regenerated_*.txt`, `phase5_csv_groups_stored_vs_regenerated_*.txt`):
  per folder only new files (N2 10: the by-round csv and 3 figures x pdf/png/tex; [2Fe-2S] 4) and changed: README.md (figure count and
  entry, csv list), `setting_diagnostics_runs.csv` (8 new check columns; the 29 stored columns equal, main and twin), the all-figures
  .tex (the new figures); the twins also the compiled all_figures/all_tables PDFs and the tectonic log. Nothing only in stored. The runs
  are the landed copy (final_state_file under `_two_larger_admission_thresholds/`; N2 1.10 shots_used mean 83,857, replicate 1 98,599).
- Step R7: copied with `rsync -a --exclude .report.lock` (no delete) onto `results/{n2,fe2s2}/rounds_and_shots_decided_during_the_run_grid`
  and the twins; all four equal the scratch folders, nothing only in results. Figures-only redraw of copies of the four
  (`$SCRATCH/phase5_check/`): exit 0, N2 193 s (100 + 92 s), [2Fe-2S] 78 s (42 + 35 s); main folders equal to results file by file; the
  twins differ only in their two tectonic-compiled PDFs (same size within a byte, same extracted text: compressed metadata and /ID).
  Touched tests (setting_diagnostics, figures, tables, rounds_decided_during_the_run, benchmark_curves, reporting): 119 passed.
- Step R8: whole suite once: 1,064 passed, 3 skipped, 0 failed (253 s). `import sqdlab.sweep, sqdlab.report` works. End of phase 5.

## Phase 6 (main session's message, 2026-11-25): a cleaner benchmark figure, a QSENSE point after every round

- Step S0: owner: "generate another cleaner benchmark plot with just the largest and smallest value of b, only the most insightful value
  of epsilon2 ... I also think I want to draw a datapoint after each round"; "point per round, no epsilon1 (just use the smallest
  epsilon) and also only show PT scorer". Admission level not chosen: draw sqrt(D_res) > 1e-2 and > 1e-4 Ha in scratch (16 figures),
  nothing under results/ until the main session says which.
- Step S1 (data): no new csv. The round tables of the reports hold everything: csv/round_run_links.csv maps each run record (jsonl,
  line) of the run tables to its round run id, round_runs.csv gives E_ref and the solver tolerance, round_metrics.csv per round E0,
  cumulative_unique_dets and shots_cumulative. Every selected run has a round history (N2 84, [2Fe-2S] 28 at both levels). Rounds of
  [2Fe-2S] at sqrt(D_res) > 1e-2 Ha: round 4 (no export) has its E0 and dimension (equal to round 3's).
- Step S2 (code): `sqdlab/benchmark_after_every_round.py` (blocks, held_levels, selected_runs, round_values, round_means with the
  carry-forward of an ended run, end_points, end_checks); `figures.rounds_decided_during_the_run_benchmark_after_every_round` and
  `after_every_round_figure` (one panel per block, system and axis), `coincident_stars_text`, `keep_to`; the leaving-label code of
  `label_where_it_leaves` moved into `label_a_curve_where_it_leaves` (same behaviour for the configurations figures: they came out
  byte-identical) with an `among_labels` option (more places, and a place over another label costs 500 points); `random_cr_text` and
  `benchmark_curves_text` take the frame sentence (None: the configurations one); `plots.error_bars` takes a bar style (lighter bars
  for the ~100-point curves: no caps, 0.6 pt, alpha 0.4); `config.py` validates the block.
- Step S3 (looking at prototypes): (1) labels of the leaving baselines overlapped each other: `among_labels`; (2) the star legend label
  had a comma, so part of it went to the box: rephrased; (3) the b = 100 curves of N2 at 1e-4 Ha formed a blob of caps and bars: lighter
  bars; (4) [2Fe-2S] at 1e-2 Ha: both b end in the same space and error, the b = 100 star hidden by the b = 1e5 one: the caption says so
  (`coincident_stars_text`); (5) the twin's caption overflowed the page by 27 pt (12 new "Float too large" warnings, the stored twin
  has 7): own caption shortened, the frame sentence not repeated.
- Step S4 (labels of the baselines that leave the frame, looked at in every prototype): (a) the label's places on a side of the panel
  (axes fraction) were scored where the label stood before (Text.get_window_extent without update_positions keeps the transform of the
  previous coordinates): on the new figures `label.update_positions(renderer)` before each score; on the configurations figures left as
  it was (with it, the [2Fe-2S] shots figure's random-CR label moved to the far side with a leader across the panel; their output stays
  byte-identical). For the bug ledger: the configurations figures' side places are never really scored. (b) among labels a leader costs
  the data it crosses and one point per 10 pt of length; (c) a large marker (the stars) counts as a 5 x 5 grid over its area; (d) the
  labels placed once the title and the legend are drawn; (e) "X\nleaves the frame here" on two lines (narrower); random-CR's whole-space
  text on the shots axis only (on the dimension axis it visibly reaches the Hilbert-space line).
- Step S5 (checks, `phase6_end_checks.py` -> `phase6_end_checks.txt`, read-only from the stored reports): per curve (system x b x admission
  level, 16 curves) the last round's point equals the run tables' end: dimension and shots exactly (0), error before rotation to 2.6e-8
  relative (largest, [2Fe-2S] at 1e-4 Ha; ~1e-13 Ha absolute: the round tables' E0 against the JSONL's E_before); the star equals the
  every-setting table's error after rotation to 1.5e-13 relative.
- Step S6: stars that overlap on the panel (same mean x and error after rotation to 1 %) are named in the caption: [2Fe-2S] at
  sqrt(D_res) > 1e-2 Ha against the dimension (b = 100 and 1e5 both end at 2,732 determinants, error after rotation 9.9907e-4 and
  9.9910e-4 Ha). Final scratch redraw (`$SCRATCH/phase6/{n2,fe2s2}/{main,fixed_conditions_in_caption}`, figures only from copies of
  the results folders, both candidate blocks declared in scratch copies of the studies `$SCRATCH/phase6/studies/`): N2 199 s (101 + 97 s),
  [2Fe-2S] 78 s (42 + 35 s). Against the stored reports: only new files (N2 36 = 12 figures x pdf/png/tex, [2Fe-2S] 12) and the README,
  the all-figures .tex, and in the twins the compiled PDFs and the tectonic log; every other file identical (the configurations figures
  too). Twin: each new caption still overflows its page, N2 by 2.1 pt, [2Fe-2S] by 11.2 pt (the stored twins already have 7 and 2 such
  warnings). Touched test files: 149 passed. Nothing under results/; studies not edited (awaiting the admission level).
- Step S7 (main session: two box fixes): the study's line "QSENSE energies: after the orbital rotation" is replaced in these figures
  (new `emit(..., replaced=...)`, constants `QSENSE_ENERGIES_LINE`, `AFTER_EVERY_ROUND_ENERGIES`) by "QSENSE energies: after every
  round, before the orbital rotation (the curves); after the rotation at the end of the run (the stars)"; the setting line gets
  ", $\epsilon_1 = 10^{-12}$ Ha" from the held level (when the title does not give epsilon_1). Scratch redraw (N2 205 s, [2Fe-2S] 81 s);
  checked all 16 boxes (PDF text) and 16 twin captions: the new line once, the old line nowhere, epsilon_1 in the setting line. Other
  report files unchanged against the stored ones. Touched tests: 149 passed.

## Phase 7 (main session's message, 2026-11-25): N2's three geometries in one figure; each baseline with and without the product of strings

- Step T0: owner: "Can we also show a) all three geometries of N2 in the same figure b) show for UCJ-SQD and random+CR with and without
  cartesian prod diagonalization (i.e, can we try actually just diagonalizing in the span of sampled determinants?". The benchmark
  agent adds `ucj_sqd_sampled_determinants_only` and `random_cr_sampled_determinants_only` to the baseline table; until it says so,
  plumbing only (they are listed in the figure blocks and not drawn: no data yet).
- Step T1 (code): the after-every-round figure takes every system of the study as a panel (N2: 1.10, 1.50, 2.50 side by side; [2Fe-2S]:
  one panel), one legend, one box, the admission level as the figure's subtitle; the panels share the y axis when each panel's own
  range covers at least two thirds of the union in decades (`SHARED_Y_SHARE`), else each has its own; each panel's x frame is its own.
  The figure names drop the system (one figure per block and axis). `benchmark_curves.py`: the two sampled-determinants baselines
  (read as their methods: random-CR at its last recovery iteration, UCJ-SQD at [benchmark.ucj.curve] reps), `SAMPLED_DETERMINANTS_ONLY`,
  `KIND_NAMES` ("UCJ-SQD (product of strings)", "... (sampled determinants only)"; brackets, not a comma: the legend moves a part every
  entry shares to the box, which it did with ", product of strings" while only the pooled arms are drawn), `STYLES` (same colour and
  marker per method; dashed / dash-dot-dot line and open markers, `HOLLOW`). `figures.py`: `benchmark_curves_drawn(names=)` with open
  markers; `product_text`; `benchmark_curves_text(chosen=, names=)`; leaving labels among labels also keep off the reference lines.
  `config.py`: the block's own `benchmark_curves` list (required; distinct known baselines). Both grid studies declare both blocks
  (copies before: `study_files_before_phase_7/`), each listing the four product-of-strings and sampled-determinants arms.
- Step T2 (owner via the main session: admission sqrt(D_res) > 1e-3 Ha and > 1e-4 Ha, one figure each; b = 1e2 and 1e5): both grid
  studies declare `..._admission_above_1e_3_ha` (admission_threshold = 1e-6) and `..._admission_above_1e_4_ha` (1e-8); the 1e-2 Ha
  block is not declared. Prototypes (only these figures, from the stored csv files; main and twin) in `$SCRATCH/phase7/proto/`.
  A figures-only redraw of copies of both reports with the earlier 1e-2/1e-4 blocks (`$SCRATCH/phase7/{n2,fe2s2}`; N2 231 s, [2Fe-2S]
  93 s) changed no other figure or csv: the 60-80 other differing files are captions only, whose provenance line now names git commit
  478fb97d (a new commit, not mine, between phases). Shared y axis: chosen for N2 at both levels and both axes (each panel covers at
  least two thirds of the union). Touched tests: 152 passed. Waiting for the table with the two sampled-determinants baselines.
- Step T3 (the table holds the two sampled-determinants baselines; 6,184 rows): both studies declare `ucj_sqd_sampled_determinants_only`
  and `random_cr_sampled_determinants_only` in [rounds_decided_during_the_run.benchmark_curves] (not in benchmark_curves_drawn: the
  configurations figures keep their two curves; copies before: `study_files_before_phase_7_regeneration/`). Full scratch reports
  (`$SCRATCH/phase7full/`; N2 main 472 s, [2Fe-2S] 133 s with the twin). The box said the seeds once per geometry and baseline: now once
  when every system has the same ("7 at each shot budget and system") and, in the after-every-round figures, one line for the baselines
  that share their seeds ("UCJ-SQD and Random-CR, each with and without the product of strings"); the rotation line names methods once.
  Leaving labels among labels also keep off the leaders of the labels already placed. The csv-only list of the configurations captions
  groups the A x B arms (with "the same samples diagonalized in A x B") apart from the sampled-determinants arms.
- Step T4 (owner via the main session): b = 1e3 instead of 1e2 (`b_levels = [1000, 100000]`); the admission threshold written as
  $\epsilon_2$ in Ha, no root: one switch on the study's factor, `symbol_names_the_square_root = true` (requires square_root_unit; off when
  absent, so the other reports keep the root). Under it: level labels "$\epsilon_2 = 10^{-3}$ Ha", axis labels "$\epsilon_2$ (Ha)", the
  configurations panel titles, the stop caption, the epsilon lines of the trajectory figures, the scorer-ratio bars' caption, the
  after-every-round subtitle "Admission: $\epsilon_2 = 10^{-3}$ Ha", the every-setting table's column and caption, the endings table's
  column (now the square root, in Ha, was $\epsilon_2$ in Ha$^2$), the picks table's pairwise levels (were raw Ha^2 values); every box
  defines the symbol (`ADMISSION_DEFINITION`), every table caption that uses it too (`TableDir.definitions`). Study text: the extension
  experiments' labels, the stored final study's labels, the setting-diagnostics title and the two block titles.
- Step T5 (where the no-product curves sit, `phase7_kinds_at_the_same_dimension.py` -> `.txt`, from the scratch csv files; ratios of the
  figure-mean errors at equal dimension, min / median / max over the overlap): see the hand-back.
- Step T6: figures-only redraws of the full scratch reports with b = 1e3 and epsilon_2 (N2 199 s, [2Fe-2S] 80 s); compared with the stored
  reports (`phase7_comparison_stored_vs_regenerated_*.txt`, `phase7_csv_groups_stored_vs_regenerated_*.txt`): csv 43 identical, 1 new rows
  (benchmark_curves: N2 +45, [2Fe-2S] +15, the stored rows equal), 2 new columns only (factorial_benchmark_ratios +4, factorial_every_setting
  +8 N2 / +6 [2Fe-2S], the stored columns equal); the empty estimated-error column neither appears nor disappears; no file only in the
  stored reports; new: the 4 after-every-round figures x pdf/png/tex per system; changed: every figure with a box (the epsilon_2
  definition line; N2 58, [2Fe-2S] 38 png), the captions (notation, provenance commit), 27 tables, README. Copied with rsync -a (no delete);
  results equal scratch. Figures-only redraw of copies of the four folders: exit 0 (N2 212 s, [2Fe-2S] 88 s), main folders identical, twins
  differ in their two compiled PDFs only. Whole suite once: 1,070 passed, 2 failed, 3 skipped (265 s): the registry test (the other
  session's, expected) and my N2 test, which read the stored report's curves and expected the sampled-determinants baselines absent (fixed:
  it now removes them from its copy; touched files 155 passed). CSV with the old notation in a column name: factorial_every_setting's
  `sqrt_epsilon_2_ha` (kept).

## Phase 8 (figures session, 2026-11-26, on the refactored sqdlab: `docs/handoff_2026-11-25_figures_of_the_new_loop_benchmark_ablation_and_hyperparameter_plots.md`)

Owner, during the session: two algorithms get two sets of figures (fixed rounds and shots; variable rounds and shots with
$\epsilon_1$, $\epsilon_2$, $b$); the vertical line "Hilbert space" is renamed "FCI dimension"; the ablation runs of the
variable-rounds algorithm come right after this work, so the code takes arms by experiment and knobs.

Scratch (this session's scratchpad, `/private/tmp/claude-501/-Users-rodrigo-Desktop-my-repos-seniority-sqd/cf4aac2f-4270-4075-bfa5-8b016b96e828/scratchpad`):
`driver.py` draws chosen figure families from a stored report's csv (links; nothing under results/); `figures/v*_*` the drafts;
`reports/<study>/{main,fixed_conditions_in_caption}` the five regenerated reports (the two grids figures-and-tables only from
copies of the stored csv; the three fixed-round end-to-end studies full, from copies of their caches, because the new baseline
curves need the analysis step). Nothing was written under `results/`; `rsync -a` (no delete) onto `results/` as in phase 2 is the
owner's step.

**Variable rounds and shots (the grid studies):**
- Benchmark (`figures_benchmark_after_every_round.py`): $b = 10^3, 10^4, 10^5$ (study `b_levels`); the frame holds every curve
  (QSENSE with bars and stars, HCI, the four baselines, chemical accuracy, the FCI dimension; the leaving labels are gone); against
  the dimension an inset magnifies the ends of the runs (at least 0.7 decades around the stars, HCI inside at most a decade beyond
  QSENSE), placed in the corner that covers the fewest drawn points, 44 % then 34 % of the panel, none where every corner would hide
  a curve (14o). The nearest-HCI rule is kept as `CLOSEST_TO_HCI` (an option: on N2 it picks the low-dimension start). No inset on
  the shots axis: there is no small region that matters there (random-CR's floor at $10^{-8}$ Ha sets the y range; the owner may
  prefer the old clipped frame, which would be a one-line option).
- Ablation = policies (`figures_policies_after_every_round.py`, `[[rounds_decided_during_the_run.policies_after_every_round]]`):
  the two scorers under the two shot policies as curves through their rounds, $\epsilon_2 = 10^{-3}$ Ha, each arm at its smallest
  $\epsilon_1$ (the lowest-scored policy has no $10^{-12}$ extension). An arm is a grid design at a level of each factor, or any
  declared experiment at run-column values (`experiment`, `knobs`): the template for the coming ablation runs is a comment above
  the block in both grid studies. `after_every_round_figure` now takes a list of `Curve` (key, label, colour, marker, line style).
- Hyperparameters (`rounds_decided_during_the_run_surfaces`): the heat maps of the error after rotation over $b$ and $\epsilon_2$,
  a panel per $\epsilon_1$, now the grid's and the extension's levels together (7 $\epsilon_1$ x 5 $\epsilon_2$ x 4 $b$), one
  figure per system (two rows of four panels).
- The existing factor-decision and policy-decision figures stay as they were.

**Fixed rounds and shots (the three end-to-end studies):**
- Benchmark (`figures_benchmark_against_the_baselines.py` + the analysis step `benchmark_against_the_baselines.py`, position 105):
  the headline alone (each round count) against HCI, UCJ-SQD and random-CR each with and without the product of strings, from the
  baseline table declared under `[benchmark] benchmark_curves` (the three keys of the grid studies, now accepted there too;
  `benchmark_curves.curves_section`); everything in the frame; the inset at the headline's largest runs. The 14o study has no
  table: its block declares the report's own UCJ-SQD curve (`ucj_sqd = "ucj_variants"`, drawn as "UCJ-SQD (A x B)").
- Ablation (`figures_ablation_of_the_method.py`): the owner's four arms (adaptive or fixed sectors x adaptive or uniform shots)
  and the flat-draw arm, from the declared roles of cells.csv, the headline at the other arms' round count (R = 5); the box states
  the admission ($\epsilon_2$, the initial sectors). The old headline figure (every arm plus UCJ-SQD) is untouched.

**Notation:** $\epsilon_2$ in Ha on the residual norm is the default everywhere (`symbol_names_the_square_root` absent = true,
`false` restores the square root); the box defines it only in figures that use it; `plots.level_label` writes the fixed-round
admission levels as `sector admission $\epsilon_2 = 10^{-3}$ Ha`; every label, title and description of the study files was
rewritten (D$_\mathrm{res}$ > 1e-6, $\sqrt{D_\mathrm{res}}$ > 1e-3 Ha, D_res > 1e-6 in captions); the csv columns, file names and
the sqrt($\epsilon_1$) heuristic are unchanged. The stop note says that $\epsilon_1$ sets the number of rounds, not the error.
The reading ($\epsilon_2$ = the threshold on $\sqrt{D_\mathrm{res}}$) follows the owner's 11-24 rule; he has not confirmed it.

Tests: `test_suite/test_sqdlab_figures_of_the_two_algorithms.py` (13); the ordering, notation, label and subspace-state tests
updated. Known failures not of this work (the other session's uncommitted main.py/standard_sqd.py edits, pre-existing): the
registry flags test, the scorer file tokens test (`res_norm`), the rebuilt UCJ-SQD run test. Nothing committed.

Later the same day (owner's nitpicks, all committed and redrawn in place): the new figures under `figures/benchmark/` and
`figures/ablations/`; the variable-rounds benchmark follows the headline alone (exact PT, eps1 1e-12 Ha, eps2 1e-3 Ha; N2 b = 1e4,
[2Fe-2S] b = 1e3); the star 10 % larger than the largest marker; HCI points labelled by eps and HCI's legend inside the first panel;
the curve "SQuAD" (spelled out once in the box) in electric blue with b, eps1, eps2 in the legend; a `_no_inset` twin of every inset
figure; no subtitle; panel titles the system name alone. Polishing handoff: `docs/handoff_2026-11-26_figure_polishing.md`.
