# Handoff: sqdlab report revisions (written 2026-10-01)

For a fresh Claude Code session. Nothing in section 3 is implemented yet: the user listed five groups of complaints about the analysis
reports, answered the clarifying questions recorded in section 2, and asked for everything to be threaded through all necessary files,
followed by an adversarial correctness and best-practices check (section 5).

## 0. Read first

- **Never delete or overwrite anything unless the user says so in that message.** The user once ruled "don't delete anything ever" and
  later explicitly authorized deleting the stale report folders; that authorization is spent. Moving files (item 1) is a move, not a delete.
- Python: `/Users/rodrigo/Desktop/my_repos/seniority-sqd/.venv/bin/python`. Tests: `.venv/bin/python -m pytest -q test_suite/test_sqdlab_*.py
  -p no:warnings` (174 pass at handoff). When running anything that launches the drivers, put `.venv/bin` first on `PATH`.
- Report command: `python -m sqdlab.report studies/<s>_important_reruns.toml [--energy before] [--output-dir DIR]`. **It deletes the generated
  content of its output directory first** (`csv/ figures/ tables/ raw/`, README.md, fairness_manifest.json, diagnostics.md,
  round_diagnostics.md, parity_report.md; `sqdlab/report.py` `GENERATED`, `GENERATED_FILES`). Check the target before running. The FCI cache is
  read from `study.output_dir/cache/fci` whatever `--output-dir` says.
- The machine is memory-starved (a 35 GB `fseventsd`, see `docs/investigations/2026-10-01_fseventsd_memory_and_sweep_pressure.md`). Run at most two
  reports at once. A report takes about 5 minutes per study.
- The sweeps are finished. "Rerun" always means rerun the analysis (reports), not the sweeps.
- Repo preferences (memory): simplicity, no over-engineering; long descriptive names built from the knobs, no short aliases. `main.py` and
  `experiments/parameter_sweep_naive_grid_search.py` are CRLF files: edit them byte-safe.
- The legacy studies `studies/{n2,fe2s2,h2o}.toml` must keep loading (tests load them). Changes to the TOML schema must keep old files valid.

## 1. State at handoff

Branch `main` at `d6909974`, working tree dirty, nothing committed. Changed today (all intended):
`sqdlab/{ablate,analysis,benchmark,columns,config,figures,plots,references,report,sweep}.py`, `experiments/parameter_sweep_naive_grid_search.py`
(`python3` to `sys.executable`), `studies/{n2,fe2s2}_important_reruns.toml`, `.gitignore`, `docs/20_CODE__ARCHITECTURE.md`,
`docs/investigations/README.md`, `test_suite/test_sqdlab_figures.py`, new `test_suite/test_sqdlab_rotation_ablation.py`, new
`docs/investigations/2026-10-01_fseventsd_memory_and_sweep_pressure.md`.

Already done today (do not redo): pp_rot ablation compares each rotated run's `err_before` with `err_after` (`analysis.rotation_before_after`,
`analysis.contrast_rows`); `scorer` is a legal analysis column; `filter.condition` is validated against declared experiments;
`[benchmark.figures]` (`by_angles` default true, `by_scorer` default false, `filter`) splits the all-scorers benchmark figures
(`figures.figure_groups`); `--energy before` for QSENSE and `[benchmark.ucj] rotated = false` (UCJ unrotated by default,
`analysis.unrotated_rows`); dimension lines merged and coloured (`figures.dimension_lines`); Fe2S2 HCI seeds `["af"]`; UCJ N2 baseline
declared as a legacy experiment (`experiments/standard_sqd_results/10O_minimal_examples_no_cheating_orbenes`, reps 1-3, all `fd_max20` rows).

Current outputs: `results/{n2,fe2s2}/important_reruns/` (default) and `results/{n2,fe2s2}/important_reruns_unrotated/` (`--energy before`).
Data: `experiments/N2_sweep_important_reruns/`, `experiments/Fe2S2_sweep_important_reruns/`. Studies: N2 has 3 systems x 3 replicates x 2 angle
sources (en-csf, mp2); Fe2S2 has 1 system, the full seniority set plus the restricted sets 6-8-10 and 8-10, both angle sources, 3 replicates.
Scorers: `en` (exact PT with amplitude access), `en_noamp`, `en_bandit_loo`, `en_bandit_loo_goodturing`; R in {3, 9}; shots 1e4..1e7.

## 2. Decisions already made by the user (their answers)

1. Folder layout: "two folders at the results/n2 level: results/n2/important_reruns, and results/n2/previous_data/".
2. Exact PT: show only the no-amplitude variant by default in the benchmark figures; a TOML toggle states the default explicitly.
3. Convergence figures: "solid line for R=3 and dotted for R=9, or vice versa; check if any other plot follows a convention already".
4. Spin: replace by the wrong-spin-fraction heatmap.
5. Runtime plots: "there are already a couple runtime plots in the diagnostics section; check if those cover all cases" (answered in 3.2e).
6. CCSD status source for UCJ legends: JSON, then text log, then a note.
7. CSF completion between rounds: declaration plus an unlaunched sweep recipe.
8. Always: after the work, run an adversarial correctness and best-practices check (the `hostile-review` skill).
9. Confirmed afterwards (all "yes"): the unrotated `--energy before` view lives at `results/<study>/important_reruns/unrotated/`; the `previous_data`
   restructure applies to fe2s2 and h2o as well as n2; "EN2" means EN-CSF; UCJ becomes a solid black line (HCI stays the single dotted style); the CSVs behind
   the removed state-allocation and theta-tier plots stay.

## 3. Work items

### 3.1 Folder distribution
Request: the reruns must not live inside the original runs' folder.
- Now: `results/n2/` holds the ORIGINAL report outputs (csv, figures, tables, raw, cache, power, README.md, diagnostics.md, ...) and, nested
  inside it, `important_reruns/` and `important_reruns_unrotated/`. `studies/n2.toml` has no `output_dir`, so it defaults to `results/n2`.
- Target (user): `results/<study>/previous_data/` holds the original outputs; `results/<study>/important_reruns/` holds the reruns.
  Applies to n2, fe2s2 and h2o (confirmed by the user).
- Steps: MOVE the original files into `previous_data/` (do not delete anything); set `output_dir = "results/<s>/previous_data"` in
  `studies/{n2,fe2s2,h2o}.toml` (the FCI cache `results/<s>/cache/fci` moves with it and `fci_cache_dir(study.output_dir)` follows);
  grep `docs/`, `README.md`, `test_suite/` (notably `test_suite/study_data.py` and tests that read `results/...`) and the notebooks'
  references for `results/<s>/` paths; keep `.report.lock` handling in mind (`layout.report_lock`).
- The `--energy before` view lives at `results/<s>/important_reruns/unrotated/` (confirmed by the user). That folder is not in `report.GENERATED`, so a normal
  report run into `important_reruns/` leaves it alone; make `--energy before` default its `--output-dir` to `<output_dir>/unrotated`. The two current
  `results/<s>/important_reruns_unrotated/` folders are then to be moved there (a move, not a delete), or regenerated there and removed only if the user says so.

### 3.2 Ablations (`sqdlab/ablate.py`, `analysis.py`, `figures.py`, `tables.py`, TOMLs)
a. **Per angle source.** `amplitude_access` and `rotation` currently filter `condition` to the single EN-CSF experiment, so they exist for one angle
   source only. Produce them for every declared angle source (MP2, EN-CSF = "EN2" in the user's message, and any other declared). Suggested
   mechanism: a declaration key (e.g. `by_angles = true`) that expands one declaration into one per angle source found among the declared
   experiments (`Experiment.knobs["angles"]`), replacing the explicit `condition` list by knob filters (`angles`, `senset`, `method`), so the
   expansion cannot go stale. **File names must carry the angle source** (`ablation_amplitude_access_mp2`, `ablation_rotation_en_csf`, ...);
   `config.contrast_name` builds them. Fe2S2 MP2 (`broken`) gives one constant energy for every run, so those panels will be degenerate; report as is.
b. **Forest and effects-by-shots** (`figures.forest`, `figures.effects_forest`, `figures.contrast_figures`): state the reference level in the labels
   ("<level> vs <reference>") and the direction ("fold < 1: the level has the smaller error"); the legends must explain every marker, colour and
   interval (OLS with clustered CI, paired Wilcoxon, win rate, runtime fold).
c. **Residual plots** (`figures.residual_qq`, `ablate.run` writes `ablation_residuals.csv` with only `ablation` and `residual`): carry the angle
   source, rounds, scorer, system and senset into the residual rows and label the panels with them.
d. **New ablation: CSF completion between rounds.** Knob `enrich_between_rounds` (`registry.py:456`). Declare `[[ablation]] csf_completion_between_rounds`
   (factor `enrich_between_rounds`, reference `false`, levels `[false, true]`, per angle source, filtered by knobs, not by experiment names).
   Add an UNLAUNCHED `[[experiment]]` recipe in both TOMLs that sweeps `enrich_between_rounds = [false, true]` with the same grid. Check how the
   knob enters names and round-file stems (`registry.in_round_stem`, `config._split_knobs`): putting a list in the EXISTING experiments would rename
   their directories (single-valued knobs are part of the name) and orphan the data on disk, so it must be a separate experiment. `ablate.run` and
   the figure code skip an empty declaration silently today (`if frame.empty: continue`): print a one-line "no data for <name>" note instead.
e. **Runtime y-axis.** Existing runtime figures (`figures.runtime` -> `diagnostics/runtime_vs_shots`; `figures.rotation_runtime` ->
   `diagnostics/rotation_runtime`) cover only: end-to-end wall time (sample + processing, geometric mean) against shots for the HEADLINE selection
   (EN-CSF angles, analytical rotation, R in {3, 9}); processing time per rotation pooled over scorers, rounds and experiments (absent for N2, which
   has no `none` rows). They do NOT cover MP2 or other angle sources, the restricted seniority sets, per-angle splits, runtime against dimension or
   against error, nor any ablation/comparison. Plan: per-angle versions of `runtime_vs_shots` (reuse `figure_groups`), and a `runtime = true`
   declaration flag that adds a `_runtime` view next to the existing `_vs_dimension` / `_dimension` views of `contrast_figures`
   (`figures.py` near line 466). Caveats to print in captions: recorded wall times come from a 15-core machine running 3 drivers x 5 jobs at load ~70
   with heavy paging, so they are inflated and noisy; the synthesized `none` level of the rotation ablation has no runtime (set to NaN in
   `rotation_before_after`), so its runtime view shows the rotated level only (the cost of rotating) or is skipped; say which.

### 3.3 Benchmarks
a. **Exact PT defaults to no amplitude access.** Add an explicit TOML toggle (suggested `[benchmark] exact_pt_amplitude_access = false`; values
   `false` default, `true`, or `"both"`) and thread it through: config key check (`config._check_analysis`), the headline selection
   (`benchmark.headline_rows`, `headline_curves.csv`), the all-scorers figure groups (`figures.benchmark`, `figure_groups`), tables, `plots.SCORERS`
   legend labels (`'en'` is "Exact PT, amplitude access"; consider labelling the default plainly "Exact PT"), `[power]` filter and declarations that
   hard-code `amp_access = [true]` (the `angle_source` comparison filter uses `method = ["en"], amp_access = [true]`; with the new default it should
   use the no-amplitude scorer, and say so). The `amplitude_access` ablation keeps comparing both variants. Comment the default in both TOMLs
   (`#` next to the key) and in `docs/20_CODE__ARCHITECTURE.md` 3.14.
b. **UCJ legends.** (i) The reps that won: `headline_ucj_best` picks the best reps per (system, shots), so it varies with shots: say so in the legend
   (for example "UCJ-SQD, best reps (reps = 2 at 1e4, 1 at 1e5, ...)" or per-point annotations) in `figures.ucj_curve` and `figures.ucj_reps`.
   (ii) CCSD convergence status. Rule chosen by the user: JSON, then text log, then a note. Facts: the UCJ CSVs of
   `experiments/standard_sqd_results/10O_minimal_examples_no_cheating_orbenes` have no such field and there are no JSONs there. Newer bundles from
   `sqdlab/prepare_ucj.py` (line 69) write `ccsd_converged` in their metadata JSON, and `load.py` (lines 369-388) already reads a `ccsd_converged`
   column when a UCJ CSV has one. For the legacy data the status is in plain text: `hamiltonians/N2_at_different_stretch_distances/10o/
   minimal_examples_no_cheating_orbenes/convergence_warnings.log` (1.10 A converged; 1.50 A converged on an unstable RHF saddle; 2.50 A NOT converged
   after 200 cycles) and `<name>_run.log` beside each FCIDUMP. Implement a small loader helper that returns (status, source) with the fallbacks
   JSON -> log -> "CCSD convergence not recorded" (the legend states the source), attach it to the UCJ rows, and carry it through
   `ucj_variants.csv`, `headline_ucj_best.csv`, the legends and the figure `.tex` provenance. Fe2S2 has no UCJ declared (see 3.6).

### 3.4 Convergence figures (`figures.convergence`, `figures.line_styles`, `figures.scorer_curves`, `plots.LINESTYLES`)
- Add shots against subspace dimension (mean diagonalized dimension vs shots, with the dimension lines) to the `convergence/` family; today only
  `error_vs_shots` and `error_vs_dimension` exist there and `dimension_vs_shots` exists only for the headline in `benchmark/`.
- Line styles: use two styles only, solid and one dashed/dotted. Convention audit (the user asked): the sorted-rounds convention (R ascending: the first
  round count gets `'-'`, the second `'--'`) is used by `round_shares` (figures.py ~622), `state_allocation` (~648, being removed), `spin` (~761, being replaced)
  and by the bar hatches (`HATCHES`, ~330 and ~698: R=3 plain, R=9 hatched). `line_styles` (figures.py:78), which `scorer_curves` uses for every benchmark and
  convergence curve, instead assigns styles in order of first appearance in the frame, which is arbitrary (in the current figures R=9 is solid and R=3 dashed).
  Recommended: make `line_styles` deterministic with rounds sorted ascending, so R=3 is solid and R=9 dashed everywhere; trim `plots.LINESTYLES` to those
  two; give UCJ a solid black line (its `'-.'` is another dotted type) and keep HCI as the one dotted style (confirmed by the user). The dimension lines stay
  black dotted for the Hilbert space and coloured dashed for restricted sets.

### 3.5 Diagnostics
- `comparison_adaptive_scorers`, `comparison_angle_source`, `comparison_good_turing`, `comparison_rounds_by_scorer`: add a version with the diagonalized
  dimension as the x-axis. The `dimension = true` declaration flag already produces `_vs_dimension` and `_dimension` views (`contrast_figures`, figures.py ~466);
  set it on these four `[[comparison]]` declarations in both TOMLs and verify it works for comparisons, not only ablations (it already does for `seniority_set`).
- `comparison_angle_source` must say which scorer it uses (title or legend and the `.tex` caption); with the new exact-PT default that is the no-amplitude scorer.
- Seniority weights (`figures.seniority_weights`, `seniority.run`): legend "DMRG M=10" becomes "DMRG BD=10" (BD = bond dimension; the string is built in
  `seniority.py:91`). Expand the caption with how the DMRG data was produced. Facts from `sqdlab/dmrg.py`: block2 (version recorded in the `block2` column), spin-adapted
  SU2 symmetry singlet MPS (the bond dimension counts spin multiplets), random initial MPS with seed 11, bond dimension fixed at BD for all sweeps, at most 30 sweeps,
  energy tolerance 1e-8, noise schedule 1e-4 x2, 1e-5 x2, 1e-6 x2 then 0, Davidson thresholds 1e-8 x4 then 1e-10, 1 thread, then the state is converted to
  M_S = 0 (SZ symmetry), expanded with `get_csf_coefficients` (determinants pruned at |c| < 1e-13) and mapped into PySCF's CI layout so the same
  `sector_weights` code sums per seniority; the energy is variational and the largest discarded weight of the last sweep is stored. Read lines 60-80 of `dmrg.py` for
  the orbital ordering and Hamiltonian initialization (not checked here) and state them too. Pull every number from the module constants so the caption cannot drift.
- Remove the `state_allocation` and `theta_tiers` plots: `figures.state_allocation` (~634), `figures.theta_tiers` (~709), the draw list at ~588, their index/caption entries and
  tests. Keep the underlying CSVs (`state_allocation`, `theta_tiers.csv`) and the theta-tier table (`tables.py` ~373) (confirmed by the user).
- Spin (`figures.spin`, ~746): replace by the wrong-spin-fraction heatmap, one panel per system: rows = scorer (and R), columns = shot budgets, cell colour = the fraction
  of replicates whose reported energy is in the target spin state (`spin_mismatch` and `S2_headline` in `csv/spin.csv`, target from `study.systems[...].spin`), each cell
  annotated `k/n`. Known data for checking: Fe2S2 MP2 (`broken`) has all 576 rows at S^2 = 30; N2 2.50 A has 74 wrong-spin rows; one Fe2S2 en-csf loo row (R=9, 1e4) is wrong-spin.

### 3.6 Cross-cutting
Thread every change through: `studies/{n2,fe2s2,h2o}_important_reruns.toml` (with comments), `sqdlab/{config,registry,analysis,ablate,benchmark,figures,plots,tables,provenance,
report,seniority,dmrg,load,diagnose}.py` as needed, `docs/20_CODE__ARCHITECTURE.md` (3.14, the report conventions paragraph written today; also its output-folder mentions), the fseventsd page is unaffected.
Keep figure `.tex` captions and provenance in step with the new figures. Add tests next to `test_suite/test_sqdlab_rotation_ablation.py` (pure helpers: angle expansion, scorer
toggle, CCSD status resolution, spin heatmap table, line-style assignment). Fe2S2 has no UCJ experiment declared; adding one needs a directory from the user.

## 4. Open points
None left from the first round: everything listed as assumed was confirmed (decision 9 in section 2). If something new is ambiguous, ask the user before building it.

## 5. Verify and finish
1. `.venv/bin/python -m pytest -q test_suite/test_sqdlab_*.py test_suite/test_sweep_en_csf.py -p no:warnings`; all legacy studies still load.
2. Rerun the analysis for both studies into the new folders (default, and the unrotated view), two at a time. Open the changed PNGs (benchmark per-angle and per-scorer figures,
   convergence, each of the four dimension comparisons, ablations per angle, forest, effects by shots, residuals, spin heatmap, seniority weights, runtime) and check them by eye.
3. Run the `hostile-review` skill (adversarial correctness and best practices; four reviewers) on the changed `sqdlab/` modules, the TOMLs and the new tests. Hard rule for the
   reviewers: read-only, scratch output only, never write into `results/` or `experiments/`. Fix Critical and High findings; report the rest.

## 6. Known open issues from review round 1 (not part of this task; tell the user)
- 3 replicates cannot give a significant exact Wilcoxon (smallest two-sided p = 0.25 at n = 3), and the clustered OLS needs 10 clusters (N2 has 9, Fe2S2 has 3), so every OLS row is
  descriptive; the power analysis simulates a different estimator and recommends n = 2.
- Wilcoxon on all-tied pairs reports p = 1.0 and stays in the BH family; `win_rate` counts ties as losses; the exact Wilcoxon is exact only for n <= 13.
- Wrong-spin rows are included in every statistic; `rot_converged` is False for 566/576 N2 rows and 287/576 Fe2S2 rows (the "after" level is mostly the 20-macro-iteration cap).
- `report.py` deletes the previous outputs before generating; a failed run leaves a half-written report.
