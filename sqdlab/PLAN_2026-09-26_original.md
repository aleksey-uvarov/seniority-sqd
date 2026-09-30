# sqdlab plan (copy of the original plan-mode plan, 2026-09-26)

Copied verbatim from `~/.claude/plans/iet-s-conderse-an-dcentralize-groovy-boole.md`. Later decisions change parts of it:

- The package is `sqdlab/`, not `analysis/`.
- `studies/*.toml` will move to one `[[experiment]]` table per results directory, named with a long knob-concatenated name. Short aliases are dropped.
- Duplicate frames are merged: a frame is a distinct set of integrals.
- The legacy-triage machinery (`history.py`, `probes.py`, time windows, preflight checks) is temporary.
- The user runs the re-runs; Claude builds and dry-run-verifies the orchestrator and the pipelines.

Current next steps: `docs/sqdlab_orchestrator_handoff.md`. Preferences: `sqdlab/PREFERENCES.md`.

## Implementation update, 2026-09-27

The original plan below is retained as the target, not a completion checklist.
Current usage is documented in `docs/sqdlab_usage.md`.

- The orchestrator reuses the existing QSENSE and UCJ sweep drivers. It supplies
  deterministic replicate seeds, dry runs, cache warmups, stage ordering, failure
  propagation and the simple invocation manifest. Seed matching is opt-in for
  the QSENSE driver so existing launchers retain their resume behavior.
- Uniform pair angles were reviewed and committed as `85592734` before this work.
- Shared rotation telemetry now records `S2_before` and `S2_after`; old missing
  post-rotation spin stays unknown.
- Existing UCJ directories are legacy. New declared recipes can be regenerated
  with `benchmark -f` or `report -f`; previous generated results are archived.
- Basic benchmark, ablation, report and diagnostic commands exist, including
  log-normality checks, paired-test sample-size warnings, effect-specific power
  planning and runtime-versus-shots plots. Tests cover driver argument parsing,
  failure handling, forced UCJ reruns, spin versus PySCF, and synthetic statistics.
- `studies/*_important_reruns.toml` now declares reruns, UCJ/HCI baselines and
  ablations; final headline QSENSE settings await the user's selection.
  `studies/*_current_results.toml` runs historical output-generation tests.
  Both historical reports have generated figures and compiled LaTeX tables.
  No production reruns were launched.
- `sweep --all` orchestrates the declared recipes. Analysis now applies
  `min_shots` and diagnostic runtime-plot filters. Inventory retains only the
  current snapshot; stale versions have been removed and inventories regenerated.
- Still outstanding from the original plan: manuscript-specific table/figure
  parity, full round/sector/theta diagnostics, seniority-weight tables, complete
  ablation presentation, and archival after parity. The new
  commands do not yet replace every historical notebook output.

---

# Consolidate analysis into one `analysis/` package + 3 config-driven scripts

## Context

About 20 notebooks and 8 scripts (`notebooks/n2_*`, `notebooks/fe2s2_*`, `experiments/*/qsense_amp_ablation_plots.py`, `*_goodturing_ablation_*.py`, `fe2s2_generate_tables_manuscript.py`, …) each reimplement the same steps: loading, deduplication, error computation, geometric statistics, OLS, plotting and LaTeX. The copies now disagree with each other:
- chemical accuracy: 1.6 vs 1.5936 mHa
- energy used: pre-rotation vs post-rotation
- subspace dimension: pre-split vs split-expanded
- 5 different "senset" parsers and 4 different round-file regexes
- 3 display names per scorer
- figures and the manuscript summary CSV get overwritten by whichever notebook ran last

The goal: one package that takes a per-system study config and writes all figures (PDF/PNG), LaTeX tables (booktabs), and tidy summary CSVs for **(a) benchmarking** and **(b) knob ablations + diagnostics**.

**Your decisions:**
- "SWA" = the window-size OLS test, generalized here to any knob.
- Data scope: `N2_sweep/**`, `Fe2S2_sweep/**` and the UCJ CSVs only. Legacy June–July data stays with its frozen notebooks.
- Superseded code is archived after a parity check.
- Baselines get their **best case**, declared up front.

## Layout

```
analysis/
  schema.py       canonical column names; normalize raw JSONL records; defaults for keys missing in older runs; code-regime tag
  taxonomy.py     ONE place for labels/colours: methods, angle sources, sensets, frames, pp variants
  load.py         runs table (JSONL), rounds table (round_history/summary), UCJ table; pp<->sample-only join; dedupe; audit
  references.py   FCI reference (pyscf direct_spin0 + S^2 check), cached by FCIDUMP sha256; frame-consistency assert; seniority weights
  baselines.py    UCJ best-reps selection; pyci HCI (hf/af seeds, eps sweep), cached to CSV
  stats.py        geometric mean/SEM factor; log-normality; OLS knob test (BH, Shapiro-Wilk, MDE, n_needed); matched-pair test
  plots.py        convergence vs shots/dim, forest, QQ, bars, round panels (style from notebooks/plot_style.py, moved here)
  latex.py        booktabs builders (generalized from fe2s2_generate_tables_manuscript.py)
  config.py       TOML study config -> dataclasses, validated (tomllib is stdlib)
  benchmark.py    python -m analysis.benchmark studies/fe2s2.toml   -> category (a)
  ablate.py       python -m analysis.ablate    studies/fe2s2.toml   -> category (b) knob effects + log-normality
  diagnose.py     python -m analysis.diagnose  studies/fe2s2.toml   -> round-level / spin / theta-tier / timing diagnostics
  inventory.py    python -m analysis.inventory studies/fe2s2.toml   -> data audit (run first; cheap)
studies/n2.toml, studies/fe2s2.toml
results/<study>/{figures,tables,csv,cache}/ + manifest.json + parity_report.md
```

Outputs are namespaced by study, so notebooks can no longer overwrite each other's files. Add `statsmodels` to `pyproject.toml`: it is installed in `.venv` but not declared.

## Canonical runs table (one row per diagonalized sample set, after deduplication)

| group | columns |
|---|---|
| provenance | `study, condition, sweep_dir, jsonl_path, record_kind (full/pp), run_date, code_regime (A/B/C), replicate, seed` |
| system | `system, geometry, frame, fcidump, fcidump_sha` |
| knobs | `method` (uniform, en, en_bandit_loo, en_bandit_block, en_bandit_loo_goodturing), `amp_access, rounds, window, beta, skip_unfunded, tol, angles` (mp2, en, en-csf), `orbene` (+ a config-declared `orbene_label`: FFP / ROHF5 / broken / diag_h1), `theta_ref` (max / 0 / hf), `supplement_mp2, senset` (always explicit, e.g. `0-2-4-6-8-10`), `shots, enrich, split_spins, pp_rot` (none / analytical_max1 / analytical_max20 / fd_max20) |
| outcomes | `E_before, E_after, E` (per the study's energy policy), `err = abs(E - E_ref)`, `dim` (diagonalized dimension), `dim_sampled` (pre-enrichment, taken from the sample-only twin), `S2, theta_{direct,donor,pool,discarded}, t_total, t_sampling, t_diag` |

**Loading rules.** Each of these encodes a trap found during exploration:
1. Read raw JSONL directly rather than through `read_jsonl_into_df`, which drops `rotation_info`, `spin_info` and `theta_tiers`. Fill missing keys with the defaults in the table below.

   | missing key | default |
   |---|---|
   | `pair_amplitude_source` | mp2 |
   | `orbene_source` | auto |
   | amplitude access (`en` scorer) | True |
   | `skip_unfunded` | False |
   | `seniorities` | 0..`max_seniority` |
   | `tol` | "regime-A default" |

2. Replicate and geometry/branch come from the **path**. Sweep dirs named `_STALE_` or `_pre_phasefix` are excluded unless a config opts in.
3. Join each pp record to its sample-only record via `basename(read_from) == associated SDs file`. This carries `theta_tiers`, `dim_sampled` and sampling timings across. Sample-only rows that have no pp twin are counted as "unprocessed", so in-progress sweeps don't crash the loader.
4. Deduplicate on all knobs + seed + replicate + pp_rot. For rotated rows keep the lowest `E_after`, using the logic of `qsense_amp_ablation_plots._dedupe_rotation_variants`. Duplicate and failed counts go into the manifest.
5. `code_regime` by run date:
   - A: before 09-10
   - B: 09-10..13
   - C: from 09-14 (phase fix + closed-form loo)

   `en` and loo rows in regime A/B get a pre-gauge-fix warning. The config decides whether to include them.
6. Sanity flags:
   - zero variance across more than one replicate (catches the known constant-energy MP2-RHF pp bug)
   - `S2 > 1e-3` (catches the wrong spin state at 2.50 Å with en-csf)
   - `round_summary.E0` is never compared to final energies (it is pre-enrichment)

## Study config (TOML), abbreviated

```toml
[study]      name="fe2s2"; label="[2Fe--2S] (10e,10o)"; occs=[5,5]; chem_acc_ha=1.6e-3; min_shots=10_000
[reference]  fcidumps=[...]            # all must share E_FCI within 1e-8, else hard error
[energy]     headline_pp_rot="analytical_max20"   # or "none"
[[condition]] name="EN-CSF"; dir="experiments/Fe2S2_sweep/casscf_orbitals_en_per_csf_orbene_sample-only"; frame="CASSCF"; fcidump="..."
[[condition]] name="MP2-ROHF5"; dir=".../casscf_orbitals_rohf_orbenes_sample-only"; orbene_label="ROHF5"; ...
[benchmark.qsense] condition="EN-CSF"; method="en"; rounds=3; window=1; sensets=["0-2-4-6-8-10","6-8-10","8-10"]
[benchmark.ucj]    dirs=[...]; fcidump="..."; reps=[1,2,3]; select="best"; match_pp_rot=true
[benchmark.hci]    eps=[1e-2,1e-3,1e-4,1e-5]; seeds=["hf","af"]; af_blocks=[[0,1,2,3,4],[5,6,7,8,9]]; af_valid_frames=["CASSCF","DMRG-rot"]; select="best"
[[ablation]] name="window"; factor="window"; levels=[1,3]; reference=1; filter={method=["en_bandit_loo","en_bandit_block"]}; blocks=["senset","rounds"]
[[ablation]] name="rounds_x_window"; factor="rounds"; interaction="window"; ...
```

Every figure caption and table caption is generated from this config and the manifest: replicate counts, frame, UCJ reps chosen, HCI seed. Captions are never typed by hand.

## `benchmark.py` — category (a)

**Fairness policy:**
- **QSENSE uses exactly one pre-declared configuration.** There is no picking the best QSENSE setting after the fact.
- **Baselines get their best case**, from variants declared in the config:
  - UCJ: CCSD-initialized and unoptimized. It gets the best `reps` per (geometry, shots), and it gets post-sampling rotation whenever QSENSE's headline uses it.
  - HCI: the better seed of HF and AF-Néel, per eps. AF is used only in frames where it is declared valid (it is invalid for the attempt-4 rotation).
- **One dimension rule everywhere:** `D` is the diagonalized dimension (`SDs_final` for UCJ, post-enrichment `dim` for QSENSE). This fixes the pre-split vs expanded mismatch in `fold_D`.

**The manifest checks the setup and writes `fairness_manifest.json`:**
- It hard-fails if any method's FCIDUMP gives a different E_FCI. The UCJ CSVs don't record their FCIDUMP, so the config declares it and the loader checks it against the `molecule` column.
- It warns about each of these:
  - UCJ has no spin completion (`standard_sqd.py` has no enrichment step) while QSENSE uses `--enrich_samples`.
  - The methods run in different frames.
  - Replicate counts differ.
  - Some rows are pre-gauge-fix.

**Outputs:**
- **Tables:**
  - `benchmark_headline.tex`: generalizes Table A. Rows are senset × shots; columns are |ΔE| (×s_g) and D for QSENSE and for best-case UCJ (with the reps it chose). The caption reports the fold ranges.
  - `benchmark_methods.tex`: generalizes Table B. Uniform, en, loo, block and Good-Turing side by side.
  - `benchmark_hci.tex`: D at chemical accuracy (log-log interpolation) and |ΔE| at matched D, for QSENSE, UCJ and HCI.
  - `baseline_variants.tex`: appendix table with every UCJ reps value and both HCI seeds.
- **Figures:** `err_vs_shots_*`, `err_vs_dim_*`. Each shows HCI curves for both seeds, the Hilbert-space dimension and the sector-dimension lines, one panel per geometry and senset.
- **CSVs:** `benchmark_summary.csv`, `runs.csv`, `ucj.csv`, `hci.csv`.

## `ablate.py` — category (b), knob effects

**Generic per `[[ablation]]` entry** (factor = any runs-table column):
- **OLS:** `log(err) ~ C(factor, Treatment(ref)) [* C(interaction)] + C(blocks…) + log(shots)`. It reports fold = exp(β) with a 95% CI, p, n, Shapiro-Wilk p on the residuals, a Q-Q plot, MDE (as a fold) and `n_needed`. BH-FDR runs across **all** tests in the study as one family. This is your "SWA" recipe from `n2_dmrg_rotated` c16–18, generalized.
- **Matched-pair check** (nonparametric robustness): pairs are matched on every other knob plus seed/replicate. Reports the Wilcoxon signed-rank test on Δlog err and the win rate. Generalizes `en_bandit_goodturing_ablation_main_effects.py`.
- **Degenerate entries:** anything with fewer than 2 replicates (e.g. the tol and window sensitivity sweeps) falls back to a descriptive table, with no p-values.

**Outputs:**
- **Figures:** `ablation_<name>_convergence` (error vs shots/dim by level), one combined `ablation_forest` plot, and `ablation_<name>_qq`.
- **Tables:** `ablation_<name>.tex` (levels side by side + ratio vs the reference, generalizing Tables C/D) and `ablation_tests.tex/csv`.
- **Log-normality:** `lognormality.pdf` (pooled standardized Q-Q, raw vs log) and `lognormality.csv` (per-cell Shapiro-Wilk p on raw vs log errors, for n ≥ 3). This justifies using geometric statistics.

**Knob entries the studies ship with:**
- rounds, window, rounds×window, beta
- scorer (uniform/en/loo/block/Good-Turing)
- amp access (en with vs without)
- estimator (MLE vs Good-Turing)
- skip_unfunded
- angles (MP2-FFP / MP2-ROHF5 / MP2-broken / EN / EN-CSF), θ-ref (sen-max / sen-0 / hf; N2 saddle vs stable HF)
- senset
- pp_rot variant
- frame (canonical vs DMRG-rotated)
- tol (descriptive only)

## `diagnose.py` — round-level and distribution diagnostics

The rounds table comes from `round_history`/`round_summary`, with metadata from the filename regex (`qsense_amp_ablation_plots.py:82`) plus the path. It is joined to the runs table so every round knows its run's final error and whether it reached chemical accuracy.

| output | contents |
|---|---|
| `diag_scores` | log10 score distribution by round and method; share of zero scores, number of distinct scores, Gini, top-5 share, Spearman r→r+1, Spearman(score, shots_adapt). Solver-tolerance line read from `diag_tol`, not hard-coded |
| `diag_zero_new_dets` | share of funded states with `new_dets_this_round==0`, per round. Only the newer 10-column files have this; older 8-column files are counted and skipped |
| `diag_sector_shots` + `sector_shots.tex` | share of cumulative shots per `lead_sen` vs the uniform share, by shots/method; runs that reach chemical accuracy vs runs that don't |
| `diag_rounds` | n_active, cumulative dets, E0 (labelled pre-enrichment) per round |
| `diag_spin` + `spin.csv` | ⟨S²⟩ of the diagonalized subspace per condition/geometry; flagged rows |
| `theta_tiers.csv/.tex`, `timing.csv` | EN-CSF tier fractions; per-stage `[TIMING]` breakdown parsed from stderr |
| `senweights.tex` | seniority-sector weights of the FCI ground state (the manuscript's `tab:fe2s2-senweights`, which no code currently builds) |

## Reuse, don't rewrite

| existing code | reused for |
|---|---|
| `notebooks/sweep_loading.py` `safe_gmean`, `geom_sem_bars` | `stats.py` |
| `notebooks/plot_style.py` | style + palette; becomes `analysis/style.py`, and the old module re-exports it |
| `notebooks/plot_fe2s2.py::seniority_sector_dim` | sector-dimension lines |
| `experiments/fe2s2_hci_seed_comparison.py::run_pyci_hci_convergence_curve` | HCI (hf/af) |
| `experiments/N2_sweep/qsense_amp_ablation_plots.py` `_dedupe_rotation_variants`, `ROUND_HISTORY_FILENAME_PATTERN` | dedup and round-file parsing |
| `notebooks/fe2s2_generate_tables_manuscript.py` `fmt_energy`, `fmt_dim`, `shots_label`, `replicate_count_str`, and the table skeletons | `latex.py` |
| `experiments/*/en_bandit_goodturing_ablation_main_effects.py::main_effect` | matched-pair test |
| OLS/BH/MDE code in `n2_dmrg_rotated.ipynb` c17–18, c22 | `stats.py` |

## Phases

1. **Scaffold + data layer.** schema, taxonomy, config, load, references, `inventory`, plus the two study TOMLs. Tests use fixture records from each schema era.
2. **Stats + LaTeX + plot primitives.** Unit tests compare against `sweep_loading` and against known OLS output.
3. **`benchmark.py`**, including HCI caching and the fairness manifest.
4. **`ablate.py`.**
5. **`diagnose.py`.**
6. **Parity pass** against current outputs, written up in `results/<study>/parity_report.md`.
7. **Archive.**
   - Move superseded notebooks to `notebooks/archive/`.
   - Move the per-sweep plot scripts to `experiments/archive/`.
   - Add a README mapping each file to the command that replaces it.
   - Update `docs/` with a short "how to analyze a sweep" page.

## Verification

- **Tests:** `pytest test_suite/test_analysis_*.py` covering:
  - normalization across schema eras
  - pp↔sample-only join
  - dedupe
  - the round-filename regex over every `round_history_*.csv` name on disk (must parse 100%)
  - geometric stats
  - OLS against statsmodels
  - LaTeX column counts
- **Parity:**
  - Reproduce `notebooks/Fe2S2_Adaptive_Sampling_rotated.csv` (geom_mean, geom_sem_factor, n, mean_sds).
  - Reproduce the numbers in `notebooks/fe2s2_all_tables.tex`.
  - Reproduce `N2_dmrg_rotated_summary.csv`, `N2_HF_orbs_pp_rot_summary.csv`, `Fe2S2_CASSCF_EN_orbenes_pp_rot_summary.csv` and `Fe2S2_CASSCF_round_scores_summary.csv`.
  - Reproduce the OLS window and rounds coefficients and the BH p-values from `n2_dmrg_rotated` (c17, c20) and `fe2s2_0-9_dmrg_rotated` (c34).
  - Tolerance is 1e-10 relative. Every deviation must trace to a documented fix (dedupe, the pooled-rounds bug, the fold_D definition).
- **End to end:** run inventory → benchmark → ablate → diagnose for both studies, then compile a stub `.tex` that `\input`s every generated table.

## Found during exploration (worth deciding soon; not blocking)

1. **The manuscript's Fe2S2 tables predate the 09-14 gauge fix.** They come from `Fe2S2_sweep/dmrg_ref_rotated` (runs dated 08-18..20), and the N2 HF/DMRG sweeps are from 08-19..26. Their `en` and `en_bandit_loo` numbers therefore come from pre-fix code. The pipeline will flag this; re-running is your call.
2. **The best-case UCJ policy needs a small UCJ re-run.** The re-run adds spin completion to `standard_sqd.py`. The Fe2S2 ROHF UCJ data also has only one replicate.
3. **Rerunning `fe2s2_0-9.ipynb` overwrites the manuscript source.** It clobbers `Fe2S2_Adaptive_Sampling_rotated.csv` and the shared `Figures_Fe2S2/*`.
4. **Known notebook bugs** that the new code fixes by construction:
   - the ROHF notebook's `FIGURE_DIR` points at a directory that doesn't exist
   - `n2_1_10` pools the R=3 and R=9 score trails
   - `n2_HF` uses the undefined `_scorer_title`
   - the ranking pre-filter bug
   - the stale "R∈{3,9}" and "unrotated CASSCF basis" captions
