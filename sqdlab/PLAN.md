# sqdlab plan (updated 2026-09-28)

> **Status 2026-09-30:** committed (Python and TOML on `main`, this plan on the archive branch). The N2 and Fe2S2 re-run recipes
> were restricted by the user to en-csf and MP2 angles x exact PT (with and without amplitude access), MLE and Good-Turing
> deflated PT, rounds {3, 9}, 3 replicates, per-state seeding on (`studies/{n2,fe2s2}_important_reruns.toml` on `main`).
> Nothing has been launched.

**Status 2026-09-29 (uncommitted):** Steps 0, 1 and 4 done: the power analysis (`results/{n2,fe2s2,h2o}/power/power_table.md`) and the curated report
(`python -m sqdlab.report studies/<study>.toml [--compile-tex]`, ~30-90 figures and ~20-30 tables per study, `results/<study>/README.md` indexes them) are built,
reviewed three rounds (`docs/sqdlab_adversarial_review.md`) and regenerated for n2, fe2s2 and h2o. `orbene = diag_h1` is deprecated and `auto` without a sidecar
raises. **Replicates: 3** (user's choice, 2026-09-29; set in `studies/*_important_reruns.toml`). Nothing has been launched. **Figure revision done 2026-09-29** (uncommitted): `[[comparison]]` split (rounds_by_scorer, adaptive_scorers, good_turing, angle_source, mp2_orbital_energies, orbital_frame), legends with n/angles/rounds, dimension lines, all-scorer benchmark figures, per-figure `.tex`, DMRG seniority-weight bars, forest references; Fe2S2 UCJ baseline `frame = CASSCF`. The figure/table revisions the user asked for
next are in `docs/sqdlab_handoff_2026-09-29.md`.

Supersedes the original consolidation plan, kept in `sqdlab/PLAN_2026-09-26_original.md` (package layout,
loading rules and fairness policy there still apply unless this plan changes them). Preferences:
`sqdlab/PREFERENCES.md`. Start a new session by reading this file, then running the test suite.

---


## Context
The GPT session built the orchestrator (`sqdlab/sweep.py`) and a report pipeline, committed uniform
angles (85592734), then stopped partway through the user's last request:
- **Figures.** The user wants their notebook figure/table families reproduced. GPT produced an
  "atlas" of ~840 (Fe2S2) / ~1230 (N2) hash-named pages instead: ~460 per-run
  `diag_sector_shots_<hash>` pages plus paginated `all_conditions_*` pages, with no curated
  families. `plots.filename()` (`sqdlab/plots.py:17`) hashes every name, which violates the
  long-self-describing-names rule.
- **MP2.** Fe2S2 MP2 is deferred. FFP (1-RDM) and ROHF energies are forbidden or deprioritized.
- **One FCIDUMP per system.** Done for UCJ (state rotated back to the input basis; physics-diff
  audit found no unapproved changes). `studies/n2_important_reruns.toml` still lists 2 files for 1.10.
- **Review.** Engineering review round 1 is done; round 2 and the scientific review never ran.

User decisions this session:
- **Fe2S2 MP2 denominator:** the existing `broken` option = closed-shell Fock diagonal diag(H1+2J−K)
  (`main.py:86-100`). No code change; document it under that name. Historical runs ended stuck on
  the S=5 state; report that, don't hide it.
- **Headline (pre-declared, no post-hoc picking):** exact PT (`en`) with and without amplitude
  access; Good-Turing deflated PT; MLE deflated PT (`en_bandit_loo`); block leave-out. W=1, final
  analytical rotation ×20, between-round completion OFF. Report R=3 and R=9 side by side (rounds
  undecided, so no selection). `en_bandit_block` must be added to the re-run method lists.
- **Completion between rounds:** off in the main grid; one small robustness check only.
- **Replicates:** set by a pilot power analysis (step 1), specified by the user.
- **Extra scope:** H2O study (legacy read + re-run recipe). Out of scope and listed as such:
  reference-state investigation (kept separate), probability experiments, tol/window sensitivity.
- **Dropped families:** round-score metrics (Gini/Spearman/rank stability) and the method × shots
  heatmap (replaced by a grouped bar chart).
- **Raw data:** every experiment also gets its raw concatenated table as a CSV.

## Step 0 — small fixes (engineering, no physics)
- `sqdlab/ablate.py:74`: coefficient filter uses substring `factor in coef`, so `rounds` picks up
  `enrich_between_rounds` terms. Match the exact `C(factor…)` term.
- `sqdlab/sweep.py:88-90`: remove the hard-coded Fe2S2 MP2 guard (the TOML is the control;
  `fcidump_orbene.validate_sidecar_source` blocks the FFP sidecar). Remove the Fe2S2-only warm-up
  estimate printed for every study (`:141`).
- `sqdlab/config.py`: validate keys of `[benchmark.*]`, `[[ablation]]`, `[diagnostics]`
  (currently stored verbatim, so typos are silently ignored).
- One `err` column (err_after if pp_rot≠none else err_before), set once in
  `references.attach_errors`; delete the ~7 copies in benchmark/ablate/diagnose/atlas/rounds.
- Replace hash names everywhere: figures, `configuration_table_*`, `sector_shots_*`, curve IDs,
  `_cache_warmup/<16hex>`, the inventory subset suffix. Names come from knob tokens
  (`Knob.name_token`), e.g. `error_vs_shots_fe2s2_CASSCF_sen0-2-4-6-8-10_pprot-analytical_max20.pdf`.
- `fcidump_orbene.py` docstring: restore the deleted empirical record (why the generalized-Fock
  proxy was removed: Fe2S2 ~87% sign agreement, 6–9× scale). `main.py:670` points to it.
  Documentation only.
- Before relying on `orbene="diag_h1"` in EN-CSF/uniform recipes, verify that these paths never
  consume orbital energies (MP2 fallback off; unpruned pool at `mp2_thrsh=0`). If they do, stop and
  ask; `diag_h1` indexes sorted H1 eigenvalues by unrotated orbital index (`fcidump_orbene.py:111`).

## Step 1 — pilot power analysis (sets the replicate count)
New `sqdlab/power.py` plus the report flag `--only power`. Writes `results/<study>/power/`.
- **Data.** Every loaded QSENSE row (`load_runs` + `attach_errors`). Metric y = log10(err), with
  `err_after` for rotated rows.
- **Main-analysis subset.** Nuisance factors fixed at one default: completion off; one frame
  (N2 HF, Fe2S2 CASSCF); W=1; pp_rot analytical_max20, falling back to none if absent (record
  which); default senset (N2 0-2-4-6, Fe2S2 all sectors); one system per study (N2 1.10, Fe2S2).
  Primary crossed factors: scorer × rounds × angle source.
- **Pilot table.** Per condition (CELL): n, mean and SD of y, plus the geometric mean in mHa. The
  pooled within-cell SD σ_y per shot budget, with a one-sided 80% upper confidence limit (the
  conservative input).
- **Effect sizes.** Minimum effects Δ ∈ {0.05, 0.1, 0.2, 0.5, 1.0, 1.6} mHa. Each converts to a
  log effect at the observed baseline geometric error e0 of that shot budget:
  δ = log10(e0) − log10(e0 − Δ). The table marks Δ ≥ e0 as not applicable. Fold-change rows
  (1.25×, 1.5×, 2×) are added because the model is on the log scale.
- **Tests.** Replicates per cell for 80% power at α = 0.05, two-sided:
  - Paired t-test on log differences. SD of differences = σ_y·√(2(1−ρ)), with ρ estimated from
    pilot pairs sharing a seed, else ρ = 0 (conservative). Uses statsmodels `TTestPower`.
  - Wilcoxon signed-rank by Monte-Carlo simulation, resampling the pilot log residuals (no
    normality assumed). This respects the discrete floor: n ≥ 6 is needed to reach p < 0.05 at all.
  - OLS/ANOVA with the 3 crossed factors: power for the Δ contrast between two scorers, averaged
    over the other factors (n·cells observations per level). By simulation from the fitted model
    with pilot σ; statsmodels `FTestAnovaPower` as a cross-check.
- **Robustness check (smaller).** Repeat with each nuisance moved one at a time where pilot data
  exists (other system, 6-8-10, pp_rot none, W=3, other frame). Report how much σ_y shifts.
- **Output.** `power_table.csv/.md`: effect size × test → replicates per cell, per shot budget and
  system; pilot SDs; assumptions and caveats. Legacy pilot data is pre-fix / random-draw UCSF
  (the SDs are still informative). The user then picks the replicate count.

## Step 2 — re-run recipes (`studies/*_important_reruns.toml`, plus a new `studies/h2o*.toml`)
- **Main grid per system:** methods uniform, en (amp_access true/false), en_bandit_loo,
  en_bandit_loo_goodturing, en_bandit_block × rounds {3,9} × angles {en-csf, mp2, uniform}.
  - Fe2S2 MP2 uses `orbene="broken"`; N2 and H2O MP2 use their HF sidecar.
  - Nuisances fixed: completion off, W=1, β=0, skip_unfunded false, pp_rot analytical_max20,
    enrich on, split off, tol 1e-8.
  - Default senset. theta_ref: N2 "0", Fe2S2 "10", H2O "0".
  - Replicate count from step 1 (placeholder until then).
- **Robustness experiments (small, one nuisance each):** completion on (headline scorers, one system,
  EN-CSF); Fe2S2 senset 6-8-10; pp_rot none reused from the same samples (add "none" to post, free).
- **One FCIDUMP per system:** drop the second 1.10 path. Fe2S2 CASSCF = FFP 20260805 only.
- **Declarations:** `[benchmark.qsense]` headline as decided above. UCJ reps 1–3 with rotation;
  HCI hf+af seeds (Fe2S2), hf (N2/H2O). `[[ablation]]` entries for the three primary factors plus
  amp access, Good-Turing vs MLE, and completion.
- **H2O:**
  - `studies/h2o.toml` reads the June `experiments/H2O_compare_all` data as legacy. Its layout lacks
    the group level (`replicate_N/<method>/Results_*`), so `layout.locate` needs to accept that and
    infer the group from the results tag.
  - The re-run recipe mirrors N2: 6o8e, 0.96/1.44/1.92 Å, senset 0-2-4 per the manuscript
    tab:h2o-sen4.
  - UCJ via `prepare_ucj --reference input` (only T2 files exist).
- **Consolidate TOMLs:** merge `*_current_results.toml` analysis sections into `{n2,fe2s2}.toml`.
  That leaves two files per system: existing data and re-runs. Fix the live Fe2S2 `broken` MP2
  block and the frame-order mismatch in `fe2s2.toml`.

## Step 3 — curated figures and tables (replace the atlas dump)
- **New modules.** `sqdlab/figures.py` and `sqdlab/tables.py` replace the `atlas.py` pages and the
  `rounds._panels` per-run paging. Each family is one function over the runs table: filter, facet
  by what varies, geometric mean ± geometric SEM over replicates (reuse `stats.py`,
  `notebooks/plot_style.py`), and readable names.
- **Faceting.** Families facet only over knobs that vary in the data, and skip empty facets.
  Expected output is 30–60 figures per study.
- **Kept as numbers.** `cells.csv` and `curves.csv` keep full per-configuration data (no plots).

Figure families, from the notebook catalogue (F-numbers from the notebook inventory):
- **Benchmark**
  - error vs shots and error vs dimension, headline scorers + best-reps UCJ + HCI per seed
    (dim axis) + Hilbert/sector-dimension lines (F1, F3, F5)
  - dimension vs shots (F10)
  - error ratio to UCJ (F12)
  - UCJ all reps, rotated vs unrotated (F25)
  - HCI seed comparison (F32)
  - grouped bar chart: geometric-mean error per method at each shot budget, per system
    (replaces the F11 heatmap)
- **Ablations**
  - rounds × scorer (F15)
  - combined forest of all declared ablations (F16, F17)
  - residual Q–Q (F19)
  - R×W bars when both vary (F18)
  - amplitude access (F21)
  - Good-Turing / window / skip (F22)
  - angle-source and orbital-energy curves + bars (F26)
  - pp_rot variant bars + rotated vs unrotated (F23, F24)
  - senset comparison (F6)
  - frame comparison (F7–F9)
  - completion on/off
  - β collapse when β varies (F14)
- **Diagnostics**
  - zero-new-dets / zero-score per round (F29)
  - seniority shot share vs uniform, aggregated (F34)
  - θ tiers (F33)
  - runtime vs shots (F27)
  - spin: S2_before / S2_after vs shots with wrong-spin flags
  - pooled log-normality Q–Q
  - FCI seniority weights

Tables: T-A headline dual-axis; T-B scorers; T-C round scaling; T-D window; per-seniority best (T5);
ranking (T6); shots-to-chemical-accuracy (T7); energy + dimension (T8); dimension growth (T9);
chemical-accuracy ranking (T12); UCJ reps; HCI dimension at chemical accuracy; ablation tests (T11);
Good-Turing main effects/winners (T13); rotation variants + runtime overhead (T14); senweights;
power table. All tables are `\input` by one compiled `all_tables.tex`.

## Step 4 — raw data per experiment
- `results/<study>/raw/<experiment name>.csv`: the concatenated table the loader builds from all
  that experiment's JSONL files (normalized `load_runs` rows, before any filtering or aggregation).
  Includes processed rows, sample-only rows (`kind` column) and `err_*`.
- `results/<study>/raw/<UCJ experiment name>.csv`: the same for UCJ CSVs.
- Written by `sqdlab.report` (and `sqdlab.inventory`) on every run.

## Step 5 — run and check (no production sweeps)
- `report` on `{n2,fe2s2,h2o}.toml` (historical) and `--all --dry-run` sweeps on the re-run TOMLs.
- Numerical parity of the regenerated summaries against the notebook CSVs listed in PLAN.md
  (`Fe2S2_Adaptive_Sampling_rotated.csv`, `N2_dmrg_rotated_summary.csv`, …) to 1e-10 relative, or
  each deviation explained in `results/<study>/parity_report.md`.
- Visually check a sample of figures per family against the notebook originals.

## Step 6 — adversarial review (hostile-review skill, adapted to 3 agents)
- **Scope and rounds:** all uncommitted `sqdlab/`, `studies/` and driver changes. Up to 3 engineering
  rounds.
- **Engineering reviewers:** R1 correctness/performance/tests; R2 concurrency + code quality/smells.
  Fix Critical/High until clean.
- **Scientific review:** R3 runs last, after the engineering round converges. Findings go to the
  user before any physics change.
- **Record:** complete `docs/sqdlab_adversarial_review.md`.

## Step 7 — docs
- Rewrite `docs/sqdlab_usage.md` (stale per the audit) as a short "run and analyse a sweep" page.
- Update `sqdlab/PREFERENCES.md` and memory with this session's decisions (headline, MP2
  denominator, completion off, no hash names).

## Verification
- `.venv/bin/python -m pytest -q test_suite/test_sqdlab_*.py test_suite/test_rotation_spin.py
  test_suite/test_orbene.py test_suite/test_sweep_en_csf.py`, plus new tests:
  - figure/table naming has no hashes
  - ablation term matching
  - power calculator against statsmodels and a brute-force simulation
  - H2O layout parsing
  - one raw CSV per experiment, row count equal to the loader's
- Reports complete on all three historical studies, with `all_tables.pdf` compiling.
- Sweep dry-runs parse through the driver's argparse.
- The power table is produced and shown to the user before the replicate count goes into the TOMLs.
- Commit only when the user asks.
