# Handoff: sqdlab sweep orchestrator + end-to-end analysis pipeline (2026-09-26)

> **Status (2026-09-30): done.** The orchestrator and the report pipeline are in `sqdlab/` (also on `main`, Python only).
> Plan a sweep: `python -m sqdlab.sweep studies/<study>_important_reruns.toml --all --dry-run`; report:
> `python -m sqdlab.report studies/<study>.toml`. On 2026-09-30 the N2 and Fe2S2 re-run recipes were restricted to en-csf and
> MP2 angles x exact PT (with and without amplitude access), MLE and Good-Turing, with per-state seeding (`main`).

Paste everything below the line into a new Claude Code session opened at the repo root.

---

You are continuing work on the `seniority-sqd` repo. It implements QSENSE-SQD: sample-based quantum
diagonalization over seniority sectors, built on CSFs.

**Goal:** finish the `sqdlab/` package so that two commands cover the whole workflow:

1. **`python -m sqdlab.sweep studies/<x>.toml <sweep>`** launches any declared parameter sweep.
2. **`python -m sqdlab.report studies/<x>.toml`** (or an equivalent single entry point) regenerates
   every manuscript table, figure and summary CSV from whatever data is on disk.

**Do not launch production sweeps.** The user runs all re-runs personally. You verify the orchestrator
by dry-run: compare its commands, argument for argument, with the existing bash launchers. You may
also run one tiny smoke sweep into the scratchpad directory, but only after the user OKs it.

Read first:
- The memory index, especially `project_ucsf_determinism_and_sqdlab.md`.
- `sqdlab/PLAN.md`: a copy of the plan-mode plan. Its header lists the later decisions that
  change parts of it.
- `sqdlab/PREFERENCES.md`: the user's standing preferences.
- `docs/adaptive_scorer_gauge_and_floors.md` §6, which defines code regimes A/B/C.
- `studies/{n2,fe2s2}.toml`.
- `sqdlab/{registry,config,history,layout,load}.py`.
- `results/{n2,fe2s2}/inventory/inventory.md`, which shows what data exists and what is stale.

## Working rules the user has set

- **Method or physics code changes need explicit user confirmation before you edit.** That covers
  `main.py`, `utilcsf.py`, `select_ia_pairs_parallel.py`, `utils_sample_reallocation_*` and similar
  files. Propose the change with evidence, then wait for approval.
- **Commit only when asked.** Current branch: `en-csf-psi-ref-space-consistency`.
- **After each implementation step, run `/hostile-review`:** four reviewers, at most 3 rounds.
  - The scientific reviewer reads `docs/` first.
  - Fix Critical and High findings from reviewers 1–3 directly.
  - Take reviewer 4's findings to the user before changing anything.
- **Deprioritize parallelism and concurrency optimizations.** Treat them only as correctness issues:
  no two writers on one output directory or cache key.
- **Fairness policy:**
  - QSENSE gets one pre-declared headline configuration.
  - Baselines get their declared best case:
    - UCJ: the best `reps`, plus the same `pp_rot` as the QSENSE headline.
    - HCI: the better of the HF and AF-Néel seeds.
  - UCJ has no spin completion, as in the IBM paper. This is not a fairness violation. Record it in
    the fairness manifest, and don't add enrichment to UCJ.
- **Data scope:** Aug-25+ data under `experiments/{N2_sweep,Fe2S2_sweep}/**` plus the UCJ CSVs.
- **The user:** a quantum-chemistry researcher, strong on CASSCF and SQD, weaker on CCSD internals.
  Be terse; the user is often short on tokens.

## Repo state (all uncommitted; run `git status` first)

- **UCSF determinism fix (Claude's, user-approved and verified).**
  - Files: `select_ia_pairs_parallel.py` (`lowest_eigenpair`, `order_by_improvement`,
    `IMPROVE_TIE_HA=1e-10`), `csf_ucsf_cache.py` (`CACHE_VERSION=2`) and
    `test_suite/test_csf_ucsf_cache.py`.
  - The old pair order was a random draw, because ARPACK started from a random vector.
  - It should become its own commit, but only when the user says so. After it is committed, put
    the commit hash and time into the `ucsf_order_deterministic` CodeChange in `sqdlab/history.py`.
- **The user's own work; don't touch it.**
  - `pair_amplitude_source="uniform"` in `utilcsf.py`, `main.py` and the driver.
  - The 15-field selection-row schema, plus its test updates.
  - Launcher edits and the new uniform-angles launchers in `experiments/ref_scripts/`.
- **MP2 near-degeneracy clip is still 1e-5** (`utilcsf.py:897`, `utilcsf.py:1048`). The user said
  1e-4 is intended; b5916a3a is the regression. The user will restore it. After that commit lands,
  set `until=` on the `mp2_clip_threshold` CodeChange.
- **Untracked:** `sqdlab/`, `studies/`, `test_suite/test_sqdlab_{registry,layout,load}.py`.
  - Run the tests with
    `.venv/bin/python -m pytest -q test_suite/test_sqdlab_*.py test_suite/test_csf_ucsf_cache.py`.
  - All 74 pass.
- **No sweeps are running.**

## What Phase 1 already provides (reuse it; don't rebuild it)

- **`registry.py`** is the single source of truth for knobs.
  - **Knob fields:** each `Knob` maps config key ↔ column ↔ driver flag, with stage, stem,
    defaults and choices.
  - **Method fields:** each `Method` records `adaptive`, `amp_access` and `gauge_sensitive`.
  - **`driver_args(knob_values, method, call=sample_only|full|processing)`** already builds the
    driver argv. The orchestrator must use it.
  - Adding a knob should only ever touch this file.
- **`config.py`** already parses `[sweeps.*]`:
  - `Sweep(groups, methods, replicates, knobs, method_knobs, post, pp_label, cache_dir, orbene_file, seed_salt, resources, stage_outputs)`
  - `cell_knobs(group, method)`
  - `Resources.jobs_for(stage, method)`
  - It checks stage placement and rejects two sweeps that write the same
    condition/group/replicate/method.
- **`layout.py`** holds the on-disk layout and the round-file parser:
  - `method_dir`, `samples_dir`, `locate`, `results_tag`, `parse_round_file`.
  - `DRIVER` = `experiments/parameter_sweep_naive_grid_search.py`.
  - `UCJ_DRIVER` = `standard_sqd.py` at the repo root.
- **`history.py`** holds `CODE_CHANGES`.
  - Regressions still open have `until=None`.
  - It also provides `stale_tags(df)` and `regime(df)`.
- **`references.py`** computes the PyCI exact FCI per FCIDUMP, cached by sha256, and checks that
  frames agree to ≤1e-8 Ha.
- **`load.py`** builds the runs and UCJ tables:
  - joins pp rows to their sample-only twins
  - finds the exact UCSF-cache entry
  - adds staleness windows and dedupes
- **`inventory.py`** is the audit CLI. It publishes through a versioned symlink.
- **`probes.py`** tells whether a run is sensitive to the MP2 clip.

## Step 0: simplify first (the user found Phase 1 over-engineered)

**The triage machinery goes, once the re-runs land.** A lot of Phase 1 exists only to sort legacy
data by code epoch:
- `history.py`: CodeChange windows, stale tags and regimes
- `probes.py`
- the birth-time and resume windows in `layout.py` and `load.py`
- the exact UCSF-cache lookup in `load.py`
- most of `inventory.py`

Move it into `sqdlab/legacy/` so it stays usable on today's data. Plan to delete it after the
user's re-runs, and don't build anything new on top of it.

New data gets its provenance from one line per driver call in the sweep manifest: argv, git
commit, dirty flag, and times. That replaces all of the above for new data.

**Merge duplicate frames.** A frame means a distinct orbital basis, i.e. distinct integrals. It
does not mean a distinct file. Checked on 2026-09-26 by comparing integrals with pyscf:
- **Fe2S2:** `CASSCF`, `CASSCF_FFP` and `canonical` are the same Hamiltonian; their integrals
  agree to ≤1e-6. Merge them into one frame, `CASSCF`.
  - The FFP-vs-ROHF difference is the orbital-energy sidecar. That belongs to the `orbene` knob,
    not the frame.
  - `reopt` and `DMRG` really are different bases; their integrals differ by 0.1–0.6.
  - Result: 3 frames.
- **N2:** at 1.10, `stable_HF` is byte-identical to `HF`, so merge them.
  - `HF_legacy` is **not** a duplicate. Its orbital energies are identical, but the degenerate
    π pairs are mixed differently. Its integrals differ by up to 0.6, so it gives a different
    determinant basis.
  - Keep it, under an honest name. The old UCJ canonical data lives in this basis.
- **In code:** identify a frame by an integral fingerprint, not by the FCIDUMP path. Several paths
  can map to one frame.

**TOML redesign.** The user found `[conditions.*]` vs `[sweeps.*]` and the invented short names
confusing. Here is how it works today:
- `[systems.*.frames]` maps a molecule to its FCIDUMP files.
- `[conditions.*]` is a short alias for an *existing* results directory, used for reading.
- `[sweeps.*]` is a recipe for *generating* data (a knob grid), and it writes into a condition.

Replace both with a single `[[experiment]]` table:
- **Name:** the results-directory name *is* the identifier, and it is **long**. It is built
  mechanically by concatenating every fixed knob, e.g.
  `fe2s2_CASSCF_angles-en-csf_orbene-diag_h1_thetaref-max_csf0-9_ucsf0-9_enrich_ppmax20`.
  The user explicitly prefers long self-describing names to aliases.
- **Grid:** knobs held as lists are the swept axes.
- **Legacy data:** existing directories are listed under their current names with
  `generate = false`, so they are read-only.
- **Short names:** the only ones left are the method names the driver already uses.

Confirm the name format with the user before implementing it.

## Step 1: `sqdlab/sweep.py`, the orchestrator

**Stages.** Each `[sweeps.<name>]` runs these stages in order; each can be run on its own:

1. **`warmup`:** fills the UCSF cache.
   - One driver call per distinct UCSF cache key (use the `csf_ucsf_cache` key functions).
   - Calls run **serially**, so no two writers share a cache key.
2. **`sample`:** the driver with `--sample-only`.
   - One call per replicate × group × method.
   - Output goes to `layout.method_dir(...)`.
3. **`pp`:** the driver with `--from-samples`, reading the stage-2 outputs.
   - Output goes to the `pp_<label>` subdirectory.
   - Only `pp_forward` knobs are passed.
4. **`full`:** used instead of stages 2+3 when `post` is absent.

UCJ sources get their own stage that calls `standard_sqd.py`. It must support `pp_rot` including
`analytical_max20`; the user asked for UCJ with the analytical rotation.

**Seeds.** Replace the launchers' `/dev/urandom` seeds with
`seed = H(seed_salt, replicate, group)`, where H is a stable 32-bit hash.
- The same replicate and group give the same seed for every method and every knob value. That
  allows matched-pair tests across any knob, not just across methods.
- Record every seed in the manifest.

**Provenance manifest.** For every driver call, write one `sweep_manifest.jsonl` line containing:
- the argv
- `git rev-parse HEAD`
- the dirty flag
- the start and end times
- the exit code

This is all the provenance that new data needs.

**No preflight subsystem.** The user considers it over-engineering. Keep only three things:
- `Knob.check` validation, which already exists.
- A missing-file error.
- A warning on a dirty working tree; the dirty flag is also recorded in the manifest.

**Resources.**
- `Resources.cores` / `max_concurrent`, and `jobs_for(stage, method)` passed as `--n-jobs`.
- Pin threads with `OMP_NUM_THREADS` and the matching variables.
- **Keep it simple:** a bounded process pool with one driver per method directory. No further
  parallel tuning.

**Staging.** When `stage_outputs=true`, run `git add -f` on the outputs after each call, serialized,
the same way the bash launchers do.

**CLI.** The CLI takes `--dry-run`, which prints the commands and a cost estimate (call counts, and
UCSF cache misses at ~4 min each for Fe2S2 all-sectors), plus `--stage`, `--replicates` and `--only`
(a group/method filter).

**Acceptance tests for this step:**
- **Launcher parity.** For every existing `[sweeps.*]` table, compare the dry-run output argument by
  argument with the matching bash launcher in `experiments/ref_scripts/`:
  - `encsf_gt` ↔ `run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation_{sample_only_local,pp}.sh`
  - `encsf_sen0_gt_stable` ↔ `run_n2_stable_HF_orbitals_en_csf_sen0_ref_en_bandit_goodturing_ablation_{sample_only_local,pp}.sh`

  The only allowed differences are the seeds and the output directory.
- **Expressibility.** Each of these must be writable as a TOML sweep and must dry-run cleanly. They
  are the user's intended re-runs, so they double as acceptance tests. Add them to the study TOMLs
  **commented out or marked as not launched**; the user decides when to run them.
  - **Fe2S2, CASSCF frame:**
    - EN-CSF main grid: five methods × sensets {0-2-4-6-8-10, 6-8-10, 8-10}, rounds 3, window 1.
    - MP2 angle-source ablation over orbital energies FFP / ROHF5 / broken.
    - `encsf_gt_v2`: rounds × window × skip_unfunded.
    - Amplitude-access ablation.
  - **N2, 1.10 / 1.50 / 2.50, HF frame:**
    - EN-CSF main grid.
    - θ_ref ablation over {0, max, hf}.
    - Angle source over {mp2, en-csf, uniform}.
    - `encsf_sen0_gt_stable`.
  - **UCJ for both systems:** reps 1, 2, 3; `pp_rot` none and analytical_max20.
- **Unit tests** for seed stability, manifest round-tripping and experiment-name generation.

## Step 2: the analysis primitives (`stats.py`, `latex.py`, `plots.py`)

Build what the plan specifies:
- geometric mean and SEM factor
- the window-size OLS test the user calls "SWA", generalized to any knob:
  `log err ~ C(knob) [* interaction] + blocks + log shots`, with BH-FDR across the whole study,
  Shapiro–Wilk on the residuals, and MDE / n_needed
- a matched-pair Wilcoxon test on the shared seeds
- log-normality diagnostics
- booktabs tables whose captions are generated from config and data
- plot style taken from `notebooks/plot_style.py`

Reuse the existing code listed in the plan's "Reuse, don't rewrite" table.

## Step 3: the end-to-end pipelines

- **`benchmark.py`:**
  - QSENSE headline vs UCJ at its best `reps` vs HCI at its best seed. HCI comes from pyci, cached;
    see `experiments/fe2s2_hci_seed_comparison.py`.
  - Writes `fairness_manifest.json`.
  - Hard-fails when E_FCI disagrees across frames.
- **`ablate.py`:** one test per declared `[[ablation]]`, plus the forest plot and log-normality.
- **`diagnose.py`:**
  - score distributions per round
  - share of states with zero new determinants
  - shots per local seniority sector
  - ⟨S²⟩ of the diagonalized subspace
  - θ tiers
  - the seniority-weights table
- **`report.py`:** the one entry point. It runs inventory → references → benchmark → ablate →
  diagnose, writes `results/<study>/{tables,figures,csv}`, and compiles a stub `.tex` that
  `\input`s every table.

**Legacy data:** the pipeline runs on whatever `[[experiment]]` entries are listed. Until the
re-runs land, legacy entries may use `sqdlab/legacy/` tags for warnings, but no new code should
depend on them.

The pipeline must run cleanly on **today's** data. The flagged data problems should show up in the
output as warnings; they must not crash the run. The known problems are:
- **Stale rows everywhere:** every current row carries `ucsf_order_deterministic`.
- **Pre-gauge-fix scorers:** all MP2 conditions are regime A.
- **Energies stuck at S=5:** Fe2S2 `mp2_broken` and `en_aufbau` sit on the exact S=5 eigenstate,
  E = −116.50140331526612.
- **Wrong spin:** N2 2.50 Å EN-CSF lands at S²=12.
- **Never post-processed:** the N2 conditions `encsf_hf_gt`, `encsf_hf_qamp` and `encsf_sen0_gt`.
- **Different active spaces:** N2 stable-HF at 1.50 and 2.50 is a different active space, with FCI
  +3.09 and +30.3 mHa above saddle HF. Never pool it with the saddle-HF results.

## Step 4: parity and archive

Reproduce the old notebook outputs listed in the plan to 1e-10 relative, or trace each deviation to
a documented fix. Then move the superseded notebooks and scripts to `archive/`, with a README that
maps each file to the command that replaces it. Add a short "how to run and analyze a sweep" page to
`docs/`.

## Open decisions to raise with the user

- **Regime in the cell key:** should the A/B/C regime join the experimental-cell key
  (`columns.CELL`)? Once the stale-row policy excludes old data by default, this matters less.
- **Experiment names:** confirm the long experiment-name format and knob order.
- **Report command:** `sqdlab.report` as one command, or keep separate
  benchmark/ablate/diagnose CLIs as well?
- **Commit split:** how to split commits between the determinism fix and the user's own
  uniform-angles work.
