# Working preferences for sqdlab (and the repo)

These preferences were collected from the user's instructions up to 2026-09-27. Follow them when
extending `sqdlab/`.

## Scope and ownership

- **Who does what.** The user launches all production sweeps and re-runs. Claude builds the
  orchestrator and the analysis pipelines, and verifies them by dry-run. A tiny smoke run is fine
  only with the user's OK.
- **Scope of the pipelines.** Build an orchestrator plus end-to-end pipelines that regenerate every
  manuscript table, figure and summary CSV. Outdated manuscript tables are meant to be regenerated
  by this code.
- **Data scope.** Aug-25+ data under `experiments/{N2_sweep,Fe2S2_sweep}/**` plus the UCJ CSVs.
  Older data stays with its frozen notebooks.
- **Old notebooks and scripts.** Archive them after a parity check; don't delete them.

## Design

- **Reuse the validated drivers.** Orchestration calls
  `experiments/parameter_sweep_naive_grid_search.py`; preserve its grid and
  execution logic. Keep the sweep manifest simple.
- **Lean over clever.** Avoid over-engineering. Legacy-triage machinery is temporary and should not
  grow: staleness history, audits, preflight checks, provenance guessed from timestamps. For new
  data, provenance is simply the git commit recorded in the sweep manifest.
- **Long, self-describing names.** Name experiments and results directories by concatenating their
  knobs, even when the name gets long. Don't invent short aliases.
- **One config concept.** Use one `[[experiment]]` entry per results directory, serving both to
  generate data and to read it. Lists are the swept axes.
- **Frames are Hamiltonians, not files.** A frame is a distinct set of integrals. FCIDUMPs that
  differ only in name or orbital-energy sidecar are the same frame; the sidecar belongs to the
  `orbene` knob.
- **Easy to tune and extend.** Adding a knob should mean touching one place (`registry.py`).
- **Parallelism and concurrency optimizations are deprioritized.** They matter only when they would
  produce wrong results.
- **Keep UCSF generation deterministic and cheap.** Target sizes go to at least 22o16e.

## Science and fairness

- **Method or physics code needs explicit confirmation.** Changes to `main.py`, `utilcsf.py`,
  `select_ia_pairs_parallel.py`, `utils_sample_reallocation_*` and similar files require the user's
  explicit confirmation first. Propose with evidence, then wait.
- **Fairness policy.**
  - Declare baselines at their best case up front.
  - QSENSE gets exactly one pre-declared headline configuration; no cherry-picking afterwards.
  - UCJ: CCSD-initialized and unoptimized. It gets its best `reps`, and it is **not rotated**: the post-sampling orbital
    rotation is part of the QSENSE method, so UCJ is compared unrotated (`pp_rot = none`) by default (user, 2026-09-29).
  - HCI: the better of the HF and AF-Néel seeds.
- **UCJ spin completion.** UCJ has no spin-completion step, following the IBM paper. That is not a
  fairness violation; record it, but don't "fix" it.
- **UCJ legacy and regeneration (2026-09-27).** Treat existing UCJ experiments as
  legacy; allow the benchmark command to regenerate declared UCJ recipes with `-f`.
- **Diagnostics (2026-09-27).** Record spin before and after rotation in
  `rotation_info`; provide log-normality and statistical-power limitations and
  runtime-versus-shots plots. A p-value-resolution bound is distinct from power.
- **MP2 orbital energies (2026-09-27).** Never use original FFP/CASSCF energies that require the correlated 1-RDM. Naive-HF N2 uses its matching mean-field sidecar. Fe2S2 MP2 generation is deferred pending an approved denominator source. ROHF was tried but not followed up and is deprioritized given time constraints; do not add ROHF work.
- **MP2 clip threshold (confirmed 2026-09-27).** The MP2 near-degeneracy clip is 1e-5 Ha.
- **Report structure (2026-09-29).** A study TOML is `studies/<system>.toml` (existing data, read only) plus `studies/<system>_important_reruns.toml`
  (re-run recipes, same declarations). One `[[ablation]]` is one figure, one table and one test; a family is a handful of figures, never one per
  configuration (the 800-page atlas is the anti-pattern). Names are concatenated knob tokens, never hashes. Nothing is pooled silently: a knob that
  varies inside a summarized cell is an error, and the main-analysis subset (`[power]` filter) pins the nuisances (`"unset"` keeps rows left at the
  driver default). The headline (`[benchmark.qsense]`) may differ only in scorer, amplitude access and rounds; UCJ is not given the headline's rotation.
- **Ablation against comparison (2026-09-29).** An *ablation* flips one knob or switch on/off (completion, rotation, spin completion, amplitude access,
  window, beta, seniority set) and gets a figure, a table, tests and a forest panel; a *comparison* sets categorical variants of one knob (scorers, angle
  sources, orbital frames, orbital-energy sources, round counts) and gets a figure in `figures/diagnostics/` and a table, no tests. **Figures:** every legend
  entry states replicates, angle source and rounds; every dimension plot draws the Hilbert-space and full-seniority-sector dimensions as dotted lines; every figure
  has a `.tex` (short and long caption with date, datasets, provenance, code regimes, git commit, reference source); seniority weights are bars, with low-bond-dimension DMRG
  from `[diagnostics] dmrg_bond_dims`; forest plots name their reference. Fe2S2's UCJ baseline is `UCJ_SQD` only.
- **"SWA".** This means the window-size OLS significance test, generalized to any knob.

## Process

- **Hostile review.** After each implementation step, run `/hostile-review`: four reviewers, at
  most 3 rounds. The scientific reviewer reads `docs/` first. Findings from the scientific reviewer
  go to the user before any change is made.
- **Commits.** Commit only when asked.
- **Communication.** Be direct and practical, and keep it short; the user is often short on tokens.
  The user is a quantum-chemistry researcher, strong on CASSCF, FCI, DMRG and SQD, and less
  familiar with CCSD internals.
