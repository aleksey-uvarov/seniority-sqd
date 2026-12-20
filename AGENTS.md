# Repository instructions

## Working scope
- Work in this repository or the explicitly selected worktree. Sibling repositories
  are separate projects unless the task establishes a relationship.
- Read relevant existing documentation and code before changing behavior.
- Distinguish implementation facts, intended behavior, and research hypotheses.
  Report conflicts among code, tests, results, and documentation explicitly.

## Environment and verification
- Discover setup and test commands from the repository's actual manifests, CI,
  and documentation. Do not invent commands or claim unrun checks passed.
- Run focused verification and required project gates. Report limitations.
- Use isolated outputs for checks. Do not overwrite raw data, retained results,
  reference values, or expensive caches to make verification convenient.
- Before large sweeps or accelerator/cloud jobs, establish the intended compute
  budget from the task; ordinary local checks need no extra approval.
- Never request more wall time (`--time`) than the job will take. Estimate it from
  probes or earlier runs of the same calls, add a modest margin, and record the
  estimate and its basis in the job script header. When the cost of a step is
  unknown, probe it first or split the work into shorter jobs. Do not use a
  generous ceiling such as 24 h as a default.

## Research and code quality
- Preserve established units, conventions, approximation assumptions, and numerical
  contracts unless the task explicitly changes them. Explain scientific changes.
- Do not weaken tolerances or replace reference results merely to make tests pass.
- For new experiments preserve input/configuration/code/environment/RNG provenance
  appropriate to reproducibility. Retain failed and inconclusive outcomes as such.
- Prefer direct functions and existing utilities; introduce abstractions for actual
  needs. Remove unnecessary complexity while retaining useful scientific rationale.
- Keep numerical kernels separable from I/O and orchestration when useful. Do not
  impose a framework on a small exploratory analysis.

## Requested reviews
- When explicitly requested, use hostile-review. Its chemistry specialist is
  relevant only when the changed behavior warrants that domain review.
- Do not commit, push, merge, or publish review comments unless requested.

## Documentation map
Start at `docs/README.md`; it says which file answers what. Read only what the task needs.
- `docs/20_CODE__ARCHITECTURE.md`: before any cross-module change, read the section of the module you touch and verify its claims against the code.
- `docs/21_CODE__BUG_LEDGER.md`: before investigating a suspected bug, search it for the function or flag; an open entry may already say what is known.
- `docs/31_RESULTS__NEGATIVE_RESULTS.md`: before repeating an experiment or interpreting lack of improvement, check the recorded regimes and limitations.
- `docs/investigations/README.md`: one entry per past investigation (verdict, cause, where its data is, how to regenerate it); `docs/solved/` and `docs/unsolved/` hold the long pages.
- Run commands and the layout of `results/`, `studies/` and `experiments/` are in `README.md`. Use `.venv/bin/python`; do not use `uv run`.
- Do not load all docs.
