# Adversarial review, 2026-09-27

Scope: the current orchestrator, loaders, statistics, report/plot/table generation,
MP2 input policy, UCJ preparation/basis translation, study recipes and their tests.
Unrelated staged experimental data was excluded. Three independent reviewers:
correctness/performance/tests; concurrency/code quality; scientific correctness.
The scientific review runs after the engineering fixes, as requested. Maximum
three review rounds, following the user's pasted hostile-review guide.

## Engineering round 1

| Reviewer | Severity | Finding | Resolution |
|---|---|---|---|
| Correctness | Critical | Separate UCJ wrapper invocations all write local replicate=1; loader collapsed study replicates | Directory replicate_N is authoritative; producer-shaped regression test |
| Correctness | High | Missing numeric/string/Boolean ablation reference crashes or invents an OLS contrast | Restrict to declared levels; require reference plus another observed level with complete model inputs; tests for all three types |
| Correctness | Medium | Removed HCI/UCJ outputs remain in regenerated reports | Clear optional trajectories and baseline tables |
| Correctness | Medium | Theta deduplication drops distinct full-mode configurations sharing a seed | Preserve sampling settings and full-mode source identity |
| Concurrency | High | UCJ A→B→A grid edits resume an obsolete success | Resume only the latest attempt for each output directory; regression test |
| Concurrency | High | Interrupted forced UCJ rerun can inherit an old success | Persist pending attempt before replacing output; interruption regression test |
| Concurrency | High | Same-basename sidecars or duplicate methods create overlapping writers | Reject duplicate group directory names and duplicate methods |
| Concurrency | High | HCI cache readers can consume partially written trajectories | Per-key lock and atomic cache publication |
| Concurrency | Medium | Removed round diagnostics remain in report compilation | Clear module-owned figures/tables before regeneration; regression test |

Round-1 totals: correctness 1 Critical, 1 High, 2 Medium; concurrency 4 High,
1 Medium. The report will be updated with verification and the final scientific
review; this intermediate record is not a clean-bill claim.

# Analysis-pipeline review, 2026-09-29

Scope: the rewritten report pipeline (`sqdlab/{analysis,store,benchmark,ablate,diagnose,rounds,parity,power,tables,figures,plots,latex,report,baselines,stats}.py`,
`studies/*.toml`, `test_suite/test_sqdlab_*.py`). Two reviewers per round (correctness/performance/tests; style and best practices), three rounds, as requested.
The concurrency and scientific reviewers did not run: this pass changed no method or driver code.

| Round | Reviewer | Critical / High | Medium / Low | Fixed |
|---|---|---|---|---|
| 1 | Correctness | 1 / 8 | 10 / 8 | all Critical/High, most Medium |
| 1 | Style | 0 / 6 | 20 / 3 | Highs (hand-typed knob lists, magic values, diagnose warning slicing, duplicated helpers), dead code |
| 2 | Correctness | 1 / 2 | 7 / 7 | all (one Critical was a regression of a round-1 fix) |
| 2 | Style | 0 / 0 (two rated "Medium-High") | 22 / 4 | type hints, duplicate helpers, golf-style modules reformatted |
| 3 | Correctness | 0 / 2 | 3 / 8 | both Highs and the cheap Mediums |
| 3 | Style | 0 / 1 | 14 / 7 | see "Open" |

Findings that changed results or would have: settings silently pooled in the main-subset tables and convergence figures (h2o beta, Fe2S2 tol and
skip_unfunded, now an error, `analysis.summarize_cells`); the scorer ablation matching no pairs (NaN window/beta of exact PT against the bandit scorers);
`sig()` printing 0 for errors below 1e-4 mHa; headline restrictions silently skipped for tables that lack the column; one rotation chosen for all systems;
UCJ sources and frames merged in the reps table; NaN counted as parity agreement; the mean dimension missing from the parity verdict.
Each has a regression test in `test_suite/test_sqdlab_review.py`.

Open (deferred by decision, not forgotten): the CSV file names are string literals shared by producers and consumers (`store.read` returns an empty frame for a
misspelt name); `sweep.cache_key` duplicates `main.py`'s cache-key logic (driver code needs explicit confirmation); `rounds.load` takes 56 of the 65 s of an N2 report;
two ablation tables are wider than the page in `all_tables.pdf`; `study_references` puts the FCI cache under the study directory whatever `--output-dir` says;
`report` removes `csv/ figures/ tables/ raw/` of its output directory without a marker check; uniform rows at budgets where no adaptive scorer has rows are
left out of `scorers.tex`; round files below `min_shots` are listed as unmatched; long lines (tables.py, figures.py) and single- against double-quote style across
older modules; `diag_h1` combined with MP2 is a warning, not an error (the requested behavior); `--from-samples` reprocessing needs a sidecar even for
EN-CSF and uniform angles (the requested `auto` behavior).
