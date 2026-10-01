# Handoff: sqdlab figure/table revision (2026-09-29)

> **Status (2026-09-30): done.** The figure and table revision below was implemented on 2026-09-29 (see `sqdlab/PLAN.md`,
> `docs/sqdlab_usage.md`). Regenerate a report with `python -m sqdlab.report studies/<n2|fe2s2|h2o>.toml --compile-tex`.

Paste everything below the line into a new Claude Code session opened at the repo root. It supersedes `docs/sqdlab_orchestrator_handoff.md` (2026-09-26) for
the analysis side; the orchestrator part of that file still holds.

---

You are continuing work on `seniority-sqd` (QSENSE-SQD). The user runs every production sweep; **never launch one** (dry-runs are fine). **Commit only when asked.**
Method/physics files (`main.py` (CRLF), `utilcsf.py`, `select_ia_pairs_parallel.py`, `utils_sample_reallocation_*`) need explicit confirmation before any edit.
Be terse. Read first: the memory index, `sqdlab/PREFERENCES.md`, `sqdlab/PLAN.md` (status note), `docs/sqdlab_usage.md`, `docs/sqdlab_analysis_coverage.md`,
`docs/sqdlab_adversarial_review.md` (last section), `docs/manuscript_outdated_items.md`. Run `.venv/bin/python -m pytest -q test_suite/test_sqdlab_*.py` for a baseline
(148 passed; 405 passed, 3 skipped for the whole `test_suite`). Regenerate a study with `.venv/bin/python -W ignore -m sqdlab.report studies/<n2|fe2s2|h2o>.toml --compile-tex` (about 1-3 min each).

## State

`sqdlab/` (untracked) has the full pipeline: `analysis.py` (selection, `summarize_cells` refuses to pool settings), `store.py`, `benchmark.py`, `ablate.py`,
`diagnose.py`, `rounds.py`, `parity.py`, `power.py`, `tables.py`, `figures.py`, `plots.py`, `latex.py`, `report.py`. `results/{n2,fe2s2,h2o}` are regenerated (35/42/28
figures, 26/29/20 tables). Three hostile-review rounds are recorded in `docs/sqdlab_adversarial_review.md`, with the deferred items listed.

## Decisions made this session (2026-09-29)

- **Replicates for the re-runs: 3.** Set in `studies/*_important_reruns.toml`; nothing has been launched (dry-run plans 12 sample + 12 pp calls per experiment and replicate).
- **Main analysis restricted to the default `tol` (`tol = "unset"`) and `skip_unfunded = false`** in all three `[power]` filters.
- **UCJ is not rotated** (user, 2026-09-29): the post-sampling orbital rotation is part of the QSENSE method. The benchmark compares UCJ's best `reps` per budget with
  `pp_rot = none` by default (`[benchmark.ucj] pp_rot` can pin another; `pp_rot_ucj` is recorded in `headline_comparison.csv`); the `match_rotation` option is gone; the UCJ
  recipes in `studies/*_important_reruns.toml` have `pp_rot = "none"`. The earlier same-rotation rule is deleted from `PREFERENCES.md`.
- Pooling across the existing sensitivity experiments is expected to disappear with the re-runs; the code now refuses it anyway.
- N2 EN-CSF replicate folders holding two samples with different seeds (an hour apart): the loader averages a folder's samples into one replicate, the notebook counted
  each. One sample per replicate in the re-runs removes it.
- **Unresolved, ask the user:** the Fe2S2 "reopt" UCJ source (`UCJ_SQD_CASSF_ROHF_orbenes/reopt` against `UCJ_SQD`/CASSCF). The user said it came from the DMRG-rotated-frame
  investigation and to "just use the FFP as you said"; the question this answered was lost to a context compaction, so confirm what is meant before changing the UCJ
  baseline selection. (MP2 orbital energies from the correlated FFP/CASSCF 1-RDM stay forbidden by `validate_sidecar_source`; the Fe2S2 MP2 denominator is `broken`.)

## The user's critique of the regenerated figures and tables (all still to do)

1. **"Ablation" means one knob or switch flipped on/off.** Comparisons of categorical variables (scorers, angle sources, ...) are not ablations. Move them out of
   `figures/ablations/` into `figures/diagnostics/` and rename them (e.g. `comparison_scorers`, `comparison_angle_source`); keep ablations for real switches (completion,
   rotation, spin completion, amplitude access, window, beta, seniority set, ...). Needs a declaration split (`[[ablation]]` against a new `[[comparison]]`, or a `kind` key)
   in `config.py`, `figures.py`, `tables.py` and the study TOMLs; the forest/effects/OLS tests stay for ablations only. Propose the split and let the user pick which go where.
2. **Wrong legend in `results/fe2s2/figures/ablations/ablation_angle_source.png`:** it mixes angle sources with "Exact PT". Likely cause: `plots.level_label(value)` maps any
   value that is a key of `plots.SCORERS` to the scorer label, and `en` is both a scorer and an angle-source level (`angles = en` in `casscf_orbitals_en_pair_source`).
   Give `level_label` the factor (apply scorer names only when the factor is `method`/`scorer`) and check every ablation legend.
3. **Every legend entry states the replicate count, the pair-amplitude (angle) source and the number of rounds** (e.g. `MLE deflated PT, EN-CSF angles, R=3, n=5`;
   `n` from `summarize`, a range if it varies with shots).
4. **All dimension plots draw two dotted lines: the full Hilbert-space dimension and the dimension of the full seniority sectors of the set in use** (`figures.dimension_lines`
   exists but is only used by the benchmark figures; extend to the convergence, ablation-vs-dimension and dimension-vs-shots views, horizontal for the latter).
5. **`error_by_method_bars` draws too few scorers** (headline only). Include every scorer with data in the main-analysis subset.
6. **Same for the error-vs-shots figures** (benchmark family shows the headline only): add an all-scorers version.
7. **Error vs dimension: two figures**, one with only exact PT without amplitude access (`en_noamp`), one with **all** scorers that have data.
8. **A `.tex` next to every figure**: a figure environment with `\includegraphics` of the PDF, a short caption (`\caption[short]{long}`) and a long caption stating the date
   generated, the datasets (study TOML, experiment names, filters), and all provenance (replicates, rounds, angle source, rotation, code regimes/stale tags of the data,
   git commit, reference energy source). Provenance is available from `study`, the `fairness_manifest.json`, `results/*/csv/` and `sqdlab/legacy/windows.annotate`
   (run in memory; it needs the loader's issue report).
9. **Seniority-weight figures are always bar plots** (`figures.fci_weights` draws lines now), and they include the seniority weights of a **low-bond-dimension DMRG** state,
   starting at bond dimension 10, **specifiable from the study TOML** (add a key, e.g. `dmrg_bond_dims = [10]` on the system or a `[diagnostics]` table, validated in
   `config.py`). `seniority.py` computes the FCI weights with PyCI; the DMRG weights need the DMRG wavefunction (look at the existing rotation/DMRG code and the
   `dmrg` frames first; propose the method before adding a dependency).
10. **Forest plots state their reference in the legend** (`effects_by_shots` and `forest`: "fold against <reference>").

Other open items from the review (deferred): CSV names as shared constants; `rounds.load` speed; the two too-wide ablation tables in `all_tables.pdf`; `report` deleting its
output directories without a marker check; `study_references` ignoring `--output-dir`; line length and quote style. Before finishing, run `/hostile-review` (two
reviewers were used last time: correctness/tests and style; the user asked for those).

## Manuscript

`docs/manuscript_outdated_items.md` lists which tables and figures are certainly, probably and not outdated, and the label/placeholder defects in the draft.
