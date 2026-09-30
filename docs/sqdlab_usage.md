# Run and analyse a sweep

`sqdlab` runs the existing drivers (`experiments/parameter_sweep_naive_grid_search.py`, `parameter_sweep_standard_sqd.py`)
from TOML recipes and regenerates every figure, table and CSV from the result files. The user launches production
sweeps; everything below except `sqdlab.sweep` without `--dry-run` only reads existing results.

## Study files

Two files per system, in `studies/`:

| File | Content | Report goes to |
|---|---|---|
| `n2.toml`, `fe2s2.toml`, `h2o.toml` | Existing data (read only), the declared headline, ablations and notebook-parity checks | `results/<system>/` |
| `n2_important_reruns.toml`, `fe2s2_important_reruns.toml`, `h2o_important_reruns.toml` | Re-run recipes (main grid, two robustness experiments, UCJ) with the same declarations | `results/<system>/important_reruns/` |

The replicate counts in the re-run recipes are placeholders until they are chosen from the power analysis
(`results/<system>/power/power_table.md`). One `[[experiment]]` is one results directory; it is named by concatenating
its fixed knobs. A frame is a Hamiltonian (one FCIDUMP per system in the re-runs).

## Commands

```sh
python -m sqdlab.sweep studies/n2_important_reruns.toml --all --dry-run      # plan; drop --dry-run to launch
python -m sqdlab.sweep studies/n2_important_reruns.toml <experiment> --stage sample --replicates 1,2
python -m sqdlab.report studies/n2.toml --compile-tex                        # the whole report
python -m sqdlab.report studies/n2.toml --only power                         # pilot power analysis (slow)
python -m sqdlab.inventory studies/n2.toml                                   # load audit of the existing data
python -m pytest -q test_suite/test_sqdlab_*.py
```

`report` removes what it wrote before (`csv/ figures/ tables/ raw/`; the FCI/HCI caches and `power/` stay), then writes:

```
results/<study>/
  README.md                index of everything below, with one line per figure
  raw/<experiment>.csv     every row the loader read from that experiment (processed and sample-only rows; `kind`), before any filtering
  csv/                     the summaries every figure and table is drawn from (cells.csv: one row per configuration and budget)
  figures/{benchmark,convergence,ablations,diagnostics}/   PDF, PNG and a .tex (figure environment, short and long caption with provenance) per figure; all_figures.tex/.pdf collects them
  cache/                   FCI/HCI/DMRG caches (kept between reports)
  tables/                  one .tex per table; all_tables.tex/.pdf collects them
  parity_report.md         agreement with the notebooks' summary CSVs (when declared)
  power/                   pilot power analysis (from --only power)
```

## Declarations (in the study TOML)

- `[benchmark.qsense]` is the headline, declared before the data: one experiment's rows, where only the scorer and the
  round count may differ. `[benchmark.ucj]` (`reps`, `include_legacy`, optionally `pp_rot`) and `[benchmark.hci]` complete it. `[benchmark.ucj]` may restrict the baseline by any UCJ column, e.g. `frame = "CASSCF"` (Fe2S2: `UCJ_SQD` only, not the legacy re-optimized-basis source).
  UCJ is not rotated (the rotation is part of the QSENSE method): its best `reps` per budget is compared with `pp_rot = none` unless `[benchmark.ucj]` pins another; the rotation used is recorded (`pp_rot_ucj`).
- `[[ablation]]` is one knob switched on/off (completion, rotation, spin completion, amplitude access, window, beta, seniority set); `[[comparison]]` sets
  categorical variants of one knob against each other (scorers, angle sources, orbital frames, orbital-energy sources, round counts): the same keys, but only
  a figure (`figures/diagnostics/comparison_<name>`) and a table (`comparison_<name>`), no paired/OLS tests and no forest. An ablation:
  `factor`, `reference`, `levels`, the `filter` that fixes everything else, and
  the `blocks` (knobs that vary and are modelled, one panel row each). A knob that varies inside a panel and is not listed is an
  error; knobs that come with the factor (the orbital energies with the angle source, a scorer's window) go in `defined_by`.
  Each ablation is one figure, one table (a column group per level, ratios to the reference), paired Wilcoxon and clustered
  OLS tests, and a panel of the effect-size forest. `dimension = true` adds the error-vs-dimension and dimension-vs-shots
  views; `bars = true` draws grouped bars.
- `[diagnostics] dmrg_bond_dims = [10]` adds the seniority weights of the DMRG ground state at those bond dimensions (block2, spin-adapted MPS: multiplets)
  to the seniority-weight bars, next to the FCI weights, for every frame.
- `[power]` fixes the nuisance factors (frame, seniority set, window, completion, rotation) at defaults: the pilot power
  analysis and the configuration tables read that main-analysis subset. A summary never pools settings: a knob that
  varies inside a cell of the subset is an error, so the filter must pin it (`beta = 0.0`; `tol = "unset"` keeps the rows
  left at the driver's default). Each system uses its own most preferred rotation of `pp_rot`.
- `[[parity]]` compares a regenerated summary with a notebook CSV to 1e-10 relative; deviations are explained in
  `parity_report.md`.

## Conventions

- Errors are geometric means over independent replicates with a multiplicative SEM; a seed repeated across replicate
  folders, or several samples in one folder, are one replicate.
- Scorers: exact PT with (`en`) and without (`en_noamp`) amplitude access, MLE deflated PT (`en_bandit_loo`), Good-Turing
  deflated PT, block leave-out; `uniform` is non-adaptive sampling.
- MP2 orbital energies: never the correlated FFP/CASSCF energies; Fe2S2 uses the closed-shell `broken` denominator.
  `orbene = diag_h1` is deprecated and harmless only for EN-CSF and uniform angles (it warns).
- Names are concatenated knob tokens (`sqdlab/registry.py`); nothing is hashed, and an over-long name is an error.
- What is regenerated and what is not: [sqdlab_analysis_coverage.md](sqdlab_analysis_coverage.md).
- Every legend entry states the replicate count, the pair-amplitude (angle) source and the adaptive rounds (`MLE deflated PT, EN-CSF angles, R=3, n=5`; `n` is a range when
  it varies with the shot budget); every dimension plot draws the Hilbert-space dimension and the dimension of the full seniority sectors of the set in use as dotted lines.
