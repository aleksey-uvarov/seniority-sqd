# QSENSE-SQD Research Toolbox

Research codebase for **sample-efficient quantum subspace methods**, with a focus on the **QSENSE** (Quantum Seniority-based Exploration) sampling strategy and its integration with **SQD** (Sample-based Quantum Diagonalization) / **QSCI** (Quantum Selected Configuration Interaction).

> **Status:** Active research code — interfaces and file layouts are subject to change.  
> Not yet packaged for external consumption.

---

## Overview

The standard SQD approach prepares a single Unitary Cluster Jastrow (UCJ) ansatz,
samples Slater determinants from it, and diagonalizes the molecular Hamiltonian in
the resulting subspace.  QSENSE replaces the UCJ state with a family of states with
disjoint determinant supports: one singlet configuration state function (CSF) per
local-seniority (open-shell) pattern, dressed with pair-excitation rotations. The
rotation angles come from per-CSF Epstein–Nesbet perturbation theory (`en-csf`,
every angle capped at π/4), from MP2, EN or uniform estimates, or from variational
optimization (AVO). Samples are drawn classically from the exact state amplitudes.

On top of that sit **adaptive multi-round sampling**, where each round's shots are
reallocated across states by a scorer evaluated against the previous round's SQD
ground state (exact Epstein–Nesbet PT with or without amplitude access, residual norm,
configuration EN, sample-based deflated-PT estimators, or uniform over the active
states), and **sector admission**, where states join the sampled set when their
residual against that ground state exceeds a threshold. Spin completion, singlet
targeting (`--enforce_spin_symmetry`) and a post-sampling orbital rotation inside the
sampled determinant set are optional steps of the same pipeline.

A typical workflow looks like:

```
  FCIDUMP / molecule spec
        │
        ▼
  ┌──────────────┐     ┌────────────────────┐
  │ Hamiltonian  │     │ CCSD amplitudes    │
  │ preparation  │     │ (T1, T2)           │
  └──────┬───────┘     └────────┬───────────┘
         │                      │
         ▼                      ▼
  ┌──────────────┐     ┌────────────────────┐
  │ QSENSE       │     │ Standard SQD       │
  │ state constr.│     │ (UCJ ansatz)       │
  └──────┬───────┘     └────────┬───────────┘
         │                      │
         ▼                      ▼
  ┌──────────────────────────────────────────┐
  │        Sampling  (+ adaptive realloc.)   │
  └──────────────────┬───────────────────────┘
                     │
                     ▼
  ┌──────────────────────────────────────────┐
  │  Spin completion; subspace diagonali-    │
  │  zation (PyCI; optional singlet target,  │
  │  optional α×β split-spin product space)  │
  └──────────────────┬───────────────────────┘
                     │
                     ▼
  ┌──────────────────────────────────────────┐
  │  Optional orbital rotation in the        │
  │  sampled determinant set                 │
  └──────────────────┬───────────────────────┘
                     │
                     ▼
              Ground-state energy
```

---

## Key entry points

### CLI scripts

#### `main.py` — Full QSENSE/QSCI pipeline

End-to-end script: reads an FCIDUMP Hamiltonian, builds one CSF per open-shell
pattern of the requested seniorities and dresses it into a UCSF state with pair
rotations, samples Slater determinants, and diagonalizes the subspace Hamiltonian
with PyCI. The positional arguments are the CSF window and the pair-excitation
window (lowest and highest orbital, inclusive). This example runs sector admission
with exact-PT allocation and singlet targeting on N₂ (10e,10o) at 1.10 Å, with the
knobs of the end-to-end studies' D_res arm (`studies/*_end_to_end.toml`). It took
two minutes on 2026-10-22, nearly all of it computing ⟨U|H|U⟩ for the admission
scores, which the cache keeps for later runs:

```bash
python main.py hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_10o10e_FCIDUMP 0 9 0 9 \
    --pair_amplitude_source en-csf --theta_ref_seniority 0 --seniorities 0,2,4,6 \
    --shots 100000 --seed 1 --per_state_seeding --enrich_samples \
    --adaptive_sampling --adaptive_sampling_scorer en --no_explicit_access_to_qsense_amplitudes \
    --adaptive_n_rounds 3 --enrich_between_rounds --enforce_spin_symmetry \
    --gradual_sector_growth --initial_sectors 0 --sector_step 6 \
    --sector_admission_scorer support_residual_norm --sector_admission_threshold 1e-6 \
    --rotate_orbitals --rotation_gradient_method analytical --rotation_max_macro 20 \
    --cache_dir experiments/my_run/ucsf_cache
```

The last stdout line is the energy before the rotation; the rotated energy is on the
`[ROTATION]` stderr line.

Key flags:
- states: `--seniorities` / `--max_seniority`, `--csf_span_weight_threshold`
  (Q-SENSE's ε₁ screen), `--pair_amplitude_source` (`mp2`, `en`, `en-csf`,
  `uniform`), `--theta_ref_seniority`, `--en_csf_angle_reference`
  (`fixed_reference`, `previous_round_psi0`), `--en_csf_angle_donor_source`, `--avo`;
- sampling: `--shots`, `--seed`, `--per_state_seeding`, `--adaptive_sampling`,
  `--adaptive_sampling_scorer` (`en`, `en_config`, `residual_norm`,
  `en_bandit_loo`, `en_bandit_loo_goodturing`, `en_bandit_block`,
  `uniform_sectors`), `--no_explicit_access_to_qsense_amplitudes`,
  `--adaptive_n_rounds`, `--first_round_uniform_frac`;
- sectors: `--gradual_sector_growth`, `--initial_sectors`, `--sector_step`,
  `--sector_admission_scorer`, `--sector_admission_threshold`;
- solve: `--enrich_samples`, `--enrich_between_rounds`, `--enforce_spin_symmetry`,
  `--split_spins`, `--eigensolver_tol`, `--rotate_orbitals`;
- I/O: `--sample_only`, `--read_only`, `--cache_dir`, `--export_round_history`.

`docs/20_CODE__ARCHITECTURE.md` describes every stage and the options' rules.

- `--seniorities` requests an explicit, possibly non-contiguous set of target
  seniorities (e.g. `--seniorities 8,10`) instead of `--max_seniority`'s
  contiguous `0..max_seniority` range, without generating and discarding the
  seniorities in between.
- `--cache_dir` points at an on-disk cache (see [Caching](#caching-csfucsf-generation)
  below) so repeated (molecule, active-space, seniority, ...) combinations
  across many runs — e.g. a parameter sweep — are generated once and reused.


#### `standard_sqd.py` — Standard SQD (UCJ ansatz) pipeline

Reference baseline: builds a UCJ ansatz from CCSD T1/T2 amplitudes via `ffsim`,
draws samples, and diagonalizes with PyCI.

```bash
D=hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes
python standard_sqd.py $D/n2_1_10_ccpvdz_10o10e_FCIDUMP \
    $D/n2_1_10_ccpvdz_10o10e_t1.txt $D/n2_1_10_ccpvdz_10o10e_t2.npy \
    --shots 10000 --reps 1 --seed 1 --split_spins
```

Key flags: `--reps`, `--shots`, `--seed`, `--pick_top_sds`, `--split_spins`,
`--sample_only`, `--sample_output`.

#### `make_fcidump_and_ccsd.py` — Hamiltonian & amplitude generator

Runs PySCF's RHF → CCSD pipeline for a given molecule, writes an FCIDUMP file and
CCSD T1/T2 amplitude files.  Optionally runs a CASCI calculation.

```bash
python make_fcidump_and_ccsd.py n2_output --mol "N 0 0 0; N 0 0 1.2" \
    --basis cc-pvdz --ncas 10 --nelecas 10
```

Key flags: `--mol`, `--spin`, `--basis`, `--ncas`, `--nelecas`, `--run_casci`,
`--fcidump_file`, `--freeze_orbitals`.

`--freeze_orbitals` (only with `--fcidump_file`) skips the HF
re-optimization and runs CCSD on the FCIDUMP's own orbital basis exactly as
given. This matters for FCIDUMPs whose orbitals were deliberately rotated
away from canonical HF (e.g. a local-seniority rotation): the default
`mf.kernel()` re-converges to canonical HF and silently undoes the rotation,
since HF's stationary point depends only on the occupied subspace, not the
specific basis used to represent it. It writes CCSD amplitudes plus a
`*_ccsd_reference_fock_diag.npy` diagnostic (the frozen-basis Fock diagonal)
for comparing energies before vs. after an orbital rotation, without
touching the FCIDUMP or its orbital-energy sidecar.

#### `sqdlab` — declared studies: sweeps, reports, inventories

A study is a TOML file in `studies/` that declares its systems, experiments and
analyses. `sqdlab` runs it through the sweep drivers below and regenerates its
whole report (figures, tables, CSVs, under the study's `output_dir`):

```bash
python -m sqdlab.sweep studies/n2_important_reruns.toml <experiment substring> --dry-run
python -m sqdlab.report studies/n2_important_reruns.toml
python -m sqdlab.inventory studies/n2_important_reruns.toml
```

Seeds are derived from the study's `seed_salt`, the system and the replicate, so
every method of a replicate shares them.

#### `experiments/parameter_sweep_naive_grid_search.py` — Parameter sweep driver

The driver `sqdlab.sweep` calls. Runs `main.py` (or `standard_sqd.py`) across a grid of shots / seniority /
active-space / sampling-mode combinations as subprocesses, collecting results
into a `param_sweep_results_*.jsonl` file. Supports multi-molecule sweeps,
resumes from where it left off if interrupted (skips already-completed
jobs), and forwards `--cache-dir` to `main.py` so CSF/UCSF generation is
shared across the many jobs that only differ in shots/seed/etc.

```bash
python experiments/parameter_sweep_naive_grid_search.py \
    --molecule-input hamiltonians/n2_1.2_ccpvdz_10o10e_FCIDUMP \
    --max-seniority 0,2,4,6 --shots 1000,10000,100000 \
    --adaptive-sampling true,false --cache-dir experiments/my_run/ucsf_cache
```

Key flags: `--molecule-input`, `--max-seniority` / `--seniorities-sets`,
`--shots`, `--split-spins`, `--avo`, `--adaptive-sampling`,
`--adaptive-sampling-scorer`, `--cache-dir`, `--output-dir`, `--sample-only`.

### Analysis notebooks (legacy)

The reports come from `python -m sqdlab.report`; the notebooks below produced the
earlier figures.

- `notebooks/plot_fe2s2.py` — shared plotting helpers (method styling, ranking
  tables) used by the Fe₂S₂ benchmark notebooks.
- `notebooks/shot_allocation_analysis.ipynb` — parses `main.py
  --export_allocation`'s `shot_allocation_*.txt` files and visualizes how
  adaptive scorers reallocate shots across UCSF/CSF states relative to the
  uniform baseline (rank-sorted allocation profiles, Shannon-entropy
  concentration, per-state Δshots by seniority class, cross-replicate
  reproducibility). Driven entirely by an `EXPERIMENT_DIR` variable, so it
  works unchanged against any sweep that used `--export_allocation`.
- `notebooks/n2_seniority_chemical_accuracy.ipynb` — extends the shot-allocation
  analysis across a multi-geometry N₂ sweep and cross-references allocations
  against chemical accuracy (1 kcal/mol vs. FCI) per run.

### Caching CSF/UCSF generation

`csf_ucsf_cache.py` is a content-addressed, on-disk cache for CSF/UCSF
generation results (plain `.npy` arrays + a JSON manifest — never pickle).
Enable it with `--cache_dir` (`main.py`) / `--cache-dir`
(`experiments/parameter_sweep_naive_grid_search.py`): identical generation
settings (molecule, windows, seniorities, angle source and reference, π/4 cap rule,
CSF-span threshold, ...) are generated once and reused, keyed off a content
fingerprint of the input FCIDUMP (and orbital-energy sidecar, if any) so edits
correctly invalidate stale entries. The key does not cover the angle code itself
(bug ledger O-8).
Cache directories are treated as regenerable scratch data, not source — see
`.gitignore`.

### Benchmarks & tests

- `benchmark_parallelizations/` — standalone scripts benchmarking CSF
  generation and pair-excitation selection under serial vs. parallel
  execution (`benchmark_csf_generation.py`, `benchmark_select_ia_pairs*.py`).
- `test_suite/` — `python -m pytest -q test_suite` (2026-10-22, with the sweep data
  on disk: 710 passed, 3 skipped). Tests that load real studies fail instead of
  skipping in a checkout without the sweep data (bug ledger O-20).

## Documentation

- `AGENTS.md` — instructions for coding agents (imported by `CLAUDE.md`).
- `docs/20_CODE__ARCHITECTURE.md` — the pipeline, file by file.
- `docs/21_CODE__BUG_LEDGER.md` — open and fixed bugs, known limitations.
- `docs/31_RESULTS__NEGATIVE_RESULTS.md` — what was tried and did not work.
- `docs/unsolved/README.md` — open questions, ranked for the manuscript;
  `docs/solved/README.md` — closed ones, with the reason.

## Environment

Two ways to get a working environment: a Docker-based one in `env/`, or a
native [uv](https://docs.astral.sh/uv/) virtualenv at the repo root. Key
dependencies either way:

- Python ≥ 3.10 (Docker) / ≥ 3.11 (uv; `.python-version` pins 3.12)
- NumPy, SciPy, PySCF, OpenFermion, ffsim, PyCI
- Jupyter, matplotlib, seaborn, scikit-learn, joblib

**Native uv setup (macOS):**

```bash
brew install uv
uv sync                        # installs everything from PyPI into .venv/
brew install gcc               # needed only to build PyCI from source
./env/install_pyci_macos.sh    # PyCI has no macOS wheels — builds + installs it
```

PyCI isn't a declared PyPI dependency (no macOS wheels exist for it), so
`uv sync` will uninstall it as extraneous on every run — re-run
`env/install_pyci_macos.sh` afterwards. See `env/README.md`'s "Native macOS
Setup (uv)" section for why the extra build step is needed.

**Docker / Dev Container:** see `env/Dockerfile` for the full recipe, and
`env/README.md` for build/run instructions.

**VS Code Dev Container (recommended for Docker):** `.devcontainer/devcontainer.json`
builds the same `Dockerfile`, mounts the repo, sets `PYTHONPATH`, and sizes
memory/shared-memory appropriately (`--memory=16g --memory-swap=20g`, needed
to avoid OOM kills on large seniority/shots jobs). Install the **Dev
Containers** VS Code extension, then **Dev Containers: Reopen in Container**.
See `env/README.md` for details, including memory/shm sizing guidance and the
`claude` CLI login flow.

