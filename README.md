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
every angle capped, at π/4 by default), from MP2, EN or uniform estimates, or from
variational optimization (AVO). Samples are drawn classically from the exact state
amplitudes.

On top of that sit **adaptive multi-round sampling**, where each round's shots are
reallocated across states by a scorer evaluated against the previous round's SQD
ground state (exact Epstein–Nesbet PT with or without amplitude access, residual norm,
configuration EN, sample-based deflated-PT estimators, or uniform over the active
states), and **sector admission**, where states join the sampled set when their
residual norm against that ground state exceeds a threshold ε₂. The run can also
decide its rounds and each round's shots: the highest-scored state gets b shots and
the others shots in proportion to their scores, and the rounds end after the first
round that lowers the energy by less than ε₁ (`--shots_per_round_policy`,
`--rounds_policy`). Spin completion, singlet targeting (`--enforce_spin_symmetry`)
and a post-sampling orbital rotation inside the sampled determinant set are optional
steps of the same pipeline.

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
window (lowest and highest orbital, inclusive). This example is the headline
configuration of `studies/n2_10o_rounds_and_shots_decided_during_the_run_grid.toml`
on N₂ (10e,10o) at 1.10 Å: sector admission seeded with the closed-shell sector,
exact-PT allocation without amplitude access, b = 10³ shots to the highest-scored
state, ε₁ = 10⁻⁵ Ha, ε₂ = 10⁻³ Ha, en-csf angles referenced to the previous round's
ψ₀ and capped at π/5, singlet targeting, then the orbital rotation. On 2026-12-13 it
ran 12 rounds in 20 s on a laptop and ended at −109.04673789 Ha on 2,405
determinants (before the rotation):

```bash
python main.py hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_10o10e_FCIDUMP 0 9 0 9 \
    --max_seniority 10 --pair_amplitude_source en-csf --theta_ref_seniority 0 --orbene_source sidecar \
    --en_csf_angle_reference previous_round_psi0 --en_csf_angle_cap_magnitude fifth_pi \
    --ucsf_pair_excitation_order fermi_level_distance \
    --seed 1 --per_state_seeding --enrich_samples --enrich_between_rounds --enforce_spin_symmetry \
    --adaptive_sampling --adaptive_sampling_scorer en --no_explicit_access_to_qsense_amplitudes \
    --exploration 0.0 --adaptation 1.0 \
    --rounds_policy until_energy_lowering_below_threshold --rounds_policy_energy_lowering_threshold 1e-5 \
    --shots_per_round_policy fixed_shots_to_highest_scored_state --shots_per_round_policy_fixed_shots 1000 \
    --initial_sectors 0 --sector_admission_scorer support_residual_norm_not_squared --sector_admission_threshold 1e-3 \
    --rotate_orbitals --rotation_gradient_method analytical --rotation_max_macro 20 \
    --cache_dir experiments/my_run/ucsf_cache --output_dir experiments/my_run --rotation_output_dir experiments/my_run
```

Each round prints its admitted states, shots and E0; the last stdout line is the
energy before the rotation, and the rotated energy is on the `[ROTATION]` stderr
line. `--output_dir` and `--rotation_output_dir` default to the current directory.

Key flags:
- states: `--seniorities` / `--max_seniority`, `--csf_span_weight_threshold`
  (the CSF-span screen), `--pair_amplitude_source` (`mp2`, `en`, `en-csf`,
  `uniform`), `--theta_ref_seniority`, `--en_csf_angle_reference`
  (`fixed_reference`, `previous_round_psi0`), `--en_csf_angle_donor_source`, `--avo`,
  `--en_csf_angle_cap_magnitude` (`quarter_pi` default, `fifth_pi`, ...),
  `--ucsf_pair_excitation_order` (`fermi_level_distance` default);
- sampling: `--shots`, `--seed`, `--per_state_seeding`, `--adaptive_sampling`,
  `--adaptive_sampling_scorer` (`en`, `en_config`, `residual_norm`,
  `residual_norm_not_squared`, `uniform_sectors`, `en_bandit_loo`, ...),
  `--no_explicit_access_to_qsense_amplitudes`, `--adaptive_n_rounds`,
  `--first_round_uniform_frac`, `--flat_sampling_within_each_state`;
- rounds and shots per round: `--rounds_policy` (`fixed_number_of_rounds` default,
  `until_energy_lowering_below_threshold` with
  `--rounds_policy_energy_lowering_threshold` = ε₁), `--shots_per_round_policy`
  (`even_split_of_total_shots` default, `fixed_shots_to_highest_scored_state`, ...,
  with `--shots_per_round_policy_fixed_shots` = b);
- sectors: `--sector_admission_scorer` (`support_residual_norm_not_squared`, threshold
  ε₂ in Ha; `support_residual_norm`, in Ha²), `--sector_admission_threshold`, and the
  seed: `--initial_sectors` or one determinant, `--seed_reference_determinant`
  (e.g. `aaaaa222222bbbbb`) with `--seed_reference_name`;
- solve: `--enrich_samples`, `--enrich_between_rounds`, `--enforce_spin_symmetry`,
  `--split_spins`, `--eigensolver_tol`, `--rotate_orbitals`;
- long runs: `--file_that_stops_the_rounds` (ends the rounds after a given round, with
  every output written), `--resume_after_the_rounds_in_round_psi0_file` (replays a
  saved run's rounds, then continues), `--residual_couplings_kept_across_rounds_gib`
  (memory for the residual's couplings, kept between rounds; same results);
- I/O: `--sample_only`, `--read_only`, `--cache_dir`, `--output_dir`,
  `--export_round_history`, `--export_subspace_ground_states`.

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
`--pool_alpha_and_beta_strings`, `--soft_singlet_penalty`, `--ccsd_preparation`,
`--sample_only`, `--sample_output`, `--sample_input` (reuses stored draws).

#### `random_cr_sqd.py` — random-CR baseline

SQD from uniform random bitstrings with qiskit-addon-sqd's self-consistent
configuration recovery (one CSV row per recovery iteration), diagonalized like
`standard_sqd.py --split_spins`, with `--pool_alpha_and_beta_strings` and
`--diagonalize_in_the_span_of_the_configurations_only` as options. `python
random_cr_sqd.py --help` lists the arguments.

#### `hamiltonians/make_fcidump_and_ccsd.py` — Hamiltonian & amplitude generator

Runs PySCF's RHF → CCSD pipeline for a given molecule, writes an FCIDUMP file and
CCSD T1/T2 amplitude files.  Optionally runs a CASCI calculation.

```bash
python hamiltonians/make_fcidump_and_ccsd.py --outname n2_output --mol "N 0 0 0; N 0 0 1.2" \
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

#### `sqdlab` — declared studies: sweeps and reports

A study is a TOML file in `studies/` that declares its systems, experiments and
analyses. `sqdlab` runs it through the sweep drivers below and regenerates its
whole report (figures, tables, CSVs, under the study's `output_dir`):

```bash
python -m sqdlab.sweep studies/n2_important_reruns.toml <experiment substring> --dry-run
python -m sqdlab.report studies/n2_important_reruns.toml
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

One-off scripts and prototypes belong in `experiments/`; see
[the experiment directory guide](experiments/README.md) for the relocated
Krylov baseline and SCF basin diagnostic. Hamiltonian generation
tools live in `hamiltonians/`. Root helper modules are used by the main pipeline.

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

### Long runs on a cluster

main.py writes its outputs only when its rounds end, so a run killed mid-round (a
SLURM time limit, the OOM killer) loses every round. Two flags make long runs safe:
`--file_that_stops_the_rounds` ends the rounds after a given round with every output
written, and `--resume_after_the_rounds_in_round_psi0_file` replays a finished
run's rounds from its `round_psi0` file (bit for bit, from the per-state seeds) and
continues. `experiments/ref_scripts/run_fe2s2_22e16o_b_eps2_sweep_trillium.sh` uses
both on Trillium for [2Fe-2S] (22e,16o): one node per replicate, its four (b, ε₂)
runs side by side, and a guard
(`experiments/ref_scripts/guard_rounds_against_wall_time_and_node_memory.py`) that
writes each run's stop file before the wall time or the node's memory would cut a
round; the next job of the chain resumes the runs it stopped. Its header gives the
submission commands, the memory estimate and the output layout.

### Benchmarks & tests

- `benchmark_parallelizations/` — standalone scripts benchmarking CSF
  generation and pair-excitation selection under serial vs. parallel
  execution (`benchmark_csf_generation.py`, `benchmark_select_ia_pairs*.py`).
- `test_suite/` — `python -m pytest -q test_suite` (2026-12-13, with the sweep data
  on disk: 1,275 passed, 3 skipped, 17 failed in 8.5 min). The failures touch no code
  that main.py runs: 12 in `test_but_why_lib.py` miss UCSF cache entries of the
  2026-10-21/22 end-to-end runs, 4 sqdlab tests expect an older report layout, and
  `test_sqdlab_registry.py` finds the parked knob
  `--rounds-policy-estimated-error-threshold` (bug ledger O-51) in the registry but
  not in the driver. Tests that load real studies fail instead of skipping in a
  checkout without the sweep data (bug ledger O-20).

## Documentation

- [Documentation guide](docs/README.md) — current references and retention policy.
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

## License

Unless otherwise stated, the original source code in this repository is licensed
under the Apache License, Version 2.0. See [LICENSE](LICENSE) for the full text.
Third-party code and dependencies retain their respective licenses; this license
does not relicense them.

