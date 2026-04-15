# QSENSE-SQD Research Toolbox

Research codebase for **sample-efficient quantum subspace methods**, with a focus on the **QSENSE** (Quantum Seniority-based Exploration) sampling strategy and its integration with **SQD** (Sample-based Quantum Diagonalization) / **QSCI** (Quantum Selected Configuration Interaction).

> **Status:** Active research code — interfaces and file layouts are subject to change.  
> Not yet packaged for external consumption.

---

## Overview

QSENSE-SQD tackles a central bottleneck in **Sample-based Quantum Diagonalization (SQD)**:
deciding *which* quantum states to measure and *how many shots* to assign to each.

The standard SQD approach prepares a single Unitary Cluster Jastrow (UCJ) ansatz,
samples Slater determinants from it, and diagonalizes the molecular Hamiltonian in
the resulting subspace.  QSENSE replaces the UCJ state with a family of
**Configuration State Functions (CSFs)** and **Unitary CSFs (UCSFs)** built from
seniority-constrained active-space enumeration and MP2 (or variationally optimized)
pair excitations.  This produces a richer, more physically motivated set of
determinants and opens the door to **adaptive multi-round sampling**, where shot
budgets are reallocated across states based on scoring functions
(diagonal energy, Epstein–Nesbet, string novelty, etc.).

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
  │  Subspace diagonalization (PyCI / PySCF) │
  │  optional α×β split-spin product space   │
  └──────────────────┬───────────────────────┘
                     │
                     ▼
              Ground-state energy
```

---

## Key entry points

### CLI scripts

#### `main.py` — Full QSENSE/QSCI pipeline

End-to-end script: reads an FCIDUMP Hamiltonian, builds CSF/UCSF states via
seniority-based enumeration and MP2 (or AVO) pair excitations, samples Slater
determinants, and diagonalizes the subspace Hamiltonian with PyCI.

```bash
python main.py hamiltonians/n2_1.2_ccpvdz_10o10e_FCIDUMP 0 9 0 9 \
    --shots 10000 --max_seniority 4 --mp2_ampld_thrsh 0.01 \
    --split_spins --adaptive_sampling --adaptive_n_rounds 5
```

Key flags: `--shots`, `--max_seniority`, `--mp2_ampld_thrsh`, `--split_spins`,
`--avo`, `--adaptive_sampling`, `--adaptive_n_rounds`,
`--adaptive_sampling_scorer`, `--clairvoyant`, `--sample_only`, `--read_only`.

#### `generate_qsense_states.py` — State construction (no diagonalization)

Constructs CSF/UCSF states and writes their full probability distributions
(determinants + amplitudes) to disk.  Useful for pre-computing states before
a parameter sweep.

```bash
python generate_qsense_states.py hamiltonians/n2_1.2_ccpvdz_10o10e_FCIDUMP \
    0 9 0 9 --coeffs_method mp2 --mp2_ampld_thrsh 0.01 --output_folder output/
```

Key flags: `--coeffs_method` (`trivial` | `mp2` | `avo`), `--max_seniority`,
`--mp2_ampld_thrsh`, `--output_folder`.

#### `standard_sqd.py` — Standard SQD (UCJ ansatz) pipeline

Reference baseline: builds a UCJ ansatz from CCSD T1/T2 amplitudes via `ffsim`,
draws samples, and diagonalizes with PyCI.

```bash
python standard_sqd.py hamiltonians/n2_1.2_ccpvdz_10o10e_FCIDUMP \
    hamiltonians/N2_2A_14o_10e_t1.txt hamiltonians/n2_1.2_ccpvdz_10o10e_t2.npy \
    --shots 10000 --reps 1 --split_spins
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
`--fcidump_file`.

#### `get_ucj_distribution.py` — UCJ probability distribution

Computes and saves the full probability distribution of a UCJ ansatz state
(determinants + probabilities) without sampling.

```bash
python get_ucj_distribution.py hamiltonians/n2_1.2_ccpvdz_10o10e_FCIDUMP \
    t1.txt t2.npy output.npz --reps 1
```

#### `prepare_UCSF.py` — UCSF preparation from pickled Hamiltonian

Reads a pickled PySCF Hamiltonian, computes MP2 amplitudes, and builds UCSF
subspaces.  Arguments passed positionally via `sys.argv`:

```bash
python prepare_UCSF.py hamiltonian.pkl 0 9 0.01 4
#                       pickle actmo_start actmo_end mp2_thresh nparal
```

#### `CSF_UCSF_GS.py` — CSF/UCSF ground state with orbital optimization

Full ground-state calculation: CSF construction, pair excitation selection
(CSF-E0 or AVO), optional orbital optimization, and energy evaluation.
Arguments positional via `sys.argv`.

#### `n2_S0_ccpvdz.py` — N₂-specific RHF → CASSCF workflow

Molecule-specific helper that runs RHF → CASSCF for N₂ at a given bond distance
with the cc-pVDZ basis.

```bash
python n2_S0_ccpvdz.py 1.2   # bond distance in Å
```

### Libraries

| Module | Purpose |
|---|---|
| `utilcsf.py` | Core CSF/UCSF algebra — orbital excitation operators, MP2 amplitude handling, generating matrices, unitary transformations, CASCI space generation |
| `utils_sampple_reallocation.py` | Adaptive sampling engine — multi-round budget reallocation with pluggable scorers (`diagonal`, `en`, `product_space_en`, `string_novelty`) and diagonalizer factories |
| `framesqd.py` | Multi-frame SQD — projected Hamiltonian/overlap matrices across rotated frames for generalized eigenvalue problems; NOCI orbital rotation optimizer |
| `sqd.py` | Small utility: `expected_unique(p, n)` — expected number of unique samples from a distribution |
| `ferm_utils.py` | Fermionic operator utilities — creation/annihilation operators, Hartree–Fock state construction, operator action on occupation-number vectors |
| `utils_ferm.py` | Variant of `ferm_utils.py` (legacy duplicate) |
| `utils_misc.py` | Miscellaneous helpers — matrix pretty-printing, eigenvalue formatting, MO purification (π-symmetry cleanup) |
| `utils_vis.py` | Molecular orbital visualization — save MOs as cube files and render with `py3Dmol` |
| `notebooks/fitting_models.py` | Boltzmann & exponential models for optimal partition-sampling weight estimation |
| `notebooks/adaptive_sampling_lib.py` | Plotting/analysis library for adaptive sampling notebooks — convergence plots, ranking charts, heatmaps |

### Experiment drivers & notebooks

| Path | Purpose |
|---|---|
| `experiments/parameter_sweep_standard_sqd.py` | Shot-budget / reps / seed sweep over the standard SQD pipeline |
| `experiments/parameter_sweep_naive_grid_search.py` | Brute-force grid search over QSENSE hyperparameters |
| `experiments/generate_qsense_states_sweep.py` | Batch state-construction sweep across parameter combinations |
| `experiments/process_sqd_samples.py` | Post-process raw SQD samples into diagonalization-ready format |
| `experiments/orchestrate_N2_bond_breaking_simulations.ipynb` | Orchestrate N₂ bond-breaking experiments across geometries |
| `experiments/analyze_N2_bond_breaking_simulations.ipynb` | Analyze and plot N₂ bond-breaking results |
| `experiments/parameter_sweep.ipynb` | Interactive parameter-sweep exploration |
| `notebooks/adaptive_sampling_final.ipynb` | Main adaptive-sampling experiment notebook |
| `notebooks/comparing_probability_distributions.ipynb` | Compare QSENSE vs. UCJ probability distributions |
| `notebooks/gamma_universality_N2_stretch_v3.ipynb` | Universality of γ parameter across N₂ geometries |



## Environment

A Docker-based environment is provided in `env/`.  Key dependencies:

- Python ≥ 3.10
- NumPy, SciPy, PySCF, OpenFermion, ffsim, PyCI
- Jupyter, matplotlib, seaborn, scikit-learn, joblib

See `env/Dockerfile` for the full recipe.

