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
states built from Configuration State Functions (CSFs), and MP2 (or variationally optimized)
pair excitations.  This produces a richer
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



### Experiment drivers & notebooks

| Path | Purpose |
|---|---|
| `experiments/parameter_sweep_naive_grid_search.py` | Brute-force grid search over QSENSE hyperparameters |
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

