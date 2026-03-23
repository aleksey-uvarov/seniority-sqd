# QSENSE-SQD Research Toolbox

Research codebase for **sample-efficient quantum subspace methods**, with a focus on the **QSENSE** (Quantum Seniority-based Exploration) sampling strategy and its integration with **SQD** (Sample-based Quantum Diagonalization) / **QSCI** (Quantum Selected Configuration Interaction).

> **Status:** Active research code — interfaces and file layouts are subject to change.  
> Not yet packaged for external consumption.

---

## Overview

This toolbox supports the end-to-end workflow for SQD/QSCI experiments on molecular Hamiltonians:

1. **Hamiltonian preparation** — generate FCIDUMP files and CCSD amplitudes from PySCF.
2. **State construction** — build Configuration State Functions (CSFs) and Unitary CSFs (UCSFs) using seniority-based active-space enumeration and MP2/AVO pair excitations.
3. **Sampling** — simulate quantum measurements from the constructed states (QSENSE) or from a UCJ ansatz (standard SQD).
4. **Sample reallocation** — adaptive multi-round sampling with pluggable scoring functions and Boltzmann/exponential allocation models.
5. **Diagonalization** — solve the CI eigenvalue problem in the sampled subspace via PyCI or PySCF `selected_ci` (with optional α×β split-spin product-space expansion).
6. **Analysis & sweeps** — parameter-sweep drivers and notebooks for benchmarking across shot budgets, active spaces, seniority caps, and molecular geometries.

## Key entry points

| File | Purpose |
|---|---|
| `main.py` | Core library: CSF/UCSF construction, sampling, shot-allocation estimators |
| `generate_qsense_states.py` | CLI to build QSENSE states and draw samples for a given Hamiltonian |
| `standard_sqd.py` | Standard SQD pipeline: UCJ ansatz → sample → diagonalize |
| `make_fcidump_and_ccsd.py` | RHF → CCSD → FCIDUMP generator (PySCF) |
| `utilcsf.py` | Low-level CSF algebra, spin-coupling, enrichment routines |
| `utils_sampple_reallocation.py` | Adaptive sampling loop with exploration/exploitation knobs |
| `framesqd.py` | Frame-based SQD (multi-rotation generalized eigenvalue problem) |
| `notebooks/fitting_models.py` | Boltzmann & exponential models for optimal partition-sampling weights |

### Experiment drivers

| File | Purpose |
|---|---|
| `experiments/parameter_sweep_naive_grid_search.py` | Grid search over QSENSE hyperparameters (active space, seniority, shots, …) |
| `experiments/parameter_sweep_standard_sqd.py` | Sweep driver for standard (UCJ-based) SQD |
| `experiments/analyze_param_sweep_results.py` | Post-processing and visualization of sweep results |

Selected notebooks in `experiments/` and `notebooks/` contain worked analyses (bond-breaking curves, partition-sampling numerics, negative controls, etc.).

## Hamiltonians

Pre-computed FCIDUMP files live under `hamiltonians/`.  The main test system is **N₂** in a cc-pVDZ basis with a (10o, 10e) active space at various bond lengths.

## Environment

A Docker-based environment is provided in `env/`.  Key dependencies:

- Python ≥ 3.10
- NumPy, SciPy, PySCF, OpenFermion, ffsim, PyCI
- Jupyter, matplotlib, seaborn, scikit-learn, joblib

See `env/Dockerfile` for the full recipe.

## Quickstart (example)

```bash
# 1. Generate QSENSE states and samples
python generate_qsense_states.py \
    hamiltonians/n2_1.2_ccpvdz_10o10e_FCIDUMP \
    0 9 0 9 --max_seniority 4 --shots 10000

# 2. Run standard SQD with a UCJ ansatz
python standard_sqd.py \
    hamiltonians/n2_1.2_ccpvdz_10o10e_FCIDUMP \
    hamiltonians/N2_2A_14o_10e_t1.txt \
    hamiltonians/N2_2A_14o_10e_t2.npy \
    --shots 100000 --reps 2 --split_spins
```

## License

Not yet determined — contact the authors before redistributing.