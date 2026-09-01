#!/bin/bash
set -uo pipefail

# ============================================================
# Fe2S2 10o/10e, native CASSCF orbital frame (no orbital rotation),
# cache warm-up -- LOCAL (non-SLURM) script, modeled on
# warmup_fe2s2_dmrg_ref_cache_local.sh (adapted the same way
# warmup_n2_dmrg_ref_cache_local.sh was adapted into
# warmup_n2_HF_orbitals_cache_local.sh: swap the Hamiltonian/orbital
# frame, keep the rest of the sweep structure unchanged).
#
# Hamiltonian: hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827 --
# the native CASSCF-order FCIDUMP (see FFP/fe2s210o10e_for_qsense.py's header
# comment: active orbitals in NATIVE CASSCF order, not energy-sorted --
# correct because this workflow runs with symmetry off), paired with the
# CI-free ROHF(S=5) orbene sidecar produced by that script's
# --no-cheating-orbenes flag (see its "ORBITAL-ENERGY SOURCE" docstring
# section) -- NOT the true-CASSCF-1RDM orbene the earlier FFP/ FCIDUMP used.
#
# Run this ONCE, to completion, BEFORE running
# run_fe2s2_CASSF_orbitals_cache_local.sh:
#
#   ./warmup_fe2s2_CASSF_orbitals_cache_local.sh
#   ./run_fe2s2_CASSF_orbitals_cache_local.sh
#
# WHY THIS STEP EXISTS: the on-disk CSF/UCSF cache
# (csf_ucsf_cache.py) is keyed only on (molecule, active space,
# seniority target) -- never on shots/seed/method/replicate -- so it
# is fully shared across the entire downstream sweep (2 seniority
# branches x however many replicates x 4 methods). A cache MISS is
# safe under concurrent writers (save_entries no-ops if the entry
# already exists, via atomic os.rename) but wastes compute: every
# worker that hits a cold key redundantly recomputes it before
# losing the race. Priming every key exactly once here, before any
# sweep worker starts, avoids that entirely.
#
# --sample-only (main.py exits right after CSF/UCSF
# generation+caching, before the expensive diagonalization loop)
# with the smallest --shots value, so this is cheap: it is priming
# the cache, not producing usable results.
#
# CACHE_DIR is the SAME shared cache the dmrg_ref warm-up uses
# (experiments/Fe2S2_sweep/ucsf_cache): csf_ucsf_cache.py keys entries off a
# sha256 fingerprint of the actual FCIDUMP/sidecar file bytes
# (file_fingerprint()), not off path or a human label, so this CASSCF
# orbital frame and the dmrg_ref-rotated frame cannot collide -- sharing one
# cache dir across both is safe and avoids redundant directories.
#
# 2 seniority branches, run sequentially (no SLURM array here) -- same as
# warmup_fe2s2_dmrg_ref_cache_local.sh:
#   all_sectors: --max-seniority "10"            (full 0..10 space, untruncated)
#   explicit:    --seniorities-sets '[[8,10],[6,8,10]]'
# (main.py's --seniorities-sets supersedes --max-seniority per
# invocation, so these can't be swept together in one call.)
# ============================================================

# Two levels up: this script lives in experiments/ref_scripts/.
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$REPO_ROOT"

# -- local Python env: this repo's uv-managed .venv (see README.md /
# env/README.md "Native macOS Setup (uv)"). MUST actually activate (not just
# invoke .venv/bin/python3 directly): parameter_sweep_naive_grid_search.py's
# run_single_experiment spawns main.py via subprocess.run(['python3', ...])
# -- a bare 'python3' resolved from PATH, not sys.executable -- so without
# activation those child processes silently fall back to the system Python
# (no numpy/pyscf/etc.) even though this parent script itself runs fine. ----
VENV_ACTIVATE="$REPO_ROOT/.venv/bin/activate"
if [ ! -f "$VENV_ACTIVATE" ]; then
    echo "ERROR: $VENV_ACTIVATE not found." >&2
    echo "Set up the environment first:  brew install uv && uv sync && ./env/install_pyci_macos.sh" >&2
    exit 1
fi
source "$VENV_ACTIVATE"

# scienceplots isn't a declared pyproject.toml dependency, but main.py
# unconditionally imports it transitively (via
# notebooks/utils_comparing_prob_dist.py's FCIAnalyzer), so every subprocess
# call crashes at import time without it -- install ad hoc, same as the
# cluster scripts' "pip install scienceplots --quiet".
uv pip install scienceplots --quiet || {
    echo "ERROR: failed to install scienceplots into .venv" >&2
    exit 1
}

python3 -c "import pyscf, pyci, openfermion, joblib, tqdm, scienceplots; print('Packages OK')" || {
    echo "ERROR: venv not set up properly. Re-run: uv sync && ./env/install_pyci_macos.sh" >&2
    echo "(pyci has no macOS wheel and is uninstalled by every 'uv sync' -- see env/README.md)" >&2
    exit 1
}

# -- local core count (override with CORES=<n> ./warmup_fe2s2_CASSF_orbitals_cache_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- FCIDUMP frame: native CASSCF orbitals (no rotation), CI-free ROHF(S=5)
# orbene (see hamiltonians/Fe2S2/FFP/fe2s210o10e_for_qsense.py's
# --no-cheating-orbenes flag) -----------------------------------------------
MOLECULE="hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827"

# The orbene sidecar here is named "fe2s2_10e10o_casscf_mo_energy_rohf5_20260827.npy",
# which does NOT match either candidate main.py's _resolve_sidecar_path
# auto-discovers ("<FCIDUMP path>_mo_energy.npy" or that with "_FCIDUMP"
# stripped) -- so point at it explicitly, same as the dmrg_ref warm-up. An
# explicit --mo_energy_file (forwarded from --orbene-input) always wins over
# auto-discovery, so this is safe to combine with --orbene-source sidecar.
ORBENE_INPUT="hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_mo_energy_rohf5_20260827.npy"
ORBENE_ARGS=(--orbene-input "$ORBENE_INPUT")

# -- thread pins: BLAS=1, NumPy=1, PyCI build pool=1 (same rationale as the
# cluster warmup script -- PYCI_NUM_THREADS is not OMP-governed and defaults
# to all cores per diagonalize_fn call if left unset) -----------------------
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export AOCL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export PYCI_NUM_THREADS=1
export JOBLIB_MULTIPROCESSING_MAX_MEMORY='16G'
export OMP_PROC_BIND=close
export OMP_PLACES=cores

CACHE_DIR="experiments/Fe2S2_sweep/ucsf_cache"
mkdir -p "$CACHE_DIR" logs

echo "=========================================="
echo "Fe2S2 CASSCF-orbital cache warm-up (local)"
echo "Molecule: $MOLECULE"
echo "Cores available: $CORES"
echo "Cache dir: $CACHE_DIR"
echo "=========================================="

OVERALL_OK=0

for BRANCH_IDX in 0 1; do
    case "$BRANCH_IDX" in
        0) BRANCH_NAME="all_sectors"
           # 10o10e's full CSF active space has max_unpaired=10, so max_seniority
           # "10" generates the complete, untruncated 0/2/4/6/8/10 seniority space
           # in a single main.py invocation -- the "sample from all 10 seniority
           # sectors" baseline.
           SENIORITY_ARGS=(--max-seniority "10")
           N_SEN=1
           ;;
        1) BRANCH_NAME="explicit"
           SENIORITY_ARGS=(--seniorities-sets '[[8,10],[6,8,10]]')
           N_SEN=2
           ;;
    esac

    N_JOBS=$N_SEN
    NPARAL=$(( CORES / N_JOBS ))
    (( NPARAL < 1 )) && NPARAL=1

    OUTPUT_DIR="experiments/Fe2S2_sweep/_cache_warmup/casscf_orbitals_rohf_orbenes_${BRANCH_NAME}"
    mkdir -p "$OUTPUT_DIR"

    echo ""
    echo "--- Branch: $BRANCH_NAME (${SENIORITY_ARGS[*]})   N_SEN=$N_SEN   n_jobs=$N_JOBS x nparal=$NPARAL ---"

    python3 experiments/parameter_sweep_naive_grid_search.py \
        --molecule-input "$MOLECULE" \
        --csf-active-spaces "[[0,9]]" \
        --lowest-mo-ucsf "0" --highest-mo-ucsf "9" \
        "${SENIORITY_ARGS[@]}" \
        --shots "1000" \
        --sample-only \
        --split-spins false --enrich-samples true --avo false \
        --output-dir "$OUTPUT_DIR" \
        --n-jobs "$N_JOBS" --nparal "$NPARAL" \
        --seed "42" \
        --orbene-source "sidecar" \
        --cache-dir "$CACHE_DIR" \
        "${ORBENE_ARGS[@]}" \
        2>&1 | tee "logs/fe2s2_casscf_orbitals_rohf_orbenes_cache_warmup_${BRANCH_NAME}_local.out"

    CODE=${PIPESTATUS[0]}
    echo "--- Branch '$BRANCH_NAME' finished -- exit $CODE ---"
    (( CODE != 0 )) && OVERALL_OK=$CODE
done

echo "=========================================="
echo "Cache warm-up finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
