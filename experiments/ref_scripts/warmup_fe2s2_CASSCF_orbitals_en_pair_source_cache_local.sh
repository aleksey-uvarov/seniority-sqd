#!/bin/bash
set -uo pipefail

# ============================================================
# Fe2S2 10o/10e, native CASSCF orbital frame (no orbital rotation),
# EN pair-amplitude-source A/B condition -- cache warm-up, LOCAL
# (non-SLURM) script. Sibling of
# warmup_fe2s2_CASSCF_orbitals_broken_orbenes_cache_local.sh (the BROKEN
# orbene condition) -- same molecule, same cache dir, same seniority
# branches; the only difference is --pair-amplitude-source.
#
# Hamiltonian: hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827 --
# the SAME native-CASSCF-order FCIDUMP the ROHF(S=5)/broken-orbene conditions
# use (see warmup_fe2s2_CASSF_orbitals_cache_local.sh). Reusing it means the
# CSF-level cache entries (keyed only on molecule fingerprint/active-space/
# seniority, not on orbene_source or pair_amplitude_source) are already warm
# from those earlier runs -- this warm-up only needs to populate the UCSF
# level.
#
# pair_amplitude_source="en" (see main.py's --pair_amplitude_source help and
# utilcsf.py's prepare_en_amplitudes_actmo/build_closed_shell_onvec):
# replaces the orbital-energy-denominator MP2 pair-amplitude estimate with
# the exact Epstein-Nesbet estimate computed straight from the Hamiltonian
# (Enuc/obt/tbt) and a closed-shell Aufbau reference determinant -- no
# orbital energies needed at all for pair-amplitude generation. Fe2S2
# 10e/10o has an even electron count, so the closed-shell reference
# build_closed_shell_onvec requires is well-defined here.
#
# NOTE ON NAMING COLLISION: this script's *axis* is "en" as in
# --pair-amplitude-source en (a pair-amplitude physics model, used in CSF/
# UCSF generation). The run_fe2s2_*_sample_only_local.sh /
# run_fe2s2_*_pp.sh scripts in this family ALSO sweep a METHOD called "en"
# (--adaptive-sampling-scorer en, an unrelated adaptive-resampling scorer
# used post-hoc during shot allocation). Both conditions coexist in the
# EN-pair-source scripts below (all 4 adaptive-sampling-scorer methods,
# including "en", are still swept on top of pair_amplitude_source="en") --
# they are orthogonal knobs that happen to share a name.
#
# --orbene-source "diag_h1": pair_amplitude_source="en" never reads orbene
# (see prepare_en_amplitudes_actmo), but main.py's load_molecular_data still
# computes it unconditionally regardless of pair_amplitude_source. "auto"
# would fall back to the expensive Path-2 CASCI/generalized-Fock proxy since
# no orbene sidecar is passed here; "diag_h1" (Path 3: eigenvalues of H1) is
# the cheapest available path, so we're not paying for a proxy solve whose
# result is discarded. No --orbene-input sidecar is passed for the same
# reason -- there is nothing worth pointing it at.
#
# csf_ucsf_cache.py's UCSF-level cache key includes pair_amplitude_source
# (ucsf_cache_key), so this condition gets its own fresh UCSF entries under
# the SAME shared cache dir -- it cannot collide with or silently reuse the
# MP2-based (default) or broken-orbene conditions' cached UCSFs.
#
# Run this ONCE, to completion, BEFORE running
# run_fe2s2_CASSCF_orbitals_en_pair_source_sample_only_local.sh:
#
#   ./warmup_fe2s2_CASSCF_orbitals_en_pair_source_cache_local.sh
#   ./run_fe2s2_CASSCF_orbitals_en_pair_source_sample_only_local.sh
#
# WHY THIS STEP EXISTS: see warmup_fe2s2_CASSF_orbitals_cache_local.sh --
# same rationale (shared on-disk cache, safe-but-wasteful cold-cache race
# across concurrent sweep workers; priming every key once here avoids it).
#
# --sample-only with the smallest --shots value: cheap, just primes the
# cache rather than producing usable results.
#
# 2 seniority branches, run sequentially (no SLURM array here) -- same as
# warmup_fe2s2_CASSF_orbitals_cache_local.sh:
#   all_sectors: --max-seniority "10"            (full 0..10 space, untruncated)
#   explicit:    --seniorities-sets '[[8,10],[6,8,10]]'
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

# -- local core count (override with CORES=<n> ./warmup_fe2s2_CASSCF_orbitals_en_pair_source_cache_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- FCIDUMP frame: native CASSCF orbitals (no rotation), same file the
# ROHF(S=5)/broken-orbene conditions use -- pair_amplitude_source="en" needs
# no orbene sidecar at all -----------------------------------------------
MOLECULE="hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827"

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
echo "Fe2S2 CASSCF-orbital, EN pair-amplitude-source cache warm-up (local)"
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

    OUTPUT_DIR="experiments/Fe2S2_sweep/_cache_warmup/casscf_orbitals_en_pair_source_${BRANCH_NAME}"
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
        --pair-amplitude-source "en" \
        --output-dir "$OUTPUT_DIR" \
        --n-jobs "$N_JOBS" --nparal "$NPARAL" \
        --seed "42" \
        --orbene-source "diag_h1" \
        --cache-dir "$CACHE_DIR" \
        2>&1 | tee "logs/fe2s2_casscf_orbitals_en_pair_source_cache_warmup_${BRANCH_NAME}_local.out"

    CODE=${PIPESTATUS[0]}
    echo "--- Branch '$BRANCH_NAME' finished -- exit $CODE ---"
    (( CODE != 0 )) && OVERALL_OK=$CODE
done

echo "=========================================="
echo "Cache warm-up finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
