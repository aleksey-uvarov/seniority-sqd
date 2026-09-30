#!/bin/bash
set -uo pipefail

# ============================================================
# N2 10o/10e, plain canonical-HF orbital frame (no orbital rotation), three
# stretch-distance geometries (1.10, 1.50, 2.50 A)
# This just tests the unifrm-angle pair-amplitude export (no sampling, no AVO, no enrichment, no spin-splitting)
# ============================================================

# Two levels up: this script lives in experiments/ref_scripts/.
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$REPO_ROOT"

VENV_ACTIVATE="$REPO_ROOT/.venv/bin/activate"
if [ ! -f "$VENV_ACTIVATE" ]; then
    echo "ERROR: $VENV_ACTIVATE not found." >&2
    echo "Set up the environment first:  brew install uv && uv sync && ./env/install_pyci_macos.sh" >&2
    exit 1
fi
source "$VENV_ACTIVATE"

uv pip install scienceplots --quiet || {
    echo "ERROR: failed to install scienceplots into .venv" >&2
    exit 1
}

python3 -c "import pyscf, pyci, openfermion, joblib, tqdm, scienceplots; print('Packages OK')" || {
    echo "ERROR: venv not set up properly. Re-run: uv sync && ./env/install_pyci_macos.sh" >&2
    echo "(pyci has no macOS wheel and is uninstalled by every 'uv sync' -- see env/README.md)" >&2
    exit 1
}

# -- local core count (override with CORES=<n> ./warmup_n2_HF_orbitals_export_pair_amplitudes_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- FCIDUMP frames: plain canonical HF orbitals (--no_cheating, no
# --allow_uhf), three N2 stretch distances -- must match
# warmup_n2_HF_orbitals_cache_local.sh exactly (same cache dir, same config).
HAM_DIR="hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes"

SENIORITY_ARGS=(--max-seniority "6")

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

CACHE_DIR="experiments/N2_sweep/ucsf_cache"
mkdir -p "$CACHE_DIR" logs

echo "=========================================="
echo "N2 plain-HF-orbital, plain-MP2 pair-amplitude EXPORT (local, one-off diagnostic)"
echo "Geometries: n2_1_10 n2_1_50 n2_2_50"
echo "Seniority: max-seniority 6 (only)"
echo "Cores available: $CORES"
echo "Cache dir: $CACHE_DIR"
echo "pair_amplitude_source: uniform "
echo "=========================================="

OVERALL_OK=0

for MOL_IDX in 0 1 2; do
    case "$MOL_IDX" in
        0) MOL_NAME="n2_1_10"
           MOLECULE="$HAM_DIR/n2_1_10_ccpvdz_10o10e_FCIDUMP"
           ;;
        1) MOL_NAME="n2_1_50"
           MOLECULE="$HAM_DIR/n2_1_50_ccpvdz_10o10e_FCIDUMP"
           ;;
        2) MOL_NAME="n2_2_50"
           MOLECULE="$HAM_DIR/n2_2_50_ccpvdz_10o10e_FCIDUMP"
           ;;
    esac
    ORBENE_INPUT="${MOLECULE}_mo_energy.npy"
    ORBENE_ARGS=(--orbene-input "$ORBENE_INPUT")

    OUTPUT_DIR="experiments/N2_sweep/_cache_warmup/HF_orbitals_${MOL_NAME}"
    mkdir -p "$OUTPUT_DIR"

    echo ""
    echo "--- Geometry: $MOL_NAME (${SENIORITY_ARGS[*]}) ---"

    python3 experiments/parameter_sweep_naive_grid_search.py \
        --molecule-input "$MOLECULE" \
        --csf-active-spaces "[[0,9]]" \
        --lowest-mo-ucsf "0" --highest-mo-ucsf "9" \
        "${SENIORITY_ARGS[@]}" \
        --shots "1000" \
        --sample-only \
        --split-spins false --enrich-samples true --avo false \
        --output-dir "$OUTPUT_DIR" \
        --n-jobs "1" --nparal "$CORES" \
        --seed "42" \
        --orbene-source "sidecar" \
        --cache-dir "$CACHE_DIR" \
        --export-pair-amplitudes \
        "${ORBENE_ARGS[@]}" \
        --pair-amplitude-source "uniform" \
        2>&1 | tee "logs/n2_HF_orbitals_export_pair_amplitudes_${MOL_NAME}_local.out"

    CODE=${PIPESTATUS[0]}
    echo "--- Geometry '$MOL_NAME' finished -- exit $CODE ---"
    (( CODE != 0 )) && OVERALL_OK=$CODE
done

echo "=========================================="
echo "Export finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
