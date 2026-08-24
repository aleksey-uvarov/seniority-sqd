#!/bin/bash
set -uo pipefail

# ============================================================
# N2 10o/10e, dmrg_ref orbital-rotated frame, three stretch-distance
# geometries (1.10, 1.50, 2.50 A), cache warm-up -- LOCAL
# (non-SLURM) script, modeled on warmup_fe2s2_dmrg_ref_cache_local.sh.
#
# Run this ONCE, to completion, BEFORE running
# run_n2_dmrg_ref_sweep_local.sh:
#
#   ./warmup_n2_dmrg_ref_cache_local.sh
#   ./run_n2_dmrg_ref_sweep_local.sh
#
# WHY THIS STEP EXISTS: the on-disk CSF/UCSF cache
# (csf_ucsf_cache.py) is keyed on (molecule, active space, seniority
# target) -- never on shots/seed/method/replicate -- so it is fully
# shared across the entire downstream sweep (3 geometries x however
# many replicates x 4 methods). A cache MISS is safe under
# concurrent writers (save_entries no-ops if the entry already
# exists, via atomic os.rename) but wastes compute: every worker
# that hits a cold key redundantly recomputes it before losing the
# race. Priming every key exactly once here, before any sweep worker
# starts, avoids that entirely.
#
# --sample-only (main.py exits right after CSF/UCSF
# generation+caching, before the expensive diagonalization loop)
# with the smallest --shots value, so this is cheap: it is priming
# the cache, not producing usable results.
#
# Seniority: only max_seniority=6 is tested here (per request) --
# unlike the Fe2S2 sweep's two branches (all_sectors / explicit),
# there's a single seniority setting shared across all three
# geometries.
#
# NOTE: uses MOL_IDX + a case statement (not bash associative arrays)
# because macOS's default /bin/bash is 3.2, which predates `declare -A`.
# ============================================================

# Two levels up: this script lives in experiments/dmrg_ref_scripts/.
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

# -- local core count (override with CORES=<n> ./warmup_n2_dmrg_ref_cache_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- FCIDUMP frames: dmrg_ref orbital-rotated, three N2 stretch distances ----
HAM_DIR="hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_with_orbenes_and_orbital_rotations_dmrg_ref"

# Single seniority target for this whole sweep (per request).
SENIORITY_ARGS=(--max-seniority "6")

# -- thread pins: BLAS=1, NumPy=1, PyCI build pool=1 (same rationale as the
# Fe2S2 warmup script -- PYCI_NUM_THREADS is not OMP-governed and defaults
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

CACHE_DIR="experiments/N2_sweep/ucsf_cache"
mkdir -p "$CACHE_DIR" logs

echo "=========================================="
echo "N2 dmrg_ref-rotated cache warm-up (local)"
echo "Geometries: n2_1_10 n2_1_50 n2_2_50"
echo "Seniority: max-seniority 6 (only)"
echo "Cores available: $CORES"
echo "Cache dir: $CACHE_DIR"
echo "=========================================="

OVERALL_OK=0

for MOL_IDX in 0 1 2; do
    case "$MOL_IDX" in
        0) MOL_NAME="n2_1_10"
           MOLECULE="$HAM_DIR/n2_1_10_10o10e_local_seniority_NC_dmrg_bd75_analytic_fixed_attempt1_rotated_FCIDUMP"
           ORBENE_INPUT="$HAM_DIR/n2_1_10_10o10e_local_seniority_NC_dmrg_bd75_analytic_fixed_attempt1_orbenes.npy"
           ;;
        1) MOL_NAME="n2_1_50"
           MOLECULE="$HAM_DIR/n2_1_50_10o10e_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt5_rotated_FCIDUMP"
           ORBENE_INPUT="$HAM_DIR/n2_1_50_10o10e_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt5_orbenes.npy"
           ;;
        2) MOL_NAME="n2_2_50"
           MOLECULE="$HAM_DIR/n2_2_50_10o10e_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt1_rotated_FCIDUMP"
           ORBENE_INPUT="$HAM_DIR/n2_2_50_10o10e_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt1_orbenes.npy"
           ;;
    esac
    # See comment above ORBENE_INPUT usage in run_n2_dmrg_ref_sweep_local.sh:
    # these sidecars are named "..._orbenes.npy", which does NOT match either
    # candidate main.py's _resolve_sidecar_path auto-discovers -- so point at
    # them explicitly. An explicit --mo_energy_file (forwarded from
    # --orbene-input) always wins over auto-discovery, so this is safe to
    # combine with --orbene-source sidecar.
    ORBENE_ARGS=(--orbene-input "$ORBENE_INPUT")

    OUTPUT_DIR="experiments/N2_sweep/_cache_warmup/dmrg_ref_rotated_${MOL_NAME}"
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
        "${ORBENE_ARGS[@]}" \
        2>&1 | tee "logs/n2_dmrgref_cache_warmup_${MOL_NAME}_local.out"

    CODE=${PIPESTATUS[0]}
    echo "--- Geometry '$MOL_NAME' finished -- exit $CODE ---"
    (( CODE != 0 )) && OVERALL_OK=$CODE
done

echo "=========================================="
echo "Cache warm-up finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
