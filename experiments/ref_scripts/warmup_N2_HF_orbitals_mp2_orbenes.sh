#!/bin/bash
set -uo pipefail

# ============================================================
# N2 10o/10e, plain canonical-HF orbital frame (no orbital rotation),
# three stretch-distance geometries (1.10, 1.50, 2.50 A), cache warm-up --
# LOCAL (non-SLURM) script, modeled on warmup_n2_dmrg_ref_cache_local.sh.
#
# Hamiltonians: hamiltonians/N2_at_different_stretch_distances/10o/
# minimal_examples_no_cheating_orbenes/ -- generated via
# make_fcidump_and_ccsd.py --no_cheating (default RHF behavior, no
# --allow_uhf; see convergence_warnings.log in that directory for the
# per-geometry RHF-stability / CCSD-convergence caveats: 1.50 A and 2.50 A
# both have an externally unstable RHF reference, and 2.50 A's CCSD did not
# converge in 200 cycles). This warm-up only touches CSF/UCSF generation
# (--sample-only), which depends on the FCIDUMP + orbene sidecar, not on
# CCSD convergence -- so those caveats don't block this step, but do carry
# through to any later stage that consumes the CCSD amplitudes.
#
# Run this ONCE, to completion, BEFORE running the corresponding sweep
# script for this Hamiltonian set (e.g. a HF_orbitals analogue of
# run_n2_dmrg_ref_sweep_local.sh, if/when one exists):
#
#   ./warmup_n2_HF_orbitals_cache_local.sh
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
# CACHE_DIR is the SAME shared cache the dmrg_ref warm-up uses
# (experiments/N2_sweep/ucsf_cache): csf_ucsf_cache.py keys entries off a
# sha256 fingerprint of the actual FCIDUMP/sidecar file bytes
# (file_fingerprint()), not off path or a human label, so this plain-HF
# orbital frame and the dmrg_ref-rotated frame cannot collide even though
# both use the "n2_1_10" etc. molecule tags -- sharing one cache dir across
# both is safe and avoids redundant directories.
#
# Seniority: only max_seniority=6 is tested here, matching
# warmup_n2_dmrg_ref_cache_local.sh.
#
# NOTE: uses MOL_IDX + a case statement (not bash associative arrays)
# because macOS's default /bin/bash is 3.2, which predates `declare -A`.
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

# -- local core count (override with CORES=<n> ./warmup_n2_HF_orbitals_cache_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- FCIDUMP frames: plain canonical HF orbitals (--no_cheating, no
# --allow_uhf), three N2 stretch distances --------------------------------
HAM_DIR="hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes"

# Single seniority target for this whole sweep (matches the dmrg_ref warm-up).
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
echo "N2 plain-HF-orbital cache warm-up (local)"
echo "Geometries: n2_1_10 n2_1_50 n2_2_50"
echo "Seniority: max-seniority 6 (only)"
echo "Cores available: $CORES"
echo "Cache dir: $CACHE_DIR"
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
    # Explicit --orbene-input (not just --orbene-source sidecar) even though
    # make_fcidump_and_ccsd.py's naming ("<FCIDUMP path>_mo_energy.npy")
    # already matches what main.py's _resolve_sidecar_path would auto-find:
    # pointing at the exact file is the belt-and-suspenders guarantee that
    # this always uses the precomputed exact orbene, never a silently
    # recomputed proxy -- --orbene-source sidecar alone still errors if
    # nothing is found, but an explicit path doesn't depend on the naming
    # convention staying in sync if either side ever changes.
    ORBENE_INPUT="${MOLECULE}_mo_energy.npy"
    ORBENE_ARGS=(--orbene-input "$ORBENE_INPUT")

    OUTPUT_DIR="experiments/N2_sweep/_cache_warmup/HF_orbitals_broken_${MOL_NAME}"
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
        --orbene-source "broken" \
        --cache-dir "$CACHE_DIR" \
        --export-pair-amplitudes \
        "${ORBENE_ARGS[@]}" \
        2>&1 | tee "logs/n2_HF_orbitals_cache_warmup_broken_${MOL_NAME}_local.out"

    CODE=${PIPESTATUS[0]}
    echo "--- Geometry '$MOL_NAME' finished -- exit $CODE ---"
    (( CODE != 0 )) && OVERALL_OK=$CODE
done

echo "=========================================="
echo "Cache warm-up finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
