#!/bin/bash
set -uo pipefail

# ============================================================
# N2 10o/10e, plain canonical-HF orbital frame (no orbital rotation), three
# stretch-distance geometries (1.10, 1.50, 2.50 A) -- ONE-OFF diagnostic
# export of the plain MP2 pair-amplitude pool/selection tables via
# --export-pair-amplitudes.
#
# Sibling of warmup_n2_HF_orbitals_cache_local.sh, NOT a replacement for it:
# identical config (same molecule/active-space/seniority/cache dir/seed), so
# it targets the EXACT SAME UCSF cache entries that script already warmed --
# this script exists purely to also emit
# csf_pair_selection_*.csv/pair_amplitude_pool_*.csv, which
# --export-pair-amplitudes only writes on a cache MISS (main.py skips it
# with a warning on a hit, since the underlying generator function is never
# called for a cached result -- see main.py's --export_pair_amplitudes
# help text). --export-pair-amplitudes was deliberately kept OUT of the
# shared production warmup script rather than added there permanently: this
# is a one-off diagnostic need (comparing the plain-MP2 angle distribution
# against the en-csf conditions', requested to fill the gap that no MP2
# pair-amplitude data existed anywhere for N2 -- see
# experiments/Fe2S2_pair_amplitude_investigation/ for the Fe2S2 analogue),
# not a recurring one, so it doesn't belong permanently on the shared script
# every other N2 sweep depends on staying exactly as-is.
#
# WHAT --export-pair-amplitudes GIVES YOU HERE, SPECIFICALLY FOR pair_amplitude_source=mp2
# (the default, unset here): main.py's own _pad_selection_rows pads mp2's
# rows to the SAME 12-column schema en-csf uses, but c1/c2/E_csf/E_csf_ia/
# H_ref_csf/H_ref_csf_ia are always None (mp2 never computes per-CSF EN
# coefficients) and every row's tier is the constant "pool" (mp2 has no
# tier ladder -- see per_csf_thetas.TIER_POOL). Column "theta" is NOT an
# angle in the en-csf sense here: it's main.py's raw, UNBOUNDED MP2 pair
# amplitude, fed to expm() directly as the rotation "angle" with nothing
# capping it (see docs/full_rant_on_PT_angles.tex and the Fe2S2
# investigation's own README on why ROHF5/BROKEN/FFP_SIDECAR reach hundreds
# of radians in that comparison) -- do not compare it against en-csf's
# atan2-bounded theta on the same axis without accounting for that.
#
# DETERMINISM: this produces the exact SAME UCSF cache content as
# warmup_n2_HF_orbitals_cache_local.sh already built (no randomness anywhere
# in the mp2 pair-amplitude/Filter-A pipeline -- prepare_mp2_amplitudes_actmo
# is a closed-form function of orbital energies/integrals, and
# select_ia_pairs_for_CSF_E0_with_sym_CSF's Filter A is deterministic
# LAPACK diagonalization, no RNG) -- --export-pair-amplitudes is a pure
# side-channel read of already-computed data, so re-running this changes
# nothing for any downstream mp2 sweep that already depends on that cache.
#
# CACHE STATE (checked before writing this script): there is currently NO
# on-disk UCSF cache entry matching pair_amplitude_source=mp2's CURRENT
# cache-key format (the "...avoFalse__ampmp2__<hash>" entries this run
# should produce) -- the entries that look like a match at a glance
# (e.g. "...avoFalse__82dea049", no "amp" tag at all) predate
# pair_amplitude_source being added to ucsf_cache_key's hashed fields, so
# they're already orphaned and irrelevant to any current run. This means
# this script hits a cache MISS on first run and --export-pair-amplitudes
# fires without needing to clear anything first. If that ever stops being
# true (e.g. some other mp2 N2 run beats this one to a cache HIT), clear the
# specific "...avoFalse__ampmp2__<hash>" entry for each geometry (see
# main.py's own warning if diagnostics silently don't appear:
# "[export_pair_amplitudes] per-row diagnostics unavailable: this run hit
# the UCSF cache...") and re-run.
#
# Hamiltonians: hamiltonians/N2_at_different_stretch_distances/10o/
# minimal_examples_no_cheating_orbenes/
#
# NOTE: uses MOL_IDX + a case statement (not bash associative arrays)
# because macOS's default /bin/bash is 3.2, which predates `declare -A`.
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
echo "pair_amplitude_source: mp2 (main.py default)"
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
        2>&1 | tee "logs/n2_HF_orbitals_export_pair_amplitudes_${MOL_NAME}_local.out"

    CODE=${PIPESTATUS[0]}
    echo "--- Geometry '$MOL_NAME' finished -- exit $CODE ---"
    (( CODE != 0 )) && OVERALL_OK=$CODE
done

echo "=========================================="
echo "Export finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
