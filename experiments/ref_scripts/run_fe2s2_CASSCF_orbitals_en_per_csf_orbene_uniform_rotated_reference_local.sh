#!/bin/bash
set -uo pipefail

# ============================================================
# Fe2S2 10o/10e, native CASSCF orbital frame, EN-PER-CSF pair-amplitude-source
# condition -- ROTATED UNIFORM REFERENCE, LOCAL (non-SLURM) script.
#
# Fills a gap in both follow-up sweeps' notebook comparisons (Sections 10.1
# and 11.1 of notebooks/fe2s2_adaptive_scorer_investigation.ipynb): the
# uniform-sampling "bar" plotted there so far comes from a *different*,
# pre-existing production run (`casscf_orbitals_en_per_csf_orbene_sample-only`)
# that is UNROTATED (rotate_orbitals=False) and predates --eigensolver_tol
# entirely (so it used main.py's hardcoded fallback tol=1e-9) -- not a
# same-config baseline for either sweep's rotated, tol-controlled scorer runs.
#
# This script runs `uniform` (--adaptive-sampling omitted -> main.py's
# default, non-adaptive path) through the EXACT SAME rotated pipeline
# (--rotate-orbitals true, same gradient method/max_macro) and explicit
# --eigensolver-tol as the scorer sweeps, at the same shot budgets, so the
# notebook can finally plot a real same-config uniform baseline instead of a
# reference line. `uniform` never runs `adaptive_sample`, so this is a single
# diagonalization (+ rotation) per cell, not a multi-round loop -- cheap
# relative to either scorer sweep.
#
# TWO invocations are needed (this script's SHOTS/TOLS are overridable so one
# script covers both), one per notebook section being fixed:
#   Section 10.1 (tol-sensitivity, 100k shots, tol swept):
#     ./run_..._uniform_rotated_reference_local.sh
#     (defaults: SHOTS=100000, TOLS=1e-4,1e-6,1e-8,1e-10,1e-12 -- same grid
#     as run_..._tol_sensitivity_local.sh's own TOLS default)
#   Section 11.1 (window-sensitivity, 10M shots, tol pinned at 1e-10):
#     SHOTS=10000000 TOLS=1e-10 ./run_..._uniform_rotated_reference_local.sh
#
# REPLICATES defaults to 5 to match the original (unrotated) production
# uniform data's replicate count, so the two are at least comparable in
# sample size even though they are otherwise being replaced.
#
# SENIORITY BRANCHES -- identical to both follow-up sweeps, already warm in
# the shared UCSF cache for pair_amplitude_source=en-csf:
#   all_sectors: --max-seniority "10"
#   explicit:    --seniorities-sets '[[6,8,10]]'
#
# RESUME: same grid-driver dedup/skip-on-resume behavior as the sibling
# scripts; --eigensolver-tol is included in the output filename, so different
# tol values (and this script's two SHOTS invocations) coexist safely in the
# same output directory. Safe to re-run/interrupt.
# ============================================================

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

if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)
    else
        CORES=$(nproc)
    fi
fi

# -- replicate count, shots, tolerance grid, rotation (override via env vars --
# see the two invocations documented in the header comment above).
REPLICATES="${REPLICATES:-5}"
SHOTS="${SHOTS:-100000}"
TOLS="${TOLS:-1e-4,1e-6,1e-8,1e-10,1e-12}"
ROTATE_ORBITALS="${ROTATE_ORBITALS:-true}"
ROTATION_GRADIENT_METHOD="${ROTATION_GRADIENT_METHOD:-analytical}"
ROTATION_MAX_MACRO="${ROTATION_MAX_MACRO:-20}"

THETA_REF_SEN="${THETA_REF_SEN:-}"
THETA_REF_ARGS=()
if [[ -n "$THETA_REF_SEN" ]]; then
    THETA_REF_ARGS=(--theta-ref-seniority "$THETA_REF_SEN")
fi

MOLECULE="hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827"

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

ncsv() { local IFS=','; set -- $1; echo $#; }
N_SHOTS=$(ncsv "$SHOTS"); N_TOL=$(ncsv "$TOLS")

CORES_PER_BRANCH=$(( CORES / 2 ))
(( CORES_PER_BRANCH < 1 )) && CORES_PER_BRANCH=1

random_seed() { od -An -N4 -tu4 < /dev/urandom | tr -d ' '; }

mkdir -p logs

echo "=========================================="
echo "Fe2S2 CASSCF-orbital, EN-PER-CSF -- ROTATED UNIFORM REFERENCE (local, single-step)"
echo "Molecule: $MOLECULE"
echo "Cores available: $CORES   Cores per branch: $CORES_PER_BRANCH"
echo "Replicates: $REPLICATES   Shots: $SHOTS   Tolerances: $TOLS"
echo "Rotation: $ROTATE_ORBITALS (fixed on)   gradient: $ROTATION_GRADIENT_METHOD   max_macro: $ROTATION_MAX_MACRO"
echo "psi_ref sector: ${THETA_REF_SEN:-auto (max attainable = 10)}"
echo "=========================================="

OVERALL_OK=0
RUNNING_PIDS=()
RUNNING_LABELS=()

for (( REP=1; REP<=REPLICATES; REP++ )); do
    for BRANCH_IDX in 0 1; do

        case "$BRANCH_IDX" in
            0) BRANCH_NAME="all_sectors"
               SENIORITY_ARGS=(--max-seniority "10")
               N_SEN=1
               ;;
            1) BRANCH_NAME="explicit"
               SENIORITY_ARGS=(--seniorities-sets '[[6,8,10]]')
               N_SEN=1
               ;;
        esac

        RANDOM_SEED=$(random_seed)
        OUTPUT_DIR="experiments/Fe2S2_sweep/casscf_orbitals_en_per_csf_orbene_uniform_rotated_reference/${BRANCH_NAME}/replicate_${REP}/uniform"
        mkdir -p "$OUTPUT_DIR"

        CELLS_PER_DIST=$(( N_SHOTS * N_TOL * N_SEN ))
        N_JOBS_TARGET=8
        N_JOBS=$(( N_JOBS_TARGET < CELLS_PER_DIST ? N_JOBS_TARGET : CELLS_PER_DIST ))
        (( N_JOBS > CORES_PER_BRANCH )) && N_JOBS=$CORES_PER_BRANCH
        (( N_JOBS < 1 )) && N_JOBS=1
        NPARAL=$(( CORES_PER_BRANCH / N_JOBS ))
        (( NPARAL < 1 )) && NPARAL=1

        BRANCH_LOG="logs/fe2s2_casscf_orbitals_en_per_csf_orbene_uniform_rotated_reference_${BRANCH_NAME}_rep${REP}_local.out"
        echo "[$BRANCH_NAME rep$REP] cells/dist=$CELLS_PER_DIST  n_jobs=$N_JOBS x nparal=$NPARAL  seed=$RANDOM_SEED -> $BRANCH_LOG"

        # No wait_for_slot dispatcher here (unlike the scorer sweeps): only two
        # branches run concurrently per replicate, and CORES_PER_BRANCH already
        # halves the machine between them, so both fit without oversubscribing.
        python3 experiments/parameter_sweep_naive_grid_search.py \
            --molecule-input "$MOLECULE" \
            --csf-active-spaces "[[0,9]]" \
            --lowest-mo-ucsf "0" --highest-mo-ucsf "9" \
            "${SENIORITY_ARGS[@]}" \
            --shots "$SHOTS" \
            --split-spins false --enrich-samples true --avo false \
            --pair-amplitude-source "en-csf" \
            --eigensolver-tol "$TOLS" \
            "${THETA_REF_ARGS[@]+"${THETA_REF_ARGS[@]}"}" \
            --output-dir "$OUTPUT_DIR" \
            --n-jobs "$N_JOBS" --nparal "$NPARAL" \
            --seed "$RANDOM_SEED" \
            --export-allocation \
            --orbene-source "diag_h1" \
            --cache-dir "$CACHE_DIR" \
            --rotate-orbitals "$ROTATE_ORBITALS" --rotation-gradient-method "$ROTATION_GRADIENT_METHOD" \
            --rotation-max-macro "$ROTATION_MAX_MACRO" \
            > "$BRANCH_LOG" 2>&1 &

        RUNNING_PIDS+=($!)
        RUNNING_LABELS+=("${BRANCH_NAME}/rep${REP}")
    done
    # Drain both branches of this replicate before starting the next (keeps
    # memory bounded -- CELLS_PER_DIST/n_jobs is small, so this barrier costs
    # little parallelism).
    for i in "${!RUNNING_PIDS[@]}"; do
        wait "${RUNNING_PIDS[$i]}"
        code=$?
        echo "[${RUNNING_LABELS[$i]}] -> exit $code"
        (( code != 0 )) && OVERALL_OK=$code
    done
    RUNNING_PIDS=()
    RUNNING_LABELS=()
done

echo "=========================================="
echo "All replicates/branches finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
