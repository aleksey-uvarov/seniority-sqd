#!/bin/bash
set -uo pipefail

# ============================================================
# Fe2S2 10o/10e, native CASSCF orbital frame, EN-PER-CSF pair-amplitude-source
# condition -- EIGENSOLVER-TOLERANCE SENSITIVITY sweep, LOCAL (non-SLURM)
# script.
#
# UNLIKE the production EN_CSF sweep, this is a SINGLE-STEP script: no
# --sample-only / separate pp pass. Each main.py invocation samples AND
# diagonalizes AND (for the rotation axis) rotates in one go, reusing the
# already-warm CSF/UCSF cache. The production sweep's sample-then-pp split
# exists so many different post-hoc processing passes (e.g. a rotation
# ablation) can replay the SAME samples without resampling; this experiment
# doesn't need that -- --eigensolver-tol genuinely changes what gets sampled
# for the adaptive scorers (a tighter/looser E0 each round changes shot
# allocation, hence which determinants get drawn), and rotation is fixed ON
# with no unrotated arm to compare against -- so there is nothing to replay
# and the two-step split would only add complexity.
#
# BACKGROUND: notebooks/fe2s2_adaptive_scorer_investigation.ipynb established
# that en_bandit_block returns exact-zero scores because it re-diagonalizes H
# to compute a leave-out energy difference, and once the true difference
# drops below the solver's convergence tolerance the estimator floors to 0 --
# an absorbing state (0 shots -> reveals nothing -> scores 0 again). This
# sweep tests whether tightening --eigensolver-tol fixes that, and by how
# much it also sharpens en/en_bandit_loo's shared E0. See en_bandit_loo's own
# docstring (utils_sample_reallocation_optimized.py) for why this sweep is
# NOT expected to fix it -- its collapse is governed by its own epsilon
# floors, not by op.solve's tolerance.
#
# Hamiltonian: hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827
# -- identical to the production EN_CSF sweep.
#
# SENIORITY BRANCHES -- narrower than the production sweep's pair, and chosen
# specifically because BOTH are already warm in the UCSF cache for
# pair_amplitude_source=en-csf (no cache-warmup step needed):
#   all_sectors: --max-seniority "10"           (full untruncated 0..10 space; cache key senmax10)
#   explicit:    --seniorities-sets '[[6,8,10]]' (cache key sen6-8-10; NOT [[8,10],[6,8,10]] --
#                                                  singleton seniority-10-alone and the [8,10] set
#                                                  are both left out of THIS sweep)
#
# SHOTS fixed at 100000 (not swept), NO uniform baseline (three scorers only:
# en, en_bandit_loo, en_bandit_block -- this experiment is about whether
# tightening tolerance fixes THEIR behavior, not a uniform-vs-adaptive
# comparison), ROTATION fixed ON (--rotate-orbitals "true", no unrotated arm).
#
# --eigensolver-tol and --adaptive-n-rounds are both comma-separated
# multi-value flags forwarded straight to the grid-search driver, so ONE
# invocation per (branch, method) internally expands to every (tol, rounds)
# cell -- same pattern the driver already uses for --shots.
#
# RESUME: the grid script skips cells already present in each method's
# JSONL; --eigensolver-tol is included in the exported round_history/
# shot_allocation filenames (see main.py's _adaptive_sampling_infix) so
# different tol values coexist safely in the same output directory instead
# of overwriting each other, exactly like existing window/beta runs already
# do. Safe to re-run/interrupt.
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

# -- local core count (override with CORES=<n> ./run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_tol_sensitivity_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- replicate count, fixed shots, tolerance grid, adaptive rounds, rotation
# (override via env vars, e.g. for a quick local smoke test:
#   TOLS=1e-12 NROUNDS_ADAPT=3 SHOTS=1000 METHODS="en_bandit_block" \
#     ./run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_tol_sensitivity_local.sh
REPLICATES="${REPLICATES:-1}"
SHOTS="${SHOTS:-100000}"
NROUNDS_ADAPT="${NROUNDS_ADAPT:-3,9}"
WINDOWS="${WINDOWS:-1}"
BETAS="${BETAS:-0.0}"
TOLS="${TOLS:-1e-8,1e-10,1e-12}"
ROTATE_ORBITALS="${ROTATE_ORBITALS:-true}"
ROTATION_GRADIENT_METHOD="${ROTATION_GRADIENT_METHOD:-analytical}"
ROTATION_MAX_MACRO="${ROTATION_MAX_MACRO:-20}"

# -- reference sector for psi_ref. Left EMPTY on purpose: main.py resolves an
# omitted --theta_ref_seniority to the maximum attainable seniority of the CSF
# active space, which is 10 for 10e/10o -- exactly what we want.
THETA_REF_SEN="${THETA_REF_SEN:-}"
THETA_REF_ARGS=()
if [[ -n "$THETA_REF_SEN" ]]; then
    THETA_REF_ARGS=(--theta-ref-seniority "$THETA_REF_SEN")
fi

# -- FCIDUMP frame: must match the production EN_CSF sweep's own warm-up
# script exactly (same shared cache dir, keyed on molecule fingerprint).
MOLECULE="hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827"

# -- thread pins: all levels set to 1 so n_jobs/nparal govern all core use --
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export AOCL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export PYCI_NUM_THREADS=1
export JOBLIB_MULTIPROCESSING_MAX_MEMORY='16G'  # per method
export OMP_PROC_BIND=close
export OMP_PLACES=cores

CACHE_DIR="experiments/Fe2S2_sweep/ucsf_cache"

ncsv() { local IFS=','; set -- $1; echo $#; }
N_SHOTS=$(ncsv "$SHOTS"); N_ROUNDS=$(ncsv "$NROUNDS_ADAPT")
N_WIN=$(ncsv "$WINDOWS");  N_BETA=$(ncsv "$BETAS"); N_TOL=$(ncsv "$TOLS")

# No uniform baseline: this experiment is about the three scorers whose
# tolerance-dependent behavior is in question, not a uniform-vs-adaptive
# comparison.
METHODS=(en en_bandit_loo en_bandit_block)
N_METHODS=${#METHODS[@]}
CORES_PER_METHOD=$(( CORES / N_METHODS ))
(( CORES_PER_METHOD < 1 )) && CORES_PER_METHOD=1

# 32-bit random seed from the OS CSPRNG (macOS + Linux both have
# /dev/urandom) -- a fresh, genuinely random draw per replicate, not a
# predictable 1000+REP offset. Safe to re-roll on every invocation (including
# resumes/resubmits): parameter_sweep_naive_grid_search.py's config_to_key
# deliberately excludes 'seed' from the resume/dedup key, so already-completed
# cells stay recognized as done regardless of what seed a later invocation
# asks for -- only genuinely new cells pick up the fresh seed.
random_seed() { od -An -N4 -tu4 < /dev/urandom | tr -d ' '; }

# -- rolling dispatcher: at most MAX_CONCURRENT method-jobs in flight at
# once, globally -- see the production EN_CSF sweep script for the full
# rationale (cells vary in cost, so a strict per-task wait leaves freed cores
# idle; this backfills immediately instead). --------------------------------
MAX_CONCURRENT=$N_METHODS
RUNNING_PIDS=()
RUNNING_LABELS=()

reap_finished() {
    local keep_pids=() keep_labels=()
    local i
    for i in "${!RUNNING_PIDS[@]}"; do
        local pid=${RUNNING_PIDS[$i]}
        if kill -0 "$pid" 2>/dev/null; then
            keep_pids+=("$pid"); keep_labels+=("${RUNNING_LABELS[$i]}")
        else
            wait "$pid"
            local code=$?
            echo "[${RUNNING_LABELS[$i]}] PID $pid -> exit $code"
            (( code != 0 )) && OVERALL_OK=$code
        fi
    done
    RUNNING_PIDS=("${keep_pids[@]+"${keep_pids[@]}"}")
    RUNNING_LABELS=("${keep_labels[@]+"${keep_labels[@]}"}")
}

wait_for_slot() {
    while (( ${#RUNNING_PIDS[@]} >= MAX_CONCURRENT )); do
        sleep 5
        reap_finished
    done
}

mkdir -p logs

echo "=========================================="
echo "Fe2S2 CASSCF-orbital, EN-PER-CSF -- EIGENSOLVER-TOLERANCE SENSITIVITY sweep (local, single-step)"
echo "Molecule: $MOLECULE"
echo "Cores available: $CORES   Cores per method: $CORES_PER_METHOD"
echo "Replicates: $REPLICATES   Shots: $SHOTS   Tolerances: $TOLS"
echo "Adaptive rounds: $NROUNDS_ADAPT   Windows: $WINDOWS   Betas: $BETAS"
echo "Rotation: $ROTATE_ORBITALS (fixed on)   gradient: $ROTATION_GRADIENT_METHOD   max_macro: $ROTATION_MAX_MACRO"
echo "psi_ref sector: ${THETA_REF_SEN:-auto (max attainable = 10)}"
echo "Tasks to run: $(( REPLICATES * 2 )) (branches x replicates), sequentially"
echo "=========================================="

OVERALL_OK=0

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

        echo ""
        echo "=========================================="
        echo "Replicate $REP / $REPLICATES -- branch '$BRANCH_NAME'   Seed: $RANDOM_SEED"
        echo "Started: $(date)"
        echo "=========================================="

        for METHOD in "${METHODS[@]}"; do

            OUTPUT_DIR="experiments/Fe2S2_sweep/casscf_orbitals_en_per_csf_orbene_tol_sensitivity/${BRANCH_NAME}/replicate_${REP}/${METHOD}"
            mkdir -p "$OUTPUT_DIR"

            # Cost-model targets are rough placeholders, NOT calibrated the way the
            # production sweep's are: this script does real diagonalization (and up
            # to ROTATION_MAX_MACRO rotation re-diagonalizations) per cell, not just
            # sampling, so per-cell cost is much higher than the production
            # sample-only sweep's. Tune N_JOBS_TARGET / FORCE_NPARAL after watching
            # the Step-B smoke test's actual wall-clock.
            case "$METHOD" in
                en)
                    METHOD_ARGS=(--adaptive-sampling "true" --adaptive-sampling-scorer en
                                 --exploration 0.0 --adaptation 1.0
                                 --adaptive-n-rounds "$NROUNDS_ADAPT"
                                 --export-round-history)
                    CELLS_PER_DIST=$(( N_SHOTS * N_ROUNDS * N_TOL * N_SEN ))
                    N_JOBS_TARGET=4
                    ;;
                en_bandit_loo)
                    METHOD_ARGS=(--adaptive-sampling "true" --adaptive-sampling-scorer en_bandit_loo
                                 --exploration 0.0 --adaptation 1.0
                                 --adaptive-n-rounds "$NROUNDS_ADAPT"
                                 --en-bandit-window "$WINDOWS" --en-bandit-beta "$BETAS"
                                 --export-round-history)
                    CELLS_PER_DIST=$(( N_SHOTS * N_ROUNDS * N_WIN * N_BETA * N_TOL * N_SEN ))
                    N_JOBS_TARGET=4
                    ;;
                en_bandit_block)
                    METHOD_ARGS=(--adaptive-sampling "true" --adaptive-sampling-scorer en_bandit_block
                                 --exploration 0.0 --adaptation 1.0
                                 --adaptive-n-rounds "$NROUNDS_ADAPT"
                                 --en-bandit-window "$WINDOWS" --en-bandit-beta "$BETAS"
                                 --export-round-history)
                    CELLS_PER_DIST=$(( N_SHOTS * N_ROUNDS * N_WIN * N_BETA * N_TOL * N_SEN ))
                    N_JOBS_TARGET=8
                    ;;
                *) echo "ERROR: unknown method '$METHOD'"; exit 1 ;;
            esac

            N_JOBS=$(( N_JOBS_TARGET < CELLS_PER_DIST ? N_JOBS_TARGET : CELLS_PER_DIST ))
            (( N_JOBS > CORES_PER_METHOD )) && N_JOBS=$CORES_PER_METHOD
            (( N_JOBS < 1 )) && N_JOBS=1
            NPARAL=$(( CORES_PER_METHOD / N_JOBS ))
            (( NPARAL < 1 )) && NPARAL=1

            # Escape hatch: FORCE_NPARAL reverts to max config-level parallelism
            # (nparal=1, n_jobs=min(budget,cells)).
            if [[ -n "${FORCE_NPARAL:-}" ]]; then
                NPARAL=$FORCE_NPARAL
                N_JOBS=$(( CORES_PER_METHOD / NPARAL ))
                (( N_JOBS > CELLS_PER_DIST )) && N_JOBS=$CELLS_PER_DIST
                (( N_JOBS < 1 )) && N_JOBS=1
            fi

            if (( N_JOBS * NPARAL > CORES_PER_METHOD )); then
                NPARAL=$(( CORES_PER_METHOD / N_JOBS ))
                (( NPARAL < 1 )) && NPARAL=1
            fi

            USED=$(( N_JOBS * NPARAL ))
            UTIL=$(( 100 * USED / CORES_PER_METHOD ))
            METHOD_LOG="logs/fe2s2_casscf_orbitals_en_per_csf_orbene_tol_sensitivity_${BRANCH_NAME}_rep${REP}_${METHOD}_local.out"

            echo "[$METHOD] cells/dist=$CELLS_PER_DIST  n_jobs=$N_JOBS x nparal=$NPARAL = $USED / $CORES_PER_METHOD cores (${UTIL}%) -> $METHOD_LOG"

            wait_for_slot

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
                "${METHOD_ARGS[@]+"${METHOD_ARGS[@]}"}" \
                > "$METHOD_LOG" 2>&1 &

            RUNNING_PIDS+=($!)
            RUNNING_LABELS+=("${BRANCH_NAME}/rep${REP}/${METHOD}")
            echo "[$METHOD] PID $!"
        done

    done
done

echo ""
echo "--- draining remaining in-flight jobs ---"
while (( ${#RUNNING_PIDS[@]} > 0 )); do
    sleep 5
    reap_finished
done

echo "=========================================="
echo "All replicates/branches finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
