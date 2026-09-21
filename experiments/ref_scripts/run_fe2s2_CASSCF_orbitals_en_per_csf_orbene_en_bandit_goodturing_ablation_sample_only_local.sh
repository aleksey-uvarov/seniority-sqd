#!/bin/bash
set -uo pipefail

# ============================================================
# Fe2S2 10o/10e, native CASSCF orbital frame, EN-PER-CSF pair-amplitude-source
# condition -- EN-BANDIT GOOD-TURING ablation, LOCAL (non-SLURM), sample-only.
#
# Sibling of
# run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_qsense_amp_ablation_sample_only_local.sh
# (same molecule/cache/active-space/seniority-branch/shot-grid/sample-only
# design, same case-block-per-method and git-add-f staging structure) and of
# run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_window_sensitivity_local.sh
# (same --en-bandit-window comma-axis wiring for en_bandit_loo, borrowed
# here). No uniform baseline -- that data already exists from prior sweeps
# (casscf_orbitals_en_per_csf_orbene_qsense_amp_ablation_sample-only/*/uniform);
# this script is purely a head-to-head between the two LOO-family scorers.
#
# THIS SCRIPT ablates two things at once, crossed:
#
#   1. en_bandit_loo vs en_bandit_loo_goodturing -- the new Good-Turing
#      singleton scorer (utils_sample_reallocation_optimized.py's
#      make_en_bandit_loo_goodturing_scorer). Both scorers score a state's
#      round from its already-revealed determinants via the SAME closed-form
#      deflated leave-one-out term q_d = c_d^2 (h_dd - E0) / (1 - c_d^2); they
#      differ only in WHICH determinants get summed. en_bandit_loo sums over
#      this round's newly-revealed dets (N_alpha^(r-1)) and divides by this
#      round's shots -- a round that surfaces nothing new always scores
#      exactly 0, even when the state's unseen tail is far from exhausted.
#      en_bandit_loo_goodturing instead sums over determinants drawn EXACTLY
#      ONCE across all cumulative draws (the Good-Turing singleton set) and
#      divides by cumulative shots -- singletons persist across rounds until
#      re-drawn, so a quiet round (nothing new) can still score nonzero.
#
#   2. --en-bandit-skip-unfunded off vs on -- main.py's
#      --en_bandit_skip_unfunded flag (remember_only_the_good_times in
#      _make_en_bandit_core). When a state gets 0 shots in a round, g_hat_fn
#      returns 0.0; without this flag that fabricated 0.0 is pushed onto the
#      state's sliding-window history as if it were a real measurement -- at
#      window=1 (the more reactive of the two WINDOWS values below) with
#      exploration=0, a 0 score means 0 shots next round, which produces
#      another fabricated 0: an absorbing state. With the flag, an unfunded
#      round is simply skipped (no append), leaving the window unpolluted.
#
# Both axes are crossed with WINDOWS too (2x2x2 = 8 cells per shots/rounds/
# seniority combination per method) -- W=1 is the most reactive extreme, W=3
# gives full memory of a 3-round run (partial memory of a 9-round run).
#
# WHAT WINDOW ACTUALLY DOES HERE (verified empirically before writing this
# script, not assumed): a first-pass guess was that W would matter much less
# for en_bandit_loo_goodturing than for en_bandit_loo, because goodturing's
# g_hat already divides by CUMULATIVE shots (intrinsically smoother/slower-
# moving) instead of this-round's shots (spiky). A same-seed, beta=0,
# --adaptive-n-rounds=8, 20000-shot local probe on the h2o_0_96 6o8e system
# (main.py directly, W in {1,3}) showed that guess was WRONG -- W's effect on
# goodturing is comparably large to its effect on LOO, just mechanistically
# different. n_active (states still receiving nonzero shots) per round:
#
#     round:            1   2   3   4   5   6   7   8
#     loo,        W=1:  31  4   1   1   1   31  1   31
#     loo,        W=3:  31  4   4   4   1   1   1   1
#     goodturing, W=1:  31  2   1   31  31  1   1   1
#     goodturing, W=3:  31  2   2   2   2   2   2   1
#
# Because gbar (whatever the window computes) directly sets next round's
# shot allocation, changing W does not just re-average the SAME per-round
# g_hat values -- it changes what gets sampled, which changes which
# determinants become singletons, which changes every subsequent round's
# g_hat for goodturing (its estimator is a function of the full sampling
# history via draw_counts). The divergence compounds every round instead of
# staying a smoothing-only effect. Concretely: both scorers at W=1 show the
# boom-bust pattern the absorbing-zero bug describes (collapse to
# n_active=1, then an "all scores zero" uniform-reset spikes it back to 31,
# repeat); en_bandit_loo at W=3 only delays that collapse (still n_active=1
# by round 5); en_bandit_loo_goodturing at W=3 is the only one of the four
# that never fully collapses or resets -- it settles at n_active=2 and stays
# there, still occasionally finding new determinants. This crossed sweep is
# what actually measures that interaction at production shot budgets/seeds
# rather than relying on the single-seed probe above.
#
# METHODS: en_bandit_loo and en_bandit_loo_goodturing only. No en_bandit_block
# (--en-bandit-skip-unfunded applies to it too via the same plumbing, but it's
# left out here to keep this ablation focused on the two LOO-family scorers
# the Good-Turing estimator is a direct alternative to) and no plain 'en'
# (unaffected by either axis).
#
# BETA: pinned to 0.0 (NOT swept, NOT left to main.py's own default of 1.0).
# The only en_bandit_* data that exists anywhere in this repo before this
# script (casscf_orbitals_en_per_csf_orbene_window_sensitivity) was run with
# beta=0.0 -- confirmed directly from its round_history filenames
# (..._window3_beta0.0.csv) -- so 0.0 is pinned here to keep this ablation's
# results comparable to that existing dataset, not because it's main.py's
# default (it isn't).
#
# CACHE REUSE: neither axis (window, skip-unfunded) is part of the CSF/UCSF
# cache key (csf_ucsf_cache.py only hashes molecule fingerprint + active-
# space/seniority bounds + mp2_ampld_thrsh/avo/pair_amplitude_source[/
# theta_ref_seniority]), so this reuses the already-warm
# experiments/Fe2S2_sweep/ucsf_cache -- no warm-up step needed.
#
# Hamiltonian: hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827
#
# RESUME: --en-bandit-window and --en-bandit-skip-unfunded (only as a
# "_skipunfunded" infix when true -- false reproduces the pre-flag filename
# exactly) are folded into main.py's exported round_history/shot_allocation
# filenames (_adaptive_sampling_infix), and parameter_sweep_naive_grid_
# search.py's config_to_key includes both, so every (scorer, window,
# skip_unfunded) cell coexists safely in one output dir and resumes
# correctly. Safe to re-run/interrupt.
# ============================================================

# Two levels up: this script lives in experiments/ref_scripts/.
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$REPO_ROOT"

# -- local Python env: this repo's uv-managed .venv. MUST actually activate
# (not just invoke .venv/bin/python3 directly): run_single_experiment spawns
# main.py via subprocess.run(['python3', ...]) -- a bare 'python3' resolved
# from PATH, not sys.executable -- so without activation those child
# processes silently fall back to the system Python. ----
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

# -- local core count (override with CORES=<n> ./run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation_sample_only_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- same grid as the production en-per-csf sample-only sweep, plus the two
# ablation axes (override via env vars, e.g. a quick smoke test:
#   REPLICATES=1 SHOTS="1000,10000" NROUNDS_ADAPT=3 \
#     ./run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation_sample_only_local.sh)
REPLICATES="${REPLICATES:-5}"
SHOTS="${SHOTS:-10000,100000,1000000,10000000}"
NROUNDS_ADAPT="${NROUNDS_ADAPT:-3,9}"
WINDOWS="${WINDOWS:-1,3}"
SKIP_UNFUNDED_VALUES="${SKIP_UNFUNDED_VALUES:-false,true}"
BETA="${BETA:-0.0}"
SAMPLE_ONLY_ARGS=(--sample-only)

# -- reference sector for psi_ref. Left EMPTY on purpose: main.py resolves an
# omitted --theta_ref_seniority to the maximum attainable seniority of the
# CSF active space (10 for 10e/10o).
THETA_REF_SEN="${THETA_REF_SEN:-}"
THETA_REF_ARGS=()
if [[ -n "$THETA_REF_SEN" ]]; then
    THETA_REF_ARGS=(--theta-ref-seniority "$THETA_REF_SEN")
fi

# -- FCIDUMP frame: must match the production sweep's own warm-up (same
# shared cache dir, keyed on molecule fingerprint).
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
N_WIN=$(ncsv "$WINDOWS"); N_SKIP=$(ncsv "$SKIP_UNFUNDED_VALUES")

METHODS=(en_bandit_loo en_bandit_loo_goodturing)
N_METHODS=${#METHODS[@]}
CORES_PER_METHOD=$(( CORES / N_METHODS ))
(( CORES_PER_METHOD < 1 )) && CORES_PER_METHOD=1

# 32-bit random seed from the OS CSPRNG -- fresh per replicate. Safe to
# re-roll on every invocation (including resumes): config_to_key excludes
# 'seed' from the resume/dedup key.
random_seed() { od -An -N4 -tu4 < /dev/urandom | tr -d ' '; }

# -- rolling dispatcher: at most MAX_CONCURRENT method-jobs in flight at
# once, globally (cells vary hugely in cost, so a strict per-task wait would
# leave freed cores idle -- see the production sweep script for the full
# rationale). -----------------------------------------------------------
MAX_CONCURRENT=$N_METHODS
RUNNING_PIDS=()
RUNNING_LABELS=()
RUNNING_OUTPUT_DIRS=()

reap_finished() {
    local keep_pids=() keep_labels=() keep_dirs=()
    local i
    for i in "${!RUNNING_PIDS[@]}"; do
        local pid=${RUNNING_PIDS[$i]}
        if kill -0 "$pid" 2>/dev/null; then
            keep_pids+=("$pid"); keep_labels+=("${RUNNING_LABELS[$i]}"); keep_dirs+=("${RUNNING_OUTPUT_DIRS[$i]}")
        else
            wait "$pid"
            local code=$?
            echo "[${RUNNING_LABELS[$i]}] PID $pid -> exit $code"
            (( code != 0 )) && OVERALL_OK=$code
            # -f: experiments/Fe2S2_sweep/ is gitignored (regenerable run output, by
            # repo convention) -- forced here on purpose so this ablation's results
            # are staged (not lost to an accidental rm -rf) regardless of that rule.
            git add -f "${RUNNING_OUTPUT_DIRS[$i]}" \
                && echo "[${RUNNING_LABELS[$i]}] staged ${RUNNING_OUTPUT_DIRS[$i]}" \
                || echo "[${RUNNING_LABELS[$i]}] WARNING: git add -f failed for ${RUNNING_OUTPUT_DIRS[$i]}"
        fi
    done
    RUNNING_PIDS=("${keep_pids[@]+"${keep_pids[@]}"}")
    RUNNING_LABELS=("${keep_labels[@]+"${keep_labels[@]}"}")
    RUNNING_OUTPUT_DIRS=("${keep_dirs[@]+"${keep_dirs[@]}"}")
}

wait_for_slot() {
    while (( ${#RUNNING_PIDS[@]} >= MAX_CONCURRENT )); do
        sleep 5
        reap_finished
    done
}

mkdir -p logs

echo "=========================================="
echo "Fe2S2 CASSCF-orbital, EN-PER-CSF -- EN-bandit Good-Turing ablation (local, sample-only)"
echo "Molecule: $MOLECULE"
echo "Cores available: $CORES   Cores per method: $CORES_PER_METHOD"
echo "Replicates: $REPLICATES   Shots: $SHOTS"
echo "Adaptive rounds: $NROUNDS_ADAPT   Windows: $WINDOWS   Skip-unfunded: $SKIP_UNFUNDED_VALUES   Beta (fixed): $BETA"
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

            OUTPUT_DIR="experiments/Fe2S2_sweep/casscf_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation-sample-only/${BRANCH_NAME}/replicate_${REP}/${METHOD}"
            mkdir -p "$OUTPUT_DIR"

            # --export-round-history requires --adaptive-sampling true (both
            # methods here are adaptive, so it's always added).
            case "$METHOD" in
                en_bandit_loo)
                    METHOD_ARGS=(--adaptive-sampling "true" --adaptive-sampling-scorer en_bandit_loo
                                 --exploration 0.0 --adaptation 1.0
                                 --adaptive-n-rounds "$NROUNDS_ADAPT"
                                 --en-bandit-window "$WINDOWS" --en-bandit-beta "$BETA"
                                 --en-bandit-skip-unfunded "$SKIP_UNFUNDED_VALUES"
                                 --export-round-history)
                    CELLS_PER_DIST=$(( N_SHOTS * N_ROUNDS * N_WIN * N_SKIP * N_SEN ))
                    N_JOBS_TARGET=10
                    ;;
                en_bandit_loo_goodturing)
                    METHOD_ARGS=(--adaptive-sampling "true" --adaptive-sampling-scorer en_bandit_loo_goodturing
                                 --exploration 0.0 --adaptation 1.0
                                 --adaptive-n-rounds "$NROUNDS_ADAPT"
                                 --en-bandit-window "$WINDOWS" --en-bandit-beta "$BETA"
                                 --en-bandit-skip-unfunded "$SKIP_UNFUNDED_VALUES"
                                 --export-round-history)
                    CELLS_PER_DIST=$(( N_SHOTS * N_ROUNDS * N_WIN * N_SKIP * N_SEN ))
                    N_JOBS_TARGET=10
                    ;;
                *) echo "ERROR: unknown method '$METHOD'"; exit 1 ;;
            esac

            N_JOBS=$(( N_JOBS_TARGET < CELLS_PER_DIST ? N_JOBS_TARGET : CELLS_PER_DIST ))
            (( N_JOBS > CORES_PER_METHOD )) && N_JOBS=$CORES_PER_METHOD
            (( N_JOBS < 1 )) && N_JOBS=1
            NPARAL=$(( CORES_PER_METHOD / N_JOBS ))
            (( NPARAL < 1 )) && NPARAL=1

            # Escape hatch: FORCE_NPARAL reverts to max config-level parallelism.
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
            METHOD_LOG="logs/fe2s2_casscf_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation_${BRANCH_NAME}_rep${REP}_${METHOD}_local.out"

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
                "${THETA_REF_ARGS[@]+"${THETA_REF_ARGS[@]}"}" \
                --output-dir "$OUTPUT_DIR" \
                --n-jobs "$N_JOBS" --nparal "$NPARAL" \
                --seed "$RANDOM_SEED" \
                --export-allocation \
                --orbene-source "diag_h1" \
                --cache-dir "$CACHE_DIR" \
                "${SAMPLE_ONLY_ARGS[@]}" \
                "${METHOD_ARGS[@]+"${METHOD_ARGS[@]}"}" \
                > "$METHOD_LOG" 2>&1 &

            RUNNING_PIDS+=($!)
            RUNNING_LABELS+=("${BRANCH_NAME}/rep${REP}/${METHOD}")
            RUNNING_OUTPUT_DIRS+=("$OUTPUT_DIR")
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
