#!/bin/bash
set -uo pipefail

# ============================================================
# STABLE-HF HAMILTONIANS: copy of run_n2_HF_orbitals_en_csf_sen0_ref_en_bandit_goodturing_ablation_sample_only_local.sh,
# pointed at hamiltonians/N2_at_different_stretch_distances/10o/
# minimal_example_no_cheating_orbenes_ensure_local_HF_stability/ -- the same
# three geometries regenerated with make_fcidump_and_ccsd.py --no_cheating
# --stabilize, so every RHF reference is INTERNALLY stable (an orbital-Hessian
# minimum, not a saddle point). Per each geometry's *_scf_provenance.json:
#   n2_1_10  already stable, no repair (FCIDUMP byte-identical to the old set)
#   n2_1_50  repaired in 1 round, E_RHF -1.5 mHa lower   (-108.6790125496)
#   n2_2_50  repaired in 1 round, E_RHF -253.1 mHa lower (-108.3728490705)
# Both stretched references are still EXTERNALLY (RHF->UHF) unstable.
# Everything below is the original script's rationale, unchanged except for
# paths/names; any measured numbers quoted below are from the OLD
# (saddle-point) Hamiltonians unless stated otherwise.
#
# Output dirs and logs carry a "stable_HF_orbitals" prefix, separate from the
# original condition. The UCSF cache is SHARED (experiments/N2_sweep/
# ucsf_cache): entry keys hash the FCIDUMP's sha256, so the repaired n2_1_50/
# n2_2_50 get their own entries despite identical filename stems, while
# n2_1_10 (same bytes) legitimately reuses the original's entries.
#
# N2 10o/10e, plain canonical-HF orbital frame, EN-PER-CSF pair-amplitude-
# source with a SENIORITY-0 psi_ref -- EN-BANDIT GOOD-TURING ablation, LOCAL
# (non-SLURM), sample-only.
#
# Sibling of
# run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation_sample_only_local.sh
# (same two-scorer/window/beta/skip-unfunded design), adapted the way every
# other N2 en-csf script in this family is: looping over N2's three
# geometries instead of Fe2S2's two seniority branches, fixed
# --max-seniority 6, and --theta-ref-seniority 0 for psi_ref (the single
# lowest-diagonal-energy seniority-0 CSF -- the HF/Aufbau determinant; no
# diagonalization happens below Omega_max) instead of a diagonalized
# seniority-Omega_max sector. No uniform baseline and no
# en_bandit_block here either, for the same reasons as the Fe2S2 sibling --
# this is purely a head-to-head between the two LOO-family scorers.
#
# THIS SCRIPT ablates two things at once, crossed (see the Fe2S2 sibling for
# the full theory writeup -- unchanged by which psi_ref condition this is):
#
#   1. en_bandit_loo vs en_bandit_loo_goodturing -- same closed-form deflated
#      leave-one-out term q_d = c_d^2 (h_dd - E0) / (1 - c_d^2); they differ
#      only in WHICH determinants get summed (this round's novelties vs.
#      cumulative Good-Turing singletons).
#
#   2. --en-bandit-skip-unfunded: FIXED TO "false" ONLY HERE, not swept. The
#      Fe2S2 sibling crosses false/true; this script deliberately narrows to
#      the "off" (pre-existing, unpatched) behavior only -- see main.py's
#      --en_bandit_skip_unfunded / _make_en_bandit_core's
#      remember_only_the_good_times for what the flag does when it IS
#      enabled. Override SKIP_UNFUNDED_VALUES="false,true" to restore the
#      full ablation.
#
# Both axes (scorer x window, skip-unfunded pinned) are crossed with WINDOWS
# too -- W=1 is the most reactive extreme, W=3 gives full memory of a
# 3-round run (partial memory of a 9-round run). See the Fe2S2 sibling's own
# comment for the empirically-verified n_active-per-round table showing W's
# effect on goodturing is comparably large to its effect on LOO, just
# mechanistically different -- that finding is about the shared
# _make_en_bandit_core machinery, not about Fe2S2 specifically, so it
# applies here unchanged.
#
# METHODS: en_bandit_loo and en_bandit_loo_goodturing only.
#
# BETA: pinned to 0.0, matching the Fe2S2 sibling (keeps this ablation's
# results comparable to the other en_bandit_* data in this repo, all of
# which was run with beta=0.0).
#
# CACHE REUSE: neither axis here (window, skip-unfunded, scorer) is part of
# the CSF/UCSF cache key, so this reuses the already-warm
# experiments/N2_sweep/ucsf_cache (populated by
# warmup_n2_stable_HF_orbitals_en_csf_sen0_ref_cache_local.sh) -- no warm-up step
# needed.
#
# Hamiltonians: hamiltonians/N2_at_different_stretch_distances/10o/
# minimal_example_no_cheating_orbenes_ensure_local_HF_stability/
#
# RESUME: --en-bandit-window and --en-bandit-skip-unfunded are folded into
# main.py's exported round_history/shot_allocation filenames, and
# parameter_sweep_naive_grid_search.py's config_to_key includes both plus
# theta_ref_hf, so every (scorer, window, skip_unfunded) cell coexists
# safely in one output dir and resumes correctly. Safe to re-run/interrupt.
#
# NOTE: uses MOL_IDX + a case statement (not bash associative arrays)
# because macOS's default /bin/bash is 3.2, which predates `declare -A`.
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

# -- local core count (override with CORES=<n> ./run_n2_stable_HF_orbitals_en_csf_sen0_ref_en_bandit_goodturing_ablation_sample_only_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- same grid as the Fe2S2 sibling, minus the skip-unfunded axis (override
# via env vars, e.g. a quick smoke test:
#   REPLICATES=1 SHOTS="1000,10000" NROUNDS_ADAPT=3 \
#     ./run_n2_stable_HF_orbitals_en_csf_sen0_ref_en_bandit_goodturing_ablation_sample_only_local.sh)
REPLICATES="${REPLICATES:-5}"
SHOTS="${SHOTS:-10000,100000,1000000,10000000}"
NROUNDS_ADAPT="${NROUNDS_ADAPT:-3,9}"
WINDOWS="${WINDOWS:-1,3}"
SKIP_UNFUNDED_VALUES="${SKIP_UNFUNDED_VALUES:-false}"
BETA="${BETA:-0.0}"
SAMPLE_ONLY_ARGS=(--sample-only)

# -- FCIDUMP frames: plain canonical HF orbitals, three N2 stretch distances
# -- must match warmup_n2_stable_HF_orbitals_en_csf_sen0_ref_cache_local.sh (same
# shared cache dir, keyed on molecule fingerprint).
HAM_DIR="hamiltonians/N2_at_different_stretch_distances/10o/minimal_example_no_cheating_orbenes_ensure_local_HF_stability"

# Single seniority target, matching every other N2 en-csf script.
SENIORITY_ARGS=(--max-seniority "6")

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

CACHE_DIR="experiments/N2_sweep/ucsf_cache"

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
# leave freed cores idle -- see the Fe2S2 sibling for the full rationale).
# -----------------------------------------------------------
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
            # -f: experiments/N2_sweep/ is gitignored (regenerable run output, by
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
echo "N2 STABLE-HF-orbital, EN-PER-CSF seniority-0-reference -- EN-bandit Good-Turing ablation (local, sample-only)"
echo "Geometries: n2_1_10 n2_1_50 n2_2_50"
echo "Cores available: $CORES   Cores per method: $CORES_PER_METHOD"
echo "Replicates: $REPLICATES   Shots: $SHOTS"
echo "Adaptive rounds: $NROUNDS_ADAPT   Windows: $WINDOWS   Skip-unfunded: $SKIP_UNFUNDED_VALUES (off only)   Beta (fixed): $BETA"
echo "psi_ref: single lowest-diagonal-energy seniority-0 CSF = the HF/Aufbau determinant (--theta-ref-seniority 0)"
echo "Tasks to run: $(( REPLICATES * 3 )) (geometries x replicates), sequentially"
echo "=========================================="

OVERALL_OK=0

for (( REP=1; REP<=REPLICATES; REP++ )); do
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

        RANDOM_SEED=$(random_seed)

        echo ""
        echo "=========================================="
        echo "Replicate $REP / $REPLICATES -- geometry '$MOL_NAME'   Seed: $RANDOM_SEED"
        echo "Started: $(date)"
        echo "=========================================="

        for METHOD in "${METHODS[@]}"; do

            OUTPUT_DIR="experiments/N2_sweep/stable_HF_orbitals_en_csf_sen0_ref_en_bandit_goodturing_ablation-sample-only/${MOL_NAME}/replicate_${REP}/${METHOD}"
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
                    CELLS_PER_DIST=$(( N_SHOTS * N_ROUNDS * N_WIN * N_SKIP ))
                    N_JOBS_TARGET=10
                    ;;
                en_bandit_loo_goodturing)
                    METHOD_ARGS=(--adaptive-sampling "true" --adaptive-sampling-scorer en_bandit_loo_goodturing
                                 --exploration 0.0 --adaptation 1.0
                                 --adaptive-n-rounds "$NROUNDS_ADAPT"
                                 --en-bandit-window "$WINDOWS" --en-bandit-beta "$BETA"
                                 --en-bandit-skip-unfunded "$SKIP_UNFUNDED_VALUES"
                                 --export-round-history)
                    CELLS_PER_DIST=$(( N_SHOTS * N_ROUNDS * N_WIN * N_SKIP ))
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
            METHOD_LOG="logs/n2_stable_HF_orbitals_en_csf_sen0_ref_en_bandit_goodturing_ablation_${MOL_NAME}_rep${REP}_${METHOD}_local.out"

            echo "[$METHOD] cells/dist=$CELLS_PER_DIST  n_jobs=$N_JOBS x nparal=$NPARAL = $USED / $CORES_PER_METHOD cores (${UTIL}%) -> $METHOD_LOG"

            wait_for_slot

            python3 experiments/parameter_sweep_naive_grid_search.py \
                --molecule-input "$MOLECULE" \
                --csf-active-spaces "[[0,9]]" \
                --lowest-mo-ucsf "0" --highest-mo-ucsf "9" \
                "${SENIORITY_ARGS[@]}" \
                --shots "$SHOTS" \
                --split-spins false --enrich-samples true --avo false \
                --pair-amplitude-source "en-csf" --theta-ref-seniority "0" \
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
            RUNNING_LABELS+=("${MOL_NAME}/rep${REP}/${METHOD}")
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
echo "All replicates/geometries finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
