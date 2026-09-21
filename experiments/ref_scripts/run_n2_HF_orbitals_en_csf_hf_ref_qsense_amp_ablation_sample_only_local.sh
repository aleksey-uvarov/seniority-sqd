#!/bin/bash
set -uo pipefail

# ============================================================
# N2 10o/10e, plain canonical-HF orbital frame, three stretch-distance
# geometries (1.10, 1.50, 2.50 A), EN-PER-CSF pair-amplitude-source with a
# LITERAL-HF psi_ref -- QSENSE-AMPLITUDE-ACCESS ablation for the "en"
# scorer, LOCAL (non-SLURM), sample-only.
#
# Sibling of run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_qsense_amp_ablation_sample_only_local.sh:
# same idea (uniform baseline + "en" scorer swept over
# --explicit-access-to-qsense-amplitudes true,false in one invocation), but
# for N2's three geometries instead of Fe2S2's two seniority branches, and
# --theta-ref-hf "true" instead of the default diagonalized-seniority-sector
# psi_ref -- see warmup_n2_HF_orbitals_en_csf_hf_ref_cache_local.sh for what
# that changes and why it's a meaningfully different reference here (this
# FCIDUMP frame is plain canonical HF orbitals, unrotated, so "the HF
# determinant" is well-defined and literal -- unlike Fe2S2's CASSCF frame).
#
# MUST run after warmup_n2_HF_orbitals_en_csf_hf_ref_cache_local.sh has
# completed for all three geometries (shared UCSF cache, keyed on molecule
# fingerprint/active-space/seniority/pair_amplitude_source/theta_ref_seniority
# -- "hf" here, not an int):
#
#   ./warmup_n2_HF_orbitals_en_csf_hf_ref_cache_local.sh
#   ./run_n2_HF_orbitals_en_csf_hf_ref_qsense_amp_ablation_sample_only_local.sh
#
# WHAT THE FLAG DOES (--explicit-access-to-qsense-amplitudes): True (default)
# weights each unseen determinant's EN correction by its true sampling
# probability when scoring shots for reallocation; False treats every unseen
# determinant equally (an ablation of how much the scorer's advantage comes
# from having that probability, as opposed to the EN correction itself). See
# make_en_scorer's docstring (utils_sample_reallocation_optimized.py). Only
# the "en" scorer is affected -- "uniform" carries no such flag, hence only
# two methods below (mirrors the Fe2S2 sibling: no en_bandit_loo/
# en_bandit_block here either).
#
# CACHE REUSE: --explicit-access-to-qsense-amplitudes is not part of the
# CSF/UCSF cache key (it only changes how the "en" scorer *weights* shots
# post-sampling, not what gets generated), so both values of the ablation
# reuse the SAME warmed-up experiments/N2_sweep/ucsf_cache entries -- no
# separate warm-up per value.
#
# RESUME: --explicit-access-to-qsense-amplitudes is folded into main.py's
# exported round_history/shot_allocation filenames (a "_noqsenseamp" infix
# when false), so both values coexist safely in one output dir. Safe to
# re-run/interrupt.
#
# NOTE: uses MOL_IDX + a case statement (not bash associative arrays)
# because macOS's default /bin/bash is 3.2, which predates `declare -A`.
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

# -- local core count (override with CORES=<n> ./run_n2_HF_orbitals_en_csf_hf_ref_qsense_amp_ablation_sample_only_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- same grid shape as the Fe2S2 qsense-ablation sibling (override via env
# vars, e.g. a quick smoke test:
#   REPLICATES=1 SHOTS="1000,10000" ./run_n2_HF_orbitals_en_csf_hf_ref_qsense_amp_ablation_sample_only_local.sh)
REPLICATES="${REPLICATES:-5}"
SHOTS="${SHOTS:-10000,100000,1000000,10000000}"
NROUNDS_ADAPT="${NROUNDS_ADAPT:-3,9}"
QSENSE_VALUES="${QSENSE_VALUES:-true,false}"
SAMPLE_ONLY_ARGS=(--sample-only)

# -- FCIDUMP frames: plain canonical HF orbitals, three N2 stretch distances
# -- must match warmup_n2_HF_orbitals_en_csf_hf_ref_cache_local.sh (same
# shared cache dir, keyed on molecule fingerprint).
HAM_DIR="hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes"

# Single seniority target, matching the warm-up.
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
N_SHOTS=$(ncsv "$SHOTS"); N_ROUNDS=$(ncsv "$NROUNDS_ADAPT"); N_QSENSE=$(ncsv "$QSENSE_VALUES")

METHODS=(uniform en)
N_METHODS=${#METHODS[@]}
CORES_PER_METHOD=$(( CORES / N_METHODS ))
(( CORES_PER_METHOD < 1 )) && CORES_PER_METHOD=1

# 32-bit random seed from the OS CSPRNG -- fresh per replicate. Safe to
# re-roll on every invocation (including resumes): config_to_key excludes
# 'seed' from the resume/dedup key.
random_seed() { od -An -N4 -tu4 < /dev/urandom | tr -d ' '; }

# -- rolling dispatcher: at most MAX_CONCURRENT method-jobs in flight at
# once, globally (cells vary hugely in cost, so a strict per-task wait would
# leave freed cores idle -- see the Fe2S2 qsense-ablation script for the
# full rationale). -----------------------------------------------------------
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
echo "N2 HF-orbital, EN-PER-CSF literal-HF-reference -- qsense-amplitude-access ablation (local, sample-only)"
echo "Geometries: n2_1_10 n2_1_50 n2_2_50"
echo "Cores available: $CORES   Cores per method: $CORES_PER_METHOD"
echo "Replicates: $REPLICATES   Shots: $SHOTS"
echo "Adaptive rounds: $NROUNDS_ADAPT   explicit-access-to-qsense-amplitudes: $QSENSE_VALUES"
echo "psi_ref: literal HF/Aufbau determinant (seniority 0, --theta-ref-hf)"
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

            OUTPUT_DIR="experiments/N2_sweep/HF_orbitals_en_csf_hf_ref_qsense_amp_ablation_sample-only/${MOL_NAME}/replicate_${REP}/${METHOD}"
            mkdir -p "$OUTPUT_DIR"

            case "$METHOD" in
                uniform)
                    METHOD_ARGS=()
                    CELLS_PER_DIST=$N_SHOTS
                    N_JOBS_TARGET=5
                    ;;
                en)
                    # --export-round-history requires --adaptive-sampling true, so it's
                    # only added here, never on uniform.
                    METHOD_ARGS=(--adaptive-sampling "true" --adaptive-sampling-scorer en
                                 --exploration 0.0 --adaptation 1.0
                                 --adaptive-n-rounds "$NROUNDS_ADAPT"
                                 --explicit-access-to-qsense-amplitudes "$QSENSE_VALUES"
                                 --export-round-history)
                    CELLS_PER_DIST=$(( N_SHOTS * N_ROUNDS * N_QSENSE ))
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
            METHOD_LOG="logs/n2_HF_orbitals_en_csf_hf_ref_qsense_amp_ablation_${MOL_NAME}_rep${REP}_${METHOD}_local.out"

            echo "[$METHOD] cells/dist=$CELLS_PER_DIST  n_jobs=$N_JOBS x nparal=$NPARAL = $USED / $CORES_PER_METHOD cores (${UTIL}%) -> $METHOD_LOG"

            wait_for_slot

            python3 experiments/parameter_sweep_naive_grid_search.py \
                --molecule-input "$MOLECULE" \
                --csf-active-spaces "[[0,9]]" \
                --lowest-mo-ucsf "0" --highest-mo-ucsf "9" \
                "${SENIORITY_ARGS[@]}" \
                --shots "$SHOTS" \
                --split-spins false --enrich-samples true --avo false \
                --pair-amplitude-source "en-csf" --theta-ref-hf "true" \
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
