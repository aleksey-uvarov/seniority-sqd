#!/bin/bash
set -uo pipefail

# ============================================================
# Fe2S2 10o/10e, native CASSCF orbital frame (no orbital rotation),
# EN pair-amplitude-source A/B condition -- sample-only parameter sweep,
# LOCAL (non-SLURM) script. Sibling of
# run_fe2s2_CASSCF_orbitals_broken_orbenes_sample_only_local.sh (the BROKEN
# orbene condition): same molecule, same cache dir, same seniority
# branches/grid/method structure -- the only difference is
# --pair-amplitude-source "en" (plus --orbene-source "diag_h1"; see
# warmup_fe2s2_CASSCF_orbitals_en_pair_source_cache_local.sh for why). Like
# that sibling script, this passes --sample-only, so main.py exits after
# CSF/UCSF generation+sampling for every grid cell, never running the
# expensive exact-diagonalization loop -- this produces samples/allocations
# only, no exact energies.
#
# Hamiltonian: hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827 --
# the native CASSCF-order FCIDUMP, same file the ROHF(S=5)/broken-orbene
# conditions use. pair_amplitude_source="en" replaces the orbital-energy-
# denominator MP2 pair-amplitude estimate with the exact Epstein-Nesbet
# estimate relative to the closed-shell Aufbau determinant (see
# prepare_en_amplitudes_actmo / build_closed_shell_onvec in utilcsf.py) --
# this changes which paired-double-excitation UCSFs get built and how they
# get sampled relative to every other condition in this family, so it needs
# its own fresh sample-only sweep (samples from the MP2/broken-orbene
# conditions are NOT interchangeable with this one).
#
# NOTE ON NAMING COLLISION: "en" appears here in two unrelated senses --
# this script's own axis, --pair-amplitude-source "en" (a CSF/UCSF pair-
# amplitude physics model), and METHODS below, which sweeps
# --adaptive-sampling-scorer en (an unrelated post-hoc shot-reallocation
# scorer) alongside en_bandit_loo/en_bandit_block/uniform. Both are active
# in this script at once and are orthogonal knobs that happen to share a
# name -- see warmup_fe2s2_CASSCF_orbitals_en_pair_source_cache_local.sh.
#
# MUST run after warmup_fe2s2_CASSCF_orbitals_en_pair_source_cache_local.sh
# has completed for both seniority branches (they share one cache dir keyed
# on molecule/active-space/seniority for CSFs, and additionally on
# pair_amplitude_source for UCSFs -- see csf_ucsf_cache.py):
#
#   ./warmup_fe2s2_CASSCF_orbitals_en_pair_source_cache_local.sh
#   ./run_fe2s2_CASSCF_orbitals_en_pair_source_sample_only_local.sh
#
# 10 tasks (5 replicates x 2 seniority branches), each with 4 methods
# (uniform baseline + adaptive scorers en / en_bandit_loo / en_bandit_block),
# are dispatched via a rolling pipeline (see SCHEDULING below), not a strict
# per-task wait -- at most 4 method-jobs run concurrently at any moment,
# each sized to CORES_PER_METHOD = CORES/4, but which task/method occupies a
# given slot can cross task boundaries once a task's methods finish unevenly.
#
# Seniority branches (main.py's --seniorities-sets supersedes
# --max-seniority per invocation, so these can't be swept together
# in one call):
#   all_sectors: --max-seniority "10"                    (full untruncated 0..10 space)
#   explicit:    --seniorities-sets '[[8,10],[6,8,10]]'
#
# Grid (per request): only window size 1 and adaptive rounds 3,9 --
# matches run_fe2s2_CASSF_orbitals_cache_local.sh. Overrides for a
# smaller/faster local run (see variables below):
#
#   REPLICATES=1 SHOTS="1000,10000,100000" ./run_fe2s2_CASSCF_orbitals_en_pair_source_sample_only_local.sh
#
# RESUME: the grid script skips cells already present in each
# method's JSONL; cache lookups skip already-cached
# (molecule, active-space, seniority[, pair_amplitude_source]) keys. Safe to
# re-run/interrupt.
#
# SCHEDULING: unlike a plain "dispatch 4 methods, wait for all 4, move to
# next task" loop, this uses a rolling dispatcher (MAX_CONCURRENT method-jobs
# in flight at once, globally, not per-task). Grid cells vary hugely in cost
# (10000 vs 10000000 shots), so within one task the queue thins unevenly and
# some of the 4 methods finish long before others -- a strict per-task wait
# leaves those freed cores idle until the slowest method's last cell drains.
# The rolling dispatcher instead immediately backfills a freed slot with the
# next task's next method, so cores stay busy across task boundaries too.
# MAX_CONCURRENT stays at N_METHODS (4) to keep worst-case core demand the
# same as the old fixed 4-way split (CORES_PER_METHOD per concurrent job).
# Uses polling (kill -0 + sleep), not `wait -n`, since macOS's system bash is
# 3.2 and `wait -n` needs bash >=4.3.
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

# -- local core count (override with CORES=<n> ./run_fe2s2_CASSCF_orbitals_en_pair_source_sample_only_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- replicate count and shot grid (override via env vars, e.g. for a quick
# local smoke test: REPLICATES=1 SHOTS="1000,10000" ./run_fe2s2_CASSCF_orbitals_en_pair_source_sample_only_local.sh) --
REPLICATES="${REPLICATES:-5}"
SHOTS="${SHOTS:-10000,100000,1000000,10000000}"
NROUNDS_ADAPT="${NROUNDS_ADAPT:-3,9}"
WINDOWS="${WINDOWS:-1}"
BETAS="${BETAS:-0.0}"
SAMPLE_ONLY_ARGS=(--sample-only)

# -- FCIDUMP frame: must match warmup_fe2s2_CASSCF_orbitals_en_pair_source_cache_local.sh
# exactly (same shared cache dir, keyed on molecule fingerprint) -- native
# CASSCF orbitals, EN pair-amplitude-source. No --orbene-input: "en" never
# reads orbene; --orbene-source "diag_h1" just avoids paying for the
# expensive Path-2 proxy for a value that gets discarded.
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
N_WIN=$(ncsv "$WINDOWS");  N_BETA=$(ncsv "$BETAS")

METHODS=(uniform en en_bandit_loo en_bandit_block)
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
# once, globally (see SCHEDULING note above) -------------------------------
MAX_CONCURRENT=$N_METHODS
RUNNING_PIDS=()
RUNNING_LABELS=()

# Reap any jobs that have finished (non-blocking): report their exit code
# and drop them from the running set, freeing a dispatcher slot.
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

# Block (polling) until fewer than MAX_CONCURRENT jobs are in flight.
wait_for_slot() {
    while (( ${#RUNNING_PIDS[@]} >= MAX_CONCURRENT )); do
        sleep 5
        reap_finished
    done
}

mkdir -p logs

echo "=========================================="
echo "Fe2S2 CASSCF-orbital, EN pair-amplitude-source sweep (local)"
echo "Molecule: $MOLECULE"
echo "Cores available: $CORES   Cores per method: $CORES_PER_METHOD"
echo "Replicates: $REPLICATES   Shots: $SHOTS"
echo "Adaptive rounds: $NROUNDS_ADAPT   Windows: $WINDOWS   Betas: $BETAS"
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
               SENIORITY_ARGS=(--seniorities-sets '[[8,10],[6,8,10]]')
               N_SEN=2
               ;;
        esac

        RANDOM_SEED=$(random_seed)

        echo ""
        echo "=========================================="
        echo "Replicate $REP / $REPLICATES -- branch '$BRANCH_NAME'   Seed: $RANDOM_SEED"
        echo "Started: $(date)"
        echo "=========================================="

        for METHOD in "${METHODS[@]}"; do

            OUTPUT_DIR="experiments/Fe2S2_sweep/casscf_orbitals_en_pair_source_sample-only/${BRANCH_NAME}/replicate_${REP}/${METHOD}"
            mkdir -p "$OUTPUT_DIR"

            # Per-method cells/distance and n_jobs target -- same cost-model targets
            # as the ROHF5/broken-orbene sweep scripts (construction- vs scoring-bound
            # rationale doesn't change locally); CELLS_PER_DIST gains the N_SEN factor
            # since seniority is swept within this task.
            case "$METHOD" in
                uniform)
                    METHOD_ARGS=()
                    CELLS_PER_DIST=$(( N_SHOTS * N_SEN ))
                    N_JOBS_TARGET=5
                    ;;
                en)
                    # --adaptive-sampling is type=str (comma-separated true/false), not a
                    # store_true flag -- must pass an explicit value or argparse treats the
                    # next token (--adaptive-sampling-scorer) as its missing argument and
                    # exits 2. --export-round-history requires --adaptive-sampling true
                    # (main.py raises otherwise), so it's only added on the adaptive
                    # methods here, never on uniform.
                    METHOD_ARGS=(--adaptive-sampling "true" --adaptive-sampling-scorer en
                                 --exploration 0.0 --adaptation 1.0
                                 --adaptive-n-rounds "$NROUNDS_ADAPT"
                                 --export-round-history)
                    CELLS_PER_DIST=$(( N_SHOTS * N_ROUNDS * N_SEN ))
                    N_JOBS_TARGET=10
                    ;;
                en_bandit_loo)
                    METHOD_ARGS=(--adaptive-sampling "true" --adaptive-sampling-scorer en_bandit_loo
                                 --exploration 0.0 --adaptation 1.0
                                 --adaptive-n-rounds "$NROUNDS_ADAPT"
                                 --en-bandit-window "$WINDOWS" --en-bandit-beta "$BETAS"
                                 --export-round-history)
                    CELLS_PER_DIST=$(( N_SHOTS * N_ROUNDS * N_WIN * N_BETA * N_SEN ))
                    N_JOBS_TARGET=10
                    ;;
                en_bandit_block)
                    METHOD_ARGS=(--adaptive-sampling "true" --adaptive-sampling-scorer en_bandit_block
                                 --exploration 0.0 --adaptation 1.0
                                 --adaptive-n-rounds "$NROUNDS_ADAPT"
                                 --en-bandit-window "$WINDOWS" --en-bandit-beta "$BETAS"
                                 --export-round-history)
                    CELLS_PER_DIST=$(( N_SHOTS * N_ROUNDS * N_WIN * N_BETA * N_SEN ))
                    N_JOBS_TARGET=32
                    ;;
                *) echo "ERROR: unknown method '$METHOD'"; exit 1 ;;
            esac

            N_JOBS=$(( N_JOBS_TARGET < CELLS_PER_DIST ? N_JOBS_TARGET : CELLS_PER_DIST ))
            # Cap to the actual local core budget -- N_JOBS_TARGET (5/10/10/32) was
            # sized for the 192-core cluster node, where CORES_PER_METHOD (48)
            # comfortably exceeds every target so this never binds. On a laptop
            # CORES_PER_METHOD can be far smaller, and without this cap N_JOBS stays
            # at its full target regardless -- the NPARAL-only throttling below
            # can't compensate for that (NPARAL floors at 1, so N_JOBS alone can
            # still blow past the core budget) -- producing real oversubscription.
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
            METHOD_LOG="logs/fe2s2_casscf_orbitals_en_pair_source_${BRANCH_NAME}_rep${REP}_${METHOD}_local.out"

            echo "[$METHOD] cells/dist=$CELLS_PER_DIST  n_jobs=$N_JOBS x nparal=$NPARAL = $USED / $CORES_PER_METHOD cores (${UTIL}%) -> $METHOD_LOG"

            wait_for_slot

            python3 experiments/parameter_sweep_naive_grid_search.py \
                --molecule-input "$MOLECULE" \
                --csf-active-spaces "[[0,9]]" \
                --lowest-mo-ucsf "0" --highest-mo-ucsf "9" \
                "${SENIORITY_ARGS[@]}" \
                --shots "$SHOTS" \
                --split-spins false --enrich-samples true --avo false \
                --pair-amplitude-source "en" \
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
