#!/bin/bash
set -uo pipefail

# ============================================================
# Fe2S2 10o/10e, dmrg_ref orbital-rotated frame (attempt5), full
# parameter sweep -- LOCAL (non-SLURM) version of
# run_fe2s2_dmrg_ref_sweep.sh, for running directly on a
# workstation/laptop instead of submitting to Compute Canada.
#
# MUST run after warmup_fe2s2_dmrg_ref_cache_local.sh has completed
# for both seniority branches (they share one cache dir keyed on
# molecule/active-space/seniority):
#
#   ./warmup_fe2s2_dmrg_ref_cache_local.sh
#   ./run_fe2s2_dmrg_ref_sweep_local.sh
#
# On the cluster, each of the 10 array tasks (5 replicates x 2
# seniority branches) got its own full 192-core node and ran
# concurrently with the others. A laptop/workstation has no such
# parallel-node budget, so here the 10 tasks run SEQUENTIALLY, one
# after another; within each task the 4 methods (uniform baseline +
# adaptive scorers en / en_bandit_loo / en_bandit_block) still run
# as parallel background processes, sharing this machine's cores
# (CORES_PER_METHOD = CORES/4).
#
# Seniority branches (main.py's --seniorities-sets supersedes
# --max-seniority per invocation, so these can't be swept together
# in one call -- see warmup_fe2s2_dmrg_ref_cache_local.sh):
#   all_sectors: --max-seniority "10"                    (full untruncated 0..10 space)
#   explicit:    --seniorities-sets '[[8,10],[6,8,10]]'
#
# RUNTIME WARNING: the default grid below (5 shot values x 2 adaptive
# round counts x 2 bandit windows x 5 replicates x 2 branches x 4
# methods) was sized for a 192-core cluster node over ~12h. On a
# laptop with far fewer cores this will take substantially longer.
# Overrides for a smaller/faster local run (see variables below):
#
#   REPLICATES=1 SHOTS="1000,10000,100000" ./run_fe2s2_dmrg_ref_sweep_local.sh
#
# RESUME: the grid script skips cells already present in each
# method's JSONL; cache lookups skip already-cached
# (molecule, active-space, seniority) keys. Safe to re-run/interrupt.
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

# -- local core count (override with CORES=<n> ./run_fe2s2_dmrg_ref_sweep_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- replicate count and shot grid (override via env vars, e.g. for a quick
# local smoke test: REPLICATES=1 SHOTS="1000,10000" ./run_fe2s2_dmrg_ref_sweep_local.sh) --
REPLICATES="${REPLICATES:-5}"
SHOTS="${SHOTS:-1000,10000,100000,1000000,10000000}"
NROUNDS_ADAPT="${NROUNDS_ADAPT:-3,9, 15}"
WINDOWS="${WINDOWS:-1,3}"
BETAS="${BETAS:-0.0}"

# -- FCIDUMP frame: must match warmup_fe2s2_dmrg_ref_cache_local.sh exactly
# (same shared cache dir, keyed on molecule fingerprint) ---------------------
MOLECULE="hamiltonians/Fe2S2/with_orbital_rotations_dmrg_ref/fe2s2_10e10o_FCIDUMP_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt5_rotated_FCIDUMP"
ORBENE_INPUT="hamiltonians/Fe2S2/with_orbital_rotations_dmrg_ref/fe2s2_10e10o_FCIDUMP_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt5_orbenes.npy"
# See warmup_fe2s2_dmrg_ref_cache_local.sh: this dir's sidecar is named
# "..._orbenes.npy", which doesn't match main.py's auto-discovery convention,
# so point at it explicitly.
ORBENE_ARGS=(--orbene-input "$ORBENE_INPUT")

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

mkdir -p logs

echo "=========================================="
echo "Fe2S2 dmrg_ref-rotated sweep (local)"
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

        PIDS=()

        for METHOD in "${METHODS[@]}"; do

            OUTPUT_DIR="experiments/Fe2S2_sweep/dmrg_ref_rotated/${BRANCH_NAME}/replicate_${REP}/${METHOD}"
            mkdir -p "$OUTPUT_DIR"

            # Per-method cells/distance and n_jobs target -- same cost-model targets
            # as the cluster sweep script (construction- vs scoring-bound rationale
            # doesn't change locally); CELLS_PER_DIST gains the N_SEN factor since
            # seniority is swept within this task.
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
            # CORES_PER_METHOD can be far smaller (e.g. 3 on a 15-core machine),
            # and without this cap N_JOBS stays at its full target regardless --
            # the NPARAL-only throttling below can't compensate for that (NPARAL
            # floors at 1, so N_JOBS alone can still blow past the core budget) --
            # producing real oversubscription (e.g. 40 concurrent main.py
            # processes on 15 cores, observed in practice).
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
            METHOD_LOG="logs/fe2s2_dmrgref_${BRANCH_NAME}_rep${REP}_${METHOD}_local.out"

            echo "[$METHOD] cells/dist=$CELLS_PER_DIST  n_jobs=$N_JOBS x nparal=$NPARAL = $USED / $CORES_PER_METHOD cores (${UTIL}%) -> $METHOD_LOG"

            python3 experiments/parameter_sweep_naive_grid_search.py \
                --molecule-input "$MOLECULE" \
                --csf-active-spaces "[[0,9]]" \
                --lowest-mo-ucsf "0" --highest-mo-ucsf "9" \
                "${SENIORITY_ARGS[@]}" \
                --shots "$SHOTS" \
                --split-spins false --enrich-samples true --avo false \
                --output-dir "$OUTPUT_DIR" \
                --n-jobs "$N_JOBS" --nparal "$NPARAL" \
                --seed "$RANDOM_SEED" \
                --export-allocation \
                --orbene-source "sidecar" \
                --cache-dir "$CACHE_DIR" \
                "${ORBENE_ARGS[@]}" \
                "${METHOD_ARGS[@]+"${METHOD_ARGS[@]}"}" \
                > "$METHOD_LOG" 2>&1 &

            PIDS+=($!)
            echo "[$METHOD] PID $!"
        done

        echo "--- waiting for all methods in replicate $REP / branch '$BRANCH_NAME' ---"
        for i in "${!METHODS[@]}"; do
            METHOD=${METHODS[$i]}
            PID=${PIDS[$i]}
            wait "$PID"
            CODE=$?
            echo "[$METHOD] PID $PID -> exit $CODE"
            (( CODE != 0 )) && OVERALL_OK=$CODE
        done

    done
done

echo "=========================================="
echo "All replicates/branches finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
