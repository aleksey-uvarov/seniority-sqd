#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=0-12:00:00
#SBATCH --account=def-izmaylov
#SBATCH --array=1-10
#SBATCH --job-name=fe2s2_dmrgref_sweep%a
#SBATCH --output=logs/fe2s2_dmrgref_sweep%a_%j.out

# ============================================================
# Fe2S2 10o/10e, dmrg_ref orbital-rotated frame (attempt5), full
# parameter sweep. MUST run after warmup_fe2s2_dmrg_ref_cache.sh has
# completed for both seniority branches -- submit as:
#
#   WID=$(sbatch --parsable warmup_fe2s2_dmrg_ref_cache.sh)
#   sbatch --dependency=afterok:$WID run_fe2s2_dmrg_ref_sweep.sh
#
# Single new FCIDUMP frame (hamiltonians/Fe2S2/
# with_orbital_rotations_dmrg_ref/..._attempt5_rotated_FCIDUMP) --
# NOT one of the two frames (unrotated / with_orbital_rotations
# attempt4) already swept by run_fe2s2_sweep.sh, so there is no frame
# dimension here, only replicate x seniority-branch.
#
# --array=1-10 = 5 replicates x 2 seniority-branches.
# Task -> (replicate, branch) decode below MUST use the same branch
# index mapping as warmup_fe2s2_dmrg_ref_cache.sh, since they share
# one cache dir keyed on (molecule, active space, seniority target).
#
# Seniority branches (see warmup_fe2s2_dmrg_ref_cache.sh for why
# these are split -- main.py's --seniorities-sets supersedes
# --max-seniority per invocation, so "all sectors" and explicit sets
# can't be swept in one call):
#   all_sectors: --max-seniority "10"                    (full untruncated 0..10 space)
#   explicit:    --seniorities-sets '[[8,10],[6,8,10]]'
#
# Within each task, all 4 methods (uniform baseline + the 3 adaptive
# scorers en / en_bandit_loo / en_bandit_block) run as parallel
# background processes on one 192-core node (CORES_PER_METHOD =
# 192/4 = 48), same pattern as run_fe2s2_sweep.sh and the N2
# run_parameter_sweep_..._fewer_nodes.sh script. CELLS_PER_DIST below
# folds in an extra N_SEN factor (1 for all_sectors, 2 for explicit)
# on top of the shots/rounds/window/beta product.
#
# WALLTIME CAVEAT: --time=0-12:00:00 below is copied from
# run_fe2s2_sweep.sh's explicit-branch budget (N_SEN=2, same as here)
# as a starting point, not a measured number for this frame -- watch
# the first real task and adjust. The all_sectors branch (N_SEN=1) is
# cheaper per task than explicit (N_SEN=2).
#
# RESUME: grid script skips cells already in each method's JSONL;
# cache lookups skip already-cached (molecule, active-space,
# seniority) keys. Safe to resubmit.
# ============================================================

N_COMBOS=2   # 2 seniority branches (no frame dimension -- single frame here)
TASK=$SLURM_ARRAY_TASK_ID
REP=$(( (TASK - 1) / N_COMBOS + 1 ))
BRANCH_IDX=$(( (TASK - 1) % N_COMBOS ))

echo "=========================================="
echo "Task $TASK -> replicate $REP, branch_idx=$BRANCH_IDX"
echo "Job ID: $SLURM_JOB_ID   Node: $(hostname)   Started: $(date)"
echo "=========================================="

module load StdEnv/2023 python/3.11 scipy-stack
cd $SCRATCH/seniority-sqd
source venv/bin/activate
pip install scienceplots --quiet

python -c "import pyscf, pyci, openfermion, joblib, tqdm; print('Packages OK')" || {
    echo "ERROR: venv not set up properly"; exit 1
}

# -- FCIDUMP frame: must match warmup_fe2s2_dmrg_ref_cache.sh exactly (same
# shared cache dir, keyed on molecule fingerprint) ---------------------------
MOLECULE="hamiltonians/Fe2S2/with_orbital_rotations_dmrg_ref/fe2s2_10e10o_FCIDUMP_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt5_rotated_FCIDUMP"
ORBENE_INPUT="hamiltonians/Fe2S2/with_orbital_rotations_dmrg_ref/fe2s2_10e10o_FCIDUMP_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt5_orbenes.npy"
# See warmup_fe2s2_dmrg_ref_cache.sh: this dir's sidecar is named
# "..._orbenes.npy", which doesn't match main.py's auto-discovery convention,
# so point at it explicitly.
ORBENE_ARGS=(--orbene-input "$ORBENE_INPUT")

case "$BRANCH_IDX" in
    0) BRANCH_NAME="all_sectors"
       SENIORITY_ARGS=(--max-seniority "10")
       N_SEN=1
       ;;
    1) BRANCH_NAME="explicit"
       SENIORITY_ARGS=(--seniorities-sets '[[8,10],[6,8,10]]')
       N_SEN=2
       ;;
    *) echo "ERROR: bad branch_idx $BRANCH_IDX"; exit 1 ;;
esac

export PYTHONHASHSEED=$REP
# 32-bit random seed from the OS CSPRNG -- a fresh, genuinely random draw per
# replicate/task, not a predictable 1000+REP offset. Safe to re-roll on every
# invocation (including resubmits): parameter_sweep_naive_grid_search.py's
# config_to_key deliberately excludes 'seed' from the resume/dedup key, so
# already-completed cells stay recognized as done regardless of what seed a
# later invocation asks for -- only genuinely new cells pick up the fresh seed.
RANDOM_SEED=$(od -An -N4 -tu4 < /dev/urandom | tr -d ' ')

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
export JOBLIB_MULTIPROCESSING_MAX_MEMORY='16G'  # per method; 4 x 16 G = 64 G total
export OMP_PROC_BIND=close
export OMP_PLACES=cores

CACHE_DIR="experiments/Fe2S2_sweep/ucsf_cache"

# -- shared grid parameters (same as the other Fe2S2/N2 sweeps) -------------
SHOTS="1000,10000,100000,1000000,10000000"
NROUNDS_ADAPT="3,27"
WINDOWS="1,3"
BETAS="0.0"

ncsv() { local IFS=','; set -- $1; echo $#; }
N_SHOTS=$(ncsv "$SHOTS"); N_ROUNDS=$(ncsv "$NROUNDS_ADAPT")
N_WIN=$(ncsv "$WINDOWS");  N_BETA=$(ncsv "$BETAS")

METHODS=(uniform en en_bandit_loo en_bandit_block)
N_METHODS=${#METHODS[@]}
CORES=$SLURM_CPUS_PER_TASK
CORES_PER_METHOD=$(( CORES / N_METHODS ))   # 192 / 4 = 48

mkdir -p logs

echo "Molecule: dmrg_ref_rotated ($MOLECULE)"
echo "Branch:   $BRANCH_NAME (${SENIORITY_ARGS[@]})  N_SEN=$N_SEN"
echo "Replicate: $REP   Seed: $RANDOM_SEED"
echo "Total cores: $CORES   Cores per method: $CORES_PER_METHOD"
echo "--- threading env ---"
env | grep -E 'NUM_THREADS|OMP_|PYCI' | sort
echo "---------------------"

# -- launch all 4 methods as parallel background processes -------------------
PIDS=()

for METHOD in "${METHODS[@]}"; do

    OUTPUT_DIR="experiments/Fe2S2_sweep/dmrg_ref_rotated/${BRANCH_NAME}/replicate_${REP}/${METHOD}"
    mkdir -p "$OUTPUT_DIR"

    # Per-method cells/distance and n_jobs target -- same cost-model targets
    # as run_fe2s2_sweep.sh / the N2 fewer_nodes script (construction- vs
    # scoring-bound rationale doesn't change with the seniority axis);
    # CELLS_PER_DIST gains the N_SEN factor since seniority is swept within
    # this task.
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
    # Cap to the core budget -- harmless here since CORES_PER_METHOD (48 on a
    # 192-core node) always exceeds every N_JOBS_TARGET (max 32), but the
    # NPARAL-only throttling below can't compensate if that ever isn't true
    # (NPARAL floors at 1, so N_JOBS alone can still exceed the budget) --
    # see run_fe2s2_dmrg_ref_sweep_local.sh, where this exact gap caused real
    # oversubscription (40 concurrent main.py processes on 15 local cores).
    (( N_JOBS > CORES_PER_METHOD )) && N_JOBS=$CORES_PER_METHOD
    (( N_JOBS < 1 )) && N_JOBS=1
    NPARAL=$(( CORES_PER_METHOD / N_JOBS ))
    (( NPARAL < 1 )) && NPARAL=1

    # Escape hatch: FORCE_NPARAL reverts to max config-level parallelism
    # (nparal=1, n_jobs=min(budget,cells)) -- see N2 script CAVEAT re the
    # block scorer's serial per-round diagonalizations.
    if [[ -n "$FORCE_NPARAL" ]]; then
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
    METHOD_LOG="logs/fe2s2_dmrgref_${BRANCH_NAME}_rep${REP}_${METHOD}_${SLURM_JOB_ID}.out"

    echo "[$METHOD] cells/dist=$CELLS_PER_DIST  n_jobs=$N_JOBS x nparal=$NPARAL = $USED / $CORES_PER_METHOD cores (${UTIL}%) -> $METHOD_LOG"

    python experiments/parameter_sweep_naive_grid_search.py \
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
    echo "[$METHOD] PID ${PIDS[-1]}"
done

# -- wait for all background methods; report per-method exit codes -----------
echo "--- waiting for all methods ---"
ALL_OK=0
for i in "${!METHODS[@]}"; do
    METHOD=${METHODS[$i]}
    PID=${PIDS[$i]}
    wait "$PID"
    CODE=$?
    echo "[$METHOD] PID $PID -> exit $CODE"
    (( CODE != 0 )) && ALL_OK=$CODE
done

echo "=========================================="
echo "Task $TASK (branch '$BRANCH_NAME', replicate $REP) finished -- overall exit $ALL_OK -- $(date)"
echo "=========================================="
exit $ALL_OK
