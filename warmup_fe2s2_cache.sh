#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=0-01:00:00
#SBATCH --account=def-izmaylov
#SBATCH --array=1-4
#SBATCH --job-name=fe2s2_cache_warmup%a
#SBATCH --output=logs/fe2s2_cache_warmup%a_%j.out

# ============================================================
# Fe2S2 10o/10e cache warm-up. Run this ONCE, to completion,
# BEFORE submitting run_fe2s2_sweep.sh -- e.g.:
#
#   WID=$(sbatch --parsable warmup_fe2s2_cache.sh)
#   sbatch --dependency=afterok:$WID run_fe2s2_sweep.sh
#
# WHY A SEPARATE JOB: the on-disk CSF/UCSF cache
# (csf_ucsf_cache.py) is keyed only on (molecule, active space,
# seniority target) -- never on shots/seed/method/replicate -- so
# it is fully shared across the entire downstream sweep (2 frames
# x 2 seniority-branches x 5 replicates x 4 methods). A cache MISS
# is safe under concurrent writers (save_entries no-ops if the
# entry already exists, via atomic os.rename) but wastes compute:
# every worker that hits a cold key redundantly recomputes it
# before losing the race. Priming every key exactly once here,
# before any sweep worker starts, avoids that entirely.
#
# --array=1-4 = 2 FCIDUMP frames (unrotated, rotated) x 2 seniority
# grid-branches (contiguous "up to N" vs explicit non-contiguous
# sets -- main.py's --seniorities-sets supersedes --max-seniority
# per invocation, so these can't be swept together in one call).
#
# Each task uses --sample-only (main.py exits right after CSF/UCSF
# generation+caching, before the expensive diagonalization loop --
# main.py:1265-1268) with the smallest --shots value, so this is
# cheap: it is priming the cache, not producing usable results.
# ============================================================

TASK=$SLURM_ARRAY_TASK_ID
FRAME_IDX=$(( (TASK - 1) / 2 ))
BRANCH_IDX=$(( (TASK - 1) % 2 ))

echo "=========================================="
echo "Warmup task $TASK -> frame_idx=$FRAME_IDX branch_idx=$BRANCH_IDX"
echo "Job ID: $SLURM_JOB_ID   Node: $(hostname)   Started: $(date)"
echo "=========================================="

module load StdEnv/2023 python/3.11 scipy-stack
cd $SCRATCH/seniority-sqd
source venv/bin/activate
pip install scienceplots --quiet

python -c "import pyscf, pyci, openfermion, joblib, tqdm; print('Packages OK')" || {
    echo "ERROR: venv not set up properly"; exit 1
}

# -- FCIDUMP frames: fill in with cluster-specific paths ---------------------
# Each needs an orbital-energy sidecar for --orbene-source sidecar, named
# "<FCIDUMP path>_mo_energy.npy" (or a symlink to it) -- see the convention
# in hamiltonians/Fe2S2/with_orbital_rotations/.
UNROTATED_FCIDUMP="PATH/TO/UNROTATED_FE2S2_FCIDUMP"   # TODO: fill in
ROTATED_FCIDUMP="PATH/TO/ROTATED_FE2S2_FCIDUMP"       # TODO: fill in

case "$FRAME_IDX" in
    0) MOLECULE="$UNROTATED_FCIDUMP"; FRAME_NAME="unrotated" ;;
    1) MOLECULE="$ROTATED_FCIDUMP";   FRAME_NAME="rotated" ;;
    *) echo "ERROR: bad frame_idx $FRAME_IDX"; exit 1 ;;
esac

# -- seniority branch: contiguous (--max-seniority) vs explicit sets ---------
# N_SEN = number of distinct seniority cache keys in this branch = number of
# warmup cells to generate (each is one CSF/UCSF cache entry).
case "$BRANCH_IDX" in
    0) BRANCH_NAME="contiguous"
       SENIORITY_ARGS=(--max-seniority "2,4,6,8,10")
       N_SEN=5
       ;;
    1) BRANCH_NAME="explicit"
       SENIORITY_ARGS=(--seniorities-sets '[[10,8],[10,8,6]]')
       N_SEN=2
       ;;
    *) echo "ERROR: bad branch_idx $BRANCH_IDX"; exit 1 ;;
esac

# -- thread pins: BLAS=1, NumPy=1, PyCI build pool=1 (same rationale as the
# N2 sweep scripts -- PYCI_NUM_THREADS is not OMP-governed and defaults to
# all cores per diagonalize_fn call if left unset) --------------------------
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
OUTPUT_DIR="experiments/Fe2S2_sweep/_cache_warmup/${FRAME_NAME}_${BRANCH_NAME}"
mkdir -p "$CACHE_DIR" "$OUTPUT_DIR" logs

CORES=$SLURM_CPUS_PER_TASK
N_JOBS=$N_SEN
NPARAL=$(( CORES / N_JOBS ))
(( NPARAL < 1 )) && NPARAL=1

echo "Frame:    $FRAME_NAME ($MOLECULE)"
echo "Branch:   $BRANCH_NAME (${SENIORITY_ARGS[@]})"
echo "N_SEN:    $N_SEN   n_jobs=$N_JOBS x nparal=$NPARAL"
echo "Cache:    $CACHE_DIR"
echo "--- threading env ---"; env | grep -E 'NUM_THREADS|OMP_|PYCI' | sort; echo "---------------------"

python experiments/parameter_sweep_naive_grid_search.py \
    --molecule-input "$MOLECULE" \
    --csf-active-spaces "[[0,9]]" \
    --lowest-mo-ucsf "0" --highest-mo-ucsf "9" \
    "${SENIORITY_ARGS[@]}" \
    --shots "1000" \
    --sample-only \
    --split-spins false --enrich-samples true --avo false \
    --output-dir "$OUTPUT_DIR" \
    --n-jobs "$N_JOBS" --nparal "$NPARAL" \
    --seed "42" \
    --orbene-source "sidecar" \
    --cache-dir "$CACHE_DIR"

EXIT_CODE=$?
echo "=========================================="
echo "Warmup task $TASK (frame '$FRAME_NAME', branch '$BRANCH_NAME') finished -- exit $EXIT_CODE -- $(date)"
echo "=========================================="
exit $EXIT_CODE
