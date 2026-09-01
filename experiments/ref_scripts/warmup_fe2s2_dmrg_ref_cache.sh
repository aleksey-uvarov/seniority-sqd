#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=0-01:00:00
#SBATCH --account=def-izmaylov
#SBATCH --array=1-2
#SBATCH --job-name=fe2s2_dmrgref_cache_warmup%a
#SBATCH --output=logs/fe2s2_dmrgref_cache_warmup%a_%j.out

# ============================================================
# Fe2S2 10o/10e, dmrg_ref orbital-rotated frame (attempt5),
# cache warm-up. Run this ONCE, to completion, BEFORE submitting
# run_fe2s2_dmrg_ref_sweep.sh -- e.g.:
#
#   WID=$(sbatch --parsable warmup_fe2s2_dmrg_ref_cache.sh)
#   sbatch --dependency=afterok:$WID run_fe2s2_dmrg_ref_sweep.sh
#
# WHY A SEPARATE JOB: same rationale as warmup_fe2s2_cache.sh -- the
# on-disk CSF/UCSF cache (csf_ucsf_cache.py) is keyed only on
# (molecule, active space, seniority target), never on
# shots/seed/method/replicate, so it is fully shared across the
# downstream sweep (2 seniority branches x 5 replicates x 4 methods).
# Priming every key once here avoids redundant concurrent recompute.
#
# This is a single, new FCIDUMP frame (hamiltonians/Fe2S2/
# with_orbital_rotations_dmrg_ref/..._attempt5_rotated_FCIDUMP,
# DMRG-bd100-referenced orbital rotation), NOT one of the two frames
# (unrotated / with_orbital_rotations attempt4) already handled by
# warmup_fe2s2_cache.sh -- so there is no frame dimension here.
#
# --array=1-2 = 2 seniority branches:
#   all_sectors: --max-seniority "10"            (full 0..10 space, untruncated)
#   explicit:    --seniorities-sets '[[8,10],[6,8,10]]'
# (main.py's --seniorities-sets supersedes --max-seniority per
# invocation, so these can't be swept together in one call.)
#
# Shares the SAME on-disk cache dir as the other two frames
# (experiments/Fe2S2_sweep/ucsf_cache) -- the cache key includes a
# content-hash molecule fingerprint (cache_file_fingerprint in
# main.py), so different FCIDUMP frames never collide; reusing one
# cache dir just means more entries in one place.
#
# Each task uses --sample-only (main.py exits right after CSF/UCSF
# generation+caching, before the expensive diagonalization loop) with
# the smallest --shots value, so this is cheap: it is priming the
# cache, not producing usable results.
# ============================================================

TASK=$SLURM_ARRAY_TASK_ID
BRANCH_IDX=$(( TASK - 1 ))

echo "=========================================="
echo "Warmup task $TASK -> branch_idx=$BRANCH_IDX"
echo "Job ID: $SLURM_JOB_ID   Node: $(hostname)   Started: $(date)"
echo "=========================================="

module load StdEnv/2023 python/3.11 scipy-stack
cd $SCRATCH/seniority-sqd
source venv/bin/activate
pip install scienceplots --quiet

python -c "import pyscf, pyci, openfermion, joblib, tqdm; print('Packages OK')" || {
    echo "ERROR: venv not set up properly"; exit 1
}

# -- FCIDUMP frame: dmrg_ref orbital-rotated (attempt5) -----------------------
# Paths are relative to $SCRATCH/seniority-sqd (the cd target above). Adjust
# if your cluster checkout differs.
MOLECULE="hamiltonians/Fe2S2/with_orbital_rotations_dmrg_ref/fe2s2_10e10o_FCIDUMP_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt5_rotated_FCIDUMP"

# The generated orbenes sidecar in this directory is named "..._orbenes.npy",
# which does NOT match either candidate main.py's _resolve_sidecar_path
# auto-discovers ("<FCIDUMP path>_mo_energy.npy" or that with "_FCIDUMP"
# stripped) -- so point at it explicitly. An explicit --mo_energy_file
# (forwarded from --orbene-input) always wins over auto-discovery, so this is
# safe to combine with --orbene-source sidecar.
ORBENE_INPUT="hamiltonians/Fe2S2/with_orbital_rotations_dmrg_ref/fe2s2_10e10o_FCIDUMP_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt5_orbenes.npy"
ORBENE_ARGS=(--orbene-input "$ORBENE_INPUT")

# -- seniority branch: all sectors (untruncated, --max-seniority) vs explicit
# non-contiguous sets --------------------------------------------------------
# N_SEN = number of distinct seniority cache keys in this branch = number of
# warmup cells to generate (each is one CSF/UCSF cache entry).
case "$BRANCH_IDX" in
    0) BRANCH_NAME="all_sectors"
       # 10o10e's full CSF active space has max_unpaired=10, so max_seniority
       # "10" generates the complete, untruncated 0/2/4/6/8/10 seniority space
       # in a single main.py invocation -- the "sample from all 10 seniority
       # sectors" baseline.
       SENIORITY_ARGS=(--max-seniority "10")
       N_SEN=1
       ;;
    1) BRANCH_NAME="explicit"
       SENIORITY_ARGS=(--seniorities-sets '[[8,10],[6,8,10]]')
       N_SEN=2
       ;;
    *) echo "ERROR: bad branch_idx $BRANCH_IDX"; exit 1 ;;
esac

# -- thread pins: BLAS=1, NumPy=1, PyCI build pool=1 (same rationale as the
# other Fe2S2 warmup script -- PYCI_NUM_THREADS is not OMP-governed and
# defaults to all cores per diagonalize_fn call if left unset) --------------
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
OUTPUT_DIR="experiments/Fe2S2_sweep/_cache_warmup/dmrg_ref_rotated_${BRANCH_NAME}"
mkdir -p "$CACHE_DIR" "$OUTPUT_DIR" logs

CORES=$SLURM_CPUS_PER_TASK
N_JOBS=$N_SEN
NPARAL=$(( CORES / N_JOBS ))
(( NPARAL < 1 )) && NPARAL=1

echo "Molecule: dmrg_ref_rotated ($MOLECULE)"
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
    --cache-dir "$CACHE_DIR" \
    "${ORBENE_ARGS[@]}"

EXIT_CODE=$?
echo "=========================================="
echo "Warmup task $TASK (branch '$BRANCH_NAME') finished -- exit $EXIT_CODE -- $(date)"
echo "=========================================="
exit $EXIT_CODE
