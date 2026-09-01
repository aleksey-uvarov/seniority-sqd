#!/bin/bash
set -uo pipefail

# ============================================================
# N2 10o/10e, dmrg_ref-rotated frame -- micro-CASSCF ablation
# (--rotation-max-macro 20 instead of the default single cycle),
# added on top of the existing none/fd/analytical(max_macro=1) sweep
# in experiments/N2_sweep/dmrg_ref_rotated_sample-only/. Modeled on
# run_n2_dmrg_ref_sweep_local.sh, but Step 3 (--from-samples) instead
# of Step 2 (--sample-only): reads the SAME already-sampled SD files,
# no resampling. Same geometry/replicate/method loop structure so
# results land in the same per-combination directories the existing
# data lives in (config_to_key now includes rotation_max_macro, so
# these are new, distinct cells -- existing none/fd/analytical rows
# are left untouched and are not re-run).
#
#   ./run_n2_dmrg_ref_micro_casscf_local.sh
#
# RUNTIME: measured directly against the largest real subspace in this
# sweep (17,930 dets, n2_1_10 @ 10M shots): ~1.5s/cycle, so a 20-cycle
# cap costs ~30s worst-case per (geometry, replicate, method, shots,
# gradient_method) cell -- the full 3x5x4x4x2 = 480 cells is expected
# to take well under an hour even run sequentially.
#
# RESUME: same as the sample-only script -- the grid script skips
# cells already present in each method's JSONL. Safe to re-run/interrupt.
# ============================================================

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$REPO_ROOT"

VENV_ACTIVATE="$REPO_ROOT/.venv/bin/activate"
if [ ! -f "$VENV_ACTIVATE" ]; then
    echo "ERROR: $VENV_ACTIVATE not found." >&2
    exit 1
fi
source "$VENV_ACTIVATE"

python3 -c "import pyscf, pyci, openfermion, joblib, tqdm, scienceplots; print('Packages OK')" || {
    echo "ERROR: venv not set up properly." >&2
    exit 1
}

if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)
    else
        CORES=$(nproc)
    fi
fi

REPLICATES="${REPLICATES:-5}"
SHOTS="${SHOTS:-10000,100000,1000000,10000000}"
NROUNDS_ADAPT="${NROUNDS_ADAPT:-3,9}"
WINDOWS="${WINDOWS:-1}"
BETAS="${BETAS:-0.0}"
ROTATION_MAX_MACRO="${ROTATION_MAX_MACRO:-20}"

HAM_DIR="hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_with_orbenes_and_orbital_rotations_dmrg_ref"
SENIORITY_ARGS=(--max-seniority "6")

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

CACHE_DIR="experiments/N2_sweep/ucsf_cache"

METHODS=(uniform en en_bandit_loo en_bandit_block)
N_METHODS=${#METHODS[@]}
CORES_PER_METHOD=$(( CORES / N_METHODS ))
(( CORES_PER_METHOD < 1 )) && CORES_PER_METHOD=1

mkdir -p logs

echo "=========================================="
echo "N2 dmrg_ref-rotated micro-CASSCF sweep (--from-samples, local)"
echo "Geometries: n2_1_10 n2_1_50 n2_2_50"
echo "Replicates: $REPLICATES   Shots: $SHOTS   rotation_max_macro: $ROTATION_MAX_MACRO"
echo "Cores available: $CORES   Cores per method: $CORES_PER_METHOD"
echo "=========================================="

OVERALL_OK=0

for (( REP=1; REP<=REPLICATES; REP++ )); do
    for MOL_IDX in 0 1 2; do

        case "$MOL_IDX" in
            0) MOL_NAME="n2_1_10"; STRETCH_TAG="1.10A"
               MOLECULE="$HAM_DIR/n2_1_10_10o10e_local_seniority_NC_dmrg_bd75_analytic_fixed_attempt1_rotated_FCIDUMP"
               ORBENE_INPUT="$HAM_DIR/n2_1_10_10o10e_local_seniority_NC_dmrg_bd75_analytic_fixed_attempt1_orbenes.npy"
               ;;
            1) MOL_NAME="n2_1_50"; STRETCH_TAG="1.50A"
               MOLECULE="$HAM_DIR/n2_1_50_10o10e_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt5_rotated_FCIDUMP"
               ORBENE_INPUT="$HAM_DIR/n2_1_50_10o10e_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt5_orbenes.npy"
               ;;
            2) MOL_NAME="n2_2_50"; STRETCH_TAG="2.50A"
               MOLECULE="$HAM_DIR/n2_2_50_10o10e_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt1_rotated_FCIDUMP"
               ORBENE_INPUT="$HAM_DIR/n2_2_50_10o10e_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt1_orbenes.npy"
               ;;
        esac
        ORBENE_ARGS=(--orbene-input "$ORBENE_INPUT")

        echo ""
        echo "=========================================="
        echo "Replicate $REP / $REPLICATES -- geometry '$MOL_NAME'"
        echo "Started: $(date)"
        echo "=========================================="

        PIDS=()

        for METHOD in "${METHODS[@]}"; do
            # Same location the sample-only step wrote to (and the existing
            # full/none-fd-analytical step read from/wrote to): reusing it
            # keeps jsonl/SD-file discovery and output co-located, matching
            # the existing (if double-nested) directory convention.
            SAMPLES_DIR="experiments/N2_sweep/dmrg_ref_rotated_sample-only/${MOL_NAME}/replicate_${REP}/${METHOD}/Results_${STRETCH_TAG}_stretch"
            if [ ! -d "$SAMPLES_DIR" ]; then
                echo "[$METHOD] WARNING: $SAMPLES_DIR not found, skipping"
                continue
            fi

            N_JOBS=4
            (( N_JOBS > CORES_PER_METHOD )) && N_JOBS=$CORES_PER_METHOD
            (( N_JOBS < 1 )) && N_JOBS=1
            NPARAL=$(( CORES_PER_METHOD / N_JOBS ))
            (( NPARAL < 1 )) && NPARAL=1

            METHOD_LOG="logs/n2_dmrgref_microcasscf_${MOL_NAME}_rep${REP}_${METHOD}_local.out"

            echo "[$METHOD] n_jobs=$N_JOBS x nparal=$NPARAL -> $METHOD_LOG"

            python3 experiments/parameter_sweep_naive_grid_search.py \
                --molecule-input "$MOLECULE" \
                --csf-active-spaces "[[0,9]]" \
                --lowest-mo-ucsf "0" --highest-mo-ucsf "9" \
                "${SENIORITY_ARGS[@]}" \
                --shots "$SHOTS" \
                --split-spins false --enrich-samples true --avo false \
                --output-dir "$SAMPLES_DIR" \
                --n-jobs "$N_JOBS" --nparal "$NPARAL" \
                --orbene-source "sidecar" \
                --cache-dir "$CACHE_DIR" \
                "${ORBENE_ARGS[@]}" \
                --from-samples --jsonl-dir "$SAMPLES_DIR" --sds-dir "$SAMPLES_DIR" \
                --rotate-orbitals "true" --rotation-gradient-method "fd,analytical" \
                --rotation-max-macro "$ROTATION_MAX_MACRO" \
                > "$METHOD_LOG" 2>&1 &

            PIDS+=($!)
            echo "[$METHOD] PID $!"
        done

        echo "--- waiting for all methods in replicate $REP / geometry '$MOL_NAME' ---"
        for i in "${!METHODS[@]}"; do
            METHOD=${METHODS[$i]}
            PID=${PIDS[$i]:-}
            [ -z "$PID" ] && continue
            wait "$PID"
            CODE=$?
            echo "[$METHOD] PID $PID -> exit $CODE"
            (( CODE != 0 )) && OVERALL_OK=$CODE
        done

    done
done

echo "=========================================="
echo "All replicates/geometries finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
