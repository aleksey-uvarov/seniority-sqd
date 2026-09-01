#!/bin/bash
set -uo pipefail

# ============================================================
# N2 10o/10e, canonical HF-orbital basis -- micro-CASSCF ablation
# (--rotation-max-macro 20), on top of the existing sample-only sweep in
# experiments/N2_sweep/HF_orbitals_sample-only/. Sibling of
# run_n2_dmrg_ref_micro_casscf_local.sh, but starting from the plain
# canonical HF orbitals (minimal_examples_no_cheating_orbenes/) instead
# of the DMRG-cost-rotated basis, and analytical-gradient only (fd
# omitted -- the dmrg_ref ablation already showed fd/analytical give
# statistically indistinguishable final energies, so there's no need to
# pay for both here). Step 3 (--from-samples): reads the SAME
# already-sampled SD files, no resampling.
#
#   ./run_n2_HF_orbitals_sweep_sample_pp.sh
#
# RESUME: same as the sample-only script -- the grid script skips cells
# already present in each method's JSONL. Safe to re-run/interrupt.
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
ROTATION_MAX_MACRO="${ROTATION_MAX_MACRO:-20,1}"

HAM_DIR="hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes"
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
echo "N2 HF-orbital-basis micro-CASSCF sweep (--from-samples, local)"
echo "Geometries: n2_1_10 n2_1_50 n2_2_50"
echo "Replicates: $REPLICATES   Shots: $SHOTS   rotation_max_macro: $ROTATION_MAX_MACRO"
echo "Cores available: $CORES   Cores per method: $CORES_PER_METHOD"
echo "=========================================="

OVERALL_OK=0

for (( REP=1; REP<=REPLICATES; REP++ )); do
    for MOL_IDX in 0 1 2; do

        case "$MOL_IDX" in
            0) MOL_NAME="n2_1_10"; STRETCH_TAG="1.10A" ;;
            1) MOL_NAME="n2_1_50"; STRETCH_TAG="1.50A" ;;
            2) MOL_NAME="n2_2_50"; STRETCH_TAG="2.50A" ;;
        esac
        MOLECULE="$HAM_DIR/${MOL_NAME}_ccpvdz_10o10e_FCIDUMP"
        ORBENE_ARGS=(--orbene-input "$HAM_DIR/${MOL_NAME}_ccpvdz_10o10e_FCIDUMP_mo_energy.npy")

        echo ""
        echo "=========================================="
        echo "Replicate $REP / $REPLICATES -- geometry '$MOL_NAME'"
        echo "Started: $(date)"
        echo "=========================================="

        PIDS=()

        for METHOD in "${METHODS[@]}"; do
            # Same location the sample-only step wrote to: reusing it keeps
            # jsonl/SD-file discovery and output co-located.
            SAMPLES_DIR="experiments/N2_sweep/HF_orbitals_sample-only/${MOL_NAME}/replicate_${REP}/${METHOD}/Results_${STRETCH_TAG}_stretch"
            if [ ! -d "$SAMPLES_DIR" ]; then
                echo "[$METHOD] WARNING: $SAMPLES_DIR not found, skipping"
                continue
            fi

            N_JOBS=4
            (( N_JOBS > CORES_PER_METHOD )) && N_JOBS=$CORES_PER_METHOD
            (( N_JOBS < 1 )) && N_JOBS=1
            NPARAL=$(( CORES_PER_METHOD / N_JOBS ))
            (( NPARAL < 1 )) && NPARAL=1

            METHOD_LOG="logs/n2_hforbitals_microcasscf_${MOL_NAME}_rep${REP}_${METHOD}_local.out"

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
                --rotate-orbitals "true" --rotation-gradient-method "analytical" \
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
