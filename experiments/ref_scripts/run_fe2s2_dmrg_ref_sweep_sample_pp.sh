#!/bin/bash
set -uo pipefail

# ============================================================
# Fe2S2 10o/10e, dmrg_ref orbital-rotated frame (attempt5) -- micro-CASSCF
# ablation (--rotation-max-macro 20), on top of the existing
# sample-only sweep in experiments/Fe2S2_sweep/dmrg_ref_rotated_sample-only/
# (run_fe2s2_dmrg_ref_sweep_sample_only_local.sh). Sibling of
# run_n2_HF_orbitals_sweep_sample_pp.sh, adapted to Fe2S2's all_sectors/
# explicit seniority-branch structure (see run_fe2s2_CASSCF_orbitals_pp.sh)
# instead of N2's geometry/stretch-distance structure, and
# analytical-gradient only (fd omitted -- run_n2_dmrg_ref_micro_casscf_local.sh's
# fd,analytical ablation already showed the two give statistically
# indistinguishable final energies, and every existing Fe2S2 pp script
# already defaults to analytical-only, so there's no need to pay for fd
# here either). Step 3 (--from-samples): reads the SAME already-sampled
# SD files the sample-only sweep produced, no resampling.
#
# ROTATE_ORBITALS defaults to "false,true" (like run_fe2s2_CASSCF_orbitals_pp.sh),
# so the no-rotation baseline is included alongside the rotation ablation in
# the same run -- override with ROTATE_ORBITALS=true if you only want the
# rotated configs. main.py/parameter_sweep_naive_grid_search.py normalises
# rotation_gradient_method/rotation_max_macro to None whenever
# rotate_orbitals=False and dedups on that, so "false,true" x
# ROTATION_MAX_MACRO "20" expands to 2 distinct configs per shots value
# (no-rotation baseline, rotated max_macro=20), not 4. Set
# ROTATION_MAX_MACRO=20,1 to also run the max_macro=1 arm.
#
#   ./run_fe2s2_dmrg_ref_sweep_sample_pp.sh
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
ROTATE_ORBITALS="${ROTATE_ORBITALS:-false,true}"
ROTATION_MAX_MACRO="${ROTATION_MAX_MACRO:-20}"

# -- FCIDUMP frame: must match run_fe2s2_dmrg_ref_sweep_sample_only_local.sh
# exactly (same shared cache dir, keyed on molecule fingerprint) -----------
MOLECULE="hamiltonians/Fe2S2/with_orbital_rotations_dmrg_ref/fe2s2_10e10o_FCIDUMP_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt5_rotated_FCIDUMP"
ORBENE_INPUT="hamiltonians/Fe2S2/with_orbital_rotations_dmrg_ref/fe2s2_10e10o_FCIDUMP_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt5_orbenes.npy"
ORBENE_ARGS=(--orbene-input "$ORBENE_INPUT")

SAMPLES_BASE_DIR="experiments/Fe2S2_sweep/dmrg_ref_rotated_sample-only"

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

METHODS=(uniform en en_bandit_loo en_bandit_block)
N_METHODS=${#METHODS[@]}
CORES_PER_METHOD=$(( CORES / N_METHODS ))
(( CORES_PER_METHOD < 1 )) && CORES_PER_METHOD=1

mkdir -p logs

echo "=========================================="
echo "Fe2S2 dmrg_ref-rotated micro-CASSCF sweep (--from-samples, local)"
echo "Branches: all_sectors explicit"
echo "Replicates: $REPLICATES   Shots: $SHOTS"
echo "rotate_orbitals: $ROTATE_ORBITALS   gradient: analytical   rotation_max_macro: $ROTATION_MAX_MACRO"
echo "Cores available: $CORES   Cores per method: $CORES_PER_METHOD"
echo "=========================================="

OVERALL_OK=0

for (( REP=1; REP<=REPLICATES; REP++ )); do
    for BRANCH_IDX in 0 1; do

        case "$BRANCH_IDX" in
            0) BRANCH_NAME="all_sectors"
               SENIORITY_ARGS=(--max-seniority "10")
               ;;
            1) BRANCH_NAME="explicit"
               SENIORITY_ARGS=(--seniorities-sets '[[8,10],[6,8,10]]')
               ;;
        esac

        echo ""
        echo "=========================================="
        echo "Replicate $REP / $REPLICATES -- branch '$BRANCH_NAME'"
        echo "Started: $(date)"
        echo "=========================================="

        PIDS=()

        for METHOD in "${METHODS[@]}"; do
            # Same location the sample-only step wrote to: reusing it keeps
            # jsonl/SD-file discovery and output co-located.
            SAMPLES_DIR="${SAMPLES_BASE_DIR}/${BRANCH_NAME}/replicate_${REP}/${METHOD}/Results_unknown_stretch"
            if [ ! -d "$SAMPLES_DIR" ]; then
                echo "[$METHOD] WARNING: $SAMPLES_DIR not found, skipping"
                continue
            fi

            N_JOBS=4
            (( N_JOBS > CORES_PER_METHOD )) && N_JOBS=$CORES_PER_METHOD
            (( N_JOBS < 1 )) && N_JOBS=1
            NPARAL=$(( CORES_PER_METHOD / N_JOBS ))
            (( NPARAL < 1 )) && NPARAL=1

            METHOD_LOG="logs/fe2s2_dmrgref_microcasscf_${BRANCH_NAME}_rep${REP}_${METHOD}_local.out"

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
                --rotate-orbitals "$ROTATE_ORBITALS" --rotation-gradient-method "analytical" \
                --rotation-max-macro "$ROTATION_MAX_MACRO" \
                > "$METHOD_LOG" 2>&1 &

            PIDS+=($!)
            echo "[$METHOD] PID $!"
        done

        echo "--- waiting for all methods in replicate $REP / branch '$BRANCH_NAME' ---"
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
echo "All replicates/branches finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
