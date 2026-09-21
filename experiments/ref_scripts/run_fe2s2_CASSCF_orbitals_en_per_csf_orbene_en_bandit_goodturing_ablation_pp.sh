#!/bin/bash
set -uo pipefail

# ============================================================
# Fe2S2 10o/10e, native CASSCF orbital frame, EN-PER-CSF pair-amplitude-source
# condition -- diagonalization pass for the EN-BANDIT GOOD-TURING ablation, on
# top of the sample-only sweep in
# experiments/Fe2S2_sweep/casscf_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation-sample-only/.
# Sibling of run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_qsense_amp_ablation_pp.sh,
# trimmed to the two methods the sample-only sweep actually produced
# (en_bandit_loo, en_bandit_loo_goodturing -- no uniform, no en_bandit_block).
#
# This is the step that actually DIAGONALIZES. The sample-only sweep produced
# no energies (calculated_ground_state_energy=None on every row). --from-samples
# replays the exact SD sets already drawn (no resampling) -- each JSONL row
# records its own 'associated SDs file', so every (scorer, window,
# skip_unfunded, rounds, shots) cell -- which sampled genuinely DIFFERENT
# determinants, per the n_active/unique-SD divergence documented in the
# sample-only script's header -- is matched to its own SD file, not guessed by
# filename globbing.
#
# WHY --en-bandit-window / --en-bandit-skip-unfunded / --en-bandit-beta ARE NOT
# PASSED HERE: --from-samples loads each FULL config straight from its matched
# JSONL row (matchmaker/couples_therapist in
# parameter_sweep_naive_grid_search.py), so adaptive_sampling_scorer,
# en_bandit_window, en_bandit_beta, en_bandit_skip_unfunded and
# adaptive_n_rounds all ride along automatically with every other recorded
# field -- same reasoning as the qsense-amp-ablation pp script's
# explicit_access_to_qsense_amplitudes. Only a small hard-coded set of
# diagonalization-only knobs that sample-only mode never populates gets
# re-applied post-hoc (see augment_param_grid's
# keys_that_dont_affect_how_we_sample_SD_but_affect_how_we_process_them):
# split_spins, enrich_samples, sen_greater_than, rotate_orbitals[,
# rotation_gradient_method, rotation_max_macro].
#
# Rotation ablation layered on by default (ROTATE_ORBITALS="false,true"),
# same as the production pp script -- every sampled cell gets diagonalized
# both unrotated and with a post-hoc orbital rotation on top. Override
# ROTATE_ORBITALS="false" for just the baseline energies.
#
# Hamiltonian: hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827
#
# MUST run after the sample-only sweep has produced samples:
#   ./run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation_sample_only_local.sh
#   ./run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation_pp.sh
#
# Safe against a partially finished sample-only sweep: cells with no samples
# directory are skipped with a warning, and each cell reports how many
# sampled-SD files it found. Restrict to finished replicates with e.g.
#   REPLICATES=3 ./run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation_pp.sh
#
# RESUME: the grid script skips cells already present in each method's JSONL.
# Safe to re-run/interrupt.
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
# First replicate to process (default 1). With REPLICATES it gives a range, so a
# single cell can be targeted without racing another pp pass on a neighbouring
# replicate: REP_START=5 REPLICATES=5 does replicate 5 only.
REP_START="${REP_START:-1}"
JOBS_PER_METHOD="${JOBS:-4}"
SHOTS="${SHOTS:-10000,100000,1000000,10000000}"
ROTATE_ORBITALS="${ROTATE_ORBITALS:-false,true}"
ROTATION_GRADIENT_METHOD="${ROTATION_GRADIENT_METHOD:-analytical}"
ROTATION_MAX_MACRO="${ROTATION_MAX_MACRO:-20}"

# Must match the sample-only script. Only enters config_to_key here (the
# read_only path never resolves or uses it), but it must match or these pp
# rows will not dedup against a re-run.
THETA_REF_SEN="${THETA_REF_SEN:-}"
THETA_REF_ARGS=()
if [[ -n "$THETA_REF_SEN" ]]; then
    THETA_REF_ARGS=(--theta-ref-seniority "$THETA_REF_SEN")
fi

# -- FCIDUMP frame: must match the goodturing-ablation sample-only script
# exactly (same shared cache dir, keyed on molecule fingerprint).
MOLECULE="hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827"

SAMPLES_BASE_DIR="experiments/Fe2S2_sweep/casscf_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation-sample-only"

if [ ! -d "$SAMPLES_BASE_DIR" ]; then
    echo "ERROR: $SAMPLES_BASE_DIR not found -- run the sample-only sweep first." >&2
    exit 1
fi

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

# METHODS override, e.g. METHODS="en_bandit_loo" ./run_..._pp.sh -- see the
# production pp script for the full rationale (post-processing whichever
# methods have finished sampling, independent of the others).
if [[ -n "${METHODS:-}" ]]; then
    read -r -a METHODS <<< "$METHODS"
else
    METHODS=(en_bandit_loo en_bandit_loo_goodturing)
fi
N_METHODS=2

# BRANCHES override, e.g. BRANCHES="explicit" ./run_..._pp.sh
if [[ -n "${BRANCHES:-}" ]]; then
    BRANCH_IDXS=()
    for _b in ${BRANCHES}; do
        case "$_b" in
            all_sectors) BRANCH_IDXS+=(0) ;;
            explicit)    BRANCH_IDXS+=(1) ;;
            *) echo "ERROR: unknown branch '$_b' (want all_sectors|explicit)" >&2; exit 1 ;;
        esac
    done
else
    BRANCH_IDXS=(0 1)
fi

CORES_PER_METHOD=$(( CORES / N_METHODS ))
(( CORES_PER_METHOD < 1 )) && CORES_PER_METHOD=1

mkdir -p logs

echo "=========================================="
echo "Fe2S2 CASSCF-orbital (EN-PER-CSF) EN-bandit Good-Turing ablation pp sweep (--from-samples, local)"
echo "Branches: ${BRANCHES:-all_sectors explicit}"
echo "Replicates: $REP_START..$REPLICATES   Shots: $SHOTS   Jobs/method: $JOBS_PER_METHOD"
echo "rotate_orbitals: $ROTATE_ORBITALS   gradient: $ROTATION_GRADIENT_METHOD   max_macro: $ROTATION_MAX_MACRO"
echo "Cores available: $CORES   Cores per method: $CORES_PER_METHOD"
echo "Samples from: $SAMPLES_BASE_DIR"
echo "NOTE: --from-samples => --read_only in main.py; adaptive_sampling_scorer/en_bandit_window/"
echo "      en_bandit_beta/en_bandit_skip_unfunded/adaptive_n_rounds ride along per-row from the"
echo "      sample-only JSONL, not re-specified here."
echo "=========================================="

OVERALL_OK=0
SKIPPED=0

for (( REP=REP_START; REP<=REPLICATES; REP++ )); do
    for BRANCH_IDX in "${BRANCH_IDXS[@]}"; do

        case "$BRANCH_IDX" in
            0) BRANCH_NAME="all_sectors"
               SENIORITY_ARGS=(--max-seniority "10")
               ;;
            1) BRANCH_NAME="explicit"
               SENIORITY_ARGS=(--seniorities-sets '[[6,8,10]]')
               ;;
        esac

        echo ""
        echo "=========================================="
        echo "Replicate $REP / $REPLICATES -- branch '$BRANCH_NAME'"
        echo "Started: $(date)"
        echo "=========================================="

        PIDS=()
        PID_METHODS=()

        for METHOD in "${METHODS[@]}"; do
            # Same location the sample-only step wrote to: reusing it keeps
            # jsonl/SD-file discovery and output co-located.
            SAMPLES_DIR="${SAMPLES_BASE_DIR}/${BRANCH_NAME}/replicate_${REP}/${METHOD}/Results_unknown_stretch"
            if [ ! -d "$SAMPLES_DIR" ]; then
                echo "[$METHOD] WARNING: $SAMPLES_DIR not found, skipping (sample-only sweep may still be running)"
                SKIPPED=$(( SKIPPED + 1 ))
                continue
            fi

            # Report what we actually found: a replicate whose sample-only step
            # was interrupted mid-flight still has a directory, and would
            # otherwise be replayed partially without any signal.
            N_SDS=$(ls -1 "$SAMPLES_DIR"/sampled_sds_*.txt 2>/dev/null | wc -l | tr -d ' ')
            N_JSONL=$(ls -1 "$SAMPLES_DIR"/*.jsonl 2>/dev/null | wc -l | tr -d ' ')
            if [ "$N_SDS" -eq 0 ] || [ "$N_JSONL" -eq 0 ]; then
                echo "[$METHOD] WARNING: $SAMPLES_DIR has ${N_SDS} SD file(s) / ${N_JSONL} jsonl -- skipping"
                SKIPPED=$(( SKIPPED + 1 ))
                continue
            fi

            N_JOBS="$JOBS_PER_METHOD"
            (( N_JOBS > CORES_PER_METHOD )) && N_JOBS=$CORES_PER_METHOD
            (( N_JOBS < 1 )) && N_JOBS=1
            NPARAL=$(( CORES_PER_METHOD / N_JOBS ))
            (( NPARAL < 1 )) && NPARAL=1

            METHOD_LOG="logs/fe2s2_casscf_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation_${BRANCH_NAME}_rep${REP}_${METHOD}_pp_local.out"

            echo "[$METHOD] ${N_SDS} SD file(s), ${N_JSONL} jsonl  n_jobs=$N_JOBS x nparal=$NPARAL -> $METHOD_LOG"

            python3 experiments/parameter_sweep_naive_grid_search.py \
                --molecule-input "$MOLECULE" \
                --csf-active-spaces "[[0,9]]" \
                --lowest-mo-ucsf "0" --highest-mo-ucsf "9" \
                "${SENIORITY_ARGS[@]}" \
                --shots "$SHOTS" \
                --split-spins false --enrich-samples true --avo false \
                --pair-amplitude-source "en-csf" \
                "${THETA_REF_ARGS[@]+"${THETA_REF_ARGS[@]}"}" \
                --output-dir "$SAMPLES_DIR" \
                --n-jobs "$N_JOBS" --nparal "$NPARAL" \
                --orbene-source "diag_h1" \
                --cache-dir "$CACHE_DIR" \
                --from-samples --jsonl-dir "$SAMPLES_DIR" --sds-dir "$SAMPLES_DIR" \
                --rotate-orbitals "$ROTATE_ORBITALS" --rotation-gradient-method "$ROTATION_GRADIENT_METHOD" \
                --rotation-max-macro "$ROTATION_MAX_MACRO" \
                > "$METHOD_LOG" 2>&1 &

            PIDS+=($!)
            PID_METHODS+=("$METHOD")
            echo "[$METHOD] PID $!"
        done

        echo "--- waiting for all methods in replicate $REP / branch '$BRANCH_NAME' ---"
        for i in "${!PIDS[@]}"; do
            wait "${PIDS[$i]}"
            CODE=$?
            echo "[${PID_METHODS[$i]}] PID ${PIDS[$i]} -> exit $CODE"
            (( CODE != 0 )) && OVERALL_OK=$CODE
        done

    done
done

echo ""
if (( SKIPPED > 0 )); then
    echo "NOTE: skipped $SKIPPED method-cell(s) with no usable samples."
    echo "      Re-run this script once the sample-only sweep has finished those replicates;"
    echo "      already-diagonalized cells are skipped via the jsonl resume check."
fi

echo "=========================================="
echo "All replicates/branches finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
