#!/bin/bash
set -uo pipefail

# ============================================================
# Fe2S2 10o/10e, native CASSCF orbital frame paired with the EN-PER-CSF
# pair-amplitude-source condition -- orbital-rotation ablation on top of the
# sample-only sweep in
# experiments/Fe2S2_sweep/casscf_orbitals_en_per_csf_orbene_sample-only/.
# Sibling of run_fe2s2_CASSCF_orbitals_en_pair_source_pp.sh (same ablation,
# same branch structure) -- the only difference is
# --pair-amplitude-source "en-csf" instead of "en".
#
# This is the step that actually DIAGONALIZES. The sample-only sweep produced
# no energies at all; every row there has calculated_ground_state_energy=None.
# --from-samples replays the exact SD sets that sweep already drew (no
# resampling), so the rotated/unrotated variants below use identical sampled
# subspaces to each other -- only the diagonalization frame differs.
#
# WHAT en-csf DOES AND DOES NOT AFFECT HERE: --from-samples routes main.py
# through --read_only, which skips CSF/UCSF generation entirely (see main.py's
# `if not args.read_only:`). So on THIS step the pair-amplitude model changes
# nothing computationally -- psi_ref is never built, no theta is ever computed,
# and no [THETA] line is emitted. It is still passed because it is part of the
# recorded config and of parameter_sweep_naive_grid_search.py's config_to_key,
# so omitting it would make these rows indistinguishable from the "en"/"mp2"
# conditions' pp rows and would break resume/dedup against them.
#
# The en-csf effect is already baked into the SAMPLES: the sample-only sweep
# built UCSFs whose rotation angles came from the per-CSF PT2 formula, and
# those UCSFs determined which determinants got drawn. This step measures what
# that sampling choice was worth, by diagonalizing in the resulting subspace.
#
# READ THE ENERGIES AGAINST THE TIER SPLIT. On the all_sectors branch 2635 of
# 3520 angles were BORROWED from connected seniorities rather than derived
# (direct=885 donor=2635 pool=0); on the explicit branch every angle was
# derived (donor=0). Those are different methods in effect, so compare the two
# branches to each other before comparing either to "en"/"mp2". The split is
# on every sample-only JSONL row as `theta_tiers`.
#
# CAVEAT WORTH KNOWING BEFORE INTERPRETING ANY OF THIS: on Fe2S2 the
# direct-tier angles run to within 0.003 rad of pi/2, and 383 of 511 CSFs
# retain under 10% of their reference weight after all their rotations (see
# the RESULTS section of the implementation plan, and the CSVs under
# .../casscf_orbitals_en_per_csf_orbene_theta_diagnostics/). The UCSFs being
# sampled are dominated by their pair excitations rather than by the CSFs they
# were built from. These energies are the honest output of the method AS
# SPECIFIED -- they are a baseline to judge a future fix against, not a
# converged result.
#
# Two methods, both produced by a SINGLE parameter_sweep_naive_grid_search.py
# invocation per (branch, replicate, method) cell via
# --rotate-orbitals "false,true":
#   - no energy rotation      (rotate_orbitals=False)
#   - energy rotation, 20 rounds (rotate_orbitals=True, rotation_gradient_method
#     analytical, rotation_max_macro=20)
# main.py/parameter_sweep_naive_grid_search.py normalises
# rotation_gradient_method/rotation_max_macro to None whenever
# rotate_orbitals=False and dedups on that, so this expands to exactly
# those two configs per shots value, not four.
#
# MUST run after the sample-only sweep has produced samples for the replicates
# you ask for:
#
#   ./warmup_fe2s2_CASSCF_orbitals_en_per_csf_orbene_cache_local.sh
#   ./run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_sample_only_local.sh
#   ./run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_pp.sh
#
# It is safe to run this against a PARTIALLY finished sample-only sweep: cells
# with no samples directory are skipped with a warning, and each cell reports
# how many sampled-SD files it found so a short-changed replicate is visible
# rather than silent. Restrict to finished replicates with e.g.
#
#   REPLICATES=3 ./run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_pp.sh
#
# RESUME: the grid script skips cells already present in each method's
# JSONL. Safe to re-run/interrupt.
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
# Concurrent main.py processes per method. Was hardcoded to 4, which capped
# parallelism no matter how large CORES was. Only helps where a cell actually
# has that many PENDING configs -- the jsonl resume skips the rest, so a cell
# missing one row runs one job whatever this is set to.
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

# -- FCIDUMP frame: must match run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_sample_only_local.sh
# exactly (same shared cache dir, keyed on molecule fingerprint).
MOLECULE="hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827"

SAMPLES_BASE_DIR="experiments/Fe2S2_sweep/casscf_orbitals_en_per_csf_orbene_sample-only"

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

# METHODS override: restrict which sampling methods get diagonalized, e.g.
#   METHODS="uniform en en_bandit_loo" ./run_..._pp.sh
# Useful when the sample-only sweep is still finishing one expensive method
# (10^7 shots x 9 rounds en_bandit_block is the long pole): the complete cells
# can be post-processed immediately, and a later full run picks up the rest
# via the jsonl resume check. N_METHODS is still fixed at 4 for the core split
# so a partial run does not oversubscribe relative to a full one.
if [[ -n "${METHODS:-}" ]]; then
    read -r -a METHODS <<< "$METHODS"
else
    METHODS=(uniform en en_bandit_loo en_bandit_block)
fi
N_METHODS=4

# BRANCHES override: restrict which seniority branches get diagonalized, e.g.
#   BRANCHES="explicit" ./run_..._pp.sh
# Same motivation as METHODS above, one axis over. It also lets you steer AWAY
# from a cell whose sample-only job is still writing its SD files: globbing a
# directory mid-write picks up a truncated file and records the resulting
# energy as a completed config, which resume will then never revisit.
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
echo "Fe2S2 CASSCF-orbital (EN-PER-CSF pair-amplitude-source) rotation-ablation pp sweep (--from-samples, local)"
echo "Branches: ${BRANCHES:-all_sectors explicit}"
echo "Replicates: $REP_START..$REPLICATES   Shots: $SHOTS   Jobs/method: $JOBS_PER_METHOD"
echo "rotate_orbitals: $ROTATE_ORBITALS   gradient: $ROTATION_GRADIENT_METHOD   max_macro: $ROTATION_MAX_MACRO"
echo "Cores available: $CORES   Cores per method: $CORES_PER_METHOD"
echo "Samples from: $SAMPLES_BASE_DIR"
echo "NOTE: --from-samples => --read_only in main.py, so no psi_ref/theta work happens here."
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
               SENIORITY_ARGS=(--seniorities-sets '[[8,10],[6,8,10]]')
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

            METHOD_LOG="logs/fe2s2_casscf_orbitals_en_per_csf_orbene_${BRANCH_NAME}_rep${REP}_${METHOD}_pp_local.out"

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
