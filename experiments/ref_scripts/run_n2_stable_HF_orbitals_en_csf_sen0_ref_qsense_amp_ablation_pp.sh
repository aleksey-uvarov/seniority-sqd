#!/bin/bash
set -uo pipefail

# ============================================================
# STABLE-HF HAMILTONIANS: copy of run_n2_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_pp.sh,
# pointed at hamiltonians/N2_at_different_stretch_distances/10o/
# minimal_example_no_cheating_orbenes_ensure_local_HF_stability/ -- the same
# three geometries regenerated with make_fcidump_and_ccsd.py --no_cheating
# --stabilize, so every RHF reference is INTERNALLY stable (an orbital-Hessian
# minimum, not a saddle point). Per each geometry's *_scf_provenance.json:
#   n2_1_10  already stable, no repair (FCIDUMP byte-identical to the old set)
#   n2_1_50  repaired in 1 round, E_RHF -1.5 mHa lower   (-108.6790125496)
#   n2_2_50  repaired in 1 round, E_RHF -253.1 mHa lower (-108.3728490705)
# Both stretched references are still EXTERNALLY (RHF->UHF) unstable.
# Everything below is the original script's rationale, unchanged except for
# paths/names; any measured numbers quoted below are from the OLD
# (saddle-point) Hamiltonians unless stated otherwise.
#
# Output dirs and logs carry a "stable_HF_orbitals" prefix, separate from the
# original condition. The UCSF cache is SHARED (experiments/N2_sweep/
# ucsf_cache): entry keys hash the FCIDUMP's sha256, so the repaired n2_1_50/
# n2_2_50 get their own entries despite identical filename stems, while
# n2_1_10 (same bytes) legitimately reuses the original's entries.
#
# N2 10o/10e, plain canonical-HF orbital frame, EN-PER-CSF pair-amplitude-
# source with a SENIORITY-0 psi_ref -- diagonalization pass ("pp") for the
# QSENSE-AMPLITUDE-ACCESS ablation, on top of the sample-only sweep in
# experiments/N2_sweep/stable_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample-only/.
#
# Sibling of run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_qsense_amp_ablation_pp.sh
# (same --from-samples/qsense-ablation shape, same "explicit_access_to_
# qsense_amplitudes rides along per-row, not re-specified here" logic), but
# looping over N2's three geometries the way
# run_n2_HF_orbitals_sweep_sample_pp.sh does, instead of Fe2S2's seniority
# branches.
#
# This is the step that actually DIAGONALIZES. The sample-only sweep produced
# no energies (calculated_ground_state_energy=None on every row).
# --from-samples replays the exact SD sets already drawn (no resampling) --
# each JSONL row records its own 'associated SDs file', so the true/false
# qsense-access variants (which sampled DIFFERENT determinants) are matched
# to their own SD files, not guessed by filename globbing.
#
# WHY --explicit-access-to-qsense-amplitudes IS NOT PASSED HERE: --from-samples
# loads each FULL config straight from its matched JSONL row (matchmaker in
# parameter_sweep_naive_grid_search.py), so explicit_access_to_qsense_amplitudes
# rides along automatically with every other recorded field. Only the small
# hard-coded set of diagonalization-only knobs sample-only mode never
# populates gets re-applied post-hoc (augment_param_grid's
# keys_that_dont_affect_how_we_sample_SD_but_affect_how_we_process_them):
# split_spins, enrich_samples, sen_greater_than, rotate_orbitals[, ...].
# explicit_access_to_qsense_amplitudes is not one of them -- and must not be,
# since overriding it post-hoc would silently mismatch the config against
# the SDs it actually produced.
#
# --theta-ref-seniority "0": must match the sample-only script exactly. Per the
# Fe2S2 sibling's own note on --theta-ref-seniority, this only enters
# config_to_key here (the --from-samples/read_only path never resolves or
# rebuilds psi_ref -- it diagonalizes the SD set it's handed), but it must
# match or these pp rows will not dedup against the sample-only JSONL rows.
#
# --rotate-orbitals "true" (single value, no false/true ablation): this pass
# always applies the post-hoc orbital rotation on top of whichever SD set
# was sampled under each reference condition. Not part of config_to_key's
# en-csf-specific fields, so it doesn't affect --from-samples' JSONL/SD-file
# matching -- only how the matched SD set is subsequently diagonalized.
#
# Hamiltonians: hamiltonians/N2_at_different_stretch_distances/10o/
# minimal_example_no_cheating_orbenes_ensure_local_HF_stability/
#
# MUST run after the sample-only sweep has produced samples:
#   ./run_n2_stable_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample_only_local.sh
#   ./run_n2_stable_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_pp.sh
#
# Safe against a partially finished sample-only sweep: cells with no samples
# directory (or no SD/jsonl files in it) are skipped with a warning.
#
# RESUME: the grid script skips cells already present in each method's JSONL.
# Safe to re-run/interrupt.
#
# NOTE: uses MOL_IDX + a case statement (not bash associative arrays)
# because macOS's default /bin/bash is 3.2, which predates `declare -A`.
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
# First replicate to process (default 1). With REPLICATES it gives a range,
# so a single cell can be targeted without racing a neighbouring pp pass:
# REP_START=5 REPLICATES=5 does replicate 5 only.
REP_START="${REP_START:-1}"
JOBS_PER_METHOD="${JOBS:-5}"
SHOTS="${SHOTS:-10000,100000,1000000,10000000}"
ROTATE_ORBITALS="${ROTATE_ORBITALS:-true}"
ROTATION_GRADIENT_METHOD="${ROTATION_GRADIENT_METHOD:-analytical}"
ROTATION_MAX_MACRO="${ROTATION_MAX_MACRO:-20}"

HAM_DIR="hamiltonians/N2_at_different_stretch_distances/10o/minimal_example_no_cheating_orbenes_ensure_local_HF_stability"
SENIORITY_ARGS=(--max-seniority "6")

SAMPLES_BASE_DIR="experiments/N2_sweep/stable_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample-only"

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

CACHE_DIR="experiments/N2_sweep/ucsf_cache"

# METHODS override, e.g. METHODS="en" ./run_..._pp.sh -- post-process
# whichever methods have finished sampling, independent of the others.
if [[ -n "${METHODS:-}" ]]; then
    read -r -a METHODS <<< "$METHODS"
else
    METHODS=(uniform en)
fi
N_METHODS=${#METHODS[@]}
CORES_PER_METHOD=$(( CORES / N_METHODS ))
(( CORES_PER_METHOD < 1 )) && CORES_PER_METHOD=1

mkdir -p logs

echo "=========================================="
echo "N2 STABLE-HF-orbital, EN-PER-CSF seniority-0-reference -- qsense-amplitude-access ablation pp sweep (--from-samples, local)"
echo "Geometries: n2_1_10 n2_1_50 n2_2_50"
echo "Replicates: $REP_START..$REPLICATES   Shots: $SHOTS   Jobs/method: $JOBS_PER_METHOD"
echo "rotate_orbitals: $ROTATE_ORBITALS   gradient: $ROTATION_GRADIENT_METHOD   max_macro: $ROTATION_MAX_MACRO"
echo "Cores available: $CORES   Cores per method: $CORES_PER_METHOD"
echo "Samples from: $SAMPLES_BASE_DIR"
echo "psi_ref: single lowest-diagonal-energy seniority-0 CSF = the HF/Aufbau determinant (--theta-ref-seniority 0)"
echo "NOTE: --from-samples => --read_only in main.py; explicit_access_to_qsense_amplitudes"
echo "      rides along per-row from the sample-only JSONL, not re-specified here."
echo "=========================================="

OVERALL_OK=0
SKIPPED=0

for (( REP=REP_START; REP<=REPLICATES; REP++ )); do
    for MOL_IDX in 0 1 2; do

        case "$MOL_IDX" in
            0) MOL_NAME="n2_1_10"; STRETCH_TAG="1.10A" ;;
            1) MOL_NAME="n2_1_50"; STRETCH_TAG="1.50A" ;;
            2) MOL_NAME="n2_2_50"; STRETCH_TAG="2.50A" ;;
        esac
        MOLECULE="$HAM_DIR/${MOL_NAME}_ccpvdz_10o10e_FCIDUMP"

        echo ""
        echo "=========================================="
        echo "Replicate $REP / $REPLICATES -- geometry '$MOL_NAME'"
        echo "Started: $(date)"
        echo "=========================================="

        PIDS=()
        PID_METHODS=()

        for METHOD in "${METHODS[@]}"; do
            # Same location the sample-only step wrote to: reusing it keeps
            # jsonl/SD-file discovery and output co-located.
            SAMPLES_DIR="${SAMPLES_BASE_DIR}/${MOL_NAME}/replicate_${REP}/${METHOD}/Results_${STRETCH_TAG}_stretch"
            if [ ! -d "$SAMPLES_DIR" ]; then
                echo "[$METHOD] WARNING: $SAMPLES_DIR not found, skipping (sample-only sweep may still be running)"
                SKIPPED=$(( SKIPPED + 1 ))
                continue
            fi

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

            METHOD_LOG="logs/n2_stable_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_${MOL_NAME}_rep${REP}_${METHOD}_pp_local.out"

            echo "[$METHOD] ${N_SDS} SD file(s), ${N_JSONL} jsonl  n_jobs=$N_JOBS x nparal=$NPARAL -> $METHOD_LOG"

            python3 experiments/parameter_sweep_naive_grid_search.py \
                --molecule-input "$MOLECULE" \
                --csf-active-spaces "[[0,9]]" \
                --lowest-mo-ucsf "0" --highest-mo-ucsf "9" \
                "${SENIORITY_ARGS[@]}" \
                --shots "$SHOTS" \
                --split-spins false --enrich-samples true --avo false \
                --pair-amplitude-source "en-csf" --theta-ref-seniority "0" \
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

        echo "--- waiting for all methods in replicate $REP / geometry '$MOL_NAME' ---"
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
echo "All replicates/geometries finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
