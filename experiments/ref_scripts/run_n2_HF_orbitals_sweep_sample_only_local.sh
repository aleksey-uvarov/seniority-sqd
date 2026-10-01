#!/bin/bash
set -uo pipefail

# ============================================================
# N2 10o/10e, plain canonical-HF orbital frame (no orbital rotation),
# three stretch-distance geometries (1.10, 1.50, 2.50 A), full parameter
# sweep -- LOCAL (non-SLURM) script, modeled on
# run_n2_dmrg_ref_sweep_local.sh.
#
# Hamiltonians: hamiltonians/N2_at_different_stretch_distances/10o/
# minimal_examples_no_cheating_orbenes/ -- generated via
# make_fcidump_and_ccsd.py --no_cheating (default RHF behavior, no
# --allow_uhf; see convergence_warnings.log in that directory). 1.50 A and
# 2.50 A both have an externally unstable RHF reference, and 2.50 A's CCSD
# did not converge in 200 cycles -- this sweep only consumes the FCIDUMP +
# orbene sidecar (CSF/UCSF generation + sampling), not the CCSD amplitudes,
# so those caveats don't block it, but are worth remembering when
# interpreting results at those two geometries.
#
# MUST run after warmup_n2_HF_orbitals_cache_local.sh has completed for
# all three geometries (they share one cache dir keyed on
# molecule/active-space/seniority):
#
#   ./warmup_n2_HF_orbitals_cache_local.sh
#   ./run_n2_HF_orbitals_sweep_local.sh
#
# Unlike the Fe2S2 sweep (2 seniority branches x 5 replicates), this
# sweep is 3 geometries x REPLICATES, all at a single fixed seniority
# setting (--max-seniority 6, matching warmup_n2_HF_orbitals_cache_local.sh).
# The REP/geometry tasks run SEQUENTIALLY, one after another; within each
# task the 4 methods (uniform baseline + adaptive scorers en /
# en_bandit_loo / en_bandit_block) still run as parallel background
# processes, sharing this machine's cores (CORES_PER_METHOD = CORES/4).
#
# RUNTIME WARNING: the default grid below (5 shot values x 2 adaptive
# round counts x 2 bandit windows x 5 replicates x 3 geometries x 4
# methods) can take a long time on a laptop. Overrides for a
# smaller/faster local run (see variables below):
#
#   REPLICATES=1 SHOTS="1000,10000,100000" ./run_n2_HF_orbitals_sweep_local.sh
#
# RESUME: the grid script skips cells already present in each
# method's JSONL; cache lookups skip already-cached
# (molecule, active-space, seniority) keys. Safe to re-run/interrupt.
#
# NOTE: uses MOL_IDX + a case statement (not bash associative arrays)
# because macOS's default /bin/bash is 3.2, which predates `declare -A`.
# ============================================================

# Two levels up: this script lives in experiments/ref_scripts/.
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

# -- local core count (override with CORES=<n> ./run_n2_HF_orbitals_sweep_sample_only_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- replicate count and shot grid (override via env vars, e.g. for a quick
# local smoke test: REPLICATES=1 SHOTS="1000,10000" ./run_n2_HF_orbitals_sweep_local.sh) --
REPLICATES="${REPLICATES:-5}"
SHOTS="${SHOTS:-10000,100000,1000000,10000000}"
NROUNDS_ADAPT="${NROUNDS_ADAPT:-3,9}"
WINDOWS="${WINDOWS:-1}"
BETAS="${BETAS:-0.0}"
SAMPLE_ONLY_ARGS=(--sample-only)

# -- FCIDUMP frames: must match warmup_n2_HF_orbitals_cache_local.sh exactly
# (same shared cache dir, keyed on molecule fingerprint) ---------------------
HAM_DIR="hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes"

# Single seniority target for this whole sweep (matches the warm-up script).
SENIORITY_ARGS=(--max-seniority "6")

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

CACHE_DIR="experiments/N2_sweep/ucsf_cache"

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
echo "N2 plain-HF-orbital sweep (local)"
echo "Geometries: n2_1_10 n2_1_50 n2_2_50"
echo "Seniority: max-seniority 6 (only)"
echo "Cores available: $CORES   Cores per method: $CORES_PER_METHOD"
echo "Replicates: $REPLICATES   Shots: $SHOTS"
echo "Adaptive rounds: $NROUNDS_ADAPT   Windows: $WINDOWS   Betas: $BETAS"
echo "Tasks to run: $(( REPLICATES * 3 )) (geometries x replicates), sequentially"
echo "=========================================="

OVERALL_OK=0

for (( REP=1; REP<=REPLICATES; REP++ )); do
    for MOL_IDX in 0 1 2; do

        case "$MOL_IDX" in
            0) MOL_NAME="n2_1_10"
               MOLECULE="$HAM_DIR/n2_1_10_ccpvdz_10o10e_FCIDUMP"
               ;;
            1) MOL_NAME="n2_1_50"
               MOLECULE="$HAM_DIR/n2_1_50_ccpvdz_10o10e_FCIDUMP"
               ;;
            2) MOL_NAME="n2_2_50"
               MOLECULE="$HAM_DIR/n2_2_50_ccpvdz_10o10e_FCIDUMP"
               ;;
        esac
        # Explicit --orbene-input (not just --orbene-source sidecar) even though
        # make_fcidump_and_ccsd.py's naming ("<FCIDUMP path>_mo_energy.npy")
        # already matches what main.py's _resolve_sidecar_path would auto-find:
        # pointing at the exact file is the belt-and-suspenders guarantee that
        # this always uses the precomputed exact orbene, never a silently
        # recomputed proxy -- --orbene-source sidecar alone still errors if
        # nothing is found, but an explicit path doesn't depend on the naming
        # convention staying in sync if either side ever changes.
        ORBENE_INPUT="${MOLECULE}_mo_energy.npy"
        ORBENE_ARGS=(--orbene-input "$ORBENE_INPUT")

        RANDOM_SEED=$(random_seed)

        echo ""
        echo "=========================================="
        echo "Replicate $REP / $REPLICATES -- geometry '$MOL_NAME'   Seed: $RANDOM_SEED"
        echo "Started: $(date)"
        echo "=========================================="

        PIDS=()

        for METHOD in "${METHODS[@]}"; do

            OUTPUT_DIR="experiments/N2_sweep/HF_orbitals_sample-only/${MOL_NAME}/replicate_${REP}/${METHOD}"
            mkdir -p "$OUTPUT_DIR"

            # Per-method cells/distance and n_jobs target -- same cost-model targets
            # as the Fe2S2 sweep script (construction- vs scoring-bound rationale
            # doesn't change locally). No seniority factor here (unlike Fe2S2's
            # N_SEN) since only a single --max-seniority value is swept.
            case "$METHOD" in
                uniform)
                    METHOD_ARGS=()
                    CELLS_PER_DIST=$N_SHOTS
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
                    CELLS_PER_DIST=$(( N_SHOTS * N_ROUNDS ))
                    N_JOBS_TARGET=10
                    ;;
                en_bandit_loo)
                    METHOD_ARGS=(--adaptive-sampling "true" --adaptive-sampling-scorer en_bandit_loo
                                 --exploration 0.0 --adaptation 1.0
                                 --adaptive-n-rounds "$NROUNDS_ADAPT"
                                 --en-bandit-window "$WINDOWS" --en-bandit-beta "$BETAS"
                                 --export-round-history)
                    CELLS_PER_DIST=$(( N_SHOTS * N_ROUNDS * N_WIN * N_BETA ))
                    N_JOBS_TARGET=10
                    ;;
                en_bandit_block)
                    METHOD_ARGS=(--adaptive-sampling "true" --adaptive-sampling-scorer en_bandit_block
                                 --exploration 0.0 --adaptation 1.0
                                 --adaptive-n-rounds "$NROUNDS_ADAPT"
                                 --en-bandit-window "$WINDOWS" --en-bandit-beta "$BETAS"
                                 --export-round-history)
                    CELLS_PER_DIST=$(( N_SHOTS * N_ROUNDS * N_WIN * N_BETA ))
                    N_JOBS_TARGET=32
                    ;;
                *) echo "ERROR: unknown method '$METHOD'"; exit 1 ;;
            esac

            N_JOBS=$(( N_JOBS_TARGET < CELLS_PER_DIST ? N_JOBS_TARGET : CELLS_PER_DIST ))
            # Cap to the actual local core budget -- N_JOBS_TARGET (5/10/10/32) was
            # sized for a full cluster node, where CORES_PER_METHOD comfortably
            # exceeds every target so this never binds. On a laptop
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
            METHOD_LOG="logs/n2_HF_orbitals_${MOL_NAME}_rep${REP}_${METHOD}_local.out"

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
                "${SAMPLE_ONLY_ARGS[@]}" \
                "${METHOD_ARGS[@]+"${METHOD_ARGS[@]}"}" \
                > "$METHOD_LOG" 2>&1 &

            PIDS+=($!)
            echo "[$METHOD] PID $!"
        done

        echo "--- waiting for all methods in replicate $REP / geometry '$MOL_NAME' ---"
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
echo "All replicates/geometries finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
