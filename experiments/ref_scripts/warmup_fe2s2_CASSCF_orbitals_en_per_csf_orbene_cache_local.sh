#!/bin/bash
set -uo pipefail

# ============================================================
# Fe2S2 10o/10e, native CASSCF orbital frame (no orbital rotation),
# EN-PER-CSF pair-amplitude-source A/B condition -- cache warm-up, LOCAL
# (non-SLURM) script. Sibling of
# warmup_fe2s2_CASSCF_orbitals_en_pair_source_cache_local.sh (the "en"
# condition) -- same molecule, same cache dir, same seniority branches; the
# only difference is --pair-amplitude-source "en-csf" (plus the reference
# sector it implies, see below).
#
# Hamiltonian: hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827 --
# the SAME native-CASSCF-order FCIDUMP every other condition in this family
# uses, so the CSF-level cache entries (keyed on molecule fingerprint/
# active-space/seniority only) are already warm from those runs; this warm-up
# only needs to populate the UCSF level.
#
# WHAT "en-csf" CHANGES (see per_csf_thetas.py):
# "mp2" and "en" both assign ONE rotation angle per (i,a) orbital pair, shared
# by every CSF -- per-CSF variation comes only from WHICH pairs are selected,
# never from how far each CSF is rotated. "en-csf" instead computes a separate
# angle for every (CSF, i, a) from two Epstein-Nesbet first-order coefficients
# taken against a high-seniority reference state psi_ref:
#
#     c1 = <psi_ref|H|Phi>      / (E_ref - <Phi|H|Phi>)
#     c2 = <psi_ref|H|Phi^(ia)> / (E_ref - <Phi^(ia)|H|Phi^(ia)>)
#     theta = atan2(c2*sign(c1), |c1|)
#
# It also passes the ratio through atan2 rather than using the amplitude
# directly as an angle, so the near-degeneracy clipping the mp2/en paths need
# (_clip_near_degenerate_amplitude in utilcsf.py) is unreachable for angles
# that come out of this formula.
#
# psi_ref is the lowest eigenvector of H in the FULL spin-adapted
# seniority-10 CSF space -- for 10e/10o that is 42 genealogical singlet
# couplings over one orbital-occupation pattern, 252 determinants. Built once
# per run (~17 s at nparal=12 on this molecule) and folded into the cached
# UCSFs. --theta-ref-seniority is left unset, which resolves to the maximum
# attainable seniority of the CSF active space, i.e. 10 here.
#
# WHY THE TIER SPLIT MATTERS: H is a two-body operator, so <psi_ref|H|X> is
# identically zero unless X is within a double excitation of psi_ref. With
# psi_ref at seniority 10 that makes c1 = c2 = 0 EXACTLY for every CSF more
# than rank 2 away -- which for 10e/10o is the entire seniority <= 4 sector.
# Those angles are borrowed from the connected (seniority 8/6) CSFs admitting
# the same (i,a) instead of derived, and a handful may fall through to the MP2
# pool value. Every run therefore reports its own split on stderr:
#
#     [THETA] direct=... donor=... pool=... ref_sen=10 ref_ndets=252 E_ref=... source=...
#
# Read any energy comparison against the "en"/"mp2" conditions together with
# that split, or the PT2 formula and the donor-reuse heuristic cannot be told
# apart. The split is persisted in the UCSF cache manifest and re-emitted with
# source=cache on a hit, so it is present on every run, not just cold ones.
#
# --orbene-source "diag_h1": NOTE THIS IS NOT THE SAME THROWAWAY IT IS FOR
# "en". pair_amplitude_source="en" never reads orbene at all. "en-csf" DOES:
# it uses the MP2 pool internally for candidate (i,a) generation -- the widest
# pool, and the right one, since only pool MEMBERSHIP matters (the amplitudes
# are re-derived per CSF). With --mp2-ampld-thrsh at its 0.0 default nothing
# is thresholded out, so membership is orbene-independent and orbene reaches
# the result only through the `pool` fallback tier and the exactly-degenerate
# -pair branch of prepare_mp2_amplitudes_actmo. Keeping "diag_h1" matches the
# sibling "en" script (cheapest path, no sidecar needed) and keeps the A/B
# honest; if the `pool` count in the [THETA] line is ever a large fraction of
# the total, revisit this choice.
#
# WHY NOT THE "en" POOL: prepare_en_amplitudes_actmo only proposes pairs whose
# hole orbital is doubly occupied in the closed-shell Aufbau determinant --
# exactly the pairs that do NOT matter when dressing high-seniority CSFs,
# whose doubly-occupied orbitals are elsewhere. Using it would silently starve
# the very sectors this condition exists to improve.
#
# --avo is INCOMPATIBLE with en-csf and both main.py and the sweep driver's
# validate_config reject the combination: AVO already optimizes theta
# variationally per (CSF, pair) with BFGS, so a perturbative theta would only
# replace its initial guess -- a different experiment. --avo false below.
#
# csf_ucsf_cache.py's UCSF-level key includes BOTH pair_amplitude_source and
# theta_ref_seniority (ucsf_cache_key), so this condition gets its own fresh
# UCSF entries under the SAME shared cache dir -- it cannot collide with or
# silently reuse the mp2/en/broken-orbene conditions' cached UCSFs, and two
# en-csf runs with different reference sectors cannot collide with each other.
#
# Run this ONCE, to completion, BEFORE running
# run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_sample_only_local.sh:
#
#   ./warmup_fe2s2_CASSCF_orbitals_en_per_csf_orbene_cache_local.sh
#   ./run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_sample_only_local.sh
#
# WHY THIS STEP EXISTS: see warmup_fe2s2_CASSF_orbitals_cache_local.sh --
# same rationale (shared on-disk cache, safe-but-wasteful cold-cache race
# across concurrent sweep workers; priming every key once here avoids it).
# It matters more here than for the cheaper conditions: every cold UCSF build
# also pays for the psi_ref diagonalization and the donor-table sweep.
#
# --sample-only with the smallest --shots value: cheap, just primes the
# cache rather than producing usable results.
#
# 2 seniority branches, run sequentially (no SLURM array here) -- same as
# the sibling warm-ups:
#   all_sectors: --max-seniority "10"            (full 0..10 space, untruncated)
#   explicit:    --seniorities-sets '[[8,10],[6,8,10]]'
#
# NOTE the explicit branch is where en-csf should look best on paper: its
# sectors are all rank <= 2 from psi_ref, so they are dominated by `direct`
# angles rather than borrowed ones. Expect the all_sectors branch to be
# donor-heavy by comparison -- that contrast is the point of running both.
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

# -- local core count (override with CORES=<n> ./warmup_fe2s2_CASSCF_orbitals_en_per_csf_orbene_cache_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- FCIDUMP frame: native CASSCF orbitals (no rotation), same file the
# ROHF(S=5)/broken-orbene/en conditions use ------------------------------
MOLECULE="hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827"

# -- thread pins: BLAS=1, NumPy=1, PyCI build pool=1 (same rationale as the
# cluster warmup script -- PYCI_NUM_THREADS is not OMP-governed and defaults
# to all cores per diagonalize_fn call if left unset) -----------------------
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
mkdir -p "$CACHE_DIR" logs

echo "=========================================="
echo "Fe2S2 CASSCF-orbital, EN-PER-CSF pair-amplitude-source cache warm-up (local)"
echo "Molecule: $MOLECULE"
echo "Cores available: $CORES"
echo "Cache dir: $CACHE_DIR"
echo "psi_ref: seniority 10 CSF-space ground state (auto-resolved)"
echo "=========================================="

OVERALL_OK=0

for BRANCH_IDX in 0 1; do
    case "$BRANCH_IDX" in
        0) BRANCH_NAME="all_sectors"
           # 10o10e's full CSF active space has max_unpaired=10, so max_seniority
           # "10" generates the complete, untruncated 0/2/4/6/8/10 seniority space
           # in a single main.py invocation -- the "sample from all 10 seniority
           # sectors" baseline. Also the donor-heavy branch: seniority 0/2/4 are
           # rank >= 3 from psi_ref and cannot couple to it.
           SENIORITY_ARGS=(--max-seniority "10")
           N_SEN=1
           ;;
        1) BRANCH_NAME="explicit"
           # Every sector here is rank <= 2 from a seniority-10 psi_ref, so these
           # should be dominated by `direct` angles.
           SENIORITY_ARGS=(--seniorities-sets '[[8,10],[6,8,10]]')
           N_SEN=2
           ;;
    esac

    N_JOBS=$N_SEN
    NPARAL=$(( CORES / N_JOBS ))
    (( NPARAL < 1 )) && NPARAL=1

    OUTPUT_DIR="experiments/Fe2S2_sweep/_cache_warmup/casscf_orbitals_en_per_csf_orbene_${BRANCH_NAME}"
    mkdir -p "$OUTPUT_DIR"

    echo ""
    echo "--- Branch: $BRANCH_NAME (${SENIORITY_ARGS[*]})   N_SEN=$N_SEN   n_jobs=$N_JOBS x nparal=$NPARAL ---"

    python3 experiments/parameter_sweep_naive_grid_search.py \
        --molecule-input "$MOLECULE" \
        --csf-active-spaces "[[0,9]]" \
        --lowest-mo-ucsf "0" --highest-mo-ucsf "9" \
        "${SENIORITY_ARGS[@]}" \
        --shots "1000" \
        --sample-only \
        --split-spins false --enrich-samples true --avo false \
        --pair-amplitude-source "en-csf" \
        --output-dir "$OUTPUT_DIR" \
        --n-jobs "$N_JOBS" --nparal "$NPARAL" \
        --seed "42" \
        --orbene-source "diag_h1" \
        --cache-dir "$CACHE_DIR" \
        2>&1 | tee "logs/fe2s2_casscf_orbitals_en_per_csf_orbene_cache_warmup_${BRANCH_NAME}_local.out"

    CODE=${PIPESTATUS[0]}
    echo "--- Branch '$BRANCH_NAME' finished -- exit $CODE ---"
    (( CODE != 0 )) && OVERALL_OK=$CODE
done

echo ""
echo "--- [THETA] tier splits observed during warm-up ---"
grep -h "\[THETA\]" logs/fe2s2_casscf_orbitals_en_per_csf_orbene_cache_warmup_*_local.out 2>/dev/null \
    | sort -u || echo "(none found -- check the logs above for errors)"

echo "=========================================="
echo "Cache warm-up finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
