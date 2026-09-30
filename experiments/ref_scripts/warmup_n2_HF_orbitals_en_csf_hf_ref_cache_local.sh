#!/bin/bash
set -uo pipefail

# ============================================================
# N2 10o/10e, plain canonical-HF orbital frame (no orbital rotation), three
# stretch-distance geometries (1.10, 1.50, 2.50 A), EN-PER-CSF
# pair-amplitude-source with a LITERAL-HF psi_ref -- cache warm-up, LOCAL
# (non-SLURM) script. Sibling of warmup_n2_HF_orbitals_cache_local.sh (the
# plain "mp2" condition) and of
# warmup_fe2s2_CASSCF_orbitals_en_per_csf_orbene_cache_local.sh (en-csf on
# Fe2S2, but with the default seniority-Omega_max DIAGONALIZED reference) --
# same molecules/cache dir/seniority target as the former, same
# pair_amplitude_source as the latter, but --theta_ref_hf instead of a
# diagonalized --theta_ref_seniority sector.
#
# Hamiltonians: hamiltonians/N2_at_different_stretch_distances/10o/
# minimal_examples_no_cheating_orbenes/ -- same FCIDUMPs every other N2
# condition in this family uses, so the CSF-level cache entries (keyed on
# molecule fingerprint/active-space/seniority only) are already warm from
# warmup_n2_HF_orbitals_cache_local.sh; this warm-up only needs to populate
# the UCSF level for pair_amplitude_source=en-csf/theta_ref_hf=True, a key
# no prior run has touched.
#
# DEPRECATED -- DO NOT USE FOR NEW RUNS. --theta_ref_hf's
# build_hf_reference_state now raises DeprecationWarning. Since the psi_ref
# space-consistency fix, --theta-ref-seniority 0 produces the SAME single
# HF/Aufbau determinant for a canonical-HF frame (it no longer diagonalizes
# below Omega_max), and it does so with a real generate_CASCI_space
# determinant index -- which this path lacks, so compute_per_csf_thetas'
# is_ref_csf check never matches psi_ref here and psi_ref's own pair
# excitations never reach the direct tier. Use
# warmup_n2_HF_orbitals_en_csf_sen0_ref_cache_local.sh instead. Kept only to
# reproduce runs already published against this key. Everything below
# describes the ORIGINAL intent, when the sen0 path still diagonalized.
#
# WHAT --theta_ref_hf CHANGES (see per_csf_thetas.py): the default en-csf
# path (build_seniority_reference_state) diagonalizes H in the FULL
# seniority-Omega_max CSF space to get psi_ref -- for Fe2S2 10e/10o that is
# 252 determinants, cheap enough to not think twice about. --theta_ref_hf
# (build_hf_reference_state) skips that diagonalization entirely: psi_ref is
# the single literal closed-shell HF/Aufbau determinant (core + the lowest
# nelact/2 active orbitals doubly occupied, everything else empty), assuming
# canonical-HF-ordered orbitals -- exactly what this N2 FCIDUMP frame is (no
# CASSCF/DMRG rotation), unlike Fe2S2's CASSCF frame where "HF" isn't even a
# well-defined single determinant. Cheaper (no Hmat build/diagonalization: E_ref
# is a single Helm_between_CSFs call) AND a qualitatively different reference
# (seniority 0, one determinant, vs seniority 10, 252 determinants) -- these
# are two distinct scientific choices of psi_ref, not two implementations of
# the same one.
#
# WHY THE TIER SPLIT LOOKS DIFFERENT HERE THAN ON FE2S2: H is two-body, so
# <psi_ref|H|X> is exactly zero unless X is within seniority +/-4 of
# ref_sen. With ref_sen=0 that's seniority 0/2/4 -- CSFs there can land
# `direct`; seniority 6 CSFs (this warm-up's ceiling, see --max-seniority
# below) are two-body-disconnected from HF and must borrow a `donor` angle
# from the seniority 2/4 CSFs that ARE connected (per_csf_thetas.py's
# connected_donor_seniorities donates from ref_sen+2/+4 as well as -2/-4 --
# needed here, since ref_sen=0 has nothing below to donate from). Any
# (CSF,i,a) with no such donor either falls to `pool` (arctan of the MP2
# pool amplitude). Every run reports its own split on stderr:
#
#     [THETA] direct=... donor=... pool=... ref_sen=0 ref_ndets=1 E_ref=... source=...
#
# --orbene-source "diag_h1": same reasoning as the Fe2S2 en-csf warm-up --
# "en-csf" never uses orbene for the actual rotation angle (that comes from
# c1/c2 against psi_ref); orbene only feeds the internal MP2 pool used for
# CANDIDATE (i,a) generation, where only pool membership matters (thetas are
# re-derived per CSF). With --mp2_ampld_thrsh at its 0.0 default nothing is
# thresholded out, so membership is orbene-independent and diag_h1 (cheapest
# path, no sidecar dependency) is safe here exactly as it is for Fe2S2.
#
# --avo is INCOMPATIBLE with en-csf (main.py and the sweep driver's
# validate_config both reject the combination) -- --avo false below, not
# swept.
#
# --supplement-en-by-mp2 is DELIBERATELY OMITTED (its default, "false", is
# used): a (CSF,i,a) with no direct EN signal and no donor either (`pool`
# tier) gets theta=0.0, not arctan(the plain MP2 pair amplitude). The old
# always-on MP2 fallback substituted a DIFFERENT perturbation theory's
# answer for a quantity that was supposed to come from EN-PT relative to
# psi_ref, with no derivation connecting the two -- see
# per_csf_thetas.compute_per_csf_thetas's docstring. Pass
# --supplement-en-by-mp2 "true" only to reproduce the old (pre-fix) behavior
# for an explicit before/after comparison.
#
# csf_ucsf_cache.py's UCSF-level key includes pair_amplitude_source and
# theta_ref_seniority (which carries the string "hf" here, not an int -- see
# main.py's theta_ref_seniority resolution) in ucsf_cache_key, so this
# condition gets its own fresh UCSF entries under the SAME shared cache dir
# -- it cannot collide with or silently reuse the mp2/en/diagonalized-en-csf
# conditions' cached UCSFs.
#
# Run this ONCE, to completion, BEFORE running a sample-only sweep that uses
# --pair_amplitude_source en-csf --theta_ref_hf on these three geometries
# (e.g. run_n2_HF_orbitals_en_csf_hf_ref_qsense_amp_ablation_sample_only_local.sh):
#
#   ./warmup_n2_HF_orbitals_en_csf_hf_ref_cache_local.sh
#   ./run_n2_HF_orbitals_en_csf_hf_ref_qsense_amp_ablation_sample_only_local.sh
#
# WHY THIS STEP EXISTS: see warmup_n2_HF_orbitals_cache_local.sh -- same
# rationale (shared on-disk cache, safe-but-wasteful cold-cache race across
# concurrent sweep workers; priming every key once here avoids it). It
# matters more here than for mp2/en: every cold UCSF build also pays for the
# per-CSF theta computation (c1/c2 evaluation + donor-table build) on top of
# the usual pair-selection cost.
#
# --sample-only with the smallest --shots value: cheap, just primes the
# cache rather than producing usable results.
#
# --export-pair-amplitudes: writes the global (i,a) pair-amplitude pool and
# each CSF's selected-pair/theta/tier table to CSV (main.py's
# write_pair_amplitude_pool / write_csf_pair_selection), landing in each
# geometry's --output-dir alongside the sampled-SDs file. This ONLY happens
# on a cache MISS (main.py skips it and warns on a hit, since the exporting
# generator function is never called for a cached result) -- which is
# exactly this warm-up, the one time these UCSF keys are ever built from
# scratch. Bake it in here rather than as a separate follow-up run: a
# second, uncached, --export-pair-amplitudes-only invocation would just
# redo the same ucsf_generation cost this warm-up already pays. Consumed by
# experiments/N2_sweep/n2_pair_amplitude_investigation/'s comparison
# script (HF-literal vs the sen0-diagonalized sibling condition).
#
# Seniority: only max_seniority=6 is tested here, matching
# warmup_n2_HF_orbitals_cache_local.sh (this warm-up populates the SAME
# molecule/active-space/seniority CSF-cache keys; only the UCSF level is new).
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

# -- local core count (override with CORES=<n> ./warmup_n2_HF_orbitals_en_csf_hf_ref_cache_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- FCIDUMP frames: plain canonical HF orbitals (--no_cheating, no
# --allow_uhf), three N2 stretch distances --------------------------------
HAM_DIR="hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes"

# Single seniority target for this whole warm-up (matches
# warmup_n2_HF_orbitals_cache_local.sh).
SENIORITY_ARGS=(--max-seniority "6")

# -- thread pins: BLAS=1, NumPy=1, PyCI build pool=1 (same rationale as the
# Fe2S2 warmup script -- PYCI_NUM_THREADS is not OMP-governed and defaults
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

CACHE_DIR="experiments/N2_sweep/ucsf_cache"
mkdir -p "$CACHE_DIR" logs

echo "=========================================="
echo "N2 plain-HF-orbital, EN-PER-CSF literal-HF-reference cache warm-up (local)"
echo "Geometries: n2_1_10 n2_1_50 n2_2_50"
echo "Seniority: max-seniority 6 (only)"
echo "Cores available: $CORES"
echo "Cache dir: $CACHE_DIR"
echo "psi_ref: literal HF/Aufbau determinant (seniority 0, no diagonalization)"
echo "=========================================="

OVERALL_OK=0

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

    OUTPUT_DIR="experiments/N2_sweep/_cache_warmup/HF_orbitals_en_csf_hf_ref_${MOL_NAME}"
    mkdir -p "$OUTPUT_DIR"

    echo ""
    echo "--- Geometry: $MOL_NAME (${SENIORITY_ARGS[*]}) ---"

    python3 experiments/parameter_sweep_naive_grid_search.py \
        --molecule-input "$MOLECULE" \
        --csf-active-spaces "[[0,9]]" \
        --lowest-mo-ucsf "0" --highest-mo-ucsf "9" \
        "${SENIORITY_ARGS[@]}" \
        --shots "1000" \
        --sample-only \
        --split-spins false --enrich-samples true --avo false \
        --pair-amplitude-source "en-csf" --theta-ref-hf "true" \
        --output-dir "$OUTPUT_DIR" \
        --n-jobs "1" --nparal "$CORES" \
        --seed "42" \
        --orbene-source "diag_h1" \
        --cache-dir "$CACHE_DIR" \
        --export-pair-amplitudes \
        2>&1 | tee "logs/n2_HF_orbitals_en_csf_hf_ref_cache_warmup_${MOL_NAME}_local.out"

    CODE=${PIPESTATUS[0]}
    echo "--- Geometry '$MOL_NAME' finished -- exit $CODE ---"
    (( CODE != 0 )) && OVERALL_OK=$CODE
done

echo ""
echo "--- [THETA] tier splits observed during warm-up ---"
grep -h "\[THETA\]" logs/n2_HF_orbitals_en_csf_hf_ref_cache_warmup_*_local.out 2>/dev/null \
    | sort -u || echo "(none found -- check the logs above for errors)"

echo "=========================================="
echo "Cache warm-up finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
