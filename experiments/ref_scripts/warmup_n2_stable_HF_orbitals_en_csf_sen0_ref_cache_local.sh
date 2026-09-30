#!/bin/bash
set -uo pipefail

# ============================================================
# STABLE-HF HAMILTONIANS: copy of warmup_n2_HF_orbitals_en_csf_sen0_ref_cache_local.sh,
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
# N2 10o/10e, plain canonical-HF orbital frame (no orbital rotation), three
# stretch-distance geometries (1.10, 1.50, 2.50 A), EN-PER-CSF
# pair-amplitude-source with a SENIORITY-0 psi_ref -- cache
# warm-up, LOCAL (non-SLURM) script. Sibling of
# warmup_n2_HF_orbitals_en_csf_hf_ref_cache_local.sh -- SAME molecules/cache
# dir/seniority target/pair_amplitude_source, differing ONLY in
# --theta-ref-seniority "0" instead of --theta-ref-hf "true". This pair
# exists to compare the two seniority-0-adjacent psi_ref choices directly:
#
#   --theta-ref-hf         psi_ref = the single literal closed-shell
#                           HF/Aufbau determinant. No diagonalization: E_ref
#                           is one Helm_between_CSFs call. (per_csf_thetas.py
#                           build_hf_reference_state)
#   --theta-ref-seniority 0  psi_ref = the single lowest-diagonal-energy CSF
#                           of the seniority-0 sector, which for this
#                           canonical-HF frame IS the closed-shell HF/Aufbau
#                           determinant. NO diagonalization happens below
#                           Omega_max (measured: ref_ndets=1,
#                           psi_ref_construction 0.000s). Fe2S2's default
#                           en-csf condition still diagonalizes, because it
#                           sits at the OPPOSITE end of the ladder
#                           (ref_sen=Omega_max=10, 42 spin couplings, 252
#                           determinants) where that is safe.
#                           (per_csf_thetas.py build_seniority_reference_state)
#
# HISTORICAL NOTE -- THIS COMPARISON IS NOW MOOT. The two options above were
# genuinely different references when this script pair was written, and
# comparing them was the whole point. They are now numerically IDENTICAL for
# a canonical-HF frame: build_seniority_reference_state no longer
# diagonalizes below Omega_max, because a multi-CSF seniority-0 psi_ref
# shares support with the sampled seniority-0 CSFs (pair excitations preserve
# seniority, so a sampled CSF's excited partner lands back inside psi_ref's
# span, breaking the "X is external to psi_ref" assumption RSPT's c1/c2
# need). It picks the single lowest-diagonal-energy CSF instead, which at
# seniority 0 is the Aufbau determinant -- exactly what --theta-ref-hf
# builds.
#
# Prefer --theta-ref-seniority 0. --theta-ref-hf is DEPRECATED
# (build_hf_reference_state raises DeprecationWarning) and is the worse of
# the two paths even though the determinant is the same: it hand-builds
# psi_ref with a placeholder determinant index, so compute_per_csf_thetas'
# is_ref_csf check never matches it and psi_ref's own pair excitations never
# reach the direct tier. Both are still seniority-0 references, so
# `connected_donor_seniorities` donates from ref_sen+2/+4 either way.
#
# Measured [THETA] from the ORIGINAL (saddle-point) warm-up -- NOT this one;
# n2_1_50/n2_2_50 E_ref will differ here (see the stable-HF header above):
#   n2_1_10  direct=32  donor=3061  pool=0  discarded=382  E_ref=-108.9537962409
#   n2_1_50  direct=36  donor=3245  pool=0  discarded=194  E_ref=-108.6775138415
#   n2_2_50  direct=58  donor=3223  pool=0  discarded=194  E_ref=-108.1197533876
#
# Hamiltonians: hamiltonians/N2_at_different_stretch_distances/10o/
# minimal_example_no_cheating_orbenes_ensure_local_HF_stability/ -- same FCIDUMPs every other N2
# condition in this family uses, so the CSF-level cache entries are already
# warm; this warm-up only needs to populate the UCSF level for
# pair_amplitude_source=en-csf/theta_ref_seniority=0, a key no prior run has
# touched (distinct from theta_ref_seniority="hf", the sibling script's key).
#
# --orbene-source "diag_h1": same reasoning as the HF-ref and Fe2S2 en-csf
# warm-ups -- en-csf never uses orbene for the actual rotation angle; it only
# feeds the internal MP2 pool used for CANDIDATE (i,a) generation, where only
# pool membership matters. diag_h1 is the cheapest path, no sidecar needed.
#
# --avo is INCOMPATIBLE with en-csf -- --avo false below, not swept.
#
# --supplement-en-by-mp2 is DELIBERATELY OMITTED (its default, "false", is
# used) -- see warmup_n2_HF_orbitals_en_csf_hf_ref_cache_local.sh's comment
# on this flag for the full rationale: theta=0.0 for `pool`-tier pairs
# instead of the old always-on arctan(MP2 amplitude) fallback.
#
# csf_ucsf_cache.py's UCSF-level key includes pair_amplitude_source and
# theta_ref_seniority (an int here, 0 -- vs the string "hf" in the sibling
# script) in ucsf_cache_key, so this condition gets its own fresh UCSF
# entries under the SAME shared cache dir and cannot collide with the
# hf/mp2/en/diagonalized-Omega_max-en-csf conditions' cached UCSFs.
#
# Run this ONCE, to completion, BEFORE running a sample-only sweep that uses
# --pair_amplitude_source en-csf --theta_ref_seniority 0 on these three
# stable-HF geometries:
#
#   ./warmup_n2_stable_HF_orbitals_en_csf_sen0_ref_cache_local.sh
#   then either/both ablations (sample-only, then its pp):
#   ./run_n2_stable_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_{sample_only_local,pp}.sh
#   ./run_n2_stable_HF_orbitals_en_csf_sen0_ref_en_bandit_goodturing_ablation_{sample_only_local,pp}.sh
#
# NOTE: n2_1_10 is a cache HIT (byte-identical FCIDUMP, already warm from
# the original sen0 warm-up), so its --export-pair-amplitudes tables are NOT
# rewritten here -- the original condition's n2_1_10 tables are the same.
#
# WHY THIS STEP EXISTS: see warmup_n2_HF_orbitals_cache_local.sh -- same
# rationale (shared on-disk cache, safe-but-wasteful cold-cache race across
# concurrent sweep workers; priming every key once here avoids it). The
# psi_ref build itself is now free -- no diagonalization below Omega_max,
# measured psi_ref_construction: 0.000s. What this actually primes is the
# UCSF level, measured at 72-75s per geometry on a cache miss.
#
# --sample-only with the smallest --shots value: cheap, just primes the
# cache rather than producing usable results.
#
# --export-pair-amplitudes: see warmup_n2_HF_orbitals_en_csf_hf_ref_cache_local.sh's
# comment on this flag -- same rationale, same cache-miss-only caveat, baked
# into this warm-up for the same reason (this is the one time the sen0-ref
# UCSF keys are ever built from scratch). Consumed by
# experiments/N2_sweep/n2_pair_amplitude_investigation/'s comparison script.
#
# Seniority: only max_seniority=6 is tested here, matching
# warmup_n2_HF_orbitals_cache_local.sh and the HF-ref sibling.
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

# -- local core count (override with CORES=<n> ./warmup_n2_stable_HF_orbitals_en_csf_sen0_ref_cache_local.sh) --
if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then
        CORES=$(sysctl -n hw.ncpu)          # macOS
    else
        CORES=$(nproc)                       # Linux
    fi
fi

# -- FCIDUMP frames: plain canonical HF orbitals (--no_cheating, no
# --allow_uhf), three N2 stretch distances --------------------------------
HAM_DIR="hamiltonians/N2_at_different_stretch_distances/10o/minimal_example_no_cheating_orbenes_ensure_local_HF_stability"

# Single seniority target for this whole warm-up (matches
# warmup_n2_HF_orbitals_cache_local.sh and the HF-ref sibling).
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
echo "N2 STABLE-HF-orbital, EN-PER-CSF seniority-0-reference cache warm-up (local)"
echo "Geometries: n2_1_10 n2_1_50 n2_2_50"
echo "Seniority: max-seniority 6 (only)"
echo "Cores available: $CORES"
echo "Cache dir: $CACHE_DIR"
echo "psi_ref: single lowest-diagonal-energy seniority-0 CSF = the HF/Aufbau determinant (1 det)"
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

    OUTPUT_DIR="experiments/N2_sweep/_cache_warmup/stable_HF_orbitals_en_csf_sen0_ref_${MOL_NAME}"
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
        --pair-amplitude-source "en-csf" --theta-ref-seniority "0" \
        --output-dir "$OUTPUT_DIR" \
        --n-jobs "1" --nparal "$CORES" \
        --seed "42" \
        --orbene-source "diag_h1" \
        --cache-dir "$CACHE_DIR" \
        --export-pair-amplitudes \
        2>&1 | tee "logs/n2_stable_HF_orbitals_en_csf_sen0_ref_cache_warmup_${MOL_NAME}_local.out"

    CODE=${PIPESTATUS[0]}
    echo "--- Geometry '$MOL_NAME' finished -- exit $CODE ---"
    (( CODE != 0 )) && OVERALL_OK=$CODE
done

echo ""
echo "--- [THETA] tier splits observed during warm-up ---"
grep -h "\[THETA\]" logs/n2_stable_HF_orbitals_en_csf_sen0_ref_cache_warmup_*_local.out 2>/dev/null \
    | sort -u || echo "(none found -- check the logs above for errors)"

echo "=========================================="
echo "Cache warm-up finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
