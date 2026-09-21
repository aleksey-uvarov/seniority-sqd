#!/bin/bash
set -uo pipefail

# ============================================================
# N2 10o/10e, plain canonical-HF orbital frame (no orbital rotation), three
# stretch-distance geometries (1.10, 1.50, 2.50 A), EN-PER-CSF
# pair-amplitude-source with a DIAGONALIZED-SENIORITY-0 psi_ref -- cache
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
#   --theta-ref-seniority 0  psi_ref = the LOWEST EIGENVECTOR of H
#                           diagonalized across the FULL seniority-0 CSF
#                           space -- every way to choose which 5 of the 10
#                           active orbitals are doubly occupied, C(10,5) =
#                           252 determinants for this active space (a
#                           doubly-occupied-CI/DOCI-like reference, not a
#                           single determinant). Same machinery Fe2S2's
#                           default en-csf condition uses at the OPPOSITE end
#                           of the seniority ladder (ref_sen=Omega_max=10
#                           there; ref_sen=0 here).
#                           (per_csf_thetas.py build_seniority_reference_state)
#
# Both are still seniority-0 references (so `connected_donor_seniorities`
# donates from ref_sen+2/+4 in both cases, per the bidirectional fix -- see
# warmup_n2_HF_orbitals_en_csf_hf_ref_cache_local.sh's own comment on this),
# but sen0-ref is variationally lower (a 252-determinant CI ground state can
# only be <= the single-determinant HF energy) and has a DIFFERENT exact set
# of nonzero <psi_ref|H|X> couplings (any of the 252 CSFs can couple, not
# just the one HF determinant) -- so the direct/donor/pool tier split and the
# resulting thetas are genuinely different, not two implementations of the
# same reference. Compare their [THETA] summary lines and downstream energies
# side by side.
#
# Hamiltonians: hamiltonians/N2_at_different_stretch_distances/10o/
# minimal_examples_no_cheating_orbenes/ -- same FCIDUMPs every other N2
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
# geometries (e.g.
# run_n2_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample_only_local.sh):
#
#   ./warmup_n2_HF_orbitals_en_csf_sen0_ref_cache_local.sh
#   ./run_n2_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample_only_local.sh
#
# WHY THIS STEP EXISTS: see warmup_n2_HF_orbitals_cache_local.sh -- same
# rationale (shared on-disk cache, safe-but-wasteful cold-cache race across
# concurrent sweep workers; priming every key once here avoids it). Matters
# more here than for the HF-ref sibling: the sen0 psi_ref build diagonalizes
# a real 252x252 Hmat (cheap next to downstream diagonalizations, per
# per_csf_thetas.build_seniority_reference_state's own docstring, but NOT
# the near-zero cost of the single-determinant HF reference).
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

# -- local core count (override with CORES=<n> ./warmup_n2_HF_orbitals_en_csf_sen0_ref_cache_local.sh) --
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
echo "N2 plain-HF-orbital, EN-PER-CSF diagonalized-seniority-0-reference cache warm-up (local)"
echo "Geometries: n2_1_10 n2_1_50 n2_2_50"
echo "Seniority: max-seniority 6 (only)"
echo "Cores available: $CORES"
echo "Cache dir: $CACHE_DIR"
echo "psi_ref: lowest eigenvector of H in the FULL seniority-0 CSF space (252 dets)"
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

    OUTPUT_DIR="experiments/N2_sweep/_cache_warmup/HF_orbitals_en_csf_sen0_ref_${MOL_NAME}"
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
        2>&1 | tee "logs/n2_HF_orbitals_en_csf_sen0_ref_cache_warmup_${MOL_NAME}_local.out"

    CODE=${PIPESTATUS[0]}
    echo "--- Geometry '$MOL_NAME' finished -- exit $CODE ---"
    (( CODE != 0 )) && OVERALL_OK=$CODE
done

echo ""
echo "--- [THETA] tier splits observed during warm-up ---"
grep -h "\[THETA\]" logs/n2_HF_orbitals_en_csf_sen0_ref_cache_warmup_*_local.out 2>/dev/null \
    | sort -u || echo "(none found -- check the logs above for errors)"

echo "=========================================="
echo "Cache warm-up finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
