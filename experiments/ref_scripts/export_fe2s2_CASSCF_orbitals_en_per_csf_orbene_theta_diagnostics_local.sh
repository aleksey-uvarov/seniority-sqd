#!/bin/bash
set -uo pipefail

# ============================================================
# Fe2S2 10o/10e, native CASSCF orbital frame -- per-CSF-theta DIAGNOSTICS
# export for the en-csf condition. LOCAL (non-SLURM).
#
# WHY THIS IS A SEPARATE STEP (and not just --export-pair-amplitudes on the
# sweep): main.py writes the per-row csf_pair_selection CSV only when the UCSF
# cache MISSES -- on a hit the UCSFs are deserialized and the pair table is
# never recomputed. The sweep runs against a warm cache by design, so adding
# --export-pair-amplitudes there would emit a "diagnostics unavailable"
# warning on essentially every cell and produce nothing.
#
# It is also pure duplication to export per sweep cell. The theta table is a
# function of (molecule, active space, seniority spec, theta_ref_seniority)
# ONLY -- shots / seed / split_spins / enrich_samples / allocation method
# never touch it. That is exactly the UCSF cache key, so one export per unique
# key is complete: 3 keys here, versus 40 identical copies from the sweep.
#
# Runs with NO --cache-dir so every invocation regenerates and therefore
# exports. Cost is the full cold path (~135 s + ~113 s + ~50 s = ~5 min
# total, dominated by psi_ref construction plus the theta sweep). Does NOT
# touch or invalidate the sweep's cache dir.
#
# WHAT YOU GET, per seniority spec, in csf_pair_selection_*.csv:
#
#   csf_index, seniority, i, a, theta, c1, c2, tier,
#   E_csf, E_csf_ia, H_ref_csf, H_ref_csf_ia,
#   pair_amplitude_source, orbene_source, theta_ref_seniority
#
# That is everything needed to design and back-test a |c1| gate offline
# without re-running any chemistry: the tier decision can be recomputed from
# c1/c2 directly, and theta re-derived as atan2(c2*sign(c1), abs(c1)). The
# energies let c1/c2 themselves be reconstructed as H_ref_csf/(E_ref - E_csf)
# and H_ref_csf_ia/(E_ref - E_csf_ia), with E_ref from the [THETA] line.
#
# MOTIVATION (see the plan's RESULTS section): on Fe2S2 the direct-tier angles
# run to within 0.003 of pi/2, because theta = arctan(c2/c1) is scale-free --
# 98% of direct rows have BOTH |c1| and |c2| below 1e-2, yet |c2/c1| reaches
# 714 (worst case c1 = 3.8e-09). Gating on |c1| needs its measured
# distribution, which is what this export captures.
#
# Run AFTER the warm-up (any order relative to the sweep -- it shares no
# state with either):
#
#   ./warmup_fe2s2_CASSCF_orbitals_en_per_csf_orbene_cache_local.sh
#   ./export_fe2s2_CASSCF_orbitals_en_per_csf_orbene_theta_diagnostics_local.sh
#   ./run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_sample_only_local.sh
# ============================================================

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$REPO_ROOT"

VENV_ACTIVATE="$REPO_ROOT/.venv/bin/activate"
if [ ! -f "$VENV_ACTIVATE" ]; then
    echo "ERROR: $VENV_ACTIVATE not found." >&2
    exit 1
fi
source "$VENV_ACTIVATE"

if [ -z "${CORES:-}" ]; then
    if command -v sysctl >/dev/null 2>&1; then CORES=$(sysctl -n hw.ncpu); else CORES=$(nproc); fi
fi

MOLECULE="hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827"
OUT_DIR="experiments/Fe2S2_sweep/casscf_orbitals_en_per_csf_orbene_theta_diagnostics"
mkdir -p "$OUT_DIR" logs

export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export BLIS_NUM_THREADS=1 AOCL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYCI_NUM_THREADS=1
export OMP_PROC_BIND=close OMP_PLACES=cores

echo "=========================================="
echo "Fe2S2 en-csf per-CSF-theta diagnostics export (local)"
echo "Molecule: $MOLECULE"
echo "Output:   $OUT_DIR"
echo "Cores:    $CORES   (no --cache_dir: every spec regenerates so it exports)"
echo "=========================================="

OVERALL_OK=0

# One invocation per UNIQUE UCSF cache key. These are exactly the seniority
# specs the sweep's two branches use:
#   all_sectors -> --max_seniority 10
#   explicit    -> --seniorities 8,10  and  --seniorities 6,8,10
run_spec() {
    local LABEL="$1"; shift
    local LOG="logs/fe2s2_casscf_orbitals_en_per_csf_orbene_theta_diag_${LABEL}_local.out"
    echo ""
    echo "--- spec '$LABEL' -> $LOG ---"
    python3 main.py "$MOLECULE" 0 9 0 9 \
        "$@" \
        --shots 1000 \
        --sample_only --sample_output "$OUT_DIR/sds_${LABEL}.txt" \
        --enrich_samples \
        --nparal "$CORES" \
        --pair_amplitude_source "en-csf" \
        --orbene_source "diag_h1" \
        --export_pair_amplitudes \
        --output_dir "$OUT_DIR" \
        > "$LOG" 2>&1
    local CODE=$?
    grep -oE "\[THETA\].*" "$LOG" | sed 's/^/    /'
    echo "    exit $CODE"
    (( CODE != 0 )) && OVERALL_OK=$CODE
}

run_spec "all_sectors" --max_seniority 10
run_spec "sen8-10"     --seniorities 8,10
run_spec "sen6-8-10"   --seniorities 6,8,10

echo ""
echo "--- exported tables ---"
ls -1 "$OUT_DIR"/csf_pair_selection*.csv 2>/dev/null | sed 's/^/  /' || echo "  (none)"
ls -1 "$OUT_DIR"/pair_amplitude_pool*.csv 2>/dev/null | sed 's/^/  /' || true

echo "=========================================="
echo "Diagnostics export finished -- overall exit $OVERALL_OK -- $(date)"
echo "=========================================="
exit $OVERALL_OK
