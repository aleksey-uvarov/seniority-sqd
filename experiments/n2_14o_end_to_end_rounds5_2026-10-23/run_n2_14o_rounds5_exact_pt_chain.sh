#!/bin/zsh
# R = 5 in the two D_res > 1e-6 arms of studies/n2_14o_window0-13_end_to_end.toml (fixed-reference and psi_0 angles), exact PT
# without amplitude access only, 1e5-1e8: docs/unsolved/extensions_and_future_plans/pending_experiments.md entry 2 (owner's pick, 2026-10-23). 24 new cells; the
# driver's own resume filter was checked before launch (4 per geometry and arm, all R = 5, no R = 3 cell reruns). The sweep driver
# resumes per cell, so only the R = 5 cells run. Two lanes at once (one per angle reference, different experiment directories):
#   1. 1e5-1e7 from the phase-1 copy of the study (1e8 removed, 3 main.py per lane: 6 at once, owner's 5-6 for 1e5-1e7);
#   2. 1e8 from the phase-2 copy (1 main.py per lane: at most 2 at 1e8, as agreed 2026-10-22; three geometries one after another
#      instead of 2 + 1, so no slot idles while 2.50 A runs alone).
# Then the report (snapshot of the current one first, since sqdlab.report removes its earlier outputs). A failed step is logged
# ("exit <code>") and the chain goes on. Unattended: start experiments/psi0_referenced_angles_analysis_2026-10-20/memory_guard.sh with this
# script's pid. caffeinate keeps the Mac awake while it runs (system sleep is prevented on AC power only: keep it plugged in). Logs
# append to experiments/N2_14o_sweep_end_to_end_2026-10-21/logs/chain.log; per-process memory footprints every 60 s in
# memory_footprint_rounds5_2026-10-23.log next to it.
W=$(cd "$(dirname "$0")/../.." && pwd)
PY=${PY:-$W/.venv/bin/python}
[[ -x $PY ]] || { echo "no Python at $PY; set PY" >&2; exit 1; }
cd $W
HERE=$W/experiments/n2_14o_end_to_end_rounds5_2026-10-23
N2_STUDY=studies/n2_14o_window0-13_end_to_end.toml
N2_PHASE1_STUDY=$HERE/n2_study_phase1_1e5-1e7.toml
N2_PHASE2_STUDY=$HERE/n2_study_phase2_1e8.toml
N2_LOG=$W/experiments/N2_14o_sweep_end_to_end_2026-10-21/logs; mkdir -p $N2_LOG
N2_PREFIX=n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20
FIXED=spin_admission_support_residual_norm_1e-6_angleref_fixed_reference
PSI0=spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates
REPORT=results/n2_14o/window0-13_end_to_end

caffeinate -is -w $$ &

# provenance: the commit and the uncommitted code this chain runs (sqdlab also records commit and dirty flag per call)
echo "$(date '+%F %T') rounds-5 chain $$ start; commit $(git rev-parse HEAD); uncommitted code in code_diff_at_launch_2026-10-23.patch" >> $N2_LOG/chain.log
git diff HEAD -- sqdlab experiments/parameter_sweep_naive_grid_search.py main.py utils_sample_reallocation_optimized.py studies \
  > $N2_LOG/code_diff_at_launch_2026-10-23.patch

( while kill -0 $$ 2>/dev/null; do
    footprints=$(top -l 1 -o mem -n 40 -stats pid,mem,command | awk '/python/ {printf "%s:%s ", $1, $2}')
    echo "$(date '+%F %T') $(memory_pressure -Q | tail -1 | grep -o '[0-9]*%') free | swap used $(sysctl -n vm.swapusage | awk '{print $6}') | $footprints"
    sleep 60
  done ) >> $N2_LOG/memory_footprint_rounds5_2026-10-23.log &

run_experiment() {   # lane tag, study, experiment name, extra sqdlab.sweep arguments
  local tag=$1 study=$2 experiment=$3; shift 3
  echo "$(date '+%F %T') [$tag] start ${experiment#*pprot-analytical_max20_} $*" >> $N2_LOG/chain.log
  $PY -m sqdlab.sweep $study $experiment "$@" 2>&1 | sed -u "s/^/[$tag] /" >> $N2_LOG/chain.log
  local code=${pipestatus[1]}
  echo "$(date '+%F %T') [$tag] exit $code ${experiment#*pprot-analytical_max20_} $*" >> $N2_LOG/chain.log
}

# the two run copies, written now from the study as it stands: same experiments, names and seeds; not studies of their own
{ echo "# PHASE-1 COPY of $N2_STUDY, written by run_n2_14o_rounds5_exact_pt_chain.sh at $(date '+%F %T'): same experiments, names and"
  echo "# seeds; 1e8 removed and 3 main.py per experiment (2 lanes = 6 at 1e5-1e7). Not a study of its own: the report reads studies/."
  sed -E -e 's/^shots = \[100000, 1000000, 10000000, 100000000\]$/shots = [100000, 1000000, 10000000]/' \
         -e 's/^max_concurrent = [0-9]+.*$/max_concurrent = 3     # phase-1 copy: 2 lanes x 3 = 6 main.py at 1e5-1e7/' $N2_STUDY
} > $N2_PHASE1_STUDY
{ echo "# PHASE-2 COPY of $N2_STUDY, written by run_n2_14o_rounds5_exact_pt_chain.sh at $(date '+%F %T'): same experiments, names and"
  echo "# seeds; 1 main.py per experiment (2 lanes = 2 at 1e8). Not a study of its own: the report reads studies/."
  sed -E -e 's/^max_concurrent = [0-9]+.*$/max_concurrent = 1     # phase-2 copy: 2 lanes x 1 = 2 main.py at 1e8/' $N2_STUDY
} > $N2_PHASE2_STUDY

lanes=()     # the lane subshells only: caffeinate and the footprint logger run until this script exits
( run_experiment n2-R5-fixed $N2_PHASE1_STUDY ${N2_PREFIX}_$FIXED --only en
  run_experiment n2-R5-fixed-1e8 $N2_PHASE2_STUDY ${N2_PREFIX}_$FIXED --only en ) & lanes+=($!)
( run_experiment n2-R5-psi0 $N2_PHASE1_STUDY ${N2_PREFIX}_$PSI0 --only en
  run_experiment n2-R5-psi0-1e8 $N2_PHASE2_STUDY ${N2_PREFIX}_$PSI0 --only en ) & lanes+=($!)
wait $lanes
echo "$(date '+%F %T') rounds-5 sweeps done" >> $N2_LOG/chain.log

# report: keep the 2026-10-22 report as a snapshot (copy, never moved or deleted), then regenerate in place
if [[ ! -e ${REPORT}_snapshot_2026-10-22 ]]; then
  cp -Rp $REPORT ${REPORT}_snapshot_2026-10-22
  echo "$(date '+%F %T') report snapshot ${REPORT}_snapshot_2026-10-22 written" >> $N2_LOG/chain.log
fi
$PY -m sqdlab.report $N2_STUDY > $N2_LOG/report_rounds5_2026-10-23.log 2>&1
echo "$(date '+%F %T') report exit $? (log report_rounds5_2026-10-23.log)" >> $N2_LOG/chain.log
echo "$(date '+%F %T') rounds-5 chain done" >> $N2_LOG/chain.log
