#!/bin/zsh
# Owner, 2026-10-26 (manuscript datapoints):
#   N2 (10e,10o): 1e4 shots and replicates 2 and 3 at R = 3 for the headline (D_res > 1e-6, psi_0 angles, exact PT), the spin-targeted
#      uniform baseline and every state from round 1 (exact PT), with the subspace-state export (run copy: write_run_copies.py). The
#      sweep resumes per configuration: replicate 1's cells at 1e5-1e7 exist and are skipped.
#   N2 (10e,14o) UCJ-SQD: 1e8 shots, reps 1-3, replicates 1-5, rerun from the record's commands into a scratch folder
#      (run_ucj_1e8_in_scratch.py, after a 1e7 reproduction check); stitched into the record afterwards by stitch_ucj_1e8.py, by hand.
# Owner's rule: at most 5-6 processes at 1e5-1e7. Lanes: every state from round 1 (3 main.py), the headline then the uniform baseline
# (2 main.py), UCJ (1 process, about 3 GB at 1e8 from the sample arrays). Reports are regenerated afterwards, by hand, once the
# fixed-sector curve code is in. A failed step is logged ("exit <code>") and the chain goes on. Logs: logs/.
# usage: run_manuscript_datapoints_chain.sh <scratch folder for the UCJ runs>
SCRATCH=${1:?usage: run_manuscript_datapoints_chain.sh <scratch folder>}
W=$(cd "$(dirname "$0")/../.." && pwd)
PY=${PY:-$W/.venv/bin/python}
[[ -x $PY ]] || { echo "no Python at $PY; set PY" >&2; exit 1; }
cd $W
HERE=$W/experiments/manuscript_datapoints_queue_2026-10-26
LOG=$HERE/logs; mkdir -p $LOG
PREFIX=n2_10o_end_to_end_HF_sen0-2-4-6_angles-en-csf_pprot-analytical_max20
COPY=n2_10o_replicates_and_1e4.toml

caffeinate -is -w $$ &
$W/experiments/psi0_referenced_angles_analysis_2026-10-20/memory_guard.sh $$ >> $LOG/memory_guard_launcher.out 2>&1 &

# the code and studies are uncommitted: the exact diff against HEAD, kept with the logs
echo "$(date '+%F %T') manuscript datapoints chain $$ start; commit $(git rev-parse HEAD) + code_diff_at_launch.patch" >> $LOG/chain.log
git diff HEAD -- main.py standard_sqd.py utils_sample_reallocation_optimized.py orbital_rotation_utils.py psi0_referenced_angles.py sqdlab \
  experiments/parameter_sweep_naive_grid_search.py experiments/parameter_sweep_standard_sqd.py studies test_suite > $LOG/code_diff_at_launch.patch

( while kill -0 $$ 2>/dev/null; do
    footprints=$(top -l 1 -o mem -n 40 -stats pid,mem,command | awk '/python/ {printf "%s:%s ", $1, $2}')
    echo "$(date '+%F %T') $(memory_pressure -Q | tail -1 | grep -o '[0-9]*%') free | swap used $(sysctl -n vm.swapusage | awk '{print $6}') | $footprints"
    sleep 60
  done ) >> $LOG/memory_footprint.log &

run_experiment() {   # lane tag, experiment suffix, extra sqdlab.sweep arguments
  local tag=$1 suffix=$2; shift 2
  echo "$(date '+%F %T') [$tag] start $suffix $*" >> $LOG/chain.log
  $PY -m sqdlab.sweep $HERE/$COPY ${PREFIX}_$suffix "$@" 2>&1 | sed -u "s/^/[$tag] /" >> $LOG/chain.log
  local code=${pipestatus[1]}
  echo "$(date '+%F %T') [$tag] exit $code $suffix $*" >> $LOG/chain.log
}

lane_every_state() {
  run_experiment N2-every-state spin_all_states_from_round1 --only en --replicates 1,2,3
}

lane_headline_uniform() {
  run_experiment N2-headline spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates --only en --replicates 1,2,3
  run_experiment N2-uniform uniform_baseline_spin_targeted_final_solve --replicates 1,2,3
}

lane_ucj() {
  echo "$(date '+%F %T') [UCJ] start (scratch $SCRATCH)" >> $LOG/chain.log
  $PY $HERE/run_ucj_1e8_in_scratch.py $SCRATCH 2>&1 | sed -u "s/^/[UCJ] /" >> $LOG/chain.log
  echo "$(date '+%F %T') [UCJ] exit ${pipestatus[1]}" >> $LOG/chain.log
}

lanes=()     # the lane subshells only: caffeinate, the guard and the footprint logger run until this script exits
( lane_every_state ) & lanes+=($!)
( lane_headline_uniform ) & lanes+=($!)
( lane_ucj ) & lanes+=($!)
wait $lanes
echo "$(date '+%F %T') manuscript datapoints chain done" >> $LOG/chain.log
