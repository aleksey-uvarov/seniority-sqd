#!/bin/zsh
# Pending experiments entry 2 (owner, 2026-10-23/24), every call with main.py --export_subspace_ground_states (psi_0 of every round, the
# final state before and after the rotation, the rotation matrix): seeds 2 and 3 of the N2 (10e,14o) psi_0 D_res > 1e-6 arm at 1e5 and 1e6
# (R = 3 and 5, 3 geometries) and at 1e8 (1.10 and 1.50 A), of the N2 spin-targeted uniform baseline (1e5-1e8), of the Fe2S2 (10e,10o)
# D_res > 1e-6 fixed and psi_0 arms (R = 3 and 5) and spin-targeted baseline (1e5-1e7); exact PT for the adaptive arms. Plus replicate 1
# of the N2 psi_0 arm at 1e7 (R = 3 and 5, 3 geometries) rerun with the export in its own sweep root, for its states (it must reproduce
# the record). Owner's overnight rule: at most 5-6 main.py at 1e5-1e7 and 2 at 1e8. One sweep per experiment directory (sweep lock), so:
#   lane A (the psi_0 arm's directory): 1e5 + 1e6, 4 main.py; then, once the baseline's 1e8 cells are done, 1e8, 2 main.py;
#   lane B: Fe2S2 (2 main.py); the N2 baseline at 1e8 (1 main.py, beside lane A's cheap cells); the N2 baseline at 1e5-1e7 (2); the
#   replicate-1 rerun (2). At most 6 main.py at once, at most 2 of them at 1e8.
# Then the N2 and Fe2S2 reports (regenerated in place, no snapshot: they only gain cells) and check_reruns_and_state_files.py. A failed
# step is logged ("exit <code>") and the chain goes on. The run copies are written by write_run_copies.py (run before this script).
# Logs: experiments/seed_queue_with_states_2026-10-24/logs/ (chain.log, memory footprints, the code diff at launch).
W=$(cd "$(dirname "$0")/../.." && pwd)
PY=${PY:-$W/.venv/bin/python}
[[ -x $PY ]] || { echo "no Python at $PY; set PY" >&2; exit 1; }
cd $W
HERE=$W/experiments/seed_queue_with_states_2026-10-24
LOG=$HERE/logs; mkdir -p $LOG
N2_PREFIX=n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20
N2_BASELINE=n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8_angles-en-csf_enrich_nosplitspins_pprot-analytical_max20_uniform_baseline_spin_targeted_final_solve
FE_PREFIX=fe2s2_10o_end_to_end_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20
PSI0=spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates
FIXED=spin_admission_support_residual_norm_1e-6_angleref_fixed_reference
BASELINE=uniform_baseline_spin_targeted_final_solve

caffeinate -is -w $$ &
$W/experiments/psi0_referenced_angles_analysis_2026-10-20/memory_guard.sh $$ >> $LOG/memory_guard_launcher.out 2>&1 &

# the code is uncommitted (owner has not approved a commit): the exact diff against HEAD and the new test file, kept with the logs
echo "$(date '+%F %T') seed queue chain $$ start; commit $(git rev-parse HEAD) + code_diff_at_launch.patch" >> $LOG/chain.log
git diff HEAD -- main.py utils_sample_reallocation_optimized.py orbital_rotation_utils.py sqdlab experiments/parameter_sweep_naive_grid_search.py \
  studies test_suite > $LOG/code_diff_at_launch.patch
cp test_suite/test_subspace_ground_state_export.py $LOG/

( while kill -0 $$ 2>/dev/null; do
    footprints=$(top -l 1 -o mem -n 40 -stats pid,mem,command | awk '/python/ {printf "%s:%s ", $1, $2}')
    echo "$(date '+%F %T') $(memory_pressure -Q | tail -1 | grep -o '[0-9]*%') free | swap used $(sysctl -n vm.swapusage | awk '{print $6}') | $footprints"
    sleep 60
  done ) >> $LOG/memory_footprint.log &

run_experiment() {   # lane tag, run copy, experiment name, extra sqdlab.sweep arguments
  local tag=$1 copy=$2 experiment=$3; shift 3
  echo "$(date '+%F %T') [$tag] start ${experiment#*pprot-analytical_max20_} $*" >> $LOG/chain.log
  $PY -m sqdlab.sweep $HERE/$copy $experiment "$@" 2>&1 | sed -u "s/^/[$tag] /" >> $LOG/chain.log
  local code=${pipestatus[1]}
  echo "$(date '+%F %T') [$tag] exit $code ${experiment#*pprot-analytical_max20_} $*" >> $LOG/chain.log
}

lane_a() {
  run_experiment A-n2-psi0-1e5-1e6 n2_psi0_seeds_2_3_1e5_1e6.toml ${N2_PREFIX}_$PSI0 --only en --replicates 2,3
  while [[ ! -e $LOG/n2_baseline_1e8_done ]]; do sleep 60; done      # at most 2 main.py at 1e8
  run_experiment A-n2-psi0-1e8 n2_psi0_seeds_2_3_1e8.toml ${N2_PREFIX}_$PSI0 --only en --replicates 2,3
}

lane_b() {
  run_experiment B-fe2s2-fixed fe2s2_seeds_2_3.toml ${FE_PREFIX}_$FIXED --only en --replicates 2,3
  run_experiment B-fe2s2-psi0 fe2s2_seeds_2_3.toml ${FE_PREFIX}_$PSI0 --only en --replicates 2,3
  run_experiment B-fe2s2-baseline fe2s2_seeds_2_3.toml ${FE_PREFIX}_$BASELINE --replicates 2,3
  run_experiment B-n2-baseline-1e8 n2_baseline_seeds_2_3_1e8.toml $N2_BASELINE --replicates 2,3
  touch $LOG/n2_baseline_1e8_done
  run_experiment B-n2-baseline-1e5-1e7 n2_baseline_seeds_2_3_1e5_1e7.toml $N2_BASELINE --replicates 2,3
  run_experiment B-n2-psi0-rerun-1e7 n2_psi0_seed_1_1e7_rerun.toml ${N2_PREFIX}_$PSI0 --only en --replicates 1
}

lanes=()     # the lane subshells only: caffeinate, the guard and the footprint logger run until this script exits
( lane_a ) & lanes+=($!)
( lane_b ) & lanes+=($!)
wait $lanes
echo "$(date '+%F %T') sweeps done" >> $LOG/chain.log

for study report in studies/n2_14o_window0-13_end_to_end.toml n2 studies/fe2s2_10o_end_to_end.toml fe2s2; do
  $PY -m sqdlab.report $study > $LOG/report_$report.log 2>&1
  echo "$(date '+%F %T') report $study exit $? (log report_$report.log)" >> $LOG/chain.log
done
$PY $HERE/check_reruns_and_state_files.py > $LOG/check_reruns_and_state_files.txt 2>&1
echo "$(date '+%F %T') check exit $? (check_reruns_and_state_files.txt); seed queue chain done" >> $LOG/chain.log
