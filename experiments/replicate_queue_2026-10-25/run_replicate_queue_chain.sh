#!/bin/zsh
# Owner, 2026-10-25 (groups A, C and E of the replicate proposal, logs/cells_to_run.md), every call with main.py
# --export_subspace_ground_states:
#   A: the N2 (10e,14o) headline (psi_0 angles, D_res > 1e-6, exact PT) rerun in the rerun root where its saved states have no replicate:
#      seeds 1-3 at 1e8 for 2.50 A (the cells that reached chemical accuracy; R = 3 and 5), then seeds 2 and 3 at 1e7 (3 stretches,
#      R = 3 and 5). The records exist; the reruns must reproduce them (check_reruns_and_state_files.py).
#   C + E: Fe2S2 (10e,10o), every spin-targeted arm as studies/fe2s2_10o_end_to_end.toml now declares it: replicates 1-3 and 1e4-1e7
#      shots (the sweep resumes: the new cells are seeds 2-3 of the single-seed arms at 1e5-1e7 and seeds 1-3 of every arm at 1e4).
# Owner's rules: at most 5-6 main.py at 1e5-1e7 and 2 at 1e8. Physical memory was nearly full at launch (apps, 9 GB compressed), so:
#   lane N2: 2.50 A at 1e8 (2 main.py), then 1e7 (3 main.py) -- one sweep per experiment directory (sweep lock);
#   lane Fe2S2: the twelve arms one after the other (2 main.py each).
# At most 5 main.py at once, at most 2 of them at 1e8. Then the N2 and Fe2S2 reports (regenerated in place, no snapshot: they only gain
# cells) and check_reruns_and_state_files.py. A failed step is logged ("exit <code>") and the chain goes on. Run copies:
# write_run_copies.py (run before this script). Logs: experiments/replicate_queue_2026-10-25/logs/.
W=$(cd "$(dirname "$0")/../.." && pwd)
PY=${PY:-$W/.venv/bin/python}
[[ -x $PY ]] || { echo "no Python at $PY; set PY" >&2; exit 1; }
cd $W
HERE=$W/experiments/replicate_queue_2026-10-25
LOG=$HERE/logs; mkdir -p $LOG
N2_PSI0=n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20_spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates
FE_PREFIX=fe2s2_10o_end_to_end_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20
FE_ARMS=(
  spin_admission_support_residual_norm_1e-6_angleref_fixed_reference
  spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates
  uniform_baseline_spin_targeted_final_solve
  spin_admission_two_state_energy_lowering_1e-6_angleref_fixed_reference
  spin_admission_two_state_energy_lowering_1e-6_angleref_previous_round_psi0_donors_round_candidates
  spin_admission_support_residual_norm_1e-7_angleref_fixed_reference
  spin_admission_support_residual_norm_1e-7_angleref_previous_round_psi0_donors_round_candidates
  spin_admission_support_residual_norm_1e-8_angleref_fixed_reference
  spin_admission_support_residual_norm_1e-8_angleref_previous_round_psi0_donors_round_candidates
  spin_admission_support_residual_norm_1e-10_angleref_fixed_reference
  spin_admission_support_residual_norm_1e-10_angleref_previous_round_psi0_donors_round_candidates
  spin_all_states_from_round1
)

caffeinate -is -w $$ &
$W/experiments/psi0_referenced_angles_analysis_2026-10-20/memory_guard.sh $$ >> $LOG/memory_guard_launcher.out 2>&1 &

# the code is uncommitted (owner has not approved a commit): the exact diff against HEAD, kept with the logs
echo "$(date '+%F %T') replicate queue chain $$ start; commit $(git rev-parse HEAD) + code_diff_at_launch.patch" >> $LOG/chain.log
git diff HEAD -- main.py utils_sample_reallocation_optimized.py orbital_rotation_utils.py psi0_referenced_angles.py sqdlab \
  experiments/parameter_sweep_naive_grid_search.py studies test_suite > $LOG/code_diff_at_launch.patch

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

lane_n2() {
  run_experiment N2-2.50-1e8 n2_psi0_2_50_1e8_rerun.toml $N2_PSI0 --only en --replicates 1,2,3
  run_experiment N2-1e7 n2_psi0_1e7_rerun.toml $N2_PSI0 --only en --replicates 2,3
}

lane_fe2s2() {
  for arm in $FE_ARMS; do
    run_experiment Fe2S2 fe2s2_replicates_and_1e4.toml ${FE_PREFIX}_$arm --replicates 1,2,3
  done
}

lanes=()     # the lane subshells only: caffeinate, the guard and the footprint logger run until this script exits
( lane_n2 ) & lanes+=($!)
( lane_fe2s2 ) & lanes+=($!)
wait $lanes
echo "$(date '+%F %T') sweeps done" >> $LOG/chain.log

for study report in studies/n2_14o_window0-13_end_to_end.toml n2 studies/fe2s2_10o_end_to_end.toml fe2s2; do
  $PY -m sqdlab.report $study > $LOG/report_$report.log 2>&1
  echo "$(date '+%F %T') report $study exit $? (log report_$report.log)" >> $LOG/chain.log
done
$PY $HERE/check_reruns_and_state_files.py > $LOG/check_reruns_and_state_files.txt 2>&1
echo "$(date '+%F %T') check exit $? (check_reruns_and_state_files.txt); replicate queue chain done" >> $LOG/chain.log
