#!/bin/zsh
# Takes over from run_n2_14o_final_study.sh after the owner's "include 1e8" (2026-11-18 14:36). That chain is stopped (SIGSTOP) at
# its first step, whose sweep (the admission experiment at 1e5-1e7, pid given) keeps running; this script waits for that sweep and
# then runs, in order: report; the headline (exact PT) at 1e8; report; the fixed-sector experiments at 1e5-1e7; report; the other
# admission scorers at 1e8; uniform over the fixed sectors at 1e8; fixed sectors with exact PT at 1e8; report with and without boxes.
# V1 = the committed study (shots to 1e7, 3 processes); V2 = study_with_1e8.toml in this folder (shots to 1e8, 2 or 1 processes):
# the driver resumes per cell, so a V2 sweep runs only the 1e8 cells. At the end the stopped chain is killed (its sleep prevention
# and memory guard end with it).
sweep=${1:?usage: run_n2_14o_final_study_with_1e8.sh <pid of the running admission sweep> <pid of the stopped chain>}
chain=${2:?}
W=$(cd "$(dirname "$0")/../../../.." && pwd); cd $W
L=experiments/final_policy_convergence_2026-11-16/final_runs_launch_2026-11-18/n2_14o
V1=studies/n2_14o_window0-13_final_improved_supercharged_end_to_end.toml
V2=$L/study_with_1e8.toml
S=experiments/manuscript_datapoints_queue_2026-10-26/report_fixed_conditions_in_caption.py
log() { echo "$1 $(date '+%F %T')" >> $L/status.txt }
log "taken over by run_n2_14o_final_study_with_1e8.sh; waiting for the admission sweep (pid $sweep)"
while state=$(ps -o stat= -p $sweep 2>/dev/null) && [[ -n $state && $state != *Z* ]]; do sleep 30; done
log "admission sweep 1e5-1e7 ended ($(grep -c 'exit 0' $L/sweep_admission.out) calls exit 0, $(grep -c 'exit [1-9]' $L/sweep_admission.out) failed)"
step() { name=$1; shift; "$@" > $L/$name.out 2>&1; log "$name exit $?" }
step report_after_admission_1e5_to_1e7 .venv/bin/python -m sqdlab.report $V1
step sweep_headline_1e8 .venv/bin/python -m sqdlab.sweep $V2 states_built_at_admission --only en
step report_after_headline_1e8 .venv/bin/python -m sqdlab.report $V2
step sweep_fixed_sectors_1e5_to_1e7 .venv/bin/python -m sqdlab.sweep $V1 spin_fixed_sectors
step sweep_uniform_1e5_to_1e7 .venv/bin/python -m sqdlab.sweep $V1 uniform_spin_targeted_final_solve
step report_after_fixed_sectors_1e5_to_1e7 .venv/bin/python -m sqdlab.report $V2
step sweep_admission_other_scorers_1e8 .venv/bin/python -m sqdlab.sweep $V2 states_built_at_admission
step sweep_uniform_1e8 .venv/bin/python -m sqdlab.sweep $V2 uniform_spin_targeted_final_solve
step sweep_fixed_sectors_1e8 .venv/bin/python -m sqdlab.sweep $V2 spin_fixed_sectors
step report .venv/bin/python -m sqdlab.report $V2
step report_without_boxes .venv/bin/python $S $V2
log "done"
kill -9 $chain 2>/dev/null
