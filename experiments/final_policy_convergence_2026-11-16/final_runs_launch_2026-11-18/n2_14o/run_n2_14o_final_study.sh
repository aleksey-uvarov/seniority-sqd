#!/bin/zsh
# The final study at N2 (10e,14o) (owner, 2026-11-18: "Run 14o"): the admission experiment, a report, the two fixed-sector
# experiments, the report again and its copy without figure boxes. One sweep at a time (the sweep lock); the study's
# max_concurrent sets the processes. Run from the repository root; status in this folder.
W=$(cd "$(dirname "$0")/../../../.." && pwd); cd $W
L=experiments/final_policy_convergence_2026-11-16/final_runs_launch_2026-11-18/n2_14o
T=studies/n2_14o_window0-13_final_improved_supercharged_end_to_end.toml
S=experiments/manuscript_datapoints_queue_2026-10-26/report_fixed_conditions_in_caption.py
(git rev-parse HEAD; git status --short --untracked-files=no) > $L/code_commit.txt
echo "start $(date '+%F %T')" > $L/status.txt
.venv/bin/python -m sqdlab.sweep $T states_built_at_admission > $L/sweep_admission.out 2>&1; echo "admission sweep exit $? $(date '+%F %T')" >> $L/status.txt
.venv/bin/python -m sqdlab.report $T > $L/report_after_admission.out 2>&1; echo "report after admission exit $? $(date '+%F %T')" >> $L/status.txt
.venv/bin/python -m sqdlab.sweep $T spin_fixed_sectors > $L/sweep_fixed_sectors.out 2>&1; echo "fixed-sector sweep exit $? $(date '+%F %T')" >> $L/status.txt
.venv/bin/python -m sqdlab.sweep $T uniform_spin_targeted_final_solve > $L/sweep_uniform.out 2>&1; echo "uniform sweep exit $? $(date '+%F %T')" >> $L/status.txt
.venv/bin/python -m sqdlab.report $T > $L/report.out 2>&1; echo "report exit $? $(date '+%F %T')" >> $L/status.txt
.venv/bin/python $S $T > $L/report_without_boxes.out 2>&1; echo "report without boxes exit $? $(date '+%F %T')" >> $L/status.txt
