#!/bin/zsh
# Replicates 2 and 3 of the psi_0-angle exact-PT arms of studies/n2_14o_window0-13_end_to_end.toml (owner, 2026-10-23 afternoon): D_res > 1e-6
# at R = 3 and 5 and D_res > 1e-7 at R = 3, at 1e7, plus D_res > 1e-6 at R = 3 and 5 at 1e8 for 2.50 A. Is R = 5 better than R = 3 and
# than the looser threshold beyond seed noise, and does 2.50 A stay below chemical accuracy at 1e8? Owner's budget: at most 3 processes
# at once, full grid (~17.5 call-h). The sweep lock allows one sweep per experiment directory, so:
#   1. D_res > 1e-6, 1e7, 3 main.py (phase-1 copy: shots [1e7], max_concurrent 3);
#   2. at once, in two lanes: D_res > 1e-6 at 1e8, 2.50 A only, 2 main.py (phase-2 copy: systems ["2.50"], shots [1e8]); and
#      D_res > 1e-7 at 1e7, 1 main.py (phase-2 copy: shots [1e7], max_concurrent 1).
# Then the report (snapshot of the current one first). The copies are not studies of their own: same experiments, names and seeds; the
# report reads studies/. A failed step is logged ("exit <code>") and the chain goes on. Unattended: start
# experiments/psi0_referenced_angles_analysis_2026-10-20/memory_guard.sh with this script's pid. Logs append to
# experiments/N2_14o_sweep_end_to_end_2026-10-21/logs/chain.log; memory footprints in memory_footprint_replicates_2026-10-23.log.
W=$(cd "$(dirname "$0")/../.." && pwd)
PY=${PY:-$W/.venv/bin/python}
[[ -x $PY ]] || { echo "no Python at $PY; set PY" >&2; exit 1; }
cd $W
HERE=$W/experiments/n2_14o_end_to_end_replicates_2026-10-23
N2_STUDY=studies/n2_14o_window0-13_end_to_end.toml
N2_LOG=$W/experiments/N2_14o_sweep_end_to_end_2026-10-21/logs; mkdir -p $N2_LOG
N2_PREFIX=n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20
PSI0_1E6=spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates
PSI0_1E7=spin_admission_support_residual_norm_1e-7_angleref_previous_round_psi0_donors_round_candidates
REPORT=results/n2_14o/window0-13_end_to_end

caffeinate -is -w $$ &

echo "$(date '+%F %T') replicates chain $$ start; commit $(git rev-parse HEAD); uncommitted code in code_diff_at_launch_2026-10-23_replicates.patch" >> $N2_LOG/chain.log
git diff HEAD -- sqdlab experiments/parameter_sweep_naive_grid_search.py main.py utils_sample_reallocation_optimized.py studies \
  > $N2_LOG/code_diff_at_launch_2026-10-23_replicates.patch

( while kill -0 $$ 2>/dev/null; do
    footprints=$(top -l 1 -o mem -n 40 -stats pid,mem,command | awk '/python/ {printf "%s:%s ", $1, $2}')
    echo "$(date '+%F %T') $(memory_pressure -Q | tail -1 | grep -o '[0-9]*%') free | swap used $(sysctl -n vm.swapusage | awk '{print $6}') | $footprints"
    sleep 60
  done ) >> $N2_LOG/memory_footprint_replicates_2026-10-23.log &

run_experiment() {   # lane tag, study, experiment name, extra sqdlab.sweep arguments
  local tag=$1 study=$2 experiment=$3; shift 3
  echo "$(date '+%F %T') [$tag] start ${experiment#*pprot-analytical_max20_} $*" >> $N2_LOG/chain.log
  $PY -m sqdlab.sweep $study $experiment "$@" 2>&1 | sed -u "s/^/[$tag] /" >> $N2_LOG/chain.log
  local code=${pipestatus[1]}
  echo "$(date '+%F %T') [$tag] exit $code ${experiment#*pprot-analytical_max20_} $*" >> $N2_LOG/chain.log
}

# the three run copies, written now from the study as it stands
$PY - $N2_STUDY $HERE "$(date '+%F %T')" <<'EOF'
import re, sys
study, here, stamp = sys.argv[1:]
text = open(study).read()
def copy(name, why, shots, max_concurrent, only_2_50_in=None):
    out = re.sub(r"(?m)^shots = \[[0-9, ]+\]$", f"shots = [{shots}]", text)
    out = re.sub(r"(?m)^max_concurrent = [0-9]+.*$", f"max_concurrent = {max_concurrent}     # run copy", out)
    if only_2_50_in:
        blocks = out.split("[[experiment]]")
        hit = [i for i, b in enumerate(blocks) if f'suffix = "{only_2_50_in}"' in b]
        assert len(hit) == 1
        blocks[hit[0]] = blocks[hit[0]].replace('systems = ["1.10", "1.50", "2.50"]', 'systems = ["2.50"]', 1)
        assert 'systems = ["2.50"]' in blocks[hit[0]]
        out = "[[experiment]]".join(blocks)
    head = (f"# RUN COPY of {study}, written by run_n2_14o_replicates_2_3_chain.sh at {stamp}: {why}. Same experiments, names and\n"
            "# seeds; not a study of its own: the report reads studies/.\n")
    open(f"{here}/{name}", "w").write(head + out)
copy("n2_study_phase1_1e7_3_at_once.toml", "shots [1e7], 3 main.py", "10000000", 3)
copy("n2_study_phase2_1e7_1_at_once.toml", "shots [1e7], 1 main.py", "10000000", 1)
copy("n2_study_phase2_1e8_2.50_2_at_once.toml", "shots [1e8], D_res > 1e-6 psi_0 arm on 2.50 A only, 2 main.py", "100000000", 2,
     "spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates")
EOF

# 1. D_res > 1e-6 at 1e7, R = 3 and 5, replicates 2 and 3
run_experiment n2-reps-1e6-1e7 $HERE/n2_study_phase1_1e7_3_at_once.toml ${N2_PREFIX}_$PSI0_1E6 --only en --replicates 2,3

# 2. D_res > 1e-6 at 1e8 on 2.50 A beside D_res > 1e-7 at 1e7 (different experiment directories)
lanes=()     # the lane subshells only: caffeinate and the footprint logger run until this script exits
( run_experiment n2-reps-1e6-1e8-2.50 $HERE/n2_study_phase2_1e8_2.50_2_at_once.toml ${N2_PREFIX}_$PSI0_1E6 --only en --replicates 2,3 ) & lanes+=($!)
( run_experiment n2-reps-1e7-1e7 $HERE/n2_study_phase2_1e7_1_at_once.toml ${N2_PREFIX}_$PSI0_1E7 --only en --replicates 2,3 ) & lanes+=($!)
wait $lanes
echo "$(date '+%F %T') replicates sweeps done" >> $N2_LOG/chain.log

# report: keep the current one (R = 5, replicate 1) as a snapshot (copy, never moved or deleted), then regenerate in place
if [[ ! -e ${REPORT}_snapshot_2026-10-23 ]]; then
  cp -Rp $REPORT ${REPORT}_snapshot_2026-10-23
  echo "$(date '+%F %T') report snapshot ${REPORT}_snapshot_2026-10-23 written" >> $N2_LOG/chain.log
fi
$PY -m sqdlab.report $N2_STUDY > $N2_LOG/report_replicates_2026-10-23.log 2>&1
echo "$(date '+%F %T') report exit $? (log report_replicates_2026-10-23.log)" >> $N2_LOG/chain.log
echo "$(date '+%F %T') replicates chain done" >> $N2_LOG/chain.log
