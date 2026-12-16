#!/bin/zsh
# R = 5 for the every-state-from-round-1 arm (the fixed-sector curve) of studies/n2_14o_window0-13_end_to_end.toml, exact PT without
# amplitude access, 1e5-1e7: docs/unsolved/extensions_and_future_plans/pending_experiments.md entry 4 (owner, 2026-10-27: tonight, 3 at once, monitor memory).
# The study's experiment now has rounds = [3, 5] and max_concurrent = 3 (one main.py per geometry); the grid script resumes per cell,
# so only the 9 R = 5 cells run. No report here: [benchmark.fixed_sectors] rounds and the report wait for the results.
# Unattended: start experiments/psi0_referenced_angles_analysis_2026-10-20/memory_guard.sh with this script's pid. caffeinate keeps
# the Mac awake while it runs (AC power only). Logs append to experiments/N2_14o_sweep_end_to_end_2026-10-21/logs/chain.log;
# per-process memory footprints every 60 s in memory_footprint_every_state_rounds5_2026-10-27.log next to it.
W=$(cd "$(dirname "$0")/../.." && pwd)
PY=${PY:-$W/.venv/bin/python}
[[ -x $PY ]] || { echo "no Python at $PY; set PY" >&2; exit 1; }
cd $W
N2_STUDY=studies/n2_14o_window0-13_end_to_end.toml
N2_LOG=$W/experiments/N2_14o_sweep_end_to_end_2026-10-21/logs; mkdir -p $N2_LOG
EXPERIMENT=n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20_spin_all_states_from_round1

caffeinate -is -w $$ &

# provenance: the commit and the uncommitted code this chain runs (sqdlab also records commit and dirty flag per call)
echo "$(date '+%F %T') every-state R = 5 chain $$ start; commit $(git rev-parse HEAD); uncommitted code in code_diff_at_launch_2026-10-27_every_state_rounds5.patch" >> $N2_LOG/chain.log
git diff HEAD -- sqdlab experiments/parameter_sweep_naive_grid_search.py main.py utils_sample_reallocation_optimized.py studies \
  > $N2_LOG/code_diff_at_launch_2026-10-27_every_state_rounds5.patch

( while kill -0 $$ 2>/dev/null; do
    footprints=$(top -l 1 -o mem -n 40 -stats pid,mem,command | awk '/python/ {printf "%s:%s ", $1, $2}')
    echo "$(date '+%F %T') $(memory_pressure -Q | tail -1 | grep -o '[0-9]*%') free | swap used $(sysctl -n vm.swapusage | awk '{print $6}') | $footprints"
    sleep 60
  done ) >> $N2_LOG/memory_footprint_every_state_rounds5_2026-10-27.log &

echo "$(date '+%F %T') [every-state-R5] start spin_all_states_from_round1 --only en" >> $N2_LOG/chain.log
$PY -m sqdlab.sweep $N2_STUDY $EXPERIMENT --only en 2>&1 | sed -u "s/^/[every-state-R5] /" >> $N2_LOG/chain.log
code=${pipestatus[1]}
echo "$(date '+%F %T') [every-state-R5] exit $code spin_all_states_from_round1 --only en" >> $N2_LOG/chain.log
echo "$(date '+%F %T') every-state R = 5 chain done" >> $N2_LOG/chain.log
