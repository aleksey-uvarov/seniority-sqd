#!/bin/zsh
# studies/n2_10o_end_to_end.toml (owner, 2026-10-22): every arm at R = 3 and 5, 1e5-1e7, one replicate; the experiments in declaration
# order (the first builds the UCSF cache: one warm-up per geometry), up to 6 main.py at once (max_concurrent = 6). Kept awake while it
# runs; start experiments/psi0_referenced_angles_analysis_2026-10-20/memory_guard.sh with this script's pid beside it. Logs:
# experiments/N2_sweep_end_to_end_2026-10-22/logs/ (chain.log; memory footprints every 60 s).
W=$(cd "$(dirname "$0")/../.." && pwd)
PY=${PY:-$W/.venv/bin/python}
[[ -x $PY ]] || { echo "no Python at $PY; set PY" >&2; exit 1; }
cd $W
L=$W/experiments/N2_sweep_end_to_end_2026-10-22/logs; mkdir -p $L
caffeinate -is -w $$ &
echo "$(date '+%F %T') chain $$ start; commit $(git rev-parse HEAD); uncommitted code in code_diff_at_launch.patch" >> $L/chain.log
git diff HEAD -- sqdlab experiments/parameter_sweep_naive_grid_search.py main.py utils_sample_reallocation_optimized.py studies > $L/code_diff_at_launch.patch
git diff --no-index /dev/null studies/n2_10o_end_to_end.toml >> $L/code_diff_at_launch.patch
( while kill -0 $$ 2>/dev/null; do
    footprints=$(top -l 1 -o mem -n 40 -stats pid,mem,command | awk '/python/ {printf "%s:%s ", $1, $2}')
    echo "$(date '+%F %T') $(memory_pressure -Q | tail -1 | grep -o '[0-9]*%') free | swap used $(sysctl -n vm.swapusage | awk '{print $6}') | $footprints"
    sleep 60
  done ) >> $L/memory_footprint.log &
$PY -m sqdlab.sweep studies/n2_10o_end_to_end.toml --all >> $L/chain.log 2>&1
echo "$(date '+%F %T') chain exit ${?}" >> $L/chain.log
