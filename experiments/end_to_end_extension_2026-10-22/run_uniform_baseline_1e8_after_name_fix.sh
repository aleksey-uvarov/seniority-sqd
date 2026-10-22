#!/bin/zsh
# 2026-10-22 07:0x: the chain's last step (the spin-targeted uniform baseline at 1e8, alone) exited 1 at once: the chain named the
# experiment with the adaptive arms' prefix, and the non-adaptive baseline has no window/enrichrounds tokens (no cell ran). This runs
# that step alone, kept awake, with the chain's footprint log.
W=$(cd "$(dirname "$0")/../.." && pwd)
cd $W
L=$W/experiments/N2_14o_sweep_end_to_end_2026-10-21/logs
caffeinate -is -w $$ &
( while kill -0 $$ 2>/dev/null; do
    footprints=$(top -l 1 -o mem -n 40 -stats pid,mem,command | awk '/python/ {printf "%s:%s ", $1, $2}')
    echo "$(date '+%F %T') $(memory_pressure -Q | tail -1 | grep -o '[0-9]*%') free | swap used $(sysctl -n vm.swapusage | awk '{print $6}') | $footprints"
    sleep 60
  done ) >> $L/memory_footprint_extension_2026-10-22.log &
echo "$(date '+%F %T') [n2-1e8-baseline] start uniform_baseline_spin_targeted_final_solve (rerun after the name fix)" >> $L/chain.log
$W/.venv/bin/python -m sqdlab.sweep studies/n2_14o_window0-13_end_to_end.toml uniform_baseline_spin_targeted_final_solve 2>&1 | sed -u "s/^/[n2-1e8-baseline] /" >> $L/chain.log
echo "$(date '+%F %T') [n2-1e8-baseline] exit ${pipestatus[1]} uniform_baseline_spin_targeted_final_solve" >> $L/chain.log
