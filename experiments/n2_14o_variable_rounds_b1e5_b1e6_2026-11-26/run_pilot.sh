#!/bin/zsh
# Timing pilot (2026-11-26): replicate 1, N2 1.10 A, both scorers, each with its 4 configurations (b 1e5/1e6 x epsilon_2 1e-3/1e-4 Ha, epsilon_1 = 1e-6 Ha)
# run one after another inside one process per scorer. Log: run.log (start/end), sweep_*.log. Memory guard on this script's pid.
R=/Users/rodrigo/Desktop/my_repos/seniority-sqd
L=$R/experiments/n2_14o_variable_rounds_b1e5_b1e6_2026-11-26
S=studies/n2_14o_window0-13_rounds_and_shots_b1e5_b1e6_eps1_1e-6.toml
cd $R
zsh $L/memory_guard.sh $$ &
guard=$!
log() { echo "$(date '+%F %T') $*" >> $L/run.log }
log "pilot start"
( PYTHONPATH=. .venv/bin/python -m sqdlab.sweep $S headline_exact --replicates 1 --only 1.10 >> $L/sweep_exact_pt.log 2>&1; log "exact PT 1.10 replicate 1 exit $?" ) &
( PYTHONPATH=. .venv/bin/python -m sqdlab.sweep $S headline_residual --replicates 1 --only 1.10 >> $L/sweep_residual.log 2>&1; log "residual norm 1.10 replicate 1 exit $?" ) &
wait %2 %3 2>/dev/null; wait
log "pilot done"
kill $guard 2>/dev/null
