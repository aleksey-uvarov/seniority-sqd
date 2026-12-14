#!/bin/zsh
# Replicate 1, all three geometries, both scorers, epsilon_1 = 1e-5 Ha (owner, 2026-11-27): six processes (a geometry per process, a scorer per sweep), each running
# its 4 settings (b 1e5/1e6 x epsilon_2 1e-3/1e-4 Ha) one after another. Log: run.log, sweep_*.log. Memory guard on this script's pid.
R=/Users/rodrigo/Desktop/my_repos/seniority-sqd
L=$R/experiments/n2_14o_variable_rounds_b1e5_b1e6_2026-11-26
S=studies/n2_14o_window0-13_rounds_and_shots_b1e5_b1e6_eps1_1e-5.toml
cd $R
zsh $L/memory_guard.sh $$ &
guard=$!
log() { echo "$(date '+%F %T') $*" >> $L/run.log }
log "replicate 1 start"
( PYTHONPATH=. .venv/bin/python -m sqdlab.sweep $S headline_exact --replicates 1 >> $L/sweep_exact_pt.log 2>&1; log "exact PT replicate 1 exit $?" ) &
( PYTHONPATH=. .venv/bin/python -m sqdlab.sweep $S headline_residual --replicates 1 >> $L/sweep_residual.log 2>&1; log "residual norm replicate 1 exit $?" ) &
wait
log "replicate 1 done"
kill $guard 2>/dev/null
