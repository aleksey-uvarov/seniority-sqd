#!/bin/zsh
# Replicates 2 and 3 (owner, 2026-11-27: "go ahead with replicates two and three"), the same four settings, both scorers, three geometries: up to 12 processes
# (the study's max_concurrent = 6 calls per scorer). The exact-PT sweep starts at once; the residual-norm sweep waits until replicate 1's residual-norm sweep has
# released its sweep lock. Log: run.log, sweep_*_rep23.log. Memory guard on this script's pid.
R=/Users/rodrigo/Desktop/my_repos/seniority-sqd
L=$R/experiments/n2_14o_variable_rounds_b1e5_b1e6_2026-11-26
S=studies/n2_14o_window0-13_rounds_and_shots_b1e5_b1e6_eps1_1e-5.toml
cd $R
zsh $L/memory_guard.sh $$ &
guard=$!
log() { echo "$(date '+%F %T') $*" >> $L/run.log }
log "replicates 2-3 start"
( PYTHONPATH=. .venv/bin/python -m sqdlab.sweep $S headline_exact --replicates 2,3 >> $L/sweep_exact_pt_rep23.log 2>&1; log "exact PT replicates 2-3 exit $?" ) &
( while pgrep -f "sqdlab.sweep .*headline_residual" > /dev/null; do sleep 30; done
  log "residual-norm sweep of replicate 1 ended; residual-norm replicates 2-3 start"
  PYTHONPATH=. .venv/bin/python -m sqdlab.sweep $S headline_residual --replicates 2,3 >> $L/sweep_residual_rep23.log 2>&1; log "residual norm replicates 2-3 exit $?" ) &
wait
log "replicates 2-3 done"
kill $guard 2>/dev/null
