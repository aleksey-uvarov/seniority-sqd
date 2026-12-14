#!/bin/zsh
# One run of the flat-draw ablation arm in a slot freed by the replicates 2-3 (owner, 2026-11-27: "exchange one of the jobs for a run of uniform sampling of the determinants of a sector").
# The machine is saturated (load 19 on 15 cores, swap full), so it starts when one of this repository's main.py processes has ended: replicate 1, N2 1.10 A, exact PT, flat draws,
# b 1e5/1e6, epsilon_2 1e-3 Ha, epsilon_1 1e-5 Ha (the headline with the draw law changed). Log: run.log, sweep_flat_draws.log.
R=/Users/rodrigo/Desktop/my_repos/seniority-sqd
L=$R/experiments/n2_14o_variable_rounds_b1e5_b1e6_2026-11-26
S=studies/n2_14o_window0-13_rounds_and_shots_b1e5_b1e6_eps1_1e-5.toml
cd $R
running() { ps -axo command= | grep -c "^$R/.venv/bin/python $R/main.py "; }
start=$(running)
while (( $(running) >= start )); do sleep 30; done
echo "$(date '+%F %T') flat draws start (main.py processes: $(running), was $start)" >> $L/run.log
PYTHONPATH=. .venv/bin/python -m sqdlab.sweep $S headline_exact_pt_flat_draws --replicates 1 --only 1.10 >> $L/sweep_flat_draws.log 2>&1
echo "$(date '+%F %T') flat draws exit $?" >> $L/run.log
