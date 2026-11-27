#!/bin/zsh
# The three random-CR arms with the soft singlet penalty, lambda 0.2 Ha (owner 2026-11-26), on the spin-block Davidson solve.
# Same systems, seeds and shot levels as the any-spin arms beside this folder; run from the repository root.
set -u
L=experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/run_random_cr.py
common=(--replicates 1,2,3,4,5,6,7 --workers 4 --soft_singlet_penalty 0.2)
PYTHONPATH=. .venv/bin/python $L --out_root soft_singlet_penalty_0.2/random_cr --shots 10,20,30,50,100,200,300,500,1000,2000,5000,10000 $common
PYTHONPATH=. .venv/bin/python $L --out_root soft_singlet_penalty_0.2/random_cr_sampled_determinants_only \
    --shots 100,200,500,1000,2000,5000,10000,20000,50000,100000 --diagonalize_in_the_span_of_the_configurations_only $common
PYTHONPATH=. .venv/bin/python $L --out_root soft_singlet_penalty_0.2/random_cr_pooled_alpha_and_beta_strings \
    --shots 10,20,30,50,100,200,300,500,1000,2000,5000,10000 --pool_alpha_and_beta_strings $common
