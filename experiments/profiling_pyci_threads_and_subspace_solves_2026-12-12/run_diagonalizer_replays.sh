#!/bin/zsh
# Stored rounds replayed through make_pyci_diagonalizer, today's reserved room against the earlier growth copies; one process at a
# time under /usr/bin/time -l (peak footprint). Results: results.jsonl; per case cases/<name>.{stdout,stderr}; replays.log.
set -u
R=/Users/rodrigo/Desktop/my_repos/seniority-sqd
PY=$R/.venv/bin/python
B250=$(ls $R/experiments/residual_couplings_across_rounds_o67_2026-12-10/n2_14o_2.50_headline_replicate1_default_keeps_what_fits/samples/round_psi0_*.npz)
B22=$(ls $R/experiments/fe2s2_22e16o_run_to_round_4_af_seed_2026-12-11/run/round_psi0_*.npz)
cd $R/experiments/profiling_pyci_threads_and_subspace_solves_2026-12-12
caffeinate -is -w $$ &
case_run() {      # name, then the command
  local name=$1; shift
  echo "$(date '+%F %T') start $name, $(memory_pressure | tail -1), $(sysctl -n vm.swapusage | awk '{print "swap used", $6}')" >> replays.log
  /usr/bin/time -l "$@" > cases/$name.stdout 2> cases/$name.stderr
  echo "$(date '+%F %T') done $name rc=$?" >> replays.log
}
for arm in growth_copies reserved; do
  case_run replay_n2_14o_2.50_r1-25_$arm $PY replay_the_diagonalizer_over_stored_rounds.py results.jsonl n2_14o_2.50 $B250 10 25 $arm
done
for arm in growth_copies reserved; do
  case_run replay_fe2s2_22e16o_r1-3_$arm $PY replay_the_diagonalizer_over_stored_rounds.py results.jsonl fe2s2_22e16o $B22 22 3 $arm
done
echo "$(date '+%F %T') all replays done" >> replays.log
