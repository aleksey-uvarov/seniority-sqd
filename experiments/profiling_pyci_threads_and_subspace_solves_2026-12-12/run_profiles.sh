#!/bin/zsh
# Profiling on stored round bags (owner, 2026-12-12: "run profiling experiments in the background"): one process at a time,
# cheapest first, each under /usr/bin/time -l (peak footprint). Results: results.jsonl; per case: cases/<name>.{stdout,stderr}.
# system.log every 60 s (memory, swap, battery, load) to flag measurements made under memory pressure. Stops before the next
# case when on battery below 25 %. Reads the repository; writes only in this folder.
set -u
R=/Users/rodrigo/Desktop/my_repos/seniority-sqd
S=$R/experiments/profiling_pyci_threads_and_subspace_solves_2026-12-12
PY=$R/.venv/bin/python
O67=$R/experiments/residual_couplings_across_rounds_o67_2026-12-10
B110=$(ls $O67/n2_14o_1.10_headline_replicate1_kept_couplings_on/samples/round_psi0_*.npz)
B250=$(ls $O67/n2_14o_2.50_headline_replicate1_default_keeps_what_fits/samples/round_psi0_*.npz)
B22=$(ls $R/experiments/fe2s2_22e16o_run_to_round_4_af_seed_2026-12-11/run/round_psi0_*.npz)
F22=$R/hamiltonians/Fe2S2/FFP/fe2s2_22e16o_casscf_FCIDUMP_20261009
mkdir -p $S/cases
cd $S
caffeinate -is -w $$ &

( while true; do
    echo "$(date '+%F %T') $(memory_pressure | tail -1 | sed 's/System-wide memory free percentage: /free /') " \
         "$(sysctl -n vm.swapusage | awk '{print "swap_used", $6}') $(pmset -g batt | grep -o '[0-9]*%; [a-z ]*' | head -1)" \
         "load $(sysctl -n vm.loadavg | awk '{print $2}')"
    sleep 60
  done ) >> system.log 2>&1 &
SYSLOG=$!
trap "kill $SYSLOG 2>/dev/null" EXIT

battery_low() {
  local line=$(pmset -g batt | tail -1)
  [[ $line == *discharging* ]] && (( ${${line#*	}%%\%*} < 25 ))
}

case_run() {      # name, then the command
  local name=$1; shift
  if battery_low; then echo "$(date '+%F %T') STOP before $name: on battery below 25 %" >> run.log; exit 0; fi
  echo "$(date '+%F %T') start $name" >> run.log
  /usr/bin/time -l "$@" > cases/$name.stdout 2> cases/$name.stderr
  echo "$(date '+%F %T') done $name rc=$?" >> run.log
}

case_run fe2s2_22e16o_pair_selection_sen4-10 $PY time_pair_selection_per_sector.py results.jsonl fe2s2_22e16o \
  $F22 diag_h1 0 15 4,6,8,10 10 20261212 fermi_level_distance
for t in 1 2 5 10; do
  case_run n2_14o_1.10_r17_residual_t$t $PY profile_one_bag.py results.jsonl n2_14o_1.10_r17 $B110 10 17 residual $t
done
case_run n2_14o_1.10_r17_solve $PY profile_one_bag.py results.jsonl n2_14o_1.10_r17 $B110 10 17 solve 8
for t in 1 2 5 10; do
  case_run n2_14o_2.50_r25_residual_t$t $PY profile_one_bag.py results.jsonl n2_14o_2.50_r25 $B250 10 25 residual $t
done
case_run n2_14o_2.50_r25_solve $PY profile_one_bag.py results.jsonl n2_14o_2.50_r25 $B250 10 25 solve 8
case_run fe2s2_22e16o_r3_solve $PY profile_one_bag.py results.jsonl fe2s2_22e16o_r3 $B22 22 3 solve 8
for t in 1 5 10; do
  case_run fe2s2_22e16o_r3_residual_t$t $PY profile_one_bag.py results.jsonl fe2s2_22e16o_r3 $B22 22 3 residual $t
done
echo "$(date '+%F %T') all cases done" >> run.log
