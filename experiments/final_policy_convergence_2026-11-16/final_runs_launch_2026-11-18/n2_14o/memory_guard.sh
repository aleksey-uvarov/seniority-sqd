#!/bin/zsh
# usage: memory_guard.sh <chain pid>. While that process lives, every 15 s: below 15 % free memory, pause (SIGSTOP) the youngest
# running main.py of this checkout, one process at a time and only while at least two run (a stopped process keeps its memory,
# so pausing the last one could never free enough to resume it); resume it once free memory is back above 30 %, or as soon as no
# other main.py is running (it would otherwise wait forever). A paused process that died is forgotten. On exit (chain done, killed, hung up) the paused process is resumed. An unreadable memory_pressure
# reading is skipped. Child processes (loky workers) are not paused. Log: experiments/final_policy_convergence_2026-11-16/final_runs_launch_2026-11-18/n2_14o/.
chain=${1:?usage: memory_guard.sh <chain pid>}
W=$(cd "$(dirname "$0")/../../../.." && pwd)
L=$W/experiments/final_policy_convergence_2026-11-16/final_runs_launch_2026-11-18/n2_14o; mkdir -p $L
paused=""
resume() { [[ -n $paused ]] && kill -CONT $paused 2>/dev/null && echo "$(date '+%F %T') resumed $paused" >> $L/memory_guard.log; paused="" }
trap 'resume; exit' EXIT INT TERM HUP
n=0
while kill -0 $chain 2>/dev/null; do
  free=$(memory_pressure -Q 2>/dev/null | tail -1 | grep -o '[0-9]*' | tail -1)
  [[ -n $paused ]] && ! kill -0 $paused 2>/dev/null && paused=""
  if [[ $free == <-> ]]; then
    running=$(ps -axo pid=,etime=,state=,command= | grep "$W/main.py" | grep -v grep | awk '$3 !~ /T/')
    if (( free < 15 )) && [[ -z $paused ]] && (( $(print -r -- "$running" | grep -c .) >= 2 )); then
      paused=$(print -r -- "$running" | sort -k2 | head -1 | awk '{print $1}')
      [[ -n $paused ]] && kill -STOP $paused && echo "$(date '+%F %T') free ${free}%: paused $paused" >> $L/memory_guard.log
    elif (( free > 30 )) || { [[ -n $paused ]] && [[ -z $running ]]; }; then
      resume
    fi
    (( n++ % 4 == 0 )) && echo "$(date '+%F %T') ${free}% free" >> $L/memory_footprint.log
  fi
  sleep 15
done
