#!/bin/zsh
# usage: memory_guard.sh <chain pid>. A copy of ../more_replicates_2026-11-21/memory_guard.sh (itself a copy of ../grid_2026-11-20/memory_guard_grid.sh), for this launch's main.py processes (the
# driver runs them as "<python> <repo>/main.py ..."): while the chain lives, every 15 s, below 15 % free memory pause (SIGSTOP) the youngest
# (highest pid) running one, one at a time and only while at least two run; resume it above 30 % free, or when no other runs. Logs beside this file.
chain=${1:?usage: memory_guard_grid.sh <chain pid>}
L=$(cd "$(dirname "$0")" && pwd)
R=$(cd "$L/../.." && pwd)
paused=""
resume() { [[ -n $paused ]] && kill -CONT $paused 2>/dev/null && echo "$(date '+%F %T') resumed $paused" >> $L/memory_guard.log; paused="" }
trap 'resume; exit' EXIT INT TERM HUP
n=0
while kill -0 $chain 2>/dev/null; do
  free=$(memory_pressure -Q 2>/dev/null | tail -1 | grep -o '[0-9]*' | tail -1)
  [[ -n $paused ]] && ! kill -0 $paused 2>/dev/null && paused=""
  if [[ $free == <-> ]]; then
    running=$(ps -axo pid=,state=,command= | grep "$R/main.py " | grep -v grep | awk '$2 !~ /T/')
    if (( free < 15 )) && [[ -z $paused ]] && (( $(print -r -- "$running" | grep -c .) >= 2 )); then
      paused=$(print -r -- "$running" | sort -n -k1 | tail -1 | awk '{print $1}')
      [[ -n $paused ]] && kill -STOP $paused && echo "$(date '+%F %T') free ${free}%: paused $paused" >> $L/memory_guard.log
    elif (( free > 30 )) || { [[ -n $paused ]] && [[ -z $running ]]; }; then
      resume
    fi
    (( n++ % 4 == 0 )) && echo "$(date '+%F %T') ${free}% free" >> $L/memory_footprint.log
  fi
  sleep 15
done
