#!/bin/zsh
# Waits for the (22e,16o) run (run.sh pid 54738) to end, then runs the 14o comparison at 1.50 and 2.50 Å (owner, 2026-12-07).
# Three lanes per geometry: main -> not_connected; resume any -> rank all rounds; resume sectors. Low priority, caffeinate.
cd "$(dirname "$0")"
P=../../.venv/bin/python
while kill -0 54738 2>/dev/null; do sleep 60; done
echo "$(date) 22e16o run ended; launching" >> logs/launch_14o_1.50_2.50.log
for g in 2.50 1.50; do
  ( nice -n 10 $P run_14o_direct_selection_against_squad.py $g 1 > logs/n2_14o_${g}_rep1.log 2>&1
    nice -n 10 $P not_connected_before_and_after_sampling_14o.py $g 1 > logs/not_connected_14o_${g}_rep1.log 2>&1 ) &
  ( nice -n 10 $P resume_direct_from_each_round_14o.py any $g 1 --starts 2 3 4 5 > logs/resume_any_14o_${g}_rep1.log 2>&1
    nice -n 10 $P rank_squad_picks_14o.py $g 1 99 > logs/rank_squad_picks_14o_${g}_rep1_all_rounds.log 2>&1 ) &
  ( nice -n 10 $P resume_direct_from_each_round_14o.py sectors $g 1 --starts 2 3 4 5 > logs/resume_sectors_14o_${g}_rep1.log 2>&1 ) &
done
wait
echo "$(date) all lanes done" >> logs/launch_14o_1.50_2.50.log
