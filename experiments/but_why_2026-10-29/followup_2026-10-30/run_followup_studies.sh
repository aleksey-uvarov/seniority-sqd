#!/bin/zsh
# Owner's questions of 2026-10-30: N2 (10e,10o) without a seniority cap; capped headline with the state export at R = 3, 5. 1e7 shots, replicates 1-3, 1.50 and 2.50 A.
W=$(cd "$(dirname "$0")/../../.." && pwd); cd $W
F=experiments/but_why_2026-10-29/followup_2026-10-30; LOG=$F/logs; mkdir -p $LOG
STAMP=$(date '+%Y-%m-%d_%H%M%S')
echo "$(date '+%F %T') start; commit $(git rev-parse HEAD) + code_diff_at_launch_$STAMP.patch" >> $LOG/chain.log
# every tracked Python file and the studies: main.py imports more modules than any short list. A new stamp each launch: a resume must not overwrite the first launch's diff.
git diff HEAD -- '*.py' studies > $LOG/code_diff_at_launch_$STAMP.patch
uv pip freeze --python .venv/bin/python > $LOG/environment_at_launch_$STAMP.txt     # PyCI is built locally and pinned nowhere else
for name in n2_10o_no_seniority_cap n2_10o_capped_with_export; do
  echo "$(date '+%F %T') start $name" >> $LOG/chain.log
  caffeinate -is .venv/bin/python -m sqdlab.sweep $F/$name.toml --all --only en --replicates 1,2,3 >> $LOG/$name.log 2>&1
  sweep_status=$?
  echo "$(date '+%F %T') exit $sweep_status $name" >> $LOG/chain.log
done
echo "$(date '+%F %T') done" >> $LOG/chain.log
