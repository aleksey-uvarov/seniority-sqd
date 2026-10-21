#!/bin/zsh
# The spin-targeted 14o study, every experiment in declaration order (2026-10-20): the method (candidate donors), the closed-shell
# cap-all control, the closed-shell baseline, the cheaper admitted-only donors. PY: the repo's Python (required when this checkout
# has no .venv). Unattended: start memory_guard.sh with this script's pid. Log: experiments/N2_14o_sweep_psi0_angles_spin_targeted/logs/chain.log.
W=$(cd "$(dirname "$0")/../.." && pwd)
PY=${PY:-$W/.venv/bin/python}
[[ -x $PY ]] || { echo "no Python at $PY; set PY" >&2; exit 1; }
L=$W/experiments/N2_14o_sweep_psi0_angles_spin_targeted/logs; mkdir -p $L
cd $W
for suffix in donors_round_candidates angleref_closed_shell_reference_capped 1e-6_sectors0 donors_round_admitted_candidates; do
  echo "$(date '+%F %T') start $suffix" >> $L/chain.log
  $PY -m sqdlab.sweep studies/n2_14o_window0-13_psi0_angles_spin_targeted.toml $suffix >> $L/chain.log 2>&1
  code=$?
  echo "$(date '+%F %T') exit $code $suffix" >> $L/chain.log
done
echo "$(date '+%F %T') chain done" >> $L/chain.log
