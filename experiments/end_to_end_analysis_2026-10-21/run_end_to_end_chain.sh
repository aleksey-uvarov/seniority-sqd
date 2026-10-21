#!/bin/zsh
# The 2026-10-21 end-to-end studies, one experiment at a time, in the owner's priority order: every Fe2S2 arm (fast), then N2 14o:
# uniform baseline, D_res fixed angles, D_res psi_0 angles, D_2state fixed angles, D_2state psi_0 angles, every state from round 1;
# last, both systems, the extra uniform baseline with a spin-targeted final solve. Each N2 experiment runs at most 2 main.py at once
# (max_concurrent = 2, one experiment at a time). After each N2 D_res experiment the final energies are compared with the legacy
# spin-targeted arm (bit-identity check, compare_final_energies_with_legacy_runs.py); a difference stops the chain.
# PY: the repo's Python (required when this checkout has no .venv). Unattended: start memory_guard.sh with this script's pid.
# Logs: experiments/Fe2S2_sweep_end_to_end_2026-10-21/logs/chain.log and experiments/N2_14o_sweep_end_to_end_2026-10-21/logs/chain.log.
W=$(cd "$(dirname "$0")/../.." && pwd)
PY=${PY:-$W/.venv/bin/python}
[[ -x $PY ]] || { echo "no Python at $PY; set PY" >&2; exit 1; }
cd $W
FE2S2_STUDY=studies/fe2s2_10o_end_to_end.toml
N2_STUDY=studies/n2_14o_window0-13_end_to_end.toml
FE2S2_LOG=$W/experiments/Fe2S2_sweep_end_to_end_2026-10-21/logs; mkdir -p $FE2S2_LOG
N2_LOG=$W/experiments/N2_14o_sweep_end_to_end_2026-10-21/logs; mkdir -p $N2_LOG
N2_ROOT=$W/experiments/N2_14o_sweep_end_to_end_2026-10-21
N2_PREFIX=n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20_spin_admission_support_residual_norm_1e-6
LEGACY_ROOT=$W/experiments/N2_14o_sweep_psi0_angles_spin_targeted
LEGACY_PREFIX=n2_14o_window0-13_psi0_angles_spin_targeted_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20_spin_admission_support_residual_norm_1e-6

run_experiment() {   # study, experiment suffix, log directory
  echo "$(date '+%F %T') start $2" >> $3/chain.log
  $PY -m sqdlab.sweep $1 $2 >> $3/chain.log 2>&1
  echo "$(date '+%F %T') exit $? $2" >> $3/chain.log
}

check_bit_identity() {   # new suffix, legacy suffix; stops the chain on a difference
  echo "$(date '+%F %T') bit-identity check $1 against legacy $2" >> $N2_LOG/chain.log
  $PY experiments/end_to_end_analysis_2026-10-21/compare_final_energies_with_legacy_runs.py \
    $N2_ROOT/${N2_PREFIX}_$1 $LEGACY_ROOT/${LEGACY_PREFIX}_$2 >> $N2_LOG/chain.log 2>&1
  code=$?
  echo "$(date '+%F %T') bit-identity exit $code" >> $N2_LOG/chain.log
  if (( code == 1 )); then
    echo "$(date '+%F %T') chain STOPPED: final energies differ from the legacy runs" >> $N2_LOG/chain.log
    exit 1
  fi
}

for suffix in uniform_baseline_all_states residual_norm_1e-6_angleref_fixed_reference residual_norm_1e-6_angleref_previous_round_psi0 \
              energy_lowering_1e-6_angleref_fixed_reference energy_lowering_1e-6_angleref_previous_round_psi0 spin_all_states_from_round1; do
  run_experiment $FE2S2_STUDY $suffix $FE2S2_LOG
done
echo "$(date '+%F %T') Fe2S2 done" >> $FE2S2_LOG/chain.log

run_experiment $N2_STUDY uniform_baseline_all_states $N2_LOG
run_experiment $N2_STUDY residual_norm_1e-6_angleref_fixed_reference $N2_LOG
check_bit_identity angleref_fixed_reference angleref_closed_shell_reference_capped
run_experiment $N2_STUDY residual_norm_1e-6_angleref_previous_round_psi0 $N2_LOG
check_bit_identity angleref_previous_round_psi0_donors_round_candidates angleref_previous_round_psi0_capped_donors_round_candidates
run_experiment $N2_STUDY energy_lowering_1e-6_angleref_fixed_reference $N2_LOG
run_experiment $N2_STUDY energy_lowering_1e-6_angleref_previous_round_psi0 $N2_LOG
run_experiment $N2_STUDY spin_all_states_from_round1 $N2_LOG

run_experiment $FE2S2_STUDY uniform_baseline_spin_targeted_final_solve $FE2S2_LOG
run_experiment $N2_STUDY uniform_baseline_spin_targeted_final_solve $N2_LOG
echo "$(date '+%F %T') chain done" >> $N2_LOG/chain.log
