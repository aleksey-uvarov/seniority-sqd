#!/bin/zsh
# The 2026-10-22 extension of the two end-to-end studies (docs/handoff_2026-10-22_end_to_end_extension.md): only the new cells run, the
# sweep driver resumes per cell. Concurrency (owner, 2026-10-22: overnight, plugged in): up to 6 main.py at 1e5-1e7, 2 at 1e8 (a 2.50 A
# 1e8 cell peaked at 9.6 GB on 2026-10-16; 2 at once left 42 % free), the spin-targeted uniform baseline at 1e8 alone. Order:
#   1. Fe2S2, 4 lanes at once (6 main.py): D_res > 1e-6 fixed / psi_0 angles (residual norm R = 3 and 5, en and uniform_sectors R = 5;
#      2 main.py each), the looser thresholds 1e-7, 1e-8, 1e-10 with fixed / psi_0 angles (one lane each, 1 main.py).
#   2. N2 14o at 1e5-1e7, from the phase-1 copy of the study (1e8 removed, 3 main.py per experiment), 2 lanes at once (6 main.py):
#      residual norm in the D_res > 1e-6 fixed / psi_0 arms, then D_res > 1e-7 fixed / psi_0.
#   3. N2 14o at 1e8, from studies/ (2 main.py), one experiment at a time: residual norm (fixed, psi_0), then en and uniform_sectors
#      (fixed, psi_0), then the spin-targeted uniform baseline (max_concurrent = 1).
# A failed experiment is logged ("exit <code>") and the chain goes on. Unattended: start
# experiments/psi0_referenced_angles_analysis_2026-10-20/memory_guard.sh with this script's pid. The script keeps the Mac awake
# (caffeinate) while it runs. Logs append to <sweep root>/logs/chain.log of each study; per-process memory footprints every 60 s in
# experiments/N2_14o_sweep_end_to_end_2026-10-21/logs/memory_footprint_extension_2026-10-22.log.
W=$(cd "$(dirname "$0")/../.." && pwd)
PY=${PY:-$W/.venv/bin/python}
[[ -x $PY ]] || { echo "no Python at $PY; set PY" >&2; exit 1; }
cd $W
HERE=$W/experiments/end_to_end_extension_2026-10-22
FE2S2_STUDY=studies/fe2s2_10o_end_to_end.toml
N2_STUDY=studies/n2_14o_window0-13_end_to_end.toml
N2_PHASE1_STUDY=$HERE/n2_study_phase1_1e5-1e7.toml
FE2S2_LOG=$W/experiments/Fe2S2_sweep_end_to_end_2026-10-21/logs; mkdir -p $FE2S2_LOG
N2_LOG=$W/experiments/N2_14o_sweep_end_to_end_2026-10-21/logs; mkdir -p $N2_LOG
FE2S2_PREFIX=fe2s2_10o_end_to_end_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_admission_support_residual_norm
N2_PREFIX=n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20
PSI0=angleref_previous_round_psi0_donors_round_candidates

caffeinate -is -w $$ &

# provenance: the commit and the uncommitted code this chain runs (sqdlab also records commit and dirty flag per call)
for log in $FE2S2_LOG $N2_LOG; do
  echo "$(date '+%F %T') extension chain $$ start; commit $(git rev-parse HEAD); uncommitted code in code_diff_at_launch_2026-10-22.patch" >> $log/chain.log
  git diff HEAD -- sqdlab experiments/parameter_sweep_naive_grid_search.py main.py utils_sample_reallocation_optimized.py studies \
    > $log/code_diff_at_launch_2026-10-22.patch
done

( while kill -0 $$ 2>/dev/null; do
    footprints=$(top -l 1 -o mem -n 40 -stats pid,mem,command | awk '/python/ {printf "%s:%s ", $1, $2}')
    echo "$(date '+%F %T') $(memory_pressure -Q | tail -1 | grep -o '[0-9]*%') free | swap used $(sysctl -n vm.swapusage | awk '{print $6}') | $footprints"
    sleep 60
  done ) >> $N2_LOG/memory_footprint_extension_2026-10-22.log &

run_experiment() {   # lane tag, study, experiment name, log directory, extra sqdlab.sweep arguments
  local tag=$1 study=$2 experiment=$3 log=$4; shift 4
  echo "$(date '+%F %T') [$tag] start ${experiment#*pprot-analytical_max20_} $*" >> $log/chain.log
  $PY -m sqdlab.sweep $study $experiment "$@" 2>&1 | sed -u "s/^/[$tag] /" >> $log/chain.log
  local code=${pipestatus[1]}
  echo "$(date '+%F %T') [$tag] exit $code ${experiment#*pprot-analytical_max20_} $*" >> $log/chain.log
}

# 1. Fe2S2
lanes=()     # the lane subshells only: caffeinate and the footprint logger run until this script exits
( run_experiment fe2s2-dres1e-6-fixed $FE2S2_STUDY ${FE2S2_PREFIX}_1e-6_angleref_fixed_reference $FE2S2_LOG ) & lanes+=($!)
( run_experiment fe2s2-dres1e-6-psi0 $FE2S2_STUDY ${FE2S2_PREFIX}_1e-6_$PSI0 $FE2S2_LOG ) & lanes+=($!)
( for threshold in 1e-7 1e-8 1e-10; do
    run_experiment fe2s2-looser-fixed $FE2S2_STUDY ${FE2S2_PREFIX}_${threshold}_angleref_fixed_reference $FE2S2_LOG
  done ) & lanes+=($!)
( for threshold in 1e-7 1e-8 1e-10; do
    run_experiment fe2s2-looser-psi0 $FE2S2_STUDY ${FE2S2_PREFIX}_${threshold}_$PSI0 $FE2S2_LOG
  done ) & lanes+=($!)
wait $lanes
echo "$(date '+%F %T') Fe2S2 done" >> $FE2S2_LOG/chain.log

# 2. N2 14o at 1e5-1e7, from the phase-1 copy of the study (written now, from the study as it stands)
{ echo "# PHASE-1 COPY of $N2_STUDY, written by run_end_to_end_extension_chain.sh at $(date '+%F %T'): same experiments, names and seeds;"
  echo "# 1e8 removed and 3 main.py per experiment (2 lanes = 6 at 1e5-1e7). Not a study of its own: the report reads studies/."
  sed -E -e 's/^shots = \[100000, 1000000, 10000000, 100000000\]$/shots = [100000, 1000000, 10000000]/' \
         -e 's/^max_concurrent = [0-9]+.*$/max_concurrent = 3     # phase-1 copy: 2 lanes x 3 = 6 main.py at 1e5-1e7 (owner, 2026-10-22)/' $N2_STUDY
} > $N2_PHASE1_STUDY
lanes=()
( run_experiment n2-1e5-1e7-fixed $N2_PHASE1_STUDY ${N2_PREFIX}_spin_admission_support_residual_norm_1e-6_angleref_fixed_reference $N2_LOG --only residual_norm
  run_experiment n2-1e5-1e7-fixed $N2_PHASE1_STUDY ${N2_PREFIX}_spin_admission_support_residual_norm_1e-7_angleref_fixed_reference $N2_LOG ) & lanes+=($!)
( run_experiment n2-1e5-1e7-psi0 $N2_PHASE1_STUDY ${N2_PREFIX}_spin_admission_support_residual_norm_1e-6_$PSI0 $N2_LOG --only residual_norm
  run_experiment n2-1e5-1e7-psi0 $N2_PHASE1_STUDY ${N2_PREFIX}_spin_admission_support_residual_norm_1e-7_$PSI0 $N2_LOG ) & lanes+=($!)
wait $lanes
echo "$(date '+%F %T') N2 phase 1 (1e5-1e7) done" >> $N2_LOG/chain.log

# 3. N2 14o at 1e8, from studies/ (the 1e5-1e7 cells are done, so only 1e8 runs)
run_experiment n2-1e8 $N2_STUDY ${N2_PREFIX}_spin_admission_support_residual_norm_1e-6_angleref_fixed_reference $N2_LOG --only residual_norm
run_experiment n2-1e8 $N2_STUDY ${N2_PREFIX}_spin_admission_support_residual_norm_1e-6_$PSI0 $N2_LOG --only residual_norm
run_experiment n2-1e8 $N2_STUDY ${N2_PREFIX}_spin_admission_support_residual_norm_1e-6_angleref_fixed_reference $N2_LOG
run_experiment n2-1e8 $N2_STUDY ${N2_PREFIX}_spin_admission_support_residual_norm_1e-6_$PSI0 $N2_LOG
run_experiment n2-1e8 $N2_STUDY uniform_baseline_spin_targeted_final_solve $N2_LOG     # non-adaptive: its name has no window/enrichrounds tokens
echo "$(date '+%F %T') extension chain done" >> $N2_LOG/chain.log
echo "$(date '+%F %T') extension chain done" >> $FE2S2_LOG/chain.log
