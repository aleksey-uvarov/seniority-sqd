#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=1-00:00:00
#SBATCH --account=def-izmaylov
#SBATCH --array=1-3
#SBATCH --job-name=fe2s2_22e16o_b_eps2
#SBATCH --output=logs/fe2s2_22e16o_b_eps2_%A_%a.out

# ============================================================
# [2Fe-2S] (22e,16o) SQuAD on Trillium: b in {1e5, 1e6} shots x epsilon_2 in {3e-3, 3e-4} Ha, three replicates (owner, 2026-12-13).
# One array task per replicate, one node each (3 nodes); the four (b, epsilon_2) runs of a replicate share its node.
#
# Settings: the laptop runs' (experiments/fe2s2_22e16o_overnight_past_round_4_af_seed_2026-12-12/main.cmd): AF seed
# aaaaa222222bbbbb, epsilon_1 1e-5 Ha, b to the highest-scored state, exact PT, en-csf angles referenced to psi_0 capped at pi/5,
# fermi_level_distance, spin targeting, diag_h1, sample only. Changed: b and epsilon_2 per cell; the admission scorer is
# support_residual_norm_not_squared with epsilon_2 in Ha (the laptop passed the squared scorer, 1e-6 Ha^2 = 1e-3 Ha); seeds are the
# [2Fe-2S] headline's replicate seeds (sqdlab.sweep.seed_for('fe2s2', 'fe2s2', r); replicate 1 = 2689948329, the laptop's);
# --nparal 8, PYCI_NUM_THREADS 12, --residual_couplings_kept_across_rounds_gib 64 (laptop: 0; same results to the last bit, O-67).
# Kept couplings cost ~48 kB per bag determinant at (22e,16o) (~4,000 x 12 B), so 64 GiB keeps the first ~1.4M determinants and saves
# ~1.1 ms per kept determinant every later round (O-67: ~280 ns per coupling evaluation); the four runs' 256 GiB of the node's
# ~755 GiB leave ~390 GiB under the guard's 85 % for solves, ~24M determinants summed at ~16 kB each.
# Check: replicate 1 at b = 1e5 must print round 1's E0 = -116.07118287 Ha, the laptop's (epsilon_2 acts from round 2 on).
#
# WALL TIME. main.py writes its outputs only when its rounds end; a kill at the time limit loses every round. The guard
# (guard_rounds_against_wall_time_and_node_memory.py, beside this script) writes the round in progress into a run's stop file when
# that round and the next, each predicted at 2.5x the round before, would not both end an hour before the limit. The run then ends
# after that round with every output, and the next job resumes it (--resume_after_the_rounds_in_round_psi0_file, from the newest
# part that exited 0). Submit a chain; a job whose four runs have finished exits in seconds:
#   cd $SCRATCH/seniority-sqd && git pull && mkdir -p logs
#   SCRIPT=experiments/ref_scripts/run_fe2s2_22e16o_b_eps2_sweep_trillium.sh
#   JOB=$(sbatch --parsable $SCRIPT)
#   JOB=$(sbatch --parsable --dependency=afterany:$JOB $SCRIPT)      # day 2, and again for day 3
# More replicates later: sbatch --array=4-5 $SCRIPT (two more nodes).
#
# MEMORY. A Trillium CPU node has 768 GiB, ~755 GiB usable (Trillium Quickstart); jobs get whole nodes. Laptop: ~16 kB per bag
# determinant at the solve's peak without kept couplings (3.14M determinants, 51 GB); with the 64 GiB of couplings per run, the
# four runs' bags can sum to ~24M determinants. epsilon_2 = 3e-4 admits ~6x the sectors of 1e-3 per round (laptop round 6
# scores); b = 1e6 gives 10x the shots at fixed scores (trajectories then diverge), so (1e6, 3e-4) is expected to reach memory first. The guard predicts each
# run's next bag from its last bag ratio and its peak from its last solved round, and stops the largest predicted peak after its
# round in progress when the four would pass 85 % of the node; such a run is finished ("memory"), not resumed. A solve that
# fails anyway (MemoryError) makes main.py exit non-zero (ledger O-75): the part goes to crashed_parts and the next job resumes it
# from its last finished round, twice at most.
# CORES. PyCI 0.6.1 builds the operator and runs the matvec on one core, so a run cannot use more than its angle workers and
# PyCI threads: about 48 of the 192 cores are busy at most. The node is taken for its memory.
#
# OUTPUTS on $SCRATCH (never commit them): experiments/fe2s2_22e16o_b_eps2_sweep_trillium_2026-12-13/replicate_<r>/
#   b<b>_epsilon2_<eps2>/part_<n>/   one job's main.py: main.cmd, main.stdout, main.stderr, exit_code, every export file
#   b<b>_epsilon2_<eps2>/            ucsf_cache/ (kept for the resumes), round_times.tsv (the guard's), finished (why it ended)
#   guard_<job>.log, node_memory_<job>.csv, provenance_<job>.txt
# The newest part with exit_code 0 holds every round (a resume rewrites the replayed rounds). Copy back to a NEW laptop folder.
# To stop a run by hand: echo <round> > .../b<b>_epsilon2_<eps2>/stop_after_round (empty = after the round in progress).
# To keep a run from being resumed: echo <why> > .../b<b>_epsilon2_<eps2>/finished.
# ============================================================

set -uo pipefail
REPLICATE=${SLURM_ARRAY_TASK_ID:?submit with sbatch (an array task per replicate)}
# sqdlab.sweep.seed_for('fe2s2', 'fe2s2', r) for r = 1..5, the [2Fe-2S] headline's replicate seeds (written out: no sqdlab import here)
SEEDS=(2689948329 645016387 3034352549 4096056212 1240680377)
SEED=${SEEDS[$(( REPLICATE - 1 ))]:?no seed for replicate $REPLICATE}
B_VALUES=(100000 1000000)
EPSILON_2_VALUES=(3e-3 3e-4)
ANGLE_WORKERS=8                  # --nparal; 15 deadlocked a pair selection once (bug ledger O-19), 9 and below ran
RESIDUAL_COUPLINGS_GIB=64          # a speed knob (results identical); more keeps more rows' couplings, less leaves more room for the bag
FCIDUMP=hamiltonians/Fe2S2/FFP/fe2s2_22e16o_casscf_FCIDUMP_20261009
STUDY=experiments/fe2s2_22e16o_b_eps2_sweep_trillium_2026-12-13
GUARD=experiments/ref_scripts/guard_rounds_against_wall_time_and_node_memory.py

echo "Job ${SLURM_JOB_ID} (replicate $REPLICATE) on $(hostname), ${SLURM_CPUS_PER_TASK:-?} cores, started $(date)"
module load StdEnv/2023 python/3.11 scipy-stack
cd "$SCRATCH/seniority-sqd" || exit 1
source venv/bin/activate
python main.py --help > /dev/null || { echo "ERROR: main.py does not import in this venv"; exit 1; }
python -c "import pyci; assert hasattr(pyci.sparse_op, 'reserve')" || { echo "ERROR: PyCI lacks sparse_op.reserve (O-69)"; exit 1; }

export PYTHONUNBUFFERED=1        # the guard reads main.py's stdout as it is printed
export PYCI_NUM_THREADS=12 OMP_NUM_THREADS=12 MKL_NUM_THREADS=12 OPENBLAS_NUM_THREADS=12 NUMEXPR_NUM_THREADS=12
export NUMPY_MADVISE_HUGEPAGE=0  # THP compaction stalls, the likely cause of <S^2> 1000x slower on Trillium (2026-10-12)

REPLICATE_DIR=$STUDY/replicate_$REPLICATE
mkdir -p "$REPLICATE_DIR"
DEADLINE=$(date -d "$(squeue -h -j "$SLURM_JOB_ID" -o %e)" +%s 2>/dev/null) || DEADLINE=$(( $(date +%s) + 86400 ))
# the rebuild cache locks its entries with flock; a filesystem without it would fail at the first cache miss
python -c "import fcntl, sys; fcntl.flock(open(sys.argv[1], 'w'), fcntl.LOCK_EX | fcntl.LOCK_NB)" "$REPLICATE_DIR/.flock_check" \
    || { echo "ERROR: flock fails on $REPLICATE_DIR"; exit 1; }

{
    echo "job $SLURM_JOB_ID, replicate $REPLICATE, seed $SEED, node $(hostname), started $(date), deadline $(date -d @"$DEADLINE")"
    echo "HEAD $(git rev-parse HEAD)"; git status --porcelain --untracked-files=no
    grep -E '^(MemTotal|CommitLimit)' /proc/meminfo; echo "vm.overcommit_memory $(cat /proc/sys/vm/overcommit_memory)"
    env | grep -E '_NUM_THREADS|NUMPY_MADVISE' | sort
    python --version; pip freeze
} > "$REPLICATE_DIR/provenance_$SLURM_JOB_ID.txt"
git diff --binary HEAD > "$REPLICATE_DIR/source_changes_$SLURM_JOB_ID.patch"
sha256sum "$FCIDUMP" > "$REPLICATE_DIR/hamiltonian_$SLURM_JOB_ID.sha256"
# strict overcommit counts O-69's reserved (untouched) operator room: solves would fail at a much smaller bag
[[ $(cat /proc/sys/vm/overcommit_memory) == 2 ]] && echo "WARNING: vm.overcommit_memory = 2; O-69 reservations may fail early"

COMMON=("$FCIDUMP" 0 15 0 15 --mp2_ampld_thrsh 0.0 --max_seniority 10 --nparal "$ANGLE_WORKERS" --orbene_source diag_h1
    --pair_amplitude_source en-csf --eigensolver_tol 1e-08 --residual_couplings_kept_across_rounds_gib "$RESIDUAL_COUPLINGS_GIB"
    --seed "$SEED" --export_allocation --export_round_history --export_subspace_ground_states --adaptive_sampling
    --per_state_seeding --enforce_spin_symmetry --en_csf_angle_cap_magnitude fifth_pi --ucsf_pair_excitation_order fermi_level_distance
    --adaptive_sampling_scorer en --exploration 0.0 --adaptation 1.0
    --rounds_policy until_energy_lowering_below_threshold --rounds_policy_energy_lowering_threshold 1e-05
    --shots_per_round_policy fixed_shots_to_highest_scored_state --no_explicit_access_to_qsense_amplitudes --enrich_between_rounds
    --seed_reference_determinant aaaaa222222bbbbb --seed_reference_name AF --sector_admission_scorer support_residual_norm_not_squared
    --en_csf_angle_reference previous_round_psi0 --sample_only)

CELLS=(); PARTS=(); PIDS=(); GUARD_CELLS=()
for B in "${B_VALUES[@]}"; do
    for EPSILON_2 in "${EPSILON_2_VALUES[@]}"; do
        CELL=$REPLICATE_DIR/b${B}_epsilon2_${EPSILON_2}
        NAME=$(basename "$CELL")
        if [[ -e $CELL/finished ]]; then
            echo "[$NAME] finished: $(cat "$CELL/finished")"; continue
        fi
        if [[ $(cat "$CELL/crashed_parts" 2>/dev/null | wc -l) -ge 2 ]]; then
            echo "[$NAME] skipped: two parts crashed ($CELL/crashed_parts)"; continue
        fi
        mkdir -p "$CELL/ucsf_cache"
        LAST=$(ls -d "$CELL"/part_* 2>/dev/null | sed 's/.*part_//' | sort -n | tail -1)
        PART_DIR=$CELL/part_$(( ${LAST:-0} + 1 ))
        # resume from the newest part that exited 0: its round_psi0 file and the round files beside it are whole
        SOURCE=""
        for N in $(ls -d "$CELL"/part_* 2>/dev/null | sed 's/.*part_//' | sort -rn); do
            if [[ $(cat "$CELL/part_$N/exit_code" 2>/dev/null) == 0 ]]; then
                SOURCE=$(ls "$CELL/part_$N"/round_psi0_*.npz 2>/dev/null | head -1); break
            fi
        done
        mkdir -p "$PART_DIR"
        rm -f "$CELL/stop_after_round" "$CELL/stopped_by_guard"   # a stale stop file would end the run after its first round
        ARGS=(main.py "${COMMON[@]}" --shots_per_round_policy_fixed_shots "$B" --sector_admission_threshold "$EPSILON_2"
            --cache_dir "$CELL/ucsf_cache" --output_dir "$PART_DIR"
            --sample_output "$PART_DIR/sampled_sds_replicate${REPLICATE}_b${B}_epsilon2_${EPSILON_2}.txt"
            --file_that_stops_the_rounds "$CELL/stop_after_round" ${SOURCE:+--resume_after_the_rounds_in_round_psi0_file "$SOURCE"})
        echo "python ${ARGS[*]}" > "$PART_DIR/main.cmd"
        ( python "${ARGS[@]}" > "$PART_DIR/main.stdout" 2> "$PART_DIR/main.stderr"; echo $? > "$PART_DIR/exit_code" ) &
        PIDS+=($!); CELLS+=("$CELL"); PARTS+=("$PART_DIR")
        echo "[$NAME] $(basename "$PART_DIR"), seed $SEED${SOURCE:+, resumed from $SOURCE}"
    done
done
(( ${#PIDS[@]} )) || { echo "every run of replicate $REPLICATE has finished"; exit 0; }

# the guard watches main.py itself, the subshell's child
sleep 5
for i in "${!PIDS[@]}"; do
    MAIN_PID=$(pgrep -P "${PIDS[$i]}" -f main.py | head -1)
    GUARD_CELLS+=(--cell "${CELLS[$i]}" "${MAIN_PID:-${PIDS[$i]}}" "${PARTS[$i]}/main.stdout" "${PARTS[$i]}/main.stderr"
                  "${CELLS[$i]}/stop_after_round")
done
python "$GUARD" --deadline_epoch "$DEADLINE" --margin_seconds 3600 --memory_fraction 0.85 --part "job$SLURM_JOB_ID" \
    --residual_couplings_kept_across_rounds_gib "$RESIDUAL_COUPLINGS_GIB" \
    --memory_log "$REPLICATE_DIR/node_memory_$SLURM_JOB_ID.csv" "${GUARD_CELLS[@]}" > "$REPLICATE_DIR/guard_$SLURM_JOB_ID.log" 2>&1 &
GUARD_PID=$!
# without the guard the time limit would kill the runs mid-round: stop them after their round in progress, to be resumed
sleep 120
if ! kill -0 "$GUARD_PID" 2>/dev/null; then
    echo "ERROR: the guard died ($REPLICATE_DIR/guard_$SLURM_JOB_ID.log); every run stops after its round in progress"
    for CELL in "${CELLS[@]}"; do
        echo "time after the round in progress: the guard died" > "$CELL/stopped_by_guard"; : > "$CELL/stop_after_round"
    done
fi

for i in "${!PIDS[@]}"; do
    wait "${PIDS[$i]}"
    CELL=${CELLS[$i]}; PART_DIR=${PARTS[$i]}; NAME=$(basename "$CELL")
    ENDS=$(grep -o 'run ends after round [0-9]*: [a-z_]*' "$PART_DIR/main.stdout" | tail -1)
    # The stop line precedes exports. A failed export must remain retryable even after that line.
    if [[ $(cat "$PART_DIR/exit_code" 2>/dev/null) != 0 ]]; then
        echo "$(basename "$PART_DIR") exit $(cat "$PART_DIR/exit_code" 2>/dev/null)" >> "$CELL/crashed_parts"
        echo "[$NAME] failed before exports completed: ${ENDS:-no end line}"
        continue
    fi
    case "$ENDS" in
        *stop_file)
            if grep -q '^memory' "$CELL/stopped_by_guard" 2>/dev/null; then cp "$CELL/stopped_by_guard" "$CELL/finished"
            elif [[ ! -e $CELL/stopped_by_guard ]]; then echo "$ENDS (stop file written by hand)" > "$CELL/finished"
            fi ;;                                                          # stopped for time: the next job resumes it
        *energy_lowering_below_threshold|*no_score_left) echo "$ENDS" > "$CELL/finished" ;;
        *) echo "$(basename "$PART_DIR") exit $(cat "$PART_DIR/exit_code" 2>/dev/null)" >> "$CELL/crashed_parts" ;;
    esac
    echo "[$NAME] exit $(cat "$PART_DIR/exit_code" 2>/dev/null): ${ENDS:-no end line (crash, see main.stderr)}"
done
kill "$GUARD_PID" 2>/dev/null
echo "Finished $(date)"
