#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=0-12:00:00
#SBATCH --account=def-izmaylov
#SBATCH --job-name=n2_14o_window0-13_growth
#SBATCH --output=logs/n2_14o_window0-13_growth_%x_%j.out

# ============================================================
# N2 (10e,14o), window 0-13: the generated experiments of studies/n2_14o_window0-13_growth.toml (three replicates, CSF-span cutoff 1e-12),
# in three one-node jobs, one per PART (the first argument). Each job releases its node when its work ends; at most two run at once.
#   warmup     builds the UCSF caches the experiments need (one per geometry), all at once with WARMUP_WORKERS workers each. The
#              sweep would build them one at a time (they share the cache's .warmup.lock) with --nparal = the experiment's cores,
#              and 15 workers deadlocked the pair selection (bug ledger O-19). ~1.5-2.5 h (laptop: 6,600-9,400 s each with 6 workers).
#   nogrowth   no growth: exact PT, Good-Turing and uniform, all 27 calls at once (162 of 192 cores). The long job.
#   growth     the two growth arms (36 + 18 cores): 54 of 192 cores, a shorter job.
# nogrowth and growth need the caches: submit them after warmup (below); they refuse to start if a cache is missing. Two sampling
# nodes, not one: on one node the no-growth arm would run in two waves. Not more: an experiment cannot be split between nodes (one
# sweep per experiment directory, .sweep.lock).
#
# Unlike the older scripts in this folder (which called parameter_sweep_naive_grid_search.py with hand-made n_jobs/nparal), the
# study runs through sqdlab.sweep: stages, driver flags and each experiment's parallelism come from the TOML ([experiment.resources]:
# max_concurrent calls at once, each with min(jobs, cores // max_concurrent) cells at once, one core per cell).
#
# Before submitting (from $SCRATCH/seniority-sqd, a git clone of the branch):
#   1. copy the two UCJ-SQD run directories (156 KB each; the study's [benchmark] dir entries, without which it does not load):
#        rsync -a --relative \
#          "experiments/N2_14o_sweep_sector_growth/n2_14o_sector_growth_1.10+1.50+2.50_HF_ucj_tol1e-08_nosplitspins_pprot-none" \
#          "experiments/N2_14o_sweep_sector_growth/n2_14o_sector_growth_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none" \
#          <trillium>:'$SCRATCH'/seniority-sqd/
#   2. mkdir -p logs
#      SCRIPT=experiments/ref_scripts/run_n2_14o_window0-13_growth_trillium.sh
#      WARMUP=$(sbatch --parsable --job-name=warmup --time=0-04:00:00 $SCRIPT warmup)
#      sbatch --dependency=afterok:$WARMUP --job-name=nogrowth $SCRIPT nogrowth
#      sbatch --dependency=afterok:$WARMUP --job-name=growth $SCRIPT growth
#   A second argument runs one stage only, e.g. post-processing of finished samples:  sbatch --job-name=nogrowth_pp $SCRIPT nogrowth pp
#
# 2026-10-12 extension (1e8 shots, uniform_sectors under growth, arm (d) R = 9 with 1/3 uniform in round 1): two more parts.
#   round1uniform  arm (d), its three experiments (36 + 24 + 12 cores).
#   all            every generated experiment on ONE node, 180 of 192 cores (each experiment's [resources] was resized to the work left).
#                  Needs 24 h: R = 9 at 1e8 without growth projects to ~9 / 12 / 15 h of sampling per cell at 1.10 / 1.50 / 2.50 A
#                  (Trillium 2026-10-09: R = 9 at 1e7 took 289 / 380 / 480 min, x1.9 per decade), then its post-processing.
#   The no-growth samples of 2026-10-09 were never post-processed (TIMEOUT in the slow <S^2>), so post-process them first, then run the rest:
#      PP=$(sbatch --parsable --job-name=nogrowth_pp $SCRIPT nogrowth pp)
#      sbatch --dependency=afterok:$PP --job-name=all --time=1-00:00:00 $SCRIPT all
# Afterwards copy experiments/N2_14o_sweep_window0-13_growth back to a NEW folder on the laptop, not over the laptop's copy: replicate 1
# is rerun here with the same seeds, so its R = 3 energies should match the laptop's (a free reproducibility check) before the copy
# replaces them. Then python -m sqdlab.report on the laptop.
#
# RESUME: safe to resubmit any part; the driver skips the cells already in each method's JSONL and the warm-up skips cached UCSF keys.
# WALL TIME: 12 h for nogrowth and growth, a guess (~162 and ~45 runs). The long pole is exact PT without growth at 1e7 shots, R = 9
# (not timed; R = 3: 70-95 min per geometry on the laptop), then its post-processing. A run cut by the limit is redone on resubmission.
# MEMORY: one geometry's sweep (~18 processes) peaked at 6.2 GB on the laptop, so ~160 processes need roughly 60-90 GB.
# ============================================================

set -uo pipefail
STUDY=studies/n2_14o_window0-13_growth.toml
WARMUP_WORKERS=9     # per cache; 15 deadlocked the pair selection (O-19), 6 and 9 ran
PART=${1:-}
STAGE=${2:-}     # optional: one sqdlab.sweep stage (sample, pp, ...), e.g. "pp" to post-process finished samples without starting new sampling
# each part's experiments, by the suffix that ends their names
ROUND1UNIFORM="nogrowth_round1uniform1-3 growth_sectors0_round1uniform1-3 growth_sectors0-2-4_round1uniform1-3"
case "$PART" in
    warmup)   SUFFIXES="nogrowth_even growth_sectors0_even growth_sectors0-2-4_even $ROUND1UNIFORM" ;;
    nogrowth) SUFFIXES="nogrowth_even" ;;
    growth)   SUFFIXES="growth_sectors0_even growth_sectors0-2-4_even" ;;
    round1uniform) SUFFIXES="$ROUND1UNIFORM" ;;
    all)      SUFFIXES="nogrowth_even growth_sectors0_even growth_sectors0-2-4_even $ROUND1UNIFORM" ;;
    *) echo "ERROR: give the part to run: warmup, nogrowth, growth, round1uniform or all (got '$PART')"; exit 1 ;;
esac

echo "Job ${SLURM_JOB_ID:-local} ($PART) on $(hostname), ${SLURM_CPUS_PER_TASK:-?} cores, started $(date)"

module load StdEnv/2023 python/3.11 scipy-stack
cd "$SCRATCH/seniority-sqd" || exit 1
source venv/bin/activate
python -c "import pyscf, pyci, openfermion, joblib, sqdlab; print('Packages OK')" || { echo "ERROR: venv not set up properly"; exit 1; }
mkdir -p logs

# sqdlab.sweep pins the BLAS/OpenMP/PyCI threads of every driver to 1 (sqdlab/sweep.py THREAD_VARS); the warm-ups below get the same
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYCI_NUM_THREADS=1
# NumPy madvises every array >= 4 MB for huge pages, and Trillium's THP defrag = madvise makes each first touch compact memory. On a node
# fragmented by hours of drivers, <S^2> (spin_square: dozens of 32 MB temporaries) took 3,000-5,000 s instead of 4 s (2026-10-09 runs).
export NUMPY_MADVISE_HUGEPAGE=0
grep -E '^compact_(stall|fail|success)' /proc/vmstat | tr '\n' ' '; echo "(kernel compaction counters at start)"

if [[ "$PART" == warmup ]]; then
    # The warm-up calls the sweep would make (one per missing UCSF cache key), run at once with WARMUP_WORKERS workers each.
    python - "$STUDY" "$WARMUP_WORKERS" "logs/n2_14o_window0-13_growth_warmup_${SLURM_JOB_ID:-local}" $SUFFIXES <<'EOF'
import subprocess, sys
from pathlib import Path
from sqdlab.config import load_study
from sqdlab.layout import REPO_ROOT
from sqdlab.sweep import plan
study, workers, log_prefix, suffixes = load_study(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4:]
calls = {}
for exp in study.experiments.values():
    if exp.generate and any(exp.name.endswith('_' + s) for s in suffixes):
        for call in plan(study, exp):
            if call.stage == 'warmup':
                calls.setdefault(call.cache_key, (exp, call))
if not calls:
    print('every UCSF cache exists; nothing to warm up')
    sys.exit(0)
running = []
for key, (exp, call) in calls.items():
    argv = list(call.argv)
    argv[argv.index('--nparal') + 1] = workers
    call.output.mkdir(parents=True, exist_ok=True)
    log = Path(f'{log_prefix}_{call.output.name}.out')
    print(f'{key}: {workers} workers -> {log}', flush=True)
    running.append((exp, key, subprocess.Popen(argv, cwd=REPO_ROOT, stdout=log.open('w'), stderr=subprocess.STDOUT)))
failed = []
for exp, key, proc in running:
    code = proc.wait()
    built = (REPO_ROOT / exp.cache_dir / key / 'manifest.json').is_file()
    print(f'{key}: exit {code}, cache {"built" if built else "MISSING"}', flush=True)
    if code or not built:
        failed.append(key)
sys.exit(f'warm-ups failed: {failed}' if failed else 0)
EOF
    CODE=$?
    echo "Finished $(date), exit $CODE"
    exit $CODE
fi

# The part's experiments, after three checks: the study loads (its data directories are here), every suffix names one experiment, and no
# experiment wider than 9 cores still needs a warm-up (its --nparal would be its cores; 15 deadlocked the pair selection, O-19).
mapfile -t EXPERIMENTS < <(python - "$STUDY" "${SLURM_CPUS_PER_TASK:-192}" $SUFFIXES <<'EOF'
import sys
from sqdlab.config import load_study
from sqdlab.sweep import plan
study, node, suffixes = load_study(sys.argv[1]), int(sys.argv[2]), sys.argv[3:]
generated = []
for suffix in suffixes:
    matches = [exp for exp in study.experiments.values() if exp.generate and exp.name.endswith('_' + suffix)]
    if len(matches) != 1:
        sys.exit(f'suffix {suffix!r} matches {len(matches)} experiments')
    generated += matches
for exp in generated:
    if (exp.resources.cores or 0) > 9 and any(call.stage == 'warmup' for call in plan(study, exp)):
        sys.exit(f'{exp.name}: a UCSF cache is missing and cores = {exp.resources.cores} (> 9 deadlocks the pair selection, O-19); '
                 'run the warmup part first')
total = sum(exp.resources.cores or 0 for exp in generated)
print(f'{len(generated)} experiments, {total} of {node} cores at most', file=sys.stderr)
if total > node:
    sys.exit(f'the experiments ask for {total} cores, the node has {node}')
for exp in generated:
    print(exp.name)
EOF
) || exit 1
(( ${#EXPERIMENTS[@]} )) || { echo "ERROR: no experiment to run"; exit 1; }

PIDS=()
for EXP in "${EXPERIMENTS[@]}"; do
    LOG="logs/n2_14o_window0-13_growth_${PART}_${SLURM_JOB_ID:-local}_${EXP##*max20_}.out"
    python -m sqdlab.sweep "$STUDY" "$EXP" ${STAGE:+--stage "$STAGE"} > "$LOG" 2>&1 &
    PIDS+=($!)
    echo "[${EXP##*max20_}] PID ${PIDS[-1]} -> $LOG"
done

ALL_OK=0
for i in "${!EXPERIMENTS[@]}"; do
    wait "${PIDS[$i]}"; CODE=$?
    echo "[${EXPERIMENTS[$i]##*max20_}] exit $CODE"
    (( CODE != 0 )) && ALL_OK=$CODE
done
grep -E '^compact_(stall|fail|success)' /proc/vmstat | tr '\n' ' '; echo "(kernel compaction counters at end)"
echo "Finished $(date), overall exit $ALL_OK"
exit $ALL_OK
