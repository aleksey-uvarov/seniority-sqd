"""Launch the random-CR baseline (random_cr_sqd.py): one process per (system, replicate, shots), at most --workers at once.

Every argument of random_cr_sqd.py is written out in every command (owner: no silent default). Seeds are the grid's replicate seeds,
sqdlab's seed_for(seed_salt, system, replicate) (sqdlab/sweep.py), checked against the seeds and exact energies the grid reports
recorded; a mismatch stops the launcher before any run. A run whose identical command already succeeded (manifest record with exit code
0 and its CSV on disk) is skipped, so the launcher resumes.

Run from the repository root, e.g. the probe:
    PYTHONPATH=. .venv/bin/python experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/run_random_cr.py \
        --out_root random_cr_probe --replicates 1 --shots 10,20,30,50,100,200,300,500,1000,2000,5000,10000 --workers 2

The stretch arm (U x U): --out_root random_cr_pooled_alpha_and_beta_strings --pool_alpha_and_beta_strings, the same seeds and shots.

Outputs under <this folder>/<out_root>/: raw/<system>/replicate_<k>/random_cr_shots<S>.csv (the script's rows, one per recovery
iteration), logs/<system>_replicate_<k>_shots<S>.log (stdout and stderr), runs_manifest.jsonl (one record per run: command, seed,
start, end, wall seconds, exit code, git commit and dirty flag, package versions, sha256 of the FCIDUMP and, when the run starts, of
random_cr_sqd.py, standard_sqd.py and utils_sample_reallocation_optimized.py; the launch's code_state_<UTC>/ folder: HEAD, git diff, status).
"""
import argparse
import hashlib
import importlib.metadata as md
import json
import os
import subprocess
import sys
import threading
import time
import uuid
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
N2_DIR = "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes"
# system: (frame, FCIDUMP, exact singlet energy E_ref of the grid reports, seed salt of the grid)
SYSTEMS = {
    "1.10": ("HF", f"{N2_DIR}/n2_1_10_ccpvdz_10o10e_FCIDUMP", -109.0482316438802, "n2"),
    "1.50": ("HF", f"{N2_DIR}/n2_1_50_ccpvdz_10o10e_FCIDUMP", -108.92301971830987, "n2"),
    "2.50": ("HF", f"{N2_DIR}/n2_2_50_ccpvdz_10o10e_FCIDUMP", -108.75703369194126, "n2"),
    # the grid's CASSCF frame (its runs read an identical copy, sha256 a8cf4205..., under a shorter name)
    "fe2s2": ("CASSCF", "hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805", -116.51718030417176, "fe2s2"),
}
GRID_ROUND_RUNS = {"n2": REPO / "results/n2/rounds_and_shots_decided_during_the_run_grid/csv/n2_10o10e_expandingsectors_round_runs.csv",
                   "fe2s2": REPO / "results/fe2s2/rounds_and_shots_decided_during_the_run_grid/csv/fe2s2_10o10e_expandingsectors_round_runs.csv"}
# the loop's settings, explicit in every command
CR_ITERATIONS = 5
CARRYOVER_THRESHOLD = "none"          # off (the script's default; the package's own default is 1e-4)
REF_ORBITALS = "0,1,2,3,4"            # aufbau: orbitals 0-4 doubly occupied (PyCI's add_hartreefock_det, the HCI "hf" seed)
DAVIDSON_TOL = "1e-08"                # = the UCJ-SQD runs' --eigensolver-tol
DAVIDSON_MAX_CYCLE = "1000"           # = standard_sqd.SPLIT_SPIN_DAVIDSON_MAX_CYCLE
THREADS = "2"


def seed_for(salt: str, system: str, replicate: int) -> int:
    """sqdlab/sweep.py's seed_for, copied (sqdlab is being edited by another agent); checked against the grid's records below."""
    text = json.dumps([salt, system, replicate], separators=(',', ':'))
    return int.from_bytes(hashlib.sha256(text.encode()).digest()[:4], 'big')


def check_against_the_grid(replicates):
    for salt, path in GRID_ROUND_RUNS.items():
        df = pd.read_csv(path, usecols=["system", "replicate", "seed", "E_ref"], dtype={"system": str})
        for system, (_, _, e_ref, s) in SYSTEMS.items():
            if s != salt:
                continue
            g = df[df.system == system]
            if not len(g) or set(g.E_ref.unique()) != {e_ref}:
                raise SystemExit(f"E_ref of {system} differs from {path}: {sorted(g.E_ref.unique())}")
            for rep in replicates:
                recorded = set(g[g.replicate == rep].seed.unique())
                if recorded != {seed_for(salt, system, rep)}:
                    raise SystemExit(f"seed of {system} replicate {rep}: computed {seed_for(salt, system, rep)}, grid {recorded}")


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def command(system, replicate, shots, output, pool_alpha_and_beta_strings=False, span_of_the_configurations_only=False,
            soft_singlet_penalty=None):
    frame, fcidump, e_ref, salt = SYSTEMS[system]
    # the stretch arm (TASK.md step 5) adds one flag; the first arm's commands are unchanged
    return [sys.executable, str(REPO / "random_cr_sqd.py"), str(REPO / fcidump),
            "--shots", str(shots), "--seed", str(seed_for(salt, system, replicate)),
            "--cr_iterations", str(CR_ITERATIONS), "--carryover_threshold", CARRYOVER_THRESHOLD,
            "--ref_orbitals", REF_ORBITALS, "--fci_energy", repr(e_ref),
            "--davidson_tol", DAVIDSON_TOL, "--davidson_max_cycle", DAVIDSON_MAX_CYCLE,
            *(["--pool_alpha_and_beta_strings"] if pool_alpha_and_beta_strings else []),
            *(["--diagonalize_in_the_span_of_the_configurations_only"] if span_of_the_configurations_only else []),
            # since 2026-11-26 written out (random_cr_sqd.py's default is 0.2); the stored arms ran before the option
            *(["--soft_singlet_penalty", soft_singlet_penalty] if soft_singlet_penalty is not None else []),
            "--output", str(output)]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out_root", required=True,
                   help="folder under this one (random_cr_probe, random_cr, soft_singlet_penalty_0.2/random_cr)")
    p.add_argument("--systems", default="1.10,1.50,2.50,fe2s2")
    p.add_argument("--replicates", required=True, help="comma-separated, e.g. 1,2,3,4,5,6,7")
    p.add_argument("--shots", required=True, help="comma-separated shot levels")
    p.add_argument("--workers", type=int, required=True, help="processes at once (2 for the first two arms; at most 4)")
    p.add_argument("--pool_alpha_and_beta_strings", action="store_true",
                   help="the stretch arm: pass --pool_alpha_and_beta_strings (U x U) to every run")
    p.add_argument("--soft_singlet_penalty", required=True,
                   help="lambda (Ha) of the soft singlet constraint, or none for any spin; written into every command")
    p.add_argument("--diagonalize_in_the_span_of_the_configurations_only", action="store_true",
                   help="the third arm (2026-11-25): pass --diagonalize_in_the_span_of_the_configurations_only to every run")
    args = p.parse_args()
    systems = args.systems.split(",")
    replicates = [int(r) for r in args.replicates.split(",")]
    shot_levels = [int(s) for s in args.shots.split(",")]
    if args.workers > 4:
        raise SystemExit("at most 4 processes at once (TASK.md section 8: 2; the coordinator's later steps: 4)")
    check_against_the_grid(replicates)

    root = HERE / args.out_root
    (root / "logs").mkdir(parents=True, exist_ok=True)
    manifest = root / "runs_manifest.jsonl"
    done = set()
    if manifest.exists():
        for line in manifest.read_text().splitlines():
            rec = json.loads(line)
            if rec.get("exit_code") == 0 and Path(rec["output"]).exists():
                done.add(tuple(rec["argv"]))
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip()
    dirty = bool(subprocess.check_output(["git", "status", "--porcelain", "--untracked-files=no"], cwd=REPO, text=True).strip())
    launch = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H-%M-%SZ")
    provenance = dict(git_commit=commit, git_dirty=dirty, python=sys.version.split()[0], code_state=f"code_state_{launch}",
                      versions={p: md.version(p) for p in ("qiskit-addon-sqd", "pyscf", "numpy", "qiskit", "qc-pyci")},
                      threads=THREADS)
    env = {**os.environ, "PYTHONPATH": str(REPO), **{k: THREADS for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                                                                         "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "PYCI_NUM_THREADS")}}
    lock = threading.Lock()
    jobs = []
    for system in systems:
        for replicate in replicates:
            for shots in shot_levels:
                out = root / "raw" / system / f"replicate_{replicate}" / f"random_cr_shots{shots}.csv"
                argv = command(system, replicate, shots, out, args.pool_alpha_and_beta_strings,
                               args.diagonalize_in_the_span_of_the_configurations_only, args.soft_singlet_penalty)
                if tuple(argv) in done:
                    continue
                if out.exists():      # a CSV without a success record: kept aside, never appended to
                    out.rename(out.with_name(f"{out.stem}.stale_{uuid.uuid4().hex[:8]}.csv"))
                jobs.append((system, replicate, shots, out, argv))
    # small shot levels first, so every system's curve fills from the bottom
    jobs.sort(key=lambda j: (j[2], j[0], j[1]))
    print(f"{len(jobs)} runs to do ({len(done)} already done) with {args.workers} worker(s)", flush=True)
    if jobs:          # the working tree this launch runs: HEAD, its diff and status
        state = root / f"code_state_{launch}"
        state.mkdir()
        (state / "HEAD.txt").write_text(commit + "\n")
        for name, git in (("git_diff_HEAD.patch", ["diff", "HEAD"]), ("git_status.txt", ["status", "--porcelain"])):
            (state / name).write_text(subprocess.check_output(["git", *git], cwd=REPO, text=True))

    def run(job):
        system, replicate, shots, out, argv = job
        out.parent.mkdir(parents=True, exist_ok=True)
        log = root / "logs" / f"{system}_replicate_{replicate}_shots{shots}.log"
        # hashed when the run starts, the files it imports: the solves live in standard_sqd.py, S^2 in utils_sample_reallocation_optimized.py
        code = {f"{name}_sha256": sha256(REPO / f"{name}.py") for name in ("random_cr_sqd", "standard_sqd", "utils_sample_reallocation_optimized")}
        start, t0 = datetime.now(timezone.utc).isoformat(), time.time()
        with log.open("w") as fh:
            exit_code = subprocess.run(argv, cwd=REPO, env=env, stdout=fh, stderr=subprocess.STDOUT).returncode
        rec = dict(system=system, frame=SYSTEMS[system][0], fcidump=SYSTEMS[system][1], fcidump_sha256=sha256(REPO / SYSTEMS[system][1]),
                   replicate=replicate, seed=seed_for(SYSTEMS[system][3], system, replicate), shots=shots, argv=argv,
                   output=str(out), log=str(log), start=start, end=datetime.now(timezone.utc).isoformat(),
                   wall_seconds=time.time() - t0, exit_code=exit_code, **provenance, **code)
        with lock, manifest.open("a") as fh:
            fh.write(json.dumps(rec) + "\n")
        return rec

    failed = 0
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for fut in as_completed([pool.submit(run, j) for j in jobs]):
            rec = fut.result()
            failed += rec["exit_code"] != 0
            print(f"{rec['end'][11:19]} {rec['system']} rep {rec['replicate']} shots {rec['shots']}: exit {rec['exit_code']}, "
                  f"{rec['wall_seconds']:.1f} s", flush=True)
    print(f"done: {len(jobs) - failed} succeeded, {failed} failed", flush=True)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
