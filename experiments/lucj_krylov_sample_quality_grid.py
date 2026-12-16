"""LUCJ and SKQD sample-quality grid at 10 orbitals (declared design: DECLARED_DESIGN.md in the data directory).

Runs standard_sqd.py (LUCJ arms) or standard_skqd.py (SKQD arms) of this worktree once per (arm, system, replicate, budget),
with the stored UCJ replicate seeds, and appends one JSON record per run to <data>/runs_<family>.jsonl. Done runs (same key,
exit code 0) are skipped, so the script resumes. Threads are pinned to 1 per process, as in sqdlab.sweep.

    .venv/bin/python experiments/lucj_krylov_sample_quality_grid.py lucj --workers 5
    .venv/bin/python experiments/lucj_krylov_sample_quality_grid.py skqd --workers 5
"""
import argparse
import csv
import glob
import hashlib
import json
import os
import re
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

WORKTREE = Path(__file__).resolve().parent.parent
MAIN = Path("/Users/rodrigo/Desktop/my_repos/seniority-sqd")
DATA = MAIN / "experiments" / "lucj_krylov_sample_quality_2026-10-25"
THREAD_VARS = ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS',
               'NUMEXPR_NUM_THREADS', 'PYCI_NUM_THREADS')
BUDGETS = (10_000, 100_000, 1_000_000, 10_000_000)
EIGENSOLVER_TOL = "1e-08"
# Uniform control: small budgets, because 1e3 uniform shots already fill the 10o split-spin product space (amendment 6)
UNIFORM_CONTROL_BUDGETS = (10, 30, 100, 300, 1_000, 10_000)

N2_DIR = MAIN / "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes"
N2_UCJ = MAIN / "experiments/N2_sweep_important_reruns/n2_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none"
FE2S2_UCJ = MAIN / ("experiments/Fe2S2_sweep_end_to_end_2026-10-21/"
                    "fe2s2_10o_end_to_end_fe2s2_reopt_ucj_ccsdreference-input_allownonconvergedccsd_tol1e-08_pprot-none")
SYSTEMS = {
    **{f"n2_{g}": dict(fcidump=N2_DIR / f"n2_{g.replace('.', '_')}_ccpvdz_10o10e_FCIDUMP",
                       t1=N2_DIR / f"n2_{g.replace('.', '_')}_ccpvdz_10o10e_t1.txt",
                       t2=N2_DIR / f"n2_{g.replace('.', '_')}_ccpvdz_10o10e_t2.npy",
                       seed_csvs=f"{N2_UCJ}/{g}/replicate_*/Results_*/standard_sqd_results_*.csv")
       for g in ("1.10", "1.50", "2.50")},
    "fe2s2_rhf": dict(fcidump=MAIN / "hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP",
                      seed_csvs=f"{FE2S2_UCJ}/fe2s2/replicate_*/Results_*/standard_sqd_results_*.csv"),
    # SKQD only; seeds are the RHF frame's (DECLARED_DESIGN.md)
    "fe2s2_casscf": dict(fcidump=MAIN / "hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805",
                         seed_csvs=f"{FE2S2_UCJ}/fe2s2/replicate_*/Results_*/standard_sqd_results_*.csv"),
}
LUCJ_ARMS = {   # arm: (connectivity, compressed, n_reps); U1/U3 rerun the stored UCJ rows at HEAD (amendment 1)
    "U1_all_to_all_truncated_reps1": ("all_to_all", False, 1),
    "U3_all_to_all_truncated_reps3": ("all_to_all", False, 3),
    "L1_heavy_hex_truncated_reps1": ("heavy_hex", False, 1),
    "L2_heavy_hex_truncated_reps3": ("heavy_hex", False, 3),
    "L3_heavy_hex_compressed_reps3": ("heavy_hex", True, 3),
    "L4_square_lattice_truncated_reps3": ("square_lattice", False, 3),
    "U3c_all_to_all_compressed_reps3": ("all_to_all", True, 3),
}
LUCJ_SYSTEMS = ("n2_1.10", "n2_1.50", "n2_2.50", "fe2s2_rhf")
SKQD_SYSTEMS = ("n2_1.10", "n2_1.50", "n2_2.50", "fe2s2_rhf", "fe2s2_casscf")
SKQD_INITIAL_DETERMINANTS = ("aufbau", "lowest_diagonal_energy")
# aufbau is the lowest-diagonal-energy determinant here (reference/fci_and_spectrum.csv): one arm (amendment 5)
SKQD_AUFBAU_IS_LOWEST_DIAGONAL = ("n2_1.10", "n2_1.50")
SKQD_TIME_STEPS = ("pi_over_spectral_range", "1.0")
KRYLOV_DIMENSION = 15


def replicate_seeds(system):
    """{replicate: seed} from the stored UCJ CSVs (split-spin rows); one seed per replicate, checked. The replicate is the
    directory's (replicate_<n>): sqdlab runs each replicate as a one-replicate driver call, so the CSV column is always 1."""
    seeds = {}
    for path in sorted(glob.glob(SYSTEMS[system]["seed_csvs"])):
        replicate = int(re.search(r"/replicate_(\d+)/", path).group(1))
        with open(path) as fh:
            for row in csv.DictReader(fh):
                if row["split_spins"] != "True":
                    continue
                seed = int(row["seed"])
                if seeds.setdefault(replicate, seed) != seed:
                    raise ValueError(f"{path}: replicate {replicate} has two seeds")
    if sorted(seeds) != [1, 2, 3, 4, 5]:
        raise ValueError(f"{system}: expected replicates 1-5, found {sorted(seeds)}")
    return seeds


def ccsd_preparation_bundle():
    """The CCSD bundle the stored Fe2S2 option-A rows used (one for all rows, checked)."""
    bundles = set()
    for path in glob.glob(SYSTEMS["fe2s2_rhf"]["seed_csvs"]):
        with open(path) as fh:
            bundles |= {row["ccsd_preparation"] for row in csv.DictReader(fh) if row["split_spins"] == "True"}
    if len(bundles) != 1:
        raise ValueError(f"expected one CCSD bundle, found {bundles}")
    bundle = Path(bundles.pop())
    return bundle if bundle.is_absolute() else MAIN / bundle


def lucj_jobs():
    bundle = ccsd_preparation_bundle()
    for system in LUCJ_SYSTEMS:
        spec = SYSTEMS[system]
        if system == "fe2s2_rhf":
            inputs = [str(spec["fcidump"]), "None", "None", "--ccsd_preparation", str(bundle), "--allow_nonconverged_ccsd"]
        else:
            inputs = [str(spec["fcidump"]), str(spec["t1"]), str(spec["t2"])]
        for replicate, seed in replicate_seeds(system).items():
            for arm, (connectivity, compressed, reps) in LUCJ_ARMS.items():
                for shots in BUDGETS:
                    argv = [sys.executable, str(WORKTREE / "standard_sqd.py"), *inputs, "--shots", str(shots),
                            "--reps", str(reps), "--split_spins", "--seed", str(seed), "--eigensolver_tol", EIGENSOLVER_TOL,
                            "--ucj_interaction_pairs_connectivity", connectivity]
                    if compressed:
                        argv.append("--ucj_compressed_double_factorization")
                    yield dict(family="lucj", arm=arm, system=system, replicate=replicate, seed=seed, shots=shots,
                               n_reps=reps, argv=argv)


def skqd_jobs():
    cache = DATA / "krylov_state_cache"
    for system in SKQD_SYSTEMS:
        for replicate, seed in replicate_seeds(system).items():
            for initial in SKQD_INITIAL_DETERMINANTS:
                if initial == "lowest_diagonal_energy" and system in SKQD_AUFBAU_IS_LOWEST_DIAGONAL:
                    continue
                for dt in SKQD_TIME_STEPS:
                    arm = f"SKQD_{initial}_dt-{dt}_d{KRYLOV_DIMENSION}"
                    for shots in BUDGETS:
                        key = f"{arm}_{system}_rep{replicate}_shots{shots}"
                        argv = [sys.executable, str(WORKTREE / "experiments" / "standard_skqd.py"), str(SYSTEMS[system]["fcidump"]),
                                "--shots", str(shots), "--seed", str(seed), "--eigensolver_tol", EIGENSOLVER_TOL,
                                "--split_spins", "--krylov_dimension", str(KRYLOV_DIMENSION), "--krylov_time_step", dt,
                                "--krylov_initial_determinant", initial, "--krylov_state_cache_dir", str(cache),
                                "--diagnostics_json", str(DATA / "skqd_diagnostics" / f"{key}.json")]
                        yield dict(family="skqd", arm=arm, system=system, replicate=replicate, seed=seed, shots=shots,
                                   initial_determinant=initial, time_step=dt, krylov_dimension=KRYLOV_DIMENSION, argv=argv)


def uniform_jobs():
    """Post-hoc control (DECLARED_DESIGN.md, amendment 6): uniform determinant sampling, same seeds, budgets and solve."""
    for system in SKQD_SYSTEMS:
        for replicate, seed in replicate_seeds(system).items():
            for shots in UNIFORM_CONTROL_BUDGETS:
                argv = [sys.executable, str(WORKTREE / "experiments" / "uniform_determinant_sampling_control.py"),
                        str(SYSTEMS[system]["fcidump"]), "--shots", str(shots), "--seed", str(seed),
                        "--eigensolver_tol", EIGENSOLVER_TOL]
                yield dict(family="uniform", arm="R0_uniform_determinants", system=system, replicate=replicate, seed=seed,
                           shots=shots, argv=argv)


def job_key(job):
    return f"{job['arm']}|{job['system']}|{job['replicate']}|{job['shots']}"


def provenance():
    head = subprocess.run(["git", "-C", str(WORKTREE), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    diff = subprocess.run(["git", "-C", str(WORKTREE), "diff", "HEAD", "--", "standard_sqd.py", "experiments/standard_skqd.py"],
                          capture_output=True, text=True).stdout
    untracked = subprocess.run(["git", "-C", str(WORKTREE), "status", "--porcelain", "--", "experiments/standard_skqd.py"],
                               capture_output=True, text=True).stdout.strip()
    return dict(git_commit=head, code_diff_sha256=hashlib.sha256(diff.encode()).hexdigest() if diff else None,
                standard_skqd_untracked=untracked.startswith("??"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("family", choices=["lucj", "skqd", "uniform"])
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--only_system", default=None, help="Run one system only (smoke runs)")
    parser.add_argument("--only_shots", type=int, default=None, help="Run one budget only (smoke runs)")
    args = parser.parse_args()

    records = DATA / f"runs_{args.family}.jsonl"
    done = set()
    if records.exists():
        with records.open() as fh:
            done = {r["key"] for r in map(json.loads, fh) if r["exit_code"] == 0}
    jobs = [j for j in {"lucj": lucj_jobs, "skqd": skqd_jobs, "uniform": uniform_jobs}[args.family]()
            if job_key(j) not in done and (args.only_system in (None, j["system"]))
            and (args.only_shots in (None, j["shots"]))]
    (DATA / "skqd_diagnostics").mkdir(exist_ok=True)
    prov = provenance()
    env = {**os.environ, **{k: "1" for k in THREAD_VARS}}
    lock = threading.Lock()
    print(f"{len(jobs)} runs to do ({len(done)} done) with {args.workers} workers; {prov}", flush=True)

    def run(job):
        start = time.time()
        result = subprocess.run(job["argv"], capture_output=True, text=True, cwd=WORKTREE, env=env)
        lines = [line for line in result.stdout.splitlines() if line.strip()]
        record = {k: v for k, v in job.items()}
        record.update(key=job_key(job), exit_code=result.returncode, wall_seconds=time.time() - start,
                      start=datetime.fromtimestamp(start, timezone.utc).isoformat(), **prov,
                      stderr_tail=result.stderr[-4000:])
        if result.returncode == 0:
            record.update(unique_sampled=int(lines[-3]), product_dimension=int(lines[-2]), energy=float(lines[-1]))
        with lock, records.open("a") as fh:
            fh.write(json.dumps(record) + "\n")
        status = "ok" if result.returncode == 0 else f"FAILED exit {result.returncode}"
        print(f"{record['key']}: {status} ({record['wall_seconds']:.1f} s)", flush=True)

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(run, jobs))


if __name__ == "__main__":
    main()
