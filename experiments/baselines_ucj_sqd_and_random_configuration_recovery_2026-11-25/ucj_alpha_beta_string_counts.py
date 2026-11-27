"""The alpha and beta string counts of the UCJ-SQD rows the table reads (UCJ reps 3, split spins on), which the UCJ CSVs do not record.

The UCJ driver (experiments/parameter_sweep_standard_sqd.py) records only SDs_pre_split = the distinct sampled determinants (stdout line -3
of standard_sqd.py) and SDs_final = |A| x |B|. This reruns standard_sqd.py's own sampling for every such row with --sample_only (the same
command the driver builds: FCIDUMP, t1/t2 or the CCSD preparation, shots, reps 3, split spins, seed, tolerance; sampling happens before
the solve, so the draws are the row's), under the drivers' thread settings (1), and counts the distinct alpha and beta strings of the
written determinants. A row is accepted only if the distinct determinants equal its SDs_pre_split and |A| x |B| equals its SDs_final,
which checks that the sample was reproduced exactly. standard_sqd.py is run, not edited.

    PYTHONPATH=. .venv/bin/python experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/ucj_alpha_beta_string_counts.py

Output: ucj_alpha_beta_string_counts.csv here (one row per UCJ table row); the sampled determinants in ucj_sampled_determinants/.
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_baseline_runs_table as table  # noqa: E402  (the same UCJ sources and selection as the table)

HERE, REPO = table.HERE, table.REPO
ENV = {**os.environ, **{k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                                         "NUMEXPR_NUM_THREADS", "PYCI_NUM_THREADS")}}


def count(job):
    row, raw = job
    out = HERE / "ucj_sampled_determinants" / row["system"] / f"replicate_{row['replicate']}" / f"shots{row['shots']}_reps3.txt"
    out.parent.mkdir(parents=True, exist_ok=True)
    fcidump = REPO / ("hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/" + raw.molecule
                      if row["system"] != "fe2s2" else "hamiltonians/Fe2S2/CASSF_ROHF_orbenes/" + raw.molecule)
    stem = fcidump.name.rsplit("_FCIDUMP", 1)[0]
    cmd = [sys.executable, str(REPO / "standard_sqd.py"), str(fcidump), str(fcidump.parent / f"{stem}_t1.txt"),
           str(fcidump.parent / f"{stem}_t2.npy"), "--shots", str(row["shots"]), "--reps", "3", "--split_spins",
           "--seed", str(row["seed"]), "--eigensolver_tol", str(raw.eigensolver_tol)]
    if isinstance(raw.ccsd_preparation, str):
        cmd += ["--ccsd_preparation", str(REPO / raw.ccsd_preparation), "--allow_nonconverged_ccsd"]
    cmd += ["--sample_only", "--sample_output", str(out)]
    if not out.exists():
        done = subprocess.run(cmd, cwd=REPO, env=ENV, capture_output=True, text=True)
        if done.returncode:
            raise RuntimeError(f"{cmd}: {done.stderr[-2000:]}")
    # each line: the interleaved occupation a0 b0 a1 b1 ... of one distinct sampled determinant, as a numpy array
    dets = [[int(c) for c in line.strip().strip("[]").split()] for line in out.read_text().splitlines() if line.strip()]
    alpha = {tuple(d[0::2]) for d in dets}
    beta = {tuple(d[1::2]) for d in dets}
    ok = len(dets) == int(raw.SDs_pre_split) and len(alpha) * len(beta) == row["dim"]
    return dict(source_file=row["source_file"], system=row["system"], replicate=row["replicate"], seed=row["seed"], shots=row["shots"],
                n_sampled_determinants=len(dets), n_alpha_strings=len(alpha), n_beta_strings=len(beta), dim=row["dim"],
                reproduced=ok, sample_file=str(out.relative_to(REPO)))


def main():
    jobs = []
    for row in table.ucj_rows(with_string_counts=False):
        df = pd.read_csv(REPO / row["source_file"])
        (raw,) = [r for _, r in df.iterrows() if r.shots == row["shots"] and r.reps == 3 and r.split_spins == True]  # noqa: E712
        jobs.append((row, raw))
    with ThreadPoolExecutor(max_workers=2) as pool:
        counts = pd.DataFrame(list(pool.map(count, jobs)))
    counts.to_csv(HERE / "ucj_alpha_beta_string_counts.csv", index=False)
    print(f"{len(counts)} rows; reproduced (distinct determinants and |A| x |B| equal to the CSV's) in {int(counts.reproduced.sum())}")
    print(counts[~counts.reproduced].to_string())
    sys.exit(0 if counts.reproduced.all() else 1)


if __name__ == "__main__":
    main()
