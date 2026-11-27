"""Does today's code reproduce the stored UCJ-SQD rows? (TASK.md step 4: the new replicates must be consistent with the stored ones.)

The stored N2 runs (2026-10-20, a6198f6e) solved the split-spin space for one Davidson root; since 2026-10-22 (05041e76, bug ledger R-52)
standard_sqd.py takes the lowest of 8. This reruns the stored call of replicate 1 of every system, token by token except --output_dir
(here: ucj_reproduction_check/<system>/replicate_1, never the stored folder), one call at a time (each with the stored --n-jobs 2), and
compares every row (shots x UCJ reps x split spins) with the stored row: dimension, string count and energy.

    PYTHONPATH=. .venv/bin/python experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/ucj_reproduction_check.py \
        [--replicates 1] [--studies n2,fe2s2]
(first run: replicate 1 of both; second run, after the N2 2.50 rows differed: --replicates 2,3,4,5 --studies n2)
"""
import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
MANIFESTS = {"n2": REPO / "experiments/N2_sweep_important_reruns/n2_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none/sweep_manifest.jsonl",
             "fe2s2": REPO / "experiments/Fe2S2_sweep_end_to_end_2026-10-21/fe2s2_10o_end_to_end_fe2s2_reopt_ucj_ccsdreference-input_"
                    "allownonconvergedccsd_tol1e-08_pprot-none/sweep_manifest.jsonl"}
# the sweep driver's environment for its drivers (sqdlab.sweep.THREAD_VARS set to 1)
ENV = {**os.environ, **{k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                                         "NUMEXPR_NUM_THREADS", "PYCI_NUM_THREADS")}}
KEY = ["shots", "reps", "split_spins"]

parser = argparse.ArgumentParser()
parser.add_argument("--replicates", default="1")
parser.add_argument("--studies", default="n2,fe2s2")
args = parser.parse_args()
replicates = {int(r) for r in args.replicates.split(",")}
worst = 0.0
mismatched = 0
for manifest in (MANIFESTS[s] for s in args.studies.split(",")):
    latest = {}
    for line in manifest.read_text().splitlines():
        rec = json.loads(line)
        if rec.get("stage") == "ucj":
            latest[rec["output"]] = rec
    for output, rec in sorted(latest.items()):
        if rec["replicate"] not in replicates or rec["exit_code"] != 0:
            continue
        rep = rec["replicate"]
        out = HERE / "ucj_reproduction_check" / rec["group"] / f"replicate_{rep}"
        argv = list(rec["argv"])
        argv[argv.index("--output_dir") + 1] = str(out)
        if out.exists():
            print(f"{out} exists; reading it")
        else:
            t0 = time.time()
            done = subprocess.run(argv, cwd=REPO, env=ENV, capture_output=True, text=True)
            (HERE / "ucj_reproduction_check").mkdir(exist_ok=True)
            (HERE / "ucj_reproduction_check" / f"{rec['group']}_replicate_{rep}.log").write_text(done.stdout + done.stderr)
            print(f"{rec['group']} replicate {rep}: exit {done.returncode}, {time.time() - t0:.0f} s")
            if done.returncode:
                sys.exit(1)
        (stored_csv,) = Path(output).glob("Results_*_stretch/standard_sqd_results_*.csv")
        (new_csv,) = out.glob("Results_*_stretch/standard_sqd_results_*.csv")
        stored, new = pd.read_csv(stored_csv), pd.read_csv(new_csv)
        both = stored.merge(new, on=KEY, suffixes=("_stored", "_now"))
        assert len(both) == len(stored) == len(new), (len(both), len(stored), len(new))
        both["dE"] = both.E_now - both.E_stored
        same_space = (both.SDs_final_now == both.SDs_final_stored) & (both.SDs_pre_split_now.fillna(-1) == both.SDs_pre_split_stored.fillna(-1))
        mismatched += int((~same_space).sum())
        worst = max(worst, both.dE.abs().max())
        both.assign(system=rec["group"], replicate=rep).to_csv(HERE / "ucj_reproduction_check" / f"{rec['group']}_replicate_{rep}_rows.csv",
                                                               index=False, columns=["system", "replicate", *KEY, "SDs_final_stored",
                                                                                     "SDs_final_now", "E_stored", "E_now", "dE"])
        print(f"{rec['group']} replicate {rep} (seed {rec['seed']}): {len(both)} rows; same dimension and strings in {int(same_space.sum())}; "
              f"E_now - E_stored: min {both.dE.min():.2e}, max {both.dE.max():.2e} Ha")
        for _, r in both[both.dE.abs() > 1e-8].iterrows():
            print(f"    shots {r.shots}, reps {r.reps}, split spins {r.split_spins}: dim {r.SDs_final_stored} -> {r.SDs_final_now}, "
                  f"E {r.E_stored:.10f} -> {r.E_now:.10f} ({r.dE:+.2e} Ha)")
print(f"rows with a different space: {mismatched}; largest |E_now - E_stored| = {worst:.2e} Ha")
