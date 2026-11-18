"""Number-neutrality check for a clean-up commit: a few sampling calls of the final study run again with the code as it is now,
into a scratch folder, and their sampled determinant files compared byte for byte with the study's records.

Usage: <venv python> rerun_final_study_cells_and_compare.py <scratch output folder>
"""
import filecmp
import glob
import os
import subprocess
import sys

from sqdlab.config import load_study
from sqdlab.sweep import plan

out_root = sys.argv[1]
# (study, experiment suffix, group, method, replicate, shots to run)
CELLS = [("n2_10o", "states_built_at_admission", "2.50", "en", 1, "10000,1000000"),
         ("n2_10o", "states_built_at_admission", "1.50", "residual_norm", 2, "100000"),
         ("n2_10o", "states_built_at_admission", "1.10", "uniform_sectors", 3, "100000"),
         ("n2_10o", "spin_fixed_sectors", "1.50", "en", 1, "10000,100000"),
         ("n2_10o", "uniform_spin_targeted_final_solve", "2.50", "uniform", 2, "10000,100000"),
         ("fe2s2_10o", "states_built_at_admission", "fe2s2", "en", 3, "1000,100000"),
         ("fe2s2_10o", "spin_fixed_sectors", "fe2s2", "en", 2, "10000")]


def set_flag(argv, flag, value):
    argv = list(argv)
    argv[argv.index(flag) + 1] = value
    return argv


commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
dirty = subprocess.run(["git", "status", "--short", "--untracked-files=no"], capture_output=True, text=True).stdout.split()
print(f"code: {commit}" + (f" + uncommitted changes in {dirty[1::2]}" if dirty else ""))
identical = total = 0
for name, suffix, group, method, replicate, shots in CELLS:
    study = load_study(f"studies/{name}_final_improved_supercharged_end_to_end.toml")
    experiment = next(e for e in study.experiments.values() if e.name.endswith(suffix))
    call = next(c for c in plan(study, experiment) if c.stage == "sample" and c.group == group and c.method == method and c.replicate == replicate)
    out = os.path.join(out_root, name, suffix, group, method, f"replicate_{replicate}")
    argv = set_flag(set_flag(list(call.argv), "--shots", shots), "--output-dir", out)
    run = subprocess.run(argv, capture_output=True, text=True)
    if run.returncode != 0:
        print(f"{name} {suffix} {group} {method} replicate {replicate}: the run failed\n{run.stderr[-1500:]}")
        total += 1
        continue
    for mine in sorted(glob.glob(os.path.join(out, "Results_*", "sampled_sds_*.txt"))):
        # the stored file of the same cell: same name up to the trailing id of the sampling call
        stem = os.path.basename(mine).rsplit("_", 1)[0]
        stem = stem if method == "uniform" else stem.replace("_rounds5_", "_rounds5_")
        theirs = [f for f in glob.glob(os.path.join(str(call.output), "Results_*", stem + "_*.txt"))]
        same = len(theirs) >= 1 and any(filecmp.cmp(mine, f, shallow=False) for f in theirs)
        total += 1
        identical += same
        print(f"{name} {suffix} {group} {method} replicate {replicate} {os.path.basename(mine).split('_shots')[1].split('_')[0]} shots: "
              f"sampled determinants identical to the study's record: {same} ({len(theirs)} candidate file(s))")
print(f"{identical} of {total} sampled-determinant files identical")
