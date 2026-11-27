"""After standard_sqd.py / the UCJ driver gained --pool_alpha_and_beta_strings (2026-11-25): do old command lines still give their rows?

Reruns recorded UCJ driver calls token by token except --output_dir (into the scratch folder given as the first argument), one at a time,
under the sweep driver's thread settings (1), and compares every row with the recorded one: dimension (SDs_final), distinct sampled
determinants (SDs_pre_split) and energy, exactly. The calls: [2Fe-2S] stored replicate 2 (2026-10-22, after bug ledger R-52: the same code
path), this folder's N2 1.10 replicate 6 and 2.50 replicate 7 (run this morning, before the flag), and N2 1.50 stored replicate 2
(2026-10-20, one Davidson root: its energies were already known to differ by up to 5e-9 Ha, ucj_reproduction_check_output*.txt).

    PYTHONPATH=. .venv/bin/python experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/\
old_ucj_command_lines_after_the_pooled_flag_check.py <scratch folder>
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SCRATCH = Path(sys.argv[1])
ENV = {**os.environ, **{k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                                         "NUMEXPR_NUM_THREADS", "PYCI_NUM_THREADS")}}
CALLS = [  # (manifest, group, replicate)
    (REPO / "experiments/Fe2S2_sweep_end_to_end_2026-10-21/fe2s2_10o_end_to_end_fe2s2_reopt_ucj_ccsdreference-input_allownonconvergedccsd"
            "_tol1e-08_pprot-none/sweep_manifest.jsonl", "fe2s2", 2),
    (HERE / "ucj_sqd_sweep_root_n2/n2_10o_ucj_sqd_baseline_more_seeds_and_fewer_shots_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none"
            "_shots_1e4_to_1e7_replicates_6_and_7/sweep_manifest.jsonl", "1.10", 6),
    (HERE / "ucj_sqd_sweep_root_n2/n2_10o_ucj_sqd_baseline_more_seeds_and_fewer_shots_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none"
            "_shots_1e4_to_1e7_replicates_6_and_7/sweep_manifest.jsonl", "2.50", 7),
    (REPO / "experiments/N2_sweep_important_reruns/n2_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none/sweep_manifest.jsonl", "1.50", 2),
]
KEY = ["shots", "reps", "split_spins"]
for manifest, group, replicate in CALLS:
    rec = [r for r in map(json.loads, manifest.read_text().splitlines())
           if r.get("stage") == "ucj" and r.get("group") == group and r.get("replicate") == replicate and r.get("exit_code") == 0][-1]
    out = SCRATCH / manifest.parent.name[:60] / group / f"replicate_{replicate}"
    argv = list(rec["argv"])
    argv[argv.index("--output_dir") + 1] = str(out)
    code = "reused" if out.exists() else subprocess.run(argv, cwd=REPO, env=ENV, capture_output=True, text=True).returncode
    (recorded_csv,) = Path(rec["output"]).glob("Results_*_stretch/standard_sqd_results_*.csv")
    (new_csv,) = out.glob("Results_*_stretch/standard_sqd_results_*.csv")
    both = pd.read_csv(recorded_csv).merge(pd.read_csv(new_csv), on=KEY, suffixes=("_recorded", "_now"))
    same = lambda a, b: (a == b) | (a.isna() & b.isna())      # noqa: E731 (SDs_pre_split is empty in split-spins-off rows)
    same_dims = (same(both.SDs_final_recorded, both.SDs_final_now) & same(both.SDs_pre_split_recorded, both.SDs_pre_split_now)).all()
    exact = (both.E_recorded == both.E_now)
    reps3 = both[(both.reps == 3) & (both.split_spins == True)]       # noqa: E712
    print(f"{group} replicate {replicate} ({rec['start'][:10]}; exit {code}): {len(both)} rows, dimensions and sampled "
          f"determinants equal: {same_dims}; energies bit-identical in {int(exact.sum())} of {len(both)} "
          f"(max |dE| {(both.E_now - both.E_recorded).abs().max():.1e} Ha); UCJ reps 3, split spins: {len(reps3)} rows, bit-identical "
          f"{int((reps3.E_recorded == reps3.E_now).sum())}; the new CSV records pool_alpha_and_beta_strings = "
          f"{sorted(set(pd.read_csv(new_csv).pool_alpha_and_beta_strings))}")
