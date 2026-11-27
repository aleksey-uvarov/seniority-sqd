"""Iteration 0 of the random-CR span arm against the A x B arm on the same draws (NOTES.md section 8).

At iteration 0 both arms hold the same configurations (the postselected draws and the reference: same seed, same draw stream), so the
span arm's dimension (the configurations) is at most |A| x |B| and its energy at least the A x B one - 1e-9 Ha. Later iterations are not
paired (the occupancies, so the recovered sets, differ). Cells: the draw levels both grids hold (100 to 10,000), 7 seeds, 4 systems.

    PYTHONPATH=. .venv/bin/python experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/random_cr_sampled_determinants_only_iteration_0_check.py
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
t = pd.read_csv(HERE / "baseline_runs.csv", dtype={"system": str})
key = ["system", "replicate", "seed", "shots"]
first = t[(t.recovery_iteration == 0) & t.baseline.isin(["random_cr", "random_cr_sampled_determinants_only"])]
pairs = (first[first.baseline == "random_cr"].merge(first[first.baseline == "random_cr_sampled_determinants_only"], on=key,
                                                     suffixes=("_product", "_span"), validate="one_to_one"))
raw = {}
for arm in ("random_cr", "random_cr_sampled_determinants_only"):
    for f in (HERE / arm / "raw").glob("*/replicate_*/random_cr_shots*.csv"):
        df = pd.read_csv(f)
        raw[(arm, f.parent.parent.name, int(f.parent.name.removeprefix("replicate_")), int(df.shots.iloc[0]))] = df.iloc[0]
same_configurations = [raw[("random_cr", s, r, n)].SDs_recovered == raw[("random_cr_sampled_determinants_only", s, r, n)].SDs_recovered
                       and raw[("random_cr", s, r, n)].SDs_valid == raw[("random_cr_sampled_determinants_only", s, r, n)].SDs_valid
                       for s, r, n in zip(pairs.system, pairs.replicate, pairs.shots)]
dim_ok = pairs.dim_span <= pairs.dim_product
e_ok = pairs.energy_span >= pairs.energy_product - 1e-9
print(f"{len(pairs)} cells at iteration 0 (draw levels {sorted(pairs.shots.unique())})")
print(f"same configurations (SDs_valid, SDs_recovered): {sum(same_configurations)} of {len(pairs)}")
print(f"span dim <= |A| x |B|: {int(dim_ok.sum())} of {len(pairs)}; E_span >= E_product - 1e-9: {int(e_ok.sum())} of {len(pairs)}")
for _, r in pairs[~(dim_ok & e_ok)].iterrows():
    print(f"  VIOLATION {r.system} replicate {r.replicate} shots {r.shots}: dims {r.dim_span} / {r.dim_product}, "
          f"E_span - E_product = {r.energy_span - r.energy_product:+.3e} Ha")
print(f"E_span - E_product at iteration 0: min {(pairs.energy_span - pairs.energy_product).min():+.3e}, "
      f"max {(pairs.energy_span - pairs.energy_product).max():+.3e} Ha")
