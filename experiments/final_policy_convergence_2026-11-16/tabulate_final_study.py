"""The final study's cells by arm (reads the sqdlab report's cells table; prints plain tables). R = 5 only: the headline experiment's
folder also holds the R = 3 cells of the check they were copied from, which the study does not declare.

Usage: <venv python> tabulate_final_study.py <report folder> <file prefix, e.g. n2_10o10e_expandingsectors>
"""
import sys

import pandas as pd

folder, prefix = sys.argv[1], sys.argv[2]
cells = pd.read_csv(f"{folder}/csv/{prefix}_cells.csv")
cells = cells[(cells.pp_rot == "analytical_max20") & (cells.rounds.isna() | (cells.rounds == 5))]


def arm(row) -> str:
    if row.method == "uniform":
        return "4 fixed sectors, uniform shots (no rounds)"
    if not isinstance(row.sector_admission_scorer, str):
        return "3 fixed sectors, exact PT"
    return {"en": "1 admission, exact PT (headline)", "residual_norm": "2 admission, residual norm",
            "uniform_sectors": "5 admission, uniform shots"}[row.method]


cells = cells.assign(arm=cells.apply(arm, axis=1))
duplicates = cells.duplicated(["system", "arm", "shots"]).sum()
print(f"{len(cells)} cells, replicates per cell {sorted(cells.n.unique())}, duplicated cells {duplicates}\n")
for value, title, scale, digits in (("geom_mean", "Error against FCI after the rotation, mHa (geometric mean of the replicates)", 1e3, 3),
                                    ("mean_dim", "Determinants in the final subspace (mean of the replicates)", 1, 0)):
    table = (cells.pivot(index=["system", "arm"], columns="shots", values=value) * scale).round(digits)
    print(title + "\n\n" + (table.astype("Int64") if digits == 0 else table).to_string() + "\n")
