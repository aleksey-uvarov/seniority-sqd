"""Every rerun call of <run_root> against the stored call it repeats, row by row (shots, reps).

The sample is the same when the dimensions (drawn strings, subspace) are identical. The energy is reported as the largest |difference|:
the solver (Davidson, tol 1e-8) changed after some stored runs, so a gap of the solver's size is not a different sample.

.venv/bin/python -I experiments/ucj_sqd_with_stored_samples_2026-12-10/verify_against_stored.py run_1
"""
import json
import sys
from pathlib import Path

import pandas as pd

root = Path(__file__).resolve().parent / sys.argv[1]
KEYS = ["shots", "reps"]
VALUES = ["SDs_pre_split", "SDs_final"]
rows = []
for record in map(json.loads, (root / "runs_manifest.jsonl").read_text().splitlines()):
    new, old = (pd.concat(pd.read_csv(f) for f in sorted(Path(record[k]).rglob("standard_sqd_results_*.csv"))) for k in ("new_output", "old_output"))
    both = new.merge(old, on=KEYS, suffixes=("_new", "_old"), how="outer", indicator=True)
    matched = both[both._merge == "both"]
    same = {v: ((matched[f"{v}_new"] == matched[f"{v}_old"]) | (matched[f"{v}_new"].isna() & matched[f"{v}_old"].isna())).all() for v in VALUES}
    rows.append(dict(arm=record["arm"], molecule=record["molecule"], replicate=record["replicate"], exit_code=record["exit_code"],
                     cells_new=len(new), cells_stored=len(old), cells_matched=len(matched), **{f"{v}_identical": same[v] for v in VALUES},
                     max_abs_dE_Ha=(matched.E_new - matched.E_old).abs().max(),
                     sample_source="/".join(sorted(set(new.get("sample_source", pd.Series(dtype=str)).dropna()))), wall_minutes=record["wall_seconds"] / 60))
table = pd.DataFrame(rows)
pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 500)
print(table.to_string(index=False))
bad = table[(table.exit_code != 0) | (table.cells_matched != table.cells_stored) | (table.cells_new != table.cells_stored) | ~table[[f"{v}_identical" for v in VALUES]].all(axis=1)]
print(f"\n{len(table)} calls, {len(bad)} not identical to the stored call")
