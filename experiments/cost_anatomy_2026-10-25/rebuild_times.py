"""Per-cell psi_0 rebuild seconds (round_summary rebuild_seconds_*) and per-round bag sizes, read-only."""
import re
import sys
from pathlib import Path

import pandas as pd

pd.set_option("display.width", 250)
pd.set_option("display.max_rows", 400)
ROOT = Path("/Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments")
rows = []
for exp in sys.argv[1].split(","):
    for f in (ROOT / exp).rglob("round_summary*.csv"):
        rel = f.relative_to(ROOT / exp).as_posix()
        arm = rel.split("/")[0]
        try:
            t = pd.read_csv(f)
        except Exception:
            continue
        m = lambda pat: (re.search(pat, f.name).group(1) if re.search(pat, f.name) else None)
        rec = dict(exp=exp, arm=arm, file=f.name, sys=m(r"round_summary_(n2_\d_\d\d_ccpvdz_\d+o|fe2s2_10e10o)"),
                   shots=int(m(r"_shots(\d+)_")), scorer=m(r"_scorer(.+?)_expl"), rounds=int(m(r"_rounds(\d+)_")),
                   noamp="noqsenseamp" in f.name, rep=m(r"/replicate_(\d+)/") if False else re.search(r"replicate_(\d+)", rel).group(1),
                   D_last=t.cumulative_unique_dets.iloc[-1], n_admitted_last=t.n_admitted.iloc[-1] if "n_admitted" in t else None,
                   n_active_max=t.n_active.max())
        for c in ("rebuild_seconds_residual", "rebuild_seconds_angles", "rebuild_seconds_ucsfs_and_energies", "rebuild_seconds_total"):
            rec[c.replace("rebuild_seconds_", "rb_")] = t[c].sum() if c in t else None
        rec["rb_hits"] = int((t.get("rebuild_cache") == "hit").sum()) if "rebuild_cache" in t else 0
        rec["bags"] = "/".join(str(x) for x in t.cumulative_unique_dets)
        rows.append(rec)
df = pd.DataFrame(rows)
df.to_csv(sys.argv[2], index=False)
g = df.groupby(["exp", "sys", "arm", "scorer", "rounds", "shots"]).agg(
    n=("file", "size"), rb_total=("rb_total", "median"), rb_res=("rb_residual", "median"), rb_ang=("rb_angles", "median"),
    rb_ue=("rb_ucsfs_and_energies", "median"), hits=("rb_hits", "sum"), D=("D_last", "median"),
    adm=("n_admitted_last", "median"), act=("n_active_max", "median")).reset_index()
g["arm"] = (g.arm.str.replace(r".*pprot-analytical_max20_", "", regex=True)
            .str.replace("spin_admission_support_residual_norm_", "Dres")
            .str.replace("spin_admission_two_state_energy_lowering_", "D2s")
            .str.replace("_angleref_previous_round_psi0_donors_round_candidates", "_psi0")
            .str.replace("_angleref_fixed_reference", "_fixed"))
g["exp"] = g.exp.str[:10]
print(g.round(1).to_string(index=False))
