"""Admitted (active) labels per round: uniform arm vs reference (and tractable arms vs reference), same seed."""
import glob, re, sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import numpy as np, pandas as pd
from load import rep_dir, GROUPS

def histories(arm, family, group, rep):
    out = {}
    for f in glob.glob(f"{rep_dir(arm, family, group, rep)}/Results_*/round_history_*.csv"):
        m = re.search(r"_shots(\d+)_.*_rounds(\d+)_", f)
        t = pd.read_csv(f, usecols=["round", "uid", "active", "shots_round_total"])
        out[(int(m.group(1)), int(m.group(2)))] = t
    return out

for arm in sys.argv[1:]:
    rows = []
    for family, groups in GROUPS.items():
        for group in groups:
            for rep in (1, 2, 3):
                ha, hr = histories(arm, family, group, rep), histories("reference", family, group, rep)
                for key in sorted(ha):
                    a, r = ha[key], hr[key]
                    R = key[1]
                    rec = dict(family=family, group=group, rep=rep, shots=key[0], R=R)
                    for rnd in range(1, R + 1):
                        sa = set(a[(a["round"] == rnd) & (a.active == 1)].uid); sr = set(r[(r["round"] == rnd) & (r.active == 1)].uid)
                        rec[f"same_r{rnd}"] = sa == sr
                        if rnd == R:
                            rec.update(n_arm=len(sa), n_ref=len(sr), jacc=len(sa & sr) / len(sa | sr),
                                       only_arm=len(sa - sr), only_ref=len(sr - sa))
                    rows.append(rec)
    t = pd.DataFrame(rows)
    print(f"\n=== {arm} vs reference: active labels in each round, same seed ({len(t)} runs)")
    for fam in ["fe2s2_10o", "n2_10o"]:
        for R in (3, 5):
            s = t[(t.family == fam) & (t.R == R)]
            same = {f"round {k}": f"{int(s[f'same_r{k}'].sum())} of {len(s)}" for k in range(1, R + 1)}
            print(f"  {fam} R={R}: runs with identical active set per round: {same}; final round: labels arm median {s.n_arm.median():.0f}"
                  f" (min {s.n_arm.min()}, max {s.n_arm.max()}), reference median {s.n_ref.median():.0f} (min {s.n_ref.min()}, max {s.n_ref.max()});"
                  f" mean labels(arm)/labels(ref) {np.mean(s.n_arm / s.n_ref):.3f}; Jaccard median {s.jacc.median():.3f} (min {s.jacc.min():.3f});"
                  f" median labels only in arm {s.only_arm.median():.0f}, only in reference {s.only_ref.median():.0f}")
    if arm.startswith("uniform"):
        s = t[(t.family == "fe2s2_10o")].groupby(["R", "shots"]).agg(n_arm=("n_arm", "median"), n_ref=("n_ref", "median"),
                                                                    jacc=("jacc", "median"), only_arm=("only_arm", "median"),
                                                                    only_ref=("only_ref", "median"))
        print(s.round(3).to_string())
        s = t[(t.family == "n2_10o") & (t.group == "2.50")].groupby(["R", "shots"]).agg(
            n_arm=("n_arm", "median"), n_ref=("n_ref", "median"), jacc=("jacc", "median"), only_arm=("only_arm", "median"),
            only_ref=("only_ref", "median"))
        print("N2 2.50 A"); print(s.round(3).to_string())
