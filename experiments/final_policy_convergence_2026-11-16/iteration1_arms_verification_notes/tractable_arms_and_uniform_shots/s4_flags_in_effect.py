"""Flags in effect, from records: (a) bit-identity between arms, (b) rebuild counts per round (round_summary CSVs),
(c) equal shots over active states in the uniform arm (round_history CSVs)."""
import glob, re, sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import numpy as np, pandas as pd
from load import load_all, rep_dir, GROUPS
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
df = load_all()
CELL = ["family", "group", "shots", "R", "rep"]
piv = df[df.rep <= 3].pivot_table(index=CELL, columns="arm", values="E_after")
pivn = df[df.rep <= 3].pivot_table(index=CELL, columns="arm", values="nsd")
print("== (a) cells (of 102) where E_after is bit-identical between two arms / |dE| < 1e-9 Ha / same determinant count")
pairs = [("tractable__two_state_lowering_vs_own_csf", "admitted_only_rebuild"),
         ("tractable__fermi_level_distance", "admitted_only_rebuild"),
         ("tractable__two_state_lowering_vs_own_csf", "tractable__fermi_level_distance"),
         ("tractable__two_state_lowering_vs_own_csf", "reference"), ("tractable__fermi_level_distance", "reference"),
         ("admitted_only_rebuild", "reference"), ("uniform_shots_over_active_states", "reference")]
for a, b in pairs:
    d = (piv[a] - piv[b]).dropna()
    same_n = (pivn[a] == pivn[b]).sum()
    by_fam = {f: int((d.xs(f, level='family') == 0).sum()) for f in ["fe2s2_10o", "n2_10o"]}
    print(f"  {a} vs {b}: identical E_after {int((d == 0).sum())} of {len(d)} {by_fam}; |dE|<1e-9: {int((d.abs() < 1e-9).sum())};"
          f" same determinant count: {int(same_n)}; median |dE| = {1e3*d.abs().median():.4f} mHa")

def csvs(arm, family, group, rep, kind):
    return sorted(glob.glob(f"{rep_dir(arm, family, group, rep)}/Results_*/{kind}_*.csv"))

def shots_R(path):
    m = re.search(r"_shots(\d+)_.*_rounds(\d+)_", path)
    return int(m.group(1)), int(m.group(2))

print("\n== (b) round_summary: rebuilt vs candidates vs newly admitted, summed over rounds >= 2, all runs of an arm")
for arm in ["reference", "admitted_only_rebuild", "tractable__two_state_lowering_vs_own_csf",
            "tractable__fermi_level_distance", "uniform_shots_over_active_states"]:
    for family, groups in GROUPS.items():
        tot = dict(files=0, rounds=0, rebuilt=0, cand=0, newly=0, eq_newly=0, eq_cand=0, direct=0, donor=0, discarded=0, capped=0)
        for group in groups:
            for rep in (1, 2, 3):
                for f in csvs(arm, family, group, rep, "round_summary"):
                    t = pd.read_csv(f)
                    t = t[t["round"] >= 2]
                    t = t[t.rebuild_rebuilt.notna()]
                    tot["files"] += 1; tot["rounds"] += len(t)
                    tot["rebuilt"] += int(t.rebuild_rebuilt.sum()); tot["cand"] += int(t.n_candidates.sum())
                    tot["newly"] += int(t.n_newly_admitted.sum())
                    tot["eq_newly"] += int((t.rebuild_rebuilt == t.n_newly_admitted).sum())
                    tot["eq_cand"] += int((t.rebuild_rebuilt == t.n_candidates).sum())
                    for k in ("direct", "donor", "discarded", "capped"):
                        tot[k] += int(t["rebuild_" + k].sum())
        print(f"  {arm} / {family}: {tot}")

print("\n== (c) uniform arm round histories: shots per active state within a round")
for arm in ["uniform_shots_over_active_states", "reference"]:
    for family, groups in GROUPS.items():
        n_files = n_rounds = n_equal = 0; worst = 0.0; bad_total = 0; funded_frac = []
        ex = None
        for group in groups:
            for rep in (1, 2, 3):
                for f in csvs(arm, family, group, rep, "round_history"):
                    S, R = shots_R(f)
                    t = pd.read_csv(f)
                    n_files += 1
                    for rnd, g in t.groupby("round"):
                        act = g[g.active == 1]
                        if len(act) == 0:
                            continue
                        n_rounds += 1
                        s = act.shots_round_total.values
                        spread = int(s.max() - s.min())
                        if spread <= 1:
                            n_equal += 1
                        worst = max(worst, s.max() / max(s.min(), 1))
                        funded_frac.append((s > 0).mean())
                        # shots given to non-active states?
                        if g[g.active != 1].shots_round_total.sum() != 0:
                            bad_total += 1
                        if ex is None and rnd == 2:
                            ex = (group, rep, S, R, rnd, len(act), int(s.min()), int(s.max()), int(s.sum()))
        print(f"  {arm} / {family}: files {n_files}; (round, run) pairs with active states {n_rounds}; with max-min shots <= 1 over"
              f" active states: {n_equal}; largest max/min: {worst:.1f}; rounds with shots on non-active states: {bad_total};"
              f" mean fraction of active states funded: {np.mean(funded_frac):.3f}; example (group, rep, shots, R, round, n_active,"
              f" min, max, sum) = {ex}")
