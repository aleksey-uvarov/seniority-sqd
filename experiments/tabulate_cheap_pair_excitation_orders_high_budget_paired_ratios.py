"""Which pair order wins at the two highest shot budgets (1e6, 1e7), per pool and geometry, and is each order worse than R0?
(owner's question, 2026-11-17). Prints (1) per cell the winner by arithmetic mean, geometric mean, lowest run and lowest run fair to
random (expected best of as many runs as the reference has), and (2) per pool the geometric mean over cells of the paired ratio
error_order / error_reference with a 95 % t interval: replicates paired by sampling seed, log ratios averaged over the two
budgets, geometries weighted equally; random's 5 order seeds crossed with its replicates (two-way random effects, Satterthwaite
df). Reads end_to_end_analysis/runs.csv; writes nothing.
Usage: .venv/bin/python experiments/<this file> experiments/cheap_pair_excitation_orders_2026-11-15"""
import sys
from itertools import combinations

import numpy as np
import pandas as pd
from scipy import stats

r = pd.read_csv(f"{sys.argv[1]}/end_to_end_analysis/runs.csv", dtype={"geometry": str, "seed": str}, keep_default_na=False)
r = r[r["shots"].isin([10**6, 10**7]) & (r["family"] != "n2_14o_unscreened")]
# R0: prefer this study's reruns over the stored records (identical where both exist), keyed by replicate.
r = r.sort_values("source", key=lambda s: s.map({"this study": 0, "stored": 1}))
r = r.drop_duplicates(["family", "cap", "rule", "seed", "geometry", "shots", "replicate"])
NAME = {"global_energy_lowering": "R0", "global_energy_lowering_from_secular_equation": "R0-exact-fast",
        "diagonal_energy_gap": "diagonal gap", "two_state_lowering_vs_own_csf": "2D subspace",
        "fermi_level_distance": "Fermi", "uniform_random": "random",
        "three_state_lowering_vs_own_csf_and_angle_reference": "3D subspace"}
r = r[r["rule"].isin(list(NAME))].assign(order=lambda d: d["rule"].map(NAME), log_err=lambda d: np.log(d["error_after_mHa"]))


def reference_rule(family, cap):
    return "R0-exact-fast" if (family, cap) == ("n2_14o_screened", "fifth_pi") else "R0"


# R0-exact-fast should reproduce R0 wherever both exist.
both = r[r["order"].isin(["R0", "R0-exact-fast"])].pivot_table(index=["family", "cap", "geometry", "shots", "replicate"],
                                                                columns="order", values="error_after_mHa").dropna()
print("R0-exact-fast / R0, max |ratio - 1| =", float((both["R0-exact-fast"] / both["R0"] - 1).abs().max()), "over", len(both), "runs")

# 1. Per cell (pool, cap, geometry, budget): arithmetic mean, geometric mean, lowest run.
rows = []
for (family, cap, geometry, shots), cell in r.groupby(["family", "cap", "geometry", "shots"]):
    ref = reference_rule(family, cap)
    orders = [o for o in NAME.values() if o in set(cell["order"]) and not (o == "R0-exact-fast" and ref == "R0")]
    stats_by_order = {}
    n_ref = (cell["order"] == ref).sum()
    for o in orders:
        e = cell.loc[cell["order"] == o, "error_after_mHa"].to_numpy()
        # Lowest run, fair: random has 15 runs (5 seeds x 3 replicates) against the others' 5, so its lowest is the expected
        # minimum over every subset of n_ref runs.
        fair_min = e.min() if len(e) <= n_ref else np.mean([min(c) for c in combinations(e, n_ref)])
        stats_by_order[o] = dict(mean=e.mean(), gmean=np.exp(np.log(e).mean()), min=e.min(), fair_min=fair_min, n=len(e))
    s = pd.DataFrame(stats_by_order).T
    ref_e = cell.loc[cell["order"] == ref, "error_after_mHa"]
    rows.append(dict(family=family, cap=cap, geometry=geometry, shots=shots,
                     **{f"mean {o}": s.loc[o, "mean"] for o in orders},
                     win_mean=s["mean"].idxmin(), win_gmean=s["gmean"].idxmin(), win_min=s["min"].idxmin(),
                     win_fair_min=s["fair_min"].idxmin(), ref_sd_pct=100 * ref_e.std(ddof=1) / ref_e.mean(),
                     spread_pct=100 * (s["mean"].max() / s["mean"].min() - 1)))
cells = pd.DataFrame(rows)
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)
print(cells.round(4).to_string())


# 2. Paired, per pool: geometric mean over cells (geometry x {1e6, 1e7}) of error_order / error_reference, with a 95 % t interval.
# Replicate r of every order uses the same sampling seed, so log ratios are paired by replicate. Units: replicates within a
# geometry (independent sampling seeds), and for random also its order seeds (crossed with replicates, two-way random effects).
def per_geometry(d):
    """d: log ratios, rows = order seeds (1 for deterministic orders), columns = replicates, already averaged over budgets.
    Returns mean, variance of the mean, and the Satterthwaite pieces (component, its df)."""
    S, R = d.shape
    m = d.mean()
    if S == 1:
        v = d.var(ddof=1) / R
        return m, v, [(v, R - 1)]
    ms_s = R * ((d.mean(axis=1) - m) ** 2).sum() / (S - 1)
    ms_r = S * ((d.mean(axis=0) - m) ** 2).sum() / (R - 1)
    resid = d - d.mean(axis=1, keepdims=True) - d.mean(axis=0, keepdims=True) + m
    ms_e = (resid ** 2).sum() / ((S - 1) * (R - 1))
    # Var(mean) = sigma_s^2/S + sigma_r^2/R + sigma_e^2/(SR) = (MS_s + MS_r - MS_e)/(SR); truncate negative components at 0.
    sigma_s2, sigma_r2 = max(ms_s - ms_e, 0) / R, max(ms_r - ms_e, 0) / S
    parts = [(sigma_s2 / S, S - 1), (sigma_r2 / R, R - 1), (ms_e / (S * R), (S - 1) * (R - 1))]
    return m, sum(p for p, _ in parts), parts


out = []
for (family, cap), pool in r.groupby(["family", "cap"]):
    ref = reference_rule(family, cap)
    for o in [o for o in NAME.values() if o in set(pool["order"]) and o not in (ref, "R0-exact-fast" if ref == "R0" else "")]:
        means, variances, pieces, below, total = [], [], [], 0, 0
        for geometry, g in pool.groupby("geometry"):
            a = g[g["order"] == o].pivot_table(index="seed", columns=["replicate"], values="log_err", aggfunc="mean")  # mean over budgets
            b = g[g["order"] == ref].groupby("replicate")["log_err"].mean()
            reps = [x for x in a.columns if x in b.index]
            d = a[reps].to_numpy() - b[reps].to_numpy()[None, :]
            m, v, p = per_geometry(d)
            means.append(m), variances.append(v), pieces.extend(p)
            x = g[g["order"] == o].merge(g[g["order"] == ref][["shots", "replicate", "error_after_mHa"]], on=["shots", "replicate"])
            below += int((x["error_after_mHa_x"] < x["error_after_mHa_y"]).sum()); total += len(x)
        G = len(means)
        m, v = np.mean(means), np.sum(variances) / G ** 2
        df = v ** 2 / sum((p / G ** 2) ** 2 / k for p, k in pieces if p > 0 and k > 0)  # Satterthwaite
        h = stats.t.ppf(0.975, df) * np.sqrt(v)
        p_two = 2 * stats.t.sf(abs(m) / np.sqrt(v), df)
        out.append(dict(family=family, cap=cap, order=o, reference=ref, ratio=np.exp(m), lo=np.exp(m - h), hi=np.exp(m + h),
                        df=round(df, 1), p=p_two, below=f"{below}/{total}"))
print(pd.DataFrame(out).round(4).to_string())
