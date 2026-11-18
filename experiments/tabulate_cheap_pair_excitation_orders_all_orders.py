"""Markdown tables of every pair order end to end against R0 (end_to_end_analysis/ of the data directory, written by
analyze_cheap_pair_excitation_orders_end_to_end.py): rule (a) per order and pool, the median paired ratio of every cell, and
the median error and determinant count at 1e7. 10o is paired with the R0 reruns (5 replicates; random orders 3 per seed), 14o
with the stored screened R0 records (3). Usage: .venv/bin/python experiments/<this file> <data directory>"""
import sys

import pandas as pd

A = f"{sys.argv[1]}/end_to_end_analysis"
REFERENCE = {"n2_10o": "R0 rerun", "fe2s2_10o": "R0 rerun", "n2_14o_screened": "stored R0",
             "n2_14o_unscreened": "stored R0 screened"}
ORDERS = {"global_energy_lowering_from_secular_equation": "R0-exact-fast", "two_state_lowering_vs_pool_ground_state": "R3b",
          "two_state_lowering_vs_angle_reference": "R3b-ψ₀", "fermi_level_distance": "Fermi distance",
          "diagonal_energy_gap": "diagonal energy gap", "uniform_random": "random"}
CAP = {"quarter_pi": "π/4", "fifth_pi": "π/5"}


def read(name: str) -> pd.DataFrame:
    return pd.read_csv(f"{A}/{name}.csv", dtype={"geometry": str, "seed": str}, keep_default_na=False)


def pool(family: str, geometry: str) -> str:
    if family == "fe2s2_10o":
        return "Fe2S2 10o"
    return f"N2 {family.split('_')[1]} {geometry} Å" + (" unscreened" if family.endswith("unscreened") else "")


def ranked(frame: pd.DataFrame, keys: list) -> pd.DataFrame:
    rank = {"family": list(REFERENCE), "cap": list(CAP), "rule": list(ORDERS)}
    return frame.sort_values(keys, key=lambda c: c.map(rank[c.name].index) if c.name in rank else
                             (c.astype(int) if c.name == "shots" else c))


def table(header: list, rows: list) -> list:
    return ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)] + ["| " + " | ".join(r) + " |" for r in rows]


cells = read("cells")
cells = cells[(cells["reference"] == cells["family"].map(REFERENCE)) & cells["rule"].isin(list(ORDERS))]
gates = read("gates")
gates = gates[(gates["reference"] == gates["family"].map(REFERENCE)) & gates["rule"].isin(list(ORDERS))]
runs = read("runs")
noise = read("r0_seed_noise").set_index(["family", "cap", "geometry", "shots"])
# R0 itself: the reruns at 10o, the stored records at 14o (screened; the unscreened runs are paired with them too)
r0 = runs[(runs["rule"] == "global_energy_lowering")
          & (runs["source"] == runs["family"].map(lambda f: "this study" if f.endswith("_10o") else "stored"))]
r0 = pd.concat([r0, r0[r0["family"] == "n2_14o_screened"].assign(family="n2_14o_unscreened")])
ours = runs[(runs["source"] == "this study") & (runs["rule"] != "global_energy_lowering")]


def sign(gate: pd.Series, part: pd.DataFrame) -> str:
    """The analysis's systematic sign (k = 0 or k = n in every cell, identical energies excepted), with its direction."""
    if str(gate["systematic_sign"]) != "True":
        return "no"
    return "all below R0" if (part["k_below_reference"].astype(int) == part["n_replicates"].astype(int)).all() else "all above R0"


# 1. rule (a) per order, pool and cap (the unscreened 14o runs answer the screen rule instead: tables 2 and 3)
rows = []
orders = cells[cells["family"] != "n2_14o_unscreened"]
for (family, rule, cap), part in ranked(orders, ["family", "rule", "cap"]).groupby(["family", "rule", "cap"], sort=False):
    g = gates[(gates["family"] == family) & (gates["rule"] == rule) & (gates["cap"] == cap)].sort_values("seed")
    by_seed = [(gs, part[part["seed"] == gs]) for gs in g["seed"]]
    per_seed = lambda f: " / ".join(f(row, sub) for (_, row), (_, sub) in zip(g.iterrows(), by_seed))
    name = ORDERS[rule] + (", seeds " + " / ".join(s.removeprefix("seed") for s in g["seed"]) if rule == "uniform_random" else "")
    replicates = "/".join(sorted(set(part["n_replicates"].astype(str))))
    rows.append([name, {"n2_10o": "N2 10o", "fe2s2_10o": "Fe2S2 10o", "n2_14o_screened": "N2 14o screened"}[family], CAP[cap], replicates,
                 per_seed(lambda r, s: f"{r['n_cells_complete']}/{r['n_cells']}"),
                 per_seed(lambda r, s: f"{r['n_cells_in_band']}/{r['n_cells']}"),
                 per_seed(lambda r, s: f"{float(r['worst_median_ratio']):.3f}"),
                 per_seed(sign),
                 per_seed(lambda r, s: f"{float(r['min_jaccard']):.3f}"),
                 per_seed(lambda r, s: "pass" if str(r["passes_G3"]) == "True" else
                          "incomplete" if r["n_cells_complete"] != r["n_cells"] else "fail")])
out = ["## Rule (a) per order (ratios: error_order / error_R0 after the rotation, median over the replicates of a cell)", ""]
out += table(["order", "pool", "cap", "replicates per cell", "cells complete / cells", "cells with median in [0.95, 1.05] / cells",
              "worst median ratio (order / R0)", "systematic sign", "smallest admitted-label Jaccard", "rule (a)"], rows)

# 2. every cell: median ratio (k = replicates below R0 / n)
r0_error = r0.assign(e=r0["error_after_mHa"].astype(float)).groupby(["family", "cap", "geometry", "shots"])["e"].median()
rows = []
for (family, cap, geometry, shots), part in ranked(cells, ["family", "cap", "geometry", "shots"]).groupby(
        ["family", "cap", "geometry", "shots"], sort=False):
    row = [pool(family, geometry), CAP[cap], f"{int(shots):.0e}", f"{r0_error.get((family, cap, geometry, shots), float('nan')):.3f}"]
    for rule in list(ORDERS)[:-1]:
        c = part[part["rule"] == rule]
        row.append("" if c.empty else f"{float(c['median_ratio_after'].iloc[0]):.3f} ({c['k_below_reference'].iloc[0]}/"
                   f"{c['n_replicates'].iloc[0]}){' =' if str(c['all_energies_identical'].iloc[0]) == 'True' else ''}")
    seeds = part[part["rule"] == "uniform_random"].sort_values("seed")
    row.append(" / ".join(f"{float(m):.3f}" for m in seeds["median_ratio_after"]))
    n = noise.loc[(family, cap, geometry, shots)] if (family, cap, geometry, shots) in noise.index else None
    row.append("" if n is None else f"{n['ratios']} ({float(n['median_ratio']):.3f})")
    rows.append(row)
out += ["", "## Every cell: median ratio order / R0 (k/n = replicates where the order's error is below R0's; = identical energies)", "",
        "For the unscreened 14o rows the R0-exact-fast column is unscreened R0-exact-fast / screened R0.", ""]
out += table(["pool", "cap", "shots", "R0 error, median (mHa)"] + list(ORDERS.values())[:-1]
             + ["random seeds 1 / 2 / 3 / 4 / 5, medians", "R0 / R0 at the next replicate's seed, 1/2 / 2/3 / ... (median)"], rows)

# 3. the largest budget all pools share: median error (mHa) and determinants
top = 10_000_000
for column, title, fmt in (("error_after_mHa", "median error after the rotation at 1e7 (mHa)", "{:.3f}"),
                           ("dimension", "median determinant count at 1e7", "{:,.0f}")):
    rows = []
    for (family, cap, geometry), part in ranked(ours[ours["shots"].astype(int) == top], ["family", "cap", "geometry"]).groupby(
            ["family", "cap", "geometry"], sort=False):
        ref = r0[(r0["family"] == family) & (r0["cap"] == cap) & (r0["geometry"] == geometry) & (r0["shots"].astype(int) == top)]
        med = lambda frame: fmt.format(frame[column].astype(float).median()) if len(frame) else ""
        row = [pool(family, geometry), CAP[cap], med(ref)]
        row += [med(part[part["rule"] == rule]) for rule in list(ORDERS)[:-1]]
        row.append(" / ".join(med(s) for _, s in part[part["rule"] == "uniform_random"].groupby("seed")))
        rows.append(row)
    out += ["", f"## {title[0].upper() + title[1:]} (R0: reruns at 10o, stored screened records at 14o)", ""]
    out += table(["pool", "cap", "R0"] + list(ORDERS.values())[:-1] + ["random seeds 1 / 2 / 3 / 4 / 5"], rows)

open(f"{A}/table_all_orders.md", "w").write("\n".join(out) + "\n")
print("\n".join(out))
