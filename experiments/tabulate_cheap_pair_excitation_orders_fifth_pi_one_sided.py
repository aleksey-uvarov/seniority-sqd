"""One-sided verdicts of every pair order at the π/5 cap (owner, 2026-11-16; DECLARED_DESIGN.md §9): a cell fails if the median over
replicates of error_order / error_reference exceeds 1.05; a pool fails if any cell fails or every replicate of every cell is above
the reference; cells below 0.95 are counted as better, never as misses. References: the R0 reruns at 10o (5 replicates; random
orders 3 per seed), R0-exact-fast at screened 14o (no R0 exists at π/5 there; 3 replicates). R0 against itself at the next
replicate's seed (r0_seed_noise.csv) is the noise row. Reads end_to_end_analysis/ (analyze_cheap_pair_excitation_orders_end_to_end.py)
and writes end_to_end_analysis/table_fifth_pi_one_sided.md. Usage: .venv/bin/python experiments/<this file> <data directory>"""
import sys

import pandas as pd

A = f"{sys.argv[1]}/end_to_end_analysis"
CAP = "fifth_pi"
WORSE, BETTER = 1.05, 0.95
REFERENCE = {"n2_10o": "R0 rerun", "fe2s2_10o": "R0 rerun", "n2_14o_screened": "R0-exact-fast"}
ORDERS = {"global_energy_lowering_from_secular_equation": "R0-exact-fast", "two_state_lowering_vs_pool_ground_state": "R3b",
          "diagonal_energy_gap": "diagonal energy gap", "two_state_lowering_vs_own_csf": "two-dimensional subspace eigenvalue",
          "fermi_level_distance": "Fermi distance", "two_state_lowering_vs_angle_reference": "R3b-ψ₀", "uniform_random": "random",
          "three_state_lowering_vs_own_csf_and_angle_reference": "three-dimensional subspace eigenvalue"}
POOL = {"n2_10o": "N2 10o", "fe2s2_10o": "Fe2S2 10o", "n2_14o_screened": "N2 14o (screened)"}


def read(name: str) -> pd.DataFrame:
    return pd.read_csv(f"{A}/{name}.csv", dtype={"geometry": str, "seed": str}, keep_default_na=False)


def table(header: list, rows: list) -> list:
    return ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)] + ["| " + " | ".join(r) + " |" for r in rows]


pairs = read("pairs")
pairs = pairs[(pairs["cap"] == CAP) & (pairs["reference"] == pairs["family"].map(REFERENCE)) & pairs["rule"].isin(list(ORDERS))]
pairs = pairs.assign(above=pairs["ratio_after"] > 1 + 1e-9, below=pairs["ratio_after"] < 1 - 1e-9)
cells = (pairs.groupby(["family", "rule", "seed", "geometry", "shots"])
         .agg(n=("ratio_after", "size"), median=("ratio_after", "median"), above=("above", "sum"), below=("below", "sum"),
              ratios=("ratio_after", lambda r: " / ".join(f"{v:.3f}" for v in r)))
         .reset_index())
rank = {"family": list(REFERENCE), "rule": list(ORDERS)}
cells = cells.sort_values(["family", "rule", "seed", "geometry", "shots"],
                          key=lambda c: c.map(rank[c.name].index) if c.name in rank else c)

out = [f"# Pair orders at the π/5 cap, one-sided against the reference (error_order / error_reference after the rotation)", "",
       f"Reference: R0 reruns at 10o, R0-exact-fast at screened 14o. A cell is worse if its median ratio is above {WORSE}, better if "
       f"below {BETTER}; a pool fails if any cell is worse or every replicate of every cell is above the reference.", ""]
rows = []
for (family, rule, seed), part in cells.groupby(["family", "rule", "seed"], sort=False):
    all_above = bool((part["above"] == part["n"]).all())
    verdict = "fail" if (part["median"] > WORSE).any() or all_above else "pass"
    rows.append([POOL[family], ORDERS[rule] + (f" {seed}" if seed else ""), "/".join(sorted(set(part["n"].astype(str)))),
                 f"{int((part['median'] > WORSE).sum())} / {len(part)}", f"{int((part['median'] < BETTER).sum())} / {len(part)}",
                 f"{part['median'].max():.3f}", f"{part['median'].min():.3f}", "yes" if all_above else "no", verdict])
noise = read("r0_seed_noise")
noise = noise[noise["cap"] == CAP].assign(n=5)
# Where the reference is R0-exact-fast (no R0 at π/5), its own noise, as seed_noise in the analysis script defines it:
# error(replicate a) / error(replicate b) over the cyclic pairs 1/2, 2/3, ..., n/1.
reference_errors = pairs[pairs["reference"] == "R0-exact-fast"].drop_duplicates(["family", "geometry", "shots", "replicate"])
extra = []
for (family, geometry, shots), part in reference_errors.groupby(["family", "geometry", "shots"]):
    err = dict(zip(part["replicate"], part["error_after_ref_mHa"]))
    replicates = sorted(err)
    ratios = [err[a] / err[b] for a, b in zip(replicates, replicates[1:] + replicates[:1])]
    extra.append(dict(family=family, median_ratio=float(pd.Series(ratios).median()), n=len(replicates)))
noise = pd.concat([noise, pd.DataFrame(extra)], ignore_index=True)
for family, part in noise.groupby("family"):
    rows.append([POOL[family], f"{REFERENCE[family].replace(' rerun', '')} against itself (next replicate's seed)",
                 str(int(part["n"].iloc[0])), f"{int((part['median_ratio'] > WORSE).sum())} / "
                 f"{len(part)}", f"{int((part['median_ratio'] < BETTER).sum())} / {len(part)}", f"{part['median_ratio'].max():.3f}",
                 f"{part['median_ratio'].min():.3f}", "", "(noise)"])
out += table(["pool", "order", "replicates", "cells worse (> 1.05)", "cells better (< 0.95)", "worst median ratio",
              "best median ratio", "every replicate above", "verdict"], rows)
out += ["", "## Every cell (median ratio; per-replicate ratios; replicates below the reference / replicates)", ""]
out += table(["pool", "order", "geometry", "shots", "median ratio", "per-replicate ratios", "below / n"],
             [[POOL[r.family], ORDERS[r.rule] + (f" {r.seed}" if r.seed else ""), r.geometry, f"{int(r.shots):.0e}",
               f"{r.median:.3f}", r.ratios, f"{int(r.below)} / {int(r.n)}"]
              for r in cells[cells["rule"] != "uniform_random"].itertuples()])
path = f"{A}/table_fifth_pi_one_sided.md"
open(path, "w").write("\n".join(out) + "\n")
print(path)
