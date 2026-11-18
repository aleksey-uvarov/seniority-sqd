"""Verifier's recomputation of A1, A2 (numbers), A3 (numbers) from the raw-record table (all_records.pkl)."""
import itertools
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
pd.set_option("display.width", 250)
df = pd.read_pickle(f"{HERE}/all_records.pkl")
print("n_dets raw type examples:", [repr(x) for x in df.n_dets.head(3)])
df["n_dets"] = df.n_dets.astype(str).str.strip().astype(int)
K = ["family", "group", "shots", "R"]
ref = df[df.source == "reference"].set_index(K + ["rep"])
ref45 = df[df.source == "reference45"].set_index(K + ["rep"])
refall = pd.concat([ref, ref45])


def pair(arm):
    a = df[df.source == arm].set_index(K + ["rep"])
    j = a.join(ref, rsuffix="_ref", how="left")
    assert j.E_after_ref.notna().all()
    assert (j.seed == j.seed_ref).all(), "seed mismatch"
    j["dEa"] = j.E_after - j.E_after_ref
    j["dEb"] = j.E_before - j.E_before_ref
    j["dN"] = j.n_dets - j.n_dets_ref
    j["ratio_after"] = j.err_after_mHa / j.err_after_mHa_ref
    j["ratio_before"] = j.err_before_mHa / j.err_before_mHa_ref
    j["ratio_dets"] = j.n_dets / j.n_dets_ref
    return j.reset_index()


def bound(cell, reps):
    """largest ratio between two reference replicates in the cell (all ordered pairs), after rotation and before."""
    out = {}
    for col in ["err_after_mHa", "err_before_mHa"]:
        vals = [refall.loc[cell + (r,), col] for r in reps if cell + (r,) in refall.index]
        out[col] = max(a / b for a, b in itertools.permutations(vals, 2))
        out[col + "_n"] = len(vals)
    return out


print("=" * 20, "A1 control: reference_rerun vs stored reference (replicate 1)")
j = pair("reference_rerun")
print("run-cells:", len(j), " by family:", j.groupby("family").size().to_dict())
print("max |dE_after| Ha:", j.dEa.abs().max(), " max |dE_before| Ha:", j.dEb.abs().max(), " max |d dets|:", j.dN.abs().max())
print("exactly zero in all three:", int(((j.dEa == 0) & (j.dEb == 0) & (j.dN == 0)).sum()), "of", len(j))
print("n_macro equal:", int((j.n_macro == j.n_macro_ref).sum()), " S2_after equal:", int((j.S2_after == j.S2_after_ref).sum()),
      " S2_before equal:", int((j.S2_before == j.S2_before_ref).sum()))
print("E_after decimals stored (sample):", repr(j.E_after.iloc[0]), repr(j.E_after_ref.iloc[0]))

print()
print("=" * 20, "A2 admitted_only_rebuild vs stored reference (3 replicates)")
j = pair("admitted_only_rebuild")
j["ident"] = (j.dEa == 0) & (j.dEb == 0) & (j.dN == 0)
print(j.groupby("family").ident.agg(["sum", "size"]))
n2 = j[j.family == "n2_10o"]
print("N2 max |dE_after| (microhartree):", 1e6 * n2.dEa.abs().max(), " max |dE_before| (microhartree):", 1e6 * n2.dEb.abs().max(),
      " max |d dets|:", n2.dN.abs().max())
print("N2 non-identical run-cells:")
print(n2[~n2.ident][["group", "shots", "R", "rep", "dEa", "dEb", "dN", "n_dets_ref", "ratio_after", "err_after_mHa_ref"]]
      .assign(dEa_uHa=lambda d: 1e6 * d.dEa, dEb_uHa=lambda d: 1e6 * d.dEb).drop(columns=["dEa", "dEb"]).to_string())
med = j.groupby(K).ratio_after.median()
print("cell medians (after rotation): min %.6f max %.6f ; n cells %d ; all round to 1.000: %s" %
      (med.min(), med.max(), len(med), bool((med.round(3) == 1.0).all())))
medb = j.groupby(K).ratio_before.median()
print("cell medians (before rotation): min %.6f max %.6f" % (medb.min(), medb.max()))
print("per-replicate ratio (after) min %.6f max %.6f" % (j.ratio_after.min(), j.ratio_after.max()))
print("identical only-partially (E_after same but dets differ etc.):",
      int(((j.dEa == 0) & ~j.ident).sum()), int(((j.dN == 0) & ~j.ident).sum()))

print()
print("=" * 20, "A3 fixed_reference vs stored reference (3 replicates)")
j = pair("fixed_reference")
g = j.groupby(K)
cells = g.agg(med_after=("ratio_after", "median"), med_before=("ratio_before", "median"),
              r_min=("ratio_after", "min"), r_max=("ratio_after", "max"),
              dets_ratio_med=("ratio_dets", "median"), dets_ratio_mean=("ratio_dets", "mean"),
              gm_arm=("err_after_mHa", lambda s: float(np.exp(np.log(s).mean()))),
              gm_ref=("err_after_mHa_ref", lambda s: float(np.exp(np.log(s).mean()))),
              dets_arm=("n_dets", "mean"), dets_ref=("n_dets_ref", "mean"),
              neg=("err_after_mHa", lambda s: int((s <= 0).sum()))).reset_index()
rows = []
for _, c in cells.iterrows():
    cell = (c.family, c.group, c.shots, c.R)
    b = bound(cell, [1, 2, 3, 4, 5])
    b3 = bound(cell, [1, 2, 3])
    rows.append(dict(bound_after=b["err_after_mHa"], nref=b["err_after_mHa_n"], bound_after_r123=b3["err_after_mHa"],
                     bound_before=b["err_before_mHa"], bound_before_r123=b3["err_before_mHa"]))
cells = pd.concat([cells, pd.DataFrame(rows)], axis=1)
cells["ratio_of_dets_means"] = cells.dets_arm / cells.dets_ref
cells["rule_i"] = cells.med_after > 1.05
cells["rule_ii"] = cells.med_after > cells.bound_after
cells["rule_ii_r123"] = cells.med_after > cells.bound_after_r123
cells["better_ii"] = cells.med_after < 1 / cells.bound_after
cells["better_ii_r123"] = cells.med_after < 1 / cells.bound_after_r123
cells.to_pickle(f"{HERE}/fixed_reference_cells.pkl")
show = ["family", "group", "shots", "R", "med_after", "r_min", "r_max", "bound_after", "nref", "bound_after_r123", "rule_i",
        "rule_ii", "rule_ii_r123", "better_ii", "med_before", "bound_before", "dets_ratio_med", "ratio_of_dets_means", "gm_arm", "gm_ref"]
print(cells[show].to_string(float_format=lambda x: "%.4f" % x))
print("non-positive errors in arm:", int(cells.neg.sum()), " in reference:", int((ref.err_after_mHa <= 0).sum()))
for fam in ["fe2s2_10o", "n2_10o"]:
    for R in [3, 5]:
        c = cells[(cells.family == fam) & (cells.R == R)]
        print(f"{fam} R={R}: cells {len(c)} | median range [{c.med_after.min():.3f}, {c.med_after.max():.3f}] | rule(i) worse {int(c.rule_i.sum())}"
              f" | rule(ii) worse {int(c.rule_ii.sum())} | rule(ii) with refs 1-3 only {int(c.rule_ii_r123.sum())}"
              f" | better than spread {int(c.better_ii.sum())} (refs 1-3: {int(c.better_ii_r123.sum())})"
              f" | dets ratio: per-cell median-of-ratios range [{c.dets_ratio_med.min():.3f}, {c.dets_ratio_med.max():.3f}] mean {c.dets_ratio_med.mean():.3f};"
              f" mean-of-ratios range [{c.dets_ratio_mean.min():.3f}, {c.dets_ratio_mean.max():.3f}] mean {c.dets_ratio_mean.mean():.3f};"
              f" ratio-of-means range [{c.ratio_of_dets_means.min():.3f}, {c.ratio_of_dets_means.max():.3f}] mean {c.ratio_of_dets_means.mean():.3f}")
print()
print("three replicate ratios (after rotation), 1e7-shot cells, error(fixed_reference)/error(reference), with errors in mHa:")
s = j[(j.shots == 10_000_000)].sort_values(K + ["rep"])
print(s[["family", "group", "R", "rep", "seed", "err_after_mHa", "err_after_mHa_ref", "ratio_after", "ratio_before", "n_dets", "n_dets_ref"]]
      .to_string(float_format=lambda x: "%.4f" % x))
print()
print("N2 2.50 before rotation:")
print(cells[(cells.group == "2.50")][["shots", "R", "med_before", "bound_before", "med_after", "bound_after"]].to_string(float_format=lambda x: "%.3f" % x))
j.to_pickle(f"{HERE}/fixed_reference_pairs.pkl")
