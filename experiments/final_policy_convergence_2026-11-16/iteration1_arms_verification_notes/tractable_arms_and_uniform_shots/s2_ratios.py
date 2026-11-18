"""Cell medians, rule (i), rule (ii) (5 reps and 3 reps at R = 3), geometric means, determinant ratios."""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import itertools
import numpy as np
import pandas as pd
from load import load_all

pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500); pd.set_option("display.max_columns", 50)
HERE = __file__.rsplit("/", 1)[0]
df = load_all()
CELL = ["family", "group", "shots", "R"]
ref = df[df.arm == "reference"]


def bound(errs):
    """largest ratio between two reference replicates (all ordered pairs) = max/min when all errors > 0."""
    errs = list(errs)
    return max(a / b for a, b in itertools.permutations(errs, 2))


rows = []
for cell, g in ref.groupby(CELL):
    e = g.set_index("rep").err_after_mHa
    rows.append(dict(zip(CELL, cell)) | dict(
        n_ref=len(e), bound_all=bound(e.values), bound_123=bound(e.loc[[1, 2, 3]].values),
        ref_err_min=e.min(), ref_err_max=e.max(), ref_err_neg=int((e <= 0).sum())))
bounds = pd.DataFrame(rows).set_index(CELL)
print("reference errors <= 0 anywhere:", int(bounds.ref_err_neg.sum()), "; cells:", len(bounds))
print("n_ref per R:", bounds.groupby("R").n_ref.unique().to_dict())

out = {}
for arm in ["tractable__two_state_lowering_vs_own_csf", "tractable__fermi_level_distance",
            "uniform_shots_over_active_states"]:
    a = df[df.arm == arm].set_index(CELL + ["rep"])
    r = ref[ref.rep <= 3].set_index(CELL + ["rep"])
    j = a.join(r, lsuffix="_arm", rsuffix="_ref", how="inner")
    assert len(j) == 102, len(j)
    assert (j.seed_arm == j.seed_ref).all()
    j["ratio"] = j.err_after_mHa_arm / j.err_after_mHa_ref
    j["ratio_before"] = j.err_before_mHa_arm / j.err_before_mHa_ref
    j["nsd_ratio"] = j.nsd_arm / j.nsd_ref
    j = j.reset_index()
    j.to_pickle(f"{HERE}/pairs_{arm}.pkl")
    cellt = j.groupby(CELL).agg(
        median=("ratio", "median"), r_min=("ratio", "min"), r_max=("ratio", "max"),
        ratios=("ratio", lambda x: " ".join(f"{v:.3f}" for v in x)),
        n_above_1=("ratio", lambda x: int((x > 1).sum())),
        median_before=("ratio_before", "median"), nsd_ratio_mean=("nsd_ratio", "mean"),
        ref_err_med=("err_after_mHa_ref", "median"), arm_err_med=("err_after_mHa_arm", "median"),
    ).join(bounds[["bound_all", "bound_123"]])
    cellt["rule_i"] = cellt["median"] > 1.05
    cellt["rule_ii"] = cellt["median"] > cellt.bound_all
    cellt["rule_ii_123"] = cellt["median"] > cellt.bound_123
    cellt["better"] = cellt["median"] < 1 / cellt.bound_all
    cellt["better_123"] = cellt["median"] < 1 / cellt.bound_123
    out[arm] = cellt
    cellt.to_pickle(f"{HERE}/cells_{arm}.pkl")
    print("\n" + "=" * 110)
    print(f"ARM {arm}: 34 cells; ratio = error(arm) / error(reference), after rotation, same seed; median of 3")
    show = cellt.reset_index()
    show["bound_all"] = show.bound_all.round(3); show["bound_123"] = show.bound_123.round(3)
    for c in ["median", "median_before", "nsd_ratio_mean"]:
        show[c] = show[c].round(3)
    show["ref_err_med"] = show.ref_err_med.round(4); show["arm_err_med"] = show.arm_err_med.round(4)
    print(show[CELL + ["median", "ratios", "n_above_1", "bound_all", "bound_123", "rule_i", "rule_ii", "rule_ii_123",
                      "better", "better_123", "median_before", "nsd_ratio_mean", "ref_err_med", "arm_err_med"]]
          .sort_values(["family", "R", "group", "shots"]).to_string(index=False))
    print("\n-- counts")
    for fam in ["fe2s2_10o", "n2_10o"]:
        for R in (3, 5):
            s = cellt.xs(fam, level="family").xs(R, level="R")
            gm = float(np.exp(np.log(s["median"]).mean()))
            print(f"  {fam} R={R}: cells={len(s)}  rule(i) worse={int(s.rule_i.sum())}  rule(ii) worse={int(s.rule_ii.sum())}"
                  f"  rule(ii, reps 1-3 only) worse={int(s.rule_ii_123.sum())}  better than spread={int(s.better.sum())}"
                  f"  (reps 1-3 bound: {int(s.better_123.sum())})  GM of cell medians={gm:.3f}"
                  f"  max median={s['median'].max():.3f}  mean dets(arm)/dets(ref)={s.nsd_ratio_mean.mean():.3f}"
                  f"  [min {s.nsd_ratio_mean.min():.3f}, max {s.nsd_ratio_mean.max():.3f}]")
    print(f"  TOTAL: rule(i) worse={int(cellt.rule_i.sum())} of {len(cellt)}; rule(ii) worse={int(cellt.rule_ii.sum())};"
          f" rule(ii) with reps 1-3 at R=3 too={int(cellt.rule_ii_123.sum())}; better than spread={int(cellt.better.sum())}"
          f" (reps 1-3 bound: {int(cellt.better_123.sum())})")
    print("  cells with rule (i):")
    for idx, row in cellt[cellt.rule_i].iterrows():
        print(f"     {idx}: median {row['median']:.3f}; ratios [{row.ratios}]; all three > 1: {row.n_above_1 == 3};"
              f" bound(all) {row.bound_all:.3f}; bound(1-3) {row.bound_123:.3f}")
    print("  cells better than seed spread:")
    for idx, row in cellt[cellt.better].iterrows():
        print(f"     {idx}: median {row['median']:.3f}; ratios [{row.ratios}]; 1/bound {1/row.bound_all:.3f}")
