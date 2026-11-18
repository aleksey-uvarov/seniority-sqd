"""fixed_reference vs reference at EQUAL determinant count: log-log interpolation of the reference's error against its
determinant count along the shots ladder. Two versions: (a) per replicate (same seed), (b) cell geometric means."""
import os
import numpy as np, pandas as pd
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
HERE = os.path.dirname(os.path.abspath(__file__))
df = pd.read_pickle(f"{HERE}/all_records.pkl"); df["n_dets"] = df.n_dets.astype(int)

def interp(x, xs, ys):
    """log-log linear interpolation; nan outside [min(xs), max(xs)] (no extrapolation)."""
    o = np.argsort(xs); xs, ys = np.log(np.asarray(xs, float)[o]), np.log(np.asarray(ys, float)[o])
    lx = np.log(x)
    if lx < xs[0] or lx > xs[-1]:
        return np.nan
    return float(np.exp(np.interp(lx, xs, ys)))

rows = []
for col, tag in [("err_after_mHa", "after"), ("err_before_mHa", "before")]:
    for (fam, grp, R), ref in df[df.source == "reference"].groupby(["family", "group", "R"]):
        arm = df[(df.source == "fixed_reference") & (df.family == fam) & (df.group == grp) & (df.R == R)]
        # monotonic check of the reference curve per replicate
        for rep in [1, 2, 3]:
            rr = ref[ref.rep == rep].sort_values("shots")
            mono = bool((np.diff(rr.n_dets) > 0).all() and (np.diff(rr[col]) < 0).all())
            for _, a in arm[arm.rep == rep].iterrows():
                e = interp(a.n_dets, rr.n_dets.values, rr[col].values)
                rows.append(dict(stage=tag, family=fam, group=grp, R=R, rep=rep, shots=a.shots, dets_arm=a.n_dets,
                                 dets_ref_same_shots=int(rr[rr.shots == a.shots].n_dets.iloc[0]), err_arm=a[col],
                                 err_ref_same_shots=float(rr[rr.shots == a.shots][col].iloc[0]), err_ref_equal_dets=e,
                                 ratio_equal_dets=a[col] / e if e == e else np.nan, mono=mono))
E = pd.DataFrame(rows)
E["ratio_same_shots"] = E.err_arm / E.err_ref_same_shots
E.to_pickle(f"{HERE}/equal_dets.pkl")
print("reference curves monotonic (dets up, error down along shots), per replicate:", E.groupby("stage").mono.mean().to_dict())
g = E.groupby(["stage", "family", "group", "R", "shots"]).agg(n_inrange=("ratio_equal_dets", "count"), med_equal_dets=("ratio_equal_dets", "median"),
        min_eq=("ratio_equal_dets", "min"), max_eq=("ratio_equal_dets", "max"), med_same_shots=("ratio_same_shots", "median")).reset_index()
print(g[g.stage == "after"].to_string(float_format=lambda x: "%.3f" % x))
print()
print("N2 2.50 before rotation, equal determinants:")
print(g[(g.stage == "before") & (g.group == "2.50")].to_string(float_format=lambda x: "%.3f" % x))
a = g[(g.stage == "after") & (g.n_inrange == 3)]
for fam in ["n2_10o", "fe2s2_10o"]:
    for R in [3, 5]:
        s = a[(a.family == fam) & (a.R == R)]
        print(f"{fam} R={R}: cells with all 3 replicates inside the reference's determinant range: {len(s)}; equal-determinant median > 1.05 in {(s.med_equal_dets > 1.05).sum()}, < 0.95 in {(s.med_equal_dets < 0.95).sum()}")
print()
print("1e7-shot N2 cells, per replicate (after rotation):")
print(E[(E.stage == "after") & (E.shots == 10**7) & (E.family == "n2_10o")][["group", "R", "rep", "dets_arm", "dets_ref_same_shots", "err_arm", "err_ref_same_shots", "ratio_same_shots", "err_ref_equal_dets", "ratio_equal_dets"]].to_string(float_format=lambda x: "%.4f" % x))
# rotation convergence
print()
print("orbital rotation: n_macro and converged flags by source")
print(df.groupby(["source", "family"]).agg(n=("n_macro", "size"), n_macro_min=("n_macro", "min"), n_macro_max=("n_macro", "max"), converged=("converged", "sum")).to_string())
# S2
print(df.groupby(["source", "family"]).agg(S2_after_max=("S2_after", lambda s: s.abs().max()), S2_before_max=("S2_before", lambda s: s.abs().max())).to_string())
# rotation gain: E_before - E_after in mHa for N2 2.50 at 1e7
x = df[(df.group == "2.50") & (df.shots == 10**7) & df.source.isin(["reference", "fixed_reference"])]
print(x.assign(gain_mHa=1e3 * (x.E_before - x.E_after))[["source", "R", "rep", "err_before_mHa", "err_after_mHa", "gain_mHa", "n_dets"]].sort_values(["R", "rep", "source"]).to_string(float_format=lambda v: "%.4f" % v))
