"""B3 at equal determinants: per replicate, log-log interpolation of the reference's error against its determinant count
(same R; and a variant using the reference at either R), evaluated at the arm's determinant count."""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import numpy as np, pandas as pd
HERE = __file__.rsplit("/", 1)[0]
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
allrec = pd.read_pickle(f"{HERE}/records.pkl")
ref = allrec[(allrec.arm == "reference") & (allrec.rep <= 3)]

def interp(curve, n):
    """curve: DataFrame with nsd, err (reference points). log-log linear interpolation; None outside the range."""
    c = curve.sort_values("nsd")
    x, y = np.log(c.nsd.values.astype(float)), np.log(c.err_after_mHa.values)
    if n < c.nsd.min() or n > c.nsd.max():
        return None
    return float(np.exp(np.interp(np.log(n), x, y)))

for arm in sys.argv[1:] or ["uniform_shots_over_active_states"]:
    j = pd.read_pickle(f"{HERE}/pairs_{arm}.pkl")
    rows = []
    for _, r in j.iterrows():
        cur = ref[(ref.family == r.family) & (ref.group == r.group) & (ref.rep == r.rep) & (ref.R == r.R)]
        mono = bool(np.all(np.diff(cur.sort_values("shots").nsd.values) > 0))
        e_same = interp(cur, r.nsd_arm)
        cur_any = ref[(ref.family == r.family) & (ref.group == r.group) & (ref.rep == r.rep)]
        # either-R variant: the lower of the two same-R interpolations that are in range
        cands = [interp(cur_any[cur_any.R == RR], r.nsd_arm) for RR in (3, 5)]
        cands = [c for c in cands if c is not None]
        rows.append(dict(family=r.family, group=r.group, shots=r.shots, R=r.R, rep=r.rep, ratio=r.ratio,
                         nsd_arm=r.nsd_arm, nsd_ref=r.nsd_ref, nsd_ratio=r.nsd_ratio,
                         eq=None if e_same is None else r.err_after_mHa_arm / e_same,
                         eq_anyR=None if not cands else r.err_after_mHa_arm / min(cands), mono=mono,
                         ref_max_nsd=int(cur.nsd.max())))
    t = pd.DataFrame(rows)
    t["eq"] = t["eq"].astype(float); t["eq_anyR"] = t["eq_anyR"].astype(float)
    print(f"\n=== {arm}: reference determinant count monotone in shots for {int(t.mono.sum())} of {len(t)} (replicate, cell) curves")
    CELL = ["family", "group", "R", "shots"]
    def fmt(x):
        return " ".join("  n/a" if pd.isna(v) else f"{v:.3f}" for v in x)
    g = t.groupby(CELL).agg(median_ratio=("ratio", "median"), dets_ratio=("nsd_ratio", "mean"),
                            n_in_range=("eq", lambda x: int(x.notna().sum())),
                            eq_median=("eq", lambda x: x.median() if x.notna().sum() == 3 else np.nan),
                            eq_all=("eq", fmt), eq_anyR_median=("eq_anyR", lambda x: x.median() if x.notna().sum() == 3 else np.nan),
                            eq_anyR_all=("eq_anyR", fmt), nsd_arm=("nsd_arm", "median"), nsd_ref=("nsd_ref", "median"))
    sel = g.reset_index()
    sel = sel[(sel.family == "fe2s2_10o") | (sel.group == "2.50")] if arm.startswith("uniform") else sel
    for c in ["median_ratio", "dets_ratio", "eq_median", "eq_anyR_median"]:
        sel[c] = sel[c].round(3)
    print(sel.to_string(index=False))
    for fam, grp in [("fe2s2_10o", "fe2s2"), ("n2_10o", "2.50"), ("n2_10o", "1.10"), ("n2_10o", "1.50")]:
        for R in (3, 5):
            s = g.xs((fam, grp, R), level=("family", "group", "R"))
            ok = s[s.eq_median.notna()]
            if len(ok):
                print(f"  {fam} {grp} R={R}: cells with all 3 replicates in range: {len(ok)} of {len(s)};"
                      f" GM of equal-shots medians over those cells {np.exp(np.log(ok.median_ratio).mean()):.3f};"
                      f" GM of equal-determinant medians {np.exp(np.log(ok.eq_median).mean()):.3f};"
                      f" equal-determinant medians > 1.05: {int((ok.eq_median > 1.05).sum())}; < 1: {int((ok.eq_median < 1).sum())}")
