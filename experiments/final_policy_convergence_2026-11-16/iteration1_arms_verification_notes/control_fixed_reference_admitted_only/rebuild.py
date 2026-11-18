import os, sys
import numpy as np, pandas as pd
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500); pd.set_option("display.max_columns", 50)
HERE = os.path.dirname(os.path.abspath(__file__))
Rb = pd.read_pickle(f"{HERE}/rebuild.pkl"); L = pd.read_pickle(f"{HERE}/labels.pkl")
print(L.groupby(["arm", "family"]).agg(run_cells=("all_rounds_same", "size"), same=("all_rounds_same", "sum"), shots_equal=("shots_equal", "sum")).to_string())
K = ["family", "group", "rep", "shots", "R", "round"]
a = Rb[(Rb.arm == "admitted_only_rebuild") & (Rb.which == "arm")].set_index(K)
r = Rb[(Rb.arm == "admitted_only_rebuild") & (Rb.which == "ref")].set_index(K)
j = a.join(r, lsuffix="_a", rsuffix="_r").reset_index()
j = j[j["round"] > 1]
for c in ["rebuilt", "direct", "donor", "discarded", "capped", "sec", "sec_angles", "resid_dets"]:
    j[c + "_a"] = j[c + "_a"].fillna(0); j[c + "_r"] = j[c + "_r"].fillna(0)
print("\ncache field values: arm", j.cache_a.value_counts(dropna=False).to_dict(), " ref", j.cache_r.value_counts(dropna=False).to_dict())
print("rounds (>1) compared:", len(j))
print("n_candidates equal:", int((j.n_candidates_a == j.n_candidates_r).sum()), " n_newly equal:", int((j.n_newly_a == j.n_newly_r).sum()),
      " n_admitted equal:", int((j.n_admitted_a == j.n_admitted_r).sum()), " E0 equal (exact):", int((j.E0_a == j.E0_r).sum()),
      " cum dets equal:", int((j.cum_dets_a == j.cum_dets_r).sum()))
print("arm: rebuilt == n_newly_admitted in", int((j.rebuilt_a == j.n_newly_a).sum()), "rounds; ref: rebuilt == n_candidates in",
      int((j.rebuilt_r == j.n_candidates_r).sum()), "; ref rebuilt < n_candidates in", int((j.rebuilt_r < j.n_candidates_r).sum()))
print("rounds where arm rebuilt == ref rebuilt (and > 0):", int(((j.rebuilt_a == j.rebuilt_r) & (j.rebuilt_r > 0)).sum()),
      "; rounds where both rebuilt 0:", int(((j.rebuilt_a == 0) & (j.rebuilt_r == 0)).sum()),
      "; arm 0 but ref > 0:", int(((j.rebuilt_a == 0) & (j.rebuilt_r > 0)).sum()))
g = j.groupby("family").agg(rebuilt_arm=("rebuilt_a", "sum"), rebuilt_ref=("rebuilt_r", "sum"), direct_arm=("direct_a", "sum"), direct_ref=("direct_r", "sum"),
                             donor_arm=("donor_a", "sum"), donor_ref=("donor_r", "sum"), discarded_arm=("discarded_a", "sum"), discarded_ref=("discarded_r", "sum"),
                             capped_arm=("capped_a", "sum"), capped_ref=("capped_r", "sum"), sec_arm=("sec_a", "sum"), sec_ref=("sec_r", "sum"),
                             residdets_arm=("resid_dets_a", "sum"), residdets_ref=("resid_dets_r", "sum"))
print(g.T.to_string())
print("\nFe2S2: rounds with donor rows in arm:", int(((j.family == "fe2s2_10o") & (j.donor_a > 0)).sum()), " discarded rows in arm:",
      int(((j.family == "fe2s2_10o") & (j.discarded_a > 0)).sum()), " of", int((j.family == "fe2s2_10o").sum()), "rounds")
print("N2: rounds with donor rows in arm:", int(((j.family == "n2_10o") & (j.donor_a > 0)).sum()), " of", int((j.family == "n2_10o").sum()))
# per run-cell: does identical energy coincide with identical direct-row count?
j["direct_diff"] = j.direct_r - j.direct_a
pc = j.groupby(["family", "group", "rep", "shots", "R"]).agg(direct_diff=("direct_diff", "sum"), donor_arm=("donor_a", "sum"), donor_ref=("donor_r", "sum"),
        rebuilt_arm=("rebuilt_a", "sum"), rebuilt_ref=("rebuilt_r", "sum"), sec_arm=("sec_a", "sum"), sec_ref=("sec_r", "sum"),
        E0_same=("E0_a", lambda s: 0)).reset_index()
e0 = j.assign(E0_same=(j.E0_a == j.E0_r)).groupby(["family", "group", "rep", "shots", "R"]).E0_same.all().reset_index()
pc = pc.drop(columns="E0_same").merge(e0)
df = pd.read_pickle(f"{HERE}/all_records.pkl"); df["n_dets"] = df.n_dets.astype(int)
KK = ["family", "group", "rep", "shots", "R"]
x = df[df.source == "admitted_only_rebuild"].set_index(KK)[["E_after", "E_before", "n_dets"]].join(
    df[df.source == "reference"].set_index(KK)[["E_after", "E_before", "n_dets"]], rsuffix="_ref").reset_index()
x["ident"] = (x.E_after == x.E_after_ref) & (x.E_before == x.E_before_ref) & (x.n_dets == x.n_dets_ref)
pc = pc.merge(x[KK + ["ident"]])
print("\nrun-cells: identical final record vs (extra direct rows held by non-admitted candidates in the reference; round E0 identical):")
print(pd.crosstab([pc.family, pc.ident], [pc.direct_diff > 0, pc.E0_same], rownames=["family", "final identical"], colnames=["ref has extra direct rows", "round E0 all equal"]))
print("\nN2 non-identical run-cells:")
print(pc[(pc.family == "n2_10o") & ~pc.ident][KK + ["direct_diff", "donor_arm", "donor_ref", "rebuilt_arm", "rebuilt_ref", "E0_same"]].to_string())
print("\nexamples (labels rebuilt per round, arm vs reference):")
for fam, grp, rep, shots, R in [("fe2s2_10o", "fe2s2", 1, 10**7, 5), ("n2_10o", "1.50", 1, 10**7, 5), ("n2_10o", "2.50", 2, 10**4, 5)]:
    s = j[(j.family == fam) & (j.group == grp) & (j.rep == rep) & (j.shots == shots) & (j.R == R)]
    print(fam, grp, "rep", rep, "shots", shots, "R", R)
    print(s[["round", "n_candidates_a", "n_newly_a", "rebuilt_a", "rebuilt_r", "direct_a", "direct_r", "donor_a", "donor_r", "discarded_a", "discarded_r",
             "capped_a", "capped_r", "sec_a", "sec_r", "resid_dets_a", "resid_dets_r", "E0_a", "E0_r"]].to_string(index=False))
print("\nrebuild seconds per run-cell (sum over rounds): arm / reference")
print(pc.groupby("family").agg(sec_arm_total=("sec_arm", "sum"), sec_ref_total=("sec_ref", "sum"), sec_arm_median=("sec_arm", "median"), sec_ref_median=("sec_ref", "median")).to_string())
