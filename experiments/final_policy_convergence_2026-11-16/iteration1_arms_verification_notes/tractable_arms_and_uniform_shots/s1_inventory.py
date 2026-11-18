"""Inventory: record counts, duplicates, seeds pairing, config diffs between arm and reference."""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import pandas as pd
from load import load_all

pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500); pd.set_option("display.max_columns", 50)
df = load_all(with_config=True)
df.drop(columns=["config"]).to_pickle(__file__.rsplit("/", 1)[0] + "/records.pkl")

print("== record counts per arm / family / R / rep (rows)")
print(df.groupby(["arm", "family", "R", "rep"]).size().unstack("rep").to_string())

key = ["arm", "family", "group", "rep", "shots", "R"]
dup = df[df.duplicated(key, keep=False)]
print("\n== duplicated keys:", len(dup))
if len(dup):
    print(dup[key + ["E_after", "nsd", "file"]].sort_values(key).to_string())

print("\n== missing values")
print(df[["E_after", "E_before", "nsd", "seed"]].isna().sum().to_string())

print("\n== seed pairing: seeds per (family, group, rep), all arms; must be one seed per row")
s = df.groupby(["family", "group", "rep"]).seed.agg(lambda x: sorted(set(x)))
print(s.to_string())
print("seeds identical across shots and R within replicate:", all(len(v) == 1 for v in s))

print("\n== config keys differing from reference replicate 1 (per arm, family; first record)")
ignore = {"cache_dir", "input_molecule", "seed", "shots", "adaptive_n_rounds", "read_only", "nparal"}
for fam in ["n2_10o", "fe2s2_10o"]:
    ref = df[(df.arm == "reference") & (df.family == fam) & (df.rep == 1)].iloc[0].config
    for arm in df.arm.unique():
        if arm == "reference":
            continue
        sub = df[(df.arm == arm) & (df.family == fam)]
        diffs_all = set()
        for _, row in sub.iterrows():
            c = row.config
            for k in set(c) | set(ref):
                if k in ignore:
                    continue
                if c.get(k, "<absent>") != ref.get(k, "<absent>"):
                    diffs_all.add((k, str(ref.get(k, "<absent>")), str(c.get(k, "<absent>"))))
        print(f"  {arm} / {fam}: {sorted(diffs_all)}")
    # also the replicate 4,5 reference against replicate 1
    sub = df[(df.arm == "reference") & (df.family == fam) & (df.rep >= 4)]
    diffs_all = set()
    for _, row in sub.iterrows():
        c = row.config
        for k in set(c) | set(ref):
            if k in ignore:
                continue
            if c.get(k, "<absent>") != ref.get(k, "<absent>"):
                diffs_all.add((k, str(ref.get(k, "<absent>")), str(c.get(k, "<absent>"))))
    print(f"  reference reps 4,5 vs rep 1 / {fam}: {sorted(diffs_all)}")
    sub = df[(df.arm == "reference") & (df.family == fam) & (df.rep.isin([2, 3]))]
    diffs_all = set()
    for _, row in sub.iterrows():
        c = row.config
        for k in set(c) | set(ref):
            if k in ignore:
                continue
            if c.get(k, "<absent>") != ref.get(k, "<absent>"):
                diffs_all.add((k, str(ref.get(k, "<absent>")), str(c.get(k, "<absent>"))))
    print(f"  reference reps 2,3 vs rep 1 / {fam}: {sorted(diffs_all)}")

print("\n== reference_rerun vs stored reference (replicate 1): max |dE_after|, |dE_before| (Ha), nsd equal")
a = df[df.arm == "reference_rerun"].set_index(["family", "group", "shots", "R"])
b = df[(df.arm == "reference") & (df.rep == 1)].set_index(["family", "group", "shots", "R"])
j = a.join(b, lsuffix="_rerun", rsuffix="_ref", how="outer")
print("cells:", len(j), " max|dE_after| =", (j.E_after_rerun - j.E_after_ref).abs().max(),
      " max|dE_before| =", (j.E_before_rerun - j.E_before_ref).abs().max(),
      " nsd equal in", int((j.nsd_rerun == j.nsd_ref).sum()), "of", len(j))
