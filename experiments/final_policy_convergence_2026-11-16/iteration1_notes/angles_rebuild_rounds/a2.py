import sys, json, collections
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import *
n2_cap = load_tree(N2_CAP); n2_p = load_tree(N2_E2E + SUF_PSI0)
def idx(rows, capname=None):
    d = {}
    for r in rows:
        if capname and capname not in r["group"]: continue
        k = (geo_of(r["group"]), r["rep"], r["R"], r["shots"])
        assert k not in d, k
        d[k] = r
    return d
P4 = idx(n2_p); CAPS = {"pi/5": idx(n2_cap, "fifth_pi"), "pi/6": idx(n2_cap, "sixth_pi"), "pi/3": idx(n2_cap, "third_pi")}
SH = [10000, 100000, 1000000, 10000000]
print("N2 (10e,10o); error after rotation mHa; ratio = error(cap) / error(pi/4), seed-paired")
for nm in ("pi/5", "pi/3", "pi/6"):
    P = CAPS[nm]
    for g in ("1.10", "1.50", "2.50"):
        for R in (3, 5):
            print(f"## {nm} vs pi/4, {g} A, R = {R}")
            for s in SH:
                e4 = [err_mHa(P4[(g, k, R, s)]) for k in (1, 2, 3)]; e = [err_mHa(P[(g, k, R, s)]) for k in (1, 2, 3)]
                d4 = [P4[(g, k, R, s)]["dim"] for k in (1, 2, 3)]; d = [P[(g, k, R, s)]["dim"] for k in (1, 2, 3)]
                assert all(P4[(g, k, R, s)]["seed"] == P[(g, k, R, s)]["seed"] for k in (1, 2, 3))
                rat = [b / a for a, b in zip(e4, e)]
                print(f"  {s:.0e} | pi/4 " + " ".join(f"{x:.4f}" for x in e4) + f" | {nm} " + " ".join(f"{x:.4f}" for x in e) + " | ratio " + " ".join(f"{x:.3f}" for x in rat)
                      + f" | GM {gmean(rat):.3f} med {median(rat):.3f} | ref self max/min {max(e4)/min(e4):.3f} | GM err {gmean(e4):.4f} -> {gmean(e):.4f} | dets pi/4 {d4} {nm} {d} GMdet ratio {gmean([b/a for a,b in zip(d4,d)]):.3f}")
flags = collections.Counter((r["n_macro"], r["conv"]) for r in n2_cap + n2_p)
print("rotation flags:", flags)
print("S2_after max abs:", max(abs(r["S2_after"]) for r in n2_cap + n2_p if r["S2_after"] is not None))
