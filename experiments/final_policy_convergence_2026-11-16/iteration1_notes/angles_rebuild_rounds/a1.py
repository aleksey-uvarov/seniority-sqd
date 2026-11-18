import sys, json, collections
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import *
fe_cap = load_tree(FE_CAP); fe_p = load_tree(FE_E2E + SUF_PSI0)
def idx(rows, capname=None):
    d = {}
    for r in rows:
        if capname and capname not in r["group"]: continue
        k = (r["rep"], r["R"], r["shots"])
        assert k not in d, k
        d[k] = r
    return d
P4 = idx(fe_p); P5 = idx(fe_cap, "fifth_pi"); P6 = idx(fe_cap, "sixth_pi"); P3 = idx(fe_cap, "third_pi")
SH = [1000, 10000, 100000, 1000000, 10000000]
print("Fe2S2 (10e,10o); error after rotation in mHa; dims in determinants; seeds paired by replicate")
for R in (3, 5):
    print(f"## R = {R}")
    print("shots | err pi/4 r1 r2 r3 | err pi/5 r1 r2 r3 | ratio pi/5 / pi/4 r1 r2 r3 | GM ratio | median | ref self max/min | GM err pi/4 -> GM err pi/5 | dims pi/4 | dims pi/5 | GM dim ratio pi/5 / pi/4")
    for s in SH:
        e4 = [err_mHa(P4[(k, R, s)]) for k in (1, 2, 3)]; e5 = [err_mHa(P5[(k, R, s)]) for k in (1, 2, 3)]
        d4 = [P4[(k, R, s)]["dim"] for k in (1, 2, 3)]; d5 = [P5[(k, R, s)]["dim"] for k in (1, 2, 3)]
        assert all(P4[(k, R, s)]["seed"] == P5[(k, R, s)]["seed"] for k in (1, 2, 3))
        rat = [b / a for a, b in zip(e4, e5)]
        selfmax = max(e4) / min(e4)
        print(f"{s:.0e} | " + " ".join(f"{x:.4f}" for x in e4) + " | " + " ".join(f"{x:.4f}" for x in e5) + " | " + " ".join(f"{x:.3f}" for x in rat)
              + f" | {gmean(rat):.3f} | {median(rat):.3f} | {selfmax:.3f} | {gmean(e4):.4f} -> {gmean(e5):.4f} | {d4} | {d5} | {gmean([b / a for a, b in zip(d4, d5)]):.3f}")
    print("  rotation: n_macro / converged flags pi/4:", collections.Counter((P4[(k, R, s)]["n_macro"], P4[(k, R, s)]["conv"]) for k in (1, 2, 3) for s in SH), "pi/5:", collections.Counter((P5[(k, R, s)]["n_macro"], P5[(k, R, s)]["conv"]) for k in (1, 2, 3) for s in SH))
print("## also pi/6 and pi/3: GM err (mHa) and GM ratio cap / (pi/4)")
for R in (3, 5):
    for nm, P in (("pi/6", P6), ("pi/5", P5), ("pi/3", P3)):
        out = []
        for s in SH:
            e4 = [err_mHa(P4[(k, R, s)]) for k in (1, 2, 3)]; e = [err_mHa(P[(k, R, s)]) for k in (1, 2, 3)]
            d = [P[(k, R, s)]["dim"] for k in (1, 2, 3)]
            out.append(f"{s:.0e}: {gmean(e):.4f} mHa (x{gmean([b / a for a, b in zip(e4, e)]):.3f}; per-rep " + "/".join(f"{x:.4f}" for x in e) + f"; GM dim {gmean(d):.0f})")
        print(f"R={R} {nm}: " + " ; ".join(out))
# before-rotation errors too
print("## before rotation (E_before): GM err pi/4 -> pi/5 and GM ratio")
for R in (3, 5):
    for s in SH:
        e4 = [err_mHa(P4[(k, R, s)], "E_before") for k in (1, 2, 3)]; e5 = [err_mHa(P5[(k, R, s)], "E_before") for k in (1, 2, 3)]
        print(f"R={R} {s:.0e}: {gmean(e4):.4f} -> {gmean(e5):.4f} mHa, GM ratio pi/5 / pi/4 = {gmean([b / a for a, b in zip(e4, e5)]):.3f}")
