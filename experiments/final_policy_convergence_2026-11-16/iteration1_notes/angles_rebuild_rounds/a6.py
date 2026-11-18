import sys, math
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import *
fe_cap = load_tree(FE_CAP); fe_p = load_tree(FE_E2E + SUF_PSI0); n2_cap = load_tree(N2_CAP); n2_p = load_tree(N2_E2E + SUF_PSI0)
def idx(rows, capname=None):
    d = {}
    for r in rows:
        if capname and capname not in r["group"]: continue
        d[(geo_of(r["group"]), r["rep"], r["R"], r["shots"])] = r
    return d
P5 = idx(fe_cap + n2_cap, "fifth_pi"); P4 = idx(fe_p + n2_p)
def interp(curve, x):
    """log-log piecewise-linear interpolation of (dim, err) points at dim x; None outside the range."""
    c = sorted(curve)
    if x < c[0][0] or x > c[-1][0]: return None
    for (x0, y0), (x1, y1) in zip(c, c[1:]):
        if x0 <= x <= x1:
            if x1 == x0: return y0
            t = (math.log(x) - math.log(x0)) / (math.log(x1) - math.log(x0))
            return math.exp(math.log(y0) + t * (math.log(y1) - math.log(y0)))
print("## A6: error R=5 / error R=3 at pi/5 (seed-paired, same shots), and dets R5 / R3")
for g, SH in (("fe2s2", [1000, 10000, 100000, 1000000, 10000000]), ("1.10", [10000, 100000, 1000000, 10000000]), ("1.50", [10000, 100000, 1000000, 10000000]), ("2.50", [10000, 100000, 1000000, 10000000])):
    for s in SH:
        e3 = [err_mHa(P5[(g, k, 3, s)]) for k in (1, 2, 3)]; e5 = [err_mHa(P5[(g, k, 5, s)]) for k in (1, 2, 3)]
        d3 = [P5[(g, k, 3, s)]["dim"] for k in (1, 2, 3)]; d5 = [P5[(g, k, 5, s)]["dim"] for k in (1, 2, 3)]
        rat = [b / a for a, b in zip(e3, e5)]; dr = [b / a for a, b in zip(d3, d5)]
        print(f"{g} {s:.0e} | err R3 " + " ".join(f"{x:.4f}" for x in e3) + " | err R5 " + " ".join(f"{x:.4f}" for x in e5) + " | ratio " + " ".join(f"{x:.3f}" for x in rat)
              + f" | GM {gmean(rat):.3f} med {median(rat):.3f} | R3 self max/min {max(e3)/min(e3):.3f} | dets R3 {d3} R5 {d5} | det ratio " + " ".join(f"{x:.3f}" for x in dr) + f" GM {gmean(dr):.3f} min {min(dr):.3f}")
# same at pi/4
print("## (for context) error R=5 / error R=3 at pi/4")
for g, SH in (("fe2s2", [1000, 10000, 100000, 1000000, 10000000]), ("1.10", [10000, 100000, 1000000, 10000000]), ("1.50", [10000, 100000, 1000000, 10000000]), ("2.50", [10000, 100000, 1000000, 10000000])):
    out = []
    for s in SH:
        rat = [err_mHa(P4[(g, k, 5, s)]) / err_mHa(P4[(g, k, 3, s)]) for k in (1, 2, 3)]
        dr = [P4[(g, k, 5, s)]["dim"] / P4[(g, k, 3, s)]["dim"] for k in (1, 2, 3)]
        out.append(f"{s:.0e}: GM {gmean(rat):.3f} (dets {gmean(dr):.3f}, min {min(dr):.3f})")
    print(g, " ; ".join(out))
print("## Equal determinants, R=5 vs R=3 at pi/5: per replicate, R=3 point (dim, err) vs R=5 curve interpolated (log-log) at the same dim; ratio = err R5(interp at R3 dim) / err R3")
for g, SH in (("fe2s2", [1000, 10000, 100000, 1000000, 10000000]), ("1.10", [10000, 100000, 1000000, 10000000]), ("1.50", [10000, 100000, 1000000, 10000000]), ("2.50", [10000, 100000, 1000000, 10000000])):
    for s in SH:
        rs = []
        for k in (1, 2, 3):
            c5 = [(P5[(g, k, 5, t)]["dim"], err_mHa(P5[(g, k, 5, t)])) for t in SH]
            r3 = P5[(g, k, 3, s)]
            y = interp(c5, r3["dim"])
            rs.append(None if y is None else y / err_mHa(r3))
        ok = [x for x in rs if x is not None]
        print(f"  {g} R3 point at {s:.0e} shots: " + " ".join("outside" if x is None else f"{x:.3f}" for x in rs) + (f" | GM {gmean(ok):.3f} (n={len(ok)})" if ok else " | no overlap"))
print("## Equal determinants, pi/5 vs pi/4 (same R): pi/5 point (dim, err) vs pi/4 curve of the same replicate interpolated at that dim; ratio = err pi/5 / err pi/4(interp)")
for g, SH in (("fe2s2", [1000, 10000, 100000, 1000000, 10000000]), ("2.50", [10000, 100000, 1000000, 10000000]), ("1.50", [10000, 100000, 1000000, 10000000]), ("1.10", [10000, 100000, 1000000, 10000000])):
    for R in (3, 5):
        for s in SH:
            rs = []
            for k in (1, 2, 3):
                c4 = [(P4[(g, k, R, t)]["dim"], err_mHa(P4[(g, k, R, t)])) for t in SH]
                r5 = P5[(g, k, R, s)]
                y = interp(c4, r5["dim"])
                rs.append(None if y is None else err_mHa(r5) / y)
            ok = [x for x in rs if x is not None]
            mx4 = [max(P4[(g, k, R, t)]["dim"] for t in SH) for k in (1, 2, 3)]
            print(f"  {g} R={R} pi/5 point at {s:.0e}: dims pi/5 {[P5[(g,k,R,s)]['dim'] for k in (1,2,3)]} (pi/4 max dims {mx4}) ratio " + " ".join("outside" if x is None else f"{x:.3f}" for x in rs) + (f" | GM {gmean(ok):.3f} (n={len(ok)})" if ok else " | no overlap"))
print("## Fe2S2 equal determinants using the pooled pi/4 curve (R=3 and R=5 points of the same replicate pooled, sorted by dim; lower envelope not taken)")
SH = [1000, 10000, 100000, 1000000, 10000000]
for R in (3, 5):
    for s in SH:
        rs = []
        for k in (1, 2, 3):
            c4 = [(P4[("fe2s2", k, 5, t)]["dim"], err_mHa(P4[("fe2s2", k, 5, t)])) for t in SH]
            r5 = P5[("fe2s2", k, R, s)]
            y = interp(c4, r5["dim"])
            rs.append(None if y is None else err_mHa(r5) / y)
        ok = [x for x in rs if x is not None]
        print(f"  pi/5 R={R} point at {s:.0e} vs pi/4 R=5 curve: " + " ".join("outside" if x is None else f"{x:.3f}" for x in rs) + (f" | GM {gmean(ok):.3f} (n={len(ok)})" if ok else " | no overlap"))
