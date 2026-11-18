import json, math, collections
from pathlib import Path
import numpy as np
H = Path(__file__).resolve().parent
rows = json.load(open(H / "flat_raw.json"))
idx = {}
for r in rows:
    k = (r["family"], r["arm"], r["group_cap"], r["geometry"], r["adaptive_n_rounds"], r["shots"], r["replicate"])
    assert k not in idx, k
    idx[k] = r
def e(r, w="after"): return 1e3 * (r["E_" + w] - r["E_FCI"])
gm = lambda x: float(np.exp(np.mean(np.log(x))))
for fam, geos in (("n2_10o", ["1.10", "1.50", "2.50"]), ("fe2s2_10o", ["fe2s2"])):
    print("=====", fam)
    n = lower_after = lower_before = seedmis = 0
    cellrat = []
    nonpos = 0
    for g in geos:
        for R in (3, 5):
            shots = sorted({k[5] for k in idx if k[0] == fam and k[1] == "flat_quarter" and k[3] == g and k[4] == R})
            for s in shots:
                fa, sq = [], []
                for rep in (1, 2, 3):
                    a = idx.get((fam, "flat_quarter", "", g, R, s, rep)); b = idx.get((fam, "squared_quarter", "", g, R, s, rep))
                    if a is None or b is None: print("  missing", g, R, s, rep, a is None, b is None); continue
                    n += 1; seedmis += (a["seed"] != b["seed"])
                    lower_after += e(a) < e(b); lower_before += e(a, "before") < e(b, "before")
                    nonpos += (e(a) <= 0)
                    fa.append(a); sq.append(b)
                if not fa: continue
                dimr = np.mean([int(a["dim"]) for a in fa]) / np.mean([int(b["dim"]) for b in sq])
                per = [int(a["dim"]) / int(b["dim"]) for a, b in zip(fa, sq)]
                cellrat.append((g, R, s, dimr, per))
                print(f"  {g} R={R} shots={s:>9d} n={len(fa)} err_after flat [{' '.join(f'{e(a):.5f}' for a in fa)}] sq [{' '.join(f'{e(b):.5f}' for b in sq)}] mHa | ratio flat/sq per rep after [{' '.join(f'{e(a)/e(b):.4f}' for a,b in zip(fa,sq))}] before [{' '.join(f'{e(a,chr(98)+chr(101)+chr(102)+chr(111)+chr(114)+chr(101))/e(b,chr(98)+chr(101)+chr(102)+chr(111)+chr(114)+chr(101)):.4f}' for a,b in zip(fa,sq))}] | SDs flat {[int(a['dim']) for a in fa]} sq {[int(b['dim']) for b in sq]} ratio of means {dimr:.3f}")
    print(f"  pairs {n}; flat lower after rotation {lower_after}/{n}; before rotation {lower_before}/{n}; seed mismatches {seedmis}; flat errors <= 0: {nonpos}")
    dr = [c[3] for c in cellrat]
    print(f"  SD ratio flat/sq (ratio of replicate means) over {len(cellrat)} cells: min {min(dr):.3f} max {max(dr):.3f}; per-replicate min {min(min(c[4]) for c in cellrat):.3f} max {max(max(c[4]) for c in cellrat):.3f}")
    for c in cellrat:
        if c[3] in (min(dr), max(dr)): print("   extreme cell:", c[0], "R", c[1], "shots", c[2], round(c[3], 3))
# matched determinants (interpolated): squared curve's (sds, error) geometric-mean points; flat error log-log in SDs at that SD count
print("\n===== matched SDs, N2, R = 3 (flat curve interpolated log-log in SDs to the |c|^2 point's SD count, and the reverse)")
def curve(fam, arm, g, R):
    pts = []
    for s in sorted({k[5] for k in idx if k[0] == fam and k[1] == arm and k[3] == g and k[4] == R}):
        rs = [idx[(fam, arm, "", g, R, s, rep)] for rep in (1, 2, 3) if (fam, arm, "", g, R, s, rep) in idx]
        errs = [e(r) for r in rs]
        pts.append((s, float(np.mean([int(r["dim"]) for r in rs])), gm(errs) if min(errs) > 0 else float("nan"), errs))
    return pts
def interp(pts, sds):
    for lo, hi in zip(pts, pts[1:]):
        if min(lo[1], hi[1]) <= sds <= max(lo[1], hi[1]) and lo[1] != hi[1] and lo[2] > 0 and hi[2] > 0:
            t = (math.log(sds) - math.log(lo[1])) / (math.log(hi[1]) - math.log(lo[1]))
            return math.exp(math.log(lo[2]) + t * (math.log(hi[2]) - math.log(lo[2])))
    return float("nan")
for fam, geos in (("n2_10o", ["1.10", "1.50", "2.50"]), ("fe2s2_10o", ["fe2s2"])):
    for g in geos:
        for R in (3, 5):
            cs, cf = curve(fam, "squared_quarter", g, R), curve(fam, "flat_quarter", g, R)
            print(f" {fam} {g} R={R}  |c|^2 curve (shots, mean SDs, GM err mHa): {[(p[0], round(p[1]), round(p[2],5)) for p in cs]}")
            print(f" {' '*len(fam)} {g} R={R}  flat  curve: {[(p[0], round(p[1]), round(p[2],5)) for p in cf]}")
            for p in cs:
                v = interp(cf, p[1])
                if v == v: print(f"     at |c|^2 point {p[0]} shots ({p[1]:.0f} SDs): flat interpolated {v:.5f} mHa, |c|^2 {p[2]:.5f} mHa, ratio flat/|c|^2 = {v/p[2]:.3f}")
            for p in cf:
                v = interp(cs, p[1])
                if v == v: print(f"     at flat point {p[0]} shots ({p[1]:.0f} SDs): |c|^2 interpolated {v:.5f} mHa, flat {p[2]:.5f} mHa, ratio flat/|c|^2 = {p[2]/v:.3f}")
