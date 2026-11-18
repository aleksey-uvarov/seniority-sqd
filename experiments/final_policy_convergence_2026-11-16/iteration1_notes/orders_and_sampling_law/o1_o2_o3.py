import json, sys, itertools
from pathlib import Path
import numpy as np
H = Path(__file__).resolve().parent
rows = json.load(open(H / "orders_raw.json"))
CAP = sys.argv[1] if len(sys.argv) > 1 else "fifth_pi"
def err(r, which): return 1e3 * (r["E_" + which] - r["E_FCI"])
idx = {}
for r in rows:
    if r["cap"] != CAP: continue
    idx[(r["family"], r["rule"], r["rseed"], r["geometry"], r["shots"], r["replicate"])] = r
fams = {"n2_10o": ["1.10", "1.50", "2.50"], "fe2s2_10o": ["fe2s2"]}
def cells(f):
    shots = sorted({k[4] for k in idx if k[0] == f})
    return [(g, s) for g in fams[f] for s in shots]
# seed check
bad = 0
for k, r in idx.items():
    ref = idx.get((k[0], "global_energy_lowering", "", k[3], k[4], k[5]))
    if ref and ref["seed"] != r["seed"]: bad += 1
print("pairs with different seed than R0 at same (cell, replicate):", bad)
print("seeds R0 n2 1.10:", sorted({(k[5], r['seed']) for k, r in idx.items() if k[0]=='n2_10o' and k[1]=='global_energy_lowering' and k[3]=='1.10'}))
# R0 self noise
print("\n== O2: R0 vs itself ==")
noise = {}
allr = []
for f in fams:
    n_over = 0
    for g, s in cells(f):
        for which in ("after", "before"):
            e = {rep: err(idx[(f, "global_energy_lowering", "", g, s, rep)], which) for rep in range(1, 6) if (f, "global_energy_lowering", "", g, s, rep) in idx}
            reps = sorted(e)
            cyc = [e[a] / e[b] for a, b in zip(reps, reps[1:] + reps[:1])]
            allpairs = [e[a] / e[b] for a in reps for b in reps if a != b]
            noise[(f, g, s, which)] = dict(cyc=cyc, med=float(np.median(cyc)), maxcyc=max(cyc), maxall=max(allpairs), errs=[e[x] for x in reps])
        n = noise[(f, g, s, "after")]
        if f == "n2_10o": allr += n["cyc"]
        if n["med"] > 1.05: n_over += 1
        print(f, g, f"{s:>9d}", "errs mHa:", " ".join(f"{x:.4f}" for x in n["errs"]), "| cyclic a/b:", " / ".join(f"{x:.3f}" for x in n["cyc"]), f"| median {n['med']:.3f} | max cyclic {n['maxcyc']:.3f} | max all-pairs {n['maxall']:.3f} | before-rot median {noise[(f,g,s,'before')]['med']:.3f} max {noise[(f,g,s,'before')]['maxcyc']:.3f}")
    print(f, "cells with cyclic median > 1.05:", n_over, "of", len(cells(f)))
print("N2 10o single cyclic ratios: min %.3f max %.3f (n=%d)" % (min(allr), max(allr), len(allr)))
# orders
print("\n== O1 / O3 ==")
rules = sorted({(k[1], k[2]) for k in idx if k[1] != "global_energy_lowering"})
summary = {}
for f in fams:
    for rule, rs in rules:
        if not any(k[0] == f and k[1] == rule and k[2] == rs for k in idx): continue
        out = []
        for g, s in cells(f):
            ra, rb, ident = [], [], 0
            for rep in range(1, 6):
                a = idx.get((f, rule, rs, g, s, rep)); b = idx.get((f, "global_energy_lowering", "", g, s, rep))
                if a is None or b is None: continue
                ra.append(err(a, "after") / err(b, "after")); rb.append(err(a, "before") / err(b, "before"))
                ident += (a["E_after"] == b["E_after"])
            n = noise[(f, g, s, "after")]; nb = noise[(f, g, s, "before")]
            out.append(dict(g=g, s=s, n=len(ra), med=float(np.median(ra)), medb=float(np.median(rb)), ratios=ra, ident=ident,
                            v1=np.median(ra) > 1.05, v2c=np.median(ra) > n["maxcyc"], v2a=np.median(ra) > n["maxall"], bound_c=n["maxcyc"], bound_a=n["maxall"],
                            v1b=np.median(rb) > 1.05, v2cb=np.median(rb) > nb["maxcyc"]))
        summary[(f, rule, rs)] = out
        print(f"\n{f} {rule} {rs}: rule(i) worse cells {sum(o['v1'] for o in out)}/{len(out)}  | rule(ii) cyclic-bound worse {sum(o['v2c'] for o in out)}/{len(out)}, all-pairs-bound worse {sum(o['v2a'] for o in out)}/{len(out)} | before-rot: rule(i) worse {sum(o['v1b'] for o in out)}/{len(out)}, rule(ii) {sum(o['v2cb'] for o in out)}/{len(out)}")
        if rule in ("two_state_lowering_vs_own_csf", "diagonal_energy_gap", "fermi_level_distance") or "-v" in sys.argv:
            for o in out:
                print(f"  {o['g']:>5} {o['s']:>9d} n={o['n']} median after {o['med']:.3f} ({' / '.join(f'{x:.3f}' for x in o['ratios'])}) identical E {o['ident']}/{o['n']} | median before {o['medb']:.3f} | (i) {'WORSE' if o['v1'] else 'ok'} | (ii) bound cyclic {o['bound_c']:.3f}: {'WORSE' if o['v2c'] else 'ok'}; bound all-pairs {o['bound_a']:.3f}: {'WORSE' if o['v2a'] else 'ok'}")
