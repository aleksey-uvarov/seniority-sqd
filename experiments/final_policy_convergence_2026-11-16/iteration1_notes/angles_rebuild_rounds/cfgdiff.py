import sys, json
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import *
def pick(rows, **kw):
    out = [r for r in rows if all(r[k] == v for k, v in kw.items())]
    return out
def diff(a, b, la, lb):
    ka, kb = a["cfg"], b["cfg"]
    for k in sorted(set(ka) | set(kb)):
        va, vb = ka.get(k, "<absent>"), kb.get(k, "<absent>")
        if va != vb:
            sa, sb = str(va), str(vb)
            if len(sa) > 90: sa = "..." + sa[-87:]
            if len(sb) > 90: sb = "..." + sb[-87:]
            print(f"    {k}: {la}={sa} | {lb}={sb}")
fe_cap = load_tree(FE_CAP); fe_p = load_tree(FE_E2E + SUF_PSI0); fe_f = load_tree(FE_E2E + SUF_FIX)
n2_cap = load_tree(N2_CAP); n2_p = load_tree(N2_E2E + SUF_PSI0); n2_f = load_tree(N2_E2E + SUF_FIX)
print("### Fe2S2 pi/4 (psi0) vs pi/5, per shots (rep 1, R=3)")
for s in [1000, 10000, 100000, 1000000, 10000000]:
    a = pick(fe_p, rep=1, R=3, shots=s); b = pick(fe_cap, group="fe2s2_anglecap-fifth_pi", rep=1, R=3, shots=s)
    print("  shots", s, "n pi/4 records", len(a), "n pi/5 records", len(b), "stamps", [x["stamp"] for x in a], [x["stamp"] for x in b])
    diff(a[0], b[0], "pi/4", "pi/5")
print("### Fe2S2 pi/4 vs pi/5 rep 2 R=5 1e7; rep 3 R=5 1e4")
a = pick(fe_p, rep=2, R=5, shots=10000000); b = pick(fe_cap, group="fe2s2_anglecap-fifth_pi", rep=2, R=5, shots=10000000); diff(a[0], b[0], "pi/4", "pi/5")
a = pick(fe_p, rep=3, R=5, shots=10000); b = pick(fe_cap, group="fe2s2_anglecap-fifth_pi", rep=3, R=5, shots=10000); diff(a[0], b[0], "pi/4", "pi/5")
print("### N2 pi/4 vs pi/5 (2.50 A rep 1 R=3 1e7; 1.10 rep 3 R=5 1e4)")
a = pick(n2_p, group="2.50", rep=1, R=3, shots=10000000); b = pick(n2_cap, group="2.50_anglecap-fifth_pi", rep=1, R=3, shots=10000000); diff(a[0], b[0], "pi/4", "pi/5")
a = pick(n2_p, group="1.10", rep=3, R=5, shots=10000); b = pick(n2_cap, group="1.10_anglecap-fifth_pi", rep=3, R=5, shots=10000); diff(a[0], b[0], "pi/4", "pi/5")
print("### Fe2S2 psi0 arm vs fixed arm (pi/4), rep 1 R=3 1e5 ; rep 2 R=5 1e7 ; rep 3 R=3 1e4")
for rep, R, s in [(1, 3, 100000), (2, 5, 10000000), (3, 3, 10000)]:
    a = pick(fe_p, rep=rep, R=R, shots=s); b = pick(fe_f, rep=rep, R=R, shots=s)
    print("  ", rep, R, s, [x["stamp"] for x in a], [x["stamp"] for x in b]); diff(a[0], b[0], "psi0", "fixed")
print("### N2 psi0 arm vs fixed arm (pi/4), 2.50 rep 1 R=3 1e7")
a = pick(n2_p, group="2.50", rep=1, R=3, shots=10000000); b = pick(n2_f, group="2.50", rep=1, R=3, shots=10000000); diff(a[0], b[0], "psi0", "fixed")
# all-pairs summary of differing keys
import collections
def allkeys(A, B, keyf):
    c = collections.Counter(); n = 0
    idx = {keyf(r): r for r in B}
    for a in A:
        b = idx.get(keyf(a))
        if b is None: continue
        n += 1
        for k in set(a["cfg"]) | set(b["cfg"]):
            if a["cfg"].get(k, "<absent>") != b["cfg"].get(k, "<absent>"): c[k] += 1
    return n, dict(c)
print("ALL Fe2S2 pi/4 vs pi/5 pairs:", allkeys(fe_p, [r for r in fe_cap if "fifth" in r["group"]], lambda r: (r["rep"], r["R"], r["shots"])))
print("ALL N2 pi/4 vs pi/5 pairs:", allkeys(n2_p, [r for r in n2_cap if "fifth" in r["group"]], lambda r: (geo_of(r["group"]), r["rep"], r["R"], r["shots"])))
print("ALL Fe2S2 psi0 vs fixed pairs:", allkeys(fe_p, fe_f, lambda r: (r["rep"], r["R"], r["shots"])))
print("ALL N2 psi0 vs fixed pairs:", allkeys(n2_p, n2_f, lambda r: (geo_of(r["group"]), r["rep"], r["R"], r["shots"])))
