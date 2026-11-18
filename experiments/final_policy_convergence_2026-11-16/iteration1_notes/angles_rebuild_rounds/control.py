# Same-code pi/4 vs pi/5 control from the cheap-pair-orders study (2026-11-15), arm global_energy_lowering, vs the cap-study records
import sys, glob, json, os, collections
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import *
C = EXP + "/cheap_pair_excitation_orders_2026-11-15/end_to_end/"
def load(arm):
    rows = load_tree(C + arm)
    return rows
fe4 = load("fe2s2_10o__quarter_pi__global_energy_lowering"); fe5 = load("fe2s2_10o__fifth_pi__global_energy_lowering")
print("cheap-study records: pi/4", len(fe4), "pi/5", len(fe5))
if fe4:
    c = fe4[0]["cfg"]
    print("groups", sorted(set(r["group"] for r in fe4)), "reps", sorted(set(r["rep"] for r in fe4)), "R", sorted(set(r["R"] for r in fe4)), "shots", sorted(set(r["shots"] for r in fe4)), "seeds", sorted(set((r["rep"], r["seed"]) for r in fe4)), "stamps", sorted(set(r["stamp"] for r in fe4)))
    old = load_tree(FE_E2E + SUF_PSI0)[0]["cfg"]
    cap5 = [r for r in load_tree(FE_CAP) if "fifth" in r["group"]][0]["cfg"]
    print("config keys differing: cheap pi/4 vs cap-study pi/5 record (excluding paths):")
    for k in sorted(set(c) | set(cap5)):
        if c.get(k, "<absent>") != cap5.get(k, "<absent>") and k not in ("read_from", "cache_dir", "shots", "adaptive_n_rounds", "seed"):
            print("    ", k, "| cheap:", str(c.get(k, "<absent>"))[-70:], "| cap study:", str(cap5.get(k, "<absent>"))[-70:])
    man = [json.loads(l) for l in open(C + "fe2s2_10o__quarter_pi__global_energy_lowering/sweep_manifest.jsonl") if l.strip()] if os.path.exists(C + "fe2s2_10o__quarter_pi__global_energy_lowering/sweep_manifest.jsonl") else []
    print("manifest:", sorted(set((r.get("git_commit", "")[:8], r.get("dirty"), str(r.get("start"))[:10]) for r in man)))
def idx(rows, capname=None):
    d = {}
    for r in rows:
        if capname and capname not in r["group"]: continue
        d[(r["rep"], r["R"], r["shots"])] = r
    return d
N4, N5 = idx(fe4), idx(fe5)
O4 = idx(load_tree(FE_E2E + SUF_PSI0)); O5 = idx(load_tree(FE_CAP), "fifth_pi")
print("Fe2S2: key | new-code pi/4 err (mHa, dets) | old pi/4 err | new-code pi/5 err | cap-study pi/5 err | ratio pi/5/pi/4 new code | ratio in claim records")
for R in (3, 5):
    for s in (1000, 10000, 100000, 1000000, 10000000):
        for k in (1, 2, 3, 4, 5):
            key = (k, R, s)
            if key not in N4 and key not in N5: continue
            f = lambda d: f"{err_mHa(d[key]):.4f} ({d[key]['dim']}, seed {d[key]['seed']})" if key in d else "-"
            r_new = err_mHa(N5[key]) / err_mHa(N4[key]) if key in N4 and key in N5 else float("nan")
            r_old = err_mHa(O5[key]) / err_mHa(O4[key]) if key in O4 and key in O5 else float("nan")
            print(f"  rep{k} R={R} {s:.0e} | {f(N4)} | {f(O4)} | {f(N5)} | {f(O5)} | {r_new:.3f} | {r_old:.3f}")
