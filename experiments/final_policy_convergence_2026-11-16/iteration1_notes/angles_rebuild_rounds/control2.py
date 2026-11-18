import sys, glob, json, os, collections, time
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import *
C = EXP + "/cheap_pair_excitation_orders_2026-11-15/end_to_end/"
def idx(rows, capname=None):
    d = {}
    for r in rows:
        if capname and capname not in r["group"]: continue
        d[(geo_of(r["group"]), r["rep"], r["R"], r["shots"])] = r
    return d
def cmp(new, old, label):
    n = same = 0; mx = 0.0; ex = None
    for k in new:
        if k in old:
            n += 1
            d = abs(new[k]["E_after"] - old[k]["E_after"]); db = abs(new[k]["E_before"] - old[k]["E_before"])
            same += (d == 0 and db == 0 and new[k]["dim"] == old[k]["dim"] and new[k]["seed"] == old[k]["seed"])
            if d > mx: mx, ex = d, k
    print(f"{label}: matched keys {n}, bit-identical (E_before, E_after, dets, seed) {same}, max |dE_after| = {mx*1e6:.3f} microHa at {ex}")
fe4n = load_tree(C + "fe2s2_10o__quarter_pi__global_energy_lowering"); fe5n = load_tree(C + "fe2s2_10o__fifth_pi__global_energy_lowering")
cmp(idx(fe4n), idx(load_tree(FE_E2E + SUF_PSI0)), "Fe2S2 pi/4: 2026-11-15 rerun (cheap worktree) vs the claim's pi/4 records (10-21..11-11)")
cmp(idx(fe5n), idx(load_tree(FE_CAP), "fifth_pi"), "Fe2S2 pi/5: 2026-11-15 rerun vs cap-study pi/5 records (11-11)")
n24n = load_tree(C + "n2_10o__quarter_pi__global_energy_lowering"); n25n = load_tree(C + "n2_10o__fifth_pi__global_energy_lowering")
print("N2 cheap records:", len(n24n), len(n25n), "groups", sorted(set(r["group"] for r in n24n)), "reps", sorted(set(r["rep"] for r in n24n)), "R", sorted(set(r["R"] for r in n24n)), "shots", sorted(set(r["shots"] for r in n24n)))
cmp(idx(n24n), idx(load_tree(N2_E2E + SUF_PSI0)), "N2 pi/4: 2026-11-15 rerun vs the claim's pi/4 records (10-31)")
cmp(idx(n25n), idx(load_tree(N2_CAP), "fifth_pi"), "N2 pi/5: 2026-11-15 rerun vs cap-study pi/5 records (11-11)")
r = fe4n[0]
print("example new record:", os.path.relpath(r["path"], EXP)[:120], "| mtime", time.strftime("%Y-%m-%d %H:%M", time.localtime(r["mtime"])), "| read_from", r["cfg"]["read_from"][-110:])
print("is symlink anywhere on path?", any(os.path.islink(p) for p in [C + "fe2s2_10o__quarter_pi__global_energy_lowering", os.path.dirname(r["path"]), r["path"]]))
# same-code ratios with 5 replicates, R = 3 (new records only)
N4, N5 = idx(fe4n), idx(fe5n)
print("Fe2S2 R=3, 2026-11-15 records, 5 replicates: GM ratio error pi/5 / error pi/4 per shots:")
for s in (1000, 10000, 100000, 1000000, 10000000):
    rat = [err_mHa(N5[("fe2s2", k, 3, s)]) / err_mHa(N4[("fe2s2", k, 3, s)]) for k in range(1, 6)]
    print(f"  {s:.0e}: " + " ".join(f"{x:.3f}" for x in rat) + f" | GM5 {gmean(rat):.3f} median {median(rat):.3f} | GM of reps 4-5 only {gmean(rat[3:]):.3f}")
M4, M5 = idx(n24n), idx(n25n)
for g in ("1.10", "1.50", "2.50"):
    reps = sorted(set(k[1] for k in M4 if k[0] == g))
    for s in (10000, 100000, 1000000, 10000000):
        rat = [err_mHa(M5[(g, k, 3, s)]) / err_mHa(M4[(g, k, 3, s)]) for k in reps if (g, k, 3, s) in M4 and (g, k, 3, s) in M5]
        if rat: print(f"  N2 {g} A R=3 {s:.0e}: " + " ".join(f"{x:.3f}" for x in rat) + f" | GM{len(rat)} {gmean(rat):.3f} median {median(rat):.3f}" + (f" | reps 4-5 only GM {gmean(rat[3:]):.3f}" if len(rat) > 3 else ""))
