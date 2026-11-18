import sys, glob, csv, json, os, re
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import *
ROOT = EXP + "/N2_14o_sweep_psi0_angles_spin_targeted/"
pre = "n2_14o_window0-13_psi0_angles_spin_targeted_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20_spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_capped_donors_"
ARMS = {"cand": ROOT + pre + "round_candidates", "adm": ROOT + pre + "round_admitted_candidates"}
def active_sets(arm, g, m, s):
    fs = glob.glob(f"{ARMS[arm]}/{g}/replicate_1/{m}/*/round_history_*_shots{s}_uniform_*.csv")
    assert len(fs) == 1
    out = {}; shots = {}
    for r in csv.DictReader(open(fs[0])):
        if r["active"] in ("1", "True", "1.0"):
            out.setdefault(int(r["round"]), set()).add(r["uid"].split("|")[0])
        shots.setdefault(int(r["round"]), {})[r["uid"].split("|")[0]] = float(r["shots_round_total"] or 0)
    return out, shots
nsame = 0
for g in ("1.10", "1.50", "2.50"):
    for m in ("en", "uniform_sectors"):
        for s in (100000, 1000000, 10000000):
            (a, sa), (b, sb) = active_sets("cand", g, m, s), active_sets("adm", g, m, s)
            same = all(a.get(r) == b.get(r) for r in (1, 2, 3))
            nsame += same
            # shot allocation difference in round 3: L1 distance / total
            tot = sum(sa[3].values()); l1 = sum(abs(sa[3].get(u, 0) - sb[3].get(u, 0)) for u in set(sa[3]) | set(sb[3]))
            print(g, m, f"{s:.0e}", "active label sets identical in rounds 1-3:", same, "| sizes", [len(a.get(r, ())) for r in (1, 2, 3)], [len(b.get(r, ())) for r in (1, 2, 3)], "| sym diff r3:", len(a.get(3, set()) ^ b.get(3, set())), f"| round-3 shot allocation L1 difference / round-3 shots = {l1 / tot if tot else float('nan'):.4f}")
print("cells with identical active label sets:", nsame, "of 18")
c = [json.loads(l) for l in open(glob.glob(ARMS["cand"] + "/2.50/replicate_1/en/*/*/param_sweep_results_*_full_*.jsonl")[0])][0]["config"]
d = [json.loads(l) for l in open(glob.glob(ARMS["adm"] + "/2.50/replicate_1/en/*/*/param_sweep_results_*_full_*.jsonl")[0])][0]["config"]
print("cache_dir cand:", c.get("cache_dir")); print("cache_dir adm :", d.get("cache_dir"))
