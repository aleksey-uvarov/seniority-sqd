"""Round-1 UCSF cache entries: is the stored order of pair rotations different between default / Fermi / two-state?"""
import glob, json, os, pickle, sys
import numpy as np
ARMS = "/Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments/final_policy_convergence_2026-11-16/iteration1_runs"
fam, tag = sys.argv[1], sys.argv[2]          # e.g. fe2s2_10o fe2s2_10e10o   |  n2_10o n2_1_10
entries = {}
for d in sorted(glob.glob(f"{ARMS}/ucsf_cache_{fam}/ucsf__{tag}*")):
    name = os.path.basename(d)
    m = json.load(open(d + "/manifest.json"))
    kf = m["key_fields"]
    order = kf.get("ucsf_pair_excitation_order", "<absent: default>")
    if order not in ("<absent: default>", "fermi_level_distance", "two_state_lowering_vs_own_csf"):
        continue
    entries[name] = (d, kf, m["theta_summary"]["capped"])
ref_kf = None
for name, (d, kf, capped) in entries.items():
    print("\n==", name[-60:], "capped", capped)
    print("   key_fields:", {k: v for k, v in kf.items() if k not in ("fcidump_sha256",)} if len(json.dumps(kf)) < 3000 else list(kf))
sel = {}
for name, (d, kf, capped) in entries.items():
    if kf.get("en_csf_angle_cap_magnitude", kf.get("angle_cap_magnitude")) not in ("fifth_pi",) and "fifth" not in json.dumps(kf):
        continue
    with open(d + "/pair_selection.pkl", "rb") as fh:
        s = pickle.load(fh)
    sel[name] = s
    print("\nloaded", name[-60:], "keys:", sorted(s.keys()), " n CSFs:", len(s["list_list_ia"]),
          " has pair_order_record:", "pair_order_record" in s)
    if "pair_order_record" in s:
        r = s["pair_order_record"]
        print("   pair_order_record keys:", sorted(r.keys()) if isinstance(r, dict) else type(r))
        for k, v in (r.items() if isinstance(r, dict) else []):
            if not isinstance(v, (list, dict, np.ndarray)):
                print("     ", k, "=", v)
def pairs_of(s, k):
    return [(int(g[0][0]), int(g[0][1])) for g in s["list_list_ia"][k]]
names = list(sel)
default = [n for n in names if "pairorder" not in n]
print("\ndefault entries at fifth_pi:", [n[-10:] for n in default])
d0 = sel[default[0]]
n = len(d0["list_list_ia"])
for nm in names:
    if nm == default[0]:
        continue
    s = sel[nm]
    same_set = sum(sorted(pairs_of(s, k)) == sorted(pairs_of(d0, k)) for k in range(n))
    same_order = sum(pairs_of(s, k) == pairs_of(d0, k) for k in range(n))
    multi = sum(len(pairs_of(d0, k)) >= 2 for k in range(n))
    print(f"\n{nm[-55:]} vs default {default[0][-8:]}: labels {n}; same pair SET in {same_set}; same pair ORDER in {same_order};"
          f" labels with >= 2 pairs: {multi}")
    shown = 0
    for k in range(n):
        if pairs_of(s, k) != pairs_of(d0, k) and shown < 3:
            print(f"   label index {k}: default order {pairs_of(d0, k)[:8]}")
            print(f"   label index {k}: this order    {pairs_of(s, k)[:8]}")
            shown += 1
