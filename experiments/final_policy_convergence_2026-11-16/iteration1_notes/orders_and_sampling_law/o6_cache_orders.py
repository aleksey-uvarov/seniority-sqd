"""Per cached UCSF pool (pair-order study): does a state's determinant LIST (set and order) depend on the pair order / the angle cap?
Reads manifest.json (decimals, offsets, key_fields) and coeffs.npy only."""
import json, sys
from pathlib import Path
import numpy as np
DATA = Path("/Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments/cheap_pair_excitation_orders_2026-11-15")
def load(cache, stem):
    out = {}
    for m in sorted((DATA / cache).glob(f"ucsf__{stem}*/manifest.json")):
        man = json.loads(m.read_text()); f = man["key_fields"]
        if f.get("seniority_spec") not in (["max", 10],): continue
        if "csf_span_weight_threshold" in f: continue
        key = (f.get("en_csf_angle_cap_magnitude") or "quarter_pi", f.get("ucsf_pair_excitation_order") or "global_energy_lowering", f.get("ucsf_pair_excitation_order_seed"))
        dec = np.array([int(d) for d in man["decimals"]], dtype=object); off = man["offsets"]
        co = np.load(m.parent / "coeffs.npy")
        out.setdefault(key, []).append((m.parent.name[-8:], dec, off, co, man.get("uids")))
    return out
for cache, stem in (("ucsf_cache_n2_10o", "n2_1_10"), ("ucsf_cache_n2_10o", "n2_2_50"), ("ucsf_cache_fe2s2_10o", "fe2s2_10e10o_casscf")):
    ent = load(cache, stem)
    print("=====", cache, stem, "entries:", {k: [e[0] for e in v] for k, v in ent.items()} if "-v" in sys.argv else len(ent))
    ref = ent.get(("fifth_pi", "global_energy_lowering", None))
    if not ref: print(" no R0 fifth_pi entry"); continue
    _, d0, o0, c0, u0 = ref[0]
    n_states = len(o0) - 1
    print(f" R0 pi/5: {n_states} states, {len(d0)} listed determinants in total; states with exact-zero coefficients: {sum(1 for i in range(n_states) if np.any(c0[o0[i]:o0[i+1]] == 0))}; listed dets with |c| < 1e-12: {int(np.sum(np.abs(c0) < 1e-12))}")
    for key, lst in sorted(ent.items(), key=str):
        for tag, d, o, c, u in lst:
            if list(o) != list(o0): print(f"  {key}: OFFSETS differ (state sizes differ)"); continue
            same_order = sum(1 for i in range(n_states) if np.array_equal(d[o[i]:o[i+1]], d0[o[i]:o[i+1]]))
            same_set = sum(1 for i in range(n_states) if set(d[o[i]:o[i+1]]) == set(d0[o[i]:o[i+1]]))
            multi = sum(1 for i in range(n_states) if o[i+1] - o[i] > 1)
            frac_pos = np.mean(d == d0)
            # weight of states by size whose order differs
            print(f"  {str(key):75s} {tag}: same determinant SET in {same_set}/{n_states} states; same list ORDER in {same_order}/{n_states} states ({multi} states list more than 1 determinant); positions holding the same determinant {100*frac_pos:.1f} %; uids equal {u == u0}; max |coeff diff| at equal positions {float(np.max(np.abs(c - c0))):.3e}")
