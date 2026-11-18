import sys, math, glob, os, json, collections
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import *
fe_p = load_tree(FE_E2E + SUF_PSI0); fe_f = load_tree(FE_E2E + SUF_FIX); n2_p = load_tree(N2_E2E + SUF_PSI0); n2_f = load_tree(N2_E2E + SUF_FIX)
def idx(rows):
    d = {}
    for r in rows:
        k = (geo_of(r["group"]), r["rep"], r["R"], r["shots"]); assert k not in d; d[k] = r
    return d
PP = idx(fe_p + n2_p); PF = idx(fe_f + n2_f)
print("## Fe2S2 pi/4: error psi_0-referenced / error fixed-reference (seed-paired, after rotation)")
for R in (3, 5):
    for s in (10000, 100000, 1000000, 10000000):
        ep = [err_mHa(PP[("fe2s2", k, R, s)]) for k in (1, 2, 3)]; ef = [err_mHa(PF[("fe2s2", k, R, s)]) for k in (1, 2, 3)]
        assert all(PP[("fe2s2", k, R, s)]["seed"] == PF[("fe2s2", k, R, s)]["seed"] for k in (1, 2, 3))
        dp = [PP[("fe2s2", k, R, s)]["dim"] for k in (1, 2, 3)]; df = [PF[("fe2s2", k, R, s)]["dim"] for k in (1, 2, 3)]
        st = sorted(set(PP[("fe2s2", k, R, s)]["stamp"] + "/" + PF[("fe2s2", k, R, s)]["stamp"] for k in (1, 2, 3)))
        rat = [a / b for a, b in zip(ep, ef)]
        rb = [err_mHa(PP[("fe2s2", k, R, s)], "E_before") / err_mHa(PF[("fe2s2", k, R, s)], "E_before") for k in (1, 2, 3)]
        print(f"R={R} {s:.0e} | psi0 " + " ".join(f"{x:.4f}" for x in ep) + " | fixed " + " ".join(f"{x:.4f}" for x in ef) + " | ratio " + " ".join(f"{x:.3f}" for x in rat) + f" | GM {gmean(rat):.3f} med {median(rat):.3f} | fixed self max/min {max(ef)/min(ef):.3f} | dets psi0 {dp} fixed {df} GM det ratio {gmean([a/b for a,b in zip(dp,df)]):.3f} | before-rotation GM ratio {gmean(rb):.3f} | stamps {st}")
print("## N2 10o pi/4, replicate 1 only: error psi_0 / error fixed")
for g in ("1.10", "1.50", "2.50"):
    for R in (3, 5):
        out = []
        for s in (100000, 1000000, 10000000):
            a, b = PP[(g, 1, R, s)], PF[(g, 1, R, s)]
            assert a["seed"] == b["seed"]
            # psi0-arm seed-to-seed spread in the same cell (3 replicates exist for the psi0 arm only)
            ep3 = [err_mHa(PP[(g, k, R, s)]) for k in (1, 2, 3)]
            out.append(f"{s:.0e}: {err_mHa(a):.4f}/{err_mHa(b):.4f} = {err_mHa(a)/err_mHa(b):.3f} (dets {a['dim']}/{b['dim']}; psi0 seeds max/min {max(ep3)/min(ep3):.2f})")
        print(f"{g} A R={R}: " + " ; ".join(out))
# any fixed-reference record at a cap other than pi/4?  scan every config under the four roots named in the task
print("## fixed_reference records by cap magnitude across the four experiment roots (all methods, all folders)")
c = collections.Counter()
for root in ("Fe2S2_sweep_angle_cap_magnitudes_2026-11-11", "N2_sweep_angle_cap_magnitudes_2026-11-11", "Fe2S2_sweep_end_to_end_2026-10-21", "N2_sweep_end_to_end_no_seniority_cap_2026-10-31"):
    for p in glob.glob(EXP + "/" + root + "/**/param_sweep_results*.jsonl", recursive=True):
        for line in open(p):
            if not line.strip(): continue
            cfg = json.loads(line)["config"]
            c[(root[:28], cfg.get("en_csf_angle_reference"), cfg.get("en_csf_angle_cap_magnitude", "<absent = pi/4>"), cfg.get("en_csf_angle_cap"))] += 1
for k in sorted(c, key=str): print("  ", k, c[k])
