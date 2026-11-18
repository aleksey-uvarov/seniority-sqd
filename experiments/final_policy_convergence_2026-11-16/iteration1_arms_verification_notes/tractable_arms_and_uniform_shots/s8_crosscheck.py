"""Cross-check my per-cell values with ARMS/analysis.md (parsed as text; the analysis script is not imported), and
robustness: rule (i) with the before-rotation ratio; converged flags of the rotation."""
import sys, re, json, glob
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import numpy as np, pandas as pd
from load import ARMS, rep_dir, GROUPS
HERE = __file__.rsplit("/", 1)[0]
text = open(f"{ARMS}/analysis.md").read().split("\n")
sections, cur = {}, None
for line in text:
    if line.startswith("## "):
        cur = line[3:].strip(); sections[cur] = []
    elif cur:
        sections[cur].append(line)
CELL = ["family", "group", "R", "shots"]
for arm in ["tractable__two_state_lowering_vs_own_csf", "tractable__fermi_level_distance", "uniform_shots_over_active_states"]:
    rows = [l for l in sections[arm] if l.startswith("|")]
    hdr = [h.strip() for h in rows[0].strip("|").split("|")]
    per = [r for r in rows[2:] if len(r.strip("|").split("|")) == len(hdr) and not r.startswith("|---")]
    recs = [dict(zip(hdr, [c.strip() for c in r.strip("|").split("|")])) for r in per if "replicates" not in r]
    t = pd.DataFrame(recs)
    t = t[t["shots"].str.isdigit()]
    t["R"] = t.rounds.astype(int); t["shots"] = t.shots.astype(int)
    t = t.set_index(CELL)
    mine = pd.read_pickle(f"{HERE}/cells_{arm}.pkl").reset_index().set_index(CELL)
    j = mine.join(t, how="outer", rsuffix="_theirs")
    d_med = (j["median"] - j.median_ratio.astype(float)).abs().max()
    d_dim = (j.nsd_ratio_mean - j.dimension_ratio.astype(float)).abs().max()
    d_bef = (j.median_before - j.median_ratio_before.astype(float)).abs().max()
    d_bound = (j.bound_all - j.reference_largest_self_ratio.astype(float)).abs().max()
    f_i = int((j.rule_i != (j.worse_rule_i == "True")).sum()); f_ii = int((j.rule_ii != (j.worse_rule_ii == "True")).sum())
    f_b = int((j.better != (j.better_than_seed_spread == "True")).sum())
    print(f"{arm}: cells joined {len(j)} (mine {len(mine)}, theirs {len(t)}); max |median diff| {d_med:.4f}; max |dets ratio diff| {d_dim:.4f};"
          f" max |before-rotation median diff| {d_bef:.4f}; max |bound diff| {d_bound:.4f}; flag disagreements rule (i) {f_i}, rule (ii) {f_ii}, better {f_b}")
    # robustness: before-rotation medians
    for fam in ["fe2s2_10o", "n2_10o"]:
        for R in (3, 5):
            s = mine.xs(fam, level="family").xs(R, level="R")
            print(f"    {fam} R={R}: after rotation: > 1.05 in {int(s.rule_i.sum())} of {len(s)}, GM {np.exp(np.log(s['median']).mean()):.3f};"
                  f" BEFORE rotation: > 1.05 in {int((s.median_before > 1.05).sum())} of {len(s)}, GM {np.exp(np.log(s.median_before).mean()):.3f};"
                  f" cells whose rule (i) verdict flips: {int(((s.median_before > 1.05) != s.rule_i).sum())}")
# rotation convergence flags
for arm in ["reference", "tractable__two_state_lowering_vs_own_csf", "tractable__fermi_level_distance", "uniform_shots_over_active_states"]:
    n = conv = 0; dEs = []
    for family, groups in GROUPS.items():
        for group in groups:
            for rep in (1, 2, 3):
                for f in glob.glob(f"{rep_dir(arm, family, group, rep)}/Results_*/Results_*/param_sweep_results*.jsonl"):
                    for line in open(f):
                        r = json.loads(line)
                        if r["config"].get("read_only") is True and r.get("status") == "success":
                            n += 1; conv += bool(r["rotation_info"].get("converged")); dEs.append(r["rotation_info"]["E_before"] - r["rotation_info"]["E_after"])
    print(f"{arm}: rotation converged in {conv} of {n} records (20 macro-iterations cap); median lowering by rotation {1e3*np.median(dEs):.4f} mHa, max {1e3*np.max(dEs):.3f} mHa")
