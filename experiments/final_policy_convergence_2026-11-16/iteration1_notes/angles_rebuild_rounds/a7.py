import sys, glob, csv, json, os, re
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import *
ROOT = EXP + "/N2_14o_sweep_psi0_angles_spin_targeted/"
pre = "n2_14o_window0-13_psi0_angles_spin_targeted_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20_spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_capped_donors_"
ARMS = {"cand": ROOT + pre + "round_candidates", "adm": ROOT + pre + "round_admitted_candidates"}
def rs(arm, g, m, s):
    fs = glob.glob(f"{ARMS[arm]}/{g}/replicate_1/{m}/*/round_summary_*_shots{s}_uniform_*.csv")
    assert len(fs) == 1, (arm, g, m, s, len(fs))
    return list(csv.DictReader(open(fs[0]))), fs[0]
def final(arm, g, m, s):
    out = []
    for p in glob.glob(f"{ARMS[arm]}/{g}/replicate_1/{m}/*/*/param_sweep_results_*_full_*.jsonl"):
        for line in open(p):
            if line.strip():
                r = json.loads(line)
                if r["config"]["shots"] == s: out.append(r)
    assert len(out) == 1, (arm, g, m, s, len(out))
    return out[0]
print("cell | n_admitted per round cand | adm | identical? | n_candidates r2,r3 | rebuilt r2,r3 cand vs adm | capped r2,r3 cand vs adm | E0(r3) adm - cand (microHa) | E0 r2 diff (microHa) | cum dets r3 cand/adm | rebuild s (r2+r3) cand vs adm")
tot_same = 0; diffs = []; rows_final = []; cfgdiffs = set()
for g in ("1.10", "1.50", "2.50"):
    for m in ("en", "uniform_sectors"):
        for s in (100000, 1000000, 10000000):
            a, _ = rs("cand", g, m, s); b, _ = rs("adm", g, m, s)
            na = [int(r["n_admitted"]) for r in a]; nb = [int(r["n_admitted"]) for r in b]
            same = na == nb and [r["n_active"] for r in a] == [r["n_active"] for r in b]
            tot_same += same
            dE3 = (float(b[-1]["E0"]) - float(a[-1]["E0"])) * 1e6
            dE2 = (float(b[1]["E0"]) - float(a[1]["E0"])) * 1e6
            diffs.append((g, m, s, dE3))
            def col(rows, c): return [rows[i][c] for i in (1, 2)]
            secs = lambda rows: sum(float(rows[i]["rebuild_seconds_total"] or 0) for i in (1, 2))
            print(f"{g} {m} {s:.0e} | {na} | {nb} | {same} | {col(a,'n_candidates')} | {col(a,'rebuild_rebuilt')} vs {col(b,'rebuild_rebuilt')} | {col(a,'rebuild_capped')} vs {col(b,'rebuild_capped')} | {dE3:+.2f} | {dE2:+.2f} | {a[-1]['cumulative_unique_dets']}/{b[-1]['cumulative_unique_dets']} | {secs(a):.0f} vs {secs(b):.0f} (cache {col(a,'rebuild_cache')} vs {col(b,'rebuild_cache')})")
            fa, fb = final("cand", g, m, s), final("adm", g, m, s)
            for k in set(fa["config"]) | set(fb["config"]):
                if fa["config"].get(k, "<absent>") != fb["config"].get(k, "<absent>") and k not in ("read_from",): cfgdiffs.add((k, str(fa["config"].get(k, "<absent>"))[-60:], str(fb["config"].get(k, "<absent>"))[-60:]))
            rows_final.append((g, m, s, fa, fb))
print("identical n_admitted in", tot_same, "of 18 cells")
big = [d for d in diffs if abs(d[3]) > 1.1]
print("max |dE0 r3| over cells with |d| <= 1.1 microHa:", max(abs(d[3]) for d in diffs if abs(d[3]) <= 1.1), " n small:", sum(abs(d[3]) <= 1.1 for d in diffs), "; big:", big)
print("## FINAL energies (jsonl): E_before / E_after in Ha; adm - cand in microHa; determinants; seeds")
for g, m, s, fa, fb in rows_final:
    ra, rb = fa["rotation_info"], fb["rotation_info"]
    print(f"{g} {m} {s:.0e} | seed {fa['config']['seed']}/{fb['config']['seed']} | E_before cand {ra['E_before']:.9f} adm {rb['E_before']:.9f} d={1e6*(rb['E_before']-ra['E_before']):+.2f} | E_after cand {ra['E_after']:.9f} adm {rb['E_after']:.9f} d={1e6*(rb['E_after']-ra['E_after']):+.2f} microHa | dets {fa['Total SDs (pre-split-spins)']}/{fb['Total SDs (pre-split-spins)']} | n_macro {ra['n_macro']}/{rb['n_macro']} conv {ra['converged']}/{rb['converged']} | S2_after {ra.get('S2_after')}/{rb.get('S2_after')}")
print("config differences (besides read_from):")
for x in sorted(cfgdiffs): print("  ", x)
c = rows_final[0][3]["config"]
print("cand config angle keys:", {k: c.get(k) for k in ("en_csf_angle_reference", "en_csf_angle_donor_source", "en_csf_angle_cap", "en_csf_angle_cap_magnitude", "adaptive_n_rounds", "enforce_spin_symmetry", "sector_admission_scorer", "sector_admission_threshold", "max_seniority", "initial_sectors", "sector_step", "explicit_access_to_qsense_amplitudes", "adaptive_sampling_scorer", "per_state_seeding")})
for arm in ARMS:
    recs = [json.loads(l) for l in open(ARMS[arm] + "/sweep_manifest.jsonl") if l.strip()]
    print(arm, "manifest commits:", sorted(set((r.get("git_commit", "")[:8], r.get("dirty"), str(r.get("start"))[:13]) for r in recs)))
