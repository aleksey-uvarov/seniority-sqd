import glob, sys, os, json
import numpy as np, csv
base = "/Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments/but_why_2026-10-29/followup_2026-10-30/n2_10o_no_seniority_cap/n2_10o_no_seniority_cap_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates"
d = base + "/2.50/replicate_1/en/Results_2.50A_stretch"
for pat in ["round_psi0_*rounds5*.npz"]:
    for f in glob.glob(d + "/" + pat):
        z = np.load(f, allow_pickle=True)
        print("NPZ", os.path.basename(f)[:40])
        for k in z.files:
            a = z[k]
            print("  ", k, a.dtype, a.shape, (a if a.size <= 6 else a.ravel()[:4]))
for pat in ["round_history_*rounds5*.csv", "round_summary_*rounds5*.csv", "scorer_diagnostics_*rounds5*.csv", "ucsf_states_*rounds5*.csv"]:
    for f in glob.glob(d + "/" + pat):
        with open(f) as fh:
            lines = fh.readlines()
        print("CSV", pat, len(lines))
        for l in lines[:4]:
            print("   ", l.rstrip()[:600])
for f in glob.glob(d + "/param_sweep_results*.jsonl"):
    for line in open(f):
        r = json.loads(line)
        print("JSONL keys", list(r.keys())[:60])
        cfg = r.get("config", {})
        print({k: cfg[k] for k in cfg if any(t in k for t in ["round", "admission", "enforce", "export", "scorer", "seed", "shots", "senior", "thresh", "amplitude", "flat", "enrich", "spin"])})
        print("seed", r.get("seed"), "Total SDs", r.get("Total SDs (pre-split-spins)"), "rot", {k: v for k, v in r.get("rotation_info", {}).items() if k in ("E_after", "E_before")})
