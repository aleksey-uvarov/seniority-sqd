"""Read-only loader of post-processing ("full") jsonl records. Raw records only."""
import json, os, re, glob, math
MAIN = "/Users/rodrigo/Desktop/my_repos/seniority-sqd"
EXP = MAIN + "/experiments"
SUF_PSI0 = "_spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates"
SUF_FIX = "_spin_admission_support_residual_norm_1e-6_angleref_fixed_reference"
FE_CAP = EXP + "/Fe2S2_sweep_angle_cap_magnitudes_2026-11-11/fe2s2_10o_angle_cap_magnitudes_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20" + SUF_PSI0
N2_CAP = EXP + "/N2_sweep_angle_cap_magnitudes_2026-11-11/n2_10o_angle_cap_magnitudes_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20" + SUF_PSI0
FE_E2E = EXP + "/Fe2S2_sweep_end_to_end_2026-10-21/fe2s2_10o_end_to_end_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20"
N2_E2E = EXP + "/N2_sweep_end_to_end_no_seniority_cap_2026-10-31/n2_10o_end_to_end_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20"
EREF = {"fe2s2": -116.51718030417176, "1.10": -109.0482316438802, "1.50": -108.92301971830987, "2.50": -108.75703369194126}

def load_tree(root, method="en"):
    """Return list of dict rows for every record of every 'full' jsonl under root/<group>/replicate_k/<method>/."""
    rows = []
    for p in sorted(glob.glob(root + "/*/replicate_*/" + method + "/*/*/param_sweep_results_*_full_*.jsonl")):
        rel = os.path.relpath(p, root).split(os.sep)
        group, rep = rel[0], int(rel[1].split("_")[1])
        stamp = re.search(r"_(\d{10})\.jsonl$", p).group(1)
        for i, line in enumerate(open(p), 1):
            if not line.strip():
                continue
            r = json.loads(line)
            c = r["config"]
            ri = r.get("rotation_info") or {}
            dim = r.get("Total SDs (pre-split-spins)")
            rows.append(dict(path=p, line=i, group=group, rep=rep, stamp=stamp, cfg=c,
                             shots=c["shots"], R=c.get("adaptive_n_rounds"), seed=c.get("seed"),
                             E_after=ri.get("E_after"), E_before=ri.get("E_before"),
                             n_macro=ri.get("n_macro"), conv=ri.get("converged"),
                             S2_after=ri.get("S2_after"), S2_before=ri.get("S2_before"),
                             dim=int(dim) if dim not in (None, "", "N/A") else None,
                             status=r.get("status"), E_calc=r.get("calculated_ground_state_energy"),
                             mtime=os.path.getmtime(p)))
    return rows

def geo_of(group):
    return group.split("_")[0] if group[0].isdigit() else "fe2s2"

def cap_of(row):
    return row["cfg"].get("en_csf_angle_cap_magnitude", "<absent>")

def err_mHa(row, which="E_after"):
    return (row[which] - EREF[geo_of(row["group"])]) * 1e3

def gmean(xs):
    xs = list(xs)
    return math.exp(sum(math.log(x) for x in xs) / len(xs))

def median(xs):
    s = sorted(xs); n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])
