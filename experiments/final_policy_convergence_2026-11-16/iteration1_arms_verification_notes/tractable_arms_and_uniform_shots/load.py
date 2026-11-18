"""Own loader for the verifier: reads raw param_sweep_results*.jsonl post-processing records."""
import glob
import json
import os

import pandas as pd

MAIN = "/Users/rodrigo/Desktop/my_repos/seniority-sqd"
ARMS = f"{MAIN}/experiments/final_policy_convergence_2026-11-16/iteration1_runs"
REF_N2 = (f"{MAIN}/experiments/N2_sweep_angle_cap_magnitudes_2026-11-11/"
          "n2_10o_angle_cap_magnitudes_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_admission_"
          "support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates")
REF_FE = (f"{MAIN}/experiments/Fe2S2_sweep_angle_cap_magnitudes_2026-11-11/"
          "fe2s2_10o_angle_cap_magnitudes_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_admission_"
          "support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates")
REF45 = f"{MAIN}/experiments/cheap_pair_excitation_orders_2026-11-15/end_to_end"

# copied by hand from CHEAP/experiments/analyze_cheap_pair_excitation_orders_end_to_end.py (constant FCI_HA)
FCI_HA = {
    ("n2_10o", "1.10"): -109.04823164388019, ("n2_10o", "1.50"): -108.92301971830987,
    ("n2_10o", "2.50"): -108.75703369194126, ("fe2s2_10o", "fe2s2"): -116.51718030417177,
}
GROUPS = {"n2_10o": ["1.10", "1.50", "2.50"], "fe2s2_10o": ["fe2s2"]}
ARM_NAMES = ["tractable__two_state_lowering_vs_own_csf", "tractable__fermi_level_distance",
             "uniform_shots_over_active_states", "admitted_only_rebuild", "fixed_reference", "reference_rerun"]


def method_dir(arm):
    return "uniform_sectors" if arm == "uniform_shots_over_active_states" else "en"


def rep_dir(arm, family, group, rep):
    """Directory that holds Results_*/ for one (arm, family, group, replicate)."""
    if arm == "reference":
        if rep in (1, 2, 3):
            root = REF_N2 if family == "n2_10o" else REF_FE
            return f"{root}/{group}_anglecap-fifth_pi/replicate_{rep}/en"
        return f"{REF45}/{family}__fifth_pi__global_energy_lowering/{group}/replicate_{rep}/en"
    return f"{ARMS}/end_to_end/{arm}/{family}/{group}/replicate_{rep}/{method_dir(arm)}"


def read_records(arm, family, group, rep):
    d = rep_dir(arm, family, group, rep)
    files = sorted(glob.glob(f"{d}/Results_*/Results_*/param_sweep_results*.jsonl"))
    rows = []
    for f in files:
        with open(f) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                r = json.loads(line)
                c = r.get("config", {})
                if c.get("read_only") is not True or r.get("status") != "success":
                    continue
                ri = r.get("rotation_info") or {}
                rows.append(dict(
                    arm=arm, family=family, group=group, rep=rep, shots=int(c["shots"]),
                    R=int(c["adaptive_n_rounds"]), seed=c.get("seed"),
                    E_after=ri.get("E_after"), E_before=ri.get("E_before"),
                    nsd=int(r.get("Total SDs (pre-split-spins)")),
                    file=os.path.relpath(f, MAIN), config=c,
                ))
    return rows


def load_all(arms=None, with_config=False):
    arms = arms or (["reference"] + ARM_NAMES)
    rows = []
    for arm in arms:
        for family, groups in GROUPS.items():
            for group in groups:
                reps = (1, 2, 3, 4, 5) if arm == "reference" else (1, 2, 3)
                for rep in reps:
                    if not os.path.isdir(rep_dir(arm, family, group, rep)):
                        continue
                    rows += read_records(arm, family, group, rep)
    df = pd.DataFrame(rows)
    df["E_FCI"] = [FCI_HA[(f, g)] for f, g in zip(df.family, df.group)]
    df["err_after_mHa"] = 1e3 * (df.E_after - df.E_FCI)
    df["err_before_mHa"] = 1e3 * (df.E_before - df.E_FCI)
    if not with_config:
        df = df.drop(columns=["config"])
    return df
