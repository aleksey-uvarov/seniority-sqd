"""Verifier's own loader: reads raw param_sweep_results*.jsonl post-processing records. Read-only on the repo."""
import glob
import json
import os
import sys

import pandas as pd

MAIN = "/Users/rodrigo/Desktop/my_repos/seniority-sqd"
ARMS = f"{MAIN}/experiments/final_policy_convergence_2026-11-16/iteration1_runs"
HERE = os.path.dirname(os.path.abspath(__file__))
REF_N2 = (f"{MAIN}/experiments/N2_sweep_angle_cap_magnitudes_2026-11-11/"
          "n2_10o_angle_cap_magnitudes_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_admission_"
          "support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates")
REF_FE = (f"{MAIN}/experiments/Fe2S2_sweep_angle_cap_magnitudes_2026-11-11/"
          "fe2s2_10o_angle_cap_magnitudes_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_admission_"
          "support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates")
REF45 = f"{MAIN}/experiments/cheap_pair_excitation_orders_2026-11-15/end_to_end"
FCI_HA = {("n2_10o", "1.10"): -109.04823164388019, ("n2_10o", "1.50"): -108.92301971830987,
          ("n2_10o", "2.50"): -108.75703369194126, ("fe2s2_10o", "fe2s2"): -116.51718030417177}
GROUPS = {"n2_10o": ["1.10", "1.50", "2.50"], "fe2s2_10o": ["fe2s2"]}


def run_dir(source, family, group, rep, method="en"):
    if source == "reference":
        base = REF_N2 if family == "n2_10o" else REF_FE
        return f"{base}/{group}_anglecap-fifth_pi/replicate_{rep}/{method}"
    if source == "reference45":
        return f"{REF45}/{family}__fifth_pi__global_energy_lowering/{group}/replicate_{rep}/{method}"
    return f"{ARMS}/end_to_end/{source}/{family}/{group}/replicate_{rep}/{method}"


def records(source, family, group, rep):
    d = run_dir(source, family, group, rep)
    files = sorted(glob.glob(f"{d}/Results_*/Results_*/param_sweep_results*.jsonl"))
    out = []
    for f in files:
        for i, line in enumerate(open(f)):
            line = line.strip()
            if not line:
                continue
            r = json.loads(line)
            c = r["config"]
            ri = r.get("rotation_info") or {}
            out.append(dict(
                source=source, family=family, group=group, rep=rep, file=os.path.basename(f), line=i,
                status=r.get("status"), read_only=c.get("read_only"), shots=int(c["shots"]),
                R=int(c["adaptive_n_rounds"]), seed=c.get("seed"),
                E_after=ri.get("E_after"), E_before=ri.get("E_before"),
                n_dets=r.get("Total SDs (pre-split-spins)"), n_macro=ri.get("n_macro"), converged=ri.get("converged"),
                S2_before=ri.get("S2_before"), S2_after=ri.get("S2_after"),
                angle_ref=c.get("en_csf_angle_reference"), donor=c.get("en_csf_angle_donor_source"),
                cap_mag=c.get("en_csf_angle_cap_magnitude"), cap=c.get("en_csf_angle_cap"),
                thr=c.get("sector_admission_threshold"), adm=c.get("sector_admission_scorer"),
                spin=c.get("enforce_spin_symmetry"), pss=c.get("per_state_seeding"),
                flat=c.get("flat_sampling_within_each_state"), scorer=c.get("adaptive_sampling_scorer"),
                amp=c.get("explicit_access_to_qsense_amplitudes"), src=c.get("pair_amplitude_source"),
                order=c.get("ucsf_pair_excitation_order"), init=c.get("initial_sectors"), step=c.get("sector_step"),
                growth=c.get("gradual_sector_growth"), rot=c.get("rotation_gradient_method"),
                rotmax=c.get("rotation_max_macro"), tol=c.get("eigensolver_tol"), tref=c.get("theta_ref_seniority"),
                expl=c.get("exploration"), adapt=c.get("adaptation"), enrich=c.get("enrich_between_rounds"),
                exec_time=r.get("execution_time"), theta_tiers=json.dumps(r.get("theta_tiers")),
                theta_tiers_rebuilt=json.dumps(r.get("theta_tiers_rebuilt")),
                config_keys=",".join(sorted(c.keys())),
            ))
    return out


def load_all():
    rows = []
    for family, groups in GROUPS.items():
        for group in groups:
            for src, reps in [("reference", [1, 2, 3]), ("reference45", [4, 5]), ("reference_rerun", [1]),
                              ("admitted_only_rebuild", [1, 2, 3]), ("fixed_reference", [1, 2, 3])]:
                for rep in reps:
                    got = records(src, family, group, rep)
                    if not got:
                        print(f"MISSING: {src} {family} {group} rep {rep}", file=sys.stderr)
                    rows += got
    df = pd.DataFrame(rows)
    df["E_FCI"] = [FCI_HA[(f, g)] for f, g in zip(df.family, df.group)]
    df["err_after_mHa"] = 1e3 * (df.E_after - df.E_FCI)
    df["err_before_mHa"] = 1e3 * (df.E_before - df.E_FCI)
    return df


if __name__ == "__main__":
    df = load_all()
    df.to_pickle(f"{HERE}/all_records.pkl")
    print("records:", len(df))
    print(df.groupby(["source", "family"]).size())
    print("status:", df.status.value_counts().to_dict(), "read_only:", df.read_only.value_counts(dropna=False).to_dict())
    key = ["source", "family", "group", "rep", "shots", "R"]
    dup = df[df.duplicated(key, keep=False)]
    print("duplicate (source,family,group,rep,shots,R) rows:", len(dup))
    if len(dup):
        print(dup[key + ["file", "E_after", "n_dets"]].to_string())
    print("null E_after:", df.E_after.isna().sum(), " null n_dets:", df.n_dets.isna().sum())
    print(df.groupby(["source", "family", "R"]).size().unstack())
    # seeds per replicate
    print(df.groupby(["family", "group", "rep"]).seed.agg(lambda s: sorted(set(s))).to_string())
    # config uniformity per source
    cols = ["angle_ref", "donor", "cap_mag", "cap", "thr", "adm", "spin", "pss", "flat", "scorer", "amp", "src", "order",
            "init", "step", "growth", "rot", "rotmax", "tol", "tref", "expl", "adapt", "enrich"]
    print(df.groupby(["source", "family"])[cols].agg(lambda s: "|".join(sorted(set(map(str, s))))).T.to_string())
