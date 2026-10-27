import re
import sys

import numpy as np
import pandas as pd

pd.set_option("display.width", 250)
pd.set_option("display.max_rows", 500)
df = pd.read_csv(sys.argv[1], low_memory=False)
exps = sys.argv[2].split(",")
d = df[df.exp.isin(exps)].copy()
d["sys"] = d.fcidump.str.extract(r"^(n2_\d_\d\d_ccpvdz_\d+o|fe2s2_10e10o)")[0].str.replace("_ccpvdz_", " ")
d["rep"] = d.rel.str.extract(r"replicate_(\d+)")[0]
d["arm_s"] = (d.arm.str.replace(r".*pprot-analytical_max20_", "", regex=True)
              .str.replace("spin_admission_support_residual_norm_", "Dres")
              .str.replace("spin_admission_two_state_energy_lowering_", "D2s")
              .str.replace("_angleref_previous_round_psi0_donors_round_candidates", "_psi0")
              .str.replace("_angleref_fixed_reference", "_fixed")
              .str.replace("uniform_baseline_spin_targeted_final_solve", "uniform_spin")
              .str.replace("uniform_baseline_all_states", "uniform_nospin")
              .str.replace("spin_all_states_from_round1", "allstates"))
d["scorer"] = d.scorer.fillna("-")
d["rounds"] = d.rounds.fillna(0).astype(int)
d["date"] = d.run_tag.astype(str).str[:8]
if len(sys.argv) > 3:
    d = d[d.date.isin(sys.argv[3].split(","))]
key = ["sys", "arm_s", "scorer", "rounds", "shots"]
s = d[d.kind == "sample"].copy()
s["t_samp"] = s["t:adaptive_sampling"].fillna(s.get("t:sampling"))
s["t_other_s"] = s["t:total"] - s["t_samp"]
p = d[d.kind == "pp"].copy()
p["t_rot"] = p.exec_time - p["t:total"]
S = s.groupby(key).agg(n_s=("t_samp", "size"), t_samp=("t_samp", "median"), t_samp_max=("t_samp", "max"),
                       t_other_s=("t_other_s", "median"), D_samp=("dim_final", "median"), n_rdiag=("n_round_diag", "median"),
                       dates_s=("date", lambda x: ",".join(sorted(set(x)))))
P = p.groupby(key).agg(n_p=("exec_time", "size"), t_read=("t:read_sds_from_file", "median"),
                       t_enr=("t:read_only_enrichment", "median"), t_diag=("t:diagonalization", "median"),
                       t_diag_max=("t:diagonalization", "max"),
                       t_spin=("t:spin_expectation", "median"), t_rot=("t_rot", "median"),
                       D=("dim_final", "median"), mm=("rot_n_macro", "median"))
M = S.join(P, how="outer").reset_index()
M["t_pp"] = M[["t_read", "t_enr", "t_diag", "t_spin", "t_rot"]].sum(axis=1)
M["t_all"] = M.t_samp + M.t_pp
M["f_samp"] = (M.t_samp / M.t_all).round(2)
M["f_diag"] = (M.t_diag / M.t_all).round(2)
M["f_rot"] = (M.t_rot / M.t_all).round(2)
cols = ["sys", "arm_s", "scorer", "rounds", "shots", "n_s", "n_p", "t_samp", "t_diag", "t_rot", "t_enr", "t_spin", "t_all",
        "f_samp", "f_diag", "f_rot", "D_samp", "D", "mm", "dates_s"]
for c in ["t_samp", "t_diag", "t_rot", "t_enr", "t_spin", "t_all"]:
    M[c] = M[c].round(1)
print(M[cols].to_string(index=False))
M.to_csv(sys.argv[1].replace(".csv", "_agg.csv"), index=False)
