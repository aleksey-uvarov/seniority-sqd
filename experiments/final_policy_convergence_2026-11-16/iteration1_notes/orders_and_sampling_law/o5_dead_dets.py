"""How many determinants of the final state carry (numerically) zero coefficient: flat arm vs |c|^2 arm, N2 10o, decisive matched-SD cells."""
import glob, numpy as np
from pathlib import Path
EXP = Path("/Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments/N2_sweep_end_to_end_no_seniority_cap_2026-10-31")
ARM = {"flat": "n2_10o_end_to_end_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_admission_Dres_1e-6_psi0_angles_flat_draws_within_each_state",
       "squared": "n2_10o_end_to_end_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates"}
first = True
for g in ("1.10", "1.50", "2.50"):
    for law, shots in (("flat", 10000), ("flat", 10000000), ("squared", 10000000)):
        for f in sorted(glob.glob(str(EXP / ARM[law] / g / "replicate_1" / "en" / "Results_*" / "Results_*" / f"final_state_*_shots{shots}_*.npz"))):
            z = np.load(f, allow_pickle=True)
            if first: print("npz keys:", {k: (z[k].shape, z[k].dtype) for k in z.files}); first = False
            ck = [k for k in z.files if z[k].ndim == 1 and z[k].dtype.kind == "f" and z[k].size > 100]
            c = z[ck[0]]
            n = c.size; w = c ** 2 / np.sum(c ** 2)
            print(f"{g} {law:8s} shots {shots:>9d} {Path(f).name.split('scoreren_')[1][:8]}: {n} SDs; |c| < 1e-10: {int(np.sum(np.abs(c) < 1e-10))} ({100*np.mean(np.abs(c) < 1e-10):.1f} %); |c| < 1e-6: {int(np.sum(np.abs(c) < 1e-6))} ({100*np.mean(np.abs(c) < 1e-6):.1f} %); coefficient array '{ck[0]}'")
