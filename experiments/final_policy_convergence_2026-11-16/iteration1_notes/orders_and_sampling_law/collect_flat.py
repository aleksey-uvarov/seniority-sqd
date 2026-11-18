"""Raw post-processing records (method en) of the flat / |c|^2 headline arms and the pi/5 angle-cap-magnitude arms. Writes flat_raw.json."""
import glob, json, os, collections
from pathlib import Path
EXP = Path("/Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments")
H = Path(__file__).resolve().parent
HEAD = "spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates"
FLAT = "spin_admission_Dres_1e-6_psi0_angles_flat_draws_within_each_state"
ARMS = {
 ("n2_10o", "squared_quarter"): EXP / "N2_sweep_end_to_end_no_seniority_cap_2026-10-31" / f"n2_10o_end_to_end_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_{HEAD}",
 ("n2_10o", "flat_quarter"): EXP / "N2_sweep_end_to_end_no_seniority_cap_2026-10-31" / f"n2_10o_end_to_end_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_{FLAT}",
 ("fe2s2_10o", "squared_quarter"): EXP / "Fe2S2_sweep_end_to_end_2026-10-21" / f"fe2s2_10o_end_to_end_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_{HEAD}",
 ("fe2s2_10o", "flat_quarter"): EXP / "Fe2S2_sweep_end_to_end_2026-10-21" / f"fe2s2_10o_end_to_end_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_{FLAT}",
 ("n2_10o", "capmag"): EXP / "N2_sweep_angle_cap_magnitudes_2026-11-11" / f"n2_10o_angle_cap_magnitudes_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_{HEAD}",
 ("fe2s2_10o", "capmag"): EXP / "Fe2S2_sweep_angle_cap_magnitudes_2026-11-11" / f"fe2s2_10o_angle_cap_magnitudes_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_{HEAD}",
}
FCI = {("n2_10o","1.10"): -109.04823164388019, ("n2_10o","1.50"): -108.92301971830987, ("n2_10o","2.50"): -108.75703369194126,
       ("fe2s2_10o","fe2s2"): -116.51718030417177}
KEEP = ["shots","adaptive_n_rounds","seed","flat_sampling_within_each_state","en_csf_angle_cap_magnitude","en_csf_angle_cap","explicit_access_to_qsense_amplitudes",
        "split_spins","rotate_orbitals","rotation_max_macro","rotation_gradient_method","enforce_spin_symmetry","sector_admission_scorer","sector_admission_threshold",
        "en_csf_angle_reference","en_csf_angle_donor_source","adaptive_sampling_scorer","max_seniority","gradual_sector_growth","enrich_between_rounds","enrich_samples","per_state_seeding","pair_excitation_order"]
rows = []
for (family, arm), base in ARMS.items():
    assert base.exists(), base
    for run_dir in sorted(base.glob("*/replicate_*/en")):
        group, replicate = run_dir.parts[-3], int(run_dir.parts[-2].split("_")[1])
        geometry, _, gcap = group.partition("_anglecap-")
        for path in sorted(glob.glob(str(run_dir / "Results_*" / "Results_*" / "param_sweep_results*.jsonl"))):
            for line in open(path):
                r = json.loads(line); c = r["config"]
                if not c.get("read_only"): continue
                rot = r.get("rotation_info") or {}
                rows.append(dict(family=family, arm=arm, group_cap=gcap, geometry=geometry, replicate=replicate, status=r.get("status"),
                                 E_after=rot.get("E_after"), E_before=rot.get("E_before"), n_macro=rot.get("n_macro"), S2_after=rot.get("S2_after"),
                                 E_calc=r.get("calculated_ground_state_energy"), dim=r.get("Total SDs (pre-split-spins)"), E_FCI=FCI[(family, geometry)],
                                 file=os.path.basename(path), mtime=os.path.getmtime(path), **{k: c.get(k) for k in KEEP}))
json.dump(rows, open(H / "flat_raw.json", "w"))
print(len(rows), "records")
cnt = collections.Counter((r["family"], r["arm"], r["group_cap"], r["adaptive_n_rounds"], r["status"]) for r in rows)
for k, v in sorted(cnt.items(), key=str): print(k, v)
for k in KEEP[3:]:
    print(k, dict(collections.Counter((r["arm"], str(r[k])) for r in rows)))
