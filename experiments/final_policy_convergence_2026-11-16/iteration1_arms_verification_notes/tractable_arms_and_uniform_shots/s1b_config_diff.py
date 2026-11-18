"""Config differences between each arm's post-processing records and the stored reference (all records)."""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from collections import Counter
from load import load_all
df = load_all(with_config=True)
ignore = {"cache_dir", "input_molecule", "seed", "shots", "adaptive_n_rounds", "read_only", "nparal", "read_from"}
for fam in ["n2_10o", "fe2s2_10o"]:
    ref = df[(df.arm == "reference") & (df.family == fam) & (df.rep == 1)].iloc[0].config
    print(f"\n## {fam}: reference rep 1 keys of interest:",
          {k: ref.get(k, "<absent>") for k in ["ucsf_pair_excitation_order", "fermi_level_distance_in_any_frame",
           "en_csf_angle_donor_source", "en_csf_angle_reference", "adaptive_sampling_scorer", "enforce_spin_symmetry",
           "en_csf_angle_cap_magnitude", "en_csf_angle_cap", "sector_admission_threshold", "sector_admission_scorer",
           "per_state_seeding", "flat_sampling_within_each_state", "rotation_gradient_method", "rotation_max_macro",
           "explicit_access_to_qsense_amplitudes", "gradual_sector_growth", "initial_sectors"]})
    for label, sub in [(a, df[(df.arm == a) & (df.family == fam)]) for a in df.arm.unique() if a != "reference"] + \
            [("reference reps 2-3", df[(df.arm == "reference") & (df.family == fam) & df.rep.isin([2, 3])]),
             ("reference reps 4-5", df[(df.arm == "reference") & (df.family == fam) & (df.rep >= 4)])]:
        cnt = Counter()
        for _, row in sub.iterrows():
            c = row.config
            for k in set(c) | set(ref):
                if k in ignore:
                    continue
                if c.get(k, "<absent>") != ref.get(k, "<absent>"):
                    cnt[(k, str(ref.get(k, "<absent>")), str(c.get(k, "<absent>")))] += 1
        print(f"  {label} ({len(sub)} records):")
        for k, n in sorted(cnt.items()):
            print(f"      {k[0]}: reference={k[1]} -> arm={k[2]}  in {n} records")
