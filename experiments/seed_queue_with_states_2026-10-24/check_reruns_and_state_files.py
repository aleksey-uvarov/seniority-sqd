"""After run_seed_queue_with_states_chain.sh: (1) does the replicate-1 rerun with the export reproduce the record of the study's own sweep
root (final energy, rotation energies, spin), cell by cell; (2) which cells of the night have their state files, and their sizes.

python experiments/seed_queue_with_states_2026-10-24/check_reruns_and_state_files.py
"""
import glob
import json
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
PSI0 = ("n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20_"
        "spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates")
ORIGINAL = REPO / "experiments/N2_14o_sweep_end_to_end_2026-10-21" / PSI0
RERUN = REPO / "experiments/N2_14o_sweep_end_to_end_psi0_export_reruns_2026-10-24" / PSI0


def pp_records(root):
    """(geometry, seed, shots, rounds) -> successful post-processing record (the newest, if a cell was processed twice)"""
    out = {}
    for path in sorted(glob.glob(str(root / "*" / "replicate_*" / "en" / "**" / "param_sweep_results_*full*.jsonl"), recursive=True)):
        geometry = Path(path).relative_to(root).parts[0]
        for line in open(path):
            record = json.loads(line)
            config = record.get("config", {})
            if record.get("status") == "success":
                out[(geometry, config["seed"], config["shots"], config["adaptive_n_rounds"])] = record
    return out


original, rerun = pp_records(ORIGINAL), pp_records(RERUN)
print("(1) replicate-1 rerun with the export against the record (Ha; identical = every digit the record keeps)")
for key in sorted(rerun):
    old, new = original.get(key), rerun[key]
    if old is None:
        print(f"  {key}: no record to compare with")
        continue
    same = (old["calculated_ground_state_energy"] == new["calculated_ground_state_energy"]
            and all(old["rotation_info"][k] == new["rotation_info"][k] for k in ("E_before", "E_after", "n_macro")))
    print(f"  {key[0]} R={key[3]} shots={key[2]:.0e}: {'identical' if same else 'DIFFERENT'}  E_after record "
          f"{old['rotation_info']['E_after']} rerun {new['rotation_info']['E_after']}  "
          f"(before rotation {old['calculated_ground_state_energy']!r} / {new['calculated_ground_state_energy']!r})")

print("\n(2) state files written 2026-10-24 or later (MB)")
since = 1792814400      # 2026-10-24 00:00 local (EDT)
for root in sorted(glob.glob(str(REPO / "experiments" / "*_sweep_end_to_end_*"))):
    files = [p for p in glob.glob(f"{root}/**/*.npz", recursive=True)
             if os.path.basename(p).startswith(("round_psi0_", "final_state_")) and os.path.getmtime(p) >= since]
    for kind in ("round_psi0_", "final_state_"):
        sizes = [os.path.getsize(p) / 1e6 for p in files if os.path.basename(p).startswith(kind)]
        if sizes:
            print(f"  {Path(root).name}: {len(sizes)} {kind.rstrip('_')} files, {sum(sizes):.1f} MB in all, largest {max(sizes):.2f} MB")
