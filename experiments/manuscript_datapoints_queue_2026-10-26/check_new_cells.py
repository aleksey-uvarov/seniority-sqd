"""After run_manuscript_datapoints_chain.sh (2026-10-26): every N2 (10e,10o) cell of the queue, from its post-processing records: status,
<S^2> of the final solve before and after the rotation, the rotation's macro-iterations and convergence flag, and duplicates (a cell
processed twice). Read only.

python experiments/manuscript_datapoints_queue_2026-10-26/check_new_cells.py
"""
import glob
import json
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ROOT = REPO / "experiments/N2_sweep_end_to_end_2026-10-22"
PREFIX = "n2_10o_end_to_end_HF_sen0-2-4-6_angles-en-csf_pprot-analytical_max20_"
ARMS = {"headline": ("spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates", "en"),
        "uniform baseline": ("uniform_baseline_spin_targeted_final_solve", "uniform"),
        "every state": ("spin_all_states_from_round1", "en")}

for arm, (suffix, method) in ARMS.items():
    records = defaultdict(list)
    for path in glob.glob(str(ROOT / (PREFIX + suffix) / "*" / "replicate_*" / method / "**" / "param_sweep_results_*full*.jsonl"),
                          recursive=True):
        geometry, replicate = Path(path).relative_to(ROOT / (PREFIX + suffix)).parts[:2]
        for line in open(path):
            record = json.loads(line)
            config = record.get("config", {})
            rounds = config.get("adaptive_n_rounds") if method != "uniform" else None
            if rounds not in (None, 3):
                continue
            records[(geometry, int(replicate.split("_")[1]), int(config["shots"]))].append(record)
    print(f"== {arm}: {len(records)} cells at R = 3 (geometry x replicate x shots)")
    flags, capped = [], []
    for key in sorted(records):
        recs = records[key]
        ok = [r for r in recs if r.get("status") == "success"]
        if len(ok) != 1:
            flags.append(f"{key}: {len(ok)} successful records of {len(recs)}")
            continue
        r = ok[0]
        rot, spin = r.get("rotation_info") or {}, r.get("spin_info") or {}
        s2 = [spin.get("S2"), rot.get("S2_before"), rot.get("S2_after")]
        if any(v is None or abs(float(v)) > 1e-3 for v in s2):
            flags.append(f"{key}: <S^2> {s2}")
        if not rot.get("converged"):      # the rotation is capped at 20 macro-iterations (pp_rot analytical_max20): counted, not flagged
            capped.append(key)
    counts = defaultdict(set)
    for g, rep, shots in records:
        counts[(g, shots)].add(rep)
    for (g, shots), reps in sorted(counts.items()):
        print(f"   {g} {shots:.0e}: replicates {sorted(reps)}")
    print(f"   rotation stopped at its 20 macro-iteration cap in {len(capped)} of {len(records)} cells (the analytical_max20 setting)")
    print("   flags:", "none" if not flags else "")
    for f in flags:
        print("   ", f)
