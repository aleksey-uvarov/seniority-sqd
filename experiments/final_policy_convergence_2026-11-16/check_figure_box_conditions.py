"""What the records of the final study say about each condition the figures' box states (owner, 2026-11-18: "double check that all
the conditions that are in the current box are in fact correct"). For every experiment folder of a sweep root: the values of the
configuration keys behind the box, over every post-processed record, and the replicates per cell. Reads only.

<venv python> check_figure_box_conditions.py <sweep root> [<sweep root> ...]
"""
import collections
import glob
import json
import sys
from pathlib import Path

KEYS = ["input_molecule", "lowest_mo_csf", "highest_mo_csf", "lowest_mo_ucsf", "highest_mo_ucsf", "max_seniority", "initial_sectors",
        "pair_amplitude_source", "en_csf_angle_cap_magnitude", "en_csf_angle_reference", "en_csf_angle_donor_source",
        "ucsf_pair_excitation_order", "fermi_level_distance_in_any_frame", "enforce_spin_symmetry", "enrich_samples",
        "enrich_between_rounds", "adaptive_sampling", "adaptive_sampling_scorer", "explicit_access_to_qsense_amplitudes",
        "adaptive_n_rounds", "sector_admission_scorer", "sector_admission_threshold", "gradual_sector_growth", "sector_step",
        "flat_sampling_within_each_state", "rotate_orbitals", "rotation_gradient_method", "rotation_max_macro", "per_state_seeding",
        "theta_ref_seniority", "csf_span_weight_threshold", "split_spins", "shots"]

for root in sys.argv[1:]:
    for experiment in sorted(p for p in Path(root).iterdir() if p.is_dir() and p.name != "ucsf_cache"):
        files = [f for f in glob.glob(str(experiment / "**" / "*_full_*.jsonl"), recursive=True)]
        values = collections.defaultdict(collections.Counter)
        cells = collections.defaultdict(set)
        missing = collections.Counter()
        for name in files:
            relative = Path(name).relative_to(experiment).parts
            group, replicate, method = relative[0], relative[1], relative[2]
            for line in open(name):
                record = json.loads(line)
                config = record["config"]
                rounds = config.get("adaptive_n_rounds")
                cells[(method, group, config["shots"], rounds)].add(replicate)
                for key in KEYS:
                    if key in config:
                        value = config[key]
                        values[(method, key)][Path(value).name if key == "input_molecule" else json.dumps(value)] += 1
                    else:
                        missing[(method, key)] += 1
                values[(method, "seeds of replicates")][f"{replicate}: {config.get('seed')}"] += 1
                values[(method, "record: status")][record.get("status")] += 1
                values[(method, "record: rotation macro-iterations")][str((record.get("rotation_info") or {}).get("n_macro"))] += 1
                values[(method, "record: <S^2> of the final state")][str((record.get("spin_info") or {}).get("S2"))] += 1
        print(f"\n=== {experiment.name}")
        for method in sorted({m for m, _ in values}):
            print(f"  -- method folder {method}")
            for (m, key), counter in values.items():
                if m == method:
                    print(f"     {key}: " + ", ".join(f"{v} (x{n})" for v, n in sorted(counter.items(), key=lambda kv: str(kv[0]))))
            absent = sorted(key for (m, key) in missing if m == method)
            print(f"     keys not in the records: {absent}")
            per_cell = collections.Counter((rounds, len(reps)) for (m, _, _, rounds), reps in cells.items() if m == method)
            print("     cells by (rounds, replicates): " + ", ".join(f"R = {r}: {n} replicates x{c} cells" for (r, n), c in sorted(per_cell.items(), key=str)))
