"""Bit-identity check of the 2026-10-21 end-to-end N2 14o runs against the legacy spin-targeted runs (2026-10-20).

With seed {0} at N2 14o, round 1 has no angle the 2026-10-20 cap rule changes (docs/unsolved/2026-10-18_psi0_referenced_angles.md
section 3, step 5), so a new D_res arm must reproduce its legacy arm bit for bit: same seeds, replicate 1, 1e5-1e7. For every
(geometry, method, shots) post-processing record present in both experiment directories, compares the final energy before and
after the rotation exactly. Prints one line per pair.

usage (repo root): python experiments/end_to_end_analysis_2026-10-21/compare_final_energies_with_legacy_runs.py NEW_DIR LEGACY_DIR
exit: 0 every pair identical, 1 a pair differs, 2 no pair found.
"""
import json
import sys
from pathlib import Path


def final_energies_by_cell(experiment_dir: Path) -> dict:
    """(geometry, method, shots) -> (energy before the rotation, energy after it), from the post-processing records."""
    energies = {}
    for path in sorted(experiment_dir.glob("*/replicate_1/*/Results_*/Results_*/param_sweep_results_*_full_*.jsonl")):
        geometry, method = path.relative_to(experiment_dir).parts[0], path.relative_to(experiment_dir).parts[2]
        for line in path.read_text().splitlines():
            record = json.loads(line)
            if record.get("status") not in (None, "success", "ok") or record.get("calculated_ground_state_energy") is None:
                continue
            rotation = record.get("rotation_info") or {}
            energies[(geometry, method, int(record["config"]["shots"]))] = (record["calculated_ground_state_energy"],
                                                                             rotation.get("E_after"))
    return energies


def main(new_dir: str, legacy_dir: str) -> int:
    new, legacy = final_energies_by_cell(Path(new_dir)), final_energies_by_cell(Path(legacy_dir))
    common = sorted(set(new) & set(legacy))
    if not common:
        print(f"no common cells: new {sorted(new)}, legacy {sorted(legacy)}")
        return 2
    differ = 0
    for cell in common:
        same = new[cell] == legacy[cell]
        differ += not same
        print(f"{'identical' if same else 'DIFFERENT'} {cell}: new {new[cell]} legacy {legacy[cell]}")
    print(f"{len(common) - differ} of {len(common)} cells identical; only in new: {sorted(set(new) - set(legacy))}")
    return 1 if differ else 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:3]))
