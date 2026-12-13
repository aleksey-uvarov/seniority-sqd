"""Wall and CPU seconds of main.compute_pair_selection per sector, one sector per call, for random sectors of the given
seniorities (the cost a per-sector cache, bug ledger O-65, would save on a repeat run). Same call as
experiments/pair_selection_cache_o65_2026-12-10/check_selection_does_not_depend_on_the_batch.py; one JSON line appended.

usage: time_pair_selection_per_sector.py <results .jsonl> <label> <FCIDUMP> <orbene_source> <lowest_mo> <highest_mo>
       <seniorities, comma-separated> <sectors per seniority> <rng seed> <pair order>
"""
import json
import sys
import time

import numpy as np

sys.path.insert(0, "/Users/rodrigo/Desktop/my_repos/seniority-sqd")
import main  # noqa: E402
import open_shell_sectors  # noqa: E402

(results_path, label, fcidump, orbene_source, lowest, highest, seniorities, per_seniority, seed, order) = (
    sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), int(sys.argv[6]),
    [int(s) for s in sys.argv[7].split(",")], int(sys.argv[8]), int(sys.argv[9]), sys.argv[10])
_, Enuc, obt, tbt, orbene, nelec, obt_spatial = main.load_molecular_data(fcidump, orbene_source=orbene_source)
n_spatialmo = obt_spatial.shape[0]
excluded_mo = list(range(lowest)) + list(range(highest + 1, n_spatialmo))
rng = np.random.default_rng(seed)
window = list(range(lowest, highest + 1))
by_seniority = {}
for seniority in seniorities:
    masks = set()
    for _ in range(50 * per_seniority):
        if len(masks) >= per_seniority:
            break
        masks.add(int(sum(1 << int(p) for p in rng.choice(window, size=seniority, replace=False))))
    walls, cpus, pairs = [], [], []
    for mask in sorted(masks):
        csf, somo_dmo = open_shell_sectors.sector_csf(mask, n_spatialmo, nelec, lowest, highest)
        wall, cpu = time.perf_counter(), time.process_time()
        selection = main.compute_pair_selection([csf], [somo_dmo], lowest, highest, Enuc, obt, tbt, orbene, 0.0, 1,
                                                excluded_mo=excluded_mo, pair_amplitude_source="en-csf",
                                                ucsf_pair_excitation_order=order, fcidump_path=fcidump, nelec=nelec)
        walls.append(time.perf_counter() - wall)
        cpus.append(time.process_time() - cpu)
        pairs.append(len(selection["list_list_ia"][0]) if "list_list_ia" in selection else None)
    by_seniority[str(seniority)] = {"sectors": len(walls), "wall_s_mean": round(float(np.mean(walls)), 4),
                                    "wall_s_max": round(float(np.max(walls)), 4), "cpu_s_sum": round(float(np.sum(cpus)), 3),
                                    "selected_pairs_mean": (float(np.mean(pairs)) if None not in pairs else None)}
    print(seniority, by_seniority[str(seniority)], flush=True)
with open(results_path, "a") as out:
    out.write(json.dumps({"label": label, "what": "pair_selection", "fcidump": fcidump, "order": order,
                          "by_seniority": by_seniority, "ended": time.strftime("%Y-%m-%d %H:%M:%S")}) + "\n")
