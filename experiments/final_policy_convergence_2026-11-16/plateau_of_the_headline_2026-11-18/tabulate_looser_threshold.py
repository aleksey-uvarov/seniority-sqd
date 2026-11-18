"""Part 2 of the plateau study: the looser-threshold runs beside the stored 1e-6 cells of the final study. Per threshold and
budget: error against FCI after and before the rotation (mHa), determinants and admitted sectors, per replicate.
<venv python> tabulate_looser_threshold.py > looser_threshold.md"""
import glob
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CODE = HERE.parents[2]
FCI = -116.51718030417177       # results/fe2s2/final_improved_supercharged_end_to_end/cache/fci (pyci-exact), the FFP CASSCF file
STORED = glob.glob(str(CODE / "experiments/Fe2S2_sweep_final_improved_supercharged_end_to_end_2026-11-18/*states_built_at_admission/fe2s2"))[0]
sources = {"1e-06 (final study)": STORED, "1e-07": str(HERE / "threshold_runs/threshold_1e-07"), "1e-08": str(HERE / "threshold_runs/threshold_1e-08")}

rows = []
for threshold, root in sources.items():
    for replicate in (1, 2, 3):
        results = f"{root}/replicate_{replicate}/en/Results_unknown_stretch"
        for name in glob.glob(f"{results}/Results_unknown_stretch/*_full_*.jsonl"):
            for line in open(name):
                record = json.loads(line)
                config = record["config"]
                if config.get("adaptive_n_rounds") != 5 or config["shots"] < 100000 or record.get("status") != "success":
                    continue
                summary = glob.glob(f"{results}/round_summary_*_shots{config['shots']}_*_rounds5_*")
                admitted = int(pd.read_csv(summary[0]).n_admitted.iloc[-1]) if len(summary) == 1 else None
                rotation = record["rotation_info"]
                rows.append(dict(threshold=threshold, shots=config["shots"], replicate=replicate, sectors=admitted,
                                 determinants=int(record["Total SDs (pre-split-spins)"]),
                                 error_before_mHa=1e3 * (rotation["E_before"] - FCI), error_after_mHa=1e3 * (rotation["E_after"] - FCI)))
table = pd.DataFrame(rows).drop_duplicates(["threshold", "shots", "replicate"]).sort_values(["threshold", "shots", "replicate"])
print("[2Fe-2S] (10e,10o), headline configuration (R = 5), replicates 1-3 in order. Errors against FCI in mHa.\n")
print("| admission threshold (Ha²) | shots | admitted sectors | determinants | error before the rotation | error after the rotation |")
print("|---|---|---|---|---|---|")
for (threshold, shots), cell in table.groupby(["threshold", "shots"], sort=False):
    join = lambda column, fmt: ", ".join(format(v, fmt) for v in cell[column])  # noqa: E731
    print(f"| {threshold} | {shots:.0e} | {join('sectors', 'd')} | {join('determinants', ',d')} | {join('error_before_mHa', '.4f')} | "
          f"{join('error_after_mHa', '.4f')} |")
