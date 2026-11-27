"""Read-out of the UCJ-SQD replays under the soft singlet penalty: per stored experiment and system, the cells, the largest <S^2>, and
the penalized energy minus the stored any-spin energy of the same cell (same seed, so the same samples). Run from the repository root."""
import glob
from pathlib import Path

import pandas as pd

from replay_ucj_experiments_with_the_soft_singlet_penalty import EXPERIMENTS, REPO, penalized

KEYS = ["system", "replicate", "shots", "reps", "seed", "split_spins"]


def cells(folder: Path) -> pd.DataFrame:
    frames = []
    for path in glob.glob(str(folder / "**" / "standard_sqd_results_*.csv"), recursive=True):
        if "_archive" in Path(path).relative_to(folder).parts:      # the sweep's archived earlier calls
            continue
        frame = pd.read_csv(path)
        frame["system"] = Path(path).relative_to(folder).parts[0]      # the experiment's system folder
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


if __name__ == "__main__":
    rows = []
    for name in EXPERIMENTS:
        stored, replay = cells(REPO / name), cells(penalized(REPO / name))
        both = replay.merge(stored, on=KEYS, suffixes=("", "_any_spin"))
        for (system, split), g in both.groupby(["system", "split_spins"]):
            shift = (g.E - g.E_any_spin) * 1e3
            rows.append(dict(experiment=Path(name).name[:60], system=system, split_spins=split, cells=len(g),
                             unpaired=int(((replay.system == system) & (replay.split_spins == split)).sum() - len(g)),
                             not_success=int((g.status != "success").sum()), same_dimension=bool((g.SDs_final == g.SDs_final_any_spin).all()),
                             S2_max=g.S2.max(), S2_any_spin_max=g["S2_any_spin"].max() if "S2_any_spin" in g else float("nan"), dE_min_mHa=shift.min(), dE_max_mHa=shift.max()))
    pd.set_option("display.width", 250)
    print(pd.DataFrame(rows).to_string(index=False, float_format=lambda x: f"{x:.4g}"))
