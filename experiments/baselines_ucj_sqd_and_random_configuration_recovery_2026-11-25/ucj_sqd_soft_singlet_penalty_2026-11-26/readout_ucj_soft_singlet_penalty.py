"""Penalized UCJ-SQD cells against the stored any-spin cells of the same seeds: ucj_soft_singlet_penalty_cells.csv and a summary."""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
TABLE = HERE.parent / "baseline_runs.csv"
STORED_BASELINE = {"a_times_b": "ucj_sqd", "pooled": "ucj_sqd_pooled_alpha_and_beta_strings"}


def penalized_cells() -> pd.DataFrame:
    frames = []
    for path in sorted(HERE.glob("sweep_root_*/*/replicate_*/Results_*_stretch/standard_sqd_results_*.csv")):
        replicate_dir = path.parent.parent
        frame = pd.read_csv(path)
        frame["arm"] = replicate_dir.parent.parent.name.removeprefix("sweep_root_")
        frame["system"] = replicate_dir.parent.name
        frame["replicate"] = int(replicate_dir.name.removeprefix("replicate_"))
        frames.append(frame)
    cells = pd.concat(frames, ignore_index=True)
    return cells[(cells["reps"] == 3) & cells["split_spins"]]


def main() -> None:
    stored = pd.read_csv(TABLE, dtype={"system": str})
    reference = (stored["energy"] - stored["error"]).groupby(stored["system"]).median()     # E_ref per system
    cells = penalized_cells()
    rows = []
    for cell in cells.itertuples():
        partner = stored[(stored["baseline"] == STORED_BASELINE[cell.arm]) & (stored["system"] == cell.system)
                         & (stored["replicate"] == cell.replicate) & (stored["shots"] == cell.shots)]
        any_spin = partner.iloc[0] if len(partner) else None
        rows.append(dict(
            system=cell.system, arm=cell.arm, replicate=cell.replicate, shots=cell.shots, status=cell.status,
            soft_singlet_penalty=cell.soft_singlet_penalty, dim=cell.SDs_final, energy=cell.E,
            error=None if pd.isna(cell.E) else cell.E - reference[cell.system], S2=cell.S2,
            seconds=cell.execution_time,
            any_spin_dim=None if any_spin is None else any_spin["dim"],
            any_spin_energy=None if any_spin is None else any_spin["energy"],
            any_spin_error=None if any_spin is None else any_spin["error"]))
    table = pd.DataFrame(rows).sort_values(["arm", "system", "shots", "replicate"])
    table.to_csv(HERE / "ucj_soft_singlet_penalty_cells.csv", index=False)

    solved = table[table["status"] == "success"]
    same_space = solved.dropna(subset=["any_spin_dim"])
    print(f"cells {len(table)}, solved {len(solved)}, failed {len(table) - len(solved)}; "
          f"same dimension as the stored partner: {(same_space['dim'] == same_space['any_spin_dim']).sum()} of {len(same_space)}; "
          f"penalized energy not below the any-spin one: {(same_space['energy'] >= same_space['any_spin_energy'] - 1e-9).sum()}")
    print(f"<S^2> of the penalized roots: median {solved['S2'].median():.2g}, max {solved['S2'].max():.3g}")
    summary = solved.groupby(["arm", "system", "shots"]).agg(
        seeds=("replicate", "size"), error_mHa=("error", lambda e: 1e3 * e.mean()),
        any_spin_error_mHa=("any_spin_error", lambda e: 1e3 * e.mean()), S2_max=("S2", "max"), dim=("dim", "median"))
    summary.to_csv(HERE / "ucj_soft_singlet_penalty_summary.csv")
    print(summary.round(3).to_string())


if __name__ == "__main__":
    main()
