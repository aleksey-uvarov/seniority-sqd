"""Headline comparisons of the 2026-10-22 extension (docs/handoff_2026-10-22_end_to_end_extension.md, "When it finishes"), read from
the sqdlab report CSVs of the two end-to-end studies: error against FCI after the final rotation (analytical, 20), one replicate, so a
ratio within 0.9-1.1 is not resolved. Prints the tables (no files: owner, 2026-10-22).

python experiments/end_to_end_extension_2026-10-22/headline_comparisons.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
STUDIES = {"fe2s2": REPO / "results/fe2s2/end_to_end/csv", "n2_14o": REPO / "results/n2_14o/window0-13_end_to_end/csv",
           "n2_10o": REPO / "results/n2/end_to_end/csv"}     # studies/n2_10o_end_to_end.toml (owner, 2026-10-22)
CHEMICAL_ACCURACY_MHA = 1.6


def arm_of(condition: str) -> tuple[str, str]:
    """(sector selection, angle reference) of an experiment, from its suffix."""
    suffix = condition.split("pprot-analytical_max20_")[-1]
    angles = "psi0" if "previous_round_psi0" in suffix else "fixed"
    for prefix, label in (("spin_admission_support_residual_norm_", "D_res > "), ("spin_admission_two_state_energy_lowering_", "D_2state > ")):
        if suffix.startswith(prefix):
            return label + suffix[len(prefix):].split("_angleref")[0], angles
    return {"spin_all_states_from_round1": "every state from round 1", "uniform_baseline_all_states": "uniform baseline",
            "uniform_baseline_spin_targeted_final_solve": "uniform baseline, spin-targeted final"}[suffix], "fixed"


def cells(system: str) -> pd.DataFrame:
    folder = STUDIES[system]
    frame = pd.read_csv(folder / "cells.csv")
    frame = frame[frame.pp_rot == "analytical_max20"].copy()
    frame[["selection", "angles_ref"]] = frame.condition.map(arm_of).apply(pd.Series)
    frame["rounds"] = frame.rounds.fillna(0).astype(int)
    frame["err_mHa"] = frame.geom_mean * 1e3
    runtimes = pd.read_csv(folder / "runtime_summary.csv")       # per cell and metric (t_sampling, t_processing, t_end_to_end, ...), s
    runtimes = runtimes[runtimes.pp_rot == "analytical_max20"].copy()
    runtimes["scorer"] = runtimes.method.where(runtimes.amp_access.astype(str) != "False", runtimes.method + "_noamp")
    runtimes["rounds"] = runtimes.rounds.fillna(0).astype(int)
    runtimes = runtimes.pivot_table(index=["condition", "system", "scorer", "rounds", "shots"], columns="metric", values="geom_mean")
    frame = frame.merge(runtimes.reset_index(), on=["condition", "system", "scorer", "rounds", "shots"], how="left")
    hci = pd.read_csv(folder / "hci.csv")
    hci = hci[hci.seed == "hf"].groupby(["system", "eps"]).agg(dim=("dim", "max"), err=("err", "min")).reset_index()
    def hci_error_at(row):
        points = hci[hci.system.astype(str) == str(row.system)].sort_values("dim")
        if points.empty or not np.isfinite(row.mean_dim):
            return np.nan
        return 1e3 * float(np.exp(np.interp(np.log(row.mean_dim), np.log(points.dim), np.log(points.err))))
    frame["hci_err_mHa_at_dim"] = frame.apply(hci_error_at, axis=1)
    return frame


def allocation(frame: pd.DataFrame) -> pd.DataFrame:
    """Inside each admission arm and angle reference: residual norm against exact PT and uniform_sectors, with the cost."""
    arms = frame[frame.scorer.isin(["en_noamp", "residual_norm_noamp", "uniform_sectors"])]
    index = ["system", "selection", "angles_ref", "rounds", "shots"]
    err = arms.pivot_table(index=index, columns="scorer", values="err_mHa")
    if "residual_norm_noamp" not in err:
        return pd.DataFrame()
    err = err.dropna(subset=["residual_norm_noamp"])
    t = arms.pivot_table(index=index, columns="scorer", values="t_end_to_end").reindex(err.index)
    t_sampling = arms.pivot_table(index=index, columns="scorer", values="t_sampling").reindex(err.index)     # the stage that scores
    out = pd.DataFrame({"exact_pt_mHa": err.en_noamp, "residual_norm_mHa": err.residual_norm_noamp,
                        "uniform_sectors_mHa": err.get("uniform_sectors"),
                        "residual_norm_over_exact_pt": err.residual_norm_noamp / err.en_noamp,
                        "residual_norm_over_uniform_sectors": err.residual_norm_noamp / err.get("uniform_sectors"),
                        "t_exact_pt_s": t.en_noamp, "t_residual_norm_s": t.residual_norm_noamp,
                        "cost_exact_pt_over_residual_norm": t.en_noamp / t.residual_norm_noamp,
                        "t_sampling_exact_pt_s": t_sampling.en_noamp, "t_sampling_residual_norm_s": t_sampling.residual_norm_noamp,
                        "sampling_cost_exact_pt_over_residual_norm": t_sampling.en_noamp / t_sampling.residual_norm_noamp})
    return out.reset_index()


def admission(frame: pd.DataFrame) -> pd.DataFrame:
    """Every D_res arm (exact PT) against every state from round 1 and HCI at the same dimension."""
    exact = frame[(frame.scorer == "en_noamp")]
    every = exact[exact.selection == "every state from round 1"].set_index(["system", "rounds", "shots"])[["err_mHa", "mean_dim"]]     # same R only
    uniform = frame[frame.selection == "uniform baseline, spin-targeted final"].set_index(["system", "shots"])["err_mHa"]
    dres = exact[exact.selection.str.startswith("D_res")].copy()
    dres = dres.join(every, on=["system", "rounds", "shots"], rsuffix="_every_state")
    dres = dres.join(uniform.rename("uniform_baseline_spin_targeted_mHa"), on=["system", "shots"])
    reference = dres[dres.selection == "D_res > 1e-6"].set_index(["system", "angles_ref", "rounds", "shots"])[["err_mHa", "mean_dim"]]
    dres = dres.join(reference, on=["system", "angles_ref", "rounds", "shots"], rsuffix="_dres_1e-6")
    dres["err_over_every_state"] = dres.err_mHa / dres.err_mHa_every_state
    dres["dim_over_every_state"] = dres.mean_dim / dres.mean_dim_every_state
    dres["err_over_dres_1e-6"] = dres.err_mHa / dres["err_mHa_dres_1e-6"]
    dres["dim_over_dres_1e-6"] = dres.mean_dim / dres["mean_dim_dres_1e-6"]
    dres["err_over_hci_at_dim"] = dres.err_mHa / dres.hci_err_mHa_at_dim
    columns = ["system", "selection", "angles_ref", "rounds", "shots", "err_mHa", "mean_dim", "err_over_dres_1e-6", "dim_over_dres_1e-6",
               "err_mHa_every_state", "mean_dim_every_state", "err_over_every_state", "dim_over_every_state", "hci_err_mHa_at_dim",
               "err_over_hci_at_dim", "uniform_baseline_spin_targeted_mHa"]
    return dres[columns].sort_values(["system", "angles_ref", "shots", "rounds", "selection"])


def angles_and_baseline(frame: pd.DataFrame) -> pd.DataFrame:
    """D_res > 1e-6: psi_0 against fixed angles per allocation, the uniform baseline (spin-targeted final), chemical accuracy."""
    dres = frame[(frame.selection == "D_res > 1e-6") & (frame.rounds == 3)]
    table = dres.pivot_table(index=["system", "scorer", "shots"], columns="angles_ref", values="err_mHa")
    table["psi0_over_fixed"] = table.psi0 / table.fixed
    uniform = frame[frame.selection == "uniform baseline, spin-targeted final"].set_index(["system", "shots"])["err_mHa"]
    table = table.join(uniform.rename("uniform_baseline_spin_targeted_mHa"), on=["system", "shots"])
    table["fixed_over_uniform"] = table.fixed / table.uniform_baseline_spin_targeted_mHa
    table["psi0_over_uniform"] = table.psi0 / table.uniform_baseline_spin_targeted_mHa
    table["chemical_accuracy_fixed"] = table.fixed < CHEMICAL_ACCURACY_MHA
    table["chemical_accuracy_psi0"] = table.psi0 < CHEMICAL_ACCURACY_MHA
    return table.reset_index()


def rounds(frame: pd.DataFrame) -> pd.DataFrame:
    """Every adaptive arm run at R = 3 and R = 5: the error and dimension at each, and their ratios."""
    adaptive = frame[frame.rounds.isin([3, 5])]
    index = ["system", "selection", "angles_ref", "scorer", "shots"]
    err = adaptive.pivot_table(index=index, columns="rounds", values="err_mHa")
    dim = adaptive.pivot_table(index=index, columns="rounds", values="mean_dim")
    if 5 not in err:
        return pd.DataFrame()
    both = err.dropna(subset=[3, 5]).index
    return pd.DataFrame({"err_R3_mHa": err.loc[both, 3], "err_R5_mHa": err.loc[both, 5], "err_R5_over_R3": err.loc[both, 5] / err.loc[both, 3],
                         "dim_R3": dim.loc[both, 3], "dim_R5": dim.loc[both, 5], "dim_R5_over_R3": dim.loc[both, 5] / dim.loc[both, 3],
                         "chemical_accuracy_R3": err.loc[both, 3] < CHEMICAL_ACCURACY_MHA,
                         "chemical_accuracy_R5": err.loc[both, 5] < CHEMICAL_ACCURACY_MHA}).reset_index()


def show(name: str, table: pd.DataFrame) -> None:
    if table.empty:
        return
    print(f"\n## {name}\n")
    print(table.to_string(index=False, float_format=lambda v: f"{v:.3g}"))


if __name__ == "__main__":
    pd.set_option("display.width", 250)
    for system in STUDIES:
        if not (STUDIES[system] / "cells.csv").exists():
            continue
        frame = cells(system)
        show(f"{system}_allocation", allocation(frame))
        show(f"{system}_admission", admission(frame))
        show(f"{system}_angles_and_baseline", angles_and_baseline(frame))
        show(f"{system}_rounds", rounds(frame))
