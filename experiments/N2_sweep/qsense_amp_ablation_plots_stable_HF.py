#!/usr/bin/env python3
"""
N2 qsense-amplitude-access ablation plots for the STABLE-HF Hamiltonians.

Runs qsense_amp_ablation_plots.py unchanged, with its module-level settings
pointed at:
  - hamiltonians/.../minimal_example_no_cheating_orbenes_ensure_local_HF_stability/
    (make_fcidump_and_ccsd.py --no_cheating --stabilize: every RHF reference
    internally stable), for the FCI reference energies;
  - experiments/N2_sweep/stable_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample-only/
    (run_n2_stable_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_{sample_only_local,pp}.sh);
  - the sen0 reference condition only. MP2 is omitted: its sweep ran on the
    original (saddle-point) Hamiltonians, a different system at 1.50/2.50 A.

Note: at 2.50 A every pp result is a SEPTET (the determinant subspace's
lowest root; see the spin analysis of 2026-09-24), so that panel's error is
the septet's distance to the singlet FCI, not a sampling floor.
"""
import sys
from pathlib import Path

import qsense_amp_ablation_plots as base

REPO_ROOT = base.REPO_ROOT
HAM_DIR = REPO_ROOT / ("hamiltonians/N2_at_different_stretch_distances/10o/"
                       "minimal_example_no_cheating_orbenes_ensure_local_HF_stability")
base.GEOMETRIES = {
    geom: {**info, "fcidump": HAM_DIR / info["fcidump"].name}
    for geom, info in base.GEOMETRIES.items()
}
base.REF_CONDITIONS = {
    "sen0": {
        "sweep_dir": "stable_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample-only",
        "title_tag": "sen-0 ref, stable HF",
    },
}
base.FIGURE_DIR = REPO_ROOT / "experiments/Figures_N2_stable_HF_sen0_ref_qsense_amp_ablation_no_MP2"
base.FIGURE_DIR.mkdir(parents=True, exist_ok=True)


if __name__ == "__main__":
    for info in base.GEOMETRIES.values():
        if not Path(info["fcidump"]).exists():
            sys.exit(f"missing FCIDUMP: {info['fcidump']}")

    print("Solving exact FCI reference energies per geometry...")
    fci_energies = {geom: base.load_and_solve_fci(str(info["fcidump"]), base.OCCS)[0]
                    for geom, info in base.GEOMETRIES.items()}

    energy_dfs, round_history_dfs = {}, {}
    for ref_cond in base.REF_CONDITIONS:
        energy_dfs[ref_cond] = base.load_energy_df(ref_cond)
        base.plot_bandit_energy_error(energy_dfs[ref_cond], fci_energies, ref_cond)
        base.plot_bandit_energy_error_vs_dim(energy_dfs[ref_cond], fci_energies, ref_cond)
        if base.EXPORT_RAW_DATAFRAME:
            base.export_raw_dataframe(energy_dfs[ref_cond], ref_cond)
        round_history_dfs[ref_cond] = base.load_round_history_df(ref_cond)
        base.plot_bandit_zero_scoring(round_history_dfs[ref_cond], ref_cond)
        base.plot_bandit_zero_new_dets(round_history_dfs[ref_cond], ref_cond)

    base.plot_energy_error(energy_dfs, fci_energies)
    base.plot_energy_error_vs_dim(energy_dfs, fci_energies)
    base.plot_zero_scoring(round_history_dfs)
    base.plot_zero_new_dets(round_history_dfs)
