"""Scan HCI thresholds per system and seed; print converged size and error, to pick eps nearest SQuAD's final dimension."""
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "experiments"))
from fe2s2_hci_seed_comparison import fci_reference, grow_pyci_hci  # noqa: E402

HERE = Path(__file__).resolve().parent
EPS_GRID = (3e-3, 2e-3, 1.5e-3, 1e-3, 7e-4, 5e-4, 3e-4, 2e-4, 1.5e-4, 1e-4, 7e-5, 5e-5)
SEEDS = {"n2_1_10": ("hf",), "n2_2_50": ("hf",), "fe2s2": ("hf", "af")}

for system, seeds in SEEDS.items():
    squad = np.load(HERE / "squad_round_states" / f"{system}.npz", allow_pickle=True)
    fcidump = str(squad["fcidump"])
    e_fci = fci_reference(fcidump, (5, 5))
    print(f"{system}: SQuAD final {squad['bag_size'][-1]} dets, {1e3 * (squad['energy'][-1] - e_fci):.4f} mHa")
    for seed in seeds:
        for eps in EPS_GRID:
            start = time.time()
            trajectory = grow_pyci_hci(fcidump, (5, 5), eps, seed=seed)[0]
            print(f"  {seed} eps {eps:.1e}: {trajectory.num_dets.iloc[-1]:6d} dets, {len(trajectory) - 1:2d} iterations, "
                  f"{1e3 * (trajectory.energy.iloc[-1] - e_fci):9.4f} mHa ({time.time() - start:.1f} s)")
