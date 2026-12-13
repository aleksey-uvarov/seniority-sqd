"""Builds and deletes the same PyCI subspace operator three times, reporting resident memory and footprint after each step:
retained-but-reusable memory stays flat across repeats, a leak grows. Then one build with op.reserve(final size) first,
which skips the 1.5x growth copies.

usage: operator_build_repeated.py <round_psi0 .npz> <nelec> <round>
"""
import os
import re
import subprocess
import sys

import numpy as np
import psutil

sys.path.insert(0, "/Users/rodrigo/Desktop/my_repos/seniority-sqd")
import pyci  # noqa: E402

npz_path, nelec, round_number = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
stored = np.load(npz_path)
n_bag = len(stored[f"coefficients_round{round_number}"])
determinants = np.stack([stored["alpha_strings"][:n_bag], stored["beta_strings"][:n_bag]], axis=1)[:, :, None]


def report(step):
    summary = subprocess.run(["vmmap", "--summary", str(os.getpid())], capture_output=True, text=True).stdout
    footprint = re.search(r"Physical footprint:\s+(\S+)", summary)
    peak = re.search(r"Physical footprint \(peak\):\s+(\S+)", summary)
    print(f"{step:<38s} resident {psutil.Process().memory_info().rss / 1e9:5.2f} GB | footprint "
          f"{footprint.group(1) if footprint else '?'} (peak {peak.group(1) if peak else '?'})", flush=True)


ham = pyci.hamiltonian(str(stored["fcidump"]))
wfn = pyci.fullci_wfn(ham.nbasis, nelec // 2, nelec - nelec // 2, determinants)
report(f"bag wave function ({n_bag})")
size = None
for repeat in range(3):
    op = pyci.sparse_op(ham, wfn)
    size = op.size
    report(f"build {repeat + 1}: {size * 16 / 1e9:.2f} GB at 16 B")
    del op
    report(f"deleted {repeat + 1}")
