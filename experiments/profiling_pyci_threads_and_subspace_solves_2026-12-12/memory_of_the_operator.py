"""Resident memory of a PyCI subspace operator: after the build, after op.squeeze() (shrinks the arrays to their size), and
after del op; and the footprint (vmmap) at each step. Diagnostic for the 3-4x gap between the stored elements (16 B each)
and the measured footprint.

usage: memory_of_the_operator.py <round_psi0 .npz> <nelec> <round>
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
    print(f"{step:<40s} resident {psutil.Process().memory_info().rss / 1e9:5.2f} GB | footprint "
          f"{footprint.group(1) if footprint else '?'}", flush=True)


ham = pyci.hamiltonian(str(stored["fcidump"]))
wfn = pyci.fullci_wfn(ham.nbasis, nelec // 2, nelec - nelec // 2, determinants)
report(f"bag wave function ({n_bag})")
op = pyci.sparse_op(ham, wfn)
report(f"built: {op.size} elements = {op.size * 16 / 1e9:.2f} GB at 16 B")
op.squeeze()
report("after op.squeeze()")
del op
report("after del op")
