"""Is room reserved and never written free at the size of the connectivity bound? An empty PyCI operator reserves
rows x (determinants one single or double excitation reaches + 1) elements, then is filled with op.update; footprint after
each step. A second empty operator reserves the bound of a 1,456,060-determinant bag (round 4 of the (22e,16o) run).

usage: reserve_far_beyond_the_operator.py <round_psi0 .npz> <nelec> <round>
"""
import os
import re
import subprocess
import sys
import time
from math import comb

import numpy as np

sys.path.insert(0, "/Users/rodrigo/Desktop/my_repos/seniority-sqd")
import pyci  # noqa: E402

npz_path, nelec, round_number = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
stored = np.load(npz_path)
n_bag = len(stored[f"coefficients_round{round_number}"])
determinants = np.stack([stored["alpha_strings"][:n_bag], stored["beta_strings"][:n_bag]], axis=1)[:, :, None]


def footprint(step):
    summary = subprocess.run(["vmmap", "--summary", str(os.getpid())], capture_output=True, text=True).stdout
    now, peak = (re.search(rf"Physical footprint{p}:\s+(\S+)", summary) for p in ("", r" \(peak\)"))
    print(f"{step:<70s} footprint {now.group(1) if now else '?'} (peak {peak.group(1) if peak else '?'})", flush=True)


ham = pyci.hamiltonian(str(stored["fcidump"]))
n_up, n_dn = nelec // 2, nelec - nelec // 2
wfn = pyci.fullci_wfn(ham.nbasis, n_up, n_dn, determinants)
virtual_up, virtual_dn = ham.nbasis - n_up, ham.nbasis - n_dn
reached = (n_up * virtual_up + n_dn * virtual_dn + comb(n_up, 2) * comb(virtual_up, 2)
           + comb(n_dn, 2) * comb(virtual_dn, 2) + n_up * virtual_up * n_dn * virtual_dn)
footprint(f"bag wave function ({n_bag}); one determinant reaches {reached}")
bound = n_bag * (reached + 1) + 1
t = time.perf_counter()
op = pyci.sparse_op(ham, wfn, nrow=0, ncol=0)
op.reserve(bound)
footprint(f"reserved {bound} elements ({bound * 16 / 1e9:.1f} GB), {time.perf_counter() - t:.2f} s")
t = time.perf_counter()
op.update(ham, wfn)
footprint(f"filled: {op.size} elements ({op.size * 16 / 1e9:.2f} GB), {time.perf_counter() - t:.1f} s")
round4 = 1_456_060 * (reached + 1) + 1
t = time.perf_counter()
empty = pyci.sparse_op(ham, wfn, nrow=0, ncol=0)
empty.reserve(round4)
footprint(f"second operator reserved {round4} elements ({round4 * 16 / 1e9:.0f} GB), {time.perf_counter() - t:.2f} s")
