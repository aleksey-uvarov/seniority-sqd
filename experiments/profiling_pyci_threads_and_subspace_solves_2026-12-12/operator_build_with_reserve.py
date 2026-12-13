"""PyCI subspace operator built with its arrays reserved first (an empty operator, op.reserve(n), op.update(ham, wfn)),
against the usual build (pyci.sparse_op(ham, wfn)): footprint after the reserved build, then the usual build, then
data, indices, indptr and one matvec compared bit for bit. n is the stored-element count from a previous run of this bag.
No PyCI source change: reserve and update are PyCI's own Python methods.

usage: operator_build_with_reserve.py <round_psi0 .npz> <nelec> <round> <stored elements>
"""
import os
import re
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, "/Users/rodrigo/Desktop/my_repos/seniority-sqd")
import pyci  # noqa: E402

npz_path, nelec, round_number, n_elements = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
stored = np.load(npz_path)
psi0 = np.ascontiguousarray(stored[f"coefficients_round{round_number}"])
n_bag = len(psi0)
determinants = np.stack([stored["alpha_strings"][:n_bag], stored["beta_strings"][:n_bag]], axis=1)[:, :, None]


def footprint(step):
    summary = subprocess.run(["vmmap", "--summary", str(os.getpid())], capture_output=True, text=True).stdout
    now, peak = (re.search(rf"Physical footprint{p}:\s+(\S+)", summary) for p in ("", r" \(peak\)"))
    print(f"{step:<44s} footprint {now.group(1) if now else '?'} (peak {peak.group(1) if peak else '?'})", flush=True)


ham = pyci.hamiltonian(str(stored["fcidump"]))
wfn = pyci.fullci_wfn(ham.nbasis, nelec // 2, nelec - nelec // 2, determinants)
footprint(f"bag wave function ({n_bag})")
t = time.perf_counter()
reserved = pyci.sparse_op(ham, wfn, nrow=0, ncol=0)
reserved.reserve(n_elements)
reserved.update(ham, wfn)
seconds = time.perf_counter() - t
footprint(f"reserved build: {reserved.size} elements, {seconds:.1f} s")
t = time.perf_counter()
usual = pyci.sparse_op(ham, wfn)
footprint(f"usual build added: {time.perf_counter() - t:.1f} s")
same = (reserved.size == usual.size and reserved.shape == usual.shape and reserved.symmetric == usual.symmetric
        and all(np.array_equal(getattr(reserved, f)(), getattr(usual, f)()) for f in ("data", "indices", "indptr"))
        and np.array_equal(reserved.matvec(psi0), usual.matvec(psi0)))
print(f"reserved and usual operators bit-identical (data, indices, indptr, one matvec): {same}", flush=True)
