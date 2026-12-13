"""Resident memory after each step and the running peak (ru_maxrss), to attribute a case's peak footprint: the subspace
operator build alone, then the S^2 matrix and one singlet solve; or the residual's bag wave function + add_hci, then one
block wave function and one block operator. With free memory (no compression) resident is close to the footprint.

usage: memory_by_step.py <round_psi0 .npz> <nelec> <round> operator|residual
"""
import gc
import resource
import sys

import numpy as np
import psutil

sys.path.insert(0, "/Users/rodrigo/Desktop/my_repos/seniority-sqd")
import pyci  # noqa: E402
import utils_sample_reallocation_optimized as usro  # noqa: E402

npz_path, nelec, round_number, what = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
stored = np.load(npz_path)
psi0 = np.ascontiguousarray(stored[f"coefficients_round{round_number}"])
n_bag = len(psi0)
determinants = np.stack([stored["alpha_strings"][:n_bag], stored["beta_strings"][:n_bag]], axis=1)[:, :, None]
n_up, n_dn = nelec // 2, nelec - nelec // 2
process = psutil.Process()


def report(step):
    gc.collect()
    print(f"{step:<45s} resident {process.memory_info().rss / 1e9:6.2f} GB | peak so far "
          f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9:6.2f} GB", flush=True)


ham = usro._pyci_hamiltonian(str(stored["fcidump"]))
wfn = pyci.fullci_wfn(ham.nbasis, n_up, n_dn, determinants)
report(f"bag wave function ({n_bag})")
if what == "operator":
    op = pyci.sparse_op(ham, wfn)
    report(f"operator built ({op.size} elements, {op.size * 16 / 1e9:.2f} GB at 16 B)")
    dets = wfn.to_det_array()
    s2 = usro.spin_squared_matrix(dets[:, 0, 0], dets[:, 1, 0], wfn.nbasis)
    report(f"S^2 matrix ({s2.nnz} elements)")
    usro.singlet_ground_state(op, wfn, ham.ecore, tol=1e-8, c0=None)
    report("one cold singlet solve")
else:
    pyci.add_hci(ham, wfn, psi0, eps=0.0)
    report(f"add_hci ({len(wfn)} determinants)")
    generated_all = wfn.to_det_array()
    del wfn
    report("det array, add_hci wave function freed")
    rows = usro.RESIDUAL_ROWS_PER_OPERATOR
    block = pyci.fullci_wfn(ham.nbasis, n_up, n_dn, np.concatenate([generated_all[:rows], generated_all[n_bag:]]))
    report("one block wave function")
    op = pyci.sparse_op(ham, block, nrow=rows, ncol=len(block), symmetric=False)
    report(f"one block operator ({op.size} elements)")
