"""Sector residual score from the determinants connected to the sampled subspace: the signed sum against the sum of squares.

For the exported psi_0 of every round of one stored 10-orbital run, and every determinant D outside the sampled subspace V:
    coherent    r_D = sum_{I in V} H_DI c_I,  G_s = sum_{D in sector s} r_D^2          (PI's specification, Eqs. 5-6)
    incoherent  sum_{D in sector s} sum_{I in V} (H_DI c_I)^2                          (the replacement the PI calls incorrect)
    largest     sum_{D in sector s} max_{I in V} (H_DI c_I)^2                          (the heat-bath CI quantity, per determinant)
and compares each with the admission score D_res the run recorded for the next round, and the labels it would admit at 1e-6 Ha^2.
Read-only on the run folder; prints markdown.

Usage: <venv python> coherent_vs_incoherent_residual.py <Results dir> <substring of the file names, e.g. shots10000000> <rounds tag>
"""
import csv
import glob
import os
import sys
import time

import numpy as np
import pyci
from scipy import sparse

THRESHOLD = 1e-6
results_dir, name_part, rounds_tag = sys.argv[1], sys.argv[2], sys.argv[3]


def one(pattern):
    found = [f for f in glob.glob(os.path.join(results_dir, pattern))
             if name_part + "_" in os.path.basename(f) and rounds_tag + "_" in os.path.basename(f)]
    assert len(found) == 1, (pattern, len(found))
    return found[0]


export = np.load(one("round_psi0_*.npz"), allow_pickle=False)
n = int(export["norb"])
alpha, beta = export["alpha_strings"].astype(np.int64), export["beta_strings"].astype(np.int64)
n_alpha = bin(int(alpha[0])).count("1")
ham = pyci.hamiltonian(str(export["fcidump"]))
strings = np.array([s for s in range(1 << n) if bin(s).count("1") == n_alpha], dtype=np.int64)
index_of = {int(s): i for i, s in enumerate(strings)}
occupied = [np.nonzero((s >> np.arange(n)) & 1)[0] for s in strings]
label_of = strings[:, None] ^ strings[None, :]                    # open-shell pattern of every (alpha, beta) determinant

label_of_uid = {}
with open(one("ucsf_states_*.csv")) as handle:
    for row in csv.DictReader(handle):
        orbitals = [int(x) for x in row["open_shell_orbitals"].split("-")] if row["open_shell_orbitals"] else []
        label_of_uid[row["uid"]] = sum(1 << p for p in orbitals)
history = {}
with open(one("round_history_*.csv")) as handle:
    for row in csv.DictReader(handle):
        history.setdefault(int(row["round"]), {})[row["uid"]] = row

print(f"run: `{results_dir.split('/experiments/')[-1]}`, {name_part}, {rounds_tag}\n")
print("| psi_0 of round | determinants in V | labels scored | coherent: largest relative difference from the recorded D_res "
      "| incoherent / coherent, median [min, max] | largest / coherent, median [min, max] "
      "| admitted at 1e-6: recorded ; coherent ; incoherent ; largest | incoherent: extra ; missed | largest: extra ; missed |")
print("|---|---|---|---|---|---|---|---|---|")
rounds = export["round"]
polynomial_pass = []
for k in range(len(rounds) - 1):
    r, size = int(rounds[k]), int(export["bag_size"][k])
    c = np.asarray(export[f"coefficients_round{r}"], dtype=float)
    ia = np.array([index_of[int(s)] for s in alpha[:size]])
    ib = np.array([index_of[int(s)] for s in beta[:size]])
    inside = np.zeros((len(strings), len(strings)), dtype=bool)
    inside[ia, ib] = True
    out_a, out_b = np.nonzero(~inside)
    wfn = pyci.fullci_wfn(n, n_alpha, n_alpha)
    for a, b in list(zip(ia, ib)) + list(zip(out_a, out_b)):       # rows: V; columns: V, then every determinant outside it
        wfn.add_occs(np.array([occupied[a], occupied[b]], dtype=pyci.c_long))
    op = pyci.sparse_op(ham, wfn, nrow=size, ncol=len(wfn), symmetric=False)
    H = sparse.csr_matrix((op.data(), op.indices(), op.indptr()), shape=op.shape)[:, size:]      # H_ID, D outside V
    terms = H.multiply(c[:, None]).tocsc()                         # H_DI c_I, one column per outside determinant D
    coherent = np.asarray(terms.sum(axis=0)).ravel() ** 2          # (sum_I H_DI c_I)^2
    incoherent = np.asarray(terms.power(2).sum(axis=0)).ravel()    # sum_I (H_DI c_I)^2
    largest = np.asarray(abs(terms).max(axis=0).todense()).ravel() ** 2
    labels, inverse = np.unique(label_of[out_a, out_b], return_inverse=True)
    by_label = {name: dict(zip(labels.tolist(), np.bincount(inverse, weights=values).tolist()))
                for name, values in (("coherent", coherent), ("incoherent", incoherent), ("largest", largest))}

    # the same signed sum with no list of the space: the destinations are generated from V (pyci.add_hci at eps = 0 adds
    # every determinant with a nonzero H_DI c_I), then one sparse operator V x (V + generated) applied to c
    start = time.perf_counter()
    small = pyci.fullci_wfn(n, n_alpha, n_alpha)
    for a, b in zip(ia, ib):
        small.add_occs(np.array([occupied[a], occupied[b]], dtype=pyci.c_long))
    pyci.add_hci(ham, small, np.ascontiguousarray(c), eps=0.0)
    generated = small.to_det_array()[size:]
    op_small = pyci.sparse_op(ham, small, nrow=size, ncol=len(small), symmetric=False)
    H_small = sparse.csr_matrix((op_small.data(), op_small.indices(), op_small.indptr()), shape=op_small.shape)[:, size:]
    r_generated = H_small.T @ c
    labels_g, inverse_g = np.unique((generated[:, 0, 0] ^ generated[:, 1, 0]).astype(np.int64), return_inverse=True)
    by_label["generated"] = dict(zip(labels_g.tolist(), np.bincount(inverse_g, weights=r_generated ** 2).tolist()))
    seconds = time.perf_counter() - start

    recorded = {u: float(row["admission_support_residual_norm"]) for u, row in history.get(r + 1, {}).items()
                if row["admission_support_residual_norm"] not in ("", "None")}
    scored = [u for u, v in recorded.items() if v > 1e-12]
    relative = max(abs(by_label["coherent"].get(label_of_uid[u], 0.0) - recorded[u]) / recorded[u] for u in scored)
    relative_generated = max(abs(by_label["generated"].get(label_of_uid[u], 0.0) - recorded[u]) / recorded[u] for u in scored)
    polynomial_pass.append(f"| {r} | {size} | {len(generated)} | {H_small.nnz} | {len(labels_g)} | {relative_generated:.1e} | "
                           f"{len({u for u in recorded if by_label['generated'].get(label_of_uid[u], 0.0) > THRESHOLD})} | "
                           f"{len([u for u, v in recorded.items() if v > THRESHOLD])} | {seconds:.2f} |")
    ratios = {name: np.array([by_label[name].get(label_of_uid[u], 0.0) / recorded[u] for u in scored])
              for name in ("incoherent", "largest")}
    admitted = {"recorded": {u for u, v in recorded.items() if v > THRESHOLD}}
    for name in ("coherent", "incoherent", "largest"):
        admitted[name] = {u for u in recorded if by_label[name].get(label_of_uid[u], 0.0) > THRESHOLD}
    spread = {name: f"{np.median(v):.2f} [{v.min():.2f}, {v.max():.2f}]" for name, v in ratios.items()}
    print(f"| {r} | {size} | {len(recorded)} | {relative:.1e} | {spread['incoherent']} | {spread['largest']} | "
          f"{len(admitted['recorded'])} ; {len(admitted['coherent'])} ; {len(admitted['incoherent'])} ; {len(admitted['largest'])} | "
          f"{len(admitted['incoherent'] - admitted['recorded'])} ; {len(admitted['recorded'] - admitted['incoherent'])} | "
          f"{len(admitted['largest'] - admitted['recorded'])} ; {len(admitted['recorded'] - admitted['largest'])} |")
    del op, H, terms, wfn, op_small, H_small, small

print("\nThe signed sum from destinations generated out of V (no list of the space, no list of a label):\n")
print("| psi_0 of round | determinants in V | determinants generated | nonzero H_DI | labels touched "
      "| largest relative difference from the recorded D_res | admitted at 1e-6 | recorded | seconds |")
print("|---|---|---|---|---|---|---|---|---|")
print("\n".join(polynomial_pass))
