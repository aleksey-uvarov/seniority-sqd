"""Replays a stored run's end-of-round solves through one make_pyci_diagonalizer chain (singlet, the run's tolerances): bags of
rounds 1..R in order. Arm "reserved" is today's code; arm "growth_copies" puts back the build before 2026-12-12
(pyci.sparse_op and op.update without reserved room). Per round: seconds, energy and psi_0 against the stored run, footprint.
One JSON line appended.

usage: replay_the_diagonalizer_over_stored_rounds.py <results .jsonl> <label> <round_psi0 .npz> <nelec> <last round>
       reserved|growth_copies
"""
import json
import os
import re
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, "/Users/rodrigo/Desktop/my_repos/seniority-sqd")
import pyci  # noqa: E402
import utils_sample_reallocation_optimized as usro  # noqa: E402

results_path, label, npz_path, nelec, last_round, arm = (sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]),
                                                         int(sys.argv[5]), sys.argv[6])
stored = np.load(npz_path)
norb, fcidump = int(stored["norb"]), str(stored["fcidump"])
n_last = len(stored[f"coefficients_round{last_round}"])
if arm == "growth_copies":
    usro.new_pyci_operator_without_growth_copies = lambda ham, wfn: pyci.sparse_op(ham, wfn)
    usro.extend_pyci_operator_without_growth_copies = lambda op, ham, wfn: op.update(ham, wfn)
elif arm == "reserved_up_front":
    # diagnostic: room for the last round's bag reserved once, so no round reallocates the arrays
    def _new_with_room_for_the_last_bag(ham, wfn):
        op = pyci.sparse_op(ham, wfn, nrow=0, ncol=0)
        reached = usro.determinants_reached_by_single_and_double_excitations(ham.nbasis, wfn.nocc_up, wfn.nocc_dn)
        op.reserve(n_last * min(n_last, reached + 1) + 1)
        op.update(ham, wfn)
        return op
    usro.new_pyci_operator_without_growth_copies = _new_with_room_for_the_last_bag
    usro.extend_pyci_operator_without_growth_copies = lambda op, ham, wfn: op.update(ham, wfn)
elif arm != "reserved":
    raise SystemExit(f"arm must be reserved, reserved_up_front or growth_copies, got {arm}")
alpha = stored["alpha_strings"][:n_last].astype(np.uint64)
beta = stored["beta_strings"][:n_last].astype(np.uint64)
bits = np.arange(norb, dtype=np.uint64)
occupations = np.empty((n_last, 2 * norb), dtype=int)
occupations[:, 0::2] = (alpha[:, None] >> bits) & np.uint64(1)
occupations[:, 1::2] = (beta[:, None] >> bits) & np.uint64(1)
# the diagonalizer reads sd[0][0] (occupations) and sd[1][0] (a unique key)
sds = [[[occupations[i]], [int(alpha[i]) | (int(beta[i]) << norb)], np.array([1.0])] for i in range(n_last)]


def footprint_gb() -> tuple:
    """(now, peak) physical footprint from vmmap, converted from its binary units to GB."""
    summary = subprocess.run(["vmmap", "--summary", str(os.getpid())], capture_output=True, text=True).stdout
    scale = {"K": 2 ** 10, "M": 2 ** 20, "G": 2 ** 30}
    values = []
    for pattern in (r"Physical footprint:\s+([\d.]+)([KMG])", r"Physical footprint \(peak\):\s+([\d.]+)([KMG])"):
        found = re.search(pattern, summary)
        values.append(round(float(found.group(1)) * scale[found.group(2)] / 1e9, 2) if found else None)
    return tuple(values)


diagonalize = usro.make_pyci_diagonalizer(fcidump, nelec, total_spin=0)
rounds = []
for round_number in range(1, last_round + 1):
    stored_psi0 = stored[f"coefficients_round{round_number}"]
    n_bag = len(stored_psi0)
    start = time.perf_counter()
    energy, psi0 = diagonalize(sds[:n_bag], tol=float(stored["eigensolver_tol"][round_number - 1]))
    seconds = time.perf_counter() - start
    now, peak = footprint_gb()
    entry = {"round": round_number, "bag": n_bag, "seconds": round(seconds, 2),
             "energy_minus_stored_ha": energy - float(stored["energy"][round_number - 1]),
             "psi0_bit_identical": bool(np.array_equal(psi0, stored_psi0)),
             "psi0_max_abs_difference": float(np.max(np.abs(psi0 - stored_psi0))),
             "footprint_gb": now, "footprint_peak_gb": peak}
    print(json.dumps(entry), flush=True)
    rounds.append(entry)
with open(results_path, "a") as out:
    out.write(json.dumps({"label": label, "what": "diagonalizer_replay", "arm": arm, "npz": npz_path, "rounds": rounds,
                          "ended": time.strftime("%Y-%m-%d %H:%M:%S")}) + "\n")
