"""Profiles one stored round of a run (round_psi0 .npz) in one process; nothing in the repository is changed.

residual: residual_outside_bag's stages (bag wave function, add_hci, block wave functions, PyCI operator builds, product) at
          the given PyCI thread count, each with wall and CPU seconds (CPU / wall = cores used), and a digest of r_D per
          determinant, sorted by determinant, so thread counts that change only the generated order give the same digest.
solve:    the round's subspace operator as the run's diagonalizer builds it (pyci.sparse_op on the bag), its stored elements,
          matvecs at 1 and N PyCI threads alternated (outputs compared bit for bit), then singlet solves:
          - as the run: start = previous round's psi_0 padded with zeros, plus the fixed random vector at weight
            SINGLET_SOLVE_START_PERTURBATION; its energy and psi_0 are compared with the stored round;
          - the same start without the random vector (diagnostic: what the perturbation costs in matvecs);
          - cold (random start only).
          Each with its matvec count, time in matvecs, wall and CPU.
One JSON line per call is appended to the results file.

usage: profile_one_bag.py <results .jsonl> <label> <round_psi0 .npz> <nelec> <round> residual <PyCI threads>
       profile_one_bag.py <results .jsonl> <label> <round_psi0 .npz> <nelec> <round> solve <PyCI threads compared with 1>
"""
import hashlib
import json
import resource
import sys
import time

import numpy as np

sys.path.insert(0, "/Users/rodrigo/Desktop/my_repos/seniority-sqd")
import pyci  # noqa: E402
import utils_sample_reallocation_optimized as usro  # noqa: E402
from scipy.sparse import _sparsetools  # noqa: E402

results_path, label, npz_path, nelec, round_number, what, threads = (sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]),
                                                                     int(sys.argv[5]), sys.argv[6], int(sys.argv[7]))
stored = np.load(npz_path)
fcidump, norb = str(stored["fcidump"]), int(stored["norb"])
psi0 = np.ascontiguousarray(stored[f"coefficients_round{round_number}"])
n_bag = len(psi0)
determinants = np.stack([stored["alpha_strings"][:n_bag], stored["beta_strings"][:n_bag]], axis=1)[:, :, None]
n_up, n_dn = nelec // 2, nelec - nelec // 2
record = {"label": label, "what": what, "threads": threads, "npz": npz_path, "round": round_number, "bag": n_bag,
          "fcidump": fcidump, "pyci_version": pyci.__version__, "started": time.strftime("%Y-%m-%d %H:%M:%S")}


class Stopwatch:
    """Wall and CPU (all threads of this process) seconds summed over the timed spans."""

    def __init__(self):
        self.wall = self.cpu = 0.0

    def __enter__(self):
        self._wall, self._cpu = time.perf_counter(), time.process_time()
        return self

    def __exit__(self, *exc):
        self.wall += time.perf_counter() - self._wall
        self.cpu += time.process_time() - self._cpu

    def as_dict(self):
        return {"wall_s": round(self.wall, 3), "cpu_s": round(self.cpu, 3),
                "cores_used": round(self.cpu / self.wall, 2) if self.wall > 0 else None}


def write(fields):
    record.update(fields)
    record["max_rss_gb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9, 2)
    record["ended"] = time.strftime("%Y-%m-%d %H:%M:%S")
    with open(results_path, "a") as out:
        out.write(json.dumps(record) + "\n")
    print(json.dumps(record, indent=1), flush=True)


def profile_residual():
    pyci.set_num_threads(threads)
    ham = usro._pyci_hamiltonian(fcidump)
    stages = {name: Stopwatch() for name in ("bag_wfn", "add_hci", "block_wfns", "operator_builds", "product")}
    with stages["bag_wfn"]:
        wfn = pyci.fullci_wfn(ham.nbasis, n_up, n_dn, determinants)
    with stages["add_hci"]:
        pyci.add_hci(ham, wfn, psi0, eps=0.0)
        generated_all = wfn.to_det_array()
    generated = generated_all[n_bag:]
    del wfn
    values = np.zeros(len(generated))
    rows, nonzero = usro.RESIDUAL_ROWS_PER_OPERATOR, 0
    for first in range(0, n_bag, rows):
        last = min(first + rows, n_bag)
        with stages["block_wfns"]:
            block = pyci.fullci_wfn(ham.nbasis, n_up, n_dn, np.concatenate([generated_all[first:last], generated]))
        with stages["operator_builds"]:
            op = pyci.sparse_op(ham, block, nrow=last - first, ncol=len(block), symmetric=False)
            data, destination, row_start = op.data(), op.indices() - (last - first), op.indptr()
            del op, block
        with stages["product"]:
            kept = np.flatnonzero(destination >= 0)
            nonzero += int(np.count_nonzero(data[kept]))
            _sparsetools.csc_matvec(len(values), last - first, np.searchsorted(kept, row_start).astype(np.int64),
                                    destination[kept].astype(np.int64), np.ascontiguousarray(data[kept], dtype=float),
                                    np.ascontiguousarray(psi0[first:last]), values)
    order = np.lexsort((generated[:, 1, 0], generated[:, 0, 0]))
    digest = hashlib.sha256(generated[order].tobytes() + values[order].tobytes()).hexdigest()[:16]
    total = sum(s.wall for s in stages.values()), sum(s.cpu for s in stages.values())
    write({"stages": {k: s.as_dict() for k, s in stages.items()},
           "total": {"wall_s": round(total[0], 3), "cpu_s": round(total[1], 3), "cores_used": round(total[1] / total[0], 2)},
           "outside_determinants": len(generated), "blocks": (n_bag + rows - 1) // rows,
           "nonzero_couplings": nonzero, "nonzero_couplings_per_bag_determinant": round(nonzero / n_bag, 1),
           "residual_digest_sorted_by_determinant": digest})


class CountingOperator:
    """The PyCI operator with its matvecs counted and timed (singlet_ground_state calls only op.matvec)."""

    def __init__(self, op):
        self.op, self.calls, self.watch = op, 0, Stopwatch()

    def matvec(self, x):
        self.calls += 1
        with self.watch:
            return self.op.matvec(x)


def profile_solve():
    pyci.set_num_threads(1)
    ham = usro._pyci_hamiltonian(fcidump)
    wfn = pyci.fullci_wfn(ham.nbasis, n_up, n_dn, determinants)
    same_order = bool(np.array_equal(wfn.to_det_array(), determinants))
    build = Stopwatch()
    with build:
        op = pyci.sparse_op(ham, wfn)
    fields = {"bag_order_kept": same_order, "operator_build": build.as_dict(), "operator_stored_elements": int(op.size),
              "operator_gb_at_16_bytes": round(op.size * 16 / 1e9, 2),
              "stored_elements_per_row": round(op.size / n_bag, 1)}

    timings = {1: [], threads: []}
    outputs = {}
    for n_threads in (1, threads) * 3:
        pyci.set_num_threads(n_threads)
        watch = Stopwatch()
        with watch:
            y = op.matvec(psi0)
        timings[n_threads].append(watch.as_dict())
        outputs.setdefault(n_threads, y)
    fields["matvec"] = {str(k): v for k, v in timings.items()}
    fields["matvec_bitwise_equal_across_threads"] = bool(np.array_equal(outputs[1], outputs[threads]))
    pyci.set_num_threads(1)

    tol = float(stored["eigensolver_tol"][round_number - 1])
    stored_energy = float(stored["energy"][round_number - 1])
    previous = stored[f"coefficients_round{round_number - 1}"] if round_number > 1 else None
    warm = None
    if previous is not None:
        warm = np.zeros(n_bag)
        warm[:len(previous)] = previous
    solves = {}
    perturbation = usro.SINGLET_SOLVE_START_PERTURBATION
    for name, c0, weight in (("as_the_run", warm, perturbation), ("warm_without_random_part", warm, 0.0),
                             ("cold", None, perturbation)):
        if name != "cold" and warm is None:
            continue
        usro.SINGLET_SOLVE_START_PERTURBATION = weight
        counting = CountingOperator(op)
        watch = Stopwatch()
        entry = {"start_random_weight": weight}
        try:
            with watch:
                energy, vector = usro.singlet_ground_state(counting, wfn, ham.ecore, tol=tol, c0=c0)
            entry.update({"energy": energy, "energy_minus_stored_ha": energy - stored_energy,
                          "psi0_bitwise_equal_to_stored": bool(np.array_equal(vector, psi0)),
                          "overlap_with_stored": abs(float(vector @ psi0))})
        except usro.SpinTargetingError as error:
            entry["error"] = str(error)
        entry.update({"solve": watch.as_dict(), "matvecs": counting.calls, "matvec_time": counting.watch.as_dict()})
        solves[name] = entry
        print(name, json.dumps(entry), flush=True)
    usro.SINGLET_SOLVE_START_PERTURBATION = perturbation
    fields.update({"eigensolver_tol": tol, "stored_energy": stored_energy, "solves": solves})
    write(fields)


{"residual": profile_residual, "solve": profile_solve}[what]()
