"""The direct-selection comparison at N2 (10e,14o), with PyCI only (the 4 M-determinant FCI matrix is never built).

Manuscript run: headline exact PT, b 1e6, eps1 1e-5 Ha, eps2 1e-3 Ha, window 0-13, replicate k
(experiments/n2_14o_variable_rounds_b1e5_b1e6_2026-11-26). Arms, as in the 10-orbital scripts:
  SQuAD (stored round energies); direct EN-PT2, any sector; direct EN-PT2, SQuAD's active sectors only (both a trajectory
  from SQuAD's round-1 set with totals <= SQuAD's after every round, and one step from SQuAD's psi_0 in rounds 1-3);
  CIPSI from HF (x2 per iteration); residual split of SQuAD's drawn determinants with per-group energy changes.
Every set is closed under S^2 (whole spatial configurations) and solved for its lowest singlet (H + 1 Ha S^2), as SQuAD.

Usage: run_14o_direct_selection_against_squad.py {1.10,1.50,2.50} REPLICATE. Writes results/n2_14o_<geometry>_rep<k>.json.
"""
from __future__ import annotations

import argparse
import itertools
import json
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pyci
from scipy.sparse import _sparsetools

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO))
from open_shell_sectors import sector_at_rank  # noqa: E402
from utils_sample_reallocation_optimized import singlet_ground_state  # noqa: E402

RUNS = REPO / "experiments" / "n2_14o_variable_rounds_b1e5_b1e6_2026-11-26" / "sweep_root"
RUN_GLOB = "*headline_exact_pt_b_1e5_1e6/{g}/replicate_{k}/en/*/round_psi0_*shotsbmax1000000_*admitDres1e-06_*.npz"
FCI_ENERGY = {"1.10": -109.1147363, "1.50": -108.9922111, "2.50": -108.8205234}   # README of the run folder (Ha)
NORB, N_UP = 14, 5
RESIDUAL_ZERO_HA = 1e-12
COEFFICIENT_ZERO = 1e-12
ROWS_PER_OPERATOR = 4096
ONE_STEP_ROUNDS = 3            # one-step comparisons from SQuAD's psi_0 in the first rounds (the large additions)
GROWTH_FACTOR = 2.0
CIPSI_STOP_FACTOR = 1.5
EIGENSOLVER_TOL = 1e-8         # SQuAD's eigensolver_tol
ORBITALS = np.arange(NORB, dtype=np.uint64)


def log(message: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {message}", flush=True)


class Space:
    """PyCI Hamiltonian, diagonal elements from the integrals (PyCI's two_mo is <pq|rs>), configurations of a determinant."""

    def __init__(self, fcidump: str) -> None:
        self.ham = pyci.hamiltonian(fcidump)
        g = self.ham.two_mo
        self.h = np.diag(self.ham.one_mo).copy()
        self.j = np.einsum("pqpq->pq", g)
        self.k = np.einsum("pqqp->pq", g)

    def diagonal(self, alpha: np.ndarray, beta: np.ndarray) -> np.ndarray:
        out = np.empty(len(alpha))
        for s in range(0, len(alpha), 1 << 18):
            na = ((alpha[s:s + (1 << 18), None] >> ORBITALS) & np.uint64(1)).astype(float)
            nb = ((beta[s:s + (1 << 18), None] >> ORBITALS) & np.uint64(1)).astype(float)
            n = na + nb
            out[s:s + len(na)] = n @ self.h + 0.5 * (np.einsum("ip,pq,iq->i", n, self.j, n)
                                                     - np.einsum("ip,pq,iq->i", na, self.k, na)
                                                     - np.einsum("ip,pq,iq->i", nb, self.k, nb))
        return out


def keys(alpha: np.ndarray, beta: np.ndarray) -> np.ndarray:
    return (alpha.astype(np.int64) << NORB) | beta.astype(np.int64)


def configuration_keys(alpha: np.ndarray, beta: np.ndarray) -> np.ndarray:
    return ((alpha & beta).astype(np.int64) << NORB) | (alpha ^ beta).astype(np.int64)


def configuration_members(config_key: int) -> tuple[np.ndarray, np.ndarray]:
    """Every M_s = 0 determinant of a spatial configuration (closed shells, open shells)."""
    closed, open_ = config_key >> NORB, config_key & ((1 << NORB) - 1)
    open_orbitals = [p for p in range(NORB) if open_ >> p & 1]
    n_open_up = N_UP - bin(closed).count("1")
    alpha, beta = [], []
    for up in itertools.combinations(open_orbitals, n_open_up):
        up_mask = sum(1 << p for p in up)
        alpha.append(closed | up_mask)
        beta.append(closed | (open_ ^ up_mask))
    return np.array(alpha, dtype=np.uint64), np.array(beta, dtype=np.uint64)


def wavefunction(alpha: np.ndarray, beta: np.ndarray) -> pyci.fullci_wfn:
    return pyci.fullci_wfn(NORB, N_UP, N_UP, np.stack([alpha, beta], axis=1).reshape(-1, 2, 1))


def solve(space: Space, alpha: np.ndarray, beta: np.ndarray) -> tuple[float, np.ndarray, float]:
    """(energy with ecore, vector in the given order, seconds): lowest singlet, SQuAD's solver."""
    start = time.perf_counter()
    wfn = wavefunction(alpha, beta)
    op = pyci.sparse_op(space.ham, wfn)
    energy, vector = singlet_ground_state(op, wfn, space.ham.ecore, tol=EIGENSOLVER_TOL)
    return energy, vector, time.perf_counter() - start


def residual_outside(space: Space, alpha: np.ndarray, beta: np.ndarray, vector: np.ndarray) -> dict:
    """r_D = sum_I H_DI c_I on every D outside the set with a nonzero term (PyCI add_hci at eps 0), block-wise over the set."""
    t0 = time.perf_counter()
    n = len(alpha)
    wfn = wavefunction(alpha, beta)
    pyci.add_hci(space.ham, wfn, np.ascontiguousarray(vector, dtype=float), eps=0.0)
    dets = wfn.to_det_array()
    del wfn
    generated = dets[n:, :, 0]
    values = np.zeros(len(generated))
    terms = 0
    for first in range(0, n, ROWS_PER_OPERATOR):
        last = min(first + ROWS_PER_OPERATOR, n)
        block = pyci.fullci_wfn(NORB, N_UP, N_UP, np.concatenate([dets[first:last], dets[n:]]))
        op = pyci.sparse_op(space.ham, block, nrow=last - first, ncol=len(block), symmetric=False)
        data, destination, row_start = op.data(), op.indices() - (last - first), op.indptr()
        del op, block
        kept = np.flatnonzero(destination >= 0)
        live = np.repeat(np.abs(vector[first:last]) > COEFFICIENT_ZERO, np.diff(row_start))
        terms += int((live[kept] & (data[kept] != 0)).sum())
        _sparsetools.csc_matvec(len(values), last - first, np.searchsorted(kept, row_start).astype(np.int64),
                                destination[kept].astype(np.int64), np.ascontiguousarray(data[kept], dtype=float),
                                np.ascontiguousarray(vector[first:last], dtype=float), values)
    a, b = generated[:, 0].copy(), generated[:, 1].copy()
    return {"alpha": a, "beta": b, "r": values, "diagonal": space.diagonal(a, b), "terms": terms,
            "seconds": time.perf_counter() - t0}


def couplings_to_set(space: Space, alpha: np.ndarray, beta: np.ndarray, vector: np.ndarray,
                     da: np.ndarray, db: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """For determinants D outside the set: r_D, count of H_DI != 0 over the set, count of those with |c_I| > COEFFICIENT_ZERO."""
    r = np.zeros(len(da)); connected = np.zeros(len(da), int); live_connected = np.zeros(len(da), int)
    live = np.abs(vector) > COEFFICIENT_ZERO
    for first in range(0, len(da), ROWS_PER_OPERATOR):
        last = min(first + ROWS_PER_OPERATOR, len(da))
        wfn = wavefunction(np.concatenate([da[first:last], alpha]), np.concatenate([db[first:last], beta]))
        op = pyci.sparse_op(space.ham, wfn, nrow=last - first, ncol=len(wfn), symmetric=False)
        data, cols, row_start = op.data(), op.indices() - (last - first), op.indptr()
        del op, wfn
        for i in range(last - first):
            sl = slice(row_start[i], row_start[i + 1])
            c, d = cols[sl], data[sl]
            keep = (c >= 0) & (d != 0)
            c, d = c[keep], d[keep]
            r[first + i] = float(d @ vector[c])
            connected[first + i] = len(c)
            live_connected[first + i] = int(live[c].sum())
    return r, connected, live_connected


def classify(r: np.ndarray, connected: np.ndarray, live_connected: np.ndarray) -> np.ndarray:
    """0 nonzero r; 1 no H connection; 2 only zero-coefficient parents; 3 cancellation."""
    kind = np.full(len(r), 3)
    kind[np.abs(r) > RESIDUAL_ZERO_HA] = 0
    zero = np.abs(r) <= RESIDUAL_ZERO_HA
    kind[zero & (connected == 0)] = 1
    kind[zero & (connected > 0) & (live_connected == 0)] = 2
    return kind


def ranked_configurations(res: dict, energy_bare: float, present: np.ndarray, allowed_open: set[int] | None) -> list:
    """Configurations in EN-PT2 order of their best member (r != 0, positive denominator); new members of each."""
    denominator = res["diagonal"] - energy_bare
    ok = (np.abs(res["r"]) > RESIDUAL_ZERO_HA) & (denominator > 1e-12)
    if allowed_open is not None:
        ok &= np.isin((res["alpha"] ^ res["beta"]).astype(np.int64), np.fromiter(allowed_open, dtype=np.int64))
    idx = np.flatnonzero(ok)
    order = idx[np.argsort(-(res["r"][idx] ** 2 / denominator[idx]), kind="stable")]
    config = configuration_keys(res["alpha"][order], res["beta"][order])
    _, first = np.unique(config, return_index=True)
    out = []
    for c in config[np.sort(first)]:
        a, b = configuration_members(int(c))
        new = ~np.isin(keys(a, b), present)
        out.append((a[new], b[new]))
    return out


def take_up_to(groups: list, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Whole configurations in order while the count stays <= n."""
    sizes = np.cumsum([len(g[0]) for g in groups]) if groups else np.array([], int)
    k = int(np.searchsorted(sizes, n, side="right"))
    if k == 0:
        return np.array([], np.uint64), np.array([], np.uint64)
    return np.concatenate([g[0] for g in groups[:k]]), np.concatenate([g[1] for g in groups[:k]])


def complete(alpha: np.ndarray, beta: np.ndarray, present: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    if not len(alpha):
        return alpha, beta
    members = [configuration_members(int(c)) for c in np.unique(configuration_keys(alpha, beta))]
    a, b = np.concatenate([m[0] for m in members]), np.concatenate([m[1] for m in members])
    new = ~np.isin(keys(a, b), present)
    return a[new], b[new]


def admitted_open_masks(squad, round_number: int, path: Path) -> set[int]:
    lo, hi = map(int, re.search(r"_csf(\d+)-(\d+)_", path.name).groups())
    seniorities = [int(s) for s in re.search(r"_sen([0-9-]+)_angles", str(path)).group(1).split("-")]
    ranks = [int(u.split("|")[0].removeprefix("ucsf_")) for u in squad[f"active_uids_round{round_number}"]]
    return {sector_at_rank(k, NORB, 2 * N_UP, lo, hi, seniorities) for k in ranks}


def trajectory(space: Space, alpha: np.ndarray, beta: np.ndarray, targets: list[int], masks: list[set[int] | None],
               fci: float, name: str) -> list[dict]:
    energy, vector, _ = solve(space, alpha, beta)
    steps = []
    for target, allowed in zip(targets, masks):
        res = residual_outside(space, alpha, beta, vector)
        groups = ranked_configurations(res, energy - space.ham.ecore, keys(alpha, beta), allowed)
        a, b = take_up_to(groups, target - len(alpha))
        if len(a):
            alpha, beta = np.concatenate([alpha, a]), np.concatenate([beta, b])
            energy, vector, seconds = solve(space, alpha, beta)
        steps.append({"target_dets": int(target), "dets": int(len(alpha)), "energy": energy,
                      "candidates": int(len(res["r"])), "terms": res["terms"], "seconds_residual": res["seconds"]})
        log(f"{name}: {len(alpha)} dets (SQuAD {target}), {1e3 * (energy - fci):.4f} mHa, residual {res['seconds']:.0f} s")
    return steps


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("geometry", choices=sorted(FCI_ENERGY))
    parser.add_argument("replicate", type=int)
    parser.add_argument("--max_rounds", type=int, default=None, help="only the first rounds (a smoke test); also caps CIPSI")
    args = parser.parse_args()
    wall = time.perf_counter()
    (path,) = sorted(RUNS.glob(RUN_GLOB.format(g=args.geometry, k=args.replicate)))
    squad = np.load(path, allow_pickle=True)
    space = Space(str(squad["fcidump"]))
    fci = FCI_ENERGY[args.geometry]
    A, B, first_drawn = squad["alpha_strings"], squad["beta_strings"], squad["first_drawn_round"]
    rounds, sizes, energies = squad["round"], squad["bag_size"], squad["energy"]
    steps = [p for p in range(len(rounds) - 1) if sizes[p + 1] > sizes[p]][:args.max_rounds]
    log(f"N2 14o {args.geometry} rep {args.replicate}: SQuAD sizes {list(sizes)}")

    # check: the stored round-1 energy from the stored vector
    e1, _, _ = solve(space, A[:sizes[0]], B[:sizes[0]])
    assert abs(e1 - energies[0]) < 1e-7, (e1, energies[0])

    one_step, groups_record = [], []
    for p in steps:
        r_number = int(rounds[p])
        a0, b0 = A[:sizes[p]], B[:sizes[p]]
        vector = squad[f"coefficients_round{r_number}"]
        vector = vector / np.linalg.norm(vector)
        present = keys(a0, b0)
        added = slice(sizes[p], sizes[p + 1])
        drawn = first_drawn[added] == r_number + 1
        da, db = A[added][drawn], B[added][drawn]
        ca, cb = A[added][~drawn], B[added][~drawn]
        r, conn, live = couplings_to_set(space, a0, b0, vector, da, db)
        kind = classify(r, conn, live)
        rc, connc, livec = couplings_to_set(space, a0, b0, vector, ca, cb)
        kind_c = classify(rc, connc, livec)
        names = ("nonzero_residual", "no_hamiltonian_connection", "zero_coefficient_parents_only", "cancellation")
        record = {"round": r_number, "reference_dets": int(sizes[p]), "squad_added": int(sizes[p + 1] - sizes[p]),
                  "squad_drawn_new": int(drawn.sum()), "squad_energy_after": float(energies[p + 1]),
                  "drawn_classes": {n: int((kind == i).sum()) for i, n in enumerate(names)},
                  "completion_only_classes": {n: int((kind_c == i).sum()) for i, n in enumerate(names)},
                  "largest_zero_residual_ha": float(np.abs(r[kind > 0]).max()) if (kind > 0).any() else None,
                  "smallest_nonzero_residual_ha": float(np.abs(r[kind == 0]).min()) if (kind == 0).any() else None}
        if (kind > 0).any():
            e_ref = float(energies[p])
            for gname, sel in (("nonzero_residual", kind == 0), ("zero_residual", kind > 0), ("both", np.ones(len(kind), bool))):
                ga, gb = complete(da[sel], db[sel], present)
                e = solve(space, np.concatenate([a0, ga]), np.concatenate([b0, gb]))[0] if len(ga) else e_ref
                record[f"group_{gname}"] = {"drawn": int(sel.sum()), "after_completion": int(len(ga)), "energy_change_ha": e - e_ref}
        groups_record.append(record)
        log(f"round {r_number}: drawn {record['drawn_classes']}")
        if len(one_step) < ONE_STEP_ROUNDS:
            res = residual_outside(space, a0, b0, vector)
            entry = {"round": r_number, "squad_added": record["squad_added"], "squad_energy": float(energies[p + 1]),
                     "candidates": int(len(res["r"])), "terms": res["terms"], "seconds_residual": res["seconds"]}
            for arm, allowed in (("any", None), ("sectors", admitted_open_masks(squad, int(rounds[p + 1]), path))):
                ga, gb = take_up_to(ranked_configurations(res, float(energies[p]) - space.ham.ecore, present, allowed),
                                    record["squad_added"])
                e, _, sec = solve(space, np.concatenate([a0, ga]), np.concatenate([b0, gb]))
                entry[f"direct_{arm}_added"], entry[f"direct_{arm}_energy"], entry[f"seconds_solve_{arm}"] = int(len(ga)), e, sec
            one_step.append(entry)
            log(f"one step round {r_number}: SQuAD {1e3 * (entry['squad_energy'] - fci):.4f}, direct "
                f"{1e3 * (entry['direct_any_energy'] - fci):.4f}, in SQuAD's sectors {1e3 * (entry['direct_sectors_energy'] - fci):.4f} mHa")

    targets = [int(sizes[p + 1]) for p in steps]
    masks = [admitted_open_masks(squad, int(rounds[p + 1]), path) for p in steps]
    seed_a, seed_b = A[:sizes[0]], B[:sizes[0]]
    direct_any = trajectory(space, seed_a, seed_b, targets, [None] * len(targets), fci, "direct, any sector")
    direct_sectors = trajectory(space, seed_a, seed_b, targets, masks, fci, "direct, SQuAD's sectors")

    hf = np.array([(1 << N_UP) - 1], dtype=np.uint64)
    a, b = complete(hf, hf, np.array([], np.int64))
    energy, vector, _ = solve(space, a, b)
    cipsi = [{"dets": int(len(a)), "energy": energy}]
    cipsi_stop = CIPSI_STOP_FACTOR * (sizes[steps[-1] + 1] if args.max_rounds else sizes[-1])
    while len(a) < cipsi_stop:
        res = residual_outside(space, a, b, vector)
        groups = ranked_configurations(res, energy - space.ham.ecore, keys(a, b), None)
        ga, gb = take_up_to(groups, int((GROWTH_FACTOR - 1) * len(a)))
        if not len(ga):
            ga, gb = groups[0]
        a, b = np.concatenate([a, ga]), np.concatenate([b, gb])
        energy, vector, _ = solve(space, a, b)
        cipsi.append({"dets": int(len(a)), "energy": energy})
        log(f"CIPSI {len(a)} dets: {1e3 * (energy - fci):.4f} mHa")

    commit = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    out = {"system": f"n2_14o_{args.geometry}", "replicate": args.replicate, "squad_round_states": str(path),
           "fci_energy": fci, "git_head": commit, "uncommitted_working_tree": True, "squad_sizes": [int(s) for s in sizes],
           "squad_energies": [float(e) for e in energies], "rounds": groups_record, "one_step": one_step,
           "direct_any_trajectory": direct_any, "direct_sectors_trajectory": direct_sectors, "cipsi": cipsi,
           "wall_seconds": time.perf_counter() - wall}
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / f"n2_14o_{args.geometry}_rep{args.replicate}{'_smoke' if args.max_rounds else ''}.json").write_text(json.dumps(out, indent=1))
    log(f"done in {out['wall_seconds']:.0f} s")


if __name__ == "__main__":
    main()
