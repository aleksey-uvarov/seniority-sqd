"""One system of the selection-score study: growth trajectories, reference states, exact lowerings, selection curves.

Usage: run_selection_score_study.py {n2_1_10,n2_2_50,fe2s2}. Writes results/<system>/*.npz and a provenance JSON.
"""
from __future__ import annotations

import argparse
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pyci
import scipy
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "experiments"))
from fe2s2_hci_seed_comparison import af_seed_bits, fci_reference, grow_pyci_hci, grow_pyci_hci_singlet  # noqa: E402
from selection_scores import (FciSpace, State, Trajectory, build_fci_space, bordered_couplings,  # noqa: E402
                              cipsi_chooser, coefficient_after_adding, eigenbasis_above_reference,
                              exact_pair_lowerings, exact_single_lowerings, fci_indices, grow, hci_chooser,
                              record_prediction, score_candidates, solve_lowest, third_order, top_n)

# converged plain-HCI size nearest SQuAD's final dimension (choose_hci_thresholds.log)
HCI_EPS = {"n2_1_10": {"hf": 5e-5}, "n2_2_50": {"hf": 1.5e-4}, "fe2s2": {"hf": 1e-4, "af": 7e-5}}
HCI_REFERENCE_SEED = {"n2_1_10": "hf", "n2_2_50": "hf", "fe2s2": "af"}   # singlet-HCI iterates used as reference states
SQUAD_REFERENCE_ROUNDS = (1, 2, 3)
STEP_FRACTIONS = (1 / 16, 1 / 8, 1 / 4, 1 / 2, 1, 2)    # selection-curve counts, as fractions of the reference's own step
ORDERS = ("hci_score", "en_pt2", "exact_single")
TOP_FOR_PAIRS = 300
TOP_FOR_ENABLING = 50
BRUTE_FORCE_MAX_DETS = 4000                              # spot checks of exact lowerings by dense rediagonalization
ENERGY_CHECK_HA = 1e-8


def log(message: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {message}", flush=True)


def seed_indices(space: FciSpace, seed: str) -> np.ndarray:
    """HF: orbitals 0-4 doubly occupied; AF: the two Neel determinants of fe2s2_hci_seed_comparison."""
    if seed == "hf":
        return fci_indices(space, np.array([31]), np.array([31]))
    alpha_up, beta_dn, alpha_dn, beta_up = af_seed_bits()
    return fci_indices(space, np.array([alpha_up, alpha_dn]), np.array([beta_dn, beta_up]))


def squad_trajectory(space: FciSpace, squad: np.lib.npyio.NpzFile) -> Trajectory:
    """SQuAD's rounds as a trajectory (stored psi_0 per round, singlet), with predicted lowerings of each round's additions."""
    bag = fci_indices(space, squad["alpha_strings"], squad["beta_strings"])
    trajectory = Trajectory(name="SQuAD")
    for position, (round_number, size, energy) in enumerate(zip(squad["round"], squad["bag_size"], squad["energy"])):
        vector = squad[f"coefficients_round{round_number}"]
        indices = bag[:size]
        recomputed = vector @ (space.hamiltonian[indices][:, indices] @ vector) / (vector @ vector) + space.ecore
        assert abs(recomputed - energy) < ENERGY_CHECK_HA, f"SQuAD round {round_number}: {recomputed} vs stored {energy}"
        previous = len(trajectory.states[-1].indices) if trajectory.states else 0
        trajectory.states.append(State(f"SQuAD round {round_number}", indices, vector / np.linalg.norm(vector), float(energy),
                                       selected=size - previous))
    for state, following in zip(trajectory.states[:-1], trajectory.states[1:]):
        record_prediction(trajectory, score_candidates(space, state), following.indices[len(state.indices):])
    return trajectory


def pyci_any_spin_hci(space: FciSpace, fcidump: str, eps: float, seed: str) -> Trajectory:
    """The report's plain HCI (grow_pyci_hci's calls, PyCI's solver), states captured: where the lowest root is
    degenerate ([2Fe-2S] HF seed, iteration 4) the selection depends on the solver's vector, so it is not re-solved."""
    ham = pyci.hamiltonian(fcidump)
    wfn = pyci.fullci_wfn(ham.nbasis, 5, 5)
    if seed == "hf":
        wfn.add_hartreefock_det()
    else:
        alpha_up, beta_dn, alpha_dn, beta_up = af_seed_bits()
        wfn.add_det([alpha_up, beta_dn])
        wfn.add_det([alpha_dn, beta_up])
    op = pyci.sparse_op(ham, wfn)
    trajectory = Trajectory(name=f"HCI {seed} any_spin")
    selected = len(wfn)
    while True:
        e_vals, e_vecs = op.solve(n=1, tol=1.0e-9)                       # grow_pyci_hci's tolerance
        dets = wfn.to_det_array()[:, :, 0]
        indices = fci_indices(space, dets[:, 0], dets[:, 1])
        vector = np.ascontiguousarray(e_vecs[0])
        spin = float(vector @ (space.spin_squared[indices][:, indices] @ vector))
        trajectory.states.append(State(trajectory.name, indices, vector, float(e_vals[0]), spin, selected=selected))
        selected = pyci.add_hci(ham, wfn, e_vecs[0], eps=eps)
        if selected == 0:
            return trajectory
        grown = wfn.to_det_array()[:, :, 0]
        added = np.setdiff1d(fci_indices(space, grown[:, 0], grown[:, 1]), indices)
        record_prediction(trajectory, score_candidates(space, trajectory.states[-1]), added)
        op.update(ham, wfn)


def check_against_pyci(trajectory: Trajectory, reference_sizes: np.ndarray, reference_energies: np.ndarray) -> None:
    """My growth must reproduce PyCI's (sizes exactly, energies to 1e-8 Ha); PyCI's plain HCI repeats its last row."""
    if len(reference_sizes) > 1 and reference_sizes[-1] == reference_sizes[-2]:
        reference_sizes, reference_energies = reference_sizes[:-1], reference_energies[:-1]
    sizes = np.array([len(s.indices) for s in trajectory.states])
    energies = np.array([s.energy for s in trajectory.states])
    assert np.array_equal(sizes, reference_sizes), f"{trajectory.name}: sizes {sizes} vs PyCI {reference_sizes}"
    gap = np.max(np.abs(energies - reference_energies))
    assert gap < ENERGY_CHECK_HA, f"{trajectory.name}: energies differ from PyCI by {gap:.2e} Ha"
    log(f"check: {trajectory.name} reproduces PyCI ({len(sizes)} states, max energy gap {gap:.1e} Ha)")


def trajectory_arrays(trajectory: Trajectory, key: str) -> dict[str, np.ndarray]:
    """Arrays of one trajectory for np.savez, keys prefixed by ``key``."""
    return {f"{key}__sizes": np.array([len(s.indices) for s in trajectory.states]),
            f"{key}__energies": np.array([s.energy for s in trajectory.states]),
            f"{key}__spins": np.array([s.spin for s in trajectory.states]),
            f"{key}__selected": np.array([s.selected for s in trajectory.states]),
            f"{key}__predicted_en_pt2": np.array(trajectory.predicted_en_pt2),
            f"{key}__predicted_hci_pt2": np.array(trajectory.predicted_hci_pt2),
            f"{key}__raw_hci_score": np.array(trajectory.raw_hci_score),
            f"{key}__total_en_pt2": np.array(trajectory.total_en_pt2)}


def brute_force_check(space: FciSpace, state: State, basis_root: float, candidates: np.ndarray, single: np.ndarray,
                      pairs: list[tuple[int, int, float]]) -> None:
    """Exact lowerings against dense rediagonalization of the set plus the candidate(s)."""
    def lowest(extra: list[int]) -> float:
        indices = np.concatenate([state.indices, extra])
        return np.linalg.eigvalsh(space.hamiltonian[indices][:, indices].toarray())[0]
    gaps = [abs((basis_root - lowest([a])) - lowering) for a, lowering in zip(candidates, single)]
    gaps += [abs((basis_root - lowest([a, b])) - lowering) for a, b, lowering in pairs]
    assert max(gaps) < 1e-9, f"{state.label}: exact lowerings differ from dense rediagonalization by {max(gaps):.2e} Ha"
    log(f"check: {state.label} exact lowerings match dense rediagonalization ({len(gaps)} cases, max gap {max(gaps):.1e} Ha)")


def ranking_metrics(scores: dict[str, np.ndarray], exact: np.ndarray, count: int) -> dict[str, np.ndarray]:
    """Spearman rho against the exact lowering, recall of the exact top-count, and exact lowering captured by a score's top-count."""
    best = np.argsort(-exact, kind="stable")[:count]
    metrics = {}
    for name, values in scores.items():
        top = np.argsort(-values, kind="stable")[:count]
        metrics[f"ranking__{name}"] = np.array([spearmanr(values, exact).statistic,
                                                 len(np.intersect1d(top, best)) / count,
                                                 exact[top].sum() / exact[best].sum()])
    return metrics


def analyze_reference(space: FciSpace, state: State, step: int, eps_for_next_step: float, out: Path) -> None:
    """Scores, PT3, exact single/pair lowerings, enabling pairs and selection curves from one reference state."""
    started = time.time()
    scores = score_candidates(space, state)
    pt3 = third_order(space, scores)
    basis = eigenbasis_above_reference(space, state)
    assert basis.overlap_with_reference > 0.999, f"{state.label}: psi_0 is not an eigenvector of H on its set"
    assert abs(basis.reference_root + space.ecore - state.energy) < 1e-7, f"{state.label}: psi_0's root moved"
    exact = exact_single_lowerings(space, state, basis, scores.indices)
    log(f"{state.label}: {len(state.indices)} dets, {len(scores.indices)} candidates, {basis.removed_roots} roots below "
        f"psi_0 removed, exact singles done ({time.time() - started:.0f} s)")

    count = min(step, len(scores.indices))
    arrays = {"indices": state.indices, "candidates": scores.indices, "coupling": scores.coupling,
              "hci_score": scores.hci_score, "denominator": scores.denominator, "en_pt2": scores.en_pt2,
              "hci_pt2": scores.hci_pt2, "pt3": pt3, "exact_single": exact,
              "scalars": np.array([state.energy, space.fci_energy, step, basis.removed_roots, eps_for_next_step])}
    arrays.update(ranking_metrics({"hci_score": scores.hci_score, "hci_pt2": scores.hci_pt2, "en_pt2": scores.en_pt2,
                                   "en_pt2_plus_pt3": scores.en_pt2 - pt3}, exact, count))

    # pairs among the best single additions: exact lowering of both together
    top = np.argsort(-exact, kind="stable")[:TOP_FOR_PAIRS]
    top_indices = scores.indices[top]
    couplings = bordered_couplings(space, state, basis, top_indices)
    g = space.diagonal[top_indices] - basis.reference_root
    block = space.hamiltonian[top_indices][:, top_indices].toarray()
    first, second = np.triu_indices(len(top), 1)
    pair = exact_pair_lowerings(basis, couplings, first, second, g[first], g[second], block[first, second])
    same_configuration = space.configuration[top_indices[first]] == space.configuration[top_indices[second]]
    arrays.update(pair_first=top[first], pair_second=top[second], pair_lowering=pair,
                  pair_kind=np.where(same_configuration, 0, np.where(block[first, second] != 0, 1, 2)))
    log(f"{state.label}: {len(pair)} pairs done ({time.time() - started:.0f} s)")

    # i a candidate, j coupled to i but to nothing in the set: j alone lowers nothing; what does it add with i?
    rows = space.hamiltonian[state.indices]
    touched = np.zeros(space.hamiltonian.shape[0], dtype=bool)
    touched[rows.indices[rows.data != 0]] = True
    touched[state.indices] = True
    enabling = {"i": [], "j": [], "pair": [], "next_hci_score": []}
    best_singles = top[:TOP_FOR_ENABLING]
    for position, i in enumerate(best_singles):
        row = space.hamiltonian[scores.indices[i]]
        js = row.indices[(row.data != 0) & ~touched[row.indices]]
        if len(js) == 0:
            continue
        i_and_unconnected = np.vstack([couplings[position], np.zeros(couplings.shape[1])])   # j: no coupling to the set
        h_ij = np.asarray(row[:, js].todense()).ravel()
        lowering = exact_pair_lowerings(basis, i_and_unconnected, np.zeros(len(js), dtype=int), np.ones(len(js), dtype=int),
                                        np.full(len(js), g[position]), space.diagonal[js] - basis.reference_root, h_ij)
        c_i = coefficient_after_adding(basis, couplings[position][None, :], exact[i:i + 1])[0]
        enabling["i"].append(np.full(len(js), i))
        enabling["j"].append(js)
        enabling["pair"].append(lowering)
        enabling["next_hci_score"].append(np.abs(h_ij) * c_i)
    for key, parts in enabling.items():
        arrays[f"enabling_{key}"] = np.concatenate(parts) if parts else np.array([])

    if len(state.indices) <= BRUTE_FORCE_MAX_DETS and basis.removed_roots == 0:
        rng = np.random.default_rng(0)
        picks = np.concatenate([top[:3], rng.choice(len(exact), 3, replace=False)])
        pair_picks = [(top_indices[first[k]], top_indices[second[k]], pair[k]) for k in (0, 1, len(pair) - 1)]
        brute_force_check(space, state, basis.reference_root, scores.indices[picks], exact[picks], pair_picks)

    # selection curves: add the top-n of each order (completed or not), rediagonalize
    counts = sorted({min(max(1, round(f * step)), len(scores.indices)) for f in STEP_FRACTIONS})
    curve = []
    for order_number, name in enumerate(ORDERS):
        order = scores.indices[np.argsort(-arrays[name], kind="stable")]
        for complete in (False, True):
            for n in counts:
                added = top_n(space, state, order, n, complete)
                energy, _, spin = solve_lowest(space, np.concatenate([state.indices, added]),
                                               start=np.concatenate([state.vector, np.zeros(len(added))]),
                                               singlet=complete)
                curve.append((order_number, complete, len(added), energy, spin))
    arrays["curve"] = np.array(curve)
    np.savez_compressed(out, **arrays)
    log(f"{state.label}: selection curves done, saved {out.name} ({time.time() - started:.0f} s)")


def nearest_iterates(trajectory: Trajectory, sizes: list[int]) -> list[int]:
    """Distinct iterate positions (>= 1, with a following step) whose sizes are nearest the given sizes."""
    available = np.array([len(s.indices) for s in trajectory.states[1:-1]])
    chosen: list[int] = []
    for size in sizes[:len(available)]:
        order = np.argsort(np.abs(available - size), kind="stable")
        chosen.append(1 + int(next(k for k in order if 1 + k not in chosen)))
    return sorted(chosen)


def provenance(system: str, squad_path: Path, out: Path, started: float) -> None:
    """Inputs, code state, versions and settings of this run."""
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "status", "--porcelain", "--", str(HERE)], cwd=REPO, capture_output=True,
                           text=True).stdout.strip()
    record = {"system": system, "squad_round_states": str(squad_path.resolve()), "git_head": commit,
              "this_folder_untracked_or_modified": bool(dirty), "python": platform.python_version(),
              "numpy": np.__version__, "scipy": scipy.__version__, "pyci": getattr(pyci, "__version__", "unknown"),
              "hci_eps": HCI_EPS[system], "hci_reference_seed": HCI_REFERENCE_SEED[system],
              "squad_reference_rounds": SQUAD_REFERENCE_ROUNDS, "step_fractions": STEP_FRACTIONS,
              "top_for_pairs": TOP_FOR_PAIRS, "top_for_enabling": TOP_FOR_ENABLING, "eigsh_start_rng_seed": 0,
              "wall_time_s": round(time.time() - started, 1), "finished": time.strftime("%Y-%m-%d %H:%M:%S")}
    (out / "provenance.json").write_text(json.dumps(record, indent=2) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("system", choices=sorted(HCI_EPS))
    system = parser.parse_args().system
    started = time.time()
    out = HERE / "results" / system
    out.mkdir(parents=True, exist_ok=True)
    squad_path = HERE / "squad_round_states" / f"{system}.npz"
    squad = np.load(squad_path, allow_pickle=True)
    fcidump = str(squad["fcidump"])

    space = build_fci_space(fcidump)
    pyci_fci = fci_reference(fcidump, (5, 5))
    assert abs(space.fci_energy - pyci_fci) < ENERGY_CHECK_HA, f"FCI singlet {space.fci_energy} vs PyCI lowest {pyci_fci}"
    log(f"{system}: FCI {space.fci_energy:.10f} Ha, {len(space.alpha)} dets ({time.time() - started:.0f} s)")

    trajectories = {"squad": squad_trajectory(space, squad)}
    log(f"SQuAD trajectory: {len(trajectories['squad'].states)} rounds")
    for seed, eps in HCI_EPS[system].items():
        for complete in (False, True):
            spin = "singlet_completed" if complete else "any_spin"
            hci = grow(space, f"HCI {seed} {spin}", seed_indices(space, seed), hci_chooser(eps), complete) if complete \
                else pyci_any_spin_hci(space, fcidump, eps, seed)
            pyci_run = (grow_pyci_hci_singlet if complete else grow_pyci_hci)(fcidump, (5, 5), eps, seed=seed)[0]
            check_against_pyci(hci, pyci_run.num_dets.to_numpy(), pyci_run.energy.to_numpy())
            counts = [s.selected for s in hci.states[1:]]
            cipsi = grow(space, f"CIPSI {seed} {spin}", seed_indices(space, seed), cipsi_chooser(counts), complete)
            trajectories[f"hci_{seed}_{spin}"], trajectories[f"cipsi_{seed}_{spin}"] = hci, cipsi
            log(f"{hci.name}: {len(hci.states[-1].indices)} dets, {1e3 * (hci.states[-1].energy - space.fci_energy):.4f} mHa; "
                f"{cipsi.name}: {len(cipsi.states[-1].indices)} dets, {1e3 * (cipsi.states[-1].energy - space.fci_energy):.4f} mHa")
    arrays = {"names": np.array(list(trajectories)), "fci_energy": np.array(space.fci_energy)}
    for key, trajectory in trajectories.items():
        arrays.update(trajectory_arrays(trajectory, key))
    np.savez_compressed(out / "trajectories.npz", **arrays)

    squad_states = trajectories["squad"].states
    seed = HCI_REFERENCE_SEED[system]
    reference_hci = trajectories[f"hci_{seed}_singlet_completed"]
    positions = nearest_iterates(reference_hci, [len(squad_states[r - 1].indices) for r in SQUAD_REFERENCE_ROUNDS])
    for r in SQUAD_REFERENCE_ROUNDS:
        step = len(squad_states[r].indices) - len(squad_states[r - 1].indices)
        analyze_reference(space, squad_states[r - 1], step, HCI_EPS[system][seed], out / f"reference_squad_round_{r}.npz")
    for k in positions:
        state = reference_hci.states[k]
        state.label = f"singlet HCI ({seed} seed) iteration {k}"
        step = len(reference_hci.states[k + 1].indices) - len(state.indices)
        analyze_reference(space, state, step, HCI_EPS[system][seed], out / f"reference_hci_{seed}_iteration_{k}.npz")
    provenance(system, squad_path, out, started)
    log(f"{system} done ({time.time() - started:.0f} s)")


if __name__ == "__main__":
    main()
