"""The determinant sets of HCI, UCJ-SQD and SQuAD in one convention, and what to measure between two of them.

Convention (PyCI's): a determinant is (alpha, beta), two integer strings whose bit p is set when spatial orbital p of the FCIDUMP is
occupied. A set of determinants is one sorted uint64 array of keys, alpha << 32 | beta (norb <= 32).

Where each method keeps its determinants, and what is converted:
- SQuAD: round_psi0_*.npz holds alpha_strings, beta_strings (PyCI already) and first_drawn_round, so the bag after round r is the
  prefix first_drawn_round <= r.
- HCI: stored nowhere; rebuilt with sqdlab.baselines.hci_state (PyCI, same convention), cached beside the results of this study.
- UCJ-SQD: sampled_sds_*.txt, one line per distinct draw in the interleaved occupation order a0 b0 a1 b1 ... (ffsim's STRING reversed),
  read by standard_sqd.sample_determinants into the same (alpha, beta). Its three spaces: the draws themselves (raw), A x B (every
  sampled alpha string with every sampled beta string, --split_spins) and U x U (U the union of both, --pool_alpha_and_beta_strings).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

KEY_SHIFT = np.uint64(32)


def to_keys(alpha, beta) -> np.ndarray:
    """Sorted unique keys of the determinants (alpha[i], beta[i]); what every function below takes and returns."""
    alpha, beta = np.asarray(alpha, dtype=np.uint64), np.asarray(beta, dtype=np.uint64)
    return np.unique((alpha << KEY_SHIFT) | beta)


def from_keys(keys: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    return keys >> KEY_SHIFT, keys & np.uint64(0xFFFFFFFF)


def squad_bag(path: str | Path, through_round: int | None = None) -> tuple[np.ndarray, int, int]:
    """(keys, round, bag size) of a round_psi0 file: the determinants drawn up to ``through_round`` (default: the last round)."""
    with np.load(path, allow_pickle=False) as data:
        rounds, sizes, drawn = data['round'], data['bag_size'], data['first_drawn_round']
        through = int(rounds[-1]) if through_round is None else int(through_round)
        keep = drawn <= through
        keys = to_keys(data['alpha_strings'][keep], data['beta_strings'][keep])
        return keys, through, int(sizes[list(rounds).index(through)])


def squad_round_nearest_in_size(path: str | Path, size: int) -> int:
    """The round whose bag has the size closest to ``size`` (log scale; the earlier round on a tie)."""
    with np.load(path, allow_pickle=False) as data:
        rounds, sizes = data['round'], data['bag_size'].astype(float)
    return int(rounds[int(np.argmin(np.abs(np.log(sizes) - np.log(size))))])


def ucj_spaces(path: str | Path, norb: int, nelec: tuple[int, int]) -> dict[str, np.ndarray]:
    """The three determinant sets of one stored UCJ draw: ``raw`` (the draws), ``a_times_b`` and ``pooled`` (U x U)."""
    from standard_sqd import sample_determinants
    draws = sample_determinants(str(path), norb, nelec)
    alpha, beta = (np.array([d[i] for d in draws], dtype=np.uint64) for i in (0, 1))
    return {'raw': to_keys(alpha, beta), 'a_times_b': product(alpha, beta), 'pooled': product(*(np.union1d(alpha, beta),) * 2)}


def product(alpha_strings, beta_strings) -> np.ndarray:
    """Keys of every (alpha, beta) with alpha among ``alpha_strings`` and beta among ``beta_strings``."""
    alpha, beta = np.unique(np.asarray(alpha_strings, dtype=np.uint64)), np.unique(np.asarray(beta_strings, dtype=np.uint64))
    return np.sort(((alpha[:, None] << KEY_SHIFT) | beta[None, :]).ravel())


def hci_set(fcidump: Path, system, settings, seed: str, eps: float, cache: Path) -> dict:
    """keys, coefficients (aligned with keys), energy (Ha) and dimension of one HCI run; rebuilt once, then read from ``cache``."""
    from sqdlab.baselines import hci_state
    target = cache / f'hci_{fcidump.stem}_{seed}_eps{eps:.10g}.npz'
    if target.exists():
        with np.load(target) as data:
            return dict(keys=data['keys'], coefficients=data['coefficients'], energy=float(data['energy']), dim=int(data['dim']))
    state = hci_state(fcidump, system, settings, seed, eps)
    keys = (state['alpha'].astype(np.uint64) << KEY_SHIFT) | state['beta'].astype(np.uint64)
    order = np.argsort(keys)
    cache.mkdir(parents=True, exist_ok=True)
    np.savez(target, keys=keys[order], coefficients=state['coefficients'][order], energy=state['energy'], dim=state['dim'])
    return dict(keys=keys[order], coefficients=state['coefficients'][order], energy=state['energy'], dim=state['dim'])


def exact_state(fcidump: Path, nelec: tuple[int, int], tol: float = 1e-10) -> dict:
    """The lowest root of the whole (alpha, beta) space (10 orbitals: 63,504 determinants): keys, coefficients, total energy (Ha; PyCI's eigenvalues include the core energy)."""
    import pyci
    hamiltonian = pyci.hamiltonian(str(fcidump))
    wfn = pyci.fullci_wfn(hamiltonian.nbasis, *nelec)
    wfn.add_all_dets()
    op = pyci.sparse_op(hamiltonian, wfn)
    values, vectors = op.solve(n=1, tol=tol)
    dets = wfn.to_det_array()
    keys = (dets[:, 0, 0].astype(np.uint64) << KEY_SHIFT) | dets[:, 1, 0].astype(np.uint64)
    order = np.argsort(keys)
    return dict(keys=keys[order], coefficients=vectors[0][order], energy=float(values[0]))


def span_energy(fcidump: Path, keys: np.ndarray, nelec: tuple[int, int], tol: float = 1e-10) -> float:
    """Total energy (Ha) of the lowest root of H, of any spin, in the span of the determinants ``keys`` (PyCI): a check that they were read as intended."""
    import pyci
    hamiltonian = pyci.hamiltonian(str(fcidump))
    wfn = pyci.fullci_wfn(hamiltonian.nbasis, *nelec)
    for alpha, beta in zip(*(x.tolist() for x in from_keys(keys))):
        wfn.add_det([alpha, beta])
    return float(pyci.sparse_op(hamiltonian, wfn).solve(n=1, tol=tol)[0][0])


def product_energy(fcidump: Path, keys: np.ndarray, soft_singlet_penalty: float = 0.2, tol: float = 1e-8) -> float:
    """The energy standard_sqd.py reports for the product of the alpha and beta strings of ``keys`` (PySCF, soft singlet penalty): U x U when ``keys`` is the pooled set."""
    import pyscf.ao2mo
    import pyscf.tools.fcidump
    from standard_sqd import lowest_root_in_product_of_strings
    data = pyscf.tools.fcidump.read(str(fcidump))
    alpha, beta = from_keys(keys)
    eri = pyscf.ao2mo.restore(1, data['H2'], data['NORB'])
    return float(lowest_root_in_product_of_strings(np.unique(alpha), np.unique(beta), data['H1'], eri, data['NORB'], data['NELEC'], data['ECORE'],
                                                   eigensolver_tol=tol, soft_singlet_penalty=soft_singlet_penalty)[0])


def intersection_size(first: np.ndarray, second: np.ndarray) -> int:
    """Common determinants of two sorted key arrays (the smaller one is looked up in the larger)."""
    small, large = (first, second) if len(first) <= len(second) else (second, first)
    position = np.searchsorted(large, small)
    position[position == len(large)] = 0
    return int(np.count_nonzero(large[position] == small)) if len(large) else 0


def overlap_row(first: np.ndarray, second: np.ndarray) -> dict:
    """Sizes, the common determinants, and the shares: of each set that the other holds, and the Jaccard index."""
    common = intersection_size(first, second)
    return dict(size_first=len(first), size_second=len(second), common=common, share_of_first_in_second=common / len(first),
                share_of_second_in_first=common / len(second), jaccard=common / (len(first) + len(second) - common))


def captured_weight(keys: np.ndarray, reference_keys: np.ndarray, reference_coefficients: np.ndarray) -> float:
    """sum of c_i^2 of a reference state over the determinants of ``keys`` (1 minus this is what the set cannot represent)."""
    position = np.searchsorted(reference_keys, keys)
    position[position == len(reference_keys)] = 0
    inside = reference_keys[position] == keys
    return float(np.sum(reference_coefficients[position[inside]] ** 2))


def nearest_in_size(sizes: list[int], size: int) -> int:
    """Index of the entry of ``sizes`` closest to ``size`` on a log scale."""
    return int(np.argmin(np.abs(np.log(np.asarray(sizes, dtype=float)) - np.log(size))))
