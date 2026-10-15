"""Tools for the exact-state seniority notebooks (`hamiltonians/Fe2S2/FFP/gs_seniority_fe2s2.ipynb`, and for the N2 14o one):
result caching, Li & Chan carves, open-shell patterns (local seniority sectors), CSF-window candidates.

Kept apart from utils_gs_sector_seclection_cheating.py on purpose: the cache key of every stored result includes the source of the
module that defines the cached function, so code added to that module would make every stored FCI, DMRG and truncation result stale.
"""
from __future__ import annotations

import contextlib
import hashlib
import importlib.metadata
import io
import os
import sys
import time
from collections.abc import Callable
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd
import pyscf
import scipy.sparse as sparse
from pyscf import mcscf, tools
from pyscf.fci import cistring

REPOSITORY = Path(__file__).resolve().parents[3]
IMPORTED_AT = globals().get('IMPORTED_AT', time.time())   # the first import of this module; kept across importlib.reload
CHEMICAL_ACCURACY_MHA = 1.5936   # 1 kcal/mol; the notebooks' chemical_accuracy_mha and the background driver's target
FE2S2_DAVIDSON_SETTINGS = dict(max_space=16, max_cycle=1000, max_memory=12000)   # davidson_settings of gs_seniority_fe2s2.ipynb

from first_excited_singlet import first_excited_singlet
from utils_gs_sector_seclection_cheating import seniority_truncated_ground_state


def cached_result(function: Callable, fcidump: Path, *arguments, cache_directory: Path, keep: int | None = None,
                  compute_if_missing: bool = True, **keyword_arguments) -> list[np.ndarray] | None:
    """``function(absolute FCIDUMP path, *arguments, **keyword_arguments)[:keep]``, stored in ``cache_directory`` once per (FCIDUMP content,
    source of the function's module, PySCF and block2 versions, call) and read back in order as arrays; None when it is not stored and
    ``compute_if_missing`` is False. Array arguments enter the key by content (numpy's repr shortens large arrays), every other argument by
    its repr; ``cache_directory`` and ``compute_if_missing`` do not enter it. Raises if any repository module loaded in this process changed
    on disk after this module was first imported (`stale_repository_modules`): the key holds the source on disk, while the code in memory,
    of the function or of what it calls, may be older.
    """
    if stale := stale_repository_modules():
        raise RuntimeError(f'changed on disk after this process imported them: {stale}; restart (kernel or script) before caching')
    module_file = Path(sys.modules[function.__module__].__file__)

    def key_part(value):
        return hashlib.sha256(np.ascontiguousarray(value).tobytes()).hexdigest() if isinstance(value, np.ndarray) else value
    source = module_file.read_bytes()
    call = (function.__qualname__, tuple(key_part(value) for value in arguments),
            sorted((name, key_part(value)) for name, value in keyword_arguments.items()), keep, pyscf.__version__,
            importlib.metadata.version('block2'))
    key = hashlib.sha256(fcidump.read_bytes() + source + repr(call).encode()).hexdigest()[:16]
    path = cache_directory / f'{function.__name__}_{key}.npz'
    if not path.exists():
        if not compute_if_missing:
            return None
        results = function(str(fcidump.resolve()), *arguments, **keyword_arguments)[:keep]
        cache_directory.mkdir(exist_ok=True)
        temporary = path.with_name(f'.{path.name}.{os.getpid()}.tmp')
        with open(temporary, 'wb') as handle:
            np.savez(handle, *results)
        os.replace(temporary, path)
    with np.load(path) as data:
        return [data[f'arr_{index}'] for index in range(len(data.files))]


def stale_repository_modules() -> list[str]:
    """Source files (.py) of the repository's modules loaded in this process, this one excepted (it defines no cached function), whose mtime
    is after this module's first import. Modules imported before it (a notebook may import utils_gs_sector_seclection_cheating first)
    are checked from that time on."""
    stale = []
    for module in list(sys.modules.values()):
        file = getattr(module, '__file__', None)
        if not file or getattr(module, '__name__', None) == __name__:
            continue
        path = Path(file).resolve()
        if path.suffix == '.py' and path.is_file() and REPOSITORY in path.parents and '.venv' not in path.parts \
                and path.stat().st_mtime > IMPORTED_AT:
            stale.append(str(path))
    return stale


def carve_from_li_chan(li_chan_fcidump: Path, target: Path, active_orbitals: list[int]) -> None:
    """CASCI freeze in the orbitals of the Li & Chan (30e,20o) FCIDUMP: the orbitals not picked stay doubly occupied and go into h1 and
    ECORE (no CI solve), written to ``target`` atomically."""
    mean_field = tools.fcidump.to_scf(str(li_chan_fcidump))
    mean_field.mol.verbose = 0
    mean_field.mo_coeff = np.eye(mean_field.mol.nao)
    n_active_electrons = mean_field.mol.nelectron - 2 * (mean_field.mol.nao - len(active_orbitals))
    casci = mcscf.CASCI(mean_field, len(active_orbitals), n_active_electrons)
    sorted_orbitals = casci.sort_mo(active_orbitals, base=0)
    h1, ecore = casci.get_h1eff(sorted_orbitals)
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_name(f'.{target.name}.{os.getpid()}.tmp')
    tools.fcidump.from_integrals(str(temporary), h1, casci.get_h2eff(sorted_orbitals), len(active_orbitals), n_active_electrons,
                                 nuc=ecore, ms=0)
    os.replace(temporary, target)


def largest_seniority(norb: int, nelec: tuple[int, int]) -> int:
    """The most singly occupied orbitals a determinant can have: min(N, 2 norb - N)."""
    return min(sum(nelec), 2 * norb - sum(nelec))


def open_shell_bitmasks(norb: int, nelec: tuple[int, int]) -> np.ndarray:
    """Bitmask of the singly occupied orbitals (alpha string XOR beta string) of every determinant, shaped like a PySCF CI vector."""
    return cistring.make_strings(range(norb), nelec[0])[:, None] ^ cistring.make_strings(range(norb), nelec[1])[None, :]


def pattern_seniorities(norb: int) -> np.ndarray:
    """The seniority (number of open shells) of every open-shell bitmask 0 .. 2^norb - 1."""
    return np.array([bin(pattern).count('1') for pattern in range(1 << norb)])


def window_candidates(norb: int, n_electrons: int, sizes) -> list[tuple[int, int]]:
    """``(lowest, size)`` of every contiguous CSF window [lowest, lowest + size - 1] whose electron count N - 2 lowest fits in it."""
    return [(lowest, size) for size in sizes for lowest in range(norb - size + 1) if 0 <= n_electrons - 2 * lowest <= 2 * size]


def effective_cap(n_electrons: int, lowest: int, size: int, cap: int) -> int:
    """The most open shells a window can hold: its electrons, or its empty spin-orbital slots; pair rotations keep the seniority."""
    window_electrons = n_electrons - 2 * lowest
    return min(cap, window_electrons, 2 * size - window_electrons)


def ucsf_states(n_electrons: int, lowest: int, size: int, cap: int) -> int:
    """UCSF states of a window, one per open-shell pattern: C(size, Omega) for every allowed seniority that fits the window's electrons."""
    window_electrons = n_electrons - 2 * lowest
    return sum(comb(size, omega) for omega in range(0, effective_cap(n_electrons, lowest, size, cap) + 1, 2)
               if (window_electrons - omega) // 2 <= size - omega)


# Local seniority sectors ("UCSF sectors" in the notebooks: one UCSF state of the sampler lives in each). A local seniority sector is a
# joint eigenspace of every omega_p: an open-shell pattern P, the set of singly
# occupied orbitals (the bitmask alpha string XOR beta string); where the doubly occupied pairs sit is left free. Patterns are indexed by
# their bitmask 0 .. 2^norb - 1 throughout.

def pattern_weights(civec: np.ndarray, norb: int, nelec: tuple[int, int]) -> np.ndarray:
    """w_P = sum of |c_D|^2 over the determinants D with open-shell pattern P, for every bitmask P (zero for impossible patterns)."""
    return np.bincount(open_shell_bitmasks(norb, nelec).ravel(), weights=np.ravel(civec) ** 2, minlength=1 << norb)


def representative_double_occupations(norb: int, nelec: tuple[int, int], patterns: np.ndarray) -> np.ndarray:
    """Bitmask of the doubly occupied orbitals of each pattern's representative (the UCSF state before pair rotations): the (N - Omega) / 2 lowest-index orbitals outside
    the pattern, as `main.CSFs(..., l_pair_ex=False)` places them."""
    pairs = (sum(nelec) - pattern_seniorities(norb)[patterns]) // 2
    free = [[p for p in range(norb) if not pattern >> p & 1] for pattern in patterns.tolist()]
    return np.array([sum(1 << p for p in orbitals[:n_pairs]) for orbitals, n_pairs in zip(free, pairs.tolist())], dtype=np.int64)


def representative_configuration_weights(civec: np.ndarray, norb: int, nelec: tuple[int, int]) -> np.ndarray:
    """Weight of each pattern's representative spatial configuration (its open shells, pairs in the lowest free orbitals, any spins),
    for every bitmask P."""
    alpha, beta = cistring.make_strings(range(norb), nelec[0]), cistring.make_strings(range(norb), nelec[1])
    open_shells, doubles = alpha[:, None] ^ beta[None, :], alpha[:, None] & beta[None, :]
    patterns = np.unique(open_shells)
    representative = np.zeros(1 << norb, dtype=np.int64)
    representative[patterns] = representative_double_occupations(norb, nelec, patterns)
    on_representative = doubles == representative[open_shells]
    return np.bincount(open_shells[on_representative], weights=np.asarray(civec)[on_representative] ** 2, minlength=1 << norb)


def representative_csfs(norb: int, nelec: tuple[int, int]) -> tuple[np.ndarray, sparse.csc_matrix]:
    """``(patterns, basis)``: the CSFs the sampler draws from, one per open-shell pattern (`main.CSFs` over all orbitals, every seniority,
    ``l_pair_ex=False``: pairs in the lowest free orbitals; ``l_single_spin_coupling=True``: the first genealogical coupling), as the
    columns of ``basis`` in PySCF's determinant order (row alpha address * number of beta strings + beta address); ``patterns`` holds
    each column's open-shell bitmask. Their supports are disjoint, so the columns are orthonormal."""
    from main import CSFs   # main.py at the repository root

    if nelec[0] != nelec[1]:
        raise ValueError(f'the sampled CSFs are singlets; got nelec={nelec}')
    with contextlib.redirect_stdout(io.StringIO()):   # utilcsf prints its progress
        csfs, somo_dmo = CSFs(norb, sum(nelec), 0, norb - 1, largest_seniority(norb, nelec), l_pair_ex=False, l_single_spin_coupling=True)
    powers, n_strings = 1 << np.arange(norb), cistring.num_strings(norb, nelec[0])
    rows, columns, values = [], [], []
    for column, (onvecs, _, coefficients) in enumerate(csfs):
        onvecs = np.asarray(onvecs, dtype=np.int64).reshape(len(coefficients), 2 * norb)
        alpha, beta = onvecs[:, 0::2], onvecs[:, 1::2]   # interleaved spin orbitals: 2p up, 2p+1 down
        alpha_above = np.cumsum(alpha[:, ::-1], axis=1)[:, ::-1] - alpha   # alpha electrons in orbitals above p
        sign = 1 - 2 * ((beta * alpha_above).sum(axis=1) % 2)   # reordering to PySCF's (alpha string, beta string)
        rows.append(cistring.strs2addr(norb, nelec[0], alpha @ powers) * n_strings + cistring.strs2addr(norb, nelec[1], beta @ powers))
        columns.append(np.full(len(coefficients), column))
        values.append(sign * np.asarray(coefficients, dtype=float))
    basis = sparse.csc_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns))), shape=(n_strings ** 2, len(csfs)))
    patterns = np.array([sum(1 << p for p in somo) for somo, _ in somo_dmo], dtype=np.int64)
    return patterns, basis


def leading_pattern_order(weights: np.ndarray, patterns: np.ndarray, relative_tolerance: float = 1e-4,
                          absolute_tolerance: float = 1e-14) -> tuple[np.ndarray, np.ndarray]:
    """``(order, cuts)``: the possible ``patterns`` by descending weight (ties by bitmask), and the numbers of leading patterns k at
    which the order may be cut, the ends of tie groups, so that k never splits patterns of equal weight. A group holds the patterns within
    ``relative_tolerance`` of its first (largest) weight, or within ``absolute_tolerance`` of it (numerical zeros). The FCI vectors are
    converged to a residual of about 1e-6, so symmetry-equivalent weights agree only to about 3e-5 relative. The last cut is every pattern."""
    order = patterns[np.lexsort((patterns, -weights[patterns]))]
    sorted_weights = weights[order]
    group_ends, first = [], 0
    for index in range(1, len(order)):
        if sorted_weights[first] - sorted_weights[index] > max(relative_tolerance * sorted_weights[first], absolute_tolerance):
            group_ends.append(index)
            first = index
    return order, np.array(group_ends + [len(order)], dtype=np.int64)


def leading_pattern_error(cached: Callable, fcidump: Path, order: np.ndarray, norb: int, nelec: tuple[int, int], fci_energy: float,
                          compute_if_missing: bool, **solver_settings) -> Callable[[int], float | None]:
    """``error(k)``: E_k - E_FCI in mHa, E_k the lowest singlet of H projected onto the determinants of the first k patterns of
    ``order`` (`seniority_truncated_ground_state` through ``cached``, so the cache key is that of the helper module); None when the solve
    is not stored and ``compute_if_missing`` is False."""
    def error(k: int) -> float | None:
        allowed = np.zeros(1 << norb, dtype=bool)
        allowed[order[:k]] = True
        result = cached(seniority_truncated_ground_state, fcidump, largest_seniority(norb, nelec), keep=1, open_shell_patterns=allowed,
                        compute_if_missing=compute_if_missing, **solver_settings)
        return None if result is None else 1e3 * (float(result[0]) - fci_energy)
    return error


def fewest_leading_patterns(error: Callable[[int], float | None], cuts: np.ndarray, missing_weight: np.ndarray, target_mha: float,
                            bracket_thresholds=tuple(10.0 ** -np.arange(1, 9))) -> tuple[int | None, dict[int, float]]:
    """``(k, errors)``: the fewest leading patterns k among ``cuts`` with ``error(k) <= target_mha``, and every error evaluated
    (k -> mHa). The spaces are nested, so the error does not increase with k: bracket at the first cuts whose missing FCI weight
    (``missing_weight``, one per cut) falls below each threshold, then bisect between cuts. The last cut is every pattern, the whole
    space, error 0 without a solve. k is None when ``error`` returns None (a solve not stored) before the search ends."""
    errors = {int(cuts[-1]): 0.0}

    def error_at(index: int) -> float | None:
        k = int(cuts[index])
        if k not in errors:
            value = error(k)
            if value is None:
                return None
            errors[k] = value
        return errors[k]

    lower, upper = -1, len(cuts) - 1   # error above the target at cut index lower (-1: no pattern), at most the target at upper
    for threshold in bracket_thresholds:
        index = int(np.argmax(missing_weight <= threshold))
        if missing_weight[index] > threshold or not lower < index < upper:
            continue
        value = error_at(index)
        if value is None:
            return None, errors
        if value <= target_mha:
            upper = index
            break
        lower = index
    while upper - lower > 1:
        middle = (lower + upper) // 2
        value = error_at(middle)
        if value is None:
            return None, errors
        lower, upper = (lower, middle) if value <= target_mha else (middle, upper)
    return int(cuts[upper]), errors


def log_spaced_cuts(cuts: np.ndarray, number: int = 24) -> np.ndarray:
    """About ``number`` cuts spread evenly in log k (the first cut at or above each point of a geometric grid from 1 to every pattern),
    for an error-against-k curve on top of the bisection points."""
    return np.unique(cuts[np.searchsorted(cuts, np.geomspace(1, cuts[-1], number))])


def search_leading_patterns(cached: Callable, fcidump: Path, order_weights: np.ndarray, fci_weights: np.ndarray, norb: int,
                            nelec: tuple[int, int], fci_energy: float, compute: bool, target_mha: float, curve: bool = True,
                            **solver_settings) -> tuple[np.ndarray, np.ndarray, int | None, dict[int, float], set[int]]:
    """``(order, cuts, k, errors, searched)`` of one order (patterns by ``order_weights``, both weight arrays indexed by bitmask): the
    fewest leading patterns k within ``target_mha`` (`fewest_leading_patterns`, bracketed on the missing FCI weight), every error solved
    (k -> mHa), and the k the search itself solved; with ``curve``, also the `log_spaced_cuts` (the whole space is never solved: error 0).
    The one place the notebooks and the background driver build these calls, so both hit the same cache entries."""
    possible = np.unique(open_shell_bitmasks(norb, nelec))
    order, cuts = leading_pattern_order(order_weights, possible)
    error = leading_pattern_error(cached, fcidump, order, norb, nelec, fci_energy, compute, **solver_settings)
    k, errors = fewest_leading_patterns(error, cuts, 1 - np.cumsum(fci_weights[order])[cuts - 1], target_mha)
    searched = set(errors)
    if curve:
        for curve_k in log_spaced_cuts(cuts).tolist():
            if curve_k not in errors and (value := error(curve_k)) is not None:
                errors[curve_k] = value
    return order, cuts, k, errors, searched


def first_excited_singlet_gap(cached: Callable, fcidump: Path, civec: np.ndarray, fci_energy: float, compute: bool,
                              **solver_settings) -> float:
    """E_1 - E_FCI in mHa (`first_excited_singlet` through ``cached``; NaN when not stored and ``compute`` is False). The solver keeps its
    own Davidson defaults: only ``max_memory`` of ``solver_settings`` is passed on."""
    settings = {name: value for name, value in solver_settings.items() if name == 'max_memory'}
    excited = cached(first_excited_singlet, fcidump, civec, compute_if_missing=compute, **settings)
    return np.nan if excited is None else 1e3 * (float(excited[0]) - fci_energy)


def local_seniority_sectors(label: str, fcidump: Path, cached: Callable, civec: np.ndarray, fci_energy: float, norb: int,
                            nelec: tuple[int, int], dmrg_vectors: dict[int, np.ndarray], order_bond_dimension: int, compute: bool,
                            target_mha: float, **solver_settings) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Local seniority sectors (open-shell patterns) of one system: ``(patterns, errors, summary)``.

    ``patterns``: one row per possible pattern, with, for the FCI state and each DMRG state (``dmrg_vectors``, bond dimension -> CI
    vector): its weight w_P, its share of its global sector w_P / w_Omega(P), the weight of its representative configuration (open shells,
    pairs in the lowest free orbitals, any spins: the determinants the unrotated UCSF state covers) and its overlap with the one CSF
    `main.CSFs` builds for it; and, for the two orders (FCI weight, and the weight in the DMRG state at ``order_bond_dimension``), the
    pattern's rank, tie group, and the FCI weight, representative configuration weight and CSF overlap of the patterns up to its rank.
    ``errors``: one row per (order, k) solved: E_k - E_FCI of the first k patterns (k at tie-group ends), from the bisection for the
    fewest patterns within ``target_mha`` and from a log-spaced curve, with the gap lower bound at k.
    ``summary``: one row of system-level numbers (counts, k at cumulative weights, the fewest patterns per order, the gap and its bound).
    Solves go through ``cached``; with ``compute`` False only stored solves are used (the bisection stops at the first missing one)."""
    open_shells = open_shell_bitmasks(norb, nelec)
    possible = np.unique(open_shells)
    omega = pattern_seniorities(norb)[possible]
    determinant_counts = np.bincount(open_shells.ravel(), minlength=1 << norb)
    csf_patterns, basis = representative_csfs(norb, nelec)
    if not np.array_equal(np.sort(csf_patterns), possible):
        raise RuntimeError(f'{label}: main.CSFs does not return exactly one CSF per possible open-shell pattern')
    column = np.zeros(1 << norb, dtype=np.int64)
    column[csf_patterns] = np.arange(len(csf_patterns))
    basis = basis[:, column[possible]]   # one column per possible pattern, in the order of ``possible``
    doubles = representative_double_occupations(norb, nelec, possible)
    orbital_list = lambda mask: ' '.join(str(p) for p in range(norb) if mask >> p & 1)
    patterns = pd.DataFrame({'system': label, 'UCSF sector bitmask': possible, 'open-shell orbitals': [orbital_list(m) for m in possible.tolist()],
                             'Ω': omega, 'determinants': determinant_counts[possible],
                             'representative doubly occupied orbitals': [orbital_list(m) for m in doubles.tolist()]})
    states = {'FCI': civec} | {f'DMRG BD={bond_dimension}': vector for bond_dimension, vector in dmrg_vectors.items()}
    for name, state in states.items():
        state = np.asarray(state).reshape(open_shells.shape)
        weights = pattern_weights(state, norb, nelec)[possible]
        sector_weights = np.bincount(omega, weights=weights)
        patterns[f'{name} weight'] = weights
        patterns[f'{name} weight / sector weight'] = np.divide(weights, sector_weights[omega], out=np.full(len(weights), np.nan),
                                                               where=sector_weights[omega] > 0)
        patterns[f'{name} representative configuration weight'] = representative_configuration_weights(state, norb, nelec)[possible]
        patterns[f'{name} representative CSF overlap'] = (basis.T @ state.ravel()) ** 2

    fci_weights = np.zeros(1 << norb)
    fci_weights[possible] = patterns['FCI weight'].to_numpy()
    csf_overlaps, configuration_weights = np.zeros(1 << norb), np.zeros(1 << norb)
    csf_overlaps[possible] = patterns['FCI representative CSF overlap'].to_numpy()
    configuration_weights[possible] = patterns['FCI representative configuration weight'].to_numpy()
    greedy_weight = np.cumsum(np.sort(fci_weights[possible])[::-1])   # the most FCI weight any k patterns hold
    gap_mha = first_excited_singlet_gap(cached, fcidump, civec, fci_energy, compute, **solver_settings)
    lower_bound = gap_mha * (1 - greedy_weight)   # no k patterns have an error below lower_bound[k - 1]
    summary = {'system': label, 'determinants': int(open_shells.size), 'UCSF sectors': len(possible),
               'UCSF sectors with FCI weight > 1e-12': int((fci_weights[possible] > 1e-12).sum())}
    for fraction in (0.9, 0.99, 0.999, 0.9999):
        summary[f'k for FCI weight {fraction}'] = min(int(np.searchsorted(greedy_weight, fraction) + 1), len(possible))
    for name in states:
        summary[f'Σ representative configuration weight, {name}'] = float(patterns[f'{name} representative configuration weight'].sum())
        summary[f'Σ representative CSF overlap, {name}'] = float(patterns[f'{name} representative CSF overlap'].sum())
    for name in list(states)[1:]:   # a low-bond-dimension MPS can have exactly zero weight on patterns FCI needs
        support = patterns[f'{name} weight'].to_numpy() > 1e-12
        summary[f'UCSF sectors with {name} weight > 1e-12'] = int(support.sum())
        summary[f'FCI weight outside the {name} support'] = float(fci_weights[possible][~support].sum())
    summary |= {'gap E₁ − E₀ (mHa)': gap_mha,
                'k lower bound': int(np.argmax(lower_bound <= target_mha) + 1) if (lower_bound <= target_mha).any() else np.nan}

    error_rows = []
    for order_name, state in [('FCI', civec), (f'DMRG BD={order_bond_dimension}', dmrg_vectors[order_bond_dimension])]:
        order, cuts, k, errors, searched = search_leading_patterns(cached, fcidump, pattern_weights(np.ravel(state), norb, nelec),
                                                                   fci_weights, norb, nelec, fci_energy, compute, target_mha,
                                                                   **solver_settings)
        if k is None:
            print(f'{label}, {order_name} order: the search needs solves that are not stored (compute off); fewest k is missing',
                  file=sys.stderr)
        rank = np.zeros(1 << norb, dtype=np.int64)
        rank[order] = np.arange(1, len(order) + 1)
        kept_weight, kept_csf_overlap = np.cumsum(fci_weights[order]), np.cumsum(csf_overlaps[order])
        kept_configuration_weight = np.cumsum(configuration_weights[order])
        kept_determinants = np.cumsum(determinant_counts[order])
        patterns[f'{order_name} order: rank'] = rank[possible]
        patterns[f'{order_name} order: tie group'] = np.searchsorted(cuts, rank[possible]) + 1
        patterns[f'{order_name} order: FCI weight up to this rank'] = kept_weight[rank[possible] - 1]
        patterns[f'{order_name} order: representative configuration weight up to this rank'] = kept_configuration_weight[rank[possible] - 1]
        patterns[f'{order_name} order: representative CSF overlap up to this rank'] = kept_csf_overlap[rank[possible] - 1]
        for point_k, value in sorted(errors.items()):
            error_rows.append({'system': label, 'order': order_name, 'k': point_k, 'tie groups': int(np.searchsorted(cuts, point_k) + 1),
                               'determinants': int(kept_determinants[point_k - 1]), 'FCI weight kept': float(kept_weight[point_k - 1]),
                               'representative configuration weight kept': float(kept_configuration_weight[point_k - 1]),
                               'representative CSF overlap kept': float(kept_csf_overlap[point_k - 1]), 'error (mHa)': value,
                               'point': 'search' if point_k in searched else 'curve', 'gap lower bound (mHa)': float(lower_bound[point_k - 1])})
        previous = None if k is None else max((point_k for point_k in errors if point_k < k), default=None)
        summary |= {f'{order_name} order: tie groups': len(cuts), f'{order_name} order: fewest k': k,
                    # False: no proper subset reached the target, k is the whole space (error 0 by construction, not solved)
                    f'{order_name} order: target reached below the whole space': None if k is None else k < len(possible),
                    f'{order_name} order: determinants at k': None if k is None else int(kept_determinants[k - 1]),
                    f'{order_name} order: FCI weight at k': None if k is None else float(kept_weight[k - 1]),
                    f'{order_name} order: error at k (mHa)': None if k is None else errors[k],
                    f'{order_name} order: previous cut': previous,
                    f'{order_name} order: error at previous cut (mHa)': None if previous is None else errors[previous]}
    return patterns, pd.DataFrame(error_rows), summary


def sector_pattern_counts(patterns: pd.DataFrame, state: str = 'FCI', fraction: float = 0.99) -> pd.DataFrame:
    """Per system and global sector Omega: '<n> / <N>', the fewest patterns of the sector holding ``fraction`` of its weight in ``state``,
    of the N patterns the sector has."""
    def count(group: pd.DataFrame) -> str:
        shares = np.sort(group[f'{state} weight / sector weight'].fillna(0).to_numpy())[::-1]
        needed = '—' if shares.sum() == 0 else int(np.searchsorted(np.cumsum(shares), fraction * shares.sum()) + 1)
        return f'{needed} / {len(group)}'
    return patterns.groupby(['system', 'Ω'], sort=False).apply(count, include_groups=False).unstack('Ω')


SENIORITY_COLORS = {0: '#2a78d6', 2: '#eb6834', 4: '#1baf7a', 6: '#eda100', 8: '#e87ba4', 10: '#008300', 12: '#4a3aa7', 14: '#e34948'}
FRAME_COLORS = ['#2a78d6', '#eb6834']   # the systems of an overlay panel, in order (e.g. HF or CASSCF, then DMRG-rotated)
NEUTRAL_COLOR = '#6b6b6b'   # reference lines


def _panels(layout: list[list]) -> tuple:
    """``(figure, panels)`` with ``panels``: title -> (axes, system labels). ``layout`` is rows of panels; a panel is None (empty), a system
    label, or ``(title, [system labels])`` to overlay several systems (e.g. frames of one Hamiltonian) in one panel."""
    import matplotlib.pyplot as plt
    columns = max(len(row) for row in layout)
    fig, axes = plt.subplots(len(layout), columns, figsize=(4.2 * columns, 3.4 * len(layout)), squeeze=False)
    panels = {}
    for row, entries in enumerate(layout):
        for column in range(columns):
            entry = entries[column] if column < len(entries) else None
            if entry is None:
                axes[row, column].set_visible(False)
                continue
            title, systems = (entry, [entry]) if isinstance(entry, str) else entry
            panels[title] = axes[row, column], list(systems)
            axes[row, column].set_title(title, fontsize=10)
            axes[row, column].grid(alpha=0.2)
    return fig, panels


def _series_name(title: str, system: str) -> str:
    """The legend name of a system in a panel: its label without the panel title ('' when the panel holds that system alone)."""
    return system[len(title):].strip() if system.startswith(title) else system


def plot_missing_weight(patterns: pd.DataFrame, layout: list[list], legend_names: dict[str, str] | None = None) -> None:
    """Per panel and system, along the FCI order: the FCI weight missing from the first k patterns (solid) and from their representative
    configurations (dash-dot); one colour per system of an overlay panel, named in the legend by ``legend_names`` (system -> legend text;
    default: the label without the panel title), the line styles listed once; a vertical line marks all patterns."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    fig, panels = _panels(layout)
    for title, (ax, systems) in panels.items():
        handles = []
        for color, system in zip(FRAME_COLORS, systems):
            g = patterns[patterns.system == system].sort_values('FCI order: rank')
            k = np.arange(1, len(g) + 1)
            for kept, style in [('FCI weight', '-'), ('representative configuration weight', '-.')]:
                cumulative = g[f'FCI order: {kept} up to this rank'].to_numpy()
                ax.loglog(k, (1 - cumulative).clip(min=1e-16), style, color=color, lw=2)
            handles.append(Line2D([], [], color=color, lw=2, label=(legend_names or {}).get(system, _series_name(title, system)) or 'FCI order'))
        handles += [Line2D([], [], color=NEUTRAL_COLOR, lw=2, ls='-', label='UCSF sectors'),
                    Line2D([], [], color=NEUTRAL_COLOR, lw=2, ls='-.', label='their representative configurations')]
        total = int((patterns.system == systems[0]).sum())
        ax.axvline(total, color=NEUTRAL_COLOR, lw=1, ls='--')
        handles.append(Line2D([], [], color=NEUTRAL_COLOR, lw=1, ls='--', label=f'all UCSF sectors ({total:,})'))
        ax.set(xlabel='k leading UCSF sectors (FCI order)', ylabel='missing FCI weight', ylim=(1e-16, 2))
        ax.legend(handles=handles, fontsize=8)
    fig.tight_layout()
    plt.show()


def plot_errors(errors: pd.DataFrame, patterns: pd.DataFrame, layout: list[list], target_mha: float,
                legend_names: dict[str, str] | None = None) -> None:
    """Per panel: E_k - E_FCI against k for one order (``errors`` holds one order: every solved k, bisection and curve alike), one colour per
    system of an overlay panel (named by ``legend_names`` as in `plot_missing_weight`), chemical accuracy, and a vertical line at all
    patterns (``patterns``: one row per system and pattern)."""
    import matplotlib.pyplot as plt
    fig, panels = _panels(layout)
    for title, (ax, systems) in panels.items():
        for color, system in zip(FRAME_COLORS, systems):
            h = errors[(errors.system == system) & (errors['error (mHa)'] > 1e-6)].sort_values('k')   # the whole space (error 0) is not drawn
            ax.loglog(h.k, h['error (mHa)'], 'o-', color=color, lw=2, ms=6, label=(legend_names or {}).get(system, _series_name(title, system)) or 'FCI order')
        total = int((patterns.system == systems[0]).sum())
        ax.axvline(total, color=NEUTRAL_COLOR, lw=1, ls='--', label=f'all UCSF sectors ({total:,})')
        ax.axhline(target_mha, color=NEUTRAL_COLOR, lw=0.8, ls=':', label='chemical accuracy')
        ax.set(xlabel='k leading UCSF sectors', ylabel='E_k − E_FCI (mHa)')
        ax.legend(fontsize=8)
    fig.tight_layout()
    plt.show()


def plot_representative_csf_overlaps(patterns: pd.DataFrame, layout: list[list]) -> None:
    """Per panel and system, one point per pattern P: its FCI weight w_P against the overlap of the FCI state with its unrotated
    representative CSF (not shown in the notebooks; the overlaps are in the patterns CSV)."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    zero = 1e-18   # weights below 1e-16 are drawn on this line
    fig, panels = _panels(layout)
    for title, (ax, systems) in panels.items():
        for system in systems:
            g = patterns[patterns.system == system]
            for omega, s in g.groupby('Ω'):
                x, y = (s[c].where(s[c] >= 1e-16, zero) for c in ('FCI weight', 'FCI representative CSF overlap'))
                ax.scatter(x, y, s=12, color=SENIORITY_COLORS.get(omega, NEUTRAL_COLOR), alpha=0.7, linewidths=0)
        ax.plot([zero, 1], [zero, 1], color=NEUTRAL_COLOR, lw=0.8, ls='--')
        ax.set(xscale='log', yscale='log', xlim=(zero / 3, 2), ylim=(zero / 3, 2), xlabel='w_P (FCI)', ylabel='|⟨CSF_P|Ψ_FCI⟩|²')
    omegas = sorted(patterns['Ω'].unique())
    handles = [Line2D([], [], color=SENIORITY_COLORS.get(o, NEUTRAL_COLOR), marker='o', ls='', label=f'Ω = {o}') for o in omegas]
    next(iter(panels.values()))[0].legend(handles=handles + [Line2D([], [], color=NEUTRAL_COLOR, ls='--', label='y = x')], fontsize=8)
    fig.tight_layout()
    plt.show()
