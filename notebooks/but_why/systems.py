"""The four 10-orbital systems, determinant keys, cache helpers, and readers of the stored SQuAD and HCI results.

A determinant is (alpha, beta), two integers whose bit p is set when orbital p of the FCIDUMP is occupied (PyCI's convention).
A set of determinants is one sorted uint64 array of keys, alpha << 32 | beta (at most 32 orbitals).
"""
from __future__ import annotations

import os
import re
import sys
from contextlib import contextmanager
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Callable, Iterator

import matplotlib
import numpy as np
import pandas as pd
from numpy.typing import ArrayLike

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from sqdlab import plots                                      # noqa: E402
from sqdlab.baselines import hci_state, seed_thresholds      # noqa: E402
from sqdlab.config import Study, load_study                  # noqa: E402
from sqdlab.config import System as StudySystem              # noqa: E402

CACHE = REPO / 'experiments/but_why_2026-12-18/cache_af_seed_one_determinant'    # owner, 2026-12-23: AF seed one determinant; old results in cache/
ALLOW_EXPENSIVE_COMPUTATION = False
KEY_SHIFT = np.uint64(32)
HEADLINE_BLOCK = 'highest_scored_state_gets_b_exact_pt_admission_above_1e_3_ha'


# Matplotlib settings of a fresh process; sqdlab.plots.grid changes them globally, so a figure depends on those drawn before it.
MATPLOTLIB_SETTINGS_AFTER_IMPORT = {key: value for key, value in matplotlib.rcParams.items()
                                    if key not in ('backend', 'backend_fallback', 'interactive')}


@contextmanager
def matplotlib_settings_of_a_fresh_process() -> Iterator[None]:
    """Inside the block, matplotlib's settings are those after import; the previous ones return after."""
    with matplotlib.rc_context(MATPLOTLIB_SETTINGS_AFTER_IMPORT):
        yield


class MissingCachedResult(LookupError):
    """A result that takes an hour or more is not in the cache and may not be computed."""


def require_expensive_computation(what: str) -> None:
    """Raise MissingCachedResult unless ALLOW_EXPENSIVE_COMPUTATION is True; ``what`` names the result."""
    if not ALLOW_EXPENSIVE_COMPUTATION:
        raise MissingCachedResult(f'{what} is not cached and takes an hour or more; set systems.ALLOW_EXPENSIVE_COMPUTATION = True to compute it')


def cached_arrays(name: str, compute: Callable[[], dict[str, np.ndarray]]) -> dict[str, np.ndarray]:
    """The arrays of ``compute()``, written once (atomically) to ``CACHE/<name>.npz`` and read from there."""
    target = CACHE / f'{name}.npz'
    if target.exists():
        with np.load(target, allow_pickle=False) as data:
            return {key: data[key] for key in data.files}
    result = {key: np.asarray(value) for key, value in compute().items()}
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_name(f'{target.name}.{os.getpid()}.tmp')
    with open(temporary, 'wb') as handle:
        np.savez(handle, **result)
    os.replace(temporary, target)
    return result


def cached_frame(name: str, compute: Callable[[], pd.DataFrame], string_columns: tuple[str, ...] = ()) -> pd.DataFrame:
    """The frame of ``compute()``, written once (atomically) to ``CACHE/<name>.csv`` and read from there; ``string_columns`` stay text."""
    target = CACHE / f'{name}.csv'
    if not target.exists():
        target.parent.mkdir(parents=True, exist_ok=True)
        temporary = target.with_name(f'{target.name}.{os.getpid()}.tmp')
        compute().to_csv(temporary, index=False)
        os.replace(temporary, target)
    return pd.read_csv(target, dtype={column: str for column in string_columns}, keep_default_na=False, na_values=[''], float_precision='round_trip')


# ── determinant keys ─────────────────────────────────────────────────────────────────────────────────────────────────────────────


def to_keys(alpha: ArrayLike, beta: ArrayLike) -> np.ndarray:
    """Sorted unique keys of the determinants (alpha[i], beta[i])."""
    alpha, beta = np.asarray(alpha, dtype=np.uint64), np.asarray(beta, dtype=np.uint64)
    return np.unique((alpha << KEY_SHIFT) | beta)


def from_keys(keys: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(alpha strings, beta strings) of the keys."""
    return keys >> KEY_SHIFT, keys & np.uint64(0xFFFFFFFF)


def product(alpha_strings: ArrayLike, beta_strings: ArrayLike) -> np.ndarray:
    """Keys of every (alpha, beta) with alpha among ``alpha_strings`` and beta among ``beta_strings``."""
    alpha, beta = np.unique(np.asarray(alpha_strings, dtype=np.uint64)), np.unique(np.asarray(beta_strings, dtype=np.uint64))
    return np.sort(((alpha[:, None] << KEY_SHIFT) | beta[None, :]).ravel())


def intersection_size(first: np.ndarray, second: np.ndarray) -> int:
    """Common determinants of two sorted key arrays (the smaller one is looked up in the larger)."""
    small, large = (first, second) if len(first) <= len(second) else (second, first)
    position = np.searchsorted(large, small)
    position[position == len(large)] = 0
    return int(np.count_nonzero(large[position] == small)) if len(large) else 0


def captured_weight(keys: np.ndarray, reference_keys: np.ndarray, reference_coefficients: np.ndarray) -> float:
    """Sum of c_i^2 of a reference state over the determinants of ``keys``; 1 minus this is what the set cannot represent."""
    position = np.searchsorted(reference_keys, keys)
    position[position == len(reference_keys)] = 0
    inside = reference_keys[position] == keys
    return float(np.sum(reference_coefficients[position[inside]] ** 2))


def open_shell_pattern(keys: np.ndarray) -> np.ndarray:
    """Orbitals occupied by exactly one electron, as a bit mask per determinant (alpha XOR beta)."""
    alpha, beta = from_keys(keys)
    return alpha ^ beta


def seniority(keys: np.ndarray) -> np.ndarray:
    """Number of singly occupied orbitals of each determinant."""
    return np.bitwise_count(open_shell_pattern(keys)).astype(int)


# ── the systems ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────


@dataclass(frozen=True)
class System:
    """One (10e,10o) system: Hamiltonian, study and report of its SQuAD runs, and their headline settings."""
    name: str
    label: str                                              # for figures, plain text
    fcidump: Path                                           # the file SQuAD's runs used
    nelec: tuple[int, int]
    norb: int
    study_path: Path
    report_dir: Path
    geometry: str                                           # key of the study's systems
    headline_shots_per_round: float                         # b
    headline_energy_lowering_threshold_hartree: float       # epsilon_1
    headline_sector_admission_threshold_squared_residual: float      # the run column's value; epsilon_2 = its square root, in Ha
    frame: str
    hci_seeds: tuple[str, ...]


def fcidump_orbital_count(path: Path) -> int:
    """NORB of the FCIDUMP header."""
    with open(path) as handle:
        return int(re.search(r'NORB\s*=\s*(\d+)', handle.readline()).group(1))


@lru_cache(maxsize=None)
def study_of(study_path: Path) -> Study:
    """The study, loaded once."""
    return load_study(study_path)


def study_system(system: System) -> StudySystem:
    """The study's own description of the system (spin, frames, antiferromagnetic blocks)."""
    return study_of(system.study_path).systems[system.geometry]


def hci_settings(system: System) -> dict:
    """The study's [benchmark.hci] table."""
    return dict(study_of(system.study_path).sections['benchmark']['hci'])


def build_system(name: str, study_path: Path, geometry: str) -> System:
    """A System from a study; the headline settings are the study's block ``HEADLINE_BLOCK``."""
    study = study_of(study_path)
    settings = study.sections['benchmark']['hci']
    (frame,) = settings['frames']
    (block,) = [block for block in study.sections['rounds_decided_during_the_run']['benchmark_after_every_round'] if block['name'] == HEADLINE_BLOCK]
    (shots_per_round,) = block['b_levels']
    fcidump = REPO / study.systems[geometry].fcidump(frame)
    return System(name=name, label=plots.system_title(study, geometry), fcidump=fcidump, nelec=study.systems[geometry].nelec, norb=fcidump_orbital_count(fcidump),
                  study_path=study_path, report_dir=Path(study.output_dir), geometry=geometry, headline_shots_per_round=float(shots_per_round),
                  headline_energy_lowering_threshold_hartree=float(block['held']['energy_lowering_threshold']),
                  headline_sector_admission_threshold_squared_residual=float(block['held']['admission_threshold']), frame=frame,
                  hci_seeds=tuple(sorted(settings['seeds'])))


N2_STUDY = REPO / 'studies/n2_10o_rounds_and_shots_decided_during_the_run_grid.toml'
FE2S2_STUDY = REPO / 'studies/fe2s2_10o_rounds_and_shots_decided_during_the_run_grid.toml'
SYSTEMS: dict[str, System]          # built on first access by __getattr__


def __getattr__(name: str) -> dict[str, System]:
    """Build SYSTEMS on first access: the studies need run folders that a checkout without run data lacks."""
    if name != 'SYSTEMS':
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    built = {
        'n2_1.10': build_system('n2_1.10', N2_STUDY, '1.10'),
        'n2_1.50': build_system('n2_1.50', N2_STUDY, '1.50'),
        'n2_2.50': build_system('n2_2.50', N2_STUDY, '2.50'),
        'fe2s2': build_system('fe2s2', FE2S2_STUDY, 'fe2s2'),
    }
    globals()['SYSTEMS'] = built
    return built


# ── exact state and spans (PyCI) ─────────────────────────────────────────────────────────────────────────────────────────────────


def exact_state(system: System, fcidump: Path | None = None, tolerance: float = 1e-10) -> dict:
    """Lowest root of the whole determinant space: keys, coefficients, total energy (Ha), cached; ``fcidump``: another frame."""
    import pyci
    path = system.fcidump if fcidump is None else fcidump

    def solve() -> dict[str, np.ndarray]:
        hamiltonian = pyci.hamiltonian(str(path))
        wfn = pyci.fullci_wfn(hamiltonian.nbasis, *system.nelec)
        wfn.add_all_dets()
        values, vectors = pyci.sparse_op(hamiltonian, wfn).solve(n=1, tol=tolerance)
        dets = wfn.to_det_array()
        keys = (dets[:, 0, 0].astype(np.uint64) << KEY_SHIFT) | dets[:, 1, 0].astype(np.uint64)
        order = np.argsort(keys)
        return dict(keys=keys[order], coefficients=vectors[0][order], energy=np.float64(values[0]))

    data = cached_arrays(f'exact_state_{path.stem}', solve)
    return dict(keys=data['keys'], coefficients=data['coefficients'], energy=float(data['energy']))


def span_energy(system: System, keys: np.ndarray, tolerance: float = 1e-10) -> float:
    """Total energy (Ha) of the lowest root of H, of any spin, in the span of the determinants ``keys`` (PyCI)."""
    import pyci
    hamiltonian = pyci.hamiltonian(str(system.fcidump))
    wfn = pyci.fullci_wfn(hamiltonian.nbasis, *system.nelec)
    for alpha, beta in zip(*(x.tolist() for x in from_keys(keys))):
        wfn.add_det([alpha, beta])
    return float(pyci.sparse_op(hamiltonian, wfn).solve(n=1, tol=tolerance)[0][0])


# ── SQuAD's stored runs ──────────────────────────────────────────────────────────────────────────────────────────────────────────


def geometry_label(value: object) -> str:
    """'1.10' for 1.1 or '1.10'; a name such as 'fe2s2' stays."""
    try:
        return f'{float(value):.2f}'
    except ValueError:
        return str(value)


def squad_headline_runs(system: System) -> pd.DataFrame:
    """One row per headline replicate: replicate, seed, E_ref (Ha), round_psi0_file (None if missing), run (key in round_metrics.csv)."""
    runs = pd.read_csv(next((system.report_dir / 'csv').glob('*round_runs.csv')))
    headline = runs[(runs.method == 'en') & (runs.amp_access == False) & (runs.shots_per_round_policy == 'fixed_shots_to_highest_scored_state')  # noqa: E712
                    & (runs.shots_per_round_policy_fixed_shots == system.headline_shots_per_round)
                    & np.isclose(runs.rounds_policy_energy_lowering_threshold, system.headline_energy_lowering_threshold_hartree, rtol=1e-6)
                    & np.isclose(runs.sector_admission_threshold, system.headline_sector_admission_threshold_squared_residual, rtol=1e-6)
                    & (runs.flat_sampling_within_each_state == False)].copy()  # noqa: E712
    headline = headline[headline.system.map(geometry_label) == geometry_label(system.geometry)]
    path = headline.history_file.str.replace('round_history_', 'round_psi0_').str.replace(r'\.csv$', '.npz', regex=True)
    headline['round_psi0_file'] = [REPO / p if (REPO / p).exists() else None for p in path]
    return headline[['replicate', 'seed', 'E_ref', 'round_psi0_file', 'run']].sort_values('replicate').reset_index(drop=True)


def squad_bag(path: str | Path, through_round: int | None = None) -> tuple[np.ndarray, int, int]:
    """(keys, round, bag size) of a round_psi0 file: the determinants drawn up to ``through_round`` (default: the last round)."""
    with np.load(path, allow_pickle=False) as data:
        rounds, sizes, drawn = data['round'], data['bag_size'], data['first_drawn_round']
        through = int(rounds[-1]) if through_round is None else int(through_round)
        keep = drawn <= through
        keys = to_keys(data['alpha_strings'][keep], data['beta_strings'][keep])
        return keys, through, int(sizes[list(rounds).index(through)])


# ── HCI ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────


def hci_thresholds(system: System, seed: str) -> list[float]:
    """The study's HCI thresholds (Ha) of ``seed``."""
    return seed_thresholds(hci_settings(system), seed)


def hci_set(system: System, seed: str, eps: float, fcidump: Path | None = None) -> dict:
    """keys, coefficients (aligned), energy (Ha) and dimension of one HCI run, cached; ``fcidump``: another frame."""
    path = system.fcidump if fcidump is None else fcidump

    def run() -> dict[str, np.ndarray]:
        state = hci_state(path, study_system(system), hci_settings(system), seed, eps)
        keys = (state['alpha'].astype(np.uint64) << KEY_SHIFT) | state['beta'].astype(np.uint64)
        order = np.argsort(keys)
        return dict(keys=keys[order], coefficients=state['coefficients'][order], energy=np.float64(state['energy']), dim=np.int64(state['dim']))

    data = cached_arrays(f'hci_sets/hci_{path.stem}_{seed}_eps{eps:.10g}', run)
    return dict(keys=data['keys'], coefficients=data['coefficients'], energy=float(data['energy']), dim=int(data['dim']))
