"""Tools for the exact-state seniority notebooks (`hamiltonians/Fe2S2/FFP/gs_seniority_fe2s2.ipynb`, and for the N2 14o one):
result caching, Li & Chan carves, open-shell patterns, CSF-window candidates.

Kept apart from utils_gs_sector_seclection_cheating.py on purpose: the cache key of every stored result includes the source of the
module that defines the cached function, so code added to that module would make every stored FCI, DMRG and truncation result stale.
"""
from __future__ import annotations

import hashlib
import importlib.metadata
import os
import sys
from collections.abc import Callable
from math import comb
from pathlib import Path

import numpy as np
import pyscf
from pyscf import mcscf, tools
from pyscf.fci import cistring


def cached_result(function: Callable, fcidump: Path, *arguments, cache_directory: Path, keep: int | None = None,
                  compute_if_missing: bool = True, **keyword_arguments) -> list[np.ndarray] | None:
    """``function(absolute FCIDUMP path, *arguments, **keyword_arguments)[:keep]``, stored in ``cache_directory`` once per (FCIDUMP content,
    source of the function's module, PySCF and block2 versions, call) and read back in order as arrays; None when it is not stored and
    ``compute_if_missing`` is False. Array arguments enter the key by content (numpy's repr shortens large arrays), every other argument by
    its repr; ``cache_directory`` and ``compute_if_missing`` do not enter it."""
    def key_part(value):
        return hashlib.sha256(np.ascontiguousarray(value).tobytes()).hexdigest() if isinstance(value, np.ndarray) else value
    source = Path(sys.modules[function.__module__].__file__).read_bytes()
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
