"""One open-shell sector at a time: its CSF, its place in the list of all sectors, its determinant count and its uid.

A sector is an open-shell pattern: the set of singly occupied spatial orbitals of a determinant, as a bit mask (bit p for
orbital p; utils_sample_reallocation_optimized.open_shell_masks). main.py's CSFs(l_single_spin_coupling=True) builds one CSF
for every sector of the requested seniorities, which enumerates them all. The functions here give the same objects for one
sector from its mask alone, so a run that admits sectors as it goes never lists the ones it does not use.
"""
from __future__ import annotations

from functools import lru_cache
from math import comb
from typing import Any, List, Sequence, Tuple

import numpy as np

from utilcsf import geneological_SD_CSF
from utils_ferm import get_on_idx


def sector_orbitals(mask: int) -> Tuple[int, ...]:
    """The singly occupied orbitals of a sector, ascending."""
    return tuple(p for p in range(int(mask).bit_length()) if int(mask) >> p & 1)


def _window(n_spatialmo: int, nelec: int, actmo_start: int, actmo_end: int, mask: int) -> Tuple[List[int], int, Tuple[int, ...]]:
    """(active orbitals, electron pairs outside the open shells, the sector's open shells), checked against the CSF window."""
    active = list(range(actmo_start, actmo_end + 1))
    open_shells = sector_orbitals(mask)
    n_active_electrons = nelec - 2 * actmo_start
    if not set(open_shells) <= set(active):
        raise ValueError(f"sector {open_shells} has an open shell outside the CSF window [{actmo_start}, {actmo_end}]")
    n_paired = n_active_electrons - len(open_shells)
    if n_paired < 0 or n_paired % 2 or n_paired // 2 > len(active) - len(open_shells) or len(open_shells) % 2:
        raise ValueError(f"sector {open_shells} cannot hold {n_active_electrons} electrons as a singlet in {len(active)} orbitals")
    return active, n_paired // 2, open_shells


@lru_cache(maxsize=None)
def _first_singlet_coupling(n_open_shells: int) -> Any:
    """The first genealogical singlet coupling of ``n_open_shells`` open shells ([spin-orbital occupations, _, coefficients]),
    built once per seniority and shared by every sector of it, as generate_CASCI_space shares it."""
    return geneological_SD_CSF(n_open_shells // 2, n_open_shells // 2, False)[0]


def sector_csf(mask: int, n_spatialmo: int, nelec: int, actmo_start: int, actmo_end: int) -> Tuple[Any, Any]:
    """(CSF, [open shells, doubly occupied orbitals]) of one sector: the entries utilcsf.generate_CASCI_space
    (S = 0, l_pair_ex=False, l_single_spin_coupling=True) lists for it. The CSF is the first genealogical spin coupling of
    the open shells over the lowest-index doubly occupied orbitals left; [occupation vectors, decimals, coefficients]."""
    active, n_doubly, open_shells = _window(n_spatialmo, nelec, actmo_start, actmo_end, mask)
    core = np.zeros([2 * n_spatialmo])
    core[0:2 * actmo_start] = 1.0
    doubly = tuple(orbital for orbital in active if orbital not in open_shells)[:n_doubly]
    for orbital in doubly:
        core[2 * orbital:2 * orbital + 2] = 1.0
    if not open_shells:
        return [[core], [get_on_idx(core)], np.ones(1)], [open_shells, doubly]
    prototype = _first_singlet_coupling(len(open_shells))
    occupations = []
    for spins in prototype[0]:
        occupation = core.copy()
        for k, orbital in enumerate(open_shells):
            occupation[2 * orbital:2 * orbital + 2] = spins[2 * k:2 * k + 2]
        occupations.append(occupation)
    return [occupations, [get_on_idx(occupation) for occupation in occupations], prototype[2]], [open_shells, doubly]


def sector_rank(mask: int, n_spatialmo: int, nelec: int, actmo_start: int, actmo_end: int, seniorities: Sequence[int]) -> int:
    """The sector's position in the list generate_CASCI_space builds for ``seniorities`` (in that order; within one
    seniority the open-shell sets in itertools.combinations order). It is the i of main.py's uid ``ucsf_<i>`` and of the
    per-state random stream default_rng([seed, round, i])."""
    active, _, open_shells = _window(n_spatialmo, nelec, actmo_start, actmo_end, mask)
    seniorities = list(seniorities)
    if len(open_shells) not in seniorities:
        raise ValueError(f"sector {open_shells} has seniority {len(open_shells)}, not one of {seniorities}")
    n, k = len(active), len(open_shells)
    rank = sum(comb(n, s) for s in seniorities[:seniorities.index(k)])
    previous = -1
    for i, orbital in enumerate(open_shells):
        position = orbital - actmo_start
        rank += sum(comb(n - 1 - j, k - 1 - i) for j in range(previous + 1, position))
        previous = position
    return rank


def sector_at_rank(rank: int, n_spatialmo: int, nelec: int, actmo_start: int, actmo_end: int, seniorities: Sequence[int]) -> int:
    """sector_rank's inverse: the mask of the sector at that position."""
    n = actmo_end - actmo_start + 1
    for k in seniorities:
        if rank < comb(n, k):
            break
        rank -= comb(n, k)
    else:
        raise ValueError(f"no sector at that rank among the seniorities {list(seniorities)} of {n} orbitals")
    mask, position = 0, 0
    for i in range(k):
        while rank >= comb(n - 1 - position, k - 1 - i):
            rank -= comb(n - 1 - position, k - 1 - i)
            position += 1
        mask |= 1 << (actmo_start + position)
        position += 1
    return mask


def sector_determinant_count(mask: int, n_spatialmo: int, nelec: int, actmo_start: int, actmo_end: int) -> int:
    """How many M_s = 0 determinants of the CSF window have this open-shell pattern: the spin arrangements of the open
    shells times the placements of the electron pairs. A UCSF over every pair rotation lists them all."""
    active, n_doubly, open_shells = _window(n_spatialmo, nelec, actmo_start, actmo_end, mask)
    return comb(len(open_shells), len(open_shells) // 2) * comb(len(active) - len(open_shells), n_doubly)


def sector_uid(mask: int, n_spatialmo: int, nelec: int, actmo_start: int, actmo_end: int, seniorities: Sequence[int]) -> str:
    """main.py's uid of the sector's UCSF, without building it."""
    rank = sector_rank(mask, n_spatialmo, nelec, actmo_start, actmo_end, seniorities)
    count = sector_determinant_count(mask, n_spatialmo, nelec, actmo_start, actmo_end)
    return f"ucsf_{rank}|ndets={count}|lead_sen={len(sector_orbitals(mask))}"
