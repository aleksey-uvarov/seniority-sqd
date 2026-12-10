"""Sector admission's seed given as one determinant: main.py --seed_reference_determinant (bug ledger O-56).

One character per spatial orbital: 2 (doubly occupied), a (alpha), b (beta), 0 (empty), over the CSF window or over every
orbital of the FCIDUMP (core 2, above the window 0). The open shells are the seed sector (one spatial configuration). The
determinant is the seed state the pair rotations act on and, when one of its pairs is selected, the reference of the seed's
en-csf angles: psi_ref is the determinant, E_ref = <ref|H|ref>, and nothing is diagonalized (review 2026-12-04, D1 and D2).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

import per_csf_thetas
from utilcsf import Helm_between_CSFs
from utils_ferm import get_on_idx

# the (alpha, beta) occupations of each character
OCCUPATIONS_OF_CHARACTER: Dict[str, Tuple[int, int]] = {"2": (1, 1), "a": (1, 0), "b": (0, 1), "0": (0, 0)}
# the export files carry the seed's name (seed_reference_name.file_token), not the determinant (R-54)
# the cache key field (csf_ucsf_cache.csf_cache_key) and the stderr record line
CACHE_KEY_FIELD = "seed_reference"
RECORD_LINE_TAG = "[SEED]"


@dataclass(frozen=True)
class SeedReferenceDeterminant:
    """A parsed --seed_reference_determinant over every orbital of the FCIDUMP."""
    text_as_given: str
    text_over_every_orbital: str
    occupation: np.ndarray                      # interleaved spin-orbital occupations (alpha_0, beta_0, ...), float64
    open_shells: Tuple[int, ...]
    doubly_occupied_in_window: Tuple[int, ...]  # utilcsf's DMO list: core orbitals left out

    @property
    def seniority(self) -> int:
        return len(self.open_shells)

    @property
    def open_shell_mask(self) -> int:
        return sum(1 << orbital for orbital in self.open_shells)

    def csf(self) -> List[Any]:
        """The seed state before its pair rotations, as utilcsf lists a CSF: [occupations, decimals, coefficients]."""
        return [[self.occupation.copy()], [get_on_idx(self.occupation)], np.ones(1)]

    def somo_dmo(self) -> List[Tuple[int, ...]]:
        """[open shells, doubly occupied window orbitals], as main.CSFs lists them."""
        return [self.open_shells, self.doubly_occupied_in_window]


def seniority_of_text(text: str) -> int:
    """The number of open shells of a string."""
    return text.count("a") + text.count("b")


def text_errors(text: str) -> List[str]:
    """What is wrong with the string alone: its characters, and M_S = 0 (as many alpha as beta open shells)."""
    errors = []
    if not text:
        errors.append("is empty")
    unknown = sorted(set(text) - set(OCCUPATIONS_OF_CHARACTER))
    if unknown:
        errors.append(f"has the characters {unknown}; each spatial orbital is one of 2, a, b, 0")
    if text.count("a") != text.count("b"):
        errors.append(f"has {text.count('a')} alpha and {text.count('b')} beta open shells: only M_S = 0 is implemented")
    return errors


def text_over_every_orbital(text: str, n_spatialmo: int, actmo_start: int, actmo_end: int) -> Optional[str]:
    """The string over every orbital of the FCIDUMP: a window-length one gets its core 2 and the orbitals above 0."""
    n_window = actmo_end - actmo_start + 1
    if len(text) == n_spatialmo:
        return text
    if len(text) == n_window:
        return "2" * actmo_start + text + "0" * (n_spatialmo - actmo_end - 1)
    return None


def parse(text: str, n_spatialmo: int, nelec: int, actmo_start: int, actmo_end: int,
          run_seniorities: Sequence[int]) -> SeedReferenceDeterminant:
    """The checked seed determinant; ValueError naming every problem."""
    errors = text_errors(text)
    full = text_over_every_orbital(text, n_spatialmo, actmo_start, actmo_end)
    if full is None:
        errors.append(f"has {len(text)} characters: one per orbital of the CSF window ({actmo_end - actmo_start + 1}) or of "
                      f"the FCIDUMP ({n_spatialmo})")
    elif not errors:
        if set(full[:actmo_start]) - {"2"}:
            errors.append(f"leaves a core orbital (below {actmo_start}) not doubly occupied")
        if set(full[actmo_end + 1:]) - {"0"}:
            errors.append(f"occupies an orbital above the window (above {actmo_end})")
        electrons = sum(sum(OCCUPATIONS_OF_CHARACTER[character]) for character in full)
        if electrons != nelec:
            errors.append(f"holds {electrons} electrons, not the FCIDUMP's {nelec}")
        if seniority_of_text(full) not in run_seniorities:
            errors.append(f"has seniority {seniority_of_text(full)}, not one of the run's {list(run_seniorities)}")
    if errors:
        raise ValueError(f"--seed_reference_determinant {text}: " + "; ".join(errors))
    occupation = np.zeros(2 * n_spatialmo)
    for orbital, character in enumerate(full):
        occupation[2 * orbital], occupation[2 * orbital + 1] = OCCUPATIONS_OF_CHARACTER[character]
    open_shells = tuple(orbital for orbital, character in enumerate(full) if character in "ab")
    doubly = tuple(orbital for orbital in range(actmo_start, actmo_end + 1) if full[orbital] == "2")
    return SeedReferenceDeterminant(text, full, occupation, open_shells, doubly)


def open_shell_mask_of_text(text: str, n_spatialmo: int, actmo_start: int) -> int:
    """The seed sector's open-shell mask over the FCIDUMP's orbitals, for a string over the window or every orbital."""
    offset = 0 if len(text) == n_spatialmo else actmo_start
    return sum(1 << (offset + position) for position, character in enumerate(text) if character in "ab")


def reference_state(seed: SeedReferenceDeterminant, Enuc: float, obt: np.ndarray, tbt: np.ndarray
                    ) -> Tuple[List[Any], Dict[str, Any]]:
    """psi_ref of the seed's en-csf angles and its info: the determinant itself, E_ref = <ref|H|ref>, nothing diagonalized."""
    csf = seed.csf()
    E_ref = float(Helm_between_CSFs(Enuc, obt, tbt, csf, csf))
    return per_csf_thetas.combine_duplicate_dets(csf), {"ref_sen": seed.seniority, "ref_ncsf": 1, "ref_ndets": 1, "E_ref": E_ref}


def ignored_option_warnings(initial_sectors: Optional[str], theta_ref_seniority: Optional[int], theta_ref_hf: bool) -> List[str]:
    """One stderr warning per option the seed determinant overrides: it sets the seed sector and the angle reference."""
    given = [(f"--initial_sectors {initial_sectors}", initial_sectors is not None),
             (f"--theta_ref_seniority {theta_ref_seniority}", theta_ref_seniority is not None),
             ("--theta_ref_hf", bool(theta_ref_hf))]
    return [f"WARNING: {option} is ignored: --seed_reference_determinant sets the seed sector and the en-csf angle reference"
            for option, is_given in given if is_given]


def omega_max_reference_warning(omega_max: int) -> str:
    """The warning of an angle reference resolved to the maximum attainable seniority under sector admission (D1)."""
    return (f"WARNING: --sector_admission_scorer without --theta_ref_seniority or --theta_ref_hf: the en-csf angle reference "
            f"resolves to the maximum attainable seniority {omega_max}, whose ground state is diagonalized densely over every "
            f"CSF of that seniority if a seed CSF has a selected pair (review 2026-12-04, D1). Pass "
            "--seed_reference_determinant or an explicit reference.")


def explicit_omega_max_reference_warning(omega_max: int) -> str:
    """The warning of an explicit --theta_ref_seniority at the maximum attainable seniority, printed under sector admission
    just before a seed CSF with a selected pair makes its dense reference (D1)."""
    return (f"WARNING: --sector_admission_scorer with --theta_ref_seniority {omega_max}, the maximum attainable seniority: a seed "
            f"CSF has a selected pair, so the en-csf angle reference is diagonalized densely over every CSF of seniority "
            f"{omega_max} now (review 2026-12-04, D1). Pass --seed_reference_determinant or a lower reference seniority.")


def record_line(seed: SeedReferenceDeterminant, name: str, uid: str, seed_state_determinants: int, selected_pairs: int) -> str:
    """The [SEED] stderr line: the determinant, its name, its sector, the seed state's support and its selected pairs."""
    return (f"{RECORD_LINE_TAG} reference_determinant={seed.text_as_given} name={name} seniority={seed.seniority} sector={uid} "
            f"seed_state_ndets={seed_state_determinants} selected_pairs={selected_pairs}")


def seed_state_errors(states: Sequence[Any], seed: SeedReferenceDeterminant) -> List[str]:
    """One seed state, every determinant of it in the seed's sector (pair rotations keep the open shells)."""
    if len(states) != 1:
        return [f"{len(states)} seed states, not one"]
    occupations = np.asarray(states[0][0]).astype(np.int8)
    open_shells = occupations[:, 0::2] != occupations[:, 1::2]
    if not (open_shells == open_shells[0]).all() or tuple(np.flatnonzero(open_shells[0])) != seed.open_shells:
        return ["the seed state has determinants outside the seed determinant's open-shell sector"]
    return []
