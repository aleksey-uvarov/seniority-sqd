"""The EN-CSF angle options of main.py (--en_csf_angle_reference, --en_csf_angle_cap_magnitude): their allowed values, what
each value does, the file-name tokens main.py writes for them, the one validation rule set, and the legacy values that old
run files and records carry (the donor sources among them: an option until 2026-11-18). Standard library only, so main.py,
the sweep driver and sqdlab all derive from it.

Every EN-CSF angle is capped (per_csf_thetas.compute_per_csf_thetas, after the donor mean; owner, 2026-10-20), at pi/4 unless
--en_csf_angle_cap_magnitude says otherwise (EN_CSF_ANGLE_CAP_MAGNITUDES, 2026-11-11). Runs made before 2026-10-20 capped only
psi_ref's own pair rows; their records are told apart by ``en_csf_angle_cap`` (EN_CSF_ANGLE_CAP_RULES).
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Tuple


@dataclass(frozen=True)
class EnCsfAngleReference:
    """One value of --en_csf_angle_reference."""
    rebuilds_candidates_each_admission_round: bool   # the angles of an admitted sector's state are referenced to the round's psi_0 (sector_states_at_admission)
    file_token: Optional[str]                        # main.py's _angleref<token> file-name infix; None: the default, no token
    label: str


EN_CSF_ANGLE_REFERENCES: Dict[str, EnCsfAngleReference] = {
    "fixed_reference": EnCsfAngleReference(
        rebuilds_candidates_each_admission_round=False, file_token=None,
        label="fixed reference (fixed angles)"),
    "previous_round_psi0": EnCsfAngleReference(
        rebuilds_candidates_each_admission_round=True, file_token="psi0",
        label="previous round's psi_0"),
}
DEFAULT_EN_CSF_ANGLE_REFERENCE = "fixed_reference"


@dataclass(frozen=True)
class EnCsfAngleDonorSource:
    """One recorded donor source of psi_0-referenced angles: where a row whose c1 or c2 vanishes borrowed its angle (bug
    ledger O-29). It was main.py's --en_csf_angle_donor_source while the candidates of sector admission were a pool of
    pre-built states, rebuilt each admission round (until 2026-11-18); records and file names of those runs carry it, and
    sqdlab reads their cached rebuilds with it. A run now builds a sector's state when it admits the sector, with donors
    among the sectors admitted in the same round: EN_CSF_ANGLE_DONOR_SOURCE_OF_STATES_BUILT_AT_ADMISSION, not an option."""
    donors_from_rebuilt_candidates: bool             # Psi0ReferencedUcsfBuilder(donors_from_rebuilt_candidates=...)
    rebuild_admitted_candidates_only: bool           # the run scored the candidates first and rebuilt only the admitted ones
    file_token: Optional[str]                        # main.py's _donors<token> file-name infix; None: the default, no token
    label: str


EN_CSF_ANGLE_DONOR_SOURCES: Dict[str, EnCsfAngleDonorSource] = {
    "connected_seniority_sectors": EnCsfAngleDonorSource(
        donors_from_rebuilt_candidates=False, rebuild_admitted_candidates_only=False, file_token=None,
        label="connected seniority sectors"),
    "round_candidates": EnCsfAngleDonorSource(
        donors_from_rebuilt_candidates=True, rebuild_admitted_candidates_only=False, file_token="cand",
        label="the round's candidates"),
    "round_admitted_candidates": EnCsfAngleDonorSource(
        donors_from_rebuilt_candidates=True, rebuild_admitted_candidates_only=True, file_token="adm",
        label="the round's admitted candidates"),
}
# what a record without the field means: the runs made before the option (2026-10-19), and every run whose angles are not
# referenced to psi_0
DEFAULT_EN_CSF_ANGLE_DONOR_SOURCE = "connected_seniority_sectors"
# the donor source of every run made since 2026-11-18 with psi_0-referenced angles (sector_states_at_admission): the sweep
# driver records it in such a run's config, and main.py keeps its file token (_donorsadm)
EN_CSF_ANGLE_DONOR_SOURCE_OF_STATES_BUILT_AT_ADMISSION = "round_admitted_candidates"

# Which EN-CSF angles are capped at pi/4. The sweep driver records the rule of the code it runs in every en-csf config
# (``en_csf_angle_cap``); records without it were written under LEGACY_EN_CSF_ANGLE_CAP (or the rule their legacy
# angle-reference value implies, LEGACY_EN_CSF_ANGLE_REFERENCES).
EN_CSF_ANGLE_CAP = "every_angle"
LEGACY_EN_CSF_ANGLE_CAP = "psi_ref_own_rows"
EN_CSF_ANGLE_CAP_RULES: Dict[str, str] = {
    "every_angle": "every angle capped at pi/4",
    "psi_ref_own_rows": "psi_ref's own rows capped at pi/4 (before 2026-10-20)",
    "rebuilt_angles": "rebuilt angles capped at pi/4, round 1 psi_ref's own rows (before 2026-10-20)",
}


@dataclass(frozen=True)
class EnCsfAngleCapMagnitude:
    """One value of --en_csf_angle_cap_magnitude: the largest |theta| of every en-csf angle (the cap of EN_CSF_ANGLE_CAP)."""
    radians: float
    label: str


# At pi/4, cos = sin: the routes of a UCSF's pair-gate expansion that reach one pair configuration with as many gates acting have
# equal magnitudes, and with opposite signs they cancel exactly (bug ledger O-36). Any other cap leaves only the routes with the
# same numbers of no-move and move gates equal (owner, 2026-11-11: pi/5, pi/6 and pi/3 as arms). Records without the field ran at
# pi/4. No file token: an experiment directory holds one value.
EN_CSF_ANGLE_CAP_MAGNITUDES: Dict[str, EnCsfAngleCapMagnitude] = {
    "quarter_pi": EnCsfAngleCapMagnitude(radians=math.pi / 4, label=r"$\pi/4$"),
    "fifth_pi": EnCsfAngleCapMagnitude(radians=math.pi / 5, label=r"$\pi/5$"),
    "sixth_pi": EnCsfAngleCapMagnitude(radians=math.pi / 6, label=r"$\pi/6$"),
    "third_pi": EnCsfAngleCapMagnitude(radians=math.pi / 3, label=r"$\pi/3$"),
}
DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE = "quarter_pi"

# --en_csf_angle_reference values written before 2026-10-20 (records, study declarations) -> (value, cap rule)
LEGACY_EN_CSF_ANGLE_REFERENCES: Dict[str, Tuple[str, str]] = {
    "closed_shell_reference": ("fixed_reference", "psi_ref_own_rows"),
    "closed_shell_reference_capped": ("fixed_reference", "every_angle"),
    "previous_round_psi0_capped": ("previous_round_psi0", "rebuilt_angles"),
}
# their file-name tokens (_angleref<token>)
LEGACY_EN_CSF_ANGLE_REFERENCE_FILE_TOKENS: Dict[str, str] = {
    "cscap": "closed_shell_reference_capped",
    "psi0cap": "previous_round_psi0_capped",
}

EN_CSF_ANGLE_REFERENCE_OF_FILE_TOKEN: Dict[str, str] = {
    **{option.file_token: name for name, option in EN_CSF_ANGLE_REFERENCES.items() if option.file_token},
    **LEGACY_EN_CSF_ANGLE_REFERENCE_FILE_TOKENS,
}
EN_CSF_ANGLE_DONOR_SOURCE_OF_FILE_TOKEN: Dict[str, str] = {
    option.file_token: name for name, option in EN_CSF_ANGLE_DONOR_SOURCES.items() if option.file_token}


def en_csf_angle_file_infix(reference: str) -> str:
    """main.py's adaptive file-name infix for the angle reference: ``_angleref<token>`` for a non-default one, followed by
    ``_donors<token>`` of the donor source that goes with a reference to psi_0 (as in the names of the runs that chose it)."""
    reference_token = EN_CSF_ANGLE_REFERENCES[reference].file_token
    donor_token = (EN_CSF_ANGLE_DONOR_SOURCES[EN_CSF_ANGLE_DONOR_SOURCE_OF_STATES_BUILT_AT_ADMISSION].file_token
                   if EN_CSF_ANGLE_REFERENCES[reference].rebuilds_candidates_each_admission_round else None)
    return (f"_angleref{reference_token}" if reference_token else "") + (f"_donors{donor_token}" if donor_token else "")


def en_csf_angle_method(reference: str, cap_rule: str, cap_magnitude: str = DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE) -> str:
    """The analysis level of a reference and the cap rule it ran under (sqdlab's angle_method factor), with the cap magnitude
    when it is not the default pi/4 (so the levels of every earlier run are unchanged)."""
    suffix = "" if cap_magnitude == DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE else f"_{cap_magnitude}"
    return f"{reference}__cap_{cap_rule}{suffix}"


def current_en_csf_angle_reference(value: Any) -> str:
    """The current --en_csf_angle_reference value of a recorded one: a current value, a legacy value or file token, or
    None (the default). Raises ValueError on anything else."""
    if value is None:
        return DEFAULT_EN_CSF_ANGLE_REFERENCE
    value = EN_CSF_ANGLE_REFERENCE_OF_FILE_TOKEN.get(str(value), str(value))
    if value in LEGACY_EN_CSF_ANGLE_REFERENCES:
        return LEGACY_EN_CSF_ANGLE_REFERENCES[value][0]
    if value not in EN_CSF_ANGLE_REFERENCES:
        raise ValueError(f"unknown en-csf angle reference {value!r}; known: {sorted(EN_CSF_ANGLE_REFERENCES)} "
                         f"(legacy: {sorted(LEGACY_EN_CSF_ANGLE_REFERENCES)})")
    return value


def current_en_csf_angle_donor_source(value: Any) -> str:
    """The donor source of a recorded one (a value, a file token, or None: the default)."""
    if value is None:
        return DEFAULT_EN_CSF_ANGLE_DONOR_SOURCE
    value = EN_CSF_ANGLE_DONOR_SOURCE_OF_FILE_TOKEN.get(str(value), str(value))
    if value not in EN_CSF_ANGLE_DONOR_SOURCES:
        raise ValueError(f"unknown en-csf angle donor source {value!r}; known: {sorted(EN_CSF_ANGLE_DONOR_SOURCES)}")
    return value


def current_en_csf_angle_cap_magnitude(value: Any) -> str:
    """The --en_csf_angle_cap_magnitude value of a recorded one (None: the default, pi/4). Raises ValueError on anything else."""
    if value is None:
        return DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE
    if str(value) not in EN_CSF_ANGLE_CAP_MAGNITUDES:
        raise ValueError(f"unknown en-csf angle cap magnitude {value!r}; known: {sorted(EN_CSF_ANGLE_CAP_MAGNITUDES)}")
    return str(value)


def recorded_en_csf_angle_cap(recorded_cap: Any, recorded_reference: Any) -> str:
    """The cap rule an en-csf run was made under: ``recorded_cap`` (the config's en_csf_angle_cap) when present, else the
    rule its legacy angle-reference value implies, else LEGACY_EN_CSF_ANGLE_CAP."""
    if recorded_cap is not None:
        if recorded_cap not in EN_CSF_ANGLE_CAP_RULES:
            raise ValueError(f"unknown en-csf angle cap rule {recorded_cap!r}; known: {sorted(EN_CSF_ANGLE_CAP_RULES)}")
        return str(recorded_cap)
    value = EN_CSF_ANGLE_REFERENCE_OF_FILE_TOKEN.get(str(recorded_reference), str(recorded_reference))
    return LEGACY_EN_CSF_ANGLE_REFERENCES.get(value, (None, LEGACY_EN_CSF_ANGLE_CAP))[1]


def en_csf_angle_option_errors(*, reference: str, pair_amplitude_source: str, avo: bool, no_pairs: bool,
                               adaptive_sampling: bool, enforce_spin_symmetry: bool,
                               sector_admission_scorer: Optional[str],
                               cap_magnitude: str = DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE) -> List[str]:
    """Every rule the options break, as messages (empty: valid). ``reference`` and ``cap_magnitude`` must be current values
    (current_en_csf_angle_reference maps recorded ones). main.validate_arguments, the sweep driver's validate_config and
    sqdlab's study loading all call this; a --read_only run builds no UCSFs, so its callers skip it."""
    errors = []
    if cap_magnitude not in EN_CSF_ANGLE_CAP_MAGNITUDES:
        return [f"unknown en-csf angle cap magnitude {cap_magnitude!r}; known: {sorted(EN_CSF_ANGLE_CAP_MAGNITUDES)}"]
    if cap_magnitude != DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE and (pair_amplitude_source != "en-csf" or avo or no_pairs):
        errors.append(f"en_csf_angle_cap_magnitude {cap_magnitude} caps en-csf angles: it needs pair_amplitude_source en-csf, "
                      "without avo or no_pairs")
    if reference not in EN_CSF_ANGLE_REFERENCES:
        return [f"unknown en-csf angle reference {reference!r}; known: {sorted(EN_CSF_ANGLE_REFERENCES)}"]
    rebuilds = EN_CSF_ANGLE_REFERENCES[reference].rebuilds_candidates_each_admission_round
    if reference != DEFAULT_EN_CSF_ANGLE_REFERENCE:
        if pair_amplitude_source != "en-csf" or avo or no_pairs:
            errors.append(f"en_csf_angle_reference {reference} recomputes en-csf angles: it needs pair_amplitude_source "
                          "en-csf, without avo or no_pairs")
        if not adaptive_sampling:
            errors.append(f"en_csf_angle_reference {reference} needs adaptive_sampling")
    if rebuilds:
        if not enforce_spin_symmetry:
            # a non-singlet psi_0 couples to no singlet CSF, so every rebuilt angle would be 0 (bug ledger O-28; owner 2026-10-19)
            errors.append(f"en_csf_angle_reference {reference} needs enforce_spin_symmetry (a singlet psi_0)")
        if sector_admission_scorer is None:
            errors.append(f"en_csf_angle_reference {reference} references the states of admitted sectors to the round's "
                          "psi_0: it needs sector_admission_scorer")
    return errors
