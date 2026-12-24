"""
Single source of truth for the "[ROTATION] ..." stderr lines that
orbital_rotation_utils.run_rotation_and_report prints and that sweep drivers
(experiments/parameter_sweep_standard_sqd.py) parse back out of a
subprocess's captured stderr. Kept dependency-free (stdlib only) so scripts
that only need to *parse* this format don't pay for importing pyci/pyscf/
scipy (orbital_rotation_utils.py's own dependencies) just to reuse ~15 lines
of regex.
"""

import re
from typing import NotRequired, Optional, TypedDict


class RotationInfo(TypedDict):
    E_before: float
    E_after: float
    dE: float
    n_macro: int
    converged: bool
    rotated_fcidump: Optional[str]
    S2_before: Optional[float]
    S2_after: Optional[float]
    resumed_from: NotRequired[str]
    resumed_from_sha256: NotRequired[str]
    cycles_before_resume: NotRequired[int]
    engine: NotRequired[str]


def format_rotation_summary_line(e_before: float, e_after: float, n_macro: int, converged: bool) -> str:
    """The first of the two "[ROTATION] ..." lines. dE is included for human
    reading only (~3 significant figures); parse_rotation_info_from_stderr
    recomputes it from e_before/e_after at full precision instead of trusting
    this formatted string."""
    return (f"[ROTATION] E_before={e_before:.10f}  E_after={e_after:.10f}  "
            f"dE={e_after - e_before:.2e}  n_macro={n_macro}  converged={converged}")


def format_rotation_fcidump_line(rot_path: str) -> str:
    """The second of the two "[ROTATION] ..." lines."""
    return f"[ROTATION] Rotated FCIDUMP: {rot_path}"


def format_rotation_resume_line(path: str, sha256: str, cycles_before: int, check_energy: float,
                                check_tolerance: float) -> str:
    """The third "[ROTATION] ..." line, printed only by a run resumed with main.py --rotation_resume_from: the file it
    continued (absolute path, no whitespace expected; sha256 of its bytes), the cycles that file held, and the resume
    check's energy and tolerance. Its n_macro/energy history in the summary line count those cycles too."""
    return (f"[ROTATION] resumed_from={path} sha256={sha256} cycles_before={cycles_before} "
            f"check_energy={check_energy:.12f} check_tolerance={check_tolerance:.3e}")


def format_rotation_engine_line(engine: str, threads: Optional[int] = None, numba_version: Optional[str] = None) -> str:
    """The last "[ROTATION] ..." line: the engine that ran the rotation, with the threaded one's threads and numba version.
    Runs before 2026-12-24 have no such line; they used PyCI."""
    return f"[ROTATION] engine={engine}" + (f" threads={threads} numba={numba_version}" if threads is not None else "")


_ROTATION_ENERGY_RE = re.compile(
    r"\[ROTATION\] E_before=([\-\d.eE+]+)\s+E_after=([\-\d.eE+]+)\s+dE=([\-\d.eE+]+)"
    r"\s+n_macro=(\d+)\s+converged=(True|False)"
)
_ROTATION_FCIDUMP_RE = re.compile(r"\[ROTATION\] Rotated FCIDUMP:\s*(\S+)")
_ROTATION_RESUME_RE = re.compile(r"\[ROTATION\] resumed_from=(\S+) sha256=([0-9a-f]+) cycles_before=(\d+)")
_ROTATION_ENGINE_RE = re.compile(r"\[ROTATION\] engine=(\S+)")


def parse_rotation_info_from_stderr(stderr: str) -> Optional[RotationInfo]:
    """
    Extract run_rotation_and_report's [ROTATION] summary from a subprocess's
    stderr, if present. Returns None if no [ROTATION] summary line is found
    (e.g. --rotate_orbitals wasn't passed, or the process crashed before
    reaching it).
    """
    energy_match = _ROTATION_ENERGY_RE.search(stderr)
    if not energy_match:
        return None
    fcidump_match = _ROTATION_FCIDUMP_RE.search(stderr)
    spin_match = re.search(r"\[ROTATION\] S2_before=([\-\d.eE+]+)\s+S2_after=([\-\d.eE+]+)", stderr)
    e_before = float(energy_match.group(1))
    e_after = float(energy_match.group(2))
    resume_match = _ROTATION_RESUME_RE.search(stderr)
    # only a resumed run's record gets these keys: every other record keeps its keys as they were
    resumed = ({'resumed_from': resume_match.group(1), 'resumed_from_sha256': resume_match.group(2),
                'cycles_before_resume': int(resume_match.group(3))} if resume_match else {})
    engine_match = _ROTATION_ENGINE_RE.search(stderr)
    return {
        'E_before': e_before,
        'E_after': e_after,
        # Recomputed from the full-precision (.10f-printed) E_before/E_after
        # rather than trusting the .2e-formatted dE embedded in the stderr
        # line itself, which carries only ~3 significant figures.
        'dE': e_after - e_before,
        'n_macro': int(energy_match.group(4)),
        'converged': energy_match.group(5) == 'True',
        'rotated_fcidump': fcidump_match.group(1) if fcidump_match else None,
        'S2_before': float(spin_match.group(1)) if spin_match else None,
        'S2_after': float(spin_match.group(2)) if spin_match else None,
        **resumed,
        **({'engine': engine_match.group(1)} if engine_match else {}),
    }
