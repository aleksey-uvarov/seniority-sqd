"""Properties of a run's inputs, computed with the repo's own loaders (cached per input).

Legacy triage for data without a sweep manifest; see ``sqdlab/legacy/__init__.py``.

These answer questions the records cannot: which orbital energies a run's MP2 angles used,
and whether they contain pairs whose treatment changed between code versions.
"""
from __future__ import annotations

import contextlib
import io
from functools import lru_cache

import numpy as np

from ..layout import REPO_ROOT

# utilcsf.prepare_mp2_amplitudes_actmo clips pairs with 0 < |e_i - e_a| < threshold; the
# threshold was 1e-4 until b5916a3a and 1e-5 after, so only gaps in between are affected.
MP2_CLIP_OLD, MP2_CLIP_NEW = 1e-4, 1e-5


@lru_cache(maxsize=None)
def orbital_energies(fcidump: str, orbene_source: str, orbene_file: str | None) -> np.ndarray:
    """The orbital energies main.py derives for this input, via ``main.load_molecular_data``."""
    import main  # heavy (pyscf, pyci); only needed for MP2-angle runs

    with contextlib.redirect_stdout(io.StringIO()):
        *_, orbene, _, _ = main.load_molecular_data(
            str(REPO_ROOT / fcidump), mo_energy_file=str(REPO_ROOT / orbene_file) if orbene_file else None,
            orbene_source=orbene_source)
    return np.asarray(orbene, dtype=float)


@lru_cache(maxsize=None)
def mp2_clip_sensitive(fcidump: str, orbene_source: str, orbene_file: str | None, csf_lo: int, csf_hi: int) -> bool:
    """Whether some MP2 pair (i <= csf_hi, a >= csf_lo, i < a) has a gap the two clipping
    thresholds treat differently, i.e. MP2_CLIP_NEW <= |e_i - e_a| < MP2_CLIP_OLD."""
    orbene = orbital_energies(fcidump, orbene_source, orbene_file)
    for i in range(min(csf_hi + 1, len(orbene))):
        for a in range(max(csf_lo, i + 1), len(orbene)):
            gap = abs(orbene[i] - orbene[a])
            if not np.isclose(gap, 0.0) and MP2_CLIP_NEW <= gap < MP2_CLIP_OLD:
                return True
    return False
