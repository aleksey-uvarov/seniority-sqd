"""Spin tags of the curves a legend names (owner, 2026-12-01): each curve is tagged ``spin-pure`` or ``spin-contaminated``, the result of its states' <S^2>, not the
procedure that was meant to give it. A study opts in with ``[benchmark.figures] spin_tags = true``; ``configure`` reads the results, ``tag_entries`` tags a legend's entries.
SQuAD: every solve is spin-targeted (the lowest S = 0 root of a spin-complete space), so its states are pure. UCJ-SQD and Random-CR: the <S^2> of every run of the baseline
table. HCI: the <S^2> table ``[benchmark.hci] spin_table`` (experiments/baselines_14o_2026-11-30/hci_spin_squared_14o.py)."""
from __future__ import annotations

import re
from collections.abc import Mapping
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd

from .layout import REPO_ROOT

if TYPE_CHECKING:
    from .config import Study

LIMIT = 0.1          # <S^2> above this: spin-contaminated (benchmark_curves.SPIN_CONTAMINATION_THRESHOLD)
PURE = 'spin-pure'
# the legend entries of each kind of curve, first match wins; an entry matching none (the star, 'Faded: ...', marker keys) is not a curve and stays as it is
RULES: tuple[tuple[str, str], ...] = (
    (r'^HCI', 'hci'),
    (r'^UCJ-SQD.*sampled determinants only', 'ucj_sqd_sampled_determinants_only'),
    (r'^UCJ-SQD', 'ucj_sqd_pooled_alpha_and_beta_strings'),
    (r'^Random-CR.*sampled determinants only', 'random_cr_sampled_determinants_only'),
    (r'^Random-CR', 'random_cr_pooled_alpha_and_beta_strings'),
    (r'^(SQuAD|Adaptive sector admission|Fixed sectors|Highest-scored|Lowest-scored|Stored headline|Declared headline|Exact PT|PT|Residual norm|Squared residual norm|Uniform sampling)', 'squad'),
)
_results: dict[str, str] = {}          # kind -> its tag; empty until a study opts in
_hci_detail: list[str] = []          # the box line that carries HCI's <S^2>, where the legend only names where it is contaminated


def configure(study: Study, output: Path) -> None:
    """Set the tags of the report being drawn from its data; none when the study does not opt in."""
    _results.clear()
    _hci_detail.clear()
    if not study.sections.get('benchmark', {}).get('figures', {}).get('spin_tags', False):
        return
    _results['squad'] = PURE
    from . import benchmark_curves
    curves = benchmark_curves.curves(study, output)
    for baseline, part in curves.groupby('baseline'):
        worst = float(part['S2_max'].max()) if part['S2_max'].notna().any() else np.nan
        if np.isnan(worst):
            continue
        bad = int(part['spin_contaminated_seeds'].fillna(0).sum())
        _results[baseline] = PURE if worst <= LIMIT else f'spin-contaminated at {bad} seed-points'
    table = study.sections.get('benchmark', {}).get('hci', {}).get('spin_table')
    if table and (REPO_ROOT / table).exists():
        spin = pd.read_csv(REPO_ROOT / table, dtype={'system': str})
        _results['hci'] = hci_tag(spin)
        if _results['hci'] != PURE:
            _hci_detail.append(f'HCI: lowest root of any spin, largest $\\langle S^2 \\rangle$ {spin.S2.max():.1f} (spin-contaminated where $\\langle S^2 \\rangle$ > {LIMIT:g})')


def hci_tag(table: pd.DataFrame) -> str:
    """HCI's tag from its <S^2> per system and threshold: where the contaminated states are, exactly."""
    bad = table[table['S2'] > LIMIT]
    if bad.empty:
        return PURE
    def threshold(value: float) -> str:
        exponent = int(round(np.log10(value)))
        return f'$10^{{{exponent}}}$' if np.isclose(value, 10.0 ** exponent) else f'{value:g}'
    where = '; '.join(f'{system} \u00c5 for $\\epsilon \\geq$ {threshold(g.eps.min())}' for system, g in bad.groupby('system'))
    return f'spin-contaminated at {where}'


def detail_lines(fig: Any) -> list[str]:
    """The box lines of the tags a figure's legend states: that every curve is pure when the legend leaves the tag out, and HCI's <S^2> when it draws HCI."""
    entries = getattr(fig, 'legend_entries', {})
    lines = ['All curves: spin-pure'] if getattr(fig, 'all_curves_spin_pure', False) else []
    return [*lines, *_hci_detail] if _hci_detail and any(label.startswith('HCI') for label in entries) else lines


def tag_of(label: str, kind: str | None = None) -> str | None:
    """The tag of the curve ``label`` names (of ``kind`` when given), None when the label is no curve or the study did not opt in."""
    if not _results:
        return None
    if kind is None:
        kind = next((key for pattern, key in RULES if re.match(pattern, label)), None)
    return _results.get(kind) if kind else None


def tag_entries(entries: Mapping[str, Any], fig: Any = None) -> dict[str, Any]:
    """The legend entries with each curve's tag appended to its label; when every curve is pure the tags stay out and ``fig`` is marked (the box says it once)."""
    tags = {label: tag_of(label) for label in entries}
    if fig is not None and any(tags.values()) and all(tag == PURE for tag in tags.values() if tag):
        fig.all_curves_spin_pure = True
        return dict(entries)
    return {f'{label}; {tags[label]}' if tags[label] else label: handle for label, handle in entries.items()}
