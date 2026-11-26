"""The curated figures of a study: :func:`run` draws every family registered with ``@figure_family`` (the ``figures_*`` modules) and
writes each figure's ``.tex``. Curves are means over replicates with one-SD error bars; legends name what tells curves apart, the box what
they share.
"""
from __future__ import annotations
from pathlib import Path
import pandas as pd
from . import plots
from .analysis import prepare, sector_kind_by_condition
from .benchmark import role_curves
from .config import Study
from .provenance import Provenance, all_figures_tex, write_figure_tex
from .store import read
from .extension_points import figure_families
from .figures_shared import _REPORT_PREFIX, _SECTOR_KINDS, _SPIN_TARGETED, _STUDY
# read as sqdlab.figures.<name> by scripts under experiments/
from .figures_shared import (DIMENSION, ERROR, SHOTS_OF_THE_RUN, SHOTS_UP_TO_THE_ROUND, dimension_lines, figure_hci, hci_curves,  # noqa: F401
                             hci_options)


def all_figures_name(prefix: str) -> str:
    """The LaTeX document that collects a report's figures, without its extension: ``<prefix>_all_figures`` (``plots.report_prefix``)."""
    return plots.prefixed('all_figures', prefix)


def run(study: Study, runs: pd.DataFrame, *, output_dir: str | Path | None = None, provenance: Provenance | None = None,
        prefix: str | None = None) -> pd.DataFrame:
    """Draw every registered family, write each figure's ``.tex`` and the collecting ``all_figures.tex``; return the README's index.
    ``provenance``: the captions' provenance (built here when absent); ``prefix``: the report's file prefix (computed when absent)."""
    output = Path(output_dir or study.output_dir)
    data = prepare(runs, study)
    headline_angles = role_curves(read(output, 'cells'), 'headline').get('angles', pd.Series(dtype=str)).dropna().unique()
    study_angles = data['angles'].dropna().unique() if 'angles' in data else []
    try:
        _STUDY[:] = [study]
        plots.set_font_scale(study.sections.get('benchmark', {}).get('figures', {}).get('font_scale', plots.DEFAULT_FONT_SCALE))
        plots.UNNAMED_ANGLES = next(iter(headline_angles if len(headline_angles) == 1 else study_angles if len(study_angles) == 1 else []), None)
        if 'enforce_spin_symmetry' in data:
            _SPIN_TARGETED.update(data.groupby('condition')['enforce_spin_symmetry'].agg(lambda v: bool(v.fillna(False).astype(bool).all())))
        _SECTOR_KINDS.update(sector_kind_by_condition(data))
        _REPORT_PREFIX[:] = [prefix or plots.report_prefix(study, data, output)]
        made = [figure for family in figure_families() for figure in family(study, data, output)]
        provenance = provenance or Provenance.build(study, {})
        (output / 'figures').mkdir(parents=True, exist_ok=True)
        (output / 'csv').mkdir(parents=True, exist_ok=True)
        for entry in made:
            write_figure_tex(output / 'figures' / entry.name, entry.description, provenance.caption(entry.data, entry.selection, entry.result),
                             entry.conditions, entry.replicates)
        (output / 'figures' / f'{all_figures_name(_REPORT_PREFIX[-1])}.tex').write_text(all_figures_tex([entry.name for entry in made]))
    finally:
        for state in (_STUDY, _SPIN_TARGETED, _SECTOR_KINDS, _REPORT_PREFIX):
            state.clear()
        plots.UNNAMED_ANGLES = None
        plots.set_font_scale()
    return pd.DataFrame([(entry.name, entry.description) for entry in made], columns=['figure', 'description'])
