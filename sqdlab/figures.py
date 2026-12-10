"""The curated figures of a study: :func:`run` draws every family registered with ``@figure_family`` (the ``figures_*`` modules) and
writes each figure's ``.tex``. Curves are means over replicates with one-SD error bars; legends name what tells curves apart, the box what
they share.
"""
from __future__ import annotations
from collections.abc import Sequence
from pathlib import Path
import pandas as pd
from . import plots
from .analysis import prepare, sector_kind_by_condition
from .benchmark import role_curves
from .config import Study
from .provenance import Provenance, all_figures_tex, write_figure_tex
from .store import read
from .extension_points import FigureFamily, figure_families
from .figures_shared import _REPORT_PREFIX, _SECTOR_KINDS, _SPIN_TARGETED, _STUDY, Made
# read as sqdlab.figures.<name> by scripts under experiments/
from .figures_shared import (DIMENSION, ERROR, SHOTS_OF_THE_RUN, SHOTS_UP_TO_THE_ROUND, dimension_lines, figure_hci, hci_curves,  # noqa: F401
                             hci_options)


def all_figures_name(prefix: str) -> str:
    """The LaTeX document that collects a report's figures, without its extension: ``<prefix>_all_figures`` (``plots.report_prefix``)."""
    return plots.prefixed('all_figures', prefix)


def run(study: Study, runs: pd.DataFrame, *, output_dir: str | Path | None = None, provenance: Provenance | None = None,
        prefix: str | None = None, families: Sequence[str] = ()) -> pd.DataFrame:
    """Draw every registered family, write each figure's ``.tex`` and the collecting ``all_figures.tex``; return the README's index.
    ``provenance``: the captions' provenance (built here when absent); ``prefix``: the report's file prefix (computed when absent);
    ``families``: draw only these (their function names), leaving ``all_figures.tex`` as it is."""
    drawn = chosen_families(families)
    output = Path(output_dir or study.output_dir)
    data = prepare(runs, study)
    unnamed_angles = _unnamed_angles(data, output)
    try:
        _STUDY[:] = [study]
        plots.set_font_scale(study.sections.get('benchmark', {}).get('figures', {}).get('font_scale', plots.DEFAULT_FONT_SCALE))
        plots.UNNAMED_ANGLES = unnamed_angles
        _SPIN_TARGETED.update(_spin_targeting(data))
        _SECTOR_KINDS.update(sector_kind_by_condition(data))
        _REPORT_PREFIX[:] = [prefix or plots.report_prefix(study, data, output)]
        made = [figure for family in drawn for figure in family(study, data, output)]
        _write_tex_files(output, made, provenance or Provenance.build(study, {}), _REPORT_PREFIX[-1], collecting_document=not families)
    finally:
        for state in (_STUDY, _SPIN_TARGETED, _SECTOR_KINDS, _REPORT_PREFIX):
            state.clear()
        plots.UNNAMED_ANGLES = None
        plots.set_font_scale()
    return pd.DataFrame([(entry.name, entry.description) for entry in made], columns=['figure', 'description'])


def chosen_families(names: Sequence[str] = ()) -> list[FigureFamily]:
    """The registered families named in ``names`` (every one when empty), in drawing order; a ValueError lists the names when one is unknown."""
    every = figure_families()
    unknown = sorted(set(names) - {family.__name__ for family in every})
    if unknown:
        raise ValueError(f'unknown figure families {", ".join(unknown)}; the families: {", ".join(family.__name__ for family in every)}')
    return [family for family in every if not names or family.__name__ in names]


def _unnamed_angles(data: pd.DataFrame, output: Path) -> str | None:
    """The angle source legends leave unnamed: the headline's only one, else the study's only one, else None."""
    headline_angles = role_curves(read(output, 'cells'), 'headline').get('angles', pd.Series(dtype=str)).dropna().unique()
    study_angles = data['angles'].dropna().unique() if 'angles' in data else []
    return next(iter(headline_angles if len(headline_angles) == 1 else study_angles if len(study_angles) == 1 else []), None)


def _spin_targeting(data: pd.DataFrame) -> pd.Series:
    """Experiment -> whether every one of its runs had spin-targeted solves; empty when the runs do not record it."""
    if 'enforce_spin_symmetry' not in data:
        return pd.Series(dtype=bool)
    return data.groupby('condition')['enforce_spin_symmetry'].agg(lambda v: bool(v.fillna(False).astype(bool).all()))


def _write_tex_files(output: Path, made: list[Made], provenance: Provenance, prefix: str, collecting_document: bool = True) -> None:
    """Write each figure's ``.tex`` next to it, its caption ending with its provenance, and (``collecting_document``) the document that collects them all."""
    (output / 'figures').mkdir(parents=True, exist_ok=True)
    (output / 'csv').mkdir(parents=True, exist_ok=True)
    for entry in made:
        write_figure_tex(output / 'figures' / entry.name, entry.description, provenance.caption(entry.data, entry.selection, entry.result),
                         entry.conditions, entry.replicates)
    if collecting_document:
        (output / 'figures' / f'{all_figures_name(prefix)}.tex').write_text(all_figures_tex([entry.name for entry in made]))
