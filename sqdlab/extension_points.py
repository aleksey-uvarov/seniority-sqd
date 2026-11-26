"""How sqdlab grows without an edit of its core: a part registers itself here, and the core runs what is registered.

A new analysis step, figure family or table family is a function with ``@analysis_step(position=...)``,
``@figure_family(position=...)`` or ``@table_family(name, position=...)`` in any module of the package.
"""
from __future__ import annotations

import importlib
import pkgutil
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Protocol

import pandas as pd

if TYPE_CHECKING:
    from .config import Study
    from .figures_shared import Made
    from .load import LoadReport
    from .references import SystemReference
    from .tables import TableDir


@dataclass(frozen=True)
class ReportInputs:
    """What an analysis step of a report reads."""
    study: Study
    runs: pd.DataFrame                           # the diagonalized runs, with their errors
    samples: pd.DataFrame                        # the sample-only records
    references: dict[str, SystemReference]       # system -> its reference energies
    issues: LoadReport                           # what the loader could not read
    output: Path                                 # the report's folder
    energy: str                                  # 'after' or 'before' the orbital rotation
    file_prefix: Callable[[], str]               # the prefix of the report's files, known once the benchmark step ran


class AnalysisStep(Protocol):
    """Writes its csv files and notes into ``inputs.output``."""

    def __call__(self, inputs: ReportInputs) -> None: ...


ANALYSIS_STEPS: dict[int, AnalysisStep] = {}      # position -> step


def analysis_step(position: int) -> Callable[[AnalysisStep], AnalysisStep]:
    """Register an analysis step. Steps run in ascending position: a step comes after those whose csv files it reads."""
    def register(step: AnalysisStep) -> AnalysisStep:
        if position in ANALYSIS_STEPS:
            raise ValueError(f'analysis steps {ANALYSIS_STEPS[position].__module__} and {step.__module__} both take position {position}')
        ANALYSIS_STEPS[position] = step
        return step
    return register


def analysis_steps() -> list[AnalysisStep]:
    """Every registered analysis step, in the order a report runs them."""
    import_every_module()
    return [ANALYSIS_STEPS[position] for position in sorted(ANALYSIS_STEPS)]


class FigureFamily(Protocol):
    """Draws its figures of a study into ``output``; none when the study declares none."""

    def __call__(self, study: Study, data: pd.DataFrame, output: Path) -> list[Made]: ...


FIGURE_FAMILIES: dict[int, FigureFamily] = {}      # position -> family


def figure_family(position: int) -> Callable[[FigureFamily], FigureFamily]:
    """Register a figure family. A report lists its figures in ascending position of their families."""
    def register(family: FigureFamily) -> FigureFamily:
        if position in FIGURE_FAMILIES:
            raise ValueError(f'figure families {FIGURE_FAMILIES[position].__name__} and {family.__name__} both take position {position}')
        FIGURE_FAMILIES[position] = family
        return family
    return register


def figure_families() -> list[FigureFamily]:
    """Every registered figure family, in the order a report draws them."""
    import_every_module()
    return [FIGURE_FAMILIES[position] for position in sorted(FIGURE_FAMILIES)]


class TableFamily(Protocol):
    """Writes its tables into ``out``; returns the names written."""

    def __call__(self, study: Study, data: pd.DataFrame, output: Path, out: TableDir) -> list[str]: ...


TABLE_FAMILIES: dict[int, tuple[str, TableFamily]] = {}      # position -> (section of all_tables.tex, family)


def table_family(name: str, position: int) -> Callable[[TableFamily], TableFamily]:
    """Register a table family under the section ``name`` of all_tables.tex. Sections and tables follow ascending position."""
    def register(family: TableFamily) -> TableFamily:
        if position in TABLE_FAMILIES:
            raise ValueError(f'table families {TABLE_FAMILIES[position][1].__name__} and {family.__name__} both take position {position}')
        TABLE_FAMILIES[position] = (name, family)
        return family
    return register


def table_families() -> list[tuple[str, TableFamily]]:
    """Every registered table family with its section, in the order a report writes them."""
    import_every_module()
    return [TABLE_FAMILIES[position] for position in sorted(TABLE_FAMILIES)]


def import_every_module() -> None:
    """Import each module of sqdlab once, so that every part has registered."""
    package = importlib.import_module(__package__)
    for module in pkgutil.iter_modules(package.__path__):
        importlib.import_module(f'{__package__}.{module.name}')
