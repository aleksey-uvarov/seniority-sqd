"""How sqdlab grows without an edit of its core: a part registers itself here, and the core runs what is registered.

A new analysis step of a report is a function with ``@analysis_step(position=...)`` in any module of the package.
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
    from .load import LoadReport
    from .references import SystemReference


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


def import_every_module() -> None:
    """Import each module of sqdlab once, so that every part has registered."""
    package = importlib.import_module(__package__)
    for module in pkgutil.iter_modules(package.__path__):
        importlib.import_module(f'{__package__}.{module.name}')
