"""The baseline curves of a fixed-round study (UCJ-SQD, random-CR from a table of baseline runs, ``[benchmark] benchmark_curves``), written
as ``csv/benchmark_curves.csv`` for its benchmark figure against the baselines. A study of runs decided during the run writes its own.
"""
from __future__ import annotations

from . import benchmark_curves
from . import rounds_decided_during_the_run as decided
from .extension_points import analysis_step, ReportInputs


@analysis_step(position=105)
def baseline_curves_of_a_fixed_round_study(inputs: ReportInputs) -> None:
    """Write the declared baselines' curve points, their errors checked against the report's exact energies; nothing when none is declared."""
    study = inputs.study
    if decided.is_a_study_of_these_runs(study) or not benchmark_curves.declared(study) or inputs.runs.empty:
        return
    runs = inputs.runs
    exact = runs.groupby(runs['system'].astype(str))['E_ref'].first().to_dict() if 'E_ref' in runs else None
    (inputs.output / 'csv').mkdir(parents=True, exist_ok=True)
    benchmark_curves.curves(study, inputs.output, exact).to_csv(inputs.output / 'csv' / 'benchmark_curves.csv', index=False)
