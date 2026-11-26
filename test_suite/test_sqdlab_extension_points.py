"""The extension points of sqdlab (sqdlab.extension_points): what is registered, in which order, and how a new part joins."""
import pytest

from sqdlab import extension_points
from sqdlab.extension_points import ReportInputs, analysis_step, analysis_steps


def test_a_report_runs_the_registered_analysis_steps_in_the_order_of_their_positions() -> None:
    modules = [step.__module__.removeprefix('sqdlab.') for step in analysis_steps()]
    assert modules == ['benchmark', 'parity', 'ablate', 'diagnose', 'rounds', 'round_states', 'baseline_states', 'preparation_states',
                       'seniority', 'dimension_comparison', 'rounds_decided_during_the_run']


def test_a_new_analysis_step_joins_without_an_edit_of_the_report(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(extension_points, 'ANALYSIS_STEPS', dict(extension_points.ANALYSIS_STEPS))      # restored after the test

    @analysis_step(position=15)
    def a_step_of_this_test(inputs: ReportInputs) -> None:
        """Writes nothing."""

    steps = analysis_steps()
    assert steps.index(a_step_of_this_test) == 1          # between the benchmark (10) and the parity (20)


def test_two_analysis_steps_cannot_take_one_position(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(extension_points, 'ANALYSIS_STEPS', dict(extension_points.ANALYSIS_STEPS))
    with pytest.raises(ValueError, match='both take position 10'):
        @analysis_step(position=10)
        def a_second_benchmark(inputs: ReportInputs) -> None:
            """Writes nothing."""
