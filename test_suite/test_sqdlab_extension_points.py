"""The extension points of sqdlab (sqdlab.extension_points): what is registered, in which order, and how a new part joins."""
import pytest

from sqdlab import extension_points
from sqdlab.extension_points import ReportInputs, analysis_step, analysis_steps, figure_families, figure_family, table_families


def test_a_report_runs_the_registered_analysis_steps_in_the_order_of_their_positions() -> None:
    modules = [step.__module__.removeprefix('sqdlab.') for step in analysis_steps()]
    assert modules == ['benchmark', 'parity', 'ablate', 'diagnose', 'rounds', 'round_states', 'baseline_states', 'preparation_states',
                       'seniority', 'dimension_comparison', 'benchmark_against_the_baselines', 'rounds_decided_during_the_run']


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


def test_a_report_draws_the_registered_figure_families_in_the_order_of_their_positions() -> None:
    families = [(family.__module__.removeprefix('sqdlab.figures_'), family.__name__) for family in figure_families()]
    assert families[:7] == [('benchmark', 'benchmark_of_a_fixed_round_study'), ('benchmark_against_the_baselines', 'benchmark_against_the_baselines'),
                            ('ablation_of_the_method', 'ablation_of_the_method'), ('diagnostics', 'diagnostics_of_the_headline'),
                            ('subspace_states_and_round_scores', 'states_and_round_scores_of_the_headline'),
                            ('ablations_and_comparisons', 'ablations'), ('ablations_and_comparisons', 'comparisons')]
    assert [module for module, _ in families[7:]] == [*['rounds_decided_during_the_run'] * 8, *['configurations'] * 3, 'setting_diagnostics',
                                                      'benchmark_after_every_round', 'policies_after_every_round', 'hyperparameter_tuning']


def test_a_report_writes_the_registered_table_families_under_their_sections_in_order() -> None:
    assert [name for name, _ in table_families()] == ['benchmark', 'configurations', 'ablations', 'comparisons', 'baselines', 'diagnostics', 'power',
                                                     'rounds_decided_during_the_run']


def test_a_new_figure_family_is_drawn_without_an_edit_of_figures_run(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(extension_points, 'FIGURE_FAMILIES', dict(extension_points.FIGURE_FAMILIES))      # restored after the test

    @figure_family(position=5)
    def a_family_of_this_test(study, data, output) -> list:
        """Draws nothing."""
        return []

    assert figure_families()[0] is a_family_of_this_test          # before the benchmark (10)

