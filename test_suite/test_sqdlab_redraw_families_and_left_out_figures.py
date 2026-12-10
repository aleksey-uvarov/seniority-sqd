"""Redrawing chosen figure families, the figures a study may leave out, and the draws of fitting colliding texts (owner, 2026-12-10)."""
from dataclasses import replace

import matplotlib.pyplot as plt
from matplotlib.figure import Figure
import pytest

from sqdlab import config, figures, figures_shared, plots, report
from sqdlab.config import ConfigError, load_study

GRID = 'studies/n2_10o_rounds_and_shots_decided_during_the_run_grid.toml'


def test_a_figure_is_drawn_unless_the_study_sets_its_switch_false() -> None:
    study = load_study(GRID)
    plain = replace(study, sections={})
    assert figures_shared.drawn(plain, 'one_hyperparameter_at_a_time') and figures_shared.inset_variants(plain) == (True, False)
    assert not figures_shared.drawn(study, 'one_hyperparameter_at_a_time') and figures_shared.inset_variants(study) == (False,)


def test_the_switches_are_true_or_false() -> None:
    for key in config.FIGURES_A_STUDY_MAY_LEAVE_OUT:
        with pytest.raises(ConfigError):
            config._check_benchmark_figures({key: 'no'}, set())
        config._check_benchmark_figures({key: False}, set())
    block = dict(name='s', title='t', design='d', held={'f': 1})
    designs, factors = {'d': {'factors': ['f']}}, {'f': {'levels': [1]}}
    config._check_setting_diagnostics([dict(block, figures_ranked_by_exact_weight=False)], designs, factors)
    with pytest.raises(ConfigError):
        config._check_setting_diagnostics([dict(block, figures_ranked_by_exact_weight='no')], designs, factors)


def test_chosen_families_keep_the_drawing_order_and_an_unknown_name_lists_them_all() -> None:
    chosen = figures.chosen_families(['rounds_decided_during_the_run_policies_after_every_round', 'ablation_of_the_method'])
    assert [family.__name__ for family in chosen] == ['ablation_of_the_method', 'rounds_decided_during_the_run_policies_after_every_round']
    assert len(figures.chosen_families()) == len(figures.figure_families())
    with pytest.raises(ValueError, match='hyperparameter_tuning'):
        figures.chosen_families(['no_such_family'])


def test_families_need_the_figures_and_tables_redraw() -> None:
    with pytest.raises(ValueError):
        report.run(load_study(GRID), families=('ablation_of_the_method',))


def test_a_redrawn_figure_is_written_where_its_file_sat(tmp_path) -> None:
    folder = tmp_path / 'figures'
    cut = folder / 'benchmark' / 'didnt_make_the_final_cut'
    cut.mkdir(parents=True)
    for suffix in report.FIGURE_SUFFIXES:
        (cut / f'moved{suffix}').write_text('old')
        (folder / 'benchmark' / f'kept{suffix}').write_text('old')
    placed = report.figure_files_by_name(folder)
    for name in ('moved', 'kept', 'new'):
        for suffix in report.FIGURE_SUFFIXES:
            (folder / 'benchmark' / f'{name}{suffix}').write_text('drawn')
    written = report.moved_where_they_sat(folder, ['benchmark/moved', 'benchmark/kept', 'benchmark/new'], placed)
    assert {path.relative_to(folder).as_posix() for path in written} == {
        *(f'benchmark/didnt_make_the_final_cut/moved{s}' for s in report.FIGURE_SUFFIXES),
        *(f'benchmark/{name}{s}' for name in ('kept', 'new') for s in report.FIGURE_SUFFIXES)}
    assert all(path.read_text() == 'drawn' for path in written)
    assert not any((folder / 'benchmark' / f'moved{suffix}').exists() for suffix in report.FIGURE_SUFFIXES)


def test_texts_apart_are_drawn_once_and_colliding_labels_shrink(monkeypatch: pytest.MonkeyPatch) -> None:
    draws = []
    drawing = Figure.draw_without_rendering
    monkeypatch.setattr(Figure, 'draw_without_rendering', lambda fig: (draws.append(1), drawing(fig))[1])
    fig, axes = plt.subplots(1, 2, figsize=(6, 3))
    for ax in axes:
        ax.set(xlabel='x', ylabel='y', title='t')
    plots.fit_colliding_texts(fig)
    assert len(draws) == 1
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(4, 3))
    for ax in axes:
        ax.set_xlabel('a very long axis label that runs into the next panel', fontsize=12)
    plots.fit_colliding_texts(fig)
    assert all(ax.xaxis.label.get_fontsize() < 12 for ax in axes)
    plt.close(fig)
