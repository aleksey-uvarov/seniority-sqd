"""Presentation changes retain curve identity, numerical data and caption evidence."""
import numpy as np
import pytest
from matplotlib import pyplot as plt
from matplotlib.legend import Legend

from sqdlab import figure_legends, plots


def test_compact_legends_preserve_removed_evidence_in_caption():
    fig, ax = plt.subplots()
    originals = [r'SQuAD, $b = 10^4$, $\epsilon_1 = 10^{-12}$ Ha, $\epsilon_2 = 10^{-3}$ Ha; spin-pure',
                 'UCJ-SQD (sampled determinants only); spin-contaminated at 3 seed-points',
                 'Adaptive sector admission + adaptive shot allocation', 'Random-CR (product of strings)']
    for k, label in enumerate(originals):
        ax.plot([1, 10], [k + 1, k + 2], label=label)
    plots.legend_below(fig, np.array([[ax]]))
    before = list(fig.legend_entries)
    details = figure_legends.compact(fig)
    assert list(fig.legend_entries) == ['SQuAD', 'UCJ-SQD, sampled determinants',
                                       'Adaptive sectors and allocation', 'Random-CR, Cartesian product']
    assert figure_legends.short_label('Random-CR (sampled determinants only)') == 'Random-CR, recovered determinants'
    assert (figure_legends.short_label('Adaptive sector admission + uniform sampling over all SDs of a sector')
            == 'Adaptive sectors and allocation + uniform sampling')
    assert all(original in fig.legend_entries or any(original in detail for detail in details) for original in before)
    plt.close(fig)


def test_distinct_squad_curves_are_never_dropped_by_shortening():
    fig, ax = plt.subplots()
    for k in (3, 4):
        ax.plot([1, 10], [k, k + 1], label=f'SQuAD, $b = 10^{k}$; spin-pure')
    plots.legend_below(fig, np.array([[ax]]))
    figure_legends.compact(fig)
    assert len(fig.legend_entries) == 2
    assert list(fig.legend_entries) == ['SQuAD (1)', 'SQuAD (2)']
    plt.close(fig)


def test_large_grouped_legend_preserves_values_limits_and_marker_keys():
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.loglog([1, 10, 100], [1, .1, .01], 'o-', label='SQuAD')
    ax.plot([], [], '*', label='After orbital rotations')
    ax.set(xlim=(.5, 200), ylim=(.001, 2))
    ax.set(xlabel='Shots', ylabel='Absolute energy error (Ha)')
    ax.set_title('N2')
    plots.reference_line(ax, .005, 'Chemical accuracy', vertical=False)
    plots.legend_below(fig, np.array([[ax]]))
    line = ax.lines[0]
    values, limits = line.get_xydata().copy(), (ax.get_xlim(), ax.get_ylim())
    previous_size = ax.xaxis.get_major_ticks()[0].label1.get_fontsize()
    previous_canvas = fig.get_size_inches().copy()
    previous_axis_size, previous_title_size = ax.xaxis.label.get_fontsize(), ax.title.get_fontsize()
    assert figure_legends.grouped(fig)
    np.testing.assert_array_equal(line.get_xydata(), values)
    assert (ax.get_xlim(), ax.get_ylim()) == limits
    legends = [artist for artist in ax.get_children() if isinstance(artist, Legend)]
    assert len(legends) == 1 and not fig.legends
    assert [t.get_text().replace('\n', ' ') for t in legends[0].get_texts()] == ['SQuAD', 'After orbital rotations']
    axis_size = ax.xaxis.label.get_fontsize()
    assert 0 < legends[0].get_texts()[0].get_fontsize() <= axis_size
    assert ax.xaxis.get_major_ticks()[0].label1.get_fontsize() == previous_size
    assert ax.xaxis.label.get_fontsize() == previous_axis_size and ax.title.get_fontsize() == previous_title_size
    np.testing.assert_array_equal(fig.get_size_inches(), previous_canvas)
    from sqdlab.figures_label_placement import _drawn_points
    fig.draw_without_rendering()
    assert not plots._points_inside(_drawn_points(ax), legends[0].get_window_extent()).any()
    box, frame = legends[0].get_window_extent(), ax.get_window_extent()
    assert frame.x0 <= box.x0 and box.x1 <= frame.x1 and frame.y0 <= box.y0 and box.y1 <= frame.y1
    plt.close(fig)


def test_a_legend_is_never_larger_than_the_smallest_axis_label():
    fig, ax = plt.subplots()
    ax.plot([1, 2], [1, 2], label='curve')
    ax.set_xlabel('Shots', fontsize=12)
    ax.set_ylabel('Error', fontsize=14)
    ax.legend(fontsize=20)
    in_panel = Legend(ax, ax.get_lines(), ['curve'], fontsize=20)
    ax.add_artist(in_panel)      # how legend_into_a_panel adds its legend: ax.get_legend() does not return it
    plots.legends_no_larger_than_the_axis_labels(fig)
    largest = plots.LEGEND_SHARE_OF_THE_SMALLEST_AXIS_LABEL * 12
    assert largest < 12
    assert all(np.isclose(text.get_fontsize(), largest) for legend in (ax.get_legend(), in_panel) for text in legend.get_texts())
    plt.close(fig)


def test_an_arrow_marks_where_a_baseline_curve_crosses_the_bottom_of_the_frame():
    fig, ax = plt.subplots()
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlim(1, 1e4)
    ax.set_ylim(1e-3, 1)
    plots.curve_may_leave_the_frame(ax, [10, 100, 1000], [1e-1, 1e-2, 1e-5], 'green')
    plots.curve_may_leave_the_frame(ax, [10, 100, 1000], [1e-1, 5e-2, 2e-2], 'red')      # stays inside: no arrow
    plots.arrows_where_curves_leave(fig)
    arrows = [child for child in ax.get_children() if type(child).__name__ == 'Annotation']
    assert len(arrows) == 1 and 100 < arrows[0].xy[0] < 1000
    plt.close(fig)



def test_the_dimension_options_of_the_caption_benchmarks_are_checked():
    from sqdlab import config
    config._check_benchmark_figures({'caption_legends': {'dimension_enlarge': True, 'dimension_reference_label_scale': 1.2}}, set())
    for wrong in ({'dimension_enlarge': 'yes'}, {'dimension_reference_label_scale': True}, {'dimension_reference_label_scale': 5}):
        with pytest.raises(config.ConfigError):
            config._check_benchmark_figures({'caption_legends': wrong}, set())


def test_hci_seeds_may_be_named_by_their_shell_and_the_caption_keeps_the_thresholds():
    label = r'HCI ($\epsilon$ from 1e-3 to 5e-5), HF seed'
    assert figure_legends.hci_seed_named_by_its_shell(label) == 'HCI, closed shell'
    assert figure_legends.hci_seed_named_by_its_shell(r'HCI ($\epsilon$ from 1e-2 to 1e-4)') == 'HCI'      # one seed: the box names it
    assert (figure_legends.hci_seed_named_by_its_shell(label.replace('HF', 'AF') + ', spin completed every iteration')
            == 'HCI, open shell + spin completion')
    fig, ax = plt.subplots()
    for k, seed in enumerate(('HF', 'AF')):       # two seeds: the seed is not a part every entry shares
        ax.plot([1, 10], [k + 1, k + 2], label=label.replace('HF', seed))
    plots.legend_below(fig, np.array([[ax]]))
    details = figure_legends.compact(fig, hci_seed_named_by_shell=True)
    assert list(fig.legend_entries) == ['HCI, closed shell', 'HCI, open shell']
    assert any(label in detail for detail in details)
    plt.close(fig)


def test_ablation_arms_may_be_named_by_what_each_ablates_and_the_caption_keeps_the_full_entries():
    from sqdlab import config
    fig, ax = plt.subplots()
    originals = ['Adaptive sector admission + adaptive shot allocation', 'Adaptive sectors + uniform allocation',
                 'Adaptive sector admission + uniform sampling over all SDs of a sector', 'Fixed sectors + uniform allocation']
    for k, label in enumerate(originals):
        ax.plot([1, 10], [k + 1, k + 2], label=label)
    plots.legend_below(fig, np.array([[ax]]))
    details = figure_legends.compact(fig, ablation_arm_names=True)
    assert list(fig.legend_entries) == ['SQuAD', 'Equal shots per sector', 'Uniform within sector', 'Fixed sector list']
    assert all(any(original in detail for detail in details) for original in originals)
    plt.close(fig)
    config._check_benchmark_figures({'caption_legends': {'ablation_of_the_method_arm_names': True, 'ablation_of_the_method_text_scale': 1.2}}, set())
    for wrong in ({'ablation_of_the_method_arm_names': 'yes'}, {'ablation_of_the_method_text_scale': 0}):
        with pytest.raises(config.ConfigError):
            config._check_benchmark_figures({'caption_legends': wrong}, set())


def test_the_benchmark_text_scale_is_given_per_view():
    from sqdlab import config
    config._check_benchmark_figures({'caption_legends': {'benchmark_text_scale': {'dimension': 1.15}}}, set())
    for wrong in ({'benchmark_text_scale': {'inset': 1.15}}, {'benchmark_text_scale': {'shots': True}}, {'benchmark_text_scale': 1.15}):
        with pytest.raises(config.ConfigError):
            config._check_benchmark_figures({'caption_legends': wrong}, set())


def test_two_legends_go_to_their_corners_at_one_size_and_the_option_is_checked():
    # owner, 2026-12-11 ([2Fe-2S] versus dimension): HCI in a legend at lower left, every other curve at upper right
    from sqdlab import config
    from sqdlab.figures_shared import HCI_LOWER_LEFT_OTHERS_UPPER_RIGHT
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.loglog([2, 100], [1, .002], 'o-', label='SQuAD')         # upper left to lower right: both other corners are free
    ax.plot([3, 90], [.8, .003], 's-', label='UCJ-SQD')
    ax.plot([2.5, 80], [.9, .0025], 'P:', label='HCI, HF seed')
    ax.plot([2.2, 70], [.7, .004], 'X:', label='HCI, AF seed')
    ax.set(xlim=(1, 200), ylim=(.001, 2), xlabel='Subspace dimension', ylabel='Absolute energy error (Ha)')
    plots.legend_below(fig, np.array([[ax]]))
    assert figure_legends.grouped(fig, corner_groups=HCI_LOWER_LEFT_OTHERS_UPPER_RIGHT)
    fig.draw_without_rendering()
    legends = [artist for artist in ax.get_children() if isinstance(artist, Legend)]
    assert len(legends) == 2 and not fig.legends
    frame = ax.get_window_extent()
    for legend in legends:
        labels, box = [t.get_text().replace('\n', ' ') for t in legend.get_texts()], legend.get_window_extent()
        right, upper = (box.x0 + box.x1) / 2 > (frame.x0 + frame.x1) / 2, (box.y0 + box.y1) / 2 > (frame.y0 + frame.y1) / 2
        assert (labels, right, upper) in ((['SQuAD', 'UCJ-SQD'], True, True), (['HCI, HF seed', 'HCI, AF seed'], False, False))
    assert len({legend.get_texts()[0].get_fontsize() for legend in legends}) == 1
    assert not legends[0].get_window_extent().overlaps(legends[1].get_window_extent())
    plt.close(fig)
    config._check_benchmark_figures({'dimension_hci_legend_lower_left_others_upper_right': True}, set())
    for wrong in ({'dimension_hci_legend_lower_left_others_upper_right': 'yes'},
                  {'dimension_hci_legend_lower_left_others_upper_right': True, 'caption_legends': {'dimension_columns': [2, 2]}}):
        with pytest.raises(config.ConfigError):
            config._check_benchmark_figures(wrong, set())
