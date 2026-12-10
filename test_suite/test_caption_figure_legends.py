"""Presentation changes retain curve identity, numerical data and caption evidence."""
import numpy as np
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
    assert list(fig.legend_entries) == ['SQuAD', 'UCJ-SQD (sampled SDs)',
                                       'Adaptive sectors and allocation', 'Random-CR (Cartesian product)']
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
