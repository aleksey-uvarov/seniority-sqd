"""The scorer presentation keeps its all-geometry log ranges when split into geometry pairs."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sqdlab import figures_policies_after_every_round as policies
from sqdlab import figures_benchmark_after_every_round as original
from sqdlab import plots
from sqdlab.config import load_study


def test_paired_costs_preserve_each_original_panel_and_its_shared_range(tmp_path, monkeypatch):
    study = load_study('studies/n2_10o_rounds_and_shots_decided_during_the_run_grid.toml')
    systems = list(study.systems)
    means, ends = [], []
    for i, system in enumerate(systems):
        for r in (1, 2, 3):
            means.append(dict(system=system, b=0., round=r, dimension=r * 100, dimension_sd=5.,
                              shots_so_far=r * 1000, shots_so_far_sd=20., error_mean=.1 / r * (i + 1),
                              error_low=.08 / r * (i + 1), error_high=.12 / r * (i + 1)))
        ends.append(dict(system=system, b=0., dimension=300., shots_used=3000., error_after=.02 * (i + 1),
                         error_after_low=.015 * (i + 1), error_after_high=.025 * (i + 1), seeds=7, rounds=[3]))
    means, ends = pd.DataFrame(means), pd.DataFrame(ends)
    curves = [original.Curve(0., 'PT', 'blue', 'o')]
    captures = []

    def capture(fig, *args, **kwargs):
        captures.append(fig)
        return None

    monkeypatch.setattr(original, 'emit', capture)
    monkeypatch.setattr(policies, 'emit', capture)
    monkeypatch.setattr(plots, 'place_point_labels', lambda fig: None)
    try:
        for axis in ('dimension', 'shots'):
            original.after_every_round_figure(study, tmp_path, 'old', 'scorers', systems, axis, means, ends, curves, [],
                 pd.DataFrame(), pd.DataFrame(), means, subtitle_text=None, setting='', epsilon_1_text='', what='PT',
                 folder='hyperparameter_tuning', with_inset=False)
        policies.paired_cost_figures(study, tmp_path, dict(name='new', title='scorers', folder='hyperparameter_tuning'),
                                    systems, means, ends, curves, means, '', '')
        assert len(captures) == 2 + len(systems)
        for i, fig in enumerate(captures[2:]):
            assert tuple(fig.get_size_inches()) == (10., 4.8)
            assert len(fig.axes) == 2
            for j, ax in enumerate(fig.axes):
                old = captures[j].axes[i]
                assert ax.get_xscale() == ax.get_yscale() == 'log'
                np.testing.assert_array_equal(ax.get_xlim(), old.get_xlim())
                np.testing.assert_array_equal(ax.get_ylim(), old.get_ylim())
                assert ax.xaxis.label.get_fontsize() == old.xaxis.label.get_fontsize()
                before = [line for line in old.lines if len(line.get_xdata())]
                after = [line for line in ax.lines if len(line.get_xdata())]
                assert len(before) == len(after)
                for a, b in zip(before, after):
                    np.testing.assert_array_equal(a.get_xdata(), b.get_xdata())
                    np.testing.assert_array_equal(a.get_ydata(), b.get_ydata())
    finally:
        plt.close('all')
