"""The diagnostics of one setting of the new-loop grid (sqdlab.setting_diagnostics, 2026-11-25): the selection of its runs, the partition of
the determinants into UCSF states by their open-shell orbitals, the exact and the missing weight per state with the per-run checks, the
study key, and the zero band of the per-state figures."""
import os
import sys
from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from sqdlab import setting_diagnostics as sd  # noqa: E402
from sqdlab.config import ConfigError, load_study  # noqa: E402
from sqdlab.store import read  # noqa: E402
from test_suite.study_data import load_study_or_skip  # noqa: E402

GRID = os.path.join(_ROOT, 'studies', 'n2_10o_rounds_and_shots_decided_during_the_run_grid.toml')
REPORT = os.path.join(_ROOT, 'results', 'n2', 'rounds_and_shots_decided_during_the_run_grid')


def test_open_shell_orbitals_and_their_mask():
    assert sd.open_shell_mask('0-3-5') == 0b101001 and sd.open_shell_mask('') == 0 and sd.open_shell_mask(np.nan) == 0
    assert sd.orbitals_text(0b101001) == '0-3-5' and sd.orbitals_text(0) == ''


def test_the_runs_of_a_setting_are_its_designs_runs_at_every_held_level():
    runs = pd.DataFrame({'design': ['d', 'd', 'd', 'e'], 'f': ['x', 'x', 'y', 'x'], 'g': [1e-2, 1e-3, 1e-2, 1e-2]})
    chosen = sd.selected_runs(runs, {'design': 'd', 'held': {'f': 'x', 'g': 0.01}})
    assert chosen.index.tolist() == [0]


def test_the_checks_of_a_run():
    checks = pd.DataFrame([dict(states_one_per_pattern=True, states_ndets_match=True, weight_on_unlisted_patterns=1e-15, shots_of_the_states=10.0,
                                shots_used=10.0, states_with_shots=3, funded_states_round_table=3, exact_weight_sum=1.0, missing_weight_sum=.25,
                                weight_inside=.75, diagonalized_determinants_without_a_state=0, final_state_in_the_sampling_frame=True),
                           dict(states_one_per_pattern=True, states_ndets_match=True, weight_on_unlisted_patterns=1e-7, shots_of_the_states=10.0,
                                shots_used=11.0, states_with_shots=3, funded_states_round_table=4, exact_weight_sum=1 - 1e-7, missing_weight_sum=.25,
                                weight_inside=.75 - 1e-7, diagonalized_determinants_without_a_state=1, final_state_in_the_sampling_frame=True)])
    out = sd.with_verdicts(checks)
    assert out.ok.tolist() == [True, False]
    assert out.loc[1, ['ok_exact_weights_sum_to_one', 'ok_shots', 'ok_funded_states', 'ok_every_diagonalized_determinant_has_a_state']].tolist() == [False] * 4
    assert bool(out.loc[1, 'ok_missing_weights'])          # 0.25 = 1 - (0.75 - 1e-7) - 1e-7


def test_the_states_of_the_n2_runs_partition_the_space_and_their_weights_add_up():
    # the stored N2 grid report (read only): the seven runs at 1.10 A of the declared setting
    study = load_study_or_skip(GRID)
    if not os.path.isdir(os.path.join(REPORT, 'csv')):
        pytest.skip('the N2 grid report is not on disk')
    runs = pd.concat([read(REPORT, 'factorial_runs'), read(REPORT, 'factorial_extension_runs')], ignore_index=True)
    runs = runs[runs.system.astype(str) == '1.10']
    section = dict(study.sections['rounds_decided_during_the_run'], setting_diagnostics=[dict(
        name='s', title='t', design='highest_scored_state_gets_b', remaining_exact_weight=True, remaining_exact_weight_per_round='points',
        held=dict(allocation_scorer='en_noamp', fixed_shots_to_highest_scored_state=10000, energy_lowering_threshold=0.01, admission_threshold=0.0001))])
    study = replace(study, sections={**study.sections, 'rounds_decided_during_the_run': section})
    states, checks, histogram, by_round = sd.compute(study, runs, REPORT)
    assert len(checks) == 7 and checks.ok.all()
    assert list(states.columns) == sd.STATE_COLUMNS and len(states) == 7 * 512        # every open-shell pattern of (10o, 5+5e), once per run
    per_run = states.groupby('run').agg(exact=('exact_weight', 'sum'), ndets=('ndets', 'sum'), missing=('exact_weight_missing', 'sum'))
    assert np.allclose(per_run.exact, 1.0, atol=1e-12) and (per_run.ndets == 63504).all()
    inside = checks.set_index('run').weight_inside
    assert np.allclose(per_run.missing, 1 - inside.reindex(per_run.index), atol=1e-12)
    assert (states.groupby('run').shots_total.sum() == checks.set_index('run').shots_used.reindex(per_run.index)).all()
    assert set(histogram.run) == set(checks.run) and set(histogram.score) <= {'score', 'admission_support_residual_norm',
                                                                              'admission_two_state_energy_lowering'}
    # after every round (2026-11-25): every pattern once per run and round; the last round is the end of the run; nothing rises
    assert list(by_round.columns) == sd.BY_ROUND_COLUMNS and checks.ok_by_round.all() and (checks.missing_weight_rises == 0).all()
    assert len(by_round) == 512 * int(checks.rounds.sum())
    last = by_round[by_round['round'] == by_round.run.map(by_round.groupby('run')['round'].max())]
    assert np.allclose(last.groupby('run').exact_weight_missing.sum(), per_run.missing, atol=1e-12)
    totals = by_round.groupby(['run', 'open_shell_orbitals'], dropna=False).shots_in_round.sum().groupby('run').sum()
    assert (totals == checks.set_index('run').shots_used.reindex(totals.index)).all()


def test_the_setting_is_declared_explicitly(tmp_path):
    text = open(GRID).read()
    held = 'held = { allocation_scorer = "en_noamp", fixed_shots_to_highest_scored_state = 10000, energy_lowering_threshold = 0.0001, admission_threshold = 0.0001 }'
    assert text.count(held) == 1
    for broken, message in ((text.replace(held, held.replace('energy_lowering_threshold = 0.0001,', 'energy_lowering_threshold = 0.0002,'), 1), 'one level'),
                            (text.replace(held, held.replace(', admission_threshold = 0.0001', ''), 1), 'one level'),
                            (text.replace('remaining_exact_weight = true', 'remaining_exact_weight = "yes"', 1), 'remaining_exact_weight'),
                            (text.replace('remaining_exact_weight_per_round = "points"', 'remaining_exact_weight_per_round = true', 1),
                             'must be "points" or "heat_map"')):
        assert broken != text
        (tmp_path / 's.toml').write_text(broken)
        with pytest.raises(ConfigError, match=message):
            load_study(tmp_path / 's.toml')


def test_a_zero_goes_to_the_band_labelled_0_below_every_drawn_value():
    import matplotlib.pyplot as plt
    from sqdlab import figures_setting_diagnostics
    fig, ax = plt.subplots()
    ax.plot([1, 2, 3], [1e2, 1e3, 1e4])
    ax.set(xscale='log', yscale='log')
    figures_setting_diagnostics.at_the_bottom(ax, [4, 5], marker='x', color='gray', label='zero')
    figures_setting_diagnostics.zero_band(ax)
    low, high = np.log10(ax.get_ylim())
    assert (2 - low) / (high - low) >= figures_setting_diagnostics.ZERO_BAND          # the smallest value lies above the band
    assert [t.get_text() for t in ax.texts] == ['0']
    plt.close(fig)
    ranked = figures_setting_diagnostics.ranked_states(pd.DataFrame({'open_shell_orbitals': ['', '0-1', '', '0-1'], 'exact_weight': [.9, .1, .9, .1],
                                                 'lead_sen': [0, 2, 0, 2], 'seed': [1, 1, 2, 2], 'shots_total': [10, 0, 30, 0],
                                                 'exact_weight_missing': [0.0, .1, .01, .1], 'listed_by_the_run': [True] * 4}))
    assert ranked['rank'].tolist() == [1, 2] and ranked.shots.tolist() == [20.0, 0.0] and ranked.missing_zero.tolist() == [1, 0]


def test_a_seniority_has_one_colour_in_every_figure():
    from sqdlab import figures_setting_diagnostics
    assert np.allclose(figures_setting_diagnostics.seniority_color(4, [4, 6, 8, 10]), figures_setting_diagnostics.seniority_color(4, [0, 2, 4]))
    assert not np.allclose(figures_setting_diagnostics.seniority_color(4, [0, 4]), figures_setting_diagnostics.seniority_color(6, [0, 6]))


def test_the_mean_missing_weight_after_a_round_keeps_an_ended_seed_at_its_last_round():
    from sqdlab import figures_setting_diagnostics
    by_round = pd.DataFrame({'run': [1, 1, 1, 1, 2, 2], 'round': [1, 1, 2, 2, 1, 1], 'open_shell_orbitals': [np.nan, '0-1'] * 3,
                             'exact_weight_missing': [.1, .05, .02, .05, .3, 0.0]})
    ranked = pd.DataFrame({'open_shell_orbitals': [np.nan, '0-1'], 'rank': [1, 2], 'exact_weight': [.9, .1], 'lead_sen': [0, 2]})
    means, running = figures_setting_diagnostics.missing_by_round(by_round, ranked)
    assert running.to_dict() == {1: 2, 2: 1}
    round_2 = means[means['round'] == 2].set_index('rank')
    assert round_2.loc[1, 'missing'] == pytest.approx((.02 + .3) / 2) and round_2.loc[2, 'missing'] == pytest.approx(.025)
    assert round_2.loc[2, 'zero_seeds'] == 1 and (round_2.seeds == 2).all()
