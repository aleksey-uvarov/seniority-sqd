import numpy as np
from test_suite.study_data import load_study_or_skip
import pandas as pd
import pytest
from sqdlab.rounds import history_metrics, match_file
from sqdlab.seniority import sector_weights
from pathlib import Path


def test_fci_seniority_weights_known_superposition():
    # |alpha0 beta0> has seniority0; |alpha0 beta1> has seniority2.
    ci = np.array([[np.sqrt(.7), np.sqrt(.3)], [0., 0.]])
    result = sector_weights(ci, 2, (1, 1)).set_index('seniority')
    assert result.loc[0, 'weight'] == pytest.approx(.7)
    assert result.loc[2, 'weight'] == pytest.approx(.3)
    assert result.dimension.sum() == 4
    with pytest.raises(ValueError, match='normalized'):
        sector_weights(ci * 2, 2, (1, 1))


def test_round_metrics_missing_scores_and_funded_zero_new():
    frame = pd.DataFrame({'round':[1,1,1,2,2,2],
        'uid':['a|lead_sen=0','b|lead_sen=2','c|lead_sen=2']*2,
        'score':[np.nan,np.nan,np.nan,0.,1.,3.],
        'shots_adapt':[1,1,1,0,1,3], 'shots_round_total':[1,1,1,0,1,3],
        'shots_cumulative':[1,1,1,1,2,4], 'new_dets_this_round':[1,1,1,0,0,2]})
    rounds, sectors = history_metrics(frame)
    assert np.isnan(rounds.iloc[0].zero_score_share)
    assert rounds.iloc[1].zero_score_share == pytest.approx(1/3)
    assert rounds.iloc[1].funded_zero_new_share == .5  # Unfunded zero excluded.
    assert {'gini', 'score_previous_round_spearman'}.isdisjoint(rounds.columns)      # the rank-stability metrics were dropped
    assert sectors.groupby('round').cumulative_share.sum().to_list() == pytest.approx([1,1])
    old, _ = history_metrics(frame.drop(columns='new_dets_this_round'))
    assert old.funded_zero_new_share.isna().all()


def test_round_metrics_count_funded_states_and_each_sectors_round():
    frame = pd.DataFrame({'round':[1,1,1,2,2,2],
        'uid':['a|lead_sen=0','b|lead_sen=2','c|lead_sen=2']*2,
        'score':[np.nan]*3+[0.,1.,3.], 'shots_adapt':[0,0,0,0,1,3], 'shots_round_total':[4,0,0,0,1,3],
        'shots_cumulative':[4,0,0,4,1,3], 'new_dets_this_round':[2,0,0,0,1,2]})
    rounds, sectors = history_metrics(frame)
    assert rounds.n_funded_cumulative.to_list() == [1, 3]
    by = sectors.set_index(['round', 'lead_sen'])
    assert by.loc[(2, 2), ['n_funded_states', 'shots_round', 'new_dets_round']].to_list() == [2, 4.0, 3.0]
    assert by.loc[(1, 2), ['n_funded_states', 'shots_round', 'new_dets_round']].to_list() == [0, 0.0, 0.0]


def test_round_matching_does_not_pool_round_counts():
    name = 'round_history_x_csf0-9_ucsf0-9_sen6_shots10000_uniform_adaptive_scoreren_expl0.0_adapt1.0_rounds3.csv'
    candidates = pd.DataFrame(dict(fcidump=['x','x'], senset=['0-2-4-6']*2, method=['en']*2,
        shots=[10000]*2, rounds=[3,9], csf_space=['0-9']*2, ucsf_space=['0-9']*2,
        prior=['uniform']*2, exploration=[0.]*2, adaptation=[1.]*2,
        amp_access=[True]*2, enrich_between_rounds=[False]*2))
    matched = match_file(Path(name), candidates)
    assert matched.rounds.to_list() == [3]
    assert match_file(Path(name.replace('shots10000', 'shots777')), candidates).empty


def test_no_round_data_writes_empty_tables_and_no_figures(tmp_path):
    from sqdlab.rounds import run
    from sqdlab.columns import RUN_COLUMNS
    from sqdlab.config import load_study
    metrics, sectors = run(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), pd.DataFrame(columns=RUN_COLUMNS), output_dir=tmp_path)
    assert metrics.empty and sectors.empty
    assert (tmp_path / 'csv' / 'round_metrics.csv').exists() and not (tmp_path / 'figures').exists()


def test_dimension_comparison_interpolates_only_bracketed_values():
    from sqdlab.dimension_comparison import accuracy_dimension, interpolate_error
    curve=pd.DataFrame({'dim':[10,100], 'err':[.1,.001]})
    result=accuracy_dimension(curve,.01)
    assert result['dimension']==pytest.approx(np.sqrt(1000))
    assert result['status'].startswith('log-log')
    assert interpolate_error(curve,np.sqrt(1000))==pytest.approx(.01)
    assert np.isnan(interpolate_error(curve,1000))
    assert accuracy_dimension(curve,1.)['status'].startswith('upper bound')
    assert accuracy_dimension(curve,.00001)['status']=='not reached'
