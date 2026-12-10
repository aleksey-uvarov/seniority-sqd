"""Sampling counts must exclude completion and retain actual shot denominators."""
import numpy as np
import pandas as pd
import pytest

from sqdlab.ablation_sampling import draw_counts, point_means, uniform_shots


def test_raw_seen_counts_include_later_draws_of_previously_completed_sds():
    # Round 1: two raw draws, plus two spin partners in the solve. Round 2
    # observes one partner: U becomes three even though no new SD enters the bag.
    history = pd.DataFrame({'round': [1, 1, 2, 2], 'uid': ['a', 'b', 'a', 'b'],
                            'seen_count': [2, 0, 3, 0], 'shots_cumulative': [10, 0, 20, 0],
                            'new_dets_this_round': [2, 0, 0, 0]})
    counts = draw_counts(history)
    assert counts.sampled.tolist() == [2, 3]
    assert counts.shots.tolist() == [10, 20]
    bad = history.copy()
    bad.loc[0, 'seen_count'] = np.nan
    with pytest.raises(ValueError, match='Missing'):
        draw_counts(bad)
    with pytest.raises(ValueError, match='Duplicate'):
        draw_counts(pd.concat([history, history.iloc[:1]]))


def test_stopped_seeds_are_carried_forward_and_ratios_are_averaged_per_run():
    points = pd.DataFrame({'system': 's', 'arm': 'a', 'label': 'A', 'seed': [1, 2, 2],
                           'round': [1, 1, 2], 'point': [1, 1, 2], 'shots': [10, 20, 40],
                           'sampled': [2, 2, 4], 'dimension': [4, 6, 8],
                           'distinct_fraction': [.2, .1, .1], 'repeat_fraction': [.8, .9, .9]})
    means = point_means(points)
    assert means.seeds.tolist() == [2, 2]
    assert means.shots.tolist() == [15, 25]
    assert means.dimension.tolist() == [5, 6]
    assert means.distinct_fraction.tolist() == pytest.approx([.15, .15])
    assert means.iloc[-1].distinct_fraction != pytest.approx(3 / 25)
    points.loc[2, ['sampled', 'distinct_fraction', 'repeat_fraction']] = np.nan
    assert np.isnan(point_means(points).iloc[-1].sampled)


def test_uniform_uses_actual_integer_allocation(tmp_path):
    sample = tmp_path / 'sample.jsonl'
    allocation = tmp_path / 'shot_allocation_example_shots10_uniform.txt'
    allocation.write_text('ucsf_a 3\nucsf_b 3\nucsf_c 3\nTOTAL 9\n')
    shots, issue = uniform_shots(pd.Series({'sample_jsonl': str(sample), 'shots': 10}))
    assert shots == 9 and not issue
    allocation.write_text('ucsf_a 3\nTOTAL 10\n')
    with pytest.raises(ValueError, match='TOTAL'):
        uniform_shots(pd.Series({'sample_jsonl': str(sample), 'shots': 10}))
    allocation.unlink()
    shots, issue = uniform_shots(pd.Series({'sample_jsonl': str(sample), 'shots': 10}))
    assert np.isnan(shots) and issue


def test_ucj_keeps_only_this_study_systems_and_declared_minimum(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from sqdlab import ablation_sampling as sampling
    source = tmp_path / 'ucj.csv'
    pd.DataFrame({'shots': [100, 1000], 'reps': 3, 'seed': 1, 'split_spins': True,
                  'pool_alpha_and_beta_strings': True, 'status': 'success',
                  'SDs_pre_split': [5, 10], 'SDs_final': [20, 40]}).to_csv(source, index=False)
    rows = pd.DataFrame({'system': ['mine', 'mine', 'other'], 'shots': [100, 1000, 1000],
                         'seed': 1, 'ucj_repetitions': 3, 'frame': 'HF', 'dim': [20, 40, 999],
                         'source_file': [str(source), str(source), 'absent.csv']})
    monkeypatch.setattr(sampling.benchmark_curves, 'declared', lambda _: {sampling.UCJ: 'table.csv'})
    monkeypatch.setattr(sampling.benchmark_curves, 'read_baseline_runs', lambda _: rows)
    monkeypatch.setattr(sampling.benchmark_curves, 'baseline_rows', lambda table, *_: table)
    monkeypatch.setattr(sampling.benchmark_curves, 'smallest_shots', lambda _: {sampling.UCJ: 1000})
    points = sampling.ucj_points(SimpleNamespace(systems={'mine': None}))
    assert points.system.tolist() == ['mine']
    assert points.shots.tolist() == [1000]
    assert points.sampled.tolist() == [10]
    assert points.dimension.tolist() == [40]
