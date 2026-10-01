"""Parity of regenerated summaries with a notebook CSV."""
import numpy as np
import pandas as pd
import pytest
from sqdlab import parity


def cells():
    return pd.DataFrame({'condition': 'c', 'system': ['1.10', '1.10', '1.50'], 'method': ['en', 'en', 'uniform'],
                         'rounds': [3., 9., np.nan], 'shots': [10000] * 3, 'geom_mean': [1e-3, 2e-3, 3e-3], 'n': [5, 5, 5],
                         'mean_dim': [100., 200., 300.]})


def spec(tmp_path, notebook, **extra):
    path = tmp_path / 'notebook.csv'
    notebook.to_csv(path, index=False)
    return {'name': 'x', 'notebook': str(path), 'filter': {'condition': 'c'},
            'keys': {'input_molecule': 'system', 'adaptive_sampling_scorer': 'method', 'adaptive_n_rounds': 'rounds', 'shots': 'shots'},
            **extra}


def notebook(**changes):
    frame = pd.DataFrame({'input_molecule': [1.1, 1.1, 1.5], 'adaptive_sampling_scorer': ['en', 'en', 'uniform'],
                          'adaptive_n_rounds': [3., 9., np.nan], 'shots': [10000] * 3, 'geom_mean': [1e-3, 2e-3, 3e-3],
                          'n': [5, 5, 5], 'mean_sds': [100., 200., 300.]})
    for column, values in changes.items():
        frame[column] = values
    return frame


def test_identical_summaries_reach_parity_and_numbers_match_strings_and_missing(tmp_path):
    s = spec(tmp_path, notebook())
    table = parity.compare(cells(), s)          # 1.1 = "1.10", missing rounds = missing rounds
    assert table.matched.all() and (table.geom_mean_rel_diff == 0).all()
    assert parity.summarize('x', table, s)[-2].endswith('yes.**')


def test_a_different_replicate_count_or_value_is_reported_with_the_declared_note(tmp_path):
    s = spec(tmp_path, notebook(n=[6, 5, 5], geom_mean=[1.1e-3, 2e-3, 3e-3]), note='the notebook counted a sixth sample')
    table = parity.compare(cells(), s)
    lines = parity.summarize('x', table, s)
    assert lines[-2].endswith('no.** the notebook counted a sixth sample')
    assert table.geom_mean_rel_diff.max() == pytest.approx(.1 / 1.1)
    assert any('1 differ, of which 1 have another replicate count' in line for line in lines)


def test_rows_without_a_counterpart_and_recoded_labels(tmp_path):
    frame = notebook(adaptive_sampling_scorer=['en', 'en', 'block'])
    table = parity.compare(cells(), spec(tmp_path, frame))
    assert table.matched.tolist() == [True, True, False]
    frame = notebook(input_molecule=['full', 1.1, 1.5])
    s = spec(tmp_path, frame, recode={'input_molecule': {'full': 1.1}})
    assert parity.compare(cells(), s).matched.all()
