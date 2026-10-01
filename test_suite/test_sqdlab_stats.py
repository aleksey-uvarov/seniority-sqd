import numpy as np
import pytest
from sqdlab.stats import geometric_summary,lognormality,power_warning,paired_effect,bh_adjust

def test_geometric_summary_and_zero_policy():
    assert geometric_summary([1,4])['geom_mean']==2
    assert np.isnan(geometric_summary([0,4])['geom_mean'])

def test_power_resolution():
    assert power_warning(5)['min_two_sided_p']==0.0625
    assert power_warning(5)['warning']
    assert not power_warning(6)['warning']

def test_lognormality_and_degenerate_inputs():
    x=np.exp(np.random.default_rng(8).normal(0,2,100))
    assert lognormality(x)['shapiro_raw_p']<1e-4
    assert np.isnan(lognormality([1,1,1])['shapiro_log_p'])
    assert lognormality([0,1,2])['nonpositive']==1

def test_paired_exact_resolution_and_bh():
    r=paired_effect(np.ones(5),np.exp(-np.arange(1,6)))
    assert r['p']==pytest.approx(0.0625)
    assert r['win_rate']==1
    assert np.allclose(bh_adjust([.01,.04,.03]),[.03,.04,.04])
