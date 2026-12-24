"""notebooks/but_why/direct_selection.py on H2O (6o, 8e, 225 determinants): dense EN-PT2 ranking, sector restriction."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'notebooks'))

from but_why import direct_selection as ds  # noqa: E402
from but_why import selection_scores as ss  # noqa: E402

H2O = REPO / 'hamiltonians/H2O_Symmetric_stretches/h2o_0_96_ccpvdz_6o8e_FCIDUMP'
HARTREE_FOCK_STRING = 0b1111          # orbitals 0-3 doubly occupied


@pytest.fixture(scope='module')
def h2o_space() -> ss.FciSpace:
    return ss.build_fci_space(str(H2O), nelec=(4, 4))


@pytest.fixture(scope='module')
def growth(h2o_space: ss.FciSpace) -> ss.Trajectory:
    """Completed singlet growth from HF: sets of whole configurations, each state the previous set plus its additions."""
    seed = ss.fci_indices(h2o_space, np.array([HARTREE_FOCK_STRING]), np.array([HARTREE_FOCK_STRING]))
    return ss.grow(h2o_space, 'test', seed, ss.cipsi_chooser([4, 10, 30]), complete=True)


def dense_en_pt2(space: ss.FciSpace, state: ss.State) -> np.ndarray:
    """EN-PT2 of every determinant outside the state, 0 for those inside or without a positive denominator (dense H)."""
    dense = space.hamiltonian.toarray()
    coupling = dense[state.indices].T @ state.vector
    denominator = np.diag(dense) - (state.energy - space.ecore)
    value = np.where(denominator > ds.DENOMINATOR_GUARD_HA, coupling ** 2 / np.where(denominator > 0, denominator, 1.0), 0.0)
    value[state.indices] = 0.0
    value[np.abs(coupling) <= ds.RESIDUAL_ZERO_HA] = 0.0
    return value


def test_ranking_is_the_dense_en_pt2_order(h2o_space: ss.FciSpace, growth: ss.Trajectory) -> None:
    state = growth.states[1]
    coupling = np.asarray(h2o_space.hamiltonian[state.indices].T @ state.vector).ravel()
    order, en_pt2, count = ds.en_pt2_order(h2o_space, state.indices, state.energy, coupling)
    expected = dense_en_pt2(h2o_space, state)
    assert np.allclose(en_pt2, expected, atol=1e-13)
    assert count == len(order) == int((expected > 0).sum())
    assert np.all(np.diff(en_pt2[order]) <= 0)                            # best first
    assert not np.isin(order, state.indices).any()


def test_restricting_to_sectors_never_adds_a_determinant_outside_them(h2o_space: ss.FciSpace, growth: ss.Trajectory) -> None:
    state = growth.states[1]
    open_shell = (h2o_space.alpha ^ h2o_space.beta).astype(np.int64)
    ranked = ds.ranked_candidates(h2o_space, state.indices, state.energy, state.vector)
    allowed = {int(m) for m in open_shell[ranked][:10]}
    assert 1 < len(allowed) < len(np.unique(open_shell[ranked]))          # a proper subset of the candidates' sectors
    free_under, free_over = ds.direct_selection_step(h2o_space, state.indices, state.energy, state.vector, 10_000)
    assert not np.isin(open_shell[free_over], list(allowed)).all()        # the unrestricted step does leave the sectors
    for count in (60, 10_000):
        under, over = ds.direct_selection_step(h2o_space, state.indices, state.energy, state.vector, count, allowed)
        assert len(over) > 0 and len(under) <= count
        assert np.isin(open_shell[under], list(allowed)).all() and np.isin(open_shell[over], list(allowed)).all()
    assert np.isin(ds.ranked_candidates(h2o_space, state.indices, state.energy, state.vector, allowed), ranked).all()
    nothing_under, nothing_over = ds.direct_selection_step(h2o_space, state.indices, state.energy, state.vector, count, set())
    assert len(nothing_under) == len(nothing_over) == 0
