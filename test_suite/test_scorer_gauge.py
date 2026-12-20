"""
test_suite/test_scorer_gauge.py
-------------------------------
Regression tests for the determinant phase convention between pyci and
Helm_between_SDs, and for the EN / EN-bandit (LOO) scorers that depend on it.
See docs/reference/adaptive_scorer_gauge_and_floors.md.

Uses a tiny asymmetric H4 / STO-3G FCIDUMP (4 orbitals, 2a2b, 36 determinants)
built in a tmp dir, so it needs no external files.

Run:
    pytest -q test_suite/test_scorer_gauge.py
"""

import itertools
import os
import sys

import numpy as np
import pytest

# make the repo-root modules importable when run from anywhere
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import pyci  # noqa: E402
from pyscf import ao2mo, gto, scf, tools  # noqa: E402

from fcidump_orbene import fcidump_to_utilcsf  # noqa: E402
from utilcsf import (  # noqa: E402
    Helm_between_SDs, obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin,
)
from utils_sample_reallocation_optimized import (  # noqa: E402
    DIV_GUARD, GlobalContext, ReoptScorerArgs, StateSnapshot, _spinorb_to_ab,
    adaptive_sample, make_en_bandit_loo_scorer, make_en_scorer,
    make_pyci_diagonalizer, pyci_to_interleaved_phase,
)


@pytest.fixture(scope="module")
def h4(tmp_path_factory):
    """Full determinant list of an H4 chain plus both Hamiltonian matrices:
    Hh from Helm_between_SDs (interleaved phase) and Hp from pyci."""
    # Unequal spacings so symmetry does not zero out the couplings under test.
    mol = gto.M(atom="H 0 0 0; H 0 0 1.0; H 0 0 2.1; H 0 0 3.3",
                basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    h2 = ao2mo.kernel(mol, mf.mo_coeff)
    path = str(tmp_path_factory.mktemp("h4") / "h4_gauge")
    tools.fcidump.from_integrals(path, h1, h2, norb, mol.nelectron,
                                 nuc=mf.energy_nuc(), ms=0)

    Enuc, obt_s, tbt_s, _, nelec = fcidump_to_utilcsf(
        tools.fcidump.read(path), mo_energy_file=None, verbose=False, source="diag_h1")
    obt, tbt = obt_phys_spatial_to_spin(obt_s), tbt_phys_spatial_to_spin(tbt_s)
    na = nb = nelec // 2

    sds = []
    for a in itertools.combinations(range(norb), na):
        for b in itertools.combinations(range(norb), nb):
            occ = np.zeros(2 * norb)
            occ[[2 * i for i in a]] = 1.0
            occ[[2 * i + 1 for i in b]] = 1.0
            A, B = _spinorb_to_ab(occ)
            sds.append([[occ], [(A << norb) | B], np.array([1.0])])
    occm = np.array([sd[0][0] for sd in sds])
    n = len(sds)

    Hh = np.array([[Helm_between_SDs(Enuc, obt, tbt, occm[i], occm[j], lrdm=False)
                    for j in range(n)] for i in range(n)])

    ham = pyci.hamiltonian(path)
    wfn = pyci.fullci_wfn(ham.nbasis, na, nb)
    for sd in sds:
        wfn.add_det(list(_spinorb_to_ab(sd[0][0])))
    op = pyci.sparse_op(ham, wfn)
    # get_element only returns the stored triangle: query (max, min).
    Hp = np.array([[op.get_element(max(i, j), min(i, j)) for j in range(n)]
                   for i in range(n)])
    Hp[np.diag_indices_from(Hp)] += ham.ecore

    return dict(path=path, Enuc=Enuc, obt=obt, tbt=tbt, nelec=nelec,
                sds=sds, occm=occm, Hh=Hh, Hp=Hp)


def _bag(h4, n_bag=12):
    """Indices of the n_bag heaviest FCI determinants (the bag), and the rest."""
    _, v = np.linalg.eigh(h4["Hp"])
    order = np.argsort(-np.abs(v[:, 0]))
    return order[:n_bag], order[n_bag:]


def _diagonalize_bag(h4, bag_idx):
    bag = [h4["sds"][i] for i in bag_idx]
    E0, c = make_pyci_diagonalizer(h4["path"], h4["nelec"])(bag, tol=1e-12)
    return bag, E0, np.asarray(c)


def test_phase_relates_helm_and_pyci_hamiltonians(h4):
    D = pyci_to_interleaved_phase(h4["occm"])
    Hh, Hp = h4["Hh"], h4["Hp"]
    assert np.any(D < 0) and np.any(D > 0)       # the gauge is non-trivial here
    assert not np.allclose(Hh, Hp, atol=1e-8)    # the raw matrices really differ
    np.testing.assert_allclose(Hh, D[:, None] * Hp * D[None, :], atol=1e-10)


def test_phase_fixed_pyci_vector_is_a_helm_eigenvector(h4):
    bag_idx, _ = _bag(h4)
    _, E0, c = _diagonalize_bag(h4, bag_idx)
    Hh_bag = h4["Hh"][np.ix_(bag_idx, bag_idx)]
    Dc = pyci_to_interleaved_phase(h4["occm"][bag_idx]) * c
    assert np.abs(Hh_bag @ Dc - E0 * Dc).max() < 1e-8
    # ...and the raw pyci vector is not (this is the bug the phase fixes).
    assert np.abs(Hh_bag @ c - E0 * c).max() > 1e-4


def test_en_scorer_matches_pyci_only_reference(h4):
    bag_idx, cand_idx = _bag(h4)
    bag, E0, c = _diagonalize_bag(h4, bag_idx)
    sds = h4["sds"]
    probs = np.random.default_rng(1).random(len(sds))
    probs /= probs.sum()

    snap = StateSnapshot(
        uid="s", state=None,
        seen_indices={int(sds[i][1][0]) for i in bag_idx}, unseen_probs={},
        samples_drawn=0, prior_weight=1.0, probabilities=probs,
        det_arrays=[sd[0][0] for sd in sds],
        det_decimals=[int(sd[1][0]) for sd in sds],
    )
    ctx = GlobalContext(
        all_discovered_sds=bag,
        all_discovered_decimals={int(sd[1][0]) for sd in bag},
        round_number=1, total_rounds=2,
        ground_state_energy=E0, ground_state_vector=c,
    )
    args = ReoptScorerArgs(Enuc=h4["Enuc"], obt=h4["obt"], tbt=h4["tbt"], fcidump_path=h4["path"], nelec=h4["nelec"])
    score = make_en_scorer(args)(snap, ctx)

    # Reference built from pyci's own matrix and vector only (one convention,
    # no phase helper involved).  h_coupling is squared, so its overall sign
    # per candidate does not matter.
    Hp = h4["Hp"]
    V = Hp[np.ix_(cand_idx, bag_idx)] @ c
    denom = np.diag(Hp)[cand_idx] - E0
    keep = denom >= DIV_GUARD
    ref = np.sum(probs[cand_idx][keep] * V[keep] ** 2 / denom[keep])
    assert score == pytest.approx(ref, rel=1e-8)


def test_loo_closed_form_matches_explicit_deflated_sum(h4):
    bag_idx, _ = _bag(h4)
    bag, E0, c = _diagonalize_bag(h4, bag_idx)

    # Definition of q_d with the explicit coupling sum, phase-consistent.
    Hh_bag = h4["Hh"][np.ix_(bag_idx, bag_idx)]
    Dc = pyci_to_interleaved_phase(h4["occm"][bag_idx]) * c
    h = np.diag(Hh_bag)
    sigma_tilde = Hh_bag @ Dc - Dc * h
    q_explicit = sigma_tilde ** 2 / ((1.0 - Dc ** 2) * (h - E0))

    shots = 1000
    snap = StateSnapshot(
        uid="s", state=None,
        seen_indices={int(sd[1][0]) for sd in bag}, unseen_probs={},
        samples_drawn=shots, prior_weight=1.0,
        probabilities=np.full(len(bag), 1.0 / len(bag)),
        det_arrays=[sd[0][0] for sd in bag],
        det_decimals=[int(sd[1][0]) for sd in bag],
    )
    ctx = GlobalContext(
        all_discovered_sds=bag,
        all_discovered_decimals={int(sd[1][0]) for sd in bag},
        round_number=1, total_rounds=2,
        ground_state_energy=E0, ground_state_vector=c,
        extra={"total_shots_so_far": shots},
    )
    args = ReoptScorerArgs(Enuc=h4["Enuc"], obt=h4["obt"], tbt=h4["tbt"],
                           diagonalize_fn=lambda *a, **k: None)
    # beta=0 removes the SW-UCB bonus, so on the first call the score is G_hat.
    score = make_en_bandit_loo_scorer(args, beta=0.0)(snap, ctx)
    assert score == pytest.approx(q_explicit.sum() / shots, rel=1e-8)


def test_adaptive_sample_survives_a_failed_round_diagonalization(h4):
    """A failed mid-run solve must not leave a stale ground state for the next
    round's scorer (whose bag has grown since): that round falls back instead."""
    sds = h4["sds"]
    rng = np.random.default_rng(3)
    tagged = []
    for k, idx in enumerate((np.arange(0, len(sds), 2), np.arange(1, len(sds), 2))):
        amp = rng.normal(size=idx.size)
        amp /= np.linalg.norm(amp)
        state = ([sds[i][0][0] for i in idx], [int(sds[i][1][0]) for i in idx], amp)
        tagged.append((state, f"s{k}"))

    real = make_pyci_diagonalizer(h4["path"], h4["nelec"])
    calls = [0]

    def flaky(all_sds, tol=1e-8):
        calls[0] += 1
        if calls[0] == 2:
            raise RuntimeError("simulated eigensolver failure")
        return real(all_sds, tol=tol)

    args = ReoptScorerArgs(Enuc=h4["Enuc"], obt=h4["obt"], tbt=h4["tbt"], fcidump_path=h4["path"], nelec=h4["nelec"],
                           diagonalize_fn=flaky)
    _, _, _, round_summary = adaptive_sample(
        tagged, 40, {"s0": 0.5, "s1": 0.5}, make_en_scorer(args),
        np.random.default_rng(0), args, n_rounds=4)
    assert [r["E0"] is None for r in round_summary] == [False, True, False, False]
    # the bag grew across the failed round, so a stale vector would have been the wrong length
    assert round_summary[1]["cumulative_unique_dets"] > round_summary[0]["cumulative_unique_dets"]
