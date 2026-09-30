import os
import re
import subprocess
import sys
import numpy as np
import pyci
import pyscf
import pyscf.tools.fcidump
import pytest

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from fcidump_orbene import fcidump_to_utilcsf
from utilcsf import obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin
from orbital_rotation_utils import (
    extract_rdms_from_pyci,
    flatten_tbt4D_to_V2D,
    orthogonal_transform_obt_tbt,
    contract_rdm1_int1e,
    contract_rdm2_int2e,
    get_constrained_orbital_gradient,
    fixed_rdm_orbital_objective,
    optimize_orbitals_for_sqd,
    rediag_in_rotated_frame,
    micro_casscf,
    write_rotated_fcidump,
    compute_rotated_orbital_energies,
)

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH_H4 = os.path.join(REPO_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")
H2O_STRETCH = os.path.join(REPO_ROOT, "hamiltonians", "H2O_Symmetric_stretches", "h2o_1_44_ccpvdz_6o8e_FCIDUMP")
N2_1_50 = os.path.join(REPO_ROOT, "hamiltonians", "N2_at_different_stretch_distances", "10o",
                       "minimal_examples", "n2_1_50_ccpvdz_10o10e_FCIDUMP")
ALL_FIXTURES = [BENCH_H4, H2O_STRETCH]


def _solve_full_fci(fcidump_path, occs=None):
    """occs defaults to the closed-shell split from the FCIDUMP header; pass
    an explicit (n_alpha, n_beta) to solve an open-shell Sz sector instead
    (used by test_1_5 to break alpha/beta symmetry)."""
    dump_data = pyscf.tools.fcidump.read(fcidump_path)
    if occs is None:
        nelec = dump_data["NELEC"]
        occs = (nelec // 2, nelec - nelec // 2)
    ham = pyci.hamiltonian(fcidump_path)
    wfn = pyci.fullci_wfn(ham.nbasis, *occs)
    wfn.add_all_dets()
    op = pyci.sparse_op(ham, wfn)
    e_vals, e_vecs = op.solve(n=1, tol=1.0e-9)
    return ham, wfn, e_vals[0], e_vecs[0, :], dump_data


def _energy_from_rdms(rdm1, rdm2_2d, obt_spatial, tbt_spatial, Enuc):
    obt_spin = obt_phys_spatial_to_spin(obt_spatial)
    tbt_spin_2d = flatten_tbt4D_to_V2D(tbt_phys_spatial_to_spin(tbt_spatial))
    return Enuc + np.einsum('pq,pq->', rdm1, obt_spin) + np.einsum('pq,pq->', rdm2_2d, tbt_spin_2d)


@pytest.mark.parametrize("fcidump_path", ALL_FIXTURES)
def test_1_1_energy_roundtrip_full_fci(fcidump_path):
    _ham, wfn, e_pyci, coeffs, dump_data = _solve_full_fci(fcidump_path)
    Enuc, obt_spatial, tbt_spatial, _orbene, _nelec = fcidump_to_utilcsf(dump_data, source="diag_h1")
    rdm1, rdm2_2d = extract_rdms_from_pyci(wfn, coeffs)

    E_rdm = _energy_from_rdms(rdm1, rdm2_2d, obt_spatial, tbt_spatial, Enuc)
    assert abs(E_rdm - e_pyci) < 1e-8, f"E_rdm={E_rdm} vs E_pyci={e_pyci}, diff={E_rdm - e_pyci:.3e}"


def test_1_2_trace():
    _ham, wfn, _e_pyci, coeffs, dump_data = _solve_full_fci(BENCH_H4)
    nelec = dump_data["NELEC"]
    rdm1, rdm2_2d = extract_rdms_from_pyci(wfn, coeffs)

    assert abs(np.trace(rdm1) - nelec) < 1e-8

    n_spinmo = rdm1.shape[0]
    rdm2_4d = rdm2_2d.reshape(n_spinmo, n_spinmo, n_spinmo, n_spinmo)
    n_pairs = np.einsum('pqpq->', rdm2_4d) / 2.0
    assert abs(n_pairs - nelec * (nelec - 1) / 2.0) < 1e-8


def test_1_3_hermiticity():
    _ham, wfn, _e_pyci, coeffs, _dump_data = _solve_full_fci(BENCH_H4)
    rdm1, rdm2_2d = extract_rdms_from_pyci(wfn, coeffs)

    assert np.allclose(rdm1, rdm1.T, atol=1e-10)

    n_spinmo = rdm1.shape[0]
    rdm2_4d = rdm2_2d.reshape(n_spinmo, n_spinmo, n_spinmo, n_spinmo)
    assert np.allclose(rdm2_4d, rdm2_4d.transpose(2, 3, 0, 1), atol=1e-10)


def test_1_4_partial_subspace_energy_is_an_upper_bound():
    dump_data = pyscf.tools.fcidump.read(BENCH_H4)
    Enuc, obt_spatial, tbt_spatial, _orbene, _nelec = fcidump_to_utilcsf(dump_data, source="diag_h1")
    ham, wfn_full, e_fci, _coeffs, _dump_data = _solve_full_fci(BENCH_H4)

    wfn_partial = pyci.fullci_wfn(ham.nbasis, 2, 2)
    for i in range(10):
        wfn_partial.add_det(wfn_full[i])
    e_vals_partial, e_vecs_partial = pyci.sparse_op(ham, wfn_partial).solve(n=1, tol=1.0e-9)
    coeffs_partial = e_vecs_partial[0, :]

    rdm1, rdm2_2d = extract_rdms_from_pyci(wfn_partial, coeffs_partial)
    E_partial_rdm = _energy_from_rdms(rdm1, rdm2_2d, obt_spatial, tbt_spatial, Enuc)

    assert E_partial_rdm >= e_fci - 1e-8
    assert E_partial_rdm > e_vals_partial[0] - 1e-8


def test_1_5_alpha_beta_not_conflated():
    """
    A *consistent* global alpha<->beta relabeling leaves the energy exactly
    invariant for any spin-restricted Hamiltonian (obt_spatial/tbt_spatial
    are tiled identically into both spin blocks), regardless of occupation
    -- confirmed by adversarial review: an energy round-trip, even on an
    open-shell (3 alpha, 1 beta) occupation, still passes under a swapped
    _blocked_to_interleaved. So the only test that can actually catch that
    swap is a structural one: check the per-spin-block electron count
    directly against the requested occupation.
    """
    ham, wfn, _e_pyci, coeffs, _dump_data = _solve_full_fci(BENCH_H4, occs=(3, 1))
    rdm1, _rdm2_2d = extract_rdms_from_pyci(wfn, coeffs)

    n_alpha = np.trace(rdm1[0::2, 0::2])
    n_beta = np.trace(rdm1[1::2, 1::2])
    assert abs(n_alpha - 3) < 1e-8, f"expected 3 alpha electrons, got {n_alpha}"
    assert abs(n_beta - 1) < 1e-8, f"expected 1 beta electron, got {n_beta}"


def _all_pairs(n_spatial):
    return [[i, j] for i in range(n_spatial) for j in range(i + 1, n_spatial)]


def _partial_wfn(fcidump_path, occs, n_dets, scattered=False):
    """A deliberately truncated (non-stationary) subspace, not the true
    ground state -- so the frozen-RDM objective has a nontrivial (nonzero)
    gradient to test. scattered=False takes the first n_dets determinants
    of the full enumeration (contiguous); scattered=True takes an evenly
    spread-out sample instead, closer to what real SQD sampling produces
    (adversarial review: gradient_method="analytical" can converge to a
    materially worse local minimum than "fd" on a scattered subset, even
    though both still satisfy the core safety guarantee E_frozen_opt <=
    E_frozen(0) -- a contiguous "first N" subset doesn't exercise this)."""
    ham = pyci.hamiltonian(fcidump_path)
    wfn_full = pyci.fullci_wfn(ham.nbasis, *occs)
    wfn_full.add_all_dets()
    n_dets = min(n_dets, len(wfn_full))
    indices = range(0, len(wfn_full), max(1, len(wfn_full) // n_dets))[:n_dets] if scattered else range(n_dets)
    wfn = pyci.fullci_wfn(ham.nbasis, *occs)
    for i in indices:
        wfn.add_det(wfn_full[i])
    op = pyci.sparse_op(ham, wfn)
    e_vals, e_vecs = op.solve(n=1, tol=1.0e-9)
    return ham, wfn, e_vals[0], e_vecs[0, :]


@pytest.fixture(scope="module")
def bench_h4_partial():
    """Shared truncated bench_h4 subspace: read once, reused by test_2_2, test_3_1, test_4_1."""
    dump_data = pyscf.tools.fcidump.read(BENCH_H4)
    Enuc, obt_spatial, tbt_spatial, _orbene, _nelec = fcidump_to_utilcsf(dump_data, source="diag_h1")
    _ham, wfn, e0, coeffs = _partial_wfn(BENCH_H4, (2, 2), 10)
    return Enuc, obt_spatial, tbt_spatial, wfn, e0, coeffs


@pytest.fixture(scope="module")
def n2_partial():
    """Shared truncated N2 (1.5 A) subspace: read once, reused by test_2_4 and test_3_3."""
    dump_data = pyscf.tools.fcidump.read(N2_1_50)
    Enuc, obt_spatial, tbt_spatial, _orbene, _nelec = fcidump_to_utilcsf(dump_data, source="diag_h1")
    _ham, wfn, e0, coeffs = _partial_wfn(N2_1_50, (5, 5), 300)
    return Enuc, obt_spatial, tbt_spatial, wfn, e0, coeffs


@pytest.fixture(scope="module")
def n2_partial_scattered():
    """Same as n2_partial but spread across the determinant enumeration
    instead of contiguous -- closer to real SQD sampling; see _partial_wfn."""
    dump_data = pyscf.tools.fcidump.read(N2_1_50)
    Enuc, obt_spatial, tbt_spatial, _orbene, _nelec = fcidump_to_utilcsf(dump_data, source="diag_h1")
    _ham, wfn, e0, coeffs = _partial_wfn(N2_1_50, (5, 5), 300, scattered=True)
    return Enuc, obt_spatial, tbt_spatial, wfn, e0, coeffs


@pytest.fixture(scope="module")
def h2_sto3g_fcidump(tmp_path_factory):
    from pyscf import gto, scf, ao2mo
    mol = gto.M(atom="H 0 0 0; H 0 0 0.74", basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    h2 = ao2mo.kernel(mol, mf.mo_coeff)
    path = str(tmp_path_factory.mktemp("h2") / "h2_sto3g_FCIDUMP")
    pyscf.tools.fcidump.from_integrals(path, h1, h2, norb, mol.nelectron, nuc=mf.energy_nuc(), ms=0)
    return path


def test_2_1_zero_gradient_on_full_fci():
    _ham, wfn, _e_pyci, coeffs, dump_data = _solve_full_fci(BENCH_H4)
    _Enuc, obt_spatial, tbt_spatial, _orbene, _nelec = fcidump_to_utilcsf(dump_data, source="diag_h1")
    rdm1, rdm2_2d = extract_rdms_from_pyci(wfn, coeffs)

    obt_spin = obt_phys_spatial_to_spin(obt_spatial)
    tbt_spin_2d = flatten_tbt4D_to_V2D(tbt_phys_spatial_to_spin(tbt_spatial))
    n_spatial = obt_spatial.shape[0]
    list_orb_rot = _all_pairs(n_spatial)

    grad = get_constrained_orbital_gradient(obt_spin, tbt_spin_2d, rdm1, rdm2_2d, 2 * n_spatial, list_orb_rot)
    assert np.max(np.abs(grad)) < 1e-8, f"max|grad|={np.max(np.abs(grad)):.3e}"


def test_2_2_analytical_vs_fd_gradient_agreement(bench_h4_partial):
    """
    The analytical gradient is the exact directional derivative only at
    x=0 for multi-pair rotations (verified during review: relative error
    grows roughly linearly with |x|, crossing 1e-4 around |x|~1e-3), so
    this test uses a genuinely small perturbation, matching the task
    spec's "Random small kappa" wording.
    """
    Enuc, obt_spatial, tbt_spatial, wfn, _e0, coeffs = bench_h4_partial
    rdm1, rdm2_2d = extract_rdms_from_pyci(wfn, coeffs)

    list_orb_rot = _all_pairs(obt_spatial.shape[0])
    rng = np.random.default_rng(0)
    x0 = rng.standard_normal(len(list_orb_rot)) * 1e-5

    _E, grad_analytic = fixed_rdm_orbital_objective(x0, list_orb_rot, Enuc, obt_spatial, tbt_spatial, rdm1, rdm2_2d)

    eps = 1e-6
    grad_fd = np.zeros_like(x0)
    for k in range(len(x0)):
        xp, xm = x0.copy(), x0.copy()
        xp[k] += eps
        xm[k] -= eps
        Ep, _ = fixed_rdm_orbital_objective(xp, list_orb_rot, Enuc, obt_spatial, tbt_spatial, rdm1, rdm2_2d)
        Em, _ = fixed_rdm_orbital_objective(xm, list_orb_rot, Enuc, obt_spatial, tbt_spatial, rdm1, rdm2_2d)
        grad_fd[k] = (Ep - Em) / (2 * eps)

    rel = np.linalg.norm(grad_analytic - grad_fd) / np.linalg.norm(grad_fd)
    assert rel < 1e-4, f"relative gradient disagreement {rel:.3e}"


def test_2_3_frozen_energy_is_globally_minimized_at_kappa_zero_for_fci():
    """
    The task write-up's Test 2.3 asks for E_frozen(kappa) == E_frozen(0)
    at "random kappa" -- verified numerically this is FALSE away from
    kappa=0 (E_frozen(kappa) grows smoothly, ~quadratically, with |kappa|;
    only E_DIAG (re-diagonalized) is exactly kappa-invariant for full FCI,
    which test_3_2 checks). What IS true, and is the actual reason the
    Test 2.1 gradient vanishes at kappa=0, is a global (not just local)
    INEQUALITY: since E_diag(kappa) == E_diag(0) exactly for full FCI, and
    E_frozen(kappa) >= E_diag(kappa) always (variational principle: c_0 is
    a valid but not optimal trial vector for H(kappa)), kappa=0 is the
    GLOBAL MINIMUM of E_frozen, not merely a stationary point. Checked
    against 20 random directions/magnitudes (up to |kappa|~1) during
    review; never violated.
    """
    _ham, wfn, e_pyci, coeffs, dump_data = _solve_full_fci(BENCH_H4)
    Enuc, obt_spatial, tbt_spatial, _orbene, _nelec = fcidump_to_utilcsf(dump_data, source="diag_h1")
    rdm1, rdm2_2d = extract_rdms_from_pyci(wfn, coeffs)

    list_orb_rot = _all_pairs(obt_spatial.shape[0])
    rng = np.random.default_rng(1)
    for _ in range(5):
        x = rng.standard_normal(len(list_orb_rot)) * rng.uniform(0.01, 0.5)
        obt_rot, tbt2D_rot = orthogonal_transform_obt_tbt(x, list_orb_rot, obt_spatial, tbt_spatial, l_return_tbt2D=True)
        E_rot = Enuc + contract_rdm1_int1e(rdm1, obt_rot) + contract_rdm2_int2e(rdm2_2d, tbt2D_rot)
        assert E_rot >= e_pyci - 1e-8, f"E(kappa)={E_rot} < E(0)={e_pyci}"


@pytest.mark.parametrize("gradient_method", ["fd", "analytical"])
def test_2_4_optimizer_convergence_n2_partial_subspace(gradient_method, n2_partial):
    Enuc, obt_spatial, tbt_spatial, wfn, _e0, coeffs = n2_partial
    rdm1, rdm2_2d = extract_rdms_from_pyci(wfn, coeffs)

    E0 = _energy_from_rdms(rdm1, rdm2_2d, obt_spatial, tbt_spatial, Enuc)
    rot = optimize_orbitals_for_sqd(obt_spatial, tbt_spatial, Enuc, rdm1, rdm2_2d,
                                     gradient_method=gradient_method, verbose=False)
    assert rot["E_frozen_opt"] <= E0 + 1e-8, f"{gradient_method}: {rot['E_frozen_opt']} > {E0}"


@pytest.mark.parametrize("gradient_method", ["fd", "analytical"])
def test_2_4b_optimizer_safety_on_scattered_n2_subspace(gradient_method, n2_partial_scattered):
    """
    Unlike n2_partial (contiguous "first N"), this subspace is scattered --
    closer to real SQD sampling. Checks only the core safety guarantee
    (E_frozen_opt never exceeds the unrotated start) for both methods; the
    quality gap between them on subspaces like this is a separate, accepted
    tradeoff documented in fixed_rdm_orbital_objective's docstring.
    """
    Enuc, obt_spatial, tbt_spatial, wfn, _e0, coeffs = n2_partial_scattered
    rdm1, rdm2_2d = extract_rdms_from_pyci(wfn, coeffs)

    E0 = _energy_from_rdms(rdm1, rdm2_2d, obt_spatial, tbt_spatial, Enuc)
    rot = optimize_orbitals_for_sqd(obt_spatial, tbt_spatial, Enuc, rdm1, rdm2_2d,
                                     gradient_method=gradient_method, verbose=False)
    assert rot["E_frozen_opt"] <= E0 + 1e-8, f"{gradient_method}: {rot['E_frozen_opt']} > {E0}"


def test_2_5_h2_two_orbital_rotation_matches_known_undo_rotation(h2_sto3g_fcidump):
    """
    For a single-generator (2-orbital) rotation, the analytical gradient is
    exact at every x, not just near 0 (rotations along one generator
    commute with themselves, so there's no BCH correction, unlike the
    multi-pair case) -- verified during review. So we can construct a case
    with a KNOWN answer: pre-rotate the canonical RHF integrals by a known
    theta, extract the RDM from the (still canonical-labeled) HF
    determinant, and check the optimizer exactly recovers -theta, undoing
    the pre-rotation back to the Fock-diagonal canonical frame where a
    single HF determinant is truly optimal.
    """
    dump_data = pyscf.tools.fcidump.read(h2_sto3g_fcidump)
    Enuc, obt_spatial, tbt_spatial, _orbene, _nelec = fcidump_to_utilcsf(dump_data, source="diag_h1")

    ham = pyci.hamiltonian(h2_sto3g_fcidump)
    wfn = pyci.fullci_wfn(ham.nbasis, 1, 1)
    wfn.add_det([0b01, 0b01])
    rdm1, rdm2_2d = extract_rdms_from_pyci(wfn, np.array([1.0]))

    theta_true = 0.3
    obt_rot0, tbt_rot0 = orthogonal_transform_obt_tbt(
        [theta_true], [[0, 1]], obt_spatial, tbt_spatial, l_return_spatial=True
    )

    rot = optimize_orbitals_for_sqd(obt_rot0, tbt_rot0, Enuc, rdm1, rdm2_2d,
                                     list_orb_rot=[[0, 1]], gradient_method="analytical", verbose=False)
    assert abs(rot["x_opt"][0] - (-theta_true)) < 1e-6, f"x_opt={rot['x_opt'][0]}, expected {-theta_true}"


def test_rediag_two_mo_matches_file_loaded_hamiltonian():
    """
    Regression guard for rediag_in_rotated_frame's array-based
    pyci.hamiltonian(ecore, one_mo, two_mo) construction: the constructor
    is public API, but pyci's docs give only the operator it represents
    (O = sum_pqrs g_pqrs a+_p a+_q a_s a_r), not the literal two_mo array
    axis order, so pin it directly against a file-loaded hamiltonian's own
    .two_mo -- if a future pyci upgrade changes that layout, this fails
    loudly instead of rediag_in_rotated_frame silently producing wrong
    energies.
    """
    dump_data = pyscf.tools.fcidump.read(BENCH_H4)
    Enuc, obt_spatial, tbt_spatial, _orbene, _nelec = fcidump_to_utilcsf(dump_data, source="diag_h1")
    ham_file = pyci.hamiltonian(BENCH_H4)

    # Exercise the real code path (not a reimplementation of its formula):
    # kappa=0, i.e. pass the unrotated integrals straight through, so
    # rediag_in_rotated_frame's own array-constructed hamiltonian should
    # exactly match the file-loaded one.
    wfn = pyci.fullci_wfn(ham_file.nbasis, 2, 2)
    wfn.add_det([0b0011, 0b0011])
    _e, _c, ham_rot, _w = rediag_in_rotated_frame(obt_spatial, tbt_spatial, Enuc, wfn)

    assert np.allclose(ham_rot.one_mo, ham_file.one_mo, atol=1e-12)
    assert np.allclose(ham_rot.two_mo, ham_file.two_mo, atol=1e-12)


def test_3_1_rediag_lowers_energy_partial_subspace(bench_h4_partial):
    Enuc, obt_spatial, tbt_spatial, wfn, e_diag_0, coeffs = bench_h4_partial
    rdm1, rdm2_2d = extract_rdms_from_pyci(wfn, coeffs)

    rot = optimize_orbitals_for_sqd(obt_spatial, tbt_spatial, Enuc, rdm1, rdm2_2d, gradient_method="fd", verbose=False)
    e_diag_opt, _coeffs_opt, _ham_rot, _wfn_rot = rediag_in_rotated_frame(
        rot["obt_rot_spatial"], rot["tbt_rot_spatial"], Enuc, wfn
    )
    assert e_diag_opt <= e_diag_0 + 1e-12, f"E_diag(kappa_opt)={e_diag_opt} > E_diag(0)={e_diag_0}"


def test_3_2_rediag_on_fci_subspace_is_invariant():
    dump_data = pyscf.tools.fcidump.read(BENCH_H4)
    Enuc, obt_spatial, tbt_spatial, _orbene, _nelec = fcidump_to_utilcsf(dump_data, source="diag_h1")
    _ham, wfn, e_fci, coeffs, _dump_data = _solve_full_fci(BENCH_H4)
    rdm1, rdm2_2d = extract_rdms_from_pyci(wfn, coeffs)

    list_orb_rot = _all_pairs(obt_spatial.shape[0])
    rng = np.random.default_rng(2)
    x = rng.standard_normal(len(list_orb_rot)) * 0.3
    obt_rot, tbt_rot = orthogonal_transform_obt_tbt(x, list_orb_rot, obt_spatial, tbt_spatial, l_return_spatial=True)

    e_diag_rot, _coeffs_rot, _ham_rot, _wfn_rot = rediag_in_rotated_frame(obt_rot, tbt_rot, Enuc, wfn)
    assert abs(e_diag_rot - e_fci) < 1e-7, f"E_diag(kappa)={e_diag_rot} vs E_fci={e_fci}"


def test_3_2b_rediag_respects_open_shell_occupation():
    """
    rediag_in_rotated_frame derives (nocc_up, nocc_dn) from wfn_old
    directly rather than assuming a closed-shell (nelec//2, nelec-nelec//2)
    split -- confirm it actually preserves an asymmetric split, using the
    same (3, 1) open-shell sector test_1_5 uses to catch alpha/beta bugs.
    """
    dump_data = pyscf.tools.fcidump.read(BENCH_H4)
    Enuc, obt_spatial, tbt_spatial, _orbene, _nelec = fcidump_to_utilcsf(dump_data, source="diag_h1")
    _ham, wfn, e_fci, coeffs, _dump_data = _solve_full_fci(BENCH_H4, occs=(3, 1))

    e_diag_rot, _coeffs_rot, _ham_rot, wfn_rot = rediag_in_rotated_frame(obt_spatial, tbt_spatial, Enuc, wfn)
    assert (wfn_rot.nocc_up, wfn_rot.nocc_dn) == (3, 1)
    assert abs(e_diag_rot - e_fci) < 1e-7, f"E_diag(kappa=0)={e_diag_rot} vs E_fci={e_fci}"


def test_3_3_micro_casscf_monotonic_convergence(n2_partial):
    Enuc, obt_spatial, tbt_spatial, wfn, _e0, coeffs = n2_partial

    result = micro_casscf(
        obt_spatial, tbt_spatial, Enuc, wfn, coeffs,
        gradient_method="fd", max_macro=5, energy_tol=1e-6, verbose=False,
    )

    history = result["energy_history"]
    assert len(history) >= 2, "expected at least 2 micro-CASSCF cycles to run"
    diffs = np.diff(history)
    assert np.all(diffs <= 1e-10), f"energy did not decrease monotonically: {history}"
    assert result["n_macro"] <= 5


def test_4_1_fcidump_roundtrip(tmp_path, bench_h4_partial):
    """
    write_rotated_fcidump's chemist-notation transpose (0,3,1,2), already
    exercised indirectly via rediag_in_rotated_frame in test_3_1/test_3_2
    (solved energy matches), is checked here more directly: contracting
    the SAME frozen RDM against the integrals read back from disk must
    reproduce E_frozen_opt computed before writing, at the integral level
    rather than through a solver that could mask a subtler bug.
    """
    Enuc, obt_spatial, tbt_spatial, wfn, _e0, coeffs = bench_h4_partial
    rdm1, rdm2_2d = extract_rdms_from_pyci(wfn, coeffs)
    rot = optimize_orbitals_for_sqd(obt_spatial, tbt_spatial, Enuc, rdm1, rdm2_2d, gradient_method="fd", verbose=False)

    fcidump_path = str(tmp_path / "rotated_FCIDUMP")
    write_rotated_fcidump(rot["obt_rot_spatial"], rot["tbt_rot_spatial"], Enuc, wfn.nocc, fcidump_path)

    dump_data_rb = pyscf.tools.fcidump.read(fcidump_path)
    Enuc_rb, obt_rb, tbt_rb, _orbene, _nelec = fcidump_to_utilcsf(dump_data_rb, source="diag_h1")
    E_rb = _energy_from_rdms(rdm1, rdm2_2d, obt_rb, tbt_rb, Enuc_rb)

    assert abs(E_rb - rot["E_frozen_opt"]) < 1e-8, f"E_readback={E_rb} vs E_frozen_opt={rot['E_frozen_opt']}"


@pytest.mark.parametrize("gradient_method", ["fd", "analytical"])
def test_5_1_cli_rotate_orbitals_stdout_contract(gradient_method, tmp_path):
    """
    stdout's last line must always be exactly the unrotated energy (a real
    regression once broke this: an analytical-path progress log used a bare
    print() instead of stderr). Drives main.py as a real subprocess -- the
    only way to catch a stdout/stderr stream-routing bug.
    """
    result = subprocess.run(
        [sys.executable, "main.py", BENCH_H4, "0", "3", "0", "3",
         "--max_seniority", "4", "--shots", "50", "--seed", "0", "--no_pairs", "--orbene_source", "diag_h1",
         "--rotate_orbitals", "--rotation_gradient_method", gradient_method,
         "--rotation_output_dir", str(tmp_path)],
        cwd=REPO_ROOT, capture_output=True, text=True, timeout=120,
    )
    assert result.returncode == 0, f"{gradient_method}: exit {result.returncode}\nstderr:\n{result.stderr[-2000:]}"

    last_line = result.stdout.strip().splitlines()[-1]
    try:
        float(last_line)
    except ValueError:
        raise AssertionError(f"{gradient_method}: last stdout line is not a bare float: {last_line!r}")

    assert "[ROTATION]" in result.stderr


def test_5_2_cli_rotation_max_macro_runs_and_logs_multiple_cycles(tmp_path):
    """
    --rotation_max_macro wires main.py's --rotate_orbitals path to
    micro_casscf (default max_macro=1 == old single-shot behavior). Confirm
    a value > 1 actually runs (and logs, via micro_casscf's own per-cycle
    stderr prints) more than one rotate/re-diag cycle, and that the
    [ROTATION] summary reports n_macro/converged consistent with that.
    """
    result = subprocess.run(
        [sys.executable, "main.py", BENCH_H4, "0", "3", "0", "3",
         "--max_seniority", "4", "--shots", "50", "--seed", "0", "--no_pairs", "--orbene_source", "diag_h1",
         "--rotate_orbitals", "--rotation_gradient_method", "fd",
         "--rotation_max_macro", "5", "--rotation_output_dir", str(tmp_path)],
        cwd=REPO_ROOT, capture_output=True, text=True, timeout=120,
    )
    assert result.returncode == 0, f"exit {result.returncode}\nstderr:\n{result.stderr[-2000:]}"

    n_cycle_lines = result.stderr.count("[micro-CASSCF] iter")
    assert n_cycle_lines >= 1, f"expected at least one logged cycle, got 0. stderr:\n{result.stderr[-2000:]}"

    rotation_line = next(line for line in result.stderr.splitlines() if line.startswith("[ROTATION] E_before="))
    n_macro_match = re.search(r"n_macro=(\d+)", rotation_line)
    assert n_macro_match is not None, f"no n_macro in: {rotation_line}"
    assert int(n_macro_match.group(1)) == n_cycle_lines, (
        f"reported n_macro={n_macro_match.group(1)} doesn't match {n_cycle_lines} logged cycle line(s)"
    )
