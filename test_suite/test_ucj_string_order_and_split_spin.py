"""standard_sqd.py: ffsim bitstring order (bug ledger R-39) and the split-spin Davidson cap and roots (R-38)."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import standard_sqd  # noqa: E402

REPO = os.path.join(os.path.dirname(__file__), "..")
FE2S2_RHF_BASIS_FCIDUMP = os.path.join(
    REPO, "hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP")
FE2S2_SINGLET_FCI = -116.5171803042


def test_ffsim_string_is_beta_then_alpha():
    import ffsim
    norb, nelec = 3, (2, 1)  # alpha in orbitals 0, 1; beta in orbital 0
    address = int(np.argmax(abs(ffsim.hartree_fock_state(norb, nelec))))
    (string,) = ffsim.addresses_to_strings([address], norb, nelec, bitstring_type=ffsim.BitstringType.STRING)
    assert string == "001011"
    assert standard_sqd.ffsim_string_to_alpha_beta(string, norb) == (0b011, 0b001)
    assert standard_sqd.revert_and_interleave(string) == "111000"  # a0 b0 a1 b1 a2 b2


def test_alpha_beta_split_matches_ffsim_for_every_address():
    import ffsim
    norb, nelec = 4, (3, 1)
    addresses = np.arange(ffsim.dim(norb, nelec))
    strings = ffsim.addresses_to_strings(addresses, norb, nelec, bitstring_type=ffsim.BitstringType.STRING)
    alpha, beta = ffsim.addresses_to_strings(addresses, norb, nelec, concatenate=False)
    split = [standard_sqd.ffsim_string_to_alpha_beta(s, norb) for s in strings]
    assert split == [(int(a), int(b)) for a, b in zip(alpha, beta)]
    assert all(bin(a).count("1") == 3 and bin(b).count("1") == 1 for a, b in split)


@pytest.mark.skipif(not os.path.exists(FE2S2_RHF_BASIS_FCIDUMP), reason="Fe2S2 RHF-basis FCIDUMP not on disk")
def test_split_spin_cap_reaches_fci_on_full_fe2s2_rhf_basis_space():
    import pyscf.ao2mo
    from pyscf.fci import cistring, selected_ci
    from pyscf.tools import fcidump
    data = fcidump.read(FE2S2_RHF_BASIS_FCIDUMP)
    eri = pyscf.ao2mo.restore(1, data["H2"], data["NORB"])
    strings = sorted(cistring.make_strings(range(10), 5).tolist())  # all 252 x 252 determinants
    results = {}
    for max_cycle in (100, standard_sqd.SPLIT_SPIN_DAVIDSON_MAX_CYCLE):
        myci = selected_ci.SelectedCI()
        myci.max_cycle = max_cycle
        energy, _ = selected_ci.kernel_fixed_space(myci, data["H1"], eri, 10, data["NELEC"], (strings, strings),
                                                   ecore=data["ECORE"])
        results[max_cycle] = (myci.converged, energy)
    assert not results[100][0] and results[100][1] - FE2S2_SINGLET_FCI > 1e-4  # the old silent stop
    converged, energy = results[standard_sqd.SPLIT_SPIN_DAVIDSON_MAX_CYCLE]
    assert converged and abs(energy - FE2S2_SINGLET_FCI) < 1e-6


# The alpha and beta strings sampled by the Fe2S2 RHF-basis UCJ (reps 1, 1e5 shots, seed 645016387; 2026-10-22): a product space whose
# two lowest roots lie 0.34 mHa apart
NEAR_DEGENERATE_ALPHA = [31, 47, 55, 59, 61, 62, 79, 87, 91, 93, 94, 103, 107, 110, 115, 121, 143, 151, 155, 157, 158, 167, 171, 173, 174,
                         199, 203, 217, 233, 271, 279, 283, 285, 299, 327, 331, 339, 345, 395, 527, 535, 539, 541, 542, 551, 555, 557, 558,
                         587, 595, 647, 651, 775, 779]
NEAR_DEGENERATE_BETA = [31, 47, 55, 59, 61, 79, 87, 91, 93, 94, 103, 107, 110, 143, 151, 155, 157, 158, 171, 173, 199, 203, 206, 211, 217,
                        271, 279, 283, 285, 286, 299, 301, 302, 327, 331, 339, 341, 397, 409, 527, 535, 539, 551, 555, 557, 583, 587, 595,
                        601, 611, 651, 779]


def test_split_spin_roots_converge_where_one_root_does_not():
    import pyscf.ao2mo
    from pyscf.fci import selected_ci
    from pyscf.tools import fcidump
    data = fcidump.read(FE2S2_RHF_BASIS_FCIDUMP)
    eri = pyscf.ao2mo.restore(1, data["H2"], data["NORB"])
    strings = (NEAR_DEGENERATE_ALPHA, NEAR_DEGENERATE_BETA)
    results = {}
    for nroots in (1, standard_sqd.SPLIT_SPIN_DAVIDSON_NROOTS):
        myci = selected_ci.SelectedCI()
        myci.max_cycle, myci.conv_tol = standard_sqd.SPLIT_SPIN_DAVIDSON_MAX_CYCLE, 1e-8
        energies, _ = selected_ci.kernel_fixed_space(myci, data["H1"], eri, 10, data["NELEC"], strings, ecore=data["ECORE"],
                                                     nroots=nroots)
        lowest = int(np.argmin(np.atleast_1d(energies)))
        results[nroots] = (bool(np.atleast_1d(myci.converged)[lowest]), float(np.atleast_1d(energies)[lowest]))      # the root kept
    assert not results[1][0]                                    # one root stalls between the two nearly equal roots
    converged, lowest = results[standard_sqd.SPLIT_SPIN_DAVIDSON_NROOTS]
    assert converged and lowest < results[1][1] - 1e-4          # and stops above the lowest root
    assert abs(lowest - (-116.29738862)) < 1e-7


# --pool_alpha_and_beta_strings (2026-11-25): the published closed-shell product space U x U, U = A | B, instead of A x B
N2_110 = os.path.join(REPO, "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/"
                            "n2_1_10_ccpvdz_10o10e")
# the stored UCJ-SQD row of N2 1.10 A, replicate 1 (seed 629624156), 1e4 shots, UCJ reps 3, split spins on (2026-10-20, one Davidson root):
# 14 x 18 strings, solved again on 2026-11-25 with 8 roots within 6e-10 Ha of it
N2_110_STORED_ENERGY, N2_110_STORED_DIM = -109.02655896991097, 252


def _standard_sqd_split_spins(*extra):
    import subprocess
    done = subprocess.run([sys.executable, os.path.join(REPO, "standard_sqd.py"), N2_110 + "_FCIDUMP", N2_110 + "_t1.txt",
                           N2_110 + "_t2.npy", "--shots", "10000", "--reps", "3", "--seed", "629624156", "--split_spins",
                           "--eigensolver_tol", "1e-08", *extra], cwd=REPO, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-2000:]
    lines = done.stdout.splitlines()
    n_a, n_b = map(int, lines[lines.index("unique single-spin SDs") + 1].split())
    return n_a, n_b, int(lines[-2]), float(lines[-1])


@pytest.mark.skipif(not os.path.exists(N2_110 + "_t1.txt"), reason="N2 CCSD amplitudes not on disk")
def test_pooled_strings_diagonalize_u_times_u_and_without_the_flag_the_stored_row_is_reproduced():
    # the stored rows solved for the lowest root of any spin: --soft_singlet_penalty none
    n_a, n_b, dim, energy = _standard_sqd_split_spins("--soft_singlet_penalty", "none")
    assert (n_a, n_b, dim) == (14, 18, N2_110_STORED_DIM) and abs(energy - N2_110_STORED_ENERGY) < 1e-8
    u_a, u_b, pooled_dim, pooled_energy = _standard_sqd_split_spins("--pool_alpha_and_beta_strings", "--soft_singlet_penalty", "none")
    assert u_a == u_b and max(n_a, n_b) <= u_a <= n_a + n_b and pooled_dim == u_a ** 2 >= dim
    assert pooled_energy <= energy + 1e-9                     # the same samples: U x U contains A x B


def test_pooled_strings_without_split_spins_are_refused():
    import subprocess
    done = subprocess.run([sys.executable, os.path.join(REPO, "standard_sqd.py"), "FCIDUMP", "t1", "t2", "--pool_alpha_and_beta_strings"],
                          cwd=REPO, capture_output=True, text=True)
    assert done.returncode == 2 and "needs --split_spins" in done.stderr


# --soft_singlet_penalty: the root of H + lambda (S^2)^2 in the product of strings, its <H> reported
N2_250 = os.path.join(REPO, "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/"
                            "n2_2_50_ccpvdz_10o10e_FCIDUMP")
# U of a stored pooled UCJ-SQD sample (N2 2.50 A, 1e2 shots); its lowest root has <S^2> = 1.63
N2_250_POOLED_STRINGS = [31, 47, 55, 79, 87, 103, 155, 179, 203, 211, 227, 271]
N2_250_POOLED_STORED_ENERGY = -108.665170975027


def _fcidump_integrals(path):
    import pyscf.ao2mo
    import pyscf.tools.fcidump
    data = pyscf.tools.fcidump.read(path, verbose=0)
    return data, pyscf.ao2mo.restore(1, data["H2"], data["NORB"])


@pytest.mark.skipif(not os.path.exists(N2_250), reason="N2 FCIDUMP not on disk")
def test_the_soft_singlet_penalty_is_the_lowest_root_of_h_plus_lambda_s2_squared_and_reports_its_h():
    """Root, <H> and <S^2> match a dense H + lambda (S^2)^2 in the same space; no penalty gives the stored row."""
    from pyscf.fci import direct_spin1, selected_ci
    data, eri = _fcidump_integrals(N2_250)
    norb, nelec, strs = data["NORB"], (data["NELEC"] // 2, data["NELEC"] // 2), np.array(N2_250_POOLED_STRINGS)
    solve = standard_sqd.lowest_root_in_product_of_strings
    e_any, _, s2_any, _, _ = solve(strs, strs, data["H1"], eri, norb, data["NELEC"], data["ECORE"], eigensolver_tol=1e-10)
    assert abs(e_any - N2_250_POOLED_STORED_ENERGY) < 1e-8 and s2_any > 1.5
    space = (strs, strs)
    h2e = direct_spin1.absorb_h1e(data["H1"], eri, norb, nelec, 0.5)
    link = selected_ci._all_linkstr_index(space, norb, nelec)
    dim = len(strs) ** 2
    ham, spin = np.empty((dim, dim)), np.empty((dim, dim))
    for j in range(dim):
        unit = selected_ci._as_SCIvector(np.eye(dim)[j].reshape(len(strs), len(strs)), space)
        ham[:, j] = np.asarray(selected_ci.contract_2e(h2e, unit, norb, nelec, link)).ravel()
        spin[:, j] = np.asarray(selected_ci.contract_ss(unit, norb, nelec)).ravel()
    for penalty in (0.2, 1.0):
        energy, _, s2, _, _ = solve(strs, strs, data["H1"], eri, norb, data["NELEC"], data["ECORE"], eigensolver_tol=1e-10,
                                    soft_singlet_penalty=penalty)
        root = np.linalg.eigh(ham + penalty * spin @ spin)[1][:, 0]
        assert abs(energy - (root @ ham @ root + data["ECORE"])) < 1e-8
        assert abs(s2 - root @ spin @ root) < 1e-6
        assert s2 < 1e-2 and energy > e_any                    # close to a singlet, above the root of any spin


@pytest.mark.skipif(not os.path.exists(N2_250), reason="N2 FCIDUMP not on disk")
def test_in_a_space_closed_under_s2_the_soft_penalty_gives_main_pys_exact_singlet():
    """In a space closed under S^2 the soft penalty gives main.py's exact singlet energy."""
    import pyci
    from utils_sample_reallocation_optimized import ground_state
    data, eri = _fcidump_integrals(N2_250)
    strs = np.array([s for s in range(1 << 7) if bin(s).count("1") == 5])
    e_soft, _, s2, _, _ = standard_sqd.lowest_root_in_product_of_strings(
        strs, strs, data["H1"], eri, data["NORB"], data["NELEC"], data["ECORE"], eigensolver_tol=1e-10, soft_singlet_penalty=0.2)
    ham = pyci.hamiltonian(N2_250)
    wfn = pyci.fullci_wfn(ham.nbasis, 5, 5)
    for a in strs:
        for b in strs:
            wfn.add_det(np.array([[int(a)], [int(b)]], dtype=np.uint64))
    e_exact, _ = ground_state(pyci.sparse_op(ham, wfn), wfn, ham.ecore, tol=1e-10, total_spin=0)
    assert abs(e_soft - e_exact) < 1e-7 and s2 < 1e-6


def test_the_orbital_rotation_takes_no_soft_singlet_penalty():
    """The rotation re-solves for the root of any spin: with it the penalty, on by default, has to be switched off."""
    import subprocess
    done = subprocess.run([sys.executable, os.path.join(REPO, "standard_sqd.py"), "FCIDUMP", "t1", "t2", "--rotate_orbitals"],
                          cwd=REPO, capture_output=True, text=True)
    assert done.returncode == 2 and "pass --soft_singlet_penalty none" in done.stderr


@pytest.mark.skipif(not os.path.exists(N2_110 + "_t1.txt"), reason="N2 CCSD amplitudes not on disk")
def test_the_penalty_is_on_by_default_and_the_ucj_driver_records_the_lambda_used_and_the_spin():
    from experiments import parameter_sweep_standard_sqd as ucj_driver
    call = (N2_110 + "_FCIDUMP", N2_110 + "_t1.txt", N2_110 + "_t2.npy", 10000, True, 3)
    any_spin = ucj_driver.run_single_experiment(*call, seed=629624156, eigensolver_tol=1e-8, soft_singlet_penalty="none")
    default = ucj_driver.run_single_experiment(*call, seed=629624156, eigensolver_tol=1e-8)
    given = ucj_driver.run_single_experiment(*call, seed=629624156, eigensolver_tol=1e-8, soft_singlet_penalty="0.2")
    assert any_spin["status"] == default["status"] == given["status"] == "success"
    assert abs(any_spin["E"] - N2_110_STORED_ENERGY) < 1e-8 and any_spin["soft_singlet_penalty"] is None
    assert default["soft_singlet_penalty"] == standard_sqd.DEFAULT_SOFT_SINGLET_PENALTY == 0.2
    assert (default["E"], default["S2"]) == (given["E"], given["S2"]) and default["S2"] < 1e-2
    assert default["SDs_final"] == any_spin["SDs_final"] and default["E"] >= any_spin["E"] - 1e-9
    # without split spins the penalty acts in the span of the sampled determinants
    span_any = ucj_driver.run_single_experiment(*call[:4], False, 3, seed=629624156, eigensolver_tol=1e-8, soft_singlet_penalty="none")
    span = ucj_driver.run_single_experiment(*call[:4], False, 3, seed=629624156, eigensolver_tol=1e-8)
    assert span_any["status"] == span["status"] == "success"
    assert span_any["soft_singlet_penalty"] is None and span["soft_singlet_penalty"] == 0.2
    assert span["SDs_final"] == span_any["SDs_final"] and span["E"] >= span_any["E"] - 1e-9 and span["S2"] <= span_any["S2"] + 1e-9


@pytest.mark.skipif(not os.path.exists(N2_110 + "_FCIDUMP"), reason="N2 FCIDUMP not on disk")
def test_where_the_eight_root_davidson_fails_on_a_4_x_4_space_the_solve_is_the_dense_root():
    """N2 1.10 Å, U = 4 strings (16 determinants): pyscf's eight roots do not converge (bug ledger O-49), and the dense root
    comes back with its energy (a strided eigenvector read by PySCF's C contraction gave -84.5 Ha)."""
    import pyci
    from pyscf.fci import selected_ci
    data, eri = _fcidump_integrals(N2_110 + "_FCIDUMP")
    strs = np.array([61, 91, 395, 539])
    myci = selected_ci.SelectedCI()
    myci.max_cycle = standard_sqd.SPLIT_SPIN_DAVIDSON_MAX_CYCLE
    roots, _ = selected_ci.kernel_fixed_space(myci, data["H1"], eri, data["NORB"], (5, 5), (strs, strs), ecore=data["ECORE"], nroots=8)
    assert not myci.converged[int(np.argmin(roots))]
    ham = pyci.hamiltonian(N2_110 + "_FCIDUMP")
    wfn = pyci.fullci_wfn(ham.nbasis, 5, 5)
    for a in strs:
        for b in strs:
            wfn.add_det([int(a), int(b)])
    op = pyci.sparse_op(ham, wfn)
    dense = np.linalg.eigvalsh(np.column_stack([op.matvec(unit) for unit in np.eye(16)]))[0] + ham.ecore
    energy, civec, _, _, _ = standard_sqd.lowest_root_in_product_of_strings(strs, strs, data["H1"], eri, data["NORB"], 10, data["ECORE"])
    assert energy == pytest.approx(dense, abs=1e-9) and civec.flags.c_contiguous


FE2S2_SPIN_MIXED_SPACE = os.path.join(REPO, "test_suite", "data", "fe2s2_spin_mixed_product_space_195x201.json")


@pytest.mark.skipif(not os.path.exists(FE2S2_RHF_BASIS_FCIDUMP), reason="Fe2S2 RHF-basis FCIDUMP not on disk")
def test_the_penalized_davidson_above_the_dense_cutoff_matches_a_dense_solve():
    """24 x 24 random [2Fe-2S] strings (576 determinants, past DENSE_SOLVE_MAX_DIMENSION): <H>, <S^2> and the root against a
    dense H + lambda (S^2)^2 from PySCF's contractions."""
    from pyscf.fci import direct_spin1, selected_ci
    data, eri = _fcidump_integrals(FE2S2_RHF_BASIS_FCIDUMP)
    norb, nelec = data["NORB"], (5, 5)
    strings = np.array([s for s in range(1 << norb) if bin(s).count("1") == 5])
    rng = np.random.default_rng(3)
    space = (np.sort(rng.choice(strings, 24, replace=False)), np.sort(rng.choice(strings, 24, replace=False)))
    dim = 24 * 24
    assert dim > standard_sqd.DENSE_SOLVE_MAX_DIMENSION
    h2e = direct_spin1.absorb_h1e(data["H1"], eri, norb, nelec, 0.5)
    link = selected_ci._all_linkstr_index(space, norb, nelec)
    ham, spin = np.empty((dim, dim)), np.empty((dim, dim))
    for j in range(dim):
        unit = selected_ci._as_SCIvector(np.eye(dim)[j].reshape(24, 24), space)
        ham[:, j] = np.asarray(selected_ci.contract_2e(h2e, unit, norb, nelec, link)).ravel()
        spin[:, j] = np.asarray(selected_ci.contract_ss(unit, norb, nelec)).ravel()
    root = np.linalg.eigh(ham + 0.2 * spin @ spin)[1][:, 0]
    energy, civec, s2, _, _ = standard_sqd.lowest_root_in_product_of_strings(
        *space, data["H1"], eri, norb, 10, data["ECORE"], eigensolver_tol=1e-10, soft_singlet_penalty=0.2)
    assert energy == pytest.approx(root @ ham @ root + data["ECORE"], abs=1e-7)
    assert s2 == pytest.approx(root @ spin @ root, abs=1e-6)
    assert abs(root @ np.asarray(civec).ravel()) == pytest.approx(1.0, abs=1e-8)


def test_the_penalized_solve_converges_where_h_s_diagonal_alone_stalled():
    """The random-CR A x B space (195 x 201 [2Fe-2S] strings) whose Davidson stalled with H's diagonal as the preconditioner
    converges with the spin-block one, to its root (-116.320662 Ha, <S^2> 0.110); S^2 keeps each spatial configuration."""
    import json
    from utils_sample_reallocation_optimized import spin_squared_matrix
    fixture = json.load(open(FE2S2_SPIN_MIXED_SPACE))
    data, eri = _fcidump_integrals(os.path.join(REPO, fixture["fcidump"]))
    space = (np.array(fixture["alpha_strings"]), np.array(fixture["beta_strings"]))
    energy, _, s2, _, _ = standard_sqd.lowest_root_in_product_of_strings(
        *space, data["H1"], eri, data["NORB"], 10, data["ECORE"], soft_singlet_penalty=0.2)
    assert energy == pytest.approx(-116.320662, abs=2e-6) and s2 == pytest.approx(0.1101, abs=1e-3)
    alpha, beta = np.repeat(space[0], len(space[1])), np.tile(space[1], len(space[0]))
    links = spin_squared_matrix(alpha, beta, data["NORB"], restricted_to_the_set=True).tocoo()
    assert np.array_equal(alpha[links.row] & beta[links.row], alpha[links.col] & beta[links.col])
    assert np.array_equal(alpha[links.row] ^ beta[links.row], alpha[links.col] ^ beta[links.col])


@pytest.mark.skipif(not os.path.exists(N2_250), reason="N2 FCIDUMP not on disk")
@pytest.mark.parametrize("size", [150, 600])        # the dense path, then Davidson
def test_the_soft_singlet_penalty_in_the_span_of_determinants_matches_a_dense_pyscf_solve(size):
    """Root, <H> and <S^2> of H + lambda (P S^2 P)^2 in a random set of determinants (not closed under S^2), against H and S^2 from
    PySCF's contractions restricted to the set; without the penalty, PyCI's own root."""
    import pyci
    from pyscf.fci import direct_spin1, selected_ci
    data, eri = _fcidump_integrals(N2_250)
    norb, nelec = data["NORB"], (5, 5)
    strings = np.array([s for s in range(1 << norb) if bin(s).count("1") == 5])
    rng = np.random.default_rng(size)
    pairs = sorted({(int(a), int(b)) for a, b in zip(rng.choice(strings, 4 * size), rng.choice(strings, 4 * size))})[:size]
    ham = pyci.hamiltonian(N2_250)
    wfn = pyci.fullci_wfn(ham.nbasis, *nelec)
    for a, b in pairs:
        wfn.add_det([a, b])
    op = pyci.sparse_op(ham, wfn)
    any_spin, _, s2_any = standard_sqd.lowest_root_in_the_span_of_determinants(op, wfn, ham.ecore, tol=1e-10)
    assert any_spin == pytest.approx(float(op.solve(n=1, tol=1e-10)[0][0]), abs=1e-12)
    energy, vector, s2 = standard_sqd.lowest_root_in_the_span_of_determinants(op, wfn, ham.ecore, tol=1e-10, soft_singlet_penalty=0.2)

    dets = wfn.to_det_array()
    alpha, beta = dets[:, 0, 0].astype(np.int64), dets[:, 1, 0].astype(np.int64)
    space = (np.unique(alpha), np.unique(beta))
    flat = np.searchsorted(space[0], alpha) * len(space[1]) + np.searchsorted(space[1], beta)
    h2e = direct_spin1.absorb_h1e(data["H1"], eri, norb, nelec, 0.5)
    link = selected_ci._all_linkstr_index(space, norb, nelec)
    ham_dense, s2_dense = np.empty((size, size)), np.empty((size, size))
    for j, f in enumerate(flat):
        unit = np.zeros(len(space[0]) * len(space[1]))
        unit[f] = 1.0
        unit = selected_ci._as_SCIvector(unit.reshape(len(space[0]), -1), space)
        ham_dense[:, j] = np.asarray(selected_ci.contract_2e(h2e, unit, norb, nelec, link)).ravel()[flat]
        s2_dense[:, j] = np.asarray(selected_ci.contract_ss(unit, norb, nelec)).ravel()[flat]
    root = np.linalg.eigh(ham_dense + 0.2 * s2_dense @ s2_dense)[1][:, 0]
    assert energy == pytest.approx(root @ ham_dense @ root + data["ECORE"], abs=1e-8)
    assert s2 == pytest.approx(root @ s2_dense @ root, abs=1e-6)
    assert s2 < s2_any and energy >= any_spin - 1e-9
