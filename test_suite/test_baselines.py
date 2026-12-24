"""The baselines: UCJ-SQD (standard_sqd.py), random bitstrings with configuration recovery
(random_cr_sqd.py) and the Krylov baseline (experiments/standard_skqd.py).

Each is checked where the answer is known: full CI when every determinant is sampled, dense solves of the
soft singlet penalty, the dense matrix exponential, and a stored draw read back as the same determinants.
"""
import os

import ffsim
import numpy as np
import pytest
import scipy.linalg
from qiskit_addon_sqd.fermion import bitstring_matrix_to_ci_strs

import random_cr_sqd as rcr
import standard_sqd
from experiments import standard_skqd

pytest.importorskip("qiskit_addon_sqd")


# --- UCJ-SQD: the soft singlet penalty and the split-spin solve


REPO = os.path.join(os.path.dirname(__file__), "..")


FE2S2_RHF_BASIS_FCIDUMP = os.path.join(
    REPO, "hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP")


N2_110 = os.path.join(REPO, "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/"
                            "n2_1_10_ccpvdz_10o10e")


N2_250 = os.path.join(REPO, "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/"
                            "n2_2_50_ccpvdz_10o10e_FCIDUMP")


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


# --- LUCJ interaction pairs


N2_STEM = ("/Users/rodrigo/Desktop/my_repos/seniority-sqd/hamiltonians/N2_at_different_stretch_distances/10o/"
           "minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_10o10e")


N2_FILES = (N2_STEM + "_FCIDUMP", N2_STEM + "_t1.txt", N2_STEM + "_t2.npy")


needs_n2 = pytest.mark.skipif(not all(os.path.exists(f) for f in N2_FILES), reason="N2 1.10 A FCIDUMP / CCSD amplitudes not on disk")


NORB, NELEC = 10, (5, 5)


def n2_amplitudes():
    return np.loadtxt(N2_FILES[1]), np.load(N2_FILES[2])


def pair_mask(pairs):
    mask = np.zeros((NORB, NORB), dtype=bool)
    for i, j in pairs:
        mask[i, j] = mask[j, i] = True
    return mask


@needs_n2
@pytest.mark.parametrize("n_reps", [1, 3])
def test_heavy_hex_truncation_zeroes_only_entries_outside_the_pairs(n_reps):
    import ffsim
    t1, t2 = n2_amplitudes()
    full = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, n_reps=n_reps, t1=t1)
    pairs = standard_sqd.ucj_interaction_pairs("heavy_hex", NORB)
    lucj = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, n_reps=n_reps, t1=t1, interaction_pairs=pairs)
    assert lucj.diag_coulomb_mats.shape == (n_reps, 2, NORB, NORB)  # channel 0 alpha-alpha, channel 1 alpha-beta
    np.testing.assert_array_equal(lucj.orbital_rotations, full.orbital_rotations)
    for channel, channel_pairs in enumerate(pairs):
        mask = pair_mask(channel_pairs)
        kept, dropped = lucj.diag_coulomb_mats[:, channel], full.diag_coulomb_mats[:, channel]
        assert np.all(kept[:, ~mask] == 0) and np.abs(dropped[:, ~mask]).max() > 1e-3
        np.testing.assert_array_equal(kept[:, mask], dropped[:, mask])  # no refit
        assert np.all(np.abs(kept[:, mask]).max(axis=1) > 1e-3)


@needs_n2
def test_all_to_all_default_gives_the_old_ucj_state():
    import ffsim
    t1, t2 = n2_amplitudes()
    reference = ffsim.hartree_fock_state(NORB, NELEC)
    old = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, n_reps=3, t1=t1)
    new = ffsim.UCJOpSpinBalanced.from_t_amplitudes(
        t2, n_reps=3, t1=t1, interaction_pairs=standard_sqd.ucj_interaction_pairs("all_to_all", NORB), optimize=False)
    assert np.array_equal(ffsim.apply_unitary(reference, new, norb=NORB, nelec=NELEC),
                          ffsim.apply_unitary(reference, old, norb=NORB, nelec=NELEC))


# --- A stored UCJ draw read back


IDENTITY = dict(fcidump_sha256="a", ccsd_sha256=["b", "c"], reps=1, connectivity="all_to_all",
                compressed_double_factorization=False, shots=10, seed=1, pick_top_sds=False)


def strings_of(norb, nelec):
    import ffsim
    addresses = np.arange(ffsim.dim(norb, nelec))
    return ffsim.addresses_to_strings(addresses, norb, nelec, bitstring_type=ffsim.BitstringType.STRING)


def test_a_written_sample_is_read_back_as_the_same_alpha_and_beta_strings(tmp_path):
    norb, nelec = 5, (2, 2)
    strings = strings_of(norb, nelec)
    path = str(tmp_path / "sample.txt")
    standard_sqd.write_sample(path, strings, IDENTITY)
    expected = [standard_sqd.ffsim_string_to_alpha_beta(s, norb) for s in strings]
    assert standard_sqd.read_sample(path, IDENTITY, norb, nelec) == expected


def test_a_sample_is_refused_when_its_identity_differs_or_is_missing(tmp_path):
    norb, nelec = 4, (2, 2)
    path = str(tmp_path / "sample.txt")
    standard_sqd.write_sample(path, strings_of(norb, nelec), IDENTITY)
    with pytest.raises(ValueError, match=r"\['seed', 'shots'\]"):
        standard_sqd.read_sample(path, {**IDENTITY, "seed": 2, "shots": 11}, norb, nelec)
    os.remove(path + standard_sqd.SAMPLE_IDENTITY_SUFFIX)
    with pytest.raises(ValueError, match="no .identity.json"):
        standard_sqd.read_sample(path, IDENTITY, norb, nelec)


# --- Random bitstrings with configuration recovery


H4 = os.path.join(REPO, "benchmark_parallelizations/bench_h4.fcidump")


H4_FCI = -2.166387448634767          # dense diagonalization of the 36-determinant space (lowest root, a singlet)


SETTINGS = dict(cr_iterations=5, carryover_threshold=None, include_reference=True, ref_orbitals=None,
                davidson_tol=1e-8, davidson_max_cycle=1000, soft_singlet_penalty=None)


def test_rows_are_read_by_the_package_as_beta_left_alpha_right():
    norb = 5
    x = np.unique(np.random.default_rng(1).integers(0, 1 << (2 * norb), size=200, dtype=np.uint64))
    rows = rcr.ints_to_bool_matrix(x, 2 * norb)
    alpha, beta = rcr.split_spins(x, norb)
    pkg_alpha, pkg_beta = bitstring_matrix_to_ci_strs(rows, open_shell=True)
    assert np.array_equal(np.unique(alpha), np.sort(pkg_alpha))
    assert np.array_equal(np.unique(beta), np.sort(pkg_beta))
    assert np.array_equal(rcr.bool_matrix_to_ints(rows), x)


@pytest.mark.parametrize("shots", [2, 10, 50])
def test_h4_every_iteration_is_variational_and_the_full_space_gives_fci(shots):
    for seed in (1, 2, 3):
        rows, _ = rcr.run_random_configuration_recovery(H4, shots=shots, seed=seed, fci_energy=H4_FCI, **SETTINGS)
        assert len(rows) == 6 and [r["iteration"] for r in rows] == list(range(6))
        for r in rows:
            assert r["E"] >= H4_FCI - 1e-9
            if r["SDs_final"] == 36:
                assert abs(r["E"] - H4_FCI) < 1e-8


@pytest.mark.skipif(not os.path.exists(N2_250), reason="N2 FCIDUMP not on disk")
def test_the_span_state_embedded_in_the_product_of_its_strings_has_the_pyci_energy():
    """The span's PyCI vector, placed on the product of its strings, has PyCI's energy under PySCF's H."""
    import pyci
    from pyscf.fci import direct_spin1, selected_ci
    rows, kept = rcr.run_random_configuration_recovery(N2_250, shots=300, seed=2036838584, fci_energy=None, keep_strings=True,
                                                       diagonalize_in_the_span_of_the_configurations_only=True, **SETTINGS)
    import pyscf.ao2mo
    import pyscf.tools.fcidump
    data = pyscf.tools.fcidump.read(N2_250, verbose=0)
    norb, nelec = data["NORB"], (5, 5)
    eri = pyscf.ao2mo.restore(1, data["H2"], norb)
    ham = pyci.hamiltonian(N2_250)
    h2e = direct_spin1.absorb_h1e(data["H1"], eri, norb, nelec, 0.5)

    def pyscf_energy(grid, space):
        hc = selected_ci.contract_2e(h2e, selected_ci._as_SCIvector(grid, space), norb, nelec,
                                     selected_ci._all_linkstr_index(space, norb, nelec))
        return float(grid.ravel() @ np.asarray(hc).ravel() / (grid.ravel() @ grid.ravel())) + data["ECORE"]

    embedded = []
    for conf_a, conf_b, e, _ in kept:
        wfn = pyci.fullci_wfn(ham.nbasis, *nelec)
        for a, b in zip(conf_a, conf_b):
            wfn.add_det([int(a), int(b)])
        _, vectors = pyci.sparse_op(ham, wfn).solve(n=1, tol=1e-10)
        dets = wfn.to_det_array()
        alpha, beta = dets[:, 0, 0].astype(np.int64), dets[:, 1, 0].astype(np.int64)
        space = (np.unique(alpha), np.unique(beta))
        grid = np.zeros((len(space[0]), len(space[1])))
        grid[np.searchsorted(space[0], alpha), np.searchsorted(space[1], beta)] = vectors[0]
        assert abs(pyscf_energy(grid, space) - e) < 1e-8
        embedded.append((np.sort(np.abs(grid).ravel())[-2], grid, space, e))
    # the control: in the iteration whose state is spread the most, one sign flipped moves <H> (the check can fail)
    second, grid, space, e = max(embedded, key=lambda item: item[0])
    assert second > 0.05
    flipped = grid.copy()
    flipped[np.unravel_index(np.argsort(np.abs(grid).ravel())[-2], grid.shape)] *= -1
    assert abs(pyscf_energy(flipped, space) - e) > 1e-4


# --- Krylov baseline


H6_BOND_LENGTH_ANGSTROM = 1.2


@pytest.fixture(scope="module")
def h6(tmp_path_factory):
    """FCIDUMP of an H6 chain in its RHF orbitals, with the RHF and FCI energies."""
    from pyscf import fci, gto, scf
    from pyscf.tools import fcidump
    mol = gto.M(atom=[("H", (0.0, 0.0, i * H6_BOND_LENGTH_ANGSTROM)) for i in range(6)], basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run(conv_tol=1e-12)
    path = tmp_path_factory.mktemp("h6") / "h6_FCIDUMP"
    fcidump.from_scf(mf, str(path), tol=0)
    fci_energy = fci.FCI(mf).kernel()[0]
    mol_data = ffsim.MolecularData.from_fcidump(str(path))
    operator = ffsim.linear_operator(mol_data.hamiltonian, norb=mol_data.norb, nelec=mol_data.nelec)
    dense = operator @ np.eye(operator.shape[0])
    return {"path": str(path), "mol_data": mol_data, "rhf_energy": mf.e_tot, "fci_energy": fci_energy, "operator": operator,
            "dense": dense, "dense_eigenvalues": np.linalg.eigvalsh(dense)}


def test_dense_sector_hamiltonian_is_real_symmetric_and_reproduces_fci(h6):
    assert np.max(np.abs(h6["dense"].imag)) == 0
    assert np.allclose(h6["dense"], h6["dense"].T.conj(), atol=1e-12, rtol=0)
    assert abs(h6["dense_eigenvalues"][0] - h6["fci_energy"]) < 1e-9


def test_propagated_states_match_dense_matrix_exponential_and_keep_their_norm(h6):
    norb, nelec = h6["mol_data"].norb, h6["mol_data"].nelec
    diagonal = ffsim.diag(h6["mol_data"].hamiltonian, norb, nelec)
    initial_state = ffsim.hartree_fock_state(norb, nelec).astype(complex)
    time_step, krylov_dimension = 0.7, 12
    states = standard_skqd.propagate_krylov_states(h6["operator"], float(np.sum(diagonal)), initial_state, time_step,
                                                   krylov_dimension)
    assert states.shape == (krylov_dimension, initial_state.size)
    for k in range(krylov_dimension):
        exact = scipy.linalg.expm(-1j * k * time_step * h6["dense"]) @ initial_state
        assert np.max(np.abs(states[k] - exact)) < 1e-10
        assert abs(np.linalg.norm(states[k]) - 1.0) < 1e-12


# --- UCJ input basis


def test_ucj_state_rotation_preserves_molecular_expectation():
    import ffsim
    from pyscf import ao2mo, gto
    # Actual molecular integrals, orthogonalized AO input basis; no SCF/CCSD run.
    mol = gto.M(atom='H 0 0 0; H 0 0 1; H 0 0 2; H 0 0 3', basis='sto-3g', verbose=0)
    eig, vec = np.linalg.eigh(mol.intor('int1e_ovlp'))
    orth = (vec / np.sqrt(eig)) @ vec.T
    h = orth.T @ (mol.intor('int1e_kin') + mol.intor('int1e_nuc')) @ orth
    g = ao2mo.restore(1, ao2mo.kernel(mol, orth), 4)
    c, _ = np.linalg.qr(np.random.default_rng(23).normal(size=(4, 4)))
    gr = np.einsum('ijkl,ia,jb,kc,ld->abcd', g, c, c, c, c, optimize=True)
    hin = ffsim.linear_operator(ffsim.MolecularHamiltonian(h, g, mol.energy_nuc()), 4, (2, 2))
    href = ffsim.linear_operator(ffsim.MolecularHamiltonian(c.T @ h @ c, gr, mol.energy_nuc()), 4, (2, 2))
    t1 = np.array([[.04, -.03], [.02, .01]])
    t2 = np.zeros((2, 2, 2, 2)); t2[0, 0, 0, 0] = -.1; t2[1, 1, 1, 1] = -.08
    op = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, t1=t1, n_reps=1)
    state = ffsim.apply_unitary(ffsim.hartree_fock_state(4, (2, 2)), op, 4, (2, 2))
    translated = ffsim.apply_orbital_rotation(state, c, 4, (2, 2))
    np.testing.assert_allclose(np.vdot(translated, hin @ translated), np.vdot(state, href @ state), atol=1e-11)
    wrong = ffsim.apply_orbital_rotation(state, c.T, 4, (2, 2))
    assert abs(np.vdot(wrong, hin @ wrong) - np.vdot(state, href @ state)) > .01
    assert not np.allclose(abs(translated)**2, abs(state)**2)
