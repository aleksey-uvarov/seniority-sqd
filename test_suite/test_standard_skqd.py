"""standard_skqd.py: exact Krylov propagation, initial determinants, sampling, the split-spin solve and the state cache, on a
6-orbital H6 chain (STO-3G, 400 determinants) written to a FCIDUMP."""
import itertools
import json
import os
import sys

import ffsim
import numpy as np
import pytest
import scipy.linalg

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from experiments import standard_skqd  # noqa: E402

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


def test_propagation_leaves_the_global_numpy_rng_untouched_and_is_reproducible(h6):
    norb, nelec = h6["mol_data"].norb, h6["mol_data"].nelec
    trace = float(np.sum(ffsim.diag(h6["mol_data"].hamiltonian, norb, nelec)))
    initial_state = ffsim.hartree_fock_state(norb, nelec).astype(complex)
    np.random.seed(12345)
    expected_next_draw = np.random.random()
    np.random.seed(12345)
    first = standard_skqd.propagate_krylov_states(h6["operator"], trace, initial_state, 1.3, 5)
    assert np.random.random() == expected_next_draw
    second = standard_skqd.propagate_krylov_states(h6["operator"], trace, initial_state, 1.3, 5)
    assert np.array_equal(first, second)


def test_diagonal_follows_ffsim_address_order(h6):
    """The diagonal used for lowest_diagonal_energy is indexed by ffsim address: the aufbau entry is the RHF energy, every
    entry equals <e_a|H|e_a> of ffsim's operator, and a few determinants built by ffsim.slater_determinant land at an address
    whose entry is the Slater-Condon energy of their occupations (from the FCIDUMP integrals)."""
    mol_data = h6["mol_data"]
    norb, nelec = mol_data.norb, mol_data.nelec
    diagonal = ffsim.diag(mol_data.hamiltonian, norb, nelec)
    aufbau, _ = standard_skqd.initial_determinant_address("aufbau", diagonal, norb, nelec)
    assert abs(diagonal[aufbau] - h6["rhf_energy"]) < 1e-9
    assert np.allclose(diagonal, np.diag(h6["dense"]).real, atol=1e-12, rtol=0)

    hamiltonian = mol_data.hamiltonian
    h1, eri, core = hamiltonian.one_body_tensor, hamiltonian.two_body_tensor, hamiltonian.constant
    coulomb = np.einsum("iijj->ij", eri)
    exchange = np.einsum("ijji->ij", eri)

    def slater_condon(occupied_alpha, occupied_beta):
        energy = core + sum(h1[i, i] for i in occupied_alpha) + sum(h1[i, i] for i in occupied_beta)
        for occupied in (occupied_alpha, occupied_beta):
            energy += 0.5 * sum(coulomb[i, j] - exchange[i, j] for i in occupied for j in occupied)
        return energy + sum(coulomb[i, j] for i in occupied_alpha for j in occupied_beta)

    occupations = list(itertools.combinations(range(norb), nelec[0]))
    rng = np.random.default_rng(7)
    for _ in range(8):
        occupied_alpha = occupations[rng.integers(len(occupations))]
        occupied_beta = occupations[rng.integers(len(occupations))]
        address = int(np.argmax(np.abs(ffsim.slater_determinant(norb, (occupied_alpha, occupied_beta)))))
        assert abs(diagonal[address] - slater_condon(occupied_alpha, occupied_beta)) < 1e-10
        description = standard_skqd.determinant_description(address, diagonal, norb, nelec)
        assert description["alpha_occupied_orbitals"] == list(occupied_alpha)
        assert description["beta_occupied_orbitals"] == list(occupied_beta)


def test_lowest_diagonal_energy_ties_go_to_the_lowest_address():
    norb, nelec = 3, (1, 1)
    diagonal = np.array([0.0, -1.0, 0.5, -1.0 + 1e-12, 2.0, -0.5, 0.0, 0.0, -1.0])
    address, tied = standard_skqd.initial_determinant_address("lowest_diagonal_energy", diagonal, norb, nelec)
    assert address == 1 and tied == [1, 3, 8]


def test_pi_over_spectral_range_time_step_uses_the_dense_spectrum(h6):
    lowest, highest, lowest_vector = standard_skqd.sector_spectral_range(h6["operator"])
    eigenvalues = h6["dense_eigenvalues"]
    assert abs(lowest - eigenvalues[0]) < 1e-10 and abs(highest - eigenvalues[-1]) < 1e-10
    krylov = standard_skqd.krylov_states(h6["path"], h6["mol_data"], "aufbau", standard_skqd.PI_OVER_SPECTRAL_RANGE, 3)
    assert abs(krylov["time_step"] - np.pi / (eigenvalues[-1] - eigenvalues[0])) < 1e-12
    assert abs(krylov["sector_lowest_energy"] - h6["fci_energy"]) < 1e-9
    assert krylov["cache_path"] is None and not krylov["cache_hit"]


def test_one_krylov_state_samples_only_the_initial_determinant(h6):
    for initial_determinant in standard_skqd.INITIAL_DETERMINANT_CHOICES:
        krylov = standard_skqd.krylov_states(h6["path"], h6["mol_data"], initial_determinant, 1.0, 1)
        shots_per_state, unique_addresses = standard_skqd.sample_krylov_states(krylov["states"], 1000, 3)
        assert shots_per_state == [1000]
        assert unique_addresses[0].tolist() == [krylov["initial_address"]]


def test_shots_are_split_with_the_remainder_to_the_first_states():
    assert standard_skqd.shots_per_krylov_state(10_000, 15) == [667] * 10 + [666] * 5
    assert standard_skqd.shots_per_krylov_state(30, 15) == [2] * 15
    assert sum(standard_skqd.shots_per_krylov_state(10**6 + 7, 15)) == 10**6 + 7


def test_sampling_matches_standard_sqd_rng_call(h6):
    """Each state's draw is rng.choice(range(dim), size, p=|psi|^2) of standard_sqd.py, on one generator in state order."""
    krylov = standard_skqd.krylov_states(h6["path"], h6["mol_data"], "aufbau", 1.0, 4)
    shots_per_state, unique_addresses = standard_skqd.sample_krylov_states(krylov["states"], 1001, 99)
    rng = np.random.default_rng(99)
    for state, shots, sampled in zip(krylov["states"], shots_per_state, unique_addresses):
        probabilities = abs(state) ** 2
        expected = np.unique(rng.choice(range(state.shape[0]), size=shots, p=probabilities / probabilities.sum()))
        assert np.array_equal(sampled, expected)


@pytest.mark.parametrize("initial_determinant", standard_skqd.INITIAL_DETERMINANT_CHOICES)
def test_covering_samples_give_the_fci_energy(h6, tmp_path, capsys, initial_determinant):
    """Enough shots over enough Krylov states sample every alpha and beta string: the product space is the whole sector and
    the energy is FCI. Also checks the stdout contract (unique determinants, product dimension, energy) and the JSON."""
    diagnostics_path = tmp_path / "diagnostics.json"
    standard_skqd.main([h6["path"], "--split_spins", "--shots", "100000", "--seed", "629624156", "--eigensolver_tol",
                        "1e-10", "--krylov_dimension", "15", "--krylov_initial_determinant", initial_determinant,
                        "--diagnostics_json", str(diagnostics_path)])
    lines = capsys.readouterr().out.splitlines()
    unique_determinants, product_dimension, energy = int(lines[-3]), int(lines[-2]), float(lines[-1])
    assert product_dimension == 400
    assert abs(energy - h6["fci_energy"]) < 1e-8
    diagnostics = json.loads(diagnostics_path.read_text())
    assert diagnostics["status"] == "success"
    assert diagnostics["unique_addresses_pooled"] == unique_determinants
    assert diagnostics["product_dimension"] == product_dimension
    assert diagnostics["unique_alpha_strings"] == diagnostics["unique_beta_strings"] == 20
    assert diagnostics["energy"] == energy
    assert sum(diagnostics["shots_per_krylov_state"]) == 100000
    assert diagnostics["unique_addresses_per_krylov_state"][0] == 1
    assert diagnostics["krylov_states"]["krylov_state_norm_max_deviation"] < 1e-12
    assert diagnostics["krylov_state_energy_expectation_max_drift"] < 1e-10


def test_cache_hit_returns_the_same_states_and_energy(h6, tmp_path, capsys, monkeypatch):
    cache_dir = tmp_path / "cache"
    arguments = [h6["path"], "--split_spins", "--shots", "2000", "--seed", "5", "--krylov_dimension", "6",
                 "--krylov_time_step", "0.5", "--krylov_initial_determinant", "lowest_diagonal_energy",
                 "--krylov_state_cache_dir", str(cache_dir)]
    standard_skqd.main(arguments + ["--diagnostics_json", str(tmp_path / "miss.json")])
    miss_lines = capsys.readouterr().out.splitlines()[-3:]
    (bundle,) = cache_dir.glob("*.npz")
    assert "_lowest_diagonal_energy_dt-0.5_d6_v1" in bundle.name
    uncached = standard_skqd.krylov_states(h6["path"], h6["mol_data"], "lowest_diagonal_energy", 0.5, 6)

    def no_recomputation(*args, **kwargs):
        raise AssertionError("cache hit expected")
    monkeypatch.setattr(standard_skqd, "compute_krylov_states", no_recomputation)
    standard_skqd.main(arguments + ["--diagnostics_json", str(tmp_path / "hit.json")])
    assert capsys.readouterr().out.splitlines()[-3:] == miss_lines
    miss, hit = (json.loads((tmp_path / name).read_text()) for name in ("miss.json", "hit.json"))
    assert not miss["krylov_state_cache_hit"] and hit["krylov_state_cache_hit"]
    assert hit["krylov_time_step"] == miss["krylov_time_step"] == 0.5
    assert hit["krylov_states"]["initial_determinant"] == miss["krylov_states"]["initial_determinant"]
    loaded = standard_skqd.krylov_states(h6["path"], h6["mol_data"], "lowest_diagonal_energy", 0.5, 6, cache_dir)
    assert loaded["cache_hit"] and loaded["initial_address"] == uncached["initial_address"]
    assert np.array_equal(loaded["states"], uncached["states"])  # seeded propagation, lossless .npz


def test_refuses_modes_other_than_split_spins(h6):
    with pytest.raises(SystemExit):
        standard_skqd.main([h6["path"], "--shots", "10"])
