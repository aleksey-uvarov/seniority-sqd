"""notebooks/but_why/cipsi.py on H2O (6o, 8e, 225 determinants): CIPSI and HCI reach FCI, the diagonal energies are PyCI's."""
import math
import os
import sys

import numpy as np
import pyci
import pytest

REPO = os.path.join(os.path.dirname(__file__), "..")
sys.path[:0] = [REPO, os.path.join(REPO, "notebooks")]
from but_why import cipsi  # noqa: E402

H2O = os.path.join(REPO, "hamiltonians", "H2O_Symmetric_stretches", "h2o_0_96_ccpvdz_6o8e_FCIDUMP")
FULL_SPACE = math.comb(6, 4) ** 2
N_UP = 4


@pytest.fixture(scope="module")
def hamiltonian_and_fci_energy():
    ham = pyci.hamiltonian(H2O)
    wfn = pyci.fullci_wfn(ham.nbasis, N_UP, N_UP)
    wfn.add_all_dets()
    return ham, float(pyci.sparse_op(ham, wfn).solve(n=1, tol=1e-12)[0][0])


def run_h2o(seed_texts, *, growth, complete, singlet):
    alpha, beta = cipsi.strings_of_occupation_texts(seed_texts)
    return cipsi.run_cipsi(H2O, alpha, beta, growth_factor_per_iteration=growth, maximum_determinants=FULL_SPACE, en_pt2_stop_threshold_hartree=0.0,
                           en_pt2_of_the_last_state=True, eigensolver_tolerance=1e-12, complete_spatial_configurations=complete,
                           enforce_spin_symmetry=singlet)


@pytest.mark.parametrize("complete, singlet", [(False, False), (False, True), (True, True)])
def test_cipsi_grown_to_the_whole_space_reaches_the_fci_energy(hamiltonian_and_fci_energy, complete, singlet):
    _, fci_energy = hamiltonian_and_fci_energy
    result = run_h2o(["222200"], growth=2.0, complete=complete, singlet=singlet)
    assert result.stop_reason in ("maximum_determinants", "no_connected_outside_determinant")
    assert result.iterations[-1].determinants >= 0.9 * FULL_SPACE                 # a few determinants H does not connect may stay out
    assert abs(result.iterations[-1].variational_energy_hartree - fci_energy) < 1e-9
    energies = [i.variational_energy_hartree for i in result.iterations]
    if complete or not singlet:                                                   # the soft penalty's root is not the lowest root of H
        assert all(later <= earlier + 1e-10 for earlier, later in zip(energies, energies[1:]))      # variational principle on nested sets


def test_the_diagonal_energies_are_the_diagonal_of_the_pyci_operator(hamiltonian_and_fci_energy):
    ham, _ = hamiltonian_and_fci_energy
    wfn = pyci.fullci_wfn(ham.nbasis, N_UP, N_UP)
    wfn.add_all_dets()
    determinants = wfn.to_det_array()
    op = pyci.sparse_op(ham, wfn)
    expected = np.array([op.get_element(i, i) for i in range(op.shape[0])])
    assert np.allclose(cipsi.diagonal_energies(ham, determinants[:, 0, 0], determinants[:, 1, 0]), expected, atol=1e-10)


def test_hci_from_a_seed_reaches_the_fci_energy_with_the_dimension_and_spin_of_every_iteration(hamiltonian_and_fci_energy):
    _, fci_energy = hamiltonian_and_fci_energy
    alpha, beta = cipsi.strings_of_occupation_texts(["222200"])
    table = cipsi.run_hci(H2O, alpha, beta, threshold_hartree=0.0, eigensolver_tolerance=1e-12)
    assert list(table["iteration"]) == list(range(len(table))) and table["dim"].iloc[0] == 1
    assert (table["dim"].diff().dropna() > 0).all() and abs(table["E"].iloc[-1] - fci_energy) < 1e-9
    assert abs(table["spin_squared"].iloc[-1]) < 1e-8
