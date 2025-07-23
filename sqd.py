import numpy as np


def matrix_elements(hamiltonian, indices, norb, nelec):
    h = np.zeros((len(indices), len(indices)), dtype="complex")
    #
    # for i, address_i in enumerate(first_indices):
    #     for j, address_j in enumerate(second_indices):
    #         v_r = np.zeros_like(ffsim.hartree_fock_state(norb, nelec))
    #         v_r[address_j] = 1
    #         v_r = _apply_rotation(v_r, second_rotation.T.conj(), norb, nelec)
    #         v_r = _apply_hamiltonian(v_r, hamiltonian)
    #         v_r = _apply_rotation(v_r, first_rotation, norb, nelec)
    #         h[i, j] = v_r[address_i]
    return h