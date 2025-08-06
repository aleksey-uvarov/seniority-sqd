from typing import List, Union, Tuple
import numpy as np
import scipy.sparse.linalg as spla
import openfermion as of
import ffsim
import scipy
import pyscf


def sqd_eigenvalue_problem(
        hamiltonian: Union[spla.LinearOperator, np.array, of.FermionOperator],
        ansatz_state: np.array,
        rotations: List[np.array],
        frame_dimensions: Union[List[int], np.array],
        norb: int,
        nelec: Tuple[int, int]
    ) -> Tuple[np.array, np.array]:
    """Take the details of an SQD setup and return the pair (H, S) specifying the
    corresponding generalized eignevalue (GEV) problem.

    Inputs:
    :param hamiltonian: Hamiltonian of interest. Must be anything that can be
    applied to the state vector via the matrix multiplication operator.
    :param ansatz_state: input state.
    :param rotations: unitary matrices specifying the rotations. You might want to include
    the identity operator as the first rotation.
    :param frame_dimensions: list of integers specifying the number of basis states to take
    from each frame. To mimic random sampling, we take the states with
    the highest probabilities and include them in the GEV problem.
    :param norb: number of orbitals. Necessary for any ffsim operations.
    :param nelec: Number of spin-up and spin-down electrons. Necessary for any ffsim operations.

    Outputs:
    H: matrix of the Hamiltonian projected onto the subspace spanned by the samples
    S: overlap matrix of the samples. This matrix can be singular.
    """
    # construct the rotated states
    if len(rotations) != len(frame_dimensions):
        raise ValueError("There should be as many rotation frames as there are sample dimensions")

    states = []
    for U in rotations:
        states.append(ffsim.apply_orbital_rotation(ansatz_state, U, norb, nelec))

    chosen_amplitudes = []
    for i, state in enumerate(states):
        chosen_amplitudes.append(np.argsort(abs(state))[-frame_dimensions[i]:])

    total_sample_dim = sum(frame_dimensions)

    total_overlap_matrix = np.zeros((total_sample_dim, total_sample_dim), dtype="complex")

    block_positions = np.cumsum([len(w) for w in chosen_amplitudes])
    block_positions = np.pad(block_positions, (1, 0))
    for i in range(len(rotations)):
        for j in range(i + 1, len(rotations)):
            tfo = two_frame_overlap(
                rotations[i], rotations[j], chosen_amplitudes[i], chosen_amplitudes[j],
                norb, nelec)
            total_overlap_matrix[block_positions[i]:block_positions[i + 1],
                                 block_positions[j]:block_positions[j + 1]] = tfo

    total_overlap_matrix += total_overlap_matrix.T.conj()
    total_overlap_matrix += np.eye(total_sample_dim)

    total_projected_h = np.zeros_like(total_overlap_matrix)
    for i in range(len(rotations)):
        for j in range(i + 1, len(rotations)):
            total_projected_h[block_positions[i]:block_positions[i + 1],
                                 block_positions[j]:block_positions[j + 1]] = (
                two_frame_matrix_elements(
                    hamiltonian,
                    rotations[i], rotations[j], chosen_amplitudes[i], chosen_amplitudes[j],
                    norb, nelec))

    total_projected_h += total_projected_h.T.conj()

    for i in range(len(rotations)):
        total_projected_h[block_positions[i]:block_positions[i + 1],
                block_positions[i]:block_positions[i + 1]] = (
            two_frame_matrix_elements(
                hamiltonian,
                rotations[i], rotations[i], chosen_amplitudes[i], chosen_amplitudes[i],
                norb, nelec))


    return total_projected_h, total_overlap_matrix


def two_frame_overlap_(first_rotation, second_rotation,
                      first_indices, second_indices, norb, nelec):

    overlaps_12 = np.zeros((len(first_indices), len(second_indices)), dtype="complex")
    rotation_conj = first_rotation @ second_rotation.T.conj()

    for i, address_i in enumerate(first_indices):
        for j, address_j in enumerate(second_indices):
            v_r = np.zeros_like(ffsim.hartree_fock_state(norb, nelec))
            v_r[address_j] = 1
            v_r = _apply_rotation(v_r, rotation_conj, norb, nelec)
            # v_r = ffsim.apply_orbital_rotation(v_r, rotation_conj, norb, nelec)
            overlaps_12[i, j] = v_r[address_i]

    return overlaps_12


# kinda works correctly?
def two_frame_overlap(first_rotation, second_rotation,
                      first_indices, second_indices, norb, nelec):

    overlaps_12 = np.zeros((len(first_indices), len(second_indices)), dtype="complex")
    rotation_conj = first_rotation @ second_rotation.T.conj()

    for i, address_i in enumerate(first_indices):
        for j, address_j in enumerate(second_indices):
            bitstrings = ffsim.addresses_to_strings([address_i, address_j], norb, nelec,
                                                    bitstring_type=ffsim.BitstringType.STRING)
            # print(bitstrings)
            positions = [[k for k, character in enumerate(bs[::-1]) if character == "1"] for bs in bitstrings]

            full_unitary = np.block([[rotation_conj, np.zeros_like(first_rotation)],
                                     [np.zeros_like(first_rotation), rotation_conj]])

            submatrix = full_unitary[positions[0]][:, positions[1]]
            overlaps_12[i, j] = np.linalg.det(submatrix)

    return overlaps_12


def _apply_rotation(vector, rotation, norb, nelec):
    if (type(rotation) == np.ndarray or type(rotation) == np.ndarray) and rotation.shape == (norb, norb):
        return ffsim.apply_orbital_rotation(vector, rotation, norb, nelec)
    else:
        raise NotImplementedError


def two_frame_matrix_elements(hamiltonian, first_rotation, second_rotation,
                              first_indices, second_indices, norb, nelec):
    h = np.zeros((len(first_indices), len(second_indices)), dtype="complex")

    for i, address_i in enumerate(first_indices):
        for j, address_j in enumerate(second_indices):
            v_r = np.zeros_like(ffsim.hartree_fock_state(norb, nelec))
            v_r[address_j] = 1
            v_r = _apply_rotation(v_r, second_rotation.T.conj(), norb, nelec)
            v_r = _apply_hamiltonian(v_r, hamiltonian)
            v_r = _apply_rotation(v_r, first_rotation, norb, nelec)
            h[i, j] = v_r[address_i]

    return h


def _apply_hamiltonian(v, hamiltonian):
    try:
        return hamiltonian @ v
    except:
        raise NotImplementedError


def parametrized_unitary(x, d):
    f = np.zeros((d, d), dtype="complex")
    current_index = 0
    for i in range(d):
        f[i, i + 1:] = x[current_index:current_index + d - i - 1]
        current_index += d - i - 1
    f -= f.T
    return scipy.linalg.expm(f)


def geometry_to_hamiltonian_data(atom_positions: list, basis="sto-6g"):
    mol = pyscf.gto.Mole()
    mol.build(
        atom=atom_positions,
        basis=basis,
    )

    scf = pyscf.scf.RHF(mol).run()
    mol_data = ffsim.MolecularData.from_scf(scf)
    mol_data.one_body_integrals = mol_data.one_body_integrals.round(12)
    mol_data.two_body_integrals = mol_data.two_body_integrals.round(12)
    mol_data.core_energy = mol_data.core_energy.round(12)
    norb = mol_data.norb
    nelec = mol_data.nelec
    mol_hamiltonian = mol_data.hamiltonian
    hamiltonian = ffsim.linear_operator(mol_hamiltonian, norb=norb, nelec=nelec)
    # mol_data.run_fci() #todo: move this elsewhere
    # print(mol_data.fci_energy)
    return hamiltonian, norb, nelec, scf


def find_noci_rotations(hamiltonian, norb, nelec, k, seed=None,
                        global_opt_step=False, **kwargs):
    rng = np.random.default_rng(seed)
    reference_state = ffsim.hartree_fock_state(norb, nelec)
    f = k_cost(hamiltonian, norb, nelec, k, reference_state)
    x = np.zeros(k + k * norb * (norb - 1) // 2)
    x[0] = 1

    if k > 1:
        for step in range(1, k):
            beginning_index = k + step * norb * (norb - 1) // 2
            ending_index = k + (step + 1) * norb * (norb - 1) // 2

            def small_cost(y):
                assert len(y) == norb * (norb - 1) // 2 + 1
                x_tmp = np.copy(x)
                x_tmp[step] = y[0]
                x_tmp[beginning_index:ending_index] = y[1:]
                return f(x_tmp)

            y0 = rng.normal(0, 1e-2, size=(norb * (norb - 1) // 2 + 1))
            res = scipy.optimize.minimize(small_cost, y0, **kwargs)
            print("Current step: ", step)
            print(res.message)
            print("cost")
            print(res.fun)


            x[step] = res.x[0]
            x[beginning_index:ending_index] = res.x[1:]

    if global_opt_step:
        print("Running an extra global optimization")
        res_glob = scipy.optimize.minimize(f, x, **kwargs)
        x = res_glob.x

    unitaries = [parametrized_unitary(
        x[k + i * norb * (norb - 1) // 2: k + (i + 1) * norb * (norb - 1) // 2],
        norb) for i in range(k)]

    return unitaries


def k_cost(hamiltonian, norb, nelec, k, reference_state):
    def f(x):
        """The first k variables of the cost function
        are the weights of the wavefunctions. Then every
        k * norb * (norb - 1) // 2 terms correspond
        to orbital_rotation_parameters.

        The very first weight is ignored and set to 1. Maybe that's not very good
        but it allows me to treat all steps in the same manner."""
        assert len(x) == k + k * norb * (norb - 1) // 2
        unitaries = [parametrized_unitary(
            x[k + i * norb * (norb - 1) // 2: k + (i + 1) * norb * (norb - 1) // 2],
            norb) for i in range(k)]
        weights = x[:k]
        weights[0] = 1

        states = [ffsim.apply_orbital_rotation(reference_state,
                                               U, norb, nelec) for U in unitaries]
        big_state = np.zeros_like(reference_state)
        for i, weight in enumerate(weights):
            big_state += weight * states[i]

        big_state = (big_state / np.linalg.norm(big_state)).flatten()
        energy = np.vdot(big_state, hamiltonian @ big_state)
        assert np.isclose(energy.imag, 0)
        return energy.real

    return f


def find_complex_orbital_rotations(hamiltonian, norb, nelec, qty_unitaries,
                                   seed, **kwargs):
    params_per_unitary = norb ** 2
    rng = np.random.default_rng(seed)
    reference_state = ffsim.hartree_fock_state(norb, nelec)
    f = complex_rotation_cost(hamiltonian, norb, nelec, qty_unitaries, reference_state)
    x = np.zeros(qty_unitaries + params_per_unitary * qty_unitaries)
    x[0] = 1

    if qty_unitaries > 1:
        for step in range(1, qty_unitaries):
            beginning_index = qty_unitaries + step * params_per_unitary
            ending_index = qty_unitaries + (step + 1) * params_per_unitary

            def small_cost(y):
                assert len(y) == params_per_unitary + 1
                x_tmp = np.copy(x)
                x_tmp[step] = y[0]
                x_tmp[beginning_index:ending_index] = y[1:]
                return f(x_tmp)

            y0 = rng.normal(0, 1e-2, size=(params_per_unitary + 1))
            res = scipy.optimize.minimize(small_cost, y0, **kwargs)
            print("Current step: ", step)
            print(res.message)
            print("cost")
            print(res.fun)

            x[step] = res.x[0]
            x[beginning_index:ending_index] = res.x[1:]

    unitaries = [complex_orbital_unitary(
        x[qty_unitaries + i * params_per_unitary: qty_unitaries + (i + 1) * params_per_unitary],
        norb) for i in range(qty_unitaries)]

    return unitaries


def complex_rotation_cost(hamiltonian, norb, nelec, k, reference_state):
    def f(x):
        """The first k variables of the cost function
        are the weights of the wavefunctions. Then every
        params_per_unitary terms correspond
        to orbital_rotation_parameters.

        The very first weight is ignored and set to 1. Maybe that's not very good
        but it allows me to treat all steps in the same manner."""
        params_per_unitary = norb**2
        assert len(x) == k + k * params_per_unitary
        unitaries = [complex_orbital_unitary(
            x[k + i * params_per_unitary: k + (i + 1) * params_per_unitary],
            norb) for i in range(k)]
        weights = x[:k]
        weights[0] = 1

        states = [ffsim.apply_orbital_rotation(reference_state,
                                               U, norb, nelec) for U in unitaries]
        big_state = np.zeros_like(reference_state)
        for i, weight in enumerate(weights):
            big_state += weight * states[i]

        big_state = (big_state / np.linalg.norm(big_state)).flatten()
        energy = np.vdot(big_state, hamiltonian @ big_state)
        assert np.isclose(energy.imag, 0)
        return energy.real

    return f


def complex_orbital_unitary(x, d):
    y = x.reshape((d, d))
    anti = np.triu(y, 1)
    herm = np.tril(y, 0)
    f = anti - anti.T + 1j * (herm + herm.T)
    return scipy.linalg.expm(f)


def expected_unique(p: np.array, n: int):
    """Give the distribution p, calculated the expected number of
    unique entries in a sample of size n, rounded to the nearest integer."""
    return round(len(p) - np.sum((1 - p)**n))
    # return round(len(p) - np.sum(np.exp(n * np.log(1 - p.round(9)))))
