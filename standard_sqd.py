import argparse
import numpy as np
import pyscf
import ffsim
import time
import scipy.sparse.linalg as spla
import os
from typing import List, Union, Tuple
import openfermion as of

from ffsim.states.bitstring import bitstring_to_occupied_orbitals
from scipy import linalg # NOT sparse and NOT np linalg!
import json
import uuid

import framesqd


# def sqd_submatrix(hamiltonian: Union[spla.LinearOperator, np.array, of.FermionOperator],
#                   sds,
#                   norb: int,
#                   nelec: Tuple[int, int],
#                   ):


def pretty_print_bitstring(sd: str):
    if len(sd) % 2 != 0:
        raise ValueError("a Slater determinant must have an even number of spin-orbitals")
    s = []
    for i in range(len(sd) // 2):
        if sd[i] == "1" and sd[i + len(sd) // 2] == "1":
            s.append("*")
        elif (sd[i] == "1" and sd[i + len(sd) // 2] == "0"):
            s.append("^")
        elif (sd[i] == "0" and sd[i + len(sd) // 2] == "1"):
            s.append("v")
        else:
            s.append("_")
    print("".join(s)[::-1])


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("fcidump", help="Path to the FCIDUMP file")
    parser.add_argument("ccsd_t1", help="Path to the CCSD T1 file")
    parser.add_argument("ccsd_t2", help="Path to the CCSD T2 file")
    parser.add_argument("--shot_count", help="Number of measurements", type=int, default=1000)
    parser.add_argument("--seed", help="RNG seed", type=int, default=None)
    parser.add_argument("--pick_top_sds", help="Use deterministic choice of SDs",
                        action="store_true")

    args = parser.parse_args()

    experiment_id = uuid.uuid4().hex

    mol_data = ffsim.MolecularData.from_fcidump(args.fcidump)
    norb = mol_data.norb
    nelec = mol_data.nelec
    mol_hamiltonian = mol_data.hamiltonian
    hamiltonian = ffsim.linear_operator(mol_hamiltonian, norb=norb, nelec=nelec)

    t1 = np.loadtxt(args.ccsd_t1)
    with open(args.ccsd_t2, "rb") as f:
        t2 = np.load(f)

    rotations = [np.eye(norb)]
    k = len(rotations)
    operator = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, n_reps=1, t1=t1)
    reference_state = ffsim.hartree_fock_state(norb, nelec)
    ansatz_state = ffsim.apply_unitary(reference_state, operator, norb=norb, nelec=nelec)
    states = [ffsim.apply_orbital_rotation(ansatz_state, rotation, norb, nelec)
              for rotation in rotations]
    p_distributions = [abs(state) ** 2 for state in states]

    t0 = int(time.time())
    print("start time", t0)

    if args.pick_top_sds:
        dimensions = [framesqd.expected_unique(p, args.shot_count // k) for p in p_distributions]
        print(dimensions)
        print(sum(dimensions))

        chosen_amplitudes = np.argsort(abs(states[0]))[-dimensions[0]:]
        strings = ffsim.addresses_to_strings(
            chosen_amplitudes, norb=norb, nelec=nelec, bitstring_type=ffsim.BitstringType.STRING
        )
    else:
        rng = np.random.default_rng(args.seed)
        chosen_amplitudes = np.unique(rng.choice(range(states[0].shape[0]),
                                       size=args.shot_count,
                                       p=p_distributions[0]))
    # for s in strings[::-1]:
    #     pretty_print_bitstring(s)
    print(len(chosen_amplitudes))

    H = framesqd.two_frame_matrix_elements(
                hamiltonian,
                rotations[0], rotations[0],
                chosen_amplitudes, chosen_amplitudes,
                norb, nelec)

    energies = spla.eigsh(H, k=6, which="SA",
                          return_eigenvectors=False)
    print("SQD energy:", np.min(energies))

    # H, S = framesqd.sqd_eigenvalue_problem(hamiltonian,
    #                                        ansatz_state,
    #                                        rotations, dimensions,
    #                                        norb, nelec)

    # overlap_rank = np.linalg.matrix_rank(S, 1e-10, hermitian=True)
    # print(int(time.time()))
    # if overlap_rank == S.shape[0]:
    #     print("full rank")
    #     energies = spla.eigsh(H, M=S, k=10, which="SA",
    #                           return_eigenvectors=False)
    #     print("SQD energy:", np.min(energies))
    #     sqd_energy = np.min(energies)
    # else:
    #     print("deficient rank")
    #     print(overlap_rank)
    #     Q, R, P = linalg.qr(S, pivoting=True)
    #     P = np.eye(P.size)[P]
    #     rank = max(np.where(abs(np.diag(R)) > 1e-10)[0]) + 1
    #     H_projected = (Q.T.conj() @ H @ P.T)[:rank, :rank]
    #     S_projected = R[:rank, :rank]
    #     energies = linalg.eig(H_projected, S_projected, right=False).real
    #     print("SQD energy:", np.min(energies))
    #     sqd_energy = np.min(energies)

    print("total time", int(time.time()) - t0)





