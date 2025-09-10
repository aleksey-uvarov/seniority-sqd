import argparse
import numpy as np
import pyscf
import ffsim
import time
import scipy.sparse.linalg as spla
from itertools import chain

import framesqd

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
    parser.add_argument("--reps", help="Size of the UCJ ansatz", type=int, default=1)
    parser.add_argument("--shots", help="Number of measurements", type=int, default=1000)
    parser.add_argument("--seed", help="RNG seed", type=int, default=None)
    parser.add_argument("--pick_top_sds", help="Use deterministic choice of SDs",
                        action="store_true")
    parser.add_argument("--split_spins", help="Treat alpha and beta configurations separately",
                        action="store_true")

    args = parser.parse_args()

    mol_data = ffsim.MolecularData.from_fcidump(args.fcidump)
    norb = mol_data.norb
    nelec = mol_data.nelec

    if nelec[0] != nelec[1] and args.split_spins:
        raise NotImplementedError()

    mol_hamiltonian = mol_data.hamiltonian
    hamiltonian = ffsim.linear_operator(mol_hamiltonian, norb=norb, nelec=nelec)

    t1 = np.loadtxt(args.ccsd_t1)
    with open(args.ccsd_t2, "rb") as f:
        t2 = np.load(f)

    rotations = [np.eye(norb)]
    k = len(rotations)
    operator = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, n_reps=args.reps, t1=t1)
    reference_state = ffsim.hartree_fock_state(norb, nelec)
    ansatz_state = ffsim.apply_unitary(reference_state, operator, norb=norb, nelec=nelec)
    states = [ffsim.apply_orbital_rotation(ansatz_state, rotation, norb, nelec)
              for rotation in rotations]
    p_distributions = [abs(state) ** 2 for state in states]

    t0 = int(time.time())
    print("start time", t0)

    if args.pick_top_sds:
        dimensions = [framesqd.expected_unique(p, args.shots // k) for p in p_distributions]
        print(dimensions)
        print(sum(dimensions))

        chosen_amplitudes = np.argsort(abs(states[0]))[-dimensions[0]:]
    else:
        rng = np.random.default_rng(args.seed)
        chosen_amplitudes = np.unique(rng.choice(range(states[0].shape[0]),
                                       size=args.shots,
                                       p=p_distributions[0]))
    strings = ffsim.addresses_to_strings(
        chosen_amplitudes, norb=norb, nelec=nelec, bitstring_type=ffsim.BitstringType.STRING
    )
    print("Unique strings sampled:", len(chosen_amplitudes))

    if not args.split_spins:
        H = framesqd.two_frame_matrix_elements(
                    hamiltonian,
                    rotations[0], rotations[0],
                    chosen_amplitudes, chosen_amplitudes,
                    norb, nelec)

        energies = spla.eigsh(H, k=6, which="SA",
                              return_eigenvectors=False)
        print("SQD energy:", np.min(energies))
    else:
        halved_bitstrings = [[x[:norb], x[norb:]] for x in strings]
        halved_bitstrings = list(chain(*halved_bitstrings))
        halved_bitstrings = set(halved_bitstrings)

        ci_strs = np.array([int(s, base=2) for s in halved_bitstrings])
        ci_strs = np.sort(ci_strs) # for some reason this is important
        print("Unique configurations:", ci_strs.shape[0])
        print("Subspace dimension:", ci_strs.shape[0]**2)

        fcidump_data = pyscf.tools.fcidump.read(args.fcidump)
        eri = pyscf.ao2mo.restore(1, fcidump_data["H2"],
                                  fcidump_data["NORB"])

        myci = pyscf.fci.selected_ci.SelectedCI()
        w = pyscf.fci.selected_ci.kernel_fixed_space(myci, fcidump_data["H1"],
                                                     eri,
                                                     fcidump_data["NORB"],
                                                     fcidump_data["NELEC"],
                                                     (ci_strs, ci_strs),
                                                     ecore=fcidump_data["ECORE"])
        print("SQD energy:", w[0])


    print("total time", int(time.time()) - t0)





