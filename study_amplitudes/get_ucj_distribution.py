import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from standard_sqd import *


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("fcidump", help="Path to the FCIDUMP file")
    parser.add_argument("ccsd_t1", help="Path to the CCSD T1 file")
    parser.add_argument("ccsd_t2", help="Path to the CCSD T2 file")
    parser.add_argument("--reps", help="Size of the UCJ ansatz", type=int, default=1)
    parser.add_argument("output", help="Name for the output files")


    args = parser.parse_args()

    print("Loading molecular data from FCIDUMP...")

    mol_data = ffsim.MolecularData.from_fcidump(args.fcidump)
    norb = mol_data.norb
    nelec = mol_data.nelec

    mol_hamiltonian = mol_data.hamiltonian
    hamiltonian = ffsim.linear_operator(mol_hamiltonian, norb=norb, nelec=nelec)

    t1 = np.loadtxt(args.ccsd_t1)
    with open(args.ccsd_t2, "rb") as f:
        t2 = np.load(f)
        print(f"Loaded T2 amplitudes with shape {t2.shape}")

    operator = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, n_reps=args.reps, t1=t1)
    reference_state = ffsim.hartree_fock_state(norb, nelec)
    ansatz_state = ffsim.apply_unitary(reference_state, operator, norb=norb, nelec=nelec)
    p = abs(ansatz_state)**2

    ci_dets = np.zeros((p.shape[0], 2))
    for i in range(p.shape[0]):
        full_bitstring = ffsim.addresses_to_strings([i], norb=norb,
            nelec=nelec,
            bitstring_type=ffsim.BitstringType.STRING
        )

        halves = (full_bitstring[0][:norb], full_bitstring[0][norb:])
        ci_det = (int(halves[0], base=2), int(halves[1], base=2))
        ci_dets[i, :] = ci_det
    print(f"Saving UCJ distribution to {args.output}_pdf.txt and {args.output}_sds.txt")
    np.savetxt(args.output + "_pdf.txt", p)
    np.savetxt(args.output + "_sds.txt", ci_dets, fmt="%d")