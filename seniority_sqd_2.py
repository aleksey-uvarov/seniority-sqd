"""Another attempt at running seniority-based SQD
that would be easy to compare to the existing code

The plan is as follows:

1. Take CSFs from Toby's code
2. Apply pair excitations with MP2 amplitudes in ffsim
3. Use these for sampling
4. Optionally implement adaptive sampling
"""
import ffsim
import utilcsf
import argparse
import numpy as np

from main import CSFs
from standard_sqd_ import tbt_helgaker_to_phys


def csf_to_ffsim_state(csf):
    pass


def tbt_helgaker_to_phys(tbt):
    return tbt.transpose((0, 3, 2, 1))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("fcidump", help="Path to the FCIDUMP file")
    parser.add_argument("lowest_mo", help="Lowest active orbital", type=int)
    parser.add_argument("highest_mo", help="Highest active orbital", type=int)
    parser.add_argument("--shot_count", help="Number of measurements", type=int, default=1000)
    args = parser.parse_args()


    mol_data = ffsim.MolecularData.from_fcidump(args.fcidump)
    norb = mol_data.norb
    nelec = mol_data.nelec
    mol_hamiltonian = mol_data.hamiltonian
    hamiltonian = ffsim.linear_operator(mol_hamiltonian, norb=norb, nelec=nelec)

    csfs, list_SOMO_DMO = CSFs(norb, sum(nelec),
                                   args.lowest_mo, args.highest_mo)

    # orbene = np.arange(norb) # stub for now, these have to be Fock eigenvalues

    # tbt = tbt_helgaker_to_phys(mol_data.two_body_integrals)
    # mp2_ampld_list, mp2_Ecorr_list, ia_pair_list = utilcsf.prepare_mp2_amplitudes_actmo(
    #     args.lowest_mo, args.highest_mo, orbene, tbt, l_no_sym=True, debug=False)

    mol_data.run_mp2(store_t2=True)
    print()

