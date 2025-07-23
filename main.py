import utilcsf
import sqd
import argparse
import pyscf
import pyscf.tools
import numpy as np


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("hamiltonian", help="Path to an FCIDUMP file describing the Hamiltonian")
    parser.add_argument("n_shots", help="Total number of samples to be made by SQD")
    parser.add_argument("--max_seniority", default=1, help="Maximum seniority of the states considered")
    parser.add_argument("--seed", default=0, type=int)
    parser.add_argument("--method", default="sorted", help="Sampling method ('honest' or 'sorted')")
    args = parser.parse_args()

    h_data = pyscf.tools.fcidump.read(args.hamiltonian, verbose=False)
    obt = h_data["H1"]
    tbt = pyscf.ao2mo.restore(1, h_data["H2"],
                        h_data["NORB"]) # this is CHEMIST, you'll need to convert

    min_seniority = h_data["NELEC"] % 2

    seniorities = list(range(min_seniority, args.max_seniority))
    print(seniorities)

    #for now an incorrect list of csfs
    csfs, somos_dmos = utilcsf.generate_CASCI_space(h_data["NORB"], h_data["NELEC"],
                                                    h_data["NORB"], h_data["NELEC"],
                                                    0, seniorities)
    csfs = csfs[:2]
    somos_dmos = somos_dmos[:2]
    print(csfs)

    homo = h_data["NELEC"] // 2 + min_seniority - 1 # what about open shells?
    orbene = np.diag(obt) + np.arange(h_data["NORB"]) * 1e-2 # to do: understand how to do MP2 when there is degeneracy

    tbt_spin_orbital = utilcsf.tbt_phys_spatial_to_spin(tbt)
    mp2_ampld_list, mp2_Ecorr_list, ia_pair_list = utilcsf.prepare_mp2_amplitudes(homo, orbene, tbt_spin_orbital)

    print("MP2 coefficients and pairs")
    print(mp2_ampld_list)
    print()
    print(mp2_Ecorr_list)
    print()
    print(ia_pair_list)

    ucsfs = utilcsf.prepare_UCSF_generic(csfs, [], ia_pair_list, mp2_ampld_list)
    print("U|CSF>")
    print(ucsfs)
    print()
