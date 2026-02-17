"""
Simulate a QSENSE-QSCI experiment: construct the necessary states,
measure them in the standard basis a bunch of times, then save the raw
determinants. Optionally also save the vectors themselves.
"""

import argparse
import sys
import os
import time
import json

import numpy as np

sys.path.append('../')
from utilcsf import *

from main import (load_molecular_data, CSFs,
                  sample_from_csf, UCSFs_from_mp2,
                  ucsfs_from_avo, spinorb_to_ab_bitstrings)


def state_distribution(ucsf):
    probabilities = abs(np.array(ucsf[2])) ** 2
    amplitudes = np.array(ucsf[2])
    assert np.isclose(np.sum(probabilities), 1)
    sds = np.zeros((len(ucsf[0]), 2), dtype=int)
    for i in range(len(ucsf[0])):
        half_configurations = spinorb_to_ab_bitstrings(ucsf[0][i])
        sds[i][0] = half_configurations[0]
        sds[i][1] = half_configurations[1]
    return sds, probabilities, amplitudes


def make_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument("fcidump",
                        help="Path to the input file (FCIDUMP format as written by PySCF)")
    parser.add_argument("lowest_mo_csf",
                        help="Lowest active MO for creating CSFs", type=int)
    parser.add_argument("highest_mo_csf",
                        help="Highest active MO for creating CSFs", type=int)
    parser.add_argument("lowest_mo_ucsf",
                        help="Lowest active MO for pair excitations", type=int)
    parser.add_argument("highest_mo_ucsf",
                        help="Highest active MO for pair excitations", type=int)
    parser.add_argument("shots", help="Number of measurements",
                        type=int)
    parser.add_argument("--mp2_ampld_thrsh",
                        help="Threshold for removing pair exc", type=float,
                        default=0.)
    parser.add_argument("--nparal", help="Number of parallel processes",
                        default=2, type=int)
    parser.add_argument("--max_seniority", help="Maximum seniority of CSFs",
                        type=int, default=4)
    parser.add_argument("--seed", help="RNG seed",
                        type=int, default=None)
    parser.add_argument("--coeffs_method", help="Method to calculate coefficients",
                        default="mp2")
    parser.add_argument("--save_state_pdfs",
                        help="Save the probability distributions", action="store_true")
    return parser



if __name__=="__main__":
    parser = make_parser()
    args = parser.parse_args()

    fcidump_data, Enuc, obt, tbt, orbene, nelec, obt_spatial = load_molecular_data(args.fcidump) # Load and convert FCIDUMP data

    rng = np.random.default_rng(args.seed)
    list_CSF, list_SOMO_DMO = CSFs(obt_spatial.shape[0], nelec,
                                        args.lowest_mo_csf,
                                        args.highest_mo_csf,
                                        args.max_seniority,
                                        l_pair_ex=False)

    unique_somo_dmo_sets = set()
    filtered_CSFs = []
    filtered_SOMO_DMO = [] # list of Singly Occupied Molecular Orbitals in DMO basis
    for i, somo_dmo in enumerate(list_SOMO_DMO):
        if (somo_dmo[0], somo_dmo[1]) not in unique_somo_dmo_sets:
            unique_somo_dmo_sets.add((somo_dmo[0], somo_dmo[1]))
            filtered_CSFs.append(list_CSF[i])
            filtered_SOMO_DMO.append(somo_dmo)

    all_sampled_sds = []
    if args.coeffs_method == "trivial":
        states_to_sample = filtered_CSFs

    elif args.coeffs_method == "mp2":
        excluded_mo = (list(range(args.lowest_mo_ucsf))
                       + list(range(args.highest_mo_ucsf + 1, obt_spatial.shape[0])))
        ucsfs = UCSFs_from_mp2(filtered_CSFs, filtered_SOMO_DMO,
                               args.lowest_mo_csf,
                               args.highest_mo_csf, Enuc, obt, tbt, orbene,
                               args.mp2_ampld_thrsh, args.nparal, excluded_mo)
        states_to_sample = ucsfs

    elif args.coeffs_method == "avo":
        ucsfs =  ucsfs_from_avo(filtered_CSFs, args.lowest_mo_csf,
                                    args.highest_mo_csf, Enuc, obt, tbt, orbene,
                                    args.mp2_ampld_thrsh, args.nparal)
        states_to_sample = ucsfs

    else:
        raise ValueError("coeffs_method must be 'trivial', 'mp2', or 'avo'")


    if args.shots / len(states_to_sample) < 1:
        raise ValueError("Fewer shots than UCSFs")
    for ucsf in states_to_sample:
        sampled_sds = sample_from_csf(ucsf,
                                      n_shots=args.shots // len(states_to_sample),
                                      method="honest",
                                      rng=rng)
        all_sampled_sds += sampled_sds

    sample_data = np.zeros((len(all_sampled_sds), 2), dtype=int)
    for i, sd in enumerate(all_sampled_sds):
        half_configurations = spinorb_to_ab_bitstrings(sd[0][0])
        sample_data[i][0] = half_configurations[0]
        sample_data[i][1] = half_configurations[1]
    # print(sample_data)

    output_folder_name = "output/" + str(int(time.time())) + "_" + str(rng.choice(100000))
    os.makedirs(output_folder_name)
    np.savetxt(output_folder_name + "/" + "samples.txt",
               sample_data, fmt="%d") # maybe replace by .gz
    with open(output_folder_name + "/" + "args.txt", "w") as f:
        json.dump(vars(args), f)
    if args.save_state_pdfs:
        with open(output_folder_name + "/somos.txt", "w") as f:
            for a in filtered_SOMO_DMO:
                f.write(str(a[0]) + "\n")
        for i, ucsf in enumerate(states_to_sample):
            sds, pdf, amplitudes = state_distribution(ucsf)
            np.savetxt(output_folder_name + "/state_{0:}_sds.txt".format(i), sds,
                       fmt="%d")
            np.savetxt(output_folder_name + "/state_{0:}_pdf.txt".format(i), pdf)
            np.savetxt(output_folder_name + "/state_{0:}_amplitudes.txt".format(i), amplitudes)