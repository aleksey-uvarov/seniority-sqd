from sympy.core.symbol import uniquely_named_symbol

import utilcsf
import sqd
import argparse
import pyscf
import pyscf.fci
import pyscf.tools
import pyscf.ao2mo
import numpy as np
import sys
sys.path.append('../')
from utilcsf import *
import pickle
import warnings


def fcidump_to_utilcsf(dump_data: dict):
    """Converts the data from FCIDUMP into the format used by functions in utilscf"""
    g = pyscf.ao2mo.restore(1, dump_data["H2"], dump_data["NORB"])
    g_transformed = 0.5 * g.transpose(0, 2, 3, 1)
    g_pqii_pop = g[:, :, :dump_data["NELEC"] // 2, :dump_data["NELEC"] // 2]
    g_piiq_pop = g[:, :dump_data["NELEC"] // 2, :dump_data["NELEC"] // 2, :]
    V = 2 * np.einsum("prqq -> pr", g_pqii_pop) - np.einsum("pqqr -> pr", g_piiq_pop)
    fock_mo = dump_data["H1"] + V
    np.diag(fock_mo)

    return dump_data["ECORE"], dump_data["H1"], g_transformed, np.diag(fock_mo), dump_data["NELEC"]


def CSFs(n_spatialmo, nelec,
         actmo_start, actmo_end, max_seniority, l_pair_ex=False):
    """Prepare a list of CSF states and a list of SOMOs and DMOs."""

    # l_pair_ex=True to allow Omega=2 pair excitations within CAS
    nelact = nelec - (actmo_start) * 2  # number of active electrons
    nactorb = actmo_end - actmo_start + 1  # number of active orbitals
    S_by2 = 0  # manually set for singlet
    list_seniority = list(range(0, max_seniority+1, 2))
    list_CSF, list_SOMO_DMO = generate_CASCI_space(n_spatialmo, nelec, nactorb,
                                                   nelact, S_by2, list_seniority,
                                                   l_pair_ex=l_pair_ex, debug=False)

    return list_CSF, list_SOMO_DMO


def UCSFs(list_CSF, list_SOMO_DMO, actmo_start, actmo_end,
          Enuc, obt, tbt, orbene, mp2_ampld_thrsh, nparal, excluded_mo=()):
    list_act_orb = list(range(actmo_start, actmo_end + 1))

    # Get all the mp2 amplitudes
    mp2_ampld_list, mp2_Ecorr_list, ia_pair_list = prepare_mp2_amplitudes_actmo(
        actmo_end, actmo_start, orbene, tbt, l_no_sym=True, debug=False)

    # MP2 pairs are sorted ascending in the amplitude
    sorted_mp2_ampld, sorted_ia_pair, sorted_mp2_Ecorr = sort_mp2_amplitudes(
        mp2_ampld_list, mp2_Ecorr_list, ia_pair_list, False)

    remove_mp2_amplitudes(sorted_mp2_ampld,sorted_ia_pair,sorted_mp2_Ecorr,
                          mp2_ampld_thrsh,list_act_orb=list_act_orb,
                          l_remove_actorb_pair=False)

    group_mp2_ampld, group_mp2_iapair, group_mp2_Ecorr = group_mp2_amplitudes(
        sorted_mp2_ampld,sorted_ia_pair,sorted_mp2_Ecorr,l_no_groupping=True)


    # list_ex_space = copy.deepcopy(list_CSF)
    list_list_pair_ex_space, list_list_ia, list_list_genmat, list_sym_CSF_vec = \
        select_ia_pairs_for_CSF_E0_with_sym_CSF(list_CSF, list_SOMO_DMO,
                                                group_mp2_iapair, Enuc, obt,
                                                tbt, True,
                                                actmo_start, actmo_end,
                                                False, list_sym_sign=[], Ethrsh=0.0,
                                                list_mo_exclud=excluded_mo, nparal=nparal,
                                                debug=False)

    # Get zero amplitudes, just to make the code work at this moment
    # list_list_theta = []
    # for iCSF_group in range(len(list_list_ia)):
    #     list_list_theta.append([0.0] * len(list_list_ia[iCSF_group]))

    # Combine all the excitation spaces
    # After this, list_all_CSFs_ex_space contains all csfs
    # you get from the CSFs at hand by all possible pair excitations
    # (Combinatorially many in the number of inactive MOs and frozen electron pairs)
    # list_all_CSFs_ex_space = []
    list_UCSF_subspace_start_end = []
    istart = 0
    for iCSF_group in range(len(list_list_pair_ex_space)):
        iend = istart + len(list_list_pair_ex_space[iCSF_group])
    #     # list_all_CSFs_ex_space += list_list_pair_ex_space[iCSF_group]
        list_UCSF_subspace_start_end.append([istart,iend])
    #     print([istart,iend])
        istart = iend

    # list_list_ia_noCAS, list_list_genmat_noCAS, list_list_theta_noCAS, list_list_decomp_genmat_noCAS = \
    #     remove_pairex_in_CAS(actmo_start, actmo_end, list_list_ia,
    #                          list_list_genmat, list_list_theta,
    #                          False)

    # list_list_ia_internal, list_list_ia_external = separate_ia_pairs_internal_external(
    #     list_list_ia, actmo_start,
    #     actmo_end, list_mo_exclud=[], debug=False)

    # Get the excited CSFs within CAS
    list_list_pairex_CSF_vec, list_list_pairex_CSF = pick_pairex_within_CAS(
        list_list_pair_ex_space, list_sym_CSF_vec,
        actmo_start, actmo_end, False, Enuc, obt,
        tbt, nparal)

    # Get the mp2 amplitudes for the external ia pairs
    list_list_mp2_ampld_for_Uext = []
    for iref in range(len(list_list_ia)):
        assert len(list_list_ia[iref]) == len(list_list_genmat[iref])
        print(f'Ref {iref}:')
        list_mp2_ampld_for_Uext = []
        for ia_pairs in list_list_ia[iref]:
            for pair in ia_pairs:
                ampld_taken = sorted_mp2_ampld[sorted_ia_pair.index(pair)]

            print(f'pairs: {ia_pairs}, mp2 ampld: {ampld_taken}')
            list_mp2_ampld_for_Uext.append(ampld_taken)
        list_list_mp2_ampld_for_Uext.append(list_mp2_ampld_for_Uext)

    # Umat_full_Uext_mp2, Vmat_full_make_Uvec_full, list_list_refCSF, list_list_Uext_mp2_CSF = make_Uvec_full(
    #     list_list_ia, list_list_mp2_ampld_for_Uext, False, list_list_genmat, list_UCSF_subspace_start_end,
    #     list_list_pairex_CSF_vec, list_list_pair_ex_space, debug=False)

    _, __, list_list_refCSF, list_list_Uext_mp2_CSF = make_Uvec_full(
        list_list_ia, list_list_mp2_ampld_for_Uext, False, list_list_genmat, list_UCSF_subspace_start_end,
        list_list_pairex_CSF_vec, list_list_pair_ex_space, debug=False)

    assert len(list_list_refCSF) == len(list_list_Uext_mp2_CSF)

    # Accumulate all list_Uext_CSFs
    list_Uext_CSFs = []
    for item in list_list_Uext_mp2_CSF:
        list_Uext_CSFs += item

    return list_Uext_CSFs


def sample_from_csf(csf, n_shots=1, method="honest", rng=None):
    """
    Take a CSF and produce samples.

    :param csf:
    :param n_shots:
    :param method: "honest" to actually sample, "pick_top" to calculate the expected
    unique count and take that many of the top values

    Return samples in the same format as the CSFs, i.e. a triplet of
    (SD in binary, SD in decimal, [1])
    """

    if len(csf[0]) == 1:
        return [csf]

    probabilities = abs(np.array(csf[2]))**2
    assert np.isclose(np.sum(probabilities), 1)

    if method == "honest":
        if rng is None:
            rng = np.random.default_rng()
        samples = rng.choice(probabilities.shape[0], n_shots, p=probabilities)
        unique_samples = np.unique(samples)
    elif method == "pick_top":
        if n_shots == 1:
            unique_samples = np.array([np.argmax(probabilities)])
        else:
            qty_unique = sqd.expected_unique(probabilities, n_shots)
            unique_samples = np.argsort(probabilities)[-qty_unique:]
    else:
        raise ValueError("sampling method")

    sampled_sds = []
    for sample_index in unique_samples:
        sampled_sds.append([[csf[0][sample_index]],
                            [csf[1][sample_index]],
                            np.array([1.])])

    if len(unique_samples) == 1:
        return sampled_sds
    else:
        return sampled_sds


def pretty_print_SD(sd: np.array):
    if sd.shape[0] % 2 != 0:
        raise ValueError("a Slater determinant must have an even number of spin-orbitals")
    s = []
    for i in range(sd.shape[0] // 2):
        if sd[2 * i] == 1 and sd[2 * i + 1] == 1:
            s.append("*")
        elif (sd[2 * i] == 1 and sd[2 * i + 1] == 0):
            s.append("^")
        elif (sd[2 * i] == 0 and sd[2 * i + 1] == 1):
            s.append("v")
        else:
            s.append("_")
    print("".join(s))


def seniority(sd: np.array):
    if sd.shape[0] % 2 != 0:
        raise ValueError("a Slater determinant must have an even number of spin-orbitals")
    s = 0
    for i in range(sd.shape[0] // 2):
        if (sd[2 * i] == 1 and sd[2 * i + 1] == 0):
            s += 1
        elif (sd[2 * i] == 0 and sd[2 * i + 1] == 1):
            s += 1
    return s


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input", help="Path to the input file (FCIDUMP!)")
    # parser.add_argument("input_fcidump", help="Path to the input FCIDUMP file")
    parser.add_argument("lowest_mo_csf", help="lowest active MO for creating CSFs", type=int)
    parser.add_argument("highest_mo_csf", help="highest active MO for creating CSFs", type=int)
    parser.add_argument("lowest_mo_ucsf",
                        help="lowest active MO for pair excitations", type=int)
    parser.add_argument("highest_mo_ucsf",
                        help="highest active MO for pair excitations", type=int)
    parser.add_argument("--mp2_ampld_thrsh", help="Threshold for removing pair exc", type=float,
                        default=0.)
    parser.add_argument("--nparal", help="number of parallel processes. "
                                         "Only relevant if --no_pyscf is used", default=2)
    parser.add_argument("--shot_count", help="Number of measurements",
                        type=int, default=1000)
    parser.add_argument("--max_seniority", help="Maximum seniority of CSFs",
                        type=int, default=4)
    parser.add_argument("--seed", help="RNG seed",
                        type=int, default=None)
    parser.add_argument("--no_pairs", help="Don't build UCSFs and sample from CSFs instead",
                        action="store_true")
    parser.add_argument("--no_pyscf", help="Use diagonalization written without pyscf",
                        action="store_true")
    args = parser.parse_args()

    filnam_pyscf_phys_spatial = args.input # path to the input file
    lowest_mo_csf = args.lowest_mo_csf # lowest active MO
    highest_mo_csf = args.highest_mo_csf # highest active MO
    # threshold to remove small amps, use 0.00
    mp2_ampld_thrsh = args.mp2_ampld_thrsh
    # number of parallel processes to use, use 2
    nparal = args.nparal
    # if args.lowest_mo_ucsf is None:
    #     lowest_mo_ucsf = 0
    # else:
    lowest_mo_ucsf = args.lowest_mo_ucsf

    # for RHF
    # pickle.dump([E_nuc_repulsion,h1e_rhf_cmo,g_rhf_cmo,orbene_rhf,n_elec],f)

    # with open(filnam_pyscf_phys_spatial, 'rb') as f:
    #     Enuc, obt_spatial, tbt_spatial, orbene, nelec, nactmo, nactel = pickle.load(f)

    # with open(filnam_pyscf_phys_spatial, 'rb') as f:
    #     Enuc, obt_spatial, tbt_spatial, orbene, nelec = pickle.load(f)
        # nactmo
    fcidump_data = pyscf.tools.fcidump.read(args.input)
    Enuc, obt_spatial, tbt_spatial, orbene, nelec = fcidump_to_utilcsf(fcidump_data)

    # if args.highest_mo_ucsf is None:
    #     highest_mo_ucsf = obt_spatial.shape[0]
    # else:
    highest_mo_ucsf = args.highest_mo_ucsf

    obt = obt_phys_spatial_to_spin(obt_spatial)
    tbt = tbt_phys_spatial_to_spin(tbt_spatial)



    all_sampled_sds = []
    rng = np.random.default_rng(args.seed)

    if args.no_pairs:
        list_CSF, list_SOMO_DMO = CSFs(obt_spatial.shape[0], nelec,
                                       lowest_mo_csf, highest_mo_csf, args.max_seniority,
                                       l_pair_ex=True)

        # unique_somo_sets = set()
        # filtered_CSFs = []
        # filtered_SOMO_DMO = []
        # for i, somo_dmo in enumerate(list_SOMO_DMO):
        #     if somo_dmo[0] not in unique_somo_sets:
        #         unique_somo_sets.add(somo_dmo[0])
        #         filtered_CSFs.append(list_CSF[i])
        #         filtered_SOMO_DMO.append(somo_dmo)
        unique_somo_dmo_sets = set()
        filtered_CSFs = []
        filtered_SOMO_DMO = []
        for i, somo_dmo in enumerate(list_SOMO_DMO):
            if (somo_dmo[0], somo_dmo[1]) not in unique_somo_dmo_sets:
                unique_somo_dmo_sets.add((somo_dmo[0], somo_dmo[1]))
                filtered_CSFs.append(list_CSF[i])
                filtered_SOMO_DMO.append(somo_dmo)

        if args.shot_count / len(filtered_CSFs) < 1:
            raise ValueError("Fewer shots than CSFs to sample from")
        for csf in filtered_CSFs:
            sampled_sds = sample_from_csf(csf, n_shots=args.shot_count // len(filtered_CSFs),
                                          method="honest", rng=rng)
            # print(len(sampled_sds))
            all_sampled_sds += sampled_sds
    else:

        list_CSF, list_SOMO_DMO = CSFs(obt_spatial.shape[0], nelec,
                                       lowest_mo_csf, highest_mo_csf, args.max_seniority)

        unique_somo_dmo_sets = set()
        filtered_CSFs = []
        filtered_SOMO_DMO = []
        for i, somo_dmo in enumerate(list_SOMO_DMO):
            if (somo_dmo[0], somo_dmo[1]) not in unique_somo_dmo_sets:
                unique_somo_dmo_sets.add((somo_dmo[0], somo_dmo[1]))
                filtered_CSFs.append(list_CSF[i])
                filtered_SOMO_DMO.append(somo_dmo)

        excluded_mo = list(range(lowest_mo_ucsf)) + list(range(highest_mo_ucsf + 1, obt_spatial.shape[0]))

        ucsfs = UCSFs(filtered_CSFs, filtered_SOMO_DMO, lowest_mo_csf,
                      highest_mo_csf, Enuc, obt, tbt, orbene,
                      mp2_ampld_thrsh, nparal, excluded_mo)

        # csf_to_sample_from = ucsfs[-1]
        # print("Unique samples per UCSF")
        print("Qty of UCSFs", len(ucsfs))
        if args.shot_count / len(ucsfs) < 1:
            raise ValueError("Fewer shots than UCSFs")
        for ucsf in ucsfs:
            sampled_sds = sample_from_csf(ucsf, n_shots=args.shot_count // len(ucsfs),
                                          method="honest", rng=rng)
            # print(len(sampled_sds))
            all_sampled_sds += sampled_sds


    unique_sd_indices = set()
    unique_sds = []
    seniorities = []
    print("unique SDs")
    for i, sd in enumerate(all_sampled_sds):
        if sd[1][0] not in unique_sd_indices:
            unique_sds.append(sd)
            unique_sd_indices.add(sd[1][0])
            # if len(unique_sds) <= 20:
            #     pretty_print_SD(sd[0][0])
            seniorities.append(seniority(sd[0][0]))

    seniorities = np.array(seniorities, dtype="int")
    print("Ω = 0", len(np.where(seniorities == 0)[0]))
    print("Ω = 2", len(np.where(seniorities == 2)[0]))
    print("Ω = 4", len(np.where(seniorities == 4)[0]))
    print("Ω = 6", len(np.where(seniorities == 6)[0]))

    print("Total", len(unique_sds))

    if args.no_pyscf:
        if nparal > 1:
            hmat = construct_Hmat_CSFs_paral_triu(unique_sds, Enuc,
                                                  obt, tbt, nparal)
        else:
            hmat = construct_Hmat_CSFs(unique_sds, Enuc, obt, tbt)

        # print(np.diag(hmat))
        print(hmat.shape)
        print(np.min(np.linalg.eigvalsh(hmat)))
    else:
        # warnings.warn("Currently my FCIDUMP doesn't have to match Toby's data, so the result is unreliable.")
        # fcidump_data = pyscf.tools.fcidump.read(args.input_fcidump)
        myci = pyscf.fci.selected_ci.SelectedCI()
        ci_strs = set()
        binary_mask = np.array([2**i for i in range(obt_spatial.shape[0])], dtype=int)
        for sd in unique_sds:
            actual_sd = sd[0][0]
            spin_alpha = actual_sd[::2]
            spin_beta = actual_sd[1::2]
            ci_str_a = binary_mask @ spin_alpha
            ci_str_b = binary_mask @ spin_beta
            ci_strs.add(int(ci_str_a))
            ci_strs.add(int(ci_str_b))
        ci_strs = np.sort(np.array(list(ci_strs), dtype=int))
        # print(ci_strs)

        eri = pyscf.ao2mo.restore(1, fcidump_data["H2"], obt_spatial.shape[0])
        w = pyscf.fci.selected_ci.kernel_fixed_space(myci, fcidump_data["H1"],
                                                     eri,
                                                     obt_spatial.shape[0], nelec,
                                                     (ci_strs, ci_strs),
                                                     ecore=fcidump_data["ECORE"])
        print(w[0])

