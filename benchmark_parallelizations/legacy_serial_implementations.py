"""Superseded/serial implementations kept as baselines for the benchmark scripts
in this folder (benchmark_select_ia_pairs.py, bench_reallocation.py, etc.).

Each of these has a faster replacement that lives in the live pipeline
(utilcsf.py / select_ia_pairs_parallel.py):

    prepare_mp2_amplitudes                    -> utilcsf.prepare_mp2_amplitudes_actmo
    remove_mp2_amplitudes_old                 -> utilcsf.remove_mp2_amplitudes
    select_ia_pairs_for_CSF_E0_with_sym_CSF   -> select_ia_pairs_parallel.select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel

They were extracted verbatim from utilcsf.py (where they had become dead code,
in the third case shadowed by a bottom-of-file reassignment to the parallel
version) so that serial-vs-parallel benchmarks have a real baseline to compare
against.
"""
import sys

import numpy as np

from utilcsf import (
    construct_Hmat_CSFs,
    construct_Hmat_CSFs_paral_triu,
    get_ground_state,
    prepare_UCSF_for_one_CSF,
    combine_two_list_ex_spaces,
    make_list_genmat_for_sym_CSF,
    Helm_between_CSFs,
)


def prepare_mp2_amplitudes(homo,orbene,tbt,debug=False):
    """
    Prepare mp2 amplitudes, correlation energies, etc. The read in tbt is for spin orbitals
    and tbt[p,q,r,s]p^+ q^+ r s gives the 2-el term in Hamiltonian. I.e., spin orbitals in
    1st and 4th indices are for one electron, and those in 2nd and 3rd are for the other electron.
    """

    ia_pair_list = []
    mp2_ampld_list = []
    mp2_Ecorr_list = []
    lumo = homo+1
    nmo = len(orbene)

    for i in range(homo+1):
        for a in range(lumo,nmo):
            denominator = orbene[i] - orbene[a]
            numerator = tbt[2*a,2*a,2*i,2*i]
            Ecorr_1pair = (2.0*numerator)**2/(2.0*denominator) #The 2.0 multiplication is to compensate the 1/2 scaling for the 2-el integral.
            if debug:
                print(i,a,orbene[i],orbene[a],denominator,numerator,numerator/denominator,Ecorr_1pair)
            ia_pair_list.append([i,a])
            mp2_ampld_list.append(numerator/denominator)
            mp2_Ecorr_list.append(Ecorr_1pair)

    return mp2_ampld_list,mp2_Ecorr_list,ia_pair_list


def remove_mp2_amplitudes_old(sorted_ampld_list,sorted_ia_pair_list,sorted_Ecorr_list,small_thrsh,list_act_orb=[]):
    """
    Remove the mp2 excitations whose amplitudes are smaller than the small_thrsh. The read-in
    list of amplitudes must have been sorted
    """

    n_ampld = len(sorted_ampld_list)
    list_removed_pair = []
    for i in range(n_ampld-1,-1,-1):
        [i_orb, a_orb] = sorted_ia_pair_list[i]
        if i_orb in list_act_orb and a_orb in list_act_orb: continue
        if abs(sorted_ampld_list[i]) < small_thrsh:
            list_removed_pair.append(sorted_ia_pair_list[i])
            sorted_ampld_list.pop()
            sorted_ia_pair_list.pop()
            sorted_Ecorr_list.pop()

    print(f'\nRemoved MP2 ia pairs:')
    print(list_removed_pair)


def select_ia_pairs_for_CSF_E0_with_sym_CSF(list_CSF,list_SOMO_DMO,grouped_ia_pairs,Enuc,obt,tbt,l_include_ia_in_CAS,actmo_start,actmo_end,l_axial_sym=False,list_sym_sign=[],Ethrsh=1.0e-3,list_mo_exclud=[],nparal=1,debug=False):
    """
    Select ia pairs for each CSF for their individual lowerings of the E0 of the CSF space. The CSFs may be paired
    with their symmetry partners
    """

    if debug: print('\nIn select_ia_pairs_for_CSF_E0_with_sym_CSF')
   #print(f'grouped_ia_pairs in select_ia_pairs_for_CSF_E0_with_sym_CSF: {grouped_ia_pairs}')

    if nparal > 1:
        Hmat_CSF = construct_Hmat_CSFs_paral_triu(list_CSF,Enuc,obt,tbt,nparal)
    else:
        Hmat_CSF = construct_Hmat_CSFs(list_CSF,Enuc,obt,tbt)
    E0_CSF, psi_GS_CSF = get_ground_state(Hmat_CSF)
    if debug: print(f'E0 of original CSF space: {E0_CSF}')
    nCSF = len(list_CSF)
    list_list_genmat = []
    list_list_ia_pair = []
    list_list_ex_space = []
    list_sym_CSF_vec = []
    n_sym_CSF = 0
    for iCSF in range(nCSF):
        if iCSF > 0 and l_axial_sym and abs(list_sym_sign[iCSF-1]) == 1: continue #This CSF has been considered as sym partner
        list_ia_one_CSF = []
        list_improve = []
        n_sym_CSF += 1
        if l_axial_sym and list_sym_sign[iCSF] != 0:
            # print(f'\nSelecting ia pairs for degenerate CSF{iCSF} and CSF{iCSF+1}')
            CSF1 = list_CSF[iCSF]
            CSF2 = list_CSF[iCSF+1]
            for ia_pair in grouped_ia_pairs:
                l_ia_exclud = False
                for pair in ia_pair:
                    if pair[0] in list_mo_exclud or pair[1] in list_mo_exclud: l_ia_exclud = True
                if l_ia_exclud:
                    print(f'{ia_pair} contains mo in list_mo_exclud: {list_mo_exclud}. Next.')
                    continue


                UCSF1, Uvec1, list_pair_ex_space1, Umat1, _ = \
                  prepare_UCSF_for_one_CSF(CSF1,[ia_pair],[0.0],False)
                UCSF2, Uvec2, list_pair_ex_space2, Umat2, _ = \
                  prepare_UCSF_for_one_CSF(CSF2,[ia_pair],[0.0],False)
                if len(list_pair_ex_space1) != len(list_pair_ex_space2):
                    print(f'Strange, the two list_ex_spaces of sym pairs do not have the same dimension')
                    print(len(list_pair_ex_space1),len(list_pair_ex_space2),ia_pair)
                    print('Bombing out!')
                    sys.exit()
                list_pair_ex_combine, list_corspnd, _ = combine_two_list_ex_spaces(list_pair_ex_space1,list_pair_ex_space2,list_sym_sign[iCSF],False)
               #if len(list_pair_ex_combine) != 2*len(list_pair_ex_space1):
               #    print(f'ia_pair: {ia_pair}')
               #    print('list_pair_ex_space1:')
               #    print(list_pair_ex_space1)
               #    print('list_pair_ex_space2:')
               #    print(list_pair_ex_space2)
               #    print('list_pair_ex_combine:')
               #    print(list_pair_ex_combine)
               #    print(f'list_corspnd: {list_corspnd}')
               #    input("Press Enter to continue...")
               #   #sys.exit()
                if len(list_pair_ex_space1) == 1:
                    # print(f'{ia_pair} does not create any excited CSFs. Now jummping to the next pair.')
                    continue #No ex CSFs. Jump to next ia_pair
                list_extra_CSF = list_pair_ex_space1[1:] + list_pair_ex_combine[len(list_pair_ex_space1)+1:]
                if len(list_extra_CSF) == 0:
                    print(f'No extra CSFs in excitation. It should not have got here. Bombing out!')
                    sys.exit()
                ndim_with_extra_CSF = nCSF + len(list_extra_CSF)
                Hmat_CSF_extra = np.zeros([ndim_with_extra_CSF,ndim_with_extra_CSF])
                Hmat_CSF_extra[0:nCSF,0:nCSF] = Hmat_CSF
                if nparal > 1:
                    Hmat_extra = construct_Hmat_CSFs_paral_triu(list_extra_CSF,Enuc,obt,tbt,nparal)
                else:
                    Hmat_extra = construct_Hmat_CSFs(list_extra_CSF,Enuc,obt,tbt)
                Hmat_CSF_extra[nCSF:,nCSF:] = Hmat_extra
                for iextra,CSFextra in enumerate(list_extra_CSF):
                    for jCSF, CSForig in enumerate(list_CSF):
                        Helm = Helm_between_CSFs(Enuc,obt,tbt,CSForig,CSFextra)
                        Hmat_CSF_extra[nCSF+iextra,jCSF] = Helm
                        Hmat_CSF_extra[jCSF,nCSF+iextra] = Helm
                E0_extra, _ = get_ground_state(Hmat_CSF_extra)
                improve = E0_extra - E0_CSF
                if improve > 1.0e-8:
                    print(f'Strange! E0 is larger with the extra CSFs by {improve}. Bombing out!')
                    sys.exit()
                l_ia_in_AS = True
                for pair in ia_pair:
                    if pair[0] < actmo_start or pair[1] > actmo_end: l_ia_in_AS = False
                if abs(improve) > Ethrsh or (l_include_ia_in_CAS and l_ia_in_AS):
                    list_improve.append(improve)
                    list_ia_one_CSF.append(ia_pair)
                    # if l_include_ia_in_CAS and l_ia_in_AS:
                    #     print(f'{ia_pair} included because being in active space')
        else:
            # print(f'\nSelecting ia pairs for CSF{iCSF}')
            CSF = list_CSF[iCSF]
            for ia_pair in grouped_ia_pairs:
                l_ia_in_AS = True
                l_ia_exclud = False
                for pair in ia_pair:
                    if pair[0] < actmo_start or pair[1] > actmo_end: l_ia_in_AS = False
                    if pair[0] in list_mo_exclud or pair[1] in list_mo_exclud: l_ia_exclud = True
                if l_ia_exclud:
                #     print(f'{ia_pair} contain mo in list_mo_exclud: {list_mo_exclud}. Next.')
                    continue

                UCSF, Uvec, list_pair_ex_space, Umat, _ = \
                  prepare_UCSF_for_one_CSF(CSF,[ia_pair],[0.0],False)
                if len(list_pair_ex_space) == 1:
                    # print(f'{ia_pair} does not create any excited CSFs. Now jummping to the next pair.')
                    continue #No ex CSFs. Jump to next ia_pair
                list_extra_CSF = list_pair_ex_space[1:]
                ndim_with_extra_CSF = nCSF + len(list_extra_CSF)
                Hmat_CSF_extra = np.zeros([ndim_with_extra_CSF,ndim_with_extra_CSF])
                Hmat_CSF_extra[0:nCSF,0:nCSF] = Hmat_CSF
                if nparal > 1:
                    Hmat_extra = construct_Hmat_CSFs_paral_triu(list_extra_CSF,Enuc,obt,tbt,nparal)
                else:
                    Hmat_extra = construct_Hmat_CSFs(list_extra_CSF,Enuc,obt,tbt)
                Hmat_CSF_extra[nCSF:,nCSF:] = Hmat_extra
                for iextra,CSFextra in enumerate(list_extra_CSF):
                    for jCSF, CSForig in enumerate(list_CSF):
                        Helm = Helm_between_CSFs(Enuc,obt,tbt,CSForig,CSFextra)
                        Hmat_CSF_extra[nCSF+iextra,jCSF] = Helm
                        Hmat_CSF_extra[jCSF,nCSF+iextra] = Helm
                E0_extra, _ = get_ground_state(Hmat_CSF_extra)
                improve = E0_extra - E0_CSF
                if improve > 1.0e-8:
                    print(f'Strange! E0 is larger with the extra CSFs by {improve}. Bombing out!')
                    sys.exit()
                if abs(improve) > Ethrsh or (l_include_ia_in_CAS and l_ia_in_AS):
                    list_improve.append(improve)
                    list_ia_one_CSF.append(ia_pair)
                    # if l_include_ia_in_CAS and l_ia_in_AS:
                    #     print(f'{ia_pair} included because being in active space')


        if len(list_ia_one_CSF) != 0:
            sorted_list_improve, sorted_list_ia_one_CSF = zip(*sorted(zip(list_improve,list_ia_one_CSF)))
            sorted_list_ia_one_CSF = list(sorted_list_ia_one_CSF)
            # print('ia_pairs included:')
            # for ii, ia_pairs in enumerate(sorted_list_ia_one_CSF):
            #     print(ia_pairs ,sorted_list_improve[ii])
        else:
            sorted_list_ia_one_CSF = []

        list_zero_theta = [0.0] * len(sorted_list_ia_one_CSF)
        if l_axial_sym and list_sym_sign[iCSF] != 0:
            print(f'Making list_genmat for degenerate CSF{iCSF} and CSF{iCSF+1}')
            CSF1 = list_CSF[iCSF]
            CSF2 = list_CSF[iCSF+1]
            SOMO_DMO1 = list_SOMO_DMO[iCSF]
            SOMO_DMO2 = list_SOMO_DMO[iCSF+1]
            list_regroupped_ia, list_genmat, list_pair_ex_combine, sym_CSF_vec = make_list_genmat_for_sym_CSF(CSF1,CSF2,SOMO_DMO1,SOMO_DMO2,list_sym_sign[iCSF],sorted_list_ia_one_CSF,list_zero_theta,False)
           #sys.exit()
           #UCSF1, Uvec1, list_pair_ex_space1, Umat1, list_genmat1 = \
           #  prepare_UCSF_for_one_CSF(CSF1,sorted_list_ia_one_CSF,list_zero_theta,False)
           #UCSF2, Uvec2, list_pair_ex_space2, Umat2, list_genmat2 = \
           #  prepare_UCSF_for_one_CSF(CSF2,sorted_list_ia_one_CSF,list_zero_theta,False)
           #if len(list_pair_ex_space1) != len(list_pair_ex_space2):
           #    print(f'Strange, the two list_ex_spaces of sym pairs do not have the same dimension')
           #    print(len(list_pair_ex_space1),len(list_pair_ex_space2),ia_pair)
           #    print('Bombing out!')
           #    sys.exit()
           #list_pair_ex_combine, list_corspnd, sym_CSF_vec = combine_two_list_ex_spaces(list_pair_ex_space1,list_pair_ex_space2,list_sym_sign[iCSF],False)
           #list_genmat = combine_list_genmat(list_genmat1,list_genmat2,list_corspnd)
           #check_combined_list_genmat(CSF1,CSF2,list_sym_sign[iCSF],list_pair_ex_combine,list_genmat,sym_CSF_vec,sorted_list_ia_one_CSF)
            list_list_ex_space.append(list_pair_ex_combine)
            list_list_ia_pair.append(list_regroupped_ia)
        else:
            # print(f'Making list_genmat for CSF{iCSF}')
            CSF = list_CSF[iCSF]
           #If [[6,8],[5,7]] in list_ia_one_CSF, [[6,7],[5,8]] shall also be included
           #suppl_list_ia_one_CSF = supplement_pipi_pair_ex(sorted_list_ia_one_CSF,grouped_ia_pairs,False)
           #sorted_list_ia_one_CSF = copy.deepcopy(suppl_list_ia_one_CSF)
            UCSF, Uvec, list_pair_ex_space, Umat, list_genmat = \
              prepare_UCSF_for_one_CSF(CSF,sorted_list_ia_one_CSF,list_zero_theta,False)
            list_list_ex_space.append(list_pair_ex_space)
            list_list_ia_pair.append(sorted_list_ia_one_CSF)
            sym_CSF_vec = np.zeros(len(list_pair_ex_space))
            sym_CSF_vec[0] = 1.0

        list_list_genmat.append(list_genmat)
        list_sym_CSF_vec.append(sym_CSF_vec)
       #print('list_genmat:')
       #for genmat in list_genmat:
       #    print(genmat)
       #  print(f'Updated length: {len(list_list_genmat)}')

    assert len(list_list_ex_space) == len(list_list_ia_pair)
    assert len(list_list_ia_pair) == len(list_list_genmat)
    assert len(list_list_genmat) == len(list_sym_CSF_vec)
    print(f'Number of sym-adapted CSF basis: {len(list_list_ex_space)}')


    return list_list_ex_space, list_list_ia_pair, list_list_genmat, list_sym_CSF_vec
