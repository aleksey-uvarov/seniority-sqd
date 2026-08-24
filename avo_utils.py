"""AVO (adaptively-variationally-optimized UCSF) construction and greedy
per-CSF pair-excitation-angle optimization.

Extracted from util_CSF_and_UCSF_2.py: these functions have no equivalent in
utilcsf.py (or, for prepare_UCSF_generic/prepare_UCSF_for_one_CSF/LC_CSFs,
a same-named but functionally different "fast"/no-dedup counterpart that the
default non-AVO pipeline depends on instead) and are load-bearing for
main.py's --avo path via select_ia_pairs_avo_parallel.py.
"""
import numpy as np
import scipy, time, sys, copy
from openfermion import FermionOperator, hermitian_conjugated, normal_ordered
from utils_ferm import get_on_idx, op_action_tz_remove_0coef, op_action_tz_CSF
from itertools import combinations
from scipy.sparse import csr_matrix, lil_matrix
from scipy.optimize import minimize
from joblib import Parallel, delayed

from utilcsf import (
    Helm_between_CSFs, Helm_between_LCSDs, Helm_between_SDs, dmo_in_SD,
    elm_from_list_rdm1, elm_from_list_rdm2, energy_SD, get_Tiiaa_00,
    get_kappa_ijab, get_kappa_ijab_spaspn, ia_to_2i_ib_to_2iplus1,
    make_UCSF_state, make_and_apply_U_matrix, overlap_CSFs, overlap_LCSD,
    print_matrix, remove_zero_rdm_elements,
)


def get_sqrt_half_Tiiaa_00_plus_Tiibb_00(i_spatial,a_spatial,b_spatial):
    """
    Read in spatial orbitals i, a and b and return
    1/sqrt(2) * (Tiiaa + Tiibb)
    """

    ia = str(i_spatial)+'a'
    aa = str(a_spatial)+'a'
    ib = str(i_spatial)+'b' 
    ab = str(a_spatial)+'b'
    ba = str(b_spatial)+'a'
    bb = str(b_spatial)+'b'

    Tiiaa_00 = get_kappa_ijab_spaspn(ia,ib,aa,ab)
    Tiibb_00 = get_kappa_ijab_spaspn(ia,ib,ba,bb)

    res = np.sqrt(0.5)*(Tiiaa_00 + Tiibb_00)
    res = normal_ordered(res)
    res.compress()
    return res


def make_iapair_genmat_new(list_groupped_iapair,list_basis,nparal=1,debug=False):
    """
    Create the generator matrices for Tiiaa_00 operators
    for a multi-electronic basis set
    """

    # print('\nIn make_iapair_genmat_new')
    #print(f'Memory of list_basis: {float(sys.getsizeof(list_basis))/float(1024**3)} GB')
    list_genmat = []
    n_basis = len(list_basis)
    # print(f'n_basis = {n_basis}')
    for grouped_pair in list_groupped_iapair:
        tic = time.perf_counter()
       #print(iampld,list_iapair[iampld])
       #ex_op = FermionOperator()
        if len(grouped_pair) == 1:
            [i,a] = grouped_pair[0]
            Tiiaa_00 = get_Tiiaa_00(i,a)
            Top = Tiiaa_00
        elif len(grouped_pair) == 2:
            if not bool(set(grouped_pair[0]) & set(grouped_pair[1])): #[[5,7],[6,8]]-type group
                [[i,a],[j,b]] = grouped_pair
                Top = get_Tiiaa_00(i,a) + get_Tiiaa_00(j,b)
            else:
                [ia_pair,ib_pair] = grouped_pair
                if ia_pair[0] == ib_pair[0] and ia_pair[1] != ib_pair[1]:
                    orb_nondegen = ia_pair[0]
                    orb_degen1 = ia_pair[1]
                    orb_degen2 = ib_pair[1]
                    l_change_sign = False
                elif ia_pair[0] != ib_pair[0] and ia_pair[1] == ib_pair[1]:
                    orb_nondegen = ia_pair[1]
                    orb_degen1 = ia_pair[0]
                    orb_degen2 = ib_pair[0]
                    l_change_sign = True
                else:
                    print(f'The not [[i,a],[i,b]] or [[i,a],[j,a]] pairs detected: {ia_pair,ib_pair}')
                    sys.exit()
    
                Top = get_sqrt_half_Tiiaa_00_plus_Tiibb_00(orb_nondegen,orb_degen1,orb_degen2)
                if l_change_sign: Top = -Top
                

        # print(f'The genmat will take memory {n_basis*n_basis*8.0/1024/1024/1024} GB')
        if debug:
            print('\nConstructing generator_matrix for debugging')
            generator_matrix = np.zeros([n_basis,n_basis])
           #Replaced the serial code below by the parallel code. This serial code 
           #is for debugging comparison only.
            for ibasis,basis_bra in enumerate(list_basis):
                for jbasis in range(ibasis+1,n_basis):
                    basis_ket = list_basis[jbasis]
                    Tket = op_action_tz_CSF(Top,basis_ket)
                    Selm = overlap_CSFs(basis_bra,Tket)
                    generator_matrix[ibasis,jbasis] =  Selm
                    generator_matrix[jbasis,ibasis] = -Selm
        tic_1 = time.perf_counter()
        i_upper = np.triu_indices(n_basis)
        toc_1 = time.perf_counter()
        # print(f'Time to prepare i_upper: {toc_1-tic_1}')
        # print(f'Memory of i_upper: {float(sys.getsizeof(i_upper))/float(1024**3)} GB')
        # print(f'Dimension of i_upper: {len(i_upper[0]),len(i_upper[1])}')
        tic_1= toc_1
       #i_upper_list = []
       #for i in range(len(i_upper[0])):
       #    i_upper_list.append([i_upper[0][i],i_upper[1][i]])
       #toc_1 = time.perf_counter()
       #print(f'Time to prepare i_upper_list: {toc_1-tic_1}')
       #print(f'Memory of i_upper_list: {float(sys.getsizeof(i_upper_list))/float(1024**3)} GB')
       #tic_1= toc_1

        n_all_pairs = len(i_upper[0])
        index_chunks = even_distrib_ncomp_to_nparal(n_all_pairs,nparal,l_only_end_points=True)
        nchunk = len(index_chunks)
        list_i_upper_chunk = []
        list_list_basis = []
        n_sum_dim = 0
        for ichunk in range(nchunk):
            [istart, iend] = index_chunks[ichunk]
            i_upper_chunk = (i_upper[0][istart:iend+1],i_upper[1][istart:iend+1])
            n_sum_dim += len(i_upper_chunk[0])
            list_i_upper_chunk.append(i_upper_chunk)
            list_list_basis.append(list_basis)

       #Check dimension consistence
        assert len(i_upper[0]) == n_sum_dim

       #chunks = []
       #for ii in range(nchunk): 
       #    list_list_basis.append(list_basis)
       #    chunks.append(i_upper_list[index_chunks[ii][0]:index_chunks[ii][-1]+1])
       #    print(f'ii {ii}, Memory of list_list_basis: {float(sys.getsizeof(list_list_basis))/float(1024**3)} GB')

       #toc_1 = time.perf_counter()
       #print(f'Time to prepare chunks: {toc_1-tic_1}')
       #tic_1= toc_1


        def genmat_for_one_list_pairs_braket(i_upper_chunk,list_basis):
            list_output = []
            genmat = lil_matrix((len(list_basis),len(list_basis)))
            for iibra,ibra in enumerate(i_upper_chunk[0]):
                iket = i_upper_chunk[1][iibra]
                basis_bra, basis_ket = list_basis[ibra], list_basis[iket]
               #Jump to next if the bra and ket differ by more than two pairs of dmos
                set_dmo_bra = set(dmo_in_SD(basis_bra[0][0]))
                set_dmo_ket = set(dmo_in_SD(basis_ket[0][0]))
                set_dmo_diff = set_dmo_bra^set_dmo_ket
                if len(set_dmo_diff) > 4:
                    list_output.append(0.0)
                    continue
                Tket = op_action_tz_CSF(Top,basis_ket)
                Selm = overlap_CSFs(basis_bra,Tket)
                list_output.append(Selm)
                genmat[ibra,iket] =  Selm
                genmat[iket,ibra] = -Selm

            genmat = csr_matrix(genmat)
            return genmat
            
        toc = time.perf_counter()
        # print(f'Time consumed before reaching parallel: {toc - tic}')
        tic = toc
       #list_list_outcome = Parallel(n_jobs=nchunk)(delayed(genmat_for_one_list_pairs_braket)(chunks[ii],list_list_basis[ii]) for ii in range(nchunk))
        list_chunk_genmat = Parallel(n_jobs=nchunk)(delayed(genmat_for_one_list_pairs_braket)(list_i_upper_chunk[ii],list_list_basis[ii]) for ii in range(nchunk))
        toc = time.perf_counter()
        #print(f'Time consumed by parallel: {toc - tic}')
        tic = toc
       #list_list_outcome = Parallel(n_jobs=nchunk)(delayed(genmat_for_one_list_pairs_braket)(chunks[ii],list_basis) for ii in range(nchunk))
       #genmat_paral = np.zeros([n_basis,n_basis])
        genmat_sparse = csr_matrix((n_basis,n_basis))
       #print(f'genmat_paral array size: {n_basis*n_basis}, takes memory: {genmat_paral.size*genmat_paral.itemsize} bytes')
       #for ichunk, chunk in enumerate(chunks):
       #    print(f'Handling chunk {ichunk}')
       #    list_outcome = list_list_outcome[ichunk]
       #    for ii, ind_braket in enumerate(chunk):
       #        genmat_paral[ind_braket[0],ind_braket[1]] = list_outcome[ii]
       #        genmat_sparse[ind_braket[0],ind_braket[1]] =  list_outcome[ii]
       #        genmat_sparse[ind_braket[1],ind_braket[0]] = -list_outcome[ii]
        for genmat in list_chunk_genmat: genmat_sparse += genmat

        memory_usage_bytes = (
            genmat_sparse.data.nbytes +
            genmat_sparse.indices.nbytes +
            genmat_sparse.indptr.nbytes
        )
       #print(f'Memory taken by genmat_sparse: {memory_usage_bytes / (1024**3)} MB')
       #i_lower = np.tril_indices(n_basis,-1)
       #genmat_paral[i_lower] = -genmat_paral.T[i_lower]
       #toc = time.perf_counter()
       #print(f'Time consumed by making genmat_paral: {toc - tic}')
       #tic = toc
       #if debug: assert np.isclose(np.linalg.norm(genmat_paral - generator_matrix),0.0)
        if debug: assert np.isclose(scipy.sparse.linalg.norm(genmat_sparse - csr_matrix(generator_matrix)),0.0)

       #print(f'\ngenmat {iampld}:')
       #print_matrix(generator_matrix)
       #norm_genmat = np.linalg.norm(generator_matrix)
       #print(f'norm of genmat {iampld}: {norm_genmat}')

       #list_genmat.append(generator_matrix)
        list_genmat.append(genmat_sparse)

    return list_genmat


def make_pair_ex_space_manual(refCSF,grouped_mp2_ia_pair,list_orb_exclude = [],nparal=1,debug=False):

    if debug: print('\nIn make_pair_ex_space_manual')

    [list_ref_SD, list_ref_idx, ref_coef] = refCSF

    n_spatialmo = len(list_ref_SD[0]) // 2
    on_spatialmo = list_ref_SD[0][0:2*n_spatialmo:2] + list_ref_SD[0][1:2*n_spatialmo:2]
    if debug: print(on_spatialmo)
    for on in list_ref_SD:
        if not np.allclose(on_spatialmo, on[0:2*n_spatialmo:2] + on[1:2*n_spatialmo:2]):
            print(f'Inconsistent occupancies of spatial orbitals in a state')
            print(on_spatialmo)
            print(on[0:2*n_spatialmo:2] + on[1:2*n_spatialmo:2])
            print('bombing out')
            sys.exit()

    list_somo = list(np.where(on_spatialmo == 1.0)[0])
    list_ref_dmo = list(np.where(on_spatialmo == 2.0)[0])
    list_ref_vmo = list(np.where(on_spatialmo == 0.0)[0])
    if debug: 
        print(f'SOMO whose occupancies remain in excitations: {list_somo}')
        print(f'DMO in reference that will be excited from: {list_ref_dmo}')
        print(f'VMO in reference that will be excited from: {list_ref_vmo}')

    refCSF_1SD = [list_ref_SD[0:1],list_ref_idx[0:1],np.array([1.0])]
    if debug:
        print(f'ref of 1SD:')
        print(refCSF_1SD)

    list_theta = []
    import random
    for grouped_pair in grouped_mp2_ia_pair:
        list_theta.append(random.uniform(0.1,0.2))

    UCSF = prepare_UCSF_one_CSF_manual(refCSF_1SD,grouped_mp2_ia_pair,list_theta,nparal)

    if debug:
        print(f'UCSF that contains all possible pair excitations:')
        print(UCSF)

    tic = time.perf_counter()
    list_all_ex = []
    for iexSD, exSD in enumerate(UCSF[0][1:]):
        on_spatialmo_exSD = exSD[0:2*n_spatialmo:2] + exSD[1:2*n_spatialmo:2]
        list_dmo = list(np.where(on_spatialmo_exSD == 2.0)[0])
        list_vmo = list(np.where(on_spatialmo_exSD == 0.0)[0])
        if debug:
            print(f'exSD {iexSD}, list_dmo: {list_dmo}, list_vmo: {list_vmo}')

        set_hole_orb = list(set(list_ref_dmo) & set(list_vmo))
        set_part_orb = list(set(list_ref_vmo) & set(list_dmo))
        assert len(set_hole_orb) == len(set_part_orb)
        if len(set_hole_orb) == 0:
            print(f'The reference SD is not the 0th one. Bombing out!')
            sys.exit()
       #if debug:
       #    print(f'exSD {iexSD}, hole_orb: {set_hole_orb}, part_orb: {set_part_orb}')

        list_pair_ex = []
        for ii, hole in enumerate(set_hole_orb):
            list_pair_ex.append([hole,set_part_orb[ii]])
        if debug: print(f'list_pair_ex: {list_pair_ex}')
        list_all_ex.append(list_pair_ex)

    if debug:
        print(f'All pair excitations:')
        for item in list_all_ex:
            print(item)

    toc = time.perf_counter()
    # print(f'Time to prepare list_all_ex: {toc - tic}')
    tic = toc

    max_nex = 0
    for item in list_all_ex:
        if len(item) > max_nex: max_nex = len(item)

    if debug: print(f'Maximum pair excitaiton level: {max_nex}')

    list_collected_ex = []
    for nex in range(1,max_nex+1):
        list_ex_one_ex_level = []
        for item in list_all_ex:
            if len(item) == nex: list_ex_one_ex_level.append(item)
       #print(f'list_ex_one_ex_level for nex {nex}: {list_ex_one_ex_level}')

        list_collected_ex.append(list_ex_one_ex_level)

    ndim_pair_ex = 0
    for nex in range(1,max_nex+1):
        if debug: 
            print(f'Combinations of {nex} dmo to {nex} vmo mp2 excitations:')
            print(list_collected_ex[nex-1])
        ndim_pair_ex += len(list_collected_ex[nex-1])

    if debug: print(f'\nTotal # of multiple pair excitations: {ndim_pair_ex}')
    toc = time.perf_counter()
    # print(f'Time to prepare list_collected_ex: {toc - tic}')
    tic = toc

    list_ex_space = [refCSF]
    for nex in range(1,max_nex+1):
        list_one_ex_level = list_collected_ex[nex-1]
        for pair_comb in list_one_ex_level:
            l_skip = False
            if debug: print(f'pair_comb: {pair_comb}')
            list_ex_SD = copy.deepcopy(list_ref_SD)
            list_ex_coef = copy.deepcopy(ref_coef)
            for pair in pair_comb:
                dmo, vmo = pair[0],pair[1]
                dmoa, dmob,vmoa, vmob = 2*dmo, 2*dmo+1, 2*vmo, 2*vmo+1
                for ii, onvec in enumerate(list_ex_SD):
                   #judge whether dmo is doubly occupied and vmo is empty, or
                   #whether dmo is empty and vmo is doubly occupied. All the other situations are not good! 
                    l_ndmo2_nvmo0,  l_ndmo0_nvmo2 = False, False
                    if onvec[dmoa] == 1.0 and onvec[dmob] == 1.0 and onvec[vmoa] == 0.0 and onvec[vmob] == 0.0:
                        l_ndmo2_nvmo0 = True
                    if onvec[dmoa] == 0.0 and onvec[dmob] == 0.0 and onvec[vmoa] == 1.0 and onvec[vmob] == 1.0:
                        l_ndmo0_nvmo2 = True
                    if l_ndmo2_nvmo0 and l_ndmo0_nvmo2:
                        print(f'l_ndmo2_nvmo0 and l_ndmo0_nvmo2 shall not be both True')
                        print(onvec,dmo,vmo)
                        print('Bombing out')
                        sys.exit()
                    elif not l_ndmo2_nvmo0 and not l_ndmo0_nvmo2:
                        print(f'\nAll ia pair combinations at this level: {list_one_ex_level}')
                        print(f'This pair combination {pair_comb}')
                        print(f'MO {dmo} is not doubly occupied or empty, or MO {vmo} is not doubly occupied or empty')
                        print(onvec)
                        print(f'list_ref_SD:')
                        print(list_ref_SD)
                        print(f'{dmo} and/or {vmo} shall be in list_orb_exclude:?')
                        print(list_orb_exclude)
                       #print('Bombing out!')
                       #sys.exit()
                        print('Skipping this pair combination')
                        l_skip = True
                    elif l_ndmo2_nvmo0:
                        onvec[dmoa],onvec[dmob],onvec[vmoa],onvec[vmob] = 0.0,0.0,1.0,1.0
                    elif l_ndmo0_nvmo2:
                        onvec[vmoa],onvec[vmob],onvec[dmoa],onvec[dmob] = 0.0,0.0,1.0,1.0
                        list_ex_coef *= -1.0

                    if l_skip: break
                if l_skip: break
            list_ex_idx = []
            for onvec in list_ex_SD:
                list_ex_idx.append(get_on_idx(onvec))
            list_ex_space.append([list_ex_SD,list_ex_idx,list_ex_coef])
           #print(f'list_ex_SD: {list_ex_SD}')
    toc = time.perf_counter()
    # print(f'Time to prepare list_ex_space: {toc - tic}')
    tic = toc

   #make list_genmat for the excited space
   #list_group_iapair = []
   #for item in mp2_ia_pair:
   #    list_group_iapair.append([item])
   #print(f'list_group_iapair: {list_group_iapair}')
   #tic = time.perf_counter()
   #list_genmat = make_iapair_genmat(grouped_mp2_ia_pair,list_ex_space)
   #toc = time.perf_counter()
   #time_make_iapair_genmat = toc - tic
   #tic = time.perf_counter()
    list_genmat_new = make_iapair_genmat_new(grouped_mp2_ia_pair,list_ex_space,nparal)
    toc = time.perf_counter()
    # print(f'Time to prepare list_genmat_new: {toc - tic}')
    tic = toc
   #toc = time.perf_counter()
   #time_make_iapair_genmat_new = toc - tic
   #print(f'Times for old and new making genmats: {time_make_iapair_genmat,time_make_iapair_genmat_new}')
   #assert len(list_genmat) == len(list_genmat_new)
   #for igenmat in range(len(list_genmat)):
   #    assert np.isclose(np.linalg.norm(list_genmat_new[igenmat] - list_genmat[igenmat]),0.0)

   #list_genmat_sparse = []
   #for genmat in list_genmat_new:
   #    list_genmat_sparse.append(csr_matrix(genmat))
   #toc = time.perf_counter()
   #print(f'Time to prepare list_genmat_sparse: {toc - tic}')
   #tic = toc
   #return list_ex_space, list_genmat_sparse
    return list_ex_space, list_genmat_new

   #The whole subroutine stops here


def prepare_UCSF_generic(list_CSF,sorted_mp2_ia_pairs,group_mp2_ia_pairs,group_mp2_ampld,nparal=1,debug=False):
    """
    Prepare U|CSF> for a read-in set of CSFs.
    """

    if debug: print('\nIn prepare_UCSF_generic')

    UCSF_basis = []
   #UCSF_SOMO_list = []
    Uvec_list = []
    UCSF_list_list_pair_ex_space = []
    Umat_list = []
    UCSF_list_list_genmat = []

    for ii, CSF in enumerate(list_CSF):
       #if ii % 10 == 0: print(f'Making UCSF for State {ii} of {len(list_CSF)} states')
        [onlist, onidx_list, coefvec] = CSF
       #list_pair_ex_space, list_pair_ex_comb = make_pair_ex_space_fast(onlist,onidx_list,coefvec,sorted_mp2_ia_pairs)
       #list_iapair_st_pairs = make_Hmat_diagonal_space(None,None,None,list_pair_ex_space,list_pair_ex_comb,False,True)
       #print(f'list_iapair_st_pairs:')
       #for item in list_iapair_st_pairs:
       #    print(item)
       #list_genmat = make_iapair_genmat_fast(group_mp2_ia_pairs,list_pair_ex_space,list_iapair_st_pairs,True)
       #list_pair_ex_space, list_genmat = make_pair_ex_space_manual(CSF,sorted_mp2_ia_pairs,debug=False)
        list_pair_ex_space, list_genmat = make_pair_ex_space_manual(CSF,group_mp2_ia_pairs,nparal=nparal,debug=False)
       #print(f'list_genmat:')
       #for genmat in list_genmat:
       #    print(genmat)
        if len(list_genmat) == 0:
            ndim_space = len(list_pair_ex_space)
            Umat = np.eye(ndim_space)
            Uvec = np.zeros([ndim_space])
            Uvec[0] = 1.0
        else:
            Umat, Uvec = make_and_apply_U_matrix(list_genmat,group_mp2_ampld)

        Ustate = make_UCSF_state(list_pair_ex_space,Uvec)
        UCSF_basis.append(Ustate)
        Uvec_list.append(Uvec)
        UCSF_list_list_pair_ex_space.append(list_pair_ex_space)
        Umat_list.append(Umat)
        UCSF_list_list_genmat.append(list_genmat)

    return UCSF_basis, Uvec_list, UCSF_list_list_pair_ex_space, Umat_list, UCSF_list_list_genmat


def select_ia_pairs_AVO_1by1(list_CSF,
                             group_mp2_iapair,
                             group_mp2_ampld,
                             Enuc,
                             obt,
                             tbt,
                             Ethrsh=1.0e-3,
                             nparal=1,
                             debug=False,
                             lazy_eval_of_pair_excitations=True):
    """
    Select ia pairs for CSFs based on 1-by-1 Adaptive Variational Optimization (AVO) scheme.
    
    This function optimizes the energy <CSF|U^+ H U|CSF> where U is a unitary transformation
    built from selected interaction pairs (ia pairs). For each CSF, it:
    1. Starts with a pool of all possible ia pairs from MP2 theory
    2. Greedily selects one pair at a time that gives maximum energy improvement
    3. Continues until no more pairs give significant improvement (below threshold)
    
    Parameters:
    - list_CSF: List of Configuration State Functions to optimize
    - group_mp2_iapair: Groups of ia pairs from MP2 (each group should contain 1 pair)
    - group_mp2_ampld: Corresponding MP2 amplitudes for each group
    - Enuc, obt, tbt: Nuclear energy and one/two-body integrals
    - Ethrsh: Energy threshold below which improvements are ignored
    - nparal: Number of parallel processes
    - debug: Print debug information
    
    Returns optimized CSFs and associated data structures.
    """

    if debug: print('\nIn select_ia_pairs_AVO_1by1')

    # Verify that each group contains exactly one ia pair (required for this algorithm)
    for group in group_mp2_iapair:
        assert len(group) == 1
    
    # mind the case when group_mp2_iapair is empty
    if len(group_mp2_iapair) == 0:
        print('No ia pairs from MP2. Returning original CSFs.')
        return list_CSF, [], [], [], [], []

    # Initialize output containers
    list_UCSF_opt = []                    # Optimized UCSFs (Unitary-transformed CSFs)
    list_list_ia_pair_UCSF = []          # Selected ia pairs for each UCSF
    list_list_theta_UCSF = []            # Optimized rotation angles for each pair
    list_list_pair_ex_space = []         # Excitation spaces for each UCSF
    list_list_group_pairs = []           # Grouped pairs for each UCSF
    list_list_genmat = []                # Generator matrices for each UCSF
    list_sym_CSF_vec = []                # Symmetry vectors for each UCSF
    
    # MAIN LOOP: Process each CSF independently
    for iCSF, CSF in enumerate(list_CSF):
        pool_iapair = copy.deepcopy(group_mp2_iapair) # list of of ia pairs [MO1, MO2] to be considered
        UCSF_old = copy.deepcopy(CSF)
        E_no_extra_excitations = Helm_between_CSFs(Enuc,obt,tbt,UCSF_old,UCSF_old)
        list_ia_for_one_UCSF = []
        while(len(pool_iapair) != 0):
            list_of_pairs_with_improve = []
            list_of_improve = []
            list_UCSF_opt_1ia = []
            list_one_ia_theta = []
            for ipair, pair in enumerate(pool_iapair):
                # print(f'Evaluating pair {pair} ({ipair+1} of {len(pool_iapair)})')
                # Get the MP2 amplitude for this pair
                list_one_ampld = [group_mp2_ampld[group_mp2_iapair.index(pair)]] # awful variable name; wdym "list_one_ampld"? 
                
                
                # Calculate energy with MP2 guess for this pair
                E_UCSF_mp2, UCSF_mp2 = E_UCSF_manual(UCSF_old,[pair],list_one_ampld,Enuc,obt,tbt)
                
                if lazy_eval_of_pair_excitations:
                    # Skip if MP2 doesn't change energy (pair has no effect)
                    if np.isclose(E_UCSF_mp2,E_no_extra_excitations):
                        continue
                        
                    # Skip if MP2 result is essentially the same state (no mixing)
                    Selm = overlap_CSFs(UCSF_old,UCSF_mp2)
                    if np.isclose(Selm,1.0):
                        continue
                      
                # Optimize the rotation angle for this pair (better than MP2 guess)
                UCSF_opt, vec_theta_opt, improve = opt_E_UCSF_manual(UCSF_old,[pair],list_one_ampld,Enuc,obt,tbt)
               # print(f'Pair {pair},  Opt theta {vec_theta_opt[0]},  Opt E {Helm_between_CSFs(Enuc,obt,tbt,UCSF_opt,UCSF_opt)}, improve {improve}')
               #This improve is the improvement from the initial guess of U mp2, not the improve from
               #UCSF_old. improve has to be re-defined
                improve = Helm_between_CSFs(Enuc,obt,tbt,UCSF_opt,UCSF_opt) - E_no_extra_excitations
                
                # Only consider pairs that give significant improvement
                if lazy_eval_of_pair_excitations:
                    if abs(improve) < Ethrsh:
                        continue
                    
                # Store this pair as a candidate
                list_of_pairs_with_improve.append(pair)
                list_of_improve.append(improve)
                list_one_ia_theta.append(vec_theta_opt[0])
    
            # Step 2c: Select the best pair and update the current state
            if len(list_of_pairs_with_improve) == 0:
                # No more pairs give significant improvement - optimization done for this CSF
                UCSF_new = UCSF_old
                break
        
            # Select the best pair directly (no need to sort)
            idx_best = np.argmin(list_of_improve)
            ia_pair_max = list_of_pairs_with_improve[idx_best]
            theta_best = list_one_ia_theta[idx_best]
            best_improve = list_of_improve[idx_best]
             
            
            # Apply this pair to get the new optimized CSF
            UCSF_new = prepare_UCSF_one_CSF_manual(UCSF_old,[ia_pair_max],[theta_best])
            E_UCSF_new = Helm_between_CSFs(Enuc,obt,tbt,UCSF_new,UCSF_new)
            
            # Sanity check: verify the energy improvement matches what we calculated
            if not np.isclose((E_UCSF_new - E_no_extra_excitations), best_improve):
                print(f'ERROR: Energy inconsistency!')
                print(f'E_UCSF_new = {E_UCSF_new}, difference = {E_UCSF_new - E_no_extra_excitations}')
                print(f'Expected improvement = {best_improve}')
                sys.exit()
                
            # Record this selected pair and its properties
            list_ia_for_one_UCSF.append([ia_pair_max,theta_best,best_improve])

            # Update the pool: remove the selected pair and any others that no longer improve
            pool_iapair.remove(ia_pair_max)
            
            if debug:
                print(f'    Selected pair {ia_pair_max} with improvement {best_improve}')
                print(f'    Remaining candidate pairs: {len(pool_iapair)}')
    
            # Update current state for next iteration
            UCSF_old = UCSF_new
    
        # Step 3: Process the results for this CSF
        """
        At this point, the code has finished the greedy optimization loop for one CSF, 
        and the list list_ia_for_one_UCSF holds all the pairs that were actually accepted 
        (each entry like [[i,a], θ_opt, ΔE]
        """
        list_ia_pair_one_UCSF = []      # Just the pair indices
        list_theta_one_UCSF = []        # Just the optimal angles  
        list_group_pairs = []           # Pairs grouped for matrix operations
        
        for item in list_ia_for_one_UCSF:
            list_ia_pair_one_UCSF.append(item[0][0])     # Extract the actual pair
            list_theta_one_UCSF.append(item[1])          # Extract the angle
            list_group_pairs.append([item[0][0]])        # Group format for matrices
    
        UCSF_final = prepare_UCSF_one_CSF_manual(CSF,list_group_pairs,list_theta_one_UCSF)
        Selm = overlap_CSFs(UCSF_final,UCSF_new) 
        assert np.isclose(Selm,1.0)
        list_UCSF_opt.append(UCSF_final)
        list_list_ia_pair_UCSF.append(list_ia_pair_one_UCSF)
        list_list_theta_UCSF.append(list_theta_one_UCSF)

       # Sanity check and prepare data structures for this optimized UCSF
        UCSF_matrix, Uvec, list_pair_ex_space, Umat, list_genmat =\
        prepare_UCSF_for_one_CSF(CSF,list_group_pairs,list_theta_one_UCSF,nparal,False)
        Selm = overlap_CSFs(UCSF_final,UCSF_matrix)
            
        # Set up symmetry vector (trivial case for single CSF)
        sym_CSF_vec = np.zeros(len(list_pair_ex_space))
        sym_CSF_vec[0] = 1.0  # Reference CSF has coefficient 1
        
        # Store all the data structures for this CSF
        list_sym_CSF_vec.append(sym_CSF_vec)
        list_list_group_pairs.append(list_group_pairs)
        list_list_genmat.append(list_genmat)
        list_list_pair_ex_space.append(list_pair_ex_space)

    return list_list_pair_ex_space, list_list_group_pairs, list_list_genmat, list_list_theta_UCSF, list_sym_CSF_vec, list_UCSF_opt


def print_CSF(CSF):
    for iSD, SD in enumerate(CSF[0]):
        print(SD,CSF[1][iSD],CSF[2][iSD])


def LC_CSFs(list_CSF,coefs,l_check_norm=False,l_combine_duplic_SD=True):
    """
    Linearly combine a list of CSFs using the input coefficients and return the resultant CSF
    """

   #print(coefs)

    assert len(coefs) == len(list_CSF)

   #print(f'In LC_CSFs:')
   #for item in list_CSF:
   #    print_CSF(item)

    onlist_res = []
    idx_list_res = []
    coefs_res = []
    for ii in range(len(coefs)):
        CSF = copy.deepcopy(list_CSF[ii])
       #CSF[2] *= coefs[ii]
        coefs_scaled = CSF[2]*coefs[ii]
        onlist_res += CSF[0]
        idx_list_res += CSF[1]
       #coefs_res += CSF[2].tolist()
        coefs_res += coefs_scaled.tolist()

    coefs_res = np.array(coefs_res)
    res_CSF = [onlist_res,idx_list_res,coefs_res]
   #Check normality
    if l_check_norm:
        Selm = overlap_CSFs(res_CSF,res_CSF)
        assert np.isclose(Selm,1.0)

   #Use the operation of identity operator to combine duplicate SDs resulting
   #from the linear combination of CSFs
    if l_combine_duplic_SD:
        op = FermionOperator.identity()
        onlist_post, idx_list_post, coefs_post = op_action_tz_remove_0coef(op,res_CSF[0],res_CSF[1],res_CSF[2])
        res_CSF = [onlist_post, idx_list_post, coefs_post]

    return res_CSF


def identical_CSFs(CSF1,CSF2,tol=1e-6,debug=False):

    coefs = np.array([1.0,-1.0])

    resCSF = LC_CSFs([CSF1,CSF2],coefs)
    if debug:
        print('CSF1 in identical_CSFs:')
        print_CSF(CSF1)
        print('CSF2 in identical_CSFs:')
        print_CSF(CSF2)
        print(f'resultant CSF in identical_CSFs:')
        print_CSF(resCSF)

    norm_resCSF = overlap_CSFs(resCSF,resCSF)

   #if len(resCSF[0]) == 0:
    if norm_resCSF < tol:
        return True
    else:
        return False


def prepare_UCSF_for_one_CSF(CSF,group_mp2_ia_pairs,group_mp2_ampld,nparal=1,debug=False):
    """
    Prepare U|CSF> for one CSF
    """

    if debug: print('\nIn prepare_UCSF_for_one_CSF')

    ungroupped_ia_pair = []
    for pairs in group_mp2_ia_pairs:
        for pair in pairs:
            ungroupped_ia_pair.append(pair)


    [UCSF], [Uvec], [list_pair_ex_space], [Umat], [list_genmat] = prepare_UCSF_generic([CSF],ungroupped_ia_pair,group_mp2_ia_pairs,group_mp2_ampld,nparal,debug)
    return UCSF, Uvec, list_pair_ex_space, Umat, list_genmat


def prepare_UCSF_one_CSF_one_ia_manual(CSF,list_one_pair,theta,nparal=1,debug=False):

    tic = time.perf_counter()
    if debug: print(f'In prepare_UCSF_one_CSF_one_ia_manual')

    ia_pair = list_one_pair[0]
    T_op = get_Tiiaa_00(ia_pair[0],ia_pair[1])
    PT_iiaa = -T_op*T_op
    PT_iiaa = normal_ordered(PT_iiaa)
    PT_iiaa.compress()

   #PCSF_test =  op_action_tz_CSF(PT_iiaa,CSF)
   #onlist_post, idxlist_post, coefs_post = op_action_tz_remove_0coef(PT_iiaa,CSF[0],CSF[1],CSF[2])
   #PCSF = [onlist_post, idxlist_post, coefs_post]
   #assert identical_CSFs(PCSF_test,PCSF)
   #PCSF = op_action_tz_CSF(PT_iiaa,CSF)
    tic_PCSF = time.perf_counter()
    PCSF = op_action_tz_CSF_in_chunks(PT_iiaa,CSF,nparal)
    toc_PCSF = time.perf_counter()
    # print(f'Time to prepare PCSF: {toc_PCSF - tic_PCSF}')
    coef_p = np.cos(theta) - 1.0

   #TCSF_test = op_action_tz_CSF(T_op,CSF)
   #onlist_post, idxlist_post, coefs_post = op_action_tz_remove_0coef(T_op,CSF[0],CSF[1],CSF[2])
   #TCSF = [onlist_post, idxlist_post, coefs_post]
   #assert identical_CSFs(TCSF_test,TCSF)
   #TCSF = op_action_tz_CSF(T_op,CSF)
    tic_TCSF = time.perf_counter()
    TCSF = op_action_tz_CSF_in_chunks(T_op,CSF,nparal)
    toc_TCSF = time.perf_counter()
    # print(f'Time to prepare TCSF: {toc_TCSF - tic_TCSF}')
    coef_t = np.sin(theta)
    coefs = np.array([1.0,coef_p,coef_t])
    tic_LC = time.perf_counter()
    UCSF = LC_CSFs([CSF,PCSF,TCSF],coefs,False)
    toc_LC = time.perf_counter()
    # print(f'Time for LC_CSFs to combine three parts: {toc_LC - tic_LC}')

    toc = time.perf_counter()
    # print(f'Time for prepare_UCSF_one_CSF_one_ia_manual: {toc - tic}')

    return UCSF


def prepare_UCSF_one_CSF_Tiiaa_Tiibb_manual(CSF,ia_pair,ib_pair,theta,debug=False):
    """
    T = 1/sqrt(2)(Tiiaa + Tiibb)
    U = exp(theta*T)
    return |UCSF> = U|CSF>
    """

    if debug: print(f'In prepare_UCSF_one_CSF_Tiiaa_Tiibb_manual')


   #assert ia_pair[0] == ib_pair[0] and ia_pair[1] != ib_pair[1]

    if ia_pair[0] == ib_pair[0] and ia_pair[1] != ib_pair[1]:
        orb_nondegen = ia_pair[0]
        orb_degen1 = ia_pair[1]
        orb_degen2 = ib_pair[1]
        l_change_sign = False
    elif ia_pair[0] != ib_pair[0] and ia_pair[1] == ib_pair[1]:
        orb_nondegen = ia_pair[1]
        orb_degen1 = ia_pair[0]
        orb_degen2 = ib_pair[0]
        l_change_sign = True
    else:
        print(f'The not [[i,a],[i,b]] or [[i,a],[j,a]] pairs detected: {ia_pair,ib_pair}')
        sys.exit()

   #Top = get_sqrt_half_Tiiaa_00_plus_Tiibb_00(ia_pair[0],ia_pair[1],ib_pair[1])
    Top = get_sqrt_half_Tiiaa_00_plus_Tiibb_00(orb_nondegen,orb_degen1,orb_degen2)
    if l_change_sign: Top = -Top

   #Proj, Proj2e, Proj4e, Proj3eup, Proj3edn = proj_Tiiaa_plus_Tiibb(ia_pair[0],ia_pair[1],ib_pair[1])
    Proj, Proj2e, Proj4e, Proj3eup, Proj3edn = proj_Tiiaa_plus_Tiibb(orb_nondegen,orb_degen1,orb_degen2)

    Proj24 = normal_ordered(Proj2e + Proj4e)
    Proj24.compress()
    Proj3  = normal_ordered(Proj3eup+Proj3edn)
    Proj3.compress()

    P2CSF = op_action_tz_CSF(Proj2e,CSF)
    norm_P2CSF = overlap_CSFs(P2CSF,P2CSF)
   #if not np.isclose(norm_P2CSF,0.0):
   #    print(f'P2CSF != 0, {norm_P2CSF}')
    P4CSF = op_action_tz_CSF(Proj4e,CSF)
    norm_P4CSF = overlap_CSFs(P4CSF,P4CSF)
   #if not np.isclose(norm_P4CSF,0.0):
   #    print(f'P4CSF != 0, {norm_P4CSF}')
    P3CSF = op_action_tz_CSF(Proj3,CSF)
    norm_P3CSF = overlap_CSFs(P3CSF,P3CSF)
   #if not np.isclose(norm_P3CSF,0.0):
   #    print(f'P3CSF != 0, {norm_P3CSF}')


    lP2  = not np.isclose(norm_P2CSF,0.0)
    lP4  = not np.isclose(norm_P4CSF,0.0)
    lP3  = not np.isclose(norm_P3CSF,0.0)
    lP24 = lP2 or lP4

    if not lP24 and not lP3: return CSF
    if lP24 and lP3:
        print(f'The input CSF has nonzero components in both Proj24 and Proj3.')
        print(f'This is impossible')
        print('CSF:')
        print_CSF(CSF)
        sys.exit()

    if lP24:
        PCSF = LC_CSFs([P2CSF,P4CSF],np.ones(2),False)
        TPCSF = op_action_tz_CSF(Top,PCSF)
        coef_p = np.cos(theta)-1.0
        coef_t = np.sin(theta)
    elif lP3:
        PCSF = P3CSF
        TPCSF = op_action_tz_CSF(Top,P3CSF)
        sqrt2 = np.sqrt(2.0)
        coef_p = np.cos(theta/sqrt2)-1.0
        coef_t = sqrt2*np.sin(theta/sqrt2)

   #[PCSF,TPCSF]
    cvec = np.array([1.0,coef_p,coef_t])
   #print(f'PCSF:')
   #print_CSF(PCSF)
   #print(f'TCSF:')
   #print_CSF(TPCSF)
   #print(f'cvec: {cvec}')
    UCSF = LC_CSFs([CSF,PCSF,TPCSF],cvec,False)

    Selm_CSF = overlap_CSFs(CSF,CSF)
    Selm_UCSF = overlap_CSFs(UCSF,UCSF)
    if not np.isclose(Selm_CSF,Selm_UCSF):
        print(f'Selm_CSF: {Selm_CSF}, vs Selm_UCSF: {Selm_UCSF}')
        print('CSF:')
        print_CSF(CSF)
        print(f'lP2,lP4,lP24,lP3: {lP2,lP4,lP24,lP3}')
        print('PCSF')
        print_CSF(PCSF)
        print('TPCSF')
        print_CSF(TPCSF)
        sys.exit()

    return UCSF


    Uop = FermionOperator.identity() - Proj24 - Proj3
    Uop += (np.cos(theta) + np.sin(theta)*Top)*Proj24
    Uop += (np.cos(theta*np.sqrt(0.5)) + np.sqrt(2.0)*np.sin(theta*np.sqrt(0.5))*Top)*Proj3

    Uop = normal_ordered(Uop)
    Uop.compress()

    if debug:
        shall_be_one = normal_ordered(hermitian_conjugated(Uop)*Uop)
        shall_be_one.compress()

        assert FermionOperator.isclose(shall_be_one,FermionOperator.identity(),tol=1e-6)
 
   #onlist_post, idxlist_post, coefs_post = op_action_tz_remove_0coef(Uop,CSF[0],CSF[1],CSF[2])

    UCSF = op_action_tz_CSF(Uop,CSF)

    Selm_CSF = overlap_CSFs(CSF,CSF)
    Selm_UCSF = overlap_CSFs(UCSF,UCSF)

    assert check_zero(Top*Proj3*Top*Proj3+0.5*Proj3)

    if not np.isclose(Selm_CSF,Selm_UCSF):
        print(f'Non-unitary detected, {Selm_CSF,Selm_UCSF}')
        print(f'CSF:')
        print_CSF(CSF)
        print(f'UCSF:')
        print_CSF(UCSF)
        sys.exit()

    if debug:
        print(f'UCSF with 1/sqrt(2)(Tiiaa+Tiibb)')
        print_CSF(UCSF)

    return UCSF


def prepare_UCSF_one_CSF_manual(CSF,list_ia_pair,list_theta,nparal=1,debug=False):
    """
    Prepare UCSF by acting operators explicitly. list_ia_pair = [[[h,l]],[[h-1,l]], ...]
    The ia pairs have been groupped.
    """

   #print(f'In prepare_UCSF_one_CSF_manual, list_ia_pair: {list_ia_pair}')
    UCSF = copy.deepcopy(CSF)
    if len(list_ia_pair) == 0: return UCSF
    for ii, ia_pair in enumerate(list_ia_pair):
        tic = time.perf_counter()
        # print(f'ia_pair {ii} in total {len(list_ia_pair)}')
        # print(f'dimension of UCSF: {len(UCSF[0])}')
        theta = list_theta[ii]
        if len(ia_pair) == 1: #Only for [[i,a]] entry
            UCSF = prepare_UCSF_one_CSF_one_ia_manual(UCSF,ia_pair,theta,nparal)
        if len(ia_pair) == 2:
            if not bool(set(ia_pair[0]) & set(ia_pair[1])):
               #[[5,7],[6,8]]-type group
               #print(f'The two groupped pairs do not share indices')
               #print(ia_pair)
               #sys.exit()
                UCSF = prepare_UCSF_one_CSF_one_ia_manual(UCSF,[ia_pair[0]],theta,nparal)
                UCSF = prepare_UCSF_one_CSF_one_ia_manual(UCSF,[ia_pair[1]],theta,nparal)
            else:
               #[[5,9],[6,9]]- and [[4,7],[4,8]]-type groups
                UCSF = prepare_UCSF_one_CSF_Tiiaa_Tiibb_manual(UCSF,ia_pair[0],ia_pair[1],theta)
        toc = time.perf_counter()
        # print(f'Time for this ia_pair: {toc - tic}')

    if debug:
        print(f'resultant UCSF:')
        print(UCSF)

    return UCSF


def E_UCSF_manual(CSF,list_ia_pair,list_theta,Enuc,obt,tbt,debug=False):
    """
    Energy of a UCSF
    """

    UCSF = prepare_UCSF_one_CSF_manual(CSF,list_ia_pair,list_theta)
    return Helm_between_CSFs(Enuc,obt,tbt,UCSF,UCSF), UCSF


def opt_E_UCSF_manual(CSF,list_ia_pair,list_theta_init,Enuc,obt,tbt,ldisp=False,debug=False):
    """
    Optimize theta to minimize the energy of UCSF
    
    """

    assert len(list_ia_pair) == len(list_theta_init)

    x0 = np.array(list_theta_init)
    def cost(x):
        return E_UCSF_manual(
            CSF=CSF,
            list_ia_pair=list_ia_pair,
            list_theta=x,
            Enuc=Enuc,
            obt=obt,
            tbt=tbt)[0]

    options = {
    'maxiter' : 10000,
    'disp'    : ldisp
    }

    sol = minimize(cost, x0, method='BFGS',options=options)

    vec_theta_opt = sol.x
   #print(f'Energy lowering: {cost(vec_theta_opt)-cost(x0)}')
    E_lower = cost(vec_theta_opt)-cost(x0)

    UCSF_opt = prepare_UCSF_one_CSF_manual(CSF,list_ia_pair,vec_theta_opt)

    return UCSF_opt,vec_theta_opt, E_lower

#def prepare_UCSFiiaa(list_bound,list_hf_pair_ex,Umat,debug=False):
#    """     
#    Prepare U|CSFiiaa> states, given the read-in dmo-to-vmo excited space of a HF reference
#    list_bound = [i_low,i_up,a_low,a_up], the lower and upper bounds of hole and particle orbitals
#    """
#
#    if debug: print('\nIn prepare_UCSFiiaa')
#
#    ndim = len(list_hf_pair_ex)
#    [i_low, i_up, a_low, a_up] = list_bound
#    Uiiaa_basis = []
#    Uiiaa_CIS_list = []
#    for i in range(i_up,i_low-1,-1):
#        for a in range(a_low,a_up+1):
#            lfound = False
#            for istate, state in enumerate(list_hf_pair_ex):
#                onlist = state[0]
#                coefs  = state[2]
#                occ_i = nocc_spatial_orb_LCSD(onlist,coefs,i)
#                occ_a = nocc_spatial_orb_LCSD(onlist,coefs,a)
#                if np.isclose(occ_i,0.0) and np.isclose(occ_a,2.0):
#                    lfound = True
#                    break
#           #It is normal not to find the doubly-excited states. Such an excitation may correspond to small mp2 amplitude
#           #and got screend off in the very beginning.
#           #if not lfound:
#           #    print(f'The {i,a} pair excited state is not found in the list of pair excited states from HF reference')
#           #    print('Bombing out')
#           #    sys.exit()
#            if not lfound: continue
#            if debug: print(i,a,istate,state)
#            Uiiaa_vec = np.zeros([ndim])
#            Uiiaa_vec[istate] = 1.0
#            Uiiaa_vec = Umat@Uiiaa_vec
#            Uiiaa_state = make_UCSF_state(list_hf_pair_ex,Uiiaa_vec)
#            Uiiaa_basis.append(Uiiaa_state)
#            Uiiaa_CIS_list.append([[i,a],[i,a]])
#
#            
#    return Uiiaa_basis, Uiiaa_CIS_list


def proj_Tiiaa_plus_Tiibb(i,a,b,debug=False):
    """
    Read in the three spatial orbital indices and give the projection operator for eigenvalues of
    i and -i for 1/sqrt(Tiiaa + Tiibb)
    P = 1/2(n_ia*n_ib + (1-n_ia)*(1-n_ib))*
        (n_aa*n_ab + (1-n_ba)*(1-n_bb) + n_ba*n_bb + (1-n_aa)*(1-n_ab)
         + a_aa^+ a_ab^+ a_bb a_ba + a_ba^+ a_bb^+ a_ab a_aa)
        + n_ia*n_ib*(1-n_aa)*(1-n_ab)*(1-n_ba)*(1-n_bb)
        + (1-n_ia)*(1-n_ib)*n_aa*n_ab*n_ba*n_bb
    """

    if debug: print(f'\n In proj_Tiiaa_plus_Tiibb')

    n_ia = number_ferm_tz(2*i)
    n_ib = number_ferm_tz(2*i+1)
    one_m_n_ia = number_ferm_tz(2*i,True)
    one_m_n_ib = number_ferm_tz(2*i+1,True)
    n_aa = number_ferm_tz(2*a)
    n_ab = number_ferm_tz(2*a+1)
    one_m_n_aa = number_ferm_tz(2*a,True)
    one_m_n_ab = number_ferm_tz(2*a+1,True)
    n_ba = number_ferm_tz(2*b)
    n_bb = number_ferm_tz(2*b+1)
    one_m_n_ba = number_ferm_tz(2*b,True)
    one_m_n_bb = number_ferm_tz(2*b+1,True)


    Ladder = ((2*a,1),(2*a+1,1),(2*b+1,0),(2*b,0))
    Ladder = FermionOperator(Ladder, 1.0)
    Ladder += hermitian_conjugated(Ladder)

    P2eab = n_aa*n_ab*one_m_n_ba*one_m_n_bb \
           +n_ba*n_bb*one_m_n_aa*one_m_n_ab

    P2eab += Ladder
    P2eab *= 0.5

    P2eab = normal_ordered(P2eab)
    P2eab.compress()
    assert check_idempotent(P2eab)

    P2e = n_ia*n_ib*one_m_n_aa*one_m_n_ab*one_m_n_ba*one_m_n_bb \
         +one_m_n_ia*one_m_n_ib*P2eab

    P2e = normal_ordered(P2e)
    P2e.compress()
    assert check_idempotent(P2e)

    P4e = one_m_n_ia*one_m_n_ib*n_aa*n_ab*n_ba*n_bb \
         +n_ia*n_ib*P2eab

    P4e = normal_ordered(P4e)
    P4e.compress()
    assert check_idempotent(P4e)

    P3eup = n_ia*n_ib*one_m_n_ab*one_m_n_bb*(n_aa*one_m_n_ba + n_ba*one_m_n_aa) \
           +one_m_n_ia*one_m_n_ib*n_aa*n_ba*(one_m_n_ab*n_bb+n_ab*one_m_n_bb)

    P3eup = normal_ordered(P3eup)
    P3eup.compress()
    assert check_idempotent(P3eup)

    P3edn = n_ia*n_ib*one_m_n_aa*one_m_n_ba*(n_ab*one_m_n_bb + n_bb*one_m_n_ab) \
           +one_m_n_ia*one_m_n_ib*n_ab*n_bb*(one_m_n_aa*n_ba+n_aa*one_m_n_ba)

    P3edn = normal_ordered(P3edn)
    P3edn.compress()
    assert check_idempotent(P3edn)

    if debug:
        assert check_zero(P2e*P4e)
        assert check_zero(P2e*P3eup)
        assert check_zero(P2e*P3edn)
        assert check_zero(P4e*P3eup)
        assert check_zero(P4e*P3edn)
        assert check_zero(P3eup*P3edn)

    Proj = P2e + P4e + P3eup + P3edn
    Proj = normal_ordered(Proj)
    Proj.compress()
    assert check_idempotent(Proj)


    return Proj, P2e,P4e,P3eup,P3edn


def check_idempotent(Op):
    """
    Check idempotent of input operator
    """

    residue = Op*Op - Op
    residue = normal_ordered(residue)
    residue.compress()
    return FermionOperator.isclose(residue,FermionOperator.zero())
   #if residue == FermionOperator.zero():
   #    return True
   #else:
   #    return False


def check_zero(Op):
    """
    Check Op1*Op2 = zero
    """

    Op = normal_ordered(Op)
    Op.compress()

    return FermionOperator.isclose(Op,FermionOperator.zero())


def even_distrib_ncomp_to_nparal(ncomp,nparal,l_only_end_points=False,debug=False):
    """
    Evenly distribute ncomp components' indices to nparal chunks, in ascending order
    and return a list of the chunks
    """

    chunk_size = ncomp // nparal
    nleft = ncomp % nparal
    
    chunks = []
    istart = 0
    for ichunk in range(nleft):
        chunk = []
        iend = istart + chunk_size+1
        if l_only_end_points:
            chunk.append(istart)
            chunk.append(iend-1)
        else:
            for ii in range(istart,iend): chunk.append(ii)
        istart = iend
        chunks.append(chunk)
    if chunk_size > 0:
        for ichunk in range(nleft,nparal):
            chunk = []
            iend = istart + chunk_size
            if l_only_end_points:
                chunk.append(istart)
                chunk.append(iend-1)
            else:
                for ii in range(istart,iend): chunk.append(ii)
            istart = iend
            chunks.append(chunk)

    if debug and l_only_end_points:
        print(f'End points of {len(chunks)} chunks:')
        for item in chunks: print(item)
    

    return chunks


def op_action_tz_CSF_in_chunks(op,CSF_input,nparal=1,debug=False):
            
    n_comp = len(CSF_input[0])
    chunks = even_distrib_ncomp_to_nparal(n_comp,nparal)
    nchunk = len(chunks)
    assert nchunk <= nparal
   #print(f'n_comp: {n_comp}, nparal: {nparal}, nchunk: {nchunk} in op_action_tz_CSF_in_chunks')

    list_CSF_input = []
    list_op = []
    for chunk in chunks:
        list_CSF_input.append([CSF_input[0][chunk[0]:chunk[-1]+1],\
                         CSF_input[1][chunk[0]:chunk[-1]+1],\
                         CSF_input[2][chunk[0]:chunk[-1]+1]])
        list_op.append(op)

   #list_CSF_output = []
   #for ii in range(nchunk):
   #    list_CSF_output.append(op_action_tz_CSF(op,list_CSF_input[ii]))

    tic = time.perf_counter()
    list_CSF_output = Parallel(n_jobs=nchunk)(delayed(op_action_tz_CSF)(list_op[ii],list_CSF_input[ii]) for ii in range(nchunk))
    toc = time.perf_counter()
    # print(f'Time for parallel operator action: {toc - tic}')
    
    tic = time.perf_counter()
    LC_coefs = np.ones([nchunk])
    resCSF = LC_CSFs(list_CSF_output,LC_coefs)
    toc = time.perf_counter()
    # print(f'Time for LC_CSFs: {toc - tic}')

    if debug:
        resCSF_check = op_action_tz_CSF(op,CSF_input)
        assert identical_CSFs(resCSF,resCSF_check)

    return resCSF

