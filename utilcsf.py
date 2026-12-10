import numpy as np
import scipy, time, sys, copy, math
from openfermion import FermionOperator, hermitian_conjugated, normal_ordered, get_ground_state
from utils_ferm import (
    get_on_idx, op_action_tz_remove_0coef,
    braket_tz, get_S_squared, get_S_z, judge_eigen_on_list
)
import itertools
from itertools import combinations
from scipy.sparse import csr_matrix
from scipy.optimize import minimize
#from pylanczos import PyLanczos
from joblib import Parallel, delayed
from typing import Any, List, Optional, Tuple, Union

# ── Module-level state for the parallel Hmat builder ──────────────────────────
# Populated once per worker; under loky's default it's sent once at pool
# construction, NOT re-pickled per task.
_HMAT_W = {}

def _hmat_worker_init(list_CSF, Enuc, obt, tbt, lrdm):
    """Runs once per worker process. Stashes the big read-only data so each
    task's payload is just a list of [i,j] indices, not a copy of list_CSF/obt/tbt."""
    _HMAT_W['list_CSF'] = list_CSF
    _HMAT_W['Enuc']     = Enuc
    _HMAT_W['obt']      = obt
    _HMAT_W['tbt']      = tbt
    _HMAT_W['lrdm']     = lrdm


def _hmat_chunk(index_pairs):
    """Compute a CHUNK of upper-triangle elements in one task. Reads the big
    arrays from the worker global — nothing large is pickled into the task."""
    list_CSF = _HMAT_W['list_CSF']
    Enuc, obt, tbt = _HMAT_W['Enuc'], _HMAT_W['obt'], _HMAT_W['tbt']
    lrdm = _HMAT_W['lrdm']
    out = []
    for (i, j) in index_pairs:
        CSFbra, CSFket = list_CSF[i], list_CSF[j]
        if lrdm:
            Helm, r1, r2 = Helm_between_CSFs(Enuc, obt, tbt, CSFbra, CSFket, lrdm)
            out.append([Helm, r1, r2])
        else:
            out.append(Helm_between_CSFs(Enuc, obt, tbt, CSFbra, CSFket))
    return out


def get_kappa_isig_asigprim(i_sig,a_sig,debug=False):
    """
    i_sig is the spin orbital with spatial orbital i and spinor sig
    a_sig is the spin orbital with spatial orbital a and spinor sig
    The two spinors may not be idenical
    """
    if debug: print(f'in get_kappa_isig_asig')
    if not isinstance(i_sig,str):
        print(f'{i_sig} is not a string. Bombing out')
        sys.exit()
    if not isinstance(a_sig,str):
        print(f'{a_sig} is not a string. Bombing out')
        sys.exit()

    if debug: print(i_sig,a_sig)
    i_spatial = int(i_sig[:-1])
    i_spinor = i_sig[-1]
    a_spatial = int(a_sig[:-1])
    a_spinor = a_sig[-1]
    if debug: print(i_spatial,i_spinor,a_spatial,a_spinor)
    if i_spinor == 'a':
        i_spinorb = i_spatial*2
    elif i_spinor == 'b':
        i_spinorb = i_spatial*2+1
    else:
        print(f'Unrecognized spinor for {i_sig}')

    if a_spinor == 'a':
        a_spinorb = a_spatial*2
    elif a_spinor == 'b':
        a_spinorb = a_spatial*2+1
    else:
        print(f'Unrecognized spinor for {a_sig}')

    if debug: print(i_spinorb,a_spinorb)

    kappa_isig_asigprim = get_kappa_ia(i_spinorb,a_spinorb)
    return kappa_isig_asigprim

def get_kappa_ia(i,a):
    """
    Read in two indices of spin orbital and return
    kappa_ia = a_a^+ a_i - a_i^+ a_a
    """

    term = ((a,1),(i,0))
    coef = 1.0
    kappa_ia = FermionOperator(term,coef)
    
    kappa_ia -= hermitian_conjugated(kappa_ia)

    return kappa_ia

def get_kappa_ijab(i,j,a,b):
    """
    Read in four indices of spin orbitals i, j, a, b, and return
    kappa_ijab = a_a^+ a_b^+ a_j a_i - h.c.
    """

    term = ((a,1),(b,1),(j,0),(i,0))
    coef = 1.0
    kappa_ijab  = FermionOperator(term,coef)
    kappa_ijab -= hermitian_conjugated(kappa_ijab)

    return kappa_ijab

def get_kappa_ijab_spaspn(isig,jsig,asig,bsig):
    """
    Read in four indices of spatial-spin orbitals ia, jb, aa, bb, etc. and return
    the corresponding kappa_ijab = a_aa^+ a_bb^+ a_jb a_ia - h.c. etc.
    """


    i_spinorb = ia_to_2i_ib_to_2iplus1(isig)
    j_spinorb = ia_to_2i_ib_to_2iplus1(jsig)
    a_spinorb = ia_to_2i_ib_to_2iplus1(asig)
    b_spinorb = ia_to_2i_ib_to_2iplus1(bsig)


    kappa_ijab = get_kappa_ijab(i_spinorb,j_spinorb,a_spinorb,b_spinorb)

    return kappa_ijab

def ia_to_2i_ib_to_2iplus1(i_sig):
    """
    Convert ia to 2i and ib to 2i+1, i.e., convert spatial-spin orbital index to
    spin orbital index
    """

    i_spatial = int(i_sig[:-1])
    i_spinor = i_sig[-1]
    if i_spinor == 'a':
        i_spinorb = 2*i_spatial
    elif i_spinor == 'b':
        i_spinorb = 2*i_spatial+1
    else:
        print(f'Unrecognized spinor for {i_sig}')

    return i_spinorb

def get_Tia_00(i_spatial,a_spatial):
    """
    Read in two spatial orbitals indexing integers i and a and return
    T_ia_00 = kappa_ialpha_aalpha + kappa_ibeta_abeta
    """

    ia = str(i_spatial)+'a'
    aa = str(a_spatial)+'a'
    ib = str(i_spatial)+'b'
    ab = str(a_spatial)+'b'

    Tia_00  = get_kappa_isig_asigprim(ia,aa) + get_kappa_isig_asigprim(ib,ab)
    Tia_00 *= np.sqrt(0.5)
    return Tia_00

def get_Tia_1m(i_spatial,a_spatial):
    """
    Read in two spatial orbitals indexing integers i and a and return
    T_ia_1p1 = kappa_ibeta_aalpha
    T_ia_1_0 = 1/sqrt(2) ( kappa_ibeta_abeta - kappa_ialpha_aalpha )
    T_ia_1m1 = -kappa_ialpha_abeta
    """

    ia = str(i_spatial)+'a'
    aa = str(a_spatial)+'a'
    ib = str(i_spatial)+'b'
    ab = str(a_spatial)+'b'

    Tia_1p1 = get_kappa_isig_asigprim(ib,aa)
    Tia_1_0 = get_kappa_isig_asigprim(ib,ab) - get_kappa_isig_asigprim(ia,aa)
    Tia_1_0 *= np.sqrt(0.5)
    Tia_1m1 = -get_kappa_isig_asigprim(ia,ab)

    return Tia_1p1, Tia_1_0, Tia_1m1

def get_Tiiaa_00(i_spatial,a_spatial):
    """
    Read in two spatial orbitals indexing integers i and a and return
    Tiiaa_00 = kappa_ialpha_ibeta_aalpha_abeta
    """

    ia = str(i_spatial)+'a'
    aa = str(a_spatial)+'a'
    ib = str(i_spatial)+'b'
    ab = str(a_spatial)+'b'

    Tiiaa_00 = get_kappa_ijab_spaspn(ia,ib,aa,ab)

    return Tiiaa_00

def get_E_ia(i_spinorb,a_spinorb):
    """
    Read in spin orbital indices i and a, and return the excitaiton
    operator E_i^a = a_a^+ a_i
    """

    term = ((a_spinorb,1),(i_spinorb,0))
    coef = 1.0

    E_ia = FermionOperator(term,coef)

    return E_ia

def get_pair_excite(i_spatial,a_spatial):
    """
    Read in two spatial orbitals indexing integers i and a and return
    E_ia^aa * E_ib^ab
    """

    ia = 2*i_spatial
    aa = 2*a_spatial
    ib = ia + 1
    ab = aa + 1
    E_ia_aa = get_E_ia(ia,aa)
    E_ib_ab = get_E_ia(ib,ab)

   #print(E_ia_aa,E_ib_ab,E_ia_aa*E_ib_ab)

    return E_ia_aa*E_ib_ab

def print_matrix(matrix,n_per_group=6):

    nrow = matrix.shape[0]
    ncolumn = matrix.shape[1]

    ngroup = ncolumn // n_per_group
    nleft = ncolumn - ngroup*n_per_group

    for igroup in range(ngroup):
        imin = igroup*n_per_group
        imax = imin + n_per_group
        for row in matrix[:,imin:imax]:
            print(" ".join(f"{num:12.6f}" for num in row))

        print("")

    if nleft > 0:
        if ngroup == 0:
            imin = 0
        else:
            imin = imax
        imax = ncolumn
        for row in matrix[:,imin:imax]:
            print(" ".join(f"{num:12.6f}" for num in row))

        print("")

def print_eigen_solution(eigen_values,eigen_vectors):

    nsolut = len(eigen_values)
    n_per_group = 5
    ngroup = nsolut // n_per_group
    nleft = nsolut - ngroup*n_per_group
   #print(nsolut,ngroup,nleft)
    for igroup in range(ngroup):
        imin = igroup*n_per_group
        imax = imin + n_per_group
        print(" ".join(f"{num:12.6f}" for num in eigen_values[imin:imax]))
        print("")

        for row in eigen_vectors[:,imin:imax]:
            print(" ".join(f"{num:12.6f}" for num in row))

        print("")

    if nleft > 0:
        if ngroup == 0:
            imin = 0
        else:
            imin = imax
        imax = nsolut
        print(" ".join(f"{num:12.6f}" for num in eigen_values[imin:imax]))
        print("")

        for row in eigen_vectors[:,imin:imax]:
            print(" ".join(f"{num:12.6f}" for num in row))

        print("")

def make_iapair_genmat_fast(
    list_iapair: List[List[List[int]]],
    list_basis: List[Any],
    list_iapair_st_pairs: List[List[Any]],
    debug: bool = False,
) -> List[csr_matrix]:
    """Build each pair's antisymmetric excitation generator, in the CSF basis."""
    if debug: print('\nIn make_iapair_genmat_fast')

    n_basis = len(list_basis)

    if debug:
        print('list_iapair in make_iapair_genmat_fast')
        for item in list_iapair:
            print(item)

    list_genmat = []
    for ipairs, pairs in enumerate(list_iapair):  # one genmat per (grouped) ia pair
       #if len(pairs) > 2:
       #    print(pairs)
       #    print(f'Now the fast code only supports axial symmetr with degeneracy <= 2. Bombing out!')
       #    sys.exit()
        genmat = csr_matrix((n_basis,n_basis))
        for pair in pairs:
            lfound = False
            for item in list_iapair_st_pairs:  # find states this ia pair connects
                if item[0] == pair:
                    lfound = True
                    states_coupled = item[1:]
                    break
           #if not lfound:
           #    print(f'{pair} not found in list_iapair_st_pairs:')
           #    for item in list_iapair_st_pairs:
           #        print(item)
           #    print('Bombing out!')
           #    sys.exit()
           #lfound = False is very normal. The mp2 ia pair may involve SOMO in the states.
           #So, we simply continue to the next mp2 pair
            if not lfound: continue
            if debug:
                print(f'The following state pairs: {states_coupled}')
                print(f'are coupled by pair excitations {pair}')
            for states_pair in states_coupled:
                state_high = states_pair[0]
                state_low  = states_pair[1]
                if state_high <= state_low:
                    print(f'state_high <= state_low, {states_pair}. Bombing out!')
                    sys.exit()
                genmat[state_high,state_low ] =  1.0  # antisymmetric: +1 above, -1 below diagonal
                genmat[state_low ,state_high] = -1.0

            if debug:
                print(f'genmat for exxcitation pair {pair}')
                print(genmat)

       #genmat_sq = genmat@genmat
       #eigval,eigvec = np.linalg.eigh(genmat_sq.toarray())
       #dnorm_fact = -min(eigval)
       #if dnorm_fact > 1.0:
       #    dnorm_fact = np.sqrt(dnorm_fact)
       #    genmat_normalized = genmat / dnorm_fact
       #else:
       #    genmat_normalized = genmat

       #genmat_sq = genmat_normalized@genmat_normalized
       #eigval,eigvec = np.linalg.eigh(genmat_sq.toarray())
       #print(f'ipairs: {ipairs}, pairs: {pairs}')
       #print(f'eigenvalues of genmat_normalized^2: {eigval}')
       #if len(pairs) == 1:
       #    genmat_cube = genmat@genmat@genmat
       #    assert np.isclose(scipy.sparse.linalg.norm(genmat_cube + genmat),0.0)
       #if len(pairs) == 2 and (pairs[0][0] == pairs[1][0] or pairs[0][1] == pairs[1][1]):
       #    genmat_normalized = genmat / np.sqrt(2.0)
       #    genmat_cube = genmat_normalized@genmat_normalized@genmat_normalized
       #    if not np.isclose(scipy.sparse.linalg.norm(genmat_cube + genmat_normalized),0.0):
       #        print(f'{pairs} does not pass the genmat^3 = genmat test')
       #        print('genmat:')
       #        print_matrix(genmat_normalized.toarray())
       #        print('genmat^3:')
       #        print_matrix(genmat_cube.toarray())
       #        sys.exit()
        

        list_genmat.append(genmat)

    if debug:
        list_genmat_check = make_iapair_genmat(list_iapair,list_basis)
        for ii,genmat_check in enumerate(list_genmat_check):
            genmat_sparse = list_genmat[ii]
            genmat_check_sparse = csr_matrix(genmat_check)
            norm_diff = scipy.sparse.linalg.norm(genmat_sparse - genmat_check_sparse)
            if not np.isclose(norm_diff,0.0):
                print(f'Not identical genmats for {list_iapair[ii]}')
                print('genmat_sparse:')
                print(genmat_sparse)
                print('genmat_check_sparse:')
                print(genmat_check_sparse)
                print('Bombing out!')
                sys.exit()

    return list_genmat

def make_Umat_decomp_genmat(list_genmat,list_ampld,debug=False):
    """
    Construct U matrix using decomposed genmats
    """

    if debug: print('\nIn make_Umat_decomp_genmat')

    if len(list_genmat) != len(list_ampld):
        print('Inconsistent dimensios in list_genmat and list_ampld: {len(list_genmat),len(list_ampld)}')
        sys.exit()
    for ii, decomp_genmat in enumerate(list_genmat):
        [list_unique_eigval,list_prj_genmat,eigvec,list_start_end_ind] = decomp_genmat
        theta = list_ampld[ii]
        Umat_1theta = make_analytical_U_decomp_genmat(theta,list_unique_eigval,list_prj_genmat,eigvec,list_start_end_ind)
        if ii == 0:
            Umat = Umat_1theta
        else:
            Umat = Umat_1theta@Umat

   #if debug:
   #   #print(f'Umat obtained in make_Umat_decomp_genmat')
   #   #print_matrix(Umat.toarray())
   #    det_Umat = sparse_det(Umat)
   #    if not np.isclose(det_Umat,1.0):
   #        print('Determinant of U is not 1: {det_Umat}')
   #        sys.exit()
        

    return Umat

def make_Umat_decomp_genmat_joblib(list_genmat,list_ampld,nparal,debug=False):
    """
    A joblib parallel version of make_Umat_decomp_genmat
    """

    n_theta = len(list_ampld)
    def make_Umat_for_one_decomp_genmat(igenmat,list_genmat,list_ampld):
        [list_unique_eigval,list_prj_genmat,eigvec,list_start_end_ind] = list_genmat[igenmat]
        theta = list_ampld[igenmat]
        Umat_1theta = make_analytical_U_decomp_genmat(theta,list_unique_eigval,list_prj_genmat,eigvec,list_start_end_ind)
        return Umat_1theta

    list_Umat_1theta = Parallel(n_jobs=nparal)(delayed(make_Umat_for_one_decomp_genmat)(ii,list_genmat,list_ampld) for ii in range(n_theta))
    Umat = list_Umat_1theta[0]
    for Umat_1theta in list_Umat_1theta[1:]:
        Umat = Umat_1theta@Umat

    return Umat

def make_analytical_U_decomp_genmat(theta,list_unique_eigval,list_prj_genmat,eigvec,list_start_end_ind):
    """
    Make exp(theta*genmat) using decomposed genmat
    """

    ndim = eigvec.shape[0]
    exp_genmat_anl = csr_matrix((ndim,ndim))
    for ival, unival in enumerate(list_unique_eigval):
        [istart, iend] = list_start_end_ind[ival]
        sub_eigvec = eigvec[:,istart:iend+1]
        sub_eigvec = csr_matrix(sub_eigvec)
        prj_genmat = list_prj_genmat[ival]
        if np.isclose(unival,0.0):
            assert np.isclose(scipy.sparse.linalg.norm(prj_genmat),0.0)
            exp_genmat_anl += sub_eigvec @ sub_eigvec.transpose()
        else:
            ndim_sub = prj_genmat.shape[0]
            sub_expgenmat = scipy.sparse.identity(ndim_sub,format="csr")
            sub_expgenmat += prj_genmat*np.sin(np.sqrt(-unival)*theta)
            sub_expgenmat -= prj_genmat@prj_genmat*(np.cos(np.sqrt(-unival)*theta)-1.0)
            sub_expgenmat_numrc = scipy.linalg.expm(np.sqrt(-unival)*theta*prj_genmat.toarray())
            exp_genmat_anl += sub_eigvec@sub_expgenmat@sub_eigvec.transpose()

    return exp_genmat_anl

def make_and_apply_U_matrix(list_genmat,list_ampld,l_feedin_inivec=False,vec_feed_in=None,debug=False):
    """
    Given a list of generator matrices and the corresponding amplitudes,
    make the exponential matrix, U = prod_I exp (theta_I gen_I)
    """
    if debug: print('\nIn make_U_matrix')

    if debug:
        print(f'U amplitudes:')
        print(list_ampld)

    ndim = list_genmat[0].shape[0]
    expmat = np.eye(ndim)
    for ii, ampld in enumerate(list_ampld):
        genmat = list_genmat[ii].toarray()
        norm_genmat = scipy.sparse.linalg.norm(list_genmat[ii])
        if np.isclose(norm_genmat,0.0): continue
        if debug:
           #det_genmat = scipy.linalg.det(genmat)
           #if not np.isclose(det_genmat,0.0):
           #    print(f'genmat does not have a determiannt 1, {det_genmat}')
           #    print_matrix(genmat)
           #    print('Bombing out')
           #    sys.exit()
            norm_to_be_0 = np.linalg.norm(genmat + genmat.transpose())
            if not np.isclose(norm_to_be_0,0.0):
                print(f'genmat {ii} is not antisymmetric:')
                print_matrix(genmat)
                print('genmat + genmat.transpose')
                print_matrix(genmat + genmat.transpose())
                print('Bombing out!')
                sys.exit()
       #tic = time.perf_counter()
        expmat_one_theta = scipy.linalg.expm(ampld*genmat)
       #toc = time.perf_counter()
       #print(f'Time for numerical expmat calculation: {toc - tic}')
       #See whether we can use analytical formula for exp(G)
       #genmat_sparse = list_genmat[ii]
       #tic = time.perf_counter()
       #l_mat_power_equals_scaled_mat, scal_fac = mat_powers_equals_scaled_mat_2nd(genmat_sparse,3)
       #if l_mat_power_equals_scaled_mat:
       #    if scal_fac > 0.0:
       #        print('G^3 = s*G but with s positive: {scal_fac}. Bombing out!')
       #        sys.exit()
       #    else:
       #        genmat_normalized = np.sqrt(-1.0/scal_fac)*genmat_sparse
       #        if not mat_powers_equals_scaled_mat(genmat_normalized,3,-1.0):
       #            print(f'genmat_normalized does not pass mat_powers_equals_scaled_mat')
       #            sys.exit()
       #        scaled_theta = ampld*np.sqrt(-scal_fac)
       #        expmat_one_theta_analytic = np.sin(scaled_theta)*genmat_normalized -\
       #                                    (np.cos(scaled_theta) - 1.0)*genmat_normalized@genmat_normalized
       #        expmat_one_theta_analytic = scipy.sparse.identity(ndim) + expmat_one_theta_analytic
       #       #if not np.isclose(scipy.sparse.linalg.norm(expmat_one_theta_analytic - csr_matrix(expmat_one_theta)),0.0):
       #       #    print('Analytical expm test failed')
       #       #    print(scipy.sparse.linalg.norm(expmat_one_theta_analytic - csr_matrix(expmat_one_theta)))
       #       #    print(expmat_one_theta_analytic - csr_matrix(expmat_one_theta))
       #       #    sys.exit()
       #toc = time.perf_counter()
       #print(f'Time for analytical expmat calculation: {toc - tic}')
        det_expmat_one_theta = scipy.linalg.det(expmat_one_theta)
       #print(f'det_expmat_one_theta: {det_expmat_one_theta}, iampld: {ii}')
        if not np.isclose(det_expmat_one_theta,1.0):
            print(f'Exponentiation of one theta*genmat is not 1')
            print(f'theta = {ampld}')
            print(f'genmat dimension: {ndim}')
            for i in range(ndim):
                for j in range(i,ndim):
                    if not np.isclose(genmat[i,j],-genmat[j,i]):
                        print('The genmat is not an antisymmetric matrix')
                        print(f'{i,j,genmat[i,j],genmat[j,i]}')
            sys.exit()
        expmat = expmat_one_theta@expmat
       #expmat = scipy.linalg.expm(ampld*genmat)@expmat
       #if debug:
       #    print(f'genmat {ii}')
       #    print_matrix(genmat)
       #    print('\nUpdated U')
       #    print_matrix(expmat)
    
   #det_expmat = scipy.linalg.det(expmat)
   #if not np.isclose(det_expmat,1.0):
   #    print(f'expmat does not have a determinant 1, {det_expmat}')
   #    print(f'Shape of expmt: {expmat.shape}')
   #   #print_matrix(expmat)
   #    print('Bombing out')
   #    sys.exit()
   #   #print('Continue without bombing out. The resultant vector will be normalized')
   #The determinant test above is turned off because determinant may not be accurately
   #claculated for large dimension square matrix
    zero_matrix = expmat@expmat.transpose() - np.eye(ndim)
    resid_norm = np.linalg.norm(zero_matrix)
    if not np.isclose(resid_norm,0.0):
        print(f'expmat is not orthogonal. Residule norm: {resid_norm}. Bombing out!')
        sys.exit()

    if not l_feedin_inivec:
        vec_x_by_U = np.zeros([ndim])
        vec_x_by_U[0] = 1.0
    else:
        vec_x_by_U = vec_feed_in

    U_x_vec = expmat@vec_x_by_U
    if debug:
        print(f'U mat in make_and_apply_u_matrix')
        print_matrix(expmat)

   #Normalize U_x_vec in case expmat's determinant is far away from 1
    U_x_vec = U_x_vec / np.linalg.norm(U_x_vec)

    if debug:
        print(f'U_x_vec: {U_x_vec}')

    return expmat,U_x_vec
        
def make_iapair_genmat(list_iapair,list_basis):
    """
    Create the generator matrices for Tiiaa_00 operators
    for a multi-electronic basis set
    """

    list_genmat = []
    n_basis = len(list_basis)
   #print(f'n_basis = {n_basis}')
    for iampld in range(len(list_iapair)):
       #print(iampld,list_iapair[iampld])
        ex_op = FermionOperator()
        for ia_pair in list_iapair[iampld]:
            i = ia_pair[0]
            a = ia_pair[1]
            Tiiaa_00 = get_Tiiaa_00(i,a)
            ex_op += Tiiaa_00

        generator_matrix = np.zeros([n_basis,n_basis])
        for ibasis,basis_bra in enumerate(list_basis):
            SDs_bra   = basis_bra[0]
            coefs_bra = basis_bra[2]
            for jbasis in range(ibasis+1,n_basis):
                basis_ket = list_basis[jbasis]
                SDs_ket   = basis_ket[0]
                coefs_ket = basis_ket[2]

                dsum = 0.0
                for iSD_bra in range(len(SDs_bra)):
                    onl = SDs_bra[iSD_bra]
                    coefl = coefs_bra[iSD_bra]
                    for jSD_ket in range(len(SDs_ket)):
                        onr = SDs_ket[jSD_ket]
                        coefr = coefs_ket[jSD_ket]
                        dsum += coefl*coefr*braket_tz(onl,onr,ex_op)

                generator_matrix[ibasis,jbasis] =  dsum
                generator_matrix[jbasis,ibasis] = -dsum

       #print(f'\ngenmat {iampld}:')
       #print_matrix(generator_matrix)
       #norm_genmat = np.linalg.norm(generator_matrix)
       #print(f'norm of genmat {iampld}: {norm_genmat}')

        list_genmat.append(generator_matrix)

    return list_genmat

def pair_combinations_without_repeated_orbital_sets(pair_combinations: List[Tuple[Any, ...]]) -> List[Tuple[Any, ...]]:
    """Pair combinations in order, without one whose hole and particle sets equal an earlier combination's, or that
    repeats a hole or a particle. One hash lookup per combination; the earlier scan compared it with all earlier ones."""
    first_position_of_combination: dict = {}
    first_position_of_orbital_sets: dict = {}
    kept_combinations = []
    for position, combination in enumerate(pair_combinations):
        holes = [pair[0] for pair in combination]
        particles = [pair[1] for pair in combination]
        # list.index found the first equal combination: the comparison ran over combinations before that one
        first_equal_position = first_position_of_combination.setdefault(
            tuple((type(pair), tuple(pair)) for pair in combination), position)
        # two_lists_with_same_contents: same length and the same members, multiplicities ignored
        orbital_sets = (len(holes), frozenset(holes), len(particles), frozenset(particles))
        if first_position_of_orbital_sets.setdefault(orbital_sets, position) < first_equal_position:
            continue
        if len(set(holes)) < len(holes) or len(set(particles)) < len(particles):
            continue
        kept_combinations.append(combination)
    return kept_combinations

def open_shells_of_the_reference(list_ref_SD: List[np.ndarray]) -> List[Any]:
    """Singly occupied spatial orbitals of a state's determinants; exits if they differ in spatial occupation."""
    n_spatialmo = len(list_ref_SD[0]) // 2
    on_spatialmo = list_ref_SD[0][0:2*n_spatialmo:2] + list_ref_SD[0][1:2*n_spatialmo:2]
    for on in list_ref_SD:  # every determinant must share one spatial occupation
        if not np.allclose(on_spatialmo, on[0:2*n_spatialmo:2] + on[1:2*n_spatialmo:2], atol=1e-14):
            print(f'Inconsistent occupancies of spatial orbitals in a state')
            print(on_spatialmo)
            print(on)
            print('bombing out')
            sys.exit()
    return list(np.where(on_spatialmo == 1.0)[0])

def pair_enters_the_excitation_space(ia_pair: List[Any], list_somo: List[Any], list_orb_exclude: List[Any],
                                     occupation_of_orbital: Any) -> bool:
    """make_pair_ex_space_fast's rule: no open shell, no excluded orbital, and the pair's occupations sum to 2."""
    l_include = True
    nocc_pair = 0.0
    for orb in ia_pair:
        if orb in list_somo: l_include = False
        if orb in list_orb_exclude: l_include = False
        nocc_pair += occupation_of_orbital(orb)
    if not np.isclose(nocc_pair, 2.0, atol=1e-14): l_include = False
    return l_include

def make_pair_ex_space_fast(
    list_ref_SD: List[np.ndarray],
    list_ref_idx: List[int],
    list_ref_coef: np.ndarray,
    mp2_ia_pair: List[List[int]],
    list_orb_exclude: List[int] = [],
    debug: bool = False,
) -> Tuple[List[List[Any]], List[List[Any]]]:
    """Build the CSF's excitation basis: reference plus k-fold pair excitations."""

    if debug: print('\nIn make_pair_ex_space_fast')

    list_somo = open_shells_of_the_reference(list_ref_SD)
    if debug: print(f'SOMO whose occupancies remain in excitations: {list_somo}')

    def occupation_of_orbital(orb: Any) -> float:
        return nocc_spatial_orb_LCSD(list_ref_SD, list_ref_coef, orb)

    pair_included = [ia_pair for ia_pair in mp2_ia_pair
                     if pair_enters_the_excitation_space(ia_pair, list_somo, list_orb_exclude, occupation_of_orbital)]


    sorted_pair = sorted(pair_included, key=lambda x: x[0])[::-1]  # by hole index, descending
    if debug:
        print(f'ia_pair included in make_pair_ex_space_fast: {sorted_pair}')


    list_dmo = []
    list_vmo = []
    for ia_pair in sorted_pair:  # distinct hole/particle orbitals in use
        dmo, vmo = ia_pair[0], ia_pair[1]
        if dmo not in list_dmo: list_dmo.append(dmo)
        if vmo not in list_vmo: list_vmo.append(vmo)

    max_nex = min(len(list_dmo),len(list_vmo))  # highest simultaneous-excitation fold possible
    if debug:
        print(f'List of doubly occupied orbitals included: {list_dmo}')
        print(f'List of virtual         orbitals included: {list_vmo}')
        print(f'maximum pair excitation foldness: {max_nex}')

   #Group the ia pairs based on their occupied orbitals (i.e. by hole orbital)
    list_grouped_pairs_by_dmo = []
    for dmo in list_dmo:
        list_pair_1_dmo = []
        for pair in sorted_pair:
            if pair[0] == dmo:
                if debug: print(f'Adding {pair} to list')
                list_pair_1_dmo.append(pair)
        if debug: print(list_pair_1_dmo)
        list_grouped_pairs_by_dmo.append(list_pair_1_dmo)

    if debug: print(list_grouped_pairs_by_dmo)
    

    list_collected_ex = []
    for nex in range(1,max_nex+1):  # every nex-fold simultaneous pair-excitation combo
        list_ex_one_ex_level = []
        comb_occ = list(combinations(list_dmo,nex))
        comb_vir = list(combinations(list_vmo,nex))
        if debug:
            print(f'Combinations of occupied spatial orbitals:')
            print(comb_occ)
            print(f'Combinations of virtual  spatial orbitals:')
            print(comb_vir)
        for occmo_list in comb_occ:
            if debug: print(f'occmo_list: {occmo_list}')
            list_dmo_group = []
            for dmo in [*occmo_list]:
                idmo_group = np.where(np.array(list_dmo) == dmo)[0][0]
                list_dmo_group.append(idmo_group)
            if debug: print(f'list_dmo_group: {list_dmo_group}')
            list_tmp = []
            for ii, dmo_group in enumerate(list_dmo_group):
                list_tmp.append(list_grouped_pairs_by_dmo[dmo_group])
             
            if debug: print(f'list_tmp: {list_tmp}')
            list_tmp = list(itertools.product(*list_tmp))
            if debug: print(f'list_tmp: {list_tmp}')
            # e.g. ([3, 6], [2, 5]) goes when ([3, 5], [2, 6]) came first: same holes, same particles
            list_tmp = pair_combinations_without_repeated_orbital_sets(list_tmp)
            if debug: print(f'list_tmp after removals: {list_tmp}')
            list_tmp = np.array(list_tmp).tolist()
            if debug: print(f'list_tmp after conversion to list of list: {list_tmp}')
            list_ex_one_ex_level.extend(list_tmp)
        list_collected_ex.append(list_ex_one_ex_level)

    ndim_pair_ex = 0
    for nex in range(1,max_nex+1):
        if debug: 
            print(f'Combinations of {nex} dmo to {nex} vmo mp2 excitations:')
            print(list_collected_ex[nex-1])
        ndim_pair_ex += len(list_collected_ex[nex-1])

    if debug: print(f'\nTotal # of multiple pair excitations: {ndim_pair_ex}')
    ndim_ex_space = ndim_pair_ex + 1 # +1 to include the reference state as the 0th element in list_ex_space

    list_ex_space = [[list_ref_SD,list_ref_idx,list_ref_coef]]  # state 0: unexcited reference
    for nex in range(1,max_nex+1):
        list_one_ex_level = list_collected_ex[nex-1]
        for pair_comb in list_one_ex_level:
            l_skip = False
            if debug: print(f'pair_comb: {pair_comb}')
            list_ex_SD = copy.deepcopy(list_ref_SD)
            list_ex_coef = copy.deepcopy(list_ref_coef)
           #print(f'list_ex_SD: {list_ex_SD}')
           #print(f'list_ref_SD: {list_ref_SD}')
            for pair in pair_comb:  # apply this pair's excitation to every determinant
                dmo, vmo = pair[0],pair[1]
                dmoa, dmob,vmoa, vmob = 2*dmo, 2*dmo+1, 2*vmo, 2*vmo+1
                l_reverse_pair = False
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
                        l_reverse_pair = True

                    if l_skip: break
                if l_skip: break
                if l_reverse_pair:
                    list_ex_coef *= -1.0  # vmo->dmo direction flips the CSF's sign, once per pair
            list_ex_idx = []
            for onvec in list_ex_SD:
                list_ex_idx.append(get_on_idx(onvec))
            list_ex_space.append([list_ex_SD,list_ex_idx,list_ex_coef])
           #print(f'list_ex_SD: {list_ex_SD}')

   #Check whether the same space is generated by explicit excitations
    if debug:
        icount = 0
        for nex in range(1,max_nex+1):
            list_one_ex_level = list_collected_ex[nex-1]
            for pair_comb in list_one_ex_level:
               #icount += 1
                ex_op = FermionOperator('')
                for pair in pair_comb:
                    dmo, vmo = pair[0],pair[1]
                    E_pair_ia = get_pair_excite(dmo,vmo)
                    D_pair_ia = get_pair_excite(vmo,dmo)
                   #ex_op *= E_pair_ia
                    ex_op *= (E_pair_ia - D_pair_ia)

                on_list_post_ex, idx_list_post_ex,coef_list_post_ex = \
                    op_action_tz_remove_0coef(ex_op,list_ref_SD,list_ref_idx,list_ref_coef)
                if len(on_list_post_ex) == 0: continue
                icount += 1
                list_SD_tmp = list_ex_space[icount][0]
                list_idx_tmp = list_ex_space[icount][1]
                list_coef_tmp = list_ex_space[icount][2]
                lbomb = False
                if len(list_SD_tmp) != len(on_list_post_ex): lbomb = True
                for ii, onvec in enumerate(list_SD_tmp):
                    if not np.isclose(np.linalg.norm(onvec - on_list_post_ex[ii]),0.0): lbomb = True
                    if list_idx_tmp[ii] != idx_list_post_ex[ii]: lbomb = True
                if not np.isclose(np.linalg.norm(list_coef_tmp - coef_list_post_ex),0.0): lbomb = True
                if lbomb:
                    print('\nInconsistent list of SDs from manual excitations and ex_op')
                    print(f'pair combination: {pair_comb}')
                    print(list_SD_tmp)
                    print(on_list_post_ex)
                    print('Bombing out')
                    sys.exit()

    return list_ex_space, list_collected_ex
            

def _clip_near_degenerate_amplitude(ampld, denominator, thrsh, label, i, a):
    """
    Shared near-degeneracy guard for prepare_mp2_amplitudes_actmo and
    prepare_en_amplitudes_actmo: ampld is used directly as a rotation angle
    downstream (not passed through arctan), so a small-but-nonzero
    denominator can otherwise blow it up arbitrarily. Returns ampld
    unchanged when |denominator| >= thrsh.
    """
    if abs(denominator) >= thrsh:
        return ampld
    clipped_ampld = np.sign(ampld) * min(abs(ampld), 0.25*np.pi)
    print(f'WARNING: near-degenerate {label} pair i={i} a={a} '
          f'deltaE={denominator:.6e} thrsh={thrsh:.1e} '
          f'ampld_raw={ampld:.6f} ampld_clipped={clipped_ampld:.6f}')
    return clipped_ampld

def prepare_mp2_amplitudes_actmo(hole_upbound,part_lowbound,orbene,tbt,l_no_sym=False,debug=False,
                                  near_degenerate_thrsh=1e-5):
    """
    Prepare MP2 amplitudes and correlation energies for interaction pairs (i,a).
    
    IMPORTANT: Despite the confusing parameter names, this function generates ia pairs where:
    - i (hole orbital): ranges from 0 to hole_upbound (INCLUSIVE)
      * In practice: hole_upbound = actmo_end (highest active orbital index)
      * So i can be ANY orbital from 0 up to and including the highest active orbital
      * This includes: core orbitals (0 to actmo_start-1) AND active orbitals (actmo_start to actmo_end)
    
    - a (particle orbital): ranges from part_lowbound to nmo-1 (INCLUSIVE)  
      * In practice: part_lowbound = actmo_start (lowest active orbital index)
      * So a can be ANY orbital from the lowest active orbital to the highest virtual orbital
      * This includes: active orbitals (actmo_start to actmo_end) AND virtual orbitals (actmo_end+1 to nmo-1)

      So, in practice, So the ia pairs include:
        Core → Active excitations (i in core, a in active space)
        Core → Virtual excitations (i in core, a in virtual space)
        Active → Virtual excitations (i in active, a in virtual space)
        Some Active → Active excitations (i < a within active space)
        
    Parameters:
    ----------
    hole_upbound : int
        Highest orbital index that can serve as a hole (usually actmo_end)
    part_lowbound : int  
        Lowest orbital index that can serve as a particle (usually actmo_start)
    orbene : array
        Orbital energies
    tbt : array
        Two-body integrals in spin-orbital basis
    l_no_sym : bool
        Handle degenerate orbital pairs specially
    debug : bool
        Print debugging information
    near_degenerate_thrsh : float
        Orbital pairs with 0 < abs(orbene[i]-orbene[a]) < near_degenerate_thrsh (Hartree)
        get their amplitude clipped to sign(ampld)*min(abs(ampld), 0.25*pi) instead of the
        raw numerator/denominator ratio, since a small-but-nonzero denominator can otherwise
        produce an arbitrarily large amplitude (used downstream as a rotation angle, where
        nothing else in the pipeline bounds its magnitude). A warning is printed whenever this
        fires so callers (e.g. parameter_sweep_naive_grid_search.py) can pick it up from stdout.

    Returns:
    --------
    mp2_ampld_list : list
        MP2 amplitudes for each ia pair
    mp2_Ecorr_list : list  
        MP2 correlation energies for each ia pair
    ia_pair_list : list
        List of [i,a] orbital pairs
    """

    ia_pair_list = []
    mp2_ampld_list = []
    mp2_Ecorr_list = []
    nmo = len(orbene)

    # Generate all possible ia pairs
    for i in range(hole_upbound+1):        # i: hole orbital (0 to hole_upbound, inclusive)
        for a in range(part_lowbound,nmo): # a: particle orbital (part_lowbound to nmo-1, inclusive)
            if i >= a: continue            # Skip if hole index >= particle index (ensures proper excitation direction)
            
            denominator = orbene[i] - orbene[a]  # Energy difference (should be negative for excitation)
            numerator = tbt[2*a,2*a,2*i,2*i]    # Two-electron integral <aa||ii>
            
            if debug:
                print(f'Pair ({i},{a}): E_i={orbene[i]:.4f}, E_a={orbene[a]:.4f}, '
                      f'ΔE={denominator:.4f}, integral={numerator:.4f}, amplitude={numerator/denominator:.4f}')
                
            if np.isclose(denominator,0.0):
                # Handle degenerate orbitals (same energy)
                if l_no_sym:
                    mp2_ampld_list.append(0.25*np.pi)
                    mp2_Ecorr_list.append(-1.0) # Placeholder value to avoid singularity
                    print(f'Degenerate pair ({i},{a}): using hard-coded values')
                    ia_pair_list.append([i,a])
                    continue   # <<-- IMPORTANT: skip the division for this pair
                else:
                    # Skip degenerate pairs when symmetry is handled elsewhere
                    continue
                    
            ampld = numerator/denominator
            ampld = _clip_near_degenerate_amplitude(ampld, denominator, near_degenerate_thrsh, 'MP2', i, a)
            ia_pair_list.append([i,a])
            Ecorr_1pair = (2.0*numerator)**2/(2.0*denominator) # MP2 correlation energy for this pair
            mp2_ampld_list.append(ampld)
            mp2_Ecorr_list.append(Ecorr_1pair)

    assert len(mp2_ampld_list) == len(mp2_Ecorr_list)
    assert len(mp2_ampld_list) == len(ia_pair_list)

    return mp2_ampld_list,mp2_Ecorr_list,ia_pair_list

def sort_mp2_amplitudes(mp2_ampld_list,mp2_Ecorr_list,ia_pair_list,debug=False):
    """
    Sort the mp2 amplitudes and correspondingly reorder the list of mp2 correlation 
    energies and i a orbital pairs
    """

   #zipped_list = zip(mp2_ampld_list,ia_pair_list,mp2_Ecorr_list)
   #if debug:  print(list(zipped_list))
    sorted_ampld_list, sorted_ia_pair_list,sorted_Ecorr_list  = zip(*sorted(zip(mp2_ampld_list,ia_pair_list,mp2_Ecorr_list)))
   #sorted_ampld_list, sorted_ia_pair_list,sorted_Ecorr_list = zip(*zipped_list)
    sorted_ampld_list = list(sorted_ampld_list)
    sorted_ia_pair_list = list(sorted_ia_pair_list)
    sorted_Ecorr_list = list(sorted_Ecorr_list)
    if debug:
        print('Sorted mp2 amplitudes')
        print(sorted_ampld_list)
        print('Correspondingly reordered orbital pairs')
        print(sorted_ia_pair_list)
        print('Correspondingly reordered mp2 correlation energies')
        print(sorted_Ecorr_list)

    return sorted_ampld_list, sorted_ia_pair_list, sorted_Ecorr_list

def build_closed_shell_onvec(n_spatialmo, nelec):
    """
    Spin-orbital occupation vector of the closed-shell (seniority-0) Aufbau
    determinant: the lowest nelec//2 spatial orbitals doubly occupied,
    everything above empty.

    This is the only reference prepare_en_amplitudes_actmo is wired up with
    today. EXTENSION POINT (beyond closed-shell): dressing an open-shell or
    higher-seniority CSF correctly needs an onvec_ref that reflects *that*
    CSF's own occupation (e.g. built from its SOMO/DMO pattern) instead of
    this single global vector, since prepare_en_amplitudes_actmo only proposes
    (i,a) pairs where i is occupied / a is empty in whatever onvec_ref it is
    given. prepare_en_amplitudes_actmo's own signature already takes onvec_ref
    as a plain argument, so it needs no change -- but its caller,
    prepare_grouped_ia_pair_amplitudes, is currently invoked once per whole
    list_CSF batch with one shared onvec_ref/pair pool (see
    UCSFs_from_pair_amplitudes / ucsfs_from_avo in main.py). Per-CSF
    references would mean calling it once
    per CSF instead, inside their loops -- a contained but real restructuring,
    not a one-line swap.
    """
    if nelec % 2 != 0:
        raise ValueError(
            f"build_closed_shell_onvec requires a closed-shell (even) electron "
            f"count, got nelec={nelec}")
    onvec_ref = np.zeros(2 * n_spatialmo)
    onvec_ref[0:nelec] = 1.0
    return onvec_ref

def prepare_en_amplitudes_actmo(hole_upbound,
                                part_lowbound,
                                Enuc, obt, tbt,
                                onvec_ref,
                                l_no_sym=False, debug=False,
                                near_degenerate_thrsh=1e-5):
    """
    Epstein-Nesbet amplitudes for paired double excitations i -> a.

    Same output signature as prepare_mp2_amplitudes_actmo:
      (ampld_list, Ecorr_list, ia_pair_list)

    No orbital energies needed. The reference determinant onvec_ref
    (spin-orbital occupation vector) defines the diagonal energies
    via exact Slater-Condon rules, and only pairs where i is doubly
    occupied and a is empty *in onvec_ref* are proposed -- unlike
    prepare_mp2_amplitudes_actmo, which sweeps every i<a in range
    regardless of occupation. See build_closed_shell_onvec's docstring
    for what that means for CSFs whose occupation differs from onvec_ref.

    Parameters
    ----------
    hole_upbound : int
        Highest spatial orbital index that can be a hole.
    part_lowbound : int
        Lowest spatial orbital index that can be a particle.
    Enuc : float
        Nuclear (core) energy.
    obt : ndarray, shape (2*nmo, 2*nmo)
        One-body integrals in spin-orbital physicist notation.
    tbt : ndarray, shape (2*nmo,)*4
        Two-body integrals in spin-orbital physicist notation (with 1/2 absorbed).
    onvec_ref : ndarray, shape (2*nmo,)
        Spin-orbital occupation vector of the reference determinant.
    near_degenerate_thrsh : float
        Mirrors prepare_mp2_amplitudes_actmo's clipping: when
        0 < |E_ref-E_ia| < near_degenerate_thrsh, the amplitude used as a
        rotation angle downstream is clipped to sign(ampld)*min(|ampld|,
        0.25*pi). Ecorr always reports the true, unclipped second-order
        pair energy.
    """
    if onvec_ref is None:
        raise ValueError(
            "prepare_en_amplitudes_actmo requires onvec_ref (got None) -- e.g. "
            "build_closed_shell_onvec(n_spatialmo, nelec)")

    nmo = obt.shape[0] // 2
    ia_pair_list = []
    ampld_list = []
    Ecorr_list = []

    # Reference diagonal energy (computed once)
    E_ref = Helm_between_SDs(Enuc, obt, tbt, onvec_ref, onvec_ref, lrdm=False)

    for i in range(hole_upbound + 1):
        for a in range(part_lowbound, nmo):
            if i >= a:
                continue
            # Check that spatial orbital i is doubly occupied in the reference
            if onvec_ref[2*i] < 0.5 or onvec_ref[2*i+1] < 0.5:
                continue
            # Check that spatial orbital a is empty in the reference
            if onvec_ref[2*a] > 0.5 or onvec_ref[2*a+1] > 0.5:
                continue

            # Build the excited determinant
            onvec_ia = onvec_ref.copy()
            onvec_ia[2*i]   = 0.0
            onvec_ia[2*i+1] = 0.0
            onvec_ia[2*a]   = 1.0
            onvec_ia[2*a+1] = 1.0

            E_ia = Helm_between_SDs(Enuc, obt, tbt, onvec_ia, onvec_ia, lrdm=False)
            H_ia = Helm_between_SDs(Enuc, obt, tbt, onvec_ref, onvec_ia, lrdm=False)

            denominator = E_ref - E_ia
            if np.isclose(denominator, 0.0):
                if l_no_sym:
                    ampld_list.append(0.25 * np.pi)
                    Ecorr_list.append(-1.0)
                    ia_pair_list.append([i, a])
                continue

            ampld = H_ia / denominator
            Ecorr_1pair = H_ia * ampld  # true (uncapped) EN second-order pair energy
            ampld = _clip_near_degenerate_amplitude(ampld, denominator, near_degenerate_thrsh, 'EN', i, a)
            ia_pair_list.append([i, a])
            ampld_list.append(ampld)
            Ecorr_list.append(Ecorr_1pair)

    return ampld_list, Ecorr_list, ia_pair_list

def prepare_grouped_ia_pair_amplitudes(
    pair_amplitude_source: str,
    actmo_start: int,
    actmo_end: int,
    Enuc: float,
    obt: np.ndarray,
    tbt: np.ndarray,
    orbene: np.ndarray,
    onvec_ref: np.ndarray,
    mp2_ampld_thrsh: float,
    list_act_orb: List[int],
) -> Tuple[List[float], List[Tuple[int, int]], List[float]]:
    """
    Generate and threshold the (i,a) pair amplitudes shared by
    UCSFs_from_pair_amplitudes and ucsfs_from_avo. `pair_amplitude_source`
    selects the physical model:

      "mp2": orbital-energy-denominator MP2 estimate (needs `orbene`).
      "en" : exact Epstein-Nesbet estimate relative to a single reference
             determinant (needs `onvec_ref`; see build_closed_shell_onvec's
             docstring for its closed-shell-only scope today). This drops a bunch of pairs that MP2 would propose, since it only proposes pairs where i is occupied and a is empty in the reference.
      "en-csf": uses the MP2 pool here, and re-derives the actual rotation
             angle per (CSF, i, a) later in per_csf_thetas.py. 

    Returns the sorted, small-amplitude-filtered (ampld, ia_pair, Ecorr), where ampld is the rotation angle for the pair, ia_pair is the (i,a) orbital pair, and Ecorr is the second-order correlation energy contribution from that pair. The lists are sorted by increasing ampld magnitude. The caller can then group them into degenerate
    lists; callers group them themselves (typically with l_no_groupping=True).
    """
    if pair_amplitude_source in ("mp2", "en-csf"):
        ampld_list, Ecorr_list, ia_pair_list = prepare_mp2_amplitudes_actmo(
            hole_upbound=actmo_end, part_lowbound=actmo_start,
            orbene=orbene, tbt=tbt, l_no_sym=True, debug=False)
    elif pair_amplitude_source == "en":
        ampld_list, Ecorr_list, ia_pair_list = prepare_en_amplitudes_actmo(
            hole_upbound=actmo_end, part_lowbound=actmo_start,
            Enuc=Enuc, obt=obt, tbt=tbt, onvec_ref=onvec_ref,
            l_no_sym=True, debug=False)
    elif pair_amplitude_source == "uniform":
        # they all just become pi/4
        ampld_list, Ecorr_list, ia_pair_list = prepare_mp2_amplitudes_actmo(
        hole_upbound=actmo_end, part_lowbound=actmo_start,
        orbene=orbene, tbt=tbt, l_no_sym=True, debug=False) # didn't want to reinvent the wheel to figure out which pairs are valid, so just use MP2 to get the pairs
        ampld_list = [0.25*np.pi] * len(ampld_list)  # but ofc the amplitudes need to get overridden to uniform
    else:
        raise ValueError(f"Unknown pair_amplitude_source: {pair_amplitude_source!r}")

    sorted_ampld, sorted_ia_pair, sorted_Ecorr = sort_mp2_amplitudes(
        ampld_list, Ecorr_list, ia_pair_list, False)

    if pair_amplitude_source == "en-csf":
        # Only pool membership matters; theta is re-derived per CSF.
        # Skip amplitude-magnitude pruning, which would be meaningless here.
        pass
    else:
        remove_mp2_amplitudes(sorted_ampld, sorted_ia_pair, sorted_Ecorr,
                              mp2_ampld_thrsh, list_act_orb=list_act_orb,
                              l_remove_actorb_pair=False)

    return sorted_ampld, sorted_ia_pair, sorted_Ecorr

def remove_mp2_amplitudes(sorted_ampld_list,sorted_ia_pair_list,sorted_Ecorr_list,small_thrsh,list_mo_exclud=[],list_act_orb=[],l_remove_actorb_pair=False):
    """             
    Remove the mp2 excitations whose amplitudes are smaller than the small_thrsh. When both i and a
    orbitals are in list_act_orb, the excitation is not removed, no matter how small the amplitude is.
    But if l_remove_actorb_pair = True, then the active orbita pairs will be removed.
    """         
                    
    n_ampld = len(sorted_ampld_list)
    list_l_remove = [False] * n_ampld
    list_removed_pair = []
    for i in range(n_ampld-1,-1,-1):
        [i_orb, a_orb] = sorted_ia_pair_list[i]
       #if i_orb in list_act_orb and a_orb in list_act_orb and not l_remove_actorb_pair: continue
        if abs(sorted_ampld_list[i]) < small_thrsh or\
          (i_orb in list_act_orb and a_orb in list_act_orb and l_remove_actorb_pair) or \
          (i_orb in list_mo_exclud or a_orb in list_mo_exclud):
            list_l_remove[i] = True
            list_removed_pair.append(sorted_ia_pair_list[i])
           #sorted_ampld_list.pop()
           #sorted_ia_pair_list.pop()
           #sorted_Ecorr_list.pop()
        if (i_orb in list_mo_exclud or a_orb in list_mo_exclud):
            print(f'Removing pair: {sorted_ia_pair_list[i]} for orbital in list_mo_exclud')

    # print(f'\nRemoved MP2 ia pairs:')
    # print(list_removed_pair)

    for i in range(n_ampld-1,-1,-1):
        if list_l_remove[i]:
            del sorted_ampld_list[i]
            del sorted_ia_pair_list[i]
            del sorted_Ecorr_list[i]

def group_mp2_amplitudes(sorted_ampld_list,sorted_ia_pair_list,sorted_Ecorr_list,l_no_groupping=False):
    """
    Group the sorted mp2 amplitudes. If some of them are degenerate, they are grouped together
    as one item. The orbital pairs and correation energies are also grouped correspondingly.
    
    """

    group_mp2_ampld = []
    group_mp2_iapair = []
    group_mp2_Ecorr = []
    pair_counted = []

    for i in range(len(sorted_ia_pair_list)):
        if i in pair_counted: continue
        group_mp2_ampld.append(sorted_ampld_list[i])
        pair_list_of_1_ampld = []
        Ecorr_list_of_1_ampld = []
        pair_list_of_1_ampld.append(sorted_ia_pair_list[i])
        Ecorr_list_of_1_ampld.append(sorted_Ecorr_list[i])
        pair_counted.append(i)
        if not l_no_groupping:
            for j in range(i+1,len(sorted_ia_pair_list)):
                if np.isclose(sorted_ampld_list[j],sorted_ampld_list[i]):
                    pair_list_of_1_ampld.append(sorted_ia_pair_list[j])
                    Ecorr_list_of_1_ampld.append(sorted_Ecorr_list[j])
                    pair_counted.append(j)
                else:
                    break

        group_mp2_iapair.append(pair_list_of_1_ampld)
        group_mp2_Ecorr.append(Ecorr_list_of_1_ampld)

    return group_mp2_ampld,group_mp2_iapair,group_mp2_Ecorr

def diff_spin(sigma_in):
    """
    Return a if sigma = b, and return b if sigma = a
    """

    if sigma_in == 'a':
        sigma_out = 'b'
    elif sigma_in == 'b':
        sigma_out = 'a'
    else:
        print('Unrecognized read in spin functions: {sigma_in}, neither a nor b')
        sys.exit()

    return sigma_out

def op_spin_flip(op,debug=False):
    """
    Read in an operator and flip all spin operators
    """

    if debug: print('in op_spin_flip')

    op_spinflip = FermionOperator()
    for component in op:
        if debug:
            print(f'component: {component}')
            print(f'component.terms: {component.terms}')

        for key,value in component.terms.items(): #There is only one item in component operator
            if debug: print(f'key,value:{key,value}')
            term_spinflip = ()
            for aadag  in key:
                ispin = aadag[0]
                iaction = aadag[1]
                if ispin % 2:
                    ispin_flip = ispin - 1
                else:
                    ispin_flip = ispin + 1
                aadag_spinflip = (ispin_flip,iaction)
               #print(aadag_spinflip)
               #term_spinflip.append(aadag_spinflip)
                term_spinflip += ((aadag_spinflip),)
               #print(term_spinflip)

            if debug: print(f'term_spinflip: {term_spinflip}')

        component_spinflip = FermionOperator(term_spinflip,value)
        if debug: print(f'Spin flipped component op: {component_spinflip}')
        op_spinflip += component_spinflip

    if debug:
        print(f'spin flipped operator: op_spin_flip')
        print(op_spinflip)

    return op_spinflip

def make_op_for_offdiag_U_1modiff(obt_phys,tbt_phys,list_rs,list_SOMO,list_same_spin_rs,list_diff_spin_rs,list_same_spin_sr,list_diff_spin_sr,list_2elcorr_SOMO,debug=False):
    """
    Read in the info to generate operator that have nonzero contributions to the matrix elements between
    the bra and ket spaces generated by pair excitations out of reference states differ by one spatial orbital, e.g.,
    <CSF_1|U^+ H U|CSF_ia>, <CSF_ia|U^+ H U|CSF_ib>, <CSF_ia|U^+ H U|CSF_ja>, etc.
    list_rs contains the two spatial orbital indices that reflect the difference between the bra and ket reference states.
    For <CSF_1|U^+ H U|CSF_ia>, list_rs = [i,a], as <CSF_1|a_isig^+ a_asig|CSF_ia> != 0.
    For <CSF_ia|U^+ H U|CSF_ib>, list_rs = [a,b], as <CSF_ia|a_asig^+ a_bsig|CSF_ib> != 0.
    """

    if debug: print('\nIn make_op_for_offdiag_U_1modiff')

    if len(list_rs) != 2 or list_rs[0] == list_rs[1]:
        print(f'Inappropriate list_rs {list_rs}, which should contain two different spatial mo indices.')
        print('Bombing out!')
        sys.exit()

    n_spinmo = obt_phys.shape[0]
    n_spatialmo = n_spinmo // 2

    tbt_unscaled = tbt_phys*2.0
    r = list_rs[0]
    s = list_rs[1]

    ra = 2*r
    rb = ra+1
    sa = 2*s
    sb = sa+1

   #The hermitian part
    term = ((ra,1),(sa,0))
    coef = obt_phys[ra,sa]
    Term_1el = FermionOperator(term,coef)

    Term_1el += op_spin_flip(Term_1el)
    Term_1el += hermitian_conjugated(Term_1el)

    Term_eff1e_diff_spin = FermionOperator()
    Term_eff1e_same_spin = FermionOperator()
    Term_rpsp_2el_corr = FermionOperator()
    for p in range(n_spatialmo):
        if p in list_SOMO: continue
        pa = 2*p
        pb = pa+1

        term = ((ra,1),(pb,1),(pb,0),(sa,0))
        coef = tbt_unscaled[ra,pb,pb,sa]
        Term_eff1e_diff_spin += FermionOperator(term,coef)
        term = ((ra,1),(pa,1),(pa,0),(sa,0))
        coef -= tbt_unscaled[ra,pa,sa,pa]
        Term_eff1e_same_spin += FermionOperator(term,coef)
        term = ((ra,1),(sb,1),(pb,0),(pa,0))
        coef = tbt_unscaled[ra,sb,pb,pa]
        Term_rpsp_2el_corr += FermionOperator(term,coef)

    Term_2elcorr_SOMO = FermionOperator()
    for p in list_2elcorr_SOMO:
        pa = 2*p
        pb = pa+1

        term = ((ra,1),(pb,1),(sb,0),(pa,0))
        coef = tbt_unscaled[ra,pb,sb,pa]
        Term_2elcorr_SOMO += FermionOperator(term,coef)


    Term_eff1e_diff_spin += op_spin_flip(Term_eff1e_diff_spin)
    Term_eff1e_diff_spin += hermitian_conjugated(Term_eff1e_diff_spin)
    Term_eff1e_same_spin += op_spin_flip(Term_eff1e_same_spin)
    Term_eff1e_same_spin += hermitian_conjugated(Term_eff1e_same_spin)
    Term_rpsp_2el_corr += op_spin_flip(Term_rpsp_2el_corr)
    Term_rpsp_2el_corr += hermitian_conjugated(Term_rpsp_2el_corr)
    Term_2elcorr_SOMO += op_spin_flip(Term_2elcorr_SOMO)
    Term_2elcorr_SOMO += hermitian_conjugated(Term_2elcorr_SOMO)

    if debug:
        print('\nTerm_1el:')
        print(Term_1el)
        print('\nTerm_rpsp_2el_corr:')
        print(Term_rpsp_2el_corr)
        print('\nTerm_2elcorr_SOMO:')
        print(Term_2elcorr_SOMO)

   #Now the non-Hermitian part
    Term_eff1e_Ers_same_spin = FermionOperator()
    for p in list_same_spin_rs:
        pa = 2*p
        pb = pa+1
        term = ((ra,1),(pa,1),(pa,0),(sa,0))
        coef = tbt_unscaled[ra,pa,pa,sa] - tbt_unscaled[ra,pa,sa,pa]
        Term_eff1e_Ers_same_spin += FermionOperator(term,coef)

    Term_eff1e_Ers_same_spin += op_spin_flip(Term_eff1e_Ers_same_spin)

    Term_eff1e_Esr_same_spin = FermionOperator()
    for p in list_same_spin_sr:
        pa = 2*p
        pb = pa+1
        term = ((sa,1),(pa,1),(pa,0),(ra,0))
        coef = tbt_unscaled[sa,pa,pa,ra] - tbt_unscaled[sa,pa,ra,pa]
        Term_eff1e_Esr_same_spin += FermionOperator(term,coef)

    Term_eff1e_Esr_same_spin += op_spin_flip(Term_eff1e_Esr_same_spin)

    Term_eff1e_same_spin += Term_eff1e_Ers_same_spin + Term_eff1e_Esr_same_spin

    if debug:
        print('\nTerm_eff1e_same_spin:')
        print(Term_eff1e_same_spin)

    Term_eff1e_Ers_diff_spin = FermionOperator()
    for p in list_diff_spin_rs:
        pa = 2*p
        pb = pa+1
        term = ((ra,1),(pb,1),(pb,0),(sa,0))
        coef = tbt_unscaled[ra,pb,pb,sa]
        Term_eff1e_Ers_diff_spin += FermionOperator(term,coef)

    Term_eff1e_Ers_diff_spin += op_spin_flip(Term_eff1e_Ers_diff_spin)

    Term_eff1e_Esr_diff_spin = FermionOperator()
    for p in list_diff_spin_sr:
        pa = 2*p
        pb = pa+1
        term = ((sa,1),(pb,1),(pb,0),(ra,0))
        coef = tbt_unscaled[sa,pb,pb,ra]
        Term_eff1e_Esr_diff_spin += FermionOperator(term,coef)

    Term_eff1e_Esr_diff_spin += op_spin_flip(Term_eff1e_Esr_diff_spin)

    Term_eff1e_diff_spin += Term_eff1e_Ers_diff_spin + Term_eff1e_Esr_diff_spin

    if debug:
        print('\nTerm_eff1e_diff_spin:')
        print(Term_eff1e_diff_spin)

    H_offdiag_U_1modiff = Term_1el + Term_rpsp_2el_corr + Term_2elcorr_SOMO + Term_eff1e_same_spin + Term_eff1e_diff_spin

    return H_offdiag_U_1modiff

def make_op_for_offdiag_U_2modiff(tbt_phys,list_pqrs,debug=False):
    """
    Read in the info to generate operator that have nonzero contributions to the matrix elements between
    the bra and ket spaces generated by pair excitations out of reference states differ by two spatial orbital, e.g.,
    <CSF_1|U^+ H U|CSF_iajb>, <CSF_ia|U^+ H U|CSF_jb>, <CSF_iajb|U^+ H U|CSF_iakc>,  etc.
    list_pqrs = [p,q,r,s]. <CSF_bra|psig^ rsig qsig'^ ssig'|CSF_ket> != 0. sig and sig' for spin
    For <CSF_1|U^+ H U|CSF_iajb>, list_pqrs = [i,j,a,b]
    For <CSF_ia|U^+ H U|CSF_jb>, list_pqrs = [a,j,i,b]
    """

    if debug: print('\nIn make_op_for_offdiag_U_2modiff')
    p, q, r, s = list_pqrs[0],list_pqrs[1],list_pqrs[2],list_pqrs[3]
    pa, pb, qa, qb = 2*p, 2*p+1, 2*q, 2*q+1
    ra, rb, sa, sb = 2*r, 2*r+1, 2*s, 2*s+1
    if debug: print(f'p q r s in make_op_for_offdiag_U_2modiff: {p,q,r,s}')

    tbt_unscaled = tbt_phys*2.0

    H_offdiag_U_2modiff = FermionOperator()

    term = ((pa,1),(qa,1),(sa,0),(ra,0))
    coef = tbt_unscaled[pa,qa,sa,ra] - tbt_unscaled[pa,qa,ra,sa]
    H_offdiag_U_2modiff += FermionOperator(term,coef)

    term = ((pa,1),(qb,1),(sb,0),(ra,0))
    coef = tbt_unscaled[pa,qb,sb,ra]
    H_offdiag_U_2modiff += FermionOperator(term,coef)

    term = ((pa,1),(sa,1),(qa,0),(ra,0))
    coef = tbt_unscaled[pa,sa,qa,ra] - tbt_unscaled[pa,sa,ra,qa]
    H_offdiag_U_2modiff += FermionOperator(term,coef)
    
    term = ((pa,1),(sb,1),(qb,0),(ra,0))
    coef = tbt_unscaled[pa,sb,qb,ra]
    H_offdiag_U_2modiff += FermionOperator(term,coef)

    term = ((pa,1),(rb,1),(qb,0),(sa,0))
    coef = tbt_unscaled[pa,rb,qb,sa]
    H_offdiag_U_2modiff += FermionOperator(term,coef)

    term = ((pa,1),(rb,1),(sb,0),(qa,0))
    coef = tbt_unscaled[pa,rb,sb,qa]
    H_offdiag_U_2modiff += FermionOperator(term,coef)

    H_offdiag_U_2modiff += op_spin_flip(H_offdiag_U_2modiff)
    H_offdiag_U_2modiff += hermitian_conjugated(H_offdiag_U_2modiff)

    if debug:
        print(f'\nH_offdiag_U_2modiff:\n')
        print(H_offdiag_U_2modiff)

    return H_offdiag_U_2modiff
    
def triplet_pair_singlet_ex(on_list,idx_list,coef_vec,list_Thp_pair,debug=False):
    """
    Given an input state with on_list, idx_list, and coef_vec, generate
    a singlet-coupled triplet pair excited state. list_Thp_pair = [[i,a],[j,b]] is a list
    of two triplet hole particle orbital pairs.
    """

    if debug: print('\nIn triplet_pair_singlet_ex')

    lbomb = False
    i,a,j,b = list_Thp_pair[0][0],list_Thp_pair[0][1],list_Thp_pair[1][0],list_Thp_pair[1][1]
    list_SOMO = [i,a,j,b]
    for orb in list_SOMO:
        if len(np.where(list_SOMO == orb)[0]) > 1: lbomb = True

    if lbomb:
        print(f'\nInappropriate list_Thp_pair in triplet_pair_singlet_ex: {list_Thp_pair}')
        print(f'Bombing out!')
        sys.exit()
    

    T_ia_1p1, T_ia_1_0, T_ia_1m1 = get_Tia_1m(i,a)
    T_jb_1p1, T_jb_1_0, T_jb_1m1 = get_Tia_1m(j,b)
    on_list_Tia1p1_hf, idx_list_Tia1p1_hf,coef_Tia1p1_hf = op_action_tz_remove_0coef(T_ia_1p1,on_list,idx_list,coef_vec)
    on_list_Tia1_0_hf, idx_list_Tia1_0_hf,coef_Tia1_0_hf = op_action_tz_remove_0coef(T_ia_1_0,on_list,idx_list,coef_vec)
    on_list_Tia1m1_hf, idx_list_Tia1m1_hf,coef_Tia1m1_hf = op_action_tz_remove_0coef(T_ia_1m1,on_list,idx_list,coef_vec)
    on_list_Tjb1m1Tia1p1_hf, idx_list_Tjb1m1Tia1p1_hf,coef_Tjb1m1Tia1p1_hf = \
        op_action_tz_remove_0coef(T_jb_1m1,on_list_Tia1p1_hf,idx_list_Tia1p1_hf,coef_Tia1p1_hf)
    on_list_Tjb1_0Tia1_0_hf, idx_list_Tjb1_0Tia1_0_hf,coef_Tjb1_0Tia1_0_hf = \
        op_action_tz_remove_0coef(T_jb_1_0,on_list_Tia1_0_hf,idx_list_Tia1_0_hf,coef_Tia1_0_hf)
    on_list_Tjb1p1Tia1m1_hf, idx_list_Tjb1p1Tia1m1_hf,coef_Tjb1p1Tia1m1_hf = \
        op_action_tz_remove_0coef(T_jb_1p1,on_list_Tia1m1_hf,idx_list_Tia1m1_hf,coef_Tia1m1_hf)

    coef_Tjb1m1Tia1p1_hf *= -np.sqrt(1.0/3.0)
    coef_Tjb1_0Tia1_0_hf *=  np.sqrt(1.0/3.0)
    coef_Tjb1p1Tia1m1_hf *= -np.sqrt(1.0/3.0)

    on_list_Tiajbtt_hf  = on_list_Tjb1m1Tia1p1_hf + on_list_Tjb1p1Tia1m1_hf + on_list_Tjb1_0Tia1_0_hf
    coef_Tiajbtt_hf     = np.concatenate((coef_Tjb1m1Tia1p1_hf, coef_Tjb1p1Tia1m1_hf, coef_Tjb1_0Tia1_0_hf))
    idx_list_Tiajbtt_hf = idx_list_Tjb1m1Tia1p1_hf + idx_list_Tjb1p1Tia1m1_hf + idx_list_Tjb1_0Tia1_0_hf

   #Judge whether there is any duplicate on vector? 
    for idx in idx_list_Tiajbtt_hf:
        if len(np.where(idx_list_Tiajbtt_hf == idx)[0]) > 1:
            print(f'Duplicate on vector detected')
            print(on_list_Tiajbtt_hf[np.where(idx_list_Tiajbtt_hf == idx)])
            print('Bombing out!')
            sys.exit()

   #Check normalization
    coef_norm = np.linalg.norm(coef_Tiajbtt_hf)
    if not np.isclose(coef_norm,1.0):
        print(f'Non-normalized state generated by triplet_pair_singlet_ex')
        print(f'Norm = {coef_norm}')
        print(coef_Tiajbtt_hf)
        sys.exit()

    if debug:
        print(f'State generated by triplet_pair_singlet_ex:')
        for ii, item in enumerate(on_list_Tiajbtt_hf):
            print(coef_Tiajbtt_hf[ii],item)

    return on_list_Tiajbtt_hf, idx_list_Tiajbtt_hf, coef_Tiajbtt_hf

def energy_SD(Enuc,obt_phys,tbt_phys,onvec,lrdm=False,debug=False):
    """
    Calculate energy of a Slater determinant with on vec
    """

    if debug: 
        print('\nIn energy_SD')
        print(f'ON: {onvec}')

    if lrdm:
   #    n_spinorb = obt_phys.shape[0]
   #    rdm1 = np.zeros([n_spinorb,n_spinorb])
   #    rdm2 = np.zeros([n_spinorb,n_spinorb,n_spinorb,n_spinorb])
   #    rdm1 = csr_matrix((n_spinorb,n_spinorb))
   #    rdm2 = csr_matrix((n_spinorb,n_spinorb,n_spinorb,n_spinorb))
        list_rdm1 = []
        list_rdm2 = []

    spinorb_occupied = np.where(onvec != 0.0)[0]
    if debug: print(f'In energy_SD, spinorb_occupied: {spinorb_occupied}')
    E1e = 0.0
    E2e = 0.0
    for ii,iorb in enumerate(spinorb_occupied):
        E1e += obt_phys[iorb,iorb]
       #if lrdm: rdm1[iorb,iorb] += 1.0
        if lrdm: list_rdm1.append([iorb,iorb,1.0])
        for jj in range(ii+1,len(spinorb_occupied)):
            jorb = spinorb_occupied[jj]
            E2e += tbt_phys[iorb,jorb,jorb,iorb]*2.0
            if lrdm:
           #    rdm2[iorb,jorb,iorb,jorb] += 1.0
           #    rdm2[jorb,iorb,jorb,iorb] += 1.0
                list_rdm2.append([iorb,jorb,iorb,jorb,1.0])
                list_rdm2.append([jorb,iorb,jorb,iorb,1.0])
            if (iorb + jorb) % 2 == 0:
                E2e -= tbt_phys[iorb,jorb,iorb,jorb]*2.0
                if lrdm:
               #    rdm2[iorb,jorb,jorb,iorb] -= 1.0
               #    rdm2[jorb,iorb,iorb,jorb] -= 1.0
                    list_rdm2.append([iorb,jorb,jorb,iorb,-1.0])
                    list_rdm2.append([jorb,iorb,iorb,jorb,-1.0])

    E_SD = E1e + E2e + Enuc
    if debug:
        print(f'1e energy of SD: {E1e}')
        print(f'2e energy of SD: {E2e}')
        print(f'total energy of SD: {E_SD}')
       #H_short = make_short_H_ferm_op(Enuc,obt_phys,tbt_phys)
       #E_SD_check = braket_tz(onvec,onvec,H_short)
       #assert np.isclose(E_SD,E_SD_check)
       #if lrdm:
       #    E1e_from_rdm1 = elm_from_rdm1(rdm1,obt_phys)
       #    E2e_from_rdm2 = elm_from_rdm2(rdm2,tbt_phys)
       #    print(f'E1e from rdm1: {E1e_from_rdm1}')
       #    print(f'E2e from rdm2: {E2e_from_rdm2}')
       #    E_from_rdm = E1e_from_rdm1+E2e_from_rdm2 + Enuc
       #    if not np.isclose(E_SD,E_from_rdm):
       #        print(f'E_SD: {E_SD} vs. E_from_rdm: {E_from_rdm}. Bombing out!')
       #        sys.exit()
        if lrdm:
           #E1e_from_rdm1 = 0.0
           #for [i,j,rdmelm] in list_rdm1:
           #    E1e_from_rdm1 += rdmelm*obt_phys[j,i]
            E1e_from_rdm1 = elm_from_list_rdm1(list_rdm1,obt_phys)

            assert np.isclose(E1e_from_rdm1,E1e)

           #E2e_from_rdm2 = 0.0
           #for [i,j,k,l,rdmelm] in list_rdm2:
           #    E2e_from_rdm2 += rdmelm*tbt_phys[k,l,j,i]
            E2e_from_rdm2 = elm_from_list_rdm2(list_rdm2,tbt_phys)

            assert np.isclose(E2e_from_rdm2,E2e)
           #if not np.isclose(E2e_from_rdm2,E2e):
           #    print(f'E2e_from_rdm2: {E2e_from_rdm2} vs E2e: {E2e}. Bombing out!')
           #    sys.exit()
            
       
    if lrdm:
        return E_SD, list_rdm1, list_rdm2
    else:
        return E_SD

ROWS_PER_PASS_OF_ENERGIES_OF_SLATER_DETERMINANTS = 1 << 16      # bounds the occupied-index matrix held at once

def energies_of_slater_determinants(Enuc: float, obt_phys: np.ndarray, tbt_phys: np.ndarray,
                                    occupation_matrix: np.ndarray) -> np.ndarray:
    """energy_SD of every row of ``occupation_matrix`` (interleaved occupation vectors). The same additions and
    products in the same order, applied to all rows at once, so each value equals energy_SD's bit for bit."""
    occupation_matrix = np.asarray(occupation_matrix)
    energies = np.empty(len(occupation_matrix))
    occupied = occupation_matrix != 0.0
    counts = occupied.sum(axis=1)
    for count in np.unique(counts):
        rows_of_count = np.flatnonzero(counts == count)
        for first in range(0, len(rows_of_count), ROWS_PER_PASS_OF_ENERGIES_OF_SLATER_DETERMINANTS):
            rows = rows_of_count[first:first + ROWS_PER_PASS_OF_ENERGIES_OF_SLATER_DETERMINANTS]
            # occupied spin orbitals, ascending in each row: energy_SD's np.where(onvec != 0.0)
            spinorb_occupied = np.nonzero(occupied[rows])[1].reshape(len(rows), int(count))
            E1e = np.zeros(len(rows))
            E2e = np.zeros(len(rows))
            for ii in range(int(count)):
                iorb = spinorb_occupied[:, ii]
                E1e += obt_phys[iorb, iorb]
                for jj in range(ii + 1, int(count)):
                    jorb = spinorb_occupied[:, jj]
                    E2e += tbt_phys[iorb, jorb, jorb, iorb] * 2.0
                    # exchange only between equal spins, as energy_SD's (iorb + jorb) % 2 == 0
                    E2e = np.where((iorb + jorb) % 2 == 0, E2e - tbt_phys[iorb, jorb, iorb, jorb] * 2.0, E2e)
            energies[rows] = E1e + E2e + Enuc
    return energies

def elm_from_list_rdm1(list_rdm1,obt_phys):
    """
    Calculate matrix elements given a list of 1-el reduced density matrix elements and 1-el integral
    """

    E1e_from_rdm1 = 0.0
    for [i,j,rdmelm] in list_rdm1:
        E1e_from_rdm1 += rdmelm*obt_phys[j,i]

    return E1e_from_rdm1

def elm_from_list_rdm2(list_rdm2,tbt_phys):
    """
    Calculate matrix elements given a list of 2-el reduced density matrix elements and 2-el integral
    in physicist notation. Formula: rdm2[i,j,k,l]*tbt_phys[k,l,j,i]
    """

    E2e_from_rdm2 = 0.0
    for [i,j,k,l,rdmelm] in list_rdm2:
        E2e_from_rdm2 += rdmelm*tbt_phys[k,l,j,i]

    return E2e_from_rdm2

def elm_from_list_rdm(list_rdm1,list_rdm2,const_per_electron,obt_phys,tbt_phys):
    """
    Return matrix elements from 1- and 2-el reduced density matrices
    """
    elm1e = elm_from_list_rdm1(list_rdm1,obt_phys)
    elm2e = elm_from_list_rdm2(list_rdm2,tbt_phys)
    dsum = 0.0
    for item in list_rdm1:
        if item[0] == item[1]: dsum += item[-1]

    elm_const = dsum * const_per_electron

    elm = elm_const + elm1e + elm2e
    return elm

def Helm_between_SDs(Enuc,obt_phys,tbt_phys,onl,onr,lrdm,debug=False):
    """
    Computes the Hamiltonian matrix element between two Slater determinants.

    Args:
        Enuc (float): The nuclear repulsion energy.
        obt_phys (numpy.ndarray): The one-body integrals in physics notation.
        tbt_phys (numpy.ndarray): The two-body integrals in physics notation.
        onl (tuple): The left Slater determinant, as a tuple of spin-up and spin-down occupation number vectors.
        onr (tuple): The right Slater determinant, as a tuple of spin-up and spin-down occupation number vectors.
        lrdm (bool): If True, compute and return the 1- and 2-particle reduced density matrices.
        debug (bool): If True, print debugging information.

    Returns:
        float or tuple: If lrdm is False, returns the Hamiltonian matrix element (float).
                        If lrdm is True, returns a tuple containing:
                            - The Hamiltonian matrix element (float).
                            - The 1-particle reduced density matrix (list).
                            - The 2-particle reduced density matrix (list).
    """
    """
    Calculate off-diagonal matrix elements between two SDs
    """

    if debug: 
        print('\nIn Helm_between_SDs')
        print(f'on bra: {onl}')
        print(f'on ket: {onr}')

    Helm = 0.0
    discoin = np.where(onl != onr)[0]
    if debug: print(discoin)
    nel_l = len(np.where(onl == 1.0)[0])
    nel_r = len(np.where(onr == 1.0)[0])
    if nel_r != nel_l:
        print(f'\nInconsistent numbers of electrons in bra and ket')
        print('Bombing out')
        sys.exit()

    if len(discoin) > 4: 
        if lrdm: 
            return Helm, [], []
        else:
            return Helm

    if len(discoin) == 0: 
       #tic = time.perf_counter()
        if lrdm: 
            Helm, list_rdm1, list_rdm2 = energy_SD(Enuc,obt_phys,tbt_phys,onr,lrdm,debug)
        else:
            Helm = energy_SD(Enuc,obt_phys,tbt_phys,onr,lrdm,debug)
       #toc = time.perf_counter()
       #print(f'time for energy_SD: {toc-tic}')
        if lrdm:
            return Helm, list_rdm1, list_rdm2
        else:
            return Helm

    if len(discoin) == 2:
        if lrdm:
            list_rdm1 = []
            list_rdm2 = []
        spin_occ_common = np.where((onl == onr) & (onl == 1.0) )[0]
        if debug: print(f'common occupied spin orbitals: {spin_occ_common}')
        iorb,jorb = discoin[0],discoin[1]
       #Still continue even if spin is not conserved
       #if (iorb + jorb) % 2 == 1: 
       #    if lrdm:
       #        return Helm, list_rdm1,list_rdm2 #matrix elements of different spins are zero
       #    else:
       #        return Helm
        if debug: print(onl[iorb+1:jorb])
       #If there are odd commonly occupied orbitals between disjoit orbitals, flip phase
        iphase = len(np.where(onl[iorb+1:jorb] == 1.0)[0])
        phase = (-1.0)**iphase
        
        Helm = obt_phys[iorb,jorb]
        if debug: print(Helm)
        for porb in spin_occ_common:
            Helm += 2.0*(tbt_phys[iorb,porb,porb,jorb]-tbt_phys[iorb,porb,jorb,porb])
            if debug: print(Helm)

        Helm *= phase
        if lrdm: 
       #Up to here, iorb < jorb and this does not matter for real-valued Hamiltonian.
       #But in constructing rdm, we need to clarify which of the two is an occupied
       #spin orbital in the bra (onl) and which is occupied in the ket (onr)
           #print(onl,onr)
           #print(iorb,jorb)
            if onl[iorb] > onr[iorb]:
                iiorb, jjorb = iorb, jorb
            else:
                iiorb, jjorb = jorb, iorb
           #print(iiorb,jjorb)
       
            list_rdm1.append([jjorb,iiorb,1.0*phase])
            for porb in spin_occ_common:
                list_rdm2.append([jjorb,porb,iiorb,porb,1.0*phase])
                list_rdm2.append([porb,jjorb,porb,iiorb,1.0*phase])
                list_rdm2.append([jjorb,porb,porb,iiorb,-1.0*phase])
                list_rdm2.append([porb,jjorb,iiorb,porb,-1.0*phase])

        if debug:
          #H_short = make_short_H_ferm_op(Enuc,obt_phys,tbt_phys)
          #Helm_check = braket_tz(onl,onr,H_short)
          #print(Helm,Helm_check)
          #assert np.isclose(Helm,Helm_check)
           if lrdm:
               Helm_1e_from_rdm1 = elm_from_list_rdm1(list_rdm1,obt_phys)
               Helm_2e_from_rdm2 = elm_from_list_rdm2(list_rdm2,tbt_phys)
               Helm_from_rdm = Helm_1e_from_rdm1 + Helm_2e_from_rdm2
               print('Testing rdm for UCSF_ia')
               assert np.isclose(Helm_from_rdm,Helm)

        if lrdm:
            return Helm, list_rdm1, list_rdm2
        else:
            return Helm

    if len(discoin) == 4:
        if lrdm:
            list_rdm1 = []
            list_rdm2 = []
        occ_l = [] #array of spin orbitals that are only occupied in bra
        occ_r = [] #array of spin orbitals that are only occupied in ket
        for ii,orb in enumerate(discoin):
            if onl[orb] == 1.0:
                if debug: print(orb)
                occ_l.append(orb)
            else:
                occ_r.append(orb)

        occ_l = np.array(occ_l)
        occ_r = np.array(occ_r)
        if debug:
            print(f'occ_l: {occ_l}, {occ_l % 2}')
            print(f'occ_r: {occ_r}, {occ_r % 2}')
        if np.sum(occ_l % 2) != np.sum(occ_r % 2):
            if debug: print(f'The 2-spin-orb disjointedness is not spin-conserved')
            Helm = 0.0

        p,q = occ_l[0],occ_l[1]
        r,s = occ_r[0],occ_r[1]
        if np.sum(occ_l % 2) == 0 or np.sum(occ_l % 2) == 2: # <aa|aa> or <bb|bb> combination
           #iphase = len(np.where(onl[p+1:r] == 1.0)[0]) + len(np.where(onl[q+1:s] == 1.0)[0])
           #phase = (-1.0)**iphase
            Helm = 2.0*(tbt_phys[p,q,s,r] - tbt_phys[p,q,r,s])
            if lrdm:
                list_rdm2.append([r,s,p,q,1.0])
                list_rdm2.append([s,r,q,p,1.0])
                list_rdm2.append([r,s,q,p,-1.0])
                list_rdm2.append([s,r,p,q,-1.0])
           #Helm *= phase
        if np.sum(occ_l % 2) == 1: #<ab|ab> combination
            if (occ_l % 2)[0] != (occ_r % 2)[0]: #swap a set of orbitals to align from <ab|ba> to <ab|ab>
                q,p = occ_l[0],occ_l[1]
           #iphase = len(np.where(onl[p+1:r] == 1.0)[0]) + len(np.where(onl[q+1:s] == 1.0)[0])
           #phase = (-1.0)**iphase    
           #print(f'phase = {phase}')
            Helm = 2.0*tbt_phys[p,q,s,r]
            if lrdm:
                list_rdm2.append([r,s,p,q,1.0])
                list_rdm2.append([s,r,q,p,1.0])
           #Helm *= phase

       #
        if debug: print(f'p,q,r,s={p,q,r,s}')
        pr_min, pr_max = min(p,r), max(p,r)
        iphase = len(np.where(onl[pr_min+1:pr_max] == 1.0)[0])
        if debug: print(f'iphase = {iphase}')
        onl_tmp = copy.deepcopy(onl)
        onl_tmp[p] = 0.0
        onl_tmp[r] = 1.0
        qs_min, qs_max = min(q,s), max(q,s)
        iphase += len(np.where(onl_tmp[qs_min+1:qs_max] == 1.0)[0])
        if debug: print(f'iphase = {iphase}')
        onl_tmp[q] = 0.0
        onl_tmp[s] = 1.0
        assert np.allclose(onl_tmp,onr)
        phase = (-1.0)**iphase
        if debug: print(f'phase = {phase}')
        Helm *= phase
        if lrdm:
            for item in list_rdm2:
                item[-1] *= phase

        if debug:
       #   H_short = make_short_H_ferm_op(Enuc,obt_phys,tbt_phys)
       #   Helm_check = braket_tz(onl,onr,H_short)
       #   print(Helm,Helm_check)
       #   assert np.isclose(Helm,Helm_check)
           if lrdm:
               Helm_2e_from_rdm2 = elm_from_list_rdm2(list_rdm2,tbt_phys)
               assert np.isclose(Helm_2e_from_rdm2,Helm)

        if lrdm:
            return Helm, list_rdm1, list_rdm2
        else:
            return Helm

def Helm_between_LCSDs(Enuc,obt_phys,tbt_phys,list_onl,coefs_l,list_onr,coefs_r,lrdm=False,debug=False):
    """
    Calculate Hamiltonian matrix elements between the read-in bra and ket states (l and r)
    """
    if debug: print('\nIn Helm_between_LCSDs')

    Helm = 0.0
    if lrdm:
        list_rdm1_between_LCSDs = []
        list_rdm2_between_LCSDs = []
        list_rdm1_index = []
        list_rdm2_index = []
    for ii, onl in enumerate(list_onl):
        coef_ii = coefs_l[ii]
        for jj, onr in enumerate(list_onr):
            coef_jj = coefs_r[jj]
            if lrdm:
                Helm_SDs, list_rdm1, list_rdm2 = Helm_between_SDs(Enuc,obt_phys,tbt_phys,onl,onr,lrdm,False)
                elm_from_rdm1 = elm_from_list_rdm1(list_rdm1,obt_phys)
                elm_from_rdm2 = elm_from_list_rdm2(list_rdm2,tbt_phys)
                elm_from_rdm = elm_from_rdm1 + elm_from_rdm2
                if np.isclose(np.sum(abs(onl - onr)),0.0): elm_from_rdm += Enuc
                assert np.isclose(elm_from_rdm, Helm_SDs)
            else:
                Helm_SDs = Helm_between_SDs(Enuc,obt_phys,tbt_phys,onl,onr,lrdm,False)

            Helm += Helm_SDs*coef_ii*coef_jj
            if lrdm:
                for item in list_rdm1:
                    item[-1] *= coef_ii*coef_jj
                    if item[0:-1] in list_rdm1_index:
                        pair_index = list_rdm1_index.index(item[0:-1])
                        list_rdm1_between_LCSDs[pair_index][-1] += item[-1]
                    else:
                        list_rdm1_between_LCSDs.append(item)
                        list_rdm1_index.append(item[0:-1])
                for item in list_rdm2:
                    item[-1] *= coef_ii*coef_jj
                    if item[0:-1] in list_rdm2_index:
                        quadruple_index = list_rdm2_index.index(item[0:-1])
                        list_rdm2_between_LCSDs[quadruple_index][-1] += item[-1]
                    else:
                        list_rdm2_between_LCSDs.append(item)
                        list_rdm2_index.append(item[0:-1])


    if lrdm:
        return Helm, list_rdm1_between_LCSDs, list_rdm2_between_LCSDs
    else:
        return Helm

def Helm_between_CSFs(Enuc,obt_phys,tbt_phys,CSFbra,CSFket,lrdm=False):
    """
    Computes the Hamiltonian matrix element between two Configuration State Functions (CSFs).

    Args:
        Enuc (float): The nuclear repulsion energy.
        obt_phys (numpy.ndarray): The one-body integrals in physics notation.
        tbt_phys (numpy.ndarray): The two-body integrals in physics notation.
        CSFbra (list): The bra CSF, structured as a list: [list_of_determinants, list_of_indices, list_of_coefficients].
                       `list_of_determinants` is a list of occupation number numpy arrays.
        CSFket (list): The ket CSF, structured in the same way as CSFbra.
        lrdm (bool): If True, compute and return the 1- and 2-particle reduced density matrices.

    Returns:
        float or tuple: If lrdm is False, returns the Hamiltonian matrix element (float).
                        If lrdm is True, returns a tuple containing:
                            - The Hamiltonian matrix element (float).
                            - The 1-particle reduced density matrix (list).
                            - The 2-particle reduced density matrix (list).
    """
    """
    Calculate Hamiltonian matrix elements between read in bra and ket CSFs
    """

    list_onl = CSFbra[0]
    coefs_l = CSFbra[2]
    list_onr = CSFket[0]
    coefs_r = CSFket[2]

    n_spinorb = obt_phys.shape[0]

    if lrdm:
        Helm, list_rdm1, list_rdm2 = Helm_between_LCSDs(Enuc,obt_phys,tbt_phys,list_onl,coefs_l,list_onr,coefs_r,lrdm)
        remove_zero_rdm_elements(list_rdm1)
        remove_zero_rdm_elements(list_rdm2)
        return Helm, list_rdm1, list_rdm2
    else:
        return Helm_between_LCSDs(Enuc,obt_phys,tbt_phys,list_onl,coefs_l,list_onr,coefs_r)

def make_Hmat_diagonal_space(
    Enuc: Optional[float],
    obt_phys: Optional[np.ndarray],
    tbt_phys: Optional[np.ndarray],
    list_pair_ex_space: List[List[Any]],
    list_pair_ex_comb: List[List[Any]],
    l_makeHmat: bool = False,
    debug: bool = False,
):
    """Map each ia pair to the state pairs it connects."""

    if debug: print('\nIn make_Hmat_diagonal_space')

    list_start_end = [[0,0]]
    ndim_space = len(list_pair_ex_space)
    ndim_pair_ex_comb = len(list_pair_ex_comb)
    list_pair_ex_comb_1col = []
    level_ex = 0
    for pair_ex_level in range(len(list_pair_ex_comb)):  # index ranges per excitation-fold level
        level_ex += 1
        nstate_one_ex_level = len(list_pair_ex_comb[pair_ex_level])
        start_state = list_start_end[-1][1]+1
        end_state   = list_start_end[-1][1]+nstate_one_ex_level
        list_start_end.append([start_state,end_state])
        list_pair_ex_comb_1col += list_pair_ex_comb[pair_ex_level]
        if debug: print(f'{nstate_one_ex_level} at the excitation levels of {level_ex} pair(s) of dmo and vmo')

    if debug:
        print(f'Dimension of space: {ndim_space}')
        print(f'Foldness of pair excitations: {ndim_pair_ex_comb}')
        print(f'Start and End states of each excitation foldness: {list_start_end}')
        print('One column of combination of pair excitations:')
        for ipairs, pairs in enumerate(list_pair_ex_comb_1col):
            print(ipairs+1,pairs)

    if len(list_start_end) == 1: return []
   #For each ia_pair, find the state pairs that are connected by it
    if debug:
        print(f'\nAssociating ia_pairs to state pairs\n')
        print(list_start_end[1][0],list_start_end[1][1])
    list_iapair_st_pairs = []
    list_ia_pairs = []
    for state in range(list_start_end[1][0],list_start_end[1][1]+1):  # level-1: one direct ia pair each
        istate = state -1
        ia_pair = list_pair_ex_comb_1col[istate][0]
        list_ia_pairs.append(ia_pair)
        if debug: print(state,istate,list_pair_ex_comb_1col[istate],ia_pair)
        list_iapair_st_pairs.append([ia_pair,[state,0]])

    if debug: 
        print(f'list_iapair_st_pairs after considering pairexcitaiton level 1:')
        for item in list_iapair_st_pairs:
            print(item)
        print(f'list_ia_pairs: {list_ia_pairs}')

    for level_ex in range(2,ndim_pair_ex_comb+1):  # higher levels: states differing by one pair
        for state_low in range(list_start_end[level_ex-1][0],list_start_end[level_ex-1][1]+1):
            for state_up in range(list_start_end[level_ex][0],list_start_end[level_ex][1]+1):
                ii_pairs = list_pair_ex_comb_1col[state_low-1]
                jj_pairs = list_pair_ex_comb_1col[state_up-1]
                diff_mo = compare_mp2_ex_pairs(ii_pairs,jj_pairs,False)
                diff_mo = sorted(diff_mo)
                if debug:
                    print(f'Examining pairs of states {state_low,state_up} for level_ex {level_ex}, {ii_pairs,jj_pairs}')
                    print(f'diff_mo: {diff_mo}')
               #if len(diff_mo) != 2:
               #    print(f'The two states in adjacent groups do not differ by one ia pair only.')
               #else:
                if len(diff_mo) == 2:
                    if debug: print(f'States {state_low,state_up} differ by one ia pair')
                    if diff_mo in list_ia_pairs:
                        idx_ia_pair = list_ia_pairs.index(diff_mo)
                       #print(list_ia_pairs)
                       #print(f'And the different pair {diff_mo} is in the mp2 list, item {idx_ia_pair}')
                        list_iapair_st_pairs[idx_ia_pair].append([state_up,state_low])
                    diff_mo_reverse = diff_mo
                    diff_mo_reverse.reverse()
                    if diff_mo[0] == diff_mo[1]:
                        print(f'Two elements in diff_mo are identical: {diff_mo}. Bombing out!')
                        sys.exit()
                    if diff_mo_reverse in list_ia_pairs:
                        idx_ia_pair = list_ia_pairs.index(diff_mo_reverse)
                       #print(list_ia_pairs)
                       #print(f'And the different pair {diff_mo} is in the mp2 list, item {idx_ia_pair}')
                        list_iapair_st_pairs[idx_ia_pair].append([state_up,state_low])
                   #else:
                       #print(f'But the different pair is not in the mp2 list: {diff_mo}')

    if debug:
        print('\nSummary of groupping of state pairs to ia pairs')
        for item in list_iapair_st_pairs:
            print(item)

    if debug:
        for i_ia_pair,ia_pair in enumerate(list_ia_pairs):
            i,a = ia_pair[0],ia_pair[1]
            Tiiaa_00 = get_Tiiaa_00(i,a)
            list_tmp_state_pairs = [[i,a]]
            for jstate in range(ndim_space):
                state_j = list_pair_ex_space[jstate]
                onlist_j = state_j[0]
                coef_j   = state_j[2]
                for istate in range(jstate+1,ndim_space):
                    state_i = list_pair_ex_space[istate]
                    onlist_i = state_i[0]
                    coef_i   = state_i[2]
                    Tiiaa_00_elm = 0.0
                    for iSD, SDi in enumerate(onlist_i):
                        coef_SDi = coef_i[iSD]
                        for jSD, SDj in enumerate(onlist_j):
                            coef_SDj = coef_j[jSD]
                            Tiiaa_00_elm += coef_SDi*coef_SDj*braket_tz(SDi,SDj,Tiiaa_00)

                    if np.isclose(Tiiaa_00_elm,1.0): list_tmp_state_pairs.append([istate,jstate])
                    if np.isclose(Tiiaa_00_elm,-1.0):
                        print(f'Tiiaa_00_elm = -1 detected for {istate,jstate}')
                        print('This should not happen. Something wrong with the order of states.')

           #print(f'list for debugging: {list_tmp_state_pairs}')
            lpass, list_inA_notinB, list_inB_notinA = two_lists_with_same_contents(list_tmp_state_pairs,list_iapair_st_pairs[i_ia_pair])
            if not lpass:
                print(f'Different lists of couped state pairs by ia_pair: {ia_pair}')
                print(f'Stored list: {list_iapair_st_pairs[i_ia_pair]}')
                print(f'debug  list: {list_tmp_state_pairs}')
                print(list_inA_notinB)
                print(list_inB_notinA)
                print('Bombing out')
                sys.exit()

    if not l_makeHmat:  # our call sites only need this connectivity map
        return list_iapair_st_pairs


    H_sparse = csr_matrix((ndim_space,ndim_space))
    H_sparse_quick = csr_matrix((ndim_space,ndim_space))

    if debug:
        print('\nStates in the mp2 ex space:\n')
        for ii, item in enumerate(list_pair_ex_space):
            print(f'State {ii}: {item}')
    
    for ii, state in enumerate(list_pair_ex_space):
        print(f'\n ii = {ii}, {state}')
        onlist = state[0]
        coef   = state[2]
        E_state = Helm_between_LCSDs(Enuc,obt_phys,tbt_phys,onlist,coef,onlist,coef,False,False)
        H_sparse[ii,ii] = E_state
        H_sparse_quick[ii,ii] = E_state
        if ii == 0: continue
       #Check ii belongs to which group 
        for igroup,group in enumerate(list_start_end):
            if ii >= group[0] and ii <= group[1]:
               #print(f'{ii} belongs to group {igroup}')
               break
        jgroup = igroup - 1
       #The following chunk still involves Helm_between_LCSDs and can be slow
        jj_start = list_start_end[jgroup][0]
        jj_end   = ii
        for jj in range(jj_start,jj_end):
            state_jj = list_pair_ex_space[jj]
            onlist_jj = state_jj[0]
            coef_jj   = state_jj[2]
           #print(f'Calculating States {jj,ii}, jj from {jj_start} to {jj_end}')
           #print(f'onlist_jj: {onlist_jj}')
           #print(f'coef_jj: {coef_jj}')
           #print(f'onlist: {onlist}')
           #print(f'coef: {coef}')
            Helm = Helm_between_LCSDs(Enuc,obt_phys,tbt_phys,onlist,coef,onlist_jj,coef_jj,False,False)
           #print(f'Calculated H{jj,ii}: {Helm}')
            if not np.isclose(Helm,0.0):
                H_sparse[jj,ii] = Helm
                H_sparse[ii,jj] = Helm

       #The following chunk only examines discoincidence of excitation pairs
        jj_start = list_start_end[jgroup][0]
       #jj_end   = list_start_end[jgroup][1]+1
        jj_end   = ii
        ii_pos   = ii - 1
        ii_pairs = list_pair_ex_comb_1col[ii_pos]
        if igroup == 1:
            dmo = ii_pairs[0][0]
            vmo = ii_pairs[0][1]
            dmoa,dmob,vmoa,vmob = dmo*2,dmo*2+1,vmo*2,vmo*2+1
            Helm_quick = 2.0*tbt_phys[dmoa,dmob,vmob,vmoa]
            if not np.isclose(Helm_quick,0.0):
                H_sparse_quick[ii,0] = Helm_quick
                H_sparse_quick[0,ii] = Helm_quick
            print(f'Helm_quick for {jj,ii}: {Helm_quick}')
            jj_start = list_start_end[igroup][0]
        for jj in range(jj_start,jj_end):
            jj_pos = jj-1
            jj_pairs = list_pair_ex_comb_1col[jj_pos]
            diff_mo = compare_mp2_ex_pairs(ii_pairs,jj_pairs,False)
               #for ipair, ii_pair in enumerate(ii_pairs):
               #    if ii_pair not in jj_pairs:
               #        n_ii_pair_not_in_jj_pairs += 1
               #        pair_new = ii_pair
               #if n_ii_pair_not_in_jj_pairs > 1: 
               #    print(f'{jj,ii}, {jj_pairs}, {ii_pairs}, differ by {n_ii_pair_not_in_jj_pairs} pairs. Skipping!')
               #    continue
               #print(f'{jj,ii}, {jj_pairs}, {ii_pairs}, differ by one pair: {pair_new}')
            if len(diff_mo) != 2:
                if debug: print(f'Skipping states {jj,ii} for > 1 pair of different MOs: {diff_mo}')
                continue
            dmo = diff_mo[0]
            vmo = diff_mo[1]
            dmoa,dmob,vmoa,vmob = dmo*2,dmo*2+1,vmo*2,vmo*2+1
            Helm_quick = 2.0*tbt_phys[dmoa,dmob,vmob,vmoa]
            if not np.isclose(Helm_quick,0.0):
                H_sparse_quick[ii,jj] = Helm_quick
                H_sparse_quick[jj,ii] = Helm_quick
                print(f'Helm_quick for {jj,ii}: {Helm_quick}')


    print('\nH_sparse:\n')
    print(H_sparse)

    if debug:
        H_sparse_check = csr_matrix((ndim_space,ndim_space))
        for ii in range(ndim_space):
            state_ii = list_pair_ex_space[ii]
            onlist_ii = state_ii[0]
            coef_ii   = state_ii[2]
            E_state = Helm_between_LCSDs(Enuc,obt_phys,tbt_phys,onlist_ii,coef_ii,onlist_ii,coef_ii,False,False)
            H_sparse_check[ii,ii] = E_state
            for jj in range(ii):
                state_jj = list_pair_ex_space[jj]
                onlist_jj = state_jj[0]
                coef_jj   = state_jj[2]
                Helm = Helm_between_LCSDs(Enuc,obt_phys,tbt_phys,onlist_ii,coef_ii,onlist_jj,coef_jj,False,False)
                if not np.isclose(Helm,0.0):
                    H_sparse_check[ii,jj] = Helm
                    H_sparse_check[jj,ii] = Helm

       #print('\nH_sparse_check:\n')
       #print(H_sparse_check)
        norm_diff = scipy.sparse.linalg.norm(H_sparse - H_sparse_check)
        assert np.isclose(norm_diff,0.0)
        print('\nChecking H_sparse vs H_sparse_quick')
       #print('\nH_sparse_quick:\n')
        print(H_sparse_quick)
        norm_diff = scipy.sparse.linalg.norm(H_sparse - H_sparse_quick)
       #print('\nH_sparse - H_sparse_quick:\n')
       #print(H_sparse - H_sparse_quick)
        assert np.isclose(norm_diff,0.0)

    return H_sparse_quick, list_iapair_st_pairs

def obt_phys_spatial_to_spin(obt_phys_spatial):
    """
    Convert the obt of spatial orbitals to obt of spin orbitals
    what do we mean by "spin orbital basis" here?
    0,2,4,... are alpha spin orbitals   
    1,3,5,... are beta spin orbitals
    """

    n_spatial = obt_phys_spatial.shape[0]
    n_spin = 2*n_spatial
    obt_phys_spin = np.zeros([n_spin,n_spin])
    obt_phys_spin[0:n_spin:2,0:n_spin:2] = obt_phys_spatial
    obt_phys_spin[1:n_spin:2,1:n_spin:2] = obt_phys_spatial

    return obt_phys_spin

def tbt_phys_spatial_to_spin(tbt_phys_spatial):
    """
    Convert the tbt in physicist notation of spatial orbitals 
    to tbt of spin orbitals in physicist notation
    """
 
    n_spatial = tbt_phys_spatial.shape[0]
    n_spin = 2*n_spatial
    tbt_phys_spin = np.zeros([n_spin,n_spin,n_spin,n_spin])
    tbt_phys_spin[0:n_spin:2,0:n_spin:2,0:n_spin:2,0:n_spin:2] = tbt_phys_spatial
    tbt_phys_spin[1:n_spin:2,1:n_spin:2,1:n_spin:2,1:n_spin:2] = tbt_phys_spatial
    tbt_phys_spin[0:n_spin:2,1:n_spin:2,1:n_spin:2,0:n_spin:2] = tbt_phys_spatial
    tbt_phys_spin[1:n_spin:2,0:n_spin:2,0:n_spin:2,1:n_spin:2] = tbt_phys_spatial

    return tbt_phys_spin

def compare_mp2_ex_pairs(ii_pairs,jj_pairs,debug=False):
    """
    Read in two lists of lists like [[dmo1,vmo1],[dmo2,vmo2],...]
    Compare them and return the discoincidence of dmo and vmo
    """

    if debug:
        print('\nIn compare_mp2_ex_pairs')
        print(f'ii_pairs: {ii_pairs}, jj_pairs: {jj_pairs}')
    npair_ii = len(ii_pairs)
    npair_jj = len(jj_pairs)
    ii_exmo = []
    for pair in ii_pairs:
        ii_exmo += pair
   #ii_exmo = sorted(ii_exmo)
   #norb = len(ii_exmo)
   #ii_exdmo = ii_exmo[:norb//2]
   #ii_exvmo = ii_exmo[norb//2:]
    ii_exdmo = []
    ii_exvmo = []
    for pair in ii_pairs:
        ii_exdmo.append(pair[0])
        ii_exvmo.append(pair[1])
    jj_exmo = []
    for pair in jj_pairs:
        jj_exmo += pair
            
   #jj_exmo = sorted(jj_exmo)
   #norb = len(jj_exmo)
   #jj_exdmo = jj_exmo[:norb//2]
   #jj_exvmo = jj_exmo[norb//2:]
    jj_exdmo = []
    jj_exvmo = []
    for pair in jj_pairs:
        jj_exdmo.append(pair[0])
        jj_exvmo.append(pair[1])
    if debug:
        print(f'ii_exmo: {ii_exmo}, ii_exdmo: {ii_exdmo}, ii_exvmo: {ii_exvmo}')
        print(f'jj_exmo: {jj_exmo}, jj_exdmo: {jj_exdmo}, jj_exvmo: {jj_exvmo}')
    dmo_in_ii_not_in_jj = list(filter(lambda x: x not in jj_exdmo, ii_exdmo))
    dmo_in_jj_not_in_ii = list(filter(lambda x: x not in ii_exdmo, jj_exdmo))
    vmo_in_ii_not_in_jj = list(filter(lambda x: x not in jj_exvmo, ii_exvmo))
    vmo_in_jj_not_in_ii = list(filter(lambda x: x not in ii_exvmo, jj_exvmo))
    if debug: print(dmo_in_ii_not_in_jj,dmo_in_jj_not_in_ii,vmo_in_ii_not_in_jj,vmo_in_jj_not_in_ii)
   #if npair_ii == npair_jj:
   #    if len(dmo_in_ii_not_in_jj) != len(dmo_in_jj_not_in_ii) or \
   #       len(vmo_in_ii_not_in_jj) != len(vmo_in_jj_not_in_ii):
   #       print(f'Strange! Dimensions not matched')
   #       print(dmo_in_ii_not_in_jj,dmo_in_jj_not_in_ii,vmo_in_ii_not_in_jj,vmo_in_jj_not_in_ii)
   #       print('Bombing out')
   #       sys.exit()
    if abs(len(dmo_in_ii_not_in_jj) - len(dmo_in_jj_not_in_ii)) != abs(npair_ii - npair_jj) or\
       abs(len(vmo_in_ii_not_in_jj) - len(vmo_in_jj_not_in_ii)) != abs(npair_ii - npair_jj):
           print(f'Strange! Dimensions not matched')
           print(dmo_in_ii_not_in_jj,dmo_in_jj_not_in_ii,vmo_in_ii_not_in_jj,vmo_in_jj_not_in_ii)
           print('Bombing out')
           sys.exit()

    diff_pair = vmo_in_ii_not_in_jj + vmo_in_jj_not_in_ii + dmo_in_ii_not_in_jj + dmo_in_jj_not_in_ii
    if debug:
        print(f'diff_pair: {diff_pair}')
   #if len(diff_pair) != 2 and debug:
   #    print(f'Difference more than two doubly occupied orbitals {diff_pair}. Matrix element = 0')

    return diff_pair
    
def two_lists_with_same_contents(listA,listB,debug=False):
    """
    Judge whether two lists have the same contents, regardless of their orders
    """

    lsame = False
    elm_in_A_not_in_B = list(filter(lambda x: x not in listB, listA))
    elm_in_B_not_in_A = list(filter(lambda x: x not in listA, listB))
    if len(listA) != len(listB):
        if debug:
            print('The two lists do not even have the same length')
            print(f'listA: {listA}')
            print(f'listB: {listB}')
        return lsame, elm_in_A_not_in_B, elm_in_B_not_in_A

    if len(elm_in_A_not_in_B) != 0 or len(elm_in_B_not_in_A) != 0:
        if debug:
            print('The two lists do not contain the same elements')
            print(f'Those in A but not in B: {elm_in_A_not_in_B}')
            print(f'Those in B but not in A: {elm_in_B_not_in_A}')
        return lsame,elm_in_A_not_in_B,elm_in_B_not_in_A

    lsame = True
    return lsame, [], []

def overlap_LCSD(onlist_l,idx_list_l,coefs_l,onlist_r,idx_list_r,coefs_r,debug=False):
    """
    Calculate overlap between two states as linear combinations of SDs
    Quick calculation is done using the indices lists. The on vector lists are used for
    debugging only
    """

    if debug: print('\nIn overlap_LCSD')

    ovrlap = 0.0
    for ii, idx_l in enumerate(idx_list_l):
        coefl = coefs_l[ii]
        for jj, idx_r in enumerate(idx_list_r):
            coefr = coefs_r[jj]
            if idx_l == idx_r: ovrlap += coefl*coefr

    return ovrlap

def overlap_CSFs(CSFbra,CSFket,debug=False):
    """     
    Calculate overlap between two CSFs
    """ 

    [onlist_l, idx_list_l, coefs_l] = CSFbra
    [onlist_r, idx_list_r, coefs_r] = CSFket

    return overlap_LCSD(onlist_l,idx_list_l,coefs_l,onlist_r,idx_list_r,coefs_r,debug)


def make_UCSF_state(list_ex_states,coefs_ex_states,debug=False):

    if debug: print('\nIn make_UCSF_state')

    idx_list_output = []
    onlist_output = []
    coef_output = []
    for ii, state in enumerate(list_ex_states):
        coef_state = coefs_ex_states[ii]
        onlist = state[0]
        idx_list = state[1]
        coef_vec = state[2]
        onlist_output += onlist
        idx_list_output += idx_list
        coef_output += (coef_vec*coef_state).tolist()

    coef_output = np.array(coef_output)
    if debug:
        for ii in range(len(coef_output)):
            print(onlist_output[ii],idx_list_output[ii],coef_output[ii])
       #Check normalization
        norm_state = np.linalg.norm(coef_output)
        assert np.isclose(norm_state,1.0)
        norm_state_2nd = overlap_LCSD(onlist_output,idx_list_output,coef_output,onlist_output,idx_list_output,coef_output)
        assert np.isclose(norm_state_2nd,1.0)

    return [onlist_output,idx_list_output,coef_output]

def prepare_UCSF_generic(
    list_CSF: List[List[Any]],
    sorted_mp2_ia_pairs: List[List[int]],
    group_mp2_ia_pairs: List[List[List[int]]],
    group_mp2_ampld: List[float],
    debug: bool = False,
) -> Tuple[List[Any], List[np.ndarray], List[List[Any]], List[np.ndarray], List[List[csr_matrix]]]:
    """Build U|CSF> for each CSF in a read-in list."""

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
        # basis: this CSF plus all its valid pair-excited CSFs
        list_pair_ex_space, list_pair_ex_comb = make_pair_ex_space_fast(onlist,onidx_list,coefvec,sorted_mp2_ia_pairs)
        # which basis states each ia pair connects
        list_iapair_st_pairs = make_Hmat_diagonal_space(None,None,None,list_pair_ex_space,list_pair_ex_comb,False,False)
        # generator matrix per ia pair, in this basis
        list_genmat = make_iapair_genmat_fast(group_mp2_ia_pairs,list_pair_ex_space,list_iapair_st_pairs,False)
        if len(list_genmat) == 0:
            ndim_space = len(list_pair_ex_space)  # no applicable pairs: U is identity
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

def make_list_genmat_for_sym_CSF(CSF1,CSF2,SOMO_DMO1,SOMO_DMO2,isym_sign,grouped_ia_pairs,list_theta,debug=False):
    """
    Prepare and combine list_genmats for symmetrized CSF of two sym partners CSF1 and 2.
    """

    if debug: print('\nIn make_list_genmat_for_sym_CSF')

    ungroupped_ia_pair = []
    for pairs in grouped_ia_pairs:
        for pair in pairs:
            ungroupped_ia_pair.append(pair)

    if debug: print(f'ungroupped_ia_pair: {ungroupped_ia_pair}')
    [onlist,onidx_list,coefvec] = CSF1
    list_pair_ex_space1, list_pair_ex_comb1 = make_pair_ex_space_fast(onlist,onidx_list,coefvec,ungroupped_ia_pair)
   #print('list_pair_ex_comb1:')
   #print(list_pair_ex_comb1)
   #print('list_pair_ex_space1:')
   #print(list_pair_ex_space1)
    [onlist,onidx_list,coefvec] = CSF2
    list_pair_ex_space2, list_pair_ex_comb2 = make_pair_ex_space_fast(onlist,onidx_list,coefvec,ungroupped_ia_pair)
   #print('list_pair_ex_space2:')
   #print(list_pair_ex_space2)
   #print('list_pair_ex_comb2:')
   #print(list_pair_ex_comb2)

    list_pair_ex_combine, list_corspnd, sym_CSF_vec = combine_two_list_ex_spaces(list_pair_ex_space1,list_pair_ex_space2,isym_sign,False)
    ndim = max(list_corspnd) + 1

   #print(f'list_corspnd: {list_corspnd}')
   #print(f'sym_CSF_vec: {sym_CSF_vec}')

    list_ungroupped_ia_pair = []
    for ia_pair in ungroupped_ia_pair:
        list_ungroupped_ia_pair.append([ia_pair])

    list_iapair_st_pairs1 = make_Hmat_diagonal_space(None,None,None,list_pair_ex_space1,list_pair_ex_comb1,False,False)
    list_iapair_st_pairs2 = make_Hmat_diagonal_space(None,None,None,list_pair_ex_space2,list_pair_ex_comb2,False,False)
    list_genmat1 = make_iapair_genmat_fast(list_ungroupped_ia_pair,list_pair_ex_space1,list_iapair_st_pairs1,False)
    list_genmat2 = make_iapair_genmat_fast(list_ungroupped_ia_pair,list_pair_ex_space2,list_iapair_st_pairs2,False)
   #print('list_iapair_st_pairs1:')
   #print(list_iapair_st_pairs1)
   #print('list_iapair_st_pairs2:')
   #print(list_iapair_st_pairs2)
   #print('list_genmat1:')
   #for genmat1 in list_genmat1:
   #    print(genmat1)
   #print('list_genmat2:')
   #for genmat2 in list_genmat2:
   #    print(genmat2)

    list_regroupped_ia_pairs = []

    list_genmat = []
    for ia_pair in grouped_ia_pairs:
        print(f'ia_pair in group: {ia_pair}, {len(ia_pair)}')
        if len(ia_pair) == 1:
           #print(ungroupped_ia_pair.index(ia_pair[0]),ia_pair)
            [pair] = ia_pair
            ind_ungroupped = ungroupped_ia_pair.index(pair)
            genmat1 = list_genmat1[ind_ungroupped]
            genmat2 = list_genmat2[ind_ungroupped]
            genmat = combine_genmats(genmat1,genmat2,list_corspnd,ndim)
            list_regroupped_ia_pairs.append(ia_pair)
            list_genmat.append(genmat)
        elif len(ia_pair) == 2:
            [[dmo1,vmo1],[dmo2,vmo2]] = ia_pair
           #print(dmo1,vmo1,dmo2,vmo2)
           #print(ungroupped_ia_pair.index([dmo1,vmo1]))
           #print(ungroupped_ia_pair.index([dmo2,vmo2]))
            genmat1_1 = list_genmat1[ungroupped_ia_pair.index([dmo1,vmo1])]
            genmat1_2 = list_genmat1[ungroupped_ia_pair.index([dmo2,vmo2])]
            genmat2_1 = list_genmat2[ungroupped_ia_pair.index([dmo1,vmo1])]
            genmat2_2 = list_genmat2[ungroupped_ia_pair.index([dmo2,vmo2])]
            norm1_1 = scipy.sparse.linalg.norm(genmat1_1)
            norm1_2 = scipy.sparse.linalg.norm(genmat1_2)
            norm2_1 = scipy.sparse.linalg.norm(genmat2_1)
            norm2_2 = scipy.sparse.linalg.norm(genmat2_2)
           #print(ia_pair)
           #print('genmat1_1:')
           #print(genmat1_1)
           #print('genmat1_2:')
           #print(genmat1_2)
           #print('genmat2_1:')
           #print(genmat2_1)
           #print('genmat2_2:')
           #print(genmat2_2)
            assert norm1_1 == norm2_2 and norm1_2 == norm2_1
            if np.isclose(norm1_1,0.0) and np.isclose(norm1_2,0.0) and np.isclose(norm2_1,0.0) and np.isclose(norm2_2,0.0):
               #print('Strange: both norm1_1 and norm1_2 = 0. If so, the ia_pair shall not be included')
                print('Strange: all four norms = 0. If so, the ia_pair shall not be included')
                print(ia_pair,SOMO_DMO1,SOMO_DMO2)
                print('Bombing out!')
                sys.exit()
            genmat_11_22 = combine_genmats(genmat1_1,genmat2_2,list_corspnd,ndim)
            genmat_12_21 = combine_genmats(genmat1_2,genmat2_1,list_corspnd,ndim)

            if not np.isclose(scipy.sparse.linalg.norm(genmat_11_22),0.0):
                list_regroupped_ia_pairs.append(ia_pair)
                list_genmat.append(genmat_11_22)
            if not np.isclose(scipy.sparse.linalg.norm(genmat_12_21),0.0):
                list_regroupped_ia_pairs.append(ia_pair)
                list_genmat.append(genmat_12_21)
                 
                
        elif len(ia_pair) == 4:
            print(f'Not yet coded for group pairs length = 4. Bombing out!')
            sys.exit()
        else:
            print(f'Length of pairs shall be within 1, 2, 4 only. {ia_pair}. Bombing out!')
            sys.exit()

    if debug:
        print(f'regroupped ia pairs: {list_regroupped_ia_pairs}')
        print('combined list_genmat:')
        for genmat in list_genmat:
            print(genmat)

    return list_regroupped_ia_pairs, list_genmat, list_pair_ex_combine, sym_CSF_vec

def combine_genmats(genmat1,genmat2,list_corspnd,ndim):
    """
    Combine two genmats
    """

    genmat = csr_matrix((ndim,ndim))
    ndim1 = genmat1.shape[0]
    assert ndim1 < ndim
   #print(genmat.shape,genmat1.shape)
    genmat[0:ndim1,0:ndim1] = genmat1

    row, col = genmat2.nonzero()
   #print(row)
   #print(col)
    for ii in range(len(row)):
       irow = row[ii]
       icol = col[ii]
       irow_match = list_corspnd[irow]
       icol_match = list_corspnd[icol]
       genmat[irow_match,icol_match] = genmat2[irow,icol]

   #Makre sure genmat is antisymmetric
    assert np.isclose(scipy.sparse.linalg.norm(genmat + genmat.transpose()),0.0)

    return genmat
        
def combine_two_list_ex_spaces(list_ex_space1,list_ex_space2,isign,debug=False):
    """
    Combine two list_ex_spaces to one and also output the indices correlation matrix
    """

    if debug: print('\nIn combine_two_list_ex_spaces')

    list_ex_space = copy.deepcopy(list_ex_space1)
    list_corspnd = []
    for iCSF2, CSF in enumerate(list_ex_space2):
        lfound = False
        for ii, CSF1 in enumerate(list_ex_space1):
            Selm = overlap_CSFs(CSF,CSF1)
            if not np.isclose(Selm,0.0):
                if not np.isclose(abs(Selm),1.0):
                    print('Strange! Fractional overlap is detected. Bombing out!')
                    print('CSF:')
                    print(CSF)
                    print('CSF1:')
                    print(CSF1)
                    sys.exit()
                if np.isclose(Selm,-1.0):
                    print('Strange! -1 overlap detected. Bombing out!')
                    sys.exit()
                lfound = True
                if iCSF2 == 0 and lfound:
                    print(f'The 0th CSF in list_ex_space2 is found in list_ex_space2. This is unreasonable. Bombing out!')
                    sys.exit()
                list_corspnd.append(ii)
                break
        if not lfound:
            list_ex_space.append(CSF)
            list_corspnd.append(len(list_ex_space)-1)

    sym_CSF_vec = np.zeros(len(list_ex_space))

    sym_CSF_vec[0] = np.sqrt(0.5)
    sym_CSF_vec[len(list_ex_space1)] = np.sqrt(0.5)
    if isign < 0: sym_CSF_vec[len(list_ex_space1)] = -np.sqrt(0.5)

    return list_ex_space,list_corspnd, sym_CSF_vec

def pick_pairex_within_CAS(list_list_pair_ex_space,list_sym_CSF_vec,actmo_start,actmo_end,l_axial_sym,Enuc,obt,tbt,nparal=1,list_mo_exclud=[],debug=False):
    """
    Within each pair_ex_space, pick out the states that are obtained from the 0th CSF
    by pair excitation within CAS
    """

    if debug: print('\nIn pick_pairex_within_CAS')

    
    list_list_pairex_CSF_vec = []
    list_list_pairex_CSF = []
    n_total_CSF_in_CAS = 0
    for irefCSF, list_pair_ex_space in enumerate(list_list_pair_ex_space):
        sym_CSF_vec = list_sym_CSF_vec[irefCSF]
        ind_ref_CSF = np.where(sym_CSF_vec != 0.0)[0]
        ind_ex_CSF = np.where(sym_CSF_vec == 0.0)[0]
        list_set_dmo_ref = []
        for ii in ind_ref_CSF:
            list_set_dmo_ref.append(set(dmo_in_SD(list_pair_ex_space[ii][0][0])))

       #print(ii,ind_ref_CSF,ind_ex_CSF)
        # print(f'\n{ii,list_set_dmo_ref}')
        ind_ex_from_ref = []
        for iex in ind_ex_CSF:
            set_dmo_exCSF = set(dmo_in_SD(list_pair_ex_space[iex][0][0]))
            for jref, set_dmo_ref in enumerate(list_set_dmo_ref):
                dmo_diff = set_dmo_ref^set_dmo_exCSF
               #print(iex,jref,set_dmo_ref,set_dmo_exCSF,dmo_diff)
                l_within_CAS = True
                for mo in dmo_diff:
                    if mo > actmo_end or mo < actmo_start or mo in list_mo_exclud:
                        l_within_CAS = False
                        break
                if not l_within_CAS: continue
                if iex in ind_ex_from_ref: continue
               #print('This CSF is connected to ref CSF(s) by pair excitation within CAS')
                ind_ex_from_ref.append(iex)

        list_pairex_CSF_vec = []
        ndim = len(list_pair_ex_space)
        vec0 = np.zeros(ndim)
        if len(ind_ex_from_ref) != 0:
            # print('\nThe following CSFs are obtained from ref CSF(s) by pair excitations within CAS')
            list_exCSF_E = []
            for iex in ind_ex_from_ref:
                E_CSF = Helm_between_CSFs(Enuc,obt,tbt,list_pair_ex_space[iex],list_pair_ex_space[iex])
                list_exCSF_E.append(E_CSF)
                # print(iex,dmo_in_SD(list_pair_ex_space[iex][0][0]),E_CSF)

#zip(*sorted(zip(list_improve,list_ia_one_CSF)))

            if l_axial_sym:
                list_refCSFs = []
                coefs_ref = []
                for iref in ind_ref_CSF:
                    list_refCSFs.append(list_pair_ex_space[iref])
                    coefs_ref.append(sym_CSF_vec[iref])
    
                coefs_ref = np.array(coefs_ref)
                sym_ref_CSF = LC_CSFs(list_refCSFs,coefs_ref)
               #sorted_ex_CSF_E, sorted_ind_ex = zip(*sorted(zip(list_exCSF_E,ind_ex_from_ref)))
               #sorted_ex_CSF_E = list(sorted_ex_CSF_E)
               #sorted_ind_ex = list(sorted_ind_ex)
               #print('\nE-sorted exCSFs:')
               #for iex_ind in range(len(sorted_ind_ex)):
               #    print(sorted_ind_ex[iex_ind],sorted_ex_CSF_E[iex_ind])
                list_ref_ex_CSFs = [sym_ref_CSF]
                for iex in ind_ex_from_ref:
                    list_ref_ex_CSFs.append(list_pair_ex_space[iex])

                if nparal > 1:
                    Hmat = construct_Hmat_CSFs_paral_triu(list_ref_ex_CSFs,Enuc,obt,tbt,nparal)
                else:
                    Hmat = construct_Hmat_CSFs(list_ref_ex_CSFs,Enuc,obt,tbt)
                print('\nHamiltonian matrix of ref CSF and those obtained from pair excitations\n')
                print_matrix(Hmat)
               #Hmat_sparse = csr_matrix(Hmat)
               #_, psi_GS = get_ground_state(Hmat_sparse)
               #print(f'\nGround state eigenvector: {psi_GS}')
                degen_thrsh = 1.0e-7
                list_pairing = []
                for iex_bas in range(1,Hmat.shape[0]-1):
                    iex = iex_bas - 1
                    l_paired = False
                    for item in list_pairing:
                        if iex in item:
                            l_paired = True
                            break
                    if l_paired: continue
                    l_pairing = False
                    for jex_bas in range(iex_bas+1,Hmat.shape[0]):
                        jex = jex_bas - 1
                        if abs(Hmat[iex_bas,iex_bas] - Hmat[jex_bas,jex_bas]) < degen_thrsh:
                            list_pairing.append([iex,jex])
                            l_pairing = True
                            break
                    if not l_pairing: list_pairing.append([iex])
                iex = len(ind_ex_from_ref)-1
                l_paired = False
                for item in list_pairing:
                    if iex in item: l_paired = True
                if not l_paired: list_pairing.append([iex])
                print('\nPairing of the exCSFs based on their degeneracies:')    
                print(list_pairing)

                for item in list_pairing:
                    if len(item) == 1:
                        iex_ind = ind_ex_from_ref[item[0]]
                        ex_CSF_vec = copy.deepcopy(vec0)
                        ex_CSF_vec[iex_ind] = 1.0
                       #print(f'Adding 1.0 to {iex_ind}')
                    elif len(item) == 2:
                        [iex,jex] = item
                        iex_bas,jex_bas = iex+1, jex+1
                       #isign = round(np.sign(psi_GS[iex_bas]) * np.sign(psi_GS[jex_bas]))
                        assert np.isclose(abs(Hmat[0,iex_bas]),abs(Hmat[0,jex_bas]))
                        isign = round(np.sign(Hmat[0,iex_bas]) * np.sign(Hmat[0,jex_bas]))
                        iex_ind = ind_ex_from_ref[iex]
                        jex_ind = ind_ex_from_ref[jex]
                        ex_CSF_vec = copy.deepcopy(vec0)
                        ex_CSF_vec[iex_ind], ex_CSF_vec[jex_ind] = np.sqrt(0.5), np.sqrt(0.5)
                        if isign < 0: ex_CSF_vec[jex_ind] *= -1.0
                       #print(f'Adding sqrt(0.5) to {iex_ind,jex_ind}, {ex_CSF_vec[iex_ind],ex_CSF_vec[jex_ind]}')
                    else:
                        print(f'So far, only double degeneracy is supported. {item}. Bombing out!')
                        sys.exit()

                    list_pairex_CSF_vec.append(ex_CSF_vec)

                # print('\nCollected ex_CSF_vec:')
                # for item in list_pairex_CSF_vec: print(csr_matrix(item))
                        

            else:
                for iex in ind_ex_from_ref:
                    ex_CSF_vec = copy.deepcopy(vec0)
                    ex_CSF_vec[iex] = 1.0
                    list_pairex_CSF_vec.append(ex_CSF_vec)
                
                # print('\nCollected ex_CSF_vec:')
                # for item in list_pairex_CSF_vec: print(csr_matrix(item))

        list_pairex_CSF_vec = [sym_CSF_vec] + list_pairex_CSF_vec
        list_list_pairex_CSF_vec.append(list_pairex_CSF_vec)
       #Get the true pairex CSFs for future use, not just the vectors
        list_pairex_CSF = []
        for CSFvec in list_pairex_CSF_vec:
            assert len(CSFvec) == len(list_pair_ex_space)
            list_pairex_CSF.append(LC_CSFs(list_pair_ex_space,CSFvec))

        assert len(list_pairex_CSF) == len(list_pairex_CSF_vec)
        n_total_CSF_in_CAS += len(list_pairex_CSF)

        list_list_pairex_CSF.append(list_pairex_CSF)
        # print(f'Dimension reduction for CSF Group {irefCSF} from {len(list_pair_ex_space)} to {len(list_pairex_CSF)}')

    assert len(list_list_pairex_CSF_vec) == len(list_list_pairex_CSF)
    print(f'\nTotal number of CSFs in CAS leftover {n_total_CSF_in_CAS}')
            
    return list_list_pairex_CSF_vec, list_list_pairex_CSF

def remove_pairex_in_CAS(actmo_start,actmo_end,list_list_ia,list_list_genmat,list_list_theta,l_use_decomp_genmat=False,list_list_decomp_genmat=[]):
    """
    Remove the ia pair between active orbitals
    """

    print('\nIn remove_pairex_in_CAS')

    assert len(list_list_ia) == len(list_list_genmat)
    assert len(list_list_genmat) == len(list_list_theta)
    if l_use_decomp_genmat: assert len(list_list_theta) == len(list_list_decomp_genmat)

    list_list_ia_noCAS = []
    list_list_genmat_noCAS = []
    list_list_theta_noCAS = []
    list_list_decomp_genmat_noCAS = []
    for iref_CSF in range(len(list_list_ia)):
        print(f'Removing inCAS Ex for CSF group {iref_CSF}')
        list_ia_noCAS = copy.deepcopy(list_list_ia[iref_CSF])
        list_genmat_noCAS = copy.deepcopy(list_list_genmat[iref_CSF])
        list_theta_noCAS = copy.deepcopy(list_list_theta[iref_CSF])
        if l_use_decomp_genmat: list_decomp_genmat_noCAS = copy.deepcopy(list_list_decomp_genmat[iref_CSF])

        list_l_remove = [False] * len(list_ia_noCAS)
        for ipairs in range(len(list_ia_noCAS)):
            pairs = list_ia_noCAS[ipairs]
            for pair in pairs:
                if pair[0] >= actmo_start and pair[0] <= actmo_end and \
                   pair[1] >= actmo_start and pair[1] <= actmo_end:
                    list_l_remove[ipairs] = True
                    break
            if list_l_remove[ipairs]: print(f'To remove {pairs}')

        for  ipairs in range(len(list_ia_noCAS)-1,-1,-1):
            if list_l_remove[ipairs]:
                del list_ia_noCAS[ipairs], list_genmat_noCAS[ipairs], list_theta_noCAS[ipairs]
                if l_use_decomp_genmat: del list_decomp_genmat_noCAS[ipairs]
                        
        print(f'Resulting external pair ex for CSF group {iref_CSF}: {list_ia_noCAS}')
        assert len(list_ia_noCAS) == len(list_genmat_noCAS)
        assert len(list_ia_noCAS) == len(list_theta_noCAS)
        if l_use_decomp_genmat: assert len(list_ia_noCAS) == len(list_decomp_genmat_noCAS)
        list_list_ia_noCAS.append(list_ia_noCAS)
        list_list_genmat_noCAS.append(list_genmat_noCAS)
        list_list_theta_noCAS.append(list_theta_noCAS)
        if l_use_decomp_genmat: list_list_decomp_genmat_noCAS.append(list_decomp_genmat_noCAS)


    return list_list_ia_noCAS, list_list_genmat_noCAS, list_list_theta_noCAS, list_list_decomp_genmat_noCAS

def separate_ia_pairs_internal_external(list_list_ia,actmo_start,actmo_end,list_mo_exclud=[],debug=False):
    """
    Separate the ia pairs into internal (within active space) and external (the rest) sets
    """

    list_list_ia_internal = []
    list_list_ia_external = []

    for iref, list_ia in enumerate(list_list_ia):
        if debug: print(f'CSF group {iref}: list_ia: {list_ia}')
        list_ia_internal = []
        list_ia_external = []
        for ia_pairs in list_ia:
            l_internal = True
            for pair in ia_pairs:
                if min(pair) < actmo_start or max(pair) > actmo_end or bool(set(pair) & set(list_mo_exclud)): l_internal = False

            if l_internal:
                list_ia_internal.append(ia_pairs)
            else:
                list_ia_external.append(ia_pairs)

       #For excitation between degenerate shells, there may be duplicate ia_pairs.
       #Duplicate pairs are removed
        list_l_remove = [False] * len(list_ia_internal)
        for ipair in range(len(list_ia_internal)):
            for jpair in range(ipair+1,len(list_ia_internal)):
                if list_ia_internal[jpair] == list_ia_internal[ipair]: list_l_remove[jpair] = True
        for ipair in range(len(list_ia_internal)-1,-1,-1):
            if list_l_remove[ipair]: del list_ia_internal[ipair]

        list_l_remove = [False] * len(list_ia_external)
        for ipair in range(len(list_ia_external)):
            for jpair in range(ipair+1,len(list_ia_external)):
                if list_ia_external[jpair] == list_ia_external[ipair]: list_l_remove[jpair] = True
        for ipair in range(len(list_ia_external)-1,-1,-1):
            if list_l_remove[ipair]: del list_ia_external[ipair]
        if debug:
            print(f'\nFor refCSF group {iref}:')
            print(f'internal ia pairs: {list_ia_internal}')
            print(f'external ia pairs: {list_ia_external}')

        list_list_ia_internal.append(list_ia_internal)
        list_list_ia_external.append(list_ia_external)

    return list_list_ia_internal, list_list_ia_external

def LC_CSFs(list_CSF,coefs,l_check_norm=False):
    """
    Linearly combine a list of CSFs using the input coefficients and return the resultant CSF
    """

   #print(coefs)

    assert len(coefs) == len(list_CSF)

    onlist_res = []
    idx_list_res = []
    coefs_res = []
    for ii in range(len(coefs)):
        CSF = copy.deepcopy(list_CSF[ii])
        CSF[2] *= coefs[ii]
        onlist_res += CSF[0]
        idx_list_res += CSF[1]
        coefs_res += CSF[2].tolist()

    coefs_res = np.array(coefs_res)
    res_CSF = [onlist_res,idx_list_res,coefs_res]
   #Check normality
    if l_check_norm:
        Selm = overlap_CSFs(res_CSF,res_CSF)
        assert np.isclose(Selm,1.0)

    return res_CSF

def prepare_UCSF_for_one_CSF(
    CSF: List[Any],
    group_mp2_ia_pairs: List[List[Tuple[int, int]]],
    group_mp2_ampld: List[List[float]],
    debug: bool = False,
) -> Tuple[List[Any], np.ndarray, List[Any], np.ndarray, List[Any]]:
    """Build U|CSF> for a single CSF."""

    if debug: print('\nIn prepare_UCSF_for_one_CSF')

    ungroupped_ia_pair = []
    for pairs in group_mp2_ia_pairs:  # flatten grouped pairs, one genmat per pair
        for pair in pairs:
            ungroupped_ia_pair.append(pair)


    [UCSF], [Uvec], [list_pair_ex_space], [Umat], [list_genmat] = prepare_UCSF_generic([CSF],ungroupped_ia_pair,group_mp2_ia_pairs,group_mp2_ampld,debug)
    return UCSF, Uvec, list_pair_ex_space, Umat, list_genmat

def pair_excitation_space_and_generators_of_one_CSF(
    CSF: List[Any],
    group_mp2_ia_pairs: List[List[Tuple[int, int]]],
) -> Tuple[List[Any], List[csr_matrix]]:
    """prepare_UCSF_for_one_CSF's pair-excitation space and generators, by the same calls, without the rotation: callers
    that pass zero angles read only these two."""
    ungroupped_ia_pair = [pair for pairs in group_mp2_ia_pairs for pair in pairs]
    [onlist, onidx_list, coefvec] = CSF
    list_pair_ex_space, list_pair_ex_comb = make_pair_ex_space_fast(onlist, onidx_list, coefvec, ungroupped_ia_pair)
    list_iapair_st_pairs = make_Hmat_diagonal_space(None, None, None, list_pair_ex_space, list_pair_ex_comb, False, False)
    list_genmat = make_iapair_genmat_fast(group_mp2_ia_pairs, list_pair_ex_space, list_iapair_st_pairs, False)
    return list_pair_ex_space, list_genmat

class PairScreenOfOneCSF:
    """Whether a pair group can excite one CSF, by make_pair_ex_space_fast's own inclusion rule. The CSF's open shells
    and orbital occupations are computed once, on first use, instead of once per pair group."""

    def __init__(self, CSF: List[Any]) -> None:
        self.list_ref_SD, self.list_ref_coef = CSF[0], CSF[2]
        self.list_somo: Optional[List[Any]] = None
        self.occupation_of_orbital: dict = {}

    def occupation(self, orb: Any) -> float:
        if orb not in self.occupation_of_orbital:
            self.occupation_of_orbital[orb] = nocc_spatial_orb_LCSD(self.list_ref_SD, self.list_ref_coef, orb)
        return self.occupation_of_orbital[orb]

    def group_can_excite(self, group_mp2_ia_pairs: List[List[Tuple[int, int]]]) -> bool:
        """False only when make_pair_ex_space_fast would keep no pair, i.e. return the reference alone."""
        if self.list_somo is None:
            self.list_somo = open_shells_of_the_reference(self.list_ref_SD)
        return any([pair_enters_the_excitation_space(pair, self.list_somo, [], self.occupation)
                    for pairs in group_mp2_ia_pairs for pair in pairs])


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

def nocc_spatial_orb_SD(onvec,p_spatialmo):
    """
    Return occupation number of a spatial orbital in a SD with ON vector onvec
    """

    pa, pb = p_spatialmo*2, p_spatialmo*2+1

    np = onvec[pa] + onvec[pb]

    return np

def nocc_spatial_orb_LCSD(onlist,coefvec,p_spatialmo):
    """
    Return average occupation number of a spatial orbital in a linear combination of SDs
    """

    np = 0.0
    for ii, on in enumerate(onlist):
        coef = coefvec[ii]
        np += coef*coef*nocc_spatial_orb_SD(on,p_spatialmo)

    return np

def dmo_in_SD(onvec):
    """
    Return a list of doubly occupied orbitals of an ON vector
    """

    list_dmo = []
    n_spatial = len(onvec) // 2
    for ii in range(n_spatial):
        occ = onvec[2*ii] + onvec[2*ii+1]
        if np.isclose(occ,2.0): list_dmo.append(ii)

    return list_dmo

def SD_CSF_CoupCoef(S_by2,M_by2,tN_by2,sigma_by2):
    """
    The Clebsch-Gordan coefficients in Eq. 2.6.5 and 2.6.6 of the Helgaker book.
    All inputs are integers and are the variables in the equations multiplied by 2.
    """

    if sigma_by2 != 1 and sigma_by2 != -1:
        print(f'sigma_by2 {sigma_by2}, is neither 1 or -1')
        print('Bombing out')
        sys.exit()

    S = float(S_by2) / 2.0
    M = float(M_by2) / 2.0
    sigma = float(sigma_by2) / 2.0

    if tN_by2 == 1:
        CoupCoef = S + 2.0*sigma*M
        CoupCoef /= 2.0*S
        CoupCoef = np.sqrt(CoupCoef)
    elif tN_by2 == -1:
        CoupCoef = S + 1.0 - 2.0*sigma*M
        CoupCoef /= 2.0*(S+1.0)
        CoupCoef = np.sqrt(CoupCoef)
        CoupCoef *= -2.0*sigma
    else:
        print(f'Unrecognized tN_by2 {tN_by2}, which shall only be +1 and -1.')
        print('Bombing out!')
        sys.exit()

    return CoupCoef

    
def generate_CASCI_space(Norb_total: int,
                         Nel_total: int,
                         Nactorb: int,
                         Nactel: int,
                         S_by2: int,
                         list_seniority: List[int] = None,
                         list_mo_exclud: List[int] = [],
                         l_pair_ex: bool = True,
                         l_single_spin_coupling: bool = False,
                         debug: bool = False) -> Tuple[List[Any], List[Any]]:
    """
    Generate all CSFs in a CAS space with total spin S. The integral SX2 is read-in
    as S_by2. S_by2 also gives the minimum number of singly occupied orbitals
    in the CAS space.

    l_single_spin_coupling: if True, only the first genealogically-coupled spin
        function is generated for each SOMO/DMO orbital assignment, instead of
        all f(s) (Catalan-related) spin-coupling prototypes. Use this when the
        caller only wants one canonical CSF per orbital-occupation pattern (e.g.
        main.py, which used to generate all f(s) and immediately discard all but
        the first via a post-hoc filter). Defaults to False to preserve the
        historical behavior of returning every spin-coupling prototype.

    returns: list_CSF: list of CSFs in the CAS space
             list_SOMO_DMO: list of SOMO and DMO orbitals for each CSF
    """

    from itertools import combinations
    import copy

    if list_seniority is None:
        list_seniority = []

    if debug: print('\nIn generate_CASCI_space')

    N_SOMO_min = S_by2
    if (Nactel - S_by2) % 2 != 0:
        print(f'The number of active electrons {Nactel} is inconsistent with SX2 {S_by2}')
        print('Bombing out!')
        sys.exit()

    N_SOMO_max = min(2*Nactorb - Nactel, Nactel)

    Ninactorb = (Nel_total - Nactel) // 2
    if debug: 
        print(f'N_SOMO_min {N_SOMO_min}, N_SOMO_max {N_SOMO_max}')
        print(f'# of inactive orbitals: {Ninactorb}')

    onvec_core = np.zeros([2*Norb_total])
    onvec_core[0:2*Ninactorb] = 1.0
    if debug: print(f'onvec_core: {onvec_core}')

    list_actmo = []
    for orb in range(Ninactorb,Ninactorb+Nactorb):
        if orb in list_mo_exclud: continue
        list_actmo.append(orb)

    array_of_1_one = np.ones(1)
    list_CSF = []
    list_SOMO_DMO = []
    if len(list_seniority) != 0:
        lbomb = False
        if min(list_seniority) < N_SOMO_min: lbomb = True
        if max(list_seniority) > Nactel:
            lbomb = True
            print('seniority > # of active electrons')
        for seniority in list_seniority:
            if (seniority + N_SOMO_min) % 2 != 0: lbomb = True

        if lbomb:
            print(f'Incompatible list_seniority: {list_seniority} and N_SOMO_min: {N_SOMO_min}')
            print('Bombing out!')
            sys.exit()

    else:
        for N_SOMO in range(N_SOMO_min, N_SOMO_max+1,2):
            list_seniority.append(N_SOMO)

    print(f'list_seniority: {list_seniority}')
   #for N_SOMO in range(N_SOMO_min, N_SOMO_max+1,2):
    for N_SOMO in list_seniority:

        N_alpha = (N_SOMO + S_by2) // 2
        N_beta  = (N_SOMO - S_by2) // 2

        l_opensh = False
        if N_SOMO != 0: 
            l_opensh = True
            list_CSF_prototype = geneological_SD_CSF(N_alpha, N_beta,False)
            if l_single_spin_coupling:
                list_CSF_prototype = list_CSF_prototype[:1]
            if debug:
                print(f'\n# of SOMOs: {N_SOMO}')
                print(f'Dimension of list_CSF_prototype {len(list_CSF_prototype)}')
                print('Compare it with Fig 2.1 of Helgaker book')

        Nel_pair = Nactel - N_SOMO
        if Nel_pair % 2 != 0:
             print(f'Nactel, {Nactel}, N_SOMO, {N_SOMO}, Nel_pair, {Nel_pair} not even')
             print(f'Bombing out')
             sys.exit()
        Ndmo = Nel_pair // 2
        list_SOMO_comb = list(combinations(list_actmo,N_SOMO))
       #print(list_SOMO)
        for SOMO_comb in list_SOMO_comb:

            list_CSF_SOMO = []
            if l_opensh:
                for CSF_proto in list_CSF_prototype:
               #    print(CSF_proto)
                    onlist = []
                    for iSD, SD in enumerate(CSF_proto[0]):
                        onvec = copy.deepcopy(onvec_core)
                        for iSOMO, SOMO in enumerate(SOMO_comb):
                            onvec[2*SOMO:2*SOMO+2] = SD[2*iSOMO:2*iSOMO+2]

                       #if debug:
                       #    print(SOMO_comb,SD)
                       #    print(onvec)
                        onlist.append(onvec)

                    list_CSF_SOMO.append(onlist)


                assert len(list_CSF_prototype) == len(list_CSF_SOMO)
               #print(list_CSF_SOMO)
               
            list_left_orb = copy.deepcopy(list_actmo)
            for SOMO in SOMO_comb:
                list_left_orb.remove(SOMO)
           #print(f'SOMOs: {SOMO_comb}, left over orbitals: {list_left_orb}')
            if l_pair_ex:
                # All DMO assignments are needed, so materialize the full list and
                # sanity-check that itertools.combinations yields it in ascending
                # (smallest-sum-first) order, as the rest of this loop assumes.
                list_DMO_comb = list(combinations(list_left_orb,Ndmo))
                dmo_sum_1st = np.sum(list_DMO_comb[0])
            else:
                # Only the first (lowest-index) DMO assignment is ever used below
                # (the loop breaks after one iteration), so avoid materializing
                # every combination just to discard all but the first.
                list_DMO_comb = [next(combinations(list_left_orb,Ndmo))]
            for DMO_comb in list_DMO_comb:
                if l_pair_ex:
                    dmo_sum = np.sum(DMO_comb)
                    if dmo_sum < dmo_sum_1st:
                        print('The 0th DOM_comb does not give the smallest summation. Watching out!!!')
                        print(list_DMO_comb[0],DMO_comb)
                        sys.exit()
                list_VMO = copy.deepcopy(list_left_orb)
                for MO in DMO_comb:
                    list_VMO.remove(MO)

                if debug: print(f'SOMOs: {SOMO_comb}, DMOs: {DMO_comb}, VMOs: {list_VMO}')

                if l_opensh:
                    for iCSF_SOMO, CSF_SOMO in enumerate(list_CSF_SOMO):
                        onlist = []
                        onidx_list = []
                       #print(CSF_SOMO)
                        for on in CSF_SOMO:
                            onvec = copy.deepcopy(on)
                           #print(f'onvec: {onvec}')
                            for dmo in DMO_comb:
                                onvec[2*dmo:2*dmo+2] = 1.0
                           #print(onvec)
                            onlist.append(onvec)
                            onidx_list.append(get_on_idx(onvec))
                        list_CSF.append([onlist,onidx_list,list_CSF_prototype[iCSF_SOMO][2]])
                        list_SOMO_DMO.append([SOMO_comb,DMO_comb])
                else:
                    onvec = copy.deepcopy(onvec_core)
                    for dmo in DMO_comb:
                        onvec[2*dmo:2*dmo+2] = 1.0

                    onidx = get_on_idx(onvec)
                    list_CSF.append([[onvec],[onidx],array_of_1_one])
                    list_SOMO_DMO.append([SOMO_comb,DMO_comb])

               #Only the first in the combinations of dmos is considered if no pair excitaitons are considered
                if not l_pair_ex: break

   #print(list_CSF[0])
   #print(list_CSF[-1])
    n_CSF = len(list_CSF)
    print(f'Total # of CSF states: {n_CSF}')

   #Check whether the CSFs are all orthonormal and have desired spin eigenvalues
    if debug: check_spin_adapted_CSF(list_CSF,S_by2)

    return list_CSF, list_SOMO_DMO


def geneological_SD_CSF(N_alpha, N_beta,debug=False,l_get_op=False):
    """
    Geneological coupling between SDs and CSFs with specific numbers of alpha and
    beta electrons
    """

    if debug: print(f'\nIn geneological_SD_CSF, N_alpha = {N_alpha}, N_beta = {N_beta}')


    N_open = N_alpha + N_beta
    list_SOMO = []
    for i in range(N_open):
        list_SOMO.append(i)
    
    from itertools import combinations

    comb_alpha_orb = list(combinations(list_SOMO,N_alpha))
    if debug: print(comb_alpha_orb)
    
    list_pvec = []
    list_tvec = []
    for item in comb_alpha_orb:
        pvec = np.full(N_open,-1)
        for orb in item:
            pvec[orb] = 1
    
       #print(pvec)
        list_pvec.append(pvec)
        l_tvec = True
        for orb in range(N_open):
            if np.sum(pvec[:orb]) < 0:
                l_tvec = False
                break
    
        if l_tvec: list_tvec.append(pvec)
    
    
    if debug:
        print('\nlist_pvec:')
        for pvec in list_pvec:
            print(pvec)
        print('\nlist_tvec:')
        for tvec in list_tvec:
            print(tvec)

    list_Pvec = []
    for item in list_pvec:
       #print(item)
        Pvec = np.full(N_open,0)
        for i in range(len(item)):
           #print(i,np.sum(item[:i+1]))
            Pvec[i] = np.sum(item[:i+1])
       #print(Pvec)
        list_Pvec.append(Pvec)
    
    list_Tvec = []
    for item in list_tvec:
       #print(item)
        Tvec = np.full(N_open,0)
        for i in range(len(item)):
           #print(i,np.sum(item[:i+1]))
            Tvec[i] = np.sum(item[:i+1])
       #print(Tvec)
        list_Tvec.append(Tvec)
    
    if debug:
        print('\nlist_Pvec:')
        for Pvec in list_Pvec:
            print(Pvec)
        print('\nlist_Tvec:')
        for Tvec in list_Tvec:
            print(Tvec)

    list_CSF = []
    list_C_op = []
    
    #loop over all CSFs
    for iCSF in range(len(list_Tvec)):
        Tvec = list_Tvec[iCSF]
        tvec = list_tvec[iCSF]
        list_Pvec_include = []
        list_pvec_include = []
        coef_p_t = []
        onlist = []
        onidx_list = []
        C_op_total = FermionOperator()
       #Kick out Pvec and pvec if |P_N| > T_N 
        for iSD in range(len(list_Pvec)):
            Pvec = list_Pvec[iSD]
            pvec = list_pvec[iSD]
            l_include = True
            CoupCoef = 1.0
            for orb in range(N_open):
                if abs(Pvec[orb]) > Tvec[orb]:
                    l_include = False
                    break
                Tn_by2, Pn_by2, tn_by2, pn_by2 = Tvec[orb], Pvec[orb], tvec[orb], pvec[orb]
                CoupCoef *= SD_CSF_CoupCoef(Tn_by2, Pn_by2, tn_by2, pn_by2)
            if not l_include: continue
            list_Pvec_include.append(Pvec)
            list_pvec_include.append(pvec)
            coef_p_t.append(CoupCoef)
            onvec = np.zeros([2*N_open])
            for orb in range(N_open):
                if pvec[orb] == 1:
                    onvec[2*orb]   = 1.0
                    a_dagger = FermionOperator((2*orb,1),1.0)
                else:
                    onvec[2*orb+1] = 1.0
                    a_dagger = FermionOperator((2*orb+1,1),1.0)
                if orb == 0:
                    C_op = a_dagger
                else:
                    C_op = a_dagger*C_op
            onlist.append(onvec)
            onidx_list.append(get_on_idx(onvec))
            C_op *= CoupCoef
            C_op_total += C_op
    
        coef_p_t = np.array(coef_p_t)
        list_CSF.append([onlist,onidx_list,coef_p_t])
        list_C_op.append(C_op_total)

    if debug: check_spin_adapted_CSF(list_CSF,N_alpha-N_beta)

    if debug:
        print('\nlist_CSF in geneological_SD_CSF:')
        for iCSF, CSF in enumerate(list_CSF):
            print(f'\nCSF{iCSF}')
            print(CSF)
            print(f'\nTvec: {list_Tvec[iCSF]}')
            if l_get_op:
                print('\nCreation operator:')
                print(list_C_op[iCSF])
        

    if not l_get_op: 
        return list_CSF
    else:
        return list_CSF, list_C_op


def check_spin_adapted_CSF(list_CSF,S_by2):
    """
    Check whether the list of CSFs generated by geneological coupling of SDs
    are eigenstates of S^2 and Sz with appropriate eigenvalue. Also check
    their orthonormality
    """

    n_spinorb = len(list_CSF[0][0][0])
   #n_open = N_alpha + N_beta
   #n_spinorb = 2*n_open

   #S_by2 = N_alpha - N_beta
    M_eigval = float(S_by2)*0.5
    S_sq_eigval = float(S_by2)*0.5*(float(S_by2)*0.5+1.0)

    Ssq_op = get_S_squared(n_spinorb)
    Sz_op  = get_S_z(n_spinorb)

    #Check orthonormality
    for iCSF, CSF_bra in enumerate(list_CSF):
        for jCSF in range(iCSF,len(list_CSF)):
            CSF_ket = list_CSF[jCSF]
            Selm = overlap_LCSD(CSF_bra[0],CSF_bra[1],CSF_bra[2],CSF_ket[0],CSF_ket[1],CSF_ket[2])
            if iCSF == jCSF and not np.isclose(Selm,1.0):
                print(f'CSF {iCSF} not normalized: {Selm}. Bombing out!')
                sys.exit()
            if iCSF != jCSF and not np.isclose(Selm,0.0):
                print(f'CSFs {iCSF, jCSF} not orthogonal: {Selm}. Bombing out!')
                sys.exit()

        lSsqeig, Ssqeig = judge_eigen_on_list(Ssq_op,CSF_bra[0],CSF_bra[1],CSF_bra[2],S_sq_eigval)
        lSzeig, Szeig = judge_eigen_on_list(Sz_op,CSF_bra[0],CSF_bra[1],CSF_bra[2],M_eigval)
        if not lSsqeig:
            print(f'CSF {iCSF} is not an eigenstate of S^2. Bombing out')
            for iSD in range(len(CSF_bra[0])):
                print(CSF_bra[2][iSD],CSF_bra[0][iSD])
            sys.exit()
        if not lSzeig:
            print(f'CSF {iCSF} is not an eigenstate of Sz. Bombing out')
            for iSD in range(len(CSF_bra[0])):
                print(CSF_bra[2][iSD],CSF_bra[0][iSD])
            sys.exit()

def make_Uvec_full(list_list_ia,list_list_theta,l_use_decomp_genmat,list_list_genmat,list_UCSF_subspace_start_end,list_list_pairex_CSF_vec,list_list_pair_ex_space,debug=False,
                   build_full_space_matrices: bool = False):
    """
    Given the ia pairs, their therta, and the genmats in input, produce the Uvec for the reference CSF
    in the full space with all ex space.

    Returns (Umat_total, Vmat_total, list_list_refCSF, list_list_Uext_CSF). The two full-space matrices, each
    (sum of the pair-excitation spaces) x (states), are built only with build_full_space_matrices (the legacy
    prepare_UCSF script); otherwise both are None, so memory stays linear in the number of states.
    """

    if debug: print('\nIn make_Uvec_full')
    n_ref = len(list_list_ia)
    ndim_full = list_UCSF_subspace_start_end[-1][-1]
    assert len(list_list_theta) == n_ref
    assert len(list_list_genmat) == n_ref
    assert len(list_UCSF_subspace_start_end) == n_ref
    assert len(list_list_pairex_CSF_vec) == n_ref

    list_list_Uvec_full = []
    list_list_vec_full = []
    list_list_refCSF = []
    list_list_Uext_mp2_CSF = []
    n_Uvec_total = 0
    for iref in range(n_ref):
        list_refCSF = []
        list_Uext_mp2_CSF = []
        [istart,iend] = list_UCSF_subspace_start_end[iref]
        ref_CSF_vec = list_list_pairex_CSF_vec[iref][0]
        assert len(ref_CSF_vec) == iend - istart
        list_theta = list_list_theta[iref]
        list_pairex_CSF_vec = list_list_pairex_CSF_vec[iref]
        list_Uvec_full = []
        if len(list_theta) == 0:
            for CSFvec in list_pairex_CSF_vec:
                refCSF = LC_CSFs(list_list_pair_ex_space[iref],CSFvec)
                list_refCSF.append(refCSF)
                list_Uext_mp2_CSF.append(refCSF)
                if build_full_space_matrices:
                    Uvec_full = np.zeros(ndim_full)
                    Uvec_full[istart:iend] = CSFvec
                    list_Uvec_full.append(Uvec_full)
                n_Uvec_total += 1

            list_list_Uvec_full.append(list_Uvec_full)
            list_list_vec_full.append(list_Uvec_full)
            list_list_refCSF.append(list_refCSF)
            list_list_Uext_mp2_CSF.append(list_Uext_mp2_CSF)
            continue

        list_genmat = list_list_genmat[iref]
        assert len(list_theta) == len(list_genmat)

        if l_use_decomp_genmat:
            Umat = make_Umat_decomp_genmat(list_genmat,list_theta)
        else:
            inivec = list_pairex_CSF_vec[0]
            Umat, _ = make_and_apply_U_matrix(list_genmat,list_theta,True,inivec,False)

        list_vec_full = []
        for vec in list_pairex_CSF_vec:
            ind_nonzero = np.where(vec != 0.0)[0]
            vec_short = vec[ind_nonzero]
            list_CSF_short = []
            for ind in ind_nonzero:
                list_CSF_short.append(list_list_pair_ex_space[iref][ind])
            refCSF = LC_CSFs(list_CSF_short,vec_short)
            list_refCSF.append(refCSF)
            Uvec = Umat@vec
            Uext_CSF = LC_CSFs(list_list_pair_ex_space[iref],Uvec)
            list_Uext_mp2_CSF.append(Uext_CSF)
            if build_full_space_matrices:
                vec_full = np.zeros(ndim_full)
                vec_full[istart:iend] = vec
                Uvec_full = np.zeros(ndim_full)
                Uvec_full[istart:iend] = Uvec
                list_Uvec_full.append(Uvec_full)
                list_vec_full.append(vec_full)
            n_Uvec_total += 1

        list_list_Uvec_full.append(list_Uvec_full)
        list_list_vec_full.append(list_vec_full)
        list_list_refCSF.append(list_refCSF)
        list_list_Uext_mp2_CSF.append(list_Uext_mp2_CSF)

    if not build_full_space_matrices:
        return None, None, list_list_refCSF, list_list_Uext_mp2_CSF

    Umat_total = np.zeros([ndim_full,n_Uvec_total])
    Vmat_total = np.zeros([ndim_full,n_Uvec_total])

    icol = -1
    for list_Uvec_full in list_list_Uvec_full:
        for Uvec_full in list_Uvec_full:
            icol += 1
            Umat_total[:,icol] = Uvec_full

    icol = -1
    for list_vec_full in list_list_vec_full:
        for vec_full in list_vec_full:
            icol += 1
            Vmat_total[:,icol] = vec_full

    return Umat_total, Vmat_total, list_list_refCSF, list_list_Uext_mp2_CSF

def grad_project_psi_into_U_space(x,list_genmat,list_inivec,psi_target,nparal=1,l_use_decomp_genmat=False):

    l_paral = False
    if nparal > 1: l_paral = True

    list_grad_comp = []
    if l_paral:
       #print(f'Parallel calculation of gradient using {nparal} processes')
        list_grad_comp = Parallel(n_jobs=nparal)(delayed(grad_comp_prj_psi_to_U_space)(ii,x,list_genmat,list_inivec,psi_target,l_use_decomp_genmat) for ii in range(len(x)+1))
    else:
        for icomp in range(len(x)+1):
            grad_comp = grad_comp_prj_psi_to_U_space(icomp,x,list_genmat,list_inivec,psi_target,l_use_decomp_genmat)
            list_grad_comp.append(grad_comp)

    funval = list_grad_comp[0]
    grad = np.array(list_grad_comp[1:])

    return funval,grad

def grad_comp_prj_psi_to_U_space(icomp,x,list_genmat,list_inivec,psi_target,l_use_decomp_genmat=False):

    eps = 1.0e-4
    if icomp == 0:
        prjtion = func_project_psi_into_U_space(x,list_genmat,list_inivec,psi_target,l_use_decomp_genmat)
        return prjtion
    else:
        x_disp = x.copy()
        x_disp[icomp-1] = x[icomp-1] + eps
        prj_plus  = func_project_psi_into_U_space(x_disp,list_genmat,list_inivec,psi_target,l_use_decomp_genmat)
        x_disp[icomp-1] = x[icomp-1] - eps
        prj_minus = func_project_psi_into_U_space(x_disp,list_genmat,list_inivec,psi_target,l_use_decomp_genmat)
        grad_comp = (prj_plus - prj_minus) / (2.0*eps)
        return grad_comp


def func_project_psi_into_U_space(x,list_genmat,list_inivec,psi_target,l_use_decomp_genmat=False):
    """
    Projection of psi_target onto a set of {U|vec>} states as function of the theta angles
    in U
    """

    inivec = list_inivec[0]
    if l_use_decomp_genmat:
         Umat = make_Umat_decomp_genmat(list_genmat,x)
         Uvec = Umat@inivec
    else:
        Umat, Uvec = make_and_apply_U_matrix(list_genmat,x,True,inivec,False)
   #for inivec in list_inivec:

    assert np.isclose(np.linalg.norm(Uvec),1.0)
    proj_val = (np.dot(Uvec,psi_target))**2.0
    for inivec in list_inivec[1:]:
        Uvec = Umat@inivec
        proj_val += (np.dot(Uvec,psi_target))**2.0

    proj_val *= -1.0 #To convert maximization to minimization
    if abs(proj_val) > 1.0 + 1.0e-8: #Give it some small room
        print(f'proj_val {proj_val} has magnitude > 1. Bombing out!')
        sys.exit()

    return proj_val
        

def opt_U_overlap_one_UCSF(list_genmat,list_theta,target_vec,conv,inivec,nparal=1,l_use_decomp_genmat=False,ldisp=False,debug=False):
    """
    Opt U for one CSF to maximize overlap with a target vector
    When l_use_decomp_genmat = True, list_genmat contains decomposed genmat that give analytical Umat
    """

   #ndim = list_genmat[0].shape[0]
   #assert ndim == len(target_vec)
    ndim = len(target_vec)
   #print(f'length of list_genmat: {len(list_genmat)}')
   #print(f'length of list_theta: {len(list_theta)}')
   #print(list_theta)
    assert len(list_genmat) == len(list_theta)

   #normalize the target_vec
    target_norm = np.linalg.norm(target_vec)
    norm_target = target_vec / target_norm
    print(f'target norm: {target_norm}')
    print(f'norm_target: {norm_target}')
   #inivec provded in input
   #inivec = np.zeros(ndim)
   #inivec[0] = 1.0

    def cost(x):
        return eval_ref_UCSF_ovlp(x, list_genmat,norm_target,inivec,l_use_decomp_genmat)

    options = {
        'maxiter' : 10000,
        'disp'    : ldisp
    }

    x0 = np.array(copy.deepcopy(list_theta))
    if np.isclose(np.sum(x0*x0),0.0):
        x0 =  np.random.uniform(low=-0.5, high=-0.5, size = (len(list_theta),))
    tic = time.perf_counter()
    ovlp_initial = cost(x0)
    toc = time.perf_counter()
    if debug: 
        print(f'Time to evaluate function: {toc-tic}')
        print(f'\ncost(x0) = {ovlp_initial}')


   #sol = minimize(cost, x0, method='BFGS',options=options)
    arguments = (list_genmat,norm_target,inivec,nparal,l_use_decomp_genmat)
    sol = minimize(grad_ref_UCSF_ovlp, x0, args=arguments, method='BFGS',options=options,jac=True)

    if l_use_decomp_genmat:
        Umat_opt = make_Umat_decomp_genmat(list_genmat,sol.x)
        Uvec_opt = Umat_opt@inivec
    else:
        Umat_opt, Uvec_opt = make_and_apply_U_matrix(list_genmat,sol.x,True,inivec)
    theta_opt = sol.x
    fun_opt = sol.fun
    fun_opt_1st = fun_opt
    theta_opt_1st = theta_opt
    Umat_opt_1st = Umat_opt
    Uvec_opt_1st = Uvec_opt
    print(f'Uvec_opt_1st: {Uvec_opt_1st}')
    print(f'theta_opt after 1st round fitting: {theta_opt}')
   #print(f'\nOverlap between opt Uvec and normalized target vec: {np.dot(Uvec_opt,norm_target)}')

    small = conv

    nround = 1
    max_nround = 10
    while target_norm*(1.0+fun_opt) > small and nround <= max_nround:
        nround += 1
       #if nround > max_nround:
       #    print(f'No convergence up to {max_nround} trains. Bombing out!')
       #    sys.exit()
        print(f'\nDo another round of U opt with simultaneous {nround} trains of U')
        x0 = np.random.uniform(low=-0.5, high=-0.5, size = (nround*len(list_theta),))
       #Randomization of the initial parameters is the key for the success of using two trains.
       #The following all zero initialization for two trains won't work. It gives the same result as one train.
       #This is because the two initial trains with all zero amplitudes commute. The gradients of the two sets
       #of parameters are identical.
       #x0 = np.array([0.0] * 2*len(list_theta)) #This won't work. Randomization of the initial parameters is the key.
        list_genmat_xn = list_genmat*nround
        def cost_Uxn(x):
            return eval_ref_UCSF_ovlp(x, list_genmat_xn,norm_target,inivec,l_use_decomp_genmat)
        tic = time.perf_counter()
        print(f'test_fun {nround} round: {cost_Uxn(x0)}')
        toc = time.perf_counter()
        print(f'Time to evaluate function: {toc - tic}')
       #sol_Uxn = minimize(cost_Uxn,x0,method='BFGS',options=options)
        arguments = (list_genmat_xn,norm_target,inivec,nparal,l_use_decomp_genmat)
        sol_Uxn = minimize(grad_ref_UCSF_ovlp,x0,args=arguments, method='BFGS',options=options,jac=True)
        print(f'Improvement with {nround} trains: {sol_Uxn.fun - fun_opt}')
        if l_use_decomp_genmat:
            Umat_opt = make_Umat_decomp_genmat(list_genmat_xn,sol_Uxn.x)
            Uvec_opt = Umat_opt@inivec
        else:
            Umat_opt, Uvec_opt = make_and_apply_U_matrix(list_genmat_xn,sol_Uxn.x,True,inivec)
        theta_opt = sol_Uxn.x
        print(f'theta_opt: {theta_opt}')
        Uvec_opt_print = Uvec_opt
        if np.dot(Uvec_opt,norm_target) < 0.0: Uvec_opt_print = - Uvec_opt
        print(f'Uvec_opt_print: {Uvec_opt_print}')
        print(f'Uvec_opt dot norm_target: {np.dot(Uvec_opt_print,norm_target)}')
        res_vec = norm_target - Uvec_opt_print
        print(f'residual vector: {res_vec}')
        print(f'Normalized res. vec: {res_vec / np.linalg.norm(res_vec)}')
        fun_opt = sol_Uxn.fun

    if nround > max_nround:
        print(f'Moving on although the U fitting does not converge.')
    else:
        print(f'Iterations on adding U trains converged: with {1.0+fun_opt} vs. threshold {small}')

    if abs(fun_opt - fun_opt_1st) < small:
        theta_opt = theta_opt_1st
        fun_opt = fun_opt_1st
        Umat_opt = Umat_opt_1st
        Uvec_opt = Uvec_opt_1st
        

    return theta_opt, fun_opt, Umat_opt, Uvec_opt
    

def grad_comp_ref_UCSF_ovlp(icomp,x,list_genmat,refvec,inivec,l_use_decomp_genmat,eps=1.0e-4):
    """
    Numerical gradient of the eval_ref_UCSF_ovlp function. Component 0 gives the function value.
    Components 1 to len(x) gives the gradient components.
    """

    if icomp == 0:
        grad_comp = eval_ref_UCSF_ovlp(x,list_genmat,refvec,inivec,l_use_decomp_genmat)
    else:
        x_disp = x.copy()
        x_disp[icomp-1] = x[icomp-1] + eps
        func_plus = eval_ref_UCSF_ovlp(x_disp,list_genmat,refvec,inivec,l_use_decomp_genmat)
        x_disp[icomp-1] = x[icomp-1] - eps
        func_minus = eval_ref_UCSF_ovlp(x_disp,list_genmat,refvec,inivec,l_use_decomp_genmat)
        grad_comp = (func_plus - func_minus) / (2.0 * eps)

    return grad_comp
    
def grad_ref_UCSF_ovlp(x,list_genmat,refvec,inivec,nparal,l_use_decomp_genmat):
    
    l_paral = False
    if nparal != 1: l_paral = True
    list_grad_comp = []
    if l_paral:
       #from joblib import Parallel, delayed
        list_grad_comp = Parallel(n_jobs=nparal)(delayed(grad_comp_ref_UCSF_ovlp)(ii,x,list_genmat,refvec,inivec,l_use_decomp_genmat) for ii in range(len(x)+1))
    else:
        for icomp in range(len(x)+1):
            grad_comp = grad_comp_ref_UCSF_ovlp(icomp,x,list_genmat,refvec,inivec,l_use_decomp_genmat)
            list_grad_comp.append(grad_comp)

    funval = list_grad_comp[0]
    grad = np.array(list_grad_comp[1:])

    return funval,grad

def eval_ref_UCSF_ovlp(x,list_genmat,refvec,inivec,l_use_decomp_genmat=False):
    """
    Evaluate <ref|U|ini> as a function of the rotational angles in U
    When l_use_decomp_genmat = True, list_genmat contains decomposed genmat that gives analytical Umat
    """

    if l_use_decomp_genmat:
        Umat = make_Umat_decomp_genmat(list_genmat,x)
    else:
        Umat, Uvec = make_and_apply_U_matrix(list_genmat,x)

    func = refvec.transpose()@Umat@inivec

    func = -abs(func) #The overlap is always taken to be negative so that minimization of func gives maximization of overlap

    return func

def opt_U_for_GS_of_Hmat(list_list_ex_space,list_list_genmat,list_group_mp2_ampld,Enuc,obt,tbt,list_n_mp2_ampld_opt,debug=False):
    """
    Optimize U parameters to get lowest ground state energy
    """

    if debug: print('\nIn opt_U_for_GS_of_Hmat')

    nUCSF = len(list_list_ex_space)
    list_start_end = []
    if debug: print(f'# of states {nUCSF}')
    istart = 0
    x0 = []
    x_frozen = []
   #ndim_x = nUCSF*n_mp2_ampld_opt
   #ndim_x = nUCSF*len(list_group_mp2_ampld[0][0:n_mp2_ampld_opt])
   #print(f'\nlist_list_ex_space:')
   #print(list_list_ex_space)
    for iUCSF in range(nUCSF):
        ndim = len(list_list_ex_space[iUCSF])
        if debug: print(f'# of states in UCSF {iUCSF}: {ndim}')
        list_start_end.append([istart,istart+ndim])
        istart += ndim
       #print(list_group_mp2_ampld[iUCSF],n_mp2_ampld_opt)
        x0 += list_group_mp2_ampld[iUCSF][0:list_n_mp2_ampld_opt[iUCSF]]
        x_frozen += list_group_mp2_ampld[iUCSF][list_n_mp2_ampld_opt[iUCSF]:]

    if debug:
        print(f'\nlist_n_mp2_ampld_opt: {list_n_mp2_ampld_opt}')
        print(f'\nx0: {x0}')
    if debug: print(f'list_start_end: {list_start_end}')
    assert len(x_frozen) == 0 #The present setting disable freezing amplitudes.
    x0 = np.array(x0)
   #assert len(x0) == ndim_x
   #if debug: print(f'Total # of U parameters to optimize: {ndim_x}')

    ndim_all_ex = istart
    if debug: print(f'Dimension of the super Hamiltonian matrix: {ndim_all_ex}')
    if debug: print(f'\nMaking Hamiltonian super matrix for dimension {ndim_all_ex}')
    Hmat_all_ex = np.zeros([ndim_all_ex,ndim_all_ex])
   #Construct the hamiltonian matrix of the primitive basis states in list_list_ex_space
   #print(list_list_ex_space)
    for iUCSF in range(nUCSF):
        istart = list_start_end[iUCSF][0]
        for jUCSF in range(iUCSF,nUCSF):
            jstart = list_start_end[jUCSF][0]
            for ii, bas_i in enumerate(list_list_ex_space[iUCSF]):
                onlist_i = bas_i[0]
                coefs_i  = bas_i[2]
                i_ex_bas = istart + ii
               #if i_ex_bas % 10 == 0 and debug: print(f'i_ex_bas = {i_ex_bas}')
                for jj, bas_j in enumerate(list_list_ex_space[jUCSF]):
                    onlist_j = bas_j[0]
                    coefs_j  = bas_j[2]
                    j_ex_bas = jstart + jj
                    if j_ex_bas < i_ex_bas: continue
                    Helm = Helm_between_LCSDs(Enuc,obt,tbt,onlist_i,coefs_i,onlist_j,coefs_j)
                    Hmat_all_ex[i_ex_bas,j_ex_bas] = Helm
                    Hmat_all_ex[j_ex_bas,i_ex_bas] = Helm

   #EGS_func_of_U(list_list_ex_space,list_list_genmat,x0,Hmat_all_ex,list_start_end,False)
    def cost(x):
        return EGS_func_of_U(list_list_ex_space,list_list_genmat,x,x_frozen,Hmat_all_ex,list_start_end,list_n_mp2_ampld_opt,False)
    def cost_true(x):
        return EGS_func_of_U(list_list_ex_space,list_list_genmat,x,x_frozen,Hmat_all_ex,list_start_end,list_n_mp2_ampld_opt,True)
    E_GS_before_opt = cost(x0)
    if debug: print(f'E_GS before optimization: {E_GS_before_opt}')

    options = { 
        'maxiter' : 10000,
        'disp'    : False
    }               
                    
    sol = minimize(cost, x0, method='BFGS',options=options)

    nx_each_chunk = len(list_group_mp2_ampld[0])
    if debug: print(f'Optimized E_GS: {sol.fun}')

    list_Ustate_opt = []
    list_mp2_ampld_opt = []
    istart = 0
    for iUCSF in range(nUCSF):
        list_genmat = list_list_genmat[iUCSF]
        iend = istart + list_n_mp2_ampld_opt[iUCSF]
        theta_for_iUCSF = sol.x[istart:iend]
        Umat, Uvec = make_and_apply_U_matrix(list_genmat,theta_for_iUCSF)
        Ustate_opt = make_UCSF_state(list_list_ex_space[iUCSF],Uvec)
        list_Ustate_opt.append(Ustate_opt)
        list_mp2_ampld_opt.append(theta_for_iUCSF.tolist())
        istart = iend

    improve = sol.fun - E_GS_before_opt

    return list_Ustate_opt, list_mp2_ampld_opt, improve, sol.fun

def EGS_func_of_U(list_list_ex_space,list_list_genmat,x,x_frozen,Hmat_all_ex,list_start_end,list_n_mp2_ampld_opt,debug=False):

    if debug: print('\nIn EGS_func_of_U')
    nUCSF = len(list_list_ex_space)
    ndim_all_ex = Hmat_all_ex.shape[0]
   #nx_each_chunk = len(x) // nUCSF
   #nx_fronzen_each_chunk = len(x_frozen) // nUCSF
    O_rowEX_colUCSF = np.zeros([ndim_all_ex,nUCSF])
   #if debug: print(nx_each_chunk)
    istart = 0
    for iUCSF in range(nUCSF):
        list_genmat = list_list_genmat[iUCSF]
        iend = istart + list_n_mp2_ampld_opt[iUCSF]
       #x_all = x[iUCSF*nx_each_chunk:(iUCSF+1)*nx_each_chunk].tolist() \
       #      + x_frozen[iUCSF*nx_fronzen_each_chunk:(iUCSF+1)*nx_fronzen_each_chunk]
        x_all = x[istart:iend]
        if debug: print(f'UCSF {iUCSF}, x_all: {x_all}')
       #Umat, Uvec = make_and_apply_U_matrix(list_genmat,x[iUCSF*nx_each_chunk:(iUCSF+1)*nx_each_chunk])
       #if debug and iUCSF == 1:
       #    print(f'genmats of iUCSF = 1 in EGS_func_of_U')
       #    for ii, item in enumerate(list_genmat):
       #        print(f'genmat {ii}')
       #        print(item)
        Umat, Uvec = make_and_apply_U_matrix(list_genmat,x_all)
       #if debug:
       #    print(f'Uvec for UCSF{iUCSF}: {Uvec}')
       #    if iUCSF == 1:
       #        print(f'Umat of iUCSF 1:')
       #        print_matrix(Umat)
        [chunk_start, chunk_end] = list_start_end[iUCSF]
        O_rowEX_colUCSF[chunk_start:chunk_end,iUCSF] = Uvec
        istart = iend

    Hmat_UCSF = O_rowEX_colUCSF.transpose()@Hmat_all_ex@O_rowEX_colUCSF
    if debug:
        print(f'\nHmat_UCSF in EGS_func_of_U')
        print_matrix(Hmat_UCSF)
    E_GS, psi_GS = get_ground_state(Hmat_UCSF)
    if debug: print(f'E_GS of Hmat_UCSF: {E_GS}')


    return E_GS

def EGS_func_of_U_multiset(list_list_ex_space,list_list_genmat,x,x_frozen,list_n_U,Hmat_all_ex,list_start_end,debug=False):

    if debug: print('\nIn EGS_func_of_U')
    nUCSF = len(list_list_ex_space)
    ndim_all_ex = Hmat_all_ex.shape[0]
    n_chunk = np.sum(np.array(list_n_U))
    nx_each_chunk = len(x) // n_chunk
    nx_fronzen_each_chunk = len(x_frozen) // n_chunk
   #print(n_chunk,nx_each_chunk,nx_fronzen_each_chunk)
    O_rowEX_colUCSF = np.zeros([ndim_all_ex,nUCSF])
    if debug: print(nx_each_chunk)
    ichunk = -1
    for iUCSF in range(nUCSF):
        list_genmat = list_list_genmat[iUCSF]
        for iset in range(list_n_U[iUCSF]):
            ichunk += 1
            x_all = x[ichunk*nx_each_chunk:(ichunk+1)*nx_each_chunk].tolist() \
              + x_frozen[ichunk*nx_fronzen_each_chunk:(ichunk+1)*nx_fronzen_each_chunk]
       #Umat, Uvec = make_and_apply_U_matrix(list_genmat,x[iUCSF*nx_each_chunk:(iUCSF+1)*nx_each_chunk])
            if iset == 0: 
                Umat, Uvec = make_and_apply_U_matrix(list_genmat,x_all)
            else:
                Umat, Uvec = make_and_apply_U_matrix(list_genmat,x_all,True,Uvec)

        [chunk_start, chunk_end] = list_start_end[iUCSF]
        O_rowEX_colUCSF[chunk_start:chunk_end,iUCSF] = Uvec

    Hmat_UCSF = O_rowEX_colUCSF.transpose()@Hmat_all_ex@O_rowEX_colUCSF
    E_GS, psi_GS = get_ground_state(Hmat_UCSF)
    if debug: print(f'E_GS of Hmat_UCSF: {E_GS}')


    return E_GS

def grad_EGS_of_orbrot(x_orbrot,list_orb_rot,list_list_rdm1,list_list_rdm2,psi_coefs,Enuc,nelec,obt_spatial,tbt_spatial,nparal=1):

    n_param = len(x_orbrot)
    list_grad_comp = []
    l_paral = False
    if nparal > 1: l_paral = True
    if l_paral:
        list_grad_comp = Parallel(n_jobs=nparal)(delayed(grad_comp_EGS_of_orbrot)(ii,x_orbrot,list_orb_rot,list_list_rdm1,list_list_rdm2,psi_coefs,Enuc,nelec,obt_spatial,tbt_spatial) for ii in range(n_param+1))
    else:
        for icomp in range(n_param+1): #icomp = 0 returns the function value, icomp = 1 to n_param returns the gradient components
            component = grad_comp_EGS_of_orbrot(icomp,x_orbrot,list_orb_rot,list_list_rdm1,list_list_rdm2,psi_coefs,Enuc,nelec,obt_spatial,tbt_spatial)
            list_grad_comp.append(component)

    funval = list_grad_comp[0]
    fungrd = np.array(list_grad_comp[1:])

    return funval, fungrd

def grad_comp_EGS_of_orbrot(icomp,x_orbrot,list_orb_rot,list_list_rdm1,list_list_rdm2,psi_coefs,Enuc,nelec,obt_spatial,tbt_spatial,eps=1.0e-4):

    if icomp == 0:
        EGS = EGS_func_of_orbrot_with_CI_coefs(x_orbrot,list_orb_rot,list_list_rdm1,list_list_rdm2,psi_coefs,Enuc,nelec,obt_spatial,tbt_spatial)
        return EGS
    else:
        x_disp = x_orbrot.copy()
        x_disp[icomp-1] = x_orbrot[icomp-1]+eps
        EGS_plus = EGS_func_of_orbrot_with_CI_coefs(x_disp,list_orb_rot,list_list_rdm1,list_list_rdm2,psi_coefs,Enuc,nelec,obt_spatial,tbt_spatial)
        x_disp[icomp-1] = x_orbrot[icomp-1]-eps
        EGS_minus = EGS_func_of_orbrot_with_CI_coefs(x_disp,list_orb_rot,list_list_rdm1,list_list_rdm2,psi_coefs,Enuc,nelec,obt_spatial,tbt_spatial)
        grad_comp = (EGS_plus - EGS_minus) / (2.0 * eps)
        return grad_comp

def EGS_func_of_orbrot_with_CI_coefs(x_orbrot,list_orb_rot,list_list_rdm1,list_list_rdm2,psi_coefs,Enuc,nelec,obt_spatial,tbt_spatial,list_CSF=[]):
    """
    Given 1rdm, 2rdm, and CSF coefficients, return the energy of a state as function of orbital rotational angles
    """

    obt_trans_spin, tbt_trans_spin = orthogonal_transform_obt_tbt(x_orbrot,list_orb_rot,obt_spatial,tbt_spatial)

    nCSF = len(psi_coefs)
    E_state = 0.0
    ilist_rdm = -1
    for iCSF in range(nCSF):
        for jCSF in range(iCSF,nCSF):
            ilist_rdm += 1
            list_rdm1 = list_list_rdm1[ilist_rdm]
            list_rdm2 = list_list_rdm2[ilist_rdm]
            Helm = elm_from_list_rdm(list_rdm1,list_rdm2,Enuc/nelec,obt_trans_spin,tbt_trans_spin)
            E_state += Helm*psi_coefs[iCSF]*psi_coefs[jCSF]
            if iCSF != jCSF: E_state += Helm*psi_coefs[iCSF]*psi_coefs[jCSF]


    return E_state

def EGS_func_of_orbrot(list_list_rdm1,list_list_rdm2,ndim_all_ex,x_orbrot,list_orb_rot,Enuc,nelec,obt_phys_spatial,tbt_phys_spatial,O_rowEX_colUCSF,list_start_end,list_list_ex_space):

    obt_trans_spin, tbt_trans_spin = orthogonal_transform_obt_tbt(x_orbrot,list_orb_rot,obt_phys_spatial,tbt_phys_spatial)


    Hmat_all_ex=np.zeros([ndim_all_ex,ndim_all_ex])
    ilist_rdm = -1
   #for i_ex_bas in range(ndim_all_ex):
   #        for j_ex_bas in range(i_ex_bas,ndim_all_ex):
   #            ilist_rdm += 1
   #            list_rdm1 = list_list_rdm1[ilist_rdm]
   #            list_rdm2 = list_list_rdm2[ilist_rdm]
   #            Helm_from_rdm = elm_from_list_rdm(list_rdm1,list_rdm2,Enuc/nelec,obt_trans_spin,tbt_trans_spin)
   #            Hmat_all_ex[i_ex_bas,j_ex_bas] = Helm_from_rdm
   #            Hmat_all_ex[j_ex_bas,i_ex_bas] = Helm_from_rdm

    nUCSF = O_rowEX_colUCSF.shape[1]
    for iUCSF in range(nUCSF):
        istart = list_start_end[iUCSF][0]
        for jUCSF in range(iUCSF,nUCSF):
            jstart = list_start_end[jUCSF][0]
            for ii, bas_i in enumerate(list_list_ex_space[iUCSF]):
                i_ex_bas = istart + ii
                for jj, bas_j in enumerate(list_list_ex_space[jUCSF]):
                    j_ex_bas = jstart + jj
                    if j_ex_bas < i_ex_bas: continue
                    ilist_rdm += 1
                    list_rdm1 = list_list_rdm1[ilist_rdm]
                    list_rdm2 = list_list_rdm2[ilist_rdm]
                    Helm_from_rdm = elm_from_list_rdm(list_rdm1,list_rdm2,Enuc/nelec,obt_trans_spin,tbt_trans_spin)
                    Hmat_all_ex[i_ex_bas,j_ex_bas] = Helm_from_rdm
                    Hmat_all_ex[j_ex_bas,i_ex_bas] = Helm_from_rdm
               

    Hmat_UCSF = O_rowEX_colUCSF.transpose()@Hmat_all_ex@O_rowEX_colUCSF
   #print(f'Hmat_UCSF in EGS_func_of_orbrot')
   #print_matrix(Hmat_UCSF)
    E_GS, psi_GS = get_ground_state(Hmat_UCSF)

   #print(f'E_GS in EGS_func_of_orbrot: {E_GS}')
    return E_GS

def orthogonal_transform_obt_tbt(x_orbrot,list_orb_rot,obt_spatial,tbt_phys_spatial):
    """
    Given the orbital rotational angles and orbital pairs, transform the obt and tbt of spatial orbitals
    """

    assert len(x_orbrot) == len(list_orb_rot)

    n_spatialmo = obt_spatial.shape[0]
    kappa_mat = np.zeros([n_spatialmo,n_spatialmo])

    for ix, pair in enumerate(list_orb_rot):
        [iorb,jorb] = pair
        kappa_mat[iorb,jorb] = x_orbrot[ix]
        kappa_mat[jorb,iorb] = -x_orbrot[ix]


    Omat = scipy.linalg.expm(kappa_mat)
   #print('\nkappa_mat')
   #print_matrix(kappa_mat)
   #print('\nOmat:')
   #print_matrix(Omat)

    obt_phys_spatial_trans = np.einsum('pq,pa,qb->ab',obt_spatial,Omat,Omat,optimize=True)
    tbt_phys_spatial_trans = np.einsum('pqrs,pa,qb,rc,sd->abcd',tbt_phys_spatial,Omat,Omat,Omat,Omat,optimize=True)

    obt_phys_spin_trans = obt_phys_spatial_to_spin(obt_phys_spatial_trans)
    tbt_phys_spin_trans = tbt_phys_spatial_to_spin(tbt_phys_spatial_trans)

    return obt_phys_spin_trans, tbt_phys_spin_trans

def construct_Hmat_CSFs(list_CSF,Enuc,obt,tbt,lrdm=False):
    list_list_rdm1 = []
    list_list_rdm2 = []
    ndim_CSF = len(list_CSF)
    Hmat_CSF = np.zeros([ndim_CSF,ndim_CSF])
    for iCSF in range(ndim_CSF):
        CSFi = list_CSF[iCSF]
        for jCSF in range(iCSF,ndim_CSF):
            CSFj = list_CSF[jCSF]
            if lrdm:
                Helm, list_rdm1, list_rdm2 = Helm_between_CSFs(Enuc,obt,tbt,CSFi,CSFj,lrdm)
                list_list_rdm1.append(list_rdm1)
                list_list_rdm2.append(list_rdm2)
            else:
                Helm = Helm_between_CSFs(Enuc,obt,tbt,CSFi,CSFj)
            Selm = overlap_CSFs(CSFi,CSFj)
            l_orthonormal = False
            if iCSF == jCSF and np.isclose(Selm,1.0): l_orthonormal = True
            if iCSF != jCSF and np.isclose(Selm,0.0): l_orthonormal = True
            if not l_orthonormal:
                print(f'Non-orthonormal CSFs {iCSF,jCSF,Selm}. Bombing out!')
                print('CSFi')
                print(CSFi)
                print('CSFj')
                print(CSFj)
                sys.exit()
            Hmat_CSF[iCSF,jCSF] = Helm
            Hmat_CSF[jCSF,iCSF] = Helm

    if lrdm:
        return Hmat_CSF, list_list_rdm1, list_list_rdm2
    else:
        return Hmat_CSF
    
def construct_Hmat_CSFs_paral_triu(list_CSF, Enuc, obt, tbt, nparal=1, lrdm=False):
    """Build the symmetric CSF Hamiltonian, parallel over the upper triangle.

    Fixed version: large read-only data (list_CSF/obt/tbt) is handed to each
    worker ONCE via an initializer, and the ~n^2/2 elements are dispatched in
    `nparal` coarse chunks instead of one task per element. This removes the
    QueueFeederThread serialization bottleneck that hung sen>=8."""

    ndim_CSF = len(list_CSF)
    Hmat_CSF = np.zeros([ndim_CSF, ndim_CSF])

    i_upper = np.triu_indices(ndim_CSF)
    i_upper_list = [[int(i_upper[0][k]), int(i_upper[1][k])]
                    for k in range(len(i_upper[0]))]

    if nparal <= 1:
        results = _hmat_chunk_serial(i_upper_list, list_CSF, Enuc, obt, tbt, lrdm)
    else:
        n_tasks = len(i_upper_list)
        chunk_size = (n_tasks + nparal - 1) // nparal      # ceil division
        chunks = [i_upper_list[c:c + chunk_size]
                  for c in range(0, n_tasks, chunk_size)]
        print(f'  construct_Hmat: {n_tasks} elements in {len(chunks)} chunks '
              f'across {nparal} workers')

        # initializer/initargs run ONCE per worker. With the default loky
        # backend the big args are pickled once at pool spin-up, not per task.
        chunk_results = Parallel(
            n_jobs=nparal, backend='loky',
            initializer=_hmat_worker_init,
            initargs=(list_CSF, Enuc, obt, tbt, lrdm),
        )(delayed(_hmat_chunk)(chunk) for chunk in chunks)

        results = [r for chunk in chunk_results for r in chunk]

    if lrdm:
        list_list_rdm1, list_list_rdm2 = [], []
        for k, (i, j) in enumerate(i_upper_list):
            Hmat_CSF[i, j] = results[k][0]
            list_list_rdm1.append(results[k][1])
            list_list_rdm2.append(results[k][2])
    else:
        for k, (i, j) in enumerate(i_upper_list):
            Hmat_CSF[i, j] = results[k]

    i_lower = np.tril_indices(ndim_CSF, -1)
    Hmat_CSF[i_lower] = Hmat_CSF.T[i_lower]

    if lrdm:
        return Hmat_CSF, list_list_rdm1, list_list_rdm2
    else:
        return Hmat_CSF


def _hmat_chunk_serial(i_upper_list, list_CSF, Enuc, obt, tbt, lrdm):
    """Serial computation of all upper-triangle elements (no workers)."""
    out = []
    for (i, j) in i_upper_list:
        CSFbra, CSFket = list_CSF[i], list_CSF[j]
        if lrdm:
            Helm, r1, r2 = Helm_between_CSFs(Enuc, obt, tbt, CSFbra, CSFket, lrdm)
            out.append([Helm, r1, r2])
        else:
            out.append(Helm_between_CSFs(Enuc, obt, tbt, CSFbra, CSFket))
    return out


def Helm_for_one_CSFbra(iCSFbra,list_CSF,Enuc,obt,tbt,lrdm=False):

    CSFi = list_CSF[iCSFbra]
    ndim = len(list_CSF)
    vec_Helm_one_bra = np.zeros([ndim])
    list_list_rdm1 = []
    list_list_rdm2 = []
    for jCSFket in range(iCSFbra,ndim):
        CSFj = list_CSF[jCSFket]
        if lrdm:
            Helm, list_rdm1, list_rdm2 = Helm_between_CSFs(Enuc,obt,tbt,CSFi,CSFj,lrdm)
            vec_Helm_one_bra[jCSFket] = Helm
            list_list_rdm1.append(list_rdm1)
            list_list_rdm2.append(list_rdm2)
        else:
            Helm = Helm_between_CSFs(Enuc,obt,tbt,CSFi,CSFj)
            vec_Helm_one_bra[jCSFket] = Helm


    if lrdm:
        return [vec_Helm_one_bra,list_list_rdm1,list_list_rdm2]
    else:
        return vec_Helm_one_bra
    

def remove_zero_rdm_elements(list_rdm,small=1.0e-8):
    """
    For read-in list of reduced density matrix elements, only return the nonzero ones
    """

    ndim = len(list_rdm)
    list_l_remove = [False] * ndim
    for ii, item in enumerate(list_rdm):
        if abs(item[-1]) < small: list_l_remove[ii] = True

    for ii in range(ndim-1,-1,-1):
        if list_l_remove[ii]: del list_rdm[ii]

def construct_list_genmat_from_occ(list_ex_space,list_ia_pairs,debug=False):
    """
    Construct list of generating matrices of Tiiaa^00 based on occupancies.
    Assuming that all CSFs in list_ex_space only differ in dmo
    """

    ndim = len(list_ex_space)
    list_set_dmo = []
    for CSF in list_ex_space:
        list_dmo = dmo_in_SD(CSF[0][0])
        set_dmo = set(list_dmo)
        list_set_dmo.append(set_dmo)

    list_ia_accumul = []
    list_ia_associated_CSFs = []
    for iCSF in range(ndim):
        set_dmo_i = list_set_dmo[iCSF]
        for jCSF in range(iCSF+1,ndim):
            set_dmo_j = list_set_dmo[jCSF]
            set_dmo_diff = set_dmo_i^set_dmo_j
            if len(set_dmo_diff) == 0:
                print(f'Impossible identical dmo sets for CSFs{iCSF} and {jCSF}')
                print(set_dmo_i,set_dmo_j)
                print('Bombing out!')
                sys.exit()
            if len(set_dmo_diff) % 2 == 1:
                print(f'Impossible odd difference between dmo sets for CSFs{iCSF} and {jCSF}')
                print(set_dmo_i,set_dmo_j)
                print('Bombing out!')
                sys.exit()
            if len(set_dmo_diff) > 2: continue
            if list(set_dmo_diff) in list_ia_accumul:
                ia_ind = list_ia_accumul.index(list(set_dmo_diff))
                list_ia_associated_CSFs[ia_ind].append([iCSF,jCSF])
            else:
                list_ia_accumul.append(list(set_dmo_diff))
                list_ia_associated_CSFs.append([[iCSF,jCSF]])

    if debug:
        print('\nlist_set_dmo:')
        for ii,item in enumerate(list_set_dmo):
            print(ii,item)
        for ii, item in enumerate(list_ia_accumul):
            print(f'difference dmo pair: {item}')
            print(list_ia_associated_CSFs[ii])

    
    list_genmat = []
    for ia_pairs in list_ia_pairs:
        genmat = csr_matrix((ndim,ndim))
        print(f'ia_pairs: {ia_pairs}')
        for pair in ia_pairs:
            pair_reversed = copy.deepcopy(pair)
            pair_reversed.reverse()
           #print(f'pair and reversed: {pair,pair_reversed}')
            if pair not in list_ia_accumul and pair_reversed not in list_ia_accumul:
                print(f'Strange! {pair} or {pair_reversed} is not in list_ia_accumul: {list_ia_accumul}')
                print('Bombing out!')
                sys.exit()
                
            elif pair in list_ia_accumul:
                pair_ind = list_ia_accumul.index(pair)
                for CSFpair in list_ia_associated_CSFs[pair_ind]:
                    genmat[CSFpair[1],CSFpair[0]] =  1.0
                    genmat[CSFpair[0],CSFpair[1]] = -1.0
            elif pair_reversed in list_ia_accumul:
                pair_ind = list_ia_accumul.index(pair_reversed)
                for CSFpair in list_ia_associated_CSFs[pair_ind]:
                    genmat[CSFpair[1],CSFpair[0]] =  1.0
                    genmat[CSFpair[0],CSFpair[1]] = -1.0
        if debug:
            print('generating matrix:')
            print(genmat)
        list_genmat.append(genmat)

    return list_genmat

def symmetrize_xorbrot(list_orb_rot,x_orbrot,list_degmo,debug=False):
    """
    Rotations of degenerate orbital pairs should have the same rotational angle.
    This function is to perform such a symmetrization.
    """

    same_xrot_thrsh = 1.0e-4
    assert len(list_orb_rot) == len(x_orbrot)
    for ipair in range(len(list_orb_rot)):
        [iorb1,iorb2] = list_orb_rot[ipair]
        x_rot_i = x_orbrot[ipair]
        for jpair in range(ipair+1,len(list_orb_rot)):
            [jorb1,jorb2] = list_orb_rot[jpair]
            x_rot_j = x_orbrot[jpair]
            if ([iorb1,jorb1] in list_degmo or [jorb1,iorb1] in list_degmo) and \
              ([iorb2,jorb2] in list_degmo or [jorb2,iorb2] in list_degmo):
                print(f'Rotations to be symmetrized: {[iorb1,iorb2],[jorb1,jorb2]}')
                if abs(x_rot_i - x_rot_j) > same_xrot_thrsh:
                    print(f'Warning! Original read-in rotational angles differ > {same_xrot_thrsh}')
                x_rot_sym = 0.5*(x_rot_i + x_rot_j)
                x_orbrot[ipair] = x_rot_sym
                x_orbrot[jpair] = x_rot_sym


def recursive_flips(
    states: List[np.ndarray], 
    indices_to_flip: List[Tuple[int, int]], 
    depth: int
) -> List[np.ndarray]:
    """
    Recursively apply pairwise spin flips to generate all possible determinants with conserved total spin.
    
    Parameters
    ----------
    states : List[np.ndarray]
        Current list of Slater determinants to process.
    indices_to_flip : List[Tuple[int, int]]
        List of (spin-up index, spin-down index) pairs for singly-occupied orbitals.
    depth : int
        Number of recursive levels remaining. Controls how many successive
        pairwise flips are applied.
    
    Returns
    -------
    List[np.ndarray]
        All Slater determinants generated after applying pairwise flips recursively.
    
    Notes
    -----
    The depth parameter determines the maximum number of simultaneous pair flips:
    - depth=1: Apply one pairwise flip
    - depth=2: Apply up to two successive pairwise flips
    - etc.
    """
    if depth == 0:
        return states

    next_generation_states = []
    for state in states:
        new_configs = generate_pairwise_flips_that_conserve_total_spin(
            state, indices_to_flip
        )
        next_generation_states.extend(new_configs)

    # Collapse duplicate states before recursing further: different flip orders
    # reach the same configuration, and without deduplication the frontier size
    # grows combinatorially with depth (e.g. ~9.7M raw states for 10 unpaired
    # orbitals, vs. 252 distinct ones) instead of staying bounded.
    next_generation_states = [
        np.array(state_tuple) for state_tuple in
        {tuple(state) for state in next_generation_states}
    ]

    return recursive_flips(next_generation_states, indices_to_flip, depth - 1)

        

def generate_pairwise_flips_that_conserve_total_spin(
    raw_sd: np.ndarray, 
    indices_to_flip: List[Tuple[int, int]]
) -> List[np.ndarray]:
    """
    Generate all valid pairwise spin flips that conserve total spin.
    
    This function takes a Slater determinant and generates new configurations by
    performing pairwise spin flips on singly-occupied orbitals. The flips are
    constrained to preserve total spin (S_z).
    
    Parameters
    ----------
    raw_sd : np.ndarray
        Binary representation of the Slater determinant where even indices are
        spin-up and odd indices are spin-down.
    indices_to_flip : List[Tuple[int, int]]
        List of (spin-up index, spin-down index) pairs for singly-occupied orbitals.
    
    Returns
    -------
    List[np.ndarray]
        List of new Slater determinants with valid pairwise flips applied.
    
    Notes
    -----
    A valid pairwise flip must:
    1. Flip one orbital from up→down (or down→up)
    2. Flip another orbital in the opposite direction
    """
    all_flipped_configs = []
    
    for i, (up_idx_1, dn_idx_1) in enumerate(indices_to_flip):
        # First flip: swap spin-up and spin-down for orbital i
        config_after_first_flip = raw_sd.copy()
        config_after_first_flip[up_idx_1], config_after_first_flip[dn_idx_1] = \
            config_after_first_flip[dn_idx_1], config_after_first_flip[up_idx_1]
        
        # Determine the direction of the first flip
        first_flip_was_up_to_down = config_after_first_flip[dn_idx_1] == 1
        
        # Second flip: must be in opposite direction to conserve spin
        for up_idx_2, dn_idx_2 in indices_to_flip[i + 1:]:
            # Skip if second flip would be in the same direction as first flip
            if first_flip_was_up_to_down:
                # First flip was up→down, so second must be down→up
                if raw_sd[up_idx_2] == 1:  # Would also be up→down
                    continue
            else:
                # First flip was down→up, so second must be up→down  
                if raw_sd[dn_idx_2] == 1:  # Would also be down→up
                    continue
            
            # Apply second flip
            config_final = config_after_first_flip.copy()
            config_final[up_idx_2], config_final[dn_idx_2] = \
                config_final[dn_idx_2], config_final[up_idx_2]
            all_flipped_configs.append(config_final)
    
    return all_flipped_configs


def check_and_enrich_ucsf(sd:list[np.ndarray[float], List[int], np.ndarray[float]]):
    """Spin-complete one determinant: every determinant with the same spatial
    occupation and the same M_s, i.e. all C(k, n_up) ways of placing the n_up
    alpha electrons among its k singly-occupied orbitals.

    The input determinant comes first (as the same object), so callers that
    deduplicate keep-first, and the incremental diagonalizer's prefix
    contract, are unaffected by whether a determinant arrives by sampling or
    by enrichment.

    Enumerated directly rather than via recursive_flips: that returns only the
    LAST generation of pairwise flips, which for k = 2 open shells is just the
    flipped partner -- the input determinant itself was dropped, so every
    seniority-2 occupation whose partner was not also sampled ended up spin-
    incomplete (and missing the determinant that was actually measured).
    """
    # let say even indexes represent spin-up, odd indexes represent spin-down
    raw_sd = np.asarray(sd[0][0]).astype(np.int32)
    open_orbitals = [p for p in range(len(raw_sd) // 2)
                     if raw_sd[2 * p] != raw_sd[2 * p + 1]]

    if len(open_orbitals) < 2:
        return [sd]

    n_up = int(sum(raw_sd[2 * p] for p in open_orbitals))
    all_enriched_samples = [sd]
    for up_orbitals in itertools.combinations(open_orbitals, n_up):
        up_set = set(up_orbitals)
        new_sd = raw_sd.copy()
        for p in open_orbitals:
            new_sd[2 * p] = 1 if p in up_set else 0
            new_sd[2 * p + 1] = 0 if p in up_set else 1
        if np.array_equal(new_sd, raw_sd):
            continue  # the input itself, already first in the list
        full_format_state = [[new_sd], [int("".join(str(i) for i in new_sd), 2)], np.array([1.])]
        all_enriched_samples.append(full_format_state)
    return all_enriched_samples


def occupation_decimals(occupations: np.ndarray) -> np.ndarray:
    """Each row's determinant decimal (interleaved occupation vector, the first bit most significant; what CSF[1] and
    get_on_idx hold), vectorized; Python ints (dtype object) above 62 spin orbitals."""
    occupations = np.asarray(occupations)
    if occupations.ndim != 2:
        raise ValueError(f"occupations must be (n_determinants, 2*norb), got shape {occupations.shape}")
    if occupations.shape[0] == 0:
        return np.zeros(0, dtype=np.int64)
    n_bits = occupations.shape[1]
    if n_bits > 62:
        return np.array([int("".join(str(int(x)) for x in row), 2) for row in occupations], dtype=object)
    return occupations.astype(np.int64) @ (np.int64(1) << np.arange(n_bits - 1, -1, -1, dtype=np.int64))


SPIN_COMPLETION_CHUNK = 2000  # inputs per vectorized block: bounds memory at ~CHUNK x C(k, n_up) x 2*norb int32 entries


def spin_complete_determinant_list(sds: List[Any]) -> List[Any]:
    """check_and_enrich_ucsf on every determinant of ``sds``, the first occurrence of every key (sd[1][0]) kept, vectorized:
    the same determinants in the same order, each input as the same object, partners as [[int32 occupation], [decimal],
    array([1.])] with the decimal of the interleaved bit string (first bit most significant). An input whose spatial
    occupation and alpha count an earlier input already had is skipped: check_and_enrich_ucsf gives both the same set,
    all of it already kept; so the partners built scale with the output, not with the inputs (2,000 spin couplings of
    one 14-orbital seniority-14 pattern: 3,432 determinants, not 2,000 x 3,432). The rest are taken in chunks in their
    own order. Above 62 spin-orbitals (the decimals no longer fit an int64) it loops over check_and_enrich_ucsf."""
    if not sds:
        return []
    n_bits = len(np.asarray(sds[0][0][0]))
    seen_patterns, first_of_pattern = set(), []
    for sd in sds:
        occupation = np.asarray(sd[0][0], dtype=np.int8)
        pattern = ((occupation[0::2] + occupation[1::2]).tobytes(), int(occupation[0::2].sum()))
        if pattern not in seen_patterns:
            seen_patterns.add(pattern)
            first_of_pattern.append(sd)
    sds = first_of_pattern
    seen, result = set(), []
    if n_bits > 62:
        for sd in sds:
            for partner in check_and_enrich_ucsf(sd):
                if partner[1][0] not in seen:
                    seen.add(partner[1][0])
                    result.append(partner)
        return result
    for start in range(0, len(sds), SPIN_COMPLETION_CHUNK):
        chunk = sds[start:start + SPIN_COMPLETION_CHUNK]
        for key, item in _spin_completed_sequence(chunk, n_bits):
            if key not in seen:
                seen.add(key)
                result.append(item)
    return result


def _spin_completed_sequence(sds: List[Any], n_bits: int) -> List[Tuple[int, Any]]:
    """(key, item) for check_and_enrich_ucsf's outputs over ``sds`` in order, the first occurrence of each key within them
    kept; item is the input object or a new partner triplet."""
    occupations = np.array([np.asarray(sd[0][0]) for sd in sds]).astype(np.int32)
    alpha = occupations[:, 0::2]
    open_shells = alpha != occupations[:, 1::2]
    n_open = open_shells.sum(axis=1)
    n_up = np.where(open_shells, alpha, 0).sum(axis=1)
    # the sequence: each input (position 0), then its partners in itertools.combinations order without its own pattern
    input_index = [np.arange(len(sds))]
    position = [np.zeros(len(sds), dtype=np.int64)]
    keys = [np.array([int(sd[1][0]) for sd in sds], dtype=np.int64)]
    source = [np.full(len(sds), -1, dtype=np.int64)]          # -1: the input object; else a row of the partner block
    partner_blocks, offset = [], 0
    for k, up in sorted({(int(a), int(b)) for a, b in zip(n_open, n_up) if a >= 2}):
        members = np.flatnonzero((n_open == k) & (n_up == up))
        patterns = np.zeros((math.comb(k, up), k), dtype=bool)
        for j, combo in enumerate(itertools.combinations(range(k), up)):
            patterns[j, list(combo)] = True
        orbitals = np.nonzero(open_shells[members])[1].reshape(len(members), k)         # open orbitals, ascending
        own = alpha[members[:, None], orbitals].astype(bool)
        keep = ~(patterns[None, :, :] == own[:, None, :]).all(axis=2)                   # (members, patterns)
        partners = np.repeat(occupations[members][:, None, :], len(patterns), axis=1)
        rows, columns = np.arange(len(members))[:, None, None], np.arange(len(patterns))[None, :, None]
        partners[rows, columns, 2 * orbitals[:, None, :]] = patterns[None, :, :]
        partners[rows, columns, 2 * orbitals[:, None, :] + 1] = ~patterns[None, :, :]
        block = partners[keep]                                                          # input, then pattern order
        partner_blocks.append(block)
        input_index.append(np.broadcast_to(members[:, None], keep.shape)[keep])
        position.append(np.cumsum(keep, axis=1)[keep])
        keys.append(occupation_decimals(block) if len(block) else np.zeros(0, dtype=np.int64))
        source.append(offset + np.arange(len(block)))
        offset += len(block)
    input_index, position = np.concatenate(input_index), np.concatenate(position)
    keys, source = np.concatenate(keys), np.concatenate(source)
    order = np.lexsort((position, input_index))
    keys, source, input_index = keys[order], source[order], input_index[order]
    _, first = np.unique(keys, return_index=True)
    first.sort()
    partner_rows = np.concatenate(partner_blocks) if partner_blocks else np.zeros((0, n_bits), dtype=np.int32)
    return [(key, sds[i] if s < 0 else [[partner_rows[s].copy()], [key], np.array([1.])])
            for key, s, i in zip(keys[first].tolist(), source[first].tolist(), input_index[first].tolist())]


from select_ia_pairs_parallel import select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel
select_ia_pairs_for_CSF_E0_with_sym_CSF = select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel