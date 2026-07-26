import numpy as np
import copy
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

def purify_pixy(mo_coef,orbene,list_1_pixy):
    """
    Rotate pi orbitals to have pure pi_x and pi_y character
    list_1_pixy is a list of two indices that index a pair of px and py
    basis functions
    """

    prjmat=np.zeros([2,2])
    [baspx,baspy] = list_1_pixy
    nmo = len(orbene)
    for mo in range(nmo-1):
        lpi_found = False
        if np.isclose(orbene[mo],orbene[mo+1]):
            prjxy1 = np.sqrt(mo_coef[baspx,mo]**2.0 + mo_coef[baspy,mo]**2.0)
            prjxy2 = np.sqrt(mo_coef[baspx,mo+1]**2.0 + mo_coef[baspy,mo+1]**2.0)
            if not np.isclose(prjxy1,0.0) and np.isclose(prjxy1,prjxy2):
                lpi_found = True
            
        if not lpi_found: continue
        if lpi_found: print(f'mos {mo,mo+1} form a pi pair')
        prjmat[0,0] = mo_coef[baspx,mo]**2.0
        prjmat[1,1] = mo_coef[baspx,mo+1]**2.0
        prjmat[0,1] = mo_coef[baspx,mo]*mo_coef[baspx,mo+1]
        prjmat[1,0] = prjmat[0,1]
        eigval_prjmat,eigvec_prjmat = np.linalg.eigh(prjmat)
        mo_coef[:,mo:mo+2] = mo_coef[:,mo:mo+2]@eigvec_prjmat
        if np.isclose(mo_coef[baspx,mo],0.0):
            print(f'Swapping pix and piy for mo {mo,mo+1}')
            col_tmp1 = copy.deepcopy(mo_coef[:,mo])
            col_tmp2 = copy.deepcopy(mo_coef[:,mo+1])
            mo_coef[:,mo] = copy.deepcopy(col_tmp2)
            mo_coef[:,mo+1] = copy.deepcopy(col_tmp1)
            if mo_coef[baspx,mo] < 0.0: 
                print(f'Flipping phase for mo {mo}')
                mo_coef[:,mo] = -mo_coef[:,mo]
            if mo_coef[baspy,mo+1] < 0.0: 
                print(f'Flipping phase for mo {mo+1}')
                mo_coef[:,mo+1] = -mo_coef[:,mo+1]
            

