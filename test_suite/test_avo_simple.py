
import os
import sys
import numpy as np
from openfermion import FermionOperator, hermitian_conjugated, get_fermion_operator
import sys, os
sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from main import fcidump_to_utilcsf, ucsfs_from_avo
from util_CSF_and_UCSF_2 import Helm_between_CSFs
from utilcsf import obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin


def test_two_orbital_diagonal_hamiltonian_manual_csf_contruction():
    # Parameters
    e0 = np.pi / 2
    e1 = np.pi 
    NORB = 4  # 4 spin orbitals
    NELEC = 2  # 2 electrons
    Ecore = 0.0
    highest_mo_csf = 1
    lowest_mo_csf = 0
    H = FermionOperator('0^ 0', e0) + FermionOperator('1^ 1', e0)   + FermionOperator("2^ 2", e1) + FermionOperator("3^ 3", e1)  
    
    # Ensure Hermiticity
    H = H + hermitian_conjugated(H)
    
    # Initialize zero tensors
    h1 = np.zeros((NORB, NORB))
    h2 = np.zeros((NORB, NORB, NORB, NORB))

    # Parse the FermionOperator terms
    for term, coeff in H.terms.items():
        if len(term) == 2:  # one-body term: a†_p a_q
            p, q = term[0][0], term[1][0]
            h1[p, q] = coeff
        elif len(term) == 4:  # two-body term: a†_p a†_q a_r a_s
            p, q, r, s = term[0][0], term[1][0], term[2][0], term[3][0]
            h2[p, q, r, s] = coeff

    dump_data = {
    "ECORE": Ecore,
    "H1": h1,
    "H2": h2,
    "NORB": NORB,
    "NELEC": 2
    }

    Enuc, obt_spatial, tbt_spatial, orbene, nelec = fcidump_to_utilcsf(dump_data)
    obt = obt_phys_spatial_to_spin(obt_spatial) # one-body integrals in spin-orbital basis
    tbt = tbt_phys_spatial_to_spin(tbt_spatial) # two-body integrals in spin-orbital basis

    # Create a simple CSF (Hartree-Fock like)
    HF_state = [
        np.array([1, 1, 0, 0]),  # Occupation vector
        [12],                     # Index list
        np.array([1.0])          # Coefficient vector
    ]

    CSF_list = [HF_state]

    print("Testing manual CSF construction for simple diagonal Hamiltonian...")


    ucsfs = ucsfs_from_avo(list_CSF=CSF_list,
                           actmo_start=lowest_mo_csf,
                           actmo_end=highest_mo_csf,
                           obt=obt,
                          tbt=tbt,
                          orbene=orbene,
                          mp2_ampld_thrsh=1e-4,
                          nparal=1,
                          Enuc=Enuc)
    
    assert len(ucsfs) == 1, f"Expected 1 UCSF, got {len(ucsfs)}"
    assert ucsfs == CSF_list, "The initial given CSF was already a ground-state UCSF, but the output UCSFs differ."



if __name__ == "__main__":    
    test_two_orbital_diagonal_hamiltonian_manual_csf_contruction()
    

