
import os
import sys
import numpy as np
import pyscf
from openfermion import FermionOperator, hermitian_conjugated, get_fermion_operator
import sys, os
sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from main import fcidump_to_utilcsf, ucsfs_from_avo, CSFs
from utilcsf import Helm_between_CSFs, obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin
import pytest
from test_suite.utils_test_suite import check_identity_of_two_nested_iterables, write_fcidump




def generate_super_simple_diagonal_hamiltonian(filename="fcidump_test.dat"):
    # === Parameters ===
    e0 = np.pi / 2
    e1 = np.pi
    N_SPATIAL = 2          # 2 spatial orbitals (→ 4 spin orbitals)
    N_SPINORB = 2 * N_SPATIAL
    NELEC = 2
    Ecore = 0.0

    # === Define Hamiltonian in spin orbital form ===
    H = (FermionOperator('0^ 0', e0) +
         FermionOperator('1^ 1', e0) +
         FermionOperator('2^ 2', e1) +
         FermionOperator('3^ 3', e1))

    H = H + hermitian_conjugated(H)

    # === Extract one- and two-electron integrals (spin-orbital tensors) ===
    h1_spin = np.zeros((N_SPINORB, N_SPINORB))
    h2_spin = np.zeros((N_SPINORB, N_SPINORB, N_SPINORB, N_SPINORB))

    for term, coeff in H.terms.items():
        if len(term) == 2:  # one-body term
            p, q = term[0][0], term[1][0]
            h1_spin[p, q] = coeff
        elif len(term) == 4:  # two-body term
            p, q, r, s = term[0][0], term[1][0], term[2][0], term[3][0]
            h2_spin[p, q, r, s] = coeff

    # === Convert to spatial-orbital format for FCIDUMP ===
    #   Each spatial orbital corresponds to a spin-up and spin-down pair
    h1_spatial = np.zeros((N_SPATIAL, N_SPATIAL))
    h2_spatial = np.zeros((N_SPATIAL, N_SPATIAL, N_SPATIAL, N_SPATIAL))

    # Populate spatial h1: average α and β contributions
    for p in range(N_SPATIAL):
        for q in range(N_SPATIAL):
            h1_spatial[p, q] = 0.5 * (h1_spin[2*p, 2*q] + h1_spin[2*p+1, 2*q+1])
    # For this diagonal example, h2 = 0 anyway, but shown for completeness
    h2_spatial[:] = 0.0

    # === Write FCIDUMP file ===
    write_fcidump(filename, h1_spatial, h2_spatial, NELEC, Ecore)


@pytest.mark.parametrize("max_seniority", [0])
def test_two_orbital_diagonal_hamiltonian_manual_csf_contruction(max_seniority, tmp_path):
    highest_mo_csf = 1
    lowest_mo_csf = 0
    filename = str(tmp_path / "fcidump_test.dat")
    generate_super_simple_diagonal_hamiltonian(filename=filename)
    fcidump_data = pyscf.tools.fcidump.read(filename)

    Enuc, obt_spatial, tbt_spatial, orbene, nelec = fcidump_to_utilcsf(fcidump_data)
    obt = obt_phys_spatial_to_spin(obt_spatial) # one-body integrals in spin-orbital basis
    tbt = tbt_phys_spatial_to_spin(tbt_spatial) # two-body integrals in spin-orbital basis

    # Create a simple CSF (Hartree-Fock like)
    """
    HF_state = [
        [np.array([1., 1., 0., 0.])],  
        [12],                     
        np.array([1.0])          
    ]
    CSF_list = [HF_state]
    """
    CSF_list, _ = CSFs(obt_spatial.shape[0], nelec,
                       lowest_mo_csf,
                       highest_mo_csf,
                       max_seniority,
                       l_pair_ex=False)


    ucsfs, list_list_theta = ucsfs_from_avo(list_CSF=CSF_list,
                           actmo_start=lowest_mo_csf,
                           actmo_end=highest_mo_csf,
                           obt=obt,
                          tbt=tbt,
                          orbene=orbene,
                          mp2_ampld_thrsh=0,
                          lazy_eval_of_pair_excitations=False,
                          nparal=1,
                          Enuc=Enuc,
                          return_thetas=True)
    
    print("UCSF from AVO:")
    print(ucsfs)
    print("Original CSF:")
    print(CSF_list)
    assert list_list_theta[0][0] == 0.0, f"Expected theta: 0.0, got: {list_list_theta[0][0]}"


