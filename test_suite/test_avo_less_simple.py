from collections.abc import Iterable
import numpy as np
from openfermion import FermionOperator, hermitian_conjugated
import pyscf
from main import CSFs, fcidump_to_utilcsf, ucsfs_from_avo
from test_suite.utils_test_suite import check_identity_of_two_nested_iterables, fermion_operator_to_spatial_integrals, write_fcidump
import pytest

from util_CSF_and_UCSF_2 import obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin



class fermionOperatorParameters:
    def __init__(self, h_10, h_23, h_0132, n_spin_orb, nelec, Ecore, name):
        self.h_10 = h_10
        self.h_23 = h_23
        self.h_0132 = h_0132
        self.n_spin_orb = n_spin_orb
        self.nelec = nelec
        self.Ecore = Ecore
        self.name = name

parameters_to_test = [fermionOperatorParameters(h_10=np.pi/2,
                                                h_23=np.pi,
                                                h_0132=np.pi/4,
                                                n_spin_orb=4,
                                                nelec=2,
                                                Ecore=0.0,
                                                name="less_simple")]

def compute_exact_expected_theta(h_0132, h_23, h_10):
    return np.arctan2(h_0132, (h_23 + h_10)) / 2



re_generate_fci_dump = False
@pytest.mark.parametrize("H_parameters, expected_theta", [(param, compute_exact_expected_theta(param.h_0132, param.h_23, param.h_10)) for param in parameters_to_test])
@pytest.mark.parametrize("max_seniority", [0])

def test_avo_only_one_pair_excitation(H_parameters, max_seniority, expected_theta):
    if re_generate_fci_dump:
        H = (FermionOperator('0^ 0', H_parameters.h_10) +
            FermionOperator('1^ 1', H_parameters.h_10) +
            FermionOperator('2^ 2', H_parameters.h_23) +
            FermionOperator('3^ 3', H_parameters.h_23) +
            FermionOperator('0^ 1^ 2 3', H_parameters.h_0132) +
            FermionOperator('3^ 2^ 1 0', np.conj(H_parameters.h_0132)))

        H = H + hermitian_conjugated(H)

        n_spin_orb = H_parameters.n_spin_orb
        h1_spatial, h2_spatial = fermion_operator_to_spatial_integrals(H, n_spin_orb)
        nelec = H_parameters.nelec
        Ecore = H_parameters.Ecore
        print(f"Expected theta: {expected_theta}")

        write_fcidump(f"fcidump_test_{H_parameters.name}.dat", h1_spatial, h2_spatial, nelec, Ecore)
    
    expected_theta = compute_exact_expected_theta(4, 1, 1)
    fcidump_data = pyscf.tools.fcidump.read(f"fcidump_test_{H_parameters.name}.dat")
    print(f"FCIDUMP data: {fcidump_data}")
    Enuc, obt_spatial, tbt_spatial, orbene, nelec = fcidump_to_utilcsf(fcidump_data)
    obt = obt_phys_spatial_to_spin(obt_spatial) # one-body integrals in spin-orbital basis
    tbt = tbt_phys_spatial_to_spin(tbt_spatial) # two-body integrals in spin-orbital basis

    CSF_list, _ = CSFs(obt_spatial.shape[0], nelec,
                       0,
                       1,
                       max_seniority,
                       l_pair_ex=False)
    
    print(f"Number of CSFs generated: {len(CSF_list)}")
    list_Uext_CSFs, list_list_theta = ucsfs_from_avo(list_CSF=CSF_list,
                           actmo_start=0,
                           actmo_end=2,
                           obt=obt,
                          tbt=tbt,
                          orbene=orbene,
                          mp2_ampld_thrsh=0,
                          lazy_eval_of_pair_excitations=False,
                          nparal=1,
                          Enuc=Enuc,
                          return_thetas=True)
    
    print(f"Expected theta: {expected_theta}, Computed theta: {list_list_theta}")
    assert list_list_theta[0][0] == expected_theta, f"Expected theta: {expected_theta}, got: {list_list_theta[0][0]}"


if __name__ == "__main__":
    test_avo_only_one_pair_excitation(H_parameters=parameters_to_test[0], max_seniority=0, expected_theta=compute_exact_expected_theta(parameters_to_test[0].h_0132, parameters_to_test[0].h_23, parameters_to_test[0].h_10))