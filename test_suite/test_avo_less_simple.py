from collections.abc import Iterable
import os
import numpy as np
from openfermion import FermionOperator, hermitian_conjugated
import pyscf
from main import CSFs, fcidump_to_utilcsf, ucsfs_from_avo
from test_suite.utils_test_suite import check_identity_of_two_nested_iterables, fermion_operator_to_spatial_integrals, write_fcidump
import pytest

from utilcsf import obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin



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
    """Analytical optimal theta for a 2-CSF energy minimisation.

    Derived from dE/dtheta = 0 where
        E(theta) = (E1+E2)/2 + (E1-E2)/2 * cos(2*theta) + V12 * sin(2*theta)
    with E1 = 2*h_10, E2 = 2*h_23, V12 = h_0132.
    Choosing the branch that is the energy minimum (not maximum).
    """
    return (np.arctan2(h_0132, h_10 - h_23) - np.pi) / 2



re_generate_fci_dump = False
@pytest.mark.parametrize("expected_theta", [ compute_exact_expected_theta(param.h_0132, param.h_23, param.h_10) for param in parameters_to_test])
@pytest.mark.parametrize("max_seniority", [0])

def test_avo_only_one_pair_excitation(max_seniority, expected_theta):
    fcidump_data = pyscf.tools.fcidump.read(os.path.join(os.path.dirname(__file__), "fcidump_test_less_simple.dat"))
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
                           actmo_end=1,
                           obt=obt,
                          tbt=tbt,
                          orbene=orbene,
                          mp2_ampld_thrsh=0,
                          lazy_eval_of_pair_excitations=False,
                          nparal=1,
                          Enuc=Enuc,
                          return_thetas=True)
    
    print(f"Expected theta: {expected_theta}, Computed theta: {list_list_theta}")
    assert np.isclose(list_list_theta[0][0], expected_theta), f"Expected theta: {expected_theta}, got: {list_list_theta[0][0]}"


@pytest.mark.parametrize("max_seniority", [0])
def test_avo_return_thetas_and_pair_diagnostics_together_is_a_flat_tuple(max_seniority):
    """return_thetas and return_pair_diagnostics are independent opt-ins that
    each append one element to the return tuple -- confirms that combining
    both never produces a nested tuple a caller would have to unpack twice
    (a previously untested code path)."""
    fcidump_data = pyscf.tools.fcidump.read(os.path.join(os.path.dirname(__file__), "fcidump_test_less_simple.dat"))
    Enuc, obt_spatial, tbt_spatial, orbene, nelec = fcidump_to_utilcsf(fcidump_data)
    obt = obt_phys_spatial_to_spin(obt_spatial)
    tbt = tbt_phys_spatial_to_spin(tbt_spatial)

    CSF_list, _ = CSFs(obt_spatial.shape[0], nelec, 0, 1, max_seniority, l_pair_ex=False)

    result = ucsfs_from_avo(list_CSF=CSF_list,
                            actmo_start=0,
                            actmo_end=1,
                            obt=obt,
                            tbt=tbt,
                            orbene=orbene,
                            mp2_ampld_thrsh=0,
                            lazy_eval_of_pair_excitations=False,
                            nparal=1,
                            Enuc=Enuc,
                            return_thetas=True,
                            return_pair_diagnostics=True)

    assert len(result) == 3, f"expected a flat 3-tuple, got {len(result)} elements: {result}"
    list_Uext_CSFs, list_list_theta, (pool_rows, selection_rows) = result
    assert isinstance(list_Uext_CSFs, list)
    assert isinstance(list_list_theta, list)
    assert len(pool_rows) > 0
    assert len(selection_rows) > 0
    for row in selection_rows:
        # 15-field schema shared by mp2/en/en-csf/avo so exported CSVs stay
        # concatenable (see main._pad_selection_rows). AVO's theta comes from
        # BFGS rather than c1/c2, so those columns and the four energies are
        # None here and the tier is the constant "avo".
        (sen, i, a, theta,
         c1, c1_reason, c2, c2_reason, tier,
         E_csf, E_csf_ia, H_ref_csf, H_ref_csf_ia,
         occ_csf, occ_csf_ia) = row
        assert tier == "avo"
        assert (c1, c1_reason, c2, c2_reason,
                E_csf, E_csf_ia, H_ref_csf, H_ref_csf_ia) == (None,) * 8
        assert isinstance(occ_csf, str) and occ_csf


if __name__ == "__main__":
    test_avo_only_one_pair_excitation(H_parameters=parameters_to_test[0], max_seniority=0, expected_theta=compute_exact_expected_theta(parameters_to_test[0].h_0132, parameters_to_test[0].h_23, parameters_to_test[0].h_10))