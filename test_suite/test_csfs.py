from ..main import CSFs, fcidump_to_utilcsf
import pytest
import pyscf
from pyscf import gto, scf, ao2mo, fci
from ..utilcsf import obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin


mol = gto.M(atom="H 0 0 0; H 0 0 0.74", basis="ccpvdz", spin=0, charge=0, verbose=0) # Create H2 molecule
mf = scf.RHF(mol).run() # Perform RHF (Restricted Hartree-Fock) calculation to obtain molecular orbitals
h1 = mf.get_hcore()
eri = ao2mo.kernel(mf._eri, mf.mo_coeff)
norb = mf.mo_coeff.shape[1]
nelec = mol.nelectron
ecore = mol.energy_nuc()
dump_data = {
    "H1": mf.mo_coeff.T @ h1 @ mf.mo_coeff,
    "H2": ao2mo.restore(1, eri, norb),
    "NORB": norb,
    "NELEC": nelec,
    "ECORE": ecore
}

@pytest.mark.parametrize("max_seniority", [0, 2, 4])
@pytest.mark.parametrize("lowest_mo_csf", [0, 1])
@pytest.mark.parametrize("highest_mo_csf", [1, 2])
@pytest.mark.parametrize("l_pair_ex", [False, True])

def test_csfs_initialization_H2(max_seniority, lowest_mo_csf, highest_mo_csf, l_pair_ex):
    fcidump_data = dump_data
    Enuc, obt_spatial, tbt_spatial, orbene, nelec = fcidump_to_utilcsf(fcidump_data)

    obt = obt_phys_spatial_to_spin(obt_spatial) # one-body integrals in spin-orbital basis
    tbt = tbt_phys_spatial_to_spin(tbt_spatial) # two-body integrals in spin-orbital basis

    list_CSF, list_SOMO_DMO = CSFs(obt_spatial.shape[0], nelec,
                                    lowest_mo_csf, 
                                    highest_mo_csf, 
                                    max_seniority,
                                    l_pair_ex=l_pair_ex)
    expected_num_csfs = 