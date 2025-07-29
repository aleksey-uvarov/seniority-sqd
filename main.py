import utilcsf
import sqd
import argparse
import pyscf
import pyscf.tools
import numpy as np
import sys
sys.path.append('../')
from utilcsf import *
import pickle


def CSFs(obt_spatial, tbt_spatial, orbene, nelec, actmo_start, actmo_end):
    """Prepare a list of CSF states and a list of SOMOs and DMOs."""

    n_spatialmo = obt_spatial.shape[0]
    n_spinmo = 2 * n_spatialmo

    # Convert obt and tbt from spatial orbitals to spin orbitals
    obt = obt_phys_spatial_to_spin(obt_spatial)
    tbt = tbt_phys_spatial_to_spin(tbt_spatial)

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

    #Preparing CSFs for a CAS space,
    # l_pair_ex=True to allow Omega=2 pair excitations within CAS
    nelact = nelec - (actmo_start) * 2  # number of active electrons
    nactorb = actmo_end - actmo_start + 1  # number of active orbitals
    S_by2 = 0  # manually set for singlet
    list_seniority = [0, 2, 4]  # list_seniority=[] means all possible seniorities
    list_CSF, list_SOMO_DMO = generate_CASCI_space(n_spatialmo, nelec, nactorb,
                                                   nelact, S_by2, list_seniority,
                                                   l_pair_ex=False, debug=False)

    return list_CSF, list_SOMO_DMO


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
        return csf

    probabilities = abs(np.array(csf[2]))**2
    assert np.isclose(np.sum(probabilities), 1)

    if method == "honest":
        if rng is None:
            rng = np.random.default_rng()
        samples = rng.choice(probabilities.shape[0], n_shots)
        unique_samples = np.unique(samples)
    elif method == "pick_top":
        raise NotImplementedError()
    else:
        raise ValueError("sampling method")

    sampled_sds = []
    for sample_index in unique_samples:
        sampled_sds.append([[csf[0][sample_index]],
                            [csf[1][sample_index]],
                            np.array([1.])])

    return sampled_sds



if __name__=="__main__":
    filnam_pyscf_phys_spatial = sys.argv[1] # path to the input file
    actmo_start = int(sys.argv[2]) # lowest active MO
    actmo_end = int(sys.argv[3]) # highest active MO
    # threshold to remove small amps, use 0.00
    mp2_ampld_thrsh = float(sys.argv[4])
    # number of parallel processes to use, use 2
    nparal = int(sys.argv[5])

    with open(filnam_pyscf_phys_spatial, 'rb') as f:
        Enuc, obt_spatial, tbt_spatial, orbene, nelec, nactmo, nactel = pickle.load(f)

    obt = obt_phys_spatial_to_spin(obt_spatial)
    tbt = tbt_phys_spatial_to_spin(tbt_spatial)

    list_CSF, list_SOMO_DMO = CSFs(obt_spatial, tbt_spatial, orbene,
                                   nelec, actmo_start, actmo_end)

    csf_to_sample_from = list_CSF[-1]

    rng = np.random.default_rng(0)

    sampled_sds = sample_from_csf(csf_to_sample_from, n_shots=2,
                                  method="honest", rng=rng)
    print(sampled_sds)

    if nparal > 1:
        hmat = construct_Hmat_CSFs_paral_triu(sampled_sds,Enuc,
                                              obt,tbt,nparal)
    else:
        hmat = construct_Hmat_CSFs(sampled_sds,Enuc,obt,tbt)

    print(hmat)

