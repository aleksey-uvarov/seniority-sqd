import sqd
import argparse
import pyscf
import pyscf.fci
import pyscf.tools
import pyscf.ao2mo
import sys
import pickle
import pyci

sys.path.append('../')
from utilcsf import *
from util_CSF_and_UCSF_2 import select_ia_pairs_AVO_1by1


def fcidump_to_utilcsf(dump_data: dict):
    """Converts the data from FCIDUMP into the format used by functions in utilscf"""
    g = pyscf.ao2mo.restore(1, dump_data["H2"], dump_data["NORB"])
    g_transformed = 0.5 * g.transpose(0, 2, 3, 1)
    g_pqii_pop = g[:, :, :dump_data["NELEC"] // 2, :dump_data["NELEC"] // 2]
    g_piiq_pop = g[:, :dump_data["NELEC"] // 2, :dump_data["NELEC"] // 2, :]
    V = 2 * np.einsum("prqq -> pr", g_pqii_pop) - np.einsum("pqqr -> pr", g_piiq_pop)
    fock_mo = dump_data["H1"] + V
    np.diag(fock_mo)

    return dump_data["ECORE"], dump_data["H1"], g_transformed, np.diag(fock_mo), dump_data["NELEC"]


def CSFs(n_spatialmo, nelec, actmo_start, actmo_end, max_seniority, l_pair_ex=False, debug=False, lazy_eval_of_pair_excitations=True) -> tuple[list, list]:
    """
    Build a list of CSFs (configuration state functions) for a given active space.

    Parameters
    ----------
    n_spatialmo : int
        Total number of spatial orbitals.
    nelec : int
        Total number of electrons.
    actmo_start : int
        Index of the first active orbital.
    actmo_end : int
        Index of the last active orbital (inclusive).
    max_seniority : int
        Maximum seniority (number of unpaired electrons allowed).
    l_pair_ex : bool
        Whether to allow pair excitations within CAS.

    Returns
    -------
    list_CSF : list
        List of CSF states.
    list_SOMO_DMO : list
        Corresponding SOMO/DMO lists.
    """
    nactorb = actmo_end - actmo_start + 1
    nelact = nelec - (actmo_start * 2)
    S_by2 = 0  # Only singlets here
    seniorities = list(range(0, max_seniority + 1, 2))

    if nelact < 0 or nelact > 2 * nactorb: # RRF
        raise ValueError(f'Computed nelact={nelact} inconsistent with nactorb={nactorb}. '
                        'Check actmo_start/actmo_end and whether indices are 0-based.')


    list_CSF, list_SOMO_DMO = generate_CASCI_space(
        n_spatialmo, nelec, nactorb, nelact,
        S_by2, seniorities, l_pair_ex=l_pair_ex, debug=debug
    )
    return list_CSF, list_SOMO_DMO



def UCSFs_from_mp2(list_CSF, list_SOMO_DMO, actmo_start, actmo_end,
                   Enuc, obt, tbt, orbene, mp2_ampld_thrsh, nparal, excluded_mo=()):
    
    list_act_orb = list(range(actmo_start, actmo_end + 1))

    # Get all the MP2 amplitudes for interaction pairs
    # IMPORTANT: Despite confusing parameter names, this generates ia pairs where:
    # - i (hole) ranges from 0 to actmo_end (includes core + active orbitals)  
    # - a (particle) ranges from actmo_start to nmo-1 (includes active + virtual orbitals)
    # - Only pairs with i < a are included (proper excitation direction)
    mp2_ampld_list, mp2_Ecorr_list, ia_pair_list = prepare_mp2_amplitudes_actmo(
        hole_upbound=actmo_end,    # Highest orbital that can be a hole (confusing name!)
        part_lowbound=actmo_start, # Lowest orbital that can be a particle  
        orbene=orbene, 
        tbt=tbt, 
        l_no_sym=True, 
        debug=False)

    # MP2 pairs are sorted ascending in the amplitude
    sorted_mp2_ampld, sorted_ia_pair, sorted_mp2_Ecorr = sort_mp2_amplitudes(
        mp2_ampld_list, mp2_Ecorr_list, ia_pair_list, False)

    remove_mp2_amplitudes(sorted_mp2_ampld,sorted_ia_pair,sorted_mp2_Ecorr,
                          mp2_ampld_thrsh,list_act_orb=list_act_orb,
                          l_remove_actorb_pair=False)

    group_mp2_ampld, group_mp2_iapair, group_mp2_Ecorr = group_mp2_amplitudes(
        sorted_mp2_ampld,sorted_ia_pair,sorted_mp2_Ecorr,l_no_groupping=True)


    # list_ex_space = copy.deepcopy(list_CSF)
    list_list_pair_ex_space, list_list_ia, list_list_genmat, list_sym_CSF_vec = \
        select_ia_pairs_for_CSF_E0_with_sym_CSF(list_CSF, list_SOMO_DMO,
                                                group_mp2_iapair, Enuc, obt,
                                                tbt, True,
                                                actmo_start, actmo_end,
                                                False, list_sym_sign=[], Ethrsh=0.0,
                                                list_mo_exclud=excluded_mo, nparal=nparal,
                                                debug=False)

    # Combine all the excitation spaces
    # After this, list_all_CSFs_ex_space contains all csfs
    # you get from the CSFs at hand by all possible pair excitations
    # (Combinatorially many in the number of inactive MOs and frozen electron pairs)
    # list_all_CSFs_ex_space = []
    list_UCSF_subspace_start_end = []
    istart = 0
    for iCSF_group in range(len(list_list_pair_ex_space)):
        iend = istart + len(list_list_pair_ex_space[iCSF_group])
        list_UCSF_subspace_start_end.append([istart,iend])
        istart = iend

    # Get the excited CSFs within CAS
    # list_list_pairex_CSF_vec, garbage = pick_pairex_within_CAS(
    #     list_list_pair_ex_space, list_sym_CSF_vec,
    #     actmo_start, actmo_end, False, Enuc, obt,
    #     tbt, nparal)

    # Get the mp2 amplitudes for the external ia pairs
    list_list_mp2_ampld_for_Uext = []
    for iref in range(len(list_list_ia)):
        assert len(list_list_ia[iref]) == len(list_list_genmat[iref])
        list_mp2_ampld_for_Uext = []
        for ia_pairs in list_list_ia[iref]:
            for pair in ia_pairs:
                ampld_taken = sorted_mp2_ampld[sorted_ia_pair.index(pair)]

            list_mp2_ampld_for_Uext.append(ampld_taken)
        list_list_mp2_ampld_for_Uext.append(list_mp2_ampld_for_Uext)

    _, __, list_list_refCSF, list_list_Uext_mp2_CSF = make_Uvec_full(
        list_list_ia, list_list_mp2_ampld_for_Uext, False, list_list_genmat, list_UCSF_subspace_start_end,
        [[a] for a in list_sym_CSF_vec], list_list_pair_ex_space, debug=False)

    assert len(list_list_refCSF) == len(list_list_Uext_mp2_CSF)

    # Accumulate all list_Uext_CSFs
    list_Uext_CSFs = []
    for item in list_list_Uext_mp2_CSF:
        list_Uext_CSFs += item

    return list_Uext_CSFs


def ucsfs_from_avo(list_CSF, 
                   actmo_start, 
                   actmo_end,
                   Enuc, 
                   obt, 
                   tbt, 
                   orbene, 
                   mp2_ampld_thrsh, 
                   nparal,
                   lazy_eval_of_pair_excitations=True,
                   return_thetas=False):
    list_act_orb = list(range(actmo_start, actmo_end + 1))

    # Get all the MP2 amplitudes for interaction pairs (same confusing naming as above)
    mp2_ampld_list, mp2_Ecorr_list, ia_pair_list = prepare_mp2_amplitudes_actmo(
        hole_upbound=actmo_end,    # Highest orbital that can be a "hole" (who even came up with these names?)
        part_lowbound=actmo_start, # Lowest orbital that can be an electron
        orbene=orbene, 
        tbt=tbt, #
        l_no_sym=True, 
        debug=False)

    # MP2 pairs are sorted ascending in the amplitude
    sorted_mp2_ampld, sorted_ia_pair, sorted_mp2_Ecorr = sort_mp2_amplitudes(
        mp2_ampld_list, mp2_Ecorr_list, ia_pair_list, False)

    remove_mp2_amplitudes(sorted_ampld_list=sorted_mp2_ampld, 
                          sorted_ia_pair_list=sorted_ia_pair, 
                          sorted_Ecorr_list=sorted_mp2_Ecorr,
                          small_thrsh=mp2_ampld_thrsh,
                          list_mo_exclud=[],
                          list_act_orb=list_act_orb,
                          l_remove_actorb_pair=False)

    group_mp2_ampld, group_mp2_iapair, group_mp2_Ecorr = group_mp2_amplitudes(
        sorted_mp2_ampld, sorted_ia_pair, sorted_mp2_Ecorr, l_no_groupping=True)

    list_list_pair_ex_space, list_list_ia, list_list_genmat, list_list_theta, list_sym_CSF_vec, list_UCSF_AVO = \
        select_ia_pairs_AVO_1by1(list_CSF=list_CSF, 
                                 group_mp2_iapair=group_mp2_iapair, 
                                 group_mp2_ampld=group_mp2_ampld, 
                                 Enuc=Enuc, 
                                 obt=obt, 
                                 tbt=tbt,
                                 Ethrsh=1e-6, 
                                 nparal=nparal,
                                 debug=False,
                                 lazy_eval_of_pair_excitations=lazy_eval_of_pair_excitations)

    list_UCSF_subspace_start_end = []
    istart = 0
    for iCSF_group in range(len(list_list_pair_ex_space)):
        iend = istart + len(list_list_pair_ex_space[iCSF_group])
        list_UCSF_subspace_start_end.append([istart, iend])
        istart = iend

    _, __, list_list_refCSF, list_list_Uext_avo_CSF = make_Uvec_full(
        list_list_ia, list_list_theta, False, list_list_genmat, list_UCSF_subspace_start_end,
        [[a] for a in list_sym_CSF_vec], list_list_pair_ex_space, debug=False)

    assert len(list_list_refCSF) == len(list_list_Uext_avo_CSF)

    # Accumulate all list_Uext_CSFs
    list_Uext_CSFs = []
    for item in list_list_Uext_avo_CSF:
        list_Uext_CSFs += item

    return list_Uext_CSFs if not return_thetas else (list_Uext_CSFs, list_list_theta)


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
        return [csf]

    probabilities = abs(np.array(csf[2]))**2
    assert np.isclose(np.sum(probabilities), 1)

    if method == "honest":
        if rng is None:
            rng = np.random.default_rng()
        samples = rng.choice(probabilities.shape[0], n_shots, p=probabilities)
    elif method == "pick_top":
        if n_shots == 1:
            samples = np.array([np.argmax(probabilities)])
        else:
            qty_unique = sqd.expected_unique(probabilities, n_shots)
            samples = np.argsort(probabilities)[-qty_unique:]
    else:
        raise ValueError("sampling method")

    unique_samples = np.unique(samples)

    sampled_sds = []
    for sample_index in unique_samples:
        sampled_sds.append([[csf[0][sample_index]],
                            [csf[1][sample_index]],
                            np.array([1.])])

    if len(unique_samples) == 1:
        return sampled_sds
    else:
        return sampled_sds


def pretty_print_SD(sd: np.array):
    if sd.shape[0] % 2 != 0:
        raise ValueError("a Slater determinant must have an even number of spin-orbitals")
    s = []
    for i in range(sd.shape[0] // 2):
        if sd[2 * i] == 1 and sd[2 * i + 1] == 1:
            s.append("*")
        elif (sd[2 * i] == 1 and sd[2 * i + 1] == 0):
            s.append("^")
        elif (sd[2 * i] == 0 and sd[2 * i + 1] == 1):
            s.append("v")
        else:
            s.append("_")
    print("".join(s))


def seniority(sd: np.array):
    if sd.shape[0] % 2 != 0:
        raise ValueError("a Slater determinant must have an even number of spin-orbitals")
    s = 0
    for i in range(sd.shape[0] // 2):
        if (sd[2 * i] == 1 and sd[2 * i + 1] == 0):
            s += 1
        elif (sd[2 * i] == 0 and sd[2 * i + 1] == 1):
            s += 1
    return s

def spinorb_to_ab_bitstrings(sd):
    """Convert full spin–orbital occupation vector (len=2*norb)
    to (α_int, β_int) bitstrings for PySCF FCI."""
    norb = len(sd) // 2
    occ_a = sd[0::2]  # even indices → alpha orbitals
    occ_b = sd[1::2]  # odd indices  → beta orbitals
    # Convert to bitstrings (LSB = orbital 0)
    mask = (1 << np.arange(norb, dtype=np.uint64)) # np arrange creates [0, 1, 2, ..., norb-1], and 1<< does bitshift, so we get [1, 2, 4, 8, ..., 2**(norb-1)]
    return int(mask @ occ_a), int(mask @ occ_b)

def ab_bitstrings_to_spinorb(a_str, b_str, norb):
    """Convert (α_int, β_int) bitstrings back to full spin–orbital occupation vector."""
    occ_a = np.array([(a_str >> i) & 1 for i in range(norb)], dtype=int) # for each orbital i, check if the i-th bit is set in a_str; if yes, occ_a[i] = 1, else 0
    occ_b = np.array([(b_str >> i) & 1 for i in range(norb)], dtype=int)
    sd = np.empty(2 * norb, dtype=int)
    sd[0::2] = occ_a
    sd[1::2] = occ_b
    return sd

def validate_arguments(args):
    """Validate command-line arguments."""
    if args.sample_only and args.sample_output is None:
        raise ValueError("--sample_only requires --sample_output")
    if args.read_only and args.read_from is None:
        raise ValueError("--read_only requires --read_from")
    if args.read_only and args.sample_only:
        raise ValueError("Cannot use both --read_only and --sample_only")
    
def write_sampled_sds(unique_sds, output_file):
    """Write sampled Slater determinants to file."""
    print(f"Writing {len(unique_sds)} unique sampled SDs to {output_file}")
    with open(output_file, "w") as f:
        for sd in unique_sds:
            np.savetxt(f, sd[0][0].reshape(1, -1), fmt='%.1f')

def read_sds_from_file(input_file):
    """Read Slater determinants from file.
    
    Expected format: one SD per line as array:
    [1. 1. 1. 1. 1. 1. 0. 0. 0. 0.]
    """
    unique_sds = []
    with open(input_file, "r") as f:
        for line in f:
            sd_str = line.strip()
            sd_array = np.fromstring(sd_str.strip("[]"), sep=" ")
            unique_sds.append([[sd_array], [int(np.sum(sd_array))], np.array([1.])])
    return unique_sds

def load_molecular_data(input_file):
    """Load and convert FCIDUMP data."""
    fcidump_data = pyscf.tools.fcidump.read(input_file)
    Enuc, obt_spatial, tbt_spatial, orbene, nelec = fcidump_to_utilcsf(fcidump_data)
    obt = obt_phys_spatial_to_spin(obt_spatial)
    tbt = tbt_phys_spatial_to_spin(tbt_spatial)
    return fcidump_data, Enuc, obt, tbt, orbene, nelec, obt_spatial


def make_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument("input", help="Path to the input file (FCIDUMP format as written by PySCF)")
    # parser.add_argument("input_fcidump", help="Path to the input FCIDUMP file")
    parser.add_argument("lowest_mo_csf", help="Lowest active MO for creating CSFs", type=int)
    parser.add_argument("highest_mo_csf", help="Highest active MO for creating CSFs", type=int)
    parser.add_argument("lowest_mo_ucsf",
                        help="Lowest active MO for pair excitations", type=int)
    parser.add_argument("highest_mo_ucsf",
                        help="Highest active MO for pair excitations", type=int)
    parser.add_argument("--mp2_ampld_thrsh", help="Threshold for removing pair exc", type=float,
                        default=0.)
    parser.add_argument("--nparal", help="Number of parallel processes", default=2, type=int)
    parser.add_argument("--shots", help="Number of measurements",
                        type=int, default=1000)
    parser.add_argument("--max_seniority", help="Maximum seniority of CSFs",
                        type=int, default=4)
    parser.add_argument("--seed", help="RNG seed",
                        type=int, default=None)
    parser.add_argument("--no_pairs", help="skip making UCSFs and sample from CSFs instead",
                        action="store_true")
    parser.add_argument("--split_spins", help="treat alpha and beta configurations separately",
                        action="store_true")
    parser.add_argument("--enrich_samples",
                        help="use known symmetries to supplement the sample Slater determinats",
                        action="store_true")
    parser.add_argument("--avo", help="use variationally optimized states for sampling",
                        action="store_true")

    # just sample: don't diagonalize and solve for energy or anything like that; only produce samples from CSFs/UCSFs
    # for this option, we would also need to specify the file to dump the sampled SDs to
    parser.add_argument("--sample_only", help="Only sample from CSFs/UCSFs without diagonalization",
                        action="store_true")
    parser.add_argument("--sample_output", help="File to dump the sampled Slater determinants",
                        type=str, default=None)

    # read only: read Slater determinants from a file instead of sampling from CSFs/UCSFs
    parser.add_argument("--read_only", help="Read Slater determinants from a file instead of sampling",
                        action="store_true")
    parser.add_argument("--read_from", help="File to read Slater determinants from",
                        type=str, default=None)
    return parser
    
if __name__=="__main__":
    parser = make_parser()

    args = parser.parse_args()
    validate_arguments(args)

    lowest_mo_csf = args.lowest_mo_csf # lowest active MO
    highest_mo_csf = args.highest_mo_csf # highest active MO
    mp2_ampld_thrsh = args.mp2_ampld_thrsh # threshold to remove small amps, use 0.00
    nparal = args.nparal # number of parallel processes to use, use 2
    lowest_mo_ucsf = args.lowest_mo_ucsf
    highest_mo_ucsf = args.highest_mo_ucsf

    fcidump_data, Enuc, obt, tbt, orbene, nelec, obt_spatial = load_molecular_data(args.input)
    
    if not args.read_only:
        all_sampled_sds = []
        rng = np.random.default_rng(args.seed)

        list_CSF, list_SOMO_DMO = CSFs(obt_spatial.shape[0], nelec,
                                        lowest_mo_csf, 
                                        highest_mo_csf, 
                                        args.max_seniority,
                                        l_pair_ex=False)

        unique_somo_dmo_sets = set()
        filtered_CSFs = []
        filtered_SOMO_DMO = []
        for i, somo_dmo in enumerate(list_SOMO_DMO):
            if (somo_dmo[0], somo_dmo[1]) not in unique_somo_dmo_sets:
                unique_somo_dmo_sets.add((somo_dmo[0], somo_dmo[1]))
                filtered_CSFs.append(list_CSF[i])
                filtered_SOMO_DMO.append(somo_dmo)

        if args.no_pairs:

            if args.shots / len(filtered_CSFs) < 1:
                raise ValueError("Fewer shots than CSFs to sample from")
            for csf in filtered_CSFs:
                sampled_sds = sample_from_csf(csf, n_shots=args.shots // len(filtered_CSFs),
                                            method="honest", rng=rng)
                all_sampled_sds += sampled_sds
        else:
            excluded_mo = list(range(lowest_mo_ucsf)) + list(range(highest_mo_ucsf + 1, obt_spatial.shape[0]))

            if args.avo:
                ucsfs = ucsfs_from_avo(filtered_CSFs, lowest_mo_csf,
                                    highest_mo_csf, Enuc, obt, tbt, orbene,
                                    mp2_ampld_thrsh, nparal)
            else:
                ucsfs = UCSFs_from_mp2(filtered_CSFs, filtered_SOMO_DMO, lowest_mo_csf,
                                    highest_mo_csf, Enuc, obt, tbt, orbene,
                                    mp2_ampld_thrsh, nparal, excluded_mo)

            print("Qty of UCSFs", len(ucsfs))
            if args.shots / len(ucsfs) < 1:
                raise ValueError("Fewer shots than UCSFs")
            for ucsf in ucsfs:
                sampled_sds = sample_from_csf(ucsf, n_shots=args.shots // len(ucsfs),
                                            method="honest", rng=rng)
                all_sampled_sds += sampled_sds

        if args.enrich_samples:
            all_sampled_sds_enriched = []
            for sampled_sd in all_sampled_sds:
                enriched_sample = check_and_enrich_ucsf(sampled_sd)
                all_sampled_sds_enriched.extend(enriched_sample)
            all_sampled_sds = all_sampled_sds_enriched

        unique_sd_indices = set()
        unique_sds = []
        seniorities = []

        print("===== unique SDs ======") # flashy signals makes parsing easier
        for i, sd in enumerate(all_sampled_sds):
            if sd[1][0] not in unique_sd_indices:
                unique_sds.append(sd)
                unique_sd_indices.add(sd[1][0])
                seniorities.append(seniority(sd[0][0]))

        seniorities = np.array(seniorities, dtype="int32")
        print("Seniority = 0: ", len(np.where(seniorities == 0)[0]))
        print("Seniority = 2: ", len(np.where(seniorities == 2)[0]))
        print("Seniority = 4: ", len(np.where(seniorities == 4)[0]))
        print("Seniority = 6: ", len(np.where(seniorities == 6)[0]))
        print("Total", len(unique_sds))
        print("="*20)

        if args.sample_only:
            write_sampled_sds(unique_sds, args.sample_output)
            exit(0)
    else:
        unique_sds = read_sds_from_file(args.read_from)
        print("===== unique SDs ======") # flashy signals makes parsing easier
        print("Total", len(unique_sds))
        print("="*20)
    
    # Now we have unique_sds either from sampling or from reading a file
    if not args.split_spins:
        ham = pyci.hamiltonian(args.input)
        occs = (fcidump_data["NELEC"] // 2, fcidump_data["NELEC"] - fcidump_data["NELEC"] // 2)
        wfn = pyci.fullci_wfn(ham.nbasis, *occs)
        for sd in unique_sds:
            a_str, b_str = spinorb_to_ab_bitstrings(sd[0][0])
            wfn.add_det([a_str, b_str])

        op = pyci.sparse_op(ham, wfn)
        e_vals, e_vecs5 = op.solve(n=1, tol=1.0e-9)
        print(f"Number of determinants: {len(wfn)}")
        print(e_vals[0])
    else:
        myci = pyscf.fci.selected_ci.SelectedCI()
        ci_strs_a = set()
        ci_strs_b = set()
        for sd in unique_sds:
            a_str, b_str = spinorb_to_ab_bitstrings(sd[0][0])
            ci_strs_a.add(a_str)
            ci_strs_b.add(b_str)

        ci_strs_a = sorted(list(ci_strs_a))   # PySCF doesn't explain it, but apparently something
        ci_strs_b = sorted(list(ci_strs_b))   # bad happens if you have non-unique dets plus you have to sort them
        print("unique single-spin SDs")
        print(len(ci_strs_a), len(ci_strs_b))
        print("Total", len(ci_strs_a) * len(ci_strs_b))
        print("*"*20)

        eri = pyscf.ao2mo.restore(1, fcidump_data["H2"], obt_spatial.shape[0])
        w = pyscf.fci.selected_ci.kernel_fixed_space(myci, fcidump_data["H1"],
                                                     eri,
                                                     obt_spatial.shape[0], nelec,
                                                     (ci_strs_a, ci_strs_b),
                                                     ecore=fcidump_data["ECORE"])
        print(w[0])
