import os
import csv
import time
import sqd
import argparse
import pyscf
import pyscf.fci
import pyscf.tools
import pyscf.ao2mo
import sys
import pyci
import warnings
from typing import Dict, List, Tuple, Optional, Union, Any
from collections import Counter
from scipy.sparse import SparseEfficiencyWarning

warnings.filterwarnings("ignore", category=SparseEfficiencyWarning)

sys.path.append('../')
from utilcsf import *
from select_ia_pairs_avo_parallel import select_ia_pairs_AVO_1by1_parallel as select_ia_pairs_AVO_1by1
from select_ia_pairs_parallel import pair_excitation_spaces_in_order, pairs_with_pair_excited_csfs
from ucsf_pair_excitation_orders import (
    DEFAULT_UCSF_PAIR_EXCITATION_ORDER,
    ORDERS_FROM_THE_SECTOR_ALONE,
    ORDERS_NEEDING_ANGLE_REFERENCE,
    ORDERS_NEEDING_SEED,
    UCSF_PAIR_EXCITATION_ORDERS,
    ordered_pairs,
)
from notebooks.utils_comparing_prob_dist import FCIAnalyzer
from fcidump_orbene import fcidump_to_utilcsf as _fcidump_to_utilcsf_fixed
from csf_ucsf_cache import (
    csf_cache_key,
    ucsf_cache_key,
    save_entries as cache_save_entries,
    load_entries as cache_load_entries,
    load_theta_summary as cache_load_theta_summary,
    file_fingerprint as cache_file_fingerprint,
)
import per_csf_thetas
import open_shell_sectors
from psi0_referenced_angles import read_pair_selection, stamped_pair_selection, write_pair_selection
from sector_states_at_admission import SectorStatesAtAdmission
from en_csf_angle_options import (
    ADMISSION_SCORER_INDEPENDENT_OF_ANGLES,
    DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE,
    DEFAULT_EN_CSF_ANGLE_DONOR_SOURCE,
    DEFAULT_EN_CSF_ANGLE_REFERENCE,
    EN_CSF_ANGLE_CAP_MAGNITUDES,
    EN_CSF_ANGLE_DONOR_SOURCES,
    EN_CSF_ANGLE_REFERENCES,
    en_csf_angle_file_infix,
    en_csf_angle_option_errors,
)
from csf_span_screen import screen_csfs
from utils_sample_reallocation_optimized import (
    adaptive_sample,
    _round_schedule,
    ReoptScorerArgs,
    make_en_scorer,
    make_uniform_scorer,
    make_en_bandit_loo_scorer,
    make_en_bandit_block_scorer,
    make_en_bandit_loo_goodturing_scorer,
    make_en_config_scorer,
    make_residual_norm_scorer,
    make_pyci_diagonalizer,
    ground_state,
    SCORERS_BLIND_TO_NEVER_SAMPLED_STATES,
    SECTOR_ADMISSION_SCORERS,
    SECTOR_ADMISSION_FILE_TOKENS,
    _spinorb_to_ab,
    active_sectors_by_round,
    open_shell_masks,
)
from orbital_rotation_utils import run_rotation_and_report

# --split_spins: Davidson iteration cap of the pyscf SelectedCI solve (pyscf default 100; bug ledger R-38), and its number of
# roots: the lowest is kept, since a sampled alpha x beta product space can have two lowest roots a fraction of a mHa apart,
# where a one-root Davidson does not converge (as standard_sqd.py)
SPLIT_SPIN_DAVIDSON_MAX_CYCLE = 1000
SPLIT_SPIN_DAVIDSON_NROOTS = 8

# Total spin S of the target state: the CSFs are built with it and --enforce_spin_symmetry makes every diagonalization (the
# adaptive rounds' and the final one) return its lowest state. Only 0 is implemented: every determinant space is M_s = 0
# (NELEC // 2 alpha electrons) and the spin-targeted solve is H + lambda S^2.
TOTAL_SPIN = 0

def _sd_to_decimal(sd_array: np.ndarray) -> int:
    """Convert a binary spin-orbital occupation vector to a unique integer.

    The key is the big-endian integer of the INTERLEAVED occupation vector (a0 b0 a1 b1 ...),
    i.e. int("".join(bits), 2). That is the convention every other producer of sd[1][0] uses:
    utils_ferm.get_on_idx (the sampling path) and utilcsf.check_and_enrich_ucsf (the partners it
    creates). main() deduplicates the read SDs and their enrichment together on this key, so all of
    them must agree; with a different packing (this function used to return
    (alpha_str << norb) | beta_str) two DIFFERENT determinants could share a key and one was
    silently dropped, while the same determinant reached through both routes kept two keys.

    Python integers, so any number of spin-orbitals is fine.

    Args:
        sd_array: 1-D binary occupation vector of length 2*norb.

    Returns:
        A non-negative integer that uniquely identifies this determinant.
    """
    return int("".join(str(int(x)) for x in sd_array), 2)
 

def _resolve_sidecar_path(input_file: str, mo_energy_file: Optional[str]) -> Optional[str]:
    """Return an existing sidecar .npy path, or None.

    Accepts both dataset conventions:
      '<FCIDUMP_name>_mo_energy.npy'  (N2: _FCIDUMP retained)
      '<base>_mo_energy.npy'          (Fe2S2: _FCIDUMP stripped)
    An explicit --mo_energy_file always wins.
    """
    if mo_energy_file is not None:
        return mo_energy_file
    stripped: str = input_file.replace("_FCIDUMP", "").strip()
    candidates: List[str] = [
        f"{input_file}_mo_energy.npy",  # retains _FCIDUMP (N2)
        f"{stripped}_mo_energy.npy",    # strips  _FCIDUMP (Fe2S2)
    ]
    return next((c for c in candidates if os.path.exists(c)), None)

def fcidump_to_utilcsf(dump_data: dict):
    """DEPRECATED HF reconstruction, used only by --orbene_source broken (an A/B comparison); load_molecular_data
    otherwise resolves orbital energies via fcidump_orbene. Its orbital energies are wrong for open-shell/active-space
    FCIDUMPs (see fcidump_orbene.py)."""
    g = pyscf.ao2mo.restore(1, dump_data["H2"], dump_data["NORB"])
    g_transformed = 0.5 * g.transpose(0, 2, 3, 1)
    g_pqii_pop = g[:, :, :dump_data["NELEC"] // 2, :dump_data["NELEC"] // 2]
    g_piiq_pop = g[:, :dump_data["NELEC"] // 2, :dump_data["NELEC"] // 2, :]
    V = 2 * np.einsum("prqq -> pr", g_pqii_pop) - np.einsum("pqqr -> pr", g_piiq_pop)
    fock_mo = dump_data["H1"] + V

    return dump_data["ECORE"], dump_data["H1"], g_transformed, np.diag(fock_mo), dump_data["NELEC"]

def CSFs(n_spatialmo, nelec, actmo_start, actmo_end, max_seniority, l_pair_ex=False, debug=False,
         lazy_eval_of_pair_excitations=True, l_single_spin_coupling=False,
         seniorities: Optional[List[int]] = None) -> tuple[list, list]:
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
        Maximum seniority (number of unpaired electrons allowed). Ignored if
        `seniorities` is given.
    l_pair_ex : bool
        Whether to allow pair excitations within CAS.
    l_single_spin_coupling : bool
        If True, only one canonical genealogically-coupled CSF is generated per
        SOMO/DMO orbital-occupation pattern, instead of all Catalan-related f(s)
        spin-coupling prototypes. See `generate_CASCI_space`.
    seniorities : list[int], optional
        Explicit target seniorities to generate. When given, overrides
        `max_seniority`'s contiguous `range(0, max_seniority+1, 2)` behavior,
        allowing e.g. only seniority 10 to be generated without also generating
        0, 2, 4, 6, 8.

    Returns
    -------
    list_CSF : list
        List of CSF states.
    list_SOMO_DMO : list
        Corresponding SOMO/DMO lists.
    """
    nactorb = actmo_end - actmo_start + 1
    nelact = nelec - (actmo_start * 2)
    S_by2 = int(2 * TOTAL_SPIN)
    target_seniorities = list(seniorities) if seniorities is not None else list(range(0, max_seniority + 1, 2))

    if nelact < 0 or nelact > 2 * nactorb: # RRF
        raise ValueError(f'Computed nelact={nelact} inconsistent with nactorb={nactorb}. '
                        'Check actmo_start/actmo_end and whether indices are 0-based.')


    list_CSF, list_SOMO_DMO = generate_CASCI_space(
                                                Norb_total=n_spatialmo,
                                                Nel_total=nelec,
                                                Nactorb=nactorb,
                                                Nactel=nelact,
                                                S_by2=S_by2,
                                                list_seniority=target_seniorities,
                                                l_pair_ex=l_pair_ex,
                                                l_single_spin_coupling=l_single_spin_coupling,
                                                debug=debug
                                            )
    return list_CSF, list_SOMO_DMO



def _pad_selection_rows(list_CSF, list_list_ia, list_list_theta, tier):
    """Widen (sen, i, a, theta) rows to the full 15-field schema.

    Every source -- mp2, en, en-csf and avo -- emits the same 15 fields so the
    exported CSVs can be concatenated and compared directly (see
    write_csf_pair_selection). Only en-csf can fill c1/c2, their reasons, and
    the four energy columns; the others pad those with None and carry `tier`
    as a constant. occ_csf/occ_csf_ia are cheap for every source (pure
    occupation-pattern bookkeeping, no Hamiltonian matrix elements), so they
    are filled here too -- occ_csf_ia via a plain i->a flip of occ_csf,
    since no CSF_ia object is otherwise built on this path.
    """
    rows = []
    for idx, (pair_groups, thetas) in enumerate(zip(list_list_ia, list_list_theta)):
        CSF = list_CSF[idx]
        sen = seniority(CSF[0][0])
        occ = per_csf_thetas.csf_spatial_occupation(CSF)
        occ_csf = per_csf_thetas.occ_string(occ)
        for pair_group, theta in zip(pair_groups, thetas):
            i, a = pair_group[0]
            if per_csf_thetas.pair_is_applicable(occ, i, a):
                occ_ia = occ.copy()
                occ_ia[i], occ_ia[a] = 0, 2
                occ_csf_ia = per_csf_thetas.occ_string(occ_ia)
            else:
                occ_csf_ia = None
            rows.append((sen, i, a, theta,
                         None, None, None, None, tier,
                         None, None, None, None,
                         occ_csf, occ_csf_ia))
    return rows


def compute_pair_selection(list_CSF, list_SOMO_DMO, actmo_start, actmo_end, Enuc, obt, tbt, orbene, mp2_ampld_thrsh,
                           nparal, excluded_mo=(), l_include_ia_in_CAS=True, pair_amplitude_source="mp2",
                           onvec_ref=None, ucsf_pair_excitation_order=DEFAULT_UCSF_PAIR_EXCITATION_ORDER,
                           ucsf_pair_excitation_order_seed=None, fcidump_path=None, nelec=None, psi_ref=None,
                           fermi_level_distance_in_any_frame=False):
    """The half of UCSFs_from_pair_amplitudes that does not depend on the angles' reference: the (i,a) pair pool and, per
    CSF, the selected pairs, their generator matrices, the pair-excitation spaces and their offsets. It is the expensive
    half (the 14o warm-ups spend nearly all their time here).

    ``ucsf_pair_excitation_order`` (main.py --ucsf_pair_excitation_order, ucsf_pair_excitation_orders.py): the order of each
    CSF's pairs. The default is select_ia_pairs_parallel's energy loop, unchanged; every other order keeps the same pairs
    (pairs_with_pair_excited_csfs) and needs ``fcidump_path`` and ``nelec`` (PyCI elements), the seed for uniform_random and
    psi_ref for two_state_lowering_vs_angle_reference. Their record (per-pair keys, timings) is the result's
    ``pair_order_record``."""
    # ia pairs: i (hole) ranges 0..actmo_end, a (particle) ranges actmo_start..nmo-1,
    # i<a only. See prepare_mp2_amplitudes_actmo's / prepare_en_amplitudes_actmo's
    # own docstrings for what "hole"/"particle" mean for each pair_amplitude_source.
    list_act_orb = list(range(actmo_start, actmo_end + 1))

    sorted_mp2_ampld, sorted_ia_pair, sorted_mp2_Ecorr = prepare_grouped_ia_pair_amplitudes(
        pair_amplitude_source, actmo_start, actmo_end, Enuc, obt, tbt, orbene,
        onvec_ref, mp2_ampld_thrsh, list_act_orb)

    group_mp2_ampld, group_mp2_iapair, group_mp2_Ecorr = group_mp2_amplitudes(
        sorted_mp2_ampld,sorted_ia_pair,sorted_mp2_Ecorr,l_no_groupping=True)


    pair_order_record = None
    if ucsf_pair_excitation_order == DEFAULT_UCSF_PAIR_EXCITATION_ORDER:
        # list_ex_space = copy.deepcopy(list_CSF)
        list_list_pair_ex_space, list_list_ia, list_list_genmat, list_sym_CSF_vec = \
            select_ia_pairs_for_CSF_E0_with_sym_CSF(list_CSF, list_SOMO_DMO,
                                                    group_mp2_iapair, Enuc, obt,
                                                    tbt, l_include_ia_in_CAS,
                                                    actmo_start, actmo_end,
                                                    False, list_sym_sign=[], Ethrsh=0.0,
                                                    list_mo_exclud=excluded_mo, nparal=nparal,
                                                    debug=False)
    else:
        if ucsf_pair_excitation_order == "fermi_level_distance":
            # an orbital-index distance is an energy distance only where the index is an energy order (the HF frame)
            window_energies = np.asarray(orbene, dtype=float)[actmo_start:actmo_end + 1]
            if not fermi_level_distance_in_any_frame and not np.all(np.diff(window_energies) >= 0):
                raise ValueError("--ucsf_pair_excitation_order fermi_level_distance needs orbital energies that ascend over the "
                                 f"CSF window [{actmo_start}, {actmo_end}] (the HF frame); got {window_energies}")
        list_list_ia, list_list_extra_CSF = pairs_with_pair_excited_csfs(
            list_CSF, group_mp2_iapair, actmo_start, actmo_end, list_mo_exclud=excluded_mo, nparal=nparal)
        list_list_ia, pair_order_record = ordered_pairs(
            ucsf_pair_excitation_order, list_CSF, list_SOMO_DMO, list_list_ia, list_list_extra_CSF, fcidump_path, nelec,
            actmo_start, actmo_end, seed=ucsf_pair_excitation_order_seed, psi_ref=psi_ref)
        del list_list_extra_CSF
        list_list_pair_ex_space, list_list_genmat, list_sym_CSF_vec = pair_excitation_spaces_in_order(
            list_CSF, list_list_ia, nparal=nparal)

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

    selection = dict(list_CSF=list_CSF, sorted_ampld=sorted_mp2_ampld, sorted_ia=sorted_ia_pair, sorted_ecorr=sorted_mp2_Ecorr,
                     pair_ex_space=list_list_pair_ex_space, list_list_ia=list_list_ia, list_list_genmat=list_list_genmat,
                     sym_CSF_vec=list_sym_CSF_vec, start_end=list_UCSF_subspace_start_end)
    if pair_order_record is not None:      # only for a non-default order, so default selections are unchanged
        selection["pair_order_record"] = pair_order_record
    return selection


def en_csf_reference_state(theta_ref_hf, theta_ref_seniority, n_spatialmo, nelec, actmo_start, actmo_end, Enuc, obt, tbt,
                           nparal):
    """The fixed reference (psi_ref, psi_ref_info) of the en-csf angles: the HF determinant (--theta_ref_hf) or the
    ground state of one seniority sector (--theta_ref_seniority)."""
    if theta_ref_hf:
        return per_csf_thetas.build_hf_reference_state(n_spatialmo=n_spatialmo, nelec=nelec, actmo_start=actmo_start,
                                                       actmo_end=actmo_end, Enuc=Enuc, obt=obt, tbt=tbt)
    return per_csf_thetas.build_seniority_reference_state(n_spatialmo=n_spatialmo, nelec=nelec, actmo_start=actmo_start,
                                                          actmo_end=actmo_end, seniority=theta_ref_seniority, Enuc=Enuc,
                                                          obt=obt, tbt=tbt, nparal=nparal)


def UCSFs_from_pair_amplitudes(list_CSF,
                               list_SOMO_DMO, 
                               actmo_start, 
                               actmo_end,
                               Enuc, obt, tbt, orbene, mp2_ampld_thrsh, nparal, excluded_mo=(),
                               l_include_ia_in_CAS=True, 
                               pair_amplitude_source="mp2", 
                               onvec_ref=None,
                               return_pair_diagnostics=False,
                               return_theta_summary=False,
                               psi_ref=None, psi_ref_info=None,
                               n_spatialmo=None, nelec=None,
                               supplement_en_by_mp2=False,
                               pair_selection_out=None,
                               pair_selection=None,
                               angle_cap=None,
                               ucsf_pair_excitation_order=DEFAULT_UCSF_PAIR_EXCITATION_ORDER,
                               ucsf_pair_excitation_order_seed=None,
                               fcidump_path=None,
                               fermi_level_distance_in_any_frame=False):
    """``pair_selection_out``: a dict to receive compute_pair_selection's result (the reference-independent half; main
    keeps it in the UCSF cache entry for en-csf). ``pair_selection``: that result, computed before for the same
    ``list_CSF`` (e.g. kept in an older cache entry), used instead of computing it. ``angle_cap``: the en-csf angle cap,
    radians (per_csf_thetas.compute_per_csf_thetas; None: pi/4). ``ucsf_pair_excitation_order``, its seed and
    ``fcidump_path``: compute_pair_selection's."""
    if pair_selection is None:
        pair_selection = compute_pair_selection(list_CSF, list_SOMO_DMO, actmo_start, actmo_end, Enuc, obt, tbt, orbene,
                                                mp2_ampld_thrsh, nparal, excluded_mo=excluded_mo,
                                                l_include_ia_in_CAS=l_include_ia_in_CAS,
                                                pair_amplitude_source=pair_amplitude_source, onvec_ref=onvec_ref,
                                                ucsf_pair_excitation_order=ucsf_pair_excitation_order,
                                                ucsf_pair_excitation_order_seed=ucsf_pair_excitation_order_seed,
                                                fcidump_path=fcidump_path, nelec=nelec, psi_ref=psi_ref,
                                                fermi_level_distance_in_any_frame=fermi_level_distance_in_any_frame)
    elif len(pair_selection["list_list_ia"]) != len(list_CSF):
        raise ValueError(f"the given pair selection is for {len(pair_selection['list_list_ia'])} CSFs, not {len(list_CSF)}")
    if pair_selection_out is not None:
        pair_selection_out.update(pair_selection)
    sorted_mp2_ampld, sorted_ia_pair = pair_selection["sorted_ampld"], pair_selection["sorted_ia"]
    sorted_mp2_Ecorr = pair_selection["sorted_ecorr"]
    list_list_pair_ex_space, list_list_ia = pair_selection["pair_ex_space"], pair_selection["list_list_ia"]
    list_list_genmat, list_sym_CSF_vec = pair_selection["list_list_genmat"], pair_selection["sym_CSF_vec"]
    list_UCSF_subspace_start_end = pair_selection["start_end"]

    # Get the excited CSFs within CAS
    # list_list_pairex_CSF_vec, garbage = pick_pairex_within_CAS(
    #     list_list_pair_ex_space, list_sym_CSF_vec,
    #     actmo_start, actmo_end, False, Enuc, obt,
    #     tbt, nparal)

    # Assign the rotation angle for every selected (CSF, i, a).
    theta_summary = None
    theta_rows = None
    if pair_amplitude_source == "en-csf":
        # Per-CSF perturbative angles (see per_csf_thetas.py). Unlike the
        # pool path below, theta depends on WHICH CSF is being dressed, not
        # only on (i,a).
        if psi_ref is None or psi_ref_info is None:
            raise ValueError(
                "pair_amplitude_source='en-csf' requires psi_ref/psi_ref_info "
                "(build them with per_csf_thetas.build_seniority_reference_state)")
        pool_lookup = {tuple(pair): ampld
                       for pair, ampld in zip(sorted_ia_pair, sorted_mp2_ampld)}
        list_list_mp2_ampld_for_Uext, theta_summary, theta_rows = \
            per_csf_thetas.compute_per_csf_thetas(
                list_CSF=list_CSF, list_list_ia=list_list_ia,
                psi_ref=psi_ref, ref_info=psi_ref_info,
                Enuc=Enuc, obt=obt, tbt=tbt,
                n_spatialmo=n_spatialmo, nelec=nelec,
                actmo_start=actmo_start, actmo_end=actmo_end,
                pool_lookup=pool_lookup, nparal=nparal,
                want_rows=return_pair_diagnostics,
                supplement_en_by_mp2=supplement_en_by_mp2, angle_cap=angle_cap)
        for iref in range(len(list_list_ia)):
            assert len(list_list_mp2_ampld_for_Uext[iref]) == len(list_list_genmat[iref])
    else:
        # Get the mp2 amplitudes for the external ia pairs
        list_list_mp2_ampld_for_Uext = []
        for iref in range(len(list_list_ia)):
            assert len(list_list_ia[iref]) == len(list_list_genmat[iref])
            list_mp2_ampld_for_Uext = []
            for ia_pairs in list_list_ia[iref]:
                # With l_no_groupping=True each group is a singleton, so this
                # picks the (only) pair's amplitude.  If grouping is ever enabled,
                # this needs to become an aggregation (e.g. max, sum, or list).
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

    # return_theta_summary and return_pair_diagnostics are independent opt-ins,
    # each appending one more element to a FLAT return tuple -- the same
    # convention ucsfs_from_avo documents, so a caller passing both never has
    # to guess whether it is unpacking once or twice. With neither set (the
    # default), this preserves the original bare list_Uext_CSFs return exactly.
    outputs = [list_Uext_CSFs]
    if return_theta_summary:
        outputs.append(theta_summary)
    if return_pair_diagnostics:
        # Debug/investigative export (see --export_pair_amplitudes): the global
        # (i,a,ampld,ecorr) pool, plus which pairs got selected for each CSF and
        # the theta actually used to build it -- both discarded after this point
        # in the normal path, so callers that want to inspect them must opt in.
        pool_rows = list(zip(sorted_ia_pair, sorted_mp2_ampld, sorted_mp2_Ecorr))
        if theta_rows is not None:
            selection_rows = theta_rows
        else:
            selection_rows = _pad_selection_rows(
                list_CSF, list_list_ia, list_list_mp2_ampld_for_Uext,
                per_csf_thetas.TIER_POOL)
        outputs.append((pool_rows, selection_rows))

    return outputs[0] if len(outputs) == 1 else tuple(outputs)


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
                   return_thetas=False,
                   pair_amplitude_source="mp2",
                   onvec_ref=None,
                   return_pair_diagnostics=False):
    list_act_orb = list(range(actmo_start, actmo_end + 1))

    sorted_mp2_ampld, sorted_ia_pair, sorted_mp2_Ecorr = prepare_grouped_ia_pair_amplitudes(
        pair_amplitude_source, actmo_start, actmo_end, Enuc, obt, tbt, orbene,
        onvec_ref, mp2_ampld_thrsh, list_act_orb)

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

    # Both return_thetas and return_pair_diagnostics are independent opt-ins,
    # each appending one more element to a flat return tuple -- never nesting
    # one on top of the other -- so a caller passing both never has to guess
    # whether it's unpacking once or twice. With neither set (the default),
    # this preserves the original bare list_Uext_CSFs return exactly.
    outputs = [list_Uext_CSFs]
    if return_thetas:
        outputs.append(list_list_theta)
    if return_pair_diagnostics:
        # Debug/investigative export (see --export_pair_amplitudes). Mirrors
        # UCSFs_from_pair_amplitudes's diagnostics shape. Guard: when the pool
        # is empty, select_ia_pairs_AVO_1by1_parallel's early return gives flat
        # empty lists for list_list_ia/list_list_theta (not per-CSF nested
        # ones, preserved from the original implementation) -- indexing into
        # that shape as if it were per-CSF would be wrong, so skip building
        # selection_rows.
        pool_rows = list(zip(sorted_ia_pair, sorted_mp2_ampld, sorted_mp2_Ecorr))
        selection_rows = []
        if len(sorted_ia_pair) > 0:
            # Same 12-field schema as UCSFs_from_pair_amplitudes -- AVO's theta
            # comes from BFGS, not from c1/c2, so those columns stay None and
            # the tier is the constant "avo".
            selection_rows = _pad_selection_rows(
                list_CSF, list_list_ia, list_list_theta, "avo")
        outputs.append((pool_rows, selection_rows))

    return outputs[0] if len(outputs) == 1 else tuple(outputs)


def sample_from_csf(csf: List[Any], n_shots: int = 1, method: str = "honest", rng: Optional[np.random.Generator] = None,
                    flat: bool = False) -> List[List[Any]]:
    """
    Take a CSF and produce samples.

    :param csf:
    :param n_shots:
    :param method: "honest" to actually sample, "pick_top" to calculate the expected
    unique count and take that many of the top values
    :param flat: draw every determinant of the state with probability 1/n instead of |c|^2
    (--flat_sampling_within_each_state)

    Return samples in the same format as the CSFs, i.e. a triplet of
    (SD in binary, SD in decimal, [1])
    """

    if n_shots is not None and n_shots <= 0:
        return []

    if len(csf[0]) == 1:
        return [csf]

    probabilities = abs(np.array(csf[2]))**2
    assert np.isclose(np.sum(probabilities), 1)
    if flat:
        if method != "honest":
            raise ValueError("flat sampling draws honestly: pick_top has no flat form")
        probabilities = np.full(len(probabilities), 1.0 / len(probabilities))

    if method == "honest":
        if rng is None:
            rng = np.random.default_rng()
        samples = np.atleast_1d(rng.choice(probabilities.shape[0], n_shots, p=probabilities))
    elif method == "pick_top":
        if n_shots == 1:
            samples = np.array([np.argmax(probabilities)])
        else:
            qty_unique = sqd.expected_unique(probabilities, n_shots)
            samples = np.argsort(probabilities)[-qty_unique:]
    else:
        raise ValueError("sampling method")

    sampled_sds = []
    for sample_index in samples:
        sampled_sds.append([[csf[0][sample_index]],
                            [csf[1][sample_index]],
                            np.array([1.])])

    unique_samples = np.unique(samples)
    if len(unique_samples) == 1:
        return sampled_sds
    else:
        return sampled_sds


def seniority(sd: np.array) -> int:
    
    if sd.shape[0] % 2 != 0:
        raise ValueError("a Slater determinant must have an even number of spin-orbitals")
    s = 0
    for i in range(sd.shape[0] // 2):
        if (sd[2 * i] == 1 and sd[2 * i + 1] == 0):
            s += 1
        elif (sd[2 * i] == 0 and sd[2 * i + 1] == 1):
            s += 1
    return s

def spinorb_to_ab_bitstrings(sd: np.ndarray) -> Tuple[int, int]:
    """Convert full spin–orbital occupation vector (len=2*norb)
    to (α_int, β_int) bitstrings for PySCF FCI (LSB = orbital 0); the sampler's converter, so both agree."""
    return _spinorb_to_ab(np.asarray(sd))

def ab_bitstrings_to_spinorb(a_str: int, b_str: int, norb: int) -> np.ndarray:
    """Convert (α_int, β_int) bitstrings back to full spin–orbital occupation vector."""
    occ_a = np.array([(a_str >> i) & 1 for i in range(norb)], dtype=int) # for each orbital i, check if the i-th bit is set in a_str; if yes, occ_a[i] = 1, else 0
    occ_b = np.array([(b_str >> i) & 1 for i in range(norb)], dtype=int)
    sd = np.empty(2 * norb, dtype=int)
    sd[0::2] = occ_a
    sd[1::2] = occ_b
    return sd

def compute_spin_expectation(
    sds: List[np.ndarray], coeffs: np.ndarray, norb: int, neleca: int, nelecb: int,
    max_dense_elems: int = 20_000_000,
) -> Optional[Tuple[float, float]]:
    """<S^2> and <S_z> of the state diagonalized in the sampled/projected subspace.

    `sds` (spin-orbital occupation vectors) and `coeffs` must be in the same
    order (coeffs[i] is the amplitude of sds[i]) and share a single (neleca,
    nelecb) sector -- true of both main diagonalization paths (the pyci
    determinant list and the pyscf SelectedCI space).

    S^2 doesn't decompose over an arbitrary determinant subspace the way the
    energy does (S+/S- mix in determinants outside the sampled set), so this
    embeds the subspace's coefficients into a dense PySCF FCI vector (shape
    (C(norb,neleca), C(norb,nelecb)), mostly zero) and reuses
    pyscf.fci.spin_op.spin_square -- exact, and avoids re-deriving S^2's
    second-quantized cross terms by hand. That dense array is what limits
    this to modest active spaces; max_dense_elems skips (returns None) rather
    than risk exhausting memory on a large one.

    Returns (ss, multiplicity) i.e. (<S^2>, 2S+1), or None if skipped.
    """
    na = pyscf.fci.cistring.num_strings(norb, neleca)
    nb = pyscf.fci.cistring.num_strings(norb, nelecb)
    if na * nb > max_dense_elems:
        return None

    civec = np.zeros((na, nb))
    for sd, c in zip(sds, coeffs):
        a_str, b_str = spinorb_to_ab_bitstrings(sd)
        addr_a = pyscf.fci.cistring.str2addr(norb, neleca, a_str)
        addr_b = pyscf.fci.cistring.str2addr(norb, nelecb, b_str)
        civec[addr_a, addr_b] = c

    ss, multiplicity = pyscf.fci.spin_op.spin_square(civec, norb, (neleca, nelecb))
    return float(ss), float(multiplicity)

# the --adaptive_sampling_scorer values the sampling dispatch below implements
ADAPTIVE_SAMPLING_SCORERS = ("en", "en_config", "residual_norm", "uniform_sectors", "en_bandit_loo", "en_bandit_block",
                             "en_bandit_loo_goodturing")


def keep_pair_selection(directory: str, pair_selection: Dict[str, Any]) -> None:
    """write_pair_selection into a cache entry being saved; a failure (a full disk) only warns: the entry is published
    without it, and a psi_0-referenced run on it then refuses to start (main.py) instead of this run ending here."""
    try:
        write_pair_selection(directory, pair_selection)
    except OSError as error:
        print(f"[pair_selection] not kept in the UCSF cache entry ({error!r})", flush=True)


def validate_arguments(args: Any) -> None:
    """Validate command-line arguments."""
    if args.sample_only and args.sample_output is None:
        raise ValueError("--sample_only requires --sample_output")
    if args.read_only and args.read_from is None:
        raise ValueError("--read_only requires --read_from")
    if args.read_only and args.sample_only:
        raise ValueError("Cannot use both --read_only and --sample_only")
    if args.export_round_history and not args.adaptive_sampling:
        raise ValueError("--export_round_history requires --adaptive_sampling "
                          "(non-adaptive allocation has no rounds to record)")
    if args.export_subspace_ground_states and args.split_spins:
        raise NotImplementedError("--export_subspace_ground_states is not implemented for --split_spins")
    if args.export_subspace_ground_states and not (args.sample_only or args.read_only):
        raise ValueError("--export_subspace_ground_states needs --sample_only (the rounds' psi_0) or --read_only (the final state, "
                         "named after its --read_from sample file), as the sweeps' sample and post-processing calls")
    if args.enrich_between_rounds and not args.adaptive_sampling:
        raise ValueError("--enrich_between_rounds requires --adaptive_sampling "
                          "(non-adaptive sampling has no rounds; use --enrich_samples)")
    if TOTAL_SPIN != 0:
        raise NotImplementedError(f"TOTAL_SPIN = {TOTAL_SPIN}: only singlets are implemented (M_s = 0 determinant spaces, H + lambda S^2)")
    if args.enforce_spin_symmetry:
        # every spin-targeted solve needs a determinant set closed under S^2
        if args.split_spins:
            raise NotImplementedError("--enforce_spin_symmetry is not implemented for --split_spins")
        if not args.enrich_samples and not args.sample_only:
            raise ValueError("--enforce_spin_symmetry needs --enrich_samples: the final spin-targeted solve needs a spin-complete set")
        if args.adaptive_sampling and not args.read_only and not args.enrich_between_rounds:
            raise ValueError("--enforce_spin_symmetry needs --enrich_between_rounds with --adaptive_sampling: the spin-targeted "
                             "round solves need a spin-complete bag")
        if args.adaptive_sampling and not args.read_only and args.adaptive_sampling_scorer == "en_bandit_block":
            raise ValueError("--enforce_spin_symmetry is refused with en_bandit_block: its leave-out sets drop sampled "
                             "determinants but keep their spin partners, so the reduced bag is not closed under S^2")
    if (args.adaptive_sampling and not args.read_only and args.adaptive_sampling_scorer == "en_config"
            and not args.enrich_between_rounds):
        raise ValueError("--adaptive_sampling_scorer en_config needs --enrich_between_rounds: it scores whole spatial "
                         "configurations, which spin completion keeps entirely in or entirely out of the bag")
    if args.exploration != 0.0 and not args.read_only:
        # read_only post-processing of a sample written before the retirement may still carry its exploration
        raise ValueError("--exploration is retired; use --first_round_uniform_frac")
    _growth_settings = (args.initial_sectors, args.sector_step)
    if (args.first_round_uniform_frac is not None or args.gradual_sector_growth
            or any(v is not None for v in _growth_settings)) and not args.adaptive_sampling:
        raise ValueError("--first_round_uniform_frac, --gradual_sector_growth and its settings require --adaptive_sampling "
                         "(non-adaptive sampling has no rounds)")
    if args.gradual_sector_growth and args.no_pairs:
        raise ValueError("--gradual_sector_growth needs the UCSF states (it is not defined with --no_pairs)")
    if (args.sector_admission_scorer is None) != (args.sector_admission_threshold is None):
        raise ValueError("--sector_admission_scorer and --sector_admission_threshold go together")
    if args.sector_admission_scorer is not None:
        if not args.sector_admission_threshold > 0:
            raise ValueError(f"--sector_admission_threshold must be > 0, got {args.sector_admission_threshold}")
        if not args.read_only:
            # A sector's state is built when the sector is admitted (sector_states_at_admission.py), from its open-shell pattern
            # alone: nothing that needs the states, or the CSFs, of sectors not admitted yet can be combined with it.
            if args.initial_sectors is None:
                raise ValueError("--sector_admission_scorer needs --initial_sectors: the seniority sectors whose states are built "
                                 "before round 1")
            if args.sector_admission_scorer != ADMISSION_SCORER_INDEPENDENT_OF_ANGLES:
                raise ValueError(f"--sector_admission_scorer {args.sector_admission_scorer} scores a sector's state, which does "
                                 f"not exist before the sector is admitted; use {ADMISSION_SCORER_INDEPENDENT_OF_ANGLES}")
            if args.no_pairs or args.avo or args.pair_amplitude_source != "en-csf":
                raise ValueError("--sector_admission_scorer builds the admitted sectors' UCSFs with en-csf angles: it needs "
                                 "--pair_amplitude_source en-csf, without --no_pairs and --avo")
            if not EN_CSF_ANGLE_REFERENCES[args.en_csf_angle_reference].rebuilds_candidates_each_admission_round:
                raise ValueError("--sector_admission_scorer references an admitted sector's angles to the round's psi_0: it needs "
                                 "--en_csf_angle_reference previous_round_psi0 (fixed-reference angles are for runs over a fixed "
                                 "set of sectors)")
            if not EN_CSF_ANGLE_DONOR_SOURCES[args.en_csf_angle_donor_source].rebuild_admitted_candidates_only:
                raise ValueError("--sector_admission_scorer needs --en_csf_angle_donor_source round_admitted_candidates: the "
                                 "admitted sectors' states are the only ones that exist")
            if args.ucsf_pair_excitation_order not in ORDERS_FROM_THE_SECTOR_ALONE:
                raise ValueError(f"--sector_admission_scorer needs a pair order computed from the sector alone "
                                 f"(--ucsf_pair_excitation_order, one of {', '.join(ORDERS_FROM_THE_SECTOR_ALONE)}); "
                                 f"{args.ucsf_pair_excitation_order} needs the CSFs of other sectors or a reference state")
            if args.csf_span_weight_threshold is not None:
                raise ValueError("--csf_span_weight_threshold screens a list of every sector's CSF; with "
                                 "--sector_admission_scorer there is no such list")
            if (args.lowest_mo_ucsf, args.highest_mo_ucsf) != (args.lowest_mo_csf, args.highest_mo_csf):
                # a sector's determinants are counted, and its D_res summed, over one orbital window (open_shell_sectors,
                # residual_outside_bag): a pair window wider than the CSF window is not implemented there
                raise ValueError("--sector_admission_scorer needs the pair window (lowest_mo_ucsf, highest_mo_ucsf) to be the "
                                 "CSF window (lowest_mo_csf, highest_mo_csf)")
            if args.adaptive_sampling_scorer in SCORERS_BLIND_TO_NEVER_SAMPLED_STATES:
                raise ValueError(f"scorer {args.adaptive_sampling_scorer} scores never-sampled states 0, so it would never fund "
                                 "an admitted sector; it is refused with --sector_admission_scorer")
    if args.adaptive_sampling and not args.read_only and args.adaptive_sampling_scorer not in ADAPTIVE_SAMPLING_SCORERS:
        # refused here, not after the UCSFs are built (hours at 14 orbitals)
        raise ValueError(f"--adaptive_sampling needs --adaptive_sampling_scorer, one of {list(ADAPTIVE_SAMPLING_SCORERS)}; "
                         f"got {args.adaptive_sampling_scorer!r}")
    if not args.read_only:
        # a --read_only run builds no UCSFs, so the angle options have no effect there (post-processing forwards them)
        errors = en_csf_angle_option_errors(
            reference=args.en_csf_angle_reference, donor_source=args.en_csf_angle_donor_source,
            pair_amplitude_source=args.pair_amplitude_source, avo=args.avo, no_pairs=args.no_pairs,
            adaptive_sampling=args.adaptive_sampling, enforce_spin_symmetry=args.enforce_spin_symmetry,
            sector_admission_scorer=args.sector_admission_scorer, cap_magnitude=args.en_csf_angle_cap_magnitude)
        if errors:
            raise ValueError("; ".join(f"--{e}" for e in errors))
        if (EN_CSF_ANGLE_REFERENCES[args.en_csf_angle_reference].rebuilds_candidates_each_admission_round
                and args.export_pair_amplitudes):
            # the export holds the round-1 (fixed-reference) angles; the rebuilt angles are not written anywhere but the
            # round summary's rebuild_* columns, so the export would describe angles the run did not sample from
            raise ValueError(f"--export_pair_amplitudes is not implemented with --en_csf_angle_reference "
                             f"{args.en_csf_angle_reference} (it would write the fixed reference's angles)")
    if args.rotate_orbitals and args.split_spins:
        raise NotImplementedError("--rotate_orbitals is not implemented for --split_spins")
    if args.csf_span_weight_threshold is not None and args.csf_span_weight_threshold < 0:
        raise ValueError(f"--csf_span_weight_threshold must be >= 0, got {args.csf_span_weight_threshold}")
    if args.pair_amplitude_source == "en-csf" and args.avo:
        raise ValueError(
            "--avo is incompatible with --pair_amplitude_source en-csf: AVO already "
            "optimizes theta variationally per (CSF, pair) with BFGS, so a perturbative "
            "theta would only replace its initial guess -- a different experiment. Pick one.")
    if args.pair_amplitude_source == "en-csf" and args.mp2_ampld_thrsh != 0.0:
        raise ValueError(
            "--mp2_ampld_thrsh must be 0.0 with --pair_amplitude_source en-csf "
            "(pool amplitude magnitude is not a valid pruning criterion here).")
    if args.theta_ref_seniority is not None:
        if args.pair_amplitude_source != "en-csf":
            raise ValueError(
                "--theta_ref_seniority only applies to --pair_amplitude_source en-csf")
        if args.theta_ref_seniority < 0 or args.theta_ref_seniority % 2 != 0:
            raise ValueError(
                f"--theta_ref_seniority must be a non-negative even integer (singlet CSFs "
                f"only), got {args.theta_ref_seniority}")
    if args.theta_ref_hf:
        if args.pair_amplitude_source != "en-csf":
            raise ValueError(
                "--theta_ref_hf only applies to --pair_amplitude_source en-csf")
        if args.theta_ref_seniority is not None:
            raise ValueError(
                "--theta_ref_hf and --theta_ref_seniority are mutually exclusive: "
                "--theta_ref_hf replaces the diagonalized-seniority-sector psi_ref "
                "with the literal single HF/Aufbau determinant (see "
                "per_csf_thetas.build_hf_reference_state), so there is no sector to pick.")
    if args.supplement_en_by_mp2 and args.pair_amplitude_source != "en-csf":
        raise ValueError(
            "--supplement_en_by_mp2 only applies to --pair_amplitude_source en-csf")
    if args.ucsf_pair_excitation_order != DEFAULT_UCSF_PAIR_EXCITATION_ORDER:
        if args.avo or args.no_pairs:
            raise ValueError("--ucsf_pair_excitation_order orders the pair rotations of UCSFs_from_pair_amplitudes; "
                             "--avo selects its pairs itself and --no_pairs builds no UCSFs")
        if args.ucsf_pair_excitation_order in ORDERS_NEEDING_ANGLE_REFERENCE and args.pair_amplitude_source != "en-csf":
            raise ValueError(f"--ucsf_pair_excitation_order {args.ucsf_pair_excitation_order} orders against the en-csf "
                             "angle reference: it needs --pair_amplitude_source en-csf")
    if (args.ucsf_pair_excitation_order in ORDERS_NEEDING_SEED) != (args.ucsf_pair_excitation_order_seed is not None):
        raise ValueError(f"--ucsf_pair_excitation_order_seed is needed by, and only by, --ucsf_pair_excitation_order "
                         f"{', '.join(ORDERS_NEEDING_SEED)}")
    if args.fermi_level_distance_in_any_frame and args.ucsf_pair_excitation_order != "fermi_level_distance":
        raise ValueError("--fermi_level_distance_in_any_frame only applies to --ucsf_pair_excitation_order fermi_level_distance")
    if args.per_state_seeding and args.seed is None:
        raise ValueError("--per_state_seeding needs an explicit --seed")

def round_schedule_options(args, target_seniorities: Optional[List[int]], nelec: int) -> Dict[str, Any]:
    """Check the adaptive round schedule before any CSF is built; return the schedule options of adaptive_sample.

    All validation lives in utils_sample_reallocation_optimized._round_schedule; it runs here with one stand-in state
    per sector of the set this run builds (--seniorities, else 0..--max_seniority, within the CSF window), and again
    in main once the CSFs are counted. Under --gradual_sector_growth an initial sector outside that set, or a set the
    growth cannot cover in --adaptive_n_rounds rounds, is an error.
    """
    sen_window_max = per_csf_thetas.max_attainable_seniority(
        args.highest_mo_csf - args.lowest_mo_csf + 1, nelec - 2 * args.lowest_mo_csf)
    sector_universe = [s for s in (target_seniorities if target_seniorities is not None
                                   else range(0, args.max_seniority + 1, 2)) if s <= sen_window_max]
    initial_sectors = [int(x) for x in args.initial_sectors.split("-")] if args.initial_sectors is not None else None
    if args.sector_admission_scorer is not None:
        # Round 1's active states are the seed sectors'; from round 2 on every sector H connects to psi_0 is a candidate.
        phantom = sorted(set(initial_sectors) - set(sector_universe))
        if phantom:
            raise ValueError(f"initial sectors {phantom} are not among the run's seniorities {sector_universe}")
        if args.gradual_sector_growth or args.sector_step is not None:
            # accepted from commands written for the pool of states (until 2026-11-17), where growth set the envelope
            if not args.gradual_sector_growth or args.sector_step is None or active_sectors_by_round(
                    sector_universe, initial_sectors, args.sector_step, 2)[1] != frozenset(sector_universe):
                raise ValueError("with --sector_admission_scorer every sector is a candidate from round 2: a growth schedule "
                                 "that opens sectors later (--gradual_sector_growth with a --sector_step that does not reach "
                                 "every seniority in one step) is not available")
        schedule_options = dict(adaptation=args.adaptation, scorer_name=args.adaptive_sampling_scorer)
        _round_schedule(args.shots, args.adaptive_n_rounds, args.first_round_uniform_frac,
                        {s: 1 for s in initial_sectors}, sector_admission=True, **schedule_options)
        return schedule_options
    schedule_options = dict(adaptation=args.adaptation, gradual_sector_growth=args.gradual_sector_growth,
                            initial_sectors=initial_sectors, sector_step=args.sector_step,
                            scorer_name=args.adaptive_sampling_scorer)
    _round_schedule(args.shots, args.adaptive_n_rounds, args.first_round_uniform_frac,
                    {s: 1 for s in sector_universe}, **schedule_options)
    return schedule_options


def write_sampled_sds(unique_sds: List[Any], output_file: str) -> None:
    """Write sampled Slater determinants to file."""
    print(f"Writing {len(unique_sds)} unique sampled SDs to {output_file}")
    with open(output_file, "w") as f:
        for sd in unique_sds:
            np.savetxt(f, sd[0][0].reshape(1, -1), fmt='%.1f')

def read_sds_from_file(input_file: str) -> List[Any]:
    """Read Slater determinants from file, one SD per line as a flat array:
        1. 1. 1. 1. 1. 1. 0. 0. 0. 0.
    """
    unique_sds: List[Any] = []
    with open(input_file, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            sd_array: np.ndarray = np.fromstring(line.strip("[]"), sep=" ")
            unique_sds.append([[sd_array], [_sd_to_decimal(sd_array)], np.array([1.0])])
    print(f"  [read] {len(unique_sds)} SDs read")
    return unique_sds

def load_molecular_data(input_file: str,
                        mo_energy_file: str = None,
                        orbene_source: str = "auto",
                        ) -> Tuple[Any, float, np.ndarray, np.ndarray, np.ndarray, int, np.ndarray]:
    """Load and convert FCIDUMP data.

    `orbene` feeds only the MP2 pair-amplitude denominators downstream.
    `orbene_source` selects how it is obtained:
      "auto"      : the sidecar (<input>_mo_energy.npy or --mo_energy_file); raises if there is none.
      "sidecar"   : require a mean-field sidecar; correlated CASSCF energies are forbidden.
      "diag_h1"   : DEPRECATED eigenvalues of H1 (not physical orbital energies), even if a sidecar
                    exists; harmless only for en-csf / uniform angles, which never use the values.
      "broken"    : reproduce the ORIGINAL HF reconstruction (deprecated; A/B comparison only).
    (A former "recompute" choice -- an FCI-based generalized-Fock proxy -- was removed:
    it paid the same "uses exact FCI" cost as a real sidecar while measurably
    underperforming one; see fcidump_orbene.py's module docstring.)
    """
    fcidump_data = pyscf.tools.fcidump.read(input_file)

    if orbene_source == "broken":
        warnings.warn("orbene_source='broken': using the deprecated HF reconstruction "
                      "(closed-shell occupation assumptions are invalid for this system; "
                      "use only for explicit before/after comparison).")
        Enuc, obt_spatial, tbt_spatial, orbene, nelec = fcidump_to_utilcsf(fcidump_data)
    else:
        if orbene_source in ("auto", "sidecar"):
            mo_energy_file = _resolve_sidecar_path(input_file, mo_energy_file)
            if orbene_source == "sidecar" and mo_energy_file is None:
                raise FileNotFoundError(
                    f"orbene_source='sidecar' but no sidecar found (looked for "
                    f"'{input_file}_mo_energy.npy' and --mo_energy_file). Regenerate the "
                    "FCIDUMP with its matching mean-field sidecar.")
            if mo_energy_file is None and orbene_source == "auto":
                raise FileNotFoundError(
                    f"No orbital-energy sidecar found (looked for '{input_file}_mo_energy.npy'). "
                    "Declare orbene = sidecar with a file (--orbene-input), or diag_h1 explicitly "
                    "where MP2 amplitudes are not consumed (en-csf, uniform).")
        elif orbene_source == "diag_h1":
            mo_energy_file = None       # force legacy H1 eigenvalues
        else:
            raise ValueError(f"unknown orbene_source={orbene_source!r}")

        Enuc, obt_spatial, tbt_spatial, orbene, nelec = _fcidump_to_utilcsf_fixed(
            fcidump_data,
            mo_energy_file=mo_energy_file,
            verbose=True,
            source=orbene_source,
        )
    obt = obt_phys_spatial_to_spin(obt_spatial)
    tbt = tbt_phys_spatial_to_spin(tbt_spatial)
    return fcidump_data, Enuc, obt, tbt, orbene, nelec, obt_spatial

def calculate_optimal_sample_allocation(fci_state_df: Any, tagged_qsense_states: List[Tuple[Any, str]], total_shots: int, clairvoyant_cutoff: float = 1e-4) -> Dict[str, int]:
    """
    Given a DataFrame of FCI states with their probabilities and a list of tagged QSENSE states,
    calculate the optimal allocation of samples to each QSENSE state.

    This is based on the theory of optimal partition sampling for the coupon collector problem,
    where we want to maximize the bottleneck probability of collecting a set of important determinants.

    Args:
        fci_state_df (pd.DataFrame): DataFrame with FCI wavefunction, including 'probability', 'spin-up', 'spin-down'.
        tagged_qsense_states (list[tuple]): A list of (state, unique_id) tuples. Each state is expected to be
                              a list/tuple where the first element contains determinant occupation vectors.
        total_shots (int): The total number of samples to allocate.
        clairvoyant_cutoff (float): The probability threshold to define "important" determinants from the FCI state.

    Returns:
        dict: A dictionary mapping each unique_id to the number of shots allocated to it.
    """
    # 1. Identify important determinants from FCI
    important_df = fci_state_df[fci_state_df["probability"] > clairvoyant_cutoff]
    important_configs = {(row["spin-up"], row["spin-down"]) for _, row in important_df.iterrows()}
    
    all_uids = [uid for _, uid in tagged_qsense_states]

    if not important_configs:
        # No important determinants found, fall back to uniform allocation
        n_states = len(tagged_qsense_states)
        if n_states == 0:
            return {}
        shots_per_state = total_shots // n_states 
        allocation = {uid: shots_per_state for uid in all_uids}
        # Distribute remainder
        for uid in all_uids[:total_shots % n_states]:
            allocation[uid] += 1
        return allocation

    # 2. Calculate sector bottlenecks (p_star_alpha) for each QSENSE state
    sector_bottlenecks = []
    for qsense_state, uid in tagged_qsense_states:
        
        # qsense_state is a list of [list of SD arrays, list of SD decimals, list of coefficients]
        # We need to convert SD arrays to (spin-up, spin-down) tuples
        det_coeffs = qsense_state[2]
        
        # Create a map from config to its probability within the CSF
        # The dets are in spin-orbital format (1D arrays of length 2*norb).
        norb = qsense_state[0][0].shape[0] // 2
        
        state_det_pmf = {}
        for det_idx, det_spinorb in enumerate(qsense_state[0]):
            config = spinorb_to_ab_bitstrings(det_spinorb)
            prob = det_coeffs[det_idx]**2
            state_det_pmf[config] = prob

        # Find overlapping determinants and their probabilities
        overlap_probs = [
            state_det_pmf[config]
            for config in state_det_pmf
            if config in important_configs
        ]

        if not overlap_probs:
            p_star_alpha = 0.0
        else:
            p_star_alpha = min(overlap_probs)
        
        sector_bottlenecks.append({"uid": uid, "p_star_alpha": p_star_alpha})

    # 3. Calculate optimal allocation weights
    useful_sectors = [s for s in sector_bottlenecks if s["p_star_alpha"] > 0]
    
    if not useful_sectors:
        # No QSENSE states overlap with important determinants, fall back to uniform.
        n_states = len(tagged_qsense_states)
        if n_states == 0:
            return {}
        shots_per_state = total_shots // n_states
        allocation = {uid: shots_per_state for uid in all_uids}
        # Distribute remainder
        for uid in all_uids[:total_shots % n_states]:
            allocation[uid] += 1
        return allocation

    # Optimal allocation is proportional to 1/p*_alpha
    inv_p_stars = np.array([1.0 / s["p_star_alpha"] for s in useful_sectors])
    Z = inv_p_stars.sum()
    
    if Z == 0: # Should not happen if useful_sectors is not empty
        return {uid: 0 for uid in all_uids}

    weights = inv_p_stars / Z

    # 4. Allocate shots based on weights
    shots_allocation = {s["uid"]: int(round(w * total_shots)) for s, w in zip(useful_sectors, weights)}
    
    # Add states with no overlap (0 shots for now)
    for uid in all_uids:
        if uid not in shots_allocation:
            shots_allocation[uid] = 0

    # Adjust for rounding errors to match total_shots
    current_total = sum(shots_allocation.values())
    diff = total_shots - current_total
    
    # Distribute/collect the difference to/from the states with the most shots
    if diff != 0:
        # Sort states by allocated shots to adjust the ones with the most
        sorted_states = sorted(shots_allocation.items(), key=lambda item: item[1], reverse=True)
        
        for i in range(abs(diff)):
            uid_to_adjust = sorted_states[i % len(sorted_states)][0]
            shots_allocation[uid_to_adjust] += np.sign(diff)

    return shots_allocation
    

def estimate_optimal_sample_allocation_exp(
        tagged_qsense_states: List[Tuple[Any, str]],
        total_shots: int,
        Enuc: float, obt: np.ndarray, tbt: np.ndarray,
        gamma: float = -11.1) -> Dict[str, int]:
    """
    free exponential sample allocator.

    Uses the dimensionless product γ = a · ΔE, which is approximately
    geometry-universal (CV ≈ 6% across N2 stretch at cutoff 1e-10).
    The slope a = γ / ΔE is derived from the current sector energies,
    so no geometry-specific fitting is needed.

    The intercept b from the original OLS fit is omitted: it cancels
    exactly under renormalisation and carries no deployment-time information.

    Args:
        gamma: dimensionless steepness parameter (a · ΔE). More negative
               = steeper preference for low-energy sectors.
               Universal fit: γ ≈ -11.1
    """
    all_uids = [uid for _, uid in tagged_qsense_states]

    energies = {}
    for qsense_state, uid in tagged_qsense_states:
        energies[uid] = Helm_between_CSFs(Enuc=Enuc, obt_phys=obt, tbt_phys=tbt,
                                          CSFbra=qsense_state, CSFket=qsense_state)

    E_arr = np.array([energies[uid] for uid in all_uids])
    delta_E = E_arr.max() - E_arr.min()
    a = gamma / delta_E if delta_E > 1e-12 else 0.0

    log_w = a * E_arr
    log_w -= log_w.max()
    w = np.exp(log_w)
    w /= w.sum()

    shots_allocation = {uid: int(round(w_i * total_shots))
                        for uid, w_i in zip(all_uids, w)}

    current_total = sum(shots_allocation.values())
    diff = total_shots - current_total
    if diff != 0:
        sorted_states = sorted(shots_allocation.items(),
                                key=lambda item: item[1], reverse=True)
        for i in range(abs(diff)):
            uid_to_adjust = sorted_states[i % len(sorted_states)][0]
            shots_allocation[uid_to_adjust] += int(np.sign(diff))

    return shots_allocation


def estimate_optimal_sample_allocation_boltzmann(
        tagged_qsense_states: List[Tuple[Any, str]],
        total_shots: int,
        Enuc: float, obt: np.ndarray, tbt: np.ndarray,
        beta_de: float = 17.5507) -> Dict[str, int]:
    """
    Boltzmann sample allocator.

    Uses the dimensionless product β · ΔE, which is approximately
    geometry-universal (CV ≈ 5.8% across N2 stretch at cutoff 1e-10).
    The raw β = β·ΔE / ΔE is derived from the current sector energies.

    Args:
        beta_de: dimensionless steepness parameter (β · ΔE). Larger
                 = steeper preference for low-energy sectors.
    """
    all_uids = [uid for _, uid in tagged_qsense_states]

    energies = {}
    for qsense_state, uid in tagged_qsense_states:
        energies[uid] = Helm_between_CSFs(Enuc=Enuc, obt_phys=obt, tbt_phys=tbt,
                                          CSFbra=qsense_state, CSFket=qsense_state)

    E_arr = np.array([energies[uid] for uid in all_uids])
    eps = E_arr - E_arr.min()
    delta_E = eps.max()
    beta = beta_de / delta_E if delta_E > 1e-12 else 0.0

    log_w = -beta * eps
    log_w -= log_w.max()
    w = np.exp(log_w)
    w /= w.sum()

    shots_allocation = {uid: int(round(w_i * total_shots))
                        for uid, w_i in zip(all_uids, w)}

    current_total = sum(shots_allocation.values())
    diff = total_shots - current_total
    if diff != 0:
        sorted_states = sorted(shots_allocation.items(),
                                key=lambda item: item[1], reverse=True)
        for i in range(abs(diff)):
            uid_to_adjust = sorted_states[i % len(sorted_states)][0]
            shots_allocation[uid_to_adjust] += int(np.sign(diff))

    return shots_allocation

def make_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument("input", help="Path to the input file (FCIDUMP format as written by PySCF)")
    parser.add_argument("--mo_energy_file",
                        help="Path to a .npy sidecar holding the active-window orbital "
                             "energies (mycas.mo_energy[active]). If omitted, "
                             "'<input.replace(FCIDUMP, "")>_mo_energy.npy' is tried; with "
                             "--orbene_source auto and no sidecar the run stops.",
                        type=str, default=None)

    parser.add_argument("--orbene_source",
                        choices=["auto", "sidecar", "diag_h1", "broken"],
                        default="auto",
                        help="How to obtain orbital energies: auto (the sidecar; stops without one), "
                             "sidecar (require mean-field .npy), diag_h1 (DEPRECATED H1 eigenvalues, "
                             "not physical; only for en-csf/uniform angles), "
                             "or broken (original HF reconstruction, for A/B comparison).")

    parser.add_argument("--pair_amplitude_source",
                        choices=["mp2", "en", "en-csf", "uniform"],
                        default="mp2",
                        help="Model for the (i,a) pair amplitudes seeding UCSF/AVO pair "
                             "excitations: mp2 (orbital-energy-denominator estimate) or en "
                             "(exact Epstein-Nesbet estimate, no orbital energies needed; "
                             "assumes a closed-shell seniority-0 reference -- see "
                             "build_closed_shell_onvec in utilcsf.py), or en-csf (per-CSF "
                             "perturbative angles against a high-seniority reference state; "
                             "see per_csf_thetas.py). en-csf uses the MP2 pool INTERNALLY for "
                             "candidate (i,a) generation -- the widest pool, and the right one "
                             "since only pool membership matters (amplitudes are re-derived per "
                             "CSF, and a pool value is only read by the `pool` fallback tier). "
                             "The `en` pool would silently drop pairs whose hole orbital is not "
                             "occupied in the closed-shell Aufbau determinant -- exactly the "
                             "pairs that matter for dressing high-seniority CSFs. Incompatible "
                             "with --avo. The per-run tier split ([THETA] on stderr) is cached, "
                             "but the per-row CSV needs --export_pair_amplitudes AND a cache miss.")

    parser.add_argument("--theta_ref_seniority",
                        type=int, default=None,
                        help="Seniority sector whose CSF-space ground state becomes psi_ref for "
                             "--pair_amplitude_source en-csf. Default (omitted) resolves to the "
                             "maximum attainable seniority of the CSF active space. Must be a "
                             "non-negative even integer no larger than that maximum. Ignored by "
                             "every other pair_amplitude_source. Mutually exclusive with "
                             "--theta_ref_hf.")

    parser.add_argument("--theta_ref_hf",
                        action="store_true",
                        help="For --pair_amplitude_source en-csf, use the literal single "
                             "closed-shell HF/Aufbau determinant as psi_ref instead of "
                             "diagonalizing a seniority sector (see "
                             "per_csf_thetas.build_hf_reference_state). Cheaper (no Hmat "
                             "build/diagonalization) and a qualitatively different reference "
                             "(seniority 0, one determinant) from the default. Mutually "
                             "exclusive with --theta_ref_seniority.")

    parser.add_argument("--supplement_en_by_mp2",
                        action="store_true",
                        help="For --pair_amplitude_source en-csf: when a (CSF,i,a) has no "
                             "direct EN coefficients AND no donor either (psi_ref carries no "
                             "information about this pair from this CSF or any nearby one -- "
                             "the 'discarded' tier in the [THETA] summary by default), use "
                             "arctan(pool amplitude) -- the plain MP2 orbital-energy-"
                             "denominator angle -- instead of the default theta=0.0. This "
                             "substitutes a DIFFERENT perturbation theory's (MP2's) answer "
                             "for a quantity that was supposed to come from EN perturbation "
                             "theory relative to psi_ref, which is not a physically motivated "
                             "choice -- kept only for reproducing pre-existing runs that "
                             "relied on it (see per_csf_thetas.compute_per_csf_thetas's "
                             "docstring). Default (omitted): don't rotate a pair psi_ref has "
                             "no opinion on.")

    # parser.add_argument("input_fcidump", help="Path to the input FCIDUMP file")
    parser.add_argument("lowest_mo_csf", help="Lowest active MO for creating CSFs", type=int)
    parser.add_argument("highest_mo_csf", help="Highest active MO for creating CSFs", type=int)
    parser.add_argument("lowest_mo_ucsf",
                        help="Lowest active MO for pair excitations", type=int)
    parser.add_argument("highest_mo_ucsf",
                        help="Highest active MO for pair excitations", type=int)
    parser.add_argument("--mp2_ampld_thrsh", help="Threshold for removing pair exc. "
                        "Must be 0.0 for en-csf.", type=float,
                        default=0.)
    parser.add_argument("--nparal", help="Number of parallel processes", default=2, type=int)
    parser.add_argument("--shots", help="Number of measurements",
                        type=int, default=10000)
    parser.add_argument("--max_seniority", help="Maximum seniority of CSFs",
                        type=int, default=4)
    parser.add_argument("--seniorities",
                        help="Comma-separated list of exact target seniorities to generate "
                             "(e.g. '10' or '0,4,10'), instead of the contiguous "
                             "0..max_seniority range. When given, overrides --max_seniority "
                             "and only the requested seniorities are ever generated.",
                        type=str, default=None)
    parser.add_argument("--csf_span_weight_threshold",
                        help="Q-SENSE's epsilon_1 screen (csf_span_screen.py): keep only the CSFs whose weight |c_mu|^2 in the "
                             "ground state of H in the span of all generated CSFs exceeds this value, before the UCSFs are "
                             "built. A value just above zero drops the states of the wrong point-group symmetry, which cannot "
                             "contribute (weights below about 1e-14 are eigensolver noise). Per-state seeding indexes the "
                             "streams by position, so runs with different thresholds do not share streams. Default (omitted): "
                             "keep every CSF.",
                        type=float, default=None)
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
    
    parser.add_argument("--clairvoyant", help="allocate number of samples to states based on exact FCI", action="store_true")

    parser.add_argument("--clairvoyant_cutoff", help="cutoff probability for determining important determinants from FCI when using clairvoyant allocation", type=float, default=1e-4)
    
    parser.add_argument("--approx_clairvoyance_exp", help="allocate number of samples to a state, based on its energy and a fitted exponential relationship between energy and probability from FCI", action="store_true")
    
    parser.add_argument("--exp_gamma", help="parameter for the exponential allocation model", type=float, default=-11.1)

    parser.add_argument("--approx_clairvoyance_boltzmann", help="allocate number of samples to a state, based on its energy and a fitted Boltzmann distribution relationship between energy and probability from FCI", action="store_true")
    
    parser.add_argument("--boltzmann_beta", help="parameter for the Boltzmann allocation model", type=float, default=4.638282)

    parser.add_argument("--export_allocation", help="export the shot allocation dictionary to a text file", action="store_true")

    parser.add_argument("--export_round_history",
                        help="export the per-round, per-state scores and shot allocations "
                             "(explore/wisdom/adapt breakdown, plus cumulative shots) to a "
                             "CSV file. Only valid with --adaptive_sampling, since "
                             "non-adaptive allocation has no rounds to record.",
                        action="store_true")

    parser.add_argument("--export_subspace_ground_states",
                        help="export the subspace ground states as compressed .npz files in --output_dir: with "
                             "--sample_only, psi_0 of every adaptive round on that round's bag (round_psi0_<round-file "
                             "stem>.npz; none without a per-round diagonalization); with --read_only, the final eigenvector "
                             "before and, with --rotate_orbitals, after the orbital rotation, with the rotation matrix "
                             "(final_state_<sample file stem>_<enrich>_<rotation>.npz). Results are unchanged.",
                        action="store_true")

    parser.add_argument("--export_pair_amplitudes",
                        help="export the global (i,a) pair-amplitude pool and each CSF's "
                             "selected-pair/rotation-angle table to CSV files. Debug/"
                             "investigative use -- e.g. comparing which pairs get selected "
                             "under different --orbene_source/--pair_amplitude_source "
                             "choices. Unavailable on a UCSF cache hit (prints a warning "
                             "and skips writing in that case), since the underlying "
                             "generator function is never called for a cached result.",
                        action="store_true")

    parser.add_argument("--output_dir", help="directory for output files (shot allocation export, round history, etc.)", type=str, default=".")

    parser.add_argument("--adaptive_sampling", action="store_true")
    parser.add_argument("--adaptive_sampling_scorer",
                        help="scorer for adaptive reallocation (required when --adaptive_sampling "
                             "is set): 'en' (Epstein-Nesbet with intermediate diag), "
                             "'en_bandit_loo' (oracle-free EN-bandit, deflated leave-one-out variant), "
                             "'en_bandit_block' (oracle-free EN-bandit, block leave-out variant), "
                             "'en_bandit_loo_goodturing' (oracle-free EN-bandit, Good-Turing singleton "
                             "estimator -- scores off cumulative singleton determinants instead of "
                             "this round's novelties), "
                             "'en_config' (EN per unseen spatial configuration with the two-state formula: the "
                             "denominator is the energy of the residual direction psi_0 couples to, so it stays "
                             "meaningful under --enforce_spin_symmetry; needs --enrich_between_rounds), "
                             "'residual_norm' (sum of <d|H|psi_0>^2 over unseen determinants, Ha^2: EN without its "
                             "denominator), "
                             "'uniform_sectors' (uniform over the active states). A --read_only run accepts the name a "
                             "sample was written with (also retired ones: product_space_en, string_novelty).",
                        type=str, default=None)
    parser.add_argument("--no_explicit_access_to_qsense_amplitudes",
                            help="Disable explicit access to qSense amplitudes for adaptive sampling (applies to --adaptive_sampling_scorer 'en', 'en_config' and 'residual_norm').",
                            action="store_true")
    parser.add_argument("--exploration",
                        help="Retired: accepts only 0 (it was a uniform slice of every round). The only uniform budget is "
                             "round 1, sized by --first_round_uniform_frac.",
                        type=float, default=0.0)
    parser.add_argument("--adaptation",
                        help="fraction of budget for scorer-driven reallocation (adaptive sampling)",
                        type=float, default=1.0)
    parser.add_argument("--adaptive_n_rounds",
                        help="number of rounds for adaptive sampling",
                        type=int, default=4)
    parser.add_argument("--en_bandit_window",
                        help="sliding-window length W (in rounds) for the EN-bandit UCB average: "
                             "only the last W rounds contribute to G_hat, so the scorer forgets "
                             "stale estimates as the budget landscape shifts. Larger W = more "
                             "stable estimates but slower to adapt. Only used when "
                             "--adaptive_sampling_scorer=en_bandit_loo or en_bandit_block.",
                        type=int, default=1)
    parser.add_argument("--en_bandit_beta",
                        help="UCB exploration coefficient β for the EN-bandit scorer: "
                             "UCB_α = Ḡ_α + β·√(ln T / n_α). Higher β = more exploration "
                             "of states with few samples (widens confidence intervals); "
                             "β=0 reduces to a pure greedy (exploitation-only) policy. "
                             "Only used when --adaptive_sampling_scorer=en_bandit_loo or en_bandit_block.",
                        type=float, default=0)
    parser.add_argument("--en_bandit_skip_unfunded",
                        help="For the EN-bandit scorers: skip recording a score for any round "
                             "where a state received zero shots. Without this, g_hat_fn returns "
                             "0.0 for an unfunded round and that fabricated 0.0 is pushed onto "
                             "the sliding window as if it were a real measurement -- at window=1 "
                             "(the common case) with exploration=0, a 0 score means 0 shots next "
                             "round, which produces another fabricated 0: an absorbing state. "
                             "Only used when --adaptive_sampling_scorer=en_bandit_loo, "
                             "en_bandit_block, or en_bandit_loo_goodturing.",
                        action="store_true")
    parser.add_argument("--enrich_between_rounds",
                        help="Adaptive sampling only: spin-complete each round's newly sampled "
                             "determinants (same check_and_enrich_ucsf as --enrich_samples) BEFORE "
                             "that round's intermediate diagonalization, so the scorer's E0/psi_0 "
                             "come from a spin-complete bag. Without it only the final "
                             "diagonalization sees enriched determinants, and the round-by-round "
                             "ground state the scorer steers by can be a different spin state. "
                             "Changes which shots get allocated, so it is a sampling-time setting, "
                             "unlike --enrich_samples.",
                        action="store_true")
    parser.add_argument("--enforce_spin_symmetry",
                        help="Every diagonalization returns the lowest state of total spin TOTAL_SPIN (main.py; singlets only), as "
                             "the lowest root of H + lambda S^2 on a spin-complete set: the final one (needs --enrich_samples) and, "
                             "with --adaptive_sampling, every round's (needs --enrich_between_rounds), so the allocation scorer "
                             "and sector admission steer by a target-spin psi_0. Refused with --split_spins and en_bandit_block.",
                        action="store_true")
    parser.add_argument("--first_round_uniform_frac",
                        help="Adaptive sampling only: round 1 is one uniform pool of ceil(u*N) shots over the round-1 active states "
                             "(no score exists yet), the other rounds split the rest evenly, all scorer-driven. A decimal as typed "
                             "(0.25, converted through its text, so 0.1 is exactly 1/10) or a fraction such as 1/3. Needs "
                             "--adaptation 1. Default: round 1 is an even 1/R share.",
                        type=str, default=None)
    parser.add_argument("--gradual_sector_growth", action="store_true",
                        help="Adaptive sampling only: round 1 allocates only over --initial_sectors; at the start of every later "
                             "round every sector within --sector_step of an active one is added, until every generated sector is "
                             "active (an error if --adaptive_n_rounds rounds cannot get there). Both are then mandatory. The "
                             "approximate scorers (en_bandit_loo, en_bandit_loo_goodturing, en_bandit_block) are refused under it: "
                             "they score never-sampled states 0.")
    parser.add_argument("--initial_sectors",
                        help="With --gradual_sector_growth (mandatory there, an error without it): the seniority sectors round 1 "
                             "allocates over, dash separated (e.g. '0' or '0-2-4'); each must be among the generated sectors.",
                        type=str, default=None)
    parser.add_argument("--sector_step",
                        help="With --gradual_sector_growth (mandatory there): each round adds every sector within this many "
                             "seniorities of an active one (2: the neighbours +-2; 4: {0} -> {0, 2, 4} -> {0, 2, 4, 6, 8}).",
                        type=int, default=None)
    parser.add_argument("--sector_admission_scorer", choices=sorted(SECTOR_ADMISSION_SCORERS), default=None,
                        help="With --gradual_sector_growth (whose schedule becomes the envelope): from round 2 on, admit an envelope "
                             "state only once H connects its open-shell pattern to the previous round's ground state psi_0 and this "
                             "score exceeds --sector_admission_threshold; only admitted states get shots, admitted states stay. "
                             "support_residual_norm: ||<d|H|psi_0>||^2 over the state's determinants (Ha^2). "
                             "two_state_energy_lowering: the exact energy decrease of adding the state to psi_0 alone (Ha). "
                             "Independent of --adaptive_sampling_scorer, which still allocates the shots of the admitted states.")
    parser.add_argument("--sector_admission_threshold", type=float, default=None,
                        help="With --sector_admission_scorer (mandatory there): the score a candidate must exceed to be admitted, "
                             "in the scorer's units.")
    parser.add_argument("--en_csf_angle_reference", choices=sorted(EN_CSF_ANGLE_REFERENCES),
                        default=DEFAULT_EN_CSF_ANGLE_REFERENCE,
                        help="The reference of the en-csf angles (en_csf_angle_options.py). fixed_reference (default): the "
                             "reference --theta_ref_seniority / --theta_ref_hf select, every UCSF built once before sampling. "
                             "previous_round_psi0 (needs --sector_admission_scorer and --enforce_spin_symmetry, bug ledger "
                             "O-28): at every admission round each candidate UCSF is rebuilt with angles referenced to the "
                             "previous round's ground state psi_0 (psi_ref := psi_0, E_ref := E_0) before it is scored; an "
                             "admitted state keeps those angles, a candidate that is not admitted is rebuilt again at the next "
                             "admission round, and the round-1 states keep the fixed reference's angles "
                             "(psi0_referenced_angles.py). Every en-csf angle is capped either way (bug ledger O-31; "
                             "--en_csf_angle_cap_magnitude).")
    parser.add_argument("--en_csf_angle_cap_magnitude", choices=sorted(EN_CSF_ANGLE_CAP_MAGNITUDES),
                        default=DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE,
                        help="The largest |theta| of every en-csf angle, after the donor mean (en_csf_angle_options.py): "
                             "quarter_pi (default), fifth_pi, sixth_pi or third_pi. At pi/4 cos = sin, and routes of a UCSF's "
                             "pair-gate expansion that reach one pair configuration cancel exactly (bug ledger O-36). Applies to "
                             "the fixed-reference UCSFs and to the psi_0-rebuilt ones; a non-default value has its own UCSF "
                             "cache entry. Output file names carry no token for it: one value per output directory.")
    parser.add_argument("--ucsf_pair_excitation_order", choices=list(UCSF_PAIR_EXCITATION_ORDERS),
                        default=DEFAULT_UCSF_PAIR_EXCITATION_ORDER,
                        help="Order in which each UCSF's pair rotations are applied; they do not commute, so the order defines "
                             "the UCSF (the pairs and the determinant list are the same under every order; "
                             "ucsf_pair_excitation_orders.py). global_energy_lowering (default): by the energy each pair lowers "
                             "among every pool CSF, largest first, with Python matrix elements (the warm-up's cost, bug ledger "
                             "O-32). global_energy_lowering_from_secular_equation: the same lowering from one eigendecomposition "
                             "of the pool Hamiltonian and PyCI elements. two_state_lowering_vs_pool_ground_state: the lowering "
                             "against the pool's CSF-space ground state alone. diagonal_energy_gap: ascending <Phi_b^ia|H|Phi_b^ia> "
                             "- <Phi_b|H|Phi_b>. fermi_level_distance: ascending orbital-index distance of the move from the "
                             "CSF's Fermi level (energy-ordered frames only). uniform_random: seeded "
                             "(--ucsf_pair_excitation_order_seed). two_state_lowering_vs_angle_reference: the lowering against "
                             "psi_ref (round 1) or, with --en_csf_angle_reference previous_round_psi0, against the round's psi_0 "
                             "for every rebuilt state. three_state_lowering_vs_own_csf_and_angle_reference: the lowering each "
                             "pair-excited CSF adds to the lowest eigenvalue of H on span{psi_ref or the round's psi_0, the "
                             "label's CSF}, ties by two_state_lowering_vs_own_csf. Ties by pair index (i, a). A non-default order has its own UCSF cache entry (and, for "
                             "en-csf, its per-pair keys and timings in the entry's pair_selection.pkl); output file names carry "
                             "no token for it: one order per output directory.")
    parser.add_argument("--ucsf_pair_excitation_order_seed", type=int, default=None,
                        help="Seed of --ucsf_pair_excitation_order uniform_random: label b's order is drawn from "
                             "default_rng([seed, bitmask of b's open shells]). Only with uniform_random.")
    parser.add_argument("--fermi_level_distance_in_any_frame", action="store_true",
                        help="Let --ucsf_pair_excitation_order fermi_level_distance run where the orbital energies do not ascend "
                             "over the CSF window: the order is then an orbital-index distance, not an energy distance (owner's "
                             "test on Fe2S2, 2026-11-16). Off by default. Not in the UCSF cache key: the order computed is the "
                             "same index distance either way.")
    parser.add_argument("--en_csf_angle_donor_source", choices=sorted(EN_CSF_ANGLE_DONOR_SOURCES),
                        default=DEFAULT_EN_CSF_ANGLE_DONOR_SOURCE,
                        help="With --en_csf_angle_reference previous_round_psi0: where a rebuilt row whose c1 or c2 vanishes "
                             "borrows its angle from (bug ledger O-29). connected_seniority_sectors (default): the canonical "
                             "CSFs of the seniority sectors within 4 of psi_0's. round_candidates (owner, 2026-10-20): the "
                             "rows of all the round's candidates that qualify for the direct tier, before admission (two "
                             "passes; the donor sectors' couplings are not computed). round_admitted_candidates (cheaper): "
                             "the candidates are scored first and only the admitted ones are rebuilt, borrowing from each "
                             "other's direct rows; needs --sector_admission_scorer support_residual_norm, the score that "
                             "does not depend on the angles.")
    parser.add_argument("--per_state_seeding", action="store_true",
                        help="Draw state i's shots (round r) from default_rng([seed, r, i]) instead of one RNG "
                             "stream shared by all states, so a state's random numbers no longer depend on the "
                             "shot counts of the states before it. Makes different arms (different angles/"
                             "allocations) paired comparisons at equal seed. Off = the historical shared stream.")
    parser.add_argument("--flat_sampling_within_each_state", action="store_true",
                        help="Draw each state's shots with probability 1/n over the n determinants it lists, whatever "
                             "their amplitudes, instead of |c|^2 (a classical control: no prepared state). The states, "
                             "the shot allocation and sector admission are unchanged; scorers with amplitude access "
                             "weight by the flat probabilities. Uniform baseline and adaptive sampling alike.")
    parser.add_argument("--eigensolver_tol",
                        help="PyCI op.solve tol= for every diagonalization this run performs: the "
                             "adaptive-sampling round-loop's every-round solve, en_bandit_block's own "
                             "leave-out re-diagonalizations (every round), the final post-sampling SQD "
                             "energy, and (if --rotate_orbitals) each rotation macro-iteration's "
                             "re-diagonalization. Omitted (default) preserves each site's own "
                             "historical literal exactly; passing this flag makes all of them use the "
                             "SAME value for a coherent tolerance experiment.",
                        type=float, default=None)
    

    parser.add_argument(
        "--cache_dir",
        help=(
            "Directory for the on-disk CSF/UCSF generation cache (see "
            "csf_ucsf_cache.py). When set, identical (molecule, active-space, "
            "seniority, mp2_ampld_thrsh, avo) combinations are generated once "
            "and reused across invocations instead of being regenerated every "
            "time. Disabled (current behavior) when omitted."
        ),
        type=str,
        default=None,
    )

    parser.add_argument(
        "--rotate_orbitals",
        help=(
            "After the final diagonalization, extract RDMs, optimize an orbital "
            "rotation minimizing the frozen-RDM energy, and re-diagonalize in the "
            "same sampled subspace with the rotated integrals (guaranteed to not "
            "increase the energy). Writes a rotated FCIDUMP + orbital-energy "
            "sidecar to --rotation_output_dir. The energy printed to stdout is "
            "still the unrotated one; the rotated result is logged to stderr. "
            "Not implemented with --split_spins."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--rotation_gradient_method",
        help=(
            "Gradient for the orbital-rotation optimizer. 'fd' (default, "
            "recommended): scipy's numerical differentiation of the exact "
            "frozen-RDM energy. 'analytical': the generalized-Fock gradient, "
            "exact only at kappa=0 -- never increases the energy (line-search "
            "safe) but can converge to a materially worse local minimum than "
            "'fd' on realistic (non-contiguous) determinant subspaces."
        ),
        type=str, choices=["fd", "analytical"], default="fd",
    )
    parser.add_argument(
        "--rotation_max_macro",
        help="Max micro-CASSCF (rotate + re-diag) cycles. Default 1 reproduces "
             "the original single-shot rotate-then-re-diag behavior; pass a "
             "larger value to alternate multiple cycles (each logged to stderr "
             "as it runs), monotonically lowering the energy further.",
        type=int, default=1,
    )
    parser.add_argument(
        "--rotation_output_dir",
        help="Directory for the rotated FCIDUMP + orbital-energy sidecar (only used with --rotate_orbitals).",
        type=str, default=".",
    )

    return parser
    
    
def write_shot_allocation(shot_allocator: Dict[str, int], output_dir: str, filename: str = "shot_allocation.txt") -> None:
    """Write the shot allocation dictionary to a human-readable text file."""
    os.makedirs(output_dir, exist_ok=True)
    filepath = os.path.join(output_dir, filename)
    with open(filepath, "w") as f:
        f.write(f"{'State tag':<80}  {'Shots':>8}\n")
        f.write("-" * 90 + "\n")
        for uid, shots in sorted(shot_allocator.items(), key=lambda x: x[1], reverse=True):
            f.write(f"{uid:<80}  {shots:>8}\n")
        f.write("-" * 90 + "\n")
        f.write(f"{'TOTAL':<80}  {sum(shot_allocator.values()):>8}\n")
    print(f"Shot allocation written to {filepath}")


def write_round_history(round_history: List[Dict[str, Any]], output_dir: str, filename: str = "round_history.csv") -> None:
    """Write per-round, per-state scores and shot allocations to a CSV file.

    One row per (round, state): the scorer's output for that state that round
    (blank if adaptation fell back to prior/uniform, i.e. no scorer call), the
    explore/wisdom/adapt shot breakdown, their sum, the state's cumulative
    shots through that round, how many globally-novel SDs the state
    contributed to the shared bag this round, and the state's own cumulative
    seen-determinant count. See `adaptive_sample`'s docstring for field
    semantics.
    """
    os.makedirs(output_dir, exist_ok=True)
    filepath = os.path.join(output_dir, filename)
    fieldnames = ["round", "uid", "score", "shots_explore", "shots_wisdom",
                  "shots_adapt", "shots_round_total", "shots_cumulative",
                  "new_dets_this_round", "seen_count", "active", "admission_score",
                  "admission_two_state_energy_lowering", "admission_support_residual_norm", "admission_capture_fraction"]
    with open(filepath, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(fieldnames)
        for row in round_history:
            # 15 sig figs is the IEEE-754 double round-trip guarantee -- every
            # digit up to there came out of the actual computation, not just
            # float-arithmetic noise. Only the (meaningless) 16th/17th digits
            # that Python's full repr sometimes appends (e.g. 0.1+0.2 ->
            # "0.30000000000000004") get dropped; nothing the scorer computed
            # is lost. That's still bounded per row, unlike raw repr, which
            # matters since this file has rounds * states rows.
            score = row["score"]
            admission = [row.get(name) for name in fieldnames[-4:]]
            writer.writerow((
                row["round"], row["uid"],
                f"{score:.15g}" if score is not None else "",
                row["shots_explore"], row["shots_wisdom"], row["shots_adapt"],
                row["shots_round_total"], row["shots_cumulative"],
                row["new_dets_this_round"], row["seen_count"], row["active"],
                *(f"{value:.15g}" if value is not None else "" for value in admission),
            ))
    print(f"Round history written to {filepath}")


def write_round_summary(round_summary: List[Dict[str, Any]], output_dir: str, filename: str = "round_summary.csv") -> None:
    """Write per-round (not per-state) diagnostics to a CSV file.

    One row per round: how many states got a nonzero budget, how many
    globally-novel SDs were discovered, the running bag size, and the
    ground-state energy/tolerance from that round's intermediate
    diagonalization (blank if the scorer doesn't diagonalize, or the
    diagonalization failed). See `adaptive_sample`'s docstring for field
    semantics.
    """
    os.makedirs(output_dir, exist_ok=True)
    filepath = os.path.join(output_dir, filename)
    fieldnames = ["round", "n_active", "new_this_round", "enriched_this_round",
                  "cumulative_unique_dets", "E0", "diag_tol", "active_sectors",
                  "n_admitted", "n_candidates", "n_newly_admitted"]
    # --en_csf_angle_reference previous_round_psi0 adds the rebuild_* columns (absent otherwise: the file is unchanged)
    rebuild_fields = ([f"rebuild_{k}" for k in SectorStatesAtAdmission.SUMMARY_FIELDS]
                      if any(f"rebuild_{k}" in row for row in round_summary for k in SectorStatesAtAdmission.SUMMARY_FIELDS)
                      else [])
    with open(filepath, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(fieldnames + rebuild_fields)
        for row in round_summary:
            e0 = row["E0"]
            tol = row["diag_tol"]
            writer.writerow((
                row["round"], row["n_active"], row["new_this_round"],
                row.get("enriched_this_round", 0),
                row["cumulative_unique_dets"],
                f"{e0:.15g}" if e0 is not None else "",
                f"{tol:.15g}" if tol is not None else "",
                row["active_sectors"], row["n_admitted"], row["n_candidates"], row["n_newly_admitted"],
                *("" if row.get(k) is None else row[k] for k in rebuild_fields),
            ))
    print(f"Round summary written to {filepath}")


def write_scorer_diagnostics(rows: List[Dict[str, Any]], output_dir: str, filename: str) -> None:
    """One row per (round, scored state) from the allocation scorer's own bookkeeping (``scorer.diagnostics``): for 'en'
    the candidates and how many the h_dd - E_0 guard dropped; for 'en_config' the unseen determinants, the configurations
    scored, how many of those lie below E_0 and how many of their determinants have h_dd - E_0 below the guard (scored
    configurations only, after the coupling floor and p_min, so not comparable with en's skipped_by_guard); for
    'residual_norm' the unseen determinants. Columns are the union of the rows' keys."""
    os.makedirs(output_dir, exist_ok=True)
    filepath = os.path.join(output_dir, filename)
    fieldnames = list(dict.fromkeys(key for row in rows for key in row))
    with open(filepath, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Scorer diagnostics written to {filepath}")


def ucsf_state_rows(tagged_states: List[Tuple[Any, str]]) -> List[Tuple[str, List[int], int]]:
    """(uid, open-shell orbitals, determinant count) of every state, for write_ucsf_states."""
    rows = []
    for state, uid in tagged_states:
        occupation = np.asarray(state[0][0]).astype(int)
        rows.append((uid, np.flatnonzero(occupation[0::2] != occupation[1::2]).tolist(), len(state[0])))
    return rows


def write_ucsf_states(states: List[Tuple[str, List[int], int]], round_history: List[Dict[str, Any]], output_dir: str,
                      filename: str = "ucsf_states.csv") -> None:
    """One row per state (uid, open-shell orbitals, determinant count): its uid, open-shell orbitals (dash separated),
    determinant count, the first round it was in the active set (blank if never), its total shots and the distinct
    determinants drawn from it. Under sector admission a row may be a sector that was scored and never admitted: it has no
    state."""
    os.makedirs(output_dir, exist_ok=True)
    filepath = os.path.join(output_dir, filename)
    first_active, last = {}, {}
    for row in round_history:
        if row["active"] and row["uid"] not in first_active:
            first_active[row["uid"]] = row["round"]
        last[row["uid"]] = row
    with open(filepath, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["uid", "lead_sen", "open_shell_orbitals", "ndets", "first_active_round", "shots_total", "dets_seen"])
        for uid, open_shells, n_determinants in states:
            writer.writerow((uid, len(open_shells), "-".join(str(p) for p in open_shells), n_determinants,
                             first_active.get(uid, ""), last[uid]["shots_cumulative"], last[uid]["seen_count"]))
    print(f"UCSF states written to {filepath}")


# How --export_subspace_ground_states files store a determinant and the sign of its coefficient (written into every file)
SUBSPACE_GROUND_STATE_CONVENTION = (
    "PyCI: a determinant is (alpha string, beta string), bit p set when spatial orbital p is occupied, with spin "
    "orbitals ordered alpha 0..n-1 then beta 0..n-1 (not the interleaved order of Helm_between_SDs, "
    "utils_sample_reallocation_optimized.pyci_to_interleaved_phase). The orbitals are the FCIDUMP's, except for "
    "coefficients_after_rotation: the rotated orbitals phi'_j = sum_p orbital_rotation[p, j] phi_p")


def determinant_strings(sds: List[Any]) -> Tuple[np.ndarray, np.ndarray]:
    """(alpha, beta) uint64 strings of a determinant list in the triplet format, in its order (spinorb_to_ab_bitstrings,
    vectorized)."""
    occupations = np.array([sd[0][0] for sd in sds]).astype(np.uint64)      # interleaved alpha/beta occupations
    if occupations.shape[1] // 2 > 64:
        raise ValueError(f"alpha/beta strings hold at most 64 spatial orbitals, got {occupations.shape[1] // 2}")
    weights = np.uint64(1) << np.arange(occupations.shape[1] // 2, dtype=np.uint64)
    return occupations[:, 0::2] @ weights, occupations[:, 1::2] @ weights


def write_subspace_ground_state(output_dir: str, filename: str, **arrays: Any) -> None:
    """One subspace ground state as a compressed .npz (--export_subspace_ground_states), with its phase convention."""
    os.makedirs(output_dir, exist_ok=True)
    filepath = os.path.join(output_dir, filename)
    np.savez_compressed(filepath, phase_convention=SUBSPACE_GROUND_STATE_CONVENTION, **arrays)
    # stderr: the sweep driver reads the energy from the last stdout line, which the final state's export follows
    print(f"Subspace ground state written to {filepath}", file=sys.stderr)


def write_pair_amplitude_pool(pool_rows: List[Tuple[List[int], float, float]], output_dir: str,
                              pair_amplitude_source: str = "mp2",
                              filename: str = "pair_amplitude_pool.csv") -> None:
    """Write the global (i,a) pair-amplitude pool to a CSV file.

    One row per pool pair, independent of any specific CSF -- see
    UCSFs_from_pair_amplitudes'/ucsfs_from_avo's return_pair_diagnostics.

    IMPORTANT -- what `ampld` means depends on pair_amplitude_source:

      mp2 / en   `ampld` IS the rotation angle applied for that (i,a), the
                 same value for every CSF. The pool and selection CSVs agree
                 by construction.
      en-csf     `ampld` is only a CANDIDATE-GENERATION quantity. The applied
                 angle is per-(CSF,i,a) and lives solely in the selection CSV;
                 a pool amplitude reaches a theta only via the `pool` fallback
                 tier, and then as arctan(ampld), not ampld. Likewise `ecorr`
                 is the MP2 second-order pair energy of the pool, unrelated to
                 the rotation actually applied.

    pair_amplitude_source is stamped on every row (not just in the filename)
    so this file can be joined against csf_pair_selection*.csv without
    parsing filenames.
    """
    os.makedirs(output_dir, exist_ok=True)
    filepath = os.path.join(output_dir, filename)
    ampld_header = ("mp2_amp (overridden later)"
                     if pair_amplitude_source == "en-csf" else "mp2_amp")
    with open(filepath, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["i", "a", ampld_header, "ecorr", "pair_amplitude_source"])
        for (i, a), ampld, ecorr in pool_rows:
            writer.writerow([i, a, f"{ampld:.15g}", f"{ecorr:.15g}",
                             pair_amplitude_source])
    print(f"Pair-amplitude pool written to {filepath}")


def write_csf_pair_selection(selection_rows: List[Tuple[Any, ...]], output_dir: str,
                             pair_amplitude_source: str,
                             filename: str = "csf_pair_selection.csv",
                             theta_ref_seniority: Optional[Union[int, str]] = None) -> None:
    """Write the per-CSF selected-pair/theta table to a CSV file.

    One row per (CSF, selected pair): which (i,a) pairs from the global pool
    got applied to that CSF, and the rotation angle theta actually used to
    build its UCSF -- see UCSFs_from_pair_amplitudes'/ucsfs_from_avo's
    return_pair_diagnostics. pair_amplitude_source/theta_ref_seniority are
    stamped onto every row so CSVs from different conditions/runs can be
    concatenated and compared directly (e.g. in pandas) without parsing
    filenames. orbene_source is NOT stamped here: it is already redundant
    with the filename (`_orbene{...}_`) and, unlike pair_amplitude_source,
    carries no run-invariant meaning en-csf rows need (theta there never
    involves an orbital-energy denominator at all).

    Every source emits the same 15 data fields so the files stay concatenable.
    Only en-csf can fill c1/c2, their reasons, and the four energy columns;
    mp2/en/avo pad those with None and carry a constant `tier`
    ("pool" / "avo"). occ_csf/occ_csf_ia (the CSF's own readable occupation
    pattern, see per_csf_thetas.occ_string) are filled by every source.

    The c1/c2/energy columns make the file self-contained: theta is
    recoverable offline as arctan(c2/c1), and c1/c2 are
    themselves recoverable as H_ref_csf/(E_ref - E_csf) and
    H_ref_csf_ia/(E_ref - E_csf_ia), with E_ref from the run's [THETA] stderr
    line. c1_reason/c2_reason record *why* a coefficient was forced to 0.0
    ("csf not connected" / "csf_ia not connected": Slater-Condon rank>4 from
    psi_ref, "denominator vanishes": exact energy degeneracy with psi_ref,
    "not applicable": the pair excitation isn't even defined for this CSF's
    occupation) rather than making a reader re-derive it from H_ref_csf/
    E_csf/E_csf_ia by hand. `intruder` names the row's own coefficients whose
    denominator is an intruder ("c1", "c2", "c1 c2" or ""): E_csf or E_csf_ia
    below E_ref (per_csf_thetas.intruder_coefficients); angles borrowed from
    intruder donors are counted in the [THETA] line, not here. Per-CSF prod(cos theta) is not a column because
    it is one groupby away:
    df.groupby("occ_csf").theta.apply(lambda t: np.cos(t).prod()).
    """
    os.makedirs(output_dir, exist_ok=True)
    filepath = os.path.join(output_dir, filename)

    def _g(v):
        return "" if v is None else f"{v:.15g}"

    def _s(v):
        return "" if v is None else v

    with open(filepath, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["seniority", "i", "a", "theta",
                          "c1", "c1_reason", "c2", "c2_reason", "tier",
                          "E_csf", "E_csf_ia", "H_ref_csf", "H_ref_csf_ia",
                          "occ_csf", "occ_csf_ia", "intruder",
                          "pair_amplitude_source", "theta_ref_seniority"])
        for row in selection_rows:
            (sen, i, a, theta, c1, c1_reason, c2, c2_reason, tier,
             E_csf, E_csf_ia, H_ref_csf, H_ref_csf_ia,
             occ_csf, occ_csf_ia) = row
            writer.writerow([sen, i, a, _g(theta),
                              _g(c1), _s(c1_reason), _g(c2), _s(c2_reason), tier,
                              _g(E_csf), _g(E_csf_ia), _g(H_ref_csf), _g(H_ref_csf_ia),
                              _s(occ_csf), _s(occ_csf_ia),
                              per_csf_thetas.intruder_coefficients(c1, H_ref_csf, c2, H_ref_csf_ia),
                              pair_amplitude_source,
                              "" if theta_ref_seniority is None else theta_ref_seniority])
    print(f"CSF pair selection written to {filepath}")


if __name__=="__main__":
    parser = make_parser()

    args = parser.parse_args()
    validate_arguments(args)
    # every spin-targeted solve's target (round, final and rotation): None leaves them unconstrained
    target_total_spin = TOTAL_SPIN if args.enforce_spin_symmetry else None

    # Lightweight stage timing, printed to stderr (never stdout) so it can't
    # disturb the "last stdout line is the bare energy float" convention that
    # downstream tooling (e.g. parameter_sweep_naive_grid_search.py) parses
    # main.py's output with. Each call reports elapsed time since the previous
    # checkpoint (or since start, for the first call).
    _t_ckpt = [time.perf_counter()]
    _t_start = _t_ckpt[0]
    def _checkpoint(stage: str) -> None:
        now = time.perf_counter()
        print(f"[TIMING] {stage}: {now - _t_ckpt[0]:.3f}s", file=sys.stderr)
        _t_ckpt[0] = now

    lowest_mo_csf = args.lowest_mo_csf # lowest active MO
    highest_mo_csf = args.highest_mo_csf # highest active MO
    mp2_ampld_thrsh = args.mp2_ampld_thrsh # threshold to remove small amps, use 0.00
    nparal = args.nparal # number of parallel processes to use, use 2
    lowest_mo_ucsf = args.lowest_mo_ucsf
    highest_mo_ucsf = args.highest_mo_ucsf

    # prepare_en_amplitudes_actmo (utilcsf.py) never reads orbene -- only
    # prepare_mp2_amplitudes_actmo does. "auto" stops without a sidecar, so runs whose angles never
    # consume orbene (en, en-csf, uniform) declare a sidecar or, deprecated, --orbene_source diag_h1.
    fcidump_data, Enuc, obt, tbt, orbene, nelec, obt_spatial = load_molecular_data(
    args.input,
    mo_energy_file=args.mo_energy_file,
    orbene_source=args.orbene_source,
    )
    _checkpoint("load_molecular_data")

    # Only built (and only required to succeed) when actually selected --
    # build_closed_shell_onvec rejects odd nelec, which is fine for mp2 mode
    # on an open-shell system but must not block it.
    onvec_ref = (build_closed_shell_onvec(obt_spatial.shape[0], nelec) if args.pair_amplitude_source == "en" else None)

    if not args.read_only:
        rng = np.random.default_rng(args.seed)

        target_seniorities = (
            [int(s) for s in args.seniorities.split(",")] if args.seniorities is not None else None
        )
        # Sector admission builds a sector's state when it admits the sector (sector_states_at_admission.py): only the seed
        # sectors' CSFs and UCSFs are built here, and no list of the run's other sectors is ever made.
        admits_sectors = bool(args.adaptive_sampling and args.sector_admission_scorer is not None)
        seniorities_built_here = ([int(x) for x in args.initial_sectors.split("-")] if admits_sectors else target_seniorities)

        if args.adaptive_sampling:
            schedule_options = round_schedule_options(args, target_seniorities, nelec)

        # Cache setup: identical (molecule, active-space, seniority, ...)
        # combinations recur constantly across a parameter sweep (different
        # shots/seed/split_spins/enrich_samples/allocation-mode never affect
        # CSF/UCSF content) — see csf_ucsf_cache.py. csf_fields is computed
        # whenever caching is on, since ucsf_cache_key extends it below.
        cache_dir = args.cache_dir
        _mol_stem = os.path.splitext(os.path.basename(args.input))[0]
        csf_fields = None
        cached_csfs = None
        if cache_dir:
            csf_key, csf_fields = csf_cache_key(
                molecule_fingerprint=cache_file_fingerprint(args.input),
                nelec=nelec,
                n_spatialmo=obt_spatial.shape[0],
                lowest_mo_csf=lowest_mo_csf,
                highest_mo_csf=highest_mo_csf,
                seniorities=seniorities_built_here,
                max_seniority=args.max_seniority,
                mol_stem=_mol_stem,
            )
            cached_csfs = cache_load_entries(cache_dir, csf_key)

        if cached_csfs is not None:
            filtered_CSFs, filtered_SOMO_DMO = cached_csfs
            print(f"Loaded {len(filtered_CSFs)} CSFs from cache")
            _checkpoint("csf_generation (cache hit)")
        else:
            # l_single_spin_coupling=True: generate exactly one canonical CSF per
            # SOMO/DMO orbital-occupation pattern instead of every genealogical
            # spin-coupling prototype, since sampling only ever wants one. This
            # makes the previous post-hoc unique_somo_dmo_sets filter unnecessary —
            # generation is dedup-by-construction now.
            filtered_CSFs, filtered_SOMO_DMO = CSFs(obt_spatial.shape[0], nelec,
                                            lowest_mo_csf,
                                            highest_mo_csf,
                                            args.max_seniority,
                                            l_pair_ex=False,
                                            l_single_spin_coupling=True,
                                            seniorities=seniorities_built_here)
            print(f"Generated {len(filtered_CSFs)} CSFs")
            _checkpoint("csf_generation" + (" (cache miss)" if cache_dir else ""))
            if cache_dir:
                cache_save_entries(cache_dir, csf_key, csf_fields, filtered_CSFs,
                                    somo_dmo=filtered_SOMO_DMO)

        if args.csf_span_weight_threshold is not None:
            # Q-SENSE's epsilon_1 screen. After the CSF cache, which keeps every CSF; before the round-1 schedule counts the
            # states and before the UCSFs are built (their cache key carries the threshold).
            n_generated = len(filtered_CSFs)
            # The span weights are kept in the CSF cache entry (written just above on a miss), so every threshold reuses one solve
            filtered_CSFs, filtered_SOMO_DMO, _ = screen_csfs(filtered_CSFs, filtered_SOMO_DMO, args.input, nelec,
                                                              args.csf_span_weight_threshold,
                                                              os.path.join(cache_dir, csf_key) if cache_dir else None)
            print(f"CSF-span screen: kept {len(filtered_CSFs)} of {n_generated} CSFs "
                  f"(weight > {args.csf_span_weight_threshold:g} in the CSF-span ground state)")
            _checkpoint("csf_span_screen")

        if args.adaptive_sampling:
            # One UCSF per CSF, and a pair excitation keeps the seniority, so the CSF counts are the states' sector sizes:
            # a configuration whose round 1 cannot fund every active state fails here, before the UCSFs are built.
            _round_schedule(args.shots, args.adaptive_n_rounds, args.first_round_uniform_frac,
                            Counter(seniority(csf[0][0]) for csf in filtered_CSFs),
                            sector_admission=admits_sectors, **schedule_options)

        if args.clairvoyant:
            # didn't work
            clairvoyant_cutoff = args.clairvoyant_cutoff if args.clairvoyant_cutoff is not None else 1e-4

            alpha_and_beta_occupation_nums = (nelec//2, nelec//2)
            fci_analyzer = FCIAnalyzer(fcidump_path=args.input, occs=alpha_and_beta_occupation_nums)

            # Solve FCI
            energy, wavefunction = fci_analyzer.load_and_solve_fci()

            # Convert wavefunction to DataFrame
            df_fci = fci_analyzer.wavefunction_to_dataframe()
            _checkpoint("clairvoyant_fci_solve")

        cached_ucsfs = None
        sector_states = sector_tag = None      # sector admission: the builder of admitted sectors' states, a sector's (uid, rank)
        # en-csf: compute_pair_selection's result when this run builds the UCSFs, kept in the cache entry for runs that
        # rebuild the angles (previous_round_psi0; a new cap rule: experiments/rebuild_en_csf_ucsf_cache_entries_*.py)
        pair_selection_of_run = {} if args.pair_amplitude_source == "en-csf" and not args.avo else None
        # None at the default, so the angle code's own pi/4 (per_csf_thetas.THETA_CAP) applies
        en_csf_angle_cap = (None if args.en_csf_angle_cap_magnitude == DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE
                            else EN_CSF_ANGLE_CAP_MAGNITUDES[args.en_csf_angle_cap_magnitude].radians)
        if args.no_pairs:
            if args.shots / len(filtered_CSFs) < 1:
                raise ValueError("Fewer shots than CSFs to sample from")

            if args.export_pair_amplitudes:
                print("[export_pair_amplitudes] diagnostics unavailable: --no_pairs "
                      "samples directly from CSFs, so no UCSFs (and no pair-amplitude "
                      "pool/selection) are ever built.", file=sys.stderr)

            tagged_states = [
                (csf,
                 f"csf_{i}"
                 f"|sen={len(filtered_SOMO_DMO[i][0])}"
                 f"|ndets={len(csf[0])}"
                 f"|somo={list(filtered_SOMO_DMO[i][0])}"
                 f"|dmo={list(filtered_SOMO_DMO[i][1])}")
                for i, csf in enumerate(filtered_CSFs)
            ]
            _ucsf_infix = ""
        else:
            excluded_mo = list(range(lowest_mo_ucsf)) + list(range(highest_mo_ucsf + 1, obt_spatial.shape[0]))# duh

            # Resolve psi_ref's seniority sector up front: it is part of the
            # UCSF cache key, so it must be pinned to a concrete value BEFORE
            # the key is built
            theta_ref_seniority = None
            if args.pair_amplitude_source == "en-csf":
                if args.theta_ref_hf:
                    theta_ref_seniority = "hf"
                else:
                    _nactorb = highest_mo_csf - lowest_mo_csf + 1
                    _nelact = nelec - lowest_mo_csf * 2
                    _sen_max = per_csf_thetas.max_attainable_seniority(_nactorb, _nelact)
                    theta_ref_seniority = (
                        _sen_max if args.theta_ref_seniority is None else args.theta_ref_seniority) # code smell; this should just fail if the used doesn't specificy a seniority sector
                    if theta_ref_seniority > _sen_max:
                        raise ValueError(
                            f"--theta_ref_seniority {theta_ref_seniority} exceeds the maximum "
                            f"attainable seniority {_sen_max} for the CSF active space "
                            f"[{lowest_mo_csf}, {highest_mo_csf}] ({_nelact} electrons in "
                            f"{_nactorb} orbitals)")

            if cache_dir:
                mo_energy_path = None
                # Irrelevant to "en" (it never reads orbene) -- skip resolving/hashing
                # the sidecar file so its content can't spuriously bust the UCSF cache.
                if args.pair_amplitude_source == "mp2" and args.orbene_source in ("auto", "sidecar"):
                    mo_energy_path = _resolve_sidecar_path(args.input, args.mo_energy_file)
                mo_energy_fp = cache_file_fingerprint(mo_energy_path) if mo_energy_path else None
                ucsf_key, ucsf_fields = ucsf_cache_key(
                    csf_fields=csf_fields,
                    orbene_source=args.orbene_source,
                    mo_energy_fingerprint=mo_energy_fp,
                    lowest_mo_ucsf=lowest_mo_ucsf,
                    highest_mo_ucsf=highest_mo_ucsf,
                    mp2_ampld_thrsh=mp2_ampld_thrsh,
                    avo=args.avo,
                    pair_amplitude_source=args.pair_amplitude_source,
                    theta_ref_seniority=theta_ref_seniority,
                    supplement_en_by_mp2=args.supplement_en_by_mp2,
                    mol_stem=_mol_stem,
                    csf_span_weight_threshold=args.csf_span_weight_threshold,
                    en_csf_angle_cap_magnitude=args.en_csf_angle_cap_magnitude,
                    ucsf_pair_excitation_order=args.ucsf_pair_excitation_order,
                    ucsf_pair_excitation_order_seed=args.ucsf_pair_excitation_order_seed,
                )
                loaded = cache_load_entries(cache_dir, ucsf_key)
                if loaded is not None:
                    cached_ucsfs, _ = loaded

            pair_diagnostics = None
            theta_summary = None
            psi_ref = psi_ref_info = None
            if cached_ucsfs is not None:
                ucsfs = cached_ucsfs
                print("Loaded", len(ucsfs), "UCSFs from cache")
                if args.pair_amplitude_source == "en-csf":
                    theta_summary = cache_load_theta_summary(cache_dir, ucsf_key) if cache_dir else None 
                    if theta_summary is not None:
                        per_csf_thetas.print_theta_summary(theta_summary, source="cache")
                if args.export_pair_amplitudes:
                    print("[export_pair_amplitudes] per-row diagnostics unavailable: this run "
                          "hit the UCSF cache, so the pair-amplitude pool/selection was never "
                          "(re)computed. Rerun without --cache_dir, or with a cache_dir "
                          "that doesn't already hold this key, to force regeneration. ",
                          file=sys.stderr)
            elif args.avo:
                _ucsf_result = ucsfs_from_avo(filtered_CSFs, lowest_mo_csf,
                                    highest_mo_csf, Enuc, obt, tbt, orbene,
                                    mp2_ampld_thrsh, nparal,
                                    pair_amplitude_source=args.pair_amplitude_source,
                                    onvec_ref=onvec_ref,
                                    return_pair_diagnostics=args.export_pair_amplitudes)
                if args.export_pair_amplitudes:
                    ucsfs, pair_diagnostics = _ucsf_result
                else:
                    ucsfs = _ucsf_result
            else:
                if args.pair_amplitude_source == "en-csf":
                    psi_ref, psi_ref_info = en_csf_reference_state(
                        args.theta_ref_hf, theta_ref_seniority, obt_spatial.shape[0], nelec, lowest_mo_csf, highest_mo_csf,
                        Enuc, obt, tbt, nparal)
                    _checkpoint("psi_ref_construction")

                _want_summary = args.pair_amplitude_source == "en-csf"
                _ucsf_result = UCSFs_from_pair_amplitudes(filtered_CSFs, filtered_SOMO_DMO, 
                                                        lowest_mo_csf, highest_mo_csf, Enuc, obt, tbt, orbene,
                                                        mp2_ampld_thrsh, nparal, excluded_mo,
                                                        pair_amplitude_source=args.pair_amplitude_source,
                                                        onvec_ref=onvec_ref,
                                                        return_pair_diagnostics=args.export_pair_amplitudes,
                                                        return_theta_summary=_want_summary,
                                                        psi_ref=psi_ref, psi_ref_info=psi_ref_info,
                                                        n_spatialmo=obt_spatial.shape[0], nelec=nelec,
                                                        supplement_en_by_mp2=args.supplement_en_by_mp2,
                                                        pair_selection_out=pair_selection_of_run,
                                                        angle_cap=en_csf_angle_cap,
                                                        ucsf_pair_excitation_order=args.ucsf_pair_excitation_order,
                                                        ucsf_pair_excitation_order_seed=args.ucsf_pair_excitation_order_seed,
                                                        fcidump_path=args.input,
                                                        fermi_level_distance_in_any_frame=args.fermi_level_distance_in_any_frame)
                # Flat-tuple opt-ins, in declaration order: summary then diagnostics.
                _rest = list(_ucsf_result[1:]) if isinstance(_ucsf_result, tuple) else []
                ucsfs = _ucsf_result[0] if isinstance(_ucsf_result, tuple) else _ucsf_result
                if _want_summary:
                    theta_summary = _rest.pop(0)
                if args.export_pair_amplitudes:
                    pair_diagnostics = _rest.pop(0)
                if theta_summary is not None:
                    per_csf_thetas.print_theta_summary(theta_summary, source="computed")

            if pair_selection_of_run:
                pair_selection_of_run = stamped_pair_selection(pair_selection_of_run, filtered_CSFs)
            if cache_dir and cached_ucsfs is None:
                # en-csf: the pair selection goes into the entry before it is published, so a run that rebuilds the
                # angles (previous_round_psi0) always finds it there
                cache_save_entries(cache_dir, ucsf_key, ucsf_fields, ucsfs,
                                    theta_summary=theta_summary,
                                    write_extra_files=((lambda directory: keep_pair_selection(directory, pair_selection_of_run))
                                                       if pair_selection_of_run else None))

            if pair_diagnostics is not None:
                pool_rows, selection_rows = pair_diagnostics
                # Mirrors the _sen_infix/_shots convention write_shot_allocation's
                # stem already uses below (see its own comment): without these,
                # two runs that only differ in --seniorities/--max_seniority (a
                # real sweep dimension -- see parameter_sweep_naive_grid_search.py)
                # would route different CSF/UCSF content into identically-named
                # files under the same --output_dir and silently overwrite
                # each other.
                _pair_amp_sen_infix = (
                    "-".join(str(s) for s in target_seniorities) if target_seniorities is not None
                    else str(args.max_seniority)
                )
                _pair_amp_stem = (
                    f"_{_mol_stem}_csf{lowest_mo_csf}-{highest_mo_csf}"
                    f"_ucsf{lowest_mo_ucsf}-{highest_mo_ucsf}"
                    f"_sen{_pair_amp_sen_infix}_shots{args.shots}_mp2thrsh{mp2_ampld_thrsh}"
                    f"_amp{args.pair_amplitude_source}_orbene{args.orbene_source}"
                    + (f"_tref{theta_ref_seniority}" if theta_ref_seniority is not None else "")
                )
                write_pair_amplitude_pool(pool_rows, args.output_dir,
                                          args.pair_amplitude_source,
                                          f"pair_amplitude_pool{_pair_amp_stem}.csv")
                write_csf_pair_selection(selection_rows, args.output_dir,
                                         args.pair_amplitude_source,
                                         f"csf_pair_selection{_pair_amp_stem}.csv",
                                         theta_ref_seniority=theta_ref_seniority)

            ucsf_cache_entry_dir = os.path.join(cache_dir, ucsf_key) if cache_dir else None
            pair_selection = None
            if admits_sectors:
                # the seed sectors' pair selection: built by this run, else kept in the cache entry
                pair_selection = pair_selection_of_run or read_pair_selection(ucsf_cache_entry_dir, filtered_CSFs)
                if pair_selection is None:
                    raise RuntimeError(f"the UCSF cache entry {ucsf_cache_entry_dir} holds no pair selection for this run's "
                                       "seed CSFs; remove it so it is built again")
            pair_selection_of_run = None      # not kept alive through sampling unless the admitted sectors' builder needs it

            print("Qty of UCSFs", len(ucsfs))
            if args.shots / len(ucsfs) < 1:
                raise ValueError("Fewer shots than UCSFs")

            _ucsf_infix = f"_ucsf{lowest_mo_ucsf}-{highest_mo_ucsf}"
            if not admits_sectors:
                tagged_states = [
                    (ucsf,
                     f"ucsf_{i}"
                     f"|ndets={len(ucsf[0])}"
                     f"|lead_sen={seniority(ucsf[0][np.argmax(np.abs(ucsf[2]))])}")
                    for i, ucsf in enumerate(ucsfs)
                ]
            else:
                # A sector's uid and rank are those it has in the list of every sector of the run's seniorities
                # (open_shell_sectors: the i of ucsf_<i> and of the state's random stream), computed from its open-shell
                # pattern, so the run draws what a run over that whole list would draw.
                sector_space = (obt_spatial.shape[0], nelec, lowest_mo_csf, highest_mo_csf)
                run_seniorities = [s for s in (target_seniorities if target_seniorities is not None
                                               else range(0, args.max_seniority + 1, 2))
                                   if s <= per_csf_thetas.max_attainable_seniority(highest_mo_csf - lowest_mo_csf + 1,
                                                                                   nelec - 2 * lowest_mo_csf)]

                def sector_tag(mask):
                    open_shells = open_shell_sectors.sector_orbitals(mask)
                    if len(open_shells) not in run_seniorities or not all(lowest_mo_csf <= p <= highest_mo_csf for p in open_shells):
                        return None      # outside the run's seniorities or its CSF window: never admitted
                    return (open_shell_sectors.sector_uid(mask, *sector_space, run_seniorities),
                            open_shell_sectors.sector_rank(mask, *sector_space, run_seniorities))

                seed_tags = [sector_tag(int(mask)) for mask in open_shell_masks(np.array([ucsf[0][0] for ucsf in ucsfs]))]
                for ucsf, (uid, _) in zip(ucsfs, seed_tags):
                    if f"|ndets={len(ucsf[0])}|" not in uid:
                        raise RuntimeError(f"seed state {uid} lists {len(ucsf[0])} determinants: not its sector's whole set")
                tagged_states = sorted(((ucsf, uid) for ucsf, (uid, _) in zip(ucsfs, seed_tags)),
                                       key=lambda entry: dict(seed_tags)[entry[1]])
                sector_states = SectorStatesAtAdmission(
                    pair_selection=pair_selection, uids=[uid for uid, _ in seed_tags], sector_tag=sector_tag,
                    sector_csf=lambda mask: open_shell_sectors.sector_csf(mask, *sector_space),
                    pair_selection_of=lambda csfs, somo_dmo: compute_pair_selection(
                        csfs, somo_dmo, lowest_mo_csf, highest_mo_csf, Enuc, obt, tbt, orbene, mp2_ampld_thrsh, nparal,
                        excluded_mo=excluded_mo, pair_amplitude_source=args.pair_amplitude_source, onvec_ref=onvec_ref,
                        ucsf_pair_excitation_order=args.ucsf_pair_excitation_order,
                        ucsf_pair_excitation_order_seed=args.ucsf_pair_excitation_order_seed, fcidump_path=args.input,
                        nelec=nelec, fermi_level_distance_in_any_frame=args.fermi_level_distance_in_any_frame),
                    Enuc=Enuc, obt=obt, tbt=tbt, n_spatialmo=obt_spatial.shape[0], nelec=nelec, actmo_start=lowest_mo_csf,
                    actmo_end=highest_mo_csf, fcidump_path=args.input, nparal=nparal, cache_dir=cache_dir,
                    ucsf_cache_key=ucsf_key if cache_dir else None, supplement_en_by_mp2=args.supplement_en_by_mp2,
                    angle_cap=en_csf_angle_cap)

        if args.no_pairs:
            _ucsf_ckpt_label = "no_pairs_skip"
        elif cache_dir:
            _ucsf_ckpt_label = "ucsf_generation (cache hit)" if cached_ucsfs is not None else "ucsf_generation (cache miss)"
        else:
            _ucsf_ckpt_label = "ucsf_generation"
        _checkpoint(_ucsf_ckpt_label)

        if args.approx_clairvoyance_exp:
            shot_allocator = estimate_optimal_sample_allocation_exp(
                tagged_qsense_states=tagged_states, total_shots=args.shots,
                Enuc=Enuc, obt=obt, tbt=tbt,
                gamma=args.exp_gamma)
        elif args.approx_clairvoyance_boltzmann:
            shot_allocator = estimate_optimal_sample_allocation_boltzmann(
                tagged_qsense_states=tagged_states, total_shots=args.shots,
                Enuc=Enuc, obt=obt, tbt=tbt,
                beta_de=args.boltzmann_beta)
        elif not args.clairvoyant:
            shot_allocator = {uid: args.shots // len(tagged_states) for _, uid in tagged_states}
        else:
            shot_allocator = calculate_optimal_sample_allocation(fci_state_df=df_fci, tagged_qsense_states=tagged_states, total_shots=args.shots, clairvoyant_cutoff=clairvoyant_cutoff)

        print("Shot allocation (pre-adaptive):", shot_allocator)
        _checkpoint("shot_allocation")

        # ------------------------------------------------------------------
        # Memory-efficient sampling: deduplicate on the fly to avoid storing
        # all 'shots' SD objects in memory (10M SDs × ~1.3 KB = ~13 GB).
        # Instead we keep only unique SDs in a dict keyed by their integer
        # fingerprint, which typically stays at a few hundred entries.
        # ------------------------------------------------------------------
        unique_sd_map = {}  # sd_decimal -> sd object
        round_history: Optional[List[Dict[str, Any]]] = None  # only populated on the adaptive path
        round_summary: Optional[List[Dict[str, Any]]] = None  # only populated on the adaptive path
        round_ground_states: List[Dict[str, Any]] = []         # --export_subspace_ground_states, adaptive path only
        first_drawn_round: List[int] = []                       # per bag position: the first kept round it was drawn by (0: not)

        if not args.adaptive_sampling:
            for i_state, (state, uid) in enumerate(tagged_states):
                n_shots = shot_allocator.get(uid, 0)
                sampled_sds = sample_from_csf(
                    state, n_shots=n_shots, method="honest",
                    rng=np.random.default_rng([args.seed, 0, i_state]) if args.per_state_seeding else rng,
                    flat=args.flat_sampling_within_each_state)

                # Deduplicate immediately — only keep novel SDs. Enrichment
                # (check_and_enrich_ucsf) is applied later, once, on this
                # deduped set (see below) rather than per raw sample: at large
                # --shots the same handful of high-probability determinants get
                # drawn repeatedly, and enrichment is expensive per call (up to
                # O(C(seniority, seniority//2)) flip variants) — enriching every
                # raw draw made this stage scale O(shots) instead of O(unique
                # raw dets).
                for sd in sampled_sds:
                    key = sd[1][0]
                    if key not in unique_sd_map:
                        unique_sd_map[key] = sd
                        
        elif args.adaptive_sampling:
            wisdom = shot_allocator

            scorer_args = ReoptScorerArgs(
                Enuc=Enuc,
                obt=obt,
                tbt=tbt,
                fcidump_path=args.input,
                nelec=nelec,
                eigensolver_tol=(args.eigensolver_tol if args.eigensolver_tol is not None else 1e-8),
                explicit_access_to_qsense_amplitudes=not args.no_explicit_access_to_qsense_amplitudes,
                # sector admission sums H|psi_0> by sector over the determinants of the CSF window only
                orbital_window=(lowest_mo_csf, highest_mo_csf) if admits_sectors else None,
            )

            # built once; each scorer below that needs psi_0 takes it (it loads the Hamiltonian on its first call)
            round_diagonalizer = make_pyci_diagonalizer(args.input, nelec, total_spin=target_total_spin)

            # Choose scorer
            if args.adaptive_sampling_scorer == "en":
                scorer_args.diagonalize_fn = round_diagonalizer
                scorer = make_en_scorer(scorer_args)

            elif args.adaptive_sampling_scorer == "en_config":
                scorer_args.diagonalize_fn = round_diagonalizer
                scorer = make_en_config_scorer(scorer_args)

            elif args.adaptive_sampling_scorer == "residual_norm":
                scorer_args.diagonalize_fn = round_diagonalizer
                scorer = make_residual_norm_scorer(scorer_args)

            elif args.adaptive_sampling_scorer == "uniform_sectors":
                scorer = make_uniform_scorer()
                if args.sector_admission_scorer is not None:     # admission needs psi_0 every round; the allocation stays uniform
                    scorer_args.diagonalize_fn = round_diagonalizer

            elif args.adaptive_sampling_scorer == "en_bandit_loo":
                if args.adaptive_n_rounds < 2:
                    print("WARNING: en_bandit_loo scorer with adaptive_n_rounds=1 — "
                          "UCB never fires (round 0 always falls back to uniform). "
                          "Consider adaptive_n_rounds >= 2.")
                scorer_args.diagonalize_fn = round_diagonalizer
                scorer = make_en_bandit_loo_scorer(
                    scorer_args,
                    window=args.en_bandit_window,
                    beta=args.en_bandit_beta,
                    remember_only_the_good_times=args.en_bandit_skip_unfunded,
                )

            elif args.adaptive_sampling_scorer == "en_bandit_block":
                if args.adaptive_n_rounds < 2:
                    print("WARNING: en_bandit_block scorer with adaptive_n_rounds=1 — "
                          "UCB never fires (round 0 always falls back to uniform). "
                          "Consider adaptive_n_rounds >= 2.")
                scorer_args.diagonalize_fn = round_diagonalizer
                scorer = make_en_bandit_block_scorer(
                    scorer_args,
                    window=args.en_bandit_window,
                    beta=args.en_bandit_beta,
                    remember_only_the_good_times=args.en_bandit_skip_unfunded,
                )

            elif args.adaptive_sampling_scorer == "en_bandit_loo_goodturing":
                if args.adaptive_n_rounds < 2:
                    print("WARNING: en_bandit_loo_goodturing scorer with adaptive_n_rounds=1 — "
                          "UCB never fires (round 0 always falls back to uniform). "
                          "Consider adaptive_n_rounds >= 2.")
                scorer_args.diagonalize_fn = round_diagonalizer
                scorer = make_en_bandit_loo_goodturing_scorer(
                    scorer_args,
                    window=args.en_bandit_window,
                    beta=args.en_bandit_beta,
                    remember_only_the_good_times=args.en_bandit_skip_unfunded,
                )

            else:
                raise ValueError(
                    f"Unknown adaptive scorer: {args.adaptive_sampling_scorer}")

            def keep_round_ground_state(*, round, energy, eigensolver_tol, bag, coefficients, enrichment_only_decimals,
                                        active_uids, shots):
                # the bag only grows, in order (adaptive_sample), so a round's bag is the first len(bag) determinants of the
                # returned one; whether each was drawn by now is read here, as spin partners can be drawn in a later round
                first_drawn_round.extend([0] * (len(bag) - len(first_drawn_round)))
                for i, sd in enumerate(bag):
                    if not first_drawn_round[i] and int(sd[1][0]) not in enrichment_only_decimals:
                        first_drawn_round[i] = round
                round_ground_states.append(dict(
                    round=round, energy=energy, eigensolver_tol=np.nan if eigensolver_tol is None else eigensolver_tol,
                    bag_size=len(bag), coefficients=np.array(coefficients, dtype=float),
                    active_uids=np.array(active_uids, dtype=str), active_shots=np.array(shots, dtype=np.int64)))

            unique_sds_adaptive, shot_allocator, round_history, round_summary = adaptive_sample(
                tagged_states=tagged_states,
                total_shots=args.shots,
                wisdom=wisdom,
                scorer=scorer,
                rng=rng,
                scorer_args=scorer_args,
                n_rounds=args.adaptive_n_rounds,
                enrich_list_fn=spin_complete_determinant_list if args.enrich_between_rounds else None,
                per_state_seed=args.seed if args.per_state_seeding else None,
                first_round_uniform_frac=args.first_round_uniform_frac,
                sector_of=({uid: int(uid.rsplit("lead_sen=", 1)[1]) for _, uid in tagged_states}
                           if args.gradual_sector_growth and not admits_sectors else None),
                sector_admission_scorer=args.sector_admission_scorer,
                sector_admission_threshold=args.sector_admission_threshold,
                on_round_ground_state=keep_round_ground_state if args.export_subspace_ground_states else None,
                flat_sampling_within_each_state=args.flat_sampling_within_each_state,
                rank_of_uid=dict(seed_tags) if admits_sectors else None,
                sector_tag_fn=sector_tag,
                sector_states_fn=sector_states.states_of_sectors if admits_sectors else None,
                **schedule_options,
            )
            if admits_sectors:
                # the rebuilt angles' tiers, one line per admission round (the [THETA] line describes the round-1 angles);
                # to stderr like [THETA], parsed by the sweep driver into the record's theta_tiers_rebuilt
                for row in round_summary:
                    if row.get("rebuild_rebuilt"):
                        print(f"[THETA_REBUILD] round={row['round']} "
                              + " ".join(f"{k}={row[f'rebuild_{k}']}" for k in ("rebuilt", "direct", "donor", "discarded",
                                                                               "capped", "cache")),
                              file=sys.stderr)

            for sd in unique_sds_adaptive:
                key = sd[1][0]
                if key not in unique_sd_map:
                    unique_sd_map[key] = sd

        _checkpoint("adaptive_sampling" if args.adaptive_sampling else "sampling")

        if args.export_allocation or args.export_round_history or args.export_subspace_ground_states:
            _mol_stem = os.path.splitext(os.path.basename(args.input))[0]
            _alloc_method = (
                f"clairvoyant_cut{args.clairvoyant_cutoff}" if args.clairvoyant
                else f"exp_g{args.exp_gamma}" if args.approx_clairvoyance_exp
                else f"boltz_b{args.boltzmann_beta}" if args.approx_clairvoyance_boltzmann
                else "uniform"
            )

            if args.adaptive_sampling:
                _adaptive_sampling_infix = (
                    f"_adaptive"
                    f"_scorer{args.adaptive_sampling_scorer}"
                    f"_expl{args.exploration}"
                    f"_adapt{args.adaptation}"
                    f"_rounds{args.adaptive_n_rounds}"
                )
                # Same collision-avoidance reasoning: without this, different
                # --eigensolver_tol runs of the same scorer/rounds collide and
                # silently overwrite each other's exported round_history/allocation
                # file. Applies to every adaptive scorer (not just the bandit ones),
                # since eigensolver_tol governs the round-loop's E0 for all of them.
                if args.eigensolver_tol is not None:
                    _adaptive_sampling_infix += f"_tol{args.eigensolver_tol}"
                # Only appended when set, so existing filenames are unchanged.
                if args.enrich_between_rounds:
                    _adaptive_sampling_infix += "_enrichrounds"
                if args.enforce_spin_symmetry:
                    _adaptive_sampling_infix += f"_spinS{TOTAL_SPIN}"
                if args.gradual_sector_growth:
                    _adaptive_sampling_infix += (
                        f"_sectors{args.initial_sectors}_step{args.sector_step}")
                if args.first_round_uniform_frac is not None:
                    _adaptive_sampling_infix += f"_firstrounduniformfrac{args.first_round_uniform_frac.replace('/', '-')}"
                if args.sector_admission_scorer is not None:
                    _adaptive_sampling_infix += (f"_admit{SECTOR_ADMISSION_FILE_TOKENS[args.sector_admission_scorer]}"
                                                 f"{args.sector_admission_threshold}")
                _adaptive_sampling_infix += en_csf_angle_file_infix(args.en_csf_angle_reference,
                                                                    args.en_csf_angle_donor_source)
                # en_bandit_loo/en_bandit_block/en_bandit_loo_goodturing are parameterized
                # by window and beta; without these in the filename, different window/beta
                # runs of the same scorer collide and silently overwrite each other's
                # exported shot_allocation file.
                if args.adaptive_sampling_scorer in ("en_bandit_loo", "en_bandit_block", "en_bandit_loo_goodturing"):
                    _adaptive_sampling_infix += (
                        f"_window{args.en_bandit_window}"
                        f"_beta{args.en_bandit_beta}"
                    )
                    # Only appended when set, so existing filenames for runs predating
                    # this flag are unchanged.
                    if args.en_bandit_skip_unfunded:
                        _adaptive_sampling_infix += "_skipunfunded"
                # 'en' is the only scorer that reads explicit_access_to_qsense_amplitudes
                # (see ReoptScorerArgs); without this in the filename, an --en scorer
                # run with --no_explicit_access_to_qsense_amplitudes collides with the
                # default (True) run and silently overwrites its exported file.
                if (args.adaptive_sampling_scorer in ("en", "en_config", "residual_norm")
                        and args.no_explicit_access_to_qsense_amplitudes):
                    _adaptive_sampling_infix += "_noqsenseamp"
            else:
                _adaptive_sampling_infix = ""


            _sen_infix = (
                "-".join(str(s) for s in target_seniorities) if target_seniorities is not None
                else str(args.max_seniority)
            )

            _fname_stem = (
                f"_{_mol_stem}"
                f"_csf{lowest_mo_csf}-{highest_mo_csf}"
                f"{_ucsf_infix}"
                f"_sen{_sen_infix}"
                f"_shots{args.shots}"
                f"_{_alloc_method}"
                f"{_adaptive_sampling_infix}"
            )

            if args.export_allocation:
                write_shot_allocation(shot_allocator, args.output_dir,
                                       f"shot_allocation{_fname_stem}.txt")

            if args.export_round_history:
                # validate_arguments guarantees --adaptive_sampling is set here,
                # so round_history/round_summary were populated by adaptive_sample() above.
                write_round_history(round_history, args.output_dir,
                                     f"round_history{_fname_stem}.csv")
                write_round_summary(round_summary, args.output_dir,
                                     f"round_summary{_fname_stem}.csv")
                listed = ucsf_state_rows(tagged_states)
                if admits_sectors:
                    # every sector with a history row: the admitted ones and those scored and never admitted, from their uids
                    seed_uids = {uid for uid, _, _ in listed}
                    for uid in dict.fromkeys(row["uid"] for row in round_history):
                        if uid not in seed_uids:
                            mask = open_shell_sectors.sector_at_rank(int(uid.split("|")[0][len("ucsf_"):]), *sector_space,
                                                                     run_seniorities)
                            listed.append((uid, list(open_shell_sectors.sector_orbitals(mask)),
                                           open_shell_sectors.sector_determinant_count(mask, *sector_space)))
                    listed.sort(key=lambda row: int(row[0].split("|")[0][len("ucsf_"):]))
                write_ucsf_states(listed, round_history, args.output_dir,
                                  f"ucsf_states{_fname_stem}.csv")
                if getattr(scorer, "diagnostics", None):
                    write_scorer_diagnostics(scorer.diagnostics, args.output_dir,
                                             f"scorer_diagnostics{_fname_stem}.csv")

            if round_ground_states:
                # one file per cell, like the other round files (and as short: names reach the 255-byte limit): the last
                # kept round's bag once, then per round its size, E0 and psi_0 on it, and its active states and shots
                alpha, beta = determinant_strings(unique_sds_adaptive[:round_ground_states[-1]["bag_size"]])
                per_round = {f"{name}_round{state['round']}": state[name] for state in round_ground_states
                             for name in ("coefficients", "active_uids", "active_shots")}
                write_subspace_ground_state(
                    args.output_dir, f"round_psi0{_fname_stem}.npz", fcidump=args.input, norb=obt_spatial.shape[0],
                    alpha_strings=alpha, beta_strings=beta, first_drawn_round=np.array(first_drawn_round[:len(alpha)]),
                    **{name: np.array([state[name] for state in round_ground_states])
                       for name in ("round", "energy", "eigensolver_tol", "bag_size")},
                    **per_round)
            elif args.export_subspace_ground_states:
                print("--export_subspace_ground_states: no round was diagonalized (non-adaptive sampling, or a scorer "
                      "without psi_0), so there is no round_psi0 file", file=sys.stderr)

        unique_sds = list(unique_sd_map.values())

        # Pre-enrichment composition, logged unconditionally (cheap: just
        # counting seniorities of an already-computed list). check_and_enrich_ucsf's
        # recursive_flips cost is combinatorial in EACH SD's own unpaired-orbital
        # count, so it depends on this pre-enrichment mix, not on shots or the
        # final post-enrichment set size below -- logging it lets that be
        # correlated against the post_sample_enrichment TIMING line downstream.
        _pre_enrich_seniorities = np.array(
            [seniority(sd[0][0]) for sd in unique_sds], dtype="int32"
        )
        print("===== unique SDs (pre-enrichment) ======")
        for sen in sorted(set(_pre_enrich_seniorities.tolist())):
            print(f"Seniority = {sen}: ", len(np.where(_pre_enrich_seniorities == sen)[0]))
        print("Total", len(unique_sds))
        print("="*20)

        # Apply enrichment once, after sampling+dedup, for both adaptive and
        # non-adaptive paths — never per raw sample (see comment above).
        if args.enrich_samples:
            # check_and_enrich_ucsf on every determinant, first occurrence of each key kept (vectorized, same list)
            unique_sds = spin_complete_determinant_list(unique_sds)
            _checkpoint("post_sample_enrichment")

        seniorities = []

        print("===== unique SDs ======") # flashy signals makes parsing easier
        for sd in unique_sds:
            seniorities.append(seniority(sd[0][0]))

        seniorities = np.array(seniorities, dtype="int32")
        for sen in sorted(set(seniorities.tolist())):
            print(f"Seniority = {sen}: ", len(np.where(seniorities == sen)[0]))
        print("Total", len(unique_sds))
        print("="*20)

        if args.sample_only:
            write_sampled_sds(unique_sds, args.sample_output)
            print(f"[TIMING] total: {time.perf_counter() - _t_start:.3f}s", file=sys.stderr)
            exit(0)
    else:
        unique_sds = read_sds_from_file(args.read_from)
        _checkpoint("read_sds_from_file")

        # Apply enrichment to the read SDs (post-read, before energy computation)
        if args.enrich_samples:
            # check_and_enrich_ucsf on every determinant, first occurrence of each key kept (vectorized, same list)
            unique_sds = spin_complete_determinant_list(unique_sds)
            _checkpoint("read_only_enrichment")

        print("===== unique SDs ======") # flashy signals makes parsing easier
        print("Total", len(unique_sds))
        print("="*20)

    # Now we have unique_sds either from sampling or from reading a file
    if len(unique_sds) < 2:
        # Both solvers below need at least 2 determinants (pyci's op.solve(n=1, ...)
        # requires nev <= n-1, i.e. n >= 2): a legitimate empty/singleton subspace, not a bug.
        print(f"ERROR: only {len(unique_sds)} determinant(s) survived sampling "
              f"(need at least 2 to solve for an eigenvalue). This usually means --shots "
              f"is too small. Exiting.", file=sys.stderr)
        sys.exit(1)

    if not args.split_spins:
        ham = pyci.hamiltonian(args.input)
        occs = (fcidump_data["NELEC"] // 2, fcidump_data["NELEC"] - fcidump_data["NELEC"] // 2) # this is lo-key a bug, we shouldn't just assume spin zero
        wfn = pyci.fullci_wfn(ham.nbasis, *occs)
        for sd in unique_sds:
            a_str, b_str = spinorb_to_ab_bitstrings(sd[0][0])
            wfn.add_det([a_str, b_str])

        op = pyci.sparse_op(ham, wfn)
        final_tol = args.eigensolver_tol if args.eigensolver_tol is not None else 1.0e-9
        e0, vec = ground_state(op, wfn, ham.ecore, tol=final_tol, total_spin=target_total_spin)
        e_vals, e_vecs5 = np.array([e0]), vec[np.newaxis, :]
        print(f"Number of determinants: {len(wfn)}")
        _checkpoint("diagonalization")

        spin_result = compute_spin_expectation(
            [sd[0][0] for sd in unique_sds], e_vecs5[0, :], obt_spatial.shape[0], *occs)
        if spin_result is not None:
            ss, multiplicity = spin_result
            sz = 0.5 * (occs[0] - occs[1])
            print(f"[SPIN] <S^2>={ss:.6f}  2S+1={multiplicity:.6f}  <Sz>={sz:.6f}"
                  + (f"  (enforced S={TOTAL_SPIN})" if args.enforce_spin_symmetry else ""), file=sys.stderr)
        else:
            print("[SPIN] skipped: active space too large for the dense FCI-vector "
                  "embedding spin_square needs", file=sys.stderr)
        _checkpoint("spin_expectation")
        print(f"[TIMING] total: {time.perf_counter() - _t_start:.3f}s", file=sys.stderr)
        print(e_vals[0])

        rotation = None
        if args.rotate_orbitals:
            if fcidump_data.get("MS2", 0) != 0:
                # write_rotated_fcidump (orbital_rotation_utils.py) always
                # writes MS2=0, which would silently corrupt the header for
                # any non-minimal-spin system. (The `occs` computed above
                # from a naive NELEC//2 split is itself not MS2-aware either
                # -- a separate, pre-existing issue in the base diagonalization,
                # not introduced or fixed by this guard.)
                raise NotImplementedError(
                    "--rotate_orbitals is not implemented for FCIDUMPs with MS2 != 0 "
                    "(write_rotated_fcidump always writes MS2=0)."
                )
            # obt_spatial is already in scope (from load_molecular_data); tbt_spatial isn't returned by that function (many other call sites across the repo
            # unpack its return tuple positionally, so its signature isn't touched here) -- recover it from the alpha-alpha-alpha-alpha block of the
            # spin-orbital tbt, which is already in scope and embeds it verbatim
            # (see tbt_phys_spatial_to_spin in utilcsf.py).
            tbt_spatial = tbt[0::2, 0::2, 0::2, 0::2]

            rotation = run_rotation_and_report(
                obt_spatial, tbt_spatial, Enuc, wfn, e_vecs5[0, :], e_vals[0],
                gradient_method=args.rotation_gradient_method, max_macro=args.rotation_max_macro,
                output_dir=args.rotation_output_dir,
                filename_tag=f"shots{args.shots}_seed{args.seed}_{args.rotation_gradient_method}",
                eigensolver_tol=final_tol,
                total_spin=target_total_spin,
            )

        if args.export_subspace_ground_states:
            # named after the sample file (the record's read_from: sampled_sds_<x>.txt -> final_state_<x>_<processing>.npz)
            # and the processing knobs a from-samples sweep crosses (spin completion, rotation; split spins is refused), so
            # several post-processings of one output directory never share a file
            sample_name = os.path.splitext(os.path.basename(args.read_from))[0].removeprefix("sampled_sds_")
            processing_name = (("enrich_" if args.enrich_samples else "noenrich_")
                               + (f"rotated_{args.rotation_gradient_method}_mm{args.rotation_max_macro}"
                                  if args.rotate_orbitals else "unrotated"))
            dets = wfn.to_det_array()              # (n, 2, 1) uint64: the solve's own order (norb <= 64, _spinorb_to_ab)
            final_state = dict(alpha_strings=dets[:, 0, 0], beta_strings=dets[:, 1, 0], energy_before_rotation=e_vals[0],
                               coefficients_before_rotation=e_vecs5[0, :], eigensolver_tol=final_tol, fcidump=args.input,
                               norb=obt_spatial.shape[0])
            if rotation is not None:
                # the rotated re-solve's wave function (PyCI add_dets_from_wfn) lists the same determinants in another
                # order: its coefficients are put in the unrotated order
                position = {det.tobytes(): i for i, det in enumerate(rotation["wfn"].to_det_array())}
                order = np.array([position[det.tobytes()] for det in dets])
                final_state.update(energy_after_rotation=rotation["E_final"],
                                   coefficients_after_rotation=np.asarray(rotation["coeffs"])[order],
                                   orbital_rotation=rotation["orbital_rotation"], rotation_macro_iterations=rotation["n_macro"],
                                   rotation_converged=rotation["converged"])
            write_subspace_ground_state(args.output_dir, f"final_state_{sample_name}_{processing_name}.npz", **final_state)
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
        # pyscf stops silently at 100 Davidson iterations by default, too few in some frames (bug ledger R-38); the lowest of
        # several roots (SPLIT_SPIN_DAVIDSON_NROOTS)
        myci.max_cycle = SPLIT_SPIN_DAVIDSON_MAX_CYCLE
        nroots = min(SPLIT_SPIN_DAVIDSON_NROOTS, len(ci_strs_a) * len(ci_strs_b))
        energies, civecs = pyscf.fci.selected_ci.kernel_fixed_space(myci, fcidump_data["H1"],
                                                                    eri,
                                                                    obt_spatial.shape[0], nelec,
                                                                    (ci_strs_a, ci_strs_b),
                                                                    ecore=fcidump_data["ECORE"],
                                                                    nroots=nroots)
        lowest = int(np.argmin(np.atleast_1d(energies)))
        if not np.atleast_1d(myci.converged)[lowest]:      # only the root kept must converge (as standard_sqd.py)
            raise RuntimeError(f"Split-spin Davidson did not converge in {myci.max_cycle} iterations "
                               f"({len(ci_strs_a)} x {len(ci_strs_b)} strings, lowest of {nroots} roots)")
        w = (float(np.atleast_1d(energies)[lowest]), civecs[lowest] if nroots > 1 else civecs)
        _checkpoint("diagonalization")

        civec = w[1]
        ss, multiplicity = pyscf.fci.selected_ci.spin_square(civec, obt_spatial.shape[0], nelec)
        neleca_actual = bin(ci_strs_a[0]).count("1")
        nelecb_actual = bin(ci_strs_b[0]).count("1")
        sz = 0.5 * (neleca_actual - nelecb_actual)
        print(f"[SPIN] <S^2>={ss:.6f}  2S+1={multiplicity:.6f}  <Sz>={sz:.6f}", file=sys.stderr)
        _checkpoint("spin_expectation")
        print(f"[TIMING] total: {time.perf_counter() - _t_start:.3f}s", file=sys.stderr)
        print(w[0])
