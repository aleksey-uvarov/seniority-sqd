import os
import csv
import shutil
import contextlib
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
from typing import Dict, List, Tuple, Optional, Union, Any, Callable, cast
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
    SELECT_IA_PAIRS_ENERGY_LOOP_ORDER,
    UCSF_PAIR_EXCITATION_ORDERS,
    ordered_pairs,
)
from fcidump_orbene import fcidump_to_utilcsf as _fcidump_to_utilcsf_fixed
from csf_ucsf_cache import (
    SEED_STATES_AS_DONORS,
    CacheEntryLock,
    csf_cache_key,
    ucsf_cache_key,
    lock_then_load as cache_lock_then_load,
    save_entries as cache_save_entries,
    load_entries as cache_load_entries,
    load_theta_summary as cache_load_theta_summary,
    file_fingerprint as cache_file_fingerprint,
)
import per_csf_thetas
import open_shell_sectors
import seed_reference_determinant
import seed_reference_name
from psi0_referenced_angles import read_pair_selection, stamped_pair_selection, write_pair_selection
from sector_states_at_admission import SectorStatesAtAdmission
from en_csf_angle_options import (
    DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE,
    DEFAULT_EN_CSF_ANGLE_REFERENCE,
    EN_CSF_ANGLE_CAP_MAGNITUDES,
    EN_CSF_ANGLE_REFERENCES,
    en_csf_angle_file_infix,
    en_csf_angle_option_errors,
)
from csf_span_screen import screen_csfs
from adaptive_round_policies import (
    DEFAULT_ROUNDS_POLICY,
    DEFAULT_SHOTS_PER_ROUND_POLICY,
    ROUNDS_POLICIES,
    SCORERS_WITH_AMPLITUDE_ACCESS,
    SHOTS_PER_ROUND_POLICIES,
    round_policy_option_errors,
    rounds_file_tag,
    shots_file_tag,
    shots_of_round_function,
    stop_reason_function,
    stop_reason_or_a_stop_file,
)
from utils_sample_reallocation_optimized import (
    new_pyci_operator_without_growth_copies,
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
    SECTOR_ADMISSION_SCORER,
    SECTOR_ADMISSION_SCORERS,
    SECTOR_ADMISSION_FILE_TOKENS,
    RESIDUAL_ROWS_PER_OPERATOR,
    _spinorb_to_ab,
    open_shell_masks,
)
from residual_outside_bag_across_rounds import ResidualOutsideBagAcrossRounds
from rounds_of_a_saved_run import read_saved_rounds
from orbital_rotation_utils import pyci_spin_square, require_the_rotation_engine, run_rotation_and_report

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
                           onvec_ref=None, ucsf_pair_excitation_order=SELECT_IA_PAIRS_ENERGY_LOOP_ORDER,
                           ucsf_pair_excitation_order_seed=None, fcidump_path=None, nelec=None, psi_ref=None):
    """The half of UCSFs_from_pair_amplitudes that does not depend on the angles' reference: the (i,a) pair pool and, per
    CSF, the selected pairs, their generator matrices, the pair-excitation spaces and their offsets. It is the expensive
    half (the 14o warm-ups spend nearly all their time here).

    ``ucsf_pair_excitation_order`` (main.py --ucsf_pair_excitation_order, ucsf_pair_excitation_orders.py): the order of each
    CSF's pairs. SELECT_IA_PAIRS_ENERGY_LOOP_ORDER (this function's default, not main.py's) is select_ia_pairs_parallel's
    energy loop, unchanged; every other order keeps the same pairs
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
    if ucsf_pair_excitation_order == SELECT_IA_PAIRS_ENERGY_LOOP_ORDER:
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

    selection: Dict[str, Any] = dict(list_CSF=list_CSF, sorted_ampld=sorted_mp2_ampld, sorted_ia=sorted_ia_pair, sorted_ecorr=sorted_mp2_Ecorr,
                     pair_ex_space=list_list_pair_ex_space, list_list_ia=list_list_ia, list_list_genmat=list_list_genmat,
                     sym_CSF_vec=list_sym_CSF_vec, start_end=list_UCSF_subspace_start_end)
    if pair_order_record is not None:      # only for an order other than the energy loop's, so its selections are unchanged
        selection["pair_order_record"] = pair_order_record
    return selection


def en_csf_reference_state(theta_ref_hf, theta_ref_seniority, n_spatialmo, nelec, actmo_start, actmo_end, Enuc, obt, tbt,
                           nparal, reference_determinant=None):
    """Fixed en-csf reference: a literal determinant, HF/Aufbau, or a seniority-sector ground state.

    A literal determinant supplies its diagonal physical energy without a sector solve; it need not be spin pure.
    This choice sets angles only and does not restrict the sampled sectors.
    """
    if reference_determinant is not None:
        reference, info = seed_reference_determinant.reference_state(reference_determinant, Enuc, obt, tbt)
        print(f"[ANGLE_REFERENCE] determinant={reference_determinant.text_over_every_orbital} "
              f"ndets=1 E_ref={info['E_ref']:.12f}")
        return reference, info
    if theta_ref_hf:
        return per_csf_thetas.build_hf_reference_state(n_spatialmo=n_spatialmo, nelec=nelec, actmo_start=actmo_start,
                                                       actmo_end=actmo_end, Enuc=Enuc, obt=obt, tbt=tbt)
    return per_csf_thetas.build_seniority_reference_state(n_spatialmo=n_spatialmo, nelec=nelec, actmo_start=actmo_start,
                                                          actmo_end=actmo_end, seniority=theta_ref_seniority, Enuc=Enuc,
                                                          obt=obt, tbt=tbt, nparal=nparal)


def seed_selection_and_reference(list_CSF, list_SOMO_DMO, actmo_start, actmo_end, Enuc, obt, tbt, orbene, mp2_ampld_thrsh,
                                 nparal, excluded_mo, pair_amplitude_source, onvec_ref, ucsf_pair_excitation_order,
                                 ucsf_pair_excitation_order_seed, fcidump_path, nelec, theta_ref_hf, theta_ref_seniority,
                                 n_spatialmo,
                                 seed_determinant: Optional[seed_reference_determinant.SeedReferenceDeterminant] = None,
                                 dense_reference_warning: Optional[str] = None):
    """Sector admission's seed: (pair selection, psi_ref, psi_ref_info). The pair selection comes first, and psi_ref is built
    only when some seed CSF has a selected pair; otherwise it is (selection, None, None), and no reference (dense at the
    maximum attainable seniority) is built. A seed at that seniority has no doubly occupied or no empty active orbital, so no
    pair (bug ledger O-55). Admission accepts only pair orders computed from the sector alone
    (ucsf_pair_excitation_orders.ORDERS_FROM_THE_SECTOR_ALONE), which do not read psi_ref. ``seed_determinant``
    (--seed_reference_determinant): psi_ref is that determinant, and theta_ref_* are not read (bug ledger O-56).
    ``dense_reference_warning``: printed on stderr just before a seniority-sector reference is built."""
    selection = compute_pair_selection(list_CSF, list_SOMO_DMO, actmo_start, actmo_end, Enuc, obt, tbt, orbene, mp2_ampld_thrsh,
                                       nparal, excluded_mo=excluded_mo, pair_amplitude_source=pair_amplitude_source,
                                       onvec_ref=onvec_ref, ucsf_pair_excitation_order=ucsf_pair_excitation_order,
                                       ucsf_pair_excitation_order_seed=ucsf_pair_excitation_order_seed,
                                       fcidump_path=fcidump_path, nelec=nelec)
    if not any(len(groups) for groups in selection["list_list_ia"]):
        return selection, None, None
    if seed_determinant is not None:
        psi_ref, psi_ref_info = seed_reference_determinant.reference_state(seed_determinant, Enuc, obt, tbt)
        return selection, psi_ref, psi_ref_info
    if dense_reference_warning is not None:
        print(dense_reference_warning, file=sys.stderr)
    psi_ref, psi_ref_info = en_csf_reference_state(theta_ref_hf, theta_ref_seniority, n_spatialmo, nelec, actmo_start,
                                                   actmo_end, Enuc, obt, tbt, nparal)
    return selection, psi_ref, psi_ref_info


def refuse_a_cached_seed_built_with_donors(theta_summary, entry_dir):
    """A UCSF cache entry read by a run with sector admission must not hold donor angles made under the rule before 2026-12-03,
    which borrowed from every sector of the connected seniorities (bug ledger O-55). Entries of the current rule say
    donors=seed_states and may hold donor angles borrowed from the seed states."""
    if (theta_summary is not None and theta_summary.get(per_csf_thetas.TIER_DONOR, 0) > 0
            and theta_summary.get("donors") != per_csf_thetas.SEED_STATES_AS_DONORS):
        raise RuntimeError(f"the UCSF cache entry {entry_dir} holds {theta_summary[per_csf_thetas.TIER_DONOR]} donor angles: "
                           "made when the seed's angles borrowed from every sector of the connected seniorities, not from "
                           "the seed states only; remove it so it is built again")


def refuse_a_cached_entry_of_an_admission_seed(theta_summary: Optional[Dict[str, Any]], entry_dir: str) -> None:
    """A run without sector admission must not read a UCSF cache entry of admission's seed, whose angles borrow from the seed
    states only. Its key is this run's only for an entry made before the key carried the donor rule (bug ledger O-58)."""
    if theta_summary is not None and theta_summary.get("donors") == per_csf_thetas.SEED_STATES_AS_DONORS:
        raise RuntimeError(f"the UCSF cache entry {entry_dir} was made by a sector-admission seed (en-csf donors: the seed "
                           "states only), not with the donors of every connected sector this run uses; use another "
                           "--cache_dir, or remove the entry so it is built again")


def seed_donor_rule(pair_amplitude_source: str, admits_sectors: bool) -> Optional[str]:
    """The UCSF cache key's en-csf donor rule: the seed states' own rows under sector admission, None (every connected
    sector) otherwise."""
    return SEED_STATES_AS_DONORS if pair_amplitude_source == "en-csf" and admits_sectors else None


def load_the_ucsf_cache_entry(cache_dir: str, key_arguments: Dict[str, Any], donor_rule: Optional[str]
                              ) -> Tuple[str, Dict[str, Any], Optional[Any]]:
    """(key, key fields, cached entry or None) of the UCSF cache (``key_arguments``: ucsf_cache_key's). With a donor rule the
    key carries it, and an entry made before it did is read where it is, under the key without it."""
    key, fields = ucsf_cache_key(**key_arguments, en_csf_angle_donors=donor_rule)
    loaded = cache_load_entries(cache_dir, key)
    if loaded is None and donor_rule is not None:
        earlier_key, earlier_fields = ucsf_cache_key(**key_arguments)
        earlier = cache_load_entries(cache_dir, earlier_key)
        if earlier is not None:
            return earlier_key, earlier_fields, earlier
    return key, fields, loaded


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
                               ucsf_pair_excitation_order=SELECT_IA_PAIRS_ENERGY_LOOP_ORDER,
                               ucsf_pair_excitation_order_seed=None,
                               fcidump_path=None,
                               donors_from_these_csfs=False):
    """``pair_selection_out``: a dict to receive compute_pair_selection's result (the reference-independent half; main
    keeps it in the UCSF cache entry for en-csf). ``pair_selection``: that result, computed before for the same
    ``list_CSF`` (e.g. kept in an older cache entry), used instead of computing it. ``angle_cap``: the en-csf angle cap,
    radians (per_csf_thetas.compute_per_csf_thetas; None: pi/4). ``ucsf_pair_excitation_order``, its seed and
    ``fcidump_path``: compute_pair_selection's. ``donors_from_these_csfs`` (en-csf, sector admission's seed): the donor tier
    borrows from the rows of ``list_CSF`` only (compute_per_csf_thetas), so no list of other sectors is built. en-csf with
    ``psi_ref=None`` and no selected pair in any CSF computes no angle: empty lists and a summary without a reference
    (per_csf_thetas.theta_summary_without_a_reference)."""
    if pair_selection is None:
        pair_selection = compute_pair_selection(list_CSF, list_SOMO_DMO, actmo_start, actmo_end, Enuc, obt, tbt, orbene,
                                                mp2_ampld_thrsh, nparal, excluded_mo=excluded_mo,
                                                l_include_ia_in_CAS=l_include_ia_in_CAS,
                                                pair_amplitude_source=pair_amplitude_source, onvec_ref=onvec_ref,
                                                ucsf_pair_excitation_order=ucsf_pair_excitation_order,
                                                ucsf_pair_excitation_order_seed=ucsf_pair_excitation_order_seed,
                                                fcidump_path=fcidump_path, nelec=nelec, psi_ref=psi_ref)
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
        if psi_ref is None and psi_ref_info is None and not any(len(groups) for groups in list_list_ia):
            # nothing to rotate, so no reference and no angle (sector admission's seed at the maximum attainable seniority)
            list_list_mp2_ampld_for_Uext = [[] for _ in list_list_ia]
            theta_summary = per_csf_thetas.theta_summary_without_a_reference()
            theta_rows = [] if return_pair_diagnostics else None
        else:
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
                    supplement_en_by_mp2=supplement_en_by_mp2, angle_cap=angle_cap,
                    donors_from_these_csfs=donors_from_these_csfs)
        for iref in range(len(list_list_ia)):
            assert len(list_list_mp2_ampld_for_Uext[iref]) == len(list_list_genmat[iref])
    else:
        # Get the mp2 amplitudes for the external ia pairs
        list_list_mp2_ampld_for_Uext = []
        ampld_taken: Any = None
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


def seniority(sd: np.ndarray) -> int:
    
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

def spin_expectation_of_pyci_state(wfn: Any, coeffs: np.ndarray) -> Tuple[float, float]:
    """(<S^2>, 2S+1) of ``coeffs`` on the PyCI wave function ``wfn`` (one coefficient per determinant, in wfn's order).

    ||S+ psi||^2 over the determinants one spin flip reaches (pyci_spin_square): exact, linear in the subspace,
    with no FCI-length vector. 2S+1 as PySCF's spin_square derives it from <S^2>."""
    ss = pyci_spin_square(wfn, coeffs)
    s = np.sqrt(ss + .25) - .5
    return float(ss), float(s * 2 + 1)


def compute_spin_expectation(sds: List[np.ndarray], coeffs: np.ndarray, norb: int, neleca: int, nelecb: int
                             ) -> Tuple[float, float]:
    """(<S^2>, 2S+1) of the state with amplitude coeffs[i] on the spin-orbital occupation vector sds[i].

    The determinants must be distinct and share one (neleca, nelecb) sector; amplitudes in PyCI's (= PySCF's) convention."""
    wfn = pyci.fullci_wfn(norb, neleca, nelecb)
    for sd in sds:
        wfn.add_det(list(spinorb_to_ab_bitstrings(sd)))
    if len(wfn) != len(sds):
        raise ValueError(f"{len(sds)} occupation vectors hold {len(wfn)} distinct determinants")
    return spin_expectation_of_pyci_state(wfn, coeffs)

# the --adaptive_sampling_scorer values the sampling dispatch below implements
ADAPTIVE_SAMPLING_SCORERS = ("en", "en_config", "residual_norm", "residual_norm_not_squared", "uniform_sectors", "en_bandit_loo",
                             "en_bandit_block", "en_bandit_loo_goodturing")
# short file-name tokens of long scorer names (names must stay within 255 bytes); sqdlab's registry maps them back
ADAPTIVE_SAMPLING_SCORER_FILE_TOKENS = {"residual_norm": "res_norm", "residual_norm_not_squared": "rootresnorm"}
# the longest file name the file system takes, in bytes
LONGEST_FILE_NAME = 255
# allocation scorers whose diagnostics main.py writes to scorer_diagnostics<stem>.csv
SCORERS_WRITING_DIAGNOSTICS = ("en", "en_config", "residual_norm", "residual_norm_not_squared")
# --shots and --adaptive_n_rounds when not given, under the default policies (the parser leaves them None, so that the policies
# that end a run by a threshold can refuse them)
DEFAULT_SHOTS = 10000
DEFAULT_ADAPTIVE_N_ROUNDS = 4


ROUNDS_SO_FAR = "rounds_so_far"   # <output_dir>/rounds_so_far/<cell>: the round files after every round, until the run's end


def rounds_so_far_dir(args: Any) -> str:
    """<output_dir>/rounds_so_far/<export stem>: one folder per cell, since a driver's parallel cells share output_dir."""
    return os.path.join(args.output_dir, ROUNDS_SO_FAR, export_file_stem(args).lstrip("_") or "run")


def writes_the_rounds_so_far(args: Any) -> bool:
    """The run writes its round files after every round (<output_dir>/rounds_so_far): a sampling run whose rounds end by the
    threshold and that exports the files a resume reads (--export_round_history, --export_subspace_ground_states)."""
    return (args.adaptive_sampling and not args.read_only and ends_by_a_threshold(args) and args.export_round_history
            and args.export_subspace_ground_states)


def ends_by_a_threshold(args: Any) -> bool:
    """--rounds_policy until_energy_lowering_below_threshold (with a score-driven --shots_per_round_policy): the run has no
    --shots and no --adaptive_n_rounds."""
    return ROUNDS_POLICIES[args.rounds_policy].stop_reason is not None


def fill_shots_and_rounds(args: Any) -> List[str]:
    """--shots and --adaptive_n_rounds: filled with their defaults under the default policies; under the policies that end a run
    by a threshold left as given (round_policy_option_errors refuses them). Returns the policy errors."""
    errors = round_policy_option_errors(
        rounds_policy=args.rounds_policy, energy_lowering_threshold=args.rounds_policy_energy_lowering_threshold,
        shots_per_round_policy=args.shots_per_round_policy, fixed_shots=args.shots_per_round_policy_fixed_shots,
        score_floor=args.shots_per_round_policy_score_floor, adaptive_sampling=args.adaptive_sampling,
        adaptation=args.adaptation, first_round_uniform_frac=args.first_round_uniform_frac,
        total_shots_given=args.shots is not None, number_of_rounds_given=args.adaptive_n_rounds is not None,
        # a --read_only run post-processes a sample drawn under the rules of its day
        allocation_scorer=None if args.read_only else args.adaptive_sampling_scorer,
        sector_admission=args.sector_admission_scorer is not None)
    if not ends_by_a_threshold(args):
        args.shots = DEFAULT_SHOTS if args.shots is None else args.shots
        args.adaptive_n_rounds = DEFAULT_ADAPTIVE_N_ROUNDS if args.adaptive_n_rounds is None else args.adaptive_n_rounds
    return errors


def export_file_stem(args: Any) -> str:
    """The stem of the export file names, from the arguments alone, so its length can be checked before any work."""
    shots_tag = shots_file_tag(args.shots, args.shots_per_round_policy, args.shots_per_round_policy_fixed_shots,
                               args.shots_per_round_policy_score_floor)
    if args.adaptive_sampling:
        adaptive_sampling_infix = (
            f"_adaptive"
            f"_scorer{ADAPTIVE_SAMPLING_SCORER_FILE_TOKENS.get(args.adaptive_sampling_scorer, args.adaptive_sampling_scorer)}"
            f"_expl{args.exploration}"
            f"_adapt{args.adaptation}"
            f"_rounds{rounds_file_tag(args.adaptive_n_rounds, args.rounds_policy, args.rounds_policy_energy_lowering_threshold)}"
        )
        # Same collision-avoidance reasoning: without this, different
        # --eigensolver_tol runs of the same scorer/rounds collide and
        # silently overwrite each other's exported round_history/allocation
        # file. Applies to every adaptive scorer (not just the bandit ones),
        # since eigensolver_tol governs the round-loop's E0 for all of them.
        if args.eigensolver_tol is not None:
            adaptive_sampling_infix += f"_tol{args.eigensolver_tol}"
        # Only appended when set, so existing filenames are unchanged.
        if args.enrich_between_rounds:
            adaptive_sampling_infix += "_enrichrounds"
        if args.enforce_spin_symmetry:
            adaptive_sampling_infix += f"_spinS{TOTAL_SPIN}"
        if args.seed_reference_determinant is not None:
            # the seed determinant of sector admission, by its name, in place of its seed sectors
            adaptive_sampling_infix += seed_reference_name.file_token(args.seed_reference_name)
        elif args.initial_sectors is not None:
            # the seed sectors of sector admission (the files of the runs until 2026-11-17 add _step<k>: the step
            # of their growth schedule)
            adaptive_sampling_infix += f"_sectors{args.initial_sectors}"
        if args.first_round_uniform_frac is not None:
            adaptive_sampling_infix += f"_firstrounduniformfrac{args.first_round_uniform_frac.replace('/', '-')}"
        if args.sector_admission_scorer is not None:
            adaptive_sampling_infix += (f"_admit{SECTOR_ADMISSION_FILE_TOKENS[args.sector_admission_scorer]}"
                                        f"{args.sector_admission_threshold}")
        adaptive_sampling_infix += en_csf_angle_file_infix(args.en_csf_angle_reference)
        # en_bandit_loo/en_bandit_block/en_bandit_loo_goodturing are parameterized
        # by window and beta; without these in the filename, different window/beta
        # runs of the same scorer collide and silently overwrite each other's
        # exported shot_allocation file.
        if args.adaptive_sampling_scorer in ("en_bandit_loo", "en_bandit_block", "en_bandit_loo_goodturing"):
            adaptive_sampling_infix += (
                f"_window{args.en_bandit_window}"
                f"_beta{args.en_bandit_beta}"
            )
            # Only appended when set, so existing filenames for runs predating
            # this flag are unchanged.
            if args.en_bandit_skip_unfunded:
                adaptive_sampling_infix += "_skipunfunded"
        # 'en' is the only scorer that reads explicit_access_to_qsense_amplitudes
        # (see ReoptScorerArgs); without this in the filename, an --en scorer
        # run with --no_explicit_access_to_qsense_amplitudes collides with the
        # default (True) run and silently overwrites its exported file.
        if (args.adaptive_sampling_scorer in SCORERS_WITH_AMPLITUDE_ACCESS
                and args.no_explicit_access_to_qsense_amplitudes):
            adaptive_sampling_infix += "_noqsenseamp"
    else:
        adaptive_sampling_infix = ""
    seniority_infix = ("-".join(str(int(s)) for s in args.seniorities.split(",")) if args.seniorities is not None
                       else str(args.max_seniority))
    ucsf_infix = "" if args.no_pairs else f"_ucsf{args.lowest_mo_ucsf}-{args.highest_mo_ucsf}"
    # the allocation before any round; other values (clairvoyant_cut*, exp_g*, boltz_b*) are in file names written
    # before 2026-11-18, when the allocations fitted to the exact FCI state were removed
    allocation_method = "uniform"
    return (f"_{os.path.splitext(os.path.basename(args.input))[0]}"
            f"_csf{args.lowest_mo_csf}-{args.highest_mo_csf}"
            f"{ucsf_infix}"
            f"_sen{seniority_infix}"
            f"_shots{shots_tag}"
            f"_{allocation_method}"
            f"{adaptive_sampling_infix}")


def export_file_names_over_the_limit(args: Any) -> List[str]:
    """Export file names this run would write past LONGEST_FILE_NAME bytes; a --read_only run writes none."""
    if args.read_only:
        return []
    stem = export_file_stem(args)
    names = [f"shot_allocation{stem}.txt"] if args.export_allocation else []
    if args.adaptive_sampling and args.export_round_history:
        names += [f"{prefix}{stem}.csv" for prefix in ("round_history", "round_summary", "ucsf_states")]
        if args.adaptive_sampling_scorer in SCORERS_WRITING_DIAGNOSTICS:
            names.append(f"scorer_diagnostics{stem}.csv")
    if args.adaptive_sampling and args.export_subspace_ground_states:
        names.append(f"round_psi0{stem}.npz")
    return [name for name in names if len(name.encode()) > LONGEST_FILE_NAME]


def keep_pair_selection(directory: str, pair_selection: Dict[str, Any]) -> None:
    """write_pair_selection into a cache entry being saved; a failure (a full disk) only warns: the entry is published
    without it, and a psi_0-referenced run on it then refuses to start (main.py) instead of this run ending here."""
    try:
        write_pair_selection(directory, pair_selection)
    except OSError as error:
        print(f"[pair_selection] not kept in the UCSF cache entry ({error!r})", flush=True)


def resolve_the_seed_reference_determinant(args: Any) -> None:
    """--seed_reference_determinant wins over --initial_sectors and --theta_ref_*: one stderr warning per ignored option, which
    is then cleared. The string alone is checked here; its length and electrons once the FCIDUMP is read."""
    for warning in seed_reference_determinant.ignored_option_warnings(args.initial_sectors, args.theta_ref_seniority,
                                                                      args.theta_ref_hf):
        print(warning, file=sys.stderr)
    args.initial_sectors, args.theta_ref_seniority, args.theta_ref_hf = None, None, False
    errors = seed_reference_determinant.text_errors(args.seed_reference_determinant)
    if args.seed_reference_name is None:
        errors.append("needs --seed_reference_name, the name its export files carry (no default)")
    else:
        errors += [f"--seed_reference_name {args.seed_reference_name} {error}"
                   for error in seed_reference_name.name_errors(args.seed_reference_name)]
    if args.sector_admission_scorer is None:
        errors.append("needs --sector_admission_scorer: it is the seed of sector admission")
    if not args.adaptive_sampling:
        errors.append("needs --adaptive_sampling (non-adaptive sampling has no rounds)")
    if errors:
        raise ValueError(f"--seed_reference_determinant {args.seed_reference_determinant}: " + "; ".join(errors))


def seed_sector_seniorities(args: Any) -> List[int]:
    """The seniorities of sector admission's seed: the seed determinant's, else --initial_sectors'."""
    if args.seed_reference_determinant is not None:
        return [seed_reference_determinant.seniority_of_text(args.seed_reference_determinant)]
    return [int(x) for x in args.initial_sectors.split("-")]


def validate_arguments(args: Any) -> None:
    """Validate command-line arguments."""
    round_policy_errors = fill_shots_and_rounds(args)
    if round_policy_errors:
        raise ValueError("; ".join(f"--{e}" for e in round_policy_errors))
    if args.seed_reference_determinant is not None:
        resolve_the_seed_reference_determinant(args)
    elif args.seed_reference_name is not None:
        raise ValueError(f"--seed_reference_name {args.seed_reference_name} names a --seed_reference_determinant, which is not given")
    if getattr(args, 'theta_ref_determinant', None) is not None:
        if (args.pair_amplitude_source != 'en-csf' or args.sector_admission_scorer is not None
                or args.seed_reference_determinant is not None or args.avo or args.no_pairs):
            raise ValueError("--theta_ref_determinant applies to fixed-sector en-csf states, without AVO, --no_pairs or sector admission")
        if args.theta_ref_hf or args.theta_ref_seniority is not None:
            raise ValueError("--theta_ref_determinant excludes --theta_ref_hf and --theta_ref_seniority")
        errors = seed_reference_determinant.text_errors(args.theta_ref_determinant)
        if errors:
            raise ValueError("--theta_ref_determinant: " + "; ".join(errors))
    if not args.residual_couplings_kept_across_rounds_gib >= 0:
        raise ValueError(f"--residual_couplings_kept_across_rounds_gib must be 0 or more, got {args.residual_couplings_kept_across_rounds_gib}")
    if args.file_that_stops_the_rounds is not None and not ends_by_a_threshold(args):
        raise ValueError("--file_that_stops_the_rounds needs --rounds_policy until_energy_lowering_below_threshold")
    if args.resume_after_the_rounds_in_round_psi0_file is not None:
        if args.read_only or not (args.adaptive_sampling and args.per_state_seeding and ends_by_a_threshold(args)):
            raise ValueError("--resume_after_the_rounds_in_round_psi0_file replays draws: it needs a sampling run with "
                             "--adaptive_sampling, --per_state_seeding and --rounds_policy until_energy_lowering_below_threshold")
        if not os.path.isfile(args.resume_after_the_rounds_in_round_psi0_file):
            raise ValueError(f"--resume_after_the_rounds_in_round_psi0_file: no file {args.resume_after_the_rounds_in_round_psi0_file}")
    if args.sample_only and args.sample_output is None:
        raise ValueError("--sample_only requires --sample_output")
    if args.read_only and args.read_from is None:
        raise ValueError("--read_only requires --read_from")
    if args.read_only and args.sample_only:
        raise ValueError("Cannot use both --read_only and --sample_only")
    if args.build_the_ucsf_cache_entry_only and (args.cache_dir is None or args.no_pairs or args.read_only):
        raise ValueError("--build_the_ucsf_cache_entry_only needs --cache_dir and UCSFs (no --no_pairs, no --read_only)")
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
    if (args.first_round_uniform_frac is not None or args.initial_sectors is not None) and not args.adaptive_sampling:
        raise ValueError("--first_round_uniform_frac and --initial_sectors require --adaptive_sampling "
                         "(non-adaptive sampling has no rounds)")
    if args.initial_sectors is not None and args.sector_admission_scorer is None and not args.read_only:
        # a --read_only run of a sample drawn under a growth schedule (until 2026-11-17) still carries its initial sectors
        raise ValueError("--initial_sectors names the seed sectors of --sector_admission_scorer; without sector admission "
                         "every state of the run's seniorities is built before round 1")
    if (args.sector_admission_scorer is None) != (args.sector_admission_threshold is None):
        raise ValueError("--sector_admission_scorer and --sector_admission_threshold go together")
    if args.sector_admission_scorer is not None:
        if not args.sector_admission_threshold > 0:
            raise ValueError(f"--sector_admission_threshold must be > 0, got {args.sector_admission_threshold}")
        if not args.read_only:
            # A sector's state is built when the sector is admitted (sector_states_at_admission.py), from its open-shell pattern
            # alone: nothing that needs the states, or the CSFs, of sectors not admitted yet can be combined with it.
            if args.initial_sectors is None and args.seed_reference_determinant is None:
                raise ValueError("--sector_admission_scorer needs --initial_sectors (the seniority sectors whose states are built "
                                 "before round 1) or --seed_reference_determinant")
            if args.sector_admission_scorer not in SECTOR_ADMISSION_SCORERS:
                # the parser takes any name: a --read_only run of an older sample forwards the scorer it was drawn with
                raise ValueError(f"--sector_admission_scorer {args.sector_admission_scorer}: the scorers are "
                                 f"{', '.join(SECTOR_ADMISSION_SCORERS)} (functions of D_res: a sector has no other score "
                                 "before its state exists)")
            if args.no_pairs or args.avo or args.pair_amplitude_source != "en-csf":
                raise ValueError("--sector_admission_scorer builds the admitted sectors' UCSFs with en-csf angles: it needs "
                                 "--pair_amplitude_source en-csf, without --no_pairs and --avo")
            if not EN_CSF_ANGLE_REFERENCES[args.en_csf_angle_reference].rebuilds_candidates_each_admission_round:
                raise ValueError("--sector_admission_scorer references an admitted sector's angles to the round's psi_0: it needs "
                                 "--en_csf_angle_reference previous_round_psi0 (fixed-reference angles are for runs over a fixed "
                                 "set of sectors)")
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
            reference=args.en_csf_angle_reference,
            pair_amplitude_source=args.pair_amplitude_source, avo=args.avo, no_pairs=args.no_pairs,
            adaptive_sampling=args.adaptive_sampling, enforce_spin_symmetry=args.enforce_spin_symmetry,
            sector_admission_scorer=args.sector_admission_scorer, cap_magnitude=args.en_csf_angle_cap_magnitude)
        if errors:
            raise ValueError("; ".join(f"--{e}" for e in errors))
        if (EN_CSF_ANGLE_REFERENCES[args.en_csf_angle_reference].rebuilds_candidates_each_admission_round
                and args.export_pair_amplitudes):
            # the export holds the round-1 (fixed-reference) angles; the angles of the admitted sectors' states are not
            # written anywhere but the round summary's rebuild_* columns, so the export would describe angles the run did
            # not sample from
            raise ValueError(f"--export_pair_amplitudes is not implemented with --en_csf_angle_reference "
                             f"{args.en_csf_angle_reference} (it would write the fixed reference's angles)")
    if args.rotate_orbitals and args.split_spins:
        raise NotImplementedError("--rotate_orbitals is not implemented for --split_spins")
    for flag in ("rotation_checkpoint", "rotation_resume_from"):
        if getattr(args, flag) is not None and not args.rotate_orbitals:
            raise ValueError(f"--{flag} needs --rotate_orbitals")
    if args.rotate_orbitals:
        require_the_rotation_engine(args.rotation_engine)
    if args.rotation_resume_from is not None and not os.path.isfile(args.rotation_resume_from):
        raise ValueError(f"--rotation_resume_from {args.rotation_resume_from}: no such file")
    if args.rotation_checkpoint is not None:
        # checked before the sampling and the solves, not at the first cycle's write hours later
        checkpoint_dir = os.path.dirname(os.path.abspath(args.rotation_checkpoint))
        if not os.path.isdir(checkpoint_dir) or not os.access(checkpoint_dir, os.W_OK):
            raise ValueError(f"--rotation_checkpoint {args.rotation_checkpoint}: directory {checkpoint_dir} is missing "
                             "or not writable")
        if os.path.isdir(args.rotation_checkpoint):
            raise ValueError(f"--rotation_checkpoint {args.rotation_checkpoint} is a directory; give a file path")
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
    # the two orders a run gets without asking for one: main.py's default, and the energy loop's, which sqdlab passes for a
    # study that declares no order (what its records ran)
    if args.ucsf_pair_excitation_order not in (DEFAULT_UCSF_PAIR_EXCITATION_ORDER, SELECT_IA_PAIRS_ENERGY_LOOP_ORDER):
        if args.avo or args.no_pairs:
            raise ValueError("--ucsf_pair_excitation_order orders the pair rotations of UCSFs_from_pair_amplitudes; "
                             "--avo selects its pairs itself and --no_pairs builds no UCSFs")
        if args.ucsf_pair_excitation_order in ORDERS_NEEDING_ANGLE_REFERENCE and args.pair_amplitude_source != "en-csf":
            raise ValueError(f"--ucsf_pair_excitation_order {args.ucsf_pair_excitation_order} orders against the en-csf "
                             "angle reference: it needs --pair_amplitude_source en-csf")
    if (args.ucsf_pair_excitation_order in ORDERS_NEEDING_SEED) != (args.ucsf_pair_excitation_order_seed is not None):
        raise ValueError(f"--ucsf_pair_excitation_order_seed is needed by, and only by, --ucsf_pair_excitation_order "
                         f"{', '.join(ORDERS_NEEDING_SEED)}")
    if args.per_state_seeding and args.seed is None:
        raise ValueError("--per_state_seeding needs an explicit --seed")
    # last: the names are built from options checked above
    too_long = export_file_names_over_the_limit(args)
    if too_long:
        raise ValueError(f"export file names longer than {LONGEST_FILE_NAME} bytes, which the file system refuses (the files are "
                         "written after the last round): " + "; ".join(f"{name} ({len(name.encode())} bytes)" for name in too_long))

def round_schedule_options(args, target_seniorities: Optional[List[int]], nelec: int) -> Dict[str, Any]:
    """Check the adaptive round schedule before any CSF is built; return the schedule options of adaptive_sample (under
    --rounds_policy until_energy_lowering_below_threshold: adaptation and the two functions of the score-driven mode).

    All validation lives in utils_sample_reallocation_optimized._round_schedule; it runs here with one stand-in state
    per sector of the set this run builds before round 1 (the seed sectors under sector admission, else --seniorities or
    0..--max_seniority, within the CSF window), and again in main once the CSFs are counted. A seed sector outside the
    run's seniorities is an error.
    """
    sen_window_max = per_csf_thetas.max_attainable_seniority(
        args.highest_mo_csf - args.lowest_mo_csf + 1, nelec - 2 * args.lowest_mo_csf)
    sector_universe = [s for s in (target_seniorities if target_seniorities is not None
                                   else range(0, args.max_seniority + 1, 2)) if s <= sen_window_max]
    schedule_options: Dict[str, Any] = dict(adaptation=args.adaptation)
    if ends_by_a_threshold(args):
        # no schedule: round 1 is the fixed shots per seed state and every later round's shots come from its scores
        if args.sector_admission_scorer is not None:
            initial_sectors = seed_sector_seniorities(args)
            phantom = sorted(set(initial_sectors) - set(sector_universe))
            if phantom:
                raise ValueError(f"initial sectors {phantom} are not among the run's seniorities {sector_universe}")
        stop_reason = stop_reason_function(args.rounds_policy, args.rounds_policy_energy_lowering_threshold)
        if args.file_that_stops_the_rounds is not None:
            stop_reason = stop_reason_or_a_stop_file(stop_reason, args.file_that_stops_the_rounds)
        return dict(schedule_options,
                    shots_of_round_fn=shots_of_round_function(args.shots_per_round_policy,
                                                              args.shots_per_round_policy_fixed_shots,
                                                              score_floor=args.shots_per_round_policy_score_floor),
                    stop_reason_fn=stop_reason)
    if args.sector_admission_scorer is not None:
        # Round 1's active states are the seed sectors'; from round 2 on every sector H connects to psi_0 is a candidate.
        initial_sectors = seed_sector_seniorities(args)
        phantom = sorted(set(initial_sectors) - set(sector_universe))
        if phantom:
            raise ValueError(f"initial sectors {phantom} are not among the run's seniorities {sector_universe}")
        _round_schedule(args.shots, args.adaptive_n_rounds, args.first_round_uniform_frac, len(initial_sectors),
                        sector_admission=True, **schedule_options)
    else:
        _round_schedule(args.shots, args.adaptive_n_rounds, args.first_round_uniform_frac, len(sector_universe),
                        **schedule_options)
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
                        mo_energy_file: Optional[str] = None,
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
                             "--theta_ref_hf. Under --sector_admission_scorer psi_ref is built "
                             "only when a seed CSF (--initial_sectors) has a selected pair, which "
                             "a seed at the maximum attainable seniority never has; the seed's "
                             "angles then borrow only from the seed states' own rows. Omitted under "
                             "--sector_admission_scorer, a warning says so (bug ledger O-57). "
                             "Ignored, with a warning, under --seed_reference_determinant.")

    parser.add_argument("--theta_ref_hf",
                        action="store_true",
                        help="For --pair_amplitude_source en-csf, use the literal single "
                             "closed-shell HF/Aufbau determinant as psi_ref instead of "
                             "diagonalizing a seniority sector (see "
                             "per_csf_thetas.build_hf_reference_state). Cheaper (no Hmat "
                             "build/diagonalization) and a qualitatively different reference "
                             "(seniority 0, one determinant) from the default. Mutually "
                             "exclusive with --theta_ref_seniority.")
    parser.add_argument("--theta_ref_determinant", type=str, default=None,
                        help="For fixed-sector en-csf states, set the angle reference to one determinant (2, a, b, 0 per "
                             "spatial orbital), e.g. aaaaabbbbb. E_ref is its physical diagonal energy; no reference "
                             "diagonalization or spin completion. Does not restrict which sectors are sampled. Excludes "
                             "--theta_ref_seniority, --theta_ref_hf and sector admission. Included in UCSF cache identity.")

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
    parser.add_argument("--shots", help=f"Number of measurements (default {DEFAULT_SHOTS}; with adaptive sampling, the total over "
                                         "the rounds). Refused under --rounds_policy until_energy_lowering_below_threshold, "
                                         "where nothing caps the shots",
                        type=int, default=None)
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
                             "denominator), 'residual_norm_not_squared' (its square root, Ha), "
                             "'uniform_sectors' (uniform over the active states). A --read_only run accepts the name a "
                             "sample was written with (also retired ones: product_space_en, string_novelty).",
                        type=str, default=None)
    parser.add_argument("--no_explicit_access_to_qsense_amplitudes",
                            help="Disable explicit access to qSense amplitudes for adaptive sampling (applies to --adaptive_sampling_scorer 'en', 'en_config', 'residual_norm' and 'residual_norm_not_squared').",
                            action="store_true")
    parser.add_argument("--exploration",
                        help="Retired: accepts only 0 (it was a uniform slice of every round). The only uniform budget is "
                             "round 1, sized by --first_round_uniform_frac.",
                        type=float, default=0.0)
    parser.add_argument("--adaptation",
                        help="fraction of budget for scorer-driven reallocation (adaptive sampling)",
                        type=float, default=1.0)
    parser.add_argument("--adaptive_n_rounds",
                        help=f"number of rounds for adaptive sampling (default {DEFAULT_ADAPTIVE_N_ROUNDS}). Refused under "
                             "--rounds_policy until_energy_lowering_below_threshold, which sets the number of rounds itself",
                        type=int, default=None)
    # the rounds and shots-per-round policies (adaptive_round_policies.py; owner, 2026-11-19: no caps for now)
    parser.add_argument("--rounds_policy", choices=list(ROUNDS_POLICIES), default=DEFAULT_ROUNDS_POLICY,
                        help="When the adaptive rounds end. fixed_number_of_rounds (default): after --adaptive_n_rounds. "
                             "until_energy_lowering_below_threshold: after the first round r >= 2 whose energy lowering "
                             "E0_{r-1} - E0_r is below --rounds_policy_energy_lowering_threshold, or a round that funds no state "
                             "(no_score_left); a failed solve stops the run with its error. No number of rounds caps it. Goes "
                             "with a score-driven --shots_per_round_policy and with neither --shots nor --adaptive_n_rounds.")
    parser.add_argument("--rounds_policy_energy_lowering_threshold", type=float, default=None,
                        help="With --rounds_policy until_energy_lowering_below_threshold (needed there): epsilon_1, Ha.")
    parser.add_argument("--file_that_stops_the_rounds",
                        help="With --rounds_policy until_energy_lowering_below_threshold: after each round, if this file exists "
                             "and holds a round number the run has reached, or no number, the rounds end there as by the rule "
                             "(stop_reason stop_file) and every output is written. While it is absent, nothing changes. For a "
                             "long run that must stop with its energies and determinants ([2Fe-2S] (22e,16o) on a laptop).",
                        default=None)
    parser.add_argument("--resume_after_the_rounds_in_round_psi0_file", default=None,
                        help="A round_psi0 file of an earlier run (its round_history, round_summary and scorer_diagnostics "
                             "files beside it): its rounds are replayed, the same draws from the per-state seeds with its psi_0 "
                             "read, not solved, and the run goes on after its last round. The replayed bag must equal the saved "
                             "one, so the settings of the draws must be its; the admission threshold, scorers, shots and rounds "
                             "policies may differ. The next solve starts from its last psi_0. Needs --per_state_seeding and "
                             "--rounds_policy until_energy_lowering_below_threshold.")
    parser.add_argument("--shots_per_round_policy", choices=list(SHOTS_PER_ROUND_POLICIES), default=DEFAULT_SHOTS_PER_ROUND_POLICY,
                        help="How each adaptive round's shots are set. even_split_of_total_shots (default): --shots over the "
                             "rounds. fixed_shots_to_lowest_scored_state: the lowest-scored funded state gets "
                             "--shots_per_round_policy_fixed_shots (b_min), every other funded state in proportion to its "
                             "allocation score. fixed_shots_to_highest_scored_state: the highest-scored state gets them (b_max). "
                             "fixed_shots_to_highest_scored_state_only: the highest-scored state gets them and no other state "
                             "any (b_max for the top state only; the round draws b). "
                             "Round 1 gives every seed state the fixed shots. Only with --rounds_policy "
                             "until_energy_lowering_below_threshold; no total caps the shots.")
    parser.add_argument("--shots_per_round_policy_fixed_shots", type=int, default=None,
                        help="With a score-driven --shots_per_round_policy (needed there): b_min or b_max, shots.")
    parser.add_argument("--shots_per_round_policy_score_floor", type=float, default=None,
                        help="With --shots_per_round_policy fixed_shots_to_lowest_scored_state (optional): a state whose "
                             "allocation score is below it gets no shots in that round, in the score's unit.")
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
    parser.add_argument("--residual_couplings_kept_across_rounds_gib",
                        help="Adaptive sampling only: memory (GiB) for each bag determinant's couplings H_DI to the determinants "
                             "outside the bag, kept from round to round so a round's residual H|psi_0> (sector admission, exact "
                             "PT) evaluates only the new determinants' couplings. Past it, a run keeps the couplings that fit "
                             "and evaluates the later bag determinants' every round; 0 keeps none. Results are the same to the "
                             "last bit either way. N2 (10e,14o) 1.10 A headline cell: 1.4 GiB, sampling 1,227 -> 523 s (bug "
                             "ledger O-67).",
                        type=float, default=4.0)
    parser.add_argument("--first_round_uniform_frac",
                        help="Adaptive sampling only: round 1 is one uniform pool of ceil(u*N) shots over the round-1 active states "
                             "(no score exists yet), the other rounds split the rest evenly, all scorer-driven. A decimal as typed "
                             "(0.25, converted through its text, so 0.1 is exactly 1/10) or a fraction such as 1/3. Needs "
                             "--adaptation 1. Default: round 1 is an even 1/R share.",
                        type=str, default=None)
    parser.add_argument("--initial_sectors",
                        help="With --sector_admission_scorer (mandatory there, an error without it): the seed, i.e. the "
                             "seniority sectors whose states are built before round 1 and that round 1 allocates over, dash "
                             "separated (e.g. '0' or '0-2-4'); each must be among the run's seniorities. File token "
                             "_sectors<value>. Ignored, with a warning, under --seed_reference_determinant.",
                        type=str, default=None)
    parser.add_argument("--seed_reference_determinant",
                        help="With --sector_admission_scorer, in place of --initial_sectors (bug ledger O-56): the seed is one "
                             "determinant, one character per spatial orbital of the CSF window or of the FCIDUMP (2 doubly "
                             "occupied, a alpha, b beta, 0 empty; core 2, above the window 0), e.g. N2 HF 2222200000 or the "
                             "[2Fe-2S] antiferromagnetic aaaaabbbbb. Its open shells are the seed sector; the determinant is the "
                             "seed state the pair rotations act on and, with a selected pair, the en-csf angle reference "
                             "(E_ref = <ref|H|ref>, nothing diagonalized). M_S = 0, the FCIDUMP's electrons, a seniority of "
                             "the run. Wins over --initial_sectors, --theta_ref_seniority and --theta_ref_hf (each ignored "
                             "with a warning). Needs --seed_reference_name; cache key field seed_reference.",
                        type=str, default=None)
    parser.add_argument("--seed_reference_name",
                        help="The name of --seed_reference_determinant, required with it and refused without it (no default): "
                             "the export file-name token _<name>, e.g. AF_seed or seed_full_open_shell, in place of the "
                             "determinant, so the names stay short (bug ledger R-54). Words of letters and digits joined by "
                             "single underscores (seed_reference_name.name_errors). Not in the cache keys.",
                        type=str, default=None)
    # no argparse choices: a --read_only run forwards the scorer its sample was drawn with (also two_state_energy_lowering,
    # which scored the pre-built states of the runs until 2026-11-17); validate_arguments checks the name of every other run
    parser.add_argument("--sector_admission_scorer", default=None,
                        help="Sector admission: the states of the seed sectors (--initial_sectors) are built before round 1; "
                             "from round 2 on a sector (an open-shell pattern) is admitted once H connects it to the previous "
                             "round's ground state psi_0 and this score exceeds --sector_admission_threshold, and its state is "
                             "built then; only admitted states get shots, admitted states stay. The scorers: "
                             f"{SECTOR_ADMISSION_SCORER}, D_res = ||<d|H|psi_0>||^2 over the sector's determinants (Ha^2), and "
                             "support_residual_norm_not_squared, sqrt(D_res) (Ha). "
                             "Independent of --adaptive_sampling_scorer, which still allocates the shots of the admitted "
                             "states. Needs --pair_amplitude_source en-csf, --en_csf_angle_reference previous_round_psi0, a "
                             "pair order computed from the sector alone, and the pair window equal to the CSF window.")
    parser.add_argument("--sector_admission_threshold", type=float, default=None,
                        help="With --sector_admission_scorer (mandatory there): the score a sector must exceed to be admitted, "
                             "in the scorer's units.")
    parser.add_argument("--en_csf_angle_reference", choices=sorted(EN_CSF_ANGLE_REFERENCES),
                        default=DEFAULT_EN_CSF_ANGLE_REFERENCE,
                        help="The reference of the en-csf angles (en_csf_angle_options.py). fixed_reference (default): the "
                             "reference --theta_ref_seniority / --theta_ref_hf select, every UCSF built once before sampling. "
                             "previous_round_psi0 (needs --sector_admission_scorer and --enforce_spin_symmetry, bug ledger "
                             "O-28): the state of a sector admitted in a round is built with angles referenced to the "
                             "previous round's ground state psi_0 (psi_ref := psi_0, E_ref := E_0), a row whose c1 or c2 "
                             "vanishes borrowing its angle from the direct rows of the sectors admitted in the same round "
                             "(bug ledger O-29); an admitted state keeps those angles, and the round-1 (seed) states keep the "
                             "fixed reference's angles (psi0_referenced_angles.py, sector_states_at_admission.py). Every "
                             "en-csf angle is capped either way (bug ledger O-31; --en_csf_angle_cap_magnitude).")
    parser.add_argument("--en_csf_angle_cap_magnitude", choices=sorted(EN_CSF_ANGLE_CAP_MAGNITUDES),
                        default=DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE,
                        help="The largest |theta| of every en-csf angle, after the donor mean (en_csf_angle_options.py): "
                             "quarter_pi (default), fifth_pi, sixth_pi or third_pi. At pi/4 cos = sin, and routes of a UCSF's "
                             "pair-gate expansion that reach one pair configuration cancel exactly (bug ledger O-36). Applies to "
                             "the fixed-reference UCSFs and to the psi_0-referenced ones; a non-default value has its own UCSF "
                             "cache entry. Output file names carry no token for it: one value per output directory.")
    parser.add_argument("--ucsf_pair_excitation_order", choices=list(UCSF_PAIR_EXCITATION_ORDERS),
                        default=DEFAULT_UCSF_PAIR_EXCITATION_ORDER,
                        help="Order in which each UCSF's pair rotations are applied; they do not commute, so the order defines "
                             "the UCSF (the pairs and the determinant list are the same under every order; "
                             "ucsf_pair_excitation_orders.py). global_energy_lowering (the default until 2026-11-19): by the energy each pair lowers "
                             "among every pool CSF, largest first, with Python matrix elements (the warm-up's cost, bug ledger "
                             "O-32). global_energy_lowering_from_secular_equation: the same lowering from one eigendecomposition "
                             "of the pool Hamiltonian and PyCI elements. two_state_lowering_vs_pool_ground_state: the lowering "
                             "against the pool's CSF-space ground state alone. diagonal_energy_gap: ascending <Phi_b^ia|H|Phi_b^ia> "
                             "- <Phi_b|H|Phi_b>. fermi_level_distance (default): ascending orbital-index distance of the move from the "
                             "CSF's Fermi level (an energy order only where the orbital energies ascend over the window). uniform_random: seeded "
                             "(--ucsf_pair_excitation_order_seed). two_state_lowering_vs_angle_reference: the lowering against "
                             "psi_ref (round 1) or, with --en_csf_angle_reference previous_round_psi0, against the round's psi_0 "
                             "for every rebuilt state. three_state_lowering_vs_own_csf_and_angle_reference: the lowering each "
                             "pair-excited CSF adds to the lowest eigenvalue of H on span{psi_ref or the round's psi_0, the "
                             "label's CSF}, ties by two_state_lowering_vs_own_csf. Ties by pair index (i, a). Every order but global_energy_lowering has its own UCSF cache entry (and, for "
                             "en-csf, its per-pair keys and timings in the entry's pair_selection.pkl); output file names carry "
                             "no token for it: one order per output directory.")
    parser.add_argument("--ucsf_pair_excitation_order_seed", type=int, default=None,
                        help="Seed of --ucsf_pair_excitation_order uniform_random: label b's order is drawn from "
                             "default_rng([seed, bitmask of b's open shells]). Only with uniform_random.")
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
        "--build_the_ucsf_cache_entry_only",
        help=("Build (or find) the run's UCSF cache entry in --cache_dir, then stop: no sampling, no solve. A warm-up, so "
              "that runs launched together do not each build the same entry (under sector admission: the seed stage)."),
        action="store_true",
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
    parser.add_argument(
        "--rotation_engine",
        help="With --rotate_orbitals: what solves and takes RDMs in the rotation's macro cycles. 'threaded' (default; "
             "rotation_threaded_ci.py, numba): the couplings of the fixed determinant set are found once and only their values are recomputed, on "
             "NUMBA_NUM_THREADS (else PYCI_NUM_THREADS, OMP_NUM_THREADS) threads. 'pyci' (the only one before 2026-12-24): a "
             "new PyCI operator every cycle, serial. Same eigenproblem and tolerance, so energies "
             "agree within --eigensolver_tol. The solve before the rotation is PyCI's either way. Either engine can resume "
             "the other's checkpoint.",
        type=str, choices=["threaded", "pyci"], default="threaded",
    )
    parser.add_argument(
        "--rotation_checkpoint",
        help="With --rotate_orbitals: after every finished micro-CASSCF cycle, write this .npz atomically (temporary "
             "file + rename): the cumulative orbital_rotation U relative to the input FCIDUMP's orbitals, the "
             "energy_history of every cycle since the original start, determinant_fingerprint, fcidump_sha256, "
             "gradient_method, converged. A run cut by its wall time can be continued from it with "
             "--rotation_resume_from. Results are unchanged. Default: no checkpoint.",
        type=str, default=None,
    )
    parser.add_argument(
        "--rotation_resume_from",
        help="With --rotate_orbitals: continue a stopped micro-CASSCF from this .npz (a --rotation_checkpoint file, or "
             "one with at least orbital_rotation and energy_history). The integrals are rotated once by its U and the "
             "ground state in this run's determinants must reproduce its last energy within 2 * eigensolver_tol * "
             "|E - Ecore|; recorded fingerprints must match this run's determinants and FCIDUMP. --rotation_max_macro "
             "stays the total cycle cap (stored + new). The run must rebuild the same determinant set (same "
             "--read_from samples, --enrich_samples, ...) and use the same --eigensolver_tol, --enforce_spin_symmetry "
             "and --rotation_gradient_method as the stopped one.",
        type=str, default=None,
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
    # sector admission adds the rebuild_* columns: the build of the admitted sectors' states (absent otherwise)
    rebuild_fields = ([f"rebuild_{k}" for k in SectorStatesAtAdmission.SUMMARY_FIELDS]
                      if any(f"rebuild_{k}" in row for row in round_summary for k in SectorStatesAtAdmission.SUMMARY_FIELDS)
                      else [])
    # sector admission adds the summed D_res (Ha^2) of the round's candidates, admitted and left outside; score-driven rounds
    # (adaptive_round_policies) the round's shots and the reason the run ended (last row). Absent otherwise, so the files of
    # other runs keep their header
    rebuild_fields += [k for k in ("summed_dres_newly_admitted", "summed_dres_left_outside", "shots_round", "stop_reason")
                       if any(k in row for row in round_summary)]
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
    # the _shots<tag> of the file names: --shots, or the shots-per-round rule and its fixed shots (adaptive_round_policies)
    shots_tag = shots_file_tag(args.shots, args.shots_per_round_policy, args.shots_per_round_policy_fixed_shots,
                               args.shots_per_round_policy_score_floor)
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
        seniorities_built_here = seed_sector_seniorities(args) if admits_sectors else target_seniorities
        # --seed_reference_determinant: the seed is that determinant, checked against the FCIDUMP before anything is built
        seed_determinant: Optional[seed_reference_determinant.SeedReferenceDeterminant] = None
        if args.seed_reference_determinant is not None:
            seed_determinant = seed_reference_determinant.parse(
                args.seed_reference_determinant, obt_spatial.shape[0], nelec, lowest_mo_csf, highest_mo_csf,
                [s for s in (target_seniorities if target_seniorities is not None else range(0, args.max_seniority + 1, 2))
                 if s <= per_csf_thetas.max_attainable_seniority(highest_mo_csf - lowest_mo_csf + 1, nelec - 2 * lowest_mo_csf)])
        angle_reference_determinant = None
        if args.theta_ref_determinant is not None:
            angle_reference_determinant = seed_reference_determinant.parse(
                args.theta_ref_determinant, obt_spatial.shape[0], nelec, lowest_mo_csf, highest_mo_csf,
                range(0, per_csf_thetas.max_attainable_seniority(
                    highest_mo_csf - lowest_mo_csf + 1, nelec - 2 * lowest_mo_csf) + 1, 2))

        schedule_options: Dict[str, Any] = {}
        if args.adaptive_sampling:
            schedule_options = round_schedule_options(args, target_seniorities, nelec)

        # Cache setup: identical (molecule, active-space, seniority, ...)
        # combinations recur constantly across a parameter sweep (different
        # shots/seed/split_spins/enrich_samples/allocation-mode never affect
        # CSF/UCSF content) — see csf_ucsf_cache.py. csf_fields is computed
        # whenever caching is on, since ucsf_cache_key extends it below.
        cache_dir = args.cache_dir
        _mol_stem = os.path.splitext(os.path.basename(args.input))[0]
        csf_key, csf_fields = "", {}      # the CSF cache entry's key and fields: set with a cache directory, read only then
        cached_csfs = None
        # held from a miss through the build and save below; an exception ends the process, which releases it
        csf_entry_lock: Optional[CacheEntryLock] = None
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
                seed_reference=None if seed_determinant is None else seed_determinant.text_over_every_orbital,
            )
            cached_csfs = cache_load_entries(cache_dir, csf_key)
            if cached_csfs is None:
                csf_entry_lock, cached_csfs = cache_lock_then_load(cache_dir, csf_key,
                                                                   lambda: cache_load_entries(cache_dir, csf_key))

        if cached_csfs is not None:
            filtered_CSFs, filtered_SOMO_DMO = cached_csfs
            print(f"Loaded {len(filtered_CSFs)} CSFs from cache")
            _checkpoint("csf_generation (cache hit)")
        elif seed_determinant is not None:
            # the seed state before its pair rotations is the determinant itself, not its sector's CSF
            filtered_CSFs, filtered_SOMO_DMO = [seed_determinant.csf()], [seed_determinant.somo_dmo()]
            print(f"Seed reference determinant {seed_determinant.text_as_given}: 1 seed state")
            _checkpoint("csf_generation" + (" (cache miss)" if cache_dir else ""))
            if cache_dir:
                cache_save_entries(cache_dir, csf_key, csf_fields, filtered_CSFs, somo_dmo=filtered_SOMO_DMO)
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
        if csf_entry_lock is not None:      # released before any other entry's lock is taken
            csf_entry_lock.release()

        filtered_SOMO_DMO = cast(List[Any], filtered_SOMO_DMO)      # a CSF cache entry always holds it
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

        if args.adaptive_sampling and not ends_by_a_threshold(args):
            # One UCSF per CSF, so the CSF count is the number of states of round 1: a configuration whose round 1 cannot
            # fund every active state fails here, before the UCSFs are built.
            _round_schedule(args.shots, args.adaptive_n_rounds, args.first_round_uniform_frac, len(filtered_CSFs),
                            sector_admission=admits_sectors, **schedule_options)


        cached_ucsfs = None
        ucsf_key, ucsf_fields = "", {}      # the UCSF cache entry's key and fields: set with a cache directory, read only then
        # sector admission: the builder of admitted sectors' states, a sector's (uid, rank), the seed states' tags, and the
        # sector space (orbitals, electrons, CSF window) and seniorities the ranks are counted in
        sector_states: Optional[SectorStatesAtAdmission] = None
        sector_tag: Optional[Callable[[int], Optional[Tuple[str, int]]]] = None
        seed_tags: List[Tuple[str, int]] = []
        sector_space: Tuple[int, int, int, int] = (0, 0, 0, 0)
        run_seniorities: List[int] = []
        # en-csf: compute_pair_selection's result when this run builds the UCSFs, kept in the cache entry for runs that
        # rebuild the angles (previous_round_psi0; a new cap rule: experiments/rebuild_en_csf_ucsf_cache_entries_*.py)
        pair_selection_of_run = {} if args.pair_amplitude_source == "en-csf" and not args.avo else None
        # None at the default, so the angle code's own pi/4 (per_csf_thetas.THETA_CAP) applies
        en_csf_angle_cap = (None if args.en_csf_angle_cap_magnitude == DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE
                            else EN_CSF_ANGLE_CAP_MAGNITUDES[args.en_csf_angle_cap_magnitude].radians)
        if args.no_pairs:
            if args.shots is not None and args.shots / len(filtered_CSFs) < 1:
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
        else:
            excluded_mo = list(range(lowest_mo_ucsf)) + list(range(highest_mo_ucsf + 1, obt_spatial.shape[0]))# duh

            # Resolve psi_ref's seniority sector up front: it is part of the
            # UCSF cache key, so it must be pinned to a concrete value BEFORE
            # the key is built
            theta_ref_seniority = None
            explicit_omega_max_warning = None      # D1: an explicit Omega_max reference with a paired seed
            if angle_reference_determinant is not None:
                # This existing cache field also accepts literal references ("hf"); the complete determinant makes
                # this entry distinct from every old seniority-sector reference, without changing old cache keys.
                theta_ref_seniority = "det_" + angle_reference_determinant.text_over_every_orbital
            elif args.pair_amplitude_source == "en-csf" and seed_determinant is None:
                if admits_sectors and args.theta_ref_seniority is None and not args.theta_ref_hf:
                    # D1's path: a seed CSF with a pair then builds the dense Omega_max reference
                    print(seed_reference_determinant.omega_max_reference_warning(per_csf_thetas.max_attainable_seniority(
                        highest_mo_csf - lowest_mo_csf + 1, nelec - lowest_mo_csf * 2)), file=sys.stderr)
                if args.theta_ref_hf:
                    theta_ref_seniority = "hf"
                else:
                    _nactorb = highest_mo_csf - lowest_mo_csf + 1
                    _nelact = nelec - lowest_mo_csf * 2
                    _sen_max = per_csf_thetas.max_attainable_seniority(_nactorb, _nelact)
                    theta_ref_seniority = (
                        _sen_max if args.theta_ref_seniority is None else args.theta_ref_seniority) # code smell; this should just fail if the used doesn't specificy a seniority sector
                    if admits_sectors and args.theta_ref_seniority is not None and args.theta_ref_seniority == _sen_max:
                        explicit_omega_max_warning = seed_reference_determinant.explicit_omega_max_reference_warning(_sen_max)
                    if theta_ref_seniority > _sen_max:
                        raise ValueError(
                            f"--theta_ref_seniority {theta_ref_seniority} exceeds the maximum "
                            f"attainable seniority {_sen_max} for the CSF active space "
                            f"[{lowest_mo_csf}, {highest_mo_csf}] ({_nelact} electrons in "
                            f"{_nactorb} orbitals)")

            # held from a miss through the build and save below; an exception ends the process, which releases it
            ucsf_entry_lock: Optional[CacheEntryLock] = None
            if cache_dir:
                mo_energy_path = None
                # Irrelevant to "en" (it never reads orbene) -- skip resolving/hashing
                # the sidecar file so its content can't spuriously bust the UCSF cache.
                if args.pair_amplitude_source == "mp2" and args.orbene_source in ("auto", "sidecar"):
                    mo_energy_path = _resolve_sidecar_path(args.input, args.mo_energy_file)
                mo_energy_fp = cache_file_fingerprint(mo_energy_path) if mo_energy_path else None
                ucsf_key_arguments: Dict[str, Any] = dict(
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
                ucsf_donor_rule = seed_donor_rule(args.pair_amplitude_source, admits_sectors)
                ucsf_key, ucsf_fields, loaded = load_the_ucsf_cache_entry(cache_dir, ucsf_key_arguments, ucsf_donor_rule)
                if loaded is None:
                    # on a miss the key is the one a build writes: locked, then the load again
                    ucsf_entry_lock, (ucsf_key, ucsf_fields, loaded) = cache_lock_then_load(
                        cache_dir, ucsf_key, lambda: load_the_ucsf_cache_entry(cache_dir, ucsf_key_arguments, ucsf_donor_rule),
                        found=lambda entry: entry[2] is not None)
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
                    if admits_sectors:
                        refuse_a_cached_seed_built_with_donors(theta_summary, os.path.join(cache_dir, ucsf_key))
                    else:
                        refuse_a_cached_entry_of_an_admission_seed(theta_summary, os.path.join(cache_dir, ucsf_key))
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
                    ucsfs = cast(List[Any], _ucsf_result)
            else:
                seed_pair_selection = None
                if args.pair_amplitude_source == "en-csf" and admits_sectors:
                    # the seed's pair selection first; the reference only when a seed CSF has a pair (bug ledger O-55)
                    seed_pair_selection, psi_ref, psi_ref_info = seed_selection_and_reference(
                        filtered_CSFs, filtered_SOMO_DMO, lowest_mo_csf, highest_mo_csf, Enuc, obt, tbt, orbene,
                        mp2_ampld_thrsh, nparal, excluded_mo, args.pair_amplitude_source, onvec_ref,
                        args.ucsf_pair_excitation_order, args.ucsf_pair_excitation_order_seed, args.input, nelec,
                        args.theta_ref_hf, theta_ref_seniority, obt_spatial.shape[0], seed_determinant=seed_determinant,
                        dense_reference_warning=explicit_omega_max_warning)
                    if psi_ref is not None:
                        # also the pair selection's time here; sqdlab sums the stage names it knows (load.py)
                        _checkpoint("psi_ref_construction")
                elif args.pair_amplitude_source == "en-csf":
                    psi_ref, psi_ref_info = en_csf_reference_state(
                        args.theta_ref_hf, theta_ref_seniority, obt_spatial.shape[0], nelec, lowest_mo_csf, highest_mo_csf,
                        Enuc, obt, tbt, nparal, reference_determinant=angle_reference_determinant)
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
                                                        pair_selection=seed_pair_selection,
                                                        donors_from_these_csfs=admits_sectors)
                # Flat-tuple opt-ins, in declaration order: summary then diagnostics.
                _rest = list(_ucsf_result[1:]) if isinstance(_ucsf_result, tuple) else []
                ucsfs = cast(List[Any], _ucsf_result[0] if isinstance(_ucsf_result, tuple) else _ucsf_result)
                if _want_summary:
                    theta_summary = cast(Optional[Dict[str, Any]], _rest.pop(0))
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
                                    write_extra_files=((lambda directory: keep_pair_selection(directory, cast(Dict[str, Any], pair_selection_of_run)))
                                                       if pair_selection_of_run else None))
            if ucsf_entry_lock is not None:      # the entry is published: the processes waiting for it load it
                ucsf_entry_lock.release()
            if args.build_the_ucsf_cache_entry_only:
                print(f"[CACHE] UCSF cache entry {ucsf_key} {'found' if cached_ucsfs is not None else 'built'}; stopping "
                      "(--build_the_ucsf_cache_entry_only)", file=sys.stderr)
                sys.exit(0)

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
                    f"_sen{_pair_amp_sen_infix}_shots{shots_tag}_mp2thrsh{mp2_ampld_thrsh}"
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
                # a selection this run did not build is in the cache entry, so there is a cache directory
                pair_selection = pair_selection_of_run or read_pair_selection(cast(str, ucsf_cache_entry_dir), filtered_CSFs)
                if pair_selection is None:
                    raise RuntimeError(f"the UCSF cache entry {ucsf_cache_entry_dir} holds no pair selection for this run's "
                                       "seed CSFs; remove it so it is built again")
            pair_selection_of_run = None      # not kept alive through sampling unless the admitted sectors' builder needs it

            print("Qty of UCSFs", len(ucsfs))
            if args.shots is not None and args.shots / len(ucsfs) < 1:        # the fixed schedule only: no --shots otherwise
                raise ValueError("Fewer shots than UCSFs")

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

                def tag_of_sector(mask: int) -> Optional[Tuple[str, int]]:
                    open_shells = open_shell_sectors.sector_orbitals(mask)
                    if len(open_shells) not in run_seniorities or not all(lowest_mo_csf <= p <= highest_mo_csf for p in open_shells):
                        return None      # outside the run's seniorities or its CSF window: never admitted
                    return (open_shell_sectors.sector_uid(mask, *sector_space, run_seniorities),
                            open_shell_sectors.sector_rank(mask, *sector_space, run_seniorities))

                # a seed sector is one of the run's, so its tag is never None
                seed_tags = cast(List[Tuple[str, int]],
                                 [tag_of_sector(int(mask)) for mask in open_shell_masks(np.array([ucsf[0][0] for ucsf in ucsfs]))])
                sector_tag = tag_of_sector
                if seed_determinant is None:
                    for ucsf, (uid, _) in zip(ucsfs, seed_tags):
                        if f"|ndets={len(ucsf[0])}|" not in uid:
                            raise RuntimeError(f"seed state {uid} lists {len(ucsf[0])} determinants: not its sector's whole set")
                else:
                    # a seed determinant's state may list fewer determinants than its sector: spin completion fills the rest
                    seed_errors = seed_reference_determinant.seed_state_errors(ucsfs, seed_determinant)
                    if seed_errors:
                        raise RuntimeError("; ".join(seed_errors))
                    print(seed_reference_determinant.record_line(
                        seed_determinant, args.seed_reference_name, seed_tags[0][0], len(ucsfs[0][0]),
                        sum(len(groups) for groups in cast(Dict[str, Any], pair_selection)["list_list_ia"][0])), file=sys.stderr)
                tagged_states = sorted(((ucsf, uid) for ucsf, (uid, _) in zip(ucsfs, seed_tags)),
                                       key=lambda entry: dict(seed_tags)[entry[1]])
                sector_states = SectorStatesAtAdmission(
                    pair_selection=cast(Dict[str, Any], pair_selection), uids=[uid for uid, _ in seed_tags],
                    sector_tag=cast(Callable[[int], Tuple[str, int]], tag_of_sector),      # asked for admitted sectors only
                    sector_csf=lambda mask: open_shell_sectors.sector_csf(mask, *sector_space),
                    pair_selection_of=lambda csfs, somo_dmo: compute_pair_selection(
                        csfs, somo_dmo, lowest_mo_csf, highest_mo_csf, Enuc, obt, tbt, orbene, mp2_ampld_thrsh, nparal,
                        excluded_mo=excluded_mo, pair_amplitude_source=args.pair_amplitude_source, onvec_ref=onvec_ref,
                        ucsf_pair_excitation_order=args.ucsf_pair_excitation_order,
                        ucsf_pair_excitation_order_seed=args.ucsf_pair_excitation_order_seed, fcidump_path=args.input,
                        nelec=nelec),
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

        # every state the same share: the prior of the adaptive rounds (their scorer decides the shots) and the
        # allocation of a run without rounds
        # (score-driven rounds have no total: the same share, the fixed shots, as round 1 gives)
        shot_allocator = {uid: (args.shots // len(tagged_states) if args.shots is not None
                                else args.shots_per_round_policy_fixed_shots) for _, uid in tagged_states}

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
        scorer: Any = None                                     # the allocation scorer, adaptive path only
        unique_sds_adaptive: List[Any] = []                    # the bag in the order adaptive_sample drew it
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
            if args.residual_couplings_kept_across_rounds_gib > 0:
                scorer_args.residual_outside_bag_of_round = ResidualOutsideBagAcrossRounds(
                    args.input, nelec, scorer_args.orbital_window, RESIDUAL_ROWS_PER_OPERATOR,
                    int(args.residual_couplings_kept_across_rounds_gib * 2 ** 30))

            # built once; each scorer below that needs psi_0 takes it (it loads the Hamiltonian on its first call)
            round_diagonalizer = make_pyci_diagonalizer(args.input, nelec, total_spin=target_total_spin)

            # Choose scorer
            if args.adaptive_sampling_scorer == "en":
                scorer_args.diagonalize_fn = round_diagonalizer
                scorer = make_en_scorer(scorer_args)

            elif args.adaptive_sampling_scorer == "en_config":
                scorer_args.diagonalize_fn = round_diagonalizer
                scorer = make_en_config_scorer(scorer_args)

            elif args.adaptive_sampling_scorer in ("residual_norm", "residual_norm_not_squared"):
                scorer_args.diagonalize_fn = round_diagonalizer
                scorer = make_residual_norm_scorer(scorer_args, squared=args.adaptive_sampling_scorer == "residual_norm")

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

            def write_round_files(directory, history, summary, bag):
                # the files a resume reads (rounds_of_a_saved_run): round_history, round_summary, scorer_diagnostics and
                # round_psi0, as they stand; the final export and the per-round snapshot both write them with this
                stem = export_file_stem(args)
                if args.export_round_history:
                    write_round_history(history, directory, f"round_history{stem}.csv")
                    write_round_summary(summary, directory, f"round_summary{stem}.csv")
                    if getattr(scorer, "diagnostics", None):
                        write_scorer_diagnostics(scorer.diagnostics, directory, f"scorer_diagnostics{stem}.csv")
                if round_ground_states:
                    # one file per cell, like the other round files (and as short: names reach the 255-byte limit): the
                    # last kept round's bag once, then per round its size, E0 and psi_0 on it, and its active states and shots
                    alpha, beta = determinant_strings(bag[:round_ground_states[-1]["bag_size"]])
                    per_round = {f"{name}_round{state['round']}": state[name] for state in round_ground_states
                                 for name in ("coefficients", "active_uids", "active_shots")}
                    write_subspace_ground_state(
                        directory, f"round_psi0{stem}.npz", fcidump=args.input, norb=obt_spatial.shape[0],
                        alpha_strings=alpha, beta_strings=beta, first_drawn_round=np.array(first_drawn_round[:len(alpha)]),
                        **{name: np.array([state[name] for state in round_ground_states])
                           for name in ("round", "energy", "eigensolver_tol", "bag_size")},
                        **per_round)

            def write_the_rounds_so_far(*, round, round_history, round_summary, bag):
                # after every round, the round files in <output_dir>/rounds_so_far/<cell>, so a run cut by its wall time
                # (main.py writes its outputs when the rounds end) resumes from its round_psi0 file there. Written into
                # <cell>.writing and swapped in: a kill during the write leaves the previous round's files (in <cell>, or in
                # <cell>.old if it fell between the two renames). Removed once the run's own outputs are written. Per cell:
                # one shared folder let parallel cells of a grid call rename each other's (FileNotFoundError, 2026-12-21).
                t0 = time.perf_counter()
                final = rounds_so_far_dir(args)
                writing, old = final + ".writing", final + ".old"
                for stale in (writing, old):
                    shutil.rmtree(stale, ignore_errors=True)
                with open(os.devnull, "w") as quiet, contextlib.redirect_stdout(quiet), contextlib.redirect_stderr(quiet):
                    write_round_files(writing, round_history, round_summary, bag)
                if os.path.isdir(final):
                    os.replace(final, old)
                os.replace(writing, final)
                shutil.rmtree(old, ignore_errors=True)
                print(f"[ROUND FILES] round {round} written to {final} ({time.perf_counter() - t0:.1f} s)", file=sys.stderr)

            saved_rounds = None
            if args.resume_after_the_rounds_in_round_psi0_file is not None:
                saved_rounds = read_saved_rounds(
                    args.resume_after_the_rounds_in_round_psi0_file,
                    (lambda uid: open_shell_sectors.sector_at_rank(int(uid.split("|")[0][len("ucsf_"):]), *sector_space,
                                                                   run_seniorities)) if admits_sectors else None)
                round_diagonalizer.start_from(saved_rounds.bag_decimals, saved_rounds.energies[-1], saved_rounds.coefficients[-1])
                if hasattr(scorer, "diagnostics"):
                    scorer.diagnostics.extend(saved_rounds.scorer_diagnostics)
                print(f"[RESUME] rounds 1-{saved_rounds.n_rounds} replayed from {saved_rounds.source}", file=sys.stderr)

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
                sector_admission_scorer=args.sector_admission_scorer,
                sector_admission_threshold=args.sector_admission_threshold,
                on_round_ground_state=keep_round_ground_state if args.export_subspace_ground_states else None,
                on_round_end=write_the_rounds_so_far if writes_the_rounds_so_far(args) else None,
                flat_sampling_within_each_state=args.flat_sampling_within_each_state,
                rank_of_uid=dict(seed_tags) if admits_sectors else None,
                sector_tag_fn=sector_tag,
                sector_states_fn=sector_states.states_of_sectors if sector_states is not None else None,
                saved_rounds=saved_rounds,
                **schedule_options,
            )
            if admits_sectors:
                # the tiers of the angles of the admitted sectors' states, one line per admission round (the [THETA] line
                # describes the round-1 angles); to stderr like [THETA], parsed by the sweep driver into the record's
                # theta_tiers_rebuilt
                for row in round_summary:
                    if row.get("rebuild_rebuilt"):
                        print(f"[THETA_REBUILD] round={row['round']} "
                              + " ".join(f"{k}={row[f'rebuild_{k}']}" for k in ("rebuilt", "direct", "donor", "discarded",
                                                                               "capped", "cache")),
                              file=sys.stderr)
            if ends_by_a_threshold(args):
                # how the run ended (to stderr like [THETA_REBUILD], for the sweep driver to parse): rounds recorded (a last
                # round that funded no state included, with 0 shots), shots drawn, the reason
                print(f"[ROUNDS] rounds={len(round_summary)} shots={sum(shot_allocator.values())} "
                      f"stop={round_summary[-1]['stop_reason']}", file=sys.stderr)

            for sd in unique_sds_adaptive:
                key = sd[1][0]
                if key not in unique_sd_map:
                    unique_sd_map[key] = sd

        _checkpoint("adaptive_sampling" if args.adaptive_sampling else "sampling")

        if args.export_allocation or args.export_round_history or args.export_subspace_ground_states:
            _fname_stem = export_file_stem(args)

            if args.export_allocation:
                write_shot_allocation(shot_allocator, args.output_dir,
                                       f"shot_allocation{_fname_stem}.txt")

            if args.export_round_history:
                # validate_arguments guarantees --adaptive_sampling is set here,
                # so round_history/round_summary were populated by adaptive_sample() above.
                assert round_history is not None and round_summary is not None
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

            if args.adaptive_sampling:
                write_round_files(args.output_dir, round_history, round_summary, unique_sds_adaptive)
            if args.export_subspace_ground_states and not round_ground_states:
                print("--export_subspace_ground_states: no round was diagonalized (non-adaptive sampling, or a scorer "
                      "without psi_0), so there is no round_psi0 file", file=sys.stderr)
            if writes_the_rounds_so_far(args):
                # the run's own outputs hold every round now. The shared parent stays: removing it can race another
                # cell's first write (makedirs of the parent, then of its folder)
                shutil.rmtree(rounds_so_far_dir(args), ignore_errors=True)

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

        op = new_pyci_operator_without_growth_copies(ham, wfn)
        final_tol = args.eigensolver_tol if args.eigensolver_tol is not None else 1.0e-9
        e0, vec = ground_state(op, wfn, ham.ecore, tol=final_tol, total_spin=target_total_spin)
        e_vals, e_vecs5 = np.array([e0]), vec[np.newaxis, :]
        print(f"Number of determinants: {len(wfn)}")
        _checkpoint("diagonalization")

        ss, multiplicity = spin_expectation_of_pyci_state(wfn, e_vecs5[0, :])
        sz = 0.5 * (occs[0] - occs[1])
        print(f"[SPIN] <S^2>={ss:.6f}  2S+1={multiplicity:.6f}  <Sz>={sz:.6f}"
              + (f"  (enforced S={TOTAL_SPIN})" if args.enforce_spin_symmetry else ""), file=sys.stderr)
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
                filename_tag=f"shots{shots_tag}_seed{args.seed}_{args.rotation_gradient_method}",
                eigensolver_tol=final_tol,
                total_spin=target_total_spin,
                fcidump_path=args.input,
                checkpoint_path=args.rotation_checkpoint,
                resume_from=args.rotation_resume_from,
                engine=args.rotation_engine,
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
                final_state.update(rotation_engine=rotation["engine"])
                if rotation.get("resumed_from") is not None:
                    # only a resumed run's file gets these: its energy history covers the stored cycles too
                    final_state.update(rotation_energy_history=np.asarray(rotation["energy_history"]),
                                       rotation_resumed_from=rotation["resumed_from"]["path"],
                                       rotation_resumed_from_sha256=rotation["resumed_from"]["sha256"],
                                       rotation_cycles_before_resume=rotation["resumed_from"]["cycles_before"])
            write_subspace_ground_state(args.output_dir, f"final_state_{sample_name}_{processing_name}.npz", **final_state)
    else:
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
        # the baselines' split-spin solve, any spin; imported here because standard_sqd.py loads ffsim
        from standard_sqd import lowest_root_in_product_of_strings
        energy, civec, ss, _, _ = lowest_root_in_product_of_strings(ci_strs_a, ci_strs_b, fcidump_data["H1"], eri,
                                                                   obt_spatial.shape[0], nelec, fcidump_data["ECORE"])
        w = (energy, civec)
        _checkpoint("diagonalization")

        multiplicity = 2 * (np.sqrt(ss + 0.25) - 0.5) + 1
        neleca_actual = bin(ci_strs_a[0]).count("1")
        nelecb_actual = bin(ci_strs_b[0]).count("1")
        sz = 0.5 * (neleca_actual - nelecb_actual)
        print(f"[SPIN] <S^2>={ss:.6f}  2S+1={multiplicity:.6f}  <Sz>={sz:.6f}", file=sys.stderr)
        _checkpoint("spin_expectation")
        print(f"[TIMING] total: {time.perf_counter() - _t_start:.3f}s", file=sys.stderr)
        print(w[0])
