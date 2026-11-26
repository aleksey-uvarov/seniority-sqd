"""The UCSF states an adaptive run drew from in each round, rebuilt from main.py's caches and its exported subspace ground
states (``round_psi0_*.npz``), for the expected subspace energy (``sqdlab.round_states``) and the preparation diagnostics
(``sqdlab.preparation_states``).

A state's sampling distribution is |amplitude|^2 over its determinants (adaptive_sample). Round-1 states, and every state of a
run with fixed-reference angles, are the UCSF cache entry's. With psi_0-referenced angles (main.py --en_csf_angle_reference
previous_round_psi0) a state admitted in round t is the one rebuilt in round t from psi_0 of round t - 1, and it keeps those
angles; it is read back from the rebuild cache (psi0_referenced_ucsfs/) under the fingerprint of the rebuild's inputs, which
the export holds bit for bit: the bag of round t - 1, psi_0 and E_0 of round t - 1, and the candidates H connects to psi_0
(the round's rows of round_history with an admission score, in UCSF order).

With sector admission (main.py since afa5079b) the UCSF cache entry holds the seed sectors' states only: every other sector's
state was built when the sector was admitted (sector_states_at_admission.SectorStatesAtAdmission), against the bag and psi_0
of the round before, in one build per round over the round's newly admitted sectors in rank order. That build's pair
selection is computed again here from each sector's open-shell pattern alone, as the run computed it, and its angles are read
from the rebuild cache under the build's fingerprint (bug ledger O-41).

Nothing is computed that the run did not cache: a CSF or UCSF cache miss raises StateCacheMiss, and so does a rebuild cache
miss for ``round_states``, while ``round_preparations`` lists the states it could not rebuild (a miss means the inputs differ
from the run's, so the states could not be the ones it sampled). The cache keys mirror main.py's
(the block after "Cache setup" in its ``__main__``); a change there shows up here as a miss, never as other states.
"""
from __future__ import annotations

import argparse
import os
from typing import Any

import numpy as np
import pandas as pd

from .registry import DEFAULT_PAIR_ORDER


class StateCacheMiss(LookupError):
    """A cache the run wrote is missing or does not match: its states cannot be rebuilt without recomputing them."""


RECORDED_PATHS = ('input', 'cache_dir', 'mo_energy_file')         # main.py arguments that name files of the machine and checkout the run ran in


def run_arguments(config: dict[str, Any]) -> argparse.Namespace:
    """main.py's arguments of a run, from its record's ``config`` (main.py's parser defaults for everything it does not hold; what main.py
    no longer parses, such as the donor source of the runs until 2026-11-17, is read from the record by RunStates). A recorded
    path that does not exist is replaced by its place in this checkout (``layout.repo_relative``) when that exists: a run of a sibling worktree
    whose data moved here after the worktree was removed. The caches are keyed by file contents, never by paths, so a moved cache still
    hits only for the run's own inputs."""
    import main
    from .layout import REPO_ROOT, repo_relative
    args = main.make_parser().parse_args([config['input_molecule'], *(str(config[k]) for k in
                                          ('lowest_mo_csf', 'highest_mo_csf', 'lowest_mo_ucsf', 'highest_mo_ucsf'))])
    for key, value in config.items():
        if hasattr(args, key):
            setattr(args, key, value)
    if config.get('ucsf_pair_excitation_order') is None:      # a record without an order ran the one main.py's default was
        args.ucsf_pair_excitation_order = DEFAULT_PAIR_ORDER
    for key in RECORDED_PATHS:
        path = getattr(args, key, None)
        if path and not os.path.exists(path) and (REPO_ROOT / repo_relative(path)).exists():
            setattr(args, key, str(REPO_ROOT / repo_relative(path)))
    return args


class RunStates:
    """The UCSF states of one run (its record's ``config``): the cache entry's states, their uids as main.py tags them, and the
    psi_0 rebuild (None with fixed-reference angles)."""

    def __init__(self, config: dict[str, Any]):
        import main
        from en_csf_angle_options import (DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE, EN_CSF_ANGLE_CAP_MAGNITUDES,
                                          EN_CSF_ANGLE_DONOR_SOURCES, EN_CSF_ANGLE_REFERENCES,
                                          current_en_csf_angle_cap_magnitude, current_en_csf_angle_donor_source)
        from psi0_referenced_angles import Psi0ReferencedUcsfBuilder, read_pair_selection
        args = run_arguments(config)
        # recorded by the runs made until 2026-11-17 (a main.py option then): where a psi_0-referenced row without direct
        # coefficients borrowed its angle
        donor_source = current_en_csf_angle_donor_source(config.get('en_csf_angle_donor_source'))
        cap_magnitude = current_en_csf_angle_cap_magnitude(args.en_csf_angle_cap_magnitude)   # None in a record: the default
        for path in (args.input, args.cache_dir):
            if path and not os.path.exists(path):
                raise StateCacheMiss(f'the run\'s {path} does not exist (a removed worktree?)')
        if args.no_pairs or args.avo or not args.cache_dir:
            raise StateCacheMiss('only UCSF runs with a cache directory (no --no_pairs, no --avo) are rebuilt')
        _, Enuc, obt, tbt, orbene, nelec, obt_spatial = main.load_molecular_data(args.input, mo_energy_file=args.mo_energy_file,
                                                                                 orbene_source=args.orbene_source)
        stem = os.path.splitext(os.path.basename(args.input))[0]
        seniorities = [int(s) for s in args.seniorities.split(',')] if args.seniorities is not None else None

        def csf_entry(built: list[int] | None) -> tuple[str, dict, Any]:
            key, fields = main.csf_cache_key(
                molecule_fingerprint=main.cache_file_fingerprint(args.input), nelec=nelec, n_spatialmo=obt_spatial.shape[0],
                lowest_mo_csf=args.lowest_mo_csf, highest_mo_csf=args.highest_mo_csf, seniorities=built,
                max_seniority=args.max_seniority, mol_stem=stem)
            return key, fields, main.cache_load_entries(args.cache_dir, key)

        csf_key, csf_fields, csfs = csf_entry(seniorities)
        # Sector admission since afa5079b: main.py builds (and caches) only the seed sectors' CSFs and UCSFs before round 1, so its
        # entry is keyed by the seed seniorities; a run before that cached the whole pool under the run's seniorities. The seed
        # entry is taken where it exists: a wrong pick is a rebuild cache miss (the rebuild fingerprint holds the UCSF key), never
        # other states.
        self.states_built_at_admission = False
        if args.adaptive_sampling and args.sector_admission_scorer is not None:
            seed = csf_entry([int(s) for s in args.initial_sectors.split('-')])
            if seed[2] is not None:
                (csf_key, csf_fields, csfs), self.states_built_at_admission = seed, True
        if csfs is None:
            raise StateCacheMiss(f'no CSF cache entry {csf_key} in {args.cache_dir}')
        csfs, somo_dmo = csfs
        if args.csf_span_weight_threshold is not None:
            csfs, somo_dmo, _ = main.screen_csfs(csfs, somo_dmo, args.input, nelec, args.csf_span_weight_threshold,
                                                 os.path.join(args.cache_dir, csf_key))
        theta_ref_seniority = None
        if args.pair_amplitude_source == 'en-csf':
            if args.theta_ref_hf:
                theta_ref_seniority = 'hf'
            else:       # main.py: the largest seniority the CSF window attains when none is given
                import per_csf_thetas
                largest = per_csf_thetas.max_attainable_seniority(args.highest_mo_csf - args.lowest_mo_csf + 1,
                                                                  nelec - 2 * args.lowest_mo_csf)
                theta_ref_seniority = largest if args.theta_ref_seniority is None else args.theta_ref_seniority
        mo_energy_path = (main._resolve_sidecar_path(args.input, args.mo_energy_file)
                          if args.pair_amplitude_source == 'mp2' and args.orbene_source in ('auto', 'sidecar') else None)
        ucsf_key, _ = main.ucsf_cache_key(
            csf_fields=csf_fields, orbene_source=args.orbene_source,
            mo_energy_fingerprint=main.cache_file_fingerprint(mo_energy_path) if mo_energy_path else None,
            lowest_mo_ucsf=args.lowest_mo_ucsf, highest_mo_ucsf=args.highest_mo_ucsf, mp2_ampld_thrsh=args.mp2_ampld_thrsh,
            avo=args.avo, pair_amplitude_source=args.pair_amplitude_source, theta_ref_seniority=theta_ref_seniority,
            supplement_en_by_mp2=args.supplement_en_by_mp2, mol_stem=stem, csf_span_weight_threshold=args.csf_span_weight_threshold,
            en_csf_angle_cap_magnitude=cap_magnitude, ucsf_pair_excitation_order=args.ucsf_pair_excitation_order,
            ucsf_pair_excitation_order_seed=args.ucsf_pair_excitation_order_seed)
        loaded = main.cache_load_entries(args.cache_dir, ucsf_key)
        if loaded is None:
            raise StateCacheMiss(f'no UCSF cache entry {ucsf_key} in {args.cache_dir}')
        self.ucsfs = loaded[0]
        self.enrich_between_rounds = bool(args.enrich_between_rounds)
        self.builder, self.rebuild_admitted_only = None, False
        angle_cap = None if cap_magnitude == DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE else EN_CSF_ANGLE_CAP_MAGNITUDES[cap_magnitude].radians
        if self.states_built_at_admission:
            import open_shell_sectors
            import per_csf_thetas
            from sector_states_at_admission import SectorStatesAtAdmission
            from utils_sample_reallocation_optimized import open_shell_masks
            # main.py's sector space and seniorities, in which a sector's uid and rank are counted (the block after
            # "A sector's uid and rank")
            self.sector_space = (obt_spatial.shape[0], nelec, args.lowest_mo_csf, args.highest_mo_csf)
            self.run_seniorities = [s for s in (seniorities if seniorities is not None else range(0, args.max_seniority + 1, 2))
                                    if s <= per_csf_thetas.max_attainable_seniority(args.highest_mo_csf - args.lowest_mo_csf + 1,
                                                                                    nelec - 2 * args.lowest_mo_csf)]
            self.uids = [open_shell_sectors.sector_uid(int(mask), *self.sector_space, self.run_seniorities)
                         for mask in open_shell_masks(np.array([u[0][0] for u in self.ucsfs]))]
            pair_selection = read_pair_selection(os.path.join(args.cache_dir, ucsf_key), csfs)
            if pair_selection is None:
                raise StateCacheMiss(f'the UCSF cache entry {ucsf_key} holds no pair selection for the seed CSFs')
            excluded_mo = list(range(args.lowest_mo_ucsf)) + list(range(args.highest_mo_ucsf + 1, obt_spatial.shape[0]))
            onvec_ref = main.build_closed_shell_onvec(obt_spatial.shape[0], nelec) if args.pair_amplitude_source == 'en' else None
            self.builder = SectorStatesAtAdmission(
                pair_selection=pair_selection, uids=self.uids,
                sector_tag=lambda mask: (open_shell_sectors.sector_uid(mask, *self.sector_space, self.run_seniorities),
                                         open_shell_sectors.sector_rank(mask, *self.sector_space, self.run_seniorities)),
                sector_csf=lambda mask: open_shell_sectors.sector_csf(mask, *self.sector_space),
                pair_selection_of=lambda states, somo_dmo: main.compute_pair_selection(
                    states, somo_dmo, args.lowest_mo_csf, args.highest_mo_csf, Enuc, obt, tbt, orbene, args.mp2_ampld_thrsh, 1,
                    excluded_mo=excluded_mo, pair_amplitude_source=args.pair_amplitude_source, onvec_ref=onvec_ref,
                    ucsf_pair_excitation_order=args.ucsf_pair_excitation_order,
                    ucsf_pair_excitation_order_seed=args.ucsf_pair_excitation_order_seed, fcidump_path=args.input, nelec=nelec),
                Enuc=Enuc, obt=obt, tbt=tbt, n_spatialmo=obt_spatial.shape[0], nelec=nelec, actmo_start=args.lowest_mo_csf,
                actmo_end=args.highest_mo_csf, fcidump_path=args.input, nparal=1, cache_dir=args.cache_dir, ucsf_cache_key=ucsf_key,
                supplement_en_by_mp2=args.supplement_en_by_mp2, angle_cap=angle_cap, verbose=False)
            self.rebuild_admitted_only = True
        else:
            self.uids = [f'ucsf_{i}|ndets={len(u[0])}|lead_sen={main.seniority(u[0][np.argmax(np.abs(u[2]))])}'
                         for i, u in enumerate(self.ucsfs)]
        self.index_of_uid = {uid: i for i, uid in enumerate(self.uids)}
        if not self.states_built_at_admission and args.sector_admission_scorer is not None and EN_CSF_ANGLE_REFERENCES[args.en_csf_angle_reference].rebuilds_candidates_each_admission_round:
            pair_selection = read_pair_selection(os.path.join(args.cache_dir, ucsf_key), csfs)
            if pair_selection is None:
                raise StateCacheMiss(f'the UCSF cache entry {ucsf_key} holds no pair selection for these CSFs')
            donors = EN_CSF_ANGLE_DONOR_SOURCES[donor_source]
            self.builder = Psi0ReferencedUcsfBuilder(
                pair_selection=pair_selection, uids=self.uids, Enuc=Enuc, obt=obt, tbt=tbt, n_spatialmo=obt_spatial.shape[0],
                nelec=nelec, actmo_start=args.lowest_mo_csf, actmo_end=args.highest_mo_csf, fcidump_path=args.input, nparal=1,
                cache_dir=args.cache_dir, ucsf_cache_key=ucsf_key, supplement_en_by_mp2=args.supplement_en_by_mp2,
                donors_from_rebuilt_candidates=donors.donors_from_rebuilt_candidates, verbose=False,
                angle_cap=angle_cap, reorder_pairs_against_psi0=args.ucsf_pair_excitation_order == "two_state_lowering_vs_angle_reference",
                reorder_pairs_by_three_state_lowering_against_psi0=(
                    args.ucsf_pair_excitation_order == "three_state_lowering_vs_own_csf_and_angle_reference"))
            self.rebuild_admitted_only = donors.rebuild_admitted_candidates_only

    def round_states(self, exported: Any, history: pd.DataFrame) -> dict[int, dict[str, Any]]:
        """{round: {uid: state}} of the states each round drew from (the round's active states; a state is (determinant
        occupations, decimals, amplitudes) as main.py builds it). ``exported``: the run's round_psi0 file (np.load), whose
        rounds must be 1..R without a gap (a round whose diagonalization failed admits nothing and breaks the chain); any state
        that cannot be rebuilt raises StateCacheMiss."""
        rounds = [int(r) for r in exported['round']]
        if rounds != list(range(1, len(rounds) + 1)):
            raise StateCacheMiss(f'the exported rounds {rounds} have a gap')
        active = {r: [str(u) for u in exported[f'active_uids_round{r}']] for r in rounds}
        states, missing = self.round_preparations(active, history, exported)
        for r in rounds:
            if missing[r]:
                raise StateCacheMiss(next(iter(missing[r].values())))
        return states

    def round_preparations(self, active: dict[int, list[str]], history: pd.DataFrame, exported: Any = None
                           ) -> tuple[dict[int, dict[str, Any]], dict[int, dict[str, str]]]:
        """({round: {uid: state}}, {round: {uid: why}}): the states of ``active`` ({round: its active uids}, rounds 1..R) as each round
        drew from them, and those that cannot be rebuilt, with the reason. A state admitted in round t >= 2 under psi_0-referenced angles
        is the rebuild of round t, from psi_0 of round t - 1, and stays so in every later round (adaptive_sample never rebuilds a state
        it has drawn from); it cannot be rebuilt without ``exported`` (the run's round_psi0 file, np.load: the rebuild cache is keyed by
        the bag and psi_0 of round t - 1) or on a rebuild cache miss, and is then missing in round t and after, never replaced by its
        fixed-reference state."""
        current, gone = dict(zip(self.uids, self.ucsfs)), {}
        exported_rounds = [int(r) for r in exported['round']] if exported is not None else []
        occupations = (interleaved_occupations(exported['alpha_strings'], exported['beta_strings'], int(exported['norb']))
                       if exported is not None and self.builder is not None else None)
        states, missing = {}, {}
        for r in sorted(active):
            if r > 1 and self.builder is not None:
                previous = set(active.get(r - 1, ()))
                # a sector's rank is the i of its uid ucsf_<i>: the order of the states in a build at admission
                order = sector_rank_of_uid if self.states_built_at_admission else self.index_of_uid.__getitem__
                newly = sorted({u for u in active[r] if u not in previous}, key=order)
                candidates = history.loc[(history['round'] == r) & history['admission_score'].notna(), 'uid'].astype(str)
                rebuilt_uids = newly if self.rebuild_admitted_only else sorted(candidates, key=order)
                if self.states_built_at_admission:
                    self.grow_pair_selection(rebuilt_uids)
                why = None
                if rebuilt_uids and exported is None:
                    why = (f'round {r}: admitted under psi_0-referenced angles, and the run did not export psi_0 '
                           '(main.py --export_subspace_ground_states), which keys its rebuild cache')
                elif rebuilt_uids and r - 1 not in exported_rounds:
                    why = f'round {r}: psi_0 of round {r - 1} was not exported (its diagonalization failed), which keys the rebuild cache'
                elif rebuilt_uids:
                    k = exported_rounds.index(r - 1)
                    rebuilt = self.builder.cached_states(rebuilt_uids, occupations[:int(exported['bag_size'][k])],
                                                         float(exported['energy'][k]), exported[f'coefficients_round{r - 1}'])
                    if rebuilt is None:
                        why = f'round {r}: no cached rebuild of its {len(rebuilt_uids)} candidates for this psi_0'
                    elif set(newly) - set(rebuilt):
                        raise ValueError(f'round {r}: admitted states that were not candidates: {sorted(set(newly) - set(rebuilt))[:3]}')
                    else:
                        current.update({u: rebuilt[u] for u in newly})
                if why is not None:
                    gone.update(dict.fromkeys(newly, why))
            states[r] = {u: current[u] for u in active[r] if u not in gone}
            missing[r] = {u: gone[u] for u in active[r] if u in gone}
        return states, missing

    def grow_pair_selection(self, uids: list[str]) -> None:
        """Add the sectors of ``uids`` not yet in the admission builder's pair selection, as SectorStatesAtAdmission.states_of_sectors
        adds them before a build (their CSF, pairs and pair-excitation space from each open-shell pattern alone), without building
        the states: cached_states then reads the build's angles, or misses."""
        import open_shell_sectors
        from sector_states_at_admission import PER_CSF_FIELDS
        new = [u for u in uids if u not in self.builder.index_of_uid]
        if not new:
            return
        masks = [open_shell_sectors.sector_at_rank(sector_rank_of_uid(u), *self.sector_space, self.run_seniorities) for u in new]
        for uid, mask in zip(new, masks):
            if self.builder.sector_tag(mask)[0] != uid:
                raise ValueError(f'{uid} is not the uid of the sector at its rank ({self.builder.sector_tag(mask)[0]})')
        csfs, somo_dmo = zip(*(self.builder.sector_csf(mask) for mask in masks))
        selection = self.builder.pair_selection_of(list(csfs), list(somo_dmo))
        for field in PER_CSF_FIELDS:
            self.builder.pair_selection[field].extend(selection[field])
        for uid in new:
            self.builder.index_of_uid[uid] = len(self.builder.index_of_uid)


def sector_rank_of_uid(uid: str) -> int:
    """The rank i of a sector's uid ucsf_<i>|ndets=...|lead_sen=... (open_shell_sectors.sector_uid)."""
    return int(uid.split('|', 1)[0].removeprefix('ucsf_'))


def interleaved_occupations(alpha: np.ndarray, beta: np.ndarray, norb: int) -> np.ndarray:
    """Interleaved occupation vectors (alpha_0, beta_0, alpha_1, ...; int8) of alpha and beta strings."""
    alpha, beta = np.asarray(alpha, dtype=np.uint64), np.asarray(beta, dtype=np.uint64)
    occupations = np.zeros((len(alpha), 2 * norb), dtype=np.int8)
    for p in range(norb):
        occupations[:, 2 * p] = (alpha >> np.uint64(p)) & np.uint64(1)
        occupations[:, 2 * p + 1] = (beta >> np.uint64(p)) & np.uint64(1)
    return occupations
