"""Admitted sectors' pair selections kept per sector in the cache directory, so each is computed once (bug ledger O-65).

A sector's selection depends on its CSF and the pair settings only, never on the other sectors of the call
(experiments/pair_selection_cache_o65_2026-12-10/check_selection_does_not_depend_on_the_batch.py), so loads are exact.
"""
from __future__ import annotations

import os
import sys
from typing import Any, Callable, Dict, List, Optional, Sequence

from csf_ucsf_cache import CACHE_VERSION, _key_digest, lock_then_load
from psi0_referenced_angles import _csf_fingerprint, atomic_pickle, read_pickle
from sector_states_at_admission import PER_CSF_FIELDS
from ucsf_pair_excitation_orders import ORDERS_FROM_THE_SECTOR_ALONE

SECTOR_PAIR_SELECTIONS_FOLDER = "sector_pair_selections"
# list_CSF too: the fields share objects, and one pickle keeps that sharing
STORED_FIELDS = PER_CSF_FIELDS

PairSelectionOf = Callable[[List[Any], List[Any]], Dict[str, Any]]


def sector_pair_selection_key(molecule_fingerprint: str, orbene_source: str, mo_energy_fingerprint: Optional[str],
                              nelec: int, n_spatialmo: int, actmo_start: int, actmo_end: int, excluded_mo: Sequence[int],
                              mp2_ampld_thrsh: float, pair_amplitude_source: str, ucsf_pair_excitation_order: str,
                              ucsf_pair_excitation_order_seed: Optional[int]) -> str:
    """The key of every main.compute_pair_selection input except the CSF, whose fingerprint names the file."""
    if ucsf_pair_excitation_order not in ORDERS_FROM_THE_SECTOR_ALONE:
        raise ValueError(f"pair order {ucsf_pair_excitation_order!r} reads more than the sector: its selections are not kept")
    fields = {"cache_version": CACHE_VERSION, "kind": "sector_pair_selection", "molecule_fingerprint": molecule_fingerprint,
              "orbene_source": orbene_source, "mo_energy_fingerprint": mo_energy_fingerprint, "nelec": int(nelec),
              "n_spatialmo": int(n_spatialmo), "actmo_start": int(actmo_start), "actmo_end": int(actmo_end),
              "excluded_mo": [int(p) for p in excluded_mo], "mp2_ampld_thrsh": float(mp2_ampld_thrsh),
              "pair_amplitude_source": pair_amplitude_source, "ucsf_pair_excitation_order": ucsf_pair_excitation_order,
              "ucsf_pair_excitation_order_seed": ucsf_pair_excitation_order_seed, "stored_fields": list(STORED_FIELDS)}
    return _key_digest(f"{SECTOR_PAIR_SELECTIONS_FOLDER}__{pair_amplitude_source}__{ucsf_pair_excitation_order}", fields)


def cached_pair_selection_of(pair_selection_of: PairSelectionOf, cache_dir: str, key: str) -> PairSelectionOf:
    """``pair_selection_of`` that loads each kept sector and computes the others in one call, under the key's lock."""
    directory = os.path.join(cache_dir, SECTOR_PAIR_SELECTIONS_FOLDER, key)

    def path_of(csf: Any) -> str:
        return os.path.join(directory, _csf_fingerprint([csf]) + ".pkl")

    def load(csfs: List[Any]) -> Dict[int, Dict[str, Any]]:
        stored = {k: read_pickle(path_of(csf)) for k, csf in enumerate(csfs)}
        return {k: entry for k, entry in stored.items() if isinstance(entry, dict) and set(entry) == set(STORED_FIELDS)}

    def selection_of(csfs: List[Any], somo_dmo: List[Any]) -> Dict[str, Any]:
        found = load(csfs)
        n_loaded = len(found)
        if len(found) < len(csfs):
            lock, found = lock_then_load(cache_dir, f"{SECTOR_PAIR_SELECTIONS_FOLDER}__{key}", lambda: load(csfs),
                                         found=lambda entries: len(entries) == len(csfs))
            n_loaded = len(found)
            if lock is not None:
                try:
                    missing = [k for k in range(len(csfs)) if k not in found]
                    computed = pair_selection_of([csfs[k] for k in missing], [somo_dmo[k] for k in missing])
                    os.makedirs(directory, exist_ok=True)
                    for j, k in enumerate(missing):
                        found[k] = {field: computed[field][j] for field in STORED_FIELDS}
                        atomic_pickle(found[k], path_of(csfs[k]))
                finally:
                    lock.release()
        print(f"[PAIR_SELECTION] {len(csfs)} sectors: {n_loaded} loaded, {len(csfs) - n_loaded} computed",
              file=sys.stderr, flush=True)
        return {field: [found[k][field] for k in range(len(csfs))] for field in STORED_FIELDS}

    return selection_of
