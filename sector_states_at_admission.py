"""States built when their sector is admitted (main.py with sector admission): no state of a sector exists before that.

Psi0ReferencedUcsfBuilder rebuilds states of a pool whose CSFs, pairs and pair-excitation spaces were all computed in the
warm-up. SectorStatesAtAdmission is that builder without the pool: it starts from the seed sectors' pair selection (round 1's
states) and computes a sector's CSF, pairs and pair-excitation space the first time the sector is asked for, from its
open-shell pattern alone (open_shell_sectors). The angles are referenced to the round's psi_0, with donors among the sectors
built in the same call.
"""
from __future__ import annotations

from typing import Any, Callable, Dict, List, Sequence, Tuple

import numpy as np

from psi0_referenced_angles import Psi0ReferencedUcsfBuilder

# the entries of a pair selection (main.compute_pair_selection) that hold one item per CSF
PER_CSF_FIELDS = ("list_CSF", "list_list_ia", "list_list_genmat", "pair_ex_space", "sym_CSF_vec")


class SectorStatesAtAdmission(Psi0ReferencedUcsfBuilder):
    """``pair_selection`` and ``uids``: the seed states' (round 1), as Psi0ReferencedUcsfBuilder takes them.
    ``sector_tag(mask)`` -> (uid, rank) of a sector; ``sector_csf(mask)`` -> (CSF, [open shells, doubly occupied orbitals]);
    ``pair_selection_of(CSFs, SOMO/DMO lists)`` -> their pair selection with the run's settings (main.compute_pair_selection),
    whose pair order must need nothing but the sector itself."""

    def __init__(self, *, sector_tag: Callable[[int], Tuple[str, int]], sector_csf: Callable[[int], Tuple[Any, Any]],
                 pair_selection_of: Callable[[List[Any], List[Any]], Dict[str, Any]], pair_selection: Dict[str, Any],
                 **keywords: Any):
        # the per-CSF lists grow with every admitted sector: copies, never the caller's
        grown = {**pair_selection, **{field: list(pair_selection[field]) for field in PER_CSF_FIELDS}}
        super().__init__(pair_selection=grown, donors_from_rebuilt_candidates=True, **keywords)
        self.sector_tag, self.sector_csf, self.pair_selection_of = sector_tag, sector_csf, pair_selection_of

    def states_of_sectors(self, masks: Sequence[int], bag: List[Any], E0: float, psi0: np.ndarray
                          ) -> Tuple[Dict[int, Any], Dict[str, Any]]:
        """({mask: state}, the build's summary) for the sectors ``masks`` against this bag and psi_0 (adaptive_sample's
        sector_states_fn). The sectors are built in rank order, whatever the order they are given in."""
        masks = sorted((int(m) for m in masks), key=lambda m: self.sector_tag(m)[1])
        uids = [self.sector_tag(m)[0] for m in masks]
        new = [(uid, mask) for uid, mask in zip(uids, masks) if uid not in self.index_of_uid]
        if new:
            csfs, somo_dmo = zip(*(self.sector_csf(mask) for _, mask in new))
            selection = self.pair_selection_of(list(csfs), list(somo_dmo))
            for field in PER_CSF_FIELDS:
                if len(selection[field]) != len(new):
                    raise RuntimeError(f"the pair selection of {len(new)} sectors holds {len(selection[field])} {field} entries")
                self.pair_selection[field].extend(selection[field])
            for uid, _ in new:
                self.index_of_uid[uid] = len(self.index_of_uid)
        states, _, summary = self(uids, bag, E0, psi0)
        if masks and not states:
            raise RuntimeError("psi_0 has no coefficient above the cutoff: the admitted sectors have no reference to take angles from")
        return {mask: states[uid] for uid, mask in zip(uids, masks)}, summary
