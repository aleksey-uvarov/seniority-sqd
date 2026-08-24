"""
Adaptive sampling optimizer for Q-SENSE.

Budget is governed by three knobs that must sum to 1:

    exploration  -- uniform scouting across ALL states (rescues zero-prior ones)
    adaptation   -- greedy reallocation by scorer output
    wisdom       -- = 1 - exploration - adaptation  (trust whatever prior you fed in)
"""
from __future__ import annotations

import numpy as np
from collections import deque
from dataclasses import dataclass, field
from typing import Any, Callable, Deque, Dict, List, Optional, Set, Tuple
import os

from utilcsf import Helm_between_SDs


# ── data containers ──────────────────────────────────────────────────────────

@dataclass
class ReoptScorerArgs:
    """Everything the adaptive loop and scorers might need."""
    Enuc: float
    obt: np.ndarray                         # spin-basis one-body integrals
    tbt: np.ndarray                         # spin-basis two-body integrals
    fcidump_path: str = ""
    nelec: int = 0
    p_min: float = 1e-16                    # ignore unseen dets below this prob (I hate arbitrat cutoffs whyyy. Now it is set to machine epsilon to effectively disable it, but still have the option if needed)
    diagonalize_fn: Optional[Callable] = None   # (all_sds) -> (E0, vec)


@dataclass
class StateSnapshot:
    """Per-state info handed to the scorer each checkpoint."""
    uid: str
    state: Any                              # CSF/UCSF triplet
    seen_indices: Set[int]                  # decimal indices of discovered dets
    unseen_probs: Dict[int, float]          # {det_decimal: p_i} for unseen dets
    samples_drawn: int
    prior_weight: float                     # this state's normalised prior weight
    probabilities: np.ndarray               # full |c_i|^2 vector
    det_arrays: List[np.ndarray]            # occupation vectors for all dets
    det_decimals: List[int]                 # decimal index for each det


@dataclass
class GlobalContext:
    """Cross-state info available at each checkpoint."""
    all_discovered_sds: List[Any]
    all_discovered_decimals: Set[int]
    round_number: int
    total_rounds: int
    Enuc: float = 0.0
    obt: Optional[np.ndarray] = None
    tbt: Optional[np.ndarray] = None
    ground_state_energy: Optional[float] = None
    ground_state_vector: Optional[np.ndarray] = None
    extra: Dict[str, Any] = field(default_factory=dict)


ScorerFn = Callable[[StateSnapshot, GlobalContext], float]


# ── tiny helpers ─────────────────────────────────────────────────────────────

def _spinorb_to_ab(sd: np.ndarray) -> Tuple[int, int]:
    norb = len(sd) // 2
    mask = 1 << np.arange(norb, dtype=np.uint64)
    return int(mask @ sd[0::2]), int(mask @ sd[1::2])


def _split_budget(total: int, n: int) -> List[int]:
    """
    Split `total` shots into `n` rounds as evenly as possible.
     Returns list of length n, summing to total.
     """
    base, rem = divmod(total, n)
    return [base + (1 if i < rem else 0) for i in range(n)]


def _distribute_uniform(uids: List[str], budget: int) -> Dict[str, int]:
    """
    Distribute `budget` shots uniformly across `uids`.
    Returns dict {uid: shots} summing to budget."""
    S = len(uids)
    if S == 0 or budget <= 0:
        return {u: 0 for u in uids}
    base, rem = divmod(budget, S)
    return {u: base + (1 if i < rem else 0) for i, u in enumerate(uids)}


def _distribute_weighted(uids: List[str], w: np.ndarray,
                         budget: int) -> Dict[str, int]:
    """
    Distribute `budget` shots across `uids` according to weights `w`.
    here is how it workd:
    number
    
    Returns dict {uid: shots} summing to budget."""
    if budget <= 0 or len(uids) == 0:
        return {u: 0 for u in uids}
    raw = w * budget
    alloc = np.floor(raw).astype(int)
    shortfall = budget - alloc.sum() 
    if shortfall > 0:
        for i in np.argsort(raw - alloc)[::-1][:int(shortfall)]:
            alloc[i] += 1
    return {u: int(alloc[i]) for i, u in enumerate(uids)}


# ── main loop ────────────────────────────────────────────────────────────────

def adaptive_sample(
    tagged_states: List[Tuple[Any, str]],
    total_shots: int,
    wisdom: Dict[str, float],
    scorer: ScorerFn,
    rng: np.random.Generator,
    scorer_args: ReoptScorerArgs,
    *,
    exploration: float = 0.05,
    adaptation: float = 0.30,
    n_rounds: int = 4,
) -> Tuple[List[Any], Dict[str, int], List[Dict[str, Any]]]:
    """
    Adaptive multi-round sampler with pluggable quality scorer.

    Parameters
    ----------
    wisdom : dict {uid: weight}
        Normalised prior allocation weights (e.g. from Boltzmann model).
        States with weight 0 are still reachable via exploration/adaptation.

    Returns
    -------
    unique_sds : list
        Unique SDs collected across all rounds in the standard triplet format.
    total_shots_used : dict {uid: int}
        Cumulative shots allocated to each state across all rounds.
    round_history : list of dict
        One record per (round, state), in round order, with keys:
        ``round`` (1-indexed), ``uid``, ``score`` (the scorer's output for
        that state this round, or ``None`` when adaptation fell back to the
        prior/uniform for the round -- e.g. round 0, or before the ground
        state was available), ``shots_explore``, ``shots_wisdom``,
        ``shots_adapt`` (the three budget components actually allocated to
        the state this round), ``shots_round_total`` (their sum), and
        ``shots_cumulative`` (total shots allocated to the state so far,
        through this round).
    """
    trust_prior = 1.0 - exploration - adaptation
    if trust_prior < -1e-9:
        raise ValueError(f"exploration ({exploration}) + adaptation ({adaptation}) > 1 " f"-- no room left for wisdom" )

    assert 0.0 <= exploration <= 1.0
    assert 0.0 <= adaptation <= 1.0
    assert 0.0 <= trust_prior <= 1.0

    S = len(tagged_states)
    if S == 0:
        return [], {}

    all_uids = [uid for _, uid in tagged_states]

    # ── prior weights (normalised) ──
    raw_w = np.array([wisdom.get(u, 0.0) for u in all_uids], dtype=float)
    w_sum = raw_w.sum()
    w_norm = raw_w / w_sum if w_sum > 0 else np.ones(S) / S
    n_zero = int((raw_w == 0).sum())
    if n_zero:
        print(f"  {n_zero}/{S} states have zero prior weight"
              f" -- exploration will scout them")

    # ── per-state bookkeeping ──
    info: Dict[str, dict] = {}
    for state, uid in tagged_states:
        probs = np.abs(np.array(state[2])) ** 2 # turn amplitudes -> probabilities
        prob_sum = probs.sum()
        assert np.isclose(prob_sum, 1.0, atol=1e-6), (
            f"Probabilities for state {uid} do not sum to 1 (sum={prob_sum:.10f})"
        )
        probs = probs / prob_sum  # renormalise so rng.choice never gets a dusty sum
        # Pre-convert det_decimals to a numpy array.  The vectorized novelty
        # check in the sampling phase needs array indexing (`arr[unique_idx]`),
        # and doing the list->array conversion once here saves it being redone
        # every round at high round counts.
        det_decimals_arr = np.fromiter(
            (int(d) for d in state[1]), dtype=np.int64, count=len(state[1])
        )
        info[uid] = dict(
            state=state, probs=probs,
            det_arrays=state[0],
            det_decimals=det_decimals_arr,
            seen=set(), k=0,
        )

    # ── pool sizes ──
    explore_total = int(exploration * total_shots)
    wisdom_total  = int(trust_prior * total_shots)
    adapt_total   = total_shots - explore_total - wisdom_total

    explore_per_round = _split_budget(explore_total, n_rounds)
    wisdom_per_round  = _split_budget(wisdom_total,  n_rounds)
    adapt_per_round   = _split_budget(adapt_total,   n_rounds)

    # ── collection ──
    unique_decimal_repr_of_sampled_states: Set[int] = set()
    unique_sds: List[Any] = []
    diag_cache: Dict[str, Any] = {} # for storing expensive diag results across rounds, like E0 and ground state vector for EN scorer
    total_shots_used: Dict[str, int] = {u: 0 for u in all_uids}
    round_history: List[Dict[str, Any]] = []

    for r in range(n_rounds):
        print(f"\n  -- round {r+1}/{n_rounds} ", end="")

        budget: Dict[str, int] = {u: 0 for u in all_uids}

        # (a) exploration -- uniform; same every round to keep rescuing zero-prior states
        explore_alloc = _distribute_uniform(all_uids, explore_per_round[r])
        for u, v in explore_alloc.items():
            budget[u] += v

        # (b) wisdom -- trust the prior (but still have to turn it into integer shots)
        wisdom_alloc = _distribute_weighted(all_uids, w_norm, wisdom_per_round[r])
        for u, v in wisdom_alloc.items():
            budget[u] += v

        # (c) adaptation -- scorer-driven (round 0: no data yet, use prior)
        # scores_this_round stays None per-uid whenever adaptation falls back
        # to prior/uniform (no scorer call this round) -- exported as-is so
        # the round history makes that fallback visible downstream.
        scores_this_round: Dict[str, Optional[float]] = {u: None for u in all_uids}
        _diag_needed = scorer_args.diagonalize_fn is not None
        _diag_ready  = '_E0' in diag_cache
        if r == 0 or adapt_per_round[r] == 0 or (_diag_needed and not _diag_ready):
            if r > 0 and adapt_per_round[r] > 0 and _diag_needed and not _diag_ready:
                # diag_cache is still empty -- the round-0 diagonalization either
                # failed (exception caught silently) or was skipped because too few
                # SDs were collected.  Fall back to the prior rather than crashing
                # inside the EN scorer.
                print("     | ground state not yet available (diag hiccup?), "
                      "falling back to uniform for adaptation")
            adapt_alloc = _distribute_uniform(all_uids, adapt_per_round[r])
            for u, v in adapt_alloc.items():
                budget[u] += v
        else:
            # `total_shots_used` is incremented only AFTER the sampling step
            # below, so at this point it holds the cumulative shot count
            # through round r-1 -- exactly the T_{r-1} that SW-UCB's ln(t) term
            # needs.  We hand it to the scorer through ctx.extra so the
            # EN-bandit variants do not have to reconstruct it (and so every
            # state scored within round r sees the SAME value).
            ctx = GlobalContext(
                all_discovered_sds=unique_sds,
                all_discovered_decimals=unique_decimal_repr_of_sampled_states,
                round_number=r, total_rounds=n_rounds,
                Enuc=scorer_args.Enuc,
                obt=scorer_args.obt, tbt=scorer_args.tbt,
                extra={'total_shots_so_far': int(sum(total_shots_used.values()))},
            )
            
            if '_E0' in diag_cache:
                ctx.ground_state_energy = diag_cache['_E0']
                ctx.ground_state_vector = diag_cache['_vec']

            scores = {}
            for i, uid in enumerate(all_uids):
                curr_state_info = info[uid] # unpack the info dict for this state to construct the snapshot
                snap = StateSnapshot(
                    uid=uid, state=curr_state_info["state"],
                    seen_indices=curr_state_info["seen"],
                    unseen_probs={
                        int(dec): float(curr_state_info["probs"][j])
                        for j, dec in enumerate(curr_state_info["det_decimals"])
                        if int(dec) not in curr_state_info["seen"]
                        and curr_state_info["probs"][j] > scorer_args.p_min
                    },
                    samples_drawn=curr_state_info["k"], # k is how many times we've sampled from this state so far
                    prior_weight=float(w_norm[i]),
                    probabilities=curr_state_info["probs"],
                    det_arrays=curr_state_info["det_arrays"],
                    det_decimals=[int(d) for d in curr_state_info["det_decimals"]],
                )
                scores[uid] = scorer(snap, ctx)

            assert all(u in scores for u in all_uids), "Scorer did not return a score for every state"
            assert all(s >= 0 for s in scores.values()), "Scorer returned negative scores, which is not allowed"
            sarr = np.array([scores[u] for u in all_uids], dtype=float)
            scores_this_round = scores

            if sarr.sum() > 0:
                adapt_alloc = _distribute_weighted(all_uids, sarr / sarr.sum(),
                                           adapt_per_round[r])
            else:
                print("     | all scores zero, using prior for adaptation")
                adapt_alloc = _distribute_weighted(all_uids, w_norm, adapt_per_round[r])
            for u, v in adapt_alloc.items():
                budget[u] += v

            rescued = [u for u in all_uids if wisdom.get(u, 0.0) == 0 and adapt_alloc.get(u, 0) > 0]
            if rescued:
                print(f"| {len(rescued)} zero-prior states rescued ", end="")

        # ── sample ──
        for u in all_uids:
            total_shots_used[u] += budget[u]
            round_history.append({
                "round": r + 1,
                "uid": u,
                "score": scores_this_round.get(u),
                "shots_explore": explore_alloc.get(u, 0),
                "shots_wisdom": wisdom_alloc.get(u, 0),
                "shots_adapt": adapt_alloc.get(u, 0),
                "shots_round_total": budget[u],
                "shots_cumulative": total_shots_used[u],
            })
        round_total = sum(budget.values())
        n_active = sum(1 for v in budget.values() if v > 0)
        print(f"| {round_total} shots -> {n_active}/{S} states")

        new_this_round = 0
        for _, uid in tagged_states:
            sample_budget_for_curr_state_for_curr_round = budget[uid]
            if sample_budget_for_curr_state_for_curr_round <= 0:
                continue
            curr_state_info = info[uid]
            indices = rng.choice(
                len(curr_state_info["probs"]),
                size=sample_budget_for_curr_state_for_curr_round,
                p=curr_state_info["probs"],
            )
            curr_state_info["k"] += sample_budget_for_curr_state_for_curr_round # update how many times we've sampled from this state

            unique_indices_drawn = np.unique(indices)  # collapse 10^8 -> ~hundreds in C
            if unique_indices_drawn.size == 0:
                continue

            # Vectorized gather: which det_decimal does each unique index correspond to?
            decimals_drawn = curr_state_info["det_decimals"][unique_indices_drawn]

            # Update per-state seen set in one shot (set.update beats per-element set.add)
            curr_state_info["seen"].update(int(d) for d in decimals_drawn)

            # Globally novel dets are the ones that weren't already in the bag.
            # We have to walk these in Python because we need the corresponding
            # det_array from curr_state_info["det_arrays"], and we have to grow
            # `unique_sds` / `unique_decimal_repr_of_sampled_states` together.
            # But the loop is now over O(unique outcomes) ~ few hundred, not O(n).
            for i, decinal_repr_of_sampled_SD in zip(unique_indices_drawn, decimals_drawn):
                decinal_repr_of_sampled_SD = int(decinal_repr_of_sampled_SD)
                if decinal_repr_of_sampled_SD not in unique_decimal_repr_of_sampled_states:
                    unique_decimal_repr_of_sampled_states.add(decinal_repr_of_sampled_SD)
                    unique_sds.append(
                        [[curr_state_info["det_arrays"][i]], [decinal_repr_of_sampled_SD], np.array([1.0])])
                    new_this_round += 1

        print(f"     +{new_this_round} new determinants"
              f" ({len(unique_sds)} total)")

        # ── intermediate diag (if scorer needs it) ──
        if scorer_args.diagonalize_fn is not None and len(unique_sds) > 0:
            # Loosen the eigensolver tolerance on every round but the last: the
            # EN / EN-bandit scorers only need the sign and rough magnitude of
            # <d|H|psi_0> to RANK states, so a coarse ground state is enough for
            # budget allocation and converges in far fewer matrix-vector
            # products.  The final round tightens to the production tolerance so
            # the banked E0 (and the warm-start seed left for any later call) is
            # accurate.
            _round_tol = 1e-8 if r == n_rounds - 1 else 1e-4
            try:
                try:
                    E0, vec_or_info = scorer_args.diagonalize_fn(
                        unique_sds, tol=_round_tol)
                except TypeError:
                    # A diagonalize_fn that predates the optional tol kwarg.
                    E0, vec_or_info = scorer_args.diagonalize_fn(unique_sds)
                diag_cache['_E0'] = E0
                diag_cache['_vec'] = vec_or_info
                print(f"     E0 = {E0:.8f} Ha")
            except Exception as e:
                print(f"     diag hiccup: {e}")

    print(f"\n{'='*60}")
    print(f"  DONE -- {len(unique_sds)} unique determinants collected")
    print(f"{'='*60}\n")
    return unique_sds, total_shots_used, round_history


# ══════════════════════════════════════════════════════════════════════════════
#  SCORERS
# ══════════════════════════════════════════════════════════════════════════════

# ── scorer A: diagonal Hamiltonian element ───────────────────────────────────

def make_diagonal_scorer(args: ReoptScorerArgs) -> ScorerFn:
    """
    Score a state by its expected energy gain from its unseen determinants.

    For each unseen determinant d_i in the state:
        energy_gain_if_added_i = max(highest_diag_energy_seen - <d_i|H|d_i>, 0)
        score contribution_i   = energy_gain_if_added_i * p_i

    The score is the sum of contributions over all unseen determinants.
    ``highest_diag_energy_seen`` is the diagonal energy of the worst
    (highest-energy) SD already in the collected bag — the most expendable
    one.  A candidate unseen det is valuable only if its diagonal energy is
    lower than this ceiling.
    """
    _diag_energy_cache: Dict[int, float] = {}

    def _cached_diag_energy(occ_vec: np.ndarray, det_decimal: int) -> float:
        """Compute and cache <d|H|d> for a given determinant."""
        if det_decimal not in _diag_energy_cache:
            _diag_energy_cache[det_decimal] = Helm_between_SDs(
                args.Enuc, args.obt, args.tbt,
                occ_vec, occ_vec, lrdm=False)
        return _diag_energy_cache[det_decimal]

    def scorer(snap: StateSnapshot, ctx: GlobalContext) -> float:
        # Warm the cache for any newly-discovered SDs only.
        # _diag_energy_cache persists across rounds and states, so SDs
        # cached in earlier rounds are already present — no need to
        # re-touch them on every scorer call.
        for discovered_sd in ctx.all_discovered_sds:
            det_decimal = discovered_sd[1][0]
            if det_decimal not in _diag_energy_cache:
                _cached_diag_energy(discovered_sd[0][0], det_decimal)

        # The ceiling: diagonal energy of the worst (highest-energy) SD in
        # the bag.  Computed only over confirmed-discovered SDs, not over
        # candidate dets — candidates are also added to _diag_energy_cache
        # during the inner loop below, and including them would spuriously
        # inflate the ceiling for states scored later in the same
        # adaptation step.
        if ctx.all_discovered_sds:
            highest_diag_energy_seen = max(
                _diag_energy_cache[sd[1][0]] for sd in ctx.all_discovered_sds
            )
        else:
            highest_diag_energy_seen = 0.0

        expected_discovery_gain = 0.0
        for det_idx, det_decimal in enumerate(snap.det_decimals):
            if det_decimal in snap.seen_indices:
                continue
            sampling_prob = float(snap.probabilities[det_idx])
            if sampling_prob < args.p_min:
                continue
            candidate_diag_energy = _cached_diag_energy(
                snap.det_arrays[det_idx], det_decimal)
            energy_gain_if_added = max(
                highest_diag_energy_seen - candidate_diag_energy, 0.0)
            expected_discovery_gain += energy_gain_if_added * sampling_prob
        return expected_discovery_gain

    return scorer

# ── scorer B: Epstein-Nesbet perturbative energy lowering ────────────────────

def make_en_scorer(args: ReoptScorerArgs) -> ScorerFn:
    """
    Epstein–Nesbet perturbative score for a state alpha:

        en_correction_i = |<d_i|H|psi_0>|^2 / (<d_i|H|d_i> - E_0)
        score_alpha     = sum_{unseen i} en_correction_i * sampling_prob_i

    Only determinants with <d_i|H|d_i> > E_0 are counted (positive EN denominator);
    candidates at or below E_0 are skipped — their EN correction is undefined or
    negative, which can happen when the partial-CI E_0 is above some diagonal elements.

    Requires ctx.ground_state_energy and ctx.ground_state_vector to be populated
    (i.e. a diagonalize_fn must be provided in ReoptScorerArgs so that the first
    partial diagonalization runs at the end of round 0).

    h_coupling = <d_i|H|psi_0> uses the same vectorized connectivity pre-filter as
    make_en_bandit_loo_scorer's _sigma_d: a <=2-body Hamiltonian has an EXACT zero
    matrix element between any two determinants that differ in more than 4
    spin-orbitals (Slater-Condon rules — one/two-body terms move at most 2
    electrons, i.e. flip at most 2/4 occupation-vector positions), and bag SDs
    with negligible ground-state weight contribute negligibly regardless. Both
    checks run as batched numpy ops over the whole bag per candidate instead of
    a per-element Python loop, so Helm_between_SDs (the expensive, branchy
    scalar routine) is only called for the — typically tiny — surviving subset.
    This is a pure speed optimization: the connectivity filter never discards a
    nonzero term, so results are unchanged from the unfiltered O(candidates x
    bag) loop this replaces.
    """
    # Persistent cache: det_decimal -> <d|H|d>.  Shared across all scorer calls
    # (all rounds, all states) because the diagonal element depends only on the
    # determinant, not on which state or round we are in.
    _hdiag_cache: Dict[int, float] = {}

    def _cached_hdiag(occ_vec: np.ndarray, det_decimal: int) -> float:
        """Return (and cache) the diagonal Hamiltonian element <d|H|d>."""
        if det_decimal not in _hdiag_cache:
            _hdiag_cache[det_decimal] = Helm_between_SDs(
                args.Enuc, args.obt, args.tbt,
                occ_vec, occ_vec, lrdm=False)
        return _hdiag_cache[det_decimal]

    def _h_coupling(candidate_occ: np.ndarray,
                     bag_occ_matrix: np.ndarray,
                     gs_coeffs: np.ndarray,
                     h_coupling_floor: float) -> float:
        """<d_i|H|psi_0> = sum_{d in bag} c_d <d_i|H|d>, vectorized-pruned
        (same technique as make_en_bandit_loo_scorer's _sigma_d)."""
        coeff_mask = np.abs(gs_coeffs) >= h_coupling_floor
        if not np.any(coeff_mask):
            return 0.0
        ndiff = np.count_nonzero(candidate_occ[None, :] != bag_occ_matrix, axis=1)
        connect_mask = (ndiff <= 4) & coeff_mask
        idxs = np.nonzero(connect_mask)[0]
        if idxs.size == 0:
            return 0.0
        s = 0.0
        for bag_idx in idxs:
            h_off = Helm_between_SDs(
                args.Enuc, args.obt, args.tbt,
                candidate_occ, bag_occ_matrix[bag_idx], lrdm=False)
            s += gs_coeffs[bag_idx] * h_off
        return s

    def scorer(snap: StateSnapshot, ctx: GlobalContext) -> float:

        if ctx.ground_state_energy is None or ctx.ground_state_vector is None:
            raise ValueError("EN scorer requires ground state energy and vector in context")

        ground_state_energy: float = ctx.ground_state_energy
        # Snapshot the coefficient vector and the bag at the start of this scorer
        # call.  ctx.ground_state_vector is a numpy array owned by diag_cache; taking
        # a local reference is safe (we never mutate it), but naming it explicitly
        # makes the intent clear and protects against accidental in-place writes.
        gs_coeffs: np.ndarray = ctx.ground_state_vector

        # Snapshot the bag as a plain list so that any appends that happen to
        # ctx.all_discovered_sds after this scorer is entered (e.g. if the loop
        # ordering ever changes) do not silently grow the bag mid-loop and
        # desynchronise it from gs_coeffs (which has a fixed length).
        bag_sds: List[Any] = list(ctx.all_discovered_sds)

        assert len(bag_sds) == len(gs_coeffs), (
            f"bag length ({len(bag_sds)}) != gs_coeffs length ({len(gs_coeffs)}); "
            "ground state vector is stale relative to the discovered SD bag"
        )

        # Stack the bag's occupation vectors once per scorer call (not once per
        # candidate determinant), so the connectivity pre-filter can run as a
        # single vectorized comparison against a plain (n_bag, n_spinorb) array.
        bag_occ_matrix: np.ndarray = np.array([sd[0][0] for sd in bag_sds])

        total_en_gain = 0.0

        for det_idx, candidate_decimal in enumerate(snap.det_decimals):
            if candidate_decimal in snap.seen_indices:
                continue
            sampling_prob = float(snap.probabilities[det_idx])
            if sampling_prob < args.p_min:
                continue

            candidate_occ_vec = snap.det_arrays[det_idx]

            # EN denominator guard: if <d_i|H|d_i> <= E_0 the EN formula breaks
            # down (denominator zero or negative).  This can occur when the
            # partial-CI E_0 is not yet converged and sits above some diagonal
            # elements.  Skip such candidates rather than letting a negative
            # denominator flip the sign of the score contribution.
            en_denominator = _cached_hdiag(candidate_occ_vec, candidate_decimal) - ground_state_energy
            if en_denominator < 1e-12:
                continue

            # h_coupling = <d_i|H|psi_0> = sum_{d in bag} gs_coeff_d * <d_i|H|d>
            h_coupling = _h_coupling(candidate_occ_vec, bag_occ_matrix, gs_coeffs,
                                      h_coupling_floor=1e-12)

            if abs(h_coupling) < 1e-15:
                continue

            en_correction = (h_coupling ** 2) / en_denominator
            total_en_gain += en_correction * sampling_prob

        return total_en_gain

    return scorer

# ══════════════════════════════════════════════════════════════════════════════
#  SCORER C: Oracle-Free EN-Bandit  (SW-UCB tempered, sliding-window)
# ══════════════════════════════════════════════════════════════════════════════
#
# Two variants of the oracle-free Epstein-Nesbet bandit scorer.  Both are
# drop-in replacements for the deprecated single-function make_en_bandit_scorer
# and share the SAME signature as make_diagonal_scorer / make_en_scorer:
#
#     scorer = make_en_bandit_loo_scorer(args, window=W, beta=BETA)     # Variant 1
#     scorer = make_en_bandit_block_scorer(args, window=W, beta=BETA)   # Variant 2
#     adaptive_sample(..., scorer=scorer, ...)
#
# Why "oracle-free"?  The oracle EN scorer (make_en_scorer) walks the FULL
# unseen-determinant distribution {p_{alpha,i}} of each state and computes the
# exact expected per-shot energy lowering
#
#       theta_alpha = sum_{i in U_alpha} p_{alpha,i} * q_{alpha,i} .
#
# A real quantum device never hands us {p_{alpha,i}} -- it hands us SHOTS.  Both
# variants below estimate theta_alpha from the random sample of SDs that actually
# surfaced last round (N_alpha^{(r-1)} = the SDs first revealed by state alpha),
# divided by the shots spent (n_alpha^{(r-1)}).  That makes G_hat a Monte-Carlo
# estimator of theta_alpha rather than the exact quantity.
#
# Because theta_alpha DECAYS as the unseen tail U_alpha is depleted (each shot
# can only reveal an SD once), this is a *rotting* bandit: the per-shot reward
# of an arm shrinks the more it is pulled.  The sliding window of length W is
# the standard remedy -- it forgets stale rounds so G_bar tracks the current
# (shrinking) reward rather than an inflated lifetime average.
#
# References
# ----------
#   Auer, Cesa-Bianchi & Fischer, Machine Learning 47 (2002) -- origin of the
#       UCB confidence radius sqrt(ln t / n).  UCB1 itself is stationary and is
#       NOT used here; only its confidence-radius idea is borrowed.
#   Garivier & Moulines, ALT (2011) -- sliding-window UCB (SW-UCB): the bonus
#       this core implements (windowed count, log capped at Theta_W).
#   Levine, Crammer & Mannor, NeurIPS 30 (2017) -- rotting bandits; motivates
#       the sliding window (theta_alpha decays, their Assumption 2.1).
#   Seznec et al., AISTATS (2019) -- justifies the window-mean + bonus combo.
#
# The two variants differ ONLY in how G_hat_alpha^{(r-1)} is formed; the
# window / SW-UCB / T_{r-1} machinery is identical and lives in the shared core
# _make_en_bandit_core below.
#
#   Variant 1 -- Deflated leave-one-out (make_en_bandit_loo_scorer)
#       Per newly-revealed SD d, estimates its individual EN energy lowering
#       q_d = sigma_tilde_d^2 / (h_dd - E_0).  Because d already sits in S (it
#       was diagonalised last round), its coupling to |psi_0> contains a
#       self-term c_d * h_dd; the LOO "deflation" subtracts it so sigma_tilde_d
#       measures d's coupling to everything BUT itself.  G_hat is the per-shot
#       average of q_d over d in N_alpha^{(r-1)}.  Cost: 0 extra diagonalisations
#       (reuses the round's ground-state vector).  Treats the batch additively.
#
#   Variant 2 -- Block leave-out (make_en_bandit_block_scorer)
#       Re-diagonalises H on S^{(r-1)} \ N_alpha^{(r-1)} -- the pooled set with
#       state alpha's whole new batch removed -- giving E_alpha^-.  By the
#       variational principle E_alpha^- >= E_0, and G_hat = (E_alpha^- - E_0) /
#       n_alpha^{(r-1)} is the EXACT joint per-shot energy the batch bought.
#       Unlike Variant 1 this captures redundancy / synergy WITHIN a batch
#       (non-additive).  Cost: S reduced diagonalisations per round (one per
#       state), embarrassingly parallel across alpha.
#
# Bookkeeping notes
# -----------------
# The StateSnapshot carries `seen_indices` (cumulative) and `samples_drawn`
# (cumulative).  To recover N_alpha^{(r-1)} and n_alpha^{(r-1)} we diff against
# the previous round's snapshot; those per-round deltas are tracked inside the
# scorer's closure rather than by extending the dataclasses, so this remains a
# purely additive change.
#
# T_{r-1} (the "t" in SW-UCB's ln t) is supplied exactly by the adaptive_sample
# loop through ctx.extra['total_shots_so_far'].  A self-contained fallback is
# kept for safety if the scorer is ever driven by an un-patched loop.
 
 
def _make_en_bandit_core(
    args,
    *,
    window: int,
    beta: float,
    g_hat_fn: Callable[["StateSnapshot", "GlobalContext", Set[int], int], float],
    name: str,
) -> ScorerFn:
    """
    Shared SW-UCB / sliding-window machinery for the EN-bandit scorers.

    Not UCB1 (which is stationary: lifetime mean, arg-max, global ln t).  This is
    the sliding-window UCB of Garivier & Moulines (2011): windowed mean (theta_alpha
    rots), proportional allocation, and a confidence log capped at the window.

    Each variant plugs a `g_hat_fn` into this core, which diffs the cumulative
    snapshot for N_alpha^{(r-1)} / n_alpha^{(r-1)}, maintains the length-W window
    (G_bar^{(W)}, n_alpha^{(W)}), and adds the SW-UCB bonus
        beta * sqrt( ln( min(T_{r-1}, Theta_W) ) / n_alpha^{(W)} ),
    with Theta_W = T_{r-1} - T_{max(0, r-1-W)} the shots fired in the last W rounds.
 
    Parameters
    ----------
    g_hat_fn : callable(snap, ctx, new_dets, shots_this_rnd) -> float
        Variant-specific estimator of G_hat_alpha^{(r-1)} >= 0.  `new_dets` is
        N_alpha^{(r-1)} (a set of decimal SD indices) and `shots_this_rnd` is
        n_alpha^{(r-1)}.
    name : str
        Human-readable scorer name, used only in error messages.
    """
    if window < 1:
        raise ValueError(f"window must be >= 1 (got {window})")
 
    # ── persistent state (lives across all scorer calls / rounds) ────────────
    # Per-state history: deques of length <= window holding (G_hat, n_alpha)
    # for the last W rounds.  Deques auto-evict the oldest entry when full,
    # which is exactly the sliding-window "forget stale rounds" behaviour.
    _score_history: Dict[str, Deque[float]] = {}
    _shots_history: Dict[str, Deque[int]] = {}
 
    # Cumulative snapshot as of the LAST time we processed each uid (one round
    # ago, since every uid is scored every round).
    _prev_seen: Dict[str, Set[int]] = {}
    _prev_samples: Dict[str, int] = {}
 
    # Fallback-only: last reported cumulative shot count per uid, and a per-round
    # cache so the fallback T is call-order-independent within a round.
    _last_cum: Dict[str, int] = {}
    _round_T_fallback: Dict[int, int] = {}
 
    # SW-UCB: per-round record of the cumulative total T_{r-1}, keyed by round,
    # so Theta_W = T_{r-1} - T_{(r-1)-W} caps the bonus log at the window in shots.
    # Same value for every state in a round -> call-order-independent.
    _cum_total_at_round: Dict[int, int] = {}
 
    def scorer(snap: "StateSnapshot", ctx: "GlobalContext") -> float:
        """Return SWO_alpha^{(r)} for state alpha in the upcoming round r."""
        if ctx.ground_state_energy is None:
            # adaptive_sample falls back to the prior when the round-0
            # diagonalisation has not run, so this scorer should never be
            # invoked in that case -- but be defensive.
            raise ValueError(
                f"{name} scorer requires ground state energy in ctx "
                "(set args.diagonalize_fn)"
            )
 
        uid = snap.uid
        r = ctx.round_number  # round about to start
 
        # ── (1) per-round deltas: N_alpha^{(r-1)} and n_alpha^{(r-1)} ──
        prev_seen = _prev_seen.get(uid, set())
        prev_samples = _prev_samples.get(uid, 0)
        curr_seen = snap.seen_indices
        curr_samples = snap.samples_drawn
 
        new_dets = curr_seen - prev_seen          # N_alpha^{(r-1)}
        shots_this_rnd = curr_samples - prev_samples  # n_alpha^{(r-1)}
 
        # ── (2) variant-specific point estimate G_hat_alpha^{(r-1)} >= 0 ──
        g_hat = float(g_hat_fn(snap, ctx, new_dets, shots_this_rnd))
 
        # ── (3) push into the length-W sliding window ──
        if uid not in _score_history:
            _score_history[uid] = deque(maxlen=window)
            _shots_history[uid] = deque(maxlen=window)
        _score_history[uid].append(g_hat)
        _shots_history[uid].append(shots_this_rnd)
 
        # ── (4) sliding-window aggregates  G_bar^{(W)} , n_alpha^{(W)} ──
        if len(_score_history[uid]) == 0:
            gbar, n_W = 0.0, 0
        else:
            gbar = float(np.mean(_score_history[uid]))
            n_W = int(sum(_shots_history[uid]))
 
        # ── (5) cumulative total shots T_{r-1} (the "t" in SW-UCB's ln t) ──
        # Exact value handed in by adaptive_sample; fall back to a per-round
        # cached reconstruction (gives T_{r-2}, also exact and self-contained)
        # only if the loop did not supply it.
        T_minus_1: Optional[int] = None
        if ctx.extra and 'total_shots_so_far' in ctx.extra:
            T_minus_1 = int(ctx.extra['total_shots_so_far'])
        else:
            if r not in _round_T_fallback:
                _round_T_fallback[r] = int(sum(_last_cum.values()))
            T_minus_1 = _round_T_fallback[r]
 
        # Record T_{r-1} so later rounds can look back W rounds to build Theta_W.
        _cum_total_at_round[r] = T_minus_1
 
        # ── (6) update per-state cumulative trackers (AFTER reading them) ──
        _prev_seen[uid] = set(curr_seen)
        _prev_samples[uid] = curr_samples
        _last_cum[uid] = curr_samples
 
        # ── (7) SW-UCB confidence bonus (Garivier-Moulines) ──
        # Log capped at the window length in shots Theta_W = T_{r-1} - T_{(r-1)-W},
        # not the lifetime T_{r-1}.  T_lookback is 0 when the window reaches before
        # the first scored round (T_0 = 0), so Theta_W then collapses to T_{r-1}.
        T_lookback = _cum_total_at_round.get(r - window, 0)
        Theta_W = T_minus_1 - T_lookback
        log_arg = min(T_minus_1, Theta_W)          # == Theta_W, since Theta_W <= T_{r-1}

        # n_W floored at 1 (no shots in window -> max bonus); log_arg at 2 (keeps
        # ln > 0 on the first round and absorbs the Theta_W in {0,1} edge cases).
        n_W_safe = max(n_W, 1)
        log_arg_safe = max(log_arg, 2)
        sw_ucb_bonus = beta * float(np.sqrt(np.log(log_arg_safe) / n_W_safe))

        swo = gbar + sw_ucb_bonus  # SWO_alpha^{(r)}: sliding-window optimistic score

        # G_bar >= 0 and sw_ucb_bonus >= 0, so swo >= 0; the max() is belt-and-braces
        # for the adaptive_sample loop's non-negativity assertion.
        return float(max(swo, 0.0))
 
    return scorer
 
 
# ── Variant 1: Deflated leave-one-out ────────────────────────────────────────
 
def make_en_bandit_loo_scorer(
    args,                          # ReoptScorerArgs
    *,
    window: int = 3,
    beta: float = 1.0,
    h_coupling_floor: float = 1e-10,
    en_denom_floor: float = 1e-12,
    deflation_norm_floor: float = 1e-12,
) -> ScorerFn:
    """
    Oracle-Free EN-Bandit scorer, Variant 1 -- Deflated leave-one-out.
 
    For each SD d newly revealed by state alpha last round
    (d in N_alpha^{(r-1)}, hence already in the pooled set S and in the
    ground-state estimate |psi_0^{(r-1)}>):
 
        c_d            = <d|psi_0^{(r-1)}>                         (amplitude already in hand)
        sigma_d        = <d|H|psi_0^{(r-1)}> = sum_{d' in S} c_{d'} <d|H|d'>
        sigma_tilde_d  = sigma_d - c_d * h_dd                      (deflation: drop d's self-term)
        q_d            = sigma_tilde_d^2 / [ (1 - c_d^2) (h_dd - E_0^{(r-1)}) ]

        G_hat_alpha^{(r-1)} = (1 / n_alpha^{(r-1)}) * sum_{d in N_alpha^{(r-1)}} q_d

    The deflation is the crux: d is no longer an *unseen* candidate (as it is
    in make_en_scorer) -- it was diagonalised into |psi_0^{(r-1)}> already, so
    its bare coupling sigma_d double-counts the self-term c_d * h_dd.  Removing
    it leaves the coupling of d to everything *but* itself, which is the
    leave-one-out signal of how much d still pulls on the rest of the space.
    No re-diagonalisation: c_d and the bag coefficients come straight from the
    round's existing ground-state vector.

    Normalisation (the (1 - c_d^2) factor): with |psi_0> = c_d|d> + |phi_d>,
    sigma_tilde_d = <d|H|phi_d>, but ||phi_d|| = sqrt(1 - c_d^2) < 1, so the EN
    lowering into the normalised residual carries a 1/(1 - c_d^2) rescaling --
    exact and free.  Omitting it under-weights every d, worst for high-amplitude
    ones (c_d^2 -> 1).  Variant 2 measures the lift directly and is unaffected.
 
    G_hat treats the batch ADDITIVELY (each d scored independently); use
    Variant 2 (make_en_bandit_block_scorer) as the additivity audit.
 
    Parameters
    ----------
    args : ReoptScorerArgs
        Must have args.diagonalize_fn wired up -- the bandit needs E_0 and the
        bag coefficients (the ground-state vector) at the start of every round.
    window : int, default 3
        Sliding-window length W (in rounds) for averaging G_hat^{(r')}.
    beta : float, default 1.0
        SW-UCB exploration coefficient.
    h_coupling_floor : float
        Skip bag SDs whose ground-state coefficient is below this magnitude
        when accumulating sigma_d -- keeps the inner loop O(support of |psi_0>)
        instead of O(|bag|).
    en_denom_floor : float
        If h_dd - E_0 <= en_denom_floor the EN denominator is (near-)zero or
        negative -- skip d, same guard as make_en_scorer.
    deflation_norm_floor : float, default 1e-12
        Floor on the deflation-norm factor (1 - c_d^2).  Guards the degenerate
        case |d> = |psi_0> (c_d^2 -> 1, residual norm -> 0) and finite
        eigensolver tolerance; without it a determinant that nearly *is* the
        ground state would blow up or (with c_d^2 numerically > 1) flip sign.
    """
    if args.diagonalize_fn is None:
        raise ValueError(
            "EN-bandit (deflated LOO) scorer requires args.diagonalize_fn "
            "to be set (needs E_0 and the ground-state vector each round)"
        )
 
    # Per-determinant diagonal H element cache: det_decimal -> <d|H|d>.
    # <d|H|d> depends only on the determinant, so it is shared across all
    # scorer calls (every round, every state).
    _hdiag_cache: Dict[int, float] = {}
 
    def _cached_hdiag(occ_vec: np.ndarray, det_decimal: int) -> float:
        if det_decimal not in _hdiag_cache:
            _hdiag_cache[det_decimal] = Helm_between_SDs(
                args.Enuc, args.obt, args.tbt,
                occ_vec, occ_vec, lrdm=False,
            )
        return _hdiag_cache[det_decimal]
 
    def _sigma_d(candidate_occ: np.ndarray,
                 bag_occ_matrix: np.ndarray,
                 gs_coeffs: np.ndarray) -> float:
        """
        sigma_d = <d|H|psi_0> = sum_{d' in bag} c_{d'} <d|H|d'>.

        This is the FULL coupling and still includes the self-term
        c_d * h_dd (the d' = d term); the caller deflates it.

        Vectorized pre-filter: a real (<=2-body) Hamiltonian has a zero matrix
        element between any two determinants that differ in more than 4
        spin-orbitals, and bag SDs whose coefficient is below h_coupling_floor
        are negligible.  Both checks are batched across the whole bag in a
        couple of numpy calls instead of a per-element Python loop, and
        Helm_between_SDs (the expensive, branchy scalar routine) is only
        called for the — typically tiny — surviving subset. In practice only
        a few percent of a multi-thousand-determinant bag is ever within 4
        spin-orbitals of a given candidate, so this prunes the vast majority
        of what used to be full Helm_between_SDs calls (each of which pays
        its own numpy overhead just to discover the result is zero).
        """
        coeff_mask = np.abs(gs_coeffs) >= h_coupling_floor
        if not np.any(coeff_mask):
            return 0.0
        ndiff = np.count_nonzero(candidate_occ[None, :] != bag_occ_matrix, axis=1)
        connect_mask = (ndiff <= 4) & coeff_mask
        idxs = np.nonzero(connect_mask)[0]
        if idxs.size == 0:
            return 0.0
        s = 0.0
        for bag_idx in idxs:
            h_off = Helm_between_SDs(
                args.Enuc, args.obt, args.tbt,
                candidate_occ, bag_occ_matrix[bag_idx], lrdm=False,
            )
            s += gs_coeffs[bag_idx] * h_off
        return s
 
    def g_hat_fn(snap: "StateSnapshot", ctx: "GlobalContext",
                 new_dets: Set[int], shots_this_rnd: int) -> float:
        # Nothing new to score -> no evidence this round.  Recording 0 in the
        # window is correct; the SW-UCB bonus still drives the state's allocation.
        if shots_this_rnd <= 0 or not new_dets:
            return 0.0
 
        if ctx.ground_state_vector is None:
            raise ValueError(
                "EN-bandit (deflated LOO) scorer requires the ground-state "
                "vector in ctx (set args.diagonalize_fn)"
            )
 
        E0: float = ctx.ground_state_energy
        gs_coeffs: np.ndarray = ctx.ground_state_vector
 
        # Snapshot the bag as a plain list so any later append to
        # ctx.all_discovered_sds cannot desynchronise it from gs_coeffs.
        bag_sds: List[Any] = list(ctx.all_discovered_sds)
        assert len(bag_sds) == len(gs_coeffs), (
            f"bag length ({len(bag_sds)}) != gs_coeffs length "
            f"({len(gs_coeffs)}); ground-state vector is stale"
        )

        # Stack the bag's occupation vectors once per g_hat_fn call (not once
        # per candidate d in new_dets) so _sigma_d's vectorized connectivity
        # filter can run against a plain (n_bag, n_spinorb) array.
        bag_occ_matrix: np.ndarray = np.array([sd[0][0] for sd in bag_sds])

        # decimal -> bag index, so we can read c_d = <d|psi_0> directly.
        bag_dec_to_idx: Dict[int, int] = {
            int(sd[1][0]): i for i, sd in enumerate(bag_sds)
        }
        # decimal -> index within THIS state's determinant list (for occ vecs).
        det_dec_to_idx: Dict[int, int] = {
            int(d): i for i, d in enumerate(snap.det_decimals)
        }
 
        g_hat_sum = 0.0
        for d_dec in new_dets:
            d = int(d_dec)
            if d not in det_dec_to_idx:
                # Newly-seen SD not in this state's own support: cannot score
                # it from alpha's perspective.  Should not happen given how
                # seen_indices is maintained per-state, but be defensive.
                continue
 
            occ = snap.det_arrays[det_dec_to_idx[d]]
 
            h_dd = _cached_hdiag(occ, d)
            en_denom = h_dd - E0
            if en_denom < en_denom_floor:
                # EN formula breaks down (denominator zero/negative) when the
                # partial-CI E_0 sits above h_dd.  Skip, as make_en_scorer does.
                continue
 
            sigma = _sigma_d(occ, bag_occ_matrix, gs_coeffs)
 
            # Deflation: subtract d's own self-term c_d * h_dd so the numerator
            # measures d's coupling to S \ {d} (leave-one-out).
            c_d = float(gs_coeffs[bag_dec_to_idx[d]]) if d in bag_dec_to_idx else 0.0
            sigma_tilde = sigma - c_d * h_dd

            # Deflation-norm: residual |phi_d> has norm sqrt(1-c_d^2), so q_d
            # carries a 1/(1-c_d^2) factor.  Floor it for the |d>=|psi_0> case.
            deflation_norm = 1.0 - c_d * c_d
            if deflation_norm < deflation_norm_floor:
                deflation_norm = deflation_norm_floor

            # q_d >= 0 always (square / strictly-positive denominator).
            g_hat_sum += (sigma_tilde * sigma_tilde) / (deflation_norm * en_denom)
 
        return g_hat_sum / shots_this_rnd  # MC average over the shots spent
 
    return _make_en_bandit_core(
        args, window=window, beta=beta,
        g_hat_fn=g_hat_fn, name="EN-bandit (deflated LOO)",
    )
 
 
# ── Variant 2: Block leave-out ───────────────────────────────────────────────
 
def make_en_bandit_block_scorer(
    args,                          # ReoptScorerArgs
    *,
    window: int = 3,
    beta: float = 1.0,
    en_lift_floor: float = 0.0,
) -> ScorerFn:
    r"""
    Oracle-Free EN-Bandit scorer, Variant 2 -- Block leave-out.
 
    For each state alpha, re-diagonalise H on the pooled set with alpha's whole
    new batch removed:
 
        E_alpha^-           = E_0( S^{(r-1)} \ N_alpha^{(r-1)} )
        G_hat_alpha^{(r-1)} = (E_alpha^- - E_0^{(r-1)}) / n_alpha^{(r-1)}
 
    By the variational principle removing determinants can only raise the
    ground-state energy, so E_alpha^- >= E_0^{(r-1)} and G_hat >= 0; it is the
    EXACT joint energy that alpha's batch bought, per shot spent.  Removing the
    batch as a single lump (rather than determinant-by-determinant) captures
    redundancy and synergy AMONG alpha's own determinants -- the non-additive
    information Variant 1 cannot see.  Running both side by side is the
    additivity audit referenced in the algorithm notes.
 
    Cost: one reduced diagonalisation per state per round (S total), plus the
    loop's end-of-round full refresh.  The reduced subspaces are only slightly
    smaller than S^{(r-1)} and are embarrassingly parallel across alpha, so with
    enough cores the wall-clock cost is closer to one diagonalisation than S+1.
    Parameters
    ----------
    args : ReoptScorerArgs
        Must have args.diagonalize_fn wired up -- it is reused to perform the
        reduced diagonalisations.
    window : int, default 3
        Sliding-window length W (in rounds) for averaging G_hat^{(r')}.
    beta : float, default 1.0
        SW-UCB exploration coefficient.
    en_lift_floor : float, default 0.0
        E_alpha^- - E_0 is clamped up to this floor.  The variational principle
        guarantees the lift is >= 0; a tolerance-limited iterative solver can
        nonetheless return a hair below E_0, which the clamp absorbs (and which
        keeps the adaptive_sample loop's non-negativity assertion satisfied).
 
    Note
    ----
    args.diagonalize_fn (make_pyci_diagonalizer) rebuilds the PyCI Hamiltonian
    from the FCIDUMP on every call.  For large S a diagonalize_fn that caches
    the Hamiltonian object across calls would cut the per-round overhead
    substantially; the scoring logic here is agnostic to that optimisation.
    """
    if args.diagonalize_fn is None:
        raise ValueError(
            "EN-bandit (block leave-out) scorer requires args.diagonalize_fn "
            "to be set (needs reduced diagonalisations each round)"
        )
 
    _warned_empty = [False]  # mutable flag: warn at most once about empty subspaces
 
    def g_hat_fn(snap: "StateSnapshot", ctx: "GlobalContext",
                 new_dets: Set[int], shots_this_rnd: int) -> float:
        # No shots / no new SDs -> the reduced set equals the full set, the
        # lift is exactly 0.  Record 0; the SW-UCB bonus still drives allocation.
        if shots_this_rnd <= 0 or not new_dets:
            return 0.0
 
        E0: float = ctx.ground_state_energy
 
        bag_sds: List[Any] = list(ctx.all_discovered_sds)
        new_dec: Set[int] = {int(d) for d in new_dets}
 
        # S^{(r-1)} \ N_alpha^{(r-1)} : the pooled set with alpha's batch out.
        reduced = [sd for sd in bag_sds if int(sd[1][0]) not in new_dec]
 
        if len(reduced) == len(bag_sds):
            # Nothing of alpha's batch is actually in the pool -- no lift to
            # measure (should not happen: SDs seen by alpha are in the bag).
            return 0.0
 
        if len(reduced) == 0:
            # alpha revealed the ENTIRE pool -- an empty subspace cannot be
            # diagonalised.  Edge case for tiny systems / very early rounds;
            # record 0 and let the SW-UCB bonus surface the state.
            if not _warned_empty[0]:
                print("     | EN-bandit (block): a state's batch is the whole "
                      "pooled set; reduced subspace empty -- scoring 0")
                _warned_empty[0] = True
            return 0.0
 
        # E_alpha^- : ground-state energy of the reduced pooled set.
        E_minus, _ = args.diagonalize_fn(reduced)
 
        lift = E_minus - E0
        if lift < en_lift_floor:
            lift = en_lift_floor  # clamp variational/numerical noise
 
        return lift / shots_this_rnd
 
    return _make_en_bandit_core(
        args, window=window, beta=beta,
        g_hat_fn=g_hat_fn, name="EN-bandit (block leave-out)",
    )
 
 

# ── pyci diagonalizer ────────────────────────────────────────────────────────

def make_pyci_diagonalizer(fcidump_path: str, nelec: int):
    """Returns ``(all_sds[, tol]) -> (E0, eigenvector)`` for ScorerArgs.diagonalize_fn.

    Incremental, warm-started PyCI ground-state diagonalizer.

    The original implementation reloaded the FCIDUMP from disk and rebuilt the
    FullCI wave function (and the sparse CI operator) from scratch on *every*
    round, then ran a cold ARPACK solve from a random vector.  Across
    ``n_rounds`` checkpoints that made the cost O(n_rounds * |bag_final|) and
    left the diagonalization as a single-threaded serial bottleneck.

    This version keeps three things alive in the closure across calls:

      * ``ham``  -- loaded from the FCIDUMP exactly once;
      * ``wfn``  -- the FullCI wave function, grown in place;
      * ``op``   -- the sparse operator, extended in place via
                    ``sparse_op.update`` (PyCI's HCI grow-and-resolve hook)
                    rather than reconstructed.

    so that when round ``r`` adds only a handful of determinants to the bag,
    only those determinants are added and only their rows/columns of the CI
    matrix are assembled.  The previous ground-state eigenvector is reused as
    the Lanczos/ARPACK initial guess (``c0`` -- padded with zeros for the newly
    added rows), which collapses the iteration count because successive rounds
    perturb ``E0`` only slightly.

    Fast (incremental) path -- taken iff the incoming ``all_sds`` is an
    order-preserving *extension* of the cached determinant list (cached list is
    a prefix of the incoming one).  This is exactly the monotonic growth the
    adaptive loop's end-of-round call produces.

    Cold path -- any other call: a strict subset, or a reordering, e.g. the
    block leave-out scorer's reduced subspaces ``S \\ N_alpha``.  These are
    diagonalized on a throwaway wave function that still *reuses the cached
    Hamiltonian object*, so no FCIDUMP reload happens there either, and the
    cached incremental chain is left untouched.

    Determinant insertion order is preserved exactly, so the returned
    eigenvector is indexed consistently with ``all_sds`` -- bit-for-bit the
    same contract the original code exposed, which the EN / EN-bandit scorers
    rely on when mapping bag positions to coefficients ``c_d = <d|psi_0>``.

    Parameters of the returned closure
    ----------------------------------
    all_sds : list
        Determinant bag in the triplet format ``[[occ], [decimal], amp]``.
    tol : float, optional (default 1e-8)
        ARPACK convergence tolerance for this call.  The adaptive loop passes a
        looser value on non-final rounds (the EN score only needs the sign and
        rough magnitude of the coupling to rank states); the final round
        tightens it so the banked ``E0`` and the warm-start seed are accurate.
    """
    import pyci

    occs = (nelec // 2, nelec - nelec // 2)

    state: Dict[str, Any] = {
        "ham": None,          # cached Hamiltonian (loaded once from the FCIDUMP)
        "wfn": None,          # persistent FullCI wfn for the incremental chain
        "op": None,           # persistent sparse operator for the chain
        "chain_keys": [],     # decimal keys in the wfn, in insertion order
        "prev_vec": None,     # last ground-state eigenvector (len == len(chain_keys))
        "prev_energy": None,  # last ground-state energy
    }

    def _get_ham():
        if state["ham"] is None:
            state["ham"] = pyci.hamiltonian(fcidump_path)
        return state["ham"]

    def _solve(op, ndet: int, c0: Optional[np.ndarray], tol: float) -> Tuple[float, np.ndarray]:
        """Ground-state solve.  The 1x1 CI matrix is handled without ARPACK."""
        if ndet == 1:
            # 1-SD case: the single determinant IS the ground state, with
            # energy <d|H|d>.  op.get_element returns the bare matrix element;
            # add ham.ecore so the result is consistent with op.solve(), which
            # includes the core energy.
            return float(op.get_element(0, 0)) + _get_ham().ecore, np.array([1.0])
        if c0 is not None:
            e_vals, e_vecs = op.solve(n=1, c0=c0, tol=tol)
        else:
            e_vals, e_vecs = op.solve(n=1, tol=tol)
        # Copy out of PyCI's buffer so the stored warm-start seed cannot be
        # clobbered by a later in-place solve.
        return float(e_vals[0]), np.asarray(e_vecs[0, :], dtype=float).copy()

    def _rebuild_chain(all_sds: List[Any], tol: float) -> Tuple[float, np.ndarray]:
        """Build the persistent chain from scratch (ham reused).  Bit-for-bit
        equivalent to the original from-scratch diagonalization; used to seed
        the chain on the first call and as a safe fallback if the incremental
        invariant is ever violated."""
        ham = _get_ham()
        wfn = pyci.fullci_wfn(ham.nbasis, *occs)
        keys: List[int] = []
        for sd in all_sds:
            a, b = _spinorb_to_ab(sd[0][0])
            wfn.add_det([a, b])
            keys.append(int(sd[1][0]))
        op = pyci.sparse_op(ham, wfn)
        e0, vec = _solve(op, len(all_sds), None, tol)
        state["wfn"], state["op"], state["chain_keys"] = wfn, op, keys
        state["prev_energy"], state["prev_vec"] = e0, vec
        return e0, vec

    def _cold(all_sds: List[Any], tol: float) -> Tuple[float, np.ndarray]:
        """One-off diagonalization of an arbitrary det set.  Reuses the cached
        Hamiltonian but uses a throwaway wfn/op and never mutates the chain."""
        ham = _get_ham()
        wfn = pyci.fullci_wfn(ham.nbasis, *occs)
        for sd in all_sds:
            a, b = _spinorb_to_ab(sd[0][0])
            wfn.add_det([a, b])
        op = pyci.sparse_op(ham, wfn)
        return _solve(op, len(all_sds), None, tol)

    def diagonalize(all_sds: List[Any], tol: float = 1e-8) -> Tuple[float, np.ndarray]:
        n_in = len(all_sds)
        if n_in == 0:
            raise ValueError("diagonalize() called with an empty determinant set")

        incoming_keys = [int(sd[1][0]) for sd in all_sds]
        chain_keys = state["chain_keys"]
        n_chain = len(chain_keys)

        # Incremental path iff the cached chain is a prefix of the incoming bag.
        # A shorter or reordered set (block leave-out's reduced subspaces) fails
        # this test and is sent to the cold path, leaving the chain intact.
        is_extension = (n_in >= n_chain and incoming_keys[:n_chain] == chain_keys)
        if not is_extension:
            return _cold(all_sds, tol)

        # Extension with no new dets: operator and eigenvector are unchanged.
        if n_in == n_chain and state["prev_energy"] is not None:
            return state["prev_energy"], state["prev_vec"]

        # First chain build (n_chain == 0) goes through the from-scratch path so
        # wfn/op/chain are initialised consistently.
        if n_chain == 0:
            return _rebuild_chain(all_sds, tol)

        ham = _get_ham()
        wfn = state["wfn"]

        # Add ONLY the suffix -- the determinants new since the last chain call.
        for k in range(n_chain, n_in):
            a, b = _spinorb_to_ab(all_sds[k][0][0])
            idx = wfn.add_det([a, b])
            if idx == -1:
                # PyCI reports the det as already present.  Upstream dedup plus
                # the 1:1 (decimal <-> alpha,beta) mapping make this impossible,
                # but if it ever happens chain_keys would desync from the wfn
                # length and break the scorer's bag<->coeff alignment.  Fall back
                # to a clean rebuild, which always returns len(all_sds) coeffs.
                return _rebuild_chain(all_sds, tol)
            chain_keys.append(incoming_keys[k])

        # Extend the operator in place over the enlarged wfn (no reconstruction).
        state["op"].update(ham, wfn)
        op = state["op"]
        n_now = len(chain_keys)

        # Warm start: previous eigenvector padded with zeros for the new rows.
        c0 = None
        if state["prev_vec"] is not None and n_now > 1:
            prev = np.asarray(state["prev_vec"], dtype=float)
            if prev.shape[0] <= n_now:
                c0 = np.zeros(n_now, dtype=float)
                c0[: prev.shape[0]] = prev

        e0, vec = _solve(op, n_now, c0, tol)
        state["prev_energy"], state["prev_vec"] = e0, vec
        return e0, vec

    return diagonalize