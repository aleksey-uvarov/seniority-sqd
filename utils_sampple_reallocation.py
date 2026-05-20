"""
Adaptive sampling optimizer for Q-SENSE.

Budget is governed by three knobs that must sum to 1:

    exploration  -- uniform scouting across ALL states (rescues zero-prior ones)
    adaptation   -- greedy reallocation by scorer output
    wisdom       -- = 1 - exploration - adaptation  (trust whatever prior you fed in)
"""
from __future__ import annotations

import numpy as np
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional, Set, Tuple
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
) -> Tuple[List[Any], Dict[str, int]]:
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

    for r in range(n_rounds):
        print(f"\n  -- round {r+1}/{n_rounds} ", end="")

        budget: Dict[str, int] = {u: 0 for u in all_uids}

        # (a) exploration -- uniform; same every round to keep rescuing zero-prior states
        for u, v in _distribute_uniform(all_uids, explore_per_round[r]).items():
            budget[u] += v

        # (b) wisdom -- trust the prior (but still have to turn it into integer shots)
        for u, v in _distribute_weighted(all_uids, w_norm, wisdom_per_round[r]).items():
            budget[u] += v

        # (c) adaptation -- scorer-driven (round 0: no data yet, use prior)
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
            for u, v in _distribute_uniform(all_uids, adapt_per_round[r]).items():
                budget[u] += v
        else:
            ctx = GlobalContext(
                all_discovered_sds=unique_sds,
                all_discovered_decimals=unique_decimal_repr_of_sampled_states,
                round_number=r, total_rounds=n_rounds,
                Enuc=scorer_args.Enuc,
                obt=scorer_args.obt, tbt=scorer_args.tbt,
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

            if sarr.sum() > 0:
                ada = _distribute_weighted(all_uids, sarr / sarr.sum(),
                                           adapt_per_round[r])
            else:
                print("     | all scores zero, using prior for adaptation")
                ada = _distribute_weighted(all_uids, w_norm, adapt_per_round[r])
            for u, v in ada.items():
                budget[u] += v

            rescued = [u for u in all_uids if wisdom.get(u, 0.0) == 0 and ada.get(u, 0) > 0]
            if rescued:
                print(f"| {len(rescued)} zero-prior states rescued ", end="")

        # ── sample ──
        for u in all_uids:
            total_shots_used[u] += budget[u]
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
            try:
                E0, vec_or_info = scorer_args.diagonalize_fn(unique_sds)
                diag_cache['_E0'] = E0
                diag_cache['_vec'] = vec_or_info
                print(f"     E0 = {E0:.8f} Ha")
            except Exception as e:
                print(f"     diag hiccup: {e}")

    print(f"\n{'='*60}")
    print(f"  DONE -- {len(unique_sds)} unique determinants collected")
    print(f"{'='*60}\n")
    return unique_sds, total_shots_used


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
            h_coupling = 0.0
            for bag_idx, bag_det in enumerate(bag_sds):
                gs_coeff_d = gs_coeffs[bag_idx]
                if abs(gs_coeff_d) < 1e-12:
                    continue
                h_matrix_elem = Helm_between_SDs(
                    args.Enuc, args.obt, args.tbt,
                    candidate_occ_vec, bag_det[0][0], lrdm=False)
                h_coupling += gs_coeff_d * h_matrix_elem

            if abs(h_coupling) < 1e-15:
                continue

            en_correction = (h_coupling ** 2) / en_denominator
            total_en_gain += en_correction * sampling_prob

        return total_en_gain

    return scorer


# ── scorer C: Oracle-Free EN-Bandit (UCB-tempered, sliding-window) ───────────
#
# Drop-in scorer for the existing adaptive_sample(...) loop in adaptive_sampling.py.
# Same signature as make_diagonal_scorer / make_en_scorer:
#
#     scorer = make_en_bandit_scorer(args, window=W, beta=BETA)
#     adaptive_sample(..., scorer=scorer, ...)
#
# Differs from make_en_scorer in three ways:
#
#  (1) Oracle-free.  Uses only the NEW SDs revealed in the previous round
#      from each state (a Monte-Carlo sample of the EN integrand), instead
#      of walking the full {p_alpha,i} distribution.  This matches what a
#      real quantum device delivers.
#
#  (2) Empirical mean over an n-shot window.  q_d := sigma_d^2 / (h_dd - E_0)
#      is summed over d in N_alpha^{(r-1)} (newly-revealed SDs) and divided
#      by n_alpha^{(r-1)} (shots spent on alpha last round).
#
#  (3) UCB1-tempered allocation.  UCB_alpha = Gbar_alpha^(W) + beta * sqrt(ln T / n_alpha^(W))
#      with a sliding window of length W.  The "exploration" stream of the
#      existing budget split is preserved — UCB only redistributes the
#      "adaptation" pool.
#
# Bookkeeping notes
# -----------------
# The existing StateSnapshot carries `seen_indices` (cumulative) and `samples_drawn`
# (cumulative).  To compute newly-revealed SDs and per-round shot counts we need
# their per-round deltas.  We track these inside the scorer's closure rather than
# extending the dataclasses, so this is a purely additive change.
from collections import deque
from typing import Any, Deque, Dict, List, Optional, Set, Tuple

import numpy as np

# Reuse the same import the rest of the module uses.
from utilcsf import Helm_between_SDs


def make_en_bandit_scorer(
    args,                          # ReoptScorerArgs
    *,
    window: int = 3,
    beta: float = 1.0,
    h_coupling_floor: float = 1e-15,
    en_denom_floor: float = 1e-12,
):
    """
    Oracle-Free EN-Bandit scorer (Algorithm: EN-bandit).

    Parameters
    ----------
    args : ReoptScorerArgs
        Same args object the other scorers consume. Must have args.diagonalize_fn
        wired up — the bandit needs E_0 and the bag coefficients at the start
        of every round r >= 1.
    window : int, default 3
        Sliding-window length W (in rounds) for averaging G_hat^(r').
    beta : float, default 1.0
        UCB exploration coefficient.
    h_coupling_floor : float
        Drop bag SDs whose coefficient is below this magnitude before summing
        sigma_d.  Keeps the inner loop O(support of |psi_0>) instead of O(|bag|).
    en_denom_floor : float
        If h_dd - E_0 <= en_denom_floor, skip the candidate.  Same guard as
        make_en_scorer.

    Returns
    -------
    scorer : Callable[[StateSnapshot, GlobalContext], float]
        Returns UCB_alpha^(r) for state alpha in round r.  This is what the
        adaptive_sample loop normalises and turns into shot counts.
    """

    if args.diagonalize_fn is None:
        raise ValueError(
            "EN-bandit scorer requires args.diagonalize_fn to be set "
            "(needs E_0 and the bag coefficients at each round)"
        )
    if window < 1:
        raise ValueError(f"window must be >= 1 (got {window})")

    # ── persistent state (lives across all scorer calls / rounds) ────────────

    # Per-determinant diagonal H element cache.  Shared with no one else; the
    # other scorers have their own caches.  Determinant decimal -> <d|H|d>.
    _hdiag_cache: Dict[int, float] = {}

    # Per-state history: for each uid, two deques of length <= window holding
    # (G_hat^(r'), n_alpha^(r')) for the last W rounds.  Deques auto-evict
    # the oldest entry when full.
    _score_history: Dict[str, Deque[float]] = {}
    _shots_history: Dict[str, Deque[int]]  = {}

    # Snapshot of the cumulative state at the END of the previous round, so
    # we can diff against the current snapshot.  Keyed by uid.
    # `_prev_seen` and `_prev_samples` hold the state as of the LAST time we
    # processed this uid (i.e. one round ago, since we process every uid every
    # round).
    _prev_seen:    Dict[str, Set[int]] = {}
    _prev_samples: Dict[str, int]      = {}

    # Cumulative total shots T_r across all states through round r-1.  This is
    # the "t" in UCB's ln(t).  We compute it from snap.samples_drawn values
    # rather than maintaining a running counter, because the scorer is called
    # once per state per round and we want T_{r-1} to have the SAME value for
    # every state scored within round r (any other choice biases the UCB
    # bonus by call order, which is a silent correctness bug).
    #
    # Strategy: cache T_{r-1} once per round.  The first scorer call in round r
    # populates it by summing snap.samples_drawn across all uids it has seen
    # historically (the adaptive_sample loop has already pre-populated
    # `_prev_samples` for every uid by the end of round 0's scorer pass... no,
    # round 0 has no scorer pass — adaptation falls back to uniform).
    # Cleaner approach: just sum cumulative samples_drawn over all uids the
    # CURRENT round's scorer pass has visited so far, plus the values stashed
    # in _prev_samples for uids not yet visited this round.
    _round_T: Dict[int, int] = {}        # round_number -> T_{r-1}
    _round_visited: Dict[int, Set[str]] = {}  # round_number -> uids seen this round

    # ── helpers ──────────────────────────────────────────────────────────────

    def _cached_hdiag(occ_vec: np.ndarray, det_decimal: int) -> float:
        if det_decimal not in _hdiag_cache:
            _hdiag_cache[det_decimal] = Helm_between_SDs(
                args.Enuc, args.obt, args.tbt,
                occ_vec, occ_vec, lrdm=False,
            )
        return _hdiag_cache[det_decimal]

    def _sigma_d(candidate_occ: np.ndarray,
                 bag_sds: List[Any],
                 gs_coeffs: np.ndarray) -> float:
        """
        sigma_d = <d|H|psi_0> = sum_{d' in bag} c_{d'} <d|H|d'>.

        Walks the bag; skips bag SDs whose coefficient is below
        h_coupling_floor.  Hamiltonian sparsity (d' within 2 excitations of d)
        would speed this up further, but Helm_between_SDs already returns 0
        for distant SDs so we just pay the function-call overhead in those
        cases.
        """
        s = 0.0
        for bag_idx, bag_det in enumerate(bag_sds):
            c = gs_coeffs[bag_idx]
            if abs(c) < h_coupling_floor:
                continue
            h_off = Helm_between_SDs(
                args.Enuc, args.obt, args.tbt,
                candidate_occ, bag_det[0][0], lrdm=False,
            )
            s += c * h_off
        return s

    # ── scorer ───────────────────────────────────────────────────────────────

    def scorer(snap, ctx) -> float:
        """
        Return UCB_alpha^(r) for state alpha in the current (upcoming) round.

        Round r = ctx.round_number.  At the moment this scorer is invoked,
        the bag (ctx.all_discovered_sds) and the diagonalization
        (ctx.ground_state_energy, ctx.ground_state_vector) reflect the state
        at the end of round r-1.
        """

        if ctx.ground_state_energy is None or ctx.ground_state_vector is None:
            # Same guard as the existing EN scorer.  The adaptive_sample loop
            # already falls back to the prior when the round-0 diagonalization
            # hasn't run yet, so this scorer should never be called in that
            # case — but be defensive.
            raise ValueError(
                "EN-bandit scorer requires ground state energy and vector "
                "in ctx (set args.diagonalize_fn)"
            )

        E0: float = ctx.ground_state_energy
        gs_coeffs: np.ndarray = ctx.ground_state_vector

        # Snapshot the bag once.  See the comment in make_en_scorer for why
        # this matters.
        bag_sds: List[Any] = list(ctx.all_discovered_sds)
        assert len(bag_sds) == len(gs_coeffs), (
            f"bag length ({len(bag_sds)}) != gs_coeffs length ({len(gs_coeffs)})"
        )

        uid = snap.uid
        r   = ctx.round_number  # round about to start

        # ── (1) compute the per-round delta for this state ──
        prev_seen    = _prev_seen.get(uid, set())
        prev_samples = _prev_samples.get(uid, 0)
        curr_seen    = snap.seen_indices
        curr_samples = snap.samples_drawn

        new_dets       = curr_seen - prev_seen        # N_alpha^{(r-1)}
        shots_this_rnd = curr_samples - prev_samples  # n_alpha^{(r-1)}

        # ── (2) compute G_hat^{(r-1)} from the new dets ──
        # If the state got zero shots last round, there's nothing new to score;
        # we record 0 in the window (correct: no evidence) and let the UCB
        # bonus drive its allocation.
        if shots_this_rnd > 0 and new_dets:
            # Pull occupation vectors for the new dets out of the snap.
            det_decimal_to_idx = {
                int(d): i for i, d in enumerate(snap.det_decimals)
            }

            g_hat_sum = 0.0
            for d_dec in new_dets:
                d_dec_int = int(d_dec)
                if d_dec_int not in det_decimal_to_idx:
                    # New det came from elsewhere — can't score it from this
                    # state's perspective.  Shouldn't happen given how
                    # seen_indices is maintained per-state, but defensive.
                    continue

                idx = det_decimal_to_idx[d_dec_int]
                occ = snap.det_arrays[idx]

                h_dd = _cached_hdiag(occ, d_dec_int)
                en_denom = h_dd - E0
                if en_denom < en_denom_floor:
                    continue  # same skip rule as make_en_scorer

                sigma = _sigma_d(occ, bag_sds, gs_coeffs)
                if abs(sigma) < h_coupling_floor:
                    continue

                q_d = (sigma * sigma) / en_denom
                g_hat_sum += q_d

            g_hat = g_hat_sum / shots_this_rnd  # MC average over shots
        else:
            g_hat = 0.0

        # ── (3) push into sliding window ──
        if uid not in _score_history:
            _score_history[uid] = deque(maxlen=window)
            _shots_history[uid] = deque(maxlen=window)
        _score_history[uid].append(g_hat)
        _shots_history[uid].append(shots_this_rnd)

        # ── (4) sliding-window averages ──
        window_scores = _score_history[uid]
        window_shots  = _shots_history[uid]

        if len(window_scores) == 0:
            gbar = 0.0
            n_W  = 0
        else:
            gbar = float(np.mean(window_scores))
            n_W  = int(sum(window_shots))

        # ── (5) compute T_{r-1} for this round, cached so every state scored
        # within round r sees the SAME value (otherwise UCB depends on call
        # order, which is a silent bug). ──
        #
        # T_{r-1} = sum over all states of cumulative shots through round r-1.
        # The snap gives us cumulative shots for THIS state (snap.samples_drawn).
        # For other states, we look at their entry in _prev_samples — which
        # was updated to their cumulative-through-(r-1) count when they were
        # last scored.
        #
        # On the very first scorer call of round r:
        #   - This state's contribution: curr_samples (= cum through r-1)
        #   - Other states' contributions: _prev_samples[other_uid]
        #     (= their cum through r-1, since we just left round r-1 and
        #     haven't yet sampled in round r)
        # We compute and cache this once per round.
        if r not in _round_T:
            # Sum over everyone we've seen historically.  This state's value
            # is curr_samples; others come from _prev_samples.  Note that
            # _prev_samples[uid] hasn't been updated yet for this call, so
            # if we summed _prev_samples directly we'd be missing this
            # state's round-(r-1) shots.
            T_val = curr_samples
            for other_uid, other_samples in _prev_samples.items():
                if other_uid == uid:
                    continue
                T_val += other_samples
            _round_T[r] = T_val
            _round_visited[r] = {uid}
        else:
            _round_visited[r].add(uid)

        T_minus_1 = _round_T[r]

        # ── (6) update per-state cumulative trackers ──
        _prev_seen[uid]    = set(curr_seen)
        _prev_samples[uid] = curr_samples

        # ── (7) UCB1 bonus ──
        # n_W_safe: floor at 1 to avoid div-by-zero.  A state with 0 shots in
        # the window thus gets the largest possible bonus (sqrt(ln T)), which
        # correctly says "we have no information, prioritise sampling this".
        # T_safe: floor at 2 so that ln(T) > 0 (otherwise the bonus collapses
        # to 0 on the very first scored round).
        n_W_safe = max(n_W, 1)
        T_safe   = max(T_minus_1, 2)
        ucb_bonus = beta * np.sqrt(np.log(T_safe) / n_W_safe)

        ucb = gbar + ucb_bonus

        # Outer loop asserts scores >= 0.  Gbar >= 0 (sum of squares / positive
        # denominator / positive shot count) and ucb_bonus >= 0, so ucb >= 0
        # by construction; the max() is belt-and-braces.
        return float(max(ucb, 0.0))

    return scorer


# ── pyci diagonalizer ────────────────────────────────────────────────────────

def make_pyci_diagonalizer(fcidump_path: str, nelec: int):
    """Returns (all_sds) -> (E0, eigenvector) for ReoptScorerArgs.diagonalize_fn."""
    import pyci

    def diagonalize(all_sds: List[Any]) -> Tuple[float, np.ndarray]:
        ham = pyci.hamiltonian(fcidump_path)
        occs = (nelec // 2, nelec - nelec // 2)
        wfn = pyci.fullci_wfn(ham.nbasis, *occs)
        for sd in all_sds:
            a, b = _spinorb_to_ab(sd[0][0])
            wfn.add_det([a, b])

        # 1-SD case: the Hamiltonian is a 1×1 matrix — no iterative solver needed.
        # The ground state is trivially the single determinant with energy <d|H|d>.
        if len(all_sds) == 1:
            op = pyci.sparse_op(ham, wfn)
            # op.to_csr() gives the 1×1 matrix; grab its single element directly.
            e0 = float(op.to_csr()[0, 0])
            return e0, np.array([1.0])

        op = pyci.sparse_op(ham, wfn)
        # tol=1e-8: ~10 000× tighter than the 0.001 Ha target resolution,
        # yet loose enough for ARPACK to converge on small/ill-conditioned spaces.
        e_vals, e_vecs = op.solve(n=1, tol=1e-8)  # compute only the ground state
        return float(e_vals[0]), e_vecs[0, :]

    return diagonalize


