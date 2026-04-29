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
from concurrent.futures import j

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
            if '_product_info' in diag_cache:
                ctx.extra['product_space_info'] = diag_cache['_product_info']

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
                if isinstance(vec_or_info, ProductSpaceInfo):
                    diag_cache['_product_info'] = vec_or_info
                    diag_cache['_vec'] = None  # not a flat eigenvector
                    n_a = len(vec_or_info.ci_strs_a)
                    n_b = len(vec_or_info.ci_strs_b)
                    print(f"     E0 = {E0:.8f} Ha  "
                          f"(product space {n_a}α × {n_b}β = {n_a * n_b} dets)")
                else:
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


# ── scorer C: product-space EN (the correct objective for split_spins=True) ──

def _ab_bitstring_to_occ(a_str: int, b_str: int, norb: int) -> np.ndarray:
    """Convert (α_int, β_int) bitstrings back to interleaved spin-orbital vector."""
    sd = np.empty(2 * norb, dtype=int)
    for i in range(norb):
        sd[2 * i]     = (a_str >> i) & 1
        sd[2 * i + 1] = (b_str >> i) & 1
    return sd

@dataclass
class ProductSpaceInfo:
    """Carries product-space CI results for the product-space scorer."""
    e0: float
    ci_vec: np.ndarray        # shape (n_alpha, n_beta) — PySCF CI coefficient matrix
    ci_strs_a: List[int]      # sorted α-strings (bitstring ints)
    ci_strs_b: List[int]      # sorted β-strings (bitstring ints)
    h1: np.ndarray            # spatial one-body integrals
    eri: np.ndarray            # spatial two-body integrals (full 4-index)
    norb: int
    ecore: float

def make_product_space_en_scorer(args: ReoptScorerArgs) -> ScorerFn:
    """
    EN scorer that operates in the α×β product space — the same space
    used by the final ``split_spins=True`` solve.

    Key difference from raw-SD-space scorers (diagonal, en)
    --------------------------------------------------------
    Those scorers diagonalise in the *raw SD space* (dim = number of unique
    SDs, typically ~400–1200).  The final energy, however, comes from the
    *product space* (dim = |α-strings| × |β-strings|, typically ~15 000–25 000).
    Scoring in the wrong space means the scorer's ground state estimate (E₀,
    ψ₀) is systematically different from the one that determines the reported
    energy, leading to misaligned optimisation.

    This scorer uses ``make_product_space_diagonalizer`` which solves in the
    full α×β space via PySCF's ``selected_ci.kernel_fixed_space`` — the
    identical routine used by the final solve.  It then computes, for each
    candidate SD, the EN correction from the *new* product-space determinants
    that would be created if that SD's α/β strings were added:

    Algorithm
    ---------
    For a candidate SD d_i with strings (α_new, β_new):

    1. Check which strings are genuinely new:
       - novel_α = α_new ∉ {existing α-strings}
       - novel_β = β_new ∉ {existing β-strings}

    2. If neither string is new, the SD adds nothing to the product space
       → score contribution = 0.

    3. Otherwise, enumerate the new product-space determinants that would
       be created:
       - If novel_α: new dets = {α_new ⊗ β_j  for β_j in existing β-strings}
       - If novel_β: new dets = {α_i ⊗ β_new  for α_i in existing α-strings}
       - If both novel: also α_new ⊗ β_new (already covered by either loop)

    4. For each new product-space det |α_i⊗β_j⟩, compute the EN correction:

           en_ij = |⟨α_i⊗β_j | H | ψ₀⟩|² / (⟨α_i⊗β_j | H | α_i⊗β_j⟩ − E₀)

       where ψ₀ is the current ground state *in the product space*, and the
       coupling ⟨α_i⊗β_j | H | ψ₀⟩ is computed by contracting H matrix elements
       against the CI coefficient matrix.

    5. The total score for the candidate SD = Σ en_ij × sampling_prob.

    This directly optimises for "which CSF partition, if sampled from next,
    would give the greatest energy improvement in the product space?"

    Notes
    -----
    - The EN computation for each new product-space det involves summing over
      existing product-space dets.  For large product spaces this can be
      expensive, so we use PySCF's ``contract_2e`` for the ⟨d|H|ψ₀⟩ step.
    - Falls back gracefully if the product-space info is not yet available
      (round 0).
    """

    import pyscf.fci
    import pyscf.fci.direct_spin1
    import pyscf.fci.cistring

    # Persistent cache for diagonal H elements in the product space
    _hdiag_cache: Dict[Tuple[int, int], float] = {}

    # Cache σ = H·ψ₀ keyed by (n_alpha, n_beta, id(ci_vec)) to avoid
    # recomputing within a single scoring round (scorer is called once per
    # state but psi doesn't change within a round).
    _sigma_cache: Dict[Tuple, np.ndarray] = {}

    # Cross-state coupling caches: keyed by (n_a, n_b, novel_string) so they
    # are automatically invalidated when the product space changes between rounds.
    # These are hoisted here (not local to scorer()) so that couplings computed
    # for state 1 are reused for states 2..127 within the same round.
    _novel_a_sigma_cache: Dict[Tuple[int, int, int], np.ndarray] = {}  # (n_a,n_b,a_new) -> couplings over strs_b
    _novel_b_sigma_cache: Dict[Tuple[int, int, int], np.ndarray] = {}  # (n_a,n_b,b_new) -> couplings over strs_a

    def _get_sigma(psi: "ProductSpaceInfo") -> np.ndarray:
        """Return H·ψ₀ in the current product space, with caching."""
        key = (len(psi.ci_strs_a), len(psi.ci_strs_b), id(psi.ci_vec))
        if key not in _sigma_cache:
            # Limit cache size to the 2 most recent product spaces so we
            # don't leak memory across rounds.
            if len(_sigma_cache) >= 2:
                _sigma_cache.clear()
            nelec_a = bin(psi.ci_strs_a[0]).count('1')
            nelec_b = bin(psi.ci_strs_b[0]).count('1')
            link_index_a = pyscf.fci.cistring.gen_linkstr_index(psi.ci_strs_a, psi.norb)
            link_index_b = pyscf.fci.cistring.gen_linkstr_index(psi.ci_strs_b, psi.norb)
            sigma = pyscf.fci.direct_spin1.contract_2e(
                pyscf.ao2mo.restore(4, psi.eri, psi.norb),
                psi.ci_vec,
                psi.norb,
                (nelec_a, nelec_b),
                (link_index_a, link_index_b),
            )
            # Also add the 1e contribution
            sigma = sigma + pyscf.fci.direct_spin1.contract_1e(
                psi.h1, psi.ci_vec, psi.norb, (nelec_a, nelec_b),
                (link_index_a, link_index_b),
            )
            sigma = sigma + psi.ecore * psi.ci_vec
            _sigma_cache[key] = sigma
        return _sigma_cache[key]

    def _coupling_novel_a(psi: "ProductSpaceInfo", a_new: int,
                          sigma: np.ndarray) -> Dict[int, float]:
        """
        Compute ⟨a_new ⊗ β_j | H | ψ₀⟩ for all existing β_j by placing
        a_new as a single-det wavefunction in α-space and using contract_2e.

            Returns array of shape (n_b,).
        """
        strs_a_ext = sorted(psi.ci_strs_a + [a_new])
        a_new_idx = strs_a_ext.index(a_new)
        n_a_ext = len(strs_a_ext)
        n_b = len(psi.ci_strs_b)
        nelec_a = bin(a_new).count('1')
        nelec_b = bin(psi.ci_strs_b[0]).count('1')

        # Build the CI vector: one-hot at a_new_idx, zero elsewhere
        ci_probe = np.zeros((n_a_ext, n_b))
        ci_probe[a_new_idx, :] = 1.0  # sum over β will be handled by contraction

        link_index_a = pyscf.fci.cistring.gen_linkstr_index(strs_a_ext, psi.norb)
        link_index_b = pyscf.fci.cistring.gen_linkstr_index(psi.ci_strs_b, psi.norb)

        # We need H applied to the existing ψ₀ extended into the larger α-space,
        # then read off the row for a_new_idx.  Equivalently:
        # ⟨a_new ⊗ β_j | H | ψ₀⟩ = row a_new of (H · ψ₀_extended)[a_new_idx, j]
        #
        # Build ψ₀ in the extended α-space (same CI coefficients, padded with zeros)
        strs_a_old = psi.ci_strs_a
        ci_ext = np.zeros((n_a_ext, n_b))
        for old_ia, a_str in enumerate(strs_a_old):
            new_ia = strs_a_ext.index(a_str)
            ci_ext[new_ia, :] = psi.ci_vec[old_ia, :]

        sigma_ext = pyscf.fci.direct_spin1.contract_2e(
            pyscf.ao2mo.restore(4, psi.eri, psi.norb),
            ci_ext, psi.norb, (nelec_a, nelec_b),
            (link_index_a, link_index_b),
        )
        sigma_ext = sigma_ext + pyscf.fci.direct_spin1.contract_1e(
            psi.h1, ci_ext, psi.norb, (nelec_a, nelec_b),
            (link_index_a, link_index_b),
        )
        sigma_ext = sigma_ext + psi.ecore * ci_ext
        # Row a_new_idx of sigma_ext gives ⟨a_new ⊗ β_j | H | ψ₀⟩ for each j
        return sigma_ext[a_new_idx, :]  # shape (n_b,)

    def _coupling_novel_b(psi: "ProductSpaceInfo", b_new: int,
                          sigma: np.ndarray) -> np.ndarray:
        """
        Compute ⟨α_i ⊗ b_new | H | ψ₀⟩ for all existing α_i.
        Returns array of shape (n_a,).
        """
        strs_b_ext = sorted(psi.ci_strs_b + [b_new])
        b_new_idx = strs_b_ext.index(b_new)
        n_a = len(psi.ci_strs_a)
        n_b_ext = len(strs_b_ext)
        nelec_a = bin(psi.ci_strs_a[0]).count('1')
        nelec_b = bin(b_new).count('1')

        # Extend ci_vec into the larger β-space
        ci_ext = np.zeros((n_a, n_b_ext))
        for old_ib, b_str in enumerate(psi.ci_strs_b):
            new_ib = strs_b_ext.index(b_str)
            ci_ext[:, new_ib] = psi.ci_vec[:, old_ib]

        link_index_a = pyscf.fci.cistring.gen_linkstr_index(psi.ci_strs_a, psi.norb)
        link_index_b = pyscf.fci.cistring.gen_linkstr_index(strs_b_ext, psi.norb)

        sigma_ext = pyscf.fci.direct_spin1.contract_2e(
            pyscf.ao2mo.restore(4, psi.eri, psi.norb),
            ci_ext, psi.norb, (nelec_a, nelec_b),
            (link_index_a, link_index_b),
        )
        sigma_ext = sigma_ext + pyscf.fci.direct_spin1.contract_1e(
            psi.h1, ci_ext, psi.norb, (nelec_a, nelec_b),
            (link_index_a, link_index_b),
        )
        sigma_ext = sigma_ext + psi.ecore * ci_ext
        return sigma_ext[:, b_new_idx]  # shape (n_a,)

    def scorer(snap: StateSnapshot, ctx: GlobalContext) -> float:
        psi = ctx.extra.get('product_space_info')
        if psi is None:
            # Product-space info not ready yet (round 0) — fall back to
            # a simple coverage heuristic: reward novel spin strings.
            total = 0.0
            known_a: set = set()
            known_b: set = set()
            for sd_entry in ctx.all_discovered_sds:
                a, b = _spinorb_to_ab(sd_entry[0][0])
                known_a.add(a)
                known_b.add(b)
            for det_idx, det_decimal in enumerate(snap.det_decimals):
                if det_decimal in snap.seen_indices:
                    continue
                p = float(snap.probabilities[det_idx])
                if p < args.p_min:
                    continue
                a, b = _spinorb_to_ab(snap.det_arrays[det_idx])
                n_novel = (a not in known_a) + (b not in known_b)
                if n_novel > 0:
                    total += n_novel * p
            return total

        # ── Unpack product-space CI data ──
        E0 = psi.e0
        ci_vec = psi.ci_vec          # shape (n_alpha, n_beta)
        strs_a = psi.ci_strs_a      # sorted list of α-bitstrings
        strs_b = psi.ci_strs_b      # sorted list of β-bitstrings
        norb = psi.norb

        known_alpha = set(strs_a)
        known_beta = set(strs_b)

        # Precompute σ = H·ψ₀ once per round (cached by (n_a, n_b, id(ci_vec))).
        # σ[i_a, i_b] = ⟨α_i⊗β_j | H | ψ₀⟩ for (i_a, i_b) IN the current basis.
        sigma = _get_sigma(psi)  # shape (n_a, n_b) — used for existing-string couplings

        # Novel-string coupling caches: keyed by (n_a, n_b, string) so they are
        # shared across all 127 states in a round and auto-invalidated between rounds.
        n_a_key = len(strs_a)
        n_b_key = len(strs_b)

        # ── Score each unseen candidate SD ──
        total_score = 0.0
        for det_idx, candidate_decimal in enumerate(snap.det_decimals):
            if candidate_decimal in snap.seen_indices:
                continue
            sampling_prob = float(snap.probabilities[det_idx])
            if sampling_prob < args.p_min:
                continue

            candidate_occ = snap.det_arrays[det_idx]
            a_new, b_new = _spinorb_to_ab(candidate_occ)

            novel_a = a_new not in known_alpha
            novel_b = b_new not in known_beta

            if not novel_a and not novel_b:
                continue  # adds nothing to the product space

            det_en_sum = 0.0

            if novel_a:
                # New dets: a_new ⊗ β_j for each existing β_j
                cache_key_a = (n_a_key, n_b_key, a_new)
                if cache_key_a not in _novel_a_sigma_cache:
                    _novel_a_sigma_cache[cache_key_a] = _coupling_novel_a(psi, a_new, sigma)
                couplings_a = _novel_a_sigma_cache[cache_key_a]  # shape (n_b,)
                occ_a_new = np.array([(a_new >> i) & 1 for i in range(norb)])

                for ib, b_existing in enumerate(strs_b):
                    h_coupling = couplings_a[ib]
                    if abs(h_coupling) < 1e-15:
                        continue
                    if (a_new, b_existing) not in _hdiag_cache:
                        occ_b = np.array([(b_existing >> i) & 1 for i in range(norb)])
                        occ_d = np.empty(2 * norb, dtype=int)
                        occ_d[0::2] = occ_a_new
                        occ_d[1::2] = occ_b
                        _hdiag_cache[(a_new, b_existing)] = Helm_between_SDs(
                            args.Enuc, args.obt, args.tbt, occ_d, occ_d, lrdm=False)
                    en_denom = _hdiag_cache[(a_new, b_existing)] - E0
                    if en_denom < 1e-12:
                        continue
                    det_en_sum += (h_coupling ** 2) / en_denom

            if novel_b:
                # New dets: α_i ⊗ b_new for each existing α_i
                cache_key_b = (n_a_key, n_b_key, b_new)
                if cache_key_b not in _novel_b_sigma_cache:
                    _novel_b_sigma_cache[cache_key_b] = _coupling_novel_b(psi, b_new, sigma)
                couplings_b = _novel_b_sigma_cache[cache_key_b]  # shape (n_a,)
                occ_b_new = np.array([(b_new >> i) & 1 for i in range(norb)])

                for ia, a_existing in enumerate(strs_a):
                    if novel_a and a_existing == a_new:
                        continue  # already counted above
                    h_coupling = couplings_b[ia]
                    if abs(h_coupling) < 1e-15:
                        continue
                    if (a_existing, b_new) not in _hdiag_cache:
                        occ_a = np.array([(a_existing >> i) & 1 for i in range(norb)])
                        occ_d = np.empty(2 * norb, dtype=int)
                        occ_d[0::2] = occ_a
                        occ_d[1::2] = occ_b_new
                        _hdiag_cache[(a_existing, b_new)] = Helm_between_SDs(
                            args.Enuc, args.obt, args.tbt, occ_d, occ_d, lrdm=False)
                    en_denom = _hdiag_cache[(a_existing, b_new)] - E0
                    if en_denom < 1e-12:
                        continue
                    det_en_sum += (h_coupling ** 2) / en_denom

            if novel_a and novel_b:
                # The (a_new, b_new) pair: coupling from the novel_a loop already
                # used strs_b (existing), which doesn't contain b_new, so it was
                # missed.  Compute it explicitly.
                # ⟨a_new ⊗ b_new | H | ψ₀⟩ ≈ 0 since neither string is in the basis;
                # the exact value requires the fully extended product space.  Given the
                # small contribution of a single det vs O(n_b) or O(n_a) new dets, we
                # skip it (a (a_new, b_new) det will be picked up once either string
                # becomes part of the basis in the next round).
                pass

            total_score += det_en_sum * sampling_prob

        return total_score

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


# ── product-space diagonalizer (for split_spins=True) ────────────────────────

def make_product_space_diagonalizer(fcidump_path: str, nelec: int):
    """
    Returns (all_sds) -> (E0, ProductSpaceInfo) that diagonalises in the
    α×β product space — the *same* space the final split_spins solve uses.

    Unlike make_pyci_diagonalizer (which treats each raw SD as a single basis
    vector), this extracts all unique α- and β-strings from the collected SDs,
    forms every |α_i⟩⊗|β_j⟩ pair, and solves in that (much larger) space.

    The returned ProductSpaceInfo carries the product-space CI vector, the
    sorted string lists, and the Hamiltonian ingredients — everything the
    product-space scorer needs to compute EN corrections for candidate SDs.
    """
    import pyscf
    import pyscf.fci.selected_ci
    import pyscf.ao2mo

    fcidump_data = pyscf.tools.fcidump.read(fcidump_path)
    h1 = fcidump_data["H1"]
    norb = h1.shape[0]
    ecore = fcidump_data["ECORE"]
    eri = pyscf.ao2mo.restore(1, fcidump_data["H2"], norb)

    def diagonalize(all_sds: List[Any]) -> Tuple[float, "ProductSpaceInfo"]:
        # 1. Extract unique α- and β-strings
        alpha_set: set = set()
        beta_set: set = set()
        for sd in all_sds:
            a, b = _spinorb_to_ab(sd[0][0])
            alpha_set.add(a)
            beta_set.add(b)

        ci_strs_a = sorted(alpha_set)
        ci_strs_b = sorted(beta_set)
        dim = len(ci_strs_a) * len(ci_strs_b)

        # 2. Solve in the product space
        myci = pyscf.fci.selected_ci.SelectedCI()
        result = pyscf.fci.selected_ci.kernel_fixed_space(
            myci, h1, eri, norb, nelec,
            (ci_strs_a, ci_strs_b), ecore=ecore)
        e0 = float(result[0])
        ci_vec = result[1]  # shape (n_alpha, n_beta)

        info = ProductSpaceInfo(
            e0=e0,
            ci_vec=ci_vec,
            ci_strs_a=ci_strs_a,
            ci_strs_b=ci_strs_b,
            h1=h1,
            eri=eri,
            norb=norb,
            ecore=ecore,
        )
        return e0, info

    return diagonalize



def make_string_novelty_scorer(args: ReoptScorerArgs) -> ScorerFn:
    """
    Score each CSF by the expected number of new product-space
    determinants a single shot from it would create.
 
    Returns a ScorerFn compatible with the adaptive_sample loop.
    """
 
    def scorer(snap: StateSnapshot, ctx: GlobalContext) -> float:
 
        # ── Build the current known-string sets from the bag ─────────
        known_alpha: Set[int] = set()
        known_beta:  Set[int] = set()
        for sd_entry in ctx.all_discovered_sds:
            a, b = _spinorb_to_ab(sd_entry[0][0])
            known_alpha.add(a)
            known_beta.add(b)
 
        n_alpha = len(known_alpha)  # |A|
        n_beta  = len(known_beta)   # |B|
 
        # ── Accumulate expected dimension gain ───────────────────────
        #
        #   For each unseen SD d_i with sampling probability p_i:
        #     - If α_i is novel:  adding it creates |B| new dets
        #       (one for each existing β)
        #     - If β_i is novel:  adding it creates |A| new dets
        #       (one for each existing α)
        #     - If both novel:    creates |A| + |B| + 1 new dets
        #       (we approximate as |A| + |B| — the +1 is negligible)
        #
        #   G_α = Σ_i  p_i × [ |B| · 𝟙(α_i ∉ A)  +  |A| · 𝟙(β_i ∉ B) ]
        #
        #   When the bag is empty (round 0, no SDs yet), both sets are
        #   empty and the weights are 0.  Fall back to counting novel
        #   strings unweighted (equivalent to |A|=|B|=1).
 
        if n_alpha == 0 and n_beta == 0:
            # Very first round: no bag yet.  Every SD is "novel".
            # Weight symmetrically: 1 for each novel string.
            w_alpha = 1.0
            w_beta  = 1.0
        else:
            w_alpha = float(n_beta)   # value of a novel α-string
            w_beta  = float(n_alpha)  # value of a novel β-string
 
        score = 0.0
        for det_idx, det_decimal in enumerate(snap.det_decimals):
            if det_decimal in snap.seen_indices:
                continue
            p = float(snap.probabilities[det_idx])
            if p < args.p_min:
                continue
 
            a, b = _spinorb_to_ab(snap.det_arrays[det_idx])
 
            gain = 0.0
            if a not in known_alpha:
                gain += w_alpha
            if b not in known_beta:
                gain += w_beta
 
            if gain > 0.0:
                score += p * gain
 
        return score
 
    return scorer
