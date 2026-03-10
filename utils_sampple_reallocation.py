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
        return []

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
        info[uid] = dict(
            state=state, probs=probs,
            det_arrays=state[0],
            det_decimals=[int(d) for d in state[1]],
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
    unique_decs: Set[int] = set()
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
                      "falling back to prior for adaptation")
            for u, v in _distribute_weighted(all_uids, w_norm, adapt_per_round[r]).items():
                budget[u] += v
        else:
            ctx = GlobalContext(
                all_discovered_sds=unique_sds,
                all_discovered_decimals=unique_decs,
                round_number=r, total_rounds=n_rounds,
                Enuc=scorer_args.Enuc,
                obt=scorer_args.obt, tbt=scorer_args.tbt,
            )
            if '_E0' in diag_cache:
                ctx.ground_state_energy = diag_cache['_E0']
                ctx.ground_state_vector = diag_cache['_vec']

            scores = {}
            for idx, uid in enumerate(all_uids):
                si = info[uid] # unpack the info dict for this state to construct the snapshot
                snap = StateSnapshot(
                    uid=uid, state=si["state"],
                    seen_indices=si["seen"],
                    unseen_probs={
                        dec: float(si["probs"][j])
                        for j, dec in enumerate(si["det_decimals"])
                        if dec not in si["seen"]
                        and si["probs"][j] > scorer_args.p_min
                    },
                    samples_drawn=si["k"], # k is how many times we've sampled from this state so far
                    prior_weight=float(w_norm[idx]),
                    probabilities=si["probs"],
                    det_arrays=si["det_arrays"],
                    det_decimals=si["det_decimals"],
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
            n = budget[uid]
            if n <= 0:
                continue
            si = info[uid]
            indices = rng.choice(len(si["probs"]), size=n, p=si["probs"])
            si["k"] += n # update how many times we've sampled from this state
            for idx in indices:
                dec = si["det_decimals"][idx]
                si["seen"].add(dec)
                if dec not in unique_decs:
                    unique_decs.add(dec)
                    unique_sds.append(
                        [[si["det_arrays"][idx]], [dec], np.array([1.0])])
                    new_this_round += 1

        print(f"     +{new_this_round} new determinants"
              f" ({len(unique_sds)} total)")

        # ── intermediate diag (if scorer needs it) ──
        if scorer_args.diagonalize_fn is not None and len(unique_sds) > 0:
            try:
                E0, vec = scorer_args.diagonalize_fn(unique_sds)
                diag_cache['_E0'] = E0
                diag_cache['_vec'] = vec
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
    `highest_diag_energy_seen` is the diagonal energy of the worst (highest-energy)
    SD already in the collected bag — the most expendable one. A candidate unseen det
    is valuable only if its diagonal energy is lower than this ceiling.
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
        # Warm the cache for all already-discovered SDs.
        # Each element of ctx.all_discovered_sds is [[occ_vector], [decimal], [1.0]].
        for discovered_sd in ctx.all_discovered_sds:
            occ_vec, det_decimal = discovered_sd[0][0], discovered_sd[1][0]
            _cached_diag_energy(occ_vec, det_decimal)

        # The ceiling: diagonal energy of the worst (highest-energy) SD in the bag.
        # Computed only over confirmed-discovered SDs, not over candidate dets —
        # candidate dets are also added to _diag_energy_cache during the inner loop
        # below, and including them would spuriously inflate the ceiling for states
        # scored later in the same adaptation step.
        discovered_diag_energies = [_diag_energy_cache[discovered_sd[1][0]] for discovered_sd in ctx.all_discovered_sds]
        highest_diag_energy_seen = max(discovered_diag_energies) if discovered_diag_energies else 0.0

        expected_discovery_gain = 0.0
        for det_idx, det_decimal in enumerate(snap.det_decimals):
            if det_decimal in snap.seen_indices:
                continue
            sampling_prob = float(snap.probabilities[det_idx])
            if sampling_prob < args.p_min:
                continue
            candidate_diag_energy = _cached_diag_energy(snap.det_arrays[det_idx], det_decimal)
            energy_gain_if_added = max(highest_diag_energy_seen - candidate_diag_energy, 0.0)
            # p: probability of discovering this (already-unseen) det on the next shot.
            # Since samples are i.i.d. and we condition on it being unseen, (1-p)^k cancels.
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


# ── scorer C: clairvoyant (treasure-map mode) ────────────────────────────────

def make_clairvoyant_scorer(
    fci_state_df: Any,
    tagged_qsense_states: List[Tuple[Any, str]],
    clairvoyant_cutoff: float = 1e-4,
) -> ScorerFn:
    """
    Knows exactly which determinants matter (from FCI).
    Scores a state by marginal capture probability of its
    remaining unseen important dets.
    """
    important_df = fci_state_df[fci_state_df["probability"] > clairvoyant_cutoff]
    important_configs: Set[Tuple[int, int]] = {
        (row["spin-up"], row["spin-down"])
        for _, row in important_df.iterrows()
    }

    # map important dets -> the state that contains them
    targets_per_state: Dict[str, List[Tuple[int, float]]] = {}
    for state, uid in tagged_qsense_states:
        hits = []
        for j, det_arr in enumerate(state[0]):
            cfg = _spinorb_to_ab(det_arr)
            if cfg in important_configs:
                hits.append((int(state[1][j]),
                             float(np.abs(state[2][j]) ** 2)))
        if hits:
            targets_per_state[uid] = hits

    n_mapped = sum(len(v) for v in targets_per_state.values())
    print(f"  clairvoyant scorer: {len(important_configs)} important dets, "
          f"{n_mapped} mapped across {len(targets_per_state)} states")

    def scorer(snap: StateSnapshot, ctx: GlobalContext) -> float:
        targets = targets_per_state.get(snap.uid, [])
        if not targets:
            return 0.0
        return sum(p
                   for dec, p in targets
                   if dec not in snap.seen_indices)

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