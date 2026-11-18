"""
Adaptive sampling optimizer for Q-SENSE.

The budget has two parts:

    adaptation   -- round 1 is one uniform pool over the active states (no score exists yet; its size is
                    first_round_uniform_frac of the budget, or an even 1/R share), rounds 2..R are scorer-driven
    wisdom       -- = 1 - adaptation  (trust whatever prior you fed in)

The former third part, `exploration` (a uniform slice of every round), is retired; first_round_uniform_frac is the
only uniform budget (docs/unsolved/plan_2026-10-06_unify_first_round_share.md).
"""
from __future__ import annotations

import numpy as np
from collections import Counter, deque
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Any, Callable, Deque, Dict, List, NamedTuple, Optional, Set, Tuple
import itertools
import os
import inspect
from functools import lru_cache

import scipy.sparse as sparse

from utilcsf import Helm_between_SDs, occupation_decimals
from en_csf_angle_options import ADMISSION_SCORER_INDEPENDENT_OF_ANGLES


# ── numerical knobs ──────────────────────────────────────────────────────────
# Defined once, used everywhere.  They are deliberately NOT one shared epsilon:
# each compares a different kind of quantity, and a numerator cutoff (drops
# terms that are small anyway) fails in the opposite direction from a
# denominator guard (would drop the terms that are largest).  Sign corrections
# implied by the variational principle are max(., 0) in place, not knobs.
# See docs/adaptive_scorer_gauge_and_floors.md.
P_MIN = 1e-16         # sampling probability below which an unseen det is ignored
COEFF_CUTOFF = 1e-13  # |c_d'| (normalised bag amplitude) below which d' is dropped from <d|H|psi_0> (make_en_scorer) or from the admission sources
DIV_GUARD = 1e-13     # smallest denominator trusted in a division (h_dd - E_0, 1 - c_d^2)
SPIN_PENALTY_HA = 1.0 # lambda of the singlet-targeted solve H + lambda S^2: a spin-S root is pushed up by lambda S(S+1)
SPIN_TOL = 1e-6       # largest |<S^2>| a singlet-targeted solve may return
DENSE_SPIN_SOLVE_MAX_DETS = 200  # below this many determinants the singlet-targeted solve is a dense eigh, else ARPACK
SINGLET_SOLVE_START_PERTURBATION = 1.0  # weight of the fixed random vector added to the singlet-targeted ARPACK start


# ── data containers ──────────────────────────────────────────────────────────

@dataclass
class ReoptScorerArgs:
    """Everything the adaptive loop and scorers might need."""
    Enuc: float
    obt: np.ndarray                         # spin-basis one-body integrals
    tbt: np.ndarray                         # spin-basis two-body integrals
    fcidump_path: str = ""
    nelec: int = 0
    p_min: float = P_MIN                    # ignore unseen dets below this prob (see P_MIN)
    diagonalize_fn: Optional[Callable] = None   # (all_sds[, tol]) -> (E0, vec); vec in pyci's phase convention (see pyci_to_interleaved_phase)
    eigensolver_tol: float = 1e-8           # op.solve tol= for every round-loop diagonalization
    explicit_access_to_qsense_amplitudes: bool = True  # if True, make_en_scorer weights each unseen det's EN correction by its true sampling probability; if False, every unseen det is weighted equally (an ablation -- only consulted by the oracle EN scorer, not the oracle-free EN-bandit variants)
    residual_of_round: Dict[str, Any] = field(default_factory=dict)  # round_residual_outside_bag's last result and its key: admission and the allocation scorer of a round share one H|psi_0>
    orbital_window: Optional[Tuple[int, int]] = None  # (lowest, highest) orbital of the run's determinant space when it is narrower than the FCIDUMP's: residual_outside_bag then keeps only determinants inside it (sector admission; None: every generated determinant)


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
    draw_counts: Dict[int, int] = field(default_factory=dict)  # {det_decimal: cumulative times drawn}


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
    if norb > 64:
        raise ValueError(f"alpha/beta bitstrings hold at most 64 spatial orbitals, got {norb}")
    mask = np.uint64(1) << np.arange(norb, dtype=np.uint64)
    occ = np.asarray(sd).astype(np.uint64)      # integer arithmetic: a float dot product rounds above 53 orbitals
    return int(mask @ occ[0::2]), int(mask @ occ[1::2])


def pyci_to_interleaved_phase(occ_matrix: np.ndarray) -> np.ndarray:
    """
    Per-determinant sign D_d relating pyci's phase convention to Helm_between_SDs'.

    pyci orders spin-orbitals alpha-string then beta-string (a0 a1 ... b0 b1 ...);
    Helm_between_SDs uses the interleaved order of the occupation vectors
    (a0 b0 a1 b1 ...).  Reordering determinant d's creation operators from one to
    the other costs (-1)^N_d, with N_d = sum over occupied beta orbitals j of the
    number of occupied alpha orbitals i > j.  Hence H_helm = D H_pyci D, and a
    pyci eigenvector c must be used as D*c wherever it is contracted with
    Helm_between_SDs matrix elements -- otherwise the terms of <d|H|psi_0> add
    with wrong relative signs, at any eigensolver tolerance.

    occ_matrix : (n_det, 2*norb) interleaved occupation vectors.
    Returns a float array of +-1.0, length n_det.
    """
    occ = np.atleast_2d(np.asarray(occ_matrix))
    alpha = occ[:, 0::2].astype(np.int64)
    beta = occ[:, 1::2].astype(np.int64)
    # occupied alpha orbitals strictly above orbital j = total - inclusive prefix count
    alpha_above = alpha.sum(axis=1, keepdims=True) - np.cumsum(alpha, axis=1)
    n_swaps = np.sum(beta * alpha_above, axis=1)
    return 1.0 - 2.0 * (n_swaps % 2)


class SpinTargetingError(RuntimeError):
    """A singlet-targeted solve could not return a singlet: the set is not closed under S^2, is not M_s = 0, its ARPACK
    solve failed, or a non-singlet beat the penalty."""



def _interleaved_vector_from_interleaved(occupations: np.ndarray, coefficients: np.ndarray) -> "InterleavedDeterminantVector":
    """Unpickling only: the coefficients are already interleaved (they were made by from_pyci)."""
    return InterleavedDeterminantVector(occupations, coefficients, _token=InterleavedDeterminantVector._TOKEN)


class InterleavedDeterminantVector:
    """A determinant expansion in the interleaved phase convention (a0 b0 a1 b1 ...): the one Helm_between_SDs and the
    CSF/UCSF coefficients use. PyCI's eigenvectors and operator products are in its alpha-string-then-beta-string
    convention; the two differ by a sign per determinant (pyci_to_interleaved_phase), so contracting one with the other
    adds terms with wrong relative signs, at any tolerance and without an error.

    Representation invariant: every vector contracted with interleaved matrix elements or coefficients is one of these,
    and the only constructor, ``from_pyci``, applies the phase. Functions that contract (_h_coupling_to_bag,
    per_csf_thetas' reference_residual) refuse anything else. ucsf_support_residuals returns plain residual arrays and
    applies pyci_to_interleaved_phase itself, the one other site. Read-only (copies of the given arrays).
    """
    __slots__ = ("occupations", "coefficients", "_coefficient_by_decimal")
    _TOKEN = object()

    def __init__(self, occupations: np.ndarray, coefficients: np.ndarray, _token: Any = None):
        if _token is not InterleavedDeterminantVector._TOKEN:
            raise TypeError("build an InterleavedDeterminantVector with InterleavedDeterminantVector.from_pyci")
        if len(occupations) != len(coefficients):
            raise ValueError(f"{len(occupations)} determinants for {len(coefficients)} coefficients")
        # copies, so no caller can change the vector afterwards (a 4M-determinant bag's occupations: ~0.9 GB, bug ledger O-30)
        occupations, coefficients = np.array(occupations, copy=True), np.array(coefficients, copy=True)
        occupations.flags.writeable = False
        coefficients.flags.writeable = False
        object.__setattr__(self, "occupations", occupations)
        object.__setattr__(self, "coefficients", coefficients)
        object.__setattr__(self, "_coefficient_by_decimal", None)

    def __setattr__(self, name: str, value: Any) -> None:
        raise AttributeError("an InterleavedDeterminantVector is read-only")

    def __reduce__(self):
        return (_interleaved_vector_from_interleaved, (np.asarray(self.occupations), np.asarray(self.coefficients)))

    @classmethod
    def from_pyci(cls, occupations: np.ndarray, pyci_coefficients: np.ndarray) -> "InterleavedDeterminantVector":
        """``occupations``: (n, 2*norb) interleaved occupation vectors; ``pyci_coefficients``: the vector in PyCI's
        convention, in the same determinant order."""
        occupations = np.asarray(occupations)
        if occupations.ndim != 2:
            raise ValueError(f"occupations must be (n_determinants, 2*norb), got shape {occupations.shape}")
        coefficients = pyci_to_interleaved_phase(occupations) * np.asarray(pyci_coefficients, dtype=float)
        return cls(occupations, coefficients, _token=cls._TOKEN)

    def __len__(self) -> int:
        return len(self.coefficients)

    def contract_with_csf(self, CSF: Any) -> float:
        """sum_d c^CSF_d v(d) over the CSF's determinants (CSF[1] decimals, CSF[2] coefficients); for v(d) = <d|H|psi_0>
        it is <psi_0|H|CSF>. Raises KeyError on a determinant this vector does not hold."""
        if self._coefficient_by_decimal is None:
            object.__setattr__(self, "_coefficient_by_decimal",
                               dict(zip(occupation_decimals(self.occupations).tolist(), self.coefficients.tolist())))
        return float(sum(c * self._coefficient_by_decimal[int(d)] for d, c in zip(CSF[1], CSF[2])))

def spin_squared_matrix(alpha: np.ndarray, beta: np.ndarray, norb: int) -> sparse.csr_matrix:
    """S^2 over the distinct determinants (alpha[i], beta[i]) (bitstrings, PyCI's alpha-string x beta-string phase
    convention), which must be closed under S^2: every determinant's open-shell spin flips must be among them. S^2 = S_-S_+ + S_z + S_z^2: diagonal n_beta_only + M_s + M_s^2; off the diagonal, for p alpha-only
    and q beta-only, a_pb^+ a_pa a_qa^+ a_qb = -(a_qa^+ a_pa)(a_pb^+ a_qb) moves the alpha of p to q and the beta of q to p,
    with sign -(-1)^(alpha and beta electrons strictly between p and q)."""
    if 2 * norb > 64:
        raise ValueError(f"S^2 keys hold at most 32 spatial orbitals, got {norb}")
    alpha = np.asarray(alpha, dtype=np.uint64)
    beta = np.asarray(beta, dtype=np.uint64)
    n = len(alpha)
    shift = np.uint64(norb)
    keys = (alpha << shift) | beta
    order = np.argsort(keys)
    sorted_keys = keys[order]
    if n > 1 and np.any(sorted_keys[1:] == sorted_keys[:-1]):
        raise ValueError("a determinant appears twice")
    alpha_only, beta_only = alpha & ~beta, beta & ~alpha
    m_s = (np.bitwise_count(alpha).astype(float) - np.bitwise_count(beta)) / 2
    rows, cols, values = [np.arange(n)], [np.arange(n)], [np.bitwise_count(beta_only) + m_s + m_s ** 2]
    for p, q in itertools.permutations(range(norb), 2):
        bit_p, bit_q = np.uint64(1 << p), np.uint64(1 << q)
        hit = np.flatnonzero((alpha_only & bit_p).astype(bool) & (beta_only & bit_q).astype(bool))
        if not hit.size:
            continue
        flip = bit_p | bit_q
        target = ((alpha[hit] ^ flip) << shift) | (beta[hit] ^ flip)
        position = np.minimum(np.searchsorted(sorted_keys, target), n - 1)
        if not np.array_equal(sorted_keys[position], target):
            raise ValueError("the determinants are not closed under S^2 (a spin flip of an open-shell determinant is missing)")
        between = np.uint64(((1 << max(p, q)) - 1) ^ ((1 << (min(p, q) + 1)) - 1))
        parity = np.bitwise_count(alpha[hit] & between).astype(np.int64) + np.bitwise_count(beta[hit] & between)
        rows.append(order[position])
        cols.append(hit)
        values.append(np.where(parity % 2, 1.0, -1.0))
    return sparse.csr_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))


def _accepts_tol(fn: Callable) -> bool:
    """Whether a diagonalize_fn takes the optional `tol` keyword (older ones do not)."""
    try:
        params = inspect.signature(fn).parameters.values()
    except (TypeError, ValueError):
        return False
    return any(p.name == "tol" or p.kind is p.VAR_KEYWORD for p in params)


def _call_diagonalize(fn: Callable, all_sds: List[Any], tol: float) -> Tuple[float, Any]:
    """Call a diagonalize_fn, passing `tol` only if it accepts one."""
    return fn(all_sds, tol=tol) if _accepts_tol(fn) else fn(all_sds)


def _split_budget(total: int, n: int) -> List[int]:
    """
    Split `total` shots into `n` rounds as evenly as possible.
     Returns list of length n, summing to total.
     """
    base, rem = divmod(total, n)
    return [base + (1 if i < rem else 0) for i in range(n)]


def _replace_state(state_info: Dict[str, Any], new_state: Any, uid: str) -> None:
    """Swap a state's coefficients for a rebuilt state's (rebuild_candidates_fn): same support in the same order, new
    sampling probabilities (unchanged under flat draws, which read only the support). Only for a state that has not been
    sampled yet (a candidate)."""
    old_decimals = state_info["det_decimals"]
    new_decimals = np.fromiter((int(d) for d in new_state[1]), dtype=np.int64, count=len(new_state[1]))
    if not np.array_equal(old_decimals, new_decimals):
        raise ValueError(f"the rebuilt state {uid} does not have the support of the state it replaces")
    if state_info["seen"]:
        raise ValueError(f"state {uid} was already sampled; only candidates are rebuilt")
    probs = np.abs(np.asarray(new_state[2], dtype=float)) ** 2
    if not np.isclose(probs.sum(), 1.0, atol=1e-8):
        raise ValueError(f"the rebuilt state {uid} is not normalized (sum of probabilities {probs.sum():.10f})")
    state_info["state"] = new_state
    state_info["probs"] = np.full(len(probs), 1.0 / len(probs)) if state_info["flat"] else probs / probs.sum()
    state_info["det_arrays"] = new_state[0]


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


# ── round schedule ───────────────────────────────────────────────────────────

# Score a never-sampled state exactly 0 at beta = 0 (beta > 0 funds it at the wrong scale, negative result A6), so under
# gradual sector growth they would never fund a sector opened after round 1: refused there, whatever beta is.
SCORERS_BLIND_TO_NEVER_SAMPLED_STATES = frozenset({"en_bandit_loo", "en_bandit_loo_goodturing", "en_bandit_block"})


def parse_first_round_uniform_frac(value: Any) -> Optional[Fraction]:
    """first_round_uniform_frac as an exact fraction, converted through its text: 0.1 is exactly 1/10 (Fraction(0.1),
    from the binary float, is not), and a fraction string such as "1/3" is accepted. None stays None."""
    if value is None:
        return None
    try:
        frac = Fraction(str(value).strip())
    except ValueError as exc:
        raise ValueError(f"first_round_uniform_frac must be a decimal or a fraction such as 1/3, got {value!r}") from exc
    if not 0 < frac < 1:
        raise ValueError(f"first_round_uniform_frac must be in (0, 1), got {value!r}")
    return frac


def active_sectors_by_round(sectors: List[int], initial_sectors: List[int], sector_step: int,
                            n_rounds: int) -> List[frozenset]:
    """Active sectors of every round under gradual sector growth: the initial sectors in round 1, then at the start of
    every later round every sector of `sectors` within `sector_step` of an active one (nothing changes once all are active)."""
    active = set(initial_sectors)
    out = [frozenset(active)]
    for _ in range(1, n_rounds):
        active |= {t for t in sectors if any(abs(t - s) <= sector_step for s in active)}
        out.append(frozenset(active))
    return out


def _round_schedule(
    total_shots: int,
    n_rounds: int,
    first_round_uniform_frac: Any,
    states_per_sector: Dict[Any, int],
    *,
    adaptation: float = 1.0,
    gradual_sector_growth: bool = False,
    initial_sectors: Optional[List[int]] = None,
    sector_step: Optional[int] = None,
    scorer_name: Optional[str] = None,
    sector_admission: bool = False,
) -> List[Dict[str, Any]]:
    """Every round's budget and active sectors; raises ValueError for any configuration that cannot run.

    A round with fewer shots than active states is refused (owner, 2026-11-17): round 1 always here, every later round
    too unless ``sector_admission`` (its active states are the admitted ones, known only in that round; adaptive_sample
    then stops at the round it happens).

    One dict per round: ``uniform`` (round 1 only: one uniform pool over the active states, ceil(u*N) shots when
    first_round_uniform_frac u is set, else an even share of the adaptation pool), ``prior`` (the prior share,
    1 - adaptation, split evenly over the rounds), ``scorer`` (rounds 2..R: the rest of the adaptation pool, split
    evenly) and ``active_sectors`` (a frozenset under growth, else None). ``states_per_sector`` maps every sector to
    its number of states; without growth only the total is used.
    """
    if n_rounds < 1:
        raise ValueError(f"needs at least 1 round, got {n_rounds}")
    if not 0.0 <= adaptation <= 1.0:
        raise ValueError(f"adaptation must be in [0, 1], got {adaptation}")
    u = parse_first_round_uniform_frac(first_round_uniform_frac)
    if u is not None and n_rounds < 2:
        raise ValueError("first_round_uniform_frac needs at least 2 rounds")
    if u is not None and adaptation != 1.0:
        raise ValueError(f"first_round_uniform_frac needs adaptation 1 (no prior share), got {adaptation}")

    growth_settings = dict(initial_sectors=initial_sectors, sector_step=sector_step)
    sectors = sorted(s for s, n in states_per_sector.items() if n > 0)
    if gradual_sector_growth:
        missing = [k for k, v in growth_settings.items() if v is None]
        if missing:
            raise ValueError(f"gradual sector growth needs initial_sectors and sector_step; missing {missing}")
        if not initial_sectors:
            raise ValueError("initial_sectors is empty")
        if sector_step < 1:
            raise ValueError(f"sector_step must be >= 1, got {sector_step}")
        phantom = sorted(set(initial_sectors) - set(sectors))
        if phantom:
            raise ValueError(f"initial sectors {phantom} have no states (sectors with states: {sectors})")
        if scorer_name in SCORERS_BLIND_TO_NEVER_SAMPLED_STATES:
            raise ValueError(f"scorer {scorer_name} scores never-sampled states 0, so it would never fund a sector opened "
                             f"after round 1; it is refused under gradual sector growth, whatever beta is")
        active = active_sectors_by_round(sectors, initial_sectors, sector_step, n_rounds)
        if active[-1] != set(sectors):
            saturated = active_sectors_by_round(sectors, initial_sectors, sector_step, len(sectors) + 1)
            if saturated[-1] != set(sectors):
                raise ValueError(f"gradual sector growth from {sorted(initial_sectors)} with step {sector_step} never reaches sectors "
                                 f"{sorted(set(sectors) - saturated[-1])} of {sectors}: a gap wider than the step")
            needed = next(r for r, a in enumerate(saturated, start=1) if a == set(sectors))
            raise ValueError(f"gradual sector growth from {sorted(initial_sectors)} with step {sector_step} reaches every sector "
                             f"of {sectors} only in round {needed}; it needs at least {needed} rounds, got {n_rounds}")
    else:
        given = [k for k, v in growth_settings.items() if v is not None]
        if given:
            raise ValueError(f"{given} only apply to gradual sector growth, which is off")
        active = [None] * n_rounds

    def first_round(shots: int) -> Tuple[int, List[int], List[int]]:
        prior = _split_budget(int((1.0 - adaptation) * shots), n_rounds)
        adapt_total = shots - sum(prior)
        uniform = -(-u.numerator * shots // u.denominator) if u is not None else _split_budget(adapt_total, n_rounds)[0]
        return uniform, prior, _split_budget(adapt_total - uniform, n_rounds - 1) if n_rounds > 1 else []

    def round_one_shots(shots: int) -> int:
        uniform, prior, _ = first_round(shots)
        return uniform + prior[0]

    uniform, prior, scorer = first_round(total_shots)
    n_first = (sum(states_per_sector.values()) if active[0] is None
               else sum(states_per_sector.get(s, 0) for s in active[0]))
    if uniform + prior[0] < n_first:
        # round 1's size never decreases with the budget: bisect for the smallest budget that funds every state
        lo, smallest = total_shots + 1, 2 * total_shots + 1
        while round_one_shots(smallest) < n_first:
            lo, smallest = smallest + 1, 2 * smallest
        while lo < smallest:
            mid = (lo + smallest) // 2
            lo, smallest = (lo, mid) if round_one_shots(mid) >= n_first else (mid + 1, smallest)
        raise ValueError(
            f"round 1 has {uniform + prior[0]} shots for {n_first} active states, so some get none; it needs "
            f"--shots >= {smallest}" + (f" or first_round_uniform_frac >= {n_first}/{total_shots}" if u is not None else ""))

    schedule = [dict(uniform=uniform if r == 0 else 0, prior=prior[r], scorer=0 if r == 0 else scorer[r - 1],
                     active_sectors=active[r]) for r in range(n_rounds)]
    if not sector_admission:
        for r, budgets in enumerate(schedule[1:], start=2):
            n_active = (sum(states_per_sector.values()) if budgets["active_sectors"] is None
                        else sum(states_per_sector.get(s, 0) for s in budgets["active_sectors"]))
            if budgets["prior"] + budgets["scorer"] < n_active:
                raise ValueError(f"round {r} has {budgets['prior'] + budgets['scorer']} shots for {n_active} active states; "
                                 "a round with fewer shots than active states is refused: raise --shots or lower the rounds")
    return schedule


# ── main loop ────────────────────────────────────────────────────────────────

def adaptive_sample(
    tagged_states: List[Tuple[Any, str]],
    total_shots: int,
    wisdom: Dict[str, float],
    scorer: ScorerFn,
    rng: np.random.Generator,
    scorer_args: ReoptScorerArgs,
    *,
    adaptation: float = 0.30,
    n_rounds: int = 4,
    enrich_list_fn: Optional[Callable[[List[Any]], List[Any]]] = None,
    per_state_seed: Optional[int] = None,
    first_round_uniform_frac: Any = None,
    sector_of: Optional[Dict[str, int]] = None,
    gradual_sector_growth: bool = False,
    initial_sectors: Optional[List[int]] = None,
    sector_step: Optional[int] = None,
    scorer_name: Optional[str] = None,
    sector_admission_scorer: Optional[str] = None,
    sector_admission_threshold: Optional[float] = None,
    ucsf_diagonal_energy_by_uid: Optional[Dict[str, float]] = None,
    rebuild_candidates_fn: Optional[Callable[[List[str], List[Any], float, np.ndarray],
                                             Tuple[Dict[str, Any], Dict[str, float], Dict[str, Any]]]] = None,
    rebuild_admitted_only: bool = False,
    on_round_ground_state: Optional[Callable[..., None]] = None,
    flat_sampling_within_each_state: bool = False,
    rank_of_uid: Optional[Dict[str, int]] = None,
    sector_tag_fn: Optional[Callable[[int], Optional[Tuple[str, int]]]] = None,
    sector_states_fn: Optional[Callable[[List[int], List[Any], float, np.ndarray],
                                        Tuple[Dict[int, Any], Dict[str, Any]]]] = None,
) -> Tuple[List[Any], Dict[str, int], List[Dict[str, Any]], List[Dict[str, Any]]]:
    """
    Adaptive multi-round sampler with pluggable quality scorer.

    Parameters
    ----------
    flat_sampling_within_each_state : bool, default False
        Draw each state's shots with probability 1/n over the n determinants it lists, whatever their amplitudes,
        instead of |c_d|^2 (main.py --flat_sampling_within_each_state: a classical control, no prepared state). Scorers
        with amplitude access then weight by the flat probabilities; the ones without it (every determinant alike)
        and D_res admission (support only) are unchanged.
    first_round_uniform_frac : decimal or fraction in (0, 1), optional
        Round 1 is ONE uniform pool of ceil(u*N) shots over the round-1 active states (no score exists yet),
        converted through its text (0.1 is exactly 1/10; "1/3" is accepted); rounds 2..R split the rest evenly,
        all scorer-driven. Needs adaptation = 1 (no prior share). None (default): round 1 is an even 1/R share of
        the adaptation pool, still one uniform pool. Either way round 1 is recorded as ``shots_explore``
        (``shots_adapt`` = 0), and the same round-1 total gives the same round 1 draw for draw under per-state
        seeding (R = 9 at "1/3" against R = 3 unset).
    sector_of, gradual_sector_growth, initial_sectors, sector_step : gradual sector growth
        Off unless ``gradual_sector_growth``, which needs both settings (given without it they are an error).
        ``sector_of`` maps every uid to its global seniority sector. Round 1 allocates only over the states of
        ``initial_sectors`` (each must have states); at the start of every later round the active set grows by
        every sector within ``sector_step`` of an active one (only sectors that have states; step 2 adds the
        neighbours +-2, step 4 the sectors up to 4 away) until every sector is active. A run whose rounds cannot
        reach every sector (too few rounds, or a gap wider than the step) is refused. Every allocation component and the scorer itself see only the active states; an
        inactive state gets no shots and is not scored. Rounds never reset: a newly opened sector gets no extra
        batch, its states compete in the scorer like every other active state.
    scorer_name : str, optional
        The scorer's ``--adaptive_sampling_scorer`` name; the scorers in SCORERS_BLIND_TO_NEVER_SAMPLED_STATES
        are refused under gradual sector growth.
    sector_admission_scorer, sector_admission_threshold, ucsf_diagonal_energy_by_uid : sector admission
        Off unless ``sector_admission_scorer`` (a SECTOR_ADMISSION_SCORERS name), which needs gradual sector growth
        (its schedule is the envelope), the threshold and a diagonalize_fn. Round 1 admits the
        envelope's states. At the start of every later round each envelope state not yet admitted whose open-shell
        pattern H connects to psi_0 (connected_to_psi0) is scored against the previous round's psi_0, and admitted
        if its score exceeds the threshold; admitted states stay. The active set is the admitted states: everything
        below (round-1 pool, prior, allocation scorer) sees only them. ``ucsf_diagonal_energy_by_uid`` maps every uid to
        <U|H|U> (Ha, with the core energy). Every scored candidate also gets the other score and the capture fraction
        (round_history), whichever score gates. A round without psi_0 (the diagonalization failed) admits nothing.
        Spin enrichment between rounds is allowed: its partners keep the open-shell pattern, so with one UCSF per
        pattern they never fall in a candidate's support (ucsf_support_residuals raises if one does).
    rebuild_candidates_fn : callable(uids, bag, E0, psi0) -> (states, diagonal energies, summary), optional
        Only with sector admission (main.py --en_csf_angle_reference previous_round_psi0,
        psi0_referenced_angles.Psi0ReferencedUcsfBuilder). At every admission round, before scoring, the candidates H
        connects to psi_0 are rebuilt by it (same supports, new coefficients) and scored as rebuilt; an admitted state
        keeps the rebuilt state, a candidate that is not admitted is rebuilt again at the next admission round. Its summary
        goes into the round summary (``rebuild_*`` columns).
    rebuild_admitted_only : bool, default False
        With rebuild_candidates_fn and the support_residual_norm admission scorer (D_res depends only on the support, which a
        rebuild keeps): the candidates are scored as they are, only the admitted ones are rebuilt, and those are scored again
        so the recorded diagnostics (D_2state, capture fraction) describe the sampled states (main.py
        --en_csf_angle_donor_source round_admitted_candidates).
    rank_of_uid, sector_tag_fn, sector_states_fn : sector admission without a pool
        With ``sector_states_fn`` the states handed in are the seed alone (round 1's active set): no state of another
        sector exists until that sector is admitted. At the start of every later round H|psi_0> on the determinants
        generated from the bag (residual_outside_bag) is summed by open-shell pattern (sector_residual_norms: D_res of
        every sector H connects to psi_0); a sector not yet admitted whose D_res exceeds the threshold is admitted, and
        ``sector_states_fn(masks, bag, E0, psi0)`` returns ({mask: state}, summary) for the admitted ones, in rank order.
        ``sector_tag_fn(mask)`` gives a sector's (uid, rank), or None for a sector the run never admits (outside its
        seniorities or its orbital window); ``rank_of_uid`` gives the seed states' ranks. The rank orders the states
        within a round and indexes a state's random stream (default_rng([per_state_seed, round, rank])): with the ranks
        of a pre-built list of every sector the run draws what the same run over that list drew. Needs the
        support_residual_norm admission scorer (the only score a sector has before its state exists); gradual sector
        growth, ucsf_diagonal_energy_by_uid and rebuild_candidates_fn belong to the run over a pool. A scored sector
        that is not admitted gets a round_history row with its score and no shots. Without ``rank_of_uid`` a state's
        rank is its position in ``tagged_states``.
    on_round_ground_state : callable(**round_state), optional
        Called after every round whose diagonalization succeeded (main.py --export_subspace_ground_states), with
        ``round`` (1-indexed), ``energy`` (E0, Ha), ``eigensolver_tol``, ``bag`` (the determinant list in the order of
        ``coefficients``; it keeps growing, so copy what you need), ``coefficients`` (psi_0 in PyCI's phase convention),
        ``enrichment_only_decimals`` (bag keys only spin completion added, never drawn), ``active_uids`` and ``shots`` (the
        round's active states and the shots each got). It must not change them; nothing it does reaches the sampling.
    per_state_seed : int, optional
        If given, state i's draws in round r come from default_rng([per_state_seed, r, i]) instead of the
        shared `rng`, so a state's random numbers do not depend on how many shots OTHER states got.
    wisdom : dict {uid: weight}
        Normalised prior allocation weights (e.g. from Boltzmann model).
        States with weight 0 are still reachable via round 1 and the scorer.
    enrich_list_fn : callable(list of sd) -> list of sd, optional
        Spin-completion applied to each round's newly-sampled determinants (the list of them in, the list with their
        partners out, first occurrence of each key kept: utilcsf.spin_complete_determinant_list, the vectorized
        check_and_enrich_ucsf over a list) BEFORE that round's intermediate diagonalization, so the scorer's E0 / psi_0 come from a
        spin-complete bag. Without it the bag holds only sampled determinants,
        and the round-by-round ground state can differ in spin from the one
        the final (post-sampling-enriched) diagonalization finds. The added
        partners are appended after the round's sampled ones (the bag stays an
        order-preserving extension, so the incremental diagonalizer's fast
        path still applies), and are recorded per state in NO seen-set: they
        were not drawn. The EN oracle scorer skips them as candidates via
        ctx.extra['enrichment_only_decimals'] (they are already in the
        subspace); a partner later sampled for real leaves that set.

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
        state was available), ``shots_explore`` (round 1's uniform pool),
        ``shots_wisdom``, ``shots_adapt`` (the three budget components actually allocated to
        the state this round), ``shots_round_total`` (their sum),
        ``shots_cumulative`` (total shots allocated to the state so far,
        through this round), ``new_dets_this_round`` (globally-novel SDs
        this state contributed to the shared bag this round),
        ``seen_count`` (cumulative count of distinct SDs drawn from this
        state's own distribution so far, through this round), ``active``
        (1 if the state was in this round's active set),
        ``admission_score`` (its gating sector admission score this round, or
        ``None`` if it was not a connected candidate) and one
        ``admission_<name>`` per ADMISSION_DIAGNOSTICS entry (both scores and
        the capture fraction, likewise ``None``).
    round_summary : list of dict
        One record per round, with keys: ``round`` (1-indexed), ``n_active``
        (number of states with nonzero budget this round), ``active_sectors``
        (the growth envelope's sectors, dash separated; "" without growth), ``new_this_round``
        (globally-novel SAMPLED SDs added to the bag this round),
        ``enriched_this_round`` (spin partners added by enrich_list_fn this round;
        0 without it), ``cumulative_unique_dets``
        (bag size after this round), ``E0`` (ground-state energy from the
        round's intermediate diagonalization, or ``None`` if the scorer does
        not diagonalize or the diagonalization failed), ``diag_tol``
        (the tolerance used for that diagonalization, or ``None``),
        ``n_admitted`` (states in the active set), ``n_candidates`` (connected
        candidates scored for admission) and ``n_newly_admitted``; without
        sector admission the active set is the envelope and the last two are 0.
    """
    S = len(tagged_states)
    if S == 0:
        return [], {}, [], []

    tagged_states = list(tagged_states)      # grows with every admitted sector when sector_states_fn is given
    all_uids = [uid for _, uid in tagged_states]
    rank = dict(rank_of_uid) if rank_of_uid is not None else {uid: i for i, uid in enumerate(all_uids)}
    if set(rank) != set(all_uids) or [rank[u] for u in all_uids] != sorted(set(rank.values())):
        raise ValueError("rank_of_uid needs one distinct rank per state, and the states in rank order")
    admits_without_pool = sector_states_fn is not None
    if admits_without_pool:
        if sector_admission_scorer != ADMISSION_SCORER_INDEPENDENT_OF_ANGLES or sector_tag_fn is None:
            raise ValueError(f"sector_states_fn needs the {ADMISSION_SCORER_INDEPENDENT_OF_ANGLES} admission scorer (a sector "
                             "has no other score before its state exists) and sector_tag_fn")
        if gradual_sector_growth or rebuild_candidates_fn is not None or rebuild_admitted_only:
            raise ValueError("gradual sector growth and rebuild_candidates_fn belong to admission from a pool of states; "
                             "with sector_states_fn there is none")

    if gradual_sector_growth and (sector_of is None or any(u not in sector_of for u in all_uids)):
        raise ValueError("gradual sector growth needs sector_of to map every state to its seniority sector")
    if (sector_admission_scorer is None) != (sector_admission_threshold is None):
        raise ValueError("sector admission needs both its scorer and its threshold")
    open_shell_mask_by_uid: Dict[str, int] = {}
    state_by_uid = {uid: state for state, uid in tagged_states}
    if sector_admission_scorer is not None:
        if sector_admission_scorer not in SECTOR_ADMISSION_SCORERS:
            raise ValueError(f"unknown sector admission scorer {sector_admission_scorer!r}; "
                             f"one of {sorted(SECTOR_ADMISSION_SCORERS)}")
        if not gradual_sector_growth and not admits_without_pool:
            raise ValueError("sector admission needs gradual sector growth: its schedule is the envelope admission draws from")
        if not sector_admission_threshold > 0:
            raise ValueError(f"the sector admission threshold must be > 0 (at 0, eigensolver noise in psi_0 admits states its "
                             f"symmetry forbids; keep it well above that noise), got {sector_admission_threshold}")
        if scorer_args.diagonalize_fn is None:
            raise ValueError("sector admission scores against psi_0, so it needs a diagonalize_fn")
        if not admits_without_pool and (ucsf_diagonal_energy_by_uid is None
                                        or any(u not in ucsf_diagonal_energy_by_uid for u in all_uids)):
            raise ValueError("sector admission needs ucsf_diagonal_energy_by_uid for every state")
        masks = open_shell_masks(np.array([state[0][0] for state, _ in tagged_states]))
        open_shell_mask_by_uid = {u: int(m) for u, m in zip(all_uids, masks)}
    if rebuild_candidates_fn is not None:
        if sector_admission_scorer is None:
            raise ValueError("rebuilding candidates needs sector admission: it rebuilds the candidates admission scores")
        # rebuilt states replace the caller's entries in a copy, never in the caller's dict
        ucsf_diagonal_energy_by_uid = dict(ucsf_diagonal_energy_by_uid)
    if rebuild_admitted_only and (rebuild_candidates_fn is None
                                  or sector_admission_scorer != ADMISSION_SCORER_INDEPENDENT_OF_ANGLES):
        raise ValueError(f"rebuild_admitted_only needs rebuild_candidates_fn and the {ADMISSION_SCORER_INDEPENDENT_OF_ANGLES} "
                         "admission scorer (the only score that does not depend on the coefficients)")
    schedule = _round_schedule(
        total_shots, n_rounds, first_round_uniform_frac,
        Counter(sector_of[u] for u in all_uids) if gradual_sector_growth else {None: S},
        adaptation=adaptation, gradual_sector_growth=gradual_sector_growth, initial_sectors=initial_sectors,
        sector_step=sector_step, scorer_name=scorer_name, sector_admission=sector_admission_scorer is not None)

    # ── prior weights (normalised) ──
    # a state admitted later (sector_states_fn) has no entry in ``wisdom``: it gets the seed states' mean weight
    prior_of_admitted_later = float(np.mean([wisdom.get(u, 0.0) for u in all_uids])) if admits_without_pool else 0.0

    def prior_weights() -> Tuple[np.ndarray, np.ndarray]:
        raw = np.array([wisdom.get(u, prior_of_admitted_later) for u in all_uids], dtype=float)
        return raw, (raw / raw.sum() if raw.sum() > 0 else np.ones(len(raw)) / len(raw))

    raw_w, w_norm = prior_weights()
    n_zero = int((raw_w == 0).sum())
    if n_zero:
        print(f"  {n_zero}/{S} states have zero prior weight"
              f" -- round 1 and the scorer can still fund them")

    # ── per-state bookkeeping ──
    info: Dict[str, dict] = {}

    def state_info(state: Any, uid: str) -> dict:
        probs = np.abs(np.array(state[2])) ** 2 # turn amplitudes -> probabilities
        prob_sum = probs.sum()
        assert np.isclose(prob_sum, 1.0, atol=1e-8), (
            f"Probabilities for state {uid} do not sum to 1 (sum={prob_sum:.10f})"
        )
        probs = probs / prob_sum  # renormalise so rng.choice never gets a dusty sum
        if flat_sampling_within_each_state:
            probs = np.full(len(probs), 1.0 / len(probs))
        # Pre-convert det_decimals to a numpy array.  The vectorized novelty
        # check in the sampling phase needs array indexing (`arr[unique_idx]`),
        # and doing the list->array conversion once here saves it being redone
        # every round at high round counts.
        det_decimals_arr = np.fromiter(
            (int(d) for d in state[1]), dtype=np.int64, count=len(state[1])
        )
        return dict(
            state=state, probs=probs, flat=flat_sampling_within_each_state,
            det_arrays=state[0],
            det_decimals=det_decimals_arr,
            seen=set(), k=0, draw_counts={},
        )

    for state, uid in tagged_states:
        info[uid] = state_info(state, uid)

    # ── collection ──
    unique_decimal_repr_of_sampled_states: Set[int] = set()
    unique_sds: List[Any] = []
    # In the bag only because enrich_list_fn added them (never drawn by any state).
    enrichment_only_decimals: Set[int] = set()
    diag_cache: Dict[str, Any] = {} # for storing expensive diag results across rounds, like E0 and ground state vector for EN scorer
    total_shots_used: Dict[str, int] = {u: 0 for u in all_uids}
    round_history: List[Dict[str, Any]] = []
    round_summary: List[Dict[str, Any]] = []

    admitted: Set[str] = set()
    for r, budgets in enumerate(schedule):
        print(f"\n  -- round {r+1}/{n_rounds} ", end="")

        active_sectors = budgets["active_sectors"]
        if active_sectors is not None:
            act_idx = [i for i, u in enumerate(all_uids) if sector_of[u] in active_sectors]
            print(f"| sectors {sorted(active_sectors)} ", end="")
        else:
            act_idx = list(range(S))
        admission_scores: Dict[str, Dict[str, float]] = {}
        n_newly_admitted = 0
        rebuild_summary: Dict[str, Any] = {}
        round_shots = budgets["uniform"] + budgets["prior"] + budgets["scorer"]

        def refuse_fewer_shots_than_states(n_states: int) -> None:
            # under sector admission the count exists only in the round; every other case was refused by _round_schedule
            if round_shots < n_states:
                raise ValueError(f"round {r + 1} has {round_shots} shots for {n_states} active states; a round with fewer "
                                 "shots than active states is refused: raise --shots, lower the rounds or raise the admission "
                                 "threshold")

        if admits_without_pool:
            if r > 0 and '_vec' in diag_cache:
                # D_res of every sector H connects to psi_0, from the determinants generated out of the bag
                norms = sector_residual_norms(
                    round_residual_outside_bag(scorer_args, unique_sds, diag_cache['_E0'], diag_cache['_vec']))
                built = set(open_shell_mask_by_uid.values())
                scored = {mask: (*tag, value) for mask, value in norms.items() if mask not in built
                          for tag in [sector_tag_fn(mask)] if tag is not None}
                newly = sorted((mask for mask, (_, _, value) in scored.items() if value > sector_admission_threshold),
                               key=lambda mask: scored[mask][1])
                if newly:
                    refuse_fewer_shots_than_states(S + len(newly))      # before the admitted sectors' states are built
                    new_states, rebuild_summary = sector_states_fn(newly, unique_sds, diag_cache['_E0'], diag_cache['_vec'])
                    for mask in newly:
                        uid, rank[uid] = scored[mask][0], scored[mask][1]
                        tagged_states.append((new_states[mask], uid))
                        info[uid] = state_info(new_states[mask], uid)
                        state_by_uid[uid], open_shell_mask_by_uid[uid], total_shots_used[uid] = new_states[mask], mask, 0
                    if len(set(rank.values())) != len(rank):
                        raise ValueError("sector_tag_fn gave two states the same rank")
                    tagged_states.sort(key=lambda entry: rank[entry[1]])
                    all_uids = [uid for _, uid in tagged_states]
                    S = len(all_uids)
                    raw_w, w_norm = prior_weights()
                admission_scores = {uid: {**dict.fromkeys(ADMISSION_DIAGNOSTICS), ADMISSION_SCORER_INDEPENDENT_OF_ANGLES: value}
                                    for uid, _, value in scored.values()}
                n_newly_admitted = len(newly)
            elif r > 0:
                print("| no ground state, nothing admitted ", end="")
            act_idx = list(range(S))          # every state that exists is an admitted one
            print(f"| admitted {S} (+{n_newly_admitted} of {len(admission_scores)} connected) ", end="")
        elif sector_admission_scorer is not None:
            if r == 0:
                admitted.update(all_uids[i] for i in act_idx)
            elif '_vec' in diag_cache:
                newly, admission_scores, rebuild_summary = _admit_candidates(
                    [all_uids[i] for i in act_idx if all_uids[i] not in admitted], open_shell_mask_by_uid, unique_sds,
                    diag_cache['_E0'], diag_cache['_vec'], scorer_args, sector_admission_scorer, sector_admission_threshold,
                    info, state_by_uid, ucsf_diagonal_energy_by_uid, rebuild_candidates_fn, rebuild_admitted_only)
                admitted.update(newly)
                n_newly_admitted = len(newly)
            else:
                print("| no ground state, nothing admitted ", end="")
            act_idx = [i for i in act_idx if all_uids[i] in admitted]
            print(f"| admitted {len(act_idx)} (+{n_newly_admitted} of {len(admission_scores)} connected) ", end="")
        act_uids = [all_uids[i] for i in act_idx]
        refuse_fewer_shots_than_states(len(act_uids))
        w_act = raw_w[act_idx]
        w_act = w_act / w_act.sum() if w_act.sum() > 0 else np.ones(len(act_idx)) / len(act_idx)

        budget: Dict[str, int] = {u: 0 for u in all_uids}

        # (a) round 1 -- one uniform pool over the active states (no score exists yet); 0 in later rounds
        explore_alloc = _distribute_uniform(act_uids, budgets["uniform"])
        for u, v in explore_alloc.items():
            budget[u] += v

        # (b) wisdom -- trust the prior (but still have to turn it into integer shots)
        wisdom_alloc = _distribute_weighted(act_uids, w_act, budgets["prior"])
        for u, v in wisdom_alloc.items():
            budget[u] += v

        # (c) adaptation -- scorer-driven (rounds 2..R). A round with no scorer budget (round 1), or
        # one before the ground-state diagonalization is ready, has no score to drive it, so it falls
        # back to `_distribute_uniform` below instead of calling the scorer at all.
        scores_this_round: Dict[str, Optional[float]] = {u: None for u in all_uids}
        _diag_needed = scorer_args.diagonalize_fn is not None
        _diag_ready  = '_E0' in diag_cache
        adapt_budget = budgets["scorer"]
        if r == 0 or adapt_budget == 0 or (_diag_needed and not _diag_ready):
            if r > 0 and adapt_budget > 0 and _diag_needed and not _diag_ready:
                # diag_cache is still empty -- the round-0 diagonalization either
                # failed (exception caught silently) or was skipped because too few
                # SDs were collected.  Fall back to the prior rather than crashing
                # inside the EN scorer.
                print("     | ground state not yet available (diag hiccup?), "
                      "falling back to uniform for adaptation")
            adapt_alloc = _distribute_uniform(act_uids, adapt_budget)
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
                extra={'total_shots_so_far': int(sum(total_shots_used.values())),
                       'enrichment_only_decimals': enrichment_only_decimals,
                       'active_states': {all_uids[i]: info[all_uids[i]]['state'] for i in act_idx}},
            )
            
            if '_E0' in diag_cache:
                ctx.ground_state_energy = diag_cache['_E0']
                ctx.ground_state_vector = diag_cache['_vec']

            scores = {}
            for i in act_idx:
                uid = all_uids[i]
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
                    draw_counts=curr_state_info["draw_counts"],
                )
                scores[uid] = scorer(snap, ctx)

            assert all(u in scores for u in act_uids), "Scorer did not return a score for every state"
            assert all(s >= 0 for s in scores.values()), "Scorer returned negative scores, which is not allowed"
            sarr = np.array([scores[u] for u in act_uids], dtype=float)
            scores_this_round = scores

            if sarr.sum() > 0:
                adapt_alloc = _distribute_weighted(act_uids, sarr / sarr.sum(), adapt_budget)
            else:
                print("     | all scores zero, using prior for adaptation")
                adapt_alloc = _distribute_weighted(act_uids, w_act, adapt_budget)
            for u, v in adapt_alloc.items():
                budget[u] += v

            rescued = [u for u in act_uids if wisdom.get(u, prior_of_admitted_later) == 0 and adapt_alloc.get(u, 0) > 0]
            if rescued:
                print(f"| {len(rescued)} zero-prior states rescued ", end="")

        # ── sample ──
        for u in all_uids:
            total_shots_used[u] += budget[u]
        round_total = sum(budget.values())
        n_active = sum(1 for v in budget.values() if v > 0)
        print(f"| {round_total} shots -> {n_active}/{S} states")

        new_this_round = 0
        new_dets_by_uid: Dict[str, int] = {u: 0 for u in all_uids}
        for _, uid in tagged_states:
            sample_budget_for_curr_state_for_curr_round = budget[uid]
            if sample_budget_for_curr_state_for_curr_round <= 0:
                continue
            curr_state_info = info[uid]
            state_rng = rng if per_state_seed is None else np.random.default_rng([per_state_seed, r, rank[uid]])
            indices = state_rng.choice(
                len(curr_state_info["probs"]),
                size=sample_budget_for_curr_state_for_curr_round,
                p=curr_state_info["probs"],
            )
            curr_state_info["k"] += sample_budget_for_curr_state_for_curr_round # update how many times we've sampled from this state

            unique_indices_drawn, round_counts = np.unique(indices, return_counts=True)  # collapse 10^8 -> ~hundreds in C
            if unique_indices_drawn.size == 0:
                continue

            # Vectorized gather: which det_decimal does each unique index correspond to?
            decimals_drawn = curr_state_info["det_decimals"][unique_indices_drawn]

            # Update per-state seen set in one shot (set.update beats per-element set.add)
            curr_state_info["seen"].update(int(d) for d in decimals_drawn)

            # Cumulative per-determinant draw counts (needed by the Good-Turing
            # singleton scorer: singletons = dets with count == 1 across ALL
            # rounds, not just this one).
            draw_counts = curr_state_info["draw_counts"]
            for dec, cnt in zip(decimals_drawn, round_counts):
                dec = int(dec)
                draw_counts[dec] = draw_counts.get(dec, 0) + int(cnt)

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
                    new_dets_by_uid[uid] += 1
                else:
                    # Already in the bag -- possibly only as an enrichment
                    # partner, in which case it has now been drawn for real.
                    enrichment_only_decimals.discard(decinal_repr_of_sampled_SD)

        # ── spin completion of this round's sampled dets (before the diag) ──
        enriched_this_round = 0
        if enrich_list_fn is not None and new_this_round > 0:
            for partner in enrich_list_fn(unique_sds[len(unique_sds) - new_this_round:]):
                dec = int(partner[1][0])
                if dec not in unique_decimal_repr_of_sampled_states:
                    unique_decimal_repr_of_sampled_states.add(dec)
                    enrichment_only_decimals.add(dec)
                    unique_sds.append(partner)
                    enriched_this_round += 1

        print(f"     +{new_this_round} new determinants"
              + (f" +{enriched_this_round} spin partners" if enrich_list_fn is not None else "")
              + f" ({len(unique_sds)} total)")

        act_set = set(act_uids)
        for u in all_uids:
            round_history.append({
                "round": r + 1,
                "uid": u,
                "score": scores_this_round.get(u),
                "shots_explore": explore_alloc.get(u, 0),
                "shots_wisdom": wisdom_alloc.get(u, 0),
                "shots_adapt": adapt_alloc.get(u, 0),
                "shots_round_total": budget[u],
                "shots_cumulative": total_shots_used[u],
                "new_dets_this_round": new_dets_by_uid[u],
                "seen_count": len(info[u]["seen"]),
                "active": int(u in act_set),
                "admission_score": admission_scores[u][sector_admission_scorer] if u in admission_scores else None,
                **{f"admission_{name}": admission_scores.get(u, {}).get(name) for name in ADMISSION_DIAGNOSTICS},
            })
        for u, candidate_scores in admission_scores.items():
            if u not in info:       # only without a pool: with one every scored candidate is a state
                round_history.append({
                    "round": r + 1, "uid": u, "score": None, "shots_explore": 0, "shots_wisdom": 0, "shots_adapt": 0,
                    "shots_round_total": 0, "shots_cumulative": 0, "new_dets_this_round": 0, "seen_count": 0, "active": 0,
                    "admission_score": candidate_scores[sector_admission_scorer],
                    **{f"admission_{name}": candidate_scores.get(name) for name in ADMISSION_DIAGNOSTICS},
                })

        # ── intermediate diag (if scorer needs it) ──
        _round_E0: Optional[float] = None
        _round_tol: Optional[float] = None
        if scorer_args.diagonalize_fn is not None and len(unique_sds) > 0:
            # Every round solves to scorer_args.eigensolver_tol (recorded as None for a
            # diagonalize_fn that takes no tol).
            _round_tol = (scorer_args.eigensolver_tol
                          if _accepts_tol(scorer_args.diagonalize_fn) else None)
            try:
                E0, vec_or_info = _call_diagonalize(
                    scorer_args.diagonalize_fn, unique_sds, scorer_args.eigensolver_tol)
                diag_cache['_E0'] = E0
                diag_cache['_vec'] = vec_or_info
                _round_E0 = E0
                print(f"     E0 = {E0:.8f} Ha")
            except SpinTargetingError:
                raise
            except Exception as e:
                # The previous round's ground state no longer matches the (grown) bag,
                # and the scorers index its coefficients by bag position: drop it, so
                # next round's adaptation falls back to uniform instead.
                diag_cache.clear()
                print(f"     diag hiccup: {e}")
        # outside the try: an error of the callback must stop the run, not pass for a diag hiccup (which changes the
        # next round's allocation)
        if on_round_ground_state is not None and _round_E0 is not None:
            on_round_ground_state(round=r + 1, energy=_round_E0, eigensolver_tol=_round_tol, bag=unique_sds,
                                  coefficients=diag_cache['_vec'], enrichment_only_decimals=enrichment_only_decimals,
                                  active_uids=act_uids, shots=[budget[u] for u in act_uids])

        round_summary.append({
            "round": r + 1,
            "n_active": n_active,
            "active_sectors": "-".join(str(x) for x in sorted(active_sectors)) if active_sectors is not None else "",
            "new_this_round": new_this_round,
            "enriched_this_round": enriched_this_round,
            "cumulative_unique_dets": len(unique_sds),
            "E0": _round_E0,
            "diag_tol": _round_tol,
            "n_admitted": len(act_uids),
            "n_candidates": len(admission_scores),
            "n_newly_admitted": n_newly_admitted,
            # the rebuild's own summary fields (Psi0ReferencedUcsfBuilder.SUMMARY_FIELDS); main.write_round_summary leaves
            # a round without a rebuild empty in those columns
            **{f"rebuild_{k}": v for k, v in rebuild_summary.items()},
        })

    print(f"\n{'='*60}")
    print(f"  DONE -- {len(unique_sds)} unique determinants collected")
    print(f"{'='*60}\n")
    return unique_sds, total_shots_used, round_history, round_summary


# ══════════════════════════════════════════════════════════════════════════════
#  SCORERS
# ══════════════════════════════════════════════════════════════════════════════

# ── shared helpers ───────────────────────────────────────────────────────────
#
# A cached <d|H|d> lookup (oracle EN and deflated-LOO scorers) and the
# vectorized-pruned <d|H|psi_0> coupling against the discovered-SD bag
# (oracle EN scorer).

def _make_hdiag_cache(args: ReoptScorerArgs) -> Callable[[np.ndarray, int], float]:
    """Return a cached <d|H|d> lookup, keyed by det_decimal.

    <d|H|d> depends only on the determinant, so the cache is shared across
    every round and every state scored by the closure that owns it.
    """
    cache: Dict[int, float] = {}

    def cached_hdiag(occ_vec: np.ndarray, det_decimal: int) -> float:
        if det_decimal not in cache:
            cache[det_decimal] = Helm_between_SDs(
                args.Enuc, args.obt, args.tbt,
                occ_vec, occ_vec, lrdm=False)
        return cache[det_decimal]

    return cached_hdiag


def _h_coupling_to_bag(
    args: ReoptScorerArgs,
    candidate_occ: np.ndarray,
    psi0: InterleavedDeterminantVector,
    coeff_floor: float,
) -> float:
    """<d|H|psi_0> = sum_{d' in bag} c_{d'} <d|H|d'>, vectorized-pruned.

    A <=2-body Hamiltonian has an EXACT zero matrix element between any two
    determinants that differ in more than 4 spin-orbitals (Slater-Condon
    rules — one/two-body terms move at most 2 electrons, i.e. flip at most
    2/4 occupation-vector positions), and bag SDs with negligible
    ground-state weight contribute negligibly regardless. Both checks run as
    batched numpy ops over the whole bag per candidate instead of a
    per-element Python loop, so Helm_between_SDs (the expensive, branchy
    scalar routine) is only called for the — typically tiny — surviving
    subset. The connectivity filter is exact; the coefficient cutoff
    (coeff_floor, normally COEFF_CUTOFF) is a truncation.  psi0 is an
    InterleavedDeterminantVector (the Helm_between_SDs phase convention), the
    only form accepted.
    """
    if not isinstance(psi0, InterleavedDeterminantVector):
        raise TypeError(f"psi0 must be an InterleavedDeterminantVector, got {type(psi0).__name__}")
    bag_occ_matrix, gs_coeffs = psi0.occupations, psi0.coefficients
    coeff_mask = np.abs(gs_coeffs) >= coeff_floor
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


# ── sector admission: which never-funded states join the active set ─────────
#
# The admission scores of Izmaylov's adaptive subspace expansion (2026-10-10 note). A state's open-shell pattern
# is a sector (the joint eigenspace of the local parities Z_{p,alpha} Z_{p,beta}); the UCSF is the fixed candidate
# state in it. Neither score sees a sampling probability: they rank sectors against psi_0, while the allocation
# scorer decides where the shots of the admitted ones go.

class DeterminantInBagError(ValueError):
    """pyci_coupling_to_bag: a requested determinant is in the bag, or repeated."""


def pyci_coupling_to_bag(occupations: np.ndarray, bag_occupations: np.ndarray, psi0: np.ndarray, fcidump_path: str,
                         nelec: int) -> np.ndarray:
    """<d|H|psi_0> in PyCI's phase convention for every row d of ``occupations`` (interleaved occupation vectors, none in
    the bag, distinct), ``psi0`` as the PyCI diagonalizer returns it, in bag order. One PyCI sparse operator: its rows are
    the smaller of the bag and the requested determinants, its columns both, and the result is read from the off-diagonal
    block (transposed when the rows are the bag; H is real symmetric). Raises ValueError on a requested determinant in the
    bag or a repeated one."""
    import pyci

    occupations, bag_occupations = list(occupations), list(bag_occupations)
    ham = _pyci_hamiltonian(fcidump_path)
    # the smaller side are the rows: PyCI builds every row's couplings to every column, the rows' own block included
    rows_are_bag = len(bag_occupations) <= len(occupations)
    wfn = pyci.fullci_wfn(ham.nbasis, nelec // 2, nelec - nelec // 2)
    for occ in (bag_occupations + occupations if rows_are_bag else occupations + bag_occupations):
        wfn.add_det(list(_spinorb_to_ab(occ)))
    if len(wfn) != len(bag_occupations) + len(occupations):
        raise DeterminantInBagError("a requested determinant is in the bag, or repeated")
    n_rows = len(bag_occupations) if rows_are_bag else len(occupations)
    # symmetric=False is required: PyCI 0.6 defaults to storing only the lower triangle, which would drop every
    # row x later-column element here
    op = pyci.sparse_op(ham, wfn, nrow=n_rows, ncol=len(wfn), symmetric=False)
    block = sparse.csr_matrix((op.data(), op.indices(), op.indptr()), shape=op.shape)[:, n_rows:]
    psi0 = np.asarray(psi0, dtype=float)
    return block.T @ psi0 if rows_are_bag else block @ psi0


def ucsf_support_residuals(states: List[Any], bag: List[Any], psi0: np.ndarray, fcidump_path: str,
                           nelec: int) -> List[np.ndarray]:
    """r(d) = <d|H|psi_0> for every determinant d of every state's support (interleaved phase convention, the UCSF
    coefficients' own), one array per state in support order (pyci_coupling_to_bag). ``psi0`` as the PyCI diagonalizer
    returns it.
    A support determinant already in the bag is an error: r would then not be the support's part of (H - E_0)|psi_0>."""
    if not states:
        return []
    supports = [np.asarray(state[0]) for state in states]
    support_occupations = np.concatenate(supports)
    try:
        residual = pyci_coupling_to_bag(support_occupations, [sd[0][0] for sd in bag], psi0, fcidump_path, nelec)
    except DeterminantInBagError as error:
        raise ValueError("a candidate state shares a determinant with the bag (or with another candidate)") from error
    # H_interleaved = D H_pyci D and psi0_interleaved = D psi0, so r_interleaved = D (H_pyci psi0)
    residual = pyci_to_interleaved_phase(support_occupations) * residual
    return np.split(residual, np.cumsum([len(support) for support in supports])[:-1])


class ResidualOutsideBag(NamedTuple):
    """residual_outside_bag's result. ``decimals`` (utilcsf.occupation_decimals), ``sectors`` (open-shell bit masks,
    open_shell_masks) and ``residual`` (r_D, Ha, interleaved phase convention: the UCSF coefficients' own) run over the
    determinants D outside the bag that H connects to psi_0; ``residual_of`` maps a decimal to its r_D; ``bag_decimals``
    are the bag's."""
    decimals: np.ndarray
    sectors: np.ndarray
    residual: np.ndarray
    residual_of: Dict[int, float]
    bag_decimals: Set[int]


RESIDUAL_ROWS_PER_OPERATOR = 4096      # bag determinants per PyCI operator in residual_outside_bag
RESIDUAL_DETERMINANTS_PER_PASS = 1 << 18      # generated determinants whose occupations are expanded at a time there


def residual_outside_bag(bag: List[Any], psi0: np.ndarray, fcidump_path: str, nelec: int,
                         orbital_window: Optional[Tuple[int, int]] = None,
                         rows_per_operator: Optional[int] = RESIDUAL_ROWS_PER_OPERATOR) -> ResidualOutsideBag:
    """r_D = <D|H|psi_0> = sum_{I in bag} H_DI c_I on every determinant D outside the bag that a single or double
    excitation of a bag determinant reaches; every other determinant outside the bag has r_D = 0 exactly. The sum over the
    bag is signed, so contributions to one D can cancel (a sum of (H_DI c_I)^2 would be another quantity). ``psi0`` as the
    PyCI diagonalizer returns it, in bag order.

    The destinations are generated from the bag (pyci.add_hci at eps = 0 appends every D with a nonzero H_DI c_I), then
    the sparse operator bag x generated is applied to psi_0. No list of the determinant space, of a sector or of a state
    is read: for a bag of D determinants of N electrons in n orbitals at most O(D N^2 n^2) destinations.

    ``rows_per_operator``: the operator is built for that many bag determinants at a time, so the memory held is one
    block's and not the whole bag's (9.7 GB for 64,000 determinants of N2 (10e,14o); bug ledger O-43). The result does not
    depend on it, to the last bit: every r_D is accumulated over the bag in bag order whatever the blocks are, by the same
    compiled loop one operator over the whole bag (``None``) runs.

    ``orbital_window`` (lowest, highest): keep only the determinants of that window, i.e. with every orbital below it doubly
    occupied and every orbital above it empty. H also reaches determinants outside the window (a core pair excited, a pair
    placed above it); they carry the open-shell pattern of a sector of the window without being determinants any of its
    states can hold, so a run confined to a window must not count them in that sector's D_res."""
    import pyci
    from scipy.sparse import _sparsetools

    ham = _pyci_hamiltonian(fcidump_path)
    if ham.nbasis > 64:
        raise ValueError(f"alpha/beta bitstrings of one word hold at most 64 spatial orbitals, got {ham.nbasis}")
    bag_occupations = np.array([sd[0][0] for sd in bag])
    n_up, n_dn = nelec // 2, nelec - nelec // 2
    wfn = pyci.fullci_wfn(ham.nbasis, n_up, n_dn)
    for occ in bag_occupations:
        wfn.add_det(list(_spinorb_to_ab(occ)))
    n_bag = len(wfn)
    if n_bag != len(bag_occupations):
        raise ValueError("the bag lists a determinant twice")
    psi0 = np.ascontiguousarray(psi0, dtype=float)
    if len(psi0) != n_bag:
        raise ValueError(f"bag length ({n_bag}) != ground-state vector length ({len(psi0)}): stale ground state")
    pyci.add_hci(ham, wfn, psi0, eps=0.0)
    determinants = wfn.to_det_array()                                # the bag, then the generated determinants
    del wfn
    strings = determinants[n_bag:, :, 0]                             # (generated, alpha/beta) bit strings
    values = np.zeros(len(strings))                                  # sum_I H_DI c_I, PyCI's phase convention
    rows = rows_per_operator or max(n_bag, 1)
    for first in range(0, n_bag, rows):
        last = min(first + rows, n_bag)
        # PyCI's operator takes its rows from the front of a wave function: the block, then every generated determinant
        block = pyci.fullci_wfn(ham.nbasis, n_up, n_dn, np.concatenate([determinants[first:last], determinants[n_bag:]]))
        # symmetric=False: PyCI 0.6 would otherwise store only the lower triangle (see pyci_coupling_to_bag)
        op = pyci.sparse_op(ham, block, nrow=last - first, ncol=len(block), symmetric=False)
        data, destination, row_start = op.data(), op.indices() - (last - first), op.indptr()
        del op, block
        kept = np.flatnonzero(destination >= 0)                      # not the couplings inside the block
        # values[D] += H_ID c_I, one bag determinant I after another: what (operator over the whole bag).T @ psi0 does, in
        # SciPy's own loop (a product of each block added afterwards would round differently and depend on the blocks)
        _sparsetools.csc_matvec(len(values), last - first, np.searchsorted(kept, row_start).astype(np.int64),
                                destination[kept].astype(np.int64), np.ascontiguousarray(data[kept], dtype=float),
                                np.ascontiguousarray(psi0[first:last]), values)
    orbitals = np.arange(ham.nbasis, dtype=np.uint64)
    passes = []          # (decimals, sectors, residual) of a slice of the generated determinants: the occupation matrix of
    for first in range(0, max(len(strings), 1), RESIDUAL_DETERMINANTS_PER_PASS):      # millions of them would be gigabytes
        part = strings[first:first + RESIDUAL_DETERMINANTS_PER_PASS]
        occupations = np.zeros((len(part), 2 * ham.nbasis), dtype=np.int8)
        occupations[:, 0::2] = (part[:, :1] >> orbitals) & np.uint64(1)
        occupations[:, 1::2] = (part[:, 1:] >> orbitals) & np.uint64(1)
        # H_interleaved = D H_pyci D and psi0_interleaved = D psi0, so r_interleaved = D (H_pyci psi0) (ucsf_support_residuals)
        residual = pyci_to_interleaved_phase(occupations) * values[first:first + RESIDUAL_DETERMINANTS_PER_PASS]
        if orbital_window is not None:
            lowest, highest = orbital_window
            inside = occupations[:, :2 * lowest].all(axis=1) & ~occupations[:, 2 * (highest + 1):].any(axis=1)
            occupations, residual = occupations[inside], residual[inside]
        passes.append((occupation_decimals(occupations), open_shell_masks(occupations), residual))
    decimals, sectors, residual = (np.concatenate(column) for column in zip(*passes))
    return ResidualOutsideBag(decimals=decimals, sectors=sectors, residual=residual,
                              residual_of=dict(zip(decimals.tolist(), residual.tolist())),
                              bag_decimals=set(occupation_decimals(bag_occupations).tolist()))


def sector_residual_norms(outside: ResidualOutsideBag) -> Dict[int, float]:
    """{open-shell bit mask: sum of r_D^2 over the sector's determinants outside the bag} (Ha^2): D_res of every sector H
    connects to psi_0 (support_residual_norm on the sector's whole M_s = 0 determinant set; note Eq. 11)."""
    sectors, inverse = np.unique(outside.sectors, return_inverse=True)
    return dict(zip(sectors.tolist(), np.bincount(inverse, weights=outside.residual ** 2, minlength=len(sectors)).tolist()))


def round_residual_outside_bag(args: ReoptScorerArgs, bag: List[Any], E0: float, psi0: np.ndarray) -> ResidualOutsideBag:
    """residual_outside_bag for this bag and psi_0, computed once: a round's admission and the exact PT allocation scorer (its
    call for every active state) read the same result, kept in ``args.residual_of_round``. The residual_norm and en_config
    scorers do not read it (ucsf_support_residuals)."""
    key = (len(bag), float(E0), np.asarray(psi0, dtype=float).tobytes())
    if args.residual_of_round.get("key") != key:
        args.residual_of_round.update(key=key, value=residual_outside_bag(bag, psi0, args.fcidump_path, args.nelec,
                                                                           args.orbital_window))
    return args.residual_of_round["value"]


def support_residuals_outside_bag(states: List[Any], outside: ResidualOutsideBag) -> List[np.ndarray]:
    """ucsf_support_residuals' result (r(d) for every determinant d of every state's support, one array per state in
    support order) read from residual_outside_bag's: 0 where H does not connect d to psi_0. A support determinant in the
    bag is the same error."""
    residuals = []
    for state in states:
        decimals = occupation_decimals(np.asarray(state[0])).tolist()      # from the occupations: the key residual_of uses
        if not outside.bag_decimals.isdisjoint(decimals):
            raise ValueError("a candidate state shares a determinant with the bag")
        residuals.append(np.array([outside.residual_of.get(d, 0.0) for d in decimals]))
    return residuals


@lru_cache(maxsize=4)
def _pyci_hamiltonian(fcidump_path: str) -> Any:
    import pyci
    return pyci.hamiltonian(fcidump_path)


def support_residual_norm(residual: np.ndarray, coefficients: np.ndarray, diagonal_energy: float, E0: float) -> float:
    """D_res = ||r||^2 over the UCSF's support (Ha^2), every determinant weighted alike whatever its amplitude. When the
    support is its open-shell pattern's whole M_s = 0 determinant set, this is note Eq. 11 for the whole local-seniority
    sector, every total S included. ||r|| is half the steepest energy slope dE/dtheta any unit-norm state on the
    support could give; not an energy."""
    return float(residual @ residual)


def two_state_lowering(v2: float, gap: float) -> float:
    """(sqrt(gap^2 + 4 v2) - gap) / 2 (note Eq. 19) for a squared coupling ``v2`` and gap = eps - E_0, written as
    2 v2 / (sqrt(gap^2 + 4 v2) + gap) for gap > 0, where the difference form cancels."""
    root = float(np.sqrt(gap * gap + 4.0 * v2))
    return 2.0 * v2 / (root + gap) if gap > 0 else (root - gap) / 2.0


def two_state_energy_lowering(residual: np.ndarray, coefficients: np.ndarray, diagonal_energy: float, E0: float) -> float:
    """D_2state = (sqrt(gap^2 + 4 v^2) - gap) / 2 (Ha; note Eq. 19): the exact energy decrease from adding the UCSF to
    psi_0 alone, with v = <U|H|psi_0> and gap = <U|H|U> - E_0. Adding its whole support to the bag lowers E_0 at least
    this much; sampling adds only part of the support, which carries no such bound."""
    v = float(coefficients @ residual)
    return two_state_lowering(v * v, diagonal_energy - E0)


SECTOR_ADMISSION_SCORERS: Dict[str, Callable[[np.ndarray, np.ndarray, float, float], float]] = {
    "support_residual_norm": support_residual_norm,
    "two_state_energy_lowering": two_state_energy_lowering,
}
# Each scorer's token in main.py's export file names: the note's symbol, since the long name would push the names past the
# 255-character file-name limit (sqdlab/registry.py maps the tokens back).
SECTOR_ADMISSION_FILE_TOKENS = {"support_residual_norm": "Dres", "two_state_energy_lowering": "D2state"}


def open_shell_masks(occ_matrix: np.ndarray) -> np.ndarray:
    """Bit p set where spatial orbital p is singly occupied, one int64 per row of interleaved occupation vectors."""
    occ = np.asarray(occ_matrix).astype(np.int8)
    open_shells = occ[:, 0::2] != occ[:, 1::2]
    if open_shells.shape[1] > 63:
        raise ValueError(f"open-shell bit masks hold at most 63 spatial orbitals, got {open_shells.shape[1]}")
    return open_shells.astype(np.int64) @ (np.int64(1) << np.arange(open_shells.shape[1], dtype=np.int64))


def connected_to_psi0(candidate_masks: np.ndarray, bag_occ_matrix: np.ndarray, psi0: np.ndarray) -> np.ndarray:
    """Which candidates H can connect to psi_0: their open-shell pattern differs in at most 4 orbitals from that of a
    bag determinant with |c| >= COEFF_CUTOFF (a double excitation moves two electrons, changing at most 4 orbitals
    between open and closed). Every candidate it drops has r = 0 up to the bag coefficients below the cutoff."""
    sources = np.unique(open_shell_masks(bag_occ_matrix[np.abs(psi0) >= COEFF_CUTOFF]))
    connected = np.zeros(len(candidate_masks), dtype=bool)
    for source in sources:
        connected |= np.bitwise_count(candidate_masks ^ source) <= 4
    return connected


def capture_fraction(residual: np.ndarray, coefficients: np.ndarray, diagonal_energy: float, E0: float) -> float:
    """f = v^2 / ||r||^2 (note Eq. 15): how much of the support's residual the UCSF captures (NaN without a residual).
    A sector with a large ||r||^2 but a small f matters, but the UCSF is a poor state for it."""
    norm = float(residual @ residual)
    return float(coefficients @ residual) ** 2 / norm if norm > 0 else float("nan")


# Recorded for every scored candidate, whichever score gates admission.
ADMISSION_DIAGNOSTICS: Dict[str, Callable[[np.ndarray, np.ndarray, float, float], float]] = {
    **SECTOR_ADMISSION_SCORERS, "capture_fraction": capture_fraction}


def _connected_candidates(candidates: List[str], open_shell_mask_by_uid: Dict[str, int], bag: List[Any],
                          psi0: np.ndarray) -> List[str]:
    """The candidates H connects to psi_0 (connected_to_psi0), in order."""
    if not candidates:
        return []
    connected = connected_to_psi0(np.array([open_shell_mask_by_uid[u] for u in candidates], dtype=np.int64),
                                  np.array([sd[0][0] for sd in bag]), psi0)
    return list(itertools.compress(candidates, connected))


def _score_admission_candidates(scored: List[str], state_by_uid: Dict[str, Any], bag: List[Any], E0: float, psi0: np.ndarray,
                                args: ReoptScorerArgs, ucsf_diagonal_energy_by_uid: Dict[str, float]) -> Dict[str, Dict[str, float]]:
    """Both admission scores and the capture fraction (ADMISSION_DIAGNOSTICS) of the candidates ``scored`` (those H connects
    to psi_0, the previous round's ground state; _connected_candidates), keyed by uid."""
    if not scored:
        return {}
    residuals = support_residuals_outside_bag([state_by_uid[u] for u in scored],
                                              round_residual_outside_bag(args, bag, E0, psi0))
    return {uid: {name: score(residual, np.asarray(state_by_uid[uid][2], dtype=float), ucsf_diagonal_energy_by_uid[uid], E0)
                  for name, score in ADMISSION_DIAGNOSTICS.items()}
            for uid, residual in zip(scored, residuals)}


def _admit_candidates(candidates: List[str], open_shell_mask_by_uid: Dict[str, int], bag: List[Any], E0: float,
                      psi0: np.ndarray, args: ReoptScorerArgs, sector_admission_scorer: str, sector_admission_threshold: float,
                      info: Dict[str, dict], state_by_uid: Dict[str, Any], ucsf_diagonal_energy_by_uid: Dict[str, float],
                      rebuild_candidates_fn: Optional[Callable[..., Any]], rebuild_admitted_only: bool
                      ) -> Tuple[List[str], Dict[str, Dict[str, float]], Dict[str, Any]]:
    """One admission round of adaptive_sample: (newly admitted uids, the scores of the connected candidates, the rebuild's
    summary or {}). The candidates H connects to psi_0 are rebuilt by rebuild_candidates_fn (all of them before scoring,
    or with rebuild_admitted_only the admitted ones after it, scored again), in place in info, state_by_uid and
    ucsf_diagonal_energy_by_uid."""
    connected = _connected_candidates(candidates, open_shell_mask_by_uid, bag, psi0)

    def rebuild(uids: List[str]) -> Dict[str, Any]:
        if rebuild_candidates_fn is None or not uids:
            return {}
        rebuilt_states, rebuilt_energies, summary = rebuild_candidates_fn(uids, bag, E0, psi0)
        for u, new_state in rebuilt_states.items():
            _replace_state(info[u], new_state, u)
            state_by_uid[u] = new_state
            ucsf_diagonal_energy_by_uid[u] = rebuilt_energies[u]
        return summary

    def score(uids: List[str]) -> Dict[str, Dict[str, float]]:
        return _score_admission_candidates(uids, state_by_uid, bag, E0, psi0, args, ucsf_diagonal_energy_by_uid)

    rebuild_summary = {} if rebuild_admitted_only else rebuild(connected)
    admission_scores = score(connected)
    newly = [u for u, s in admission_scores.items() if s[sector_admission_scorer] > sector_admission_threshold]
    if rebuild_admitted_only:
        rebuild_summary = rebuild(newly)
        admission_scores.update(score(newly))
    return newly, admission_scores, rebuild_summary


# ── EN scorer (oracle): Epstein-Nesbet perturbative energy lowering ─────────

def make_uniform_scorer() -> ScorerFn:
    """Constant score: the scorer-driven pool is spread evenly over the active states (the sector-growth arm without a scorer)."""
    return lambda snap, ctx: 1.0


def make_en_scorer(args: ReoptScorerArgs) -> ScorerFn:
    """
    à la factory design pattern
    Epstein–Nesbet perturbative score for a state alpha:

        en_correction_i = |<d_i|H|psi_0>|^2 / (<d_i|H|d_i> - E_0)
        score_alpha     = sum_{unseen i} en_correction_i * sampling_prob_i

    Candidates are the state's own unseen determinants. State supports are disjoint
    by construction, so no candidate is already in the bag S (EN assumes i is outside
    S; a determinant in S would score E_0^2 c_i^2 / (h_ii - E_0)). Candidates with
    <d_i|H|d_i> - E_0 < DIV_GUARD are skipped: EN is undefined there (see the inline
    comment on intruders).

    Requires ctx.ground_state_energy and ctx.ground_state_vector to be populated
    (i.e. a diagonalize_fn must be provided in ReoptScorerArgs so that the first
    partial diagonalization runs at the end of round 0).

    h_coupling = <d_i|H|psi_0> is read from the round's residual_outside_bag (H|psi_0> on the single and double
    excitations of the bag, one PyCI operator per round, shared with admission): a candidate that result does not list
    has no coupling. Until 2026-11-17 it was a sum of Helm_between_SDs elements over the bag for every candidate
    (_h_coupling_to_bag, with bag coefficients below COEFF_CUTOFF dropped); the scores agree to round-off
    (88,009 recorded scores of 10-orbital runs: at most 5.2e-16 Ha apart outside the denominator guard's regime).
    Only h_coupling^2 enters, so the phase convention of the residual does not matter here.
    """
    if not args.fcidump_path or not args.nelec:
        raise ValueError("make_en_scorer needs args.fcidump_path and args.nelec: H|psi_0> is a PyCI operator")
    _cached_hdiag = _make_hdiag_cache(args)
    # one row per scored state (main.py writes them next to the round history); bookkeeping only, the scores are unchanged
    diagnostics: List[Dict[str, Any]] = []

    def scorer(snap: StateSnapshot, ctx: GlobalContext) -> float:

        if ctx.ground_state_energy is None or ctx.ground_state_vector is None:
            raise ValueError("EN scorer requires ground state energy and vector in context")

        ground_state_energy: float = ctx.ground_state_energy
        # ctx.ground_state_vector is owned by diag_cache (and is the diagonalizer's
        # warm-start seed), so it is never mutated.
        raw_gs_coeffs: np.ndarray = np.asarray(ctx.ground_state_vector, dtype=float)

        # <d|H|psi_0> for every determinant outside the bag that H connects to psi_0, computed once per round and shared
        # with admission (residual_outside_bag); a candidate it does not list has no coupling. It raises on a ground
        # state that is stale relative to the bag.
        outside = round_residual_outside_bag(args, ctx.all_discovered_sds, ground_state_energy, raw_gs_coeffs)
        residual_keys = occupation_decimals(np.asarray(snap.det_arrays)).tolist()      # the key residual_of uses

        total_en_gain = 0.0
        n_candidates = 0
        n_skipped_by_guard = 0   # candidates with h_dd - E_0 < DIV_GUARD: dropped (bug ledger O-22 under singlet targeting)
        # Spin partners adaptive_sample's enrich_list_fn put in the bag: already in
        # the subspace, so not candidates (empty without enrichment).
        enrichment_only = ctx.extra.get('enrichment_only_decimals', ()) if ctx.extra else ()

        for det_idx, candidate_decimal in enumerate(snap.det_decimals):
            if candidate_decimal in snap.seen_indices or candidate_decimal in enrichment_only:
                continue
            sampling_prob = float(snap.probabilities[det_idx]) if args.explicit_access_to_qsense_amplitudes else 1.0
            if sampling_prob < args.p_min:
                continue

            candidate_occ_vec = snap.det_arrays[det_idx]

            # EN denominator guard.  For an UNSEEN candidate, h_dd <= E_0 is
            # physically possible: a low-lying determinant the partial-CI bag
            # does not contain yet (an intruder).  EN is undefined there, so the
            # candidate is skipped -- which scores it 0 exactly when it would
            # lower the energy most -- and just above the guard V^2/D is
            # unbounded.  The 2x2 form sqrt((D/2)^2 + V^2) - D/2 is finite for
            # any sign of D and reduces to V^2/D for D >> |V|; it is
            # deliberately NOT used yet (it would change the oracle's values vs
            # every past run).  See docs/adaptive_scorer_gauge_and_floors.md.
            en_denominator = _cached_hdiag(candidate_occ_vec, candidate_decimal) - ground_state_energy
            n_candidates += 1
            if en_denominator < DIV_GUARD:
                n_skipped_by_guard += 1
                continue

            # h_coupling = <d_i|H|psi_0> = sum_{d in bag} gs_coeff_d * <d_i|H|d>
            h_coupling = outside.residual_of.get(residual_keys[det_idx], 0.0)

            en_correction = (h_coupling ** 2) / en_denominator
            total_en_gain += en_correction * sampling_prob

        diagnostics.append({"round": ctx.round_number + 1, "uid": snap.uid, "candidates": n_candidates,
                            "skipped_by_guard": n_skipped_by_guard, "score": total_en_gain})
        return total_en_gain

    scorer.diagnostics = diagnostics
    return scorer

# ══════════════════════════════════════════════════════════════════════════════
#  Configuration EN and residual norm: allocation scorers for spin-pure psi_0
# ══════════════════════════════════════════════════════════════════════════════
#
# Under --enforce_spin_symmetry psi_0 is the bag's lowest SINGLET, which need not be its lowest root, so make_en_scorer's
# determinant denominator h_dd - E_0 can go negative for a reason that is spin, not energy (bug ledger O-22). An
# open-shell M_s = 0 determinant mixes total spins and its diagonal sits below the singlet psi_0 can couple to (two open
# shells: h_dd = E_singlet - K_ij). H|psi_0> has psi_0's spin, and so does its part on any one spatial configuration (S^2
# only moves spins inside singly occupied orbitals; it never changes which spatial orbitals are occupied), so the
# denominator that matches the numerator is the energy of that residual direction, not a determinant's.
#
#   en_config      per unseen spatial configuration P: r_P = <d|H|psi_0> on P's determinants,
#                  eps_P = r_P.H_PP.r_P / |r_P|^2, D_P = (sqrt(gap^2 + 4|r_P|^2) - gap)/2 with gap = eps_P - E_0
#                  (Izmaylov's note Eq. 19 with the sector a spatial configuration and the candidate its normalised residual,
#                  capture fraction 1). D_P >= 0 for either sign of the gap; for a large gap it is |r_P|^2/gap (EN with a
#                  spin-adapted denominator); when psi_0 is the bag's lowest state of its spin it is a lower bound on the drop
#                  of that spin's lowest energy from adding P to the bag. A closed-shell P is one determinant (eps_P = h_dd).
#                  Needs whole configurations (spin completion between rounds): one partly in the bag is an error.
#                  Configurations whose |r_P|^2 is below COUPLING2_FLOOR (eigensolver noise) score 0: the Rayleigh
#                  quotient of a noise vector is meaningless.
#                  Below E_0 (gap < 0) D_P -> |gap| as |r_P|^2 -> 0: a weakly coupled configuration whose residual
#                  direction lies below E_0 scores about its depth, not its coupling, and the score jumps from 0 to about
#                  |gap| at the floor. The floor is fixed, not tied to --eigensolver_tol: on an N2 10o singlet spin-trap bag
#                  such configurations held 41% of the total score at tol 1e-8 and 81% at 1e-6, where the residual
#                  direction is spin-contaminated and D_P exceeded the exact drop once (by 1 mHa). Seen only in the
#                  Fe2S2 {0} stress test (bug ledger O-22).
#   residual_norm  sum over the state's unseen determinants of r_d^2 (Ha^2): make_en_scorer's numerator without its
#                  denominator (the note's D_res on the unseen support). Sign- and spin-safe, blind to the gap.
# With explicit amplitude access both weight by sampling probability (en_config: a configuration's summed probability, since
# one draw brings it all in), else uniformly. r for every active state is computed once per round in one PyCI operator
# (ucsf_support_residuals): their own pass over the bag and every active state's unseen determinants, not the round's
# residual_outside_bag that admission and exact PT read (same numbers, a second H|psi_0> per round; bug ledger O-42,
# finding 4). One diagnostics row per scored state: scorer.diagnostics.

COUPLING2_FLOOR = 1e-16   # Ha^2: |r_P|^2 below this is treated as no coupling by make_en_config_scorer


def spatial_configuration_groups(occ_matrix: np.ndarray) -> List[np.ndarray]:
    """Row indices of ``occ_matrix`` (interleaved occupation vectors) grouped by spatial occupation, in first-seen order."""
    occ = np.asarray(occ_matrix).astype(np.int8)
    spatial = occ[:, 0::2] + occ[:, 1::2]
    groups: Dict[bytes, List[int]] = {}
    for i, row in enumerate(spatial):
        groups.setdefault(row.tobytes(), []).append(i)
    return [np.array(rows, dtype=np.int64) for rows in groups.values()]


def configuration_hamiltonian_blocks(det_arrays: List[np.ndarray], fcidump_path: str,
                                     nelec: int) -> List[Tuple[np.ndarray, np.ndarray]]:
    """[(rows, H_PP)] for every spatial configuration P among ``det_arrays``: the row indices of P's determinants and the
    dense Hamiltonian on them in the Helm_between_SDs (interleaved) phase convention, core energy on the diagonal -- the
    conventions of E_0 and of ucsf_support_residuals' r."""
    import pyci

    ham = _pyci_hamiltonian(fcidump_path)
    occ_matrix = np.asarray([np.asarray(d) for d in det_arrays])
    blocks = []
    for rows in spatial_configuration_groups(occ_matrix):
        wfn = pyci.fullci_wfn(ham.nbasis, nelec // 2, nelec - nelec // 2)
        for i in rows:
            wfn.add_det(list(_spinorb_to_ab(occ_matrix[i])))
        n = len(rows)
        if len(wfn) != n:
            raise ValueError("a spatial configuration lists a determinant twice")
        op = pyci.sparse_op(ham, wfn, nrow=n, ncol=n, symmetric=False)
        block = sparse.csr_matrix((op.data(), op.indices(), op.indptr()), shape=op.shape).toarray()
        phase = pyci_to_interleaved_phase(occ_matrix[rows])
        blocks.append((rows, phase[:, None] * block * phase[None, :] + ham.ecore * np.eye(n)))
    return blocks


def _make_unseen_residuals(args: ReoptScorerArgs) -> Callable[[StateSnapshot, GlobalContext], Tuple[np.ndarray, np.ndarray]]:
    """(positions of the state's out-of-bag determinants in its determinant list, r = <d|H|psi_0> on them, interleaved
    convention). A round's first call computes r for every active state (ctx.extra['active_states']) in one PyCI operator;
    later calls of the round read that. A direct call without the active states computes the one state."""
    cache: Dict[str, Any] = {"key": None, "by_uid": {}}

    def fill(states: Dict[str, Any], bag: List[Any], psi0: np.ndarray, in_bag: Set[int]) -> None:
        uids, positions, supports = [], [], []
        for uid, state in states.items():
            pos = np.array([i for i, d in enumerate(state[1]) if int(d) not in in_bag], dtype=np.int64)
            if pos.size == 0:
                cache["by_uid"][uid] = (pos, np.zeros(0))
                continue
            uids.append(uid)
            positions.append(pos)
            supports.append([[state[0][i] for i in pos], [state[1][i] for i in pos], np.zeros(pos.size)])
        for uid, pos, r in zip(uids, positions,
                               ucsf_support_residuals(supports, bag, psi0, args.fcidump_path, args.nelec)):
            cache["by_uid"][uid] = (pos, np.asarray(r, dtype=float))

    def unseen_residuals(snap: StateSnapshot, ctx: GlobalContext) -> Tuple[np.ndarray, np.ndarray]:
        if ctx.ground_state_energy is None or ctx.ground_state_vector is None:
            raise ValueError("this scorer needs the ground state energy and vector in the context")
        bag = list(ctx.all_discovered_sds)
        psi0 = np.asarray(ctx.ground_state_vector, dtype=float)
        if len(bag) != len(psi0):
            raise ValueError(f"bag length ({len(bag)}) != ground-state vector length ({len(psi0)}): stale ground state")
        key = (ctx.round_number, len(bag), float(ctx.ground_state_energy))
        if cache["key"] != key:
            cache["key"], cache["by_uid"] = key, {}
            states = dict((ctx.extra or {}).get("active_states") or {})
            states.setdefault(snap.uid, snap.state)
            fill(states, bag, psi0, ctx.all_discovered_decimals)
        if snap.uid not in cache["by_uid"]:
            fill({snap.uid: snap.state}, bag, psi0, ctx.all_discovered_decimals)
        return cache["by_uid"][snap.uid]

    return unseen_residuals


def make_en_config_scorer(args: ReoptScorerArgs) -> ScorerFn:
    """Configuration EN with the two-state formula (see the section comment): sum over the state's unseen spatial
    configurations P of weight_P * D_P, weight_P = P's summed sampling probability with explicit amplitude access, else 1.
    Requires args.diagonalize_fn (psi_0 every round) and whole configurations in the bag (spin completion between rounds)."""
    if args.diagonalize_fn is None:
        raise ValueError("en_config needs args.diagonalize_fn (E_0 and psi_0 every round)")
    unseen_residuals = _make_unseen_residuals(args)
    # Dense H_PP of every configuration of every state ever scored, kept for the whole run (bag configurations included).
    # About 9 MB at N2 10o; estimated ~7.5 GB at full N2 14o and ~9.4 GB at Fe2S2 22e16o (bug ledger O-22, memory note).
    blocks_by_uid: Dict[str, List[Tuple[np.ndarray, np.ndarray]]] = {}
    diagnostics: List[Dict[str, Any]] = []

    def scorer(snap: StateSnapshot, ctx: GlobalContext) -> float:
        positions, residual = unseen_residuals(snap, ctx)
        E0 = float(ctx.ground_state_energy)
        if snap.uid not in blocks_by_uid:
            blocks_by_uid[snap.uid] = configuration_hamiltonian_blocks(snap.det_arrays, args.fcidump_path, args.nelec)
        r_at = dict(zip(positions.tolist(), residual.tolist()))
        total = 0.0
        n_scored = n_below = n_dets_below = 0
        for rows, block in blocks_by_uid[snap.uid]:
            n_out = sum(1 for i in rows.tolist() if i in r_at)
            if n_out == 0:
                continue
            if n_out != len(rows):
                raise ValueError(f"en_config: a spatial configuration of state {snap.uid} is partly in the bag; the scorer "
                                 "needs whole configurations (--enrich_between_rounds)")
            r = np.array([r_at[i] for i in rows.tolist()])
            v2 = float(r @ r)
            if v2 < COUPLING2_FLOOR:
                continue
            weight = float(np.sum(snap.probabilities[rows])) if args.explicit_access_to_qsense_amplitudes else 1.0
            if args.explicit_access_to_qsense_amplitudes and weight < args.p_min:
                continue
            gap = float(r @ block @ r) / v2 - E0
            total += weight * two_state_lowering(v2, gap)
            n_scored += 1
            n_below += int(gap < 0)
            n_dets_below += int(np.count_nonzero(np.diag(block) - E0 < DIV_GUARD))
        diagnostics.append({"round": ctx.round_number + 1, "uid": snap.uid, "unseen_determinants": int(len(positions)),
                            "configurations_scored": n_scored, "configurations_below_E0": n_below,
                            "determinants_below_E0": n_dets_below, "score": total})
        return total

    scorer.diagnostics = diagnostics
    return scorer


def make_residual_norm_scorer(args: ReoptScorerArgs) -> ScorerFn:
    """Residual norm (see the section comment): sum over the state's unseen determinants of p_d r_d^2 with explicit
    amplitude access (p_d >= args.p_min), else of r_d^2 (Ha^2). Requires args.diagonalize_fn."""
    if args.diagonalize_fn is None:
        raise ValueError("residual_norm needs args.diagonalize_fn (psi_0 every round)")
    unseen_residuals = _make_unseen_residuals(args)
    diagnostics: List[Dict[str, Any]] = []

    def scorer(snap: StateSnapshot, ctx: GlobalContext) -> float:
        positions, residual = unseen_residuals(snap, ctx)
        if args.explicit_access_to_qsense_amplitudes:
            p = np.asarray(snap.probabilities)[positions]
            keep = p >= args.p_min
            total = float(np.sum(p[keep] * residual[keep] ** 2))
        else:
            total = float(residual @ residual)
        diagnostics.append({"round": ctx.round_number + 1, "uid": snap.uid, "unseen_determinants": int(len(positions)),
                            "score": total})
        return total

    scorer.diagnostics = diagnostics
    return scorer


# ══════════════════════════════════════════════════════════════════════════════
#  Oracle-Free EN-Bandit  (SW-UCB tempered, sliding-window)
# ══════════════════════════════════════════════════════════════════════════════
#
# Two variants of the oracle-free Epstein-Nesbet bandit scorer.  Both are
# drop-in replacements for the deprecated single-function make_en_bandit_scorer
# and share the SAME signature as make_en_scorer:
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
#       Per newly-revealed SD d, the energy raise from projecting d out of
#       |psi_0>:  q_d = c_d^2 (h_dd - E_0) / (1 - c_d^2).  This is the deflated
#       EN term sigma_tilde_d^2 / [(1 - c_d^2)(h_dd - E_0)] in closed form:
#       d already sits in S, so (H c)_d = E_0 c_d.  G_hat is the per-shot sum
#       of q_d over d in N_alpha^{(r-1)}.  Cost: 0 extra diagonalisations and
#       no off-diagonal H elements.  Treats the batch additively.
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
    remember_only_the_good_times: bool = False,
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

        if remember_only_the_good_times and shots_this_rnd == 0:
            # If the state was not pulled at all this round, do not record a
            # zero score.  This keeps the sliding window from being polluted by
            # rounds where the state was not sampled, which would otherwise
            # artificially depress its G_bar^{(W)} and n_alpha^{(W)}.
            pass
        else:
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
    remember_only_the_good_times: bool = False, # if true, only give a round a score of 0 if it had SOME shots allocated to it AND it produced no new determinants; if false, any round with no new determinants scores 0, even if it had shots allocated to itccd
) -> ScorerFn:
    """
    Oracle-Free EN-Bandit scorer, Variant 1 -- Deflated leave-one-out.

    For each SD d newly revealed by state alpha last round
    (d in N_alpha^{(r-1)}, hence already in the pooled set S and in the
    ground-state estimate |psi_0^{(r-1)}>):

        c_d = <d|psi_0^{(r-1)}>                                (amplitude already in hand)
        q_d = c_d^2 (h_dd - E_0^{(r-1)}) / (1 - c_d^2)

        G_hat_alpha^{(r-1)} = (1 / n_alpha^{(r-1)}) * sum_{d in N_alpha^{(r-1)}} q_d

    Where q_d comes from.  Write |psi_0> = c_d|d> + |phi_d>.  The deflated EN
    term is

        q_d = sigma_tilde_d^2 / [ (1 - c_d^2) (h_dd - E_0) ],
        sigma_tilde_d = <d|H|psi_0> - c_d h_dd = <d|H|phi_d>,

    i.e. d's coupling to everything in S but itself, with the 1/(1 - c_d^2)
    normalising |phi_d>.  Because d is IN S and psi_0 is the eigenvector of H on
    S, <d|H|psi_0> = E_0 c_d, so sigma_tilde_d = -c_d (h_dd - E_0) and q_d
    collapses to the closed form above.  Equivalently, q_d is the energy raise
    of the normalised deflated state,

        <phi_d|H|phi_d> / <phi_d|phi_d> - E_0 = c_d^2 (h_dd - E_0) / (1 - c_d^2),

    an upper bound on the true leave-one-out lift (re-optimising the remaining
    coefficients can only lower it).  Variant 2 measures the re-optimised
    (block) lift directly.

    The closed form needs only c_d, h_dd and E_0: no off-diagonal H elements, no
    O(|S|) coupling sum, and no dependence on the determinant phase convention
    (only c_d^2 enters).  It differs from the explicit, phase-consistent sum only
    by the eigensolver residual.  An earlier version summed <d|H|psi_0> with
    Helm_between_SDs against pyci's eigenvector, which mixed phase conventions
    and gave a tolerance-independent error in sigma_tilde_d -- see
    docs/adaptive_scorer_gauge_and_floors.md.

    G_hat treats the batch ADDITIVELY (each d scored independently); use
    Variant 2 (make_en_bandit_block_scorer) as the additivity audit.

    Guards:
      * h_dd - E_0 >= 0 is guaranteed by the variational principle (h_dd is a
        Rayleigh quotient on S), so a negative value is solver noise and is
        clamped to 0 -- a sign correction, not a tunable.
      * 1 - c_d^2 < DIV_GUARD means d is numerically the whole wavefunction.
        q_d is then 0/0 (h_dd - E_0 -> 0 as well) and its value is noise, so d
        contributes nothing -- the same policy as Variant 2's empty reduced
        subspace.

    Parameters
    ----------
    args : ReoptScorerArgs
        Must have args.diagonalize_fn wired up -- the bandit needs E_0 and the
        bag coefficients (the ground-state vector) at the start of every round.
    window : int, default 3
        Sliding-window length W (in rounds) for averaging G_hat^{(r')}.
    beta : float, default 1.0
        SW-UCB exploration coefficient.
    """
    if args.diagonalize_fn is None:
        raise ValueError(
            "EN-bandit (deflated LOO) scorer requires args.diagonalize_fn "
            "to be set (needs E_0 and the ground-state vector each round)"
        )

    # <d|H|d> cache shared across every round and state this scorer sees.
    _cached_hdiag = _make_hdiag_cache(args)

    def g_hat_fn(snap: "StateSnapshot", ctx: "GlobalContext",
                 new_dets: Set[int], shots_this_rnd: int) -> float:
        # Nothing new to score -> no evidence this round, recorded as 0. Only the SW-UCB
        # bonus (beta), a prior share, or adaptive_sample's all-scores-zero fallback can
        # give the state shots again (the absorbing-zero mechanism).
        if shots_this_rnd <= 0 or not new_dets:
            return 0.0

        if ctx.ground_state_vector is None:
            raise ValueError(
                "EN-bandit (deflated LOO) scorer requires the ground-state "
                "vector in ctx (set args.diagonalize_fn)"
            )

        E0: float = ctx.ground_state_energy
        # pyci phase convention; only c_d^2 is used below, so no phase fix is needed.
        raw_gs_coeffs: np.ndarray = ctx.ground_state_vector

        # Snapshot the bag as a plain list so any later append to
        # ctx.all_discovered_sds cannot desynchronise it from raw_gs_coeffs.
        bag_sds: List[Any] = list(ctx.all_discovered_sds)
        assert len(bag_sds) == len(raw_gs_coeffs), (
            f"bag length ({len(bag_sds)}) != gs_coeffs length "
            f"({len(raw_gs_coeffs)}); ground-state vector is stale"
        )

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
            if d not in det_dec_to_idx or d not in bag_dec_to_idx:
                # Newly-seen SD outside this state's support, or not in the bag.
                # Neither should happen given how seen_indices and the bag are
                # maintained, but be defensive.
                continue

            c_d = float(raw_gs_coeffs[bag_dec_to_idx[d]])
            deflation_norm = 1.0 - c_d * c_d
            if deflation_norm < DIV_GUARD:
                continue  # d is numerically psi_0: q_d is 0/0 (see docstring)

            h_dd = _cached_hdiag(snap.det_arrays[det_dec_to_idx[d]], d)
            en_denom = max(h_dd - E0, 0.0)  # variational: h_dd >= E0 for d in S

            g_hat_sum += c_d * c_d * en_denom / deflation_norm

        return g_hat_sum / shots_this_rnd  # MC average over the shots spent

    return _make_en_bandit_core(
        args, window=window, beta=beta,
        g_hat_fn=g_hat_fn, name="EN-bandit (deflated LOO)", remember_only_the_good_times=remember_only_the_good_times,
    )


# ── Variant 2: Block leave-out ───────────────────────────────────────────────
 
def make_en_bandit_block_scorer(
    args,                          # ReoptScorerArgs
    *,
    window: int = 3,
    beta: float = 1.0,
    remember_only_the_good_times: bool = False, # if true, only give a round a score of 0 if it had SOME shots allocated to it AND it produced no new determinants; if false, any round with no new determinants scores 0, even if it had shots allocated to it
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
        # No shots / no new SDs -> the reduced set equals the full set, the lift is
        # exactly 0 (same absorbing-zero caveat as en_bandit_loo's g_hat_fn).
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
        E_minus, _ = _call_diagonalize(args.diagonalize_fn, reduced, args.eigensolver_tol)
 
        # Variational bound: removing determinants cannot lower E_0, so
        # E_minus >= E0.  A tolerance-limited solve can return a hair below; that
        # is noise, clamped to 0 (a sign correction, not a tunable floor -- it
        # also keeps adaptive_sample's non-negativity assertion satisfied).
        lift = max(E_minus - E0, 0.0)
 
        return lift / shots_this_rnd
 
    return _make_en_bandit_core(
        args, window=window, beta=beta,
        g_hat_fn=g_hat_fn, name="EN-bandit (block leave-out)",
        remember_only_the_good_times=remember_only_the_good_times,
    )


# ── Variant 3: Good-Turing singleton estimator ───────────────────────────────

def make_en_bandit_loo_goodturing_scorer(
    args,                          # ReoptScorerArgs
    *,
    window: int = 3,
    beta: float = 1.0,
    remember_only_the_good_times: bool = False,
) -> ScorerFn:
    r"""
    Oracle-Free EN-Bandit scorer, Variant 3 -- Good-Turing singleton estimator.

    Variant 1 (make_en_bandit_loo_scorer) scores a round by its newly-revealed
    determinants N_alpha^{(r-1)}.  Because "has this det been seen" is
    monotonic, a round that surfaces nothing new always scores exactly 0, even
    when state alpha's unseen tail is far from exhausted -- the estimator
    cannot tell "nothing left to find" from "just didn't draw anything new
    this particular round".

    This variant replaces the novelty indicator 1[X_d >= 1] with the
    Good-Turing singleton indicator 1[X_d == 1], counted over ALL cumulative
    draws from state alpha (StateSnapshot.draw_counts), not just this round's
    batch:

        F1_alpha            = { d : draw_counts[d] == 1 }   (singletons)
        G_hat_alpha^{(r-1)} = (1 / n_alpha_cumulative) * sum_{d in F1_alpha} q_d^LOO

    with n_alpha_cumulative = snap.samples_drawn (total shots ever fired at
    alpha) and the same closed-form deflated leave-one-out term as Variant 1,
    q_d = c_d^2 (h_dd - E_0) / (1 - c_d^2).  A determinant drawn exactly once
    sits at the boundary of the sample -- Good-Turing evidence that there is
    more of the distribution's mass still unseen; a determinant drawn many
    times is "worked out" and stops contributing.  Because F1_alpha is a
    property of the whole draw history rather than of this round's batch, a
    round with zero new determinants can still score nonzero whenever earlier
    singletons have not yet been re-drawn.

    Guards are identical to Variant 1 (see make_en_bandit_loo_scorer):
    h_dd - E_0 is clamped to >= 0 (variational principle; a negative value is
    solver noise), and 1 - c_d^2 < DIV_GUARD drops d (q_d is 0/0 there).

    Parameters
    ----------
    args : ReoptScorerArgs
        Must have args.diagonalize_fn wired up.
    window : int, default 3
        Sliding-window length W (in rounds) for averaging G_hat^{(r')}.
    beta : float, default 1.0
        SW-UCB exploration coefficient.
    """
    if args.diagonalize_fn is None:
        raise ValueError(
            "EN-bandit (Good-Turing singleton) scorer requires args.diagonalize_fn "
            "to be set (needs E_0 and the ground-state vector each round)"
        )

    # <d|H|d> cache shared across every round and state this scorer sees.
    _cached_hdiag = _make_hdiag_cache(args)

    def g_hat_fn(snap: "StateSnapshot", ctx: "GlobalContext",
                 new_dets: Set[int], shots_this_rnd: int) -> float:
        # Singletons: determinants drawn exactly once across ALL cumulative
        # draws from this state, not just this round's batch.
        singletons = {d for d, count in snap.draw_counts.items() if count == 1}
        if not singletons:
            return 0.0

        n_cumulative = snap.samples_drawn  # total shots ever fired at this state
        if n_cumulative <= 0:
            return 0.0

        if ctx.ground_state_vector is None:
            raise ValueError(
                "EN-bandit (Good-Turing singleton) scorer requires the ground-state "
                "vector in ctx (set args.diagonalize_fn)"
            )

        E0: float = ctx.ground_state_energy
        # pyci phase convention; only c_d^2 is used below, so no phase fix is needed.
        raw_gs_coeffs: np.ndarray = ctx.ground_state_vector

        # Snapshot the bag as a plain list so any later append to
        # ctx.all_discovered_sds cannot desynchronise it from raw_gs_coeffs.
        bag_sds: List[Any] = list(ctx.all_discovered_sds)
        assert len(bag_sds) == len(raw_gs_coeffs), (
            f"bag length ({len(bag_sds)}) != gs_coeffs length "
            f"({len(raw_gs_coeffs)}); ground-state vector is stale"
        )

        # decimal -> bag index, so we can read c_d = <d|psi_0> directly.
        bag_dec_to_idx: Dict[int, int] = {
            int(sd[1][0]): i for i, sd in enumerate(bag_sds)
        }
        # decimal -> index within THIS state's determinant list (for occ vecs).
        det_dec_to_idx: Dict[int, int] = {
            int(d): i for i, d in enumerate(snap.det_decimals)
        }

        g_hat_sum = 0.0
        for d_dec in singletons:
            d = int(d_dec)
            if d not in det_dec_to_idx or d not in bag_dec_to_idx:
                # Singleton outside this state's support, or not in the bag.
                # Neither should happen given how draw_counts and the bag are
                # maintained, but be defensive.
                continue

            c_d = float(raw_gs_coeffs[bag_dec_to_idx[d]])
            deflation_norm = 1.0 - c_d * c_d
            if deflation_norm < DIV_GUARD:
                continue  # d is numerically psi_0: q_d is 0/0 (see docstring)

            h_dd = _cached_hdiag(snap.det_arrays[det_dec_to_idx[d]], d)
            en_denom = max(h_dd - E0, 0.0)  # variational: h_dd >= E0 for d in S

            g_hat_sum += c_d * c_d * en_denom / deflation_norm

        return g_hat_sum / n_cumulative  # divide by CUMULATIVE shots, not round shots

    return _make_en_bandit_core(
        args, window=window, beta=beta,
        g_hat_fn=g_hat_fn, name="EN-bandit (Good-Turing singleton)",
        remember_only_the_good_times=remember_only_the_good_times,
    )


# ── pyci diagonalizer ────────────────────────────────────────────────────────

def singlet_ground_state(op: Any, wfn: Any, ecore: float, *, tol: float = 1e-8,
                         c0: Optional[np.ndarray] = None) -> Tuple[float, np.ndarray]:
    """Lowest singlet of H on the PyCI wave function ``wfn`` (operator ``op``, closed under S^2): the lowest root of
    H + SPIN_PENALTY_HA S^2, dense below DENSE_SPIN_SOLVE_MAX_DETS determinants, else ARPACK from ``c0``. On a set closed
    under S^2, H and S^2 commute, so the root is an exact eigenvector of H. Returns (<H> with ``ecore``, vector in PyCI's
    phase convention). Raises SpinTargetingError when it cannot return a singlet (any failure of the solve is one).
    Not caught: ARPACK can stop on an excited singlet when the start has too little weight on the lowest one; the
    random part of the start (SINGLET_SOLVE_START_PERTURBATION) makes that unlikely, not impossible."""
    try:
        return _singlet_ground_state(op, wfn, ecore, tol, c0)
    except SpinTargetingError:
        raise
    except Exception as error:
        raise SpinTargetingError(f"the singlet-targeted solve failed: {error!r}") from error


def _singlet_ground_state(op: Any, wfn: Any, ecore: float, tol: float,
                          c0: Optional[np.ndarray]) -> Tuple[float, np.ndarray]:
    from scipy.sparse.linalg import ArpackError, LinearOperator, eigsh

    if wfn.nocc_up != wfn.nocc_dn:
        raise SpinTargetingError(f"no singlet has M_s = {(wfn.nocc_up - wfn.nocc_dn) / 2}")
    dets = wfn.to_det_array()
    try:
        s2 = spin_squared_matrix(dets[:, 0, 0], dets[:, 1, 0], wfn.nbasis)
    except ValueError as error:
        raise SpinTargetingError(str(error)) from error
    n = s2.shape[0]
    if n < DENSE_SPIN_SOLVE_MAX_DETS:
        penalized = np.column_stack([op.matvec(column) for column in np.eye(n)]) + SPIN_PENALTY_HA * s2.toarray()
        vec = np.linalg.eigh(penalized)[1][:, 0]
    else:
        penalized = LinearOperator((n, n), dtype=float,
                                   matvec=lambda x: op.matvec(np.ascontiguousarray(x, dtype=float)) + SPIN_PENALTY_HA * (s2 @ x))
        # a fixed random vector, as heavy as the warm start, is added to it: a previous ground state of another spatial
        # symmetry has no overlap with this one, and ARPACK would converge to an excited singlet the S^2 check cannot
        # catch (at weight 1e-2 it still did, by 0.69 mHa, for near-degenerate singlets of N2 at 1.10 A)
        start = np.random.default_rng(0).standard_normal(n)
        start /= np.linalg.norm(start)
        if c0 is not None:
            start = np.asarray(c0, dtype=float) / np.linalg.norm(c0) + SINGLET_SOLVE_START_PERTURBATION * start
        try:
            vec = eigsh(penalized, k=1, which="SA", v0=start, tol=tol)[1][:, 0]
        except ArpackError as error:
            raise SpinTargetingError(f"the singlet-targeted ARPACK solve failed: {error}") from error
    vec = np.ascontiguousarray(vec, dtype=float)
    spin = float(vec @ (s2 @ vec))
    if abs(spin) > SPIN_TOL:
        raise SpinTargetingError(f"the singlet-targeted solve returned <S^2> = {spin:.3g}: a spin-S root lies more than "
                                 f"{SPIN_PENALTY_HA} S(S+1) Ha below the set's lowest singlet (raise SPIN_PENALTY_HA), or "
                                 f"the solve tolerance is too loose")
    return float(vec @ op.matvec(vec)) + ecore, vec


def ground_state(op: Any, wfn: Any, ecore: float, *, tol: float = 1e-8, total_spin: Optional[int] = None,
                 c0: Optional[np.ndarray] = None) -> Tuple[float, np.ndarray]:
    """(E, vector in PyCI's phase convention) of the PyCI operator ``op`` on ``wfn``: its lowest root, or with
    ``total_spin`` (only 0) its lowest singlet (singlet_ground_state). ``c0`` warm-starts the solve; a single
    determinant needs no solve."""
    if total_spin is not None:
        if total_spin != 0:
            raise NotImplementedError(f"spin-targeted solves target singlets only (H + lambda S^2), got total_spin={total_spin}")
        return singlet_ground_state(op, wfn, ecore, tol=tol, c0=c0)
    if len(wfn) == 1:
        # op.get_element is the bare matrix element; op.solve's energies include the core energy
        return float(op.get_element(0, 0)) + ecore, np.array([1.0])
    e_vals, e_vecs = op.solve(n=1, c0=c0, tol=tol) if c0 is not None else op.solve(n=1, tol=tol)
    # copied out of PyCI's buffer, so a stored warm start cannot be clobbered by a later in-place solve
    return float(e_vals[0]), np.asarray(e_vecs[0, :], dtype=float).copy()


def make_pyci_diagonalizer(fcidump_path: str, nelec: int, total_spin: Optional[int] = None):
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
    The vector is in pyci's own (alpha-string x beta-string) phase convention;
    anything contracting it with Helm_between_SDs elements converts it with
    ``InterleavedDeterminantVector.from_pyci`` (make_en_scorer does).  It is left in
    pyci's convention here because it is also the warm-start seed and is
    validated against ``sparse_op.matvec`` in bench_reallocation.py.

    Parameters of the returned closure
    ----------------------------------
    all_sds : list
        Determinant bag in the triplet format ``[[occ], [decimal], amp]``.
    tol : float, optional (default 1e-8)
        ARPACK convergence tolerance for this call.  The adaptive loop and the
        block scorer pass ``ReoptScorerArgs.eigensolver_tol``.

    With ``total_spin`` (only 0) every solve returns the lowest singlet
    (ground_state), so every set it is called on must be closed under S^2.
    """
    import pyci

    if total_spin not in (None, 0):
        raise NotImplementedError(f"spin-targeted solves target singlets only (H + lambda S^2), got total_spin={total_spin}")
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

    def _reset_chain() -> None:
        """Forget the incremental chain (the Hamiltonian is kept); the next call rebuilds it."""
        state.update(wfn=None, op=None, chain_keys=[], prev_vec=None, prev_energy=None)

    def _solve(op: Any, wfn: Any, c0: Optional[np.ndarray], tol: float) -> Tuple[float, np.ndarray]:
        """ground_state on the chain's (or a cold) wave function, with this diagonalizer's total_spin."""
        return ground_state(op, wfn, _get_ham().ecore, tol=tol, total_spin=total_spin, c0=c0)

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
        e0, vec = _solve(op, wfn, None, tol)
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
        return _solve(op, wfn, None, tol)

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

        # The chain is extended before the solve. If anything below fails, the chain
        # and the stored eigenpair no longer agree, and a later call on the same bag
        # would return the previous, shorter vector -- so reset and let it rebuild.
        try:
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

            e0, vec = _solve(op, wfn, c0, tol)
        except Exception:
            _reset_chain()
            raise
        state["prev_energy"], state["prev_vec"] = e0, vec
        return e0, vec

    return diagonalize