"""The two policies of the adaptive rounds (main.py --rounds_policy, --shots_per_round_policy): their values, what each value
does, the file-name tokens main.py writes for them and the one validation rule set, so that main.py, the sweep driver and
sqdlab derive from it. The rules themselves are plain functions that
utils_sample_reallocation_optimized.adaptive_sample calls:

- a shots-per-round rule: the allocation scores of the round's states -> (the round's shots, which states are funded);
- a rounds rule: the round summaries so far -> the reason the run ends after the last of them, or None.

The owner's sketch "New Adaptive Sampling with Expanding Sector Set" (2026-11-19): the run needs no total number of shots
and no number of rounds. Round 1 gives every seed state the fixed shots (no score exists yet); every later round r sets its
shots from the scores s_i of the admitted states,

    B_r = sum over the funded states of (fixed_shots * s_i / s_reference) ** exponent,        exponent = 1,

with s_reference the lowest funded score (the lowest-scored funded state gets the fixed shots: b_min) or the highest score
(the highest-scored state gets them: b_max); under b_max for the top state only (owner, 2026-11-25) the sum runs over the
highest-scored state alone, so no state gets more than the fixed shots in a round and the round draws them once. The run ends
after the first round r >= 2 whose energy lowering
E0_{r-1} - E0_r is below a threshold, or before a round in which no state is funded. Neither policy caps the shots or the
rounds (owner, 2026-11-19). Plan and the numbers behind it:
docs/unsolved/plan_2026-11-19_rounds_and_shots_per_round_decided_during_the_run.md.

To add a rule: one function with the signature of the ones below and one entry in its table; its parameters as main.py
arguments named after the policy (--shots_per_round_policy_<parameter>, --rounds_policy_<parameter>).
"""
from __future__ import annotations

import math
import os
from dataclasses import dataclass
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

# why a run of the new policies ended (the last row of its round summary, and main.py's [ROUNDS] line)
ENERGY_LOWERING_BELOW_THRESHOLD = "energy_lowering_below_threshold"
NO_SCORE_LEFT = "no_score_left"                 # the next round would fund no state: every score 0, or all below the floor
NO_GROUND_STATE = "no_ground_state"             # the last round's diagonalization failed: nothing to score the next round against
STOP_FILE = "stop_file"                         # main.py --file_that_stops_the_rounds: stopped by hand, with every output

# The most shots one round can draw: numpy's multinomial count is an int64
MOST_SHOTS_A_ROUND_CAN_DRAW = 2 ** 63 - 1

# Allocation scorers that --no_explicit_access_to_qsense_amplitudes applies to (main.py and the sweep driver)
SCORERS_WITH_AMPLITUDE_ACCESS = ("en", "en_config", "residual_norm", "residual_norm_not_squared")
# Score a never-sampled state 0 (negative result A6): refused under sector admission and in runs that end by a threshold
SCORERS_BLIND_TO_NEVER_SAMPLED_STATES = frozenset({"en_bandit_loo", "en_bandit_loo_goodturing", "en_bandit_block"})

ShotsOfRound = Callable[[Optional[np.ndarray], int], Tuple[int, np.ndarray]]
StopReason = Callable[[Sequence[Dict[str, Any]]], Optional[str]]


# ── shots-per-round rules ────────────────────────────────────────────────────

def funded_states(scores: np.ndarray, score_floor: Optional[float] = None) -> np.ndarray:
    """The states a round funds: a positive score (a state whose listed determinants are all sampled scores exactly 0), at or
    above ``score_floor`` when one is given (in the score's own unit)."""
    scores = np.asarray(scores, dtype=float)
    return (scores > 0) & (scores >= (0.0 if score_floor is None else score_floor))


def _shots_of_round(scores: np.ndarray, funded: np.ndarray, reference_score: float, fixed_shots: int, exponent: float) -> int:
    # the ratios first: the reference state's is exactly 1, so one state (or a tie) gets exactly fixed_shots; fixed_shots * s / s
    # can round above fixed_shots and the ceiling would add a shot
    total = fixed_shots ** exponent * float(np.sum((scores[funded] / reference_score) ** exponent))
    # an infinite ratio (a reference score near 1e-310) cannot be drawn either
    shots = int(math.ceil(total)) if math.isfinite(total) else MOST_SHOTS_A_ROUND_CAN_DRAW + 1
    if shots > MOST_SHOTS_A_ROUND_CAN_DRAW:
        # not a cap: such a round cannot be drawn; under b_min a floor removes the tiny scores behind it
        raise ValueError(f"the round would draw {total:.3g} shots, more than one round can draw ({MOST_SHOTS_A_ROUND_CAN_DRAW}, "
                         f"numpy's multinomial): the funded scores run from {scores[funded].min():.3g} to "
                         f"{scores[funded].max():.3g}; give --shots_per_round_policy_score_floor to leave out the states "
                         "whose scores are that small")
    return shots


def shots_of_round_with_fixed_shots_to_lowest_scored_state(
        scores: np.ndarray, fixed_shots: int, score_floor: Optional[float] = None, exponent: float = 1.0,
) -> Tuple[int, np.ndarray]:
    """b_min: the lowest-scored funded state gets ``fixed_shots``, every other funded state in proportion to its score.
    Returns (the round's shots, the funded states); (0, none funded) when no score is positive (or none reaches the floor).

    Without a floor one nearly exhausted state sets the minimum, and the round's shots grow as the run converges (on the
    stored exact PT scores up to 4.6e10 x fixed_shots; rough_numerics_report.md, section 2)."""
    scores = np.asarray(scores, dtype=float)
    funded = funded_states(scores, score_floor)
    if not funded.any():
        return 0, funded
    return _shots_of_round(scores, funded, float(scores[funded].min()), fixed_shots, exponent), funded


def shots_of_round_with_fixed_shots_to_highest_scored_state(
        scores: np.ndarray, fixed_shots: int, exponent: float = 1.0,
) -> Tuple[int, np.ndarray]:
    """b_max: the highest-scored state gets ``fixed_shots``, every other state with a positive score in proportion to its
    score (a state far below the top one gets less than one shot: the rounding of the split decides). Returns (the round's
    shots, the funded states); (0, none funded) when no score is positive."""
    scores = np.asarray(scores, dtype=float)
    funded = funded_states(scores)
    if not funded.any():
        return 0, funded
    return _shots_of_round(scores, funded, float(scores.max()), fixed_shots, exponent), funded


def shots_of_round_with_fixed_shots_to_highest_scored_state_only(
        scores: np.ndarray, fixed_shots: int, exponent: float = 1.0,
) -> Tuple[int, np.ndarray]:
    """b_max for the top state only (owner, 2026-11-25): the highest-scored state gets ``fixed_shots`` and no other state any,
    so the round draws ``fixed_shots`` (states tied at the top get ``fixed_shots`` each, as under b_max). Returns (the round's
    shots, the funded states); (0, none funded) when no score is positive."""
    scores = np.asarray(scores, dtype=float)
    funded = funded_states(scores)
    if not funded.any():
        return 0, funded
    top = funded & (scores == scores.max())
    return _shots_of_round(scores, top, float(scores.max()), fixed_shots, exponent), top


# ── rounds rules ─────────────────────────────────────────────────────────────

def stop_reason_energy_lowering_below_threshold(round_summary: Sequence[Dict[str, Any]], threshold: float) -> Optional[str]:
    """After round r >= 2: ENERGY_LOWERING_BELOW_THRESHOLD when E0_{r-1} - E0_r < ``threshold`` (Ha). Round 1 never ends a
    run: no energy exists before it (the sketch sets E^(0) = 0, which gives the same for every negative energy). Every row
    has an E0: adaptive_sample ends a run without one first (NO_GROUND_STATE)."""
    if len(round_summary) < 2:
        return None
    lowering = round_summary[-2]["E0"] - round_summary[-1]["E0"]
    return ENERGY_LOWERING_BELOW_THRESHOLD if lowering < threshold else None


# ── the values of the two arguments ──────────────────────────────────────────

@dataclass(frozen=True)
class ShotsPerRoundPolicy:
    """One value of --shots_per_round_policy."""
    shots_of_round: Optional[Callable[..., Tuple[int, np.ndarray]]]   # None: the schedule of _round_schedule (--shots over --adaptive_n_rounds)
    takes_a_score_floor: bool                                         # --shots_per_round_policy_score_floor applies
    file_token: Optional[str]                                         # shots_file_tag: _shots<token><fixed shots>; None: the default, _shots<N>
    label: str


@dataclass(frozen=True)
class RoundsPolicy:
    """One value of --rounds_policy."""
    stop_reason: Optional[Callable[..., Optional[str]]]               # None: --adaptive_n_rounds rounds
    file_token: Optional[str]                                         # rounds_file_tag: _rounds<token><threshold>; None: the default, _rounds<R>
    label: str


SHOTS_PER_ROUND_POLICIES: Dict[str, ShotsPerRoundPolicy] = {
    "even_split_of_total_shots": ShotsPerRoundPolicy(
        shots_of_round=None, takes_a_score_floor=False, file_token=None,
        label="the total shots split evenly over the rounds"),
    "fixed_shots_to_lowest_scored_state": ShotsPerRoundPolicy(
        shots_of_round=shots_of_round_with_fixed_shots_to_lowest_scored_state, takes_a_score_floor=True, file_token="bmin",
        label="the lowest-scored funded state gets the fixed shots"),
    "fixed_shots_to_highest_scored_state": ShotsPerRoundPolicy(
        shots_of_round=shots_of_round_with_fixed_shots_to_highest_scored_state, takes_a_score_floor=False, file_token="bmax",
        label="the highest-scored state gets the fixed shots"),
    "fixed_shots_to_highest_scored_state_only": ShotsPerRoundPolicy(
        shots_of_round=shots_of_round_with_fixed_shots_to_highest_scored_state_only, takes_a_score_floor=False,
        file_token="btop", label="only the highest-scored state gets the fixed shots"),
}
DEFAULT_SHOTS_PER_ROUND_POLICY = "even_split_of_total_shots"

ROUNDS_POLICIES: Dict[str, RoundsPolicy] = {
    "fixed_number_of_rounds": RoundsPolicy(stop_reason=None, file_token=None, label="a fixed number of rounds"),
    "until_energy_lowering_below_threshold": RoundsPolicy(
        stop_reason=stop_reason_energy_lowering_below_threshold, file_token="dE",
        label="until a round lowers the energy by less than the threshold"),
}
DEFAULT_ROUNDS_POLICY = "fixed_number_of_rounds"


def shots_of_round_function(policy: str, fixed_shots: int, score_floor: Optional[float] = None) -> ShotsOfRound:
    """adaptive_sample's ``shots_of_round_fn`` for a score-driven policy: (the scores of the round's states, or None in
    round 1; the number of states) -> (the round's shots, the funded states). Round 1 has no score: every state gets
    ``fixed_shots`` (with one seed state this is the sketch's B_1, whatever the score)."""
    rule = SHOTS_PER_ROUND_POLICIES[policy].shots_of_round
    if rule is None:
        raise ValueError(f"{policy} sets no round's shots from the scores")
    options = {"score_floor": score_floor} if SHOTS_PER_ROUND_POLICIES[policy].takes_a_score_floor else {}

    def shots_of_round(scores: Optional[np.ndarray], n_states: int) -> Tuple[int, np.ndarray]:
        if scores is None:
            return fixed_shots * n_states, np.ones(n_states, dtype=bool)
        return rule(scores, fixed_shots, **options)

    return shots_of_round


def stop_reason_function(policy: str, energy_lowering_threshold: float) -> StopReason:
    """adaptive_sample's ``stop_reason_fn`` for a rounds policy that ends the run itself."""
    rule = ROUNDS_POLICIES[policy].stop_reason
    if rule is None:
        raise ValueError(f"{policy} ends no run")
    return lambda round_summary: rule(round_summary, energy_lowering_threshold)


def stop_reason_or_a_stop_file(stop_reason: StopReason, stop_file: str) -> StopReason:
    """``stop_reason``, else STOP_FILE once ``stop_file`` exists and holds a round number the run has reached; a file without
    a number stops after the round in progress. The run then ends as by the rule, writing every output."""
    def reason(round_summary: Sequence[Dict[str, Any]]) -> Optional[str]:
        by_the_rule = stop_reason(round_summary)
        if by_the_rule is not None or not os.path.exists(stop_file):
            return by_the_rule
        text = open(stop_file).read().strip()
        return STOP_FILE if not text.isdigit() or len(round_summary) >= int(text) else None
    return reason


def shots_file_tag(total_shots: Optional[int], shots_per_round_policy: str, fixed_shots: Optional[int],
                   score_floor: Optional[float]) -> str:
    """The value of the ``_shots<tag>`` token of main.py's file names: the total shots (the default policy, every earlier
    name unchanged), or the rule and its fixed shots: ``bmin100``, ``bmin100f1e-06`` with a floor, ``bmax100000``. Short on
    purpose: the export file names are close to the 255-character limit of a file name."""
    token = SHOTS_PER_ROUND_POLICIES[shots_per_round_policy].file_token
    if token is None:
        return str(total_shots)
    return f"{token}{fixed_shots}" + (f"f{score_floor}" if score_floor is not None else "")


def rounds_file_tag(number_of_rounds: Optional[int], rounds_policy: str, energy_lowering_threshold: Optional[float]) -> str:
    """The value of the ``_rounds<tag>`` token: the number of rounds (the default policy), or ``dE<threshold>``."""
    token = ROUNDS_POLICIES[rounds_policy].file_token
    return str(number_of_rounds) if token is None else f"{token}{energy_lowering_threshold}"


def round_policy_option_errors(*, rounds_policy: str, energy_lowering_threshold: Optional[float], shots_per_round_policy: str,
                               fixed_shots: Optional[int], score_floor: Optional[float], adaptive_sampling: bool,
                               adaptation: float, first_round_uniform_frac: Any, total_shots_given: bool,
                               number_of_rounds_given: bool, allocation_scorer: Optional[str] = None,
                               sector_admission: Optional[bool] = None) -> List[str]:
    """Every rule the options break, as messages (empty: valid). main.validate_arguments calls this; the sweep driver and
    sqdlab are to call it too. Rules on ``allocation_scorer`` and ``sector_admission`` are skipped when None (a --read_only run)."""
    if rounds_policy not in ROUNDS_POLICIES:
        return [f"unknown rounds policy {rounds_policy!r}; known: {sorted(ROUNDS_POLICIES)}"]
    if shots_per_round_policy not in SHOTS_PER_ROUND_POLICIES:
        return [f"unknown shots-per-round policy {shots_per_round_policy!r}; known: {sorted(SHOTS_PER_ROUND_POLICIES)}"]
    ends_by_itself = ROUNDS_POLICIES[rounds_policy].stop_reason is not None
    score_driven = SHOTS_PER_ROUND_POLICIES[shots_per_round_policy].shots_of_round is not None
    errors = []
    if ends_by_itself != score_driven:
        # an even split of the total shots needs the number of rounds; and the owner wants the score-driven budgets only in
        # runs that end by themselves (2026-11-19)
        errors.append(f"rounds_policy {rounds_policy} and shots_per_round_policy {shots_per_round_policy} do not go together: "
                      "a run that ends by a threshold sets each round's shots from the scores, and only such a run does")
    if ends_by_itself != (energy_lowering_threshold is not None):
        errors.append("rounds_policy_energy_lowering_threshold is needed by, and only by, rounds_policy "
                      "until_energy_lowering_below_threshold")
    elif ends_by_itself and not energy_lowering_threshold > 0:
        errors.append(f"rounds_policy_energy_lowering_threshold must be > 0 (Ha), got {energy_lowering_threshold}")
    if score_driven != (fixed_shots is not None):
        errors.append("shots_per_round_policy_fixed_shots is needed by, and only by, a score-driven shots_per_round_policy")
    elif score_driven and fixed_shots < 1:
        errors.append(f"shots_per_round_policy_fixed_shots must be at least 1, got {fixed_shots}")
    if score_floor is not None:
        if not SHOTS_PER_ROUND_POLICIES[shots_per_round_policy].takes_a_score_floor:
            errors.append(f"shots_per_round_policy_score_floor does not apply to shots_per_round_policy {shots_per_round_policy}")
        elif not score_floor > 0:
            errors.append(f"shots_per_round_policy_score_floor must be > 0 (the score's unit), got {score_floor}")
    if ends_by_itself or score_driven:
        if not adaptive_sampling:
            errors.append("the rounds and shots-per-round policies need adaptive_sampling")
        if adaptation != 1.0:
            errors.append(f"a score-driven round has no prior share: it needs adaptation 1, got {adaptation}")
        if first_round_uniform_frac is not None:
            errors.append("first_round_uniform_frac is a share of the total shots; a run that ends by a threshold has none")
        if total_shots_given or number_of_rounds_given:
            errors.append("a run that ends by a threshold has no total shots and no number of rounds: give neither --shots "
                          "nor --adaptive_n_rounds (nothing caps the run)")
    if ends_by_itself and allocation_scorer in SCORERS_BLIND_TO_NEVER_SAMPLED_STATES:
        errors.append(f"adaptive_sampling_scorer {allocation_scorer} reads the number of rounds and scores never-sampled states "
                      "0; it is refused with rounds_policy until_energy_lowering_below_threshold")
    if ends_by_itself and allocation_scorer == "uniform_sectors" and sector_admission is False:
        errors.append("adaptive_sampling_scorer uniform_sectors solves no round without sector_admission_scorer, and rounds_policy "
                      "until_energy_lowering_below_threshold ends a run on the energy of every round")
    return errors
