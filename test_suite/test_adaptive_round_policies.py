"""adaptive_round_policies: the shots-per-round rules on hand-made scores, the rounds rule on hand-made round summaries, the file
tags and every validation message (plan docs/unsolved/plan_2026-11-19_rounds_and_shots_per_round_decided_during_the_run.md)."""
import os
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import adaptive_round_policies as policies  # noqa: E402

lowest = policies.shots_of_round_with_fixed_shots_to_lowest_scored_state
highest = policies.shots_of_round_with_fixed_shots_to_highest_scored_state


def test_lowest_scored_rule_gives_the_lowest_funded_state_the_fixed_shots():
    shots, funded = lowest(np.array([4.0, 1.0, 2.0]), 10)
    assert shots == 10 * (4 + 1 + 2) and funded.tolist() == [True, True, True]


def test_lowest_scored_rule_leaves_zeros_out_and_ceils():
    # the zero is not funded and does not set the minimum; 10 * (3 + 1.5) / 1.5 = 30 exactly, 10 * (1 + 1/3) / (1/3) = 40
    shots, funded = lowest(np.array([0.0, 3.0, 1.5]), 10)
    assert shots == 30 and funded.tolist() == [False, True, True]
    shots, _ = lowest(np.array([1.0, 1.0 / 3.0]), 10)
    assert shots == 40
    shots, _ = lowest(np.array([1.0, 0.7]), 3)       # 3 * 1.7 / 0.7 = 7.29 -> 8
    assert shots == 8


def test_lowest_scored_rule_with_a_floor():
    shots, funded = lowest(np.array([1e-7, 2e-6, 4e-6]), 10, score_floor=1e-6)
    assert funded.tolist() == [False, True, True] and shots == 10 * 3
    shots, funded = lowest(np.array([1e-7, 1e-6]), 10, score_floor=1e-6)       # at the floor is funded
    assert funded.tolist() == [False, True] and shots == 10


def test_lowest_scored_rule_funds_nothing_when_no_score_is_left():
    for scores, floor in ((np.zeros(3), None), (np.array([1e-9, 1e-8]), 1e-6)):
        shots, funded = lowest(scores, 10, score_floor=floor)
        assert shots == 0 and not funded.any()


def test_highest_scored_rule_gives_the_top_state_the_fixed_shots():
    shots, funded = highest(np.array([4.0, 1.0, 0.0]), 100)       # 100 * (4 + 1) / 4
    assert shots == 125 and funded.tolist() == [True, True, False]
    shots, _ = highest(np.array([1.0, 1e-6]), 100)        # ceil(100.0001) = 101: one shot for a state far below the top
    assert shots == 101
    assert highest(np.zeros(2), 100)[0] == 0


def test_highest_scored_only_rule_gives_the_top_state_the_fixed_shots_and_no_other_state_any():
    only = policies.shots_of_round_with_fixed_shots_to_highest_scored_state_only
    shots, funded = only(np.array([4.0, 1.0, 0.0]), 100)
    assert shots == 100 and funded.tolist() == [True, False, False]
    shots, funded = only(np.array([1.0, 1e-6]), 100)        # no shot for the state far below the top (b_max gives it one)
    assert shots == 100 and funded.tolist() == [True, False]
    shots, funded = only(np.array([2.0, 3.0, 3.0]), 5)      # a tie at the top: each tied state gets b, as under b_max
    assert shots == 10 and funded.tolist() == [False, True, True]
    shots, funded = only(np.zeros(2), 100)
    assert shots == 0 and not funded.any()
    fn = policies.shots_of_round_function("fixed_shots_to_highest_scored_state_only", 10)
    assert fn(None, 3)[0] == 30                             # round 1: the fixed shots per seed state, as every score-driven rule
    assert fn(np.array([2.0, 1.0]), 2)[0] == 10


def test_one_state_and_ties():
    assert lowest(np.array([0.3]), 7)[0] == 7 and highest(np.array([0.3]), 7)[0] == 7
    assert lowest(np.array([2.0, 2.0, 2.0]), 5)[0] == 15 and highest(np.array([2.0, 2.0, 2.0]), 5)[0] == 15


def test_shots_of_round_function_round_one_and_later_rounds():
    fn = policies.shots_of_round_function("fixed_shots_to_lowest_scored_state", 10, score_floor=1e-6)
    shots, funded = fn(None, 3)                     # round 1: no score, the fixed shots per seed state
    assert shots == 30 and funded.all()
    shots, funded = fn(np.array([1e-7, 2e-6]), 2)
    assert shots == 10 and funded.tolist() == [False, True]
    with pytest.raises(ValueError, match="sets no round's shots"):
        policies.shots_of_round_function("even_split_of_total_shots", 10)
    # the highest-scored rule takes no floor
    assert policies.shots_of_round_function("fixed_shots_to_highest_scored_state", 10)(np.array([2.0, 1.0]), 2)[0] == 15


def _rows(*energies):
    return [{"round": r + 1, "E0": e} for r, e in enumerate(energies)]


def test_stop_rule():
    stop = policies.stop_reason_function("until_energy_lowering_below_threshold", 1e-5)
    assert stop(_rows(-1.0)) is None                                         # round 1 never ends a run
    assert stop(_rows(-1.0, -1.0 - 2e-5)) is None                            # lowering above the threshold
    assert stop(_rows(-1.0, -1.0 - 5e-6)) == policies.ENERGY_LOWERING_BELOW_THRESHOLD
    assert stop(_rows(-1.0, -1.0)) == policies.ENERGY_LOWERING_BELOW_THRESHOLD     # no lowering
    # a missing E0 never reaches the rule: adaptive_sample ends the run itself (test_score_driven_rounds.py)
    with pytest.raises(ValueError, match="ends no run"):
        policies.stop_reason_function("fixed_number_of_rounds", 1e-5)


def test_file_tags():
    assert policies.shots_file_tag(10000, "even_split_of_total_shots", None, None) == "10000"
    assert policies.shots_file_tag(None, "fixed_shots_to_highest_scored_state", 100000, None) == "bmax100000"
    assert policies.shots_file_tag(None, "fixed_shots_to_highest_scored_state_only", 10000, None) == "btop10000"
    assert policies.shots_file_tag(None, "fixed_shots_to_lowest_scored_state", 100, None) == "bmin100"
    assert policies.shots_file_tag(None, "fixed_shots_to_lowest_scored_state", 100, 1e-06) == "bmin100f1e-06"
    assert policies.rounds_file_tag(5, "fixed_number_of_rounds", None) == "5"
    assert policies.rounds_file_tag(None, "until_energy_lowering_below_threshold", 1e-05) == "dE1e-05"


SCORE_DRIVEN = dict(rounds_policy="until_energy_lowering_below_threshold", energy_lowering_threshold=1e-5,
                    shots_per_round_policy="fixed_shots_to_highest_scored_state", fixed_shots=10000, score_floor=None,
                    adaptive_sampling=True, adaptation=1.0, first_round_uniform_frac=None, total_shots_given=False,
                    number_of_rounds_given=False)
DEFAULTS = dict(SCORE_DRIVEN, rounds_policy="fixed_number_of_rounds", energy_lowering_threshold=None,
                shots_per_round_policy="even_split_of_total_shots", fixed_shots=None, adaptation=0.3,
                first_round_uniform_frac="1/3", total_shots_given=True, number_of_rounds_given=True)


def test_valid_options_have_no_errors():
    assert policies.round_policy_option_errors(**SCORE_DRIVEN) == []
    assert policies.round_policy_option_errors(**dict(SCORE_DRIVEN, shots_per_round_policy="fixed_shots_to_lowest_scored_state",
                                                      fixed_shots=10, score_floor=1e-6)) == []
    assert policies.round_policy_option_errors(**DEFAULTS) == []


@pytest.mark.parametrize("change, message", [
    (dict(rounds_policy="no_such_policy"), "unknown rounds policy"),
    (dict(shots_per_round_policy="no_such_policy"), "unknown shots-per-round policy"),
    (dict(rounds_policy="fixed_number_of_rounds", energy_lowering_threshold=None), "do not go together"),
    (dict(shots_per_round_policy="even_split_of_total_shots", fixed_shots=None), "do not go together"),
    (dict(energy_lowering_threshold=None), "needed by, and only by, rounds_policy"),
    (dict(energy_lowering_threshold=0.0), "must be > 0 (Ha)"),
    (dict(fixed_shots=None), "fixed_shots is needed by, and only by"),
    (dict(fixed_shots=0), "must be at least 1"),
    (dict(score_floor=1e-6), "does not apply to shots_per_round_policy fixed_shots_to_highest_scored_state"),
    (dict(shots_per_round_policy="fixed_shots_to_lowest_scored_state", score_floor=-1.0), "score_floor must be > 0"),
    (dict(adaptive_sampling=False), "need adaptive_sampling"),
    (dict(adaptation=0.3), "needs adaptation 1"),
    (dict(first_round_uniform_frac="1/3"), "first_round_uniform_frac is a share of the total shots"),
    (dict(total_shots_given=True), "give neither --shots nor --adaptive_n_rounds"),
    (dict(number_of_rounds_given=True), "give neither --shots nor --adaptive_n_rounds"),
    (dict(allocation_scorer="en_bandit_loo"), "reads the number of rounds and scores never-sampled states 0"),
    (dict(allocation_scorer="uniform_sectors", sector_admission=False), "uniform_sectors solves no round"),
])
def test_every_validation_message(change, message):
    errors = policies.round_policy_option_errors(**dict(SCORE_DRIVEN, **change))
    assert any(message in e for e in errors), errors


def test_the_default_policies_refuse_the_score_driven_parameters():
    errors = policies.round_policy_option_errors(**dict(DEFAULTS, energy_lowering_threshold=1e-5, fixed_shots=10))
    assert any("needed by, and only by, rounds_policy" in e for e in errors)
    assert any("fixed_shots is needed by, and only by" in e for e in errors)


def test_the_scorer_rules_apply_only_to_runs_that_end_by_a_threshold_and_to_a_scorer_given():
    """The scorer rules main.py and the sweep driver share apply only under the threshold policy."""
    assert policies.round_policy_option_errors(**dict(SCORE_DRIVEN, allocation_scorer="uniform_sectors", sector_admission=True)) == []
    assert policies.round_policy_option_errors(**dict(SCORE_DRIVEN, allocation_scorer="en", sector_admission=False)) == []
    # no scorer (main.py's --read_only, which post-processes a sample drawn under the rules of its day): not checked
    assert policies.round_policy_option_errors(**dict(SCORE_DRIVEN, allocation_scorer=None, sector_admission=False)) == []
    assert policies.round_policy_option_errors(**dict(DEFAULTS, allocation_scorer="en_bandit_loo", sector_admission=False)) == []


def test_a_round_beyond_what_the_multinomial_can_draw_is_refused_and_names_the_floor():
    """A round past 2^63 - 1 shots is refused, naming the floor, instead of overflowing later."""
    scores = np.array([4.0, 1.0, 1e-20])
    with pytest.raises(ValueError, match="shots_per_round_policy_score_floor"):
        policies.shots_of_round_with_fixed_shots_to_lowest_scored_state(scores, 1000)
    shots, funded = policies.shots_of_round_with_fixed_shots_to_lowest_scored_state(scores, 1000, score_floor=1e-6)
    assert shots == 5000 and funded.tolist() == [True, True, False]
    # just below the limit a round is drawn
    assert policies.shots_of_round_with_fixed_shots_to_lowest_scored_state(np.array([2.0 ** 52, 1.0]), 1)[0] == 2 ** 52 + 1


def test_a_reference_score_whose_ratio_passes_the_largest_float_is_refused_the_same_way():
    """An infinite score ratio is refused the same way, not by int(inf)."""
    with pytest.raises(ValueError, match="shots_per_round_policy_score_floor"):
        policies.shots_of_round_with_fixed_shots_to_lowest_scored_state(np.array([1.0, 1e-310]), 10)
