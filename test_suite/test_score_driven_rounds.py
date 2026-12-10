"""adaptive_sample with score-driven rounds (shots_of_round_fn, stop_reason_fn; adaptive_round_policies), the not-squared
admission and allocation scores, and the summed D_res columns of the round summary. On the H6 case of
test_sector_admission_without_a_pool (32 sectors, one state each, admission from the closed-shell sector). The fixed mode is
pinned by that file's fixtures and by every other golden test of the suite."""
import math
import os
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import adaptive_round_policies as policies  # noqa: E402
import utils_sample_reallocation_optimized as sampler  # noqa: E402
from test_suite.test_sector_admission_without_a_pool import THRESHOLD, _args, _without_a_pool, h6  # noqa: E402,F401


def _score_driven(h6, scorer, shots_policy, fixed_shots, threshold, score_floor=None, **keywords):
    return _without_a_pool(
        h6, None, None, scorer,
        shots_of_round_fn=policies.shots_of_round_function(shots_policy, fixed_shots, score_floor=score_floor),
        stop_reason_fn=policies.stop_reason_function("until_energy_lowering_below_threshold", threshold), **keywords)


def test_a_run_ends_when_a_round_lowers_the_energy_by_less_than_the_threshold(h6):
    bag, used, history, summary = _score_driven(h6, sampler.make_en_scorer, "fixed_shots_to_highest_scored_state", 2000, 1e-3)
    assert summary[-1]["stop_reason"] == policies.ENERGY_LOWERING_BELOW_THRESHOLD
    assert all(row["stop_reason"] is None for row in summary[:-1]) and len(summary) >= 2
    lowerings = [a["E0"] - b["E0"] for a, b in zip(summary, summary[1:])]
    assert lowerings[-1] < 1e-3 and all(x >= 1e-3 for x in lowerings[:-1])
    # round 1: the fixed shots on the one seed state; later rounds: the rule on the round's scores
    assert summary[0]["shots_round"] == 2000 and summary[0]["n_admitted"] == 1
    for row in summary[1:]:
        scores = np.array([h["score"] for h in history if h["round"] == row["round"] and h["active"]])
        expected = math.ceil(2000 * float(np.sum(scores[scores > 0] / scores.max())))
        assert row["shots_round"] == expected
        assert sum(h["shots_round_total"] for h in history if h["round"] == row["round"]) == expected
        top = max((h for h in history if h["round"] == row["round"] and h["active"]), key=lambda h: h["score"])
        assert abs(top["shots_round_total"] - 2000) <= 1        # the highest-scored state gets b (up to the split's rounding)
    assert sum(used.values()) == sum(row["shots_round"] for row in summary)
    assert len(bag) == summary[-1]["cumulative_unique_dets"]


def test_only_the_highest_scored_state_is_sampled_and_never_more_than_b(h6):
    _, used, history, summary = _score_driven(h6, sampler.make_en_scorer, "fixed_shots_to_highest_scored_state_only", 2000, 1e-3)
    assert summary[-1]["stop_reason"] == policies.ENERGY_LOWERING_BELOW_THRESHOLD and len(summary) >= 3
    for row in summary[1:]:
        active = [h for h in history if h["round"] == row["round"] and h["active"]]
        top = max(h["score"] for h in active)
        assert row["shots_round"] == 2000 * sum(h["score"] == top for h in active)      # b, or b per state tied at the top
        assert all(h["shots_round_total"] <= 2000 for h in active)
        assert all(h["shots_round_total"] == 0 for h in active if h["score"] < top)
    assert sum(used.values()) == sum(row["shots_round"] for row in summary)


def test_a_run_ends_when_no_state_reaches_the_floor(h6):
    """A floor above every round-2 score: round 2 is recorded with 0 shots, its scores and its candidates' admission scores, it
    repeats round 1's E0 and is neither sampled nor solved."""
    bag, used, history, summary = _score_driven(h6, sampler.make_en_scorer, "fixed_shots_to_lowest_scored_state", 500, 1e-9,
                                                score_floor=1e3)
    assert [row["stop_reason"] for row in summary] == [None, policies.NO_SCORE_LEFT]
    first, last = summary
    assert last["shots_round"] == 0 and last["new_this_round"] == 0 and last["E0"] == first["E0"]
    assert last["cumulative_unique_dets"] == first["cumulative_unique_dets"] == len(bag)
    round_two = [h for h in history if h["round"] == 2]
    assert all(h["shots_round_total"] == 0 for h in round_two)
    assert any(h["score"] is not None and h["score"] > 0 for h in round_two)
    assert any(h["admission_score"] is not None for h in round_two)
    assert sum(used.values()) == 500


def test_score_driven_draws_take_one_multinomial_per_state_and_no_memory_per_shot(h6):
    """10^9 shots in round 1: choice() would hold one index per shot (8 GB); the multinomial holds the listed determinants."""
    bag, used, _, summary = _score_driven(h6, sampler.make_en_scorer, "fixed_shots_to_highest_scored_state", 10 ** 9, 1.0)
    assert summary[0]["shots_round"] == 10 ** 9 and sum(used.values()) >= 10 ** 9
    seed_state = h6["states"][h6["masks"][0]]
    assert summary[0]["new_this_round"] == len(seed_state[0])        # every listed determinant of the seed drawn


def test_the_options_of_score_driven_rounds_are_checked(h6):
    shots = policies.shots_of_round_function("fixed_shots_to_highest_scored_state", 100)
    stop = policies.stop_reason_function("until_energy_lowering_below_threshold", 1e-5)
    scorer = sampler.make_en_scorer
    with pytest.raises(ValueError, match="go together"):
        _without_a_pool(h6, None, None, scorer, shots_of_round_fn=shots)
    with pytest.raises(ValueError, match="go together"):
        _without_a_pool(h6, None, None, scorer, stop_reason_fn=stop)
    with pytest.raises(ValueError, match="no total shots and no number of rounds"):
        _without_a_pool(h6, 3000, None, scorer, shots_of_round_fn=shots, stop_reason_fn=stop)
    with pytest.raises(ValueError, match="no total shots and no number of rounds"):
        _without_a_pool(h6, None, 3, scorer, shots_of_round_fn=shots, stop_reason_fn=stop)
    with pytest.raises(ValueError, match="adaptation 1"):
        seed = h6["masks"][0]
        args = _args(h6)
        sampler.adaptive_sample([(h6["states"][seed], h6["tags"][seed][0])], None, {h6["tags"][seed][0]: 1.0}, scorer(args),
                                np.random.default_rng(0), args, adaptation=0.5, n_rounds=None, shots_of_round_fn=shots,
                                stop_reason_fn=stop)
    with pytest.raises(ValueError, match="first_round_uniform_frac"):
        _without_a_pool(h6, None, None, scorer, shots_of_round_fn=shots, stop_reason_fn=stop, first_round_uniform_frac="1/3")
    with pytest.raises(ValueError, match="needs a total number of shots and a number of rounds"):
        _without_a_pool(h6, None, None, scorer)


def test_the_not_squared_admission_score_at_the_root_of_the_threshold_admits_the_same_sectors(h6):
    squared = _without_a_pool(h6, 3000, 3, sampler.make_en_scorer)
    root = _without_a_pool(h6, 3000, 3, sampler.make_en_scorer, sector_admission_scorer="support_residual_norm_not_squared",
                           sector_admission_threshold=math.sqrt(THRESHOLD))
    assert [int(sd[1][0]) for sd in root[0]] == [int(sd[1][0]) for sd in squared[0]] and root[1] == squared[1]
    rows = {(h["round"], h["uid"]): h for h in squared[2]}
    for h in root[2]:
        theirs = rows[(h["round"], h["uid"])]
        assert h["admission_support_residual_norm"] == theirs["admission_support_residual_norm"]       # D_res (Ha^2) in both
        if h["admission_score"] is not None:
            assert h["admission_score"] == pytest.approx(math.sqrt(theirs["admission_score"]), rel=1e-12)


@pytest.mark.parametrize("amplitude_access", [False, True])
def test_the_not_squared_residual_norm_is_the_root_of_the_residual_norm(h6, amplitude_access):
    """Round 1 is uniform, so round 2 scores the same states with the same draws behind them: one score is the root of the other."""
    def scorer(squared):
        def make(args):
            args.explicit_access_to_qsense_amplitudes = amplitude_access
            return sampler.make_residual_norm_scorer(args, squared=squared)
        return make
    _, _, history_squared, _ = _without_a_pool(h6, 3000, 2, scorer(True))
    _, _, history_root, _ = _without_a_pool(h6, 3000, 2, scorer(False))
    squared = {h["uid"]: h["score"] for h in history_squared if h["round"] == 2 and h["score"] is not None}
    root = {h["uid"]: h["score"] for h in history_root if h["round"] == 2 and h["score"] is not None}
    assert squared.keys() == root.keys() and len(squared) > 3 and any(v > 0 for v in squared.values())
    assert all(root[u] == pytest.approx(math.sqrt(squared[u]), rel=1e-12, abs=0) for u in squared)


def test_the_summed_support_residual_norms_of_a_round_split_its_candidates(h6):
    _, _, history, summary = _without_a_pool(h6, 3000, 3, sampler.make_en_scorer)
    assert summary[0]["summed_dres_newly_admitted"] is None and summary[0]["summed_dres_left_outside"] is None
    for row in summary[1:]:
        candidates = [h for h in history if h["round"] == row["round"] and h["admission_support_residual_norm"] is not None]
        admitted = [h for h in candidates if h["active"]]
        assert len(admitted) == row["n_newly_admitted"] and len(candidates) == row["n_candidates"]
        assert row["summed_dres_newly_admitted"] == pytest.approx(sum(h["admission_support_residual_norm"] for h in admitted), rel=1e-12)
        assert row["summed_dres_left_outside"] == pytest.approx(
            sum(h["admission_support_residual_norm"] for h in candidates if not h["active"]), rel=1e-12)
        assert all(h["admission_support_residual_norm"] > THRESHOLD for h in admitted)
        assert all(h["admission_support_residual_norm"] <= THRESHOLD for h in candidates if not h["active"])


def test_a_round_whose_solve_fails_ends_the_run_whatever_the_rounds_rule(h6):
    """A failed solve ends the run in the loop, even under a rule that never stops it."""
    args = _args(h6)
    solve, calls = args.diagonalize_fn, []

    def solve_failing_in_round_two(all_sds, tol=None):
        calls.append(len(all_sds))
        if len(calls) == 2:
            raise RuntimeError("a failed solve")
        return sampler._call_diagonalize(solve, all_sds, tol)

    args.diagonalize_fn = solve_failing_in_round_two
    seed = h6["masks"][0]
    uid = h6["tags"][seed][0]
    _, _, _, summary = sampler.adaptive_sample(
        [(h6["states"][seed], uid)], None, {uid: 1.0}, sampler.make_en_scorer(args), np.random.default_rng(0), args,
        adaptation=1.0, n_rounds=None, per_state_seed=5,
        shots_of_round_fn=policies.shots_of_round_function("fixed_shots_to_highest_scored_state", 3),
        stop_reason_fn=lambda rows: None)
    # 3 shots leave determinants of the seed state unseen, so round 2 draws and solves
    assert [row["stop_reason"] for row in summary] == [None, policies.NO_GROUND_STATE]
    assert summary[-1]["shots_round"] > 0 and summary[-1]["E0"] is None and len(calls) == 2


def test_a_round_past_two_to_the_53_shots_is_split_in_exact_integers():
    """Past 2^53 shots the exact split sums to the round and keeps each share within one shot."""
    from fractions import Fraction
    scores = np.array([1e-2, 1e-3, 1e-16])
    budget = 110000000000000992
    alloc = sampler._distribute_weighted_exactly(["a", "b", "c"], scores, budget)
    assert sum(alloc.values()) == budget
    total = sum(Fraction(float(s)) for s in scores)
    for uid, s in zip("abc", scores):
        assert abs(alloc[uid] - budget * Fraction(float(s)) / total) < 1
    assert sampler._distribute_weighted_exactly(["a", "b", "c"], np.array([3.0, 1.0, 0.0]), 2 ** 60) == {
        "a": 3 * 2 ** 58, "b": 2 ** 58, "c": 0}


def test_a_score_driven_round_of_two_to_the_60_shots_draws_exactly_that_many(h6):
    """A 2^60-shot round: the round's shots and the states' shots agree exactly."""
    def shots_of_round(scores, n_states):
        return (100 * n_states, np.ones(n_states, dtype=bool)) if scores is None else (2 ** 60, scores > 0)

    _, used, history, summary = _without_a_pool(h6, None, None, sampler.make_en_scorer, shots_of_round_fn=shots_of_round,
                                                stop_reason_fn=lambda rows: "stopped by the test" if len(rows) == 2 else None)
    assert summary[1]["shots_round"] == 2 ** 60
    assert sum(h["shots_round_total"] for h in history if h["round"] == 2) == 2 ** 60
    assert sum(used.values()) == 100 + 2 ** 60


def test_a_round_past_two_to_the_40_shots_is_split_exactly_and_gives_an_unfunded_state_nothing():
    """The float split sums to a 7.5e15-shot round yet funds the zero-weight state with a shot; the exact split does not."""
    uids, weights, budget = ["a", "b", "c"], np.array([0.645, 0.0, 0.37]), 7494218650048626
    float_split = sampler._distribute_weighted(uids, weights / weights.sum(), budget)
    assert sum(float_split.values()) == budget and float_split["b"] == 1
    split = sampler._split_score_driven_round(uids, weights, budget)
    assert split == sampler._distribute_weighted_exactly(uids, weights, budget) and split["b"] == 0
    below = sampler.LARGEST_BUDGET_SPLIT_IN_FLOATS
    assert sampler._split_score_driven_round(uids, weights, below) == sampler._distribute_weighted(uids, weights / weights.sum(), below)


def test_a_round_whose_float_split_loses_a_shot_is_split_exactly_and_other_rounds_as_before():
    """A float split one shot off (near 2^52) is redone exactly; other rounds keep the float split."""
    uids, weights = ["a", "b", "c"], np.array([0.7564671103596112, 0.11710640805159289, 0.24734122040485584])
    budget = 8135123662134712
    assert sum(sampler._distribute_weighted(uids, weights / weights.sum(), budget).values()) == budget + 1
    assert sum(sampler._split_score_driven_round(uids, weights, budget).values()) == budget
    for small in (1, 7, 2000, 10 ** 9):
        assert sampler._split_score_driven_round(uids, weights, small) == sampler._distribute_weighted(uids, weights / weights.sum(),
                                                                                                      small)
