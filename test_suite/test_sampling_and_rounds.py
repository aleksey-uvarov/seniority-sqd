"""The adaptive rounds: shot policies, stopping rules, exact integer shot splits, per-state seeding,
flat draws, and a draw-for-draw golden run of the whole loop with sector admission (H6, fixture
test_suite/data/sector_admission_without_a_pool_fixtures.json).
"""
import itertools
import json
import math
import os

import numpy as np
import pandas as pd
import pytest
from pyscf import ao2mo, gto, scf, tools

import adaptive_round_policies as policies
import utils_sample_reallocation_optimized as sampler
from fcidump_orbene import fcidump_to_utilcsf
from utilcsf import obt_phys_spatial_to_spin, occupation_decimals, tbt_phys_spatial_to_spin
from utils_sample_reallocation_optimized import adaptive_sample, make_pyci_diagonalizer, ReoptScorerArgs


# --- Shot policies and stopping rule


lowest = policies.shots_of_round_with_fixed_shots_to_lowest_scored_state


highest = policies.shots_of_round_with_fixed_shots_to_highest_scored_state


def test_lowest_scored_rule_gives_the_lowest_funded_state_the_fixed_shots():
    shots, funded = lowest(np.array([4.0, 1.0, 2.0]), 10)
    assert shots == 10 * (4 + 1 + 2) and funded.tolist() == [True, True, True]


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


def test_a_round_beyond_what_the_multinomial_can_draw_is_refused_and_names_the_floor():
    """A round past 2^63 - 1 shots is refused, naming the floor, instead of overflowing later."""
    scores = np.array([4.0, 1.0, 1e-20])
    with pytest.raises(ValueError, match="shots_per_round_policy_score_floor"):
        policies.shots_of_round_with_fixed_shots_to_lowest_scored_state(scores, 1000)
    shots, funded = policies.shots_of_round_with_fixed_shots_to_lowest_scored_state(scores, 1000, score_floor=1e-6)
    assert shots == 5000 and funded.tolist() == [True, True, False]
    # just below the limit a round is drawn
    assert policies.shots_of_round_with_fixed_shots_to_lowest_scored_state(np.array([2.0 ** 52, 1.0]), 1)[0] == 2 ** 52 + 1


# --- Golden run of the loop with sector admission


_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


THRESHOLD = 1e-6


FIXTURES = os.path.join(_ROOT, "test_suite", "data", "sector_admission_without_a_pool_fixtures.json")


SCORERS = {"exact_pt": sampler.make_en_scorer, "uniform": lambda args: sampler.make_uniform_scorer()}


@pytest.fixture(scope="module")
def h6(tmp_path_factory):
    """H6 chain; one state per open-shell pattern (32 sectors), random amplitudes over the sector's whole determinant set."""
    mol = gto.M(atom="; ".join(f"H 0 0 {1.3 * i}" for i in range(6)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    path = str(tmp_path_factory.mktemp("h6") / "h6_no_pool")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff), 6, 6,
                                 nuc=mf.energy_nuc(), ms=0)
    Enuc, obt_s, tbt_s, _, nelec = fcidump_to_utilcsf(tools.fcidump.read(path), mo_energy_file=None, verbose=False, source="diag_h1")
    by_sector = {}
    for alpha, beta in itertools.product(itertools.combinations(range(6), 3), repeat=2):
        occupation = np.zeros(12)
        occupation[[2 * p for p in alpha]] = 1.0
        occupation[[2 * p + 1 for p in beta]] = 1.0
        by_sector.setdefault(sum(1 << p for p in set(alpha) ^ set(beta)), []).append(occupation)
    # ranks as main.py's: by seniority, then by the open-shell set
    masks = sorted(by_sector, key=lambda m: (bin(m).count("1"), [p for p in range(6) if m >> p & 1]))
    states, tags = {}, {}
    for rank, mask in enumerate(masks):
        amplitudes = np.random.default_rng([11, rank]).normal(size=len(by_sector[mask]))
        states[mask] = [by_sector[mask], occupation_decimals(np.array(by_sector[mask])).tolist(), amplitudes / np.linalg.norm(amplitudes)]
        tags[mask] = (f"ucsf_{rank}|ndets={len(by_sector[mask])}|lead_sen={bin(mask).count('1')}", rank)
    return dict(path=path, nelec=nelec, Enuc=Enuc, obt=obt_phys_spatial_to_spin(obt_s), tbt=tbt_phys_spatial_to_spin(tbt_s),
                masks=masks, states=states, tags=tags)


def _args(h6):
    return sampler.ReoptScorerArgs(Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"], fcidump_path=h6["path"], nelec=h6["nelec"],
                                   diagonalize_fn=sampler.make_pyci_diagonalizer(h6["path"], h6["nelec"]),
                                   explicit_access_to_qsense_amplitudes=False)


def _without_a_pool(h6, shots, rounds, scorer, built=None, **keywords):
    seed = h6["masks"][0]
    args = _args(h6)

    def sector_states(masks, bag, E0, psi0):
        if built is not None:
            built.append(list(masks))
        return {mask: h6["states"][mask] for mask in masks}, {}

    options = dict(rank_of_uid={h6["tags"][seed][0]: 0}, sector_tag_fn=h6["tags"].get, sector_states_fn=sector_states,
                   sector_admission_scorer="support_residual_norm", sector_admission_threshold=THRESHOLD)
    options.update(keywords)
    return sampler.adaptive_sample(
        tagged_states=[(h6["states"][seed], h6["tags"][seed][0])], total_shots=shots, wisdom={h6["tags"][seed][0]: 1.0},
        scorer=scorer(args), rng=np.random.default_rng(0), scorer_args=args, adaptation=1.0, n_rounds=rounds, per_state_seed=5,
        **options)


@pytest.fixture(scope="module")
def recorded():
    with open(FIXTURES) as handle:
        fixtures = json.load(handle)
    assert fixtures["threshold"] == THRESHOLD
    return {(case["scorer"], case["shots"], case["rounds"]): case for case in fixtures["cases"]}


@pytest.mark.parametrize("scorer", sorted(SCORERS))
@pytest.mark.parametrize("shots, rounds", [(3000, 3), (20000, 5)])
def test_a_run_draws_what_the_same_run_over_a_pool_of_every_sectors_state_drew(h6, recorded, shots, rounds, scorer):
    case = recorded[(scorer, shots, rounds)]
    built = []
    bag, used, history, summary = _without_a_pool(h6, shots, rounds, SCORERS[scorer], built)
    assert [int(sd[1][0]) for sd in bag] == case["bag"] and len(bag) > 100
    assert used == case["shots_by_uid"] and sum(used.values()) == shots
    assert len(summary) == len(case["summary"]) == rounds
    for mine, theirs in zip(summary, case["summary"]):
        assert all(mine[k] == theirs[k] for k in ("round", "n_active", "n_admitted", "n_newly_admitted",
                                                  "new_this_round", "cumulative_unique_dets"))
        assert mine["E0"] == pytest.approx(theirs["E0"], rel=0, abs=1e-9)
    assert summary[1]["n_newly_admitted"] > 3
    # the same rows: every state that was ever active, and every sector that was scored and not admitted (its score, no shots)
    # except sectors whose score is zero by symmetry: whether rounding leaves them ~1e-30 or drops them depends on the machine
    def is_rounding(row):
        return not row["active"] and row["admission_score"] is not None and row["admission_score"] < 1e-20
    rows = {(row["round"], row["uid"]): row for row in history if not is_rounding(row)}
    rows_recorded = {(row["round"], row["uid"]): row for row in case["history"] if not is_rounding(row)}
    assert set(rows) == set(rows_recorded)
    for key, theirs in rows_recorded.items():
        mine = rows[key]
        assert all(mine[k] == theirs[k] for k in ("shots_round_total", "shots_cumulative", "new_dets_this_round", "seen_count", "active"))
        for k in ("score", "admission_score"):
            assert mine[k] is None if theirs[k] is None else mine[k] == pytest.approx(theirs[k], rel=1e-8, abs=1e-14)
        assert mine["admission_support_residual_norm"] == mine["admission_score"]
    # every sector was built once, in the round that admitted it, in rank order
    ranks = [[h6["tags"][mask][1] for mask in masks] for masks in built]
    assert ranks == case["built_ranks"]
    assert all(r == sorted(r) for r in ranks) and len(set(itertools.chain(*ranks))) == sum(map(len, ranks)) == len(used) - 1


def test_a_sector_scored_below_the_threshold_keeps_its_row_and_draws_nothing(h6):
    low = _without_a_pool(h6, 3000, 2, sampler.make_en_scorer)[2]
    scores = sorted(row["admission_score"] for row in low if row["round"] == 2 and row["admission_score"] is not None
                    and row["admission_score"] > 1e-20)      # smaller ones are rounding of zero
    threshold = (scores[len(scores) // 2 - 1] + scores[len(scores) // 2]) / 2
    history = _without_a_pool(h6, 3000, 2, sampler.make_en_scorer, sector_admission_threshold=threshold)[2]
    refused = [row for row in history if row["round"] == 2 and row["admission_score"] is not None
               and 1e-20 < row["admission_score"] < threshold]
    assert len(refused) == len(scores) // 2 > 0
    assert not any(row["active"] or row["shots_round_total"] for row in refused)


def test_admission_and_the_exact_pt_scorer_of_a_round_share_one_residual(h6, monkeypatch):
    calls = []
    residual_outside_bag = sampler.residual_outside_bag
    monkeypatch.setattr(sampler, "residual_outside_bag", lambda *a, **k: calls.append(len(a[0])) or residual_outside_bag(*a, **k))
    _, _, _, summary = _without_a_pool(h6, 3000, 3, sampler.make_en_scorer)
    # one residual per round with a ground state (rounds 2 and 3), on that round's bag
    assert calls == [row["cumulative_unique_dets"] for row in summary[:2]]


def test_a_sector_the_run_does_not_admit_is_neither_scored_nor_built(h6):
    """sector_tag_fn returns None for sectors outside the run (here: above seniority 2): they get no row and no state."""
    built = []
    tags = {mask: tag for mask, tag in h6["tags"].items() if bin(mask).count("1") <= 2}
    seed = h6["masks"][0]
    args = _args(h6)
    _, used, history, _ = sampler.adaptive_sample(
        tagged_states=[(h6["states"][seed], tags[seed][0])], total_shots=5000, wisdom={tags[seed][0]: 1.0},
        scorer=sampler.make_en_scorer(args), rng=np.random.default_rng(0), scorer_args=args, adaptation=1.0, n_rounds=3,
        per_state_seed=5, sector_admission_scorer="support_residual_norm", sector_admission_threshold=THRESHOLD,
        rank_of_uid={tags[seed][0]: 0}, sector_tag_fn=tags.get,
        sector_states_fn=lambda masks, *_: (built.append(list(masks)) or {m: h6["states"][m] for m in masks}, {}))
    assert built and all(bin(m).count("1") == 2 for masks in built for m in masks)
    assert {row["uid"] for row in history} <= {tag[0] for tag in tags.values()} and len(used) > 1


# --- Score-driven rounds and exact shot splits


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


def test_a_round_whose_solve_fails_stops_the_run_with_its_error(h6):
    """A failed solve raises out of the loop: the run fails and is rerun, never recorded as ended."""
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
    with pytest.raises(RuntimeError, match="a failed solve"):
        sampler.adaptive_sample(
            [(h6["states"][seed], uid)], None, {uid: 1.0}, sampler.make_en_scorer(args), np.random.default_rng(0), args,
            adaptation=1.0, n_rounds=None, per_state_seed=5,
            shots_of_round_fn=policies.shots_of_round_function("fixed_shots_to_highest_scored_state", 3),
            stop_reason_fn=lambda rows: None)
    assert len(calls) == 2      # 3 shots leave determinants of the seed state unseen, so round 2 draws and solves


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


# --- Per-state seeding


@pytest.fixture(scope="module")
def h4(tmp_path_factory):
    mol = gto.M(atom="H 0 0 0; H 0 0 1.0; H 0 0 2.1; H 0 0 3.3", basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    h2 = ao2mo.kernel(mol, mf.mo_coeff)
    path = str(tmp_path_factory.mktemp("h4") / "h4_per_state_seeding")
    tools.fcidump.from_integrals(path, h1, h2, norb, mol.nelectron, nuc=mf.energy_nuc(), ms=0)
    Enuc, obt_s, tbt_s, _, nelec = fcidump_to_utilcsf(
        tools.fcidump.read(path), mo_energy_file=None, verbose=False, source="diag_h1")
    return dict(path=path, norb=norb, nelec=nelec, Enuc=Enuc,
                obt=obt_phys_spatial_to_spin(obt_s), tbt=tbt_phys_spatial_to_spin(tbt_s))


def _occ(alpha, beta, norb):
    occ = np.zeros(2 * norb, dtype=int)
    occ[[2 * p for p in alpha]] = 1
    occ[[2 * p + 1 for p in beta]] = 1
    return occ


def _state(dets):
    """A normalized state over `dets` with geometrically decaying amplitudes, so small
    budgets miss many determinants."""
    amps = 0.8 ** np.arange(len(dets))
    return [list(dets), [int("".join(map(str, d)), 2) for d in dets], amps / np.linalg.norm(amps)]


@pytest.fixture(scope="module")
def two_states(h4):
    norb = h4["norb"]
    dets = [_occ(a, b, norb) for a in itertools.combinations(range(norb), 2)
            for b in itertools.combinations(range(norb), 2)]              # all 36 (2a, 2b) dets
    first, second = _state(dets[:18]), _state(dets[18:])
    return [(first, "other"), (second, "watched")], set(second[1])


def _sampled(h4, states, shots, wisdom, seed, per_state):
    args = ReoptScorerArgs(Enuc=h4["Enuc"], obt=h4["obt"], tbt=h4["tbt"],
                           fcidump_path=h4["path"], nelec=h4["nelec"],
                           diagonalize_fn=make_pyci_diagonalizer(h4["path"], h4["nelec"]),
                           eigensolver_tol=1e-10)
    sds, _, _, _ = adaptive_sample(
        tagged_states=states, total_shots=shots, wisdom=wisdom,
        scorer=lambda snap, ctx: 1.0, rng=np.random.default_rng(seed), scorer_args=args,
        adaptation=0.0, n_rounds=1,
        per_state_seed=seed if per_state else None)
    return {sd[1][0] for sd in sds}


def test_a_states_draws_ignore_the_other_states_shot_count(h4, two_states):
    # "watched" (index 1) gets 40 shots in both runs; "other" (index 0) gets 40, then 120.
    states, watched = two_states
    changed_without_the_flag = 0
    for seed in range(5):
        runs = {per_state: [_sampled(h4, states, shots, wisdom, seed, per_state) & watched
                            for shots, wisdom in ((80, {"other": 0.5, "watched": 0.5}),
                                                  (160, {"other": 0.75, "watched": 0.25}))]
                for per_state in (True, False)}
        assert runs[True][0] == runs[True][1]
        changed_without_the_flag += runs[False][0] != runs[False][1]
    assert changed_without_the_flag > 0     # the shared stream does feel the other state


def test_samples_nest_across_budgets(h4, two_states):
    states, _ = two_states
    wisdom = {"other": 0.5, "watched": 0.5}
    strictly_smaller = 0
    for seed in range(5):
        small = _sampled(h4, states, 40, wisdom, seed, per_state=True)
        large = _sampled(h4, states, 400, wisdom, seed, per_state=True)
        assert small <= large
        strictly_smaller += small < large
    assert strictly_smaller > 0


# --- Flat draws


def _state_flat_sampling_within_each_state(n, decay=0.5):
    """A normalized state over n determinants (4 spatial orbitals, 2 alpha + 2 beta) with fast-decaying amplitudes: under |c|^2 the
    last ones are never drawn in a few hundred shots, under flat draws every one is."""
    dets = [np.array([int(b) for b in f"{i:08b}"]) for i in range(n)]
    amps = decay ** np.arange(n)
    return [dets, [int("".join(map(str, d)), 2) for d in dets], amps / np.linalg.norm(amps)]


def test_without_the_flag_sample_from_csf_draws_exactly_as_before():
    from main import sample_from_csf
    state = _state_flat_sampling_within_each_state(18)
    drawn = [sd[1][0] for sd in sample_from_csf(state, n_shots=500, rng=np.random.default_rng(4))]
    before = np.random.default_rng(4).choice(18, 500, p=np.abs(np.array(state[2])) ** 2)     # the code of every recorded run
    assert drawn == [state[1][i] for i in before]


def test_sample_from_csf_draws_every_determinant_alike():
    from main import sample_from_csf
    state = _state_flat_sampling_within_each_state(18)
    draws = sample_from_csf(state, n_shots=18_000, rng=np.random.default_rng(0), flat=True)
    counts = pd.Series([sd[1][0] for sd in draws]).value_counts()
    assert len(counts) == 18 and (counts - 1000).abs().max() < 5 * np.sqrt(1000)       # binomial sd about sqrt(N p) = 31
    squared = pd.Series([sd[1][0] for sd in sample_from_csf(state, n_shots=18_000, rng=np.random.default_rng(0))]).value_counts()
    assert squared.max() > 10_000        # |c_0|^2 = 0.75
    with pytest.raises(ValueError, match="pick_top"):
        sample_from_csf(state, n_shots=10, method="pick_top", flat=True)
