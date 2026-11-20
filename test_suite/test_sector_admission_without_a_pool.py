"""adaptive_sample with sector admission (sector_states_fn): a state exists only once its sector is admitted.

The reference is test_suite/data/sector_admission_without_a_pool_fixtures.json, recorded from the code of commit 219b9ba5,
the last one that could also run the same case over a pool that held every sector's state from the start (gradual sector
growth with every sector open from round 2, D_res admission). There the two drew the same determinants with the same shots
in every round (the pool was not part of the method, only a way to run it), and the record holds what they drew.
Recorded by test_suite/data/record_sector_admission_without_a_pool_fixtures.py, which runs on that commit only."""
import itertools
import json
import os
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from pyscf import ao2mo, gto, scf, tools  # noqa: E402

import utils_sample_reallocation_optimized as sampler  # noqa: E402
from fcidump_orbene import fcidump_to_utilcsf  # noqa: E402
from utilcsf import obt_phys_spatial_to_spin, occupation_decimals, tbt_phys_spatial_to_spin  # noqa: E402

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
        assert all(mine[k] == theirs[k] for k in ("round", "n_active", "n_admitted", "n_candidates", "n_newly_admitted",
                                                  "new_this_round", "cumulative_unique_dets"))
        assert mine["E0"] == pytest.approx(theirs["E0"], rel=0, abs=1e-9)
    assert summary[1]["n_newly_admitted"] > 3
    # the same rows: every state that was ever active, and every sector that was scored and not admitted (its score, no shots)
    rows = {(row["round"], row["uid"]): row for row in history}
    rows_recorded = {(row["round"], row["uid"]): row for row in case["history"]}
    assert set(rows) == set(rows_recorded)
    for key, theirs in rows_recorded.items():
        mine = rows[key]
        assert all(mine[k] == theirs[k] for k in ("shots_round_total", "shots_cumulative", "new_dets_this_round", "seen_count", "active"))
        for k in ("score", "admission_score"):
            assert mine[k] is None if theirs[k] is None else mine[k] == pytest.approx(theirs[k], rel=1e-8, abs=1e-14)
        assert mine["admission_support_residual_norm"] == mine["admission_score"]
    assert any(row["admission_score"] is not None and not row["active"] for row in history)
    # every sector was built once, in the round that admitted it, in rank order
    ranks = [[h6["tags"][mask][1] for mask in masks] for masks in built]
    assert ranks == case["built_ranks"]
    assert all(r == sorted(r) for r in ranks) and len(set(itertools.chain(*ranks))) == sum(map(len, ranks)) == len(used) - 1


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


def test_a_window_narrower_than_the_orbital_space_keeps_only_its_determinants_in_a_sectors_residual(h6):
    """CSF window orbitals 1-4 of H6 (orbital 0 a doubly occupied core, orbital 5 empty): H also reaches determinants with the
    core pair excited or a pair in orbital 5, which carry a window sector's open-shell pattern. residual_outside_bag with the
    window sums a sector's D_res over the window's determinants only (found by the 2026-11-18 review: without it the sum was
    18 % larger for two sectors of this case)."""
    from utilcsf import Helm_between_SDs
    dets = [occupation for mask in h6["masks"] for occupation in h6["states"][mask][0]]
    in_window = [d for d in dets if d[0] == d[1] == 1.0 and d[10] == d[11] == 0.0]
    bag = [d for d in in_window if all(d[2 * p] == d[2 * p + 1] for p in range(6))]          # the closed-shell ones
    assert len(bag) == 6 and len(in_window) == 36
    sds = [[[d], [int(occupation_decimals(d[None, :])[0])], np.array([1.0])] for d in bag]
    _, psi0 = sampler.make_pyci_diagonalizer(h6["path"], h6["nelec"])(sds, tol=1e-12)
    helm_psi0 = sampler.pyci_to_interleaved_phase(np.array(bag)) * psi0
    in_bag = {sd[1][0] for sd in sds}

    def explicit(determinants):
        norms = {}
        for d in determinants:
            if int(occupation_decimals(d[None, :])[0]) not in in_bag:
                r = sum(c * Helm_between_SDs(h6["Enuc"], h6["obt"], h6["tbt"], d, b, lrdm=False) for c, b in zip(helm_psi0, bag))
                mask = int(sampler.open_shell_masks(d[None, :])[0])
                norms[mask] = norms.get(mask, 0.0) + r * r
        return norms

    confined = sampler.sector_residual_norms(sampler.residual_outside_bag(sds, psi0, h6["path"], h6["nelec"], orbital_window=(1, 4)))
    everywhere = sampler.sector_residual_norms(sampler.residual_outside_bag(sds, psi0, h6["path"], h6["nelec"]))
    expected, expected_everywhere = explicit(in_window), explicit(dets)
    assert all(confined.get(m, 0.0) == pytest.approx(v, abs=1e-12) for m, v in expected.items()) and set(confined) <= set(expected)
    assert all(everywhere.get(m, 0.0) == pytest.approx(v, abs=1e-12) for m, v in expected_everywhere.items())
    larger = [m for m in expected if everywhere.get(m, 0.0) > 1.05 * expected[m] > 1e-6]
    assert larger                                          # the determinants outside the window do carry residual
    # round_residual_outside_bag reads the window from the scorer arguments
    args = _args(h6)
    args.orbital_window = (1, 4)
    assert sampler.sector_residual_norms(sampler.round_residual_outside_bag(args, sds, 0.0, psi0)) == confined


def test_the_options_of_sector_admission_are_checked(h6):
    scorer = sampler.make_en_scorer
    with pytest.raises(ValueError, match="sector_tag_fn"):
        _without_a_pool(h6, 3000, 3, scorer, sector_tag_fn=None)
    with pytest.raises(ValueError, match="sector_states_fn go together"):       # no state of a sector exists before it is admitted
        _without_a_pool(h6, 3000, 3, scorer, sector_states_fn=None)
    with pytest.raises(ValueError, match="both its scorer and its threshold"):
        _without_a_pool(h6, 3000, 3, scorer, sector_admission_threshold=None)
    with pytest.raises(ValueError, match="known: support_residual_norm, support_residual_norm_not_squared"):
        _without_a_pool(h6, 3000, 3, scorer, sector_admission_scorer="two_state_energy_lowering")
    for bad in (0.0, float("nan")):
        with pytest.raises(ValueError, match="must be > 0"):
            _without_a_pool(h6, 3000, 3, scorer, sector_admission_threshold=bad)
    with pytest.raises(TypeError):              # the growth schedule and the pool of states are gone
        _without_a_pool(h6, 3000, 3, scorer, gradual_sector_growth=True, initial_sectors=[0], sector_step=6)
    with pytest.raises(ValueError, match="round 2 has 3 shots for [0-9]+ active states"):
        _without_a_pool(h6, 9, 3, scorer)           # round 2 admits more sectors than it has shots
