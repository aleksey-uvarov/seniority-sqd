"""ResidualOutsideBagAcrossRounds (bug ledger O-67): the residual of a bag growing round after round equals residual_outside_bag
byte for byte, with every row kept or, past the memory limit, the rows that fit; a bag that does not extend the last one goes
to residual_outside_bag; determinant ranks are distinct."""
import os
import sys
from typing import Any, List

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import utils_sample_reallocation_optimized as sampler  # noqa: E402
from residual_outside_bag_across_rounds import ResidualOutsideBagAcrossRounds, determinant_ranks  # noqa: E402

FCIDUMP = os.path.join(os.path.dirname(__file__), "..", "hamiltonians", "N2_at_different_stretch_distances", "10o",
                       "minimal_examples_no_cheating_orbenes", "n2_1_10_ccpvdz_10o10e_FCIDUMP")
NELEC, NORB = 10, 10
# the bag after each round: one determinant added, many, none
BAG_SIZES = [40, 300, 301, 1200, 1200]
ROWS_PER_OPERATOR = 64
NO_MEMORY_LIMIT = 2 ** 40

pytestmark = pytest.mark.skipif(not os.path.exists(FCIDUMP), reason="N2 (10e,10o) FCIDUMP not present")


def every_determinant() -> np.ndarray:
    import pyci
    wfn = pyci.fullci_wfn(NORB, NELEC // 2, NELEC // 2)
    wfn.add_all_dets()
    return wfn.to_det_array()


def bag_of(determinants: np.ndarray) -> List[Any]:
    orbitals = np.arange(NORB, dtype=np.uint64)
    occupations = np.zeros((len(determinants), 2 * NORB))
    occupations[:, 0::2] = (determinants[:, 0, :1] >> orbitals) & np.uint64(1)
    occupations[:, 1::2] = (determinants[:, 1, :1] >> orbitals) & np.uint64(1)
    return [[[occ]] for occ in occupations]


def assert_byte_identical(got: sampler.ResidualOutsideBag, expected: sampler.ResidualOutsideBag) -> None:
    for field in ("decimals", "sectors", "residual"):
        assert getattr(got, field).dtype == getattr(expected, field).dtype
        assert getattr(got, field).tobytes() == getattr(expected, field).tobytes()
    assert got.residual_of == expected.residual_of and got.bag_decimals == expected.bag_decimals
    assert sampler.sector_residual_norms(got) == sampler.sector_residual_norms(expected)


@pytest.mark.parametrize("orbital_window", [None, (1, 8)])
def test_a_growing_bag_gives_residual_outside_bags_bytes_every_round(orbital_window: Any) -> None:
    rng = np.random.default_rng(7)
    determinants = every_determinant()[rng.permutation(63504)[:max(BAG_SIZES)]]
    across_rounds = ResidualOutsideBagAcrossRounds(FCIDUMP, NELEC, orbital_window, ROWS_PER_OPERATOR, NO_MEMORY_LIMIT)
    for round_number, n_bag in enumerate(BAG_SIZES):
        bag = bag_of(determinants[:n_bag])
        psi0 = rng.normal(size=n_bag)
        # zero weights on the newest determinants: their couplings are still needed later
        if round_number == 1:
            psi0[-100:] = 0.0
        expected = sampler.residual_outside_bag(bag, psi0, FCIDUMP, NELEC, orbital_window, ROWS_PER_OPERATOR)
        assert len(expected.residual) > 0
        assert_byte_identical(across_rounds(bag, psi0), expected)
        # without a limit every row is kept, so no round evaluates a row's couplings twice
        assert across_rounds.n_kept_rows() == n_bag
    assert len(across_rounds.bag_ranks) == max(BAG_SIZES)


def kept_bytes_after_the_first_rows(determinants: np.ndarray, n_rows: int) -> int:
    """The kept memory once the first ``n_rows`` of ``determinants`` are in the bag, without a limit."""
    unlimited = ResidualOutsideBagAcrossRounds(FCIDUMP, NELEC, None, ROWS_PER_OPERATOR, NO_MEMORY_LIMIT)
    unlimited(bag_of(determinants[:n_rows]), np.ones(n_rows))
    return unlimited.kept_bytes()


# without a limit, or with room for 300 determinants' couplings, passed when the bag grows to 1200
@pytest.mark.parametrize("past_the_memory_limit", [False, True])
def test_a_bag_that_does_not_extend_the_last_one_is_computed_without_the_kept_couplings(past_the_memory_limit: bool) -> None:
    rng = np.random.default_rng(11)
    determinants = every_determinant()[rng.permutation(63504)[:1200]]
    limit = kept_bytes_after_the_first_rows(determinants, 300) if past_the_memory_limit else NO_MEMORY_LIMIT
    across_rounds = ResidualOutsideBagAcrossRounds(FCIDUMP, NELEC, None, ROWS_PER_OPERATOR, limit)
    for n_bag in ((300, 1200) if past_the_memory_limit else (300,)):
        across_rounds(bag_of(determinants[:n_bag]), rng.normal(size=n_bag))
    assert across_rounds.past_memory_limit == past_the_memory_limit
    kept = [rows.values.tobytes() for rows in across_rounds.couplings]
    n_kept_rows, n_last_bag = across_rounds.n_kept_rows(), len(across_rounds.bag_ranks)
    for other in (determinants[1:400], determinants[:200], determinants[::-1][:300]):
        psi0 = rng.normal(size=len(other))
        expected = sampler.residual_outside_bag(bag_of(other), psi0, FCIDUMP, NELEC, None, ROWS_PER_OPERATOR)
        assert_byte_identical(across_rounds(bag_of(other), psi0), expected)
    assert [rows.values.tobytes() for rows in across_rounds.couplings] == kept
    assert across_rounds.n_kept_rows() == n_kept_rows and len(across_rounds.bag_ranks) == n_last_bag


def test_past_the_memory_limit_the_kept_rows_stay_and_later_rows_are_evaluated_every_round() -> None:
    rng = np.random.default_rng(13)
    determinants = every_determinant()[rng.permutation(63504)[:max(BAG_SIZES)]]
    # room for the first round's couplings, not the second's
    limit = kept_bytes_after_the_first_rows(determinants, BAG_SIZES[1]) - 1
    limited = ResidualOutsideBagAcrossRounds(FCIDUMP, NELEC, None, ROWS_PER_OPERATOR, limit)
    for round_number, n_bag in enumerate(BAG_SIZES):
        bag, psi0 = bag_of(determinants[:n_bag]), rng.normal(size=n_bag)
        expected = sampler.residual_outside_bag(bag, psi0, FCIDUMP, NELEC, None, ROWS_PER_OPERATOR)
        assert_byte_identical(limited(bag, psi0), expected)
        assert limited.past_memory_limit == (round_number >= 1)
        assert limited.kept_bytes() <= limit and limited.couplings != []
        if round_number == 1:
            n_kept_rows = limited.n_kept_rows()
        if round_number >= 1:
            assert BAG_SIZES[0] <= limited.n_kept_rows() == n_kept_rows < BAG_SIZES[1]
    assert len(limited.bag_ranks) == max(BAG_SIZES)


def test_a_limit_below_one_block_keeps_nothing_and_the_residual_is_unchanged() -> None:
    rng = np.random.default_rng(17)
    determinants = every_determinant()[rng.permutation(63504)[:max(BAG_SIZES)]]
    limited = ResidualOutsideBagAcrossRounds(FCIDUMP, NELEC, (1, 8), ROWS_PER_OPERATOR, 1)
    for n_bag in BAG_SIZES:
        bag, psi0 = bag_of(determinants[:n_bag]), rng.normal(size=n_bag)
        expected = sampler.residual_outside_bag(bag, psi0, FCIDUMP, NELEC, (1, 8), ROWS_PER_OPERATOR)
        assert_byte_identical(limited(bag, psi0), expected)
    # the determinant ids of the undone block went with it
    assert limited.past_memory_limit and limited.couplings == [] and len(limited.determinant_ids) == 0


def test_the_round_residual_is_computed_by_the_scorer_arguments_function_when_given() -> None:
    determinants = every_determinant()[:50]
    calls: List[int] = []

    def counted(bag: List[Any], psi0: np.ndarray) -> sampler.ResidualOutsideBag:
        calls.append(len(bag))
        return sampler.residual_outside_bag(bag, psi0, FCIDUMP, NELEC, None, ROWS_PER_OPERATOR)

    args = sampler.ReoptScorerArgs(Enuc=0.0, obt=np.zeros(1), tbt=np.zeros(1), fcidump_path=FCIDUMP, nelec=NELEC,
                                   residual_outside_bag_of_round=counted)
    sampler.round_residual_outside_bag(args, bag_of(determinants), -1.0, np.ones(50))
    assert calls == [50]


def test_determinant_ranks_number_the_fci_space_without_gaps() -> None:
    ranks = determinant_ranks(every_determinant(), NORB, NELEC // 2, NELEC // 2)
    assert np.array_equal(np.sort(ranks), np.arange(63504))


def test_main_keeps_couplings_up_to_4_gib_unless_told_otherwise() -> None:
    from main import make_parser, validate_arguments
    base = [FCIDUMP, "0", "9", "0", "9", "--shots", "100"]
    assert make_parser().parse_args(base).residual_couplings_kept_across_rounds_gib == 4.0
    with pytest.raises(ValueError, match="0 or more"):
        validate_arguments(make_parser().parse_args(base + ["--residual_couplings_kept_across_rounds_gib", "-1"]))


def test_the_sweep_forwards_the_memory_only_when_given_and_it_is_not_part_of_a_runs_key() -> None:
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "experiments"))
    import parameter_sweep_naive_grid_search as sweep
    base = dict(input_molecule=FCIDUMP, lowest_mo_csf=0, highest_mo_csf=9, lowest_mo_ucsf=0, highest_mo_ucsf=9,
                max_seniority=2, shots=10, seed=1, ucsf_pair_excitation_order="fermi_level_distance")
    given = {**base, "residual_couplings_kept_across_rounds_gib": 0.0}
    assert sweep.config_to_key(given) == sweep.config_to_key(base)
    command, _ = sweep.main_command(given)
    assert command[command.index("--residual_couplings_kept_across_rounds_gib") + 1] == "0.0"
    assert "--residual_couplings_kept_across_rounds_gib" not in sweep.main_command(base)[0]
