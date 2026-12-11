"""experiments/determinant_set_comparison_2026-12-10: the three methods' determinant files are read into one convention (bit p = orbital p)."""
import os
import sys

import numpy as np

REPO = os.path.join(os.path.dirname(__file__), "..")
sys.path[:0] = [REPO, os.path.join(REPO, "experiments/determinant_set_comparison_2026-12-10")]
import determinant_sets as ds  # noqa: E402


def test_keys_round_trip_and_ignore_the_order_and_repeats_of_the_input():
    keys = ds.to_keys([3, 5, 3], [6, 9, 6])
    assert len(keys) == 2 and (keys[:-1] < keys[1:]).all()
    alpha, beta = ds.from_keys(keys)
    assert sorted(zip(alpha.tolist(), beta.tolist())) == [(3, 6), (5, 9)]


SAMPLE = "[1 0 0 1 1 0 0 1]\n[1 1 0 0 0 0 1 1]\n"      # norb 4, a0 b0 a1 b1 ...: (alpha, beta) = (0b0101, 0b1010) and (0b1001, 0b1001)


def test_a_ucj_sample_file_in_interleaved_occupation_order_is_read_as_bit_p_is_orbital_p(tmp_path):
    path = tmp_path / "sample.txt"
    path.write_text(SAMPLE)
    alpha, beta = ds.from_keys(ds.ucj_spaces(path, 4, (2, 2))["raw"])
    assert sorted(zip(alpha.tolist(), beta.tolist())) == [(5, 10), (9, 9)]


def test_the_three_ucj_spaces_have_the_sizes_of_the_split_and_pooled_solves(tmp_path):
    path = tmp_path / "sample.txt"
    path.write_text(SAMPLE)                                          # alpha strings {5, 9}, beta strings {10, 9}, their union {5, 9, 10}
    spaces = ds.ucj_spaces(path, 4, (2, 2))
    assert (len(spaces["raw"]), len(spaces["a_times_b"]), len(spaces["pooled"])) == (2, 4, 9)
    assert np.isin(spaces["raw"], spaces["a_times_b"]).all() and np.isin(spaces["a_times_b"], spaces["pooled"]).all()


def test_the_bag_of_a_squad_file_after_round_r_is_what_was_first_drawn_by_round_r(tmp_path):
    path = tmp_path / "round_psi0.npz"
    np.savez(path, alpha_strings=np.array([3, 5, 6], dtype=np.uint64), beta_strings=np.array([3, 5, 6], dtype=np.uint64),
             first_drawn_round=np.array([1, 1, 2]), round=np.array([1, 2]), bag_size=np.array([2, 3]))
    assert [ds.squad_bag(path, r)[2] for r in (1, 2)] == [2, 3]
    assert len(ds.squad_bag(path)[0]) == 3 and len(ds.squad_bag(path, 1)[0]) == 2
    assert ds.squad_round_nearest_in_size(path, 3) == 2 and ds.squad_round_nearest_in_size(path, 2) == 1


def test_overlap_and_captured_weight():
    first, second = ds.to_keys([1, 2, 3], [1, 2, 3]), ds.to_keys([2, 3, 4, 5], [2, 3, 4, 5])
    row = ds.overlap_row(first, second)
    assert (row["common"], row["size_first"], row["size_second"]) == (2, 3, 4) and abs(row["jaccard"] - 2 / 5) < 1e-15
    reference = ds.to_keys([1, 2, 3, 9], [1, 2, 3, 9])
    assert abs(ds.captured_weight(first, reference, np.array([0.5, 0.5, 0.5, 0.5])) - 0.75) < 1e-15
    assert ds.captured_weight(ds.to_keys([7], [7]), reference, np.array([0.5, 0.5, 0.5, 0.5])) == 0.0
    assert ds.nearest_in_size([10, 100, 1000], 40) == 1 and ds.nearest_in_size([10, 100, 1000], 20) == 0
