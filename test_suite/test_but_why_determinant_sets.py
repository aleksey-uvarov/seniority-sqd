"""notebooks/but_why: determinant keys, the readers of the three methods' files, caches, and the spin and pattern helpers (synthetic inputs)."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

REPO = os.path.join(os.path.dirname(__file__), "..")
sys.path[:0] = [REPO, os.path.join(REPO, "notebooks")]
from but_why import determinant_sets as ds  # noqa: E402
from but_why import systems  # noqa: E402


def test_keys_round_trip_and_ignore_the_order_and_repeats_of_the_input():
    keys = systems.to_keys([3, 5, 3], [6, 9, 6])
    assert len(keys) == 2 and (keys[:-1] < keys[1:]).all()
    alpha, beta = systems.from_keys(keys)
    assert sorted(zip(alpha.tolist(), beta.tolist())) == [(3, 6), (5, 9)]


SAMPLE = "[1 0 0 1 1 0 0 1]\n[1 1 0 0 0 0 1 1]\n"      # norb 4, a0 b0 a1 b1 ...: (alpha, beta) = (0b0101, 0b1010) and (0b1001, 0b1001)


def test_a_ucj_sample_file_in_interleaved_occupation_order_is_read_as_bit_p_is_orbital_p(tmp_path):
    path = tmp_path / "sample.txt"
    path.write_text(SAMPLE)
    alpha, beta = systems.from_keys(ds.ucj_spaces(path, 4, (2, 2))["raw"])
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
    assert [systems.squad_bag(path, r)[2] for r in (1, 2)] == [2, 3]
    assert len(systems.squad_bag(path)[0]) == 3 and len(systems.squad_bag(path, 1)[0]) == 2
    assert ds.squad_round_nearest_in_size(path, 3) == 2 and ds.squad_round_nearest_in_size(path, 2) == 1


def test_overlap_and_captured_weight():
    first, second = systems.to_keys([1, 2, 3], [1, 2, 3]), systems.to_keys([2, 3, 4, 5], [2, 3, 4, 5])
    row = ds.overlap_row(first, second)
    assert (row["common"], row["size_first"], row["size_second"]) == (2, 3, 4) and abs(row["jaccard"] - 2 / 5) < 1e-15
    reference = systems.to_keys([1, 2, 3, 9], [1, 2, 3, 9])
    assert abs(systems.captured_weight(first, reference, np.array([0.5, 0.5, 0.5, 0.5])) - 0.75) < 1e-15
    assert systems.captured_weight(systems.to_keys([7], [7]), reference, np.array([0.5, 0.5, 0.5, 0.5])) == 0.0
    assert ds.nearest_in_size([10, 100, 1000], 40) == 1 and ds.nearest_in_size([10, 100, 1000], 20) == 0


def test_seniority_counts_the_singly_occupied_orbitals_and_the_pattern_is_alpha_xor_beta():
    keys = systems.to_keys([0b0111, 0b0101, 0b0011], [0b0111, 0b1010, 0b1100])      # closed shell, then two determinants with four open shells
    assert sorted(systems.seniority(keys).tolist()) == [0, 4, 4]
    assert sorted(systems.open_shell_pattern(keys).tolist()) == [0, 0b1111, 0b1111]
    assert systems.seniority(systems.to_keys([0b0011], [0b0110])).tolist() == [2]


def test_captured_weight_of_a_set_outside_the_reference_is_zero_and_of_the_whole_reference_is_one():
    reference = systems.to_keys([1, 2, 4], [1, 4, 2])
    coefficients = np.sqrt(np.array([0.5, 0.3, 0.2]))
    assert abs(systems.captured_weight(reference, reference, coefficients) - 1.0) < 1e-15
    assert systems.captured_weight(systems.to_keys([8], [8]), reference, coefficients) == 0.0


def test_cached_frame_computes_once_and_keeps_text_columns(tmp_path, monkeypatch):
    monkeypatch.setattr(systems, "CACHE", tmp_path)
    calls = []

    def compute():
        calls.append(1)
        return pd.DataFrame({"geometry": ["1.10", "2.50"], "value": [0.1 + 0.2, 1 / 3]})

    first = systems.cached_frame("table", compute, string_columns=("geometry",))
    again = systems.cached_frame("table", compute, string_columns=("geometry",))
    assert len(calls) == 1 and (tmp_path / "table.csv").exists() and not list(tmp_path.glob("*.tmp"))
    assert first.geometry.tolist() == ["1.10", "2.50"] and (first.value == again.value).all() and again.value.iloc[1] == 1 / 3


def test_cached_arrays_computes_once_and_an_expensive_result_needs_permission(tmp_path, monkeypatch):
    monkeypatch.setattr(systems, "CACHE", tmp_path)
    calls = []

    def compute():
        calls.append(1)
        return {"keys": np.array([1, 2], dtype=np.uint64), "energy": np.float64(-1.5)}

    systems.cached_arrays("sub/state", compute)
    again = systems.cached_arrays("sub/state", compute)
    assert len(calls) == 1 and again["keys"].tolist() == [1, 2] and float(again["energy"]) == -1.5
    monkeypatch.setattr(systems, "ALLOW_EXPENSIVE_COMPUTATION", False)
    with pytest.raises(systems.MissingCachedResult):
        systems.require_expensive_computation("a sweep")
    monkeypatch.setattr(systems, "ALLOW_EXPENSIVE_COMPUTATION", True)
    systems.require_expensive_computation("a sweep")


def test_the_systems_take_their_headline_settings_from_the_studies():
    assert list(systems.SYSTEMS) == ["n2_1.10", "n2_1.50", "n2_2.50", "fe2s2"]
    n2, fe2s2 = systems.SYSTEMS["n2_1.50"], systems.SYSTEMS["fe2s2"]
    assert (n2.headline_shots_per_round, fe2s2.headline_shots_per_round) == (1e4, 1e3)
    assert n2.headline_energy_lowering_threshold_hartree == fe2s2.headline_energy_lowering_threshold_hartree == 1e-12
    assert (n2.nelec, n2.norb, n2.frame, n2.hci_seeds, fe2s2.frame, fe2s2.hci_seeds) == ((5, 5), 10, "HF", ("hf",), "CASSCF", ("af", "hf"))


def test_spatial_patterns_and_the_completeness_of_the_spin_assignments_of_a_pattern():
    # open orbitals {0, 1}: (alpha, beta) = (01, 10) and (10, 01) are the two M_S = 0 assignments
    both = systems.to_keys([0b01, 0b10], [0b10, 0b01])
    one = systems.to_keys([0b01], [0b10])
    patterns, shells = ds.spatial_patterns(both)
    assert patterns[0] == patterns[1] and shells.tolist() == [2, 2]
    assert ds.spin_completeness(both) == (1.0, 2.0) and ds.spin_completeness(one) == (0.0, 2.0)


def test_spin_completion_adds_every_ms_zero_assignment_of_each_pattern_and_keeps_the_input():
    one = systems.to_keys([0b0101], [0b1010])            # open orbitals 0, 1, 2, 3 (alpha on 0, 2): C(4, 2) = 6 assignments
    completed = ds.spin_completion(one)
    assert len(completed) == 6 and np.isin(one, completed).all()
    assert (systems.seniority(completed) == 4).all() and ds.spin_completeness(completed)[0] == 1.0
    closed = systems.to_keys([0b11], [0b11])
    assert ds.spin_completion(closed).tolist() == closed.tolist()


def test_hci_error_is_interpolated_on_a_log_scale_and_the_dimension_for_an_error_is_the_smallest_that_reaches_it():
    table = pd.DataFrame({"dim": [100, 10000, 1000], "err_mHa": [10.0, 0.1, 1.0]})
    assert abs(ds.hci_error_at(table, 1000) - 1.0) < 1e-12 and abs(ds.hci_error_at(table, 10 ** 2.5) - 10 ** 0.5) < 1e-9
    assert np.isnan(ds.hci_error_at(table, 50)) and np.isnan(ds.hci_error_at(table, 20000))
    assert ds.hci_dimension_for(table, 1.0) == 1000 and np.isnan(ds.hci_dimension_for(table, 0.01))


def test_a_figure_drawn_with_the_settings_of_a_fresh_process_leaves_the_global_settings_as_they_were():
    import matplotlib
    import matplotlib.pyplot as plt
    from sqdlab import plots
    before = {key: str(value) for key, value in matplotlib.rcParams.items()}
    with systems.matplotlib_settings_of_a_fresh_process():
        figure, _ = plots.grid(1, 1)          # applies the project style globally
        plt.close(figure)
    assert {key: str(value) for key, value in matplotlib.rcParams.items()} == before
