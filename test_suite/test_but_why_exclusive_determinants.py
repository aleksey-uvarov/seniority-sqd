"""notebooks/but_why/exclusive_determinants: useful mask, make-up counters, exclusive split, xlsx writer (synthetic), and N2 1.10 run-data checks."""
import os
import sys
import zipfile
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import pytest

REPO = os.path.join(os.path.dirname(__file__), "..")
sys.path[:0] = [REPO, os.path.join(REPO, "notebooks")]
from but_why import exclusive_determinants as ed  # noqa: E402
from but_why import systems  # noqa: E402

SPREADSHEET = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def n2():
    return systems.SYSTEMS["n2_1.10"]


def fe2s2():
    return systems.SYSTEMS["fe2s2"]


def run_data_or_skip():
    system = n2()
    if not (system.report_dir / "csv").exists() or not system.fcidump.exists():
        pytest.skip("N2 1.10 report CSVs or FCIDUMP are absent")
    pytest.importorskip("pyci")
    return system


def test_bit_counters_count_electrons_in_a_block_the_electrons_moved_and_the_block_spin():
    keys = systems.to_keys([0b0000011111, 0b0000011111, 0b0000011110], [0b1111100000, 0b0111100001, 0b0000000001])
    block_a = 0b0000011111
    assert ed.popcount(np.array([0b0, 0b1011, 0xFF], dtype=np.uint64)).tolist() == [0, 3, 8]
    alpha, beta = systems.from_keys(keys)
    electrons = ed.electrons_in_orbitals(keys, block_a)
    assert dict(zip(zip(alpha.tolist(), beta.tolist()), electrons.tolist())) == {(0b11111, 0b1111100000): 5, (0b11111, 0b0111100001): 6, (0b11110, 0b1): 5}
    moved = ed.electrons_moved_between_blocks(keys, block_a, 5)
    assert dict(zip(zip(alpha.tolist(), beta.tolist()), moved.tolist())) == {(0b11111, 0b1111100000): 0, (0b11111, 0b0111100001): 1, (0b11110, 0b1): 0}
    spin = ed.absolute_spin_projection(keys, block_a)
    assert dict(zip(zip(alpha.tolist(), beta.tolist()), spin.tolist())) == {(0b11111, 0b1111100000): 2.5, (0b11111, 0b0111100001): 2.0, (0b11110, 0b1): 1.5}
    assert ed.orbital_mask([0, 1, 4]) == 0b10011


def test_the_make_up_of_n2_is_seniority_and_excitation_rank_from_hf():
    system = n2()
    assert ed.iron_blocks(system) is None and ed.virtual_orbital_mask(system) == 0b1111100000
    keys = systems.to_keys([0b0000011111, 0b0000111110, 0b1100000111], [0b0000011111, 0b0000011111, 0b0000011111])      # HF, a single, a double excitation (alpha)
    columns = ed.make_up(keys, system)
    assert set(columns) == {"seniority", "excitation"}
    by_alpha = dict(zip(systems.from_keys(keys)[0].tolist(), zip(columns["seniority"].tolist(), columns["excitation"].tolist())))
    assert by_alpha == {0b0000011111: (0, 0), 0b0000111110: (2, 1), 0b1100000111: (4, 2)}


def test_the_make_up_of_the_iron_system_is_seniority_electrons_moved_and_spin_of_iron_a():
    system = fe2s2()
    assert ed.iron_blocks(system) == (0b0000011111, 0b1111100000)
    keys = systems.to_keys([0b11111, 0b11111], [0b1111100000, 0b0111100001])      # aaaaa|bbbbb, and one beta electron moved from iron B to A
    columns = ed.make_up(keys, system)
    assert set(columns) == {"seniority", "moved", "abs_ms_iron_a"}
    by_beta = {b: (s, m, spin) for b, s, m, spin in zip(systems.from_keys(keys)[1].tolist(), columns["seniority"], columns["moved"], columns["abs_ms_iron_a"])}
    assert by_beta == {0b1111100000: (10, 0, 2.5), 0b0111100001: (8, 1, 2.0)}


def test_the_useful_mask_keeps_the_n_largest_coefficients_and_ties_at_the_cut():
    keys = systems.to_keys(np.arange(1, 7), np.arange(1, 7))
    exact = dict(keys=keys, coefficients=np.array([0.5, -0.4, 0.3, 0.2, -0.2, 0.1]))
    assert ed.useful_mask(keys, exact, 3).tolist() == [True, True, True, False, False, False]
    assert ed.useful_mask(keys, exact, 4).tolist() == [True, True, True, True, True, False]      # the 4th and 5th |c| tie
    assert ed.useful_mask(keys[[5, 0]], exact, 6).tolist() == [True, True]
    assert abs(ed.exact_weight(keys[:2], exact) - (0.25 + 0.16)) < 1e-15


def test_the_exclusive_split_is_common_hci_only_and_squad_only():
    squad = systems.to_keys([1, 2, 3, 4], [1, 2, 3, 4])
    hci = systems.to_keys([3, 4, 5], [3, 4, 5])
    split = ed.exclusive_split(squad, hci)
    assert [len(part) for part in split] == [2, 1, 2]
    assert np.array_equal(split.common, systems.to_keys([3, 4], [3, 4])) and np.array_equal(split.hci_only, systems.to_keys([5], [5]))
    assert np.array_equal(split.squad_only, systems.to_keys([1, 2], [1, 2]))


def test_groups_by_usefulness_split_each_set_with_n_the_size_of_its_holder():
    keys = systems.to_keys(np.arange(1, 7), np.arange(1, 7))
    exact = dict(keys=keys, coefficients=np.array([0.5, 0.4, 0.3, 0.2, 0.1, 0.05]))
    hci, bag = keys[[0, 2, 5]], keys[[0, 1, 3, 4]]      # common {0}; HCI-only {2, 5}; SQuAD-only {1, 3, 4}
    groups = ed.groups_by_usefulness(hci, bag, exact)
    index = {key: i for i, key in enumerate(keys.tolist())}
    positions = {name: sorted(index[k] for k in value.tolist()) for name, value in groups.items()}
    assert positions["common"] == [0] and positions["common useful"] == [0]
    assert positions["HCI-only useful"] == [2] and positions["HCI-only useless"] == [5]      # N = 3: coefficients 0.5, 0.4, 0.3
    assert positions["SQuAD-only useful"] == [1, 3] and positions["SQuAD-only useless"] == [4]      # N = 4: 0.5, 0.4, 0.3, 0.2 are useful


def test_placement_coverage_is_the_share_of_pair_placements_held_per_sector():
    # seniority 0: alpha = beta = 0b0011, one of C(4, 2) = 6 placements; seniority 2: open orbitals 1 and 2 (two spin assignments, one placement) of C(2, 1) = 2
    keys = systems.to_keys([0b0011, 0b0101, 0b0011], [0b0011, 0b0011, 0b0101])
    coverage = ed.placement_coverage(keys, 4)
    assert abs(coverage[0] - 1 / 6) < 1e-15 and abs(coverage[2] - 0.5) < 1e-15 and sorted(coverage.index) == [0, 2]


def test_occupation_strings_write_pairs_alpha_beta_and_empty_orbitals():
    assert ed.occupation_strings(np.array([0b0101]), np.array([0b0011]), 4) == ["2b|a0"]
    assert [ed.spreadsheet_column_name(i) for i in (0, 25, 26, 51, 701, 702)] == ["A", "Z", "AA", "AZ", "ZZ", "AAA"]


def test_the_xlsx_writer_makes_a_zip_with_the_named_sheets_numbers_text_and_empty_cells(tmp_path):
    path = tmp_path / "book.xlsx"
    ed.write_xlsx(path, {"first sheet": [["name", "value"], ["a & b <c>", 1.5], ["empty", None], ["nan", float("nan")], ["count", np.int64(7)]], "second": [["only"], ["x"]]})
    with zipfile.ZipFile(path) as archive:
        assert archive.testzip() is None
        names = archive.namelist()
        assert {"[Content_Types].xml", "xl/workbook.xml", "xl/styles.xml", "xl/worksheets/sheet1.xml", "xl/worksheets/sheet2.xml"} <= set(names)
        workbook = ET.fromstring(archive.read("xl/workbook.xml"))
        assert [s.get("name") for s in workbook.find("m:sheets", SPREADSHEET)] == ["first sheet", "second"]
        sheet = ET.fromstring(archive.read("xl/worksheets/sheet1.xml"))
    cells = {}
    for cell in sheet.iter("{%s}c" % SPREADSHEET["m"]):
        text = "".join(t.text or "" for t in cell.iter("{%s}t" % SPREADSHEET["m"]))
        cells[cell.get("r")] = text if cell.get("t") == "inlineStr" else float(cell.find("m:v", SPREADSHEET).text)
    assert cells == {"A1": "name", "B1": "value", "A2": "a & b <c>", "B2": 1.5, "A3": "empty", "A4": "nan", "A5": "count", "B5": 7.0}
    assert ed.rows_of(pd.DataFrame({"x": [1, None], "y": ["a", "b"]})) == [["x", "y"], [1.0, "a"], [None, "b"]]


def test_the_exclusive_counts_of_n2_1_10_add_up_and_table_one_has_the_recorded_sizes():
    system = run_data_or_skip()
    table = ed.exclusive_by_replicate(system)
    assert (table.n_common + table.n_squad_only == table.n_squad).all() and (table.n_common + table.n_hci_only == table.n_hci).all()
    assert set(table.hci_seed) == {"hf"} and table.n_hci.unique().tolist() == [5692]
    one = ed.exclusive_table_one(system)
    assert len(one) == 1 and round(one.squad_dets_mean.iloc[0]) == 5931 and abs(one.squad_error_mHa_mean.iloc[0] - 0.139) < 5e-4
    assert abs(one.hci_error_mHa_mean.iloc[0] - 0.004584) < 5e-7 and abs(one.hci_only_lowering_mHa_mean.iloc[0] - 0.1355) < 5e-4


def test_the_consistent_sets_of_n2_1_10_partition_hci_only_and_the_workbook_has_its_sheets():
    system = run_data_or_skip()
    sets = ed.consistent_determinant_sets(system)
    assert len(sets["HCI-only"]) == len(sets["HCI-only useful"]) + len(sets["HCI-only useless"])      # N = HCI's size for every replicate
    assert np.intersect1d(sets["common useful"], sets["common useless"]).size == 0
    assert np.isin(sets["SQuAD-only"], ed.pairing_hci_set(system)["keys"]).sum() == 0
    sheets = ed.consistent_workbook_sheets(system)
    assert list(sheets) == ["README", "summary"] + ed.CONSISTENT_SET_NAMES
    assert len(sheets["HCI-only"]) == len(sets["HCI-only"]) + 1 and sheets["HCI-only"][0][0] == "occupation 0-4 | 5-9"


def fe2s2_run_data_or_skip():
    system = fe2s2()
    if not (system.report_dir / "csv").exists() or not system.fcidump.exists():
        pytest.skip("[2Fe-2S] report CSVs or FCIDUMP are absent")
    pytest.importorskip("pyci")
    return system


def test_the_seniority_6_spin_orientations_of_fe2s2_have_equal_weight_and_hci_misses_the_light_one():
    system = fe2s2_run_data_or_skip()
    table = ed.spin_orientation_table(system, 6, 3)
    assert table.index.tolist() == [1.5, 0.5] and table.configurations.tolist() == [400, 400] and table.determinants.tolist() == [800, 7200]
    assert table.hci_holds.tolist() == [739, 1997] and np.allclose(table.squad_holds, [495.4, 4459], atol=0.6)
    assert np.allclose(table.exact_weight, [0.00687, 0.00689], atol=5e-6) and abs(table.hci_misses.loc[0.5] - 5.54e-4) < 5e-7
    seniority_ten = ed.spin_orientation_table(system, 10, 5)
    assert seniority_ten.determinants.tolist() == [2, 50, 200] and np.allclose(seniority_ten.exact_weight, 0.30, atol=0.005)


def test_the_class_weights_of_fe2s2_add_up_and_both_sets_hold_the_charge_transfer_sectors():
    system = fe2s2_run_data_or_skip()
    table = ed.class_weight_table(system)
    total = table.loc[("all", "all")]
    assert total.determinants == 63504 and abs(total.exact_weight - 1) < 1e-10
    assert np.isclose(table.drop(index=("all", "all")).hci_misses.sum(), total.hci_misses) and abs(total.hci_misses - 6.39e-4) < 5e-7
    assert abs(table.loc[(8, 1)].exact_weight - 0.076) < 5e-4 and abs(table.loc[(10, 0)].exact_weight - 0.907) < 5e-4
    sectors = ed.seniority_eight_sector_table(system)
    assert sectors.loc["every sector"].tolist() == [25, 20] and sectors.loc["HCI"].tolist() == [25, 20]
    assert (sectors.filter(like="SQuAD", axis=0).pair_and_hole_on_different_irons == 24).all()
