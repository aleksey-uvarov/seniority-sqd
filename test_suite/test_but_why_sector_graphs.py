"""notebooks/but_why/sector_graphs.py: sector labels, couplings, positions, edge cuts (H2O 6o8e FCIDUMP and synthetic panels); N2 checks skip without run data."""
import os
import sys
from pathlib import Path

import numpy as np
import pytest
from matplotlib.figure import Figure

REPO = os.path.join(os.path.dirname(__file__), "..")
sys.path[:0] = [REPO, os.path.join(REPO, "notebooks")]
from but_why import sector_graphs as sg  # noqa: E402
from but_why import systems  # noqa: E402

WATER_FCIDUMP = Path(REPO).resolve() / "hamiltonians/H2O_Symmetric_stretches/h2o_0_96_ccpvdz_6o8e_FCIDUMP"


@pytest.fixture(scope="module", autouse=True)
def isolated_cache(tmp_path_factory):
    """Every cached result of this file goes to a temporary folder; the real cache is not read or written."""
    patch = pytest.MonkeyPatch()
    patch.setattr(systems, "CACHE", tmp_path_factory.mktemp("cache"))
    yield
    sg.sector_graph_panel.cache_clear()
    patch.undo()


def water() -> systems.System:
    """The 6-orbital, 8-electron water system with dummy study fields."""
    return systems.System(name="h2o", label="H2O", fcidump=WATER_FCIDUMP, nelec=(4, 4), norb=6, study_path=Path("none"), report_dir=Path("none"), geometry="h2o",
                          headline_shots_per_round=1.0, headline_energy_lowering_threshold_hartree=1e-12,
                          headline_sector_admission_threshold_squared_residual=1e-6, frame="HF", hci_seeds=("hf",))


def synthetic_panel(held_hci: list[int], held_squad: list[int]) -> dict:
    """A panel of five sectors (seniority 0, 2, 2, 4, 6) with chosen determinants held per method; the Hamiltonian couples every pair at 0.01 * (i + j) Ha."""
    sectors = np.array([0b0, 0b11, 0b101, 0b1111, 0b111111])
    weight = np.array([0.9, 0.05, 0.03, 0.02, 1e-14])
    couplings = 0.01 * (np.arange(5)[:, None] + np.arange(5)[None, :]).astype(float)
    np.fill_diagonal(couplings, 0)
    methods = {name: dict(held=np.array(held, dtype=float), share=np.array(held, dtype=float).clip(0, 1), label=name, size=int(sum(held)), error_mha=0.1, title=name)
               for name, held in (("HCI", held_hci), ("SQuAD", held_squad))}
    only = {"HCI": (methods["HCI"]["held"] > 0) & (methods["SQuAD"]["held"] == 0), "SQuAD": (methods["SQuAD"]["held"] > 0) & (methods["HCI"]["held"] == 0)}
    return dict(system=water(), geometry="h2o", sectors=sectors, weight=weight, largest=couplings, exact_state_coupling=couplings, methods=methods, only=only,
                left_out_sectors=0)


def test_a_determinants_sector_is_its_open_orbitals_and_the_index_is_the_position_among_the_ascending_sectors():
    keys = systems.to_keys([0b0111, 0b0101, 0b0011], [0b0111, 0b1010, 0b1100])          # sorted: (0b0011, 0b1100), (0b0101, 0b1010), (0b0111, 0b0111)
    assert systems.open_shell_pattern(keys).tolist() == [0b1111, 0b1111, 0]
    assert sg.sector_index(keys, np.array([0, 0b1111])).tolist() == [1, 1, 0]


def test_structural_neighbours_differ_in_two_or_four_open_orbitals_and_are_symmetric():
    sectors = np.array([0b0000, 0b0011, 0b0110, 0b1111, 0b111111])
    neighbours = sg.structural_neighbours(sectors)
    assert (neighbours == neighbours.T).all() and not neighbours.diagonal().any()
    assert neighbours[0, 1] and neighbours[1, 2] and neighbours[0, 3] and neighbours[1, 4]          # differ in 2, 2, 4, 4 open orbitals
    assert not neighbours[0, 4]                                                                     # 6 open orbitals


def test_couplings_between_sectors_of_water_are_symmetric_with_no_self_coupling_and_the_weights_sum_to_one():
    graph = sg.sector_couplings(water())
    for name in ("largest", "exact_state_coupling"):
        assert np.allclose(graph[name], graph[name].T) and not graph[name].diagonal().any()
    assert abs(graph["weight"].sum() - 1) < 1e-10 and (graph["weight"] >= 0).all()
    assert (np.diff(graph["sectors"]) > 0).all()
    structural = sg.structural_neighbours(graph["sectors"])
    assert not (graph["largest"][~structural] > 0).any()                    # H changes at most 2 or 4 open orbitals
    assert (systems.CACHE / f"sector_couplings_{WATER_FCIDUMP.stem}.npz").exists()


def test_the_coupling_table_lists_each_neighbouring_pair_once_with_the_flipped_orbitals():
    table = sg.coupling_table(water())
    graph = sg.sector_couplings(water())
    assert len(table) == int(np.triu(sg.structural_neighbours(graph["sectors"])).sum())
    assert (table.sector_p < table.sector_q).all()
    assert (np.bitwise_count(table.flipped_orbitals.to_numpy()) <= 4).all()
    row = table.iloc[0]
    i, j = np.searchsorted(graph["sectors"], [row.sector_p, row.sector_q])
    assert row.largest_coupling_hartree == graph["largest"][i, j]


def test_more_cuts_keep_fewer_pairs_and_blocks_partition_the_sectors():
    system = water()
    cuts = sg.coupling_cut_table(system)
    assert (np.diff(cuts.sector_pairs.to_numpy()) <= 0).all() and (cuts.structural_pairs == cuts.structural_pairs.iloc[0]).all()
    blocks = sg.coupling_blocks(system)
    assert blocks.sectors.sum() == len(sg.sector_couplings(system)["sectors"]) and abs(blocks.exact_weight.sum() - 1) < 1e-10
    assert (np.diff(blocks.exact_weight.to_numpy()) <= 0).all()


def test_the_integral_census_counts_every_unique_integral_once():
    census = sg.integral_census(water())
    pairs = 6 * 5 // 2
    assert census.loc["h_pq, p < q", "total"] == pairs
    assert census.loc["(pq|rs) unique", "total"] == (21 * 22) // 2
    assert (census[list(sg.INTEGRAL_BIN_LABELS)].sum(axis=1) == census.total).all()


def test_blocks_are_the_connected_sectors_heaviest_first():
    largest = np.zeros((4, 4))
    largest[0, 1] = largest[1, 0] = largest[2, 3] = largest[3, 2] = 1e-3
    label, blocks = sg.block_labels(largest, np.array([0.1, 0.1, 0.6, 0.2]), 1e-6)
    assert label[0] == label[1] and label[2] == label[3] and label[0] != label[2]
    assert blocks.sectors.tolist() == [2, 2] and blocks.label[0] == label[2] and abs(blocks.exact_weight[0] - 0.8) < 1e-12
    assert len(sg.block_labels(largest, np.array([0.1, 0.1, 0.6, 0.2]), 1e-2)[1]) == 4


def test_a_sector_sits_in_the_column_of_its_seniority_shifted_by_its_open_shells_on_the_first_iron_and_at_its_weight_or_the_floor():
    sectors = np.array([0b0, 0b11, 0b1100000, 0b1111, 0b111111])
    weight = np.array([0.9, 0.05, 1e-14, 0.02, 0.01])
    positions = sg.sector_positions(sectors, weight, 1e-10)
    seniority = np.bitwise_count(sectors)
    open_first = np.bitwise_count(sectors & sg.FIRST_BLOCK_OF_ORBITALS)
    assert np.all(np.abs(positions[:, 0] - (seniority + 0.3 * (open_first - seniority / 2))) <= 0.07)
    assert positions[2, 0] < 2 < positions[1, 0]                                      # no open shell on the first iron: left of the seniority, two: right
    assert positions[2, 1] == 1e-10 and positions[0, 1] == 0.9
    assert np.array_equal(positions, sg.sector_positions(sectors, weight, 1e-10))          # the jitter is fixed


def test_only_edges_at_or_above_the_cut_are_drawn_and_the_exclusive_subgraph_is_coloured():
    panel = synthetic_panel([3, 1, 1, 1, 0], [2, 0, 0, 1, 0])          # HCI alone holds sectors 1 and 2, which H couples at 0.03 Ha
    positions = sg.positions_of(panel)
    for cut, expected_edges, expected_collections in ((0.005, 10, 2), (0.025, 8, 2), (0.045, 4, 1), (0.2, 0, 1)):
        ax = Figure().subplots()
        assert sg.draw_hamiltonian_edges(ax, positions, panel, cut) == expected_edges
        assert len(ax.collections) == expected_collections                   # all edges in grey, then the HCI-only subgraph in its colour
    touching = dict(panel, largest=np.where(np.eye(5, dtype=bool), 0, 0.05))
    assert sg.draw_hamiltonian_edges(Figure().subplots(), positions, touching, 0.05) == 10          # a coupling equal to the cut is drawn


def test_edges_of_the_exact_state_graph_need_no_lines_when_none_reach_the_cut():
    figure = Figure()
    sg.draw_exact_state_edges(figure.subplots(), np.zeros((3, 2)), np.array([], dtype=int), np.array([], dtype=int), np.array([]))


def test_seniorities_where_neither_method_holds_a_determinant_are_left_out_and_the_counts_are_taken_before():
    panel = sg.omit_unheld_seniorities(synthetic_panel([3, 0, 1, 1, 0], [2, 1, 0, 1, 0]))
    assert panel["omitted"]["seniorities"] == [6] and panel["omitted"]["sectors"] == 1 and abs(panel["omitted"]["weight"] - 1e-14) < 1e-20
    assert panel["counts"] == {"both": 2, "HCI only": 1, "SQuAD only": 1, "neither": 1}
    assert len(panel["sectors"]) == 4 and panel["largest"].shape == (4, 4) and panel["methods"]["HCI"]["held"].tolist() == [3, 0, 1, 1]
    assert panel["only"]["HCI"].tolist() == [False, False, True, False] and panel["only"]["SQuAD"].tolist() == [False, True, False, False]


def test_the_figures_are_returned_not_written_and_save_figure_writes_png_and_pdf_to_the_cache(monkeypatch):
    panel = synthetic_panel([3, 0, 1, 1, 0], [2, 1, 0, 1, 0])
    monkeypatch.setattr(sg, "sector_graph_panel", lambda system, hci_seed=None: panel)
    before = set(Path(systems.CACHE).rglob("*"))
    figures = [sg.figure_hamiltonian_edge_sector_graph(water(), edge_cut_hartree=0.03), sg.figure_hamiltonian_edge_sector_graph_one_graph(water(), edge_cut_hartree=0.03),
               sg.figure_exact_state_coupling_sector_graph(water(), coupling_cut_hartree=0.03)]
    assert all(isinstance(figure, Figure) for figure in figures) and [len(figure.axes) for figure in figures] == [2, 1, 2]
    assert set(Path(systems.CACHE).rglob("*")) == before
    paths = sg.save_figure(figures[1], "sector_graph_test")
    assert [path.suffix for path in paths] == [".png", ".pdf"] and all(path.parent == systems.CACHE / "figures" and path.stat().st_size > 0 for path in paths)


def test_figures_of_the_ground_state_block_say_how_many_sectors_the_hamiltonian_leaves_out():
    panel = dict(synthetic_panel([3, 0, 1, 1, 0], [2, 1, 0, 1, 0]), left_out_sectors=384)
    assert "384 sectors" in sg.legend_text("n2", sg.omit_unheld_seniorities(panel), 0.05)
    assert "384" not in sg.legend_text("fe2s2", sg.omit_unheld_seniorities(dict(panel, left_out_sectors=0)), 0.05)


# ── the N2 numbers the study quotes; skipped when the FCIDUMP or the stored runs are absent ──────────────────────────────────────────────


def stored_runs_present(system: systems.System) -> bool:
    try:
        return system.fcidump.exists() and next((system.report_dir / "csv").glob("*round_runs.csv"), None) is not None and systems.squad_headline_runs(system).round_psi0_file.notna().all()
    except (OSError, StopIteration, KeyError):
        return False


def test_n2_at_1_10_angstrom_falls_into_four_blocks_of_128_sectors_with_58_neighbours_each():
    system = systems.SYSTEMS["n2_1.10"]
    if not system.fcidump.exists():
        pytest.skip(f"{system.fcidump} is absent")
    summary = sg.coupling_summary(system)
    assert summary["blocks"] == 4 and summary["sectors_per_block"] == [128] * 4 and summary["structural_neighbours_per_sector"] == [255]
    cuts = sg.coupling_cut_table(system)
    assert cuts.neighbours_median.iloc[0] == 58 and not summary["all_structural_pairs_coupled"]
    assert (summary["strong_edges_per_sector_min"], summary["strong_edges_per_sector_max"]) == (15, 15)
    assert summary["exact_weight_per_block"][0] == 1.0


def test_n2_at_1_10_angstrom_hci_holds_ten_sectors_squad_never_holds_that_hci_lacks():
    system = systems.SYSTEMS["n2_1.10"]
    if not stored_runs_present(system):
        pytest.skip("the stored SQuAD runs of n2_1.10 are absent")
    table = sg.exclusive_subgraph_table(system).set_index("method")
    assert table.loc["HCI", "sectors"] == 10 and table.loc["SQuAD", "sectors"] == 0
    assert sg.graph_numbers(system)["sectors_both"] == 118
