"""Sectors as graphs: what H alone shows, and what H with the exact state shows.

A sector holds every determinant of one open-shell pattern (alpha XOR beta); seniority is its number of open orbitals.
H changes two or four open orbitals: at most C(10,2) + C(10,4) = 255 neighbours at (10e,10o).
"""
from __future__ import annotations

import contextlib
import io
from functools import lru_cache
from pathlib import Path

import matplotlib
import matplotlib.style
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from scipy.sparse.csgraph import connected_components

from but_why import determinant_sets, systems
from but_why.systems import System
from sqdlab.plots import LEGEND_SHARE_OF_THE_SMALLEST_AXIS_LABEL

MILLIHARTREE = 1e3
ZERO_COUPLING_HARTREE = 1e-10                      # integral noise of zero integrals is ~1e-15 Ha
COUPLING_CUTS_HARTREE = (ZERO_COUPLING_HARTREE, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1)
SAME_FLIP_SET_CUT_HARTREE = 1e-6                   # above the 2.50 A symmetry noise of N2
SYMMETRY_BLOCK_CUT_HARTREE = 1e-6                  # N2 at 2.50 A: symmetry noise of ~1e-7 Ha joins the blocks below this
HAMILTONIAN_EDGE_CUT_HARTREE = 0.05
EXACT_STATE_COUPLING_CUT_HARTREE = 1e-5
HEAVY_SECTOR_WEIGHT = 1e-4
SECTOR_WEIGHT_FLOOR = 1e-10                        # lighter sectors are drawn at this weight in the H-edge graphs
EXACT_STATE_GRAPH_WEIGHT_FLOOR = 1e-12
FIRST_BLOCK_OF_ORBITALS = 0b11111                  # orbitals 0-4: iron A of [2Fe-2S], the HF-occupied orbitals of N2
INTEGRAL_BINS_HARTREE = (0.0, ZERO_COUPLING_HARTREE, 1e-6, 1e-4, 1e-2, np.inf)
INTEGRAL_BIN_LABELS = ('< 1e-10', '1e-10..1e-6', '1e-6..1e-4', '1e-4..1e-2', '>= 1e-2')
LEGEND_SIZE = LEGEND_SHARE_OF_THE_SMALLEST_AXIS_LABEL * 11      # pt: the axis labels are 11 pt
COLORS = {'HCI': '#CC79A7', 'SQuAD': '#1F51FF'}
SHARE_BINS = [(0.99, 1.0, '≥ 0.99'), (0.9, 0.7, '0.90–0.99'), (0.5, 0.45, '0.50–0.90'), (0.0, 0.2, '< 0.50')]      # lower edge, colour strength, label
BOTH_OUTLINE = '0.2'
SHADING = {'fe2s2': 'Shaded: every SD moves an odd number of electrons between the irons.',
           'n2': 'Shaded: every SD has an odd excitation rank from HF.'}
SUB_COLUMNS = {'fe2s2': 'open shells on iron A', 'n2': 'HF-occupied open shells'}
SHADED_PARITY = {'fe2s2': 0, 'n2': 1}              # sub-columns whose open shells in orbitals 0-4 have this parity are shaded


def system_family(system: System) -> str:
    """'fe2s2' or 'n2': the two kinds of 10o system, which differ in shading, sub-column names and titles."""
    return 'fe2s2' if system.name == 'fe2s2' else 'n2'


# ── integral census and sector couplings ───────────────────────────────────────────────────────────────────────────────────────


def integral_census(system: System) -> pd.DataFrame:
    """Unique h_pq (p < q) and (pq|rs) of the FCIDUMP by magnitude (Ha): one row per kind, one column per bin, and ``total``."""
    from pyscf import ao2mo
    from pyscf.tools import fcidump as reader
    with contextlib.redirect_stdout(io.StringIO()):                      # the reader prints the file name
        data = reader.read(str(system.fcidump))
    kinds = {'h_pq, p < q': np.abs(data['H1'][np.triu_indices(system.norb, 1)]), '(pq|rs) unique': np.abs(ao2mo.restore(8, data['H2'], system.norb))}
    rows = {kind: dict(zip(INTEGRAL_BIN_LABELS, np.histogram(values, INTEGRAL_BINS_HARTREE)[0].tolist()), total=int(values.size)) for kind, values in kinds.items()}
    return pd.DataFrame.from_dict(rows, orient='index').rename_axis('integral')


def sector_index(keys: np.ndarray, sectors: np.ndarray) -> np.ndarray:
    """Position in ``sectors`` (ascending open-orbital masks) of the sector of each determinant."""
    return np.searchsorted(sectors, systems.open_shell_pattern(keys).astype(np.int64))


def sector_couplings(system: System) -> dict[str, np.ndarray]:
    """sectors (masks), largest |<I|H|J>| between two sectors' determinants, <Psi_P|H|Psi_Q> of the exact state projected on each sector, weight (Ha), cached."""
    import pyci

    def compute() -> dict[str, np.ndarray]:
        state = systems.exact_state(system)
        hamiltonian = pyci.hamiltonian(str(system.fcidump))
        wfn = pyci.fullci_wfn(hamiltonian.nbasis, *system.nelec)
        wfn.add_all_dets()
        operator = pyci.sparse_op(hamiltonian, wfn)                  # upper triangle, diagonal included
        dets = wfn.to_det_array()
        keys = (dets[:, 0, 0].astype(np.uint64) << systems.KEY_SHIFT) | dets[:, 1, 0].astype(np.uint64)
        position = np.searchsorted(state['keys'], keys)
        assert np.array_equal(state['keys'][position], keys), 'the exact state does not cover the determinants of the operator'
        coefficients = state['coefficients'][position]
        sectors, sector_of = np.unique(systems.open_shell_pattern(keys).astype(np.int64), return_inverse=True)
        nsec = len(sectors)
        data, indices, indptr = operator.data(), operator.indices(), operator.indptr()
        rows = np.repeat(np.arange(len(indptr) - 1), np.diff(indptr))
        largest, upper = np.zeros(nsec * nsec), np.zeros(nsec * nsec)
        for chunk in np.array_split(np.arange(data.size), 16):
            flat = sector_of[rows[chunk]] * nsec + sector_of[indices[chunk]]
            np.maximum.at(largest, flat, np.abs(data[chunk]))
            upper += np.bincount(flat, weights=coefficients[rows[chunk]] * data[chunk] * coefficients[indices[chunk]], minlength=nsec * nsec)
        on_diagonal = rows == indices
        energy_of_the_blocks = 2 * upper.sum() - float(np.sum(coefficients[rows[on_diagonal]] ** 2 * data[on_diagonal])) + hamiltonian.ecore
        assert abs(energy_of_the_blocks - state['energy']) < 1e-8, (energy_of_the_blocks, state['energy'])
        largest = largest.reshape(nsec, nsec)
        largest = np.maximum(largest, largest.T)
        np.fill_diagonal(largest, 0)
        upper = upper.reshape(nsec, nsec)
        exact_state_coupling = upper + upper.T
        np.fill_diagonal(exact_state_coupling, 0)
        return dict(sectors=sectors, largest=largest, exact_state_coupling=exact_state_coupling, weight=np.bincount(sector_of, weights=coefficients ** 2, minlength=nsec),
                    energy=np.float64(state['energy']))

    return systems.cached_arrays(f'sector_couplings_{system.fcidump.stem}', compute)


def structural_neighbours(sectors: np.ndarray) -> np.ndarray:
    """Boolean matrix: the sectors that differ in two or four open orbitals, the only ones H can connect."""
    changed = np.bitwise_count(sectors[:, None] ^ sectors[None, :])
    return (changed == 2) | (changed == 4)


def coupling_table(system: System) -> pd.DataFrame:
    """One row per pair of neighbouring sectors (P < Q): masks, open orbitals changed, largest |<I|H|J>| and |<Psi_P|H|Psi_Q>| (Ha)."""
    graph = sector_couplings(system)
    sectors = graph['sectors']
    first, second = np.nonzero(np.triu(structural_neighbours(sectors)))
    return pd.DataFrame(dict(sector_p=sectors[first], sector_q=sectors[second], flipped_orbitals=sectors[first] ^ sectors[second],
                             largest_coupling_hartree=graph['largest'][first, second], exact_state_coupling_hartree=np.abs(graph['exact_state_coupling'][first, second])))


# ── what H alone shows ───────────────────────────────────────────────────────────────────────────────────────────────────────────


def coupling_cut_table(system: System, cuts_hartree: tuple[float, ...] = COUPLING_CUTS_HARTREE) -> pd.DataFrame:
    """Per cut: sector pairs whose largest coupling reaches it, structural pairs, and the neighbours per sector (min, median, max)."""
    graph = sector_couplings(system)
    structural = structural_neighbours(graph['sectors'])
    rows = []
    for cut in cuts_hartree:
        degree = ((graph['largest'] >= cut) & structural).sum(1)
        rows.append(dict(cut_hartree=cut, sector_pairs=int(np.triu(graph['largest'] >= cut).sum()), structural_pairs=int(np.triu(structural).sum()),
                         neighbours_min=int(degree.min()), neighbours_median=int(np.median(degree)), neighbours_max=int(degree.max())))
    return pd.DataFrame(rows)


def block_labels(largest: np.ndarray, weight: np.ndarray, coupling_cut_hartree: float) -> tuple[np.ndarray, pd.DataFrame]:
    """(block label of each sector, blocks heaviest first with ``label``, ``sectors``, ``exact_weight``): sectors joined by couplings >= the cut."""
    count, label = connected_components(largest >= coupling_cut_hartree, directed=False)
    blocks = pd.DataFrame(dict(label=np.arange(count), sectors=np.bincount(label, minlength=count), exact_weight=np.bincount(label, weights=weight, minlength=count)))
    return label, blocks.sort_values('exact_weight', ascending=False, kind='stable').reset_index(drop=True)


def coupling_blocks(system: System, coupling_cut_hartree: float = ZERO_COUPLING_HARTREE) -> pd.DataFrame:
    """The blocks of sectors H connects at ``coupling_cut_hartree``, heaviest first: label, sectors, exact_weight."""
    graph = sector_couplings(system)
    return block_labels(graph['largest'], graph['weight'], coupling_cut_hartree)[1]


def quantiles_of_log10(values: np.ndarray) -> list[float]:
    """0/10/50/90/100 % quantiles of log10 of ``values`` (zeros count as 1e-30), to one decimal."""
    return np.round(np.percentile(np.log10(np.maximum(values, 1e-30)), [0, 10, 50, 90, 100]), 1).tolist()


def coupling_summary(system: System, strong_edge_cut_hartree: float = HAMILTONIAN_EDGE_CUT_HARTREE, zero_coupling_hartree: float = ZERO_COUPLING_HARTREE,
                     same_flip_set_cut_hartree: float = SAME_FLIP_SET_CUT_HARTREE, heavy_sector_weight: float = HEAVY_SECTOR_WEIGHT) -> dict:
    """The numbers the study quotes about H alone: blocks, neighbours, strong edges per sector, flip sets, and for [2Fe-2S] the iron-A split."""
    graph = sector_couplings(system)
    sectors, largest, weight = graph['sectors'], graph['largest'], graph['weight']
    structural = structural_neighbours(sectors)
    assert not np.any(largest[~structural] > 0), 'H couples sectors that differ in other than 2 or 4 open orbitals'
    label, blocks = block_labels(largest, weight, zero_coupling_hartree)
    in_home = label == blocks.label[0]
    inside = in_home[:, None] & in_home[None, :] & structural
    i, j = np.nonzero(np.triu(inside & (largest >= same_flip_set_cut_hartree)))
    spread = pd.DataFrame(dict(flip=sectors[i] ^ sectors[j], log=np.log10(largest[i, j]))).groupby('flip').log.agg(lambda x: x.max() - x.min())
    strong_per_sector = ((largest >= strong_edge_cut_hartree) & in_home[:, None] & in_home[None, :]).sum(1)[in_home]
    heavy = weight[in_home] >= heavy_sector_weight
    symmetry_blocks = block_labels(largest, weight, SYMMETRY_BLOCK_CUT_HARTREE)[1]
    summary = dict(
        sectors=len(sectors), structural_neighbours_per_sector=sorted({int(n) for n in structural.sum(1)}), exact_energy_hartree=float(graph['energy']),
        smallest_structural_coupling_hartree=float(largest[np.triu(structural)].min()), all_structural_pairs_coupled=bool(np.all(largest[structural] >= zero_coupling_hartree)),
        blocks=len(blocks), sectors_per_block=blocks.sectors.tolist(), exact_weight_per_block=[float(f'{w:.3g}') for w in blocks.exact_weight],
        blocks_at_symmetry_cut=len(symmetry_blocks), sectors_per_block_at_symmetry_cut=symmetry_blocks.sectors.tolist(),
        home_block_sectors=int(in_home.sum()), home_block_structural_pairs=int(np.triu(inside).sum()),
        home_block_log10_coupling_quantiles=quantiles_of_log10(largest[np.triu(inside)]),
        flip_sets=len(spread), flip_set_spread_median=float(spread.median()), flip_set_spread_max=float(spread.max()),
        strong_edges_per_sector_min=int(strong_per_sector.min()), strong_edges_per_sector_median=int(np.median(strong_per_sector)),
        strong_edges_per_sector_max=int(strong_per_sector.max()), heavy_sectors=int(heavy.sum()), strong_edges_mean_per_heavy_sector=float(strong_per_sector[heavy].mean()),
        strong_edges_mean_per_other_sector=float(strong_per_sector[~heavy].mean()))
    if system_family(system) == 'fe2s2':
        odd = np.bitwise_count((sectors[:, None] ^ sectors[None, :]) & FIRST_BLOCK_OF_ORBITALS) % 2 == 1
        for name, mask in (('odd_change_on_iron_a', odd), ('even_change_on_iron_a', ~odd)):
            summary[f'{name}_pairs'] = int(np.triu(structural & mask).sum())
            summary[f'{name}_log10_coupling_quantiles'] = quantiles_of_log10(largest[np.triu(structural & mask)])
    return summary


def coupling_report(system: System) -> str:
    """The text of the study's coupling report for one system (census, cuts, blocks, regularity, strong edges)."""
    census, cuts, summary = integral_census(system), coupling_cut_table(system), coupling_summary(system)
    lines = [f'== {system.name}  ({system.fcidump.relative_to(systems.REPO)})']
    for kind, row in census.iterrows():
        lines.append(f'  {kind:>14}: ' + ', '.join(f'{name} {row[name]}' for name in INTEGRAL_BIN_LABELS) + f'  (of {row.total})')
    lines.append(f'  sectors {summary["sectors"]}; structural neighbours per sector {summary["structural_neighbours_per_sector"]}; exact energy {summary["exact_energy_hartree"]:.10f} Ha')
    for row in cuts.itertuples():
        lines.append(f'  coupling >= {row.cut_hartree:7.0e} Ha: {row.sector_pairs:6d} sector pairs of {row.structural_pairs};'
                     f' neighbours per sector min {row.neighbours_min}, median {row.neighbours_median}, max {row.neighbours_max}')
    lines.append(f'  blocks of sectors H connects (>= {ZERO_COUPLING_HARTREE:.0e} Ha): {summary["blocks"]}; sectors per block {summary["sectors_per_block"]};'
                 f' exact weight per block {summary["exact_weight_per_block"]}')
    lines.append(f'  within the exact state\'s block ({summary["home_block_sectors"]} sectors, {summary["home_block_structural_pairs"]} structural pairs): log10 largest coupling'
                 f' quantiles 0/10/50/90/100 % = {summary["home_block_log10_coupling_quantiles"]}')
    lines.append(f'  same flipped orbitals, same coupling? {summary["flip_sets"]} flip sets (open orbitals that change); spread of log10 largest coupling'
                 f' within a flip set: median {summary["flip_set_spread_median"]:.2f}, max {summary["flip_set_spread_max"]:.2f}. Sectors with a coupling >= {HAMILTONIAN_EDGE_CUT_HARTREE:g} Ha per sector:'
                 f' min {summary["strong_edges_per_sector_min"]}, median {summary["strong_edges_per_sector_median"]}, max {summary["strong_edges_per_sector_max"]};'
                 f' mean {summary["strong_edges_mean_per_heavy_sector"]:.1f} for the {summary["heavy_sectors"]} sectors of weight >= {scientific(HEAVY_SECTOR_WEIGHT)},'
                 f' {summary["strong_edges_mean_per_other_sector"]:.1f} for the others')
    if system_family(system) == 'fe2s2':
        for text, name in (('odd change on iron A (charge-transfer step)', 'odd_change_on_iron_a'), ('even change on iron A', 'even_change_on_iron_a')):
            lines.append(f'  {text}: {summary[f"{name}_pairs"]} pairs, log10 largest coupling quantiles 0/10/50/90/100 % = {summary[f"{name}_log10_coupling_quantiles"]}')
    return '\n'.join(lines)


# ── the sectors a method holds ───────────────────────────────────────────────────────────────────────────────────────────────────


def sector_positions(sectors: np.ndarray, weight: np.ndarray, weight_floor: float) -> np.ndarray:
    """(x, y) per sector: x = seniority shifted by open shells in orbitals 0-4, plus jitter; y = exact weight, at least ``weight_floor``."""
    open_first = np.bitwise_count(sectors & FIRST_BLOCK_OF_ORBITALS)
    seniority = np.bitwise_count(sectors)
    jitter = np.random.default_rng(0).uniform(-0.07, 0.07, len(sectors))
    return np.c_[seniority + 0.3 * (open_first - seniority / 2) + jitter, np.maximum(weight, weight_floor)]


@lru_cache(maxsize=None)
def sector_graph_panel(system: System, hci_seed: str | None = None) -> dict:
    """Ground-state block of the sector graph with, per method (HCI, SQuAD), sectors held, share of exact weight held and title; computed once."""
    runs = determinant_sets.squad_runs_and_hci_table(system)['runs']
    run = runs.iloc[0]
    seed = hci_seed or ('af' if system_family(system) == 'fe2s2' else 'hf')
    hci = next(h for h in determinant_sets.hci_sets_nearest_in_size(system, runs.dimension.mean()) if h['seed'] == seed)
    graph, state = sector_couplings(system), systems.exact_state(system)
    assert abs(graph['energy'] - run.E_ref) < 1e-6, (system.name, graph['energy'], run.E_ref)
    block, blocks = block_labels(graph['largest'], graph['weight'], SYMMETRY_BLOCK_CUT_HARTREE)
    home = block == blocks.label[0]
    sets = {'HCI': hci['keys'], 'SQuAD': systems.squad_bag(run.round_psi0_file)[0]}
    energies = {'HCI': systems.span_energy(system, hci['keys']), 'SQuAD': run.E_ref + run.error_before_rotation_mHa / MILLIHARTREE}
    labels = {'HCI': f'HCI, {seed.upper()} seed, ε = {np.format_float_scientific(hci["eps"], trim="-", exp_digits=1)} Ha', 'SQuAD': 'SQuAD, replicate 1'}
    sector_of, squared, nsec = sector_index(state['keys'], graph['sectors']), state['coefficients'] ** 2, len(graph['sectors'])
    methods, held_rows = {}, []
    for name, keys in sets.items():
        inside = np.isin(state['keys'], keys)
        assert inside.sum() == len(keys)
        held = np.bincount(sector_of, weights=inside, minlength=nsec)
        assert held[~home].sum() == 0, f'{name} holds determinants outside the ground state\'s symmetry block'
        missed = np.bincount(sector_of, weights=squared * ~inside, minlength=nsec)
        held_rows.append(dict(method=name, sectors_held=int((held > 0).sum()), sectors_full=int(np.sum((held > 0) & (missed <= 0.01 * graph['weight']))),
                              missed_weight_in_held_sectors=float(missed[held > 0].sum()), missed_weight_in_sectors_not_held=float(missed[held == 0].sum())))
        error_mha = (energies[name] - run.E_ref) * MILLIHARTREE
        share = np.bincount(sector_of, weights=squared * inside, minlength=nsec) / np.maximum(graph['weight'], 1e-300)
        methods[name] = dict(held=held[home], share=share[home], label=labels[name], size=len(keys), error_mha=error_mha,
                             title=f'{labels[name]}\n{len(keys):,} SDs in {int((held > 0).sum())} of {int(home.sum())} sectors\n'
                                   f'error {error_mha:.3f} mHa; exact weight missed {1 - float(np.sum(squared * inside)):.1e}')
    only = {'HCI': (methods['HCI']['held'] > 0) & (methods['SQuAD']['held'] == 0), 'SQuAD': (methods['SQuAD']['held'] > 0) & (methods['HCI']['held'] == 0)}
    return dict(system=system, geometry=system.geometry, sectors=graph['sectors'][home], weight=graph['weight'][home], largest=graph['largest'][np.ix_(home, home)],
                exact_state_coupling=graph['exact_state_coupling'][np.ix_(home, home)], methods=methods, only=only, held_table=pd.DataFrame(held_rows),
                left_out_sectors=int((~home).sum()))


def held_sector_table(system: System, hci_seed: str | None = None) -> pd.DataFrame:
    """Per method: sectors held, sectors with at least 0.99 of their exact weight held, and exact weight missed inside and outside held sectors."""
    return sector_graph_panel(system, hci_seed)['held_table']


def omit_unheld_seniorities(panel: dict) -> dict:
    """The panel without the seniorities in which neither method holds a determinant; ``counts`` of held sectors are taken before."""
    hci, squad = panel['methods']['HCI']['held'] > 0, panel['methods']['SQuAD']['held'] > 0
    counts = {'both': int(np.sum(hci & squad)), 'HCI only': int(np.sum(hci & ~squad)), 'SQuAD only': int(np.sum(squad & ~hci)), 'neither': int(np.sum(~hci & ~squad))}
    seniority = np.bitwise_count(panel['sectors'])
    keep = np.isin(seniority, np.unique(seniority[hci | squad]))
    omitted = dict(seniorities=sorted(set(seniority[~keep].tolist())), sectors=int((~keep).sum()), weight=float(panel['weight'][~keep].sum()))
    methods = {name: dict(m, held=m['held'][keep], share=m['share'][keep]) for name, m in panel['methods'].items()}
    return dict(panel, sectors=panel['sectors'][keep], weight=panel['weight'][keep], largest=panel['largest'][np.ix_(keep, keep)],
                exact_state_coupling=panel['exact_state_coupling'][np.ix_(keep, keep)], methods=methods,
                only={name: only[keep] for name, only in panel['only'].items()}, counts=counts, omitted=omitted)


def exclusive_subgraph_table(system: System, edge_cut_hartree: float = HAMILTONIAN_EDGE_CUT_HARTREE, hci_seed: str | None = None) -> pd.DataFrame:
    """Per method: sectors only it holds, their exact weight and the share the method holds, edges (>= cut) among them, pieces, sectors per seniority."""
    panel = sector_graph_panel(system, hci_seed)
    rows = []
    for name, only in panel['only'].items():
        connected = panel['largest'][np.ix_(only, only)] >= edge_cut_hartree
        row = dict(method=name, sectors=int(only.sum()), exact_weight=float(panel['weight'][only].sum()),
                   weight_held_by_the_method=float(np.sum(panel['methods'][name]['share'][only] * panel['weight'][only])),
                   edges=int(np.triu(connected, 1).sum()), pieces=int(connected_components(connected, directed=False)[0]) if only.any() else 0)
        counts = np.bincount(np.bitwise_count(panel['sectors'][only]), minlength=system.norb + 1)
        rows.append(row | {f'seniority_{s}': int(counts[s]) for s in range(0, system.norb + 1, 2)})
    return pd.DataFrame(rows)


def graph_numbers(system: System, edge_cut_hartree: float = HAMILTONIAN_EDGE_CUT_HARTREE, hci_seed: str | None = None) -> dict:
    """Numbers printed with a drawn H-edge graph: sectors drawn, edges, mean edges per heavy and other sector, counts held, seniorities left out."""
    panel = omit_unheld_seniorities(sector_graph_panel(system, hci_seed))
    heavy = panel['weight'] >= HEAVY_SECTOR_WEIGHT
    reached = panel['largest'] >= edge_cut_hartree
    return dict(sectors_drawn=len(panel['sectors']), edges=int(np.triu(reached, 1).sum()), heavy_sectors=int(heavy.sum()),
                mean_edges_per_heavy_sector=float(reached[heavy].sum(1).mean()), mean_edges_per_other_sector=float(reached[~heavy].sum(1).mean()),
                left_out_sectors=panel['left_out_sectors'], omitted_seniorities=panel['omitted']['seniorities'], omitted_sectors=panel['omitted']['sectors'],
                omitted_weight=panel['omitted']['weight'], **{f'sectors_{name.replace(" ", "_").lower()}': n for name, n in panel['counts'].items()})


# ── drawing ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────


def scientific(value: float) -> str:
    """'1e-5' for 1e-5."""
    return np.format_float_scientific(value, trim='-', exp_digits=1)


def fill_colour(base: str, share: float) -> tuple[float, ...]:
    """``base`` lightened towards white: the colour strength of the share bin ``share`` falls in."""
    strength = next(s for lower, s, _ in SHARE_BINS if share >= lower)
    return tuple(1 - strength * (1 - v) for v in to_rgb(base))


def node_size(n: np.ndarray | float) -> np.ndarray | float:
    """Marker size (points) of a node holding n determinants; its area grows as sqrt(n)."""
    return np.sqrt(6 + 4.5 * np.sqrt(n))


def share_and_size_handles() -> list[Line2D]:
    """Legend entries for the fill (share of the sector's exact weight held) and the size (determinants held)."""
    handles = [Line2D([], [], ls='', marker='o', markersize=9, markerfacecolor=fill_colour('#555555', lower + 1e-9), markeredgecolor='#555555', label=text)
               for lower, _, text in SHARE_BINS]
    return handles + [Line2D([], [], ls='', marker='o', markersize=node_size(n), markerfacecolor='white', markeredgecolor='#555555', label=f'{n:,} SDs held')
                      for n in (10, 100, 1000)]


def none_held_handle() -> Line2D:
    """Legend entry of a sector no determinant of the method is in."""
    return Line2D([], [], ls='', marker='o', markersize=3, markerfacecolor='none', markeredgecolor='0.65', label='none held')


def shade_sub_columns(ax: Axes, seniorities: list[int], family: str) -> None:
    """Shade the sub-columns whose open shells in orbitals 0-4 have the parity of the family's shading."""
    for s in seniorities:
        for a in range(max(0, s - 5), min(5, s) + 1):
            if a % 2 == SHADED_PARITY[family]:
                ax.axvspan(s + 0.3 * (a - s / 2) - 0.13, s + 0.3 * (a - s / 2) + 0.13, color='0.93', zorder=0, lw=0)


def legend_room(handles: list, ncol: int, title: str, figure: Figure) -> float:
    """Share of the figure height the bottom legend needs: its title lines and rows of entries (inches measured on the renders)."""
    return (0.2 + 0.17 * (title.count('\n') + 1) + 0.22 * -(-len(handles) // ncol)) / figure.get_figheight()


def new_figure(width: float, height: float, columns: int = 1) -> tuple[Figure, np.ndarray]:
    """A figure (not owned by pyplot) with ``columns`` axes sharing y, drawn with matplotlib's default style whatever the session's."""
    with matplotlib.style.context('default'):
        figure = Figure(figsize=(width, height))
        axes = np.atleast_1d(figure.subplots(1, columns, sharey=True))
    for ax in axes:
        ax.tick_params(labelsize=10)
    return figure, axes


def draw_exact_state_edges(ax: Axes, positions: np.ndarray, first: np.ndarray, second: np.ndarray, coupling: np.ndarray) -> None:
    """Grey lines between sectors, wider the stronger the exact-state coupling (relative to the weakest drawn)."""
    if len(first) == 0:
        return
    widths = 0.25 + 0.35 * np.log10(coupling / coupling.min())
    ax.add_collection(LineCollection(np.stack([positions[first], positions[second]], axis=1), colors=[(0.6, 0.6, 0.6, 0.45)], linewidths=widths, capstyle='projecting', zorder=1))


def figure_exact_state_coupling_sector_graph(system: System | None = None, coupling_cut_hartree: float = EXACT_STATE_COUPLING_CUT_HARTREE, hci_seed: str | None = None) -> Figure:
    """[2Fe-2S] sector graph, HCI and SQuAD panels: edges are |<Psi_P|H|Psi_Q>| of the exact state projected on the sectors, at least the cut."""
    system = systems.SYSTEMS['fe2s2'] if system is None else system
    panel, family = sector_graph_panel(system, hci_seed), system_family(system)
    positions = sector_positions(panel['sectors'], panel['weight'], EXACT_STATE_GRAPH_WEIGHT_FLOOR)
    first, second = np.nonzero(np.triu(np.abs(panel['exact_state_coupling']) >= coupling_cut_hartree, 1))
    coupling = np.abs(panel['exact_state_coupling'][first, second])
    figure, axes = new_figure(11, 6.9, 2)
    for ax, name in zip(axes, ('HCI', 'SQuAD')):
        held, share = panel['methods'][name]['held'], panel['methods'][name]['share']
        shade_sub_columns(ax, list(range(0, 11, 2)), family)
        draw_exact_state_edges(ax, positions, first, second, coupling)
        ax.scatter(positions[held == 0, 0], positions[held == 0, 1], s=7, facecolor='none', edgecolor='0.65', lw=0.5, zorder=2)
        filled = [k for k in np.argsort(-held) if held[k] > 0]
        ax.scatter(positions[filled, 0], positions[filled, 1], s=node_size(held[filled]) ** 2, c=[fill_colour(COLORS[name], share[k]) for k in filled],
                   edgecolor=COLORS[name], lw=0.7, zorder=3)
        ax.set_title(panel['methods'][name]['title'], fontsize=11)
        ax.set_xticks(range(0, 11, 2))
        ax.set_xlim(-0.9, 10.9)
        ax.set_yscale('log')
        ax.set_xlabel(f'Seniority of the sector\n(sub-columns: {SUB_COLUMNS[family]}, fewer to the left)', fontsize=11)
    axes[0].set_ylabel('Exact weight of the sector (Σ c² over its SDs)', fontsize=11)
    axes[0].set_ylim(2e-10, 3)
    handles = share_and_size_handles() + [none_held_handle()]
    title = (f'Fill: share of the sector\'s exact weight held.   Size: SDs held.\n{SHADING[family]}   Lines: coupling energy ≥ {scientific(coupling_cut_hartree)} Ha.')
    with matplotlib.style.context('default'):
        figure.legend(handles=handles, loc='lower center', ncol=4, fontsize=LEGEND_SIZE, frameon=False, title=title, title_fontsize=LEGEND_SIZE)
        figure.tight_layout(rect=(0, 0.16, 1, 1))
    return figure


def positions_of(panel: dict) -> np.ndarray:
    """Node positions of a panel of the H-edge graphs."""
    return sector_positions(panel['sectors'], panel['weight'], SECTOR_WEIGHT_FLOOR)


def shade_and_axes(ax: Axes, panel: dict, family: str) -> None:
    """Shaded sub-columns, seniority ticks, and a log weight axis from the lightest sector to 3."""
    seniority = np.bitwise_count(panel['sectors'])
    shade_sub_columns(ax, sorted(set(seniority.tolist())), family)
    ax.set_xticks(sorted(set(seniority.tolist())))
    ax.set_xlim(seniority.min() - 0.9, seniority.max() + 0.9)
    ax.set_yscale('log')
    ax.set_ylim(max(panel['weight'].min(), SECTOR_WEIGHT_FLOOR) / 3, 3)


def draw_hamiltonian_edges(ax: Axes, positions: np.ndarray, panel: dict, edge_cut_hartree: float) -> int:
    """Every edge >= the cut in grey, then each method's exclusive subgraph in its colour; returns the number of edges."""
    largest = panel['largest']
    top = np.log10(largest.max())
    i, j = np.nonzero(np.triu(largest >= edge_cut_hartree, 1))
    order = np.argsort(largest[i, j])
    i, j = i[order], j[order]
    level = (np.log10(largest[i, j]) - np.log10(edge_cut_hartree)) / max(top - np.log10(edge_cut_hartree), 1e-9)
    ax.add_collection(LineCollection(np.stack([positions[i], positions[j]], axis=1), colors=[(0, 0, 0, 0.03 + 0.3 * v) for v in level], linewidths=0.2 + 1.1 * level, zorder=1))
    for name, only in panel['only'].items():
        mask = only[i] & only[j]
        if mask.any():
            rgb = to_rgb(COLORS[name])
            ax.add_collection(LineCollection(np.stack([positions[i[mask]], positions[j[mask]]], axis=1), colors=[(*rgb, 0.45 + 0.5 * v) for v in level[mask]],
                                             linewidths=0.7 + 1.6 * level[mask], zorder=1.5))
    return len(i)


def legend_text(family: str, panel: dict, edge_cut_hartree: float) -> str:
    """Notes under an H-edge graph: what the lines are, the shading, the sectors and seniorities left out, the weight floor."""
    omitted = panel['omitted']
    return (f'Lines: largest |H_IJ| between the two sectors\' SDs ≥ {edge_cut_hartree:g} Ha; darker and wider = stronger; coloured = both ends held by that method only.\n'
            f'{SHADING[family]}'
            + (f'\nLeft out: the {panel["left_out_sectors"]} sectors H does not connect to the ground state\'s symmetry block (none held).' if panel['left_out_sectors'] else '')
            + (f'\nLeft out: seniority {", ".join(map(str, omitted["seniorities"]))} ({omitted["sectors"]} sectors, exact weight {omitted["weight"]:.1e}),'
               f' where neither method holds an SD.' if omitted['sectors'] else '')
            + (f'\nSectors lighter than {SECTOR_WEIGHT_FLOOR:g} are drawn at {SECTOR_WEIGHT_FLOOR:g}.' if np.any(panel['weight'] < SECTOR_WEIGHT_FLOOR) else ''))


def holders_with_exclusive_sectors(panel: dict) -> list[str]:
    """Methods that hold a sector the other does not; legend entries for the others would show nothing."""
    return [name for name in ('HCI', 'SQuAD') if panel['only'][name].any()]


def figure_hamiltonian_edge_sector_graph(system: System, edge_cut_hartree: float = HAMILTONIAN_EDGE_CUT_HARTREE, hci_seed: str | None = None) -> Figure:
    """H-edge sector graph, one panel per method: edges are the largest |<I|H|J>| between two sectors' SDs, at least the cut."""
    panel, family = omit_unheld_seniorities(sector_graph_panel(system, hci_seed)), system_family(system)
    positions = positions_of(panel)
    figure, axes = new_figure(11, 7.0, 2)
    for ax, name in zip(axes, ('HCI', 'SQuAD')):
        shade_and_axes(ax, panel, family)
        draw_hamiltonian_edges(ax, positions, panel, edge_cut_hartree)
        held, share = panel['methods'][name]['held'], panel['methods'][name]['share']
        ax.scatter(positions[held == 0, 0], positions[held == 0, 1], s=7, facecolor='none', edgecolor='0.65', lw=0.5, zorder=2)
        filled = [k for k in np.argsort(-held) if held[k] > 0]
        ax.scatter(positions[filled, 0], positions[filled, 1], s=node_size(held[filled]) ** 2, c=[fill_colour(COLORS[name], share[k]) for k in filled],
                   edgecolor=COLORS[name], lw=[1.6 if panel['only'][name][k] else 0.7 for k in filled], zorder=3)
        ax.set_title(panel['methods'][name]['title'], fontsize=11)
        ax.set_xlabel(f'Seniority of the sector\n(sub-columns: {SUB_COLUMNS[family]}, fewer to the left)', fontsize=11)
    axes[0].set_ylabel(('' if family == 'fe2s2' else f'N2 at {system.geometry} Å\n') + 'Exact weight of the sector (Σ c² over its SDs)', fontsize=11)
    handles = share_and_size_handles() + [none_held_handle()]
    handles += [Line2D([], [], color=COLORS[name], lw=1.8, label=f'{name}-only subgraph') for name in holders_with_exclusive_sectors(panel)]
    title = 'Fill: share of the sector\'s exact weight held.   Size: SDs held.   Thick outline: only this method holds the sector.\n' + legend_text(family, panel, edge_cut_hartree)
    with matplotlib.style.context('default'):
        figure.legend(handles=handles, loc='lower center', ncol=5, fontsize=LEGEND_SIZE, frameon=False, title_fontsize=LEGEND_SIZE, title=title)
        figure.tight_layout(rect=(0, legend_room(handles, 5, title, figure), 1, 1))
    return figure


def figure_hamiltonian_edge_sector_graph_one_graph(system: System, edge_cut_hartree: float = HAMILTONIAN_EDGE_CUT_HARTREE, hci_seed: str | None = None) -> Figure:
    """H-edge sector graph of both methods in one: left half of a node HCI, right half SQuAD; outline = who holds it."""
    panel, family = omit_unheld_seniorities(sector_graph_panel(system, hci_seed)), system_family(system)
    positions = positions_of(panel)
    figure, (ax,) = new_figure(8.2, 8.6)
    shade_and_axes(ax, panel, family)
    draw_hamiltonian_edges(ax, positions, panel, edge_cut_hartree)
    hci, squad = panel['methods']['HCI'], panel['methods']['SQuAD']
    largest_held = np.maximum(hci['held'], squad['held'])
    for k in np.argsort(-largest_held):
        if largest_held[k] == 0:
            ax.plot(*positions[k], ls='', marker='o', markersize=2.6, markerfacecolor='none', markeredgecolor='0.65', markeredgewidth=0.5, zorder=2)
            continue
        halves = [fill_colour(COLORS[name], m['share'][k]) if m['held'][k] > 0 else 'white' for name, m in (('HCI', hci), ('SQuAD', squad))]
        outline = COLORS['HCI'] if panel['only']['HCI'][k] else (COLORS['SQuAD'] if panel['only']['SQuAD'][k] else BOTH_OUTLINE)
        ax.plot(*positions[k], ls='', marker='o', markersize=node_size(largest_held[k]), fillstyle='left', markerfacecolor=halves[0], markerfacecoloralt=halves[1],
                markeredgecolor=outline, markeredgewidth=1.4 if outline != BOTH_OUTLINE else 0.6, zorder=3)
    counts = panel['counts']
    name = '[2Fe-2S] (10e,10o)' if family == 'fe2s2' else f'N2 (10e,10o) at {system.geometry} Å'
    ax.set_title(f'{name}\nsectors held by both {counts["both"]}, HCI only {counts["HCI only"]}, SQuAD only {counts["SQuAD only"]}, neither {counts["neither"]}\n'
                 f'HCI {hci["size"]:,} SDs, error {hci["error_mha"]:.3f} mHa; SQuAD {squad["size"]:,} SDs, error {squad["error_mha"]:.3f} mHa', fontsize=10.5)
    ax.set_xlabel(f'Seniority of the sector\n(sub-columns: {SUB_COLUMNS[family]}, fewer to the left)', fontsize=11)
    ax.set_ylabel('Exact weight of the sector (Σ c² over its SDs)', fontsize=11)
    full = fill_colour(COLORS['HCI'], 1.0), fill_colour(COLORS['SQuAD'], 1.0)
    exclusive = holders_with_exclusive_sectors(panel)
    handles = [Line2D([], [], ls='', marker='o', markersize=11, fillstyle='left', markerfacecolor=full[0], markerfacecoloralt=full[1], markeredgecolor=BOTH_OUTLINE,
                      markeredgewidth=0.6, label='both hold it (left HCI, right SQuAD)'),
               Line2D([], [], ls='', marker='o', markersize=11, fillstyle='left', markerfacecolor=full[0], markerfacecoloralt='white', markeredgecolor=COLORS['HCI'],
                      markeredgewidth=1.4, label='HCI only' if 'HCI' in exclusive else 'HCI only (none here)'),
               Line2D([], [], ls='', marker='o', markersize=11, fillstyle='left', markerfacecolor='white', markerfacecoloralt=full[1], markeredgecolor=COLORS['SQuAD'],
                      markeredgewidth=1.4, label='SQuAD only' if 'SQuAD' in exclusive else 'SQuAD only (none here)'),
               Line2D([], [], ls='', marker='o', markersize=3, markerfacecolor='none', markeredgecolor='0.65', label='neither')]
    handles += share_and_size_handles()
    handles += [Line2D([], [], color=COLORS[held_name], lw=1.8, label=f'{held_name}-only subgraph') for held_name in exclusive]
    title = ('Each half filled by that method\'s share of the sector\'s exact weight (white: it holds none).   Size: SDs held by the method holding more.\n'
             + legend_text(family, panel, edge_cut_hartree)).replace('.   ', '.\n').replace('; coloured', ';\ncoloured')
    with matplotlib.style.context('default'):
        figure.legend(handles=handles, loc='lower center', ncol=3, fontsize=LEGEND_SIZE, frameon=False, title_fontsize=LEGEND_SIZE, title=title)
        figure.tight_layout(rect=(0, legend_room(handles, 3, title, figure), 1, 1))
    return figure


def save_figure(figure: Figure, stem: str) -> list[Path]:
    """Write ``<stem>.png`` (150 dpi) and ``<stem>.pdf`` under ``systems.CACHE/figures``; returns the two paths."""
    folder = systems.CACHE / 'figures'
    folder.mkdir(parents=True, exist_ok=True)
    paths = [folder / f'{stem}{suffix}' for suffix in ('.png', '.pdf')]
    for path in paths:
        figure.savefig(path, dpi=150)
    return paths
