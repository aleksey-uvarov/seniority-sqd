"""Figures of the per-sector tables written by sector_projection_table.py and sector_projection_remaining.py. Owner's request, 2026-10-30. Run from the repo root. Reads tables/ only and writes figures/; no sampling, no solves.
Each dot of the sector figures is one kept sector of one run. Sectors without an important SD have mass 0 by definition, so they stay off the mass axes; the script prints how many there are and what they hold, for the captions."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from notebooks import plot_style as style
from sqdlab import plots

TABLES, FIGURES = HERE / 'tables', HERE / 'figures'
FONT_SCALE = 1.4
NO_CAP, CAPPED = 'no seniority cap', 'seniority <= 6'
REPLICATE = 2
PANELS = {'N2 10o 1.50': 'N$_2$ (10e,10o), 1.50 Å', 'N2 10o 2.50': 'N$_2$ (10e,10o), 2.50 Å', 'Fe2S2 10o': 'Fe$_2$S$_2$ (10e,10o)'}
SENIORITY_STYLES = {0: (style.CB_BLUE, 'o'), 2: (style.CB_GREEN, 's'), 4: (style.CB_ORANGE, '^'), 6: (style.CB_VERMIL, 'D'), 8: (style.CB_PURPLE, 'v'), 10: ('black', 'P')}
ROUNDS_AFTER_THE_FIRST = (2, 3, 4, 5)
SHORT_MASS_FRACTION = 0.9      # the split of tables/sector_projection_remaining.csv: a sector is short of mass below this fraction of the exact law's


def weight_area(weight):
    """Marker area (pt^2) of a sector's FCI weight: compressed, because weights span seven decades."""
    return 6 * (np.asarray(weight, float) / 1e-7) ** 0.25


def energy_area(energy_mha):
    """Marker area (pt^2) proportional to the energy, one scale for every panel."""
    return np.maximum(2800 * np.asarray(energy_mha, float), 3.0)


def sectors_of_run(sectors: pd.DataFrame, system: str, rounds: int) -> pd.DataFrame:
    return sectors[(sectors.system == system) & (sectors.seniorities == NO_CAP) & (sectors.rounds == rounds) & (sectors.replicate == REPLICATE)]


def dots(ax, frame: pd.DataFrame, x: str, y: str, areas) -> None:
    """One dot per sector, largest first so the small ones stay visible."""
    frame = frame.assign(marker_area=areas).sort_values('marker_area', ascending=False)
    for row in frame.itertuples():
        color, marker = SENIORITY_STYLES[row.seniority]
        ax.scatter(getattr(row, x), getattr(row, y), s=row.marker_area, color=color, marker=marker, edgecolors='white', linewidths=0.5, alpha=0.9, zorder=3, clip_on=False)


def seniority_handles(seniorities) -> list[Line2D]:
    """Legend entries of the seniorities actually drawn."""
    return [Line2D([], [], ls='none', marker=SENIORITY_STYLES[s][1], color=SENIORITY_STYLES[s][0], markersize=8, label=str(s)) for s in sorted(set(seniorities))]


def seniority_and_size_legends(fig, seniorities, size_title: str, sizes: dict[str, float]) -> None:
    seen = seniority_handles(seniorities)
    fig.legend(handles=seen, title='Sector seniority', loc='upper right', bbox_to_anchor=(0.46, 0.0), ncol=len(seen), frameon=False, fontsize=plots.LEGEND_SIZE, columnspacing=1.0, handletextpad=0.2)
    sized = [Line2D([], [], ls='none', marker='o', color='0.45', markersize=float(np.sqrt(area)), label=label) for label, area in sizes.items()]
    fig.legend(handles=sized, title=size_title, loc='upper left', bbox_to_anchor=(0.50, 0.0), ncol=len(sized), frameon=False, fontsize=plots.LEGEND_SIZE, columnspacing=1.2, handletextpad=0.3)


def diagonal(ax, label: str, *, at: float = 0.56, below: bool = True, slope: float = 1.0, color: str = 'dimgray', ls: str = ':') -> None:
    """A reference line through the origin, named on the line. The name stays at the line's angle in data coordinates."""
    ax.plot([0, 1], [0, slope], color=color, ls=ls, lw=1.0, zorder=1)
    angle = np.arctan(slope)
    side = -0.04 if below else 0.04
    ax.text(at - side * np.sin(angle), slope * at + side * np.cos(angle), label, rotation=np.degrees(angle), rotation_mode='anchor', transform_rotates_text=True, ha='center', va='center', fontsize=plots.REFERENCE_SIZE, color='0.25')


def conditions(rounds_text: str, replicates: str) -> list[str]:
    return [f'Sector admission: D$_\\mathrm{{res}}$ > 1e-6; $\\psi_0$ angles; PT allocation | 1e7 shots | {rounds_text} | Replicates: {replicates} | N$_2$: every seniority allowed | Spin targeted | Before orbital rotation']


def fidelity_figure(sectors: pd.DataFrame, rounds: int) -> None:
    fig, axes = plots.grid(2, 3, sharex=True, sharey=True, panel=(4.0, 3.6))
    for column, (system, title) in enumerate(PANELS.items()):
        run = sectors_of_run(sectors, system, rounds)
        top, bottom = axes[0, column], axes[1, column]
        with_important = run[run.important_sds > 0]
        dots(top, with_important, 'F_sector', 'important_mass', weight_area(with_important.fci_weight))
        dots(bottom, run, 'F_sector', 'F_dist_sector', weight_area(run.fci_weight))
        diagonal(bottom, 'F = classical F: signs all right')
        top.set_title(title, fontsize=plots.TITLE_SIZE)
        bottom.set_xlabel('F of the sector\n(signs count)')
        top.set_xlim(-0.03, 1.03)
        top.set_ylim(-0.03, 1.03)
    axes[0, 0].set_ylabel('Probability on important SDs')
    axes[1, 0].set_ylabel('Classical F of the sector\n(probabilities only)')
    seniority_and_size_legends(fig, sectors[(sectors.seniorities == NO_CAP) & (sectors.rounds == rounds) & (sectors.replicate == REPLICATE)].seniority, 'FCI weight of the sector', {'1e-6': float(weight_area(1e-6)), '1e-4': float(weight_area(1e-4)), '1e-2': float(weight_area(1e-2)), '1': float(weight_area(1.0))})
    plots.fixed_box(fig, conditions(f'R = {rounds}', f'1 (replicate {REPLICATE})'))
    plots.save(fig, FIGURES / f'sector_fidelity_vs_important_mass_and_classical_fidelity_rounds{rounds}')


def mass_figure(sectors: pd.DataFrame, rounds: int) -> None:
    fig, axes = plots.grid(1, 3, sharex=True, sharey=True, panel=(4.0, 3.9))
    for ax, (system, title) in zip(axes[0], PANELS.items()):
        run = sectors_of_run(sectors, system, rounds)
        energy = -run.remaining_lowering_mha
        with_important = run[run.important_sds > 0]
        short = (run.important_sds > 0) & (run.important_mass < SHORT_MASS_FRACTION * run.important_mass_exact_law)
        dots(ax, with_important, 'important_mass_exact_law', 'important_mass', energy_area(-with_important.remaining_lowering_mha))
        diagonal(ax, 'same as the exact law', at=0.34, below=False)
        diagonal(ax, f'{SHORT_MASS_FRACTION:.0%} of the exact law', at=0.40, slope=SHORT_MASS_FRACTION, ls='--')
        ax.text(0.03, 0.97, f'Missing energy in sectors\nabove the dashed line:\n{energy[~short].sum():.3f} of {energy.sum():.3f} mHa', transform=ax.transAxes, ha='left', va='top', fontsize=plots.REFERENCE_SIZE, color='0.25')
        ax.set_title(title, fontsize=plots.TITLE_SIZE)
        ax.set_xlabel('Probability on important SDs,\nexact law of the sector')
        ax.set_xlim(-0.03, 1.03)
        ax.set_ylim(-0.03, 1.03)
    axes[0, 0].set_ylabel('Probability on important SDs,\nQSENSE state')
    seniority_and_size_legends(fig, sectors[(sectors.seniorities == NO_CAP) & (sectors.rounds == rounds) & (sectors.replicate == REPLICATE) & (sectors.important_sds > 0)].seniority, 'Missing first-order energy of the sector', {'0.001 mHa': float(energy_area(0.001)), '0.01 mHa': float(energy_area(0.01)), '0.1 mHa': float(energy_area(0.1))})
    plots.fixed_box(fig, conditions(f'R = {rounds}', f'1 (replicate {REPLICATE})'))
    plots.save(fig, FIGURES / f'sector_important_mass_vs_exact_law_sized_by_missing_energy_rounds{rounds}')


def remaining_energy_figure(remaining: pd.DataFrame) -> None:
    order = [('N2 10o 1.50', 'N$_2$ 1.50 Å'), ('N2 10o 2.50', 'N$_2$ 2.50 Å')]
    rows = [(system, cap, rounds, f'{name}, {"seniority ≤ 6" if cap == CAPPED else "no cap"}, R = {rounds}') for system, name in order for cap in (CAPPED, NO_CAP) for rounds in (3, 5)]
    rows += [('Fe2S2 10o', NO_CAP, rounds, f'Fe$_2$S$_2$, R = {rounds}') for rounds in (3, 5)]
    bands = [('out_of_reach_mha', None, 'Out of reach', style.CB_VERMIL, 'white'), ('above_1e3_mha', 'above_1e3_sds', '|c$_\\mathrm{FCI}$| > 1e-3', '#0A2472', 'white'),
             ('between_1e3_1e4_mha', 'between_1e3_1e4_sds', '1e-4 < |c$_\\mathrm{FCI}$| ≤ 1e-3', '#1F51FF', 'white'), ('below_1e4_mha', 'below_1e4_sds', '|c$_\\mathrm{FCI}$| ≤ 1e-4', style.CB_SKY, 'black')]
    fig, axes = plots.grid(1, 1, panel=(7.6, 5.4))
    ax = axes[0, 0]
    for position, (system, cap, rounds, _) in enumerate(rows):
        row = remaining[(remaining.system == system) & (remaining.seniorities == cap) & (remaining.rounds == rounds)].iloc[0]
        left = 0.0
        for column, count, label, color, ink in bands:
            width = abs(float(row[column]))
            ax.barh(position, width, left=left, height=0.8, color=color, edgecolor='white', linewidth=1.0, label=label if position == 0 else None, zorder=3)
            if count is not None and width > 0.025:
                ax.text(left + width / 2, position, f'{int(row[count]):,}', ha='center', va='center', fontsize=plots.REFERENCE_SIZE, color=ink, zorder=4)
            left += width
        ax.text(left + 0.006, position, f'{left:.3f}', ha='left', va='center', fontsize=plots.REFERENCE_SIZE, color='0.25')
    ax.set_yticks(range(len(rows)), [label for *_, label in rows])
    ax.minorticks_off()
    ax.invert_yaxis()
    ax.set_xlim(0, 0.46)
    ax.set_xlabel('First-order energy still missing (mHa)')
    plots.legend_below(fig, axes, columns=4, min_columns=2, title='SDs outside the final space (number in the bar: SDs)')
    plots.fixed_box(fig, [f'Sector admission: D$_\\mathrm{{res}}$ > 1e-6; $\\psi_0$ angles; PT allocation | 1e7 shots | Replicates: 1 (replicate {REPLICATE}) | Spin targeted | Before orbital rotation'])
    plots.save(fig, FIGURES / 'missing_first_order_energy_by_fci_amplitude')


def expected_gain_figure(sectors: pd.DataFrame, rounds: int) -> None:
    fig, axes = plots.grid(1, 3, sharex=True, sharey=True, panel=(4.0, 3.6))
    drawn = []
    for ax, (system, title) in zip(axes[0], PANELS.items()):
        run = sectors_of_run(sectors, system, rounds)
        collecting = run[run.available_lowering_first_round_mha < 0].assign(gain=lambda t: -t.expected_lowering_mha)
        dots(ax, collecting, 'fci_weight', 'gain', np.full(len(collecting), 36.0))
        drawn += collecting.seniority.tolist()
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.text(0.03, 0.97, f'Rank correlation {spearmanr(collecting.gain, collecting.fci_weight).statistic:.2f}', transform=ax.transAxes, ha='left', va='top', fontsize=plots.REFERENCE_SIZE, color='0.25')
        ax.set_title(title, fontsize=plots.TITLE_SIZE)
        ax.set_xlabel('FCI weight of the sector')
    axes[0, 0].set_ylabel('Expected energy lowering,\nsum over rounds (mHa)')
    seen = seniority_handles(drawn)
    fig.legend(handles=seen, title='Sector seniority', loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=len(seen), frameon=False, fontsize=plots.LEGEND_SIZE)
    plots.fixed_box(fig, conditions(f'R = {rounds}', f'1 (replicate {REPLICATE})'))
    plots.save(fig, FIGURES / f'sector_expected_energy_lowering_vs_fci_weight_rounds{rounds}')


def expected_vs_actual_figure(by_round: pd.DataFrame, totals: pd.DataFrame) -> None:
    """Each estimate over the actual lowering of E(S), per round: the first-order term on the SDs actually drawn tests first order alone, and the expected value also carries how far one run's draw lies from the average."""
    keys = ['system', 'seniorities', 'rounds', 'replicate', 'round']
    merged = totals[totals.seniorities == NO_CAP].merge(by_round.groupby(keys).realized_lowering_mha.sum().reset_index(), on=keys)
    fig, axes = plots.grid(1, 3, sharey=True, panel=(4.0, 3.9))      # no sharex: each panel's tick labels carry its own lowering
    series = (('expected_first_order_lowering_mha', 'Expected first-order lowering / actual lowering', '#1F51FF', 'o', -0.13), ('realized_lowering_mha', 'First order on the SDs actually drawn / actual lowering', '#E3170A', 'D', 0.13))
    for ax, (system, title) in zip(axes[0], PANELS.items()):
        run = merged[merged.system == system]
        for column, label, color, marker, shift in series:
            ax.scatter(run['round'] + shift, run[column] / run.energy_change_mha, s=48, color=color, marker=marker, edgecolors='white', linewidths=0.5, alpha=0.85, zorder=3, label=label)
        plots.reference_line(ax, 1.0, 'estimate = actual', vertical=False)
        ax.set_yscale('log')
        ax.set_ylim(0.3, 6)
        ax.set_yticks([0.5, 1, 2, 4], ['0.5', '1', '2', '4'])
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_xticks(ROUNDS_AFTER_THE_FIRST, [f'{number}\n{-run.energy_change_mha[run["round"] == number].median():.3g}' for number in ROUNDS_AFTER_THE_FIRST])
        ax.tick_params(axis='x', which='minor', bottom=False)
        ax.set_xlim(1.6, 5.4)
        ax.set_title(title, fontsize=plots.TITLE_SIZE)
        ax.set_xlabel('Round; below it, median actual\nlowering of E(S) (mHa)')
    axes[0, 0].set_ylabel('Ratio to the\nactual lowering')
    plots.legend_below(fig, axes, columns=2, min_columns=1)
    plots.fixed_box(fig, conditions('R = 3 and 5', '3 (N$_2$), 2 (Fe$_2$S$_2$)'))
    plots.name_reference_lines(fig)
    plots.save(fig, FIGURES / 'expected_vs_actual_energy_lowering_by_round')


if __name__ == '__main__':
    plots.set_font_scale(FONT_SCALE)
    sectors = pd.read_csv(TABLES / 'sector_projection.csv')
    for rounds in (3, 5):
        fidelity_figure(sectors, rounds)
        mass_figure(sectors, rounds)
        expected_gain_figure(sectors, rounds)
        for system in PANELS:
            run = sectors_of_run(sectors, system, rounds)
            none = run[run.important_sds == 0]
            print(f'{system} R={rounds}: {len(run)} sectors, {len(none)} without an important SD (FCI weight {none.fci_weight.sum():.2e}, missing energy {-none.remaining_lowering_mha.sum():.4f} of {-run.remaining_lowering_mha.sum():.4f} mHa); {(run.available_lowering_first_round_mha >= 0).sum()} with nothing to collect (FCI weight {run.fci_weight[run.available_lowering_first_round_mha >= 0].sum():.3f})')
    remaining_energy_figure(pd.read_csv(TABLES / 'sector_projection_remaining.csv'))
    expected_vs_actual_figure(pd.read_csv(TABLES / 'sector_projection_by_round.csv'), pd.read_csv(TABLES / 'sector_projection_round_totals.csv'))
