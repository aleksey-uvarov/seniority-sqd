"""What but_why.ipynb and but_why_appendix.ipynb show: table views and figures over but_why_lib's tables. Display only: nothing here feeds a CSV, so it stays
outside the code hash that decides when a table is recomputed, and editing a view costs no recomputation."""
from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.express as px
from IPython.display import display

import but_why_lib as lib

SAVE_FIGURES = False        # also write each figure as HTML and PNG under FIGURES (PNG needs kaleido and its Chrome; about 1 s per figure)
FIGURES = lib.OUT / 'figures_2026-10-30'
LEGEND_BELOW = dict(orientation='h', yanchor='top', y=-0.2, xanchor='left', x=0, title=None)
WHOLE, THREE_DECIMALS, TWO_DECIMALS, SCIENTIFIC = '{:,.0f}', '{:.3f}', '{:.2f}', '{:.2e}'


def show_table(frame: pd.DataFrame, caption: str, **formats) -> None:
    """``frame`` with ``caption``; formats: whole=[columns], three_decimals=[columns], two_decimals=[columns], scientific=[columns]. Missing values show as a dash."""
    style = frame.style
    for kind, number_format in (('whole', WHOLE), ('three_decimals', THREE_DECIMALS), ('two_decimals', TWO_DECIMALS), ('scientific', SCIENTIFIC)):
        if kind in formats:
            style = style.format(number_format, subset=formats[kind], na_rep='–')
    display(style.set_caption(caption))


def show_figure(fig, name: str) -> None:
    """The figure in the notebook, and with SAVE_FIGURES on disk (a PNG needs kaleido; its absence is reported, not hidden)."""
    if SAVE_FIGURES:
        FIGURES.mkdir(parents=True, exist_ok=True)
        fig.write_html(FIGURES / f'{name}.html', include_plotlyjs='cdn')
        try:
            fig.write_image(FIGURES / f'{name}.png', width=1500, height=fig.layout.height or 600)
        except Exception as exc:
            print(f'{name}: no PNG ({type(exc).__name__})')
    fig.show()


def span(values: pd.Series, number_format: str = TWO_DECIMALS) -> str:
    """One number when all agree, else its smallest and largest over the replicates, with their count: a range of 3 replicates is not an error bar."""
    values = values.dropna()
    if len(values) == 0:
        return '–'
    low, high = number_format.format(values.min()), number_format.format(values.max())
    return f'{low} ({len(values)})' if low == high else f'{low}–{high} ({len(values)})'


def shown_replicate(table: pd.DataFrame) -> pd.Series:
    """The rows of one replicate per (system, run): replicate 2, the first with S_draw and adapted preparations, or the first on disk where 2 was not run."""
    chosen = table.groupby(['system', 'run']).replicate.transform(lambda replicates: 2 if (replicates == 2).any() else replicates.min())
    return table.replicate == chosen


def show_important_determinants(systems: dict) -> None:
    """Per system and cutoff, the SDs with |c_FCI| > epsilon, green where they reach chemical accuracy."""
    counts = pd.DataFrame({name: {eps: len(sds) for eps, sds in lib.important_determinants(s).items()} for name, s in systems.items()}).rename_axis('ε (on |c_FCI|)')
    reaches = pd.DataFrame({name: {eps: lib.subspace_energy(s, sds) - s.fci.energy < s.study.chem_acc_ha for eps, sds in lib.important_determinants(s).items()}
                            for name, s in systems.items()})
    display(counts.style.apply(lambda t: np.where(reaches.loc[t.index, t.columns], 'background-color: #c6efce', ''), axis=None)
            .format(WHOLE).set_caption('SDs above each amplitude cutoff; green: they reach chemical accuracy (lowest root on them, any spin)'))


def show_comparisons(comparisons: pd.DataFrame) -> None:
    """Dimension of QSENSE over the smallest HCI grid state at least as low in energy: by budget, then at 1e7 with the grid's interval."""
    by_budget = comparisons.groupby(['system', 'run', 'shots']).dim_over_hci_at_energy.apply(span).unstack('shots').rename(columns=lambda shots: f'{shots:.0e} shots')
    display(by_budget.fillna('–').style.set_caption('|S| / smallest HCI grid dimension with E ≤ E(QSENSE) (SDs per SD), smallest–largest over the replicates, with their count. Above 1: HCI is smaller'))
    top = comparisons[comparisons.shots == 10**7]
    grouped = top.groupby(['system', 'run'])
    show_table(pd.DataFrame({'|S| (SDs)': grouped.qsense_dim.apply(span, number_format=WHOLE), 'E − E_FCI (mHa)': grouped.qsense_energy_error.apply(lambda x: span(1e3 * x, THREE_DECIMALS)),
                             'HCI at that energy (SDs)': grouped.hci_dim_at_energy.apply(span, number_format=WHOLE), 'next grid state down, misses it (SDs)': grouped.hci_dim_below_missing_energy.min(),
                             'HCI <S²>': grouped.hci_spin_square_at_energy.min(), '|S| / HCI': grouped.dim_over_hci_at_energy.apply(span)}),
               '1e7 shots. The grid is finite: the true ratio can lie anywhere up to the interval to the next state down', whole=['next grid state down, misses it (SDs)'], three_decimals=['HCI <S²>'])


def show_sds_needed(table: pd.DataFrame) -> None:
    shown = table.assign(**{'|A| / d_HCI': table['|A|'] / table.d_HCI, '|A| / k_A': table['|A|'] / table.k_A, 'k_A / k_all': table.k_A / table.k_all, 'k_all / d_HCI': table.k_all / table.d_HCI})
    shown = shown.rename(columns={'|A|': '|A| (SDs)', 'k_A': 'k_A (SDs)', 'k_all': 'k_all (SDs)', 'd_HCI': 'd_HCI (SDs)', 'largest grid state missing it': 'largest grid state missing it (SDs)'})
    counts = ['|A| (SDs)', 'k_A (SDs)', 'k_all (SDs)', 'd_HCI (SDs)', 'largest grid state missing it (SDs)']
    ratios = ['HCI grid gap at d_HCI', '|A| / k_A', 'k_A / k_all', 'k_all / d_HCI', '|A| / d_HCI']
    spins = ['E_full − E_FCI (mHa)', '<S²> at E_full', '<S²> at d_HCI']
    show_table(shown[[*counts, *spins, *ratios]], f'SDs needed to reach E_full(A) + {1e3 * lib.TOLERANCE_ABOVE_FULL_SECTOR_ENERGY_HA:g} mHa, replicate 1 (lowest root, any spin; k = shortest prefixes of |c_FCI| rankings, d_HCI = finite grid)',
               whole=counts, three_decimals=spins, two_decimals=ratios)


def sds_needed_figure(curves: pd.DataFrame, systems: dict, chemical_accuracy_ha: float) -> None:
    def style_trace(trace):
        taken = trace.name.rsplit(', ', 1)[1]
        if taken == 'all their SDs (E_full)':
            trace.update(mode='markers', marker_size=14)
        else:
            trace.update(mode='lines+markers' if taken == 'converged states' else 'lines', marker_size=7)
    fig = px.scatter(curves, x='SDs', y='error', color='sectors', symbol='SDs taken', facet_col='system', facet_col_wrap=3, category_orders={'system': list(systems)}, log_x=True, log_y=True,
                     symbol_map={'all their SDs (E_full)': 'diamond', 'converged states': 'circle'}, height=650, title='SDs needed at equal energy (HCI: AF seed for Fe2S2, HF seed for N2)',
                     labels={'error': 'E − E_FCI (Ha)', 'SDs': 'number of SDs'})
    fig.for_each_trace(style_trace)
    fig.for_each_annotation(lambda a: a.update(text=a.text.split('=')[-1]))
    fig.add_hline(y=chemical_accuracy_ha, line_dash='dot', line_color='grey', row='all', col='all', annotation_text='chemical accuracy', annotation_position='bottom left',
                  annotation_y=np.log10(chemical_accuracy_ha))      # on a log axis the label's y is in decades
    fig.update_yaxes(range=[-6, 0])     # 1 µHa to 1 Ha: the tails below (down to the solver's 1e-9) would squeeze the targets' region
    fig.update_layout(legend=LEGEND_BELOW)
    show_figure(fig, 'sds_needed_at_equal_energy')


def show_coverage_split(coverage: pd.DataFrame, runs: pd.DataFrame) -> None:
    """Each run's last round: 1 - W(A) as a telescoping split over the oracle domains (the oracle's own shortfall, then the three limits, then this run's choices)."""
    key = runs.set_index('run_id')
    final_rows = coverage[coverage['round'] == coverage.groupby('run_id')['round'].transform('max')]
    splits = final_rows.pivot(index='run_id', columns='oracle_domain', values='oracle_weight').join(final_rows.drop_duplicates('run_id').set_index('run_id')[['k', 'dim_A', 'missing_available_weight']])
    attribution = final_rows[final_rows.oracle_domain == 'built family with seed sectors'].set_index('run_id')[['oracle_sectors_never_candidate', 'oracle_sectors_rejected_candidate', 'admitted_outside_oracle']]
    splits = splits.join(attribution).assign(system=key.system, run=key.run, replicate=key.replicate)
    family, seeded, physical = 'built family', 'built family with seed sectors', 'all physical sectors'
    parts = {'1 − W(A)': splits.missing_available_weight, 'oracle missing (all sectors)': 1 - splits[physical], 'preprocessing': splits[physical] - splits[family], 'fixed start': splits[family] - splits[seeded],
             'never a candidate': splits.oracle_sectors_never_candidate, 'rejected': splits.oracle_sectors_rejected_candidate, 'admitted outside the oracle': splits.admitted_outside_oracle}
    splits = splits.assign(**parts).rename(columns={'k': 'k (sectors)', 'dim_A': '|A| (SDs)'})
    shown = splits[shown_replicate(splits)].reset_index(drop=True).set_index(['system', 'run', 'replicate'])[['k (sectors)', '|A| (SDs)', *parts]]
    weights = shown[list(parts)]
    shown[list(parts)] = weights.where(weights.isna() | (weights.abs() > 1e-14), 0.0)     # roundoff of a difference of sums is shown as 0; the CSV keeps it
    show_table(shown, 'FCI weight, 1 = the whole normalized FCI state, one replicate per arm. 1 − W(A) at the last round = oracle missing + preprocessing + fixed start + never a candidate + rejected − admitted outside the oracle (– : no admission in this arm)',
               whole=['k (sectors)', '|A| (SDs)'], scientific=list(parts))


def coverage_figure(systems: dict, coverage: pd.DataFrame, runs: pd.DataFrame) -> None:
    """Missing FCI weight against the number of sectors: the oracle over all sectors and over the built family, and the headline's admission snapshots."""
    curves = []
    for name, s in systems.items():
        for domain, labels in (('oracle, all physical sectors', np.flatnonzero(s.sector_sizes)), ('oracle, built family', lib.run_family(s, 'uniform', None).label.to_numpy())):
            ordered = np.sort(s.sector_weights[labels])[::-1]
            curves.append(pd.DataFrame(dict(system=name, kind=domain, k=np.arange(1, len(ordered) + 1), missing=1 - np.cumsum(ordered))))
    points = coverage[coverage.oracle_domain == 'built family'].merge(runs[['run_id', 'system', 'run', 'arm', 'rounds', 'replicate']], on='run_id')
    points = points[points.arm == 'fully adaptive']
    points = points[shown_replicate(points)].assign(kind=lambda t: 'admitted sectors per round, fully adaptive R=' + t.rounds.astype(int).astype(str), missing=lambda t: t.missing_available_weight)
    data = pd.concat(curves + [points[['system', 'kind', 'k', 'missing']]])
    data = data[data.missing > 1e-12]       # 1 - W at roundoff (the whole space): nothing left to plot on a log axis
    fig = px.scatter(data, x='k', y='missing', color='kind', facet_col='system', facet_col_wrap=3, log_x=True, log_y=True, height=520,
                     labels={'k': 'number of sectors k', 'missing': '1 − W (full FCI weight outside the sectors)'}, title='Full-weight coverage: the oracle by domain and the admitted sectors of each round (replicate 2, or 1 at N2 R = 5)')
    fig.for_each_trace(lambda t: t.update(mode='lines') if t.name.startswith('oracle') else t.update(mode='markers', marker=dict(size=15 if t.name.endswith('3') else 8, symbol='circle-open' if t.name.endswith('3') else 'diamond')))
    fig.for_each_annotation(lambda a: a.update(text=a.text.split('=')[-1]))
    fig.update_xaxes(matches=None, showticklabels=True)
    fig.update_layout(legend=LEGEND_BELOW)
    show_figure(fig, 'coverage_full_weight')


def composition_panels(systems: dict, composition: pd.DataFrame, comparisons: pd.DataFrame, hci_states: pd.DataFrame) -> pd.DataFrame:
    """The sets of the composition views: headline replicate 2 (the first with S_draw), the uniform arm, and the HCI grid state at the headline's energy."""
    panels = []
    for name, s in systems.items():
        headline = comparisons[(comparisons.system == name) & (comparisons.arm == 'fully adaptive') & (comparisons.rounds == 3) & (comparisons.shots == 10**7) & (comparisons.replicate == 2)].iloc[0]
        run = lib.run_id(s, 'fully adaptive', 3, replicate=2)
        hci_eps = float(hci_states[(hci_states.system == name) & (hci_states.dim == headline.hci_dim_at_energy)].eps.iloc[0])
        chosen = [(run, 'A', 'fully adaptive R=3: all of A'), (run, 'S_draw', 'fully adaptive R=3: S_draw'), (run, 'S_solve', 'fully adaptive R=3: S_solve'),
                  (lib.run_id(s, 'uniform', None), 'S_solve', 'uniform baseline: S_solve'),
                  (f'{name} | HCI {lib.HCI_SEED[name]} | eps={hci_eps!r}', 'HCI', f'HCI at the headline energy ({int(headline.hci_dim_at_energy):,} SDs)')]
        panels += [composition[(composition.run_id == run_key) & (composition.set == part)].assign(curve=label) for run_key, part, label in chosen]
    return pd.concat(panels)


def show_composition(panels: pd.DataFrame, cutoffs: dict[str, float]) -> None:
    shown = pd.concat(panels[(panels.system == name) & (panels.epsilon == eps)] for name, eps in cutoffs.items()).rename(columns={
        'dim': 'SDs', 'above_cutoff': 'above cutoff (SDs)', 'below_cutoff': 'below cutoff (SDs)', 'below_cutoff_numerically_zero': 'of them |c_FCI| ≤ 1e-12 (SDs)', 'below_per_above': 'below per above (SDs per SD)',
        'coverage_size_overhead': '|X| / D_min', 'important_recall': 'recall of I_ε'})
    show_table(shown[['system', 'curve', 'epsilon', 'SDs', 'above cutoff (SDs)', 'below cutoff (SDs)', 'of them |c_FCI| ≤ 1e-12 (SDs)', 'below per above (SDs per SD)', '|X| / D_min', 'recall of I_ε']].set_index(['system', 'curve']),
               'At the largest ε whose important SDs reach chemical accuracy; headline replicate 2, uniform replicate 1. |X| / D_min: size overhead for the coverage objective', whole=['SDs', 'above cutoff (SDs)', 'below cutoff (SDs)', 'of them |c_FCI| ≤ 1e-12 (SDs)'],
               two_decimals=['below per above (SDs per SD)', '|X| / D_min'], three_decimals=['recall of I_ε'], scientific=['epsilon'])


def composition_figure(panels: pd.DataFrame) -> None:
    fig = px.line(panels, x='epsilon', y='below_per_above', color='curve', facet_col='system', facet_col_wrap=3, log_x=True, log_y=True, markers=True, height=560,
                  labels={'epsilon': 'amplitude cutoff ε', 'below_per_above': 'SDs below the cutoff per SD above it'}, title='Does the sectors\' overhead appear in what is sampled and solved? (headline: replicate 2, the first with S_draw; uniform: replicate 1)')
    fig.update_xaxes(autorange='reversed')
    fig.for_each_annotation(lambda a: a.update(text=a.text.split('=')[-1]))
    fig.update_layout(legend=LEGEND_BELOW)
    show_figure(fig, 'composition_below_per_above')


def efficiency_figure(systems: dict, runs: pd.DataFrame, hci_states: pd.DataFrame) -> None:
    """FCI weight not collected against the determinants collected: the exact coverage benchmark, the HCI grid, and the real QSENSE solve spaces."""
    curves = []
    for name, s in systems.items():
        d_grid = np.unique(np.geomspace(1, len(s.fci_weights), 200).astype(int))
        curves.append(pd.DataFrame(dict(system=name, curve='D_min: globally largest weights first (exact)', dim=d_grid, missing=1 - s.descending_cumulative_weight[d_grid - 1])))
        hci = hci_states[hci_states.system == name]
        curves.append(pd.DataFrame(dict(system=name, curve='HCI grid', dim=hci.dim, missing=1 - hci.captured_weight)))
        for run in ('fully adaptive, R=3', 'fully adaptive, R=5', 'adaptive sampling only, R=3', 'uniform'):
            chosen = runs[(runs.system == name) & (runs.run == run)]
            curves.append(pd.DataFrame(dict(system=name, curve=f'{run}, S_solve', dim=chosen.state_dim, missing=1 - chosen.state_captured_weight)))
    data = pd.concat(curves)
    data = data[data.missing > 1e-9]

    def style_trace(trace):
        if trace.name.startswith('D_min'):
            trace.update(mode='lines', line=dict(color='black', dash='dot'))
        elif trace.name == 'HCI grid':
            trace.update(mode='lines+markers', marker=dict(size=7, color='#e377c2'), line_color='#e377c2')
        else:
            trace.update(mode='markers', marker=dict(size=11, symbol='diamond'))
    fig = px.scatter(data, x='dim', y='missing', color='curve', facet_col='system', facet_col_wrap=3, log_x=True, log_y=True, height=560,
                     labels={'dim': 'determinants collected', 'missing': '1 − W (FCI weight not collected)'}, title='FCI weight collected per determinant, every replicate (no energies inferred)')
    fig.for_each_trace(style_trace)
    fig.for_each_annotation(lambda a: a.update(text=a.text.split('=')[-1]))
    fig.update_layout(legend=LEGEND_BELOW)
    show_figure(fig, 'coverage_efficiency_real_spaces')


def show_conditional_rounds(conditional: pd.DataFrame, cutoffs: dict[str, float]) -> None:
    """Round r given the history, one replicate per arm: the fraction of the available FCI weight expected, its controls, and what it adds at the chem-acc cutoff."""
    status = conditional.drop_duplicates(['run_id', 'round']).groupby(['system', 'run', 'status']).size().unstack('status', fill_value=0)
    unavailable = status.get('preparation unavailable', pd.Series(0, index=status.index))
    reasons = sorted(set(conditional.reason[conditional.status != 'ok'].astype(str).str.replace(r'^round \d+: ', '', regex=True)))
    ok = conditional[(conditional.status == 'ok') & (conditional.level == 'spin completed') & (conditional['round'] > 1)]
    ok = ok[ok.epsilon == ok.system.map(cutoffs)]
    ok = ok.assign(setup=ok.preparation.where(ok.allocation == 'realized allocation', ok.allocation + ', actual preparations'))
    ok = ok[shown_replicate(ok)]
    index = ['system', 'run', 'replicate', 'round']
    fractions = ok.pivot_table(index=index, columns='setup', values='expected_fraction_of_available', aggfunc='first')
    actual = ok[ok.setup == 'actual'].set_index(index)
    shown = pd.DataFrame({'FCI weight available': actual.available_weight, 'of it out of reach': actual.available_weight_out_of_reach, 'expected fraction collected': fractions['actual'],
                          'same, even shot split': fractions['uniform allocation, actual preparations'], 'same, uniform over reachable SDs': fractions['uniform over non-tiny support'],
                          'new above-cutoff SDs: expected': actual.expected_new_above_cutoff, 'new below-cutoff SDs: expected': actual.expected_new_below_cutoff, 'new below-cutoff SDs: realized': actual.realized_new_below_cutoff,
                          'new below-cutoff SDs: even split': ok[ok.setup == 'uniform allocation, actual preparations'].set_index(index).expected_new_below_cutoff,
                          'new below-cutoff SDs: uniform': ok[ok.setup == 'uniform over non-tiny support'].set_index(index).expected_new_below_cutoff})
    note = f"{int(unavailable.sum())} rounds of the table have no recovered preparation ({'; '.join(reasons)}); they are left out, never replaced." if reasons else ''
    show_table(shown, f'Round r given the history, spin completed, one replicate per arm; SD counts at each system\'s chem-acc cutoff; fractions of the available FCI weight. {note}',
               scientific=['FCI weight available', 'of it out of reach'], three_decimals=['expected fraction collected', 'same, even shot split', 'same, uniform over reachable SDs'],
               whole=['new above-cutoff SDs: expected', 'new below-cutoff SDs: expected', 'new below-cutoff SDs: realized', 'new below-cutoff SDs: even split', 'new below-cutoff SDs: uniform'])


def show_missing_split(missing_split: pd.DataFrame) -> None:
    errors = {'E(S)': 'error_S', 'E(S + X)': 'error_S_plus_out_of_reach', 'E(S + X + U)': 'error_plus_never_funded', 'E(A)': 'error_A'}
    shown = missing_split[missing_split.replicate == 2].assign(**{f'{label} − E_FCI (mHa)': 1e3 * missing_split[column] for label, column in errors.items()}).set_index(['system', 'run'])
    counts = {'dim_S': '|S| (SDs)', 'out_of_reach': 'X: out of reach (SDs)', 'never_funded': 'U: never funded (SDs)', 'rest': 'N: not drawn (SDs)'}
    weights = {'weight_outside_A': 'FCI weight outside A', 'weight_out_of_reach': 'FCI weight of X', 'weight_rest': 'FCI weight of R'}
    energies = [f'{label} − E_FCI (mHa)' for label in errors]
    shown = shown.rename(columns=counts | weights)[[*counts.values(), *weights.values(), *energies]]
    show_table(shown, 'The missing parts of A added back in this order, replicate 2 (lowest root, any spin): the energy steps depend on the order',
               whole=list(counts.values()), scientific=list(weights.values()), three_decimals=energies)


def show_capped_angles(capped: pd.DataFrame) -> None:
    summary = capped.assign(has_unreachable=lambda t: t.unreachable_configurations > 0).groupby(['system', 'replicate']).agg(
        **{'rebuilt candidates (states)': ('uid', 'size'), 'angles': ('pairs', 'sum'), 'at the cap': ('capped_angles', 'sum'), 'states with an unreachable configuration': ('has_unreachable', 'sum'),
           'unreachable configurations': ('unreachable_configurations', 'sum'), 'after capped angles × 0.99': ('unreachable_with_capped_scaled', 'sum'), 'after the others × 0.99': ('unreachable_with_others_scaled', 'sum')})
    display(summary.style.set_caption('Rebuilt candidates of rounds 2 and 3, admitted or not, fully adaptive R = 3: configurations with total probability below 1e-20. Counts of states, angles and configurations'))


def show_removal(removal: pd.DataFrame, allowed_increase_mha: float = 0.1) -> None:
    """One row per run: the largest cutoff whose removal raises the re-optimized energy by at most ``allowed_increase_mha``."""
    within = removal[1e3 * removal.reoptimized_increase <= allowed_increase_mha].sort_values('epsilon').groupby(['system', 'run']).tail(1)
    shown = within.assign(**{'E − E_FCI (mHa)': 1e3 * within.energy_error, 'bound δE_trial (mHa)': 1e3 * within.trial_penalty, 're-optimized increase (mHa)': 1e3 * within.reoptimized_increase,
                             'share removed': within.removed / within.dim}).rename(columns={'dim': '|S| (SDs)', 'retained': 'retained (SDs)', 'removed_weight': 'weight of the state removed', 'epsilon': 'ε'})
    show_table(shown.set_index(['system', 'run'])[['ε', '|S| (SDs)', 'retained (SDs)', 'share removed', 'weight of the state removed', 'E − E_FCI (mHa)', 'bound δE_trial (mHa)', 're-optimized increase (mHa)']].sort_index(),
               f'Below-cutoff part of S_solve, replicate 1: the largest ε whose FCI-ranked removal costs at most {allowed_increase_mha:g} mHa after re-optimization (any spin). All cutoffs: energetic_removal.csv',
               whole=['|S| (SDs)', 'retained (SDs)'], scientific=['ε', 'weight of the state removed'], three_decimals=['E − E_FCI (mHa)', 'bound δE_trial (mHa)', 're-optimized increase (mHa)'], two_decimals=['share removed'])
