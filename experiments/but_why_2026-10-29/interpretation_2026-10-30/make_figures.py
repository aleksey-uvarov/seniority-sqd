"""The six figures of the 2026-10-30 report, from the CSVs of this folder and the study's tables only: no solve, no sampling. PNG and HTML in figures/.
Run from anywhere with .venv/bin/python (plotly and kaleido are only in .venv). Energies are mHa above FCI in FCIDUMP orbitals, before the final rotation."""
from pathlib import Path
import numpy as np, pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

HERE = Path(__file__).resolve().parent
OUT = HERE.parent
REPO = OUT.parents[1]
FIGURES = HERE / 'figures'
BLUE, NAVY, PURPLE, RED, BLACK = '#1F51FF', '#0A2472', '#7B2CBF', '#E3170A', '#000000'      # sqdlab plots.HEADLINE_STYLES and UCJ
HCI_HF, HCI_AF = '#CC79A7', '#7F7F7F'                                                       # owner: HCI pink (HF seed) and grey (AF seed)
COVERAGE, UNDERSAMPLED, ZERO, NOT_SPLIT = '#0072B2', '#E69F00', '#D55E00', '#F2CF8C'        # Okabe-Ito, as sqdlab's style
GRID = '#E6E6E6'
NAMES = {'N2 10o 1.50': 'N2 (10e,10o), 1.50 Å', 'N2 10o 2.50': 'N2 (10e,10o), 2.50 Å', 'Fe2S2 10o': 'Fe2S2 (10e,10o)'}
CHEMICAL_ACCURACY = 1.6
RUN_REPLICATE = 2       # replicate 2 is the one with the round export in every system; order_check.csv and the screen use it


def table(name):
    return pd.read_csv(HERE / name)


def save(fig, name, height, width=1500):
    fig.update_layout(template='simple_white', font=dict(size=17, family='Arial'), height=height, width=width, paper_bgcolor='white', plot_bgcolor='white')
    fig.update_xaxes(showgrid=True, gridcolor=GRID, ticks='outside')
    fig.update_yaxes(showgrid=True, gridcolor=GRID, ticks='outside')
    FIGURES.mkdir(exist_ok=True)
    fig.write_html(FIGURES / f'{name}.html', include_plotlyjs='cdn')
    fig.write_image(FIGURES / f'{name}.png', width=width, height=height, scale=2)
    print(name)


def energy_error_by_cause():
    """Add-back in both orders: filling the sectors last (E(S) - E(A), then E(A)) and first (E(S union everything outside A))."""
    order = table('order_check.csv')
    split = pd.read_csv(OUT / 'tables_2026-10-30/missing_determinant_split.csv')
    uncapped = table('uncapped_split.csv')
    rows = []
    for r in order.itertuples():
        run = split[(split.system == r.system) & (split.run == f'fully adaptive, R={r.R}') & (split.replicate == RUN_REPLICATE)].iloc[0]
        zero = 1e3 * (run.error_S - run.error_S_plus_out_of_reach)
        case = f'{NAMES[r.system]}, R = {r.R}' + (', seniority ≤ 6' if r.system.startswith('N2') else '')
        rows.append(dict(case=case, order='sectors last', coverage=r.E_A, undersampled=r.E_S - r.E_A - zero, zero=zero, not_split=0.0, total=r.E_S))
        rows.append(dict(case=case, order='sectors first', coverage=r.E_S - r.E_S_plus_outside_A, undersampled=0.0, zero=0.0, not_split=r.E_S_plus_outside_A, total=r.E_S))
    for r in uncapped[(uncapped.R == 3) & (uncapped.rep == RUN_REPLICATE)].itertuples():
        zero = 1e3 * (r.error_S - r.error_S_plus_out_of_reach)
        rows.append(dict(case=f'{NAMES[r.system]}, R = 3, no cap', order='sectors last', coverage=1e3 * r.error_A, undersampled=1e3 * (r.error_S - r.error_A) - zero, zero=zero, not_split=0.0, total=1e3 * r.error_S))
    data = pd.DataFrame(rows)
    y = [data.case.tolist(), data.order.tolist()]
    fig = go.Figure()
    for column, label, color in (('coverage', 'Coverage: not in the admitted sectors', COVERAGE),
                                 ('undersampled', 'Probabilistic: reachable, rarely drawn', UNDERSAMPLED),
                                 ('zero', 'Probabilistic: zero probability', ZERO),
                                 ('not_split', 'Probabilistic: not split in this order', NOT_SPLIT)):
        fig.add_bar(y=y, x=data[column], orientation='h', name=label, marker=dict(color=color, line=dict(color='white', width=2)),
                    hovertemplate=label + ': %{x:.3f} mHa<extra></extra>')
    fig.add_scatter(y=y, x=data.total, mode='text', text=[f'{v:.3f}' for v in data.total], textposition='middle right', showlegend=False, hoverinfo='skip')
    fig.update_layout(barmode='stack', bargap=0.25, legend=dict(orientation='h', x=0, y=-0.1, xanchor='left', yanchor='top', traceorder='normal'),
                      title=dict(text='Error of S by cause, in both add-back orders (1e7 shots, replicate 2). Composition adds 0: extra SDs cannot raise a variational energy', x=0.01, font=dict(size=18)),
                      margin=dict(l=10, r=30, t=70, b=120))
    fig.update_xaxes(title_text='Error of S above FCI (mHa)', range=[0, 0.64])
    fig.update_yaxes(autorange='reversed', showgrid=False)
    save(fig, 'energy_error_by_cause', 760)


def error_against_determinants():
    """Solve-space size against error: HCI, S with and without the seniority cap, S pruned by its own coefficients, S with the HCI state added."""
    left = table('uncapped_left.csv').query('R == 3')
    gap = table('uncapped_hci_gap.csv').query('R == 3')
    prune = table('chem_prune.csv').query("rounds == 3 and arm == 'fully adaptive' and rank == 'own'")
    fe = table('fe2s2_prune_path.csv')
    middle = table('prune_path_midpoints.csv')
    scan = table('hci_chem_scan.csv').rename(columns={'err_mHa': 'err'})
    fine = table('hci_chem_fine.csv').rename(columns={'err_mHa': 'err'})
    states = pd.read_csv(OUT / 'tables_2026-10-30/hci_states.csv').assign(err=lambda d: 1e3 * d.energy_error)
    seen = set()
    RANK = ['HCI, HF seed, converged', 'HCI, AF seed, converged', 'HCI, AF seed, growth iterates (lowest so far)', 'QSENSE S, seniority ≤ 6', 'QSENSE S, no seniority cap',
            'S pruned by own coefficients, per SD', 'S pruned by own coefficients, whole configurations', 'S plus an HCI state at or below its energy', 'Screen: fixed 0.9 × π/4, frozen allocation']

    def add(fig, col, x, y, name, color, symbol, line=None, size=10):
        fig.add_scatter(x=x, y=y, mode='lines+markers' if line else 'markers', name=name, legendgroup=name, legendrank=RANK.index(name), showlegend=name not in seen, row=1, col=col,
                        line=dict(color=color, **(line or {})) if line else None, marker=dict(color=color, symbol=symbol, size=size, line=dict(color='white', width=1)),
                        hovertemplate=name + '<br>%{x:,} SDs<br>%{y:.3f} mHa<extra></extra>')
        seen.add(name)

    fig = make_subplots(rows=1, cols=3, shared_yaxes=True, horizontal_spacing=0.025, subplot_titles=list(NAMES.values()))
    for col, system in enumerate(NAMES, 1):
        hci = pd.concat([scan[scan.system == system][['seed', 'dim', 'err']], fine[fine.system == system][['seed', 'dim', 'err']], states[states.system == system][['seed', 'dim', 'err']]])
        if system.startswith('N2'):
            hci = pd.concat([hci, table(f'hci_uncapped_scan_{system[-4:]}.csv').assign(seed='hf')[['seed', 'dim', 'err']]])
        for seed, label, color in (('hf', 'HCI, HF seed, converged', HCI_HF), ('af', 'HCI, AF seed, converged', HCI_AF)):
            curve = hci[hci.seed == seed].drop_duplicates('dim').sort_values('dim')
            if len(curve):
                jump = curve.dim.to_numpy()[1:] / curve.dim.to_numpy()[:-1] > 1.5       # no converged state exists inside a threshold jump, so no line crosses it
                at = np.flatnonzero(jump) + 1
                add(fig, col, np.insert(curve.dim.to_numpy(dtype=float), at, np.nan), np.insert(curve.err.to_numpy(dtype=float), at, np.nan), label, color, 'circle', line=dict(width=2), size=6)
        if system == 'Fe2S2 10o':
            gap_dir = REPO / 'experiments/fe2s2_hci_threshold_gap_2026-10-22'
            path = pd.concat([pd.read_csv(gap_dir / 'fe2s2_hci_trajectories.csv'), pd.read_csv(gap_dir / 'fe2s2_hci_log_spaced_trajectories.csv')]).query("seed == 'af'").sort_values('dim')
            path = path[path.err_mHa == path.err_mHa.cummin()]
            add(fig, col, path.dim, path.err_mHa, 'HCI, AF seed, growth iterates (lowest so far)', HCI_AF, 'circle', line=dict(width=1.5, dash='dot'), size=1)
        own = prune[prune.system == system]
        for rep in (1, 2, 3):
            mine = own[(own.replicate == rep) & (own.cap != 'capped')]
            dim_S, E_S = int(mine.dim_S.iloc[0]), float(mine.E_S_mHa.iloc[0])
            for level, tag, label, color, symbol in (('SD', 'sd', 'S pruned by own coefficients, per SD', RED, 'triangle-up'),
                                                     ('configuration', 'cfg', 'S pruned by own coefficients, whole configurations', PURPLE, 'square')):
                at_chemical = mine[mine.level == level].iloc[0]
                if system == 'Fe2S2 10o':
                    tolerances = fe[(fe.rep == rep) & (fe.kind == f'pruned per {level}')].sort_values('tol')
                    dims, errs = tolerances.dim.tolist(), tolerances.err.tolist()
                else:
                    row = left[(left.system == system) & (left.rep == rep)].iloc[0]
                    dims = [row[f'{tag}_{tol}'] for tol in (0.01, 0.03, 0.1)]
                    errs = [row[f'{tag}_{tol}_err'] for tol in (0.01, 0.03, 0.1)]
                between = middle[(middle.system == system) & (middle.rep == rep) & (middle.level == level)].sort_values('target')
                add(fig, col, [dim_S] + dims + between.dim.tolist() + [at_chemical.retained], [E_S] + errs + between.err.tolist() + [at_chemical.error_mHa], label, color, symbol, line=dict(width=1.5), size=7)
        capped = own[own.cap == 'capped'].drop_duplicates('replicate')
        if len(capped):
            add(fig, col, capped.dim_S, capped.E_S_mHa, 'QSENSE S, seniority ≤ 6', NAVY, 'diamond', size=13)
        uncapped = own[own.cap != 'capped'].drop_duplicates('replicate')
        add(fig, col, uncapped.dim_S, uncapped.E_S_mHa, 'QSENSE S, no seniority cap', BLUE, 'circle', size=13)
        union = gap[gap.system == system][['dim_union', 'E_union']].set_axis(['dim', 'err'], axis=1) if system.startswith('N2') else fe[fe.kind == 'S plus the HCI state'][['dim', 'err']]
        add(fig, col, union.dim, union.err, 'S plus an HCI state at or below its energy', BLACK, 'x-thin-open', size=12)
        if system == 'Fe2S2 10o':
            screen = table('random_cap_seeds.csv').query("system == 'Fe2S2 10o' and variant == 'fixed 0.9 x pi/4' and shots == 10000000")
            add(fig, col, screen.dim, screen.err, 'Screen: fixed 0.9 × π/4, frozen allocation', '#009E73', 'star', size=13)
    fig.add_hline(y=CHEMICAL_ACCURACY, line=dict(color='black', width=1))
    fig.add_annotation(x=np.log10(30000), y=np.log10(CHEMICAL_ACCURACY), xref='x', yref='y', text='chemical accuracy, 1.6 mHa', showarrow=False, xanchor='right', yanchor='bottom', font=dict(size=15))
    fig.update_xaxes(type='log', range=[np.log10(300), np.log10(32000)], title_text='SDs in the solve space', dtick=1, minor=dict(ticks='outside', showgrid=False))
    fig.update_yaxes(type='log', range=[np.log10(0.012), np.log10(5)], dtick=1, minor=dict(ticks='outside', showgrid=False))
    fig.update_yaxes(title_text='Error above FCI (mHa)', row=1, col=1)
    fig.update_layout(title=dict(text='Error against size: R = 3, 1e7 shots, 3 replicates. QSENSE targets S = 0; HCI takes the lowest root of any spin (Fe2S2 ⟨S²⟩ ≈ 2.6 at 1.6 mHa)', x=0.01, font=dict(size=19)),
                      legend=dict(orientation='h', x=0, y=-0.17, xanchor='left', yanchor='top', tracegroupgap=0, font=dict(size=15)), margin=dict(l=70, r=20, t=90, b=190))
    save(fig, 'error_against_determinants_hci_and_pruning', 800)


def ladder_values():
    """Each rung per seed, log-log interpolated at S's error, mean of the two seeds. Not a causal decomposition: the rungs depend on their order."""
    def at(frame, x, y, target):
        frame = frame.sort_values(y)
        return float(np.exp(np.interp(np.log(target), np.log(frame[y].to_numpy()), np.log(frame[x].to_numpy()))))

    def mean_over_seeds(frame, x, y, target):
        return float(np.mean([at(group, x, y, target) for _, group in frame.groupby('seed')]))

    left = table('uncapped_left.csv').query(f'R == 3 and rep == {RUN_REPLICATE}').set_index('system')
    law, glob, ideal = table('uncapped_law.csv'), table('global_law.csv'), table('ideal_law.csv')
    rows = {}
    for system in ('N2 10o 1.50', 'N2 10o 2.50'):
        e = float(left.E_S[system])
        rung = lambda name: mean_over_seeds(law[(law.system == system) & (law.rung == name)], 'dim', 'err', e)
        rows[system] = (e, [float(left.hci[system]), rung('all SDs, draws only'), rung('all SDs, spin completed'), rung('shots prop W_s'), rung('run shares'), float(left.S[system])])
    order = table('order_check.csv').query("system == 'Fe2S2 10o' and R == 3").iloc[0]
    fe, e = glob[glob.system == 'Fe2S2 10o'], float(order.E_S)
    gap_dir = REPO / 'experiments/fe2s2_hci_threshold_gap_2026-10-22'
    path = pd.concat([pd.read_csv(gap_dir / 'fe2s2_hci_trajectories.csv'), pd.read_csv(gap_dir / 'fe2s2_hci_log_spaced_trajectories.csv')]).query("seed == 'af'")
    rows['Fe2S2 10o'] = (e, [float(path[path.err_mHa <= e].dim.min()), mean_over_seeds(fe[fe.domain == 'all SDs'], 'draws', 'err_draws', e), mean_over_seeds(fe[fe.domain == 'all SDs'], 'dim', 'err', e),
                             mean_over_seeds(fe[fe.domain != 'all SDs'], 'dim', 'err', e), mean_over_seeds(ideal[(ideal.system == 'Fe2S2 10o') & (ideal.R == 3)], 'dim', 'err_mHa', e), float(order.dim_S)])
    return rows


def determinants_ladder():
    rungs = ['HCI, any spin', 'Exact FCI draws, no spin completion', '+ spin completion', '+ restricted to A, shots ∝ sector weight', "+ the run's per-sector shots", "+ the run's preparations: S"]
    rows = ladder_values()
    print(pd.DataFrame({k: v[1] for k, v in rows.items()}, index=rungs).round(0).to_string())
    fig = make_subplots(rows=1, cols=3, shared_yaxes=True, horizontal_spacing=0.03, subplot_titles=[f'{NAMES[k]}, S at {v[0]:.3f} mHa' for k, v in rows.items()])
    for col, (system, (e, values)) in enumerate(rows.items(), 1):
        fig.add_scatter(x=values[1:], y=rungs[1:], mode='lines+markers+text', text=[f'{round(v, -2):,.0f}' for v in values[1:-1]] + [f'{values[-1]:,.0f}'], textposition='top right', row=1, col=col, showlegend=False,
                        line=dict(color=BLUE, width=2), marker=dict(color=BLUE, size=12), textfont=dict(size=15), hovertemplate='%{y}<br>%{x:,.0f} SDs<extra></extra>')
        fig.add_scatter(x=values[:1], y=rungs[:1], mode='markers+text', text=[f'{values[0]:,.0f}'], textposition='top right', row=1, col=col, showlegend=False,
                        marker=dict(color=HCI_AF if system == 'Fe2S2 10o' else HCI_HF, size=14, symbol='diamond'), textfont=dict(size=15), hovertemplate='%{y}<br>%{x:,.0f} SDs<extra></extra>')
    fig.update_xaxes(type='log', range=[np.log10(1400), np.log10(24000)], title_text="SDs to reach S's error", tickvals=[2000, 3000, 5000, 10000, 20000], ticktext=['2k', '3k', '5k', '10k', '20k'])
    fig.update_yaxes(categoryorder='array', categoryarray=rungs, autorange='reversed', showgrid=True, tickfont=dict(size=15))
    fig.update_layout(title=dict(text="Size at S's error, one change per row: 2 seeds, interpolated, order-dependent, so not causal shares. Fe2S2's HCI is an AF growth iterate", x=0.01, font=dict(size=18)),
                      margin=dict(l=20, r=30, t=100, b=70))
    fig.update_annotations(font=dict(size=17))
    save(fig, 'determinants_at_equal_error_ladder', 560)


def shot_probability_on_unimportant():
    mass = table('pinpoint_mass.csv').query("mask == '|c|>1e-3' and scope == 'all rounds'")
    label = lambda r: f'{NAMES[r.system]}, R = {r.R}' + (', no cap' if r.system.startswith('N2') else '')
    mass = mass.assign(case=[label(r) for r in mass.itertuples()])
    cases = list(dict.fromkeys(mass.sort_values(['system', 'R'], key=lambda c: c if c.name == 'R' else c.map({'N2 10o 1.50': 0, 'N2 10o 2.50': 1, 'Fe2S2 10o': 2})).case))
    fig = go.Figure()
    for column, name, color, symbol in (('uniform', 'Uniform in the same sectors, same shots', RED, 'triangle-up'), ('actual', "The run's preparations", BLUE, 'circle'), ('exact', 'Exact FCI law in the same sectors, same shots', PURPLE, 'square')):
        fig.add_scatter(x=1 - mass[column], y=mass.case, mode='markers', name=name, marker=dict(color=color, symbol=symbol, size=13, line=dict(color='white', width=1)),
                        hovertemplate=name + '<br>%{x:.3f}<extra></extra>')
    fig.update_xaxes(range=[0, 1], title_text='Fraction of the shot probability on SDs with |c_FCI| ≤ 1e-3, shot-weighted over all rounds')
    fig.update_yaxes(categoryorder='array', categoryarray=cases[::-1], showgrid=True)
    fig.update_layout(title=dict(text='Shot probability on unimportant SDs: 1e7 shots, N2 3 replicates, Fe2S2 replicates 2-3, each a marker', x=0.01),
                      legend=dict(orientation='h', x=0, y=-0.2, xanchor='left', yanchor='top'), margin=dict(l=20, r=30, t=70, b=130))
    save(fig, 'shot_probability_on_unimportant_determinants', 560)


def raw_angles():
    hist = table('raw_angle_histogram.csv')
    fig = go.Figure()
    for system, color, dash in (('Fe2S2 10o', RED, None), ('N2 10o 1.50', BLUE, None), ('N2 10o 2.50', NAVY, 'dash')):
        d = hist[hist.system == system]
        share = d.angles.cumsum() / d.angles.sum()
        fig.add_scatter(x=np.r_[0, d.bin_high_deg], y=np.r_[0, share], mode='lines', name=f'{NAMES[system]} ({d.angles.sum():,} angles)', line=dict(color=color, width=2.5, dash=dash),
                        hovertemplate='%{x}°: %{y:.3f}<extra></extra>')
    for x, text in ((27, '0.6 × π/4'), (45, 'π/4'), (63, '1.4 × π/4')):
        fig.add_vline(x=x, line=dict(color='black', width=1))
        fig.add_annotation(x=x, y=0.03, text=text, showarrow=False, xanchor='left', xshift=4, font=dict(size=15))
    fig.update_xaxes(range=[0, 90], dtick=15, title_text='|θ| of the rebuilt angle before any cap (degrees)')
    fig.update_yaxes(range=[0, 1.02], title_text='Fraction of angles at or below |θ|')
    fig.update_layout(title=dict(text='Raw rebuilt angles, cap lifted: R = 3, 1e7 shots, replicate 2, all rebuilt candidates', x=0.01),
                      legend=dict(orientation='h', x=0, y=-0.17, xanchor='left', yanchor='top', font=dict(size=15)), margin=dict(l=80, r=30, t=70, b=120))
    save(fig, 'raw_angle_cumulative_distribution', 640, width=1100)


def angle_cap_screen():
    keep = {'pi/4 (as run)': 'π/4, as run', 'random 0.6-1.4 x pi/4': 'Random 0.6-1.4 × π/4', 'random 0.6-1.0 x pi/4': 'Random 0.6-1.0 × π/4', 'random 0.9-1.0 x pi/4': 'Random 0.9-1.0 × π/4', 'fixed 0.9 x pi/4': 'Fixed 0.9 × π/4', 'no cap': 'No cap'}
    draws = pd.concat([table('random_cap_seeds.csv'), table('random_cap_screen.csv')])
    draws = draws[draws.variant.isin(keep)].assign(rule=lambda d: d.variant.map(keep))
    rows = list(keep.values())
    short = [0.2, 0.3, 0.4, 0.5]
    panels = (('Fe2S2 10o', 10**7, 'Fe2S2, 1e7 shots', [0.19, 0.56], short), ('Fe2S2 10o', 10**5, 'Fe2S2, 1e5 shots (allocation scaled)', [0.19, 0.56], short),
              ('N2 10o 1.50', 10**7, 'N2 1.50 Å, no seniority cap, 1e7 shots', [0.09, 3.2], [0.1, 0.2, 0.5, 1, 2]), ('N2 10o 2.50', 10**7, 'N2 2.50 Å, no seniority cap, 1e7 shots', [0.19, 0.56], short))
    fig = make_subplots(rows=1, cols=4, shared_yaxes=True, horizontal_spacing=0.02, subplot_titles=[p[2] for p in panels])
    print(draws.groupby(['system', 'shots', 'rule']).size().unstack('rule')[rows].to_string())
    for col, (system, shots, _, span, ticks) in enumerate(panels, 1):
        for rule in rows:
            d = draws[(draws.system == system) & (draws.shots == shots) & (draws.rule == rule)].sort_values('err')
            color = RED if rule == 'π/4, as run' else HCI_AF if rule == 'No cap' else BLUE
            fig.add_scatter(x=d.err, y=[rows.index(rule)] * len(d), mode='markers', row=1, col=col, showlegend=False, marker=dict(color=color, size=11, opacity=0.55, line=dict(color='white', width=1)),
                            hovertemplate=rule + '<br>%{x:.3f} mHa<extra></extra>')
        fig.update_xaxes(type='log', range=np.log10(span).tolist(), row=1, col=col, title_text='Error before rotation (mHa)', tickvals=ticks, ticktext=[f'{t:g}' for t in ticks], tickfont=dict(size=15), title_font=dict(size=15))
        if system == 'Fe2S2 10o':
            fig.add_vline(x=0.212, line=dict(color='black', width=1), row=1, col=col)
            fig.add_annotation(x=np.log10(0.212), y=5.5, xref=f'x{col}', yref='y', text='floor on all of A, 0.212 mHa', showarrow=False, xanchor='left', xshift=4, font=dict(size=13))
    fig.update_yaxes(tickmode='array', tickvals=list(range(len(rows))), ticktext=rows, range=[5.75, -0.5], showgrid=True, tickfont=dict(size=15))
    fig.update_layout(title=dict(text="Screen, not a run: the run's sectors, shots and ψ0, only the cap changes. Replicate 2, R = 3; 12 draws per rule, 2 for no cap", x=0.01), margin=dict(l=20, r=20, t=90, b=70))
    fig.update_annotations(font=dict(size=15))
    save(fig, 'angle_cap_screen_error_by_rule', 560)


if __name__ == '__main__':
    energy_error_by_cause()
    error_against_determinants()
    determinants_ladder()
    shot_probability_on_unimportant()
    raw_angles()
    angle_cap_screen()
