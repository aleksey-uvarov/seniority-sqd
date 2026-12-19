"""Report file names carry the system (``<molecule>_<orbitals>o<electrons>e``) and the legend conventions of 2026-10-25: the study's own angle
source unnamed, the sector selection before the shot allocation scorer, exact PT as ``PT`` in the headline, uniform sampling with its sectors,
and a headline over several declared seniority sets; since 2026-10-26 reference lines named on the line, a legend that
names only what tells its curves apart, and the box optionally in the caption."""
from dataclasses import replace
import itertools
import numpy as np
import pandas as pd
import pytest
from matplotlib import pyplot as plt
from test_suite.study_data import load_study_or_skip
from test_suite.test_sqdlab_figures import data
from sqdlab import benchmark, figures_shared, plots, report
from sqdlab.analysis import prepare, shots_label


@pytest.mark.parametrize('path, prefix', [('studies/old_adhoc_and_neg/n2_important_reruns.toml', 'n2_10o10e'), ('studies/old_adhoc_and_neg/fe2s2_important_reruns.toml', 'fe2s2_10o10e'),
                                          ('studies/old_adhoc_and_neg/n2_14o_window0-13_end_to_end.toml', 'n2_14o10e'), ('studies/old_adhoc_and_neg/fe2s2_22e16o_growth.toml', 'fe2s2_16o22e')])
def test_file_prefix_reads_orbitals_and_electrons_from_the_fcidumps(path, prefix):
    assert plots.file_prefix(load_study_or_skip(path)) == prefix


def test_prefixed_names_the_file_not_the_folder():
    assert plots.prefixed('benchmark/error_vs_shots_headline', 'n2_10o10e') == 'benchmark/n2_10o10e_error_vs_shots_headline'
    assert plots.prefixed('all_tables', 'n2_10o10e') == 'n2_10o10e_all_tables' and plots.prefixed('x/y', '') == 'x/y'


def test_report_prefixes_csv_files_and_text_reports_once(tmp_path):
    (tmp_path / 'csv').mkdir()
    for name in ('cells.csv', 'n2_10o10e_hci.csv'):
        (tmp_path / 'csv' / name).write_text('a\n1\n')
    (tmp_path / 'diagnostics.md').write_text('x')
    report.prefix_files(tmp_path, 'n2_10o10e')
    assert sorted(p.name for p in (tmp_path / 'csv').iterdir()) == ['n2_10o10e_cells.csv', 'n2_10o10e_hci.csv']
    assert (tmp_path / 'n2_10o10e_diagnostics.md').exists() and not (tmp_path / 'diagnostics.md').exists()


def test_legends_leave_the_study_angle_source_unnamed(monkeypatch):
    monkeypatch.setattr(plots, 'UNNAMED_ANGLES', 'en-csf')
    assert plots.curve_label('MLE deflated PT', pd.DataFrame({'angles': ['en-csf'], 'rounds': [3.], 'n': [5]})) == 'MLE deflated PT, 3 rounds, 5 replicates'
    assert plots.curve_label('MLE deflated PT', pd.DataFrame({'angles': ['mp2'], 'rounds': [3.], 'n': [5]})) == 'MLE deflated PT, MP2 angles, 3 rounds, 5 replicates'
    rows = pd.DataFrame({'system': ['s', 's'], 'angles': ['en-csf', 'mp2']})
    assert any('EN-CSF angles unless a legend entry names another source' in line for line in figures_shared.fixed_conditions_lines(None, rows))


def test_figures_name_the_scorer_pt_and_define_it_once_in_the_box():
    """Owner, 2026-12-06: legends and titles say "PT", never "Exact PT"; the box defines it (``plots.SHORT_SCORER_NOTE``, added by ``emit``)."""
    assert not any('Exact' in label for label, _, _ in plots.SCORERS.values()) and plots.SHORT_SCORER_NOTE.startswith('PT:')


def test_scorer_and_uniform_labels():
    assert plots.allocation_label('en_noamp', short=True) == 'shot allocation scorer: PT'
    assert plots.allocation_label('en_noamp') == 'shot allocation scorer: PT, no amplitude access'
    # named for the allocation across states, not the draws within one (owner, 2026-11-10)
    assert plots.uniform_label(['0-2-4-6']) == r'Uniform shot allocation over the states of $\Omega \in \{0, 2, 4, 6\}$ (non-adaptive)'
    assert plots.allocation_label('uniform_sectors') == 'shot allocation scorer: Uniform over the active states'
    assert figures_shared.short_scorer_notes(pd.DataFrame({'scorer': ['en_noamp']}))[0].endswith('without amplitude access')
    assert figures_shared.short_scorer_notes(pd.DataFrame({'scorer': ['en_bandit_loo']})) == ()


def headline_data():
    """Exact PT on two seniority sets from two experiments (as the Fe2S2 headline), and uniform sampling on the full set."""
    frame, refs = data()
    frame = frame.assign(rounds=np.where(frame.method == 'uniform', np.nan, 9.), angles='en-csf', amp_access=np.where(frame.method == 'uniform', None, False))
    restricted = frame[frame.method == 'en'].assign(condition='restricted', senset='6-8-10')
    return pd.concat([frame, restricted], ignore_index=True), refs


def test_headline_spans_the_seniority_sets_it_declares():
    frame, _ = headline_data()
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')
    data_ = prepare(frame, study)
    settings = {'condition': ['synthetic', 'restricted'], 'method': ['en'], 'rounds': [9]}
    with pytest.raises(ValueError, match='multiple configurations'):
        benchmark.headline_rows(study, settings, data_)          # two sets, undeclared: refused
    q, _ = benchmark.headline_rows(study, {**settings, 'senset': ['0-2-4-6-8-10', '6-8-10']}, data_)
    assert set(zip(q.condition, q.senset)) == {('synthetic', '0-2-4-6-8-10'), ('restricted', '6-8-10')}
    assert set(benchmark.uniform_rows(data_, q).senset) == {'0-2-4-6-8-10'}
    only_restricted, _ = benchmark.headline_rows(study, {**settings, 'senset': '6-8-10'}, data_)
    assert benchmark.uniform_rows(data_, only_restricted).empty      # no uniform runs at the headline's set, and none declared
    assert set(benchmark.uniform_rows(data_, only_restricted, '0-2-4-6-8-10').senset) == {'0-2-4-6-8-10'}      # [benchmark] uniform_senset


def test_headline_legend_names_the_set_then_the_allocation_scorer(monkeypatch):
    frame, _ = headline_data()
    monkeypatch.setattr(plots, 'UNNAMED_ANGLES', 'en-csf')
    cells = benchmark.summarize(prepare(frame[frame.method == 'en'], load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')), [*benchmark.CURVE, 'shots'])
    styles = figures_shared.line_styles(cells)
    colors = plots.split_colors(figures_shared.colored_sets(cells, None, styles), plots.scorer_style('en_noamp')[1])      # the figure's, as benchmark gives them
    fig, ax = plt.subplots()
    figures_shared.scorer_curves(ax, cells, 'shots', 'error_mean', experiments={'synthetic': 'EN-CSF angles', 'restricted': 'EN-CSF angles, restricted'},
                          headline=True, styles=styles, colors_by_set=colors)
    handles, names = ax.get_legend_handles_labels()          # the error bars' cap lines carry no legend entry
    labels = dict(zip(names, [handle.get_color() for handle in handles]))
    plt.close(fig)
    full = r'adaptive sampling over the seniority sectors $\Omega \in \{0, 2, 4, 6, 8, 10\}$; shot allocation scorer: PT, 9 rounds, 5 replicates'
    restricted = r'adaptive sampling over the seniority sectors $\Omega \in \{6, 8, 10\}$; shot allocation scorer: PT, 9 rounds, 5 replicates'
    assert labels == {full: plots.scorer_style('en_noamp')[1], restricted: plots.SPLIT_COLORS[0]}      # no angle source, no experiment label; a colour per set


def test_admission_headline_names_the_admission_scorer_first(monkeypatch):
    frame, _ = headline_data()
    monkeypatch.setattr(plots, 'UNNAMED_ANGLES', 'en-csf')
    cells = benchmark.summarize(prepare(frame[(frame.method == 'en') & (frame.condition == 'synthetic')], load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')),
                                [*benchmark.CURVE, 'shots'])
    fig, ax = plt.subplots()
    figures_shared.scorer_curves(ax, cells, 'shots', 'geom_mean', experiments={'synthetic': 'Sector admission scorer: D_res > 1e-6'}, headline=True,
                          admission={'synthetic': 'support_residual_norm'})
    assert ax.get_legend_handles_labels()[1] == ['Sector admission scorer: D_res > 1e-6; shot allocation scorer: PT, 9 rounds, 5 replicates']
    plt.close(fig)


def test_headline_table_names_the_seniority_set_when_the_headline_spans_several(tmp_path):
    from sqdlab import tables
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2_important_reruns.toml')
    row = dict(system='fe2s2', scorer='en_noamp', rounds=9., shots=1e4, geom_mean_qsense=4e-4, geom_sem_factor_qsense=1.02, mean_dim_qsense=1.8e4,
               std_dim_qsense=100., geom_mean_ucj=.2, geom_sem_factor_ucj=1.01, mean_dim_ucj=1.9e3, std_dim_ucj=100.,
               error_ratio_ucj_over_qsense=500., dimension_ratio_qsense_over_ucj=9.5)
    comparison = pd.DataFrame([{**row, 'senset': '0-2-4-6-8-10'}, {**row, 'senset': '6-8-10'}])
    assert tables.headline(comparison, study, tables.TableDir(tmp_path)) == ['headline']
    text = (tmp_path / 'headline.tex').read_text()
    assert r'$\Omega$ set' in text and '6-8-10' in text
    tables.headline(comparison.iloc[:1], study, tables.TableDir(tmp_path))
    assert r'$\Omega$ set' not in (tmp_path / 'headline.tex').read_text()      # one set: the box says it


def test_sector_kinds_tell_fixed_from_expanding_sectors():
    from sqdlab.analysis import sector_kind_by_condition, sector_kinds
    runs = pd.DataFrame({'condition': ['every', 'every', 'admit', 'admit'], 'method': ['uniform', 'en', 'en', 'uniform_sectors'],
                         'sector_selection': [np.nan, 'all_states', 'support_residual_norm_1e-06', 'support_residual_norm_1e-06']})
    assert sector_kinds(runs) == {'fixed', 'expanding'} and sector_kinds(runs[runs.condition == 'every']) == {'fixed'}
    assert sector_kinds(runs[runs.method == 'uniform']) == {'fixed'}          # uniform sampling alone: every sector
    assert sector_kinds(pd.DataFrame({'source': ['ucj']})) == set()           # no QSENSE rows: no kind
    summary = pd.DataFrame({'condition': ['admit', 'every'], 'scorer': ['en_noamp', 'uniform']})      # a summary keeps only the experiment
    assert sector_kinds(summary, sector_kind_by_condition(runs)) == {'expanding'}


def test_names_and_panel_titles_carry_the_sector_kinds():
    study = load_study_or_skip('studies/old_adhoc_and_neg/n2_important_reruns.toml')
    assert plots.name_prefix(study, {'expanding'}) == 'n2_10o10e_expandingsectors'
    assert plots.name_prefix(study, {'fixed', 'expanding'}) == 'n2_10o10e_fixed_and_expandingsectors' and plots.name_prefix(study) == 'n2_10o10e'
    fig, axes = plt.subplots(1, 2)
    axes[0].set_title(f'{plots.system_title(study, "1.10")}, shot allocation scorer MLE deflated PT')
    axes[1].set_title('Hilbert space')
    plots.mark_sector_kinds(fig, study, {'fixed'})
    assert axes[0].get_title() == 'N$_2$ 1.10 Å, fixed sectors\nshot allocation scorer MLE deflated PT' and axes[1].get_title() == 'Hilbert space'
    plt.close(fig)


def test_break_points_never_cut_inside_mathtext():
    text = r'adaptive sampling over the seniority sectors $\Omega \in \{6, 8, 10\}$; shot allocation scorer: PT, 9 rounds, 10 replicates'
    assert plots.break_points(text, ';,') == [r'adaptive sampling over the seniority sectors $\Omega \in \{6, 8, 10\}$;', 'shot allocation scorer: PT,',
                                              '9 rounds,', '10 replicates']
    assert all(part.count('$') % 2 == 0 for part in plots.break_points(text))


def _inside(points, box):
    return (points[:, 0] >= box.x0) & (points[:, 0] <= box.x1) & (points[:, 1] >= box.y0) & (points[:, 1] <= box.y1)


def test_reference_lines_are_named_on_the_line_not_in_the_legend():
    """Owner, 2026-10-26: a reference line (chemical accuracy, a dimension line) is named on the line itself, inside the panel, never in a legend."""
    fig, axes = plots.grid(1, 1, panel=(3.0, 2.5))
    ax = axes[0, 0]
    ax.plot([1, 10], [1e-5, 2e-5], label='PT, 3 rounds')
    ax.set_ylim(1e-6, 1)
    plots.loglog(ax, 'Shots', 'Error', chem=1.6e-3)
    plots.reference_line(ax, 5., 'Hilbert space', vertical=True, color='black')
    plots.legend_below(fig, axes, columns=3)
    plots.name_reference_lines(fig)
    legend, = fig.legends
    assert [t.get_text() for t in legend.get_texts()] == ['PT'] and ax.get_legend() is None        # one curve: '3 rounds' goes to the box
    renderer = fig.canvas.get_renderer()
    names = {t.get_text(): t.get_window_extent(renderer) for t in ax.texts}
    assert set(names) == {plots.CHEMICAL_ACCURACY, 'Hilbert space'}
    frame = ax.get_window_extent(renderer)
    assert all(frame.x0 <= b.x0 and b.x1 <= frame.x1 and frame.y0 <= b.y0 and b.y1 <= frame.y1 for b in names.values())
    assert not names[plots.CHEMICAL_ACCURACY].overlaps(names['Hilbert space'])
    plt.close(fig)


def test_reference_names_avoid_the_data_and_each_other():
    """The N2 dimension panels of 2026-10-25: a sector line 0.05 decade from the Hilbert-space line, and a curve across the chemical-accuracy line
    near one end; the three names overlap neither each other nor a point of the data."""
    fig, axes = plots.grid(1, 1, panel=(4.0, 3.0))
    ax = axes[0, 0]
    ax.plot([1e5, 1.5e6], [5e-4, 5e-3], marker='o', label='HCI, HF seed')          # crosses the chemical-accuracy line near its right end
    ax.plot([3e2, 3e3, 3e4], [1e-1, 3e-2, 1e-2], marker='s', label='PT')
    ax.set_xlim(1e2, 2e6)
    ax.set_ylim(1e-5, 1)
    plots.loglog(ax, 'Diagonalized dimension', 'Error', chem=1.6e-3)
    plots.reference_line(ax, 1e6, 'Hilbert space', vertical=True, color='black')
    plots.reference_line(ax, 1.12e6, '$\\Omega \\in \\{0, 2, 4, 6\\}$ sectors', vertical=True, color='#cc79a7')
    plots.legend_below(fig, axes, columns=3)
    plots.name_reference_lines(fig)
    renderer = fig.canvas.get_renderer()
    boxes = {t.get_text(): t.get_window_extent(renderer) for t in ax.texts}
    assert len(boxes) == 3
    assert not any(a.overlaps(b) for a, b in itertools.combinations(boxes.values(), 2))
    points = plots._data_points(ax)
    assert not any(_inside(points, box).any() for box in boxes.values())
    plt.close(fig)


def test_a_legend_too_wide_fits_the_figure_and_the_box_fits():
    fig, axes = plots.grid(1, 1, panel=(3.0, 2.5))
    ax = axes[0, 0]
    long = '; '.join(['adaptive sampling over the seniority sectors $\\Omega \\in \\{0, 2, 4, 6, 8, 10\\}$', 'shot allocation scorer: PT',
                      '9 rounds, 10 replicates'])
    ax.plot([1, 10], [1e-5, 2e-5], label=long)
    ax.plot([1, 10], [2e-5, 3e-5], label='UCJ-SQD, reps = 3, split spins on, 5 replicates')
    plots.loglog(ax, 'Shots', 'Error', chem=1.6e-3)
    plots.legend_below(fig, axes, columns=3)
    plots.fixed_box(fig, ['[Fe$_2$S$_2$(SCH$_3$)$_4$]$^{2-}$, (30e,20o) model of Li and Chan (2017): TZP-DKH basis, sf-X2C Hamiltonian | (10e,10o) CASSCF '
                          'active space within it | pair angles: EN-CSF angles | shots: 10$^4$ to 10$^7$'])
    legend, = fig.legends
    assert plots.width_of(fig, legend) <= fig.bbox.width
    assert [t.get_text().replace('\n', ' ') for t in legend.get_texts()][1] == 'UCJ-SQD'     # reps, split spins, replicates: to the box
    box = [t for t in fig.texts if t.get_bbox_patch() is not None][0]
    assert plots.width_of(fig, box) <= fig.bbox.width
    plt.close(fig)


def test_a_legend_keeps_what_tells_its_curves_apart_and_the_box_gets_the_rest():
    headline = ["Sector admission scorer: D$_\\mathrm{res}$ > 1e-6, $\\psi_0$ angles, donors: the round's candidates; shot allocation scorer: PT, 3 rounds, "
                "3 replicates", "Uniform shot allocation over the states of $\\Omega \\in \\{0, 2, 4\\}$ (non-adaptive), 3 replicates",
                "UCJ-SQD, reps = 3, split spins on, 5 replicates", "HCI, HF seed, CASSCF frame", "HCI, AF seed, CASSCF frame"]
    shortened, moved = plots.shared_legend_parts(headline)
    # the shot allocation scorer stays (owner, 2026-10-26); the replicate counts leave every entry, also when they differ (3 against 5)
    assert shortened == ["Sector admission scorer: D$_\\mathrm{res}$ > 1e-6; shot allocation scorer: PT",
                         "Uniform shot allocation over the states of $\\Omega \\in \\{0, 2, 4\\}$ (non-adaptive)", "UCJ-SQD", "HCI, HF seed", "HCI, AF seed"]
    assert ('UCJ-SQD', 'reps', 'reps = 3') in moved and ('HCI', 'frame', 'CASSCF frame') in moved
    assert figures_shared.shared_lines(moved, ['$R$: 3']) == ["Sector admission scorer: D$_\\mathrm{res}$ > 1e-6 ($\\psi_0$ angles, donors: the round's "
                                                       "candidates)", 'UCJ-SQD: reps = 3, split spins on', 'HCI: CASSCF frame']
    assert figures_shared.count_lines(moved) == ['Replicates: 3; 5 for “UCJ-SQD”']        # exact, in the box and the caption
    mixed = ['PT, 5 replicates', 'Uniform shot allocation, 5 replicates', 'HCI, HF seed']
    # the one HCI curve's seed: after HCI; the replicates: each with its curve
    assert plots.shared_legend_parts(mixed) == (['PT', 'Uniform shot allocation', 'HCI'], [('HCI', 'seed', 'HF seed'), ('PT', '# replicate', '5 replicates'),
                                                                                            ('Uniform shot allocation', '# replicate', '5 replicates')])
    by_budget = plots.shared_legend_parts(['PT, 3 replicates (5 at 1e8)', 'UCJ-SQD, 1 replicate'])[1]
    assert figures_shared.count_lines(by_budget) == ['Replicates: 3 (5 at 1e8) for “PT”; 1 for “UCJ-SQD”']
    comparison = ['Sector admission scorer: D_res > 1e-6, fixed-reference angles; shot allocation scorer: PT, 3 rounds',
                  "Sector admission scorer: D_res > 1e-6, $\\psi_0$ angles, donors: the round's candidates; shot allocation scorer: PT, 3 rounds"]
    shortened, moved = plots.shared_legend_parts(comparison)
    assert shortened == ['Sector admission scorer: D_res > 1e-6, fixed-reference angles; shot allocation scorer: PT',
                         "Sector admission scorer: D_res > 1e-6, $\\psi_0$ angles, donors: the round's candidates; shot allocation scorer: PT"]
    assert {kind for _, kind, _ in moved} == {'# round'} and all(curves == '' for curves, _, _ in moved)     # donors: only the psi_0 curve
    assert plots.shared_legend_parts(['PT, 3 rounds', 'PT']) == (['PT, 3 rounds', 'PT'], [])        # moving would make two entries read the same
    flat = ["Sector admission scorer: D_res > 1e-6, $\\psi_0$ angles, donors: the round's candidates; shot allocation scorer: PT, 3 rounds",
            "Sector admission scorer: D_res > 1e-6, $\\psi_0$ angles, donors: the round's candidates, flat draws within each state; "
            "shot allocation scorer: PT, 3 rounds", "Uniform shot allocation over the states of $\\Omega \\in \\{0, 2\\}$ (non-adaptive)"]
    shortened, moved = plots.shared_legend_parts(flat)      # 2026-11-10: only the flat curve names its draws; |c|^2 is the box's default
    assert shortened[:2] == ['Sector admission scorer: D_res > 1e-6; shot allocation scorer: PT',
                             'Sector admission scorer: D_res > 1e-6, flat draws within each state; shot allocation scorer: PT']
    assert {kind for _, kind, _ in moved} == {'angles', 'donors', '# round'}
    assert plots.shared_legend_parts(['PT, 3 replicates', 'PT, 5 replicates']) == (['PT, 3 replicates', 'PT, 5 replicates'], [])


def test_the_box_can_go_to_the_caption(tmp_path, monkeypatch):
    from sqdlab.provenance import figure_tex
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2_10o_end_to_end.toml'), fixed_conditions_in_caption=True)
    monkeypatch.setattr(figures_shared, '_STUDY', [study])
    fig, axes = plots.grid(1, 1)
    axes[0, 0].plot([1, 10], [1, 2], label='UCJ-SQD, reps = 3, 5 replicates')
    axes[0, 0].plot([1, 10], [2, 3], label='PT, 5 replicates')
    plots.loglog(axes[0, 0], 'Shots', 'Error', chem=1.6e-3)
    plots.legend_below(fig, axes)
    made = figures_shared.emit(fig, tmp_path, 'diagnostics/probe', 'A probe.')
    assert not [t for t in fig.texts if t.get_bbox_patch() is not None]           # no box on the figure
    assert 'UCJ-SQD: reps = 3' in made.conditions and any('$\\pi/4$' in line for line in made.conditions)
    assert made.replicates == ('Replicates: 5',) and not any('Replicates' in line for line in made.conditions)      # once in the caption
    tex = figure_tex(made.name, made.description, 'Generated.', 'diagnostics', made.conditions, made.replicates)
    assert 'Held fixed:' in tex and '$\\pi/4$' in tex and '\\$' not in tex.split('Held fixed:')[1].split('Generated')[0] and 'Replicates: 5.' in tex


def test_replicate_counts_go_to_the_box_and_the_caption_exactly(tmp_path, monkeypatch):
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2_10o_end_to_end.toml')
    monkeypatch.setattr(figures_shared, '_STUDY', [study])
    fig, axes = plots.grid(1, 1)
    axes[0, 0].plot([1, 10], [1, 2], label='UCJ-SQD, 5 replicates')
    axes[0, 0].plot([1, 10], [2, 3], label='PT, 3 replicates')
    plots.loglog(axes[0, 0], 'Shots', 'Error', chem=1.6e-3)
    plots.legend_below(fig, axes)
    made = figures_shared.emit(fig, tmp_path, 'diagnostics/probe', 'A probe.', replicates=('Seeds: 10$^5$: 2',))
    assert [t.get_text() for t in fig.legends[0].get_texts()] == ['UCJ-SQD', 'PT']
    box, = [t for t in fig.texts if t.get_bbox_patch() is not None]
    assert made.replicates == ('Seeds: 10$^5$: 2', 'Replicates: 5 for “UCJ-SQD”; 3 for “PT”')        # a tie: each count with its curve
    assert all(line in box.get_text() for line in made.replicates)
    panels = [('1.1', None, 'N$_2$ 1.10 Å', pd.DataFrame({'shots': [1e5, 1e5, 1e8], 'seed': [1, 2, 1]})),
              ('2.5', None, 'N$_2$ 2.50\nÅ', pd.DataFrame({'shots': [1e5, 1e5, 1e8, 1e8], 'seed': [1, 2, 1, 2]}))]
    assert figures_shared.seed_lines(panels) == [f'Seeds: {shots_label(1e5)}: 2; {shots_label(1e8)}: 1 (N$_2$ 1.10 Å), 2 (N$_2$ 2.50 Å)']


def test_a_log_axis_within_one_decade_keeps_tick_labels():
    fig, axes = plots.grid(1, 2)
    axes[0, 0].plot([1.8e4, 6e4], [1e-4, 1e-5])
    axes[0, 1].plot([1e4, 1e7], [1e-4, 1e-5])
    for ax in axes[0]:
        plots.loglog(ax, 'Diagonalized dimension', 'Error')
    fig.canvas.draw()
    labelled = [[t.get_text() for t in ax.xaxis.get_ticklabels(which='both') if t.get_text() and ax.get_xlim()[0] <= t.get_position()[0] <= ax.get_xlim()[1]]
                for ax in axes[0]]
    assert labelled[0] and labelled[1]           # within a decade: minor labels; several decades: the decades
    plt.close(fig)


def test_admission_headline_at_two_round_counts_colours_them_apart():
    frame, _ = headline_data()
    rows = frame[(frame.method == 'en') & (frame.condition == 'synthetic')]
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')
    cells = benchmark.summarize(prepare(pd.concat([rows.assign(rounds=3.), rows.assign(rounds=5.)], ignore_index=True), study), [*benchmark.CURVE, 'shots'])
    fig, ax = plt.subplots()
    figures_shared.scorer_curves(ax, cells, 'shots', 'error_mean', experiments={'synthetic': 'Sector admission scorer: D_res > 1e-6'}, headline=True,
                          admission={'synthetic': 'support_residual_norm'}, styles=figures_shared.line_styles(cells))
    lines = {line.get_label(): (line.get_color(), line.get_linestyle()) for line in ax.get_lines() if not line.get_label().startswith('_')}
    plt.close(fig)
    (three, (c3, ls3)), (five, (c5, ls5)) = sorted(lines.items())
    assert '3 rounds' in three and '5 rounds' in five and ls3 == ls5 == '--' and c3 == plots.scorer_style('en_noamp')[1] and c5 == plots.SPLIT_COLORS[0]


def test_a_scorer_name_with_commas_stays_one_legend_part():
    """2026-11-24: a scorer name with commas was cut at its first comma, so part of the name went to the box. The labels lost
    "not squared" on 2026-12-03 (owner): the squared one is "Squared residual norm"."""
    from sqdlab.plots import label_parts
    assert label_parts('Squared residual norm, no amplitude access; Highest-scored state gets $b$') == [
        ('', 'Squared residual norm, no amplitude access'), ('; ', 'Highest-scored state gets $b$')]
    assert label_parts('Residual norm, no amplitude access') == [('', 'Residual norm, no amplitude access')]
    assert label_parts('Exact PT, no amplitude access, 5 replicates') == [('', 'Exact PT, no amplitude access'), (', ', '5 replicates')]
