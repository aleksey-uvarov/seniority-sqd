"""The policy figures after every round (owner, 2026-11-25: "a separate plot for comparing policies"): the arms of a declared block (a
shot allocation scorer and a shot policy each) as QSENSE curves through their rounds, beside HCI, in the style of the benchmark figure.
"""
from __future__ import annotations
from collections.abc import Mapping
from pathlib import Path
from typing import Any
import pandas as pd
from . import benchmark_after_every_round, benchmark_curves
from . import plots
from . import figures_benchmark_after_every_round as round_figures
from .config import Study
from . import rounds_decided_during_the_run as decided
from .store import read
from .figures_shared import figure_hci, Made, dimension_lines, hilbert_space_dimension, emit, ERROR, inset_variants, slug
from .figures_benchmark_after_every_round import AFTER_EVERY_ROUND_AXES, after_every_round_figure, Curve, EPSILON_1_ROLE, NO_INSET, QSENSE_LINE_WIDTH
from .extension_points import figure_family

# marker and line style by design (the shot policy), in the order the study declares the designs
POLICY_MARKERS: tuple[str, ...] = ('o', 'p', 'P', 'd', '>', '<')      # one per arm, in the order of the arms; none of the baselines'
POLICY_LINESTYLES: tuple[str, ...] = ('-', '--', '-.', ':')           # one per design (the shot policy)
# line style of an ablation arm by role: solid for the arms that admit sectors during the run, dashed and dash-dot for those that fix them (owner, 2026-12-09)
ROLE_LINESTYLES: dict[str, str] = {'fixed_sectors': '--', 'uniform': '-.'}


def arm_curve(key: float, arm: Mapping[str, Any], study: Study, index: int) -> Curve:
    """The curve of an arm: its scorer's colour (``plots.SCORERS``) and its design's marker and line style (:data:`POLICY_MARKERS`, :data:`POLICY_LINESTYLES`); an
    arm of an experiment (no design) takes the next style by ``index`` and its ``scorer`` knob's colour. An arm with a ``role``
    (a key of ``plots.HEADLINE_STYLES``) takes that role's colour and marker, in a solid line unless the role fixes its sectors (:data:`ROLE_LINESTYLES`), so the arms of an ablation differ."""
    if 'role' in arm:
        (color, marker), *_ = plots.HEADLINE_STYLES[arm['role']]
        return Curve(key, arm['label'], color, marker, ROLE_LINESTYLES.get(arm['role'], '-'))
    if 'design' in arm:
        designs = [d['name'] for d in decided.designs(study)]
        linestyle = POLICY_LINESTYLES[designs.index(arm['design']) % len(POLICY_LINESTYLES)]
        scorer = next((level for factor, level in arm['held'].items() if decided.factors(study)[factor]['column'] == 'scorer'), None)
    else:
        linestyle = POLICY_LINESTYLES[index % len(POLICY_LINESTYLES)]
        scorer = arm.get('knobs', {}).get('scorer')
    color = plots.scorer_style(scorer)[1] if scorer else plots.CYCLE[index % len(plots.CYCLE)]
    return Curve(key, arm['label'], color, POLICY_MARKERS[index % len(POLICY_MARKERS)], linestyle)


def arm_levels(block: Mapping[str, Any], study: Study, column: str) -> dict[str, Any]:
    """Arm label -> its level of the run column ``column`` (``decided.EPSILON_1``, ``sector_admission_threshold``): a design arm's held
    factor on it, an experiment arm's knob; only the arms that hold it."""
    declared = decided.factors(study)
    levels = {}
    for arm in block['arms']:
        if 'design' in arm:
            levels.update({arm['label']: level for factor, level in arm['held'].items() if declared[factor]['column'] == column})
        elif column in arm.get('knobs', {}):
            levels[arm['label']] = arm['knobs'][column]
    return levels


def paired_cost_figures(study: Study, output: Path, block: Mapping[str, Any], systems: list[str], means: pd.DataFrame,
                        ends: pd.DataFrame, curves: list[Curve], rows: pd.DataFrame, setting: str, epsilon_1_text: str) -> list[Made]:
    """One geometry per figure, dimension then shots; retain the original multi-geometry frames for each cost.

    This presentation is explicitly enabled for the scorer comparison without baselines or insets. In particular, splitting the
    geometries must not recompute their formerly shared y limits from a single geometry's data.
    """
    empty = pd.DataFrame()
    mine = {s: (means[means.system.astype(str) == s], ends[ends.system.astype(str) == s]) for s in systems}
    frames, y_ranges = {}, {}
    for axis, view in AFTER_EVERY_ROUND_AXES.items():
        frames[axis] = [round_figures.frame_of_everything(*mine[s], view.column, view.sd_column, view.end_column,
                       empty, empty, '', [hilbert_space_dimension(study, s)] if view.against_the_dimension else [],
                       study.chem_acc_ha) for s in systems]
        y_ranges[axis] = round_figures.shared_y(frames[axis])
    made = []
    for i, system in enumerate(systems):
        fig, axes = plots.grid(1, 2, panel=(5.0, 4.8) if len(systems) > 1 else (7.0, 5.0))
        fig.paired_scorer_comparison = True
        revised = study.fixed_conditions_in_caption and block.get('folder') == 'hyperparameter_tuning'      # owner, 2026-12-10: no panel titles, larger ticks
        fig.caption_text_revision = revised
        for j, (axis, view) in enumerate(AFTER_EVERY_ROUND_AXES.items()):
            ax = axes[0, j]
            round_figures._qsense_curves(ax, *mine[system], curves, view.column, view.sd_column, view.end_column,
                                        block.get('marker_size', plots.MARKER_SIZE))
            if j == 0:
                ax.plot([], [], ls='none', marker=round_figures.AFTER_ROTATION_MARKER,
                        markersize=round_figures.AFTER_ROTATION_MARKER_SIZE, color='dimgray', markeredgecolor='black',
                        markeredgewidth=.6, label=round_figures.AFTER_ROTATION_LABEL)
            if view.against_the_dimension:
                dimension_lines(ax, study, system, empty)
            plots.loglog(ax, view.label, ERROR if j == 0 else '', chem=study.chem_acc_ha)
            ax.set_xlim(*frames[axis][i][0])
            ax.set_ylim(*(y_ranges[axis] or frames[axis][i][1]))
            if not revised:
                ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
        plots.place_point_labels(fig)
        plots.legend_below(fig, axes, columns=block.get('legend_columns', 2))
        seeds = int(mine[system][1].seeds.max())
        description = (f'{plots.system_title(study, system)}, {block["title"]}: absolute energy error (Ha) after every round, '
                       'against subspace dimension (left) and total shots so far (right). '
                       f'A curve per arm ({"; ".join(c.label for c in curves)}); geometric-mean error and mean cost over '
                       f'{seeds} seeds, with one-SD bars. A round\'s error is before the orbital rotation; stars show the '
                       'end of the runs after orbital rotation, with one-SD bars. A run that has ended keeps its last point. '
                       'Both panels retain the log scales and numerical limits of their original all-geometry comparison. '
                       + epsilon_1_text)
        made.append(emit(fig, output, f'{block.get("folder", "ablations")}/{block["name"]}_{system}_vs_dimension_and_shots',
                         description, rows[rows.system.astype(str) == system],
                         notes=(f'Setting: {setting}', round_figures.CONFIGURATION_STOP_NOTE, *block.get('notes', ())),
                         replicates=(f'Seeds, SQuAD: {seeds} per curve',),
                         replaced={round_figures.QSENSE_ENERGIES_LINE: round_figures.AFTER_EVERY_ROUND_ENERGIES}, plain_titles=True))
    return made


@figure_family(position=185)
def rounds_decided_during_the_run_policies_after_every_round(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """Per declared block and x axis (dimension, shots so far): the arms' QSENSE curves through their rounds, with HCI against the dimension."""
    blocks = benchmark_after_every_round.policy_blocks(study)
    runs = pd.concat([read(output, 'factorial_runs'), read(output, 'factorial_extension_runs')], ignore_index=True) if blocks else pd.DataFrame()
    if runs.empty:
        return []
    links, round_runs, metrics = read(output, 'round_run_links'), read(output, 'round_runs'), read(output, 'round_metrics')
    hci = figure_hci(output)
    every_curve = read(output, 'benchmark_curves') if benchmark_curves.declared(study) else pd.DataFrame()
    made = []
    for block in blocks:
        parts, curves, fixed_means, fixed_seeds, drawn_arms = [], [], [], [], []
        for k, arm in enumerate(block['arms']):
            rows = benchmark_after_every_round.arm_runs(runs, arm, study, data)
            if rows.empty:
                continue
            curves.append(arm_curve(float(k), arm, study, k))
            drawn_arms.append(arm)
            if arm.get('fixed_total_shots'):        # no rounds: a point per shot budget, with its own seeds
                fixed_means.append(benchmark_after_every_round.fixed_budget_means(rows, float(k)))
                name = arm['label'].split(' (')[0]
                per_budget = rows.groupby(['system', 'shots']).seed.nunique().groupby('shots').max()      # the most seeds of a budget in any system
                fewer = ', '.join(f'${decided.power_of_ten(float(n))}$ shots: {int(c)}' for n, c in per_budget.items() if c < per_budget.max())
                fixed_seeds.append(f'Seeds, {name[0].lower() + name[1:]}: {int(per_budget.max())} per shot budget and system' + (f', but {fewer}' if fewer else ''))
                continue
            parts.append(rows.assign(b=float(k)))           # the round tables key their curves by ``b``: here the arm's index
        if not parts:
            continue
        chosen = pd.concat(parts, ignore_index=True)
        values = benchmark_after_every_round.round_values(chosen, links, round_runs, metrics)
        means, ends = pd.concat([benchmark_after_every_round.round_means(values), *fixed_means], ignore_index=True), benchmark_after_every_round.end_points(chosen)
        rows = data.merge(chosen[['jsonl', 'line']].drop_duplicates(), on=['jsonl', 'line'], how='inner')
        systems = [s for s in study.systems if s in set(chosen.system.astype(str))]
        epsilon_1 = arm_levels(block, study, decided.EPSILON_1)
        epsilon_2 = arm_levels(block, study, decided.ADMISSION_COLUMN)
        one_epsilon_2 = len(set(epsilon_2.values())) == 1
        subtitle_text = None        # the subtitle is the molecule and its dimension; the admission is in the setting line
        levels = sorted(set(epsilon_1.values()), reverse=True)
        setting = block['title'] + (f', $\\epsilon_1 = {decided.power_of_ten(float(levels[0]))}$ Ha' if len(levels) == 1 else
                                    ', $\\epsilon_1$ per arm: ' + '; '.join(f'{label}: ${decided.power_of_ten(float(v))}$ Ha' for label, v in epsilon_1.items()))
        epsilon_1_text = ('Each arm at the smallest $\\epsilon_1$ it ran at (' + ', '.join(f'${decided.power_of_ten(float(v))}$ Ha' for v in levels)
                          + '), the longest runs: a larger $\\epsilon_1$ stops the same run after one of these rounds; '
                          + EPSILON_1_ROLE + '. ') if levels else ''
        what = 'a curve per arm (' + '; '.join(c.label for c in curves) + ')'
        # uniform draws within each sector are classical draws; a fixed list's points sit at their requested budgets
        classical = (any(arm.get('role') == 'flat_draws_with_adaptive_admission' for arm in drawn_arms)
                     or round_figures.counts_classical_draws(block['benchmark_curves']))
        shots_title = round_figures.shots_axis_title(classical, any(arm.get('fixed_total_shots') for arm in drawn_arms))
        if block.get('paired_costs_by_system', False):
            made.extend(paired_cost_figures(study, output, block, systems, means, ends, curves, rows, setting, epsilon_1_text))
            continue
        # every system in one figure, then (one_figure_per_system) a one-panel figure per system, named with it (owner, 2026-12-10)
        groups = [(block['name'], systems)] + ([(f"{block['name']}_{slug(s)}", [s]) for s in systems] if block.get('one_figure_per_system') else [])
        for name, drawn in groups:
            drawn_rows = rows[rows.system.astype(str).isin(drawn)]
            for axis in AFTER_EVERY_ROUND_AXES:
                insets = inset_variants(study) if block.get('inset', True) else (False,)      # a block with ``inset = false`` has the one figure, without
                for with_inset in insets if AFTER_EVERY_ROUND_AXES[axis].inset != NO_INSET else (True,):
                    made.append(after_every_round_figure(study, output, name, block['title'], drawn, axis, means, ends, curves,
                                                         list(block['benchmark_curves']), every_curve, hci, drawn_rows, subtitle_text=subtitle_text,
                                                         setting=setting, epsilon_1_text=epsilon_1_text, what=what, folder=block.get('folder', 'ablations'),
                                                         with_inset=with_inset, replicates_extra=fixed_seeds, marker_size=block.get('marker_size', plots.MARKER_SIZE),
                                                         legend_columns=block.get('legend_columns'), plain_name=not block.get('inset', True),
                                                         notes_extra=block.get('notes', ()), line_width=block.get('line_width', QSENSE_LINE_WIDTH),
                                                         shots_title=shots_title))
    return made
