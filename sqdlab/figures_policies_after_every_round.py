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
from .config import Study
from . import rounds_decided_during_the_run as decided
from .store import read
from .figures_shared import figure_hci, Made
from .figures_benchmark_after_every_round import AFTER_EVERY_ROUND_AXES, after_every_round_figure, Curve, EPSILON_1_ROLE, NO_INSET
from .extension_points import figure_family

# marker and line style by design (the shot policy), in the order the study declares the designs
POLICY_MARKS: tuple[tuple[str, str], ...] = (('o', '-'), ('s', '--'), ('^', '-.'), ('D', ':'))


def arm_curve(key: float, arm: Mapping[str, Any], study: Study, index: int) -> Curve:
    """The curve of an arm: its scorer's colour (``plots.SCORERS``) and its design's marker and line style (:data:`POLICY_MARKS`); an
    arm of an experiment (no design) takes the next style by ``index`` and its ``scorer`` knob's colour."""
    if 'design' in arm:
        designs = [d['name'] for d in decided.designs(study)]
        marker, linestyle = POLICY_MARKS[designs.index(arm['design']) % len(POLICY_MARKS)]
        scorer = next((level for factor, level in arm['held'].items() if decided.factors(study)[factor]['column'] == 'scorer'), None)
    else:
        marker, linestyle = POLICY_MARKS[index % len(POLICY_MARKS)]
        scorer = arm.get('knobs', {}).get('scorer')
    color = plots.scorer_style(scorer)[1] if scorer else plots.CYCLE[index % len(plots.CYCLE)]
    return Curve(key, arm['label'], color, marker, linestyle)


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
        parts, curves = [], []
        for k, arm in enumerate(block['arms']):
            rows = benchmark_after_every_round.arm_runs(runs, arm, study, data)
            if rows.empty:
                continue
            parts.append(rows.assign(b=float(k)))           # the round tables key their curves by ``b``: here the arm's index
            curves.append(arm_curve(float(k), arm, study, k))
        if not parts:
            continue
        chosen = pd.concat(parts, ignore_index=True)
        values = benchmark_after_every_round.round_values(chosen, links, round_runs, metrics)
        means, ends = benchmark_after_every_round.round_means(values), benchmark_after_every_round.end_points(chosen)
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
        for axis in AFTER_EVERY_ROUND_AXES:
            for with_inset in (True, False) if AFTER_EVERY_ROUND_AXES[axis].inset != NO_INSET else (True,):
                made.append(after_every_round_figure(study, output, block['name'], block['title'], systems, axis, means, ends, curves,
                                                     list(block['benchmark_curves']), every_curve, hci, rows, subtitle_text=subtitle_text,
                                                     setting=setting, epsilon_1_text=epsilon_1_text, what=what, folder='ablations',
                                                     with_inset=with_inset))
    return made
