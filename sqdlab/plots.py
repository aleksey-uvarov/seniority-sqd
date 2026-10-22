"""Shared plotting helpers of ``figures.py``: scorer styles, curve names, and panel grids."""
from __future__ import annotations
from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter, NullFormatter
from en_csf_angle_options import (EN_CSF_ANGLE_CAP_RULES, EN_CSF_ANGLE_DONOR_SOURCES, EN_CSF_ANGLE_REFERENCES,
                                  en_csf_angle_method)
from notebooks import plot_style as style
from .config import Study
from .registry import KNOBS

FONT_SCALE = 1.15       # axis labels, panel titles and legends, relative to the matplotlib defaults
TITLE_SIZE = 10 * FONT_SCALE
LEGEND_SIZE = 9 * FONT_SCALE
matplotlib.rcParams.update({'axes.labelsize': 10 * FONT_SCALE, 'axes.titlesize': 12 * FONT_SCALE,
                            'legend.fontsize': 10 * FONT_SCALE, 'legend.title_fontsize': 10 * FONT_SCALE})

BARE = ('system', 'frame', 'condition', 'group', 'method')   # named by their value alone
# Whether legend entries name the pair-amplitude (angle) source: off when every QSENSE run of the study uses one source, which the box
# at the top of every figure then states (figures.run sets it; owner, 2026-10-22)
LEGEND_ANGLES = True

# colour, marker and label of each scorer (Wong palette); every figure draws a scorer the same way
SCORERS = {
    'uniform': ('Uniform sampling', '#7f7f7f', 'o'),
    'en': ('Exact PT, amplitude access', style.CB_BLUE, 's'),
    'en_noamp': ('Exact PT, no amplitude access', style.CB_SKY, 'D'),
    'en_bandit_loo': ('MLE deflated PT', style.CB_GREEN, '^'),
    'en_bandit_loo_goodturing': ('Good-Turing deflated PT', style.CB_ORANGE, 'v'),
    'en_bandit_block': ('Block leave-out', style.CB_VERMIL, 'P'),
    'uniform_sectors': ('Uniform, active sectors', '#CC79A7', 'X'),
    'residual_norm': ('Residual norm, amplitude access', style.CB_YELLOW, '<'),
    'residual_norm_noamp': ('Residual norm, no amplitude access', style.CB_YELLOW, '>'),
}
# the scorer families a benchmark figure can be split by (``[benchmark.figures] by_scorer``): exact PT with and without amplitude access are one family
SCORER_FAMILIES = {'en': 'Exact PT', 'en_noamp': 'Exact PT', 'en_bandit_loo': 'MLE deflated PT', 'en_bandit_loo_goodturing': 'Good-Turing deflated PT',
                   'residual_norm': 'Residual norm', 'residual_norm_noamp': 'Residual norm'}
UCJ_STYLES = (('black', 'X'), ('dimgray', 'P'), ('saddlebrown', '*'))      # colour and marker of the first, second, third UCJ-SQD experiment drawn in a figure
ANGLES = {'en-csf': 'EN-CSF', 'mp2': 'MP2', 'en': 'EN', 'uniform': 'uniform'}      # pair-amplitude (angle) sources
LINESTYLES = ('-', '--', '-.')      # round counts ascending: solid, dashed, dash-dot; dotted lines are HCI and the dimension lines, and UCJ-SQD is solid black
# In a figure that holds sector-admission runs the line style tells the admission score instead of the round count (owner, 2026-10-16):
# dashed for the support residual norm, dotted for the two-state energy lowering, solid for every other selection (growth, all states)
ADMISSION_LINESTYLES = {'support_residual_norm': '--', 'two_state_energy_lowering': ':'}
CYCLE = (style.CB_BLUE, style.CB_VERMIL, style.CB_GREEN, style.CB_ORANGE, style.CB_PURPLE, style.CB_SKY, '#7f7f7f', 'black')


def identity_name(identity: Mapping[str, Any]) -> str:
    """A name concatenated from an identity's fields, in order: knob columns as their registry
    token (``sen0-2-4-6``, ``pprot-analytical_max20``, ``noenrich``), system/frame/condition/method
    as their value, any other column as ``<column>-<value>``. Fields without a value are left out, and so is spin
    completion when on (every run has it: only ``noenrich`` is named)."""
    parts = []
    for key, value in identity.items():
        if value is None or pd.isna(value):
            continue
        if hasattr(value, 'item'):
            value = value.item()
        if key == 'enrich' and value is True:
            continue          # every run completes spin after sampling: only the exception (noenrich) is named
        if key in KNOBS:
            text = KNOBS[key].name_token(value)
        elif key in BARE:
            text = str(value)
        else:
            text = f'{key}-{value}'
        parts.append(re.sub(r'[^A-Za-z0-9._+-]', '-', text))
    return '_'.join(parts)


def name_tokens(frame: pd.DataFrame | None) -> list[str]:
    """The angle sources and bandit windows of the rows a figure or table shows, as file-name tokens (``en_csf``, ``mp2``, ``W1``), so
    every file name says which angle source and window it is about. Read from the ``angles`` and ``window`` columns, else from the
    experiment names (``condition``) or labels (``experiment``)."""
    if frame is None or not len(frame):
        return []
    names = [str(v) for c in ('condition', 'experiment') if c in frame for v in frame[c].dropna().unique()]
    if 'angles' in frame:
        angles = set(frame['angles'].dropna().astype(str))
    else:
        angles = {a for n in names for a in re.findall(r'angles-(en-csf|mp2)', n)} | {a for n in names for a, label in
                  (('en-csf', 'EN-CSF angles'), ('mp2', 'MP2 angles')) if label in n}
    if 'window' in frame:
        windows = {int(w) for w in frame['window'].dropna()}
    else:       # an experiment name carries its window for every method; only the bandit scorers have one
        kind = next((c for c in ('scorer', 'method') if c in frame), None)
        rows = frame[frame[kind].astype(str).str.startswith('en_bandit')] if kind else frame
        windows = {int(w) for n in rows.get('condition', pd.Series(dtype=str)).dropna().astype(str).unique() for w in re.findall(r'_window(\d+)', n)}
    return [a.replace('-', '_') for a in ANGLES if a in angles] + [f'W{w}' for w in sorted(windows)]


def tagged(name: str, frame: pd.DataFrame | None) -> str:
    """``name`` with the :func:`name_tokens` of ``frame`` it does not already carry appended (``ablation_x`` -> ``ablation_x_en_csf_W1``)."""
    base = Path(name).name
    return '_'.join([name, *(t for t in name_tokens(frame) if not re.search(rf'(^|_){t}(_|$)', base))])


def scorer_style(scorer: str) -> tuple[str, str, str]:
    return SCORERS.get(scorer, (str(scorer), 'black', 'o'))


def allocation_label(scorer: str) -> str:
    """A run's scorer as legend text, named the shot allocation scorer so it is not read as the sector admission scorer (owner,
    2026-10-22); non-adaptive uniform sampling has none."""
    label = scorer_style(scorer)[0]
    return label if scorer == 'uniform' else f'shot allocation scorer: {label}'


def admission_linestyle(admission_scorer: Any) -> str:
    """The line style of a curve whose runs used ``admission_scorer`` (``--sector_admission_scorer``; missing: no admission, solid)."""
    return ADMISSION_LINESTYLES.get(admission_scorer, '-') if isinstance(admission_scorer, str) else '-'


def selection_admission_scorer(selection: Any) -> str | None:
    """The admission scorer of a ``sector_selection`` level (``<scorer>_<threshold>``), or None for growth and all states."""
    return next((name for name in ADMISSION_LINESTYLES if str(selection).startswith(f'{name}_')), None)


# Derived analysis columns (sqdlab.analysis.prepare) and how their levels read in a legend: knob name -> (title, {level: text})
DERIVED_FACTORS = {
    'gradual_sector_growth': ('gradual sector growth', {False: 'no sector growth (all sectors from round 1)',
                                                        True: 'gradual sector growth (initial sectors, then wider)'}),
    'round1_share': ('round-1 share', {'none': 'no sector growth', 'even': 'even split (1/R of the budget in round 1)', '0.1': '10 % of the budget in round 1',
                                       '0.3333': '1/3 of the budget in round 1', '1/3': '1/3 of the budget in round 1',
                                       '0.25': '25 % of the budget in round 1'}),
    'uniform_budget_share': ('uniform share of the budget', {}),
    'round1_budget_share': ('share of the budget in round 1', {}),
    'sector_selection': ('sector selection', {'all_states': 'all states from round 1', 'growth': 'sector growth'}),     # admission levels: level_label
    'angle_reference': ('en-csf angle reference', {name: option.label for name, option in EN_CSF_ANGLE_REFERENCES.items()}),
    'angle_donor_source': ('en-csf donor source', {'none': 'none (fixed angles)',
                                                    **{name: option.label for name, option in EN_CSF_ANGLE_DONOR_SOURCES.items()}}),
    'angle_method': ('en-csf angles', {en_csf_angle_method(name, rule): f'{option.label}, {rule_label}'
                                       for name, option in EN_CSF_ANGLE_REFERENCES.items()
                                       for rule, rule_label in EN_CSF_ANGLE_CAP_RULES.items()}),
}


# A ``sector_selection`` level ``<admission scorer>_<threshold>`` as legend text: the scorer and the unit of its threshold
ADMISSION_SCORER_TEXT = {'support_residual_norm': ('support residual norm D_res', 'Ha^2'),
                         'two_state_energy_lowering': ('two-state lowering D_2state', 'Ha')}


def level_label(value: Any, factor: str | None = None) -> str:
    """A factor level as legend text. Scorer names apply only to levels of the scorer factor: ``en`` is also an angle source."""
    admission = selection_admission_scorer(value) if factor == 'sector_selection' else None
    if admission is not None:
        text, unit = ADMISSION_SCORER_TEXT[admission]
        return f'sector admission scorer: {text} > {str(value)[len(admission) + 1:]} {unit}'
    if factor in DERIVED_FACTORS and not (isinstance(value, float) and pd.isna(value)):
        text = DERIVED_FACTORS[factor][1].get(value)
        if text is not None:
            return text
    if isinstance(value, (bool, np.bool_)):
        return 'on' if value else 'off'
    if factor in ('method', 'scorer') and isinstance(value, str) and value in SCORERS:
        return SCORERS[value][0]
    if factor == 'angles' and isinstance(value, str):
        return f'{ANGLES.get(value, value)} angles'
    if isinstance(value, (float, np.floating)) and float(value).is_integer():
        return str(int(value))
    return 'n/a' if pd.isna(value) else str(value)


def values_text(values: Any, factor: str | None = None) -> str | None:
    """The distinct non-missing values of a column as one text (``3/9``), None when there are none."""
    unique = list(dict.fromkeys(v for v in values if pd.notna(v)))
    return '/'.join(level_label(v, factor) for v in unique) or None


def count_text(counts: Any) -> str | None:
    """Replicate counts as ``5`` or, when they vary with the shot budget, ``3-5``."""
    counts = pd.Series(counts).dropna().astype(int)
    if counts.empty:
        return None
    low, high = counts.min(), counts.max()
    return str(low) if low == high else f'{low}-{high}'


def replicates_text(counts: Any) -> str | None:
    """``5 replicates`` (``1 replicate``, ``3-5 replicates``), None when there is no count."""
    text = count_text(counts) if counts is not None else None
    return None if not text else f'{text} replicate' + ('' if text == '1' else 's')


def seniority_set_text(sensets: Any) -> str | None:
    """The seniority set the rows share, as legend text (``$\\Omega \\in \\{0, 2, 4\\}$``); None when they share none."""
    values = list(dict.fromkeys(str(v) for v in np.atleast_1d(sensets) if v is not None and pd.notna(v)))
    return r'$\Omega \in \{' + ', '.join(values[0].split('-')) + r'\}$' if len(values) == 1 else None


def curve_label(base: str, frame: Any = None, *, angles: Any = None, rounds: Any = None, counts: Any = None) -> str:
    """A legend entry: ``base`` with its pair-amplitude (angle) source, adaptive rounds and replicates, e.g.
    ``MLE deflated PT, EN-CSF angles, 3 rounds, 5 replicates``. Each part is left out when there is no value (uniform sampling has no
    rounds); ``frame`` supplies the ``angles``, ``rounds`` and ``n`` columns that are not given."""
    if frame is not None:
        angles = frame['angles'] if angles is None and 'angles' in frame else angles
        rounds = frame['rounds'] if rounds is None and 'rounds' in frame else rounds
        counts = frame['n'] if counts is None and 'n' in frame else counts
    parts = [base]
    for text in (values_text(np.atleast_1d(angles), 'angles') if angles is not None and LEGEND_ANGLES else None,
                 f'{values_text(np.atleast_1d(rounds))} rounds' if values_text(np.atleast_1d(rounds)) else None,
                 replicates_text(counts)):
        if text:
            parts.append(text)
    return ', '.join(parts)


def knobs_text(row: pd.Series, columns: list[str], title: Callable[[str], str] | None = None) -> str:
    """``, initial sectors 0, round-1 share 0.1``: the set knobs of ``row`` among ``columns``, as a label suffix. ``title`` names a knob
    (default :func:`knob_title`, whose labels may be TeX; ``str`` for the plain column name, e.g. in text that a table escapes)."""
    return ''.join(f', {(title or knob_title)(c)} {level_label(row[c], c)}' for c in columns if pd.notna(row[c]))


def knob_title(name: str) -> str:
    """Human name of a column (the registry label of a knob)."""
    if name in ('method', 'scorer'):
        return 'shot allocation scorer'
    if name in DERIVED_FACTORS:
        return DERIVED_FACTORS[name][0]
    return KNOBS[name].label if name in KNOBS else name


def system_title(study: Study, system: str) -> str:
    """A system's label as plain text (the TOML labels are written for LaTeX)."""
    return study.systems[system].label.replace('\\AA{}', 'Å').replace('\\AA', 'Å').replace('--', '–')


def save(fig: Figure, path: str | Path) -> None:
    """Write ``<path>.png`` and ``<path>.pdf``. A system name can contain decimal points (N2 1.10 /
    1.50): they are part of the file name, not an extension to replace."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    for suffix in ('.png', '.pdf'):
        fig.savefig(path.parent / (path.name + suffix), bbox_inches='tight')
    plt.close(fig)


def grid(rows: int, cols: int, *, panel: tuple[float, float] = (4.0, 3.3)) -> tuple[Figure, np.ndarray]:
    """A ``rows`` x ``cols`` grid of axes, always 2-D."""
    style.apply_style()
    return plt.subplots(rows, cols, figsize=(panel[0] * cols, panel[1] * rows), squeeze=False,
                        layout='constrained')


def uncertainty(frame: Any, x: str, y: str) -> dict[str, Any]:
    """The shaded-band arguments of :func:`curve` for ``y`` against ``x`` of a summary ``frame`` (columns ``geom_sd_factor``, ``std_dim``): one standard
    deviation over the replicates, of the log error on an error axis (a factor around the geometric mean) and of the dimension on a dimension axis."""
    spread = frame['std_dim'] if 'std_dim' in frame else None
    return {'factor': frame['geom_sd_factor'] if y == 'geom_mean' and 'geom_sd_factor' in frame else None,
            'yerr': spread if y == 'mean_dim' else None, 'xerr': spread if x == 'mean_dim' else None}


def curve(ax: Axes, x: Any, y: Any, *, factor: Any = None, xerr: Any = None, yerr: Any = None, label: str | None = None, color: str | None = None,
          ls: str = '-', marker: str = 'o') -> None:
    """One curve on log-log axes; non-positive or non-finite points stay out of the plot. Shaded bands: ``factor`` (multiplicative, around y) and the
    additive half-widths ``xerr`` and ``yerr``."""
    x, y = pd.to_numeric(pd.Series(x), errors='coerce').to_numpy(float), pd.to_numeric(pd.Series(y), errors='coerce').to_numpy(float)
    good = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    order = np.argsort(x[good])
    xs, ys = x[good][order], y[good][order]
    ax.plot(xs, ys, color=color, ls=ls, marker=marker, markersize=4, label=label)
    if factor is not None:
        s = pd.to_numeric(pd.Series(factor), errors='coerce').to_numpy(float)[good][order]
        band = np.isfinite(s) & (s >= 1)
        if band.any():
            ax.fill_between(xs[band], (ys / s)[band], (ys * s)[band], color=color, alpha=.15, linewidth=0)
    for half, shade in ((yerr, ax.fill_between), (xerr, ax.fill_betweenx)):
        if half is not None:
            e = pd.to_numeric(pd.Series(half), errors='coerce').to_numpy(float)[good][order]
            ok = np.isfinite(e) & (e > 0)
            if ok.any():
                centre, low = (xs, ys) if shade == ax.fill_betweenx else (ys, xs)
                shade(low[ok], np.maximum(centre[ok] - e[ok], centre[ok] * 1e-3), centre[ok] + e[ok], color=color, alpha=.15, linewidth=0)


def replicates(ax: Axes, x: Any, y: Any, *, color: str | None = None, marker: str = 'o') -> None:
    """The individual replicates behind a curve: small translucent points (non-positive or non-finite values stay out)."""
    x, y = pd.to_numeric(pd.Series(x), errors='coerce').to_numpy(float), pd.to_numeric(pd.Series(y), errors='coerce').to_numpy(float)
    good = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    ax.plot(x[good], y[good], ls='none', marker=marker, markersize=3, markerfacecolor=color, markeredgecolor='none', alpha=.4, zorder=1.8)


def loglog(ax: Axes, xlabel: str, ylabel: str, *, chem: float | None = None) -> None:
    ax.set(xscale='log', yscale='log', xlabel=xlabel, ylabel=ylabel)
    ax.xaxis.set_minor_formatter(NullFormatter())
    if chem:
        ax.axhline(chem, color='dimgray', ls=':', lw=.9, label='Chemical accuracy')


def fold_axis(ax: Axes) -> None:
    """Log x axis of a fold-change plot, with the minor ticks labelled so that the folds can be read off."""
    ax.set_xscale('log')
    plain = FuncFormatter(lambda v, _: f'{v:g}')
    ax.xaxis.set_major_formatter(plain)
    ax.xaxis.set_minor_formatter(plain)
    ax.tick_params(axis='x', which='both', labelsize=7)


def legend_below(fig: Figure, axes: np.ndarray, *, columns: int = 3, title: str | None = None) -> None:
    """One legend under the whole figure, from the labelled artists of every axes, without repeats."""
    handles, labels = [], []
    for ax in np.ravel(axes):
        for handle, label in zip(*ax.get_legend_handles_labels()):
            if label not in labels and not label.startswith('_'):
                handles.append(handle)
                labels.append(label)
    if handles:
        fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=min(columns, len(labels)),
                   fontsize=LEGEND_SIZE, frameon=False, title=title)


def fixed_box(fig: Figure, lines: list[str]) -> None:
    """A small box above the top-right corner of the figure listing the conditions held fixed (outside the axes, so it covers nothing)."""
    if lines:
        fig.text(1.0, 1.0, '\n'.join(lines), ha='right', va='bottom', fontsize=7, linespacing=1.2, transform=fig.transFigure,
                 bbox={'boxstyle': 'round,pad=0.35', 'facecolor': 'white', 'edgecolor': '0.6', 'linewidth': 0.6})


def hide_unused(axes: np.ndarray, used: int) -> None:
    for ax in np.ravel(axes)[used:]:
        ax.set_visible(False)

