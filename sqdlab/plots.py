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
from matplotlib.ticker import NullFormatter
from matplotlib.transforms import blended_transform_factory, offset_copy
from en_csf_angle_options import (EN_CSF_ANGLE_CAP_MAGNITUDES, EN_CSF_ANGLE_CAP_RULES, EN_CSF_ANGLE_DONOR_SOURCES, EN_CSF_ANGLE_REFERENCES,
                                  en_csf_angle_method)
from notebooks import plot_style as style
from .analysis import restrict, sector_kind_by_condition, sector_kinds
from .config import Study
from .registry import KNOBS
from .seniority import active_space
from .store import headline_selection

DEFAULT_FONT_SCALE = 1.15      # panel titles and legends relative to 10 and 9 pt; [benchmark.figures] font_scale sets it per study (set_font_scale)
FONT_SCALE = DEFAULT_FONT_SCALE
TITLE_SIZE = 10 * FONT_SCALE
LEGEND_SIZE = 9 * FONT_SCALE
REFERENCE_SIZE = 0.75 * LEGEND_SIZE      # the names on reference lines and the reference curves' legend inside a panel
ONE_PANEL_LEGEND_FACTOR = 0.8      # the legend under a one-panel figure (Fe2S2) is 20 % smaller (owner, 2026-10-27; two-line entries are fine)
STYLE_SIZES = ('font.size', 'axes.titlesize', 'axes.labelsize', 'xtick.labelsize', 'ytick.labelsize', 'legend.fontsize', 'legend.title_fontsize')
_STYLE_BASE: dict[str, float] = {}       # STYLE_SIZES at the default scale, from the first grid() (scaled from it, never from the current value)
matplotlib.rcParams.update({'axes.labelsize': 10 * FONT_SCALE, 'axes.titlesize': 12 * FONT_SCALE,
                            'legend.fontsize': 10 * FONT_SCALE, 'legend.title_fontsize': 10 * FONT_SCALE})

BARE = ('system', 'frame', 'condition', 'group', 'method')   # named by their value alone
# The pair-amplitude (angle) source that legend entries leave unnamed: the study's headline source (EN-CSF in every paper figure), which
# the box at the top of a figure states (figures.run sets it; owner, 2026-10-22 and 2026-10-25). Another source is still named.
UNNAMED_ANGLES: str | None = None

# colour, marker and label of each scorer (Wong palette); every figure draws a scorer the same way
SCORERS = {
    'uniform': ('Uniform shot allocation', '#7f7f7f', 'o'),
    'en': ('Exact PT, amplitude access', style.CB_BLUE, 's'),
    'en_noamp': ('Exact PT, no amplitude access', style.CB_SKY, 'D'),
    'en_bandit_loo': ('MLE deflated PT', style.CB_GREEN, '^'),
    'en_bandit_loo_goodturing': ('Good-Turing deflated PT', style.CB_ORANGE, 'v'),
    'en_bandit_block': ('Block leave-out', style.CB_VERMIL, 'P'),
    'uniform_sectors': ('Uniform over the active states', '#CC79A7', 'X'),
    'residual_norm': ('Residual norm, amplitude access', style.CB_YELLOW, '<'),
    'residual_norm_noamp': ('Residual norm, no amplitude access', style.CB_YELLOW, '>'),
    # its square root (2026-11-19): the same order of the states, other shares of a round
    'residual_norm_not_squared': ('Residual norm, not squared, amplitude access', '#8c564b', 'h'),
    'residual_norm_not_squared_noamp': ('Residual norm, not squared, no amplitude access', '#8c564b', 'p'),
}
# the scorer families a benchmark figure can be split by (``[benchmark.figures] by_scorer``): exact PT with and without amplitude access are one family
SCORER_FAMILIES = {'en': 'Exact PT', 'en_noamp': 'Exact PT', 'en_bandit_loo': 'MLE deflated PT', 'en_bandit_loo_goodturing': 'Good-Turing deflated PT',
                   'residual_norm': 'Residual norm', 'residual_norm_noamp': 'Residual norm',
                   'residual_norm_not_squared': 'Residual norm, not squared', 'residual_norm_not_squared_noamp': 'Residual norm, not squared'}
UCJ_STYLES = (('black', 'X'), ('dimgray', 'P'), ('saddlebrown', '*'))      # colour and marker of the first, second, third UCJ-SQD experiment drawn in a figure
ANGLES = {'en-csf': 'EN-CSF', 'mp2': 'MP2', 'en': 'EN', 'uniform': 'uniform'}      # pair-amplitude (angle) sources
LINESTYLES = ('-', '--', '-.')      # round counts ascending: solid, dashed, dash-dot; dotted lines are HCI and the dimension lines, and UCJ-SQD is solid black
# In a figure that holds sector-admission runs the line style tells the admission score instead of the round count (owner, 2026-10-16):
# dashed for the support residual norm, dotted for the two-state energy lowering, solid for every other selection (growth, all states)
ADMISSION_LINESTYLES = {'support_residual_norm': '--', 'two_state_energy_lowering': ':'}
CYCLE = (style.CB_BLUE, style.CB_VERMIL, style.CB_GREEN, style.CB_ORANGE, style.CB_PURPLE, style.CB_SKY, '#7f7f7f', 'black')
# The two headline figures (error against shots and against dimension): one colour and one marker per curve (owner, 2026-10-26). The
# headline in electric blue (a further round count or experiment in navy), the fixed-sector curve ([benchmark.fixed_sectors]) in purple,
# the headline with flat draws within each state ([benchmark.flat_draws_within_each_state]; owner, 2026-11-10) in green and dark green,
# the headline's sector admission with shots uniform over the active states ([benchmark.uniform_shots_over_active_states]; owner, 2026-11-12)
# in orange and brown, uniform shot allocation in red; UCJ-SQD stays black (UCJ_STYLES) and HCI keeps pink (HF seed) and grey (AF seed;
# owner, 2026-10-27). A headline coloured by seniority set (figures.colored_sets) keeps those colours.
HEADLINE_STYLES = {'headline': (('#1F51FF', 'o'), ('#0A2472', 'D')), 'fixed_sectors': (('#7B2CBF', 's'), ('#3C096C', 'P')),
                   'flat_draws_within_each_state': (('#00A651', 'v'), ('#00563F', 'p')),
                   'uniform_shots_over_active_states': (('#FF8C00', '>'), ('#8B4513', 'h')), 'uniform': (('#E3170A', '^'),)}


def file_prefix(study: Study) -> str:
    """``<molecule>_<orbitals>o<electrons>e`` (``n2_10o10e``, ``fe2s2_16o22e``), the start of every file name a report writes (owner,
    2026-10-25): the molecule is the first word of the study name, the orbitals and electrons are NORB and NELEC in the headers of the
    study's FCIDUMPs, which must all agree."""
    spaces = {active_space(path) for system in study.systems.values() for paths in system.frames.values() for path in paths}
    if len(spaces) != 1:
        raise ValueError(f'{study.name}: the FCIDUMPs span several active spaces {sorted(spaces)}; one report names one active space')
    (norb, nelec), = spaces
    return f'{study.name.split("_")[0].lower()}_{norb}o{nelec}e'


# Fixed sectors (every sector of the set from round 1) against expanding ones (sector growth or admission), in file names and panel titles
# (owner, 2026-10-25); the kinds come from ``analysis.sector_kinds``
SECTOR_KIND_TOKENS = {frozenset({'fixed'}): 'fixedsectors', frozenset({'expanding'}): 'expandingsectors',
                      frozenset({'fixed', 'expanding'}): 'fixed_and_expandingsectors'}
SECTOR_KIND_PHRASES = {frozenset({'fixed'}): 'fixed sectors', frozenset({'expanding'}): 'expanding sectors',
                       frozenset({'fixed', 'expanding'}): 'fixed and expanding sectors'}


def name_prefix(study: Study, kinds: Any = ()) -> str:
    """:func:`file_prefix` followed by the token of the sector kinds (``n2_10o10e_expandingsectors``), when there are kinds."""
    token = SECTOR_KIND_TOKENS.get(frozenset(kinds))
    return f'{file_prefix(study)}_{token}' if token else file_prefix(study)


def report_prefix(study: Study, data: pd.DataFrame, output: str | Path) -> str:
    """The prefix of a report's own files (csv/, tables, the text reports, the collected documents): its system and the sector kinds of its
    declared headline (``store.headline_selection``), else of every adaptive run. ``data``: the prepared runs (``analysis.prepare``)."""
    selection = headline_selection(output)
    return name_prefix(study, sector_kinds(restrict(data, selection) if selection else data, sector_kind_by_condition(data)))


def mark_sector_kinds(fig: Figure, study: Study, kinds: Any) -> None:
    """The sector kinds after the system name of every panel title that starts with one (``N$_2$ 1.10 Å, expanding sectors``); the rest of
    the title moves to a second line, so neighbouring panel titles do not run into each other."""
    phrase = SECTOR_KIND_PHRASES.get(frozenset(kinds))
    if not phrase:
        return
    names = sorted((system_title(study, s) for s in study.systems), key=len, reverse=True)
    for ax in fig.axes:
        text = ax.title.get_text()
        name = next((n for n in names if text.startswith(n)), None)
        if name is not None:
            rest = text[len(name):].lstrip(',: ')
            ax.title.set_text(f'{name}, {phrase}' + (f'\n{rest}' if rest else ''))


def prefixed(name: str, prefix: str) -> str:
    """``<folder>/<prefix>_<file>`` for a ``<folder>/<file>`` name (``prefix`` empty: unchanged)."""
    if not prefix:
        return name
    folder, _, file = name.rpartition('/')
    return f'{folder}/{prefix}_{file}' if folder else f'{prefix}_{file}'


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


# Exact PT as the headline figures name it (owner, 2026-10-25: "exact PT, no amplitude access" is too long there); the box says what it is
SHORT_SCORERS = {'en_noamp': 'PT', 'en': 'PT, amplitude access'}
SHORT_SCORER_NOTE = 'PT: exact PT shot allocation (Epstein-Nesbet score over each state\'s unseen determinants)'
# The two axes a headline figure's QSENSE curves differ in, defined once in its box (owner, 2026-11-10): how the shots are split over the
# states, and which determinants a state's shots land on
UNIFORM_ALLOCATION_NOTE = 'Uniform shot allocation: equal shots for every state, no rounds'
UNIFORM_OVER_ACTIVE_STATES_NOTE = ('Uniform over the active states: equal shots in each round for every state admitted so far, the '
                                   'sector admission as in the headline')
DRAW_LAW_NOTE = ('Draws within each state: $|c|^2$ (the state\'s own probabilities), or flat where the legend says so (probability 1/n for each '
                 'of the n determinants the state lists, whatever its amplitude)')


# The second, third, ... seniority set or round count of a figure that tells the curves of one scorer apart by it (owner, 2026-10-25 and 26: one colour
# each); none of them is uniform sampling's grey, UCJ-SQD's black or the HCI colours (purple, grey)
SPLIT_COLORS = (style.CB_VERMIL, style.CB_GREEN, style.CB_ORANGE, '#8c564b', style.CB_BLUE)
# One colour per experiment of the variants figure (benchmark), none of them the colours of UCJ-SQD, HCI or uniform sampling: the Wong colours,
# then distinct others, enough for the eleven arms of the end-to-end studies
VARIANT_COLORS = (style.CB_BLUE, style.CB_VERMIL, style.CB_GREEN, style.CB_ORANGE, style.CB_SKY, '#8c564b', '#7570b3', '#bcbd22', '#17becf',
                  '#882255', style.CB_YELLOW)       # wine, not a pink near the HCI colour


def split_colors(values: Any, first: str) -> dict[str, str]:
    """A colour per value (seniority set, round count), keyed by its text: the first keeps ``first`` (its scorer's colour), the others take
    :data:`SPLIT_COLORS` (skipping ``first``)."""
    others = [c for c in SPLIT_COLORS if c != first]
    return {str(v): first if i == 0 else others[(i - 1) % len(others)] for i, v in enumerate(values)}


def allocation_label(scorer: str, *, short: bool = False) -> str:
    """A run's scorer as legend text, named the shot allocation scorer so it is not read as the sector admission scorer (owner,
    2026-10-22); non-adaptive uniform sampling has none. ``short``: exact PT as ``PT`` (:data:`SHORT_SCORERS`, the headline figures)."""
    label = SHORT_SCORERS.get(scorer, scorer_style(scorer)[0]) if short else scorer_style(scorer)[0]
    return label if scorer == 'uniform' else f'shot allocation scorer: {label}'


def uniform_label(sensets: Any) -> str:
    """Non-adaptive uniform shot allocation (method ``uniform``: equal shots for every state) as legend text, naming the seniority sectors whose
    states it spreads its shots over (owner, 2026-10-22). Named for the allocation, not the draws within a state (owner, 2026-11-10)."""
    omega = seniority_set_text(sensets)
    return f'Uniform shot allocation over the states of {omega} (non-adaptive)' if omega else 'Uniform shot allocation over every state (non-adaptive)'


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
    'en_csf_angle_cap_magnitude': ('EN-CSF angle cap', {name: magnitude.label for name, magnitude in EN_CSF_ANGLE_CAP_MAGNITUDES.items()}),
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


def replicates_text(counts: Any, shots: Any = None) -> str | None:
    """``5 replicates`` (``1 replicate``), None when there is no count. Counts that differ between shot budgets are stated exactly, never as a
    range (owner, 2026-10-26): the most common, then the others at their budgets (``3 replicates (5 at 1e8)``; given ``shots``, aligned with
    ``counts``), or each value (``3 or 5 replicates``) without budgets."""
    if counts is None:
        return None
    counts = pd.Series(np.atleast_1d(counts)).reset_index(drop=True)
    good = counts.notna()
    if not good.any():
        return None
    values = counts[good].astype(int)
    noun = lambda n: 'replicate' if n == 1 else 'replicates'       # noqa: E731
    if values.nunique() == 1:
        return f'{values.iloc[0]} {noun(values.iloc[0])}'
    if shots is None or len(np.atleast_1d(shots)) != len(counts):
        return ' or '.join(str(v) for v in sorted(values.unique())) + ' replicates'
    budgets = pd.Series(np.atleast_1d(shots)).reset_index(drop=True)[good]
    if values.groupby(budgets).nunique().max() > 1:       # one budget, several counts (systems differ): no budget names them
        return ' or '.join(str(v) for v in sorted(values.unique())) + ' replicates'
    common = int(values.value_counts().sort_index().idxmax())
    others = [f'{v} at ' + '/'.join(f'{b:.0e}'.replace('e+0', 'e').replace('e+', 'e') for b in sorted(budgets[values == v].unique()))
              for v in sorted(values.unique()) if v != common]
    return f'{common} {noun(common)} ({"; ".join(others)})'


def seniority_set_text(sensets: Any) -> str | None:
    """The seniority set the rows share, as legend text (``$\\Omega \\in \\{0, 2, 4\\}$``); None when they share none."""
    values = list(dict.fromkeys(str(v) for v in np.atleast_1d(sensets) if v is not None and pd.notna(v)))
    return r'$\Omega \in \{' + ', '.join(values[0].split('-')) + r'\}$' if len(values) == 1 else None


def curve_label(base: str, frame: Any = None, *, angles: Any = None, rounds: Any = None, counts: Any = None) -> str:
    """A legend entry: ``base`` with its pair-amplitude (angle) source, adaptive rounds and replicates, e.g.
    ``MLE deflated PT, MP2 angles, 3 rounds, 5 replicates``. Each part is left out when there is no value (uniform sampling has no
    rounds), and the angle source when it is :data:`UNNAMED_ANGLES`; ``frame`` supplies the ``angles``, ``rounds`` and ``n`` columns
    that are not given."""
    shots = None
    if frame is not None:
        angles = frame['angles'] if angles is None and 'angles' in frame else angles
        rounds = frame['rounds'] if rounds is None and 'rounds' in frame else rounds
        shots = frame['shots'] if counts is None and 'n' in frame and 'shots' in frame else None
        counts = frame['n'] if counts is None and 'n' in frame else counts
    named = [a for a in np.atleast_1d(angles) if a != UNNAMED_ANGLES] if angles is not None else []
    parts = [base]
    for text in (values_text(named, 'angles'),
                 f'{values_text(np.atleast_1d(rounds))} rounds' if values_text(np.atleast_1d(rounds)) else None,
                 replicates_text(counts, shots)):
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


def set_font_scale(scale: float = DEFAULT_FONT_SCALE) -> None:
    """Every text size of the figures from one number (``[benchmark.figures] font_scale``; owner, 2026-10-26; ``figures.run`` sets it per
    study and restores the default): the sizes given explicitly (TITLE_SIZE, LEGEND_SIZE, REFERENCE_SIZE and :func:`text_size`) here, the
    style's own sizes (axis and tick labels, legends without a size) in :func:`grid`. The default draws what the figures drew before."""
    global FONT_SCALE, TITLE_SIZE, LEGEND_SIZE, REFERENCE_SIZE
    FONT_SCALE, TITLE_SIZE, LEGEND_SIZE = scale, 10 * scale, 9 * scale
    REFERENCE_SIZE = 0.75 * LEGEND_SIZE


def text_size(points: float) -> float:
    """A size fixed at the default scale (the box's 7 pt, small annotations) at the current one."""
    return points * FONT_SCALE / DEFAULT_FONT_SCALE


def grid(rows: int, cols: int, *, panel: tuple[float, float] = (4.0, 3.3), sharex: bool | str = False,
         sharey: bool | str = False) -> tuple[Figure, np.ndarray]:
    """A ``rows`` x ``cols`` grid of axes, always 2-D (``sharex``, ``sharey``: one scale for every panel, ``'col'`` per column), in the
    project style with its text sizes at the study's font scale (:func:`set_font_scale`)."""
    style.apply_style()
    if not _STYLE_BASE:        # the sizes at the default scale, once: the style does not reset every one of them (legend.title_fontsize)
        _STYLE_BASE.update({key: matplotlib.rcParams[key] for key in STYLE_SIZES
                            if isinstance(matplotlib.rcParams[key], (int, float)) and not isinstance(matplotlib.rcParams[key], bool)})
    matplotlib.rcParams.update({key: size * FONT_SCALE / DEFAULT_FONT_SCALE for key, size in _STYLE_BASE.items()})
    return plt.subplots(rows, cols, figsize=(panel[0] * cols, panel[1] * rows), squeeze=False,
                        layout='constrained', sharex=sharex, sharey=sharey)


def uncertainty(frame: Any, x: str, y: str) -> dict[str, Any]:
    """The error-bar arguments of :func:`curve` for ``y`` against ``x`` of a summary ``frame``: one standard deviation over the replicates, on
    an error axis (``y`` = ``error_mean``) from ``error_low`` to ``error_high`` (stats.figure_error_mean), on a geometric-mean axis that is
    not an error (``geom_mean``: the wall time) a factor ``geom_sd_factor`` either side, and on a dimension axis +/- ``std_dim``."""
    spread = frame['std_dim'] if 'std_dim' in frame else None
    if y == 'error_mean' and {'error_low', 'error_high'} <= set(frame):
        low, high = frame['error_low'], frame['error_high']
    elif y == 'geom_mean' and {'geom_mean', 'geom_sd_factor'} <= set(frame):
        factor = frame['geom_sd_factor'].fillna(1.0)
        low, high = frame['geom_mean'] / factor, frame['geom_mean'] * factor
    else:
        low = high = None
    return {'ylow': low, 'yhigh': high, 'yerr': spread if y == 'mean_dim' else None, 'xerr': spread if x == 'mean_dim' else None}


# no replicate points and no shaded bands (owner, 2026-11-23): the mean and its one-SD error bars
ERROR_BAR = dict(elinewidth=.8, capsize=2, capthick=.8)


def error_bars(ax: Axes, x: Any, y: Any, *, ylow: Any = None, yhigh: Any = None, yerr: Any = None, xlow: Any = None, xhigh: Any = None,
               xerr: Any = None, color: str | None = None, style: Mapping[str, Any] | None = None) -> None:
    """One standard deviation around each point (``x``, ``y``): vertically from ``ylow`` to ``yhigh`` or +/- ``yerr``, horizontally from
    ``xlow`` to ``xhigh`` or +/- ``xerr``; a bar end at or below zero stops at a thousandth of its point (log axes), a point without a spread
    has no bar. ``style``: the bars' style (:data:`ERROR_BAR` when absent; lighter bars for a curve of many close points)."""
    x, y = pd.to_numeric(pd.Series(x), errors='coerce').to_numpy(float), pd.to_numeric(pd.Series(y), errors='coerce').to_numpy(float)

    def values(v: Any) -> np.ndarray | None:
        return None if v is None else pd.to_numeric(pd.Series(v), errors='coerce').to_numpy(float)

    for centre, low, high, half, axis in ((y, values(ylow), values(yhigh), values(yerr), 'yerr'), (x, values(xlow), values(xhigh), values(xerr), 'xerr')):
        # a point with a bar: finite, and positive along the bar (a log axis); the other coordinate may be a level index (x = 0, 1, ...)
        good = np.isfinite(x) & np.isfinite(y) & (centre > 0) & ((y > 0) if axis == 'xerr' else True)
        if half is not None:
            low, high = centre - half, centre + half
        if low is None or high is None:
            continue
        ok = good & np.isfinite(low) & np.isfinite(high) & (high > low)
        if ok.any():
            below = centre[ok] - np.maximum(low[ok], centre[ok] * 1e-3)
            ax.errorbar(x[ok], y[ok], **{axis: [below, high[ok] - centre[ok]]}, fmt='none', ecolor=color, **(style or ERROR_BAR))


def curve(ax: Axes, x: Any, y: Any, *, ylow: Any = None, yhigh: Any = None, xerr: Any = None, yerr: Any = None, label: str | None = None,
          color: str | None = None, ls: str = '-', marker: str = 'o', hollow: bool = False, gid: str | None = None) -> None:
    """One curve on log-log axes; non-positive or non-finite points stay out of the plot. Error bars (:func:`error_bars`): ``ylow`` to
    ``yhigh`` and the additive half-widths ``xerr`` and ``yerr``. ``hollow``: open markers. ``gid``: :data:`REFERENCE` for a reference curve
    (HCI), whose legend entry may move into the panel (:func:`legend_below`)."""
    xv, yv = pd.to_numeric(pd.Series(x), errors='coerce').to_numpy(float), pd.to_numeric(pd.Series(y), errors='coerce').to_numpy(float)
    good = np.isfinite(xv) & np.isfinite(yv) & (xv > 0) & (yv > 0)
    order = np.argsort(xv[good])
    ax.plot(xv[good][order], yv[good][order], color=color, ls=ls, marker=marker, markersize=4, markerfacecolor='none' if hollow else None,
            label=label, gid=gid)
    error_bars(ax, np.where(good, xv, np.nan), yv, ylow=ylow, yhigh=yhigh, yerr=yerr, xerr=xerr, color=color)       # the drawn points only


# Reference lines (chemical accuracy, the dimension lines, the admission threshold, the number of UCSF states) are named on the line itself,
# never in a legend (owner, 2026-10-26; name_reference_lines). Reference curves (HCI) carry the same gid: they are data and keep their legend
# entry, which goes to a small legend inside the first panel when the legend below would be wider than the figure (legend_below)
REFERENCE = 'reference'


def reference_line(ax: Axes, value: float, label: str, *, vertical: bool, color: str = 'dimgray', ls: str = ':', lw: float = .9,
                   **options: Any) -> None:
    """A horizontal (``vertical``: vertical) reference line at ``value``, marked :data:`REFERENCE` and named ``label`` on the line itself
    (:func:`name_reference_lines` places the name once the figure is drawn); no legend entry."""
    line = (ax.axvline if vertical else ax.axhline)(value, color=color, ls=ls, lw=lw, label=f'_{label}', gid=REFERENCE, **options)
    line.reference_name, line.reference_value, line.reference_vertical = label, value, vertical


def _data_points(ax: Axes, step: float = 3.0) -> np.ndarray:
    """The display positions an axes' data occupies: the points of its curves and scatters, its line segments sampled every ``step`` display units."""
    points = []
    for line in ax.get_lines():
        if getattr(line, 'reference_name', None) or not line.get_visible() or line.get_transform() != ax.transData:
            continue
        xy = line.get_transform().transform(np.asarray(line.get_xydata(), float))
        xy = xy[np.isfinite(xy).all(axis=1)]
        points.append(xy)
        if line.get_linestyle() not in ('None', '', ' ', 'none') and len(xy) > 1:
            for (x0, y0), (x1, y1) in zip(xy[:-1], xy[1:]):
                n = int(min(max(np.hypot(x1 - x0, y1 - y0) / step, 2), 2000))
                points.append(np.column_stack([np.linspace(x0, x1, n), np.linspace(y0, y1, n)]))
    for collection in ax.collections:
        offsets = collection.get_offsets()
        if len(offsets) and collection.get_visible():
            points.append(collection.get_offset_transform().transform(np.asarray(offsets, float)))
    return np.vstack(points) if points else np.empty((0, 2))


def name_reference_lines(fig: Figure) -> None:
    """Write the name of every reference line (:func:`reference_line`) on the line, at the end or side where it covers the fewest data points,
    no other name, no other reference line and no legend (the candidates: either end and the middle of a horizontal line, above or below it;
    the top or bottom of a vertical line, on either side, along it). Call once the figure is complete (``figures.emit``)."""
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        lines = [line for line in ax.get_lines() if getattr(line, 'reference_name', None) and line.get_visible()]
        if not ax.get_visible() or not lines:
            continue
        points = _data_points(ax)
        frame = ax.get_window_extent(renderer)
        blocked = [text.get_window_extent(renderer) for text in ax.texts if text.get_visible()]
        if ax.get_legend() is not None:
            blocked.append(ax.get_legend().get_window_extent(renderer))
        positions = {id(line): ax.transData.transform((line.reference_value, line.reference_value)) for line in lines}
        for line in sorted(lines, key=lambda l: not l.reference_vertical):        # vertical names first: they have fewer places to go
            if line.reference_vertical:
                candidates = [dict(x=line.reference_value, y=y, va=va, ha=ha, dx=dx, dy=0, transform=blended_transform_factory(ax.transData, ax.transAxes),
                                   rotation=90) for y, va in ((.98, 'top'), (.02, 'bottom')) for ha, dx in (('right', -2), ('left', 2))]
            else:
                candidates = [dict(x=x, y=line.reference_value, va=va, ha=ha, dx=0, dy=dy, transform=blended_transform_factory(ax.transAxes, ax.transData),
                                   rotation=0) for x, ha in ((.98, 'right'), (.02, 'left'), (.5, 'center')) for va, dy in (('bottom', 1.5), ('top', -1.5))]
            best = None
            for rank, place in enumerate(candidates):
                text = ax.text(place['x'], place['y'], line.reference_name, ha=place['ha'], va=place['va'], rotation=place['rotation'],
                               fontsize=REFERENCE_SIZE, color=line.get_color(),
                               transform=offset_copy(place['transform'], fig=fig, x=place['dx'], y=place['dy'], units='points'),
                               bbox={'boxstyle': 'square,pad=0.1', 'facecolor': 'white', 'edgecolor': 'none', 'alpha': .7})
                text.set_in_layout(False)
                box = text.get_window_extent(renderer).padded(1)
                inside = (points[:, 0] >= box.x0) & (points[:, 0] <= box.x1) & (points[:, 1] >= box.y0) & (points[:, 1] <= box.y1)
                crossings = sum(1 for other in lines if other is not line and (
                    box.x0 <= positions[id(other)][0] <= box.x1 if other.reference_vertical else box.y0 <= positions[id(other)][1] <= box.y1))
                outside = not (frame.x0 <= box.x0 and box.x1 <= frame.x1 and frame.y0 <= box.y0 and box.y1 <= frame.y1)
                score = int(inside.sum()) + 1000 * sum(box.overlaps(b) for b in blocked) + 50 * crossings + 500 * outside + .01 * rank
                if best is None or score < best[0]:
                    if best is not None:
                        best[1].remove()
                    best = (score, text, box)
                else:
                    text.remove()
            blocked.append(best[2])


# A point label (gid POINT_LABEL: the HCI thresholds of the headline dimension figures) goes to one side of its point, above right first:
# (dx, dy) in points, and the alignment that keeps the text on that side (place_point_labels); the four corners, then the four sides
POINT_LABEL = 'point_label'
POINT_LABEL_PLACES = ((4, 3, 'left', 'bottom'), (4, -3, 'left', 'top'), (-4, 3, 'right', 'bottom'), (-4, -3, 'right', 'top'),
                      (5, 0, 'left', 'center'), (-5, 0, 'right', 'center'), (0, 5, 'center', 'bottom'), (0, -5, 'center', 'top'))


def place_point_labels(fig: Figure) -> None:
    """Move every point label (an annotation with gid :data:`POINT_LABEL`) to the place by its point (:data:`POINT_LABEL_PLACES`) where it
    covers the fewest data points (markers at their full size; a reference line it crosses counts two), no other text and stays inside its
    panel (owner, 2026-10-27: a threshold label of one HCI seed sat on the points of the other). Call once every curve is drawn and before
    the legends, which then avoid the labels."""
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        labels = [text for text in ax.texts if text.get_gid() == POINT_LABEL]
        if not ax.get_visible() or not labels:
            continue
        points = _data_points(ax)
        frame = ax.get_window_extent(renderer)
        blocked = [text.get_window_extent(renderer) for text in ax.texts if text.get_visible() and text.get_gid() != POINT_LABEL]
        references = [(line.reference_vertical, ax.transData.transform((line.reference_value, line.reference_value)))
                      for line in ax.get_lines() if getattr(line, 'reference_name', None) and line.get_visible()]
        for text in labels:
            best = None
            for rank, (dx, dy, ha, va) in enumerate(POINT_LABEL_PLACES):
                text.set(ha=ha, va=va)
                text.xyann = (dx, dy)
                box = text.get_window_extent(renderer)
                near = box.padded(2 * fig.dpi / 72)      # a marker centre within half a marker (curve: 4 pt) of the text covers it
                inside = (points[:, 0] >= near.x0) & (points[:, 0] <= near.x1) & (points[:, 1] >= near.y0) & (points[:, 1] <= near.y1)
                crossings = sum(box.x0 <= x <= box.x1 if vertical else box.y0 <= y <= box.y1 for vertical, (x, y) in references)
                outside = not (frame.x0 <= box.x0 and box.x1 <= frame.x1 and frame.y0 <= box.y0 and box.y1 <= frame.y1)
                score = int(inside.sum()) + 2 * crossings + 1000 * sum(box.overlaps(b) for b in blocked) + 500 * outside + .01 * rank
                if best is None or score < best[0]:
                    best = (score, (dx, dy, ha, va), box)
            dx, dy, ha, va = best[1]
            text.set(ha=ha, va=va)
            text.xyann = (dx, dy)
            blocked.append(best[2])


def loglog(ax: Axes, xlabel: str, ylabel: str, *, chem: float | None = None) -> None:
    """Log axes on the curves drawn so far. The x axis labels its decades; one that spans less than a decade (e.g. dimensions 2e4 to 6e4)
    keeps matplotlib's labels of the minor ticks, or it would have none."""
    ax.set(xscale='log', yscale='log', xlabel=xlabel, ylabel=ylabel)
    low, high = ax.get_xlim()
    if high > 10 * low:
        ax.xaxis.set_minor_formatter(NullFormatter())
    if chem:
        reference_line(ax, chem, 'Chemical accuracy', vertical=False)


def width_of(fig: Figure, artist: Any) -> float:
    """An artist's width on ``fig``, in display units (as ``fig.bbox.width``)."""
    return artist.get_window_extent(fig.canvas.get_renderer()).width


def text_width(fig: Figure, text: str, fontsize: float) -> float:
    """The width ``text`` takes on ``fig`` at ``fontsize``, in display units."""
    probe = fig.text(0, 0, text, fontsize=fontsize)
    width = width_of(fig, probe)
    probe.remove()
    return width


def break_points(text: str, after: str = '') -> list[str]:
    """``text`` cut at its spaces (only those right after a character of ``after``, when given), never inside ``$...$`` (mathtext)."""
    pieces, start, inside = [], 0, False
    for i, char in enumerate(text):
        if char == '$':
            inside = not inside
        elif char == ' ' and not inside and i and (not after or text[i - 1] in after):
            pieces.append(text[start:i])
            start = i + 1
    return [*pieces, text[start:]]


def fit_lines(fig: Figure, pieces: list[str], width: float, fontsize: float, joiner: str = ' ') -> list[str]:
    """``pieces`` joined with ``joiner`` into lines no wider than ``width`` (a piece wider by itself keeps a line of its own)."""
    lines: list[str] = []
    for piece in pieces:
        if lines and text_width(fig, lines[-1] + joiner + piece, fontsize) <= width:
            lines[-1] += joiner + piece
        else:
            lines.append(piece)
    return lines


def wrap_text(fig: Figure, text: str, width: float, fontsize: float, after: str = ';,') -> str:
    """``text`` on lines no wider than ``width``: broken at the spaces after its ``after`` characters (empty: at any space), a part still too
    wide at its other spaces too; never inside ``$...$``."""
    pieces = [part for piece in break_points(text, after)
              for part in (break_points(piece) if text_width(fig, piece, fontsize) > width else [piece])]
    return '\n'.join(fit_lines(fig, pieces, width, fontsize))


def covers_data(fig: Figure, ax: Axes, legend: Any) -> bool:
    """Whether ``legend``, inside ``ax``, hides data of ``ax`` (:func:`_data_points`: points, segments, scatters) or a point label, once the
    figure is laid out (reference lines, such as chemical accuracy and the dimension lines, may pass under it)."""
    fig.draw_without_rendering()
    box = legend.get_window_extent().padded(3)
    points = _data_points(ax)
    inside = (points[:, 0] >= box.x0) & (points[:, 0] <= box.x1) & (points[:, 1] >= box.y0) & (points[:, 1] <= box.y1)
    return bool(inside.any()) or any(text.get_visible() and text.get_window_extent().overlaps(box) for text in ax.texts)


def _top_level(text: str, token: str) -> int:
    """The first position of ``token`` in ``text`` outside brackets and ``$...$``, -1 when there is none."""
    depth, math = 0, False
    for i, char in enumerate(text):
        if char == '$':
            math = not math
        elif not math and char in '([{':
            depth += 1
        elif not math and char in ')]}':
            depth -= 1
        elif not math and depth == 0 and text.startswith(token, i):
            return i
    return -1


COMMA_NAMES = tuple(name for name in [*(label for label, _, _ in SCORERS.values()), *SHORT_SCORERS.values()] if ', ' in name)    # one part each


def continues_a_comma_name(before: str, part: str) -> bool:
    """Whether ``part`` is the next piece of a name of :data:`COMMA_NAMES` that ``before`` ends with the first pieces of: a name of three
    pieces stays whole too, and its first two alone (2026-11-24: "Residual norm, not squared, no amplitude access" lost "not squared" to the
    box and its curve read "Residual norm")."""
    for name in COMMA_NAMES:
        pieces = name.split(', ')
        if any(part == pieces[j] and before.endswith(', '.join(pieces[:j])) for j in range(1, len(pieces))):
            return True
    return False


def label_parts(label: str) -> list[tuple[str, str]]:
    """A legend entry cut at its top-level ``, `` and ``; `` (never inside brackets or ``$...$``, nor inside a scorer name such as
    ``Exact PT, no amplitude access``, :data:`COMMA_NAMES`): (the separator before, the part)."""
    parts: list[tuple[str, str]] = []
    separator = ''
    while True:
        cuts = [at for at in (_top_level(label, ', '), _top_level(label, '; ')) if at >= 0]
        part, rest = (label[:min(cuts)], label[min(cuts):]) if cuts else (label, '')
        if parts and separator == ', ' and continues_a_comma_name(parts[-1][1], part):
            parts[-1] = (parts[-1][0], parts[-1][1] + ', ' + part)
        else:
            parts.append((separator, part))
        if not rest:
            return parts
        separator, label = rest[:2], rest[2:]


def part_kind(part: str) -> str:
    """What a part of a legend entry states, so that parts of different entries can be compared: the name before its ``:`` or `` = ``
    (``shot allocation scorer``, ``reps``), ``# <noun>`` for a count (``3 rounds``, ``5 replicates``), the noun that ends it (``psi_0 angles``:
    ``angles``; ``HF seed``; ``CASSCF frame``), else the part itself."""
    for token in (': ', ' = '):
        at = _top_level(part, token)
        if at > 0:
            return part[:at].strip().lower()
    count = re.match(r'[\d.]+(?:[-\u2013][\d.]+)?\s+([A-Za-z]+)\b', part.strip())     # also '3 replicates (5 at 1e8)'
    if count:
        return '# ' + count[1].rstrip('s')
    words = re.sub(r'\s*\([^()]*\)$', '', part).split()
    if len(words) >= 2 and words[-1] in ('angles', 'seed', 'frame', 'sectors'):
        return words[-1]
    if words[:2] == ['split', 'spins']:
        return 'split spins'
    return part.strip()


LEGEND_KEEPS = ('shot allocation scorer',)          # owner, 2026-10-26: the shot allocation scorer always stays in the legend
REPLICATE_KINDS = ('# replicate', '# seed')          # replicate counts never stay: the box and the caption state them per curve


def shared_legend_parts(labels: list[str]) -> tuple[list[str], list[tuple[str, str, str]]]:
    """A legend names what tells its curves apart; what they share goes to the box above the figure (owner, 2026-10-26). A part of an entry
    (``label_parts``; never its first, which names the curve) moves when every entry stating its kind (``part_kind``) states the same, and
    every entry of the same family (the entries whose first part starts with the same word) states it: a part only some members of a family
    carry tells them apart and stays. The shot allocation scorer never moves (LEGEND_KEEPS); replicate and seed counts always do, each with the
    entry it came from (REPLICATE_KINDS). Returns the shortened entries and the moved parts as (for a count: the shortened entry; else the first
    part of the entries the part came from when those are all one curve kind, or empty; kind; text); nothing moves when two entries would then
    read the same (counts are kept first, then everything)."""
    split = [label_parts(label) for label in labels]
    heads = [parts[0][1] for parts in split]
    families = [head.split(' ', 1)[0].lower() for head in heads]
    stated: list[dict[str, str]] = []
    repeated: set[str] = set()
    for parts in split:
        kinds = [part_kind(text) for _, text in parts[1:]]
        repeated |= {kind for kind in kinds if kinds.count(kind) > 1}       # stated twice in one entry: not comparable
        stated.append(dict(zip(kinds, (text for _, text in parts[1:]))))
    moving: dict[str, list[int]] = {}
    counting: dict[str, list[int]] = {}
    for kind in dict.fromkeys(kind for kinds in stated for kind in kinds):
        having = [i for i, kinds in enumerate(stated) if kind in kinds]
        if kind in repeated or kind in LEGEND_KEEPS:
            continue
        if kind in REPLICATE_KINDS:
            counting[kind] = having
            continue
        if len({stated[i][kind] for i in having}) != 1:
            continue
        if any(families[i] in {families[j] for j in having} for i in range(len(labels)) if i not in having):
            continue
        moving[kind] = having

    def without(kinds: set[str]) -> list[str]:
        return [parts[0][1] + ''.join(separator + text for separator, text in parts[1:] if part_kind(text) not in kinds) for parts in split]
    shortened = without(set(moving) | set(counting))
    if len(set(shortened)) < len(shortened):          # two curves told apart only by their counts: keep the counts
        counting, shortened = {}, without(set(moving))
    if len(set(shortened)) < len(shortened) or not (moving or counting):
        return labels, []
    # a part one kind of curve carries is named after it (UCJ-SQD: reps = 3); one several kinds carry is stated plainly (shot allocation: ...)
    moved = [(heads[having[0]] if len({heads[i] for i in having}) == 1 and len(having) < len(labels) else '', kind, stated[having[0]][kind])
             for kind, having in moving.items()]
    moved += [(shortened[i], kind, stated[i][kind]) for kind, having in counting.items() for i in having]
    return shortened, moved


def legend_below(fig: Figure, axes: np.ndarray, *, columns: int = 3, min_columns: int = 1, title: str | None = None) -> None:
    """One legend under the whole figure, from the labelled artists of every axes, without repeats, naming only what tells its curves apart
    (:func:`shared_legend_parts`: the rest goes to the box; owner, 2026-10-26). It is no wider than the figure (owner,
    2026-10-25: the panel of a one-panel figure looked tiny in the paper). When it would be wider, the reference curves (:data:`REFERENCE`:
    HCI; reference lines have no legend entry) move to a small legend inside the first panel, if one fits there without hiding data
    (:func:`covers_data`); then the legend takes fewer columns, down to ``min_columns`` (owner, 2026-10-27: two under the N2 headline
    figures), and at the fewest breaks its long entries (in one column also the title) at their ``;`` and ``,``."""
    entries: dict[str, Any] = {}
    for ax in np.ravel(axes):
        for handle, label in zip(*ax.get_legend_handles_labels()):
            if not label.startswith('_'):
                entries.setdefault(label, handle)
    one_panel = sum(ax.get_visible() for ax in np.ravel(axes)) == 1
    size = ONE_PANEL_LEGEND_FACTOR * LEGEND_SIZE if one_panel else LEGEND_SIZE
    options = dict(loc='upper center', bbox_to_anchor=(0.5, 0.0), fontsize=size, frameon=False)

    def fitted(items: dict[str, Any]) -> tuple[Any, bool, int]:
        """The legend of ``items`` in as many columns as fit (at most ``columns``), whether it fits, and its column count; the fewest
        (``min_columns``) when none does."""
        fewest = max(1, min(min_columns, len(items)))
        for ncol in range(max(min(columns, len(items)), fewest), 0, -1):
            legend = fig.legend(list(items.values()), list(items), ncol=ncol, title=title, **options)
            if width_of(fig, legend) <= fig.bbox.width or ncol == fewest:
                return legend, width_of(fig, legend) <= fig.bbox.width, ncol
            legend.remove()

    if not entries:
        return
    labels, moved = shared_legend_parts(list(entries))      # what every curve shares goes to the box (figures.emit reads it from the figure)
    entries = dict(zip(labels, entries.values()))
    fig.shared_legend_parts = [*getattr(fig, 'shared_legend_parts', []), *moved]
    legend, fits, _ = fitted(entries)
    if fits:
        return
    legend.remove()
    is_reference = lambda handle: getattr(handle, 'get_gid', lambda: None)() == REFERENCE      # bars: a container
    references = {label: handle for label, handle in entries.items() if is_reference(handle)}
    if references:
        panel = next(ax for ax in np.ravel(axes) if ax.get_visible())
        inner = panel.legend(list(references.values()), [wrap_text(fig, label, .45 * panel.bbox.width, REFERENCE_SIZE) for label in references],
                             loc='best', fontsize=REFERENCE_SIZE, framealpha=.85)
        if covers_data(fig, panel, inner):
            inner.remove()
        else:
            entries = {label: handle for label, handle in entries.items() if label not in references}
    if not entries:
        return
    legend, fits, ncol = fitted(entries)
    if fits:
        return
    legend.remove()
    for k in range(1, 11) if ncol > 1 else ():      # min_columns: break the entries to fit that many columns, narrower until the legend fits
        room = .9 ** k * fig.bbox.width / ncol
        legend = fig.legend(list(entries.values()), [wrap_text(fig, label, room, size) for label in entries], ncol=ncol, title=title, **options)
        if width_of(fig, legend) <= fig.bbox.width:
            return
        legend.remove()
    legend = fig.legend(list(entries.values()), list(entries), ncol=1, title=title, **options)
    room = fig.bbox.width - (width_of(fig, legend) - max(width_of(fig, t) for t in [*legend.get_texts(), legend.get_title()]))   # less handles, padding
    legend.remove()
    wrap = lambda text: wrap_text(fig, text, room, size) if text else text
    fig.legend(list(entries.values()), [wrap(label) for label in entries], ncol=1, title=wrap(title), **options)


def fixed_box(fig: Figure, lines: list[str]) -> None:
    """A small box above the top-right corner of the figure listing the conditions held fixed (outside the axes, so it covers nothing), its
    `` | ``-joined items packed into lines no wider than the figure (an item wider by itself is broken at its spaces)."""
    if not lines:
        return
    room, size = .95 * fig.bbox.width, text_size(7)
    items = [part for line in lines for item in line.split(' | ')
             for part in (wrap_text(fig, item, room, size, after='').split('\n') if text_width(fig, item, size) > room else [item])]
    fig.text(1.0, 1.0, '\n'.join(fit_lines(fig, items, room, size, ' | ')), ha='right', va='bottom', fontsize=size, linespacing=1.2,
             transform=fig.transFigure, bbox={'boxstyle': 'round,pad=0.35', 'facecolor': 'white', 'edgecolor': '0.6', 'linewidth': 0.6})


def subtitle(fig: Figure, text: str) -> None:
    """A line or two above the panels and below the box saying what a figure divides by what (owner, 2026-11-24: "figures with ratios should
    have a clear subtitle explaining what the numerator and denominators are"), each line wrapped to the figure width."""
    size, room = .8 * TITLE_SIZE, .95 * fig.bbox.width
    lines = [wrap_text(fig, line, room, size, after='') if text_width(fig, line, size) > room else line for line in text.split('\n')]
    fig.suptitle('\n'.join(lines), fontsize=size)


def hide_unused(axes: np.ndarray, used: int) -> None:
    for ax in np.ravel(axes)[used:]:
        ax.set_visible(False)

