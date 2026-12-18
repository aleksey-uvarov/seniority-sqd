"""Plot primitives every figure uses: scorer and curve styles, legend text, file names, panel grids, curves, reference lines, legends
and the box of fixed conditions. The text sizes follow the study's font scale (:func:`set_font_scale`)."""
from __future__ import annotations
import itertools
from collections.abc import Callable, Collection, Iterable, Mapping, Sequence
from pathlib import Path
from typing import Any
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.artist import Artist
from matplotlib.axes import Axes
from matplotlib.collections import PolyCollection
from matplotlib.figure import Figure
from matplotlib.text import Text
from matplotlib.legend import Legend
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter
from matplotlib.transforms import Bbox, blended_transform_factory, offset_copy
from numpy.typing import ArrayLike
from en_csf_angle_options import (EN_CSF_ANGLE_CAP_MAGNITUDES, EN_CSF_ANGLE_CAP_RULES, EN_CSF_ANGLE_DONOR_SOURCES, EN_CSF_ANGLE_REFERENCES,
                                  en_csf_angle_method)
from notebooks import plot_style as style
from . import spin_tags
from .analysis import restrict, sector_kind_by_condition, sector_kinds
from .config import Study
from .registry import KNOBS
from .seniority import active_space
from .store import headline_selection

DEFAULT_FONT_SCALE = 1.15      # titles and legends relative to 10 and 9 pt; a study's [benchmark.figures] font_scale replaces it
FONT_SCALE = DEFAULT_FONT_SCALE
TITLE_SIZE = 10 * FONT_SCALE
LEGEND_SIZE = 9 * FONT_SCALE
REFERENCE_SIZE = 0.75 * LEGEND_SIZE      # the names on reference lines and the reference curves' legend inside a panel
ONE_PANEL_LEGEND_FACTOR = 0.8      # the legend under a one-panel figure is 20 % smaller
STYLE_SIZES = ('font.size', 'axes.titlesize', 'axes.labelsize', 'xtick.labelsize', 'ytick.labelsize', 'legend.fontsize',
               'legend.title_fontsize')
_STYLE_BASE: dict[str, float] = {}       # STYLE_SIZES at the default scale, read once by grid(); every scaling starts from these
matplotlib.rcParams.update({'axes.labelsize': 10 * FONT_SCALE, 'axes.titlesize': 12 * FONT_SCALE,
                            'legend.fontsize': 10 * FONT_SCALE, 'legend.title_fontsize': 10 * FONT_SCALE})

BARE = ('system', 'frame', 'condition', 'group', 'method')   # named by their value alone
# The headline's angle source, which legend entries leave unnamed because the box states it; figures.run sets it.
UNNAMED_ANGLES: str | None = None

# label, colour and marker of each scorer (Wong palette), the same in every figure
SCORERS: dict[str, tuple[str, str, str]] = {
    'uniform': ('Uniform shot allocation', '#7f7f7f', 'o'),
    'en': ('PT, amplitude access', style.CB_BLUE, 's'),
    'en_noamp': ('PT, no amplitude access', style.CB_SKY, 'D'),
    'en_bandit_loo': ('MLE deflated PT', style.CB_GREEN, '^'),
    'en_bandit_loo_goodturing': ('Good-Turing deflated PT', style.CB_ORANGE, 'v'),
    'en_bandit_block': ('Block leave-out', style.CB_VERMIL, 'd'),
    'uniform_sectors': ('Uniform over the active states', '#CC79A7', 'P'),
    'residual_norm': ('Squared residual norm, amplitude access', style.CB_YELLOW, '<'),
    'residual_norm_noamp': ('Squared residual norm, no amplitude access', style.CB_YELLOW, '>'),
    # the square root of the residual norm: the same order of the states, other shares of a round
    # owner, 2026-12-03: the not-squared residual norm is plainly "Residual norm"; "not squared" only against the squared one
    'residual_norm_not_squared': ('Residual norm, amplitude access', '#8c564b', 'h'),
    'residual_norm_not_squared_noamp': ('Residual norm, no amplitude access', '#8c564b', 'p'),
}
# the families of [benchmark.figures] by_scorer; exact PT with and without amplitude access are one
SCORER_FAMILIES = {'en': 'Exact PT', 'en_noamp': 'Exact PT', 'en_bandit_loo': 'MLE deflated PT',
                   'en_bandit_loo_goodturing': 'Good-Turing deflated PT',
                   'residual_norm': 'Squared residual norm', 'residual_norm_noamp': 'Squared residual norm',
                   'residual_norm_not_squared': 'Residual norm', 'residual_norm_not_squared_noamp': 'Residual norm'}
# The markers of the benchmark and ablation figures: no two curves of a figure share a shape, and the star (the energy after the orbital
# rotation) is nothing else's (owner, 2026-11-27). Baselines: s D ^ v; HCI: P X (4 3 for a third and fourth curve); the headline: o >; the other
# ablation arms reuse P X and 4 3 (no HCI in the ablations): p 4 < 3 P X x 2. Round shapes (o 8 h H) are not told apart at this size: one o only.
MARKER_SIZE = 6.0                                       # points; the largest regular marker of these figures
AFTER_ROTATION_MARKER = '*'                             # the energy after the orbital rotation, and nothing else
AFTER_ROTATION_MARKER_SIZE = 1.1 * MARKER_SIZE          # 10 % larger than the largest regular marker
HCI_MARKERS = ('P', 'X', '4', '3')                      # one per HCI curve of a figure (seed, frame, spin), in drawing order
UCJ_STYLES = (('black', 's'), ('dimgray', 'D'), ('saddlebrown', '^'))      # colour and marker of a figure's first, second, third UCJ-SQD experiment
ANGLES = {'en-csf': 'EN-CSF', 'mp2': 'MP2', 'en': 'EN', 'uniform': 'uniform'}      # pair-amplitude (angle) sources
LINESTYLES = ('-', '--', '-.')      # round counts ascending; dotted is kept for HCI and the dimension lines
# the line style by admission score in a figure of sector-admission runs; solid for every other selection
ADMISSION_LINESTYLES = {'support_residual_norm': '--', 'two_state_energy_lowering': ':'}
CYCLE = (style.CB_BLUE, style.CB_VERMIL, style.CB_GREEN, style.CB_ORANGE, style.CB_PURPLE, style.CB_SKY, '#7f7f7f', 'black')
# (colour, marker) of each curve of the two headline figures, by role, then by round count; UCJ-SQD and HCI keep their own.
# A marker shape belongs to one (role, round count) pair here and to no baseline or HCI curve (plots.BASELINE_MARKERS, HCI_MARKERS).
HEADLINE_STYLES = {'headline': (('#1F51FF', 'o'), ('#0A2472', '>')), 'fixed_sectors': (('#7B2CBF', 'p'), ('#3C096C', '4')),
                   'flat_draws_within_each_state': (('#00A651', '<'), ('#00563F', '3')),
                   'uniform_shots_over_active_states': (('#FF8C00', 'P'), ('#8B4513', 'X')), 'uniform': (('#E3170A', 'x'),),
                   'flat_draws_with_adaptive_admission': (('#8C564B', '2'),),      # brown: the green above is the random-CR baseline's here
                   'winner_takes_it_all': (('#E6A100', 'H'),)}      # the highest-scored state alone gets b (owner, 2026-12-03)


def file_prefix(study: Study) -> str:
    """``<molecule>_<orbitals>o<electrons>e`` (``n2_10o10e``), the start of every file name: the study name's first word, the
    FCIDUMPs' NORB and NELEC."""
    spaces = {active_space(path) for system in study.systems.values() for paths in system.frames.values() for path in paths}
    if len(spaces) != 1:
        raise ValueError(f'{study.name}: the FCIDUMPs span several active spaces {sorted(spaces)}; one report names one active space')
    (norb, nelec), = spaces
    return f'{study.name.split("_")[0].lower()}_{norb}o{nelec}e'


# fixed sectors against expanding ones (growth or admission) as file-name tokens and title phrases; the kinds: analysis.sector_kinds
SECTOR_KIND_TOKENS = {frozenset({'fixed'}): 'fixedsectors', frozenset({'expanding'}): 'expandingsectors',
                      frozenset({'fixed', 'expanding'}): 'fixed_and_expandingsectors'}
SECTOR_KIND_PHRASES = {frozenset({'fixed'}): 'fixed sectors', frozenset({'expanding'}): 'expanding sectors',
                       frozenset({'fixed', 'expanding'}): 'fixed and expanding sectors'}


def name_prefix(study: Study, kinds: Iterable[str] = ()) -> str:
    """:func:`file_prefix` and the token of the sector kinds, when there are any (``n2_10o10e_expandingsectors``)."""
    token = SECTOR_KIND_TOKENS.get(frozenset(kinds))
    return f'{file_prefix(study)}_{token}' if token else file_prefix(study)


def report_prefix(study: Study, data: pd.DataFrame, output: str | Path) -> str:
    """The prefix of a report's own files: the system and the sector kinds of the declared headline, else of every adaptive run.
    ``data``: the prepared runs (``analysis.prepare``)."""
    selection = headline_selection(output)
    return name_prefix(study, sector_kinds(restrict(data, selection) if selection else data, sector_kind_by_condition(data)))


def mark_sector_kinds(fig: Figure, study: Study, kinds: Iterable[str]) -> None:
    """Append the sector kinds to each panel title that starts with a system name; the rest of that title moves to a second line."""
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
    """A name joined from an identity's set fields: knobs as their registry token (``sen0-2-4-6``), BARE columns by value, others as
    ``<column>-<value>``."""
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
    """The angle sources and bandit windows of ``frame``'s rows as file-name tokens (``en_csf``, ``W1``), from their columns or the experiment
    names."""
    if frame is None or not len(frame):
        return []
    names = [str(v) for c in ('condition', 'experiment') if c in frame for v in frame[c].dropna().unique()]
    angles = _angle_sources(frame, names)
    windows = _bandit_windows(frame)
    return [a.replace('-', '_') for a in ANGLES if a in angles] + [f'W{w}' for w in sorted(windows)]


def _angle_sources(frame: pd.DataFrame, names: list[str]) -> set[str]:
    """The angle sources of ``frame``'s rows: its ``angles`` column, else those its experiment ``names`` mention."""
    if 'angles' in frame:
        return set(frame['angles'].dropna().astype(str))
    return {a for n in names for a in re.findall(r'angles-(en-csf|mp2)', n)} | {a for n in names for a, label in
            (('en-csf', 'EN-CSF angles'), ('mp2', 'MP2 angles')) if label in n}


def _bandit_windows(frame: pd.DataFrame) -> set[int]:
    """The bandit windows of ``frame``'s rows: its ``window`` column, else the windows its bandit experiments' names carry."""
    if 'window' in frame:
        return {int(w) for w in frame['window'].dropna()}
    # an experiment name carries its window for every method; only the bandit scorers have one
    kind = next((c for c in ('scorer', 'method') if c in frame), None)
    rows = frame[frame[kind].astype(str).str.startswith('en_bandit')] if kind else frame
    return {int(w) for n in rows.get('condition', pd.Series(dtype=str)).dropna().astype(str).unique() for w in re.findall(r'_window(\d+)', n)}


def tagged(name: str, frame: pd.DataFrame | None) -> str:
    """``name`` with the :func:`name_tokens` of ``frame`` it does not carry yet appended (``ablation_x`` -> ``ablation_x_en_csf_W1``)."""
    base = Path(name).name
    return '_'.join([name, *(t for t in name_tokens(frame) if not re.search(rf'(^|_){t}(_|$)', base))])


def scorer_style(scorer: str) -> tuple[str, str, str]:
    """(label, colour, marker) of a scorer; an unknown one is drawn in black circles under its own name."""
    return SCORERS.get(scorer, (str(scorer), 'black', 'o'))


# exact PT as the headline figures name it; the box says what it is
SHORT_SCORERS = {'en_noamp': 'PT', 'en': 'PT, amplitude access'}
SHORT_SCORER_NOTE = 'PT: exact PT shot allocation (Epstein-Nesbet score over each state\'s unseen determinants)'
# the two axes the headline's QSENSE curves differ in, defined once in the box: shots over the states, draws within a state
UNIFORM_ALLOCATION_NOTE = 'Uniform shot allocation: equal shots for every state, no rounds'
UNIFORM_OVER_ACTIVE_STATES_NOTE = ('Uniform over the active states: equal shots in each round for every state admitted so far, the '
                                   'sector admission as in the headline')
DRAW_LAW_NOTE = ('Draws within each state: $|c|^2$ (the state\'s own probabilities), or flat where the legend says so (probability 1/n for each '
                 'of the n determinants the state lists, whatever its amplitude)')


# the second, third, ... seniority set or round count of one scorer's curves; none is uniform's grey, UCJ-SQD's black or an HCI colour
SPLIT_COLORS = (style.CB_VERMIL, style.CB_GREEN, style.CB_ORANGE, '#8c564b', style.CB_BLUE)
# one colour per experiment of the variants figure, none of UCJ-SQD, HCI or uniform; enough for the eleven arms of the end-to-end studies
VARIANT_COLORS = (style.CB_BLUE, style.CB_VERMIL, style.CB_GREEN, style.CB_ORANGE, style.CB_SKY, '#8c564b', '#7570b3', '#bcbd22', '#17becf',
                  '#882255', style.CB_YELLOW)       # wine, not a pink near the HCI colour


def split_colors(values: Iterable[Any], first: str) -> dict[str, str]:
    """A colour per value, keyed by its text: the first keeps ``first`` (its scorer's), the others cycle through SPLIT_COLORS without it."""
    others = [c for c in SPLIT_COLORS if c != first]
    return {str(v): first if i == 0 else others[(i - 1) % len(others)] for i, v in enumerate(values)}


def allocation_label(scorer: str, *, short: bool = False) -> str:
    """A run's scorer as legend text, named the shot allocation scorer, not the admission one. ``short``: exact PT as ``PT``."""
    label = SHORT_SCORERS.get(scorer, scorer_style(scorer)[0]) if short else scorer_style(scorer)[0]
    return label if scorer == 'uniform' else f'shot allocation scorer: {label}'


def uniform_label(sensets: ArrayLike | None) -> str:
    """Non-adaptive uniform shot allocation as legend text, naming the seniority sectors whose states share the shots."""
    omega = seniority_set_text(sensets)
    return (f'Uniform shot allocation over the states of {omega} (non-adaptive)' if omega
            else 'Uniform shot allocation over every state (non-adaptive)')


def admission_linestyle(admission_scorer: str | float | None) -> str:
    """The line style of a curve whose runs used ``admission_scorer``; solid when it is missing (no admission)."""
    return ADMISSION_LINESTYLES.get(admission_scorer, '-') if isinstance(admission_scorer, str) else '-'


def selection_admission_scorer(selection: Any) -> str | None:
    """The admission scorer of a ``sector_selection`` level (``<scorer>_<threshold>``), or None for growth and all states."""
    return next((name for name in ADMISSION_LINESTYLES if str(selection).startswith(f'{name}_')), None)


# derived analysis columns (analysis.prepare): knob -> (title, {level: legend text})
DERIVED_FACTORS: dict[str, tuple[str, dict[Any, str]]] = {
    'gradual_sector_growth': ('gradual sector growth', {False: 'no sector growth (all sectors from round 1)',
                                                        True: 'gradual sector growth (initial sectors, then wider)'}),
    'round1_share': ('round-1 share', {'none': 'no sector growth', 'even': 'even split (1/R of the budget in round 1)',
                                       '0.1': '10 % of the budget in round 1',
                                       '0.3333': '1/3 of the budget in round 1', '1/3': '1/3 of the budget in round 1',
                                       '0.25': '25 % of the budget in round 1'}),
    'uniform_budget_share': ('uniform share of the budget', {}),
    'round1_budget_share': ('share of the budget in round 1', {}),
    'sector_selection': ('sector selection',
                         {'all_states': 'all states from round 1', 'growth': 'sector growth'}),     # admission levels: level_label
    'angle_reference': ('en-csf angle reference', {name: option.label for name, option in EN_CSF_ANGLE_REFERENCES.items()}),
    'angle_donor_source': ('en-csf donor source', {'none': 'none (fixed angles)',
                                                    **{name: option.label for name, option in EN_CSF_ANGLE_DONOR_SOURCES.items()}}),
    'angle_method': ('en-csf angles', {en_csf_angle_method(name, rule): f'{option.label}, {rule_label}'
                                       for name, option in EN_CSF_ANGLE_REFERENCES.items()
                                       for rule, rule_label in EN_CSF_ANGLE_CAP_RULES.items()}),
    'en_csf_angle_cap_magnitude': ('EN-CSF angle cap', {name: magnitude.label for name, magnitude in EN_CSF_ANGLE_CAP_MAGNITUDES.items()}),
}


# the admission scorer of a sector_selection level <scorer>_<threshold> -> (its legend name, the unit of the threshold); the residual
# norm's threshold is written as epsilon_2 in Ha on the norm itself (owner, 2026-11-25), never in Ha^2
ADMISSION_SCORER_TEXT = {'two_state_energy_lowering': ('two-state lowering D_2state', 'Ha')}


def power_of_ten(value: float) -> str:
    """``10^{-3}`` for 1e-3, ``3.2 \\times 10^{-4}`` for 3.2e-4 (math, without the dollars)."""
    exponent = int(np.floor(np.log10(abs(value))))
    mantissa = value / 10 ** exponent
    return f'10^{{{exponent}}}' if np.isclose(mantissa, 1) else f'{mantissa:g} \\times 10^{{{exponent}}}'


def admission_threshold_text(threshold_ha2: float) -> str:
    """A D_res threshold (Ha^2, as the runs record it) as the texts write it: ``$\\epsilon_2 = 10^{-3}$ Ha``, its root to two figures."""
    return f'$\\epsilon_2 = {power_of_ten(float(f"{np.sqrt(threshold_ha2):.2g}"))}$ Ha'


def level_label(value: Any, factor: str | None = None) -> str:
    """A factor level as legend text. Scorer names apply only to levels of the scorer factor: ``en`` is also an angle source."""
    admission = selection_admission_scorer(value) if factor == 'sector_selection' else None
    if admission == 'support_residual_norm':
        return f'sector admission {admission_threshold_text(float(str(value)[len(admission) + 1:]))}'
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


def values_text(values: Iterable[Any], factor: str | None = None) -> str | None:
    """The distinct non-missing values of a column as one text (``3/9``), None when there are none."""
    unique = list(dict.fromkeys(v for v in values if pd.notna(v)))
    return '/'.join(level_label(v, factor) for v in unique) or None


def replicates_text(counts: ArrayLike | None, shots: ArrayLike | None = None) -> str | None:
    """``5 replicates``, None without a count; counts that differ are stated exactly, never as a range (``3 replicates (5 at 1e8)``).
    ``shots``: the budget of each count, aligned with ``counts``."""
    if counts is None:
        return None
    counts = pd.Series(np.atleast_1d(counts)).reset_index(drop=True)
    good = counts.notna()
    if not good.any():
        return None
    values = counts[good].astype(int)
    if values.nunique() == 1:
        return f'{values.iloc[0]} {_replicate_noun(values.iloc[0])}'
    each_count = ' or '.join(str(v) for v in sorted(values.unique())) + ' replicates'
    if shots is None or len(np.atleast_1d(shots)) != len(counts):
        return each_count
    budgets = pd.Series(np.atleast_1d(shots)).reset_index(drop=True)[good]
    if values.groupby(budgets).nunique().max() > 1:       # one budget, several counts (systems differ): no budget names them
        return each_count
    common = int(values.value_counts().sort_index().idxmax())
    others = [f'{v} at ' + '/'.join(shots_text(b) for b in sorted(budgets[values == v].unique()))
              for v in sorted(values.unique()) if v != common]
    return f'{common} {_replicate_noun(common)} ({"; ".join(others)})'


def _replicate_noun(count: int) -> str:
    """``replicate`` for one, else ``replicates``."""
    return 'replicate' if count == 1 else 'replicates'


def shots_text(shots: float) -> str:
    """A shot budget in caption text: ``1e6``."""
    return f'{shots:.0e}'.replace('e+0', 'e').replace('e+', 'e')


def seniority_set_text(sensets: ArrayLike | None) -> str | None:
    """The seniority set the rows share, as legend text (``$\\Omega \\in \\{0, 2, 4\\}$``); None when they share none."""
    values = list(dict.fromkeys(str(v) for v in np.atleast_1d(sensets) if v is not None and pd.notna(v)))
    return r'$\Omega \in \{' + ', '.join(values[0].split('-')) + r'\}$' if len(values) == 1 else None


def curve_label(base: str, frame: pd.DataFrame | None = None, *, angles: ArrayLike | None = None, rounds: ArrayLike | None = None,
                counts: ArrayLike | None = None) -> str:
    """A legend entry: ``base``, then its angle source unless it is UNNAMED_ANGLES, its rounds and replicates, each when it has a value.
    ``frame``: its ``angles``, ``rounds``, ``n`` and ``shots`` columns fill the arguments not given."""
    shots = None
    if frame is not None:
        angles = frame['angles'] if angles is None and 'angles' in frame else angles
        rounds = frame['rounds'] if rounds is None and 'rounds' in frame else rounds
        shots = frame['shots'] if counts is None and 'n' in frame and 'shots' in frame else None
        counts = frame['n'] if counts is None and 'n' in frame else counts
    named = [a for a in np.atleast_1d(angles) if a != UNNAMED_ANGLES] if angles is not None else []
    rounds_text = values_text(np.atleast_1d(rounds))
    parts = [base]
    for text in (values_text(named, 'angles'), f'{rounds_text} rounds' if rounds_text else None, replicates_text(counts, shots)):
        if text:
            parts.append(text)
    return ', '.join(parts)


def knobs_text(row: pd.Series, columns: list[str], title: Callable[[str], str] | None = None) -> str:
    """``, initial sectors 0, round-1 share 0.1``: the set knobs of ``row`` among ``columns``, as a label suffix.
    ``title`` names a column: :func:`knob_title` by default (possibly TeX), ``str`` for text a table escapes."""
    return ''.join(f', {(title or knob_title)(c)} {level_label(row[c], c)}' for c in columns if pd.notna(row[c]))


def knob_title(name: str) -> str:
    """A column's legend name: the shot allocation scorer, a derived factor's title, a knob's registry label, else the column."""
    if name in ('method', 'scorer'):
        return 'shot allocation scorer'
    if name in DERIVED_FACTORS:
        return DERIVED_FACTORS[name][0]
    return KNOBS[name].label if name in KNOBS else name


def system_title(study: Study, system: str) -> str:
    """A system's label as plain text (the TOML labels are written for LaTeX)."""
    return study.systems[system].label.replace('\\AA{}', 'Å').replace('\\AA', 'Å').replace('--', '–')


def drop_system_names(fig: Figure, study: Study) -> None:
    """Caption variants (owner, 2026-12-11): a panel title loses the system's name; an N$_2$ title keeps the bond distance alone ("1.10 Å"), a
    [2Fe-2S] title is left with what follows its name, if anything."""
    names = {system_title(study, system): system for system in study.systems}
    titles = [title for ax in fig.axes for title in (ax.title, ax._left_title, ax._right_title)] + ([fig._suptitle] if fig._suptitle is not None else [])
    for title in titles:
        text = title.get_text()
        for name in names:
            if name in text:
                text = text.replace(name, name.removeprefix('N$_2$ ') if name.startswith('N$_2$ ') else '')
        title.set_text(text.strip(' ,:;\n'))


def _overlap(boxes: list[Bbox]) -> bool:
    """Whether any two boxes overlap."""
    return any(a.overlaps(b) for k, a in enumerate(boxes) for b in boxes[k + 1:])


def _shrink_until_apart(fig: Figure, texts: list[Text], drawn: bool = False) -> bool:
    """Shrink the font of ``texts`` together, by a tenth of its size at a time to 60 %, until none of them overlaps another.
    ``drawn``: the figure is drawn as it stands, so the check at full size needs no draw. Returns whether it is drawn as it stands."""
    texts = [t for t in texts if t.get_visible() and t.get_text()]
    if not texts:
        return drawn
    sizes = [t.get_fontsize() for t in texts]
    for factor in (1.0, .9, .8, .7, .6):
        if factor < 1.0 or not drawn:
            for text, size in zip(texts, sizes):
                text.set_fontsize(size * factor)
            fig.draw_without_rendering()
        renderer = fig.canvas.get_renderer()
        if not _overlap([t.get_window_extent(renderer).padded(1.0) for t in texts]):
            break
    return True


def fit_colliding_texts(fig: Figure) -> None:
    """Titles, axis labels and the major tick labels of an axis that overlap each other shrink (to 60 % at most); a tick label still overlapping
    a kept one is hidden, minor labels first (major labels, then minor ones, each left to right or bottom to top).
    A draw only after a font change: every pass ends on the figure drawn as it stands (owner, 2026-12-10: redundant draws)."""
    axes = [ax for ax in fig.findobj(lambda a: hasattr(a, 'xaxis') and hasattr(a, 'yaxis')) if ax.get_visible()]      # panels, insets, secondary axes
    drawn = False
    for kind in ('title', 'xaxis', 'yaxis'):
        drawn = _shrink_until_apart(fig, [ax.title if kind == 'title' else getattr(ax, kind).label for ax in axes], drawn)
    if not drawn:
        fig.draw_without_rendering()
    for ax in axes:
        for axis in (ax.xaxis, ax.yaxis):
            majors = [t.label1 for t in axis.get_major_ticks() if t.label1.get_visible() and t.label1.get_text()
                      and min(axis.get_view_interval()) <= t.get_loc() <= max(axis.get_view_interval())]
            renderer = fig.canvas.get_renderer()
            if _overlap([t.get_window_extent(renderer).padded(1.0) for t in majors]):
                _shrink_until_apart(fig, majors, drawn=True)
    renderer = fig.canvas.get_renderer()
    for ax in axes:
        for axis in (ax.xaxis, ax.yaxis):
            low, high = sorted(axis.get_view_interval())
            kept: list[Bbox] = []
            for minor in (False, True):
                ticks = axis.get_minor_ticks() if minor else axis.get_major_ticks()
                for tick in sorted(ticks, key=lambda t: t.get_loc()):
                    label = tick.label1
                    if not label.get_visible() or not label.get_text() or not low <= tick.get_loc() <= high:
                        continue
                    box = label.get_window_extent(renderer).padded(1.5)
                    if any(box.overlaps(other) for other in kept):
                        label.set_visible(False)
                    else:
                        kept.append(box)


def save(fig: Figure, path: str | Path) -> None:
    """Write ``<path>.png`` and ``<path>.pdf`` and close the figure; a decimal point in a system name is not an extension.
    Texts that overlap another shrink or hide first."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fit_colliding_texts(fig)
    for suffix in ('.png', '.pdf'):
        fig.savefig(path.parent / (path.name + suffix), bbox_inches='tight')
    plt.close(fig)


def set_font_scale(scale: float = DEFAULT_FONT_SCALE) -> None:
    """Set the explicit text sizes from one scale (``[benchmark.figures] font_scale``); :func:`grid` scales the style's own sizes."""
    global FONT_SCALE, TITLE_SIZE, LEGEND_SIZE, REFERENCE_SIZE
    FONT_SCALE, TITLE_SIZE, LEGEND_SIZE = scale, 10 * scale, 9 * scale
    REFERENCE_SIZE = 0.75 * LEGEND_SIZE


def text_size(points: float) -> float:
    """A size fixed at the default scale (the box's 7 pt, small annotations) at the current one."""
    return points * FONT_SCALE / DEFAULT_FONT_SCALE


def grid(rows: int, cols: int, *, panel: tuple[float, float] = (4.0, 3.3), sharex: bool | str = False,
         sharey: bool | str = False) -> tuple[Figure, np.ndarray]:
    """A 2-D grid of ``rows`` x ``cols`` axes in the project style, its text sizes at the current font scale.
    ``panel``: one panel's width and height, inches; ``sharex``, ``sharey``: as in matplotlib (``'col'``: per column)."""
    style.apply_style()
    if not _STYLE_BASE:        # once: the style does not reset every size (legend.title_fontsize)
        _STYLE_BASE.update({key: matplotlib.rcParams[key] for key in STYLE_SIZES
                            if isinstance(matplotlib.rcParams[key], (int, float)) and not isinstance(matplotlib.rcParams[key], bool)})
    matplotlib.rcParams.update({key: size * FONT_SCALE / DEFAULT_FONT_SCALE for key, size in _STYLE_BASE.items()})
    return plt.subplots(rows, cols, figsize=(panel[0] * cols, panel[1] * rows), squeeze=False,
                        layout='constrained', sharex=sharex, sharey=sharey)


def uncertainty(frame: pd.DataFrame, x: str, y: str) -> dict[str, Any]:
    """The error-bar arguments of :func:`curve` for ``y`` against ``x`` of a summary ``frame``: one SD over the replicates, on an error, a
    geometric-mean or a dimension axis."""
    spread = frame['std_dim'] if 'std_dim' in frame else None
    if y == 'error_mean' and {'error_low', 'error_high'} <= set(frame):
        low, high = frame['error_low'], frame['error_high']
    elif y == 'geom_mean' and {'geom_mean', 'geom_sd_factor'} <= set(frame):
        factor = frame['geom_sd_factor'].fillna(1.0)
        low, high = frame['geom_mean'] / factor, frame['geom_mean'] * factor
    else:
        low = high = None
    return {'ylow': low, 'yhigh': high, 'yerr': spread if y == 'mean_dim' else None, 'xerr': spread if x == 'mean_dim' else None}


# the mean's one-SD error bars; no replicate points, no shaded bands; translucent, not faint (owner, 2026-12-09: .35 too faint, try .55)
ERROR_BAR: dict[str, float] = dict(elinewidth=.8, capsize=2, capthick=.8, alpha=.55)


def _as_floats(values: ArrayLike) -> np.ndarray:
    """``values`` as a float array, anything not a number as nan."""
    return pd.to_numeric(pd.Series(values), errors='coerce').to_numpy(float)


def error_bars(ax: Axes, x: ArrayLike, y: ArrayLike, *, ylow: ArrayLike | None = None, yhigh: ArrayLike | None = None,
               yerr: ArrayLike | None = None, xlow: ArrayLike | None = None, xhigh: ArrayLike | None = None, xerr: ArrayLike | None = None,
               color: str | None = None, style: Mapping[str, Any] | None = None) -> None:
    """Draw one-SD bars around each point, from low to high or +/- the half-width; a bar end at or below zero stops at a thousandth of its point.
    ``style``: the bars' style, ERROR_BAR by default."""
    x, y = _as_floats(x), _as_floats(y)

    def values(v: ArrayLike | None) -> np.ndarray | None:
        return None if v is None else _as_floats(v)

    for centre, low, high, half, axis in ((y, values(ylow), values(yhigh), values(yerr), 'yerr'),
                                          (x, values(xlow), values(xhigh), values(xerr), 'xerr')):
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


def curve(ax: Axes, x: ArrayLike, y: ArrayLike, *, ylow: ArrayLike | None = None, yhigh: ArrayLike | None = None,
          xerr: ArrayLike | None = None, yerr: ArrayLike | None = None, label: str | None = None, color: str | None = None, ls: str = '-',
          marker: str = 'o', hollow: bool = False, gid: str | None = None) -> None:
    """Draw one curve with its error bars on log-log axes, leaving out non-positive and non-finite points.
    ``hollow``: open markers; ``gid``: REFERENCE for a reference curve (HCI)."""
    xv, yv = _as_floats(x), _as_floats(y)
    good = np.isfinite(xv) & np.isfinite(yv) & (xv > 0) & (yv > 0)
    order = np.argsort(xv[good])
    ax.plot(xv[good][order], yv[good][order], color=color, ls=ls, marker=marker, markersize=MARKER_SIZE, markerfacecolor='none' if hollow else None,
            label=label, gid=gid)
    error_bars(ax, np.where(good, xv, np.nan), yv, ylow=ylow, yhigh=yhigh, yerr=yerr, xerr=xerr, color=color)       # the drawn points only


# The gid of reference lines, which are named on the line, and of reference curves (HCI), whose legend entry may move into a panel.
REFERENCE = 'reference'
OFF_FRAME_ARROW: dict[str, Any] = dict(arrowstyle='-|>', lw=1.6, mutation_scale=12)
OFF_FRAME_ARROW_LENGTH = .08        # the arrow's length, a share of the panel's height


def curve_may_leave_the_frame(ax: Axes, x: ArrayLike, y: ArrayLike, color: str) -> None:
    """Remember a curve (x ascending) for :func:`arrows_where_curves_leave`, which draws once the axes' limits are final."""
    ax.__dict__.setdefault('curves_that_may_leave_the_frame', []).append((_as_floats(x), _as_floats(y), color))


def arrows_where_curves_leave(fig: Figure) -> None:
    """On every panel, a downward arrow in the curve's colour where a remembered curve crosses the bottom of the frame (owner, 2026-12-09).
    The crossing is interpolated in log-log between the last point inside and the first below."""
    for ax in fig.axes:
        bottom, (left, right) = ax.get_ylim()[0], ax.get_xlim()
        for x, y, color in getattr(ax, 'curves_that_may_leave_the_frame', []):
            for k in range(1, len(x)):
                if y[k - 1] >= bottom > y[k] > 0:
                    t = (np.log(bottom) - np.log(y[k - 1])) / (np.log(y[k]) - np.log(y[k - 1]))
                    crossing = float(np.exp(np.log(x[k - 1]) + t * (np.log(x[k]) - np.log(x[k - 1]))))
                    if left <= crossing <= right:
                        ax.annotate('', xy=(crossing, 0), xytext=(crossing, OFF_FRAME_ARROW_LENGTH), xycoords=('data', 'axes fraction'),
                                    textcoords=('data', 'axes fraction'), arrowprops=dict(color=color, **OFF_FRAME_ARROW), annotation_clip=False,
                                    zorder=6)
                    break


# a legend at the axis labels' size looks larger than them on the page (owner, 2026-12-09): it stays visibly smaller;
# .85 until the owner's "it should be like 0.9" (2026-12-10)
LEGEND_SHARE_OF_THE_SMALLEST_AXIS_LABEL = .9


def largest_legend_size(fig: Figure) -> float | None:
    """The largest legend font size allowed: a share of the smallest non-empty axis label (pt); None without axis labels."""
    sizes = [text.get_fontsize() for ax in fig.axes for text in (ax.xaxis.label, ax.yaxis.label) if text.get_text()]
    return getattr(fig, 'legend_share', LEGEND_SHARE_OF_THE_SMALLEST_AXIS_LABEL) * min(sizes) if sizes else None      # ``fig.legend_share``: a study's own share


def legends_no_larger_than_the_axis_labels(fig: Figure) -> None:
    """Shrink any legend text above :func:`largest_legend_size` to it, in-panel legends added as artists included (owner, 2026-12-09, always)."""
    largest = largest_legend_size(fig)
    if largest is None:
        return
    for legend in fig.findobj(Legend):
        for text in (*legend.get_texts(), legend.get_title()):
            if text.get_text() and text.get_fontsize() > largest:
                text.set_fontsize(largest)


def reference_line(ax: Axes, value: float, label: str, *, vertical: bool, color: str = 'dimgray', ls: str = ':', lw: float = .9,
                   **options: Any) -> None:
    """Draw a horizontal (``vertical``: vertical) reference line at ``value``, named ``label`` on the line once the figure is drawn."""
    line = (ax.axvline if vertical else ax.axhline)(value, color=color, ls=ls, lw=lw, label=f'_{label}', gid=REFERENCE, **options)
    line.reference_name, line.reference_value, line.reference_vertical = label, value, vertical


def _data_points(ax: Axes, step: float = 3.0, bands: bool = False) -> np.ndarray:
    """The display positions of an axes' data: its curve and scatter points, its line segments sampled every ``step`` display units;
    ``bands``: the outlines of its filled bands (``fill_between``) too."""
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
        if bands and collection.get_visible() and isinstance(collection, PolyCollection):
            for path in collection.get_paths():
                xy = collection.get_transform().transform(path.vertices)
                xy = xy[np.isfinite(xy).all(axis=1)]
                for (x0, y0), (x1, y1) in zip(xy[:-1], xy[1:]):
                    n = int(min(max(np.hypot(x1 - x0, y1 - y0) / step, 2), 2000))
                    points.append(np.column_stack([np.linspace(x0, x1, n), np.linspace(y0, y1, n)]))
    return np.vstack(points) if points else np.empty((0, 2))


def _visible_reference_lines(ax: Axes) -> list[Line2D]:
    """The visible reference lines of ``ax`` (:func:`reference_line`)."""
    return [line for line in ax.get_lines() if getattr(line, 'reference_name', None) and line.get_visible()]


def _points_inside(points: np.ndarray, box: Bbox) -> np.ndarray:
    """Which of the display ``points`` lie inside ``box``, its edges included."""
    return (points[:, 0] >= box.x0) & (points[:, 0] <= box.x1) & (points[:, 1] >= box.y0) & (points[:, 1] <= box.y1)


def _leaves(frame: Bbox, box: Bbox) -> bool:
    """Whether ``box`` reaches outside ``frame``."""
    return not (frame.x0 <= box.x0 and box.x1 <= frame.x1 and frame.y0 <= box.y0 and box.y1 <= frame.y1)


CHEMICAL_ACCURACY = 'Target'      # the name of the chemical-accuracy line (supervisor's draft, 2026-12-15; was 'Chemical accuracy')
BELOW_THE_LINE_BONUS = 6      # covered data points a name below its line may cover more than one elsewhere and still stand there
TOP_OF_THE_PANEL_PENALTY = 8      # covered data points the very top of a panel must save over every place beside the line
MARKER_CLEARANCE = 6      # display pixels around a name that may stand at the top of a panel: the radius of a marker beside its point


def _reference_name_places(ax: Axes, line: Line2D, at_the_top: bool = False) -> list[dict[str, Any]]:
    """The places a reference line's name may take, best first: the top or bottom of a vertical line on either side; either end or
    the middle of a horizontal one, above or below. ``at_the_top``: a horizontal line's name may also stand beside it at other
    stretches of the line, and at the very top of the panel, either end or the middle, the last choice."""
    if line.reference_vertical:
        return [dict(x=line.reference_value, y=y, va=va, ha=ha, dx=dx, dy=0, transform=blended_transform_factory(ax.transData, ax.transAxes),
                     rotation=90) for y, va in ((.98, 'top'), (.02, 'bottom')) for ha, dx in (('right', -2), ('left', 2))]
    places = [dict(x=x, y=line.reference_value, va=va, ha=ha, dx=0, dy=dy, transform=blended_transform_factory(ax.transAxes, ax.transData),
                   rotation=0) for x, ha in ((.98, 'right'), (.02, 'left'), (.5, 'center')) for va, dy in (('bottom', 1.5), ('top', -1.5))]
    if at_the_top:      # first every other stretch of the line, beside it; the very top of the panel only when none is free
        places += [dict(x=x, y=line.reference_value, va=va, ha=ha, dx=0, dy=dy, transform=blended_transform_factory(ax.transAxes, ax.transData), rotation=0)
                   for x, ha in ((.98 - .12 * k, 'right') for k in range(1, 4)) for va, dy in (('bottom', 1.5), ('top', -1.5))]
        places += [dict(x=x, y=line.reference_value, va=va, ha=ha, dx=0, dy=dy, transform=blended_transform_factory(ax.transAxes, ax.transData), rotation=0)
                   for x, ha in ((.02 + .12 * k, 'left') for k in range(1, 4)) for va, dy in (('bottom', 1.5), ('top', -1.5))]
        places += [dict(x=vertical.reference_value, y=line.reference_value, va=va, ha=ha, dx=dx, dy=dy, transform=ax.transData, rotation=0)      # against a vertical line
                   for vertical in _visible_reference_lines(ax) if vertical.reference_vertical
                   for ha, dx in (('right', -4), ('left', 4)) for va, dy in (('bottom', 1.5), ('top', -1.5))]
        places += [dict(x=x, y=.99, va='top', ha=ha, dx=0, dy=0, transform=ax.transAxes, rotation=0)
                   for x, ha in ((.98, 'right'), (.02, 'left'), (.5, 'center'))]
    return places


def name_reference_lines(fig: Figure, *, fontsize: float | None = None, larger: Mapping[str, float] | None = None, below: Collection[str] = (),
                         clean_only: Collection[str] = (), decisive: Collection[str] | None = None) -> tuple[bool, list[Text]]:
    """Write each reference line's name on it, at the end or side that covers the fewest data points, names, other lines and legends.
    ``larger``: name -> factor of the font size of that name; such a name may also stand at the very top of the panel when every place
    beside its line covers more. ``below``: names that prefer the side below their horizontal line, by ``BELOW_THE_LINE_BONUS`` covered points.
    ``clean_only``: names for which a place that covers a data point, a text or a line is the last choice. Returns whether each of
    ``decisive`` (``clean_only`` by default) stands clean, and the names' texts.
    Call once the figure is complete."""
    larger = larger or {}
    clean, written = True, []
    decisive = clean_only if decisive is None else decisive
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        lines = _visible_reference_lines(ax)
        if not ax.get_visible() or not lines:
            continue
        points = _data_points(ax, bands=bool(larger))
        frame = ax.get_window_extent(renderer)
        blocked = [text.get_window_extent(renderer) for text in ax.texts if text.get_visible()]
        if ax.get_legend() is not None:
            blocked.append(ax.get_legend().get_window_extent(renderer))
        blocked += [inset.get_window_extent(renderer) for inset in ax.child_axes if inset.get_visible()]      # an inset covers its place
        positions = {id(line): ax.transData.transform((line.reference_value, line.reference_value)) for line in lines}
        for line in sorted(lines, key=lambda l: not l.reference_vertical):        # vertical names first: they have fewer places to go
            best = None
            places = _reference_name_places(ax, line, line.reference_name in larger)
            for rank, place in enumerate(places):
                text = ax.text(place['x'], place['y'], line.reference_name, ha=place['ha'], va=place['va'], rotation=place['rotation'],
                               fontsize=(REFERENCE_SIZE if fontsize is None else fontsize) * larger.get(line.reference_name, 1.0), color=line.get_color(),
                               transform=offset_copy(place['transform'], fig=fig, x=place['dx'], y=place['dy'], units='points'),
                               bbox={'boxstyle': 'square,pad=0.1', 'facecolor': 'white', 'edgecolor': 'none', 'alpha': .7})
                text.set_in_layout(False)
                box = text.get_window_extent(renderer).padded(MARKER_CLEARANCE if line.reference_name in larger else 1)      # a marker has a radius
                inside = _points_inside(points, box)
                crossings = sum(1 for other in lines if other is not line and (
                    box.x0 <= positions[id(other)][0] <= box.x1 if other.reference_vertical else box.y0 <= positions[id(other)][1] <= box.y1))
                outside = _leaves(frame, text.get_window_extent(renderer) if line.reference_name in larger else box)      # its clearance may reach the frame
                covered = int(inside.sum()) + 1000 * sum(box.overlaps(b) for b in blocked) + 50 * crossings * (not line.reference_vertical) + 500 * outside
                score = covered + 50 * crossings * line.reference_vertical + .01 * rank + (1e6 if line.reference_name in clean_only and covered else 0)      # a vertical name may cross a horizontal line
                if line.reference_name in below and place['va'] == 'top' and place['y'] != .99:      # below its line: worth a few covered points
                    score -= BELOW_THE_LINE_BONUS
                if line.reference_name in larger and place['y'] == .99:      # far from its line: only when beside it covers much more
                    score += TOP_OF_THE_PANEL_PENALTY
                if best is None or score < best[0]:
                    if best is not None:
                        best[1].remove()
                    best = (score, text, box, covered)
                else:
                    text.remove()
            blocked.append(best[2])
            written.append(best[1])
            clean = clean and (best[3] == 0 or line.reference_name not in decisive)
    return clean, written


def largest_clean_reference_names(fig: Figure, names: Collection[str], must_be_clean: Collection[str], *, fontsize: float, at_most: float, at_least: float = 1.0,
                                  below: Collection[str] = (), step: float = .93) -> float:
    """Write the reference lines' names, those in ``names`` by one factor, the largest at which those in ``must_be_clean`` stand clear, the others in a clear place if there is one
    (:func:`name_reference_lines` with ``clean_only``): the factor of ``fontsize`` falls from ``at_most`` by ``step`` to ``at_least``, where the names are written however they stand.
    Returns the factor."""
    factor = at_most
    while factor > at_least:
        clean, written = name_reference_lines(fig, fontsize=fontsize, larger={name: factor for name in names}, below=below, clean_only=names, decisive=must_be_clean)
        if clean:
            return factor
        for text in written:
            text.remove()
        factor *= step
    name_reference_lines(fig, fontsize=fontsize, larger={name: at_least for name in names}, below=below)
    return at_least


# The gid of a point label (the HCI thresholds), and its places by the point, best first: (dx, dy) in points and the alignment.
POINT_LABEL = 'point_label'
POINT_LABEL_PLACES = ((4, 3, 'left', 'bottom'), (4, -3, 'left', 'top'), (-4, 3, 'right', 'bottom'), (-4, -3, 'right', 'top'),
                      (5, 0, 'left', 'center'), (-5, 0, 'right', 'center'), (0, 5, 'center', 'bottom'), (0, -5, 'center', 'top'))


def place_point_labels(fig: Figure) -> None:
    """Move each point label to the place by its point that covers the fewest data points and texts and stays inside its panel.
    Call after the curves and before the legends, which then avoid the labels."""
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
                      for line in _visible_reference_lines(ax)]
        for text in labels:
            best = None
            for rank, (dx, dy, ha, va) in enumerate(POINT_LABEL_PLACES):
                text.set(ha=ha, va=va)
                text.xyann = (dx, dy)
                box = text.get_window_extent(renderer)
                near = box.padded(2 * fig.dpi / 72)      # a marker centre within half a marker (curve: 4 pt) of the text covers it
                inside = _points_inside(points, near)
                crossings = sum(box.x0 <= x <= box.x1 if vertical else box.y0 <= y <= box.y1 for vertical, (x, y) in references)
                outside = _leaves(frame, box)
                score = int(inside.sum()) + 2 * crossings + 1000 * sum(box.overlaps(b) for b in blocked) + 500 * outside + .01 * rank
                if best is None or score < best[0]:
                    best = (score, (dx, dy, ha, va), box)
            dx, dy, ha, va = best[1]
            text.set(ha=ha, va=va)
            text.xyann = (dx, dy)
            blocked.append(best[2])


def loglog(ax: Axes, xlabel: str, ylabel: str, *, chem: float | None = None) -> None:
    """Log axes and labels on the curves drawn so far; an x axis under a decade keeps its minor-tick labels.
    ``chem``: chemical accuracy, Ha, drawn as a reference line."""
    ax.set(xscale='log', yscale='log', xlabel=xlabel, ylabel=ylabel)
    low, high = ax.get_xlim()
    if high > 10 * low:
        ax.xaxis.set_minor_formatter(NullFormatter())
    if chem:
        reference_line(ax, chem, CHEMICAL_ACCURACY, vertical=False)


def width_of(fig: Figure, artist: Artist) -> float:
    """An artist's width on ``fig``, in display units (as ``fig.bbox.width``)."""
    return artist.get_window_extent(fig.canvas.get_renderer()).width


def text_width(fig: Figure, text: str, fontsize: float) -> float:
    """The width ``text`` takes on ``fig`` at ``fontsize``, in display units (remembered per figure: a legend search asks for the same text often)."""
    cache = fig.__dict__.setdefault('_text_widths', {})
    if (text, fontsize) not in cache:
        probe = fig.text(0, 0, text, fontsize=fontsize)
        cache[text, fontsize] = width_of(fig, probe)
        probe.remove()
    return cache[text, fontsize]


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
    """``text`` on lines no wider than ``width``, broken after its ``after`` characters, a part still too wide at any space; never in math."""
    pieces = [part for piece in break_points(text, after)
              for part in (break_points(piece) if text_width(fig, piece, fontsize) > width else [piece])]
    return '\n'.join(fit_lines(fig, pieces, width, fontsize))


def covers_data(fig: Figure, ax: Axes, legend: Legend) -> bool:
    """Whether ``legend``, inside ``ax``, covers a data point or a text of ``ax`` once laid out; reference lines may pass under it."""
    fig.draw_without_rendering()
    box = legend.get_window_extent().padded(3)
    inside = _points_inside(_data_points(ax), box)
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


# the scorer names that hold ', ': each is one part of a legend entry
COMMA_NAMES: tuple[str, ...] = tuple(name for name in [*(label for label, _, _ in SCORERS.values()), *SHORT_SCORERS.values()] if ', ' in name)


def continues_a_comma_name(before: str, part: str) -> bool:
    """Whether ``part`` is the next piece of a COMMA_NAMES name whose first pieces end ``before``; a three-piece name stays whole too."""
    for name in COMMA_NAMES:
        pieces = name.split(', ')
        if any(part == pieces[j] and before.endswith(', '.join(pieces[:j])) for j in range(1, len(pieces))):
            return True
    return False


def label_parts(label: str) -> list[tuple[str, str]]:
    """A legend entry cut at its top-level ``, `` and ``; ``, never inside brackets, math or a COMMA_NAMES name: (separator before, part)."""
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
    """What a legend part states, to compare parts of different entries: the name before ``:`` or `` = ``, ``# <noun>`` for a count
    (``3 rounds``), a final noun (``angles``, ``seed``, ``frame``, ``sectors``), else the part."""
    for token in (': ', ' = '):
        at = _top_level(part, token)
        if at > 0:
            return part[:at].strip().lower()
    symbol = re.match(r'\$\s*([^=$]+?)\s*=', part.strip())      # a math setting, ``$b = 10^{4}$``: its symbol
    if symbol:
        return '$' + symbol[1].strip().lower()
    count = re.match(r'[\d.]+(?:[-\u2013][\d.]+)?\s+([A-Za-z]+)\b', part.strip())     # also '3 replicates (5 at 1e8)'
    if count:
        return '# ' + count[1].rstrip('s')
    words = re.sub(r'\s*\([^()]*\)$', '', part).split()
    if len(words) >= 2 and words[-1] in ('angles', 'seed', 'frame', 'sectors'):
        return words[-1]
    if words[:2] == ['split', 'spins']:
        return 'split spins'
    return part.strip()


LEGEND_KEEPS = ('shot allocation scorer', '$b', '$\\epsilon_1', '$\\epsilon_2')      # always stay in the legend (the loop's settings: owner, 2026-11-26)
REPLICATE_KINDS = ('# replicate', '# seed')          # replicate counts never stay: the box and the caption state them per curve


def shared_legend_parts(labels: list[str]) -> tuple[list[str], list[tuple[str, str, str]]]:
    """The entries without the parts their curves share, and the moved parts as (curve, kind, text), which the box states.
    A part moves when every entry of its kind and family states it alike; counts always move; nothing moves if two entries would then match."""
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


def legend_below(fig: Figure, axes: np.ndarray, *, columns: int = 3, min_columns: int = 1, title: str | None = None,
                 inside: tuple[str, ...] = ()) -> None:
    """One legend under the figure, no wider than it, naming only what tells the curves apart (the rest goes to the box).
    Too wide: the reference curves move into the first panel, then fewer columns down to ``min_columns``, then wrapped entries.
    ``inside``: label prefixes (``('HCI',)``) whose entries always go into a small legend in the first panel."""
    entries = _legend_entries(axes)
    one_panel = sum(ax.get_visible() for ax in np.ravel(axes)) == 1
    size = ONE_PANEL_LEGEND_FACTOR * LEGEND_SIZE if one_panel else LEGEND_SIZE
    options = dict(loc='upper center', bbox_to_anchor=(0.5, 0.0), fontsize=size, frameon=False)

    def fitted(items: dict[str, Any]) -> tuple[Legend, bool, int]:
        """The legend of ``items`` in the most columns that fit (at most ``columns``, at least ``min_columns``), whether it fits, its columns."""
        fewest = max(1, min(min_columns, len(items)))
        for ncol in range(max(min(columns, len(items)), fewest), 0, -1):
            legend = fig.legend(list(items.values()), list(items), ncol=ncol, title=title, **options)
            if width_of(fig, legend) <= fig.bbox.width or ncol == fewest:
                return legend, width_of(fig, legend) <= fig.bbox.width, ncol
            legend.remove()

    if not entries:
        return
    labels, moved = shared_legend_parts(list(entries))      # what every curve shares goes to the box (figures.emit reads it from the figure)
    entries = spin_tags.tag_entries(dict(zip(labels, entries.values())), fig)       # pure or contaminated, after what every curve shares has moved to the box
    fig.legend_entries = dict(entries)          # every entry as the legend states it: legend_into_a_panel may draw them all inside a panel
    fig.shared_legend_parts = [*getattr(fig, 'shared_legend_parts', []), *moved]
    if inside:
        chosen = {label: handle for label, handle in entries.items() if label.startswith(inside)}
        entries = _into_the_first_panel(fig, axes, entries, chosen, even_over_data=True)
    if not entries:
        return
    legend, fits, _ = fitted(entries)
    if fits:
        return
    legend.remove()
    entries = _references_into_the_first_panel(fig, axes, entries)
    if not entries:
        return
    legend, fits, ncol = fitted(entries)
    if fits:
        return
    legend.remove()
    _wrapped_legend(fig, entries, ncol, title, size, options)


# the widths (shares of a panel's) the legend inside a panel may take, widest first; its gap to the panel's edges, points
INSIDE_LEGEND_WIDTHS: tuple[float, ...] = (.6, .5, .42, .35, .3, .26, .22)
# font sizes tried, shares of REFERENCE_SIZE, largest first: the largest at which the legend fits inside a panel hides nothing (owner, 2026-11-27)
INSIDE_LEGEND_SIZES: tuple[float, ...] = (1.33, 1.22, 1.12, 1.03, .94, .85, .78, .72)
INSIDE_LEGEND_GRID = 24            # candidate places per axis, the lower left corner of the legend on a grid over the panel
CornerGroups = Sequence[tuple[str, Callable[[str], bool]]]      # (corner, which legend labels): one legend per group (legend_into_a_panel)
INSIDE_LEGEND_MARGIN = 6.0
INSIDE_LEGEND_LINE_ROOM = 30.0      # display units kept free beside a vertical reference line: its name is written there


def legend_into_a_panel(fig: Figure, *, size_factors: Sequence[float] = INSIDE_LEGEND_SIZES,
                       width_fractions: Sequence[float] = INSIDE_LEGEND_WIDTHS, avoid_error_bars: bool = False,
                       compact_spacing: bool = False, label_spacing: float | None = None,
                       column_counts: Sequence[int] | None = None,
                       corner_groups: CornerGroups | None = None) -> bool:
    """Replace the legend below the figure (and the small one inside the first panel) by one legend with every entry inside a panel, where it
    hides no curve, no point label, no inset and no reference line (a line is crossed by any box that spans its value); False, and nothing
    changed, when no panel has such a place. Call once the figure is complete, before the box and the names on the reference lines.
    ``size_factors``: descending multiples of REFERENCE_SIZE; ``width_fractions``: candidate wrapping widths as shares of a panel;
    ``avoid_error_bars`` includes line collections in the occupied area; ``compact_spacing`` shortens key and row gaps;
    ``label_spacing`` overrides the row gap in font-size units; ``column_counts`` requests an unequal split of entries.
    ``corner_groups``: (corner, which labels) pairs, one legend each in that corner's quarter (_free_place), all at one size."""
    entries = getattr(fig, 'legend_entries', None)
    panels = [ax for ax in fig.axes if ax.get_visible()]
    if not entries or not panels:
        return False
    if column_counts is not None and (sum(column_counts) != len(entries) or any(n < 1 for n in column_counts)):
        raise ValueError('Legend column counts must be positive and account for every entry.')
    groups = [(None, entries)] if corner_groups is None else [(corner, {k: v for k, v in entries.items() if keep(k)}) for corner, keep in corner_groups]
    if corner_groups is not None and (column_counts is not None or sum(len(group) for _, group in groups) != len(entries) or not all(g for _, g in groups)):
        raise ValueError('Corner groups take no column counts, and each entry goes to exactly one non-empty group.')
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    points_of = _data_points
    def inset_box(inset: Axes) -> Bbox:
        return inset.get_tightbbox(renderer)
    if avoid_error_bars:
        from .figures_label_placement import _drawn_points
        def points_of(ax: Axes) -> np.ndarray:
            points = [_drawn_points(ax)]
            # Off-frame floor markers in an inset can be unclipped: avoid their
            # actual points, rather than blocking the full rectangle out to them.
            for inset in ax.child_axes:
                for line in inset.get_lines():
                    if line.get_visible() and not line.get_clip_on():
                        xy = line.get_transform().transform(line.get_xydata())
                        points.append(xy[np.isfinite(xy).all(axis=1)])
            return np.vstack(points)

        def inset_box(inset: Axes) -> Bbox:
            # Axes.get_tightbbox includes unclipped data far beyond the inset.
            # Reserve the inset and its decorations; isolated outside marks are
            # included in points_of instead.
            boxes = [inset.get_window_extent(renderer), inset.xaxis.get_tightbbox(renderer), inset.yaxis.get_tightbbox(renderer)]
            boxes += [text.get_window_extent(renderer) for text in (inset.title, *inset.texts) if text.get_visible() and text.get_text()]
            return Bbox.union([box for box in boxes if box is not None])
    taken = {id(ax): (points_of(ax), [a.get_window_extent(renderer) for a in [*ax.texts, *ax.patches] if a.get_visible()],
                      [inset_box(c) for c in ax.child_axes if c.get_visible()], _visible_reference_lines(ax)) for ax in panels}
    def attempt(size_factor: float, entries: Mapping[str, Any], corner: str | None, avoid: list[Bbox]) -> tuple[Axes, Legend, tuple[float, float]] | None:
        """The legend at ``size_factor`` (panel, legend, lower left corner in display units) in the first columns and width and panel with a free
        place; None when there is none. The legend is added to its panel and nothing else changes."""
        for columns, width in itertools.product((len(column_counts),) if column_counts else (1, 2), width_fractions):
            for ax in panels:
                frame, font = ax.get_window_extent(renderer), size_factor * REFERENCE_SIZE
                spacing = dict(handlelength=1.2, handletextpad=.4, borderpad=.15, columnspacing=.8, labelspacing=.3) if compact_spacing else {}
                if label_spacing is not None:
                    spacing['labelspacing'] = label_spacing
                handles = list(entries.values())
                labels = [wrap_text(fig, label, width * frame.width / columns, font) for label in entries]
                if column_counts:
                    # Matplotlib divides columns equally. Invisible slots retain an
                    # explicit unequal split without adding or losing a curve key.
                    packed_handles, packed_labels, offset = [], [], 0
                    for count in column_counts:
                        packed_handles.extend(handles[offset:offset + count])
                        packed_labels.extend(labels[offset:offset + count])
                        padding = max(column_counts) - count
                        packed_handles.extend(Line2D([], [], color='none', ls='none') for _ in range(padding))
                        packed_labels.extend([''] * padding)
                        offset += count
                    handles, labels = packed_handles, packed_labels
                legend = Legend(ax, handles, labels,
                                loc='lower left', fontsize=font, framealpha=.9, borderaxespad=0, ncol=columns, **spacing)
                ax.add_artist(legend)      # not ax.legend: that would drop the panel's own legend, which stays if no place is free
                points, texts, insets, lines = taken[id(ax)]
                place = _free_place(ax, frame, legend.get_window_extent(renderer), points, [*texts, *avoid], insets, lines, nearest_corner=corner)
                if place is not None:
                    return ax, legend, place
                legend.remove()
        return None

    def attempt_every_group(size_factor: float) -> list[tuple[Axes, Legend, tuple[float, float]]] | None:
        """Every group's legend at ``size_factor``, each clear of the ones before; None, and nothing added, when one has no place."""
        placed: list[tuple[Axes, Legend, tuple[float, float]]] = []
        for corner, group in groups:
            found = attempt(size_factor, group, corner, [Bbox.from_bounds(*at, *legend.get_window_extent(renderer).size) for _, legend, at in placed])
            if found is None:
                for _, legend, _ in placed:
                    legend.remove()
                return None
            placed.append(found)
        return placed

    # a legend that fits at one size fits at a smaller one: bisect for the largest size, then draw it
    low, high, fits = 0, len(size_factors), None      # sizes[low:high] undecided, largest first; sizes[high:] fit
    while low < high:
        mid = (low + high) // 2
        found = attempt_every_group(size_factors[mid])
        if found is None:
            low = mid + 1
        else:
            for _, legend, _ in found:      # a trial only
                legend.remove()
            fits, high = mid, mid
    found = attempt_every_group(size_factors[fits]) if fits is not None else None
    if found is None:
        return False
    for other in [*fig.legends, *(a.get_legend() for a in panels)]:      # the legend below and the small ones inside give way
        if other is not None:
            other.remove()
    for ax, legend, place in found:
        legend.set_bbox_to_anchor((*ax.transAxes.inverted().transform(place), 0, 0), transform=ax.transAxes)
    return True


def move_legend_to_a_free_place(ax: Axes, avoid: Sequence[Bbox] = ()) -> bool:
    """Move the legend of ``ax`` to the place that covers no data point, text, reference line or box of ``avoid`` (display units), the one
    nearest a corner of the panel; False, and the legend where it was, when there is none."""
    legend = ax.get_legend()
    if legend is None:
        return False
    fig = ax.figure
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    taken = (_data_points(ax), [a.get_window_extent(renderer) for a in [*ax.texts, *ax.patches] if a.get_visible()],
             [*avoid, *(c.get_tightbbox(renderer) for c in ax.child_axes if c.get_visible())], _visible_reference_lines(ax))
    place = _free_place(ax, ax.get_window_extent(renderer), legend.get_window_extent(renderer), *taken)
    if place is None:
        return False
    legend.set_loc('lower left')
    legend.set_bbox_to_anchor((*ax.transAxes.inverted().transform(place), 0, 0), transform=ax.transAxes)
    return True


def _free_place(ax: Axes, frame: Bbox, size: Bbox, points: np.ndarray, texts: list[Bbox], insets: list[Bbox], lines: list[Line2D],
                nearest_corner: str | None = None) -> tuple[float, float] | None:
    """The display position of the lower left corner of a box of ``size`` inside ``frame`` that covers no point, text, inset or reference
    line, the one nearest a corner of the frame; None when there is none. ``nearest_corner`` ('upper right', 'lower left', ...): the box's
    centre in that corner's quarter of the frame, nearest that corner."""
    room = INSIDE_LEGEND_MARGIN
    xs = np.linspace(frame.x0 + room, frame.x1 - room - size.width, INSIDE_LEGEND_GRID)
    ys = np.linspace(frame.y0 + room, frame.y1 - room - size.height, INSIDE_LEGEND_GRID)
    if xs[-1] < xs[0] or ys[-1] < ys[0]:
        return None
    marks = [ax.transData.transform((line.reference_value, line.reference_value)) for line in lines]
    best = None
    for x0 in xs:
        for y0 in ys:
            box = Bbox.from_bounds(x0, y0, size.width, size.height).padded(3)
            if _points_inside(points, box).any() or any(box.overlaps(other) for other in [*texts, *insets]):
                continue
            if any(box.x0 - INSIDE_LEGEND_LINE_ROOM <= at[0] <= box.x1 + INSIDE_LEGEND_LINE_ROOM if line.reference_vertical else box.y0 <= at[1] <= box.y1
                   for line, at in zip(lines, marks)):
                continue
            if nearest_corner is None:
                corner = min(x0 - frame.x0, frame.x1 - x0 - size.width) ** 2 + min(y0 - frame.y0, frame.y1 - y0 - size.height) ** 2
            else:
                vertical, horizontal = nearest_corner.split()
                right, upper = x0 + size.width / 2 > (frame.x0 + frame.x1) / 2, y0 + size.height / 2 > (frame.y0 + frame.y1) / 2
                if right != (horizontal == 'right') or upper != (vertical == 'upper'):
                    continue
                corner = ((frame.x1 - x0 - size.width if right else x0 - frame.x0) ** 2
                          + (frame.y1 - y0 - size.height if upper else y0 - frame.y0) ** 2)
            if best is None or corner < best[0]:
                best = (corner, (x0, y0))
    return None if best is None else best[1]


def _legend_entries(axes: np.ndarray) -> dict[str, Any]:
    """Label -> handle of the labelled artists of every axes, the first of each label; labels starting with ``_`` stay out."""
    entries: dict[str, Any] = {}
    for ax in np.ravel(axes):
        for handle, label in zip(*ax.get_legend_handles_labels()):
            if not label.startswith('_'):
                entries.setdefault(label, handle)
    return entries


def _is_reference(handle: Any) -> bool:
    """Whether a legend handle is a reference curve (gid REFERENCE); a bar container has no gid."""
    return getattr(handle, 'get_gid', lambda: None)() == REFERENCE


def _references_into_the_first_panel(fig: Figure, axes: np.ndarray, entries: dict[str, Any]) -> dict[str, Any]:
    """The entries left for the legend below once the reference curves have a small legend in the first panel, where it hides no data."""
    return _into_the_first_panel(fig, axes, entries, {label: handle for label, handle in entries.items() if _is_reference(handle)})


def _into_the_first_panel(fig: Figure, axes: np.ndarray, entries: dict[str, Any], chosen: dict[str, Any], *,
                          even_over_data: bool = False) -> dict[str, Any]:
    """The entries left for the legend below once ``chosen`` have a small legend in the first panel (added to one already there);
    unless ``even_over_data``, only where it hides no data."""
    if not chosen:
        return entries
    panel = next(ax for ax in np.ravel(axes) if ax.get_visible())
    earlier = panel.get_legend()
    if earlier is not None:
        chosen = {**{t.get_text(): h for h, t in zip(earlier.legend_handles, earlier.get_texts())}, **chosen}
        earlier.remove()
    inner = panel.legend(list(chosen.values()), [wrap_text(fig, label, .22 * panel.bbox.width, REFERENCE_SIZE) for label in chosen],
                         loc='best', fontsize=REFERENCE_SIZE, framealpha=.85)
    if not even_over_data and covers_data(fig, panel, inner):
        inner.remove()
        return entries
    return {label: handle for label, handle in entries.items() if label not in chosen}


def _wrapped_legend(fig: Figure, entries: dict[str, Any], ncol: int, title: str | None, size: float, options: dict[str, Any]) -> None:
    """The legend of ``entries`` wrapped to fit the figure: in ``ncol`` columns, ever narrower, else in one column, title wrapped too."""
    for k in range(1, 11) if ncol > 1 else ():      # min_columns: break the entries to fit that many columns, narrower until the legend fits
        room = .9 ** k * fig.bbox.width / ncol
        legend = fig.legend(list(entries.values()), [wrap_text(fig, label, room, size) for label in entries], ncol=ncol, title=title, **options)
        if width_of(fig, legend) <= fig.bbox.width:
            return
        legend.remove()
    legend = fig.legend(list(entries.values()), list(entries), ncol=1, title=title, **options)
    room = fig.bbox.width - (width_of(fig, legend)
                             - max(width_of(fig, t) for t in [*legend.get_texts(), legend.get_title()]))   # less handles, padding
    legend.remove()

    def wrap(text: str | None) -> str | None:
        return wrap_text(fig, text, room, size) if text else text
    fig.legend(list(entries.values()), [wrap(label) for label in entries], ncol=1, title=wrap(title), **options)


def fixed_box(fig: Figure, lines: list[str]) -> None:
    """A box above the figure's top-right corner listing what is held fixed, its `` | ``-joined items in lines no wider than the figure."""
    if not lines:
        return
    room, size = .95 * fig.bbox.width, text_size(7)
    items = [part for line in lines for item in line.split(' | ')
             for part in (wrap_text(fig, item, room, size, after='').split('\n') if text_width(fig, item, size) > room else [item])]
    fig.text(1.0, 1.0, '\n'.join(fit_lines(fig, items, room, size, ' | ')), ha='right', va='bottom', fontsize=size, linespacing=1.2,
             transform=fig.transFigure, bbox={'boxstyle': 'round,pad=0.35', 'facecolor': 'white', 'edgecolor': '0.6', 'linewidth': 0.6})


def subtitle(fig: Figure, text: str) -> None:
    """A line or two above the panels and below the box saying what a figure divides by what, wrapped to the figure width."""
    size, room = .8 * TITLE_SIZE, .95 * fig.bbox.width
    lines = [wrap_text(fig, line, room, size, after='') if text_width(fig, line, size) > room else line for line in text.split('\n')]
    fig.suptitle('\n'.join(lines), fontsize=size)


def hide_unused(axes: np.ndarray, used: int) -> None:
    """Hide every axes after the first ``used``."""
    for ax in np.ravel(axes)[used:]:
        ax.set_visible(False)
