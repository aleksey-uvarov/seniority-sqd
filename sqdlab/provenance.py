"""The ``.tex`` written next to each figure: a ``figure`` environment whose long caption states the date, the study, the datasets and
their provenance (replicates, rounds, angle source, code regimes, git commit, reference energies)."""
from __future__ import annotations

import json
import subprocess
from functools import lru_cache
from collections.abc import Mapping
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .ablate import EFFECT_COLUMNS
from .analysis import add_units, cells_of, contrasted, separating_knobs, unpooled_knobs
from .config import Study
from .layout import REPO_ROOT
from .latex import escape_outside_math
from .legacy.windows import annotate
from .load import LoadReport
from .plots import knob_title, level_label, replicates_text, shots_text, values_text
from .references import SystemReference

SWEEP_MANIFEST = 'sweep_manifest.jsonl'
CODE_COLUMNS = ['condition', 'regime', 'stale', 'clip_unknown']
DESCRIBED = (('senset', 'seniority set'), ('frame', 'orbital frame'), ('pp_rot', 'post-sampling rotation'))     # one clause each


def git_state() -> tuple[str, bool]:
    """(commit, dirty) of the repository the report runs in; ('unknown', False) outside a git checkout."""
    try:
        commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=REPO_ROOT, text=True, stderr=subprocess.DEVNULL).strip()
        dirty = bool(subprocess.check_output(['git', 'status', '--porcelain', '--untracked-files=no'], cwd=REPO_ROOT, text=True,
                                             stderr=subprocess.DEVNULL).strip())
    except (OSError, subprocess.CalledProcessError):
        return 'unknown', False
    return commit, dirty


@lru_cache(maxsize=None)
def sweep_commits(directory: Path) -> tuple[str, ...]:
    """The distinct git commits (``+dirty`` when the tree was) recorded by the sweep manifests under an experiment directory."""
    commits: dict[str, None] = {}
    for manifest in sorted(directory.rglob(SWEEP_MANIFEST)) if directory.is_dir() else []:
        for line in manifest.read_text().splitlines():
            try:
                record = json.loads(line)
            except json.JSONDecodeError:
                continue
            if record.get('git_commit'):
                commits[record['git_commit'][:10] + ('+dirty' if record.get('dirty') else '')] = None
    return tuple(commits)


# a setting combination of result_text: (geometric-mean error in Ha, multiplicative SEM, replicates, {setting: level})
Combination = tuple[float, float, float, dict[str, Any]]


def _result_keys(data: pd.DataFrame) -> list[str]:
    """The settings that tell the combinations of result_text apart: the scorer when it varies, and every unpooled knob."""
    scorer = ['scorer'] if 'scorer' in data and data.scorer.nunique(dropna=False) > 1 else []
    knobs = [k for k in unpooled_knobs(data, ['system', 'shots'], ('condition', 'frame', 'group', *separating_knobs(data, ['system', 'shots'])))
             if not (scorer and k in ('method', 'amp_access'))]
    return [*scorer, *knobs]


def _one_error_per_replicate(rows: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """The run errors averaged within each independent replicate (``analysis.add_units``) of each combination."""
    rows = add_units(rows)
    if 'unit' in rows:
        rows = rows.groupby([*keys, 'unit'], dropna=False)['err'].mean().reset_index()
    return rows


def _combinations(rows: pd.DataFrame, keys: list[str], value: str) -> list[Combination]:
    """Each combination of ``keys`` in ``rows``: its geometric-mean ``value``, multiplicative SEM, replicate count and levels."""
    combos = []
    for key, group in (rows.groupby(keys, dropna=False, sort=False) if keys else [((), rows)]):
        logs = np.log(group[value])
        if value == 'err':
            sem, n = (np.exp(logs.std(ddof=1) / np.sqrt(len(logs))) if len(logs) > 1 else np.nan), len(logs)
        else:
            sem, n = (group.geom_sem_factor.iloc[0] if 'geom_sem_factor' in group and len(group) == 1 else np.nan,
                      group.n.iloc[0] if 'n' in group and len(group) == 1 else np.nan)
        combos.append((float(np.exp(logs.mean())), sem, n, dict(zip(keys, key if isinstance(key, tuple) else (key,)))))
    return combos


def _lowest_text(low: float, sem: float, n: float, floor: float) -> str:
    """The lowest error in caption text, in mHa with its SEM and count, or as at the solver floor (``floor``, Ha)."""
    spread = ', '.join(part for part in ((f'x{sem:.3g}' if pd.notna(sem) else ''), (f'n = {int(n)}' if pd.notna(n) else '')) if part)
    return (f'at the solver floor (<= {floor * 1e3:.1g} mHa, the eigensolver tolerance)' if pd.notna(floor) and low <= floor * (1 + 1e-6)
            else f'{low * 1e3:.3g} mHa' + (f' ({spread})' if spread else ''))


@dataclass
class Provenance:
    """What a caption states beyond the figure: the report's run, the code of each experiment's data, the reference energies."""
    study: Study
    date: str
    commit: str
    dirty: bool
    refs: Mapping[str, SystemReference]
    code: pd.DataFrame = field(default_factory=lambda: pd.DataFrame(columns=CODE_COLUMNS))

    @classmethod
    def build(cls, study: Study, refs: Mapping[str, SystemReference], runs: pd.DataFrame | None = None,
              issues: LoadReport | None = None) -> Provenance:
        """The provenance of a report; ``runs`` and the loader's ``issues`` give the code regimes, which captions otherwise leave out."""
        commit, dirty = git_state()
        code = pd.DataFrame(columns=CODE_COLUMNS)
        if runs is not None and issues is not None and len(runs):
            code = annotate(runs[runs['shots'] >= study.min_shots], study, issues)     # the rows the analyses read
            code = code.assign(clip_unknown=code.angles.eq('mp2') & code.mp2_clip_sensitive.isna())[CODE_COLUMNS]
        return cls(study, datetime.now(study.timezone).strftime('%Y-%m-%d'), commit, dirty, refs, code)

    def experiment_code(self, condition: str) -> str:
        """The code regimes and stale tags of one experiment's data, and the commits its sweep manifests recorded."""
        rows = self.code[self.code.condition == condition]
        parts = []
        if len(rows):
            regimes = sorted(set(rows.regime.dropna().astype(str)) - {'-'})
            stale = sorted({tag for tags in rows.stale.dropna().astype(str) for tag in tags.split(';') if tag})
            parts.append('code regime ' + (', '.join(regimes) if regimes else 'not applicable') + '; '
                         + ('stale tags ' + ', '.join(stale) if stale else 'no stale tags')
                         + ('; MP2 clip sensitivity not evaluable (its orbital-energy source is forbidden or unreadable)'
                            if rows.clip_unknown.astype(bool).any() else ''))
        if condition in self.study.experiments:
            commits = sweep_commits(REPO_ROOT / self.study.experiments[condition].path)
            parts.append('sweep commit ' + ', '.join(commits) if commits else 'no sweep manifest (legacy data)')
        return '; '.join(parts)

    def result_text(self, data: pd.DataFrame) -> str:
        """What error rows show at each system's largest budget, per setting combination: the lowest geometric-mean error with its SEM and
        count, its near ties, and how many reach chemical accuracy. Rows: run errors (``err``) or cell summaries (``geom_mean``)."""
        value = 'geom_mean' if 'geom_mean' in data else 'err' if 'err' in data else None
        if value is None or data.empty or not {'system', 'shots'} <= set(data):
            return ''
        keys, chem, parts = _result_keys(data), self.study.chem_acc_ha, []
        for system, rows in data.groupby('system', sort=False):
            budget = rows.shots.max()
            rows = rows[(rows.shots == budget) & (rows[value] > 0)]
            if rows.empty:
                continue
            if value == 'err':             # one value per independent replicate (seed), as the summaries take it
                rows = _one_error_per_replicate(rows, keys)
            combos = _combinations(rows, keys, value)
            low, sem, n, best = min(combos, key=lambda c: c[0])
            close = sum(c[0] <= low * (sem if pd.notna(sem) else 1 + 1e-9) for c in combos)
            floor = data.loc[data.system == system, 'err_floor'].max() if 'err_floor' in data else np.nan
            parts.append(f'{system} at {shots_text(budget)} shots: lowest {_lowest_text(low, sem, n, floor)}'
                         + (f', {self.combination_text(best, combos)}' if keys else '')
                         + (f', with {close - 1} other combination(s) within its SEM' if close > 1 else '')
                         + f'; {int(sum(c[0] <= chem for c in combos))} of {len(combos)} have a geometric mean at or below chemical accuracy')
        if not parts:
            return ''
        return (f"Result at each system's largest budget (geometric-mean error over replicates, multiplicative SEM, per combination of the "
                f"settings that differ; chemical accuracy {chem * 1e3:g} mHa): " + '; '.join(parts) + '.')

    def combination_text(self, best: Mapping[str, Any], combos: list[Combination]) -> str:
        """One setting combination in words; a setting it leaves unset is named only when another combination of its scorer sets it."""
        words = []
        for key, value in best.items():
            if key == 'condition':
                words.append(self.study.experiments[value].label if value in self.study.experiments else str(value))
            elif pd.notna(value):
                words.append(level_label(value, key) if key in ('scorer', 'angles') else f'{plain_title(key)} {level_label(value, key)}')
            elif any(pd.notna(c[3][key]) and c[3].get('scorer') == best.get('scorer') for c in combos):
                words.append(f'{plain_title(key)} not set')
        return ', '.join(words)

    def experiment_text(self, condition: str) -> str:
        """``<directory> (<label>; <code regime, stale tags and sweep commits>)``."""
        label = self.study.experiments[condition].label if condition in self.study.experiments else ''
        inside = '; '.join(part for part in (label, self.experiment_code(condition)) if part)
        return f'{condition} ({inside})' if inside else condition

    def reference_text(self, systems: list[str]) -> str:
        """Each system's reference energy and its source, ``; ``-joined."""
        parts = []
        for system in systems:
            ref = self.refs.get(system)
            if ref is None:
                continue
            how = ('exact FCI of the frame integrals (PyCI; PySCF matrix-free direct CI above 1M determinants)' if ref.source == 'fci'
                   else 'external energy')
            parts.append(f'{system}: {ref.energy:.8f} Ha ({how})')
        return '; '.join(parts)

    def caption(self, data: pd.DataFrame | None, selection: str = '', result: bool = True) -> str:
        """The provenance paragraph of a figure drawn from ``data``: QSENSE rows have a ``condition``, UCJ-SQD rows a ``source`` and ``reps``.
        ``result``: also state what the errors show (:meth:`result_text`) and the reference energies."""
        study = self.study
        frame = data if data is not None else pd.DataFrame()
        qsense = frame[_has(frame, 'condition')]
        ucj = frame[_has(frame, 'source') & _has(frame, 'reps') & ~_has(frame, 'condition')]
        conditions = list(dict.fromkeys(qsense['condition'].dropna().astype(str))) if 'condition' in qsense else []
        systems = list(dict.fromkeys(frame['system'].dropna().astype(str))) if 'system' in frame else []
        parts = [f'Generated {self.date} by sqdlab.report from {Path(study.source).name} at git commit {self.commit[:10]}'
                 + (' (uncommitted changes in the working tree)' if self.dirty else '') + '.']
        if conditions:          # one entry per experiment: its directory, label and the code that produced its data
            parts.append('Experiments: ' + '; '.join(self.experiment_text(c) for c in conditions) + '.')
        if len(ucj):
            sources = ', '.join(dict.fromkeys(ucj['source'].dropna().astype(str)))
            parts.append(f'UCJ-SQD data: {sources} (CCSD-initialized, not optimized, no spin completion). {facts_text(ucj)} {ucj_text(ucj)}'.rstrip())
        if selection:
            parts.append(f'Selection: {selection}.')
        parts.append(f'QSENSE {facts_text(qsense)}' if len(ucj) and len(qsense) else facts_text(qsense))
        found = self.result_text(qsense) if result else ''       # ``result``: whether the rows' errors are what the artefact shows
        parts.append(found)
        if found and (reference := self.reference_text(systems)):        # the reference energies the errors are measured from
            parts.append(f'Reference energy: {reference}.')
        return ' '.join(part for part in parts if part)


def _has(frame: pd.DataFrame, column: str) -> pd.Series:
    """Which rows of ``frame`` have a value in ``column``; none when there is no such column."""
    return frame[column].notna() if column in frame else pd.Series(False, index=frame.index)


def _key_text(key: Any) -> str:
    """A groupby key (one value or a tuple) as words separated by spaces."""
    return ' '.join(map(str, key if isinstance(key, tuple) else (key,)))


def ucj_text(ucj: pd.DataFrame) -> str:
    """The CCSD convergence of each system's (and frame's) UCJ amplitudes and, for one row per budget, the reps of each budget."""
    cell = [c for c in ('system', 'frame') if c in ucj]
    parts = []
    if 'ccsd_status' in ucj and cell:
        status = ucj[[*cell, 'ccsd_status', *(['ccsd_status_source'] if 'ccsd_status_source' in ucj else [])]].drop_duplicates()
        parts.append('CCSD convergence: ' + '; '.join(
            f'{_key_text(tuple(getattr(row, c) for c in cell))}: {row.ccsd_status}'
            + (f' (source: {row.ccsd_status_source})' if 'ccsd_status_source' in status and pd.notna(row.ccsd_status_source) else '')
            for row in status.itertuples() if pd.notna(row.ccsd_status)) + '.')
    if cell and {'shots', 'reps'} <= set(ucj) and not ucj.duplicated([*cell, 'shots']).any():
        fixed = ucj.groupby(cell, sort=False).reps.nunique().eq(1).all()
        parts.append(('UCJ-SQD configuration: ' if fixed else 'Best reps by shot budget: ') + '; '.join(
            f'{_key_text(key)}: ' + (_ucj_configuration_text(group) if fixed else _best_reps_text(group))
            for key, group in ucj.groupby(cell, sort=False)) + '.')
    return ' '.join(parts)


def _ucj_configuration_text(group: pd.DataFrame) -> str:
    """The one UCJ-SQD configuration of a system's rows: ``reps = 3, split spins on``."""
    return (f'reps = {int(group.reps.iloc[0])}'
            + (f', split spins {"on" if str(group.split_spins.iloc[0]) == "True" else "off"}' if 'split_spins' in group else ''))


def _best_reps_text(group: pd.DataFrame) -> str:
    """The reps that won at each shot budget of a system's rows: ``3 at 100,000 shots, ...``."""
    return ', '.join(f'{int(r.reps)} at {int(r.shots):,} shots' for r in group.sort_values('shots').itertuples())


def _column(frame: pd.DataFrame, name: str) -> pd.Series:
    """``frame[name]``, or an empty column when ``frame`` has none."""
    return frame[name] if name in frame else pd.Series(dtype=object)


def facts_text(frame: pd.DataFrame) -> str:
    """``Data: ...`` for the rows of one method: replicates, rounds, angle source, seniority set, frame and rotation; empty without any."""
    facts = []
    counts = replicates_text(_column(frame, 'n') if 'n' in frame else _column(frame, 'n_replicates'),
                             _column(frame, 'shots') if 'shots' in frame else None)
    if counts:
        facts.append(counts)
    if rounds := values_text(_column(frame, 'rounds')):
        facts.append(f'adaptive rounds R = {rounds}')
    if angles := values_text(_column(frame, 'angles'), 'angles'):
        facts.append(f'pair-amplitude (angle) source: {angles.replace(" angles", "")}')
    facts += [f'{text}: {value}' for name, text in DESCRIBED if (value := values_text(_column(frame, name)))]
    return 'Data: ' + '; '.join(facts) + '.' if facts else ''


# a derived setting that two levels must share unless the factor is (or sets) it: the share of the budget spent in round 1
ROUND1_FACTORS = ('rounds', 'round1_share', 'round1_budget_share', 'first_round_uniform_frac', 'first_round_share', 'exploration_first_round',
                  'exploration', 'adaptation')


def plain_title(column: str) -> str:
    """A knob's title as plain caption text: its registry label unless TeX, else the column name (``method`` is the method, not the
    scorer)."""
    title = knob_title(column)
    return column.replace('_', ' ') if '$' in title or column == 'method' else title


def same_level(a: Any, b: Any) -> bool:
    """Whether two factor levels are the same, one of them read back from a CSV (``9.0`` is ``9``, ``True`` is ``True``)."""
    try:
        return float(a) == float(b)
    except (TypeError, ValueError):
        return str(a) == str(b)


def numbers_text(values: Any) -> str:
    """Integers as ``1-3`` when consecutive, else ``1, 4, 5``."""
    numbers = sorted({int(v) for v in values if pd.notna(v)})
    if len(numbers) > 2 and numbers == list(range(numbers[0], numbers[-1] + 1)):
        return f'{numbers[0]}-{numbers[-1]}'
    return ', '.join(map(str, numbers))


SCORER_SETTINGS = ('scorer', 'method', 'amp_access')        # one setting: the scorer is the method with or without amplitude access


def level_name(level: Any, factor: str) -> str:
    """A level in caption text, naming the factor when the level alone is a bare value (``rounds 9``, ``beta 0.5``, ``on``)."""
    text = level_label(level, factor)
    return f'{plain_title(factor)} {text}' if not any(ch.isalpha() for ch in text) or text in ('on', 'off') else text


def levels_text(study: Study, spec: Mapping[str, Any], frame: pd.DataFrame, levels: list[Any]) -> str:
    """Each level's experiments, replicates per cell, rounds and budgets; what all levels share is stated once."""
    factor, cells = spec['factor'], cells_of(frame, spec)
    facts: dict[Any, dict[str, str]] = {}
    for level in levels:
        rows, bits = frame[frame[factor] == level], {}
        if 'condition' in rows:
            bits['from'] = 'from ' + '; '.join(dict.fromkeys(study.experiments[c].label if c in study.experiments else c
                                                             for c in rows.condition.dropna().astype(str)))
        if 'replicate' in rows:
            bits['replicates'] = (f'{replicates_text(rows.replicate.groupby(cells[rows.index]).nunique())} per cell '
                                  f'(folders {numbers_text(rows.replicate)})')
        if 'rounds' in rows and (rounds := values_text(sorted(rows['rounds'].dropna().unique()))):
            bits['rounds'] = f'R = {rounds}'
        if 'shots' in rows and rows.shots.notna().any():
            bits['shots'] = f'{shots_text(rows.shots.min())} to {shots_text(rows.shots.max())} shots'
        facts[level] = bits
    shared = [k for k in facts[levels[0]] if all(facts[level].get(k) == facts[levels[0]][k] for level in levels)]
    text = ('All levels: ' + ', '.join(facts[levels[0]][k] for k in shared) + '. ') if shared else ''
    own = [f'{level_name(level, factor)}: ' + ', '.join(v for k, v in facts[level].items() if k not in shared) for level in levels]
    return text + ('. '.join(o for o in own if not o.endswith(': ')) + '.' if any(not o.endswith(': ') for o in own) else '')


def differences_text(spec: Mapping[str, Any], frame: pd.DataFrame, levels: list[Any]) -> str:
    """The settings besides the factor that differ between the levels (``defined_by``), each with its values grouped: the largest group last."""
    factor, differ = spec['factor'], []
    for column in spec.get('defined_by', []):
        if column == factor or column not in frame or (factor in SCORER_SETTINGS and column in SCORER_SETTINGS):
            continue
        groups: dict[str, list[str]] = {}          # value -> the levels that take it
        for level in levels:
            groups.setdefault(values_text(frame.loc[frame[factor] == level, column], column) or 'not set', []).append(level_name(level, factor))
        if len(groups) > 1:
            largest = max(groups, key=lambda v: len(groups[v]))
            ordered = [*(v for v in groups if v != largest), largest]
            differ.append(f'{plain_title(column)}: ' + '; '.join(
                f'{value} for ' + ('all other levels' if value == largest and len(groups[value]) > 1 else ', '.join(groups[value]))
                for value in ordered))
    return f'Besides {plain_title(factor)}, the levels differ in ' + ' | '.join(differ) + '.' if differ else ''


def confound_text(spec: Mapping[str, Any], frame: pd.DataFrame, warn: bool) -> str:
    """A caution when, within a block, the levels spend different shares of the budget in round 1 although the factor is not about it."""
    factor = spec['factor']
    blocks = [c for c in dict.fromkeys(['system', 'rounds', *spec.get('blocks', []), *([spec['interaction']] if spec.get('interaction') else [])])
              if c in frame]
    if factor in ROUND1_FACTORS or 'round1_budget_share' not in frame or not blocks:
        return ''
    if not (frame.dropna(subset=['round1_budget_share']).groupby(blocks, dropna=False).round1_budget_share.nunique() > 1).any():
        return ''
    reason = (f'at the same system and R the levels spend different shares of the budget in round 1, so the contrast of {plain_title(factor)} '
              'is confounded with the round-1 budget')
    if warn:
        print(f'warning: {spec["name"]}: {reason}')
    return f'Caution: {reason}.'


def left_out_text(spec: Mapping[str, Any], frame: pd.DataFrame, every: pd.DataFrame) -> str:
    """The runs pairing left out (``frame`` is a row subset of ``every``) and the cells with a single level, which enter no test."""
    factor, parts = spec['factor'], []
    left = every.loc[every.index.difference(frame.index)]
    if len(left):
        cells = cells_of(every, spec)
        dropped = '; '.join(f'{system}: folders {numbers_text(g.replicate)} in {cells[g.index].nunique()} cell(s) (only at '
                            f'{", ".join(dict.fromkeys(level_name(v, factor) for v in g[factor]))})'
                            for system, g in left.groupby('system', sort=False))
        parts.append('Paired: in each cell (system, budget and every other setting) every column and test uses only the replicates present at '
                     f'every level there; left out: {dropped}.')
    single = frame.loc[frame.index.difference(contrasted(frame, spec).index)]
    if len(single):
        parts.append(f'{len(single)} run(s) in cells with a single level are shown but enter no test.')
    return ' '.join(parts)


def paired_result_text(spec: Mapping[str, Any], levels: list[Any], effects: pd.DataFrame | None, tests: pd.DataFrame | None) -> str:
    """Each level against the reference, per ``curves_by`` value: the paired fold at each panel's largest budget and over all budgets
    (Wilcoxon); levels with the same numbers share one sentence."""
    factor, reference, by = spec['factor'], spec['reference'], spec.get('curves_by')
    def own(table: pd.DataFrame | None, value: Any) -> pd.DataFrame:
        """The rows of ``table`` for this ablation, at the ``curves_by`` value ``value``."""
        if table is None or table.empty or 'ablation' not in table:
            return pd.DataFrame()
        mine = table[table.ablation == spec['name']]
        return mine[mine[by].map(lambda v: same_level(v, value))] if by and by in mine else mine
    values = list(pd.unique(tests[tests.ablation == spec['name']][by])) if by and tests is not None and by in tests else [None]
    sentences = []
    for value in values:
        found: dict[str, list[str]] = {}
        effects_here, tests_here = own(effects, value), own(tests, value)
        for level in levels:
            if level == reference:
                continue
            bits = []
            mine = effects_here[effects_here.level.map(lambda v: same_level(v, level))] if len(effects_here) else effects_here
            if len(mine):
                panels = ['system', *(c for c in mine
                                      if c not in EFFECT_COLUMNS and c != by and mine[c].notna().any())]      # the row knobs of the effects
                last = mine[mine.shots == mine.groupby(panels, dropna=False).shots.transform('max')]
                low, high = f'{last.fold.min():.2g}', f'{last.fold.max():.2g}'
                bits.append(f"at each panel's largest budget the paired fold is {low}" + (f' to {high}' if high != low else '')
                            + f', below 1 in {int((last.fold < 1).sum())} of {len(last)} panels')
            if len(tests_here):
                pooled = tests_here[(tests_here.test == 'paired_wilcoxon') & tests_here.level.map(lambda v: same_level(v, level))]
                if len(pooled) and pd.notna(pooled.fold.iloc[0]):
                    t = pooled.iloc[0]
                    test = f'Wilcoxon p = {t.p:.2g}, BH q = {t.q:.2g}' if pd.notna(t.p) else 'no test: too few replicates'
                    bits.append(f'over all budgets {t.fold:.2g} ({test}' + (f', {int(t.n)} replicates)' if pd.notna(t.n) else ')'))
            if bits:
                found.setdefault('; '.join(bits), []).append(level_name(level, factor))
        prefix = f'{level_label(value, by)}: ' if by else ''
        sentences += [f'Result, {prefix}{", ".join(names)} over {level_name(reference, factor)}{" (each)" if len(names) > 1 else ""}: {text}.'
                      for text, names in found.items()]
    return ' '.join(sentences)


def contrast_text(study: Study, spec: Mapping[str, Any], frame: pd.DataFrame, every: pd.DataFrame | None = None,
                  effects: pd.DataFrame | None = None, tests: pd.DataFrame | None = None, *, warn: bool = False) -> str:
    """What one declared ablation or comparison shows, read off its rows: levels, other differences, a round-1 confound, unpaired runs,
    result. ``every``: the rows before pairing; ``effects``, ``tests``: the paired results; ``warn``: print the confound."""
    levels = [level for level in spec['levels'] if level in set(frame[spec['factor']])]
    if not levels:
        return ''
    parts = [levels_text(study, spec, frame, levels), differences_text(spec, frame, levels), confound_text(spec, frame, warn),
             left_out_text(spec, frame, every) if every is not None else '', paired_result_text(spec, levels, effects, tests)]
    return ' '.join(part for part in parts if part)


def first_sentence(text: str) -> str:
    """The text up to its first full stop followed by a space (the short caption)."""
    text = text.strip()
    end = text.find('. ')
    return text if end < 0 else text[:end]


def figure_tex(name: str, description: str, provenance: str, family: str = '', conditions: tuple[str, ...] = (),
               replicates: tuple[str, ...] = ()) -> str:
    """The ``figure`` environment of ``<name>.pdf`` (relative to the ``.tex``), with ``\\caption[short]{long}`` and ``fig:<family>:<name>``.
    ``conditions``: the box's lines when the caption holds them; ``replicates``: the exact replicate counts."""
    short = escape_outside_math(first_sentence(description).rstrip('.'))
    held = (' Held fixed: ' + '; '.join(escape_outside_math(line) for line in conditions) + '.') if conditions else ''
    counts = ''.join(' ' + escape_outside_math(line) + '.' for line in replicates)
    long = escape_outside_math(description.strip()) + counts + held + ' ' + escape_outside_math(provenance)    # labels keep their math
    label = f'fig:{family}:{name}' if family else f'fig:{name}'
    return ('\\begin{figure}[htbp]\n\\centering\n'
            f'\\includegraphics[width=\\linewidth,height=.6\\textheight,keepaspectratio]{{{name}.pdf}}\n'
            f'\\caption[{{{short}}}]{{{long}}}\n\\label{{{label}}}\n\\end{{figure}}\n')


def write_figure_tex(path: Path, description: str, provenance: str, conditions: tuple[str, ...] = (), replicates: tuple[str, ...] = ()) -> None:
    """``<path>.tex`` next to ``<path>.pdf``."""
    path = Path(path)
    path.with_name(path.name + '.tex').write_text(figure_tex(path.name, description, provenance, path.parent.name, conditions, replicates))


def all_figures_tex(names: list[str]) -> str:
    """A LaTeX document of the figures (``<family>/<name>``), one a page: the ``\\clearpage`` after each keeps the float queue empty,
    which a document of floats alone jams at the first tall one."""
    text = ('\\documentclass{article}\n\\usepackage[margin=2cm]{geometry}\n\\usepackage{graphicx}\n\\usepackage[T1]{fontenc}\n'
            '\\usepackage{float}\n\\usepackage{caption}\n'
            '\\captionsetup{font=scriptsize,justification=raggedright,singlelinecheck=false}\n\\begin{document}\n')
    for name in names:
        family = name.rsplit('/', 1)[0]
        text += f'\\graphicspath{{{{{family}/}}}}\n\\input{{{name}.tex}}\n\\clearpage\n'
    return text + '\\end{document}\n'
