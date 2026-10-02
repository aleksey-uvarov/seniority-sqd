"""What a figure was made from, and the ``.tex`` written next to it: a ``figure`` environment with the PDF, a short caption and a
long caption that states the date, the study, the datasets and their provenance (replicates, rounds, angle source, rotation, the
code regimes and stale tags of the data, the git commit and the reference-energy source)."""
from __future__ import annotations

import json
import subprocess
from functools import lru_cache
from collections.abc import Mapping
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any

import pandas as pd

from .config import Study
from .layout import REPO_ROOT
from .latex import escape
from .plots import count_text, values_text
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


@dataclass
class Provenance:
    """Everything a caption states that does not depend on the figure: the run of the report, the code of each experiment's data
    (regime and stale tags, from ``sqdlab.legacy.windows.annotate``) and the reference energies."""
    study: Study
    date: str
    commit: str
    dirty: bool
    refs: Mapping[str, SystemReference]
    code: pd.DataFrame = field(default_factory=lambda: pd.DataFrame(columns=CODE_COLUMNS))

    @classmethod
    def build(cls, study: Study, refs: Mapping[str, SystemReference], runs: pd.DataFrame | None = None, issues: Any = None) -> Provenance:
        """``runs`` and the loader's ``issues`` (the report that ``load_runs`` returned) give the code regimes; without them the
        captions leave those out."""
        commit, dirty = git_state()
        code = pd.DataFrame(columns=CODE_COLUMNS)
        if runs is not None and issues is not None and len(runs):
            from .legacy.windows import annotate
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
                         + ('; MP2 clip sensitivity not evaluable (its orbital-energy source is forbidden or unreadable)' if rows.clip_unknown.astype(bool).any() else ''))
        if condition in self.study.experiments:
            commits = sweep_commits(REPO_ROOT / self.study.experiments[condition].path)
            parts.append('sweep commit ' + ', '.join(commits) if commits else 'no sweep manifest (legacy data)')
        return '; '.join(parts)

    def reference_text(self, systems: list[str]) -> str:
        parts = []
        for system in systems:
            ref = self.refs.get(system)
            if ref is None:
                continue
            how = 'PyCI exact FCI of the frame integrals' if ref.source == 'fci' else 'external energy'
            parts.append(f'{system}: {ref.energy:.8f} Ha ({how})')
        return '; '.join(parts)

    def caption(self, data: pd.DataFrame | None, selection: str = '') -> str:
        """The provenance paragraph of a figure drawn from ``data`` (rows with any of the columns ``condition``, ``system``, ``frame``,
        ``senset``, ``angles``, ``rounds``, ``pp_rot``, ``n`` or ``n_replicates``). QSENSE rows are those with an experiment (``condition``); UCJ-SQD
        rows have a ``source`` and ``reps`` and no experiment and are described apart; other rows (HCI) add nothing but their systems."""
        study = self.study
        frame = data if data is not None else pd.DataFrame()
        marked = lambda name: frame[name].notna() if name in frame else pd.Series(False, index=frame.index)     # noqa: E731
        qsense, ucj = frame[marked('condition')], frame[marked('source') & marked('reps') & ~marked('condition')]
        conditions = list(dict.fromkeys(qsense['condition'].dropna().astype(str))) if 'condition' in qsense else []
        systems = list(dict.fromkeys(frame['system'].dropna().astype(str))) if 'system' in frame else []
        parts = [f'Generated {self.date} by sqdlab.report from {Path(study.source).name} at git commit {self.commit[:10]}'
                 + (' (uncommitted changes in the working tree)' if self.dirty else '') + '.']
        if conditions:
            parts.append('Experiments: ' + '; '.join(f'{c} ({study.experiments[c].label})' if c in study.experiments else c for c in conditions) + '.')
        if len(ucj):
            sources = ', '.join(dict.fromkeys(ucj['source'].dropna().astype(str)))
            parts.append(f'UCJ-SQD data: {sources} (CCSD-initialized, not optimized, no spin completion). {facts_text(ucj)} {ucj_text(ucj)}'.rstrip())
        if selection:
            parts.append(f'Selection: {selection}.')
        parts.append(f'QSENSE {facts_text(qsense)}' if len(ucj) and len(qsense) else facts_text(qsense))
        parts += [f'{condition}: {code}.' for condition in conditions if (code := self.experiment_code(condition))]
        if reference := self.reference_text(systems or list(study.systems)):
            parts.append(f'Reference energy: {reference}.')
        return ' '.join(part for part in parts if part)


def ucj_text(ucj: pd.DataFrame) -> str:
    """The CCSD convergence status of each system's (and orbital frame's) UCJ amplitudes with its source, and, when the rows are the best reps of
    each shot budget (one per system, frame and budget), the reps that won."""
    cell = [c for c in ('system', 'frame') if c in ucj]
    name = lambda key: ' '.join(map(str, key if isinstance(key, tuple) else (key,)))     # noqa: E731
    parts = []
    if 'ccsd_status' in ucj and cell:
        status = ucj[[*cell, 'ccsd_status', *(['ccsd_status_source'] if 'ccsd_status_source' in ucj else [])]].drop_duplicates()
        parts.append('CCSD convergence: ' + '; '.join(
            f'{name(tuple(getattr(row, c) for c in cell))}: {row.ccsd_status}'
            + (f' (source: {row.ccsd_status_source})' if 'ccsd_status_source' in status and pd.notna(row.ccsd_status_source) else '')
            for row in status.itertuples() if pd.notna(row.ccsd_status)) + '.')
    if cell and {'shots', 'reps'} <= set(ucj) and not ucj.duplicated([*cell, 'shots']).any():
        fixed = ucj.groupby(cell, sort=False).reps.nunique().eq(1).all()
        parts.append(('UCJ-SQD configuration: ' if fixed else 'Best reps by shot budget: ') + '; '.join(
            f'{name(key)}: ' + (f'reps = {int(group.reps.iloc[0])}' + (f', split spins {"on" if str(group.split_spins.iloc[0]) == "True" else "off"}' if 'split_spins' in group else '')
                                if fixed else ', '.join(f'{int(r.reps)} at {int(r.shots):,} shots' for r in group.sort_values('shots').itertuples()))
            for key, group in ucj.groupby(cell, sort=False)) + '.')
    return ' '.join(parts)


def facts_text(frame: pd.DataFrame) -> str:
    """``Data: ...`` for the rows of one method: replicates, rounds, angle source, seniority set, frame and rotation; empty without any."""
    column = lambda name: frame[name] if name in frame else pd.Series(dtype=object)     # noqa: E731
    facts = []
    if counts := count_text(column('n') if 'n' in frame else column('n_replicates')):
        facts.append(f'replicates n = {counts}')
    if rounds := values_text(column('rounds')):
        facts.append(f'adaptive rounds R = {rounds}')
    if angles := values_text(column('angles'), 'angles'):
        facts.append(f'pair-amplitude (angle) source: {angles.replace(" angles", "")}')
    facts += [f'{text}: {value}' for name, text in DESCRIBED if (value := values_text(column(name)))]
    return 'Data: ' + '; '.join(facts) + '.' if facts else ''


def first_sentence(text: str) -> str:
    """The text up to its first full stop followed by a space (the short caption)."""
    text = text.strip()
    end = text.find('. ')
    return text if end < 0 else text[:end]


def figure_tex(name: str, description: str, provenance: str, family: str = '') -> str:
    """The ``figure`` environment of ``<name>.pdf``: ``\\caption[short]{long}``. The PDF is referenced by its file name, relative to the ``.tex``
    (and capped to the page height); the label is ``fig:<family>:<name>``, since figures of two families can share a name."""
    short = escape(first_sentence(description).rstrip('.'))
    long = escape(description.strip()) + ' ' + escape(provenance)
    label = f'fig:{family}:{name}' if family else f'fig:{name}'
    return ('\\begin{figure}[htbp]\n\\centering\n'
            f'\\includegraphics[width=\\linewidth,height=.6\\textheight,keepaspectratio]{{{name}.pdf}}\n'
            f'\\caption[{{{short}}}]{{{long}}}\n\\label{{{label}}}\n\\end{{figure}}\n')


def write_figure_tex(path: Path, description: str, provenance: str) -> None:
    """``<path>.tex`` next to ``<path>.pdf``."""
    path = Path(path)
    path.with_name(path.name + '.tex').write_text(figure_tex(path.name, description, provenance, path.parent.name))


def all_figures_tex(names: list[str]) -> str:
    """A LaTeX document that collects the figures (``<family>/<name>``, in order); each ``.tex`` finds its PDF through ``\\graphicspath``."""
    text = ('\\documentclass{article}\n\\usepackage[margin=2cm]{geometry}\n\\usepackage{graphicx}\n\\usepackage[T1]{fontenc}\n'
            '\\usepackage{float}\n\\usepackage{caption}\n\\captionsetup{font=scriptsize,justification=raggedright,singlelinecheck=false}\n\\begin{document}\n')
    for name in names:
        family = name.rsplit('/', 1)[0]
        text += f'\\graphicspath{{{{{family}/}}}}\n\\input{{{name}.tex}}\n'
    return text + '\\clearpage\n\\end{document}\n'
