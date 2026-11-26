"""How good the states an adaptive run drew its shots from are (``[diagnostics] preparation_state_analyses = true``, off by default), next to
the fidelity of its subspace ground states (``sqdlab.round_states``; sqdlab.figures.infidelity_by_round draws 1 - F_prep of each round's
shots with them): for every round of every run, from that round's draws alone and from every draw through it,

    csv/preparation_state_fidelity.csv   one row per run, round and ``scope`` (``round``: the round's shots; ``through_round``: every shot of
                                         rounds 1..r): the shots (total, covered, missing and why), the preparations drawn from, the
                                         preparation fidelity F_prep, the distribution fidelity F_dist of the raw preparation distribution q
                                         (before spin completion: not the distribution of the collected space), the determinants with q > 0 and
                                         the FCI weight on them, the phase check, and the reference fidelities: psi_0 of round r - 1 (BEFORE
                                         the round: the state its allocation, and under psi_0-referenced angles its new states, were built
                                         from; none in round 1) and psi_0 of round r (AFTER the round), from csv/round_state_fidelity.csv
    round_diagnostics.md                 (appended) the coverage (every funded shot, covered or missing and why) and the cost

Terms are defined in ``sqdlab.subspace_states``: a preparation phi_j is a UCSF state a round funded (shots > 0), as the run sampled it, with
w_j = shots_j / total shots; F_prep = sum_j w_j |<Psi_FCI|phi_j>|^2 (a mixture, never a coherent sum), q_d = sum_j w_j |<d|phi_j>|^2 and
F_dist = (sum_d sqrt(q_d |<d|Psi_FCI>|^2))^2, both over the preparations' determinants only (no density matrix). A run with flat draws
(``flat_sampling_within_each_state``) drew 1/n per listed determinant: its q_d is that law's, and it has no F_prep (no state was prepared).

Shots come from the run's round_history (shots_round_total of every state and round; the export's active shots must agree). The states are
rebuilt from main.py's caches (sqdlab.ucsf_states.RunStates.round_preparations), each as the round sampled it: a state admitted in round
t >= 2 under psi_0-referenced angles is the rebuild of round t and keeps it (adaptive_sample never rebuilds a sampled state), so no round
is rebuilt with later angles; a state whose preparation cannot be rebuilt (no export to key its rebuild, a cache miss) is missing, its
shots counted in ``shots_missing`` with the reason, and F_prep and F_dist are reported only when no shot of the scope is missing. Runs
without an export are covered whenever their states need no psi_0 (fixed-reference angles, and round 1 of every run).

The UCSF amplitudes are in the interleaved phase convention and go into PySCF's layout with a sign per determinant
(``subspace_states.ucsf_vector``). The phase check recomputes, for every state admitted in round r >= 2 of an exported run, the capture
fraction v^2 / ||r||^2 (v = <phi|H|psi_0>, against psi_0 of round r - 1) the run recorded in the interleaved convention; above
PHASE_CHECK_TOL F_prep is not reported for the run (F_dist needs only |amplitude|^2).

Expensive: rebuilding the states (up to ~10 s a run at N2 (10e,14o) with psi_0-referenced angles), and the phase check's H psi_0 over the
whole determinant space (~1 s a round at N2 (10e,14o)); F_prep and F_dist touch only the preparations' determinants. Results are cached per
run (its round_history, export, record and FCIDUMP contents) in ``<report output>/cache/preparation_states``, which the report keeps;
delete it to retry runs whose caches were missing.
"""
from __future__ import annotations

import hashlib
import json
import re
import time
import warnings
from pathlib import Path
from typing import Any, Callable

import numpy as np
import pandas as pd

from . import subspace_states as kernel
from .config import Study
from .layout import REPO_ROOT, display_path, repo_relative
from .registry import KNOBS
from .round_states import CELL_COLUMNS, Reference, References, _cached, _sample_config, exported_fcidump, file_hash, rerun_folder, rerun_record
from .rounds import matched_histories
from .store import read
from .ucsf_states import RunStates, StateCacheMiss
from .extension_points import ReportInputs, analysis_step

CACHE_VERSION = 1
PHASE_CHECK_TOL = 1e-8          # |recomputed - recorded capture fraction| above it: the PySCF phases of the states are wrong
QUALITY = ('preparation_fidelity', 'distribution_fidelity', 'distribution_support', 'fci_weight_on_support')


def enabled(study: Study) -> bool:
    return bool(study.sections.get('diagnostics', {}).get('preparation_state_analyses', False))


def exported_states(study: Study, path: Path, found: pd.DataFrame, identity: dict) -> tuple[Path | None, dict | None, str]:
    """(round_psi0 file, main.py arguments, source) of a matched run, as sqdlab.round_states finds them: its own export and record
    ('record'), a declared rerun's export and record ('rerun'), else no file and its own record ('none'; None without a unique one)."""
    name = path.with_name(path.name.replace('round_history_', 'round_psi0_', 1)).with_suffix('.npz').name
    if (path.parent / name).exists():
        return path.parent / name, _sample_config(found), 'record'
    folder = rerun_folder(study, path, identity['condition'])
    record = rerun_record(folder, identity) if folder is not None else None
    if record is not None and (folder / name).exists():
        return folder / name, record['config'], 'rerun'
    return None, _sample_config(found), 'none'


def run_fcidump(exported: Any, config: dict | None) -> str | None:
    """The FCIDUMP of a run, repo-relative: the export's, else its record's input; None when not in this checkout."""
    if exported is not None:
        return exported_fcidump(exported)
    if config is None:
        return None
    path = repo_relative(str(config['input_molecule']))
    return path if (REPO_ROOT / path).exists() else None


def cache_path(cache: Path, history: Path, state_file: Path | None, config: dict | None, fcidump: str | None) -> Path:
    """Where a run's results are kept: the contents of everything they are computed from name them."""
    record = hashlib.sha256(json.dumps(config, sort_keys=True, default=str).encode()).hexdigest()[:16]
    parts = [file_hash(history), file_hash(state_file) if state_file else 'noexport', record,
             file_hash(REPO_ROOT / fcidump) if fcidump else 'nofcidump']
    return cache / f'{"_".join(parts)}_v{CACHE_VERSION}.json'


def funded_shots(history: pd.DataFrame) -> dict[int, dict[str, int]]:
    """{round: {uid: shots}} of the states each round funded (shots_round_total > 0); a funded state must be active."""
    funded = history[history['shots_round_total'].fillna(0) > 0]
    if (funded['active'] != 1).any():
        raise ValueError('round_history funds a state that is not active')
    return {int(r): dict(zip(rows['uid'].astype(str), rows['shots_round_total'].astype(int))) for r, rows in funded.groupby('round')}


def check_export_shots(exported: Any, active: dict[int, list[str]], funded: dict[int, dict[str, int]]) -> None:
    """The export's active states and shots of every exported round must be round_history's."""
    for r in (int(x) for x in exported['round']):
        shots = dict(zip((str(u) for u in exported[f'active_uids_round{r}']), (int(n) for n in exported[f'active_shots_round{r}'])))
        if set(shots) != set(active.get(r, ())) or {u: n for u, n in shots.items() if n > 0} != funded.get(r, {}):
            raise ValueError(f'round {r}: the export\'s active states or shots are not round_history\'s')


def phase_check_sigma(exported: Any, reference: Reference, r: int) -> np.ndarray | None:
    """H psi_0 of round r - 1 over the whole determinant space (without the core energy), None when round r - 1 was not exported."""
    rounds = [int(x) for x in exported['round']]
    if r - 1 not in rounds:
        return None
    hamiltonian = reference.hamiltonian
    size = int(exported['bag_size'][rounds.index(r - 1)])
    addresses = kernel.string_addresses(exported['alpha_strings'][:size], exported['beta_strings'][:size], hamiltonian.norb, hamiltonian.nelec)
    return hamiltonian.apply(kernel.embed(exported[f'coefficients_round{r - 1}'], addresses, hamiltonian.size))


def run_rows(history: pd.DataFrame, config: dict | None, exported: Any, reference: Callable[[], Reference] | None) -> dict:
    """The rows of one run (``reference``: loads the FCI reference; None when the FCIDUMP is not in this checkout), the phase-check failure
    if any, and the seconds spent rebuilding the states, on F_prep and F_dist, and on the phase check."""
    seconds = dict(rebuild=0.0, quality=0.0, phase_check=0.0)
    funded = funded_shots(history)
    active = {int(r): rows.loc[rows['active'] == 1, 'uid'].astype(str).tolist() for r, rows in history.groupby('round')}
    if exported is not None:
        check_export_shots(exported, active, funded)
    why_all = ('the run has no unique sample record (its main.py arguments)' if config is None else
               'its FCIDUMP is not in this checkout' if reference is None else None)
    states, missing = {}, {}
    if why_all is None:
        start = time.perf_counter()
        try:
            states, missing = RunStates(config).round_preparations(active, history, exported)
        except StateCacheMiss as exc:
            why_all = str(exc)
        seconds['rebuild'] = time.perf_counter() - start
    if why_all is not None:
        states, missing = {r: {} for r in active}, {r: dict.fromkeys(uids, why_all) for r, uids in active.items()}
    vectors, rows, phase = {}, [], dict(states=0, max_difference=0.0)
    hamiltonian = reference().hamiltonian if why_all is None else None
    # Flat draws (1/n per listed determinant): F_dist of that law; no state was prepared, so no F_prep. The phase check keeps the UCSF
    # amplitudes, which admission's capture fraction still reads.
    flat = config is not None and KNOBS['flat_sampling_within_each_state'].read(config)

    def vector(uid: str, state: Any) -> tuple[tuple[str, str], tuple[np.ndarray, np.ndarray]]:
        """The preparation version of a state (its uid and amplitudes) and its PySCF vector (subspace_states.ucsf_vector), made once."""
        version = (uid, hashlib.sha256(np.asarray(state[2], dtype=float).tobytes()).hexdigest()[:16])
        if version not in vectors:
            vectors[version] = kernel.ucsf_vector(np.array([np.asarray(o) for o in state[0]]), state[2], hamiltonian.norb, hamiltonian.nelec)
        return version, vectors[version]

    through = dict(entries=[], shots=0, missing=0, why=set(), versions=set())
    for r in sorted(active):
        start = time.perf_counter()
        entries, versions, shots_missing, why = [], set(), 0, set()
        for uid, shots in funded.get(r, {}).items():
            if uid in states[r]:
                version, (addresses, amplitudes) = vector(uid, states[r][uid])
                entries.append((addresses, np.ones(len(addresses)) if flat else amplitudes, shots))
                versions.add(version)
            elif uid in missing[r]:
                shots_missing += shots
                why.add(missing[r][uid])
            else:
                raise ValueError(f'round {r}: funded state {uid} is not active')
        through['entries'] += entries
        through['shots'] += sum(funded.get(r, {}).values())
        through['missing'] += shots_missing
        through['why'] |= why
        through['versions'] |= versions
        scopes = {'round': (entries, sum(funded.get(r, {}).values()), shots_missing, why, versions),
                  'through_round': (through['entries'], through['shots'], through['missing'], through['why'], through['versions'])}
        quality = {}
        for scope, (batch, total, lost, _, _) in scopes.items():
            quality[scope] = (kernel.preparation_quality(batch, reference().vector) if batch and lost == 0
                              else dict.fromkeys(QUALITY, np.nan))
            if flat:
                quality[scope]['preparation_fidelity'] = np.nan
        seconds['quality'] += time.perf_counter() - start
        round_phase = dict(states=0, max_difference=np.nan)
        if exported is not None and r > 1 and hamiltonian is not None:
            start = time.perf_counter()
            recorded = history[(history['round'] == r) & history['admission_capture_fraction'].notna()].set_index('uid')['admission_capture_fraction'] \
                if 'admission_capture_fraction' in history else pd.Series(dtype=float)
            newly = [u for u in active[r] if u not in set(active.get(r - 1, ())) and u in states[r] and u in recorded.index]
            sigma = phase_check_sigma(exported, reference(), r) if newly else None
            if sigma is not None:
                differences = []
                for uid in newly:
                    _, (addresses, amplitudes) = vector(uid, states[r][uid])
                    differences.append(abs(kernel.capture_fraction(addresses, amplitudes, sigma) - float(recorded[uid])))
                round_phase = dict(states=len(differences), max_difference=float(np.nanmax(differences)))
                phase = dict(states=phase['states'] + len(differences), max_difference=max(phase['max_difference'], round_phase['max_difference']))
            seconds['phase_check'] += time.perf_counter() - start
        for scope, (_, total, lost, reasons, kinds) in scopes.items():
            check = round_phase if scope == 'round' else phase
            rows.append(dict(round=r, scope=scope, shots_total=total, shots_covered=total - lost, shots_missing=lost,
                             missing_reason=' | '.join(sorted(reasons)), n_preparations=len(kinds), **quality[scope],
                             phase_check_states=check['states'], phase_check_max_difference=check['max_difference'] if check['states'] else np.nan))
    failed = phase['states'] and phase['max_difference'] > PHASE_CHECK_TOL
    if failed:
        for row in rows:
            row['preparation_fidelity'] = np.nan
    return dict(rows=rows, seconds=seconds,
                issue=f'phase check failed (capture fraction off by {phase["max_difference"]:.2e}): F_prep not reported' if failed else None)


def unanalysed_rows(history: pd.DataFrame, why: str) -> list[dict]:
    """The rows of a run that could not be analysed: every funded shot missing, for ``why``."""
    shots = history[history['shots_round_total'].fillna(0) > 0].groupby('round')['shots_round_total'].sum()
    totals = {int(r): int(shots.get(r, 0)) for r in sorted(history['round'].unique())}
    return [dict(round=r, scope=scope, shots_total=total, shots_covered=0, shots_missing=total, missing_reason=why, n_preparations=0,
                 **dict.fromkeys(QUALITY, np.nan), phase_check_states=0, phase_check_max_difference=np.nan)
            for r in totals for scope, total in (('round', totals[r]), ('through_round', sum(v for k, v in totals.items() if k <= r)))]


def run(study: Study, runs: pd.DataFrame, *, samples: pd.DataFrame | None = None, output_dir: str | Path | None = None) -> None:
    """Write csv/preparation_state_fidelity.csv (empty when the analyses are off) and append the coverage and cost to round_diagnostics.md."""
    output = Path(output_dir or study.output_dir)
    (output / 'csv').mkdir(parents=True, exist_ok=True)
    rows, issues, costs = [], [], []
    if enabled(study):
        cache, references = output / 'cache' / 'preparation_states', References(study)
        matches, _ = matched_histories(study, runs, samples)
        for path, found, identity in sorted(matches, key=lambda m: str(m.identity['system'])):
            state_file, config, source = exported_states(study, path, found, identity)
            exported = np.load(state_file) if state_file is not None else None
            try:
                fcidump = run_fcidump(exported, config)
                reference = (lambda f=fcidump, s=identity['system']: references(f, s)) if fcidump else None
                target = cache_path(cache, path, state_file, config, fcidump)
                cached = target.exists()
                result = _cached(target, lambda: run_rows(pd.read_csv(path), config, exported, reference))
                costs.append(dict(cached=cached, **result['seconds']))
            except ValueError as exc:            # inconsistent records: every shot listed as missing, nothing kept (a later report retries)
                result = dict(rows=unanalysed_rows(pd.read_csv(path), f'not analysed: {exc}'), issue=f'not analysed: {exc}')
            finally:
                if exported is not None:
                    exported.close()
            cell = {**{c: identity[c] for c in CELL_COLUMNS if c in identity}, 'history_file': identity['history_file']}
            rows += [{**cell, **row, 'export': source} for row in result['rows']]
            if result['issue']:
                issues.append(dict(file=display_path(path), issue=result['issue']))
    frame = with_reference_fidelity(pd.DataFrame(rows), read(output, 'round_state_fidelity'))
    frame.to_csv(output / 'csv' / 'preparation_state_fidelity.csv', index=False)
    if enabled(study):
        if issues:
            warnings.warn(f'{len(issues)} runs\' preparations not (fully) analysed; see the report\'s round_diagnostics.md', stacklevel=2)
        with (output / 'round_diagnostics.md').open('a') as handle:
            handle.write(coverage_text(frame, pd.DataFrame(costs), issues))


@analysis_step(position=80)
def step_of_a_report(inputs: ReportInputs) -> None:
    """The fidelity of the sampled preparations."""
    run(inputs.study, inputs.runs, samples=inputs.samples, output_dir=inputs.output)


def with_reference_fidelity(frame: pd.DataFrame, states: pd.DataFrame) -> pd.DataFrame:
    """``frame`` with the fidelity of psi_0 of round r - 1 (before the round) and of round r (after it), from csv/round_state_fidelity.csv
    (NaN for a run that exported no states, and before round 1)."""
    if frame.empty:
        return frame
    if states.empty or 'history_file' not in states:
        return frame.assign(psi0_before_round_fidelity=np.nan, psi0_after_round_fidelity=np.nan)
    psi0 = states.loc[states.state == 'round_psi0', ['history_file', 'round', 'fidelity']].astype({'round': int})
    before = psi0.assign(round=psi0['round'] + 1).rename(columns={'fidelity': 'psi0_before_round_fidelity'})
    after = psi0.rename(columns={'fidelity': 'psi0_after_round_fidelity'})
    return (frame.merge(before, on=['history_file', 'round'], how='left', validate='many_to_one')
                 .merge(after, on=['history_file', 'round'], how='left', validate='many_to_one'))


def reason_kinds(reasons: Any) -> str:
    """The distinct reasons of a ``missing_reason`` field (`` | `` between them) without their round numbers: one entry per kind of miss."""
    return ' | '.join(sorted({re.sub(r'^round \d+: ', '', part) for part in str(reasons).split(' | ') if part and part != 'nan'}))


def coverage_text(frame: pd.DataFrame, costs: pd.DataFrame, issues: list[dict]) -> str:
    """round_diagnostics.md's section on the preparation diagnostics: every funded shot, covered or missing and why, and the cost."""
    lines = ['', '## Preparation diagnostics: coverage and cost', '']
    if frame.empty:
        return '\n'.join([*lines, 'No run with a round_history file.', ''])
    rounds = frame[frame.scope == 'round']
    per_run = rounds.groupby('history_file')[['shots_total', 'shots_missing']].sum()
    complete, none = (per_run.shots_missing == 0).sum(), (per_run.shots_missing == per_run.shots_total).sum()
    total, missing = int(per_run.shots_total.sum()), int(per_run.shots_missing.sum())
    lines += [f'- runs: {len(per_run)} with a round_history; every funded shot covered in {complete}, some in {len(per_run) - complete - none}, '
              f'none in {none}',
              f'- funded shots: {total - missing:,} of {total:,} covered ({(total - missing) / total:.1%}); F_prep and F_dist are reported only '
              'for a round (or rounds 1..r) without a missing shot']
    lost = rounds[rounds.shots_missing > 0]
    for reason, group in lost.assign(missing_reason=lost.missing_reason.map(reason_kinds)).groupby('missing_reason'):
        lines.append(f'  - missing ({group.history_file.nunique()} runs, {int(group.shots_missing.sum()):,} shots): {reason}')
    checked = rounds[rounds.phase_check_states > 0]
    if len(checked):
        lines.append(f'- phase check: {int(checked.phase_check_states.sum()):,} admitted states in {checked.history_file.nunique()} exported runs, '
                     f'largest |recomputed - recorded capture fraction| {checked.phase_check_max_difference.max():.1e} (tolerance {PHASE_CHECK_TOL:g})')
    if len(costs):
        fresh = costs[~costs.cached]
        lines.append(f'- cost when computed (seconds, summed over runs; {int(costs.cached.sum())} of {len(costs)} runs read from the cache this time): '
                     f'rebuilding the states {costs.rebuild.sum():.0f} (largest run {costs.rebuild.max():.1f}), F_prep and F_dist '
                     f'{costs.quality.sum():.0f} (largest {costs.quality.max():.1f}), phase check {costs.phase_check.sum():.0f} '
                     f'(largest {costs.phase_check.max():.1f}); computed now: {len(fresh)} runs')
    lines += [f'- `{issue["file"]}`: {issue["issue"]}' for issue in issues]
    return '\n'.join([*lines, ''])
