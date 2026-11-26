"""The diagnostics of one setting of a factorial grid of the new loop (owner, 2026-11-25: "we should have a set of diagnostic plots for
these runs as well, like the previous sqdlab runs. I am now also interested in the number of shots per state per run and the remaining CI
weight per state per run").

A study declares the setting in ``[[rounds_decided_during_the_run.setting_diagnostics]]``, as a surface does (``name``, ``title``, ``design``,
``held``: one level for every factor of the design, a declared or an extension level) and ``remaining_exact_weight`` (off unless true):

    name = "chemical_accuracy_at_every_system"
    design = "highest_scored_state_gets_b"
    held = { allocation_scorer = "en_noamp", fixed_shots_to_highest_scored_state = 10000, energy_lowering_threshold = 0.01,
             admission_threshold = 0.0001 }
    remaining_exact_weight = true

The runs of the setting (one per system and seed, from both run tables of the grid) give, per run and UCSF state (every open-shell pattern
of the space, one state each; the run's ``ucsf_states_*.csv`` beside its round history gives, for the states it lists, the uid, first active
round, total shots and determinants seen; a state the run does not list, no candidate in that run, has none) and:

- ``exact_weight``: the weight of the FCI ground state of the sampling frame (sum of |c|^2) on the state's determinants. The states' supports
  partition the determinant space by the set of singly occupied orbitals (alpha XOR beta), so a determinant belongs to the state of its
  open-shell pattern; the partition is checked (each state's determinant count, one state per pattern).
- with ``remaining_exact_weight``: ``exact_weight_missing``, the part of it on the state's determinants the run never put into its
  diagonalized space (the final bag of its post-processing, before the orbital rotation, from its ``final_state_*.npz``).

Per run the checks (one row each): the states' exact weights sum to 1 (up to the FCI weight on patterns the run lists no state for); the
missing weights sum to 1 minus the weight inside the diagonalized space; the states' shots sum to the run's shots used; the states with shots
are the run's funded states of its round table; every diagonalized determinant maps to one listed state. Kernel and I/O of the analysis only:
the report writes the two tables (sqdlab.rounds_decided_during_the_run.run), the figures draw them (sqdlab.figures).
"""
from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .layout import REPO_ROOT, fci_cache_dir
from .store import read

STATE_COLUMNS = ['setting', 'system', 'seed', 'replicate', 'run', 'listed_by_the_run', 'uid', 'lead_sen', 'open_shell_orbitals', 'ndets',
                 'first_active_round', 'shots_total', 'dets_seen', 'exact_weight', 'exact_weight_missing']
# per run, round and state (remaining_exact_weight_per_round; owner, 2026-11-25: "the remaining CI weight per state per round averaged over
# all replicates"): space_of_round, the exported round whose diagonalized space stands after that round (a round without an export, e.g. a
# last round with nothing left to fund, keeps the space before it); listed_in_round, the state is in the round's history (candidate or admitted)
BY_ROUND_COLUMNS = ['setting', 'system', 'seed', 'replicate', 'run', 'round', 'space_of_round', 'listed_in_round', 'uid', 'lead_sen',
                    'open_shell_orbitals', 'ndets', 'shots_in_round', 'shots_so_far', 'dets_seen_so_far', 'exact_weight', 'exact_weight_missing']
EXACT_WEIGHT_FLOOR = 1e-12      # an exact state weight below it is zero to the FCI solve's precision (symmetry-forbidden states scatter 1e-32..1e-15)
CHECK_TOLERANCE = 1e-9          # a weight sum that should be 1 (or another sum) must agree to this


def groups(study: Any) -> list[Mapping[str, Any]]:
    """The declared settings (``[[rounds_decided_during_the_run.setting_diagnostics]]``); none when absent."""
    return list(study.sections.get('rounds_decided_during_the_run', {}).get('setting_diagnostics', []))


def selected_runs(runs: pd.DataFrame, group: Mapping[str, Any]) -> pd.DataFrame:
    """The runs of the setting: its design's runs (``runs``: both run tables of the grid) with every held factor at its level."""
    from .rounds_decided_during_the_run import is_level
    rows = runs[runs['design'] == group['design']] if len(runs) else runs
    for factor, level in group['held'].items():
        rows = rows[is_level(rows[factor], level)]
    return rows


def orbitals_text(mask: int) -> str:
    """The open-shell orbitals of a bit mask as ucsf_states writes them (``0-3-5``; empty for none)."""
    return '-'.join(str(p) for p in range(int(mask).bit_length()) if (int(mask) >> p) & 1)


def open_shell_mask(orbitals: Any) -> int:
    """The bit mask of a state's open-shell orbitals as ucsf_states writes them (``0-3-5``; empty for the closed-shell state)."""
    if not isinstance(orbitals, str) or not orbitals.strip():
        return 0
    return int(sum(1 << int(p) for p in orbitals.split('-')))


class FrameWeights:
    """The FCI ground state of one FCIDUMP as the per-state analysis needs it: each determinant's weight |c|^2 and open-shell pattern
    (PySCF address order), and per pattern the weight and the determinant count."""

    def __init__(self, fcidump: str, nelec: tuple[int, int], spin: int, cache: Path):
        from pyscf.fci import cistring
        from .references import fci_reference
        from .seniority import active_space
        reference = fci_reference(fcidump, tuple(nelec), spin, cache)
        self.vector = reference.civec().ravel()
        norb = active_space(fcidump)[0]
        if cistring.num_strings(norb, nelec[0]) * cistring.num_strings(norb, nelec[1]) != self.vector.size:
            raise ValueError(f'{fcidump}: the FCI vector has {self.vector.size} entries, not the determinants of {norb} orbitals and {nelec} electrons')
        self.norb, self.nelec = norb, tuple(nelec)
        alpha = cistring.make_strings(range(norb), nelec[0]).astype(np.int64)[:, None]
        beta = cistring.make_strings(range(norb), nelec[1]).astype(np.int64)[None, :]
        self.patterns = (alpha ^ beta).ravel()
        self.weights = self.vector ** 2
        self.pattern_weight = np.bincount(self.patterns, weights=self.weights, minlength=1 << norb)
        self.pattern_size = np.bincount(self.patterns, minlength=1 << norb)


def run_index(output: Path) -> pd.DataFrame:
    """Per post-processing record (``jsonl``, ``line``): its run id and round history file (csv/round_run_links.csv, round_runs.csv)."""
    links, runs = read(output, 'round_run_links'), read(output, 'round_runs')
    if links.empty or runs.empty:
        return pd.DataFrame(columns=['jsonl', 'line', 'run', 'history_file'])
    return links[['jsonl', 'line', 'run']].merge(runs[['run', 'history_file']], on='run', how='left', validate='many_to_one')


def ucsf_states_file(history_file: str) -> Path:
    """The ucsf_states file main.py writes beside a run's round history."""
    path = REPO_ROOT / history_file
    return path.with_name(path.name.replace('round_history_', 'ucsf_states_', 1))


def compute(study: Any, runs: pd.DataFrame, output: str | Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """(one row per setting, run and state: STATE_COLUMNS; one row per setting and run: its checks; per setting, run, round and round
    score, the counts in quarter-decade bins of log10 of the score over the round's states, sqdlab.rounds.score_histogram: the round-score
    distribution of the older reports, whose csv keeps the headline experiment's runs only; with ``remaining_exact_weight_per_round``,
    one row per setting, run, round and state, BY_ROUND_COLUMNS, :func:`states_by_round`) for every declared setting (:func:`groups`).
    ``runs``: both run tables of the grid (``design``, the factors, ``system``, ``frame``, ``seed``, ``replicate``, ``shots_used``,
    ``jsonl``, ``line``)."""
    from .rounds import score_histogram
    output = Path(output)
    index, metrics = run_index(output), read(output, 'round_metrics')
    funded = metrics.groupby('run')['n_funded_cumulative'].max() if len(metrics) else pd.Series(dtype=float)
    frames: dict[str, FrameWeights] = {}
    states, checks, histograms, by_rounds = [], [], [], []
    for group in groups(study):
        chosen = selected_runs(runs, group).merge(index, on=['jsonl', 'line'], how='left', validate='one_to_one')
        if chosen['run'].isna().any():
            raise ValueError(f'{group["name"]}: {int(chosen["run"].isna().sum())} runs without a round history (csv/round_run_links.csv)')
        for _, row in chosen.iterrows():
            system = str(row['system'])
            spec = study.systems[system]
            fcidump = spec.frames[row['frame']][0]
            if fcidump not in frames:
                frames[fcidump] = FrameWeights(fcidump, tuple(spec.nelec), int(spec.spin), fci_cache_dir(output))
            space = frames[fcidump]
            table = pd.read_csv(ucsf_states_file(row['history_file']), dtype={'uid': str, 'open_shell_orbitals': str})
            masks = table['open_shell_orbitals'].map(open_shell_mask).to_numpy(np.int64)
            exact = space.pattern_weight[masks]
            check = dict(setting=group['name'], system=system, seed=int(row['seed']), replicate=int(row['replicate']), run=int(row['run']),
                         states=len(table), states_one_per_pattern=bool(len(np.unique(masks)) == len(masks)),
                         states_ndets_match=bool((space.pattern_size[masks] == table['ndets'].to_numpy()).all()),
                         exact_weight_sum=float(exact.sum()), weight_on_unlisted_patterns=float(1.0 - exact.sum()),
                         states_with_shots=int((table['shots_total'] > 0).sum()),
                         funded_states_round_table=int(funded.get(int(row['run']), -1)),
                         shots_of_the_states=float(table['shots_total'].sum()), shots_used=float(row['shots_used']))
            missing = np.full(len(table), np.nan)
            if group.get('remaining_exact_weight', False):
                from .error_bound_runs import run_files
                from .subspace_states import string_addresses
                final = run_files(row)['final']
                with np.load(final) as exported:
                    alpha, beta, source = exported['alpha_strings'], exported['beta_strings'], str(exported['fcidump'])
                same_frame = (REPO_ROOT / source).resolve().read_bytes() == (REPO_ROOT / fcidump).resolve().read_bytes() \
                    if (REPO_ROOT / source).exists() else False
                bag = np.unique(string_addresses(alpha, beta, space.norb, space.nelec))
                inside = np.zeros(space.vector.size, dtype=bool)
                inside[bag] = True
                listed = np.zeros(1 << space.norb, dtype=bool)
                listed[masks] = True
                outside_weight = np.bincount(space.patterns[~inside], weights=space.weights[~inside], minlength=1 << space.norb)
                missing = outside_weight[masks]
                inside_weight = float(space.weights[inside].sum())
                check.update(final_state_file=str(final.relative_to(REPO_ROOT)) if final.is_relative_to(REPO_ROOT) else str(final),
                             final_state_in_the_sampling_frame=bool(same_frame), diagonalized_determinants=int(len(bag)),
                             weight_inside=inside_weight, missing_weight_sum=float(missing.sum()),
                             diagonalized_determinants_without_a_state=int((~listed[space.patterns[bag]]).sum()))
            # every open-shell pattern of the space, one state each: the run's own row where it lists the state; a pattern it lists no
            # state for (no candidate in that run) has no shots, nothing seen and, with the remaining weight, all of its weight missing
            listed_rows = pd.DataFrame({'mask': masks, 'uid': table['uid'], 'first_active_round': table['first_active_round'],
                                        'shots_total': table['shots_total'], 'dets_seen': table['dets_seen'], 'exact_weight_missing': missing})
            every = np.flatnonzero(space.pattern_size)
            rows = pd.DataFrame({'mask': every}).merge(listed_rows, on='mask', how='left', validate='one_to_one')
            listed = rows['uid'].notna().to_numpy()
            if group.get('remaining_exact_weight', False):
                rows.loc[~listed, 'exact_weight_missing'] = space.pattern_weight[every[~listed]]
            states.append(pd.DataFrame({'setting': group['name'], 'system': system, 'seed': int(row['seed']), 'replicate': int(row['replicate']),
                                        'run': int(row['run']), 'listed_by_the_run': listed, 'uid': rows['uid'],
                                        'lead_sen': [bin(int(m)).count('1') for m in every], 'open_shell_orbitals': [orbitals_text(m) for m in every],
                                        'ndets': space.pattern_size[every], 'first_active_round': rows['first_active_round'],
                                        'shots_total': rows['shots_total'].fillna(0).astype(int), 'dets_seen': rows['dets_seen'].fillna(0).astype(int),
                                        'exact_weight': space.pattern_weight[every], 'exact_weight_missing': rows['exact_weight_missing']}))
            if group.get('remaining_exact_weight_per_round'):
                by_round, round_check = states_by_round(group, row, table, masks, space, missing)
                by_rounds.append(by_round)
                check.update(round_check)
            checks.append(check)
            histograms.append(score_histogram(pd.read_csv(REPO_ROOT / row['history_file'])).assign(setting=group['name'], run=int(row['run'])))
    state_table = pd.concat(states, ignore_index=True) if states else pd.DataFrame(columns=STATE_COLUMNS)
    histogram = (pd.concat(histograms, ignore_index=True) if histograms else pd.DataFrame(
        columns=['setting', 'run', 'round', 'score', 'log10_low', 'log10_high', 'count']))
    by_round_table = pd.concat(by_rounds, ignore_index=True) if by_rounds else pd.DataFrame(columns=BY_ROUND_COLUMNS)
    return (state_table[STATE_COLUMNS], with_verdicts(pd.DataFrame(checks)), histogram[['setting', 'run', 'round', 'score', 'log10_low', 'log10_high', 'count']],
            by_round_table)


def states_by_round(group: Mapping[str, Any], row: Mapping[str, Any], table: pd.DataFrame, masks: np.ndarray, space: FrameWeights,
                    end_missing: np.ndarray) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Per round of a run (its round_history) and UCSF state (every open-shell pattern): the shots to the state in the round and so far,
    its determinants seen so far, and the FCI weight on its determinants outside the space diagonalized after the round (the run's
    round_psi0 export: the strings in the order they were first drawn, the first bag_size[k] of them the space of exported round k). And
    the run's checks: the last round's missing weights against the end of the run's (``end_missing``, from final_state, per listed state),
    a missing weight that rises from one round to the next, the missing weights of the listed states against 1 minus the weight inside the
    round's space minus the weight on the patterns the run lists no state for, each state's shots per round against its total, and each
    round's space size against the round summary's cumulative_unique_dets."""
    from .subspace_states import string_addresses
    history_path = REPO_ROOT / row['history_file']
    history = pd.read_csv(history_path)
    summary = pd.read_csv(history_path.with_name(history_path.name.replace('round_history_', 'round_summary_', 1)))
    with np.load(history_path.with_name(history_path.name.replace('round_history_', 'round_psi0_', 1)).with_suffix('.npz')) as exported:
        alpha, beta = exported['alpha_strings'], exported['beta_strings']
        exported_rounds, sizes = [int(r) for r in exported['round']], [int(n) for n in exported['bag_size']]
    addresses = string_addresses(alpha, beta, space.norb, space.nelec)
    every = np.flatnonzero(space.pattern_size)
    position = {int(m): i for i, m in enumerate(every)}
    uid_position = {u: position[int(m)] for u, m in zip(table['uid'], masks)}
    listed_by_the_run = np.zeros(len(every), dtype=bool)
    listed_by_the_run[[position[int(m)] for m in masks]] = True
    unlisted_weight = float(space.pattern_weight[every[~listed_by_the_run]].sum())
    cumulative = summary.set_index('round')['cumulative_unique_dets'] if 'cumulative_unique_dets' in summary else pd.Series(dtype=float)
    frames, previous, rises, sum_error, size_mismatch, without_export = [], None, 0, 0.0, 0, []
    for number in sorted(int(r) for r in history['round'].unique()):
        before = [k for k, r in enumerate(exported_rounds) if r <= number]
        if not before:
            raise ValueError(f'{history_path.name}: no exported space at or before round {number}')
        k = before[-1]
        if exported_rounds[k] != number:
            without_export.append(number)
        bag = np.unique(addresses[:sizes[k]])
        if number in cumulative.index and int(cumulative[number]) != len(bag):
            size_mismatch += 1
        inside = np.zeros(space.vector.size, dtype=bool)
        inside[bag] = True
        missing = np.bincount(space.patterns[~inside], weights=space.weights[~inside], minlength=1 << space.norb)[every]
        if previous is not None:
            rises += int((missing > previous + 1e-15).sum())
        previous = missing
        sum_error = max(sum_error, abs(float(missing[listed_by_the_run].sum()) - (1.0 - float(space.weights[inside].sum()) - unlisted_weight)))
        rounds = history[history['round'] == number]
        at = np.array([uid_position[u] for u in rounds['uid']], dtype=int)
        values = {name: np.zeros(len(every)) for name in ('shots_in_round', 'shots_so_far', 'dets_seen_so_far')}
        for name, column in (('shots_in_round', 'shots_round_total'), ('shots_so_far', 'shots_cumulative'), ('dets_seen_so_far', 'seen_count')):
            values[name][at] = rounds[column].fillna(0).to_numpy(float)
        uids = np.full(len(every), None, dtype=object)
        uids[at] = rounds['uid'].to_numpy()
        listed = np.zeros(len(every), dtype=bool)
        listed[at] = True
        frames.append(pd.DataFrame({'setting': group['name'], 'system': str(row['system']), 'seed': int(row['seed']), 'replicate': int(row['replicate']),
                                    'run': int(row['run']), 'round': number, 'space_of_round': exported_rounds[k], 'listed_in_round': listed,
                                    'uid': uids, 'lead_sen': [bin(int(m)).count('1') for m in every], 'open_shell_orbitals': [orbitals_text(m) for m in every],
                                    'ndets': space.pattern_size[every], **{n: v.astype(int) for n, v in values.items()},
                                    'exact_weight': space.pattern_weight[every], 'exact_weight_missing': missing}))
    by_round = pd.concat(frames, ignore_index=True)[BY_ROUND_COLUMNS]
    last = previous[[position[int(m)] for m in masks]]
    shots = history.groupby('uid')['shots_round_total'].sum().reindex(table['uid']).fillna(0).to_numpy()
    check = dict(rounds=int(history['round'].max()), rounds_without_an_export=', '.join(str(r) for r in without_export),
                 last_round_against_the_end_of_the_run=float(np.max(np.abs(last - end_missing))) if np.isfinite(end_missing).all() else np.nan,
                 missing_weight_rises=rises, listed_missing_sum_largest_error=sum_error, round_space_size_mismatches=size_mismatch,
                 states_whose_round_shots_miss_their_total=int((np.abs(shots - table['shots_total'].to_numpy(float)) > .5).sum()))
    return by_round, check


def with_verdicts(checks: pd.DataFrame) -> pd.DataFrame:
    """``checks`` with one boolean per check (``ok_*``) and ``ok`` (all of them)."""
    if checks.empty:
        return checks
    out = checks.copy()
    out['ok_partition'] = out['states_one_per_pattern'] & out['states_ndets_match']
    out['ok_exact_weights_sum_to_one'] = (out['weight_on_unlisted_patterns'].abs() <= CHECK_TOLERANCE)
    out['ok_shots'] = np.isclose(out['shots_of_the_states'], out['shots_used'], rtol=0, atol=.5)
    out['ok_funded_states'] = out['states_with_shots'] == out['funded_states_round_table']
    names = ['ok_partition', 'ok_exact_weights_sum_to_one', 'ok_shots', 'ok_funded_states']
    if 'missing_weight_sum' in out:
        listed_inside = out['exact_weight_sum'] - out['missing_weight_sum']
        out['ok_missing_weights'] = (out['missing_weight_sum'] - (1.0 - out['weight_inside'] - out['weight_on_unlisted_patterns'])).abs() <= CHECK_TOLERANCE
        out['ok_every_diagonalized_determinant_has_a_state'] = out['diagonalized_determinants_without_a_state'] == 0
        out['ok_frame'] = out['final_state_in_the_sampling_frame'].astype(bool)
        out['inside_weight_on_listed_states'] = listed_inside
        names += ['ok_missing_weights', 'ok_every_diagonalized_determinant_has_a_state', 'ok_frame']
    if 'missing_weight_rises' in out:
        out['ok_by_round'] = ((out['last_round_against_the_end_of_the_run'].abs() <= CHECK_TOLERANCE) & (out['missing_weight_rises'] == 0)
                              & (out['listed_missing_sum_largest_error'] <= CHECK_TOLERANCE) & (out['round_space_size_mismatches'] == 0)
                              & (out['states_whose_round_shots_miss_their_total'] == 0))
        names += ['ok_by_round']
    out['ok'] = out[names].all(axis=1)
    return out
