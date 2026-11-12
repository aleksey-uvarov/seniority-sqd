"""Per-round analyses of the exported subspace ground states (main.py --export_subspace_ground_states; ``[diagnostics]
subspace_state_analyses = true``, off by default): the fidelity with the FCI ground state of psi_0 of every adaptive round and of
every final state before and after its orbital rotation, and the first-order expected subspace energy of every round from round 2.

    csv/round_state_fidelity.csv       one row per state: bag size, E_0 - E_FCI, fidelity F = |<psi|Psi_FCI>|^2, 1 - F, the captured
                                       FCI weight (an upper bound on F) and the energy check of the state's layout
    csv/expected_subspace_energy.csv   one row per adaptive round r >= 2 (sqdlab.subspace_states.expected_round_energy)
    round_diagnostics.md               (appended) the files that were not analysed, and why

A run exported before 2026-10-24 has no state files; ``[diagnostics] subspace_state_roots`` names sweep roots where such runs were
rerun with the export (same layout), and a rerun's states stand for the run only when its round_history file is byte-identical
(column ``source``: record or rerun).

Terms are defined in ``sqdlab.subspace_states``. The expensive steps: the FCI vector of each FCIDUMP (cached with the reference
energies), H psi over the whole determinant space for every state (about 1 s at N2 (10e,14o), 4,008,004 determinants), and for
the expected energy rebuilding each round's sampled UCSF states from the run's caches (``sqdlab.ucsf_states``, about 10 s per
run). Results are cached per state file (its content hash) in ``<report output>/cache/subspace_states``, which the report keeps.
"""
from __future__ import annotations

import hashlib
import json
import os
import warnings
from dataclasses import dataclass
from functools import cached_property, lru_cache
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from . import subspace_states as kernel
from .config import Study
from .layout import REPO_ROOT, display_path, fci_cache_dir, repo_relative
from .references import fci_reference
from .registry import KNOBS
from .rounds import matched_histories
from .ucsf_states import RunStates, StateCacheMiss

CACHE_VERSION = 2       # 1: inclusion probabilities NaN for active states without shots (never reported)
ENERGY_CHECK_HA = 1e-8        # |<psi|H|psi> through the PySCF layout - exported E_0|: above it the layout (phases) is wrong
CELL_COLUMNS = ('system', 'frame', 'condition', 'method', 'amp_access', 'senset', 'angles', 'rounds', 'shots', 'replicate', 'seed')


def enabled(study: Study) -> bool:
    return bool(study.sections.get('diagnostics', {}).get('subspace_state_analyses', False))


@dataclass
class Reference:
    """The FCI ground state of one FCIDUMP and the full-space quantities every state of it needs."""
    energy: float
    sha256: str
    vector: np.ndarray            # flat, PySCF layout
    hamiltonian: kernel.FullSpaceHamiltonian

    @cached_property
    def diagonal(self) -> np.ndarray:
        return self.hamiltonian.diagonal()

    @cached_property
    def configurations(self) -> np.ndarray:
        return kernel.configuration_index(self.hamiltonian.norb, self.hamiltonian.nelec)


class References:
    """FCI references by FCIDUMP, solved once (sqdlab.references.fci_reference, cached by the FCIDUMP's content) and loaded only
    when a state is computed (a cached state needs none)."""

    def __init__(self, study: Study):
        self.study, self.loaded = study, {}

    def __call__(self, fcidump: str, system: str) -> Reference:
        if fcidump not in self.loaded:
            spec = self.study.systems[system]
            result = fci_reference(fcidump, spec.nelec, spec.spin, fci_cache_dir(self.study.output_dir))
            self.loaded = {fcidump: Reference(result.energy, result.sha256, result.civec().ravel(),
                                              kernel.FullSpaceHamiltonian.from_fcidump(REPO_ROOT / fcidump, spec.nelec))}
        return self.loaded[fcidump]        # one at a time: an N2 (10e,14o) reference holds a few 32 MB vectors


@lru_cache(maxsize=None)
def file_hash(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()[:16]


def _cached(path: Path, compute) -> dict:
    """The JSON a computation wrote at ``path``, else compute it and keep it (written to a temporary file and renamed, so a report
    running at the same time never reads half a file)."""
    if path.exists():
        return json.loads(path.read_text())
    result = compute()
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f'.{path.name}.{os.getpid()}.tmp')
    temporary.write_text(json.dumps(result))
    os.replace(temporary, path)
    return result


def cache_path(cache: Path, state_file: Path, fcidump: str) -> Path:
    """Where the results of a state file are kept: its content and its FCIDUMP's content (the FCI reference) name them."""
    return cache / f'{file_hash(state_file)}_{file_hash(REPO_ROOT / fcidump)}_v{CACHE_VERSION}.json'


def state_row(kind: str, coefficients: np.ndarray, addresses: np.ndarray, energy: float, reference: Reference,
              rotation: np.ndarray | None = None) -> dict:
    """F, 1 - F, the captured weight and E_0 - E_FCI of one exported state, with its energy check (``rotation``: the state is over
    determinants of the rotated orbitals, compared in the FCIDUMP's)."""
    hamiltonian = reference.hamiltonian
    vector = kernel.embed(np.asarray(coefficients, dtype=float), addresses, hamiltonian.size)
    weight_reference = reference.vector
    if rotation is not None:
        vector = kernel.orbital_rotation(vector, rotation, hamiltonian.norb, hamiltonian.nelec)
        weight_reference = kernel.orbital_rotation(reference.vector, rotation.T, hamiltonian.norb, hamiltonian.nelec)
    check = hamiltonian.energy(vector) - energy
    good = abs(check) <= ENERGY_CHECK_HA
    fidelity = kernel.fidelity(vector, reference.vector) if good else np.nan
    return dict(state=kind, bag_size=len(addresses), energy=energy, E_FCI=reference.energy, energy_error=energy - reference.energy,
                fidelity=fidelity, infidelity=1 - fidelity, captured_weight=kernel.captured_weight(addresses, weight_reference),
                energy_check=check)


def round_file_rows(exported: Any, reference: Reference, history: pd.DataFrame, config: dict | None) -> dict:
    """The fidelity rows of every round's psi_0 and, with ``config`` (the sample record's), the expected-energy rows; without it, an issue
    (the report lists it and does not keep the result, so a later report retries)."""
    hamiltonian = reference.hamiltonian
    addresses = kernel.string_addresses(exported['alpha_strings'], exported['beta_strings'], hamiltonian.norb, hamiltonian.nelec)
    rounds, sizes, energies = [int(r) for r in exported['round']], exported['bag_size'], exported['energy']
    fidelity = [dict(round=r, **state_row('round_psi0', exported[f'coefficients_round{r}'], addresses[:sizes[k]], float(energies[k]),
                                          reference)) for k, r in enumerate(rounds)]
    expected, issue = [], None
    if config is None and len(rounds) > 1:
        issue = 'expected energy not computed: the run has no unique sample record (its main.py arguments)'
    elif len(rounds) > 1:
        try:
            expected = expected_rows(exported, reference, history, config, addresses, fidelity)
        except StateCacheMiss as exc:
            issue = f'expected energy not computed: {exc}'
    return dict(fidelity=fidelity, expected=expected, issue=issue)


def expected_rows(exported: Any, reference: Reference, history: pd.DataFrame, config: dict, addresses: np.ndarray,
                  fidelity: list[dict]) -> list[dict]:
    """The first-order expected subspace energy of every round r >= 2 (sqdlab.subspace_states.expected_round_energy)."""
    run_states = RunStates(config)
    states = run_states.round_states(exported, history)
    hamiltonian = reference.hamiltonian
    norb, nelec = hamiltonian.norb, hamiltonian.nelec
    configurations = reference.configurations if run_states.enrich_between_rounds else None
    flat = KNOBS['flat_sampling_within_each_state'].read(config)          # the run drew 1/n per listed determinant, not |c|^2
    support = {}           # each state's PySCF addresses (supports do not change when a state is rebuilt)
    rows = []
    for k, r in enumerate(int(x) for x in exported['round']):
        if r == 1:
            continue
        before, after = int(exported['bag_size'][k - 1]), int(exported['bag_size'][k])
        energy_before, energy_after = float(exported['energy'][k - 1]), float(exported['energy'][k])
        sigma = hamiltonian.apply(kernel.embed(exported[f'coefficients_round{r - 1}'], addresses[:before], hamiltonian.size))
        outside = np.ones(hamiltonian.size, dtype=bool)
        outside[addresses[:before]] = False
        new = np.zeros(hamiltonian.size, dtype=bool)
        new[addresses[before:after]] = True
        shots = dict(zip((str(u) for u in exported[f'active_uids_round{r}']), (int(n) for n in exported[f'active_shots_round{r}'])))
        funded = []
        for uid, state in states[r].items():
            if uid not in support:
                alpha, beta = kernel.occupation_strings(np.array([np.asarray(o) for o in state[0]]))
                support[uid] = kernel.string_addresses(alpha, beta, norb, nelec)
            probabilities = np.ones(len(state[2])) if flat else np.abs(np.asarray(state[2], dtype=float)) ** 2
            funded.append((support[uid], probabilities / probabilities.sum(), shots[uid]))
        inclusion = kernel.inclusion_probabilities(funded, hamiltonian.size, configurations)
        result = kernel.expected_round_energy(
            energy_before=energy_before, energy_after=energy_after, outside=outside, new=new, configurations=configurations,
            lowering=kernel.first_order_lowering(sigma, reference.diagonal, energy_before, outside), inclusion=inclusion)
        rows.append(dict(round=r, bag_size_before=before, bag_size=after, n_states=len(funded), shots_round=sum(shots.values()),
                         energy_before=energy_before, energy=energy_after, E_FCI=reference.energy,
                         energy_error=energy_after - reference.energy, expected_error=result['expected_energy'] - reference.energy,
                         infidelity=fidelity[k]['infidelity'], spin_completion=configurations is not None, **result))
    return rows


def rotation_token(pp_rot: Any) -> str:
    """main.py's final-state name part of a post-sampling rotation knob value (``analytical_max20`` -> ``rotated_analytical_mm20``)."""
    if pp_rot is None or (isinstance(pp_rot, float) and np.isnan(pp_rot)) or str(pp_rot) == 'none':
        return 'unrotated'
    method, _, macro = str(pp_rot).rpartition('_max')
    return f'rotated_{method}_mm{macro}'


def final_state_path(row: pd.Series) -> Path | None:
    """The final_state file of a post-processing row (main.py: final_state_<sample file stem>_<enrich|noenrich>_<rotation>.npz,
    next to its record), None when there is none (or, with spin completion unrecorded, two)."""
    if row.get('kind') != 'pp' or not isinstance(row.get('sds_file'), str):
        return None
    stem = Path(row['sds_file']).stem.removeprefix('sampled_sds_')
    enrich = row.get('enrich')
    tokens = ('enrich', 'noenrich') if enrich is None or pd.isna(enrich) else ('enrich' if bool(enrich) else 'noenrich',)
    folder = REPO_ROOT / Path(row['jsonl']).parent
    found = [path for token in tokens if (path := folder / f'final_state_{stem}_{token}_{rotation_token(row.get("pp_rot"))}.npz').exists()]
    return found[0] if len(found) == 1 else None


def _sample_config(found: pd.DataFrame) -> dict | None:
    """The ``config`` of a run's sample-only record (its main.py arguments), None if it has none."""
    sample = found[found.kind == 'sample'].drop_duplicates(['jsonl', 'line'])
    if len(sample) != 1:
        return None
    line = int(sample.line.iloc[0])
    with open(REPO_ROOT / sample.jsonl.iloc[0]) as handle:
        for number, text in enumerate(handle, 1):
            if number == line:
                return json.loads(text)['config']
    return None


def exported_fcidump(exported: Any) -> str | None:
    """The FCIDUMP a state file names, repo-relative (``layout.repo_relative``: a run on another machine or checkout records its own absolute
    path); None when that file is not in this checkout."""
    path = repo_relative(str(exported['fcidump']))
    return path if (REPO_ROOT / path).exists() else None


def _identity(source: dict | pd.Series) -> dict:
    return {c: source[c] for c in CELL_COLUMNS if c in source}


def state_roots(study: Study) -> list[str]:
    """``[diagnostics] subspace_state_roots``: other sweep roots holding reruns of this study's runs with the export (same layout)."""
    return list(study.sections.get('diagnostics', {}).get('subspace_state_roots', []))


def rerun_folder(study: Study, history: Path, condition: str) -> Path | None:
    """The folder of a declared rerun root that holds this run again: the same place under the root and a byte-identical
    round_history file (the same draws, scores and allocations), so its exported states are this run's."""
    experiment = REPO_ROOT / study.experiments[condition].path
    for root in state_roots(study):
        rerun = REPO_ROOT / root / experiment.name / history.relative_to(experiment)
        if rerun.exists() and rerun.read_bytes() == history.read_bytes():
            return rerun.parent
    return None


def rerun_record(folder: Path, identity: dict) -> dict | None:
    """The rerun's sample-only record of the run (the same seed, shots and rounds), None unless exactly one."""
    records = []
    for record_file in folder.glob('param_sweep_results*sampleonly*.jsonl'):
        for text in open(record_file):
            record = json.loads(text)
            config = record.get('config', {})
            if (config.get('seed'), config.get('shots'), config.get('adaptive_n_rounds')) == (identity['seed'], identity['shots'], identity['rounds']):
                records.append(record)
    return records[0] if len(records) == 1 else None


def rerun_final_states(folder: Path, original: Path, found: pd.DataFrame, record: dict) -> list[tuple[pd.Series, Path]]:
    """(post-processing row, final_state file) of a run whose states are in a rerun ``folder``: the rerun's sample file names them, in the
    same place under the folder as the run's own processing."""
    stem = Path(record['associated SDs file']).stem.removeprefix('sampled_sds_')
    found_states = []
    for _, row in found[found.kind == 'pp'].drop_duplicates(['jsonl', 'line']).iterrows():
        place = folder / (REPO_ROOT / Path(row['jsonl']).parent).relative_to(original)
        enrich = 'enrich' if row.get('enrich') is None or pd.isna(row.get('enrich')) or bool(row.get('enrich')) else 'noenrich'
        path = place / f'final_state_{stem}_{enrich}_{rotation_token(row.get("pp_rot"))}.npz'
        if path.exists():
            found_states.append((row, path))
    return found_states


def run(study: Study, runs: pd.DataFrame, *, samples: pd.DataFrame | None = None, output_dir: str | Path | None = None) -> None:
    """Write csv/round_state_fidelity.csv and expected_subspace_energy.csv (empty when the analyses are off or no run exported its states);
    the state files not (fully) analysed are listed in round_diagnostics.md."""
    output = Path(output_dir or study.output_dir)
    (output / 'csv').mkdir(parents=True, exist_ok=True)
    fidelity, expected, issues = [], [], []
    if enabled(study):
        cache = output / 'cache' / 'subspace_states'
        references = References(study)

        def finals(row: pd.Series, state_file: Path, source: str) -> None:
            with np.load(state_file) as exported:
                fcidump = exported_fcidump(exported)
                if fcidump is None:
                    issues.append(dict(file=display_path(state_file), issue=f'its FCIDUMP {exported["fcidump"]} is not in this checkout'))
                    return
                rows = _cached(cache_path(cache, state_file, fcidump),
                               lambda: final_file_rows(exported, references(fcidump, row['system'])))['fidelity']
            fidelity.extend({**_identity(row), 'enrich': row.get('enrich'), 'pp_rot': row.get('pp_rot'), **r, 'file': display_path(state_file),
                             'source': source} for r in rows)

        matches, _ = matched_histories(study, runs, samples)
        for path, found, identity in sorted(matches, key=lambda m: str(m.identity['system'])):
            name = path.with_name(path.name.replace('round_history_', 'round_psi0_', 1)).with_suffix('.npz').name
            folder, source, config = path.parent, 'record', None
            if (folder / name).exists():
                config = _sample_config(found)
            else:       # the rerun's own record: the run's may name paths of a removed worktree
                folder, source = rerun_folder(study, path, identity['condition']), 'rerun'
                record = rerun_record(folder, identity) if folder is not None else None
                if record is None or not (folder / name).exists():
                    continue
                config = record['config']
                for row, state_file in rerun_final_states(folder, path.parent, found, record):
                    finals(row, state_file, source)
            state_file = folder / name
            with np.load(state_file) as exported:
                fcidump = exported_fcidump(exported)
                if fcidump is None:
                    issues.append(dict(file=display_path(state_file), issue=f'its FCIDUMP {exported["fcidump"]} is not in this checkout'))
                    continue
                target = cache_path(cache, state_file, fcidump)
                result = _cached(target, lambda: round_file_rows(exported, references(fcidump, identity['system']), pd.read_csv(path), config))
            cell = {**_identity(identity), 'history_file': identity['history_file']}
            fidelity += [{**cell, **row, 'file': display_path(state_file), 'source': source} for row in result['fidelity']]
            expected += [{**cell, **row, 'source': source} for row in result['expected']]
            if result['issue']:
                issues.append(dict(file=display_path(state_file), issue=result['issue']))
                target.unlink()          # not kept: retried by the next report
        processed = runs[runs.kind == 'pp'].drop_duplicates(['jsonl', 'line'])
        for _, row in processed.sort_values('system', kind='stable').iterrows():
            state_file = final_state_path(row)
            if state_file is not None:
                finals(row, state_file, 'record')
    fidelity, expected = pd.DataFrame(fidelity), pd.DataFrame(expected)
    if len(fidelity) and fidelity.fidelity.isna().any():
        bad = fidelity[fidelity.fidelity.isna()]
        issues += [dict(file=f, issue=f'energy check failed ({c:.2e} Ha): the PySCF layout of this state is wrong, F not reported')
                   for f, c in zip(bad.file, bad.energy_check)]
    if issues:
        warnings.warn(f'{len(issues)} subspace-state files not (fully) analysed; see the report\'s round_diagnostics.md', stacklevel=2)
    fidelity.to_csv(output / 'csv' / 'round_state_fidelity.csv', index=False)
    expected.to_csv(output / 'csv' / 'expected_subspace_energy.csv', index=False)
    if issues:          # no CSV of its own (owner, 2026-10-26): listed under the round diagnostics
        diagnostics = output / 'round_diagnostics.md'
        listed = ''.join(f'\n- `{issue["file"]}`: {issue["issue"]}' for issue in issues)
        with diagnostics.open('a') as handle:
            handle.write(f'\n## Subspace-state files not (fully) analysed ({len(issues)})\n{listed}\n')


def final_file_rows(exported: Any, reference: Reference) -> dict:
    """The fidelity rows of a final state: before the rotation and, when one ran, after it."""
    hamiltonian = reference.hamiltonian
    addresses = kernel.string_addresses(exported['alpha_strings'], exported['beta_strings'], hamiltonian.norb, hamiltonian.nelec)
    rows = [state_row('final_before_rotation', exported['coefficients_before_rotation'], addresses,
                      float(exported['energy_before_rotation']), reference)]
    if 'coefficients_after_rotation' in exported.files:
        rows.append(state_row('final_after_rotation', exported['coefficients_after_rotation'], addresses,
                              float(exported['energy_after_rotation']), reference, rotation=exported['orbital_rotation']))
    return dict(fidelity=rows)
