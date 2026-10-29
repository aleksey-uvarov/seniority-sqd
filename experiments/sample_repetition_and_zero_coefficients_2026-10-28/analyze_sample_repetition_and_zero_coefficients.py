"""Sample repetition, zero coefficients and mutual overlaps of the final states of the headline and its latest controls on the three
end-to-end systems (owner, 2026-10-28). Hypothesis under test: adaptive shot allocation and adaptive sector admission both repeat fewer
draws and bring in more useful determinants than UCJ-SQD.

Arms (each study's [benchmark] declarations; every QSENSE arm spin-targeted, every final solve at eigensolver tolerance 1e-8, checked):
- headline: [benchmark.qsense] (D_res > 1e-6 Ha^2 sector admission, exact PT allocation without amplitude access, psi_0 angles; its rounds:
  R = 3, and 5 at N2 (10e,14o));
- fixed sectors: [benchmark.fixed_sectors] (every state from round 1, exact PT, fixed-reference angles; same rounds);
- uniform baseline: shots uniform over every state, no rounds, spin-targeted final solve (the *_uniform_baseline_spin_targeted_final_solve
  experiment);
- UCJ-SQD: the benchmark curve (L = 3, split spins on, its 5 replicates; frame reopt at Fe2S2, option A);
- HCI: the [benchmark.hci] grid (converged).

Terms:
- distinct drawn determinants D of a run: the determinants drawn at least once (spin partners added by spin completion and never drawn do
  not count); draws per distinct determinant N / D, N the run's shots; re-draws per distinct determinant N / D - 1.
  QSENSE adaptive runs: D = the summed seen_count of every UCSF state after the last round (round_history), exact because the UCSF supports
  are disjoint: it equals the export's count of determinants with first_drawn_round > 0 in every run with a round export (rechecked here).
  QSENSE uniform baseline: the sample call's pre-enrichment determinant count. UCJ-SQD: the record's dim_sampled (np.unique of its draws).
- zero coefficient: |c| < 1e-8 in the final subspace ground state, before any orbital rotation (each run's own FCIDUMP orbitals), 1e-8
  being the eigensolver tolerance of every final solve; also counted: exactly 0, |c| < 1e-6 and |c| < 1e-4, and the FCI ground state's
  weight on the zero-coefficient determinants.
- overlap of two final states: |<psi_i|psi_j>| of the normalized states in the QSENSE frame (the Fe2S2 UCJ-SQD states are carried from
  frame reopt to CASSCF by the RHF bundle's orbital rotation, checked on the two frames' FCI ground states); shown as 1 - |<psi_i|psi_j>|^2.
  The FCI ground state and, per HCI seed, the HCI state nearest in size to the headline (R = 3) at each budget join every budget's set.

Final states: QSENSE: the run's export (final_state_*.npz, coefficients_before_rotation), the study's subspace_state_roots rerun when its
sample file is byte-identical, else the run's sample file re-diagonalized by main.py --read_only through the sweep driver with the record's
settings, rotation off and the export on (rediagonalized_final_states/; its energy must equal the record's pre-rotation energy to 1e-8 Ha).
UCJ-SQD and HCI: rebuilt by sqdlab.baseline_states, checked against their records and kept in rebuilt_states/. Every state's energy through
the FCIDUMP's Hamiltonian is checked against the solve's (1e-8 Ha).

Parts (--part): repetition; baselines (UCJ-SQD and HCI states); qsense (QSENSE states); overlaps (needs the other two); all. Writes next to
this script: repetition_by_run.csv, repetition_by_round.csv, final_state_coefficients.csv, overlaps.csv, states_not_analysed.csv,
rediagonalization_records.jsonl, provenance.json; per-state counts are cached in cache/.
"""
import argparse
import hashlib
import json
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / 'experiments'))
from sqdlab import subspace_states as kernel
from sqdlab.baseline_states import RebuildMismatch, ucj_amplitudes, ucj_circuit_state, ucj_runs, ucj_sqd_state
from sqdlab.baselines import hci_state
from sqdlab.config import load_study
from sqdlab.layout import REPO_ROOT, repo_relative
from sqdlab.load import load_runs
from sqdlab.round_states import ENERGY_CHECK_HA, References, _cached, file_hash
from sqdlab.rounds import matched_histories
from sqdlab.store import read

OUT = Path(__file__).resolve().parent
CACHE, REBUILT = OUT / 'cache', OUT / 'rebuilt_states'
STUDIES = {'n2_14o10e': 'studies/n2_14o_window0-13_end_to_end.toml',
           'n2_10o10e': 'studies/n2_10o_end_to_end.toml',
           'fe2s2_10o10e': 'studies/fe2s2_10o_end_to_end.toml'}
QSENSE_FRAME = {'n2_14o10e': 'HF', 'n2_10o10e': 'HF', 'fe2s2_10o10e': 'CASSCF'}
# (system, frame) -> the orbital rotation into the QSENSE frame (ffsim convention, kernel.orbital_rotation) and where it is read from
FRAME_MAPS = {('fe2s2_10o10e', 'reopt'): 'results/ucj_ccsd/a8cf420580483907e125375b91ca20e4b2f058ef14bbf4e7a531cbeec743686b_hf_v1.npz'}
FRAME_MAP_TOL = 1e-10           # 1 - |<FCI_QSENSE frame | U FCI_other frame>| above it: not the map
ZERO = 1e-8                     # |c| below the eigensolver tolerance of every final solve
SMALL = (0.0, 1e-8, 1e-6, 1e-4)
SOLVER_TOL = 1e-8
RECORD_ENERGY_TOL_HA = 1e-8     # re-diagonalized |E - record E_before| above it: not the record's state
CACHE_VERSION = 1


def selected_runs(study, runs: pd.DataFrame) -> pd.DataFrame:
    """The headline, fixed-sector and spin-targeted uniform-baseline runs, with their arm."""
    benchmark, parts = study.sections['benchmark'], []
    for section, label in [('qsense', 'headline'), ('fixed_sectors', 'fixed sectors')]:
        spec = benchmark[section]
        chosen = runs[runs.condition.isin(spec['experiment']) & runs.method.isin(spec['method']) & runs.rounds.isin(spec['rounds'])]
        parts.append(chosen.assign(arm=[f'{label}, R = {int(r)}' for r in chosen.rounds]))
    parts.append(runs[runs.condition.str.endswith('uniform_baseline_spin_targeted_final_solve')].assign(arm='uniform baseline'))
    chosen = pd.concat(parts, ignore_index=True)
    chosen = chosen[chosen.shots >= study.min_shots]
    if not chosen.enforce_spin_symmetry.eq(True).all() or set(chosen.tol) != {SOLVER_TOL}:
        raise ValueError(f'{study.name}: a selected run is not spin-targeted or not at tolerance {SOLVER_TOL:g}')
    return chosen


def coefficient_counts(coefficients: np.ndarray, prefix: str = '') -> dict:
    magnitude = np.abs(np.asarray(coefficients))
    counts = {f'{prefix}below_{t:g}': int((magnitude < t).sum()) if t else int((magnitude == 0).sum()) for t in SMALL}
    return {(f'{prefix}exactly_zero' if k.endswith('below_0') else k): v for k, v in counts.items()}


def state_counts(alpha, beta, coefficients, energy, reference) -> dict:
    """The state's dimension, small-coefficient counts, the FCI weight on its zero coefficients and the energy check of its layout."""
    hamiltonian = reference.hamiltonian
    addresses = kernel.string_addresses(alpha, beta, hamiltonian.norb, hamiltonian.nelec)
    coefficients = np.asarray(coefficients, dtype=float)
    check = hamiltonian.energy(kernel.embed(coefficients, addresses, hamiltonian.size)) - energy
    if abs(check) > ENERGY_CHECK_HA:
        raise RebuildMismatch(f'energy check {check:.2e} Ha: the layout of this state is wrong')
    fci = reference.vector[addresses]
    zero = np.abs(coefficients) < ZERO
    return dict(dim=len(coefficients), **coefficient_counts(coefficients), energy=float(energy), E_FCI=reference.energy,
                energy_error=float(energy) - reference.energy, energy_check=check,
                fci_weight_on_zero_coefficients=float(np.sum(fci[zero] ** 2) / np.vdot(reference.vector, reference.vector).real),
                captured_fci_weight=float(np.sum(fci ** 2) / np.vdot(reference.vector, reference.vector).real))


def cache_file(kind: str, **identity) -> Path:
    key = json.dumps({**identity, 'version': CACHE_VERSION}, sort_keys=True, default=str)
    return CACHE / f'{kind}_{hashlib.sha256(key.encode()).hexdigest()[:24]}.json'


IDENTITY = ['condition', 'system', 'method', 'rounds', 'shots', 'replicate', 'seed']


# ── draws per distinct determinant ────────────────────────────────────────────────────────────────────────────────────────────────

def qsense_repetition(key: str, study, runs: pd.DataFrame, samples: pd.DataFrame, chosen: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows, rounds = [], []
    matches, issues = matched_histories(study, runs, samples)
    if issues:
        warnings.warn(f'{key}: {len(issues)} round files not matched to one run: {issues[:3]}')
    for path, _, identity in matches:
        history = pd.read_csv(path)
        by_round = history.groupby('round').agg(round_shots=('shots_round_total', 'sum'), distinct_through_round=('seen_count', 'sum'),
                                                funded_states=('shots_round_total', lambda s: int((s > 0).sum()))).reset_index()
        distinct, shots = int(by_round.distinct_through_round.iloc[-1]), int(history.shots_round_total.sum())
        if distinct != int(history.groupby('uid').seen_count.max().sum()) or shots != int(identity['shots']):
            raise ValueError(f'{path}: seen counts not cumulative or shots {shots} != {identity["shots"]}')
        export = path.with_name(path.name.replace('round_history_', 'round_psi0_', 1)).with_suffix('.npz')
        checked = None
        if export.exists():
            exported = int((np.load(export)['first_drawn_round'] > 0).sum())
            if exported != distinct:
                raise ValueError(f'{path}: {distinct} distinct drawn from round_history, the export has {exported}')
            checked = True
        row = {c: identity[c] for c in IDENTITY} | dict(distinct_drawn=distinct, checked_against_round_export=checked)
        rows.append(row)
        by_round['new_distinct'] = by_round.distinct_through_round.diff().fillna(by_round.distinct_through_round)
        rounds += [{**row, **r} for r in by_round.to_dict('records')]
    arms = chosen[IDENTITY + ['arm']].drop_duplicates()
    adaptive = pd.DataFrame(rows).merge(arms, on=IDENTITY, how='inner')
    uniform = chosen[chosen.method == 'uniform'].drop_duplicates(['condition', 'sds_file'])
    uniform = uniform[IDENTITY + ['arm']].assign(distinct_drawn=uniform.dim_sampled.astype(int), checked_against_round_export=None)
    table = pd.concat([adaptive, uniform], ignore_index=True).assign(system_key=key, method_family='QSENSE-SQD')
    return table, pd.DataFrame(rounds).merge(arms, on=IDENTITY, how='inner').assign(system_key=key)


def ucj_repetition(key: str, study) -> pd.DataFrame:
    runs = ucj_runs(study, REPO_ROOT / study.output_dir)
    return pd.DataFrame(dict(system_key=key, system=runs.system, method_family='UCJ-SQD', arm='UCJ-SQD', shots=runs.shots,
                             replicate=runs.replicate, seed=runs.seed, distinct_drawn=runs.dim_sampled.astype(int), subspace_dim=runs.dim))


# ── final states ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def record_config(row: pd.Series) -> dict:
    lines = (REPO_ROOT / row.jsonl).read_text().splitlines()
    record = json.loads(lines[int(row.line) - 1])
    if Path(record['config']['read_from']).name != row.sds_file:
        raise ValueError(f'{row.jsonl}:{row.line} reads {record["config"]["read_from"]}, the run table says {row.sds_file}')
    return record['config']


def exported_final_state(study, row: pd.Series) -> tuple[Path | None, str]:
    """The final-state export of a run (its own, else a byte-identical rerun's) and where it comes from."""
    stem = row.sds_file.removeprefix('sampled_sds_').removesuffix('.txt')
    name = f'final_state_{stem}_enrich_rotated_{row.pp_rot.replace("_max", "_mm")}.npz'
    folder = (REPO_ROOT / row.jsonl).parent
    if (folder / name).exists():
        return folder / name, 'export'
    sample = REPO_ROOT / repo_relative(record_config(row)['read_from'])
    for root in study.sections.get('diagnostics', {}).get('subspace_state_roots', []):
        candidate = REPO_ROOT / root / folder.relative_to(REPO_ROOT / study.sweep_root) / name
        rerun_sample = REPO_ROOT / root / sample.relative_to(REPO_ROOT / study.sweep_root)
        if candidate.exists() and rerun_sample.exists() and file_hash(rerun_sample) == file_hash(sample):
            return candidate, 'export of a byte-identical rerun'
    return None, ''


def rediagonalize(key: str, row: pd.Series) -> Path:
    """main.py --read_only on the run's sample file with the record's settings, rotation off, the final state exported here."""
    from parameter_sweep_naive_grid_search import run_single_experiment
    config = record_config(row)
    config.update(read_from=str(REPO_ROOT / repo_relative(config['read_from'])), input_molecule=str(REPO_ROOT / repo_relative(config['input_molecule'])),
                  read_only=True, sample_only=False, rotate_orbitals=False, export_subspace_ground_states=True, export_allocation=False,
                  export_round_history=False, export_pair_amplitudes=False)
    if config.get('cache_dir'):
        config['cache_dir'] = str(REPO_ROOT / repo_relative(config['cache_dir']))
    target = OUT / 'rediagonalized_final_states' / key / row.condition / str(row.system) / f'replicate_{row.replicate}' / row.method
    target.mkdir(parents=True, exist_ok=True)
    stem = row.sds_file.removeprefix('sampled_sds_').removesuffix('.txt')
    path = target / f'final_state_{stem}_enrich_unrotated.npz'
    if path.exists():
        return path
    result = run_single_experiment(config, results_dir=str(target))
    with (OUT / 'rediagonalization_records.jsonl').open('a') as handle:
        handle.write(json.dumps({k: v for k, v in result.items() if k != 'config'} | {'config': config, 'record': f'{row.jsonl}:{row.line}'}, default=str) + '\n')
    if result['status'] != 'success' or not path.exists():
        raise RuntimeError(f'{row.jsonl}:{row.line}: re-diagonalization {result["status"]}: {str(result.get("stderr", result.get("error")))[-600:]}')
    if abs(result['calculated_ground_state_energy'] - row.E_before) > RECORD_ENERGY_TOL_HA:
        raise RebuildMismatch(f'{row.jsonl}:{row.line}: re-diagonalized E {result["calculated_ground_state_energy"]:.10f}, record {row.E_before:.10f}')
    return path


def qsense_states(key: str, study, chosen: pd.DataFrame, references: References, issues: list) -> list[dict]:
    rows = []
    for _, row in chosen.sort_values(['fcidump', 'shots']).iterrows():
        start = time.time()
        try:
            path, source = exported_final_state(study, row)
            if path is None:
                path, source = rediagonalize(key, row), 're-diagonalized sample file'

            def compute() -> dict:
                state = np.load(path)
                result = state_counts(state['alpha_strings'], state['beta_strings'], state['coefficients_before_rotation'],
                                      float(state['energy_before_rotation']), references(row.fcidump, row.system))
                if 'coefficients_after_rotation' in state.files:
                    result |= coefficient_counts(state['coefficients_after_rotation'], 'after_rotation_')
                return result | dict(recorded_energy_difference=float(state['energy_before_rotation']) - row.E_before)
            result = _cached(cache_file('qsense', state=file_hash(path), fcidump=file_hash(REPO_ROOT / row.fcidump)), compute)
        except (RebuildMismatch, RuntimeError, ValueError) as exc:
            issues.append(dict(system_key=key, record=f'{row.jsonl}:{row.line}', issue=str(exc)))
            print(f'  NOT ANALYSED {row.jsonl}:{row.line}: {exc}', flush=True)
            continue
        rows.append(dict(system_key=key, method_family='QSENSE-SQD', arm=row.arm, **row[IDENTITY].to_dict(), frame=row.frame,
                         fcidump=row.fcidump, record=f'{row.jsonl}:{row.line}', source=source, file=str(path.relative_to(REPO_ROOT)), **result))
        if time.time() - start > 5:
            print(f'  {key} {row.system} {row.arm} {row.shots:.0e} rep {row.replicate}: {source}, {time.time() - start:.0f} s', flush=True)
    return rows


def rebuilt(kind: str, identity: dict, build) -> Path:
    """The kept file of one rebuilt baseline state (alpha, beta, coefficients, energy), built once."""
    path = REBUILT / f'{kind}_{hashlib.sha256(json.dumps(identity, sort_keys=True, default=str).encode()).hexdigest()[:24]}.npz'
    if not path.exists():
        state = build()
        REBUILT.mkdir(exist_ok=True)
        np.savez_compressed(path, alpha_strings=np.asarray(state['alpha'], dtype=np.uint64), beta_strings=np.asarray(state['beta'], dtype=np.uint64),
                            coefficients=np.asarray(state['coefficients'], dtype=float), energy=state['energy'],
                            identity=json.dumps(identity, sort_keys=True, default=str))
    return path


def ucj_states(key: str, study, references: References, issues: list) -> list[dict]:
    runs, rows = ucj_runs(study, REPO_ROOT / study.output_dir), []
    for (system, frame, reps, dump), group in runs.groupby(['system', 'frame', 'reps', 'fcidump'], sort=False):
        fcidump = REPO_ROOT / dump
        t1, t2, rotation, files = ucj_amplitudes(group.ccsd_preparation.iloc[0], fcidump)
        circuit = {}
        for _, run in group.sort_values('shots').iterrows():
            identity = dict(shots=int(run.shots), seed=int(run.seed), split_spins=bool(run.split_spins), tol=None if pd.isna(run.tol) else float(run.tol))
            files_identity = dict(files=[file_hash(f) for f in [fcidump, *files]], reps=int(reps), **identity)

            def build() -> dict:
                if 'state' not in circuit:
                    circuit['state'] = ucj_circuit_state(fcidump, t1, t2, rotation, int(reps))
                state = ucj_sqd_state(circuit['state'], fcidump, **identity)
                if (state['sampled'], state['dim']) != (int(run.dim_sampled), int(run.dim)):
                    raise RebuildMismatch(f'{run.csv}:{run.line}: rebuilt {state["sampled"]} drawn / {state["dim"]}, record {run.dim_sampled} / {run.dim}')
                return state
            start = time.time()
            try:
                path = rebuilt('ucj_sqd', files_identity, build)

                def compute() -> dict:
                    state = np.load(path)
                    return state_counts(state['alpha_strings'], state['beta_strings'], state['coefficients'], float(state['energy']),
                                        references(dump, system)) | dict(recorded_energy_difference=float(state['energy']) - run.E_before)
                result = _cached(cache_file('ucj_sqd', **files_identity), compute)
            except (RebuildMismatch, RuntimeError) as exc:
                issues.append(dict(system_key=key, record=f'{run.csv}:{run.line}', issue=str(exc)))
                print(f'  NOT ANALYSED {run.csv}:{run.line}: {exc}', flush=True)
                continue
            rows.append(dict(system_key=key, method_family='UCJ-SQD', arm='UCJ-SQD', system=system, frame=frame, fcidump=dump, shots=run.shots,
                             replicate=run.replicate, seed=run.seed, record=f'{run.csv}:{run.line}', source='rebuilt from seed',
                             file=str(path.relative_to(REPO_ROOT)), **result))
            if time.time() - start > 5:
                print(f'  {key} UCJ-SQD {system} {run.shots:.0e} rep {run.replicate}: {time.time() - start:.0f} s', flush=True)
    return rows


def hci_states(key: str, study, references: References, issues: list) -> list[dict]:
    grid, settings, rows = read(REPO_ROOT / study.output_dir, 'hci'), study.sections['benchmark']['hci'], []
    for _, run in grid.sort_values(['system', 'frame', 'seed', 'eps']).iterrows():
        system = study.systems[run.system]
        dump = system.fcidump(run.frame)
        identity = dict(fcidump=file_hash(REPO_ROOT / dump), seed=run.seed, eps=float(run.eps), tol=settings.get('tol'))

        def build() -> dict:
            state = hci_state(REPO_ROOT / dump, system, settings, run.seed, float(run.eps))
            if state['dim'] != int(run.dim) or abs(state['energy'] - run.E) > 1e-8:
                raise RebuildMismatch(f'HCI {run.system} {run.seed} {run.eps:g}: rebuilt {state["dim"]} at {state["energy"]:.10f}, csv {run.dim} at {run.E:.10f}')
            return state
        try:
            path = rebuilt('hci', identity, build)

            def compute() -> dict:
                state = np.load(path)
                return state_counts(state['alpha_strings'], state['beta_strings'], state['coefficients'], float(state['energy']),
                                    references(dump, run.system)) | dict(recorded_energy_difference=float(state['energy']) - run.E)
            result = _cached(cache_file('hci', **identity), compute)
        except RebuildMismatch as exc:
            issues.append(dict(system_key=key, record=f'HCI {run.system} {run.seed} {run.eps:g}', issue=str(exc)))
            print(f'  NOT ANALYSED HCI {run.system} {run.seed} {run.eps:g}: {exc}', flush=True)
            continue
        rows.append(dict(system_key=key, method_family='HCI', arm=f'HCI from {run.seed.upper()}', system=run.system, frame=run.frame, fcidump=dump,
                         eps=float(run.eps), hci_seed=run.seed, source='rebuilt', file=str(path.relative_to(REPO_ROOT)), **result))
    return rows


# ── overlaps ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def frame_map(key: str, frame: str, references: References, study, system: str) -> np.ndarray | None:
    """The orbital rotation carrying a state of ``frame`` into the QSENSE frame (None: the same frame), checked on the FCI ground states."""
    if frame == QSENSE_FRAME[key]:
        return None
    rotation = np.load(REPO_ROOT / FRAME_MAPS[(key, frame)], allow_pickle=True)['rotation']
    spec = study.systems[system]
    moved = kernel.orbital_rotation(references(spec.fcidump(frame), system).vector, rotation, spec.norb if hasattr(spec, 'norb') else rotation.shape[0], spec.nelec)
    target = references(spec.fcidump(QSENSE_FRAME[key]), system).vector
    if 1 - abs(np.vdot(target, moved)) / (np.linalg.norm(target) * np.linalg.norm(moved)) > FRAME_MAP_TOL:
        raise ValueError(f'{key}: the {frame} -> {QSENSE_FRAME[key]} orbital rotation does not map the FCI ground states onto each other')
    return rotation


def load_vector(state: pd.Series, reference, rotation: np.ndarray | None) -> tuple[np.ndarray, np.ndarray]:
    """(sorted flat addresses, normalized coefficients) of a final state in the QSENSE frame (dense when rotated)."""
    data = np.load(REPO_ROOT / state.file)
    coefficients = data['coefficients_before_rotation'] if 'coefficients_before_rotation' in data.files else data['coefficients']
    hamiltonian = reference.hamiltonian
    addresses = kernel.string_addresses(data['alpha_strings'], data['beta_strings'], hamiltonian.norb, hamiltonian.nelec)
    if rotation is not None:
        coefficients = kernel.orbital_rotation(kernel.embed(np.asarray(coefficients, dtype=float), addresses, hamiltonian.size), rotation,
                                               hamiltonian.norb, hamiltonian.nelec)
        addresses = np.arange(hamiltonian.size)
    order = np.argsort(addresses)
    coefficients = np.asarray(coefficients, dtype=float)[order]
    return addresses[order], coefficients / np.linalg.norm(coefficients)


def overlap(a: tuple[np.ndarray, np.ndarray], b: tuple[np.ndarray, np.ndarray]) -> float:
    _, ia, ib = np.intersect1d(a[0], b[0], assume_unique=True, return_indices=True)
    return float(abs(np.dot(a[1][ia], b[1][ib])))


def overlap_sets(key: str, states: pd.DataFrame) -> list[tuple]:
    """Per (geometry, budget): the FCI ground state, the HCI state nearest in size to the headline (R = 3) per seed, and every sampled
    final state of that budget."""
    sets = []
    sampled = states[states.method_family != 'HCI']
    for (system, shots), group in sampled[sampled.system_key == key].groupby(['system', 'shots']):
        hci = states[(states.system_key == key) & (states.method_family == 'HCI') & (states.system == system)]
        headline = group[group.arm == 'headline, R = 3']
        target = headline.dim.median() if len(headline) else group.dim.median()
        nearest = hci.loc[hci.assign(distance=np.abs(np.log(hci.dim / target))).groupby('hci_seed').distance.idxmin()] if len(hci) else hci
        order = {'UCJ-SQD': 0, 'uniform baseline': 1, 'fixed sectors, R = 3': 2, 'fixed sectors, R = 5': 3, 'headline, R = 3': 4, 'headline, R = 5': 5}
        group = group.assign(_order=group.arm.map(order)).sort_values(['_order', 'replicate'])
        sets.append((system, shots, pd.concat([nearest, group.drop(columns='_order')], ignore_index=True)))
    return sets


def label(state: pd.Series) -> str:
    if state.method_family == 'HCI':
        return f'HCI {state.hci_seed.upper()} eps {state.eps:.3g} ({int(state.dim):,} dets)'
    return f'{state.arm}, rep {int(state.replicate)}'


def overlaps(key: str, study, states: pd.DataFrame) -> pd.DataFrame:
    references, rows = References(study), []
    for system, shots, group in overlap_sets(key, states):
        frame = QSENSE_FRAME[key]
        reference = references(study.systems[system].fcidump(frame), system)
        fci = (np.arange(reference.hamiltonian.size), reference.vector / np.linalg.norm(reference.vector))
        maps = {f: frame_map(key, f, references, study, system) for f in group.frame.unique()}
        reference = references(study.systems[system].fcidump(frame), system)          # frame_map may have loaded the other frame's
        vectors = [('FCI', fci)] + [(label(s), load_vector(s, reference, maps[s.frame])) for _, s in group.iterrows()]
        for i, (name_i, a) in enumerate(vectors):
            for j, (name_j, b) in enumerate(vectors):
                if j < i:
                    continue
                value = overlap(a, b)
                rows += [dict(system_key=key, system=system, shots=shots, state_i=x, state_j=y, index_i=p, index_j=q, overlap=value,
                              one_minus_overlap_squared=1 - value ** 2) for x, y, p, q in {(name_i, name_j, i, j), (name_j, name_i, j, i)}]
        print(f'  overlaps {key} {system} {shots:.0e}: {len(vectors)} states', flush=True)
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--part', choices=['repetition', 'baselines', 'qsense', 'overlaps', 'all'], default='all')
    parser.add_argument('--systems', nargs='*', default=list(STUDIES))
    args = parser.parse_args()
    CACHE.mkdir(exist_ok=True)
    git = lambda *a: subprocess.run(['git', *a], cwd=REPO, capture_output=True, text=True).stdout.strip()
    provenance_file = OUT / 'provenance.json'           # one entry per part run, so a later part keeps the earlier entries
    provenance = json.loads(provenance_file.read_text()) if provenance_file.exists() else {}
    provenance[f'{args.part} {" ".join(args.systems)}'] = dict(
        started=time.strftime('%Y-%m-%d %H:%M:%S'), commit=git('rev-parse', 'HEAD'), dirty_files=git('status', '--porcelain', '--untracked-files=no').splitlines(),
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), studies=STUDIES, zero_threshold=ZERO, thresholds=SMALL,
        record_energy_tol_ha=RECORD_ENERGY_TOL_HA, python=sys.version)
    provenance_file.write_text(json.dumps(provenance, indent=2))
    loaded = {}
    for key in args.systems:
        study = load_study(REPO / STUDIES[key])
        runs, samples, _ = load_runs(study)
        loaded[key] = (study, runs, samples, selected_runs(study, runs))

    if args.part in ('repetition', 'all'):
        repetition, rounds = [], []
        for key, (study, runs, samples, chosen) in loaded.items():
            table, by_round = qsense_repetition(key, study, runs, samples, chosen)
            repetition += [table, ucj_repetition(key, study)]
            rounds.append(by_round)
        repetition = pd.concat(repetition, ignore_index=True)
        repetition['draws_per_distinct'] = repetition.shots / repetition.distinct_drawn
        repetition['redraws_per_distinct'] = repetition.draws_per_distinct - 1
        repetition.to_csv(OUT / 'repetition_by_run.csv', index=False)
        rounds = pd.concat(rounds, ignore_index=True)
        rounds['draws_per_new_distinct'] = rounds.round_shots / rounds.new_distinct
        rounds.to_csv(OUT / 'repetition_by_round.csv', index=False)
        print(f'repetition: {len(repetition)} runs, {int(repetition.checked_against_round_export.eq(True).sum())} checked against a round export', flush=True)

    for part in ('baselines', 'qsense'):
        if args.part not in (part, 'all'):
            continue
        states, issues = [], []
        for key, (study, runs, samples, chosen) in loaded.items():
            references = References(study)
            print(f'{key}: {part}', flush=True)
            states += (hci_states(key, study, references, issues) + ucj_states(key, study, references, issues) if part == 'baselines'
                       else qsense_states(key, study, chosen, references, issues))
            frame = pd.DataFrame(states)
            frame['zero_fraction'] = frame[f'below_{ZERO:g}'] / frame.dim
            frame.to_csv(OUT / f'final_state_coefficients_{part}.csv', index=False)
            pd.DataFrame(issues, columns=['system_key', 'record', 'issue']).to_csv(OUT / f'states_not_analysed_{part}.csv', index=False)
        print(f'{part}: {len(states)} states, {len(issues)} not analysed', flush=True)

    if args.part in ('overlaps', 'all'):
        states = pd.concat([pd.read_csv(OUT / f'final_state_coefficients_{part}.csv', dtype={'system': str}) for part in ('baselines', 'qsense')],
                           ignore_index=True)       # geometry keys stay text ("1.10")
        states.to_csv(OUT / 'final_state_coefficients.csv', index=False)
        pd.concat([overlaps(key, study, states) for key, (study, *_rest) in loaded.items()], ignore_index=True).to_csv(OUT / 'overlaps.csv', index=False)


if __name__ == '__main__':
    main()
