"""Compare the determinant sets of HCI, UCJ-SQD and SQuAD (the headline arm of each report) at N2 (10e,10o), [2Fe-2S] (10e,10o), N2 (10e,14o).

PYTHONPATH=. .venv/bin/python -I experiments/determinant_set_comparison_2026-12-10/compare_determinant_sets.py --systems n2_10o fe2s2 n2_14o

Writes, beside this file (--output-dir): coverage.csv, sanity_checks.txt, pairs.csv (two sets and what they share), weights.csv (the weight
of the exact state, or of the tightest HCI state at 14 orbitals, that a set can represent). Conventions and readers: determinant_sets.py.
The replicate k of UCJ-SQD and of SQuAD only share a label: their seeds are independent.
"""
from __future__ import annotations

import argparse
import hashlib
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO), str(HERE)]

import determinant_sets as ds                                 # noqa: E402
from sqdlab.baselines import seed_thresholds                  # noqa: E402
from sqdlab.config import load_study                         # noqa: E402

UCJ_RUNS = REPO / 'experiments/ucj_sqd_with_stored_samples_2026-12-10/run_1'
UCJ_ARMS = {'raw': ['sampled_determinants_only_10o', 'sampled_determinants_only_10o_fe2s2', 'sampled_determinants_only_14o',
                    'sampled_determinants_only_1e8_14o'],
            'a_times_b': ['a_times_b_10o'], 'pooled': ['pooled_10o', 'pooled_14o', 'pooled_1e8_14o']}
UCJ_REPLICATES = 5
NELEC = (5, 5)
SYSTEMS = {                      # report folder, study, the headline's run columns, orbitals, the frame SQuAD runs in
    'n2_10o': dict(study='studies/n2_10o_rounds_and_shots_decided_during_the_run_grid.toml', report='results/n2/rounds_and_shots_decided_during_the_run_grid',
                   b=1e4, eps1=1e-12, norb=10, frame='HF', exact=True),
    'fe2s2': dict(study='studies/fe2s2_10o_rounds_and_shots_decided_during_the_run_grid.toml', report='results/fe2s2/rounds_and_shots_decided_during_the_run_grid',
                  b=1e3, eps1=1e-12, norb=10, frame='CASSCF', exact=True),
    'n2_14o': dict(study='studies/n2_14o_window0-13_rounds_and_shots_decided_during_the_run.toml', report='results/n2_14o/rounds_and_shots_decided_during_the_run',
                   b=1e6, eps1=1e-5, norb=14, frame='HF', exact=False),
}
checks: list[tuple[str, bool, str]] = []
notes: list[str] = []          # what a check could not tell, said as it is


def check(name: str, passed: bool, detail: str = '') -> None:
    checks.append((name, bool(passed), detail))


def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def geometry_label(value) -> str:
    """'1.10' for 1.1, '1.10' or '1.1'; a name such as 'fe2s2' stays."""
    try:
        return f'{float(value):.2f}'
    except ValueError:
        return str(value)


def squad_files(spec: dict) -> pd.DataFrame:
    """One row per headline run of the report: system, geometry, replicate, seed and its round_psi0 file (None when missing)."""
    runs = pd.read_csv(next((REPO / spec['report'] / 'csv').glob('*round_runs.csv')))
    headline = runs[(runs.method == 'en') & (runs.amp_access == False) & (runs.shots_per_round_policy == 'fixed_shots_to_highest_scored_state')  # noqa: E712
                    & (runs.shots_per_round_policy_fixed_shots == spec['b']) & np.isclose(runs.rounds_policy_energy_lowering_threshold, spec['eps1'], rtol=1e-6)
                    & np.isclose(runs.sector_admission_threshold, 1e-6, rtol=1e-6) & (runs.flat_sampling_within_each_state == False)].copy()  # noqa: E712
    headline['geometry'] = headline.system.map(geometry_label)
    path = headline.history_file.str.replace('round_history_', 'round_psi0_').str.replace(r'\.csv$', '.npz', regex=True)
    headline['file'] = [REPO / p if (REPO / p).exists() else None for p in path]
    return headline[['geometry', 'replicate', 'seed', 'E_ref', 'file', 'run']].sort_values(['geometry', 'replicate']).reset_index(drop=True)      # run: its row of csv/*round_metrics.csv


def ucj_runs() -> pd.DataFrame:
    """One row per stored UCJ draw (molecule, shots, reps, seed) and arm: replicate, sample file, and the dimensions its run recorded."""
    frames = []
    for space, arms in UCJ_ARMS.items():
        for arm in arms:
            for csv in sorted((UCJ_RUNS / arm).glob('*/replicate_*/*/standard_sqd_results_*.csv')):
                frame = pd.read_csv(csv)
                frame['space'], frame['arm'] = space, arm
                frame['replicate'] = int(csv.parts[-3].split('_')[1])
                frame['molecule'] = csv.parts[-4]
                frames.append(frame[['space', 'arm', 'molecule', 'replicate', 'shots', 'reps', 'seed', 'sample_file', 'SDs_pre_split', 'SDs_final', 'status', 'E', 'soft_singlet_penalty']])
    return pd.concat(frames, ignore_index=True)


def ucj_system(molecule: str) -> tuple[str, str]:
    """(system key, geometry label) of a UCJ molecule stem."""
    found = re.match(r'n2_(\d)_(\d\d)_ccpvdz_(\d\d)o10e', molecule)
    if found:
        return f'n2_{found.group(3)}o', f'{found.group(1)}.{found.group(2)}'
    if molecule.startswith('fe2s2'):
        return 'fe2s2', 'fe2s2'
    raise ValueError(molecule)


def fcidump_of(molecule: str, sha256: str) -> Path:
    """The FCIDUMP named ``molecule`` whose content is the one a UCJ sample's identity file recorded (several folders share a name)."""
    found = [p for p in (REPO / 'hamiltonians').rglob(f'{molecule}_FCIDUMP') if sha256_of(p) == sha256]
    if not found:
        raise FileNotFoundError(f'{molecule}: no FCIDUMP with sha256 {sha256}')
    return found[0]


def popcounts_ok(keys: np.ndarray, norb: int) -> bool:
    alpha, beta = ds.from_keys(keys)
    count = lambda x: np.array([bin(int(v)).count('1') for v in x])      # noqa: E731
    return bool((count(alpha) == NELEC[0]).all() and (count(beta) == NELEC[1]).all() and int(alpha.max()) < 2 ** norb and int(beta.max()) < 2 ** norb
                and len(np.unique(keys)) == len(keys))


def hci_sets(fcidump: Path, system, settings: dict, cache: Path) -> list[dict]:
    return [dict(eps=eps, **ds.hci_set(fcidump, system, settings, 'hf', eps, cache)) for eps in seed_thresholds(settings, 'hf')]


def pair(keys_x: np.ndarray, keys_y: np.ndarray, **labels) -> dict:
    return dict(**labels, **ds.overlap_row(keys_x, keys_y))


def compare_system(name: str, spec: dict, output: Path, ucj: pd.DataFrame, rows: list, weights: list, coverage: list) -> None:
    study = load_study(REPO / spec['study'])
    settings = study.sections['benchmark']['hci']
    cache = output / 'hci_sets'
    hci_table = pd.read_csv(next((REPO / spec['report'] / 'csv').glob('*_hci.csv')))
    squad = squad_files(spec)
    ucj = ucj[ucj.molecule.map(lambda m: ucj_system(m)[0]) == name]
    frame_state = {}                                           # FCIDUMP -> (hci sets, exact state or None, reference for the weights)

    def frame(fcidump: Path, geometry: str):
        if fcidump not in frame_state:
            system = study.systems[geometry]
            sets = hci_sets(fcidump, system, settings, cache)
            exact = ds.exact_state(fcidump, NELEC) if spec['exact'] else None
            tightest = min(sets, key=lambda s: s['eps'])
            reference = (exact['keys'], exact['coefficients'], 'exact') if exact else (tightest['keys'], tightest['coefficients'], 'tightest_hci')
            frame_state[fcidump] = (sets, exact, reference)
        return frame_state[fcidump]

    for geometry in sorted(squad.geometry.unique()):
        system = study.systems[geometry]
        squad_dump = REPO / system.fcidump(spec['frame'])
        sets, exact, (ref_keys, ref_coefficients, reference_name) = frame(squad_dump, geometry)
        # HCI rebuilt = the report's HCI
        recorded = hci_table[(hci_table.system.map(geometry_label) == geometry) & (hci_table.frame == spec['frame'])
                             & (hci_table.seed == 'hf')].set_index('eps')
        for s in sets:
            row = recorded.loc[recorded.index[np.isclose(recorded.index.astype(float), s['eps'], rtol=1e-9)][0]]
            check(f'{name} {geometry}: rebuilt HCI eps={s["eps"]:g} equals csv/hci.csv', s['dim'] == int(row.dim) and abs(s['energy'] - row.E) < 1e-8,
                  f'rebuilt {s["dim"]} dets at {s["energy"]:.10f} Ha; csv {int(row.dim)} at {row.E:.10f}')
        if exact:
            expected = float(squad[squad.geometry == geometry].E_ref.iloc[0])
            check(f'{name} {geometry}: exact state energy equals the report\'s E_ref', abs(exact['energy'] - expected) < 1e-6, f'{exact["energy"]:.8f} vs {expected:.8f}')
        for s in sets:
            weights.append(dict(system=name, geometry=geometry, method='hci', space='variational', detail=f'eps={s["eps"]:g}', replicate=0, frame=squad_dump.name,
                                size=len(s['keys']), reference=reference_name, captured_weight=ds.captured_weight(s['keys'], ref_keys, ref_coefficients)))
        sizes = [len(s['keys']) for s in sets]
        tightest = min(sets, key=lambda s: s['eps'])

        # SQuAD vs HCI
        bags = {}
        for _, run in squad[squad.geometry == geometry].iterrows():
            coverage.append(dict(system=name, geometry=geometry, method='squad', replicate=run.replicate, present=run.file is not None, source=str(run.file)))
            if run.file is None:
                continue
            keys, last_round, bag_size = ds.squad_bag(run.file)
            bags[run.replicate] = (run.file, keys)
            check(f'{name} {geometry} squad rep {run.replicate}: strings valid, unique, bag size equals the recorded one', popcounts_ok(keys, spec['norb']) and len(keys) == bag_size,
                  f'{len(keys)} keys, bag_size {bag_size}')
            check(f'{name} {geometry} squad rep {run.replicate}: file is of this FCIDUMP', Path(str(np.load(run.file)['fcidump'])).resolve() == squad_dump.resolve(), str(np.load(run.file)['fcidump']))
            if spec['exact']:
                recorded_energy = float(np.load(run.file)['energy'][-1])
                span = ds.span_energy(squad_dump, keys, NELEC)
                check(f'{name} {geometry} squad rep {run.replicate}: H in the span of the bag has the energy the run recorded (a lowest root of any spin is not above it)',
                      span <= recorded_energy + 1e-7 and recorded_energy - span < 1e-3, f'span {span:.8f} Ha, recorded {recorded_energy:.8f} Ha, difference {recorded_energy - span:.2e}')
            nearest = sets[ds.nearest_in_size(sizes, len(keys))]
            for label, target in (('nearest_dimension', nearest), ('tightest', tightest)):
                rows.append(pair(keys, target['keys'], system=name, geometry=geometry, replicate=run.replicate, first='squad', first_detail=f'final round {last_round}',
                                 second='hci', second_detail=f'eps={target["eps"]:g} ({label})', same_frame=True))
            weights.append(dict(system=name, geometry=geometry, method='squad', space='bag', detail=f'round {last_round}', replicate=run.replicate, frame=squad_dump.name,
                                size=len(keys), reference=reference_name, captured_weight=ds.captured_weight(keys, ref_keys, ref_coefficients)))
        for k, j in zip(sorted(bags)[:-1], sorted(bags)[1:]):
            rows.append(pair(bags[k][1], bags[j][1], system=name, geometry=geometry, replicate=k, first='squad', first_detail='final', second='squad',
                             second_detail=f'final, replicate {j} (noise floor)', same_frame=True))

        # UCJ against HCI (its own frame) and SQuAD (same replicate label)
        for molecule in sorted(ucj.molecule.unique()):
            if ucj_system(molecule)[1] != geometry:
                continue
            from standard_sqd import read_sample_identity
            ucj_dump = fcidump_of(molecule, read_sample_identity(ucj[ucj.molecule == molecule].sample_file.iloc[0])['fcidump_sha256'])
            same_frame = sha256_of(ucj_dump) == sha256_of(squad_dump)
            ucj_sets, ucj_exact, (u_keys, u_coefficients, u_reference) = frame(ucj_dump, geometry)
            u_sizes = [len(s['keys']) for s in ucj_sets]
            if not same_frame:
                for s in ucj_sets:
                    weights.append(dict(system=name, geometry=geometry, method='hci', space='variational', detail=f'eps={s["eps"]:g}', replicate=0, frame=ucj_dump.name,
                                        size=len(s['keys']), reference=u_reference, captured_weight=ds.captured_weight(s['keys'], u_keys, u_coefficients)))
            u_tightest = min(ucj_sets, key=lambda s: s['eps'])
            draws = ucj[ucj.molecule == molecule].drop_duplicates(['shots', 'reps', 'seed'])
            for replicate in range(1, UCJ_REPLICATES + 1):
                have = ucj[(ucj.molecule == molecule) & (ucj.replicate == replicate)]
                coverage.append(dict(system=name, geometry=geometry, method='ucj', replicate=replicate, present=len(have) > 0, source=f'{have.sample_file.nunique()} draws'))
            for _, draw in draws.iterrows():
                path = Path(draw.sample_file)
                check(f'{name} {geometry} ucj {path.name}: its identity file names this FCIDUMP', read_sample_identity(str(path))['fcidump_sha256'] == sha256_of(ucj_dump), '')
                spaces = ds.ucj_spaces(path, spec['norb'], NELEC)
                for space, keys in spaces.items():
                    assert popcounts_ok(keys, spec['norb']), (path, space)
                recorded_runs = ucj[(ucj.molecule == molecule) & (ucj.shots == draw.shots) & (ucj.reps == draw.reps) & (ucj.seed == draw.seed)]
                for _, run in recorded_runs.iterrows():
                    draws_recorded = run.space == 'raw' or len(spaces['raw']) == run.SDs_pre_split          # the non-split arm records no draw count
                    check(f'{name} {geometry} ucj {path.name} [{run.space}]: rebuilt dimension equals the run record', len(spaces[run.space]) == run.SDs_final and draws_recorded,
                          f'{len(spaces[run.space])} vs {run.SDs_final}; draws {len(spaces["raw"])} vs {run.SDs_pre_split}')
                replicate = int(recorded_runs.replicate.iloc[0])
                for _, run in recorded_runs[(recorded_runs.space == 'pooled') & (recorded_runs.shots == 1e4) & (recorded_runs.reps == 3)].iterrows():
                    again = ds.product_energy(ucj_dump, spaces['pooled'], soft_singlet_penalty=run.soft_singlet_penalty)
                    check(f'{name} {geometry} ucj {path.name}: standard_sqd.py\'s solver on the U x U read here gives the energy the run recorded', abs(again - run.E) < 1e-6,
                          f'{again:.8f} Ha, recorded {run.E:.8f} Ha')
                for space, keys in spaces.items():
                    detail = f'shots={draw.shots:g}, reps={draw.reps}'
                    nearest = ucj_sets[ds.nearest_in_size(u_sizes, len(keys))]
                    for label, target in (('nearest_dimension', nearest), ('tightest', u_tightest)):
                        rows.append(pair(keys, target['keys'], system=name, geometry=geometry, replicate=replicate, first='ucj', first_detail=f'{space}; {detail}',
                                         second='hci', second_detail=f'eps={target["eps"]:g} ({label})', same_frame=True))
                    if replicate in bags:
                        path_squad, _ = bags[replicate]
                        matched_round = ds.squad_round_nearest_in_size(path_squad, len(keys))
                        squad_keys, _, _ = ds.squad_bag(path_squad, matched_round)
                        rows.append(pair(keys, squad_keys, system=name, geometry=geometry, replicate=replicate, first='ucj', first_detail=f'{space}; {detail}', second='squad',
                                         second_detail=f'round {matched_round} (nearest dimension)', same_frame=same_frame))
                    weights.append(dict(system=name, geometry=geometry, method='ucj', space=space, detail=detail, replicate=replicate, frame=ucj_dump.name, size=len(keys),
                                        reference=u_reference, captured_weight=ds.captured_weight(keys, u_keys, u_coefficients)))
            if exact:
                raw_keys = ds.ucj_spaces(Path(draws.sort_values(['shots', 'reps']).sample_file.iloc[-1]), spec['norb'], NELEC)['raw']      # the largest draw: small ones hold no weight to tell by
                correct = ds.captured_weight(raw_keys, ucj_exact['keys'], ucj_exact['coefficients'])
                a, b = ds.from_keys(raw_keys)
                reversed_ = lambda x: np.array([int(format(int(v), f'0{spec["norb"]}b')[::-1], 2) for v in x], dtype=np.uint64)      # noqa: E731
                wrong = ds.captured_weight(ds.to_keys(reversed_(a), reversed_(b)), ucj_exact['keys'], ucj_exact['coefficients'])
                hf = ds.to_keys([2 ** NELEC[0] - 1], [2 ** NELEC[1] - 1])[0]
                detail = f'weight {correct:.4f} as read, {wrong:.2e} bit-reversed; Hartree-Fock determinant present: {hf in set(raw_keys.tolist())}'
                if correct > 0.5:
                    check(f'{name} {geometry} ucj: reading orbital p as bit p captures the exact weight; bit-reversed reading does not', correct > 100 * wrong and hf in set(raw_keys.tolist()), detail)
                else:
                    notes.append(f'{name} {geometry} ucj: the bit-reversal test cannot tell here, the largest draw holds only {correct:.3f} of the exact state ({detail})')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--systems', nargs='+', choices=list(SYSTEMS), default=list(SYSTEMS))
    parser.add_argument('--output-dir', type=Path, default=HERE)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    ucj = ucj_runs()
    check('every stored UCJ run has status success', (ucj.status == 'success').all(), f'{len(ucj)} rows; statuses {sorted(ucj.status.astype(str).unique())}')
    rows, weights, coverage = [], [], []
    for name in args.systems:
        compare_system(name, SYSTEMS[name], args.output_dir, ucj, rows, weights, coverage)
    pd.DataFrame(rows).to_csv(args.output_dir / 'pairs.csv', index=False)
    pd.DataFrame(weights).to_csv(args.output_dir / 'weights.csv', index=False)
    pd.DataFrame(coverage).to_csv(args.output_dir / 'coverage.csv', index=False)
    missing = [c for c in coverage if not c['present']]
    check('every replicate of every method is present', not missing, f'{len(coverage)} replicates listed, missing: {missing}')
    lines = [f'{"PASS" if ok else "FAIL"}  {name}  {detail}' for name, ok, detail in checks] + [f'NOTE  {note}' for note in notes]
    (args.output_dir / 'sanity_checks.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines[-40:]))
    print(f'{sum(ok for _, ok, _ in checks)} of {len(checks)} checks pass; {len(rows)} pairs, {len(weights)} weights')


if __name__ == '__main__':
    main()
