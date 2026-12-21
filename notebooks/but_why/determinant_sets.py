"""The determinant sets of HCI, UCJ-SQD and SQuAD at the four 10-orbital systems, and what to measure between two of them.

Where each method keeps its determinants, and what is converted (conventions of systems.py):
- SQuAD: round_psi0_*.npz holds alpha_strings, beta_strings and first_drawn_round; the bag after round r is first_drawn_round <= r.
- HCI: stored nowhere; rebuilt with sqdlab.baselines.hci_state (PyCI) and cached by systems.hci_set.
- UCJ-SQD: sampled_sds_*.txt, one line per distinct draw in the interleaved order a0 b0 a1 b1 ... (ffsim's STRING reversed), read by
  standard_sqd.sample_determinants. Spaces: the draws (raw), A x B (--split_spins) and U x U (--pool_alpha_and_beta_strings, U the union).
The replicate k of UCJ-SQD and of SQuAD only share a label: their seeds are independent.
"""
from __future__ import annotations

import hashlib
import re
from functools import lru_cache
from itertools import combinations
from math import comb
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from matplotlib.figure import Figure

from but_why import systems
from but_why.systems import REPO, System

UCJ_RUNS = REPO / 'experiments/ucj_sqd_with_stored_samples_2026-12-10/run_1'
UCJ_ARMS = {'raw': ['sampled_determinants_only_10o', 'sampled_determinants_only_10o_fe2s2'], 'a_times_b': ['a_times_b_10o'], 'pooled': ['pooled_10o']}
UCJ_REPLICATES = 5
MILLIHARTREE = 1e3
EXTRA_HCI_THRESHOLDS = {('fe2s2', 'af'): (6e-5,)}      # 6e-5 Ha: 18,816 determinants, the dimension of SQuAD's bag
PAIR_COLUMNS = ['system', 'geometry', 'replicate', 'first', 'first_detail', 'second', 'second_detail', 'same_frame']


# ── UCJ-SQD's stored draws ───────────────────────────────────────────────────────────────────────────────────────────────────────


def ucj_spaces(path: str | Path, norb: int, nelec: tuple[int, int]) -> dict[str, np.ndarray]:
    """The three determinant sets of one stored UCJ draw: ``raw`` (the draws), ``a_times_b`` and ``pooled`` (U x U)."""
    from standard_sqd import sample_determinants
    draws = sample_determinants(str(path), norb, nelec)
    alpha, beta = (np.array([d[i] for d in draws], dtype=np.uint64) for i in (0, 1))
    return {'raw': systems.to_keys(alpha, beta), 'a_times_b': systems.product(alpha, beta), 'pooled': systems.product(*(np.union1d(alpha, beta),) * 2)}


def product_energy(fcidump: Path, keys: np.ndarray, soft_singlet_penalty: float = 0.2, tolerance: float = 1e-8) -> float:
    """Energy standard_sqd.py reports for the product of the alpha and beta strings of ``keys`` (soft singlet penalty)."""
    import pyscf.ao2mo
    import pyscf.tools.fcidump
    from standard_sqd import lowest_root_in_product_of_strings
    data = pyscf.tools.fcidump.read(str(fcidump))
    alpha, beta = systems.from_keys(keys)
    eri = pyscf.ao2mo.restore(1, data['H2'], data['NORB'])
    return float(lowest_root_in_product_of_strings(np.unique(alpha), np.unique(beta), data['H1'], eri, data['NORB'], data['NELEC'], data['ECORE'],
                                                   eigensolver_tol=tolerance, soft_singlet_penalty=soft_singlet_penalty)[0])


@lru_cache(maxsize=None)
def ucj_runs() -> pd.DataFrame:
    """One row per stored UCJ run and arm: replicate, sample file, the dimensions and energy its run recorded."""
    frames = []
    for space, arms in UCJ_ARMS.items():
        for arm in arms:
            for csv in sorted((UCJ_RUNS / arm).glob('*/replicate_*/*/standard_sqd_results_*.csv')):
                frame = pd.read_csv(csv)
                frame['space'], frame['arm'] = space, arm
                frame['replicate'] = int(csv.parts[-3].split('_')[1])
                frame['molecule'] = csv.parts[-4]
                frames.append(frame[['space', 'arm', 'molecule', 'replicate', 'shots', 'reps', 'seed', 'sample_file', 'SDs_pre_split', 'SDs_final', 'status', 'E',
                                     'soft_singlet_penalty']])
    return pd.concat(frames, ignore_index=True)


def ucj_molecule_system(molecule: str) -> tuple[int, str]:
    """(orbitals, geometry key) of a UCJ molecule stem."""
    found = re.match(r'n2_(\d)_(\d\d)_ccpvdz_(\d\d)o10e', molecule)
    if found:
        return int(found.group(3)), f'{found.group(1)}.{found.group(2)}'
    if molecule.startswith('fe2s2'):
        return 10, 'fe2s2'
    raise ValueError(molecule)


def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fcidump_of(molecule: str, sha256: str) -> Path:
    """The FCIDUMP named ``molecule`` with the sha256 a UCJ sample recorded (several folders share a name)."""
    found = [p for p in (REPO / 'hamiltonians').rglob(f'{molecule}_FCIDUMP') if sha256_of(p) == sha256]
    if not found:
        raise FileNotFoundError(f'{molecule}: no FCIDUMP with sha256 {sha256}')
    return found[0]


# ── measures between sets ────────────────────────────────────────────────────────────────────────────────────────────────────────


def overlap_row(first: np.ndarray, second: np.ndarray) -> dict:
    """Sizes, the common determinants, and the shares: of each set that the other holds, and the Jaccard index."""
    common = systems.intersection_size(first, second)
    return dict(size_first=len(first), size_second=len(second), common=common, share_of_first_in_second=common / len(first),
                share_of_second_in_first=common / len(second), jaccard=common / (len(first) + len(second) - common))


def nearest_in_size(sizes: list[int], size: int) -> int:
    """Index of the entry of ``sizes`` closest to ``size`` on a log scale."""
    return int(np.argmin(np.abs(np.log(np.asarray(sizes, dtype=float)) - np.log(size))))


def squad_round_nearest_in_size(path: str | Path, size: int) -> int:
    """The round whose bag has the size closest to ``size`` (log scale; the earlier round on a tie)."""
    with np.load(path, allow_pickle=False) as data:
        rounds, sizes = data['round'], data['bag_size'].astype(float)
    return int(rounds[int(np.argmin(np.abs(np.log(sizes) - np.log(size))))])


def popcounts_ok(keys: np.ndarray, norb: int, nelec: tuple[int, int]) -> bool:
    """True when every determinant has ``nelec`` electrons in ``norb`` orbitals and no determinant repeats."""
    alpha, beta = systems.from_keys(keys)
    count = lambda x: np.bitwise_count(x).astype(int)      # noqa: E731
    return bool((count(alpha) == nelec[0]).all() and (count(beta) == nelec[1]).all() and int(alpha.max()) < 2 ** norb and int(beta.max()) < 2 ** norb
                and len(np.unique(keys)) == len(keys))


def pair(keys_first: np.ndarray, keys_second: np.ndarray, **labels) -> dict:
    return dict(**labels, **overlap_row(keys_first, keys_second))


def hci_sets_of_seed_hf(system: System, fcidump: Path) -> list[dict]:
    """The HCI sets of the study's thresholds, seed hf, in the frame of ``fcidump``."""
    return [dict(eps=eps, **systems.hci_set(system, 'hf', eps, fcidump)) for eps in systems.hci_thresholds(system, 'hf')]


# ── spin and spatial patterns of a set ───────────────────────────────────────────────────────────────────────────────────────────


def spatial_patterns(keys: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(spatial pattern id, number of open shells) of every determinant; the pattern is closed and open orbitals together."""
    alpha, beta = systems.from_keys(keys)
    return ((alpha & beta) << systems.KEY_SHIFT) | systems.open_shell_pattern(keys), systems.seniority(keys)


def spin_completeness(keys: np.ndarray) -> tuple[float, float]:
    """(share of determinants whose spatial pattern holds every M_S = 0 assignment, mean number of open shells)."""
    pattern, shells = spatial_patterns(keys)
    unique, inverse, count = np.unique(pattern, return_inverse=True, return_counts=True)
    open_of = np.zeros(len(unique), dtype=int)
    open_of[inverse] = shells
    complete = count == np.array([comb(int(o), int(o) // 2) for o in open_of])
    return float(complete[inverse].mean()), float(shells.mean())


def spin_completion(keys: np.ndarray) -> np.ndarray:
    """``keys`` plus every M_S = 0 spin assignment of each spatial pattern (closed mask, open mask) they hold."""
    pattern = np.unique(spatial_patterns(keys)[0])
    closed, opened = pattern >> systems.KEY_SHIFT, pattern & np.uint64((1 << 32) - 1)
    alpha, beta = [], []
    for c, o in zip(closed.tolist(), opened.tolist()):
        bits = [1 << p for p in range(32) if o >> p & 1]
        for chosen in combinations(bits, len(bits) // 2):
            a = sum(chosen)
            alpha.append(c | a)
            beta.append(c | (o ^ a))
    return systems.to_keys(alpha, beta)


# ── the report's runs and HCI table, and HCI against dimension ───────────────────────────────────────────────────────────────────


def squad_runs_and_hci_table(system: System) -> dict:
    """``runs``: headline replicates with dimension, shots, errors before and after rotation (mHa); ``hci_table``: the report's HCI rows."""
    folder = system.report_dir / 'csv'
    runs = systems.squad_headline_runs(system)
    metrics = pd.read_csv(next(folder.glob('*round_metrics.csv')))
    links = pd.read_csv(next(folder.glob('*round_run_links.csv')))
    last = metrics.sort_values('round').groupby('run').tail(1).set_index('run')
    runs['dimension'] = runs.run.map(last.cumulative_unique_dets)
    runs['shots'] = runs.run.map(last.shots_cumulative)
    runs['error_before_rotation_mHa'] = (runs.run.map(last.E0) - runs.E_ref) * MILLIHARTREE
    runs['error_after_rotation_mHa'] = runs.run.map(links.groupby('run').final_error.first()) * MILLIHARTREE
    return dict(runs=runs, hci_table=report_hci_table(system))


def report_hci_table(system: System) -> pd.DataFrame:
    """The report's HCI rows (``*_hci.csv``) of the system's geometry and frame, with ``geometry`` and ``err_mHa``."""
    table = pd.read_csv(next((system.report_dir / 'csv').glob('*_hci.csv')))
    table['geometry'] = table.system.map(systems.geometry_label)
    table['err_mHa'] = table.err * MILLIHARTREE
    return table[(table.geometry == systems.geometry_label(system.geometry)) & (table.frame == system.frame)].reset_index(drop=True)


def hci_error_at(table: pd.DataFrame, dimension: float) -> float:
    """HCI error (mHa) at ``dimension`` by log-log interpolation between thresholds (nan outside the range)."""
    table = table.sort_values('dim')
    if not table.dim.min() <= dimension <= table.dim.max():
        return float('nan')
    return float(np.exp(np.interp(np.log(dimension), np.log(table.dim), np.log(table.err_mHa))))


def hci_dimension_for(table: pd.DataFrame, error: float) -> float:
    """Smallest HCI dimension whose error is at most ``error`` mHa (nan when no threshold reaches it)."""
    reached = table[table.err_mHa <= error]
    return float(reached.dim.min()) if len(reached) else float('nan')


def hci_sets_nearest_in_size(system: System, dimension: float) -> list[dict]:
    """Per seed, the HCI set nearest ``dimension`` in log size ([2Fe-2S] AF also tries 6e-5 Ha); dicts of hci_set plus seed, eps, fcidump."""
    chosen = []
    for seed in system.hci_seeds:
        thresholds = list(systems.hci_thresholds(system, seed)) + list(EXTRA_HCI_THRESHOLDS.get((system.name, seed), ()))
        sets = [dict(seed=seed, eps=eps, **systems.hci_set(system, seed, eps)) for eps in thresholds]
        chosen.append(sets[nearest_in_size([s['dim'] for s in sets], dimension)])
    return [dict(h, fcidump=system.fcidump) for h in chosen]


def plain_hci_table_extended(system: System, seed: str, table: pd.DataFrame, target_dimension: int, reference_energy: float) -> pd.DataFrame:
    """The report's HCI (dim, err_mHa), extended by thresholds 0.75x tighter each step until a set reaches ``target_dimension``."""
    rows, eps = table[['dim', 'err_mHa']].copy(), min(systems.hci_thresholds(system, seed))
    for _ in range(14):
        if rows.dim.max() >= target_dimension:
            break
        eps *= 0.75
        found = systems.hci_set(system, seed, eps)
        error = (systems.span_energy(system, found['keys']) - reference_energy) * MILLIHARTREE
        rows = pd.concat([rows, pd.DataFrame([dict(dim=found['dim'], err_mHa=error)])], ignore_index=True)
    return rows


# ── the comparison of one system ─────────────────────────────────────────────────────────────────────────────────────────────────


@lru_cache(maxsize=None)
def compare_system(system: System) -> dict[str, pd.DataFrame]:
    """pairs, weights, coverage, checks and notes of one system, computed once per process."""
    name, geometry, nelec, norb = system.name, system.geometry, system.nelec, system.norb
    checks: list[tuple[str, bool, str]] = []
    notes: list[str] = []
    rows: list[dict] = []
    weights: list[dict] = []
    coverage: list[dict] = []

    def check(label: str, passed: bool, detail: str = '') -> None:
        checks.append((label, bool(passed), detail))

    from standard_sqd import read_sample_identity
    hci_table = report_hci_table(system)
    squad = systems.squad_headline_runs(system)
    ucj_all = ucj_runs()
    ucj = ucj_all[ucj_all.molecule.apply(lambda molecule: ucj_molecule_system(molecule) == (norb, geometry))]
    check(f'{name}: every stored UCJ run has status success', (ucj.status == 'success').all(), f'{len(ucj)} rows; statuses {sorted(ucj.status.astype(str).unique())}')
    frame_state: dict[str, tuple[list[dict], dict]] = {}      # sha256 of a FCIDUMP -> (its hci sets, its exact state)

    def frame(fcidump: Path) -> tuple[list[dict], dict]:
        digest = sha256_of(fcidump)
        if digest not in frame_state:
            frame_state[digest] = (hci_sets_of_seed_hf(system, fcidump), systems.exact_state(system, fcidump))
        return frame_state[digest]

    squad_dump = system.fcidump
    sets, exact = frame(squad_dump)
    reference_keys, reference_coefficients, reference_name = exact['keys'], exact['coefficients'], 'exact'
    recorded = hci_table[hci_table.seed == 'hf'].set_index('eps')
    for s in sets:
        row = recorded.loc[recorded.index[np.isclose(recorded.index.astype(float), s['eps'], rtol=1e-9)][0]]
        check(f'{name}: rebuilt HCI eps={s["eps"]:g} equals csv/hci.csv', s['dim'] == int(row.dim) and abs(s['energy'] - row.E) < 1e-8,
              f'rebuilt {s["dim"]} dets at {s["energy"]:.10f} Ha; csv {int(row.dim)} at {row.E:.10f}')
    expected = float(squad.E_ref.iloc[0])
    check(f'{name}: exact state energy equals the report\'s E_ref', abs(exact['energy'] - expected) < 1e-6, f'{exact["energy"]:.8f} vs {expected:.8f}')
    for s in sets:
        weights.append(dict(system=name, geometry=geometry, method='hci', space='variational', detail=f'eps={s["eps"]:g}', replicate=0, frame=squad_dump.name,
                            size=len(s['keys']), reference=reference_name, captured_weight=systems.captured_weight(s['keys'], reference_keys, reference_coefficients)))
    sizes = [len(s['keys']) for s in sets]
    tightest = min(sets, key=lambda s: s['eps'])

    # SQuAD against HCI and against itself
    bags = {}
    for _, run in squad.iterrows():
        label = f'{name} squad rep {run.replicate}'
        coverage.append(dict(system=name, geometry=geometry, method='squad', replicate=run.replicate, present=run.round_psi0_file is not None, source=str(run.round_psi0_file)))
        if run.round_psi0_file is None:
            continue
        keys, last_round, bag_size = systems.squad_bag(run.round_psi0_file)
        bags[run.replicate] = (run.round_psi0_file, keys)
        check(f'{label}: strings valid, unique, bag size equals the recorded one', popcounts_ok(keys, norb, nelec) and len(keys) == bag_size, f'{len(keys)} keys, bag_size {bag_size}')
        check(f'{label}: file is of this FCIDUMP', Path(str(np.load(run.round_psi0_file)['fcidump'])).resolve() == squad_dump.resolve(), str(np.load(run.round_psi0_file)['fcidump']))
        recorded_energy = float(np.load(run.round_psi0_file)['energy'][-1])
        span = systems.span_energy(system, keys)
        check(f'{label}: H in the span of the bag has the energy the run recorded (a lowest root of any spin is not above it)',
              span <= recorded_energy + 1e-7 and recorded_energy - span < 1e-3, f'span {span:.8f} Ha, recorded {recorded_energy:.8f} Ha, difference {recorded_energy - span:.2e}')
        nearest = sets[nearest_in_size(sizes, len(keys))]
        for kind, target in (('nearest_dimension', nearest), ('tightest', tightest)):
            rows.append(pair(keys, target['keys'], system=name, geometry=geometry, replicate=run.replicate, first='squad', first_detail=f'final round {last_round}',
                             second='hci', second_detail=f'eps={target["eps"]:g} ({kind})', same_frame=True))
        weights.append(dict(system=name, geometry=geometry, method='squad', space='bag', detail=f'round {last_round}', replicate=run.replicate, frame=squad_dump.name,
                            size=len(keys), reference=reference_name, captured_weight=systems.captured_weight(keys, reference_keys, reference_coefficients)))
    for k, j in zip(sorted(bags)[:-1], sorted(bags)[1:]):
        rows.append(pair(bags[k][1], bags[j][1], system=name, geometry=geometry, replicate=k, first='squad', first_detail='final', second='squad',
                         second_detail=f'final, replicate {j} (noise floor)', same_frame=True))

    # UCJ-SQD against HCI (its own frame) and SQuAD (same replicate label)
    for molecule in sorted(ucj.molecule.unique()):
        ucj_dump = fcidump_of(molecule, read_sample_identity(ucj[ucj.molecule == molecule].sample_file.iloc[0])['fcidump_sha256'])
        same_frame = sha256_of(ucj_dump) == sha256_of(squad_dump)
        ucj_sets, ucj_exact = frame(ucj_dump)
        u_keys, u_coefficients, u_reference = ucj_exact['keys'], ucj_exact['coefficients'], 'exact'
        u_sizes = [len(s['keys']) for s in ucj_sets]
        if not same_frame:
            for s in ucj_sets:
                weights.append(dict(system=name, geometry=geometry, method='hci', space='variational', detail=f'eps={s["eps"]:g}', replicate=0, frame=ucj_dump.name,
                                    size=len(s['keys']), reference=u_reference, captured_weight=systems.captured_weight(s['keys'], u_keys, u_coefficients)))
        u_tightest = min(ucj_sets, key=lambda s: s['eps'])
        draws = ucj[ucj.molecule == molecule].drop_duplicates(['shots', 'reps', 'seed'])
        for replicate in range(1, UCJ_REPLICATES + 1):
            have = ucj[(ucj.molecule == molecule) & (ucj.replicate == replicate)]
            coverage.append(dict(system=name, geometry=geometry, method='ucj', replicate=replicate, present=len(have) > 0, source=f'{have.sample_file.nunique()} draws'))
        for _, draw in draws.iterrows():
            path = Path(draw.sample_file)
            check(f'{name} ucj {path.name}: its identity file names this FCIDUMP', read_sample_identity(str(path))['fcidump_sha256'] == sha256_of(ucj_dump), '')
            spaces = ucj_spaces(path, norb, nelec)
            for space, keys in spaces.items():
                assert popcounts_ok(keys, norb, nelec), (path, space)
            recorded_runs = ucj[(ucj.molecule == molecule) & (ucj.shots == draw.shots) & (ucj.reps == draw.reps) & (ucj.seed == draw.seed)]
            for _, run in recorded_runs.iterrows():
                draws_recorded = run.space == 'raw' or len(spaces['raw']) == run.SDs_pre_split          # the non-split arm records no draw count
                check(f'{name} ucj {path.name} [{run.space}]: rebuilt dimension equals the run record', len(spaces[run.space]) == run.SDs_final and draws_recorded,
                      f'{len(spaces[run.space])} vs {run.SDs_final}; draws {len(spaces["raw"])} vs {run.SDs_pre_split}')
            replicate = int(recorded_runs.replicate.iloc[0])
            for _, run in recorded_runs[(recorded_runs.space == 'pooled') & (recorded_runs.shots == 1e4) & (recorded_runs.reps == 3)].iterrows():
                again = product_energy(ucj_dump, spaces['pooled'], soft_singlet_penalty=run.soft_singlet_penalty)
                check(f'{name} ucj {path.name}: standard_sqd.py\'s solver on the U x U read here gives the energy the run recorded', abs(again - run.E) < 1e-6,
                      f'{again:.8f} Ha, recorded {run.E:.8f} Ha')
            for space, keys in spaces.items():
                detail = f'shots={draw.shots:g}, reps={draw.reps}'
                nearest = ucj_sets[nearest_in_size(u_sizes, len(keys))]
                for kind, target in (('nearest_dimension', nearest), ('tightest', u_tightest)):
                    rows.append(pair(keys, target['keys'], system=name, geometry=geometry, replicate=replicate, first='ucj', first_detail=f'{space}; {detail}',
                                     second='hci', second_detail=f'eps={target["eps"]:g} ({kind})', same_frame=True))
                if replicate in bags:
                    path_squad, _ = bags[replicate]
                    matched_round = squad_round_nearest_in_size(path_squad, len(keys))
                    squad_keys, _, _ = systems.squad_bag(path_squad, matched_round)
                    rows.append(pair(keys, squad_keys, system=name, geometry=geometry, replicate=replicate, first='ucj', first_detail=f'{space}; {detail}', second='squad',
                                     second_detail=f'round {matched_round} (nearest dimension)', same_frame=same_frame))
                weights.append(dict(system=name, geometry=geometry, method='ucj', space=space, detail=detail, replicate=replicate, frame=ucj_dump.name, size=len(keys),
                                    reference=u_reference, captured_weight=systems.captured_weight(keys, u_keys, u_coefficients)))
        raw_keys = ucj_spaces(Path(draws.sort_values(['shots', 'reps']).sample_file.iloc[-1]), norb, nelec)['raw']      # the largest draw: small ones hold no weight to tell by
        correct = systems.captured_weight(raw_keys, ucj_exact['keys'], ucj_exact['coefficients'])
        alpha, beta = systems.from_keys(raw_keys)
        reversed_ = lambda x: np.array([int(format(int(v), f'0{norb}b')[::-1], 2) for v in x], dtype=np.uint64)      # noqa: E731
        wrong = systems.captured_weight(systems.to_keys(reversed_(alpha), reversed_(beta)), ucj_exact['keys'], ucj_exact['coefficients'])
        hartree_fock = systems.to_keys([2 ** nelec[0] - 1], [2 ** nelec[1] - 1])[0]
        detail = f'weight {correct:.4f} as read, {wrong:.2e} bit-reversed; Hartree-Fock determinant present: {hartree_fock in set(raw_keys.tolist())}'
        if correct > 0.5:
            check(f'{name} ucj: reading orbital p as bit p captures the exact weight; bit-reversed reading does not',
                  correct > 100 * wrong and hartree_fock in set(raw_keys.tolist()), detail)
        else:
            notes.append(f'{name} ucj: the bit-reversal test cannot tell here, the largest draw holds only {correct:.3f} of the exact state ({detail})')
    missing = [c for c in coverage if not c['present']]
    check(f'{name}: every replicate of every method is present', not missing, f'{len(coverage)} replicates listed, missing: {missing}')
    return dict(pairs=pd.DataFrame(rows), weights=pd.DataFrame(weights), coverage=pd.DataFrame(coverage),
                checks=pd.DataFrame(checks, columns=['check', 'passed', 'detail']), notes=pd.DataFrame({'note': notes}))


def pairs_table(system: System) -> pd.DataFrame:
    """Every pair of sets compared: sizes, common determinants, shares and Jaccard index (columns of overlap_row)."""
    return systems.cached_frame(f'determinant_sets_pairs_{system.name}', lambda: compare_system(system)['pairs'], string_columns=('geometry',))


def weights_table(system: System) -> pd.DataFrame:
    """The weight of the exact state each set can represent (captured_weight), per method, space and size."""
    return systems.cached_frame(f'determinant_sets_weights_{system.name}', lambda: compare_system(system)['weights'], string_columns=('geometry',))


def coverage_table(system: System) -> pd.DataFrame:
    """Which replicates of each method were found."""
    return systems.cached_frame(f'determinant_sets_coverage_{system.name}', lambda: compare_system(system)['coverage'], string_columns=('geometry',))


def sanity_checks(system: System) -> pd.DataFrame:
    """The checks that the three methods' files were read as intended: columns check, passed, detail."""
    return systems.cached_frame(f'determinant_sets_checks_{system.name}', lambda: compare_system(system)['checks']).fillna({'detail': ''})


def sanity_check_notes(system: System) -> list[str]:
    """What a check could not tell, said as it is."""
    notes = systems.cached_frame(f'determinant_sets_notes_{system.name}', lambda: compare_system(system)['notes'])
    return notes.note.dropna().tolist() if 'note' in notes else []


# ── the summary over systems ─────────────────────────────────────────────────────────────────────────────────────────────────────


def overlap_table(frame: pd.DataFrame, keys: list[str], first: str, second: str) -> pd.DataFrame:
    """Mean over the replicates of the sizes, shares and Jaccard index of ``frame``'s pairs, grouped by ``keys``."""
    table = frame.groupby(keys).agg(n=('replicate', 'nunique'), size_a=('size_first', 'mean'), size_b=('size_second', 'mean'), share_a_in_b=('share_of_first_in_second', 'mean'),
                                    share_b_in_a=('share_of_second_in_first', 'mean'), jaccard=('jaccard', 'mean'), jaccard_sd=('jaccard', 'std'))
    return table.rename(columns={'size_a': f'size {first}', 'size_b': f'size {second}', 'share_a_in_b': f'share {first} in {second}', 'share_b_in_a': f'share {second} in {first}'})


def compute_summary(system_keys: tuple[str, ...]) -> dict[str, pd.DataFrame]:
    """The summary tables, flat (index columns first), of the systems named in ``system_keys``."""
    chosen = [systems.SYSTEMS[key] for key in system_keys]
    pairs = pd.concat([pairs_table(s) for s in chosen], ignore_index=True)
    weights = pd.concat([weights_table(s) for s in chosen], ignore_index=True)
    coverage = pd.concat([coverage_table(s) for s in chosen], ignore_index=True)
    pairs['second_kind'] = pairs.second_detail.str.extract(r'\((.*)\)')[0].fillna('')
    group = ['system', 'geometry']
    out = {'coverage': coverage.groupby(group + ['method']).present.agg(['sum', 'count']).reset_index()}
    squad_hci = pairs[(pairs['first'] == 'squad') & (pairs.second == 'hci')]
    out['squad_against_hci'] = overlap_table(squad_hci, group + ['second_kind'], 'SQuAD', 'HCI').reset_index()
    floor = pairs[(pairs['first'] == 'squad') & (pairs.second == 'squad')]
    out['squad_replicate_k_against_k_plus_1'] = overlap_table(floor, group, 'SQuAD k', 'SQuAD k+1').reset_index()
    ucj = pairs[pairs['first'] == 'ucj'].copy()
    ucj['space'] = ucj.first_detail.str.split(';').str[0]
    ucj['budget'] = ucj.first_detail.str.split('; ').str[1]
    for second, label in (('hci', 'ucj_against_hci_at_nearest_dimension'), ('squad', 'ucj_against_squad_at_nearest_dimension')):
        part = ucj[(ucj.second == second) & (ucj.second_kind.isin(['nearest_dimension', 'nearest dimension']))]
        keys = group + ['space', 'budget'] + (['same_frame'] if second == 'squad' else [])
        out[label] = overlap_table(part, keys, 'UCJ', second.upper() if second == 'hci' else 'SQuAD').reset_index()
    squad_weight = weights[weights.method == 'squad'].groupby(group).agg(n=('replicate', 'nunique'), size=('size', 'mean'), reference=('reference', 'first'),
                                                                         missing_weight=('captured_weight', lambda w: 1 - w.mean()))
    out['squad_missing_weight'] = squad_weight.reset_index()
    hci_weight = weights[weights.method == 'hci'].assign(missing_weight=lambda d: 1 - d.captured_weight)
    out['hci_missing_weight'] = hci_weight[group + ['frame', 'detail', 'size', 'missing_weight']].reset_index(drop=True)
    ucj_weight = weights[weights.method == 'ucj'].assign(missing_weight=lambda d: 1 - d.captured_weight)
    out['ucj_missing_weight'] = ucj_weight.groupby(group + ['space', 'detail']).agg(n=('replicate', 'nunique'), size=('size', 'mean'),
                                                                                    missing_weight=('missing_weight', 'mean')).reset_index()
    return out


def summary_tables(system_keys: Iterable[str] | None = None) -> dict[str, pd.DataFrame]:
    """The summary tables of the named systems (default all four), cached; means over replicates."""
    keys = tuple(systems.SYSTEMS) if system_keys is None else tuple(system_keys)
    suffix = '_'.join(keys)
    names = ['coverage', 'squad_against_hci', 'squad_replicate_k_against_k_plus_1', 'ucj_against_hci_at_nearest_dimension', 'ucj_against_squad_at_nearest_dimension',
             'squad_missing_weight', 'hci_missing_weight', 'ucj_missing_weight']
    computed: dict[str, pd.DataFrame] = {}

    def compute(name: str) -> pd.DataFrame:
        if not computed:
            computed.update(compute_summary(keys))
        return computed[name]

    return {name: systems.cached_frame(f'determinant_sets_summary_{name}_{suffix}', lambda name=name: compute(name), string_columns=('system', 'geometry')) for name in names}


# ── figure ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────


def figure_missed_weight_against_dimension(system_keys: Iterable[str] | None = None) -> Figure:
    """Exact weight each set misses against its dimension, one panel per system: HCI, SQuAD replicates, UCJ-SQD spaces."""
    from sqdlab import plots
    from sqdlab.figures_shared import DIMENSION
    keys = list(systems.SYSTEMS) if system_keys is None else list(system_keys)
    columns = 2 if len(keys) > 1 else 1
    fig, axes = plots.grid((len(keys) + columns - 1) // columns, columns, panel=(5.0, 4.0))
    ucj_names = {'raw': 'UCJ-SQD, draws', 'a_times_b': 'UCJ-SQD, A x B', 'pooled': 'UCJ-SQD, U x U'}
    for ax, key in zip(axes.ravel(), keys):
        system = systems.SYSTEMS[key]
        weights = weights_table(system)
        weights = weights.assign(missed_weight=1 - weights.captured_weight)
        hci = weights[(weights.method == 'hci') & (weights.frame == system.fcidump.name)]
        plots.curve(ax, hci['size'], hci['missed_weight'], label='HCI, HF seed', color=plots.style.CB_PURPLE, ls=':', marker=plots.HCI_MARKERS[0], gid=plots.REFERENCE)
        squad = weights[weights.method == 'squad']
        ax.plot(squad['size'], squad['missed_weight'], ls='none', marker='o', color='#1F51FF', markersize=plots.MARKER_SIZE, label='SQuAD, replicates')
        for (color, marker), (space, label) in zip(plots.UCJ_STYLES, ucj_names.items()):
            ucj = weights[(weights.method == 'ucj') & (weights.space == space)]
            ax.plot(ucj['size'], ucj['missed_weight'], ls='none', marker=marker, color=color, markersize=0.7 * plots.MARKER_SIZE, alpha=0.7, label=label)
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_title(system.label)
        ax.set_xlabel(DIMENSION)
        ax.set_ylabel('Exact weight outside the set')
    axes.ravel()[0].legend(loc='lower left', frameon=False, fontsize=plots.REFERENCE_SIZE)
    return fig
