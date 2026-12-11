"""Numbers behind the HCI / SQuAD statements of the manuscript paragraphs (N2 14o, [2Fe-2S] 10o; N2 10o for reference).

PYTHONPATH=. .venv/bin/python -I experiments/determinant_set_comparison_2026-12-10/manuscript_checks.py <part> [systems...]
parts: energy (error against dimension, SQuAD before and after the orbital rotation, HCI), exclusive (what the determinants only one method holds
add), spin (spin-completeness of the sets and the open shells of the exclusive determinants), deadwood (how much of a SQuAD bag its own state does
not need: weight and energy after keeping its largest determinants).
"""
from __future__ import annotations

import sys
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]
import compare_determinant_sets as cds                       # noqa: E402
import determinant_sets as ds                                 # noqa: E402
from sqdlab.baselines import seed_thresholds                  # noqa: E402
from sqdlab.config import load_study                          # noqa: E402

pd.set_option('display.width', 250, 'display.max_columns', 40, 'display.max_rows', 500, 'display.float_format', '{:.4g}'.format)
MHA = 1e3


def context(name: str) -> dict:
    spec = cds.SYSTEMS[name]
    folder = cds.REPO / spec['report'] / 'csv'
    study = load_study(cds.REPO / spec['study'])
    runs = cds.squad_files(spec)
    metrics = pd.read_csv(next(folder.glob('*round_metrics.csv')))
    links = pd.read_csv(next(folder.glob('*round_run_links.csv')))
    last = metrics.sort_values('round').groupby('run').tail(1).set_index('run')
    runs['dim'] = runs.run.map(last.cumulative_unique_dets)
    runs['shots'] = runs.run.map(last.shots_cumulative)
    runs['err_before'] = (runs.run.map(last.E0) - runs.E_ref) * MHA
    runs['err_after'] = runs.run.map(links.groupby('run').final_error.first()) * MHA
    hci = pd.read_csv(next(folder.glob('*_hci.csv')))
    hci['geometry'] = hci.system.map(cds.geometry_label)
    hci['err_mHa'] = hci.err * MHA
    return dict(name=name, spec=spec, study=study, runs=runs, hci=hci, settings=study.sections['benchmark']['hci'], cache=HERE / name / 'hci_sets')


def hci_error_at(table: pd.DataFrame, dim: float) -> float:
    """HCI error (mHa) at ``dim`` determinants by log-log interpolation between the two nearest thresholds (nan outside the range)."""
    table = table.sort_values('dim')
    if not table.dim.min() <= dim <= table.dim.max():
        return float('nan')
    return float(np.exp(np.interp(np.log(dim), np.log(table.dim), np.log(table.err_mHa))))


def hci_dim_for(table: pd.DataFrame, error: float) -> float:
    """Smallest HCI dimension whose error is at most ``error`` mHa (nan when no threshold reaches it)."""
    reached = table[table.err_mHa <= error]
    return float(reached.dim.min()) if len(reached) else float('nan')


def energy(c: dict) -> None:
    rows = []
    for geometry, runs in c['runs'].groupby('geometry'):
        hci = c['hci'][(c['hci'].geometry == geometry) & (c['hci'].frame == c['spec']['frame'])]
        for seed, table in hci.groupby('seed'):
            tightest = table.sort_values('dim').iloc[-1]
            rows.append(dict(system=c['name'], geometry=geometry, hci_seed=seed, squad_dim=runs.dim.mean(), squad_err_before_rotation=runs.err_before.mean(),
                             squad_err_after_rotation=runs.err_after.mean(), hci_dim_at_equal_dim=runs.dim.mean(), hci_err_interpolated_at_squad_dim=hci_error_at(table, runs.dim.mean()),
                             hci_tightest_dim=tightest.dim, hci_tightest_err=tightest.err_mHa, hci_dim_needed_for_squad_err=hci_dim_for(table, runs.err_before.mean()),
                             dim_ratio_squad_over_hci_tightest=runs.dim.mean() / tightest.dim))
    print(pd.DataFrame(rows).T.to_string(), '\n')


def states(c: dict, geometry: str) -> tuple[Path, dict, list[dict]]:
    study, spec = c['study'], c['spec']
    dump = cds.REPO / study.systems[geometry].fcidump(spec['frame'])
    exact = ds.exact_state(dump, cds.NELEC) if spec['exact'] else None
    sets = []
    for seed in (['hf', 'af'] if c['name'] == 'fe2s2' else ['hf']):
        for eps in list(seed_thresholds(c['settings'], seed)) + ([6e-5] if (c['name'], seed) == ('fe2s2', 'af') else []):      # 6e-5: 18,816 determinants, the dimension of SQuAD's bag
            sets.append(dict(seed=seed, eps=eps, **ds.hci_set(dump, study.systems[geometry], c['settings'], seed, eps, c['cache'])))
    return dump, exact, sets


def exclusive(c: dict, hci_dims: tuple[int, ...]) -> None:
    """E(C), E(S) = E(C + S only), E(H) = E(C + H only) for C = S and H, S the SQuAD bag, H the HCI sets of ``hci_dims`` determinants."""
    geometry = sorted(c['runs'].geometry.unique())[0]
    dump, exact, sets = states(c, geometry)
    rows = []
    for _, run in c['runs'].iterrows():
        bag, _, _ = ds.squad_bag(run.file)
        e_squad = ds.span_energy(dump, bag, cds.NELEC)
        for h in (s for s in sets if s['dim'] in hci_dims):
            common = np.intersect1d(bag, h['keys'], assume_unique=True)
            only_squad, only_hci = np.setdiff1d(bag, h['keys'], assume_unique=True), np.setdiff1d(h['keys'], bag, assume_unique=True)
            e_common, e_hci = ds.span_energy(dump, common, cds.NELEC), ds.span_energy(dump, h['keys'], cds.NELEC)
            row = dict(replicate=run.replicate, hci=f'{h["seed"]} eps={h["eps"]:.4g}', n_squad=len(bag), n_hci=len(h['keys']), n_common=len(common), n_only_squad=len(only_squad),
                       n_only_hci=len(only_hci), E_common_err=(e_common - run.E_ref) * MHA, E_squad_err=(e_squad - run.E_ref) * MHA, E_hci_err=(e_hci - run.E_ref) * MHA,
                       lowering_by_squad_only=(e_common - e_squad) * MHA, lowering_by_hci_only=(e_common - e_hci) * MHA)
            row['per_1000_dets_squad_only'] = row['lowering_by_squad_only'] / len(only_squad) * 1e3
            row['per_1000_dets_hci_only'] = row['lowering_by_hci_only'] / len(only_hci) * 1e3
            if exact:
                row['weight_only_squad'] = ds.captured_weight(only_squad, exact['keys'], exact['coefficients'])
                row['weight_only_hci'] = ds.captured_weight(only_hci, exact['keys'], exact['coefficients'])
            rows.append(row)
    table = pd.DataFrame(rows)
    print(table.to_string(index=False), '\n')
    print(table.groupby('hci').mean(numeric_only=True).T.to_string(), '\n')


def patterns(keys: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(spatial pattern id, number of open shells) of every determinant: closed and open orbitals together."""
    alpha, beta = ds.from_keys(keys)
    closed, opened = alpha & beta, alpha ^ beta
    shells = np.array([bin(int(v)).count('1') for v in opened])
    return (closed << np.uint64(32)) | opened, shells


def spin_completeness(keys: np.ndarray) -> tuple[float, float]:
    """(share of determinants whose spatial pattern holds every M_S = 0 assignment, mean number of open shells)."""
    pattern, shells = patterns(keys)
    unique, inverse, count = np.unique(pattern, return_inverse=True, return_counts=True)
    open_of = np.zeros(len(unique), dtype=int)
    open_of[inverse] = shells
    complete = count == np.array([comb(int(o), int(o) // 2) for o in open_of])
    return float(complete[inverse].mean()), float(shells.mean())


def spin(c: dict, hci_dims: tuple[int, ...]) -> None:
    geometry = sorted(c['runs'].geometry.unique())[0]
    dump, exact, sets = states(c, geometry)
    rows = []
    for _, run in c['runs'].iterrows():
        bag, _, _ = ds.squad_bag(run.file)
        for h in (s for s in sets if s['dim'] in hci_dims):
            common, only_squad, only_hci = (np.intersect1d(bag, h['keys']), np.setdiff1d(bag, h['keys']), np.setdiff1d(h['keys'], bag))
            hci_patterns = set(patterns(h['keys'])[0].tolist())
            partner = np.isin(patterns(only_squad)[0], list(hci_patterns))
            row = dict(replicate=run.replicate, hci=f'{h["seed"]} eps={h["eps"]:.4g}')
            for label, keys in (('squad', bag), ('hci', h['keys']), ('common', common), ('only_squad', only_squad), ('only_hci', only_hci)):
                complete, shells = spin_completeness(keys)
                row[f'{label}_spin_complete_share'], row[f'{label}_open_shells'] = complete, shells
            row['only_squad_in_a_pattern_hci_has'] = float(partner.mean())
            if exact:
                position = np.searchsorted(exact['keys'], only_squad)
                row['median_abs_c_only_squad'] = float(np.median(np.abs(exact['coefficients'][position])))
                position = np.searchsorted(exact['keys'], only_hci)
                row['median_abs_c_only_hci'] = float(np.median(np.abs(exact['coefficients'][position])))
            rows.append(row)
    table = pd.DataFrame(rows)
    print(table.groupby('hci').mean(numeric_only=True).T.to_string(), '\n')


def final_state(file: Path, reference: dict) -> tuple[np.ndarray, np.ndarray]:
    """(keys in the file's order, coefficients of the last round), the alignment checked by the overlap with ``reference``."""
    with np.load(file, allow_pickle=False) as data:
        last = int(data['round'][-1])
        keys = (data['alpha_strings'].astype(np.uint64) << ds.KEY_SHIFT) | data['beta_strings'].astype(np.uint64)
        coefficients = data[f'coefficients_round{last}']
    keys = keys[:len(coefficients)]
    order = np.argsort(keys)
    position = np.searchsorted(reference['keys'], keys[order])
    position[position == len(reference['keys'])] = 0
    inside = reference['keys'][position] == keys[order]
    overlap = abs(float(np.sum(coefficients[order][inside] * reference['coefficients'][position[inside]])))
    assert overlap > 0.9, f'{file}: coefficients not aligned with the strings (overlap {overlap:.3f})'
    return keys[order], coefficients[order]


def deadwood(c: dict, fractions: tuple[float, ...], replicates: int) -> None:
    for geometry, runs in c['runs'].groupby('geometry'):
        dump, exact, sets = states(c, geometry)
        tightest = max((s for s in sets if s['seed'] == 'hf'), key=lambda s: s['dim'])
        reference = exact or tightest
        table = c['hci'][(c['hci'].geometry == geometry) & (c['hci'].frame == c['spec']['frame'])]
        rows = []
        for _, run in runs.iterrows():
            keys, coefficients = final_state(run.file, reference)
            weight = np.sort(coefficients ** 2)[::-1]
            cumulative = np.cumsum(weight) / weight.sum()
            row = dict(replicate=run.replicate, bag=len(keys), err_bag_mHa=run.err_before)
            for threshold in (1e-4, 1e-6, 1e-8):
                row[f'dets_for_weight_1-{threshold:g}'] = int(np.searchsorted(cumulative, 1 - threshold) + 1)
            for cut in (1e-3, 1e-4, 1e-5):
                small = np.abs(coefficients) < cut
                row[f'share_dets_|c|<{cut:g}'], row[f'weight_of_those_|c|<{cut:g}'] = float(small.mean()), float(np.sum(coefficients[small] ** 2))
            rows.append(row)
        print(f'{c["name"]} {geometry}: SQuAD bag, final state before rotation (reference for the alignment: {"exact" if exact else "tightest HCI"})')
        print(pd.DataFrame(rows).T.to_string(), '\n')
        # energy after keeping the largest determinants (replicates 1..n), against HCI of the same dimension
        energies = []
        for _, run in runs.head(replicates).iterrows():
            keys, coefficients = final_state(run.file, reference)
            order = np.argsort(-np.abs(coefficients))
            sizes = [max(int(round(fraction * len(keys))), 2) for fraction in fractions] + ([tightest['dim']] if tightest['dim'] < len(keys) else [])      # the last: HCI's tightest dimension
            for keep in sizes:
                fraction = keep / len(keys)
                kept = np.sort(keys[order[:keep]])
                error = (ds.span_energy(dump, kept, cds.NELEC) - run.E_ref) * MHA
                energies.append(dict(replicate=run.replicate, fraction=fraction, dets=keep, squad_pruned_err=error, hci_err_same_dim=hci_error_at(table[table.seed == 'hf'], keep),
                                     hci_af_err_same_dim=hci_error_at(table[table.seed == 'af'], keep) if 'af' in set(table.seed) else float('nan')))
        print(f'{c["name"]} {geometry}: the bag cut to its largest determinants, energy error against HCI of the same dimension')
        print(pd.DataFrame(energies).to_string(index=False), '\n')


def main() -> None:
    part, names = sys.argv[1], sys.argv[2:] or list(cds.SYSTEMS)
    for name in names:
        c = context(name)
        print(f'===== {part}: {name}')
        if part == 'energy':
            energy(c)
        elif part in ('exclusive', 'spin'):
            dims = {'fe2s2': (18816, 20104, 21273), 'n2_10o': (5692, 9001, 7676), 'n2_14o': (31682, 51378, 94983)}[name]
            (exclusive if part == 'exclusive' else spin)(c, dims)
        elif part == 'deadwood':
            import os
            deadwood(c, tuple(float(x) for x in os.environ.get('FRACTIONS', '0.1,0.2,0.33,0.5,0.75,1.0').split(',')), replicates=int(os.environ.get('REPLICATES', '1')))


if __name__ == '__main__':
    main()
