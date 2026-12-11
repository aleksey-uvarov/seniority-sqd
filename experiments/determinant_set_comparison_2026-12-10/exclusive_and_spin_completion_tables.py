"""Two tables for the manuscript, per system and geometry (owner, 2026-12-10).

PYTHONPATH=. .venv/bin/python -I experiments/determinant_set_comparison_2026-12-10/exclusive_and_spin_completion_tables.py [systems...]

Table 1: SQuAD bag S, HCI set H (the threshold nearest S in dimension, per seed), the determinants only S holds (S \\ H), only H holds (H \\ S).
  The energy error of S and H is that of their span; for the "-only" columns it is the lowering of the common set's energy by adding them
  (E(S & H) - E(S & H plus the exclusive determinants)), in mHa, which is E(S & H) - E(S) or E(S & H) - E(H) by construction.
Table 2: H against H with spin completion: every spatial pattern (closed and open orbitals) H holds is filled with all its M_S = 0 spin assignments.
  Last column: plain HCI at the dimension of the completed set (log-log interpolation between thresholds), to see whether completion beats a looser threshold.
Mean +- SD over the SQuAD replicates (HCI is deterministic). SQuAD's error is the run's recorded energy before the final orbital rotation.
"""
from __future__ import annotations

import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]
import compare_determinant_sets as cds                       # noqa: E402
import determinant_sets as ds                                 # noqa: E402
import manuscript_checks as mc                                # noqa: E402
from sqdlab.baselines import seed_thresholds                  # noqa: E402

MHA = 1e3


def spin_completion(keys: np.ndarray) -> np.ndarray:
    """``keys`` plus every M_S = 0 spin assignment of each spatial pattern (closed mask, open mask) they hold."""
    pattern = np.unique(mc.patterns(keys)[0])
    closed, opened = pattern >> np.uint64(32), pattern & np.uint64((1 << 32) - 1)
    alpha, beta = [], []
    for c, o in zip(closed.tolist(), opened.tolist()):
        bits = [1 << p for p in range(32) if o >> p & 1]
        for chosen in combinations(bits, len(bits) // 2):
            a = sum(chosen)
            alpha.append(c | a)
            beta.append(c | (o ^ a))
    return ds.to_keys(alpha, beta)


def hci_choices(c: dict, geometry: str, dim: float) -> list[dict]:
    """Per seed, the HCI set nearest ``dim`` in log size (Fe2S2: the AF set at 6e-5 is among the candidates)."""
    spec, study = c['spec'], c['study']
    dump = cds.REPO / study.systems[geometry].fcidump(spec['frame'])
    chosen = []
    for seed in (['af', 'hf'] if c['name'] == 'fe2s2' else ['hf']):
        epsilons = list(seed_thresholds(c['settings'], seed)) + ([6e-5] if (c['name'], seed) == ('fe2s2', 'af') else [])
        sets = [dict(seed=seed, eps=eps, **ds.hci_set(dump, study.systems[geometry], c['settings'], seed, eps, c['cache'])) for eps in epsilons]
        chosen.append(sets[ds.nearest_in_size([s['dim'] for s in sets], dim)])
    return [dict(h, dump=dump) for h in chosen]


def plain_hci_table(c: dict, geometry: str, seed: str, table: pd.DataFrame, target_dim: int, e_ref: float) -> pd.DataFrame:
    """The report's HCI (dim, err_mHa) of ``seed``, extended to thresholds 0.75x tighter each step until a set reaches ``target_dim`` (rebuilt, cached)."""
    spec, study = c['spec'], c['study']
    dump = cds.REPO / study.systems[geometry].fcidump(spec['frame'])
    rows, eps = table[['dim', 'err_mHa']].copy(), min(seed_thresholds(c['settings'], seed))
    for _ in range(14):
        if rows.dim.max() >= target_dim:
            break
        eps *= 0.75
        h = ds.hci_set(dump, study.systems[geometry], c['settings'], seed, eps, c['cache'])
        rows = pd.concat([rows, pd.DataFrame([dict(dim=h['dim'], err_mHa=(ds.span_energy(dump, h['keys'], cds.NELEC) - e_ref) * MHA)])], ignore_index=True)
    return rows


def ms(values) -> str:
    values = np.asarray(values, dtype=float)
    return f'{values.mean():.4g} ± {values.std(ddof=1):.2g}' if len(values) > 1 else f'{values.mean():.4g}'


def one_system(name: str, first: list, second: list) -> None:
    c = mc.context(name)
    for geometry, runs in c['runs'].groupby('geometry'):
        hci_table = c['hci'][(c['hci'].geometry == geometry) & (c['hci'].frame == c['spec']['frame'])]
        for h in hci_choices(c, geometry, runs.dim.mean()):
            label = f'{name} {geometry}' + (f' ({h["seed"]} seed, eps {h["eps"]:.3g})' if name == 'fe2s2' else '')
            e_hci = ds.span_energy(h['dump'], h['keys'], cds.NELEC)
            rows = []
            for _, run in runs.iterrows():
                bag, _, _ = ds.squad_bag(run.file)
                common = np.intersect1d(bag, h['keys'], assume_unique=True)
                e_common = ds.span_energy(h['dump'], common, cds.NELEC)
                err_squad = run.err_before
                err_hci = (e_hci - run.E_ref) * MHA
                rows.append(dict(n_squad=len(bag), err_squad=err_squad, n_hci=len(h['keys']), err_hci=err_hci, n_common=len(common), err_common=(e_common - run.E_ref) * MHA,
                                 n_only_squad=len(bag) - len(common), n_only_hci=len(h['keys']) - len(common),
                                 low_squad=(e_common - run.E_ref) * MHA - err_squad, low_hci=(e_common - run.E_ref) * MHA - err_hci))
            t = pd.DataFrame(rows)
            first.append({'system': label, 'SQuAD: SDs': ms(t.n_squad), 'SQuAD: error (mHa)': ms(t.err_squad), 'HCI: SDs': ms(t.n_hci), 'HCI: error (mHa)': ms(t.err_hci),
                          'common SDs': ms(t.n_common), 'common error (mHa)': ms(t.err_common),
                          'SQuAD-only: SDs': ms(t.n_only_squad), 'SQuAD-only: lowering (mHa)': ms(t.low_squad), 'SQuAD-only: per 1000 SDs': ms(t.low_squad / t.n_only_squad * 1e3),
                          'HCI-only: SDs': ms(t.n_only_hci), 'HCI-only: lowering (mHa)': ms(t.low_hci), 'HCI-only: per 1000 SDs': ms(t.low_hci / t.n_only_hci * 1e3)})
            e_ref = runs.E_ref.iloc[0]
            completed = spin_completion(h['keys'])
            err_completed = (ds.span_energy(h['dump'], completed, cds.NELEC) - e_ref) * MHA
            table = plain_hci_table(c, geometry, h['seed'], hci_table[hci_table.seed == h['seed']], len(completed), e_ref)
            second.append({'system': label, 'HCI: SDs': len(h['keys']), 'HCI: error (mHa)': (e_hci - e_ref) * MHA, 'HCI + spin completion: SDs': len(completed),
                           'HCI + spin completion: error (mHa)': err_completed, 'added SDs': len(completed) - len(h['keys']),
                           'plain HCI at that dimension: error (mHa)': mc.hci_error_at(table, len(completed)), 'SQuAD: SDs': ms(runs.dim), 'SQuAD: error (mHa)': ms(runs.err_before)})
            print(label, 'done', flush=True)


def markdown(frame: pd.DataFrame) -> str:
    cells = [[f'{v:.4g}' if isinstance(v, float) else str(v) for v in row] for row in frame.itertuples(index=False)]
    lines = ['| ' + ' | '.join(frame.columns) + ' |', '|' + '---|' * len(frame.columns)] + ['| ' + ' | '.join(row) + ' |' for row in cells]
    return '\n'.join(lines)


def main() -> None:
    names = sys.argv[1:] or ['n2_10o', 'n2_14o', 'fe2s2']
    first, second = [], []
    for name in names:
        one_system(name, first, second)
    out = ['TABLE 1: SQuAD, HCI and the determinants only one of them holds (mean ± SD over SQuAD replicates; HCI deterministic)',
           markdown(pd.DataFrame(first)), '',
           'TABLE 2: HCI and HCI with spin completion', markdown(pd.DataFrame(second)), '']
    (HERE / f'exclusive_and_spin_completion_tables_{"_".join(names)}.md').write_text('\n'.join(out))
    print('\n'.join(out))


if __name__ == '__main__':
    main()
