"""HCI with spin completion after the run against spin completion inside the loop (owner, 2026-12-11).

PYTHONPATH=. .venv/bin/python -I experiments/determinant_set_comparison_2026-12-10/test_in_loop_spin_completion.py [system:geometry ...]   (default: n2_10o:1.10 ... fe2s2:fe2s2)
Four HCI curves from one seed over the study's thresholds, plus the plot thresholds of [2Fe-2S]:
  plain      pyci.add_hci until nothing is added, lowest root of any spin (the benchmark's HCI)
  post hoc   the plain set of each threshold, every spatial pattern completed afterwards (exclusive_and_spin_completion_tables.py)
  in loop    grow_pyci_hci_spin_completed: spin completion after every add_hci, lowest root of any spin; the selection sees the completed set
  singlet    experiments.fe2s2_hci_seed_comparison.grow_pyci_hci_singlet: in loop, and the solve is the lowest singlet (H + S^2)
The error is against the exact energy. Results are cached next to the HCI sets (inloop_*.npz); prints tables only.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]
import compare_determinant_sets as cds                       # noqa: E402
import determinant_sets as ds                                 # noqa: E402
import exclusive_and_spin_completion_tables as tables         # noqa: E402
import manuscript_checks as mc                                # noqa: E402
from experiments.fe2s2_hci_seed_comparison import grow_pyci_hci_singlet, grow_pyci_hci_spin_completed   # noqa: E402
from sqdlab.baselines import run_options, seed_thresholds     # noqa: E402

MHA = 1e3
pd.set_option('display.width', 250, 'display.max_columns', 40, 'display.max_rows', 500, 'display.float_format', '{:.4g}'.format)


def in_loop(c: dict, geometry: str, seed: str, eps: float, variant: str) -> dict:
    study, spec = c['study'], c['spec']
    dump = cds.REPO / study.systems[geometry].fcidump(spec['frame'])
    target = c['cache'] / f'inloop_{variant}_{dump.stem}_{seed}_eps{eps:.10g}.npz'
    if target.exists():
        with np.load(target) as data:
            return dict(dim=int(data['dim']), energy=float(data['energy']), keys=data['keys'])
    options = run_options(study.systems[geometry], c['settings'], seed)
    grow = grow_pyci_hci_spin_completed if variant == 'in_loop' else grow_pyci_hci_singlet
    trajectory, wfn, _ = grow(str(dump), study.systems[geometry].nelec, eps, **options)
    dets = wfn.to_det_array()[:, :, 0]
    dim, energy, keys = len(wfn), float(trajectory.energy.iloc[-1]), ds.to_keys(dets[:, 0], dets[:, 1])
    np.savez(target, dim=dim, energy=energy, keys=keys)
    return dict(dim=dim, energy=energy, keys=keys)


def at_dimension(dims: np.ndarray, errors: np.ndarray, target: float) -> float:
    order = np.argsort(dims)
    dims, errors = dims[order], errors[order]
    return float(np.exp(np.interp(np.log(target), np.log(dims), np.log(errors)))) if dims[0] <= target <= dims[-1] else float('nan')


def one(name: str, geometry: str) -> None:
    c = mc.context(name)
    seed = 'af' if name == 'fe2s2' else 'hf'
    dump = cds.REPO / c['study'].systems[geometry].fcidump(c['spec']['frame'])
    e_ref = c['runs'][c['runs'].geometry == geometry].E_ref.iloc[0]
    thresholds = sorted(set(seed_thresholds(c['settings'], seed) + (tables_extra if name == 'fe2s2' else [])), reverse=True)
    rows = []
    for eps in thresholds:
        h = ds.hci_set(dump, c['study'].systems[geometry], c['settings'], seed, eps, c['cache'])
        post = tables.spin_completion(h['keys'])
        loop, singlet = in_loop(c, geometry, seed, eps, 'in_loop'), in_loop(c, geometry, seed, eps, 'singlet')
        rows.append(dict(eps=eps, plain_dim=len(h['keys']), plain_err=(ds.span_energy(dump, h['keys'], cds.NELEC) - e_ref) * MHA,
                         post_dim=len(post), post_err=(ds.span_energy(dump, post, cds.NELEC) - e_ref) * MHA,
                         loop_dim=loop['dim'], loop_err=(loop['energy'] - e_ref) * MHA,
                         singlet_dim=singlet['dim'], singlet_err=(singlet['energy'] - e_ref) * MHA,
                         singlet_set_lowest_root_err=(ds.span_energy(dump, singlet['keys'], cds.NELEC) - e_ref) * MHA,
                         loop_in_post=len(np.intersect1d(loop['keys'], post)) / len(loop['keys']),
                         post_in_loop=len(np.intersect1d(loop['keys'], post)) / len(post)))
        print(name, geometry, f'eps {eps:g} done', flush=True)
    table = pd.DataFrame(rows)
    print(f'\n===== {name} {geometry} ({seed} seed): dimension and energy error (mHa) per threshold')
    print(table.to_string(index=False))
    targets = [t for t in (300, 1000, 3000, 6000, 10000, 20000, 30000, 45000) if t <= max(table.plain_dim.max(), table.post_dim.max())]
    print(f'\n----- {name} {geometry}: error (mHa) interpolated at fixed dimension (nan = outside the curve)')
    print(pd.DataFrame([dict(dimension=t, **{k: at_dimension(table[f'{k}_dim'].to_numpy(float), table[f'{k}_err'].to_numpy(float), t)
                                              for k in ('plain', 'post', 'loop', 'singlet')}) for t in targets]).to_string(index=False), '\n')


tables_extra = [6e-5, 4e-5, 3e-5, 2.5e-5, 2e-5, 1.5e-5, 1e-5]


def main() -> None:
    for item in sys.argv[1:] or ['n2_10o:1.10', 'n2_10o:1.50', 'n2_10o:2.50', 'fe2s2:fe2s2']:
        name, geometry = item.split(':')
        one(name, geometry)


if __name__ == '__main__':
    main()
