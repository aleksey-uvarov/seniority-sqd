"""Frozen-run screen of angle-cap rules (states + energies), reusing random_cap_screen.raw_angles / frozen unchanged.

Same counterfactual as experiments/but_why_2026-10-29/interpretation_2026-10-30/random_cap_screen.py: replicate 2 of the fully adaptive arm, R = 3,
its own admitted sectors, per-state shots and psi_0 (so its raw angles); only the rule that turns raw angles into gate angles changes on the
rebuilt states (rounds 2, 3); round 1's state is left as run. Energies before the orbital rotation, solve space = every SD of each drawn
configuration. New subspace solves are cached in this script's folder, never in the repo. Usage: cap_rule_screen.py [quick | owner_set | random_set]
"""
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCREEN = Path('/Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments/but_why_2026-10-29/interpretation_2026-10-30')
sys.path[:0] = [str(SCREEN), '/Users/rodrigo/Desktop/my_repos/seniority-sqd']
import random_cap_screen as S          # imports chem_common: chdir to the repo, read-through caches
import chem_common
import numpy as np
import pandas as pd

L = S.L
CACHE = HERE / 'cache'
CACHE.mkdir(exist_ok=True)


def cached(name, compute):
    """Read the module's and the screen's caches; anything new goes to this folder."""
    for folder in (L.OUT / 'cache', SCREEN / 'cache'):
        if (folder / f'{name}.npz').exists():
            with np.load(folder / f'{name}.npz') as d:
                return {k: d[k] for k in d.files}
    path = CACHE / f'{name}.npz'
    if not path.exists():
        np.savez_compressed(path, **compute())
    with np.load(path) as d:
        return {k: d[k] for k in d.files}


L.cached = cached
Q = np.pi / 4


def clip(c):
    return lambda t, g: np.sign(t) * np.minimum(np.abs(t), c)


def tanh_soft_cap(c):
    """c tanh(theta / c): smooth, odd, ~theta for small angles, never reaches c; distinct raw angles stay distinct."""
    return lambda t, g: c * np.tanh(t / c)


def per_state_rescale(c):
    """Scale every angle of a state by c / max|theta| when the largest exceeds c: keeps the ratios of the raw angles."""
    def f(t, g):
        m = np.abs(t).max() if len(t) else 0.0
        return t * (c / m) if m > c else t
    return f


RULES = {
    'clip pi/8': clip(np.pi / 8),
    'clip pi/6': clip(np.pi / 6),
    'clip pi/5 (0.8 pi/4)': clip(0.8 * Q),
    'clip 0.9 pi/4': clip(0.9 * Q),
    'clip pi/4 (as run)': clip(Q),
    'clip pi/3': clip(np.pi / 3),
    'no cap': lambda t, g: t,
    'tanh soft cap, c = pi/4': tanh_soft_cap(Q),
    'per-state rescale, max = pi/4': per_state_rescale(Q),
    'random per angle 0.6-1.0 pi/4': lambda t, g: np.sign(t) * np.minimum(np.abs(t), g.uniform(0.6, 1.0, len(t)) * Q),
    'random per angle 0.6-1.2 pi/4': lambda t, g: np.sign(t) * np.minimum(np.abs(t), g.uniform(0.6, 1.2, len(t)) * Q),
    'random per angle pi/6-pi/3': lambda t, g: np.sign(t) * np.minimum(np.abs(t), g.uniform(np.pi / 6, np.pi / 3, len(t))),
}
quick = len(sys.argv) > 1 and sys.argv[1] == 'quick'
if len(sys.argv) > 1 and sys.argv[1] == 'owner_set':
    RULES = {k: RULES[k] for k in ('clip pi/6', 'clip pi/5 (0.8 pi/4)', 'clip pi/4 (as run)', 'clip pi/3', 'random per angle 0.6-1.2 pi/4')}
random_set = len(sys.argv) > 1 and sys.argv[1] == 'random_set'
if random_set:
    RULES = {k: RULES[k] for k in ('random per angle 0.6-1.0 pi/4', 'random per angle 0.6-1.2 pi/4', 'random per angle pi/6-pi/3')}
CASES = [('Fe2S2 10o', lambda: L.load_system('Fe2S2 10o'), (1, 0.01)),
         ('N2 10o 1.50', lambda: S.fu('N2 10o 1.50'), (1,)),
         ('N2 10o 2.50', lambda: S.fu('N2 10o 2.50'), (1,))]
if quick:
    CASES, RULES = CASES[:1], {k: RULES[k] for k in ('clip pi/4 (as run)', 'clip pi/6')}
SUFFIX = '_' + sys.argv[1] if len(sys.argv) > 1 else ''

rows, angle_rows = [], []
for name, load, scales in CASES:
    system = load()
    run = L.run_row(system, 'fully adaptive', 3, 10**7, 2)
    history = L.run_history(system, 'fully adaptive', 3, 10**7, 2)
    raw, builder, worst = S.raw_angles(system, run, history)
    raw_all = np.concatenate([np.array(g, float) for _, (_, _, th) in raw.items() for g in th if len(g)])
    rng0 = np.random.default_rng(0)
    for rule, fn in RULES.items():
        mapped = fn(raw_all, rng0) if not rule.startswith('per-state') else np.concatenate(
            [fn(np.array(g, float), rng0) for _, (_, _, th) in raw.items() for g in th if len(g)])
        changed = np.abs(mapped - raw_all) > 1e-12
        angle_rows.append(dict(system=name, rule=rule, angles=len(raw_all), changed_fraction=changed.mean(),
                               distinct_magnitudes=len(np.unique(np.round(np.abs(mapped), 12))),
                               largest_magnitude_share=pd.Series(np.round(np.abs(mapped), 12)).value_counts(normalize=True).iloc[0]))
        cap_seeds = ((1, 2, 3, 4, 5) if random_set else (1, 2, 3)) if rule.startswith('random') else (1,)
        draw_seeds = (101, 102) if rule.startswith('random') else (101, 102, 103, 104)
        for cap_seed in cap_seeds:
            for scale in scales:
                for draw_seed in draw_seeds:
                    t0 = time.perf_counter()
                    x = S.frozen(run, system, history, builder, raw, fn, cap_seed, draw_seed + cap_seed, scale)
                    rows.append(dict(system=name, rule=rule, cap_seed=cap_seed, draw_seed=draw_seed, shots=int(1e7 * scale),
                                     seconds=round(time.perf_counter() - t0, 1), **x))
        print(name, rule, 'done', flush=True)
    pd.DataFrame(rows).to_csv(HERE / f'cap_rule_screen{SUFFIX}.csv', index=False)
    pd.DataFrame(angle_rows).to_csv(HERE / f'cap_rule_angles{SUFFIX}.csv', index=False)

R = pd.DataFrame(rows)
print(pd.DataFrame(angle_rows).to_string(index=False, float_format=lambda v: f'{v:.3g}'))
print(R.groupby(['system', 'shots', 'rule'], sort=False).agg(
    n=('err', 'size'), err_mha_lo=('err', 'min'), err_mha_hi=('err', 'max'), sds=('dim', 'mean'),
    zero_configurations=('p_lt_1e20', 'mean'), below_1e4=('p_lt_1e4', 'mean'), seconds=('seconds', 'mean')).to_string(float_format=lambda v: f'{v:.4g}'))
print('new subspace solves', L.NEW_SUBSPACE_SOLVES[0])
