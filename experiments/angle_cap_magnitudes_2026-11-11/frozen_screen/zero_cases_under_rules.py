"""Fe2S2 (10e,10o), fully adaptive, R = 3, 1e7, replicate 2: the (round, candidate, configuration) cases with p < 1e-20 at the
pi/4 clip, and the probability each rule gives the same cases (rebuilt candidates of rounds 2-3, frozen raw angles)."""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
SCREEN = Path('/Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments/but_why_2026-10-29/interpretation_2026-10-30')
sys.path[:0] = [str(SCREEN), '/Users/rodrigo/Desktop/my_repos/seniority-sqd']
import random_cap_screen as S
import numpy as np
import pandas as pd
L = S.L
Q = np.pi / 4
clip = lambda c: (lambda t, g: np.sign(t) * np.minimum(np.abs(t), c))
rand = lambda lo, hi: (lambda t, g: np.sign(t) * np.minimum(np.abs(t), g.uniform(lo, hi, len(t))))
RULES = {'clip pi/4': (clip(Q), (1,)), 'clip pi/6': (clip(np.pi / 6), (1,)), 'clip pi/5': (clip(0.8 * Q), (1,)),
         'clip pi/3': (clip(np.pi / 3), (1,)), 'random 0.6-1.0 pi/4': (rand(0.6 * Q, Q), (1, 2, 3, 4, 5)),
         'random pi/6-pi/3': (rand(np.pi / 6, np.pi / 3), (1, 2, 3, 4, 5))}
s = L.load_system('Fe2S2 10o')
run = L.run_row(s, 'fully adaptive', 3, 10**7, 2)
history = L.run_history(s, 'fully adaptive', 3, 10**7, 2)
raw, builder, _ = S.raw_angles(s, run, history)


def case_p(fn, cap_seed):
    """{(round, uid, configuration index within the state): p} over every rebuilt candidate, with S.frozen's cap draw order."""
    g = np.random.default_rng(cap_seed)
    out = {}
    for r, (uids, idx, th) in raw.items():
        new = [[float(x) for x in fn(np.array(t, float), g)] if len(t) else [] for t in th]
        for u, st in zip(uids, builder._states(idx, new)):
            for k, p in enumerate(S.conf_p(st)):
                out[(r, u, k)] = p
    return out


ref = case_p(*[RULES['clip pi/4'][0], 1])
zero = [k for k, p in ref.items() if p < 1e-20]
print('zero cases at pi/4:', len(zero), 'of', len(ref))
rows = []
for name, (fn, seeds) in RULES.items():
    for cs in seeds:
        p = case_p(fn, cs)
        z = np.array([p[k] for k in zero])
        alls = np.array(list(p.values()))
        rows.append(dict(rule=name, cap_seed=cs, zero_cases_still_below_1e20=int((z < 1e-20).sum()),
                         zero_cases_1e20_to_1e6=int(((z >= 1e-20) & (z < 1e-6)).sum()),
                         zero_cases_1e6_to_1e4=int(((z >= 1e-6) & (z < 1e-4)).sum()), zero_cases_above_1e4=int((z >= 1e-4).sum()),
                         median_p_of_zero_cases=float(np.median(z)),
                         all_cases_below_1e6=int((alls < 1e-6).sum()), all_cases_below_1e4=int((alls < 1e-4).sum())))
T = pd.DataFrame(rows)
T.to_csv(HERE / 'zero_cases_under_rules.csv', index=False)
print(T.to_string(index=False, float_format=lambda v: f'{v:.2e}'))
