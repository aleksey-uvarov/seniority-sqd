"""Window 0-13 sector-growth table (docs/unsolved/2026-10-06_n2_14o_window_floor_and_sector_growth.md, Part 6): descriptive, one replicate, no tests.

Per geometry and budget, for the two arms of studies/n2_14o_window0-13_growth.toml (R = 3, a no growth and c growth, both with the even split, CSF-span
screen at 1e-12) and non-adaptive uniform sampling over every state (u, added 2026-10-08 to the no-growth experiment): the error after the final rotation
and before it (mHa), the diagonalized dimension, growth against no growth (c/a), exact PT against uniform (a/u), and how far each
run sits above the screened floor (unrotated error minus the lowest eigenvalue of H on every determinant of a kept open-shell pattern; table
hamiltonians/N2_at_different_stretch_distances/14o/csf_span_screen.csv). Also the funded states per round of the exact-PT runs (round summaries)
and the wall time per call (sweep manifests). Reads results/n2_14o/window0-13_growth/raw and experiments/N2_14o_sweep_window0-13_growth; writes
window0-13_growth_table.csv, window0-13_growth_funded_states.csv and window0-13_growth_call_times.csv next to this script. Run from the repository
root. Adapted from the Part 5 script (window2-13_growth_table.py).
"""
import glob
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
SHOTS = [100000, 1000000, 10000000]
FLOOR_SCREENED = {'1.10': 0.04454, '1.50': 0.04713, '2.50': 0.22854}     # mHa above FCI, unrotated, epsilon_1 = 1e-12
ARMS = {'nogrowth_even': 'a', 'growth_sectors0_even': 'c', 'growth_sectors0-2-4_even': 'c'}

frames = []
for path in glob.glob('results/n2_14o/window0-13_growth/raw/*.csv'):
    suffix = re.search(r'pprot-analytical_max20_(.+)\.csv$', path)
    if not suffix or suffix.group(1) not in ARMS:
        continue
    d = pd.read_csv(path)
    d = d[(((d.method == 'en') & (d.amp_access == False)) | (d.method == 'uniform')) & (d.pp_rot == 'analytical_max20') & d.shots.isin(SHOTS)].copy()  # noqa: E712
    d['arm'] = d.method.map(lambda m: 'u' if m == 'uniform' else ARMS[suffix.group(1)])
    frames.append(d)
d = pd.concat(frames, ignore_index=True)
d['system'] = d.system.map(lambda s: f'{float(s):.2f}')
d = d.drop_duplicates(['system', 'shots', 'arm'])

rows = []
for system in sorted(d.system.unique()):
    for shots in SHOTS:
        row = dict(system=system, shots=shots)
        for arm in 'acu':
            m = d[(d.system == system) & (d.shots == shots) & (d.arm == arm)]
            one = m.iloc[0] if len(m) else None
            row[f'{arm}_after_mha'] = 1e3 * one.err_after if one is not None else np.nan
            row[f'{arm}_before_mha'] = 1e3 * one.err_before if one is not None else np.nan
            row[f'{arm}_dim'] = one.dim if one is not None else np.nan
            row[f'{arm}_above_floor_mha'] = row[f'{arm}_before_mha'] - FLOOR_SCREENED[system]
        row['c/a'] = row['c_after_mha'] / row['a_after_mha']
        row['c/a before'] = row['c_before_mha'] / row['a_before_mha']
        row['a/u'] = row['a_after_mha'] / row['u_after_mha']
        row['a/u before'] = row['a_before_mha'] / row['u_before_mha']
        row['dim c/a'] = row['c_dim'] / row['a_dim']
        row['dim a/u'] = row['a_dim'] / row['u_dim']
        rows.append(row)
t = pd.DataFrame(rows)
t.to_csv(OUT / 'window0-13_growth_table.csv', index=False)
pd.set_option('display.width', 250)
print('=== error after rotation and before it, mHa, and growth / no growth')
print(t[['system', 'shots', 'a_after_mha', 'c_after_mha', 'u_after_mha', 'c/a', 'a/u', 'a_before_mha', 'c_before_mha', 'u_before_mha', 'c/a before', 'a/u before']].round(3).to_string(index=False))
print('\n=== distance above the screened floor (unrotated error minus the floor), mHa')
print(t[['system', 'shots', 'a_above_floor_mha', 'c_above_floor_mha', 'u_above_floor_mha']].round(3).to_string(index=False))
print('\n=== diagonalized dimension')
print(t[['system', 'shots', 'a_dim', 'c_dim', 'u_dim', 'dim c/a', 'dim a/u']].round(3).to_string(index=False))
for label in ('c/a', 'c/a before', 'a/u', 'a/u before'):
    g = t.groupby('shots')[label].apply(lambda s: float(np.exp(np.log(s.dropna()).mean())) if s.notna().any() else np.nan)
    print(f'geometric mean over geometries, {label}:', g.round(3).to_dict())

# Funded states per round (exact PT arms; n_active of main.py's round summaries) and the shots per state of round 1.
SWEEP = Path('experiments/N2_14o_sweep_window0-13_growth')
STATES = {'1.10': 1432, '1.50': 1544, '2.50': 1620}
funded = []
for path in sorted(SWEEP.glob('*/*/replicate_1/en/Results_*/round_summary_*.csv')):
    suffix = re.search(r'pprot-analytical_max20_(.+?)/', str(path)).group(1)
    system, shots = path.parts[-5], int(re.search(r'_shots(\d+)_', path.name).group(1))
    s = pd.read_csv(path)
    funded.append(dict(system=system, shots=shots, arm=ARMS[suffix], states=STATES[system],
                       **{f'funded_round{int(r.round)}': int(r.n_active) for r in s.itertuples()},
                       round1_shots_per_funded_state=(-(-shots // 3)) / int(s.n_active.iloc[0])))
f = pd.DataFrame(funded).sort_values(['system', 'shots', 'arm'])
f.to_csv(OUT / 'window0-13_growth_funded_states.csv', index=False)
print('\n=== funded states per round (exact PT; round 1 = ceil(N/3) shots spread evenly over the active states)')
print(f.round(1).to_string(index=False))

# Wall time per call, from the sweep manifests (the last successful record of each call).
calls = []
for manifest in sorted(SWEEP.glob('*/sweep_manifest.jsonl')):
    suffix = re.search(r'pprot-analytical_max20_(.+)$', manifest.parent.name).group(1)
    for line in manifest.read_text().splitlines():
        r = json.loads(line)
        if r.get('exit_code') == 0 and r.get('end'):
            minutes = (pd.Timestamp(r['end']) - pd.Timestamp(r['start'])).total_seconds() / 60
            calls.append(dict(experiment=suffix, stage=r['stage'], system=r['group'], method=r['method'], minutes=round(minutes, 1)))
c = pd.DataFrame(calls).drop_duplicates(['experiment', 'stage', 'system', 'method'], keep='last')
c.to_csv(OUT / 'window0-13_growth_call_times.csv', index=False)
print('\n=== wall time per call (minutes; sampling and post-processing calls run their three budgets in parallel)')
print(c.to_string(index=False))
