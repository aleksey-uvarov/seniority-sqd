"""Window 2-13 sector-growth table (docs/unsolved/2026-10-06_n2_14o_window_floor_and_sector_growth.md, Part 5): descriptive, one replicate, no tests.

Per geometry and budget, for the arms of studies/n2_14o_window2-13_growth.toml (as run, owner 2026-10-07: R = 3, arms a no growth and c growth,
both with the even split; the R = 9 arms b no growth 0.3333 and d growth 0.3333 are pending and come out empty): the error after the final rotation and before it (mHa), the diagonalized
dimension, growth against no growth at the same round-1 share (c/a, d/b), round-1 share at the same growth setting (b/a, d/c), and how far
each run sits above the exact window-2-13 floor (unrotated error minus the unrotated floor; at 1.50 A also the rotated error minus the rotated
floor, which was computed in the pilot's 1e6 rotated frame, so it is indicative only). Reads results/n2_14o/window2-13_growth/raw; writes
window2-13_growth_table.csv next to this script. Run from the repository root.
"""
import glob
import re
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
SHOTS = [100000, 1000000, 10000000]
FLOOR_UNROTATED = {'1.10': 35.5, '1.50': 46.6, '2.50': 38.9}      # Part 1, mHa above FCI
FLOOR_ROTATED_150 = 34.2
ARMS = {'nogrowth_even': 'a', 'nogrowth_share0.3333': 'b', 'growth_sectors0_even': 'c', 'growth_sectors0-2-4_even': 'c',
        'growth_sectors0_share0.3333': 'd', 'growth_sectors0-2-4_share0.3333': 'd'}

frames = []
for path in glob.glob('results/n2_14o/window2-13_growth/raw/*.csv'):
    suffix = re.search(r'pprot-analytical_max20_(.+)\.csv$', path)
    if not suffix or suffix.group(1) not in ARMS:
        continue
    d = pd.read_csv(path)
    d = d[(d.method == 'en') & (d.amp_access == False) & (d.pp_rot == 'analytical_max20') & d.shots.isin(SHOTS)].copy()  # noqa: E712
    d['arm'] = ARMS[suffix.group(1)]
    frames.append(d)
d = pd.concat(frames, ignore_index=True)
d['system'] = d.system.map(lambda s: f'{float(s):.2f}')
d = d.drop_duplicates(['system', 'shots', 'arm'])

rows = []
for system in sorted(d.system.unique()):
    for shots in SHOTS:
        row = dict(system=system, shots=shots)
        for arm in 'abcd':
            m = d[(d.system == system) & (d.shots == shots) & (d.arm == arm)]
            one = m.iloc[0] if len(m) else None
            row[f'{arm}_after_mha'] = 1e3 * one.err_after if one is not None else np.nan
            row[f'{arm}_before_mha'] = 1e3 * one.err_before if one is not None else np.nan
            row[f'{arm}_dim'] = one.dim if one is not None else np.nan
            row[f'{arm}_above_floor_unrot_mha'] = row[f'{arm}_before_mha'] - FLOOR_UNROTATED[system]
            if system == '1.50':
                row[f'{arm}_above_floor_rot_mha'] = row[f'{arm}_after_mha'] - FLOOR_ROTATED_150
        row['c/a'] = row['c_after_mha'] / row['a_after_mha']
        row['d/b'] = row['d_after_mha'] / row['b_after_mha']
        row['b/a'] = row['b_after_mha'] / row['a_after_mha']
        row['d/c'] = row['d_after_mha'] / row['c_after_mha']
        row['dim c/a'] = row['c_dim'] / row['a_dim']
        row['dim d/b'] = row['d_dim'] / row['b_dim']
        rows.append(row)
t = pd.DataFrame(rows)
t.to_csv(OUT / 'window2-13_growth_table.csv', index=False)
pd.set_option('display.width', 250)
print('=== error after rotation, mHa, and ratios')
print(t[['system', 'shots', 'a_after_mha', 'b_after_mha', 'c_after_mha', 'd_after_mha', 'c/a', 'd/b', 'b/a', 'd/c']].round(3).to_string(index=False))
print('\n=== error before rotation (unrotated), mHa, and distance above the unrotated window floor')
print(t[['system', 'shots', *[f'{a}_before_mha' for a in 'abcd'], *[f'{a}_above_floor_unrot_mha' for a in 'abcd']]].round(2).to_string(index=False))
print('\n=== diagonalized dimension')
print(t[['system', 'shots', *[f'{a}_dim' for a in 'abcd'], 'dim c/a', 'dim d/b']].round(3).to_string(index=False))
if 'a_above_floor_rot_mha' in t:
    print('\n=== 1.50 A: rotated error minus the rotated floor (34.2 mHa, pilot frame; indicative)')
    print(t[t.system == '1.50'][['shots', *[f'{a}_above_floor_rot_mha' for a in 'abcd']]].round(2).to_string(index=False))
for label, num, den in (('c/a', 'c', 'a'), ('d/b', 'd', 'b'), ('b/a', 'b', 'a'), ('d/c', 'd', 'c')):
    g = t.groupby('shots')[label].apply(lambda s: float(np.exp(np.log(s.dropna()).mean())) if s.notna().any() else np.nan)
    print(f'geometric mean over geometries, {label}:', g.round(3).to_dict())
