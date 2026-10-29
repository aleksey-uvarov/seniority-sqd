"""Heatmaps of 1 - |<psi_i|psi_j>|^2 between the final states of overlaps.csv (analyze_sample_repetition_and_zero_coefficients.py): one
figure per system and geometry, one panel per shot budget, every panel on one log colour scale (light: nearly the same state; dark:
nearly orthogonal); the diagonal is left blank, white lines separate the methods. Written to figures/ next to this script (png, pdf)."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, LogNorm

OUT = Path(__file__).resolve().parent
SYSTEMS = {'n2_14o10e': 'N$_2$ (10e,14o), window 0-13', 'n2_10o10e': 'N$_2$ (10e,10o)', 'fe2s2_10o10e': '[2Fe-2S] (10e,10o)'}
# the sequential blue ramp, steps 100-700 (light = small)
RAMP = ['#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#256abf', '#184f95', '#0d366b']
FLOOR = 1e-10                    # 1 - |overlap|^2 below it is drawn at it (double precision of an overlap near 1)


def block(name: str) -> str:
    """The method a state label belongs to (its block in the heatmap)."""
    return name if name == 'FCI' else name.split(' eps')[0] if name.startswith('HCI') else name.rsplit(', rep', 1)[0]


def main() -> None:
    data = pd.read_csv(OUT / 'overlaps.csv', dtype={'system': str})
    data['value'] = data.one_minus_overlap_squared.clip(lower=FLOOR)
    off = data[data.index_i != data.index_j]
    norm = LogNorm(vmin=max(off.value.min(), FLOOR), vmax=1.0)
    cmap = LinearSegmentedColormap.from_list('blue_ramp', RAMP)
    cmap.set_bad('#f0efec')
    (OUT / 'figures').mkdir(exist_ok=True)
    for (key, system), group in data.groupby(['system_key', 'system'], sort=False):
        budgets = sorted(group.shots.unique())
        columns = 2 if len(budgets) > 1 else 1
        rows = int(np.ceil(len(budgets) / columns))
        size = group.groupby('shots').index_i.max().max() + 1
        figure, axes = plt.subplots(rows, columns, figsize=(1.0 + 0.42 * size * columns + 2.6 * columns, 0.42 * size * rows + 3.0 * rows),
                                    squeeze=False, constrained_layout=True)
        for axis, shots in zip(axes.flat, budgets):
            here = group[group.shots == shots]
            n = here.index_i.max() + 1
            labels = here.drop_duplicates('index_i').sort_values('index_i').state_i.tolist()
            matrix = np.full((n, n), np.nan)
            matrix[here.index_i, here.index_j] = here.value
            np.fill_diagonal(matrix, np.nan)
            image = axis.imshow(np.ma.masked_invalid(matrix), cmap=cmap, norm=norm, interpolation='nearest')
            blocks = [block(name) for name in labels]
            for edge in [i for i in range(1, n) if blocks[i] != blocks[i - 1]]:
                axis.axhline(edge - 0.5, color='white', linewidth=2)
                axis.axvline(edge - 0.5, color='white', linewidth=2)
            axis.set_xticks(range(n), labels, rotation=90, fontsize=8)
            axis.set_yticks(range(n), labels, fontsize=8)
            axis.tick_params(length=0)
            for spine in axis.spines.values():
                spine.set_visible(False)
            axis.set_title(f'{shots:.0e} shots', fontsize=12)
        for axis in axes.flat[len(budgets):]:
            axis.set_visible(False)
        bar = figure.colorbar(image, ax=axes, shrink=0.6, pad=0.02)
        bar.set_label(r'$1 - |\langle\psi_i|\psi_j\rangle|^2$', fontsize=12)
        geometry = '' if system == 'fe2s2' else f', {system} Å'
        figure.suptitle(f'{SYSTEMS[key]}{geometry}: final subspace ground states before orbital rotation', fontsize=13)
        stem = f'{key}_{system}_final_state_overlaps'            # not Path.with_suffix: "1.10" holds a dot
        figure.savefig(OUT / 'figures' / f'{stem}.png', dpi=150)
        figure.savefig(OUT / 'figures' / f'{stem}.pdf')
        plt.close(figure)
        print(f'wrote figures/{stem}.png')


if __name__ == '__main__':
    main()
