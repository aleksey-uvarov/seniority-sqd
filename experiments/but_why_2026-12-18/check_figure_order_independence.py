"""Draws every notebook figure in notebook order in one process, and each alone in a fresh process; compares pixels.

Each is drawn as the notebook's show() draws it: inside systems.matplotlib_settings_of_a_fresh_process().

Usage (from notebooks/): ../.venv/bin/python ../experiments/but_why_2026-12-18/check_figure_order_independence.py OUTPUT_DIR
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

FIGURES = [         # (label, expression), in the notebook's order
    ('missed_weight', 'determinant_sets.figure_missed_weight_against_dimension()'),
    ('exclusive_by_seniority', 'exclusive_determinants.figure_exclusive_determinants_by_seniority()'),
    ('spin_completion_all', 'spin_completion.figure_hci_with_and_without_spin_completion_vs_squad()'),
    ('spin_completion_fe2s2', 'spin_completion.figure_fe2s2_post_hoc_vs_in_loop_vs_squad()'),
    ('exact_state_sector_graph', 'sector_graphs.figure_exact_state_coupling_sector_graph()'),
    *[(f'one_graph_{name}', f"sector_graphs.figure_hamiltonian_edge_sector_graph_one_graph(SYSTEMS['{name}'])")
      for name in ('n2_1.10', 'n2_1.50', 'n2_2.50', 'fe2s2')],
    ('ranking_summary', 'selection_scores.figure_ranking_summary()'),
    ('selection_curves_fe2s2', "selection_scores.figure_selection_curves(SYSTEMS['fe2s2'])"),
    ('selection_trajectories', 'selection_scores.figure_trajectories()'),
    ('direct_trajectories', 'direct_selection.figure_trajectories()'),
    *[(f'cipsi_{name}', f"cipsi.figure_error_against_dimension('{name}')")
      for name in ('seniority10_seed', 'af_seed', 'spin_targeted_single_determinants', 'soft_penalty_against_spin_completed',
                   'af_and_seniority10_seeds')],
    ('spin_ladder', 'exchange.figure_energy_against_spin(exchange.spin_ladder())'),
]
SETUP = ('import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; '
         'from but_why import (cipsi, determinant_sets, direct_selection, exchange, exclusive_determinants, '
         'sector_graphs, selection_scores, spin_completion, systems); SYSTEMS = systems.SYSTEMS')


def draw(labels_and_expressions: list[tuple[str, str]], folder: Path) -> str:
    """Python source drawing each expression and saving it as <label>.png at 72 dpi."""
    lines = [SETUP]
    for label, expression in labels_and_expressions:
        lines.append(f'with systems.matplotlib_settings_of_a_fresh_process():\n'
                     f'    figure = {expression}; figure.savefig({str(folder / (label + ".png"))!r}, dpi=72)\n'
                     f'plt.close(figure)')
    return '\n'.join(lines)


def main() -> None:
    import matplotlib.image
    import numpy as np
    output = Path(sys.argv[1])
    in_order, alone = output / 'in_order', output / 'alone'
    in_order.mkdir(parents=True, exist_ok=True)
    alone.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, '-c', draw(FIGURES, in_order)], check=True)
    for label, expression in FIGURES:
        subprocess.run([sys.executable, '-c', draw([(label, expression)], alone)], check=True)
    for label, _ in FIGURES:
        first, second = (matplotlib.image.imread(folder / f'{label}.png') for folder in (in_order, alone))
        same_shape = first.shape == second.shape
        differing = int(np.count_nonzero(np.any(first != second, axis=-1))) if same_shape else -1
        print(f'{label:40s} shape {"equal" if same_shape else f"{first.shape} vs {second.shape}"}  differing pixels {differing}')


if __name__ == '__main__':
    main()
