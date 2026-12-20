"""The first pass on QSENSE (2026-10-29..31): frozen tables, read back and trimmed to the columns each verdict rests on.

Nothing here recomputes: the runs behind these tables cannot be regenerated (first_pass_tables_2026-10-30/README.md says why).
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

FROZEN_TABLES = Path(__file__).resolve().parent / 'first_pass_tables_2026-10-30'
MILLIHARTREE_PER_HARTREE = 1e3
ONE_RUN_BUDGET_SHOTS = 10**7


def frozen_table(name: str) -> pd.DataFrame:
    """One frozen table by file stem, e.g. 'coverage'."""
    return pd.read_csv(FROZEN_TABLES / f'{name}.csv')


def size_ratio_against_the_hci_grid(shots: int = ONE_RUN_BUDGET_SHOTS) -> pd.DataFrame:
    """Per system, arm and rounds: QSENSE's error (mHa), dimension, and dimension over HCI's at equal or lower energy."""
    table = frozen_table('hci_comparison_by_budget')
    table = table[table.shots == shots].assign(qsense_error_mha=lambda t: t.qsense_energy_error * MILLIHARTREE_PER_HARTREE)
    return (table.groupby(['system', 'arm', 'rounds'], dropna=False)
            .agg(replicates=('replicate', 'size'), qsense_error_mha=('qsense_error_mha', 'median'), qsense_dim=('qsense_dim', 'median'),
                 hci_dim_at_energy=('hci_dim_at_energy', 'median'), dim_over_hci_at_energy=('dim_over_hci_at_energy', 'median'))
            .reset_index())


def size_ratio_on_one_hci_scan() -> pd.DataFrame:
    """N2: |S| over HCI's dimension at S's own error on one fine HCI scan, capped (seniority <= 6) and uncapped."""
    return frozen_table('review_size_gap_on_one_scan')


def seniority_cap_sets_the_floor() -> pd.DataFrame:
    """N2: error and FCI weight left outside each space, with and without seniority 8 and 10."""
    return frozen_table('seniority_floors')


def both_sides_pruned_to_a_target() -> pd.DataFrame:
    """N2: S and HCI each pruned by their own |c| ranking to the shortest prefix below a target error."""
    columns = ['system', 'target', 's_full_sds', 'hci_full_sds', 's_pruned_sds', 'hci_pruned_sds', 's_pruned_error_mha',
               'hci_pruned_error_mha', 's_over_hci']
    return frozen_table('review_both_sides_pruned')[columns]


def missing_determinants_by_cause() -> pd.DataFrame:
    """Determinants between S and all admitted sectors A, by cause, and the error (mHa) as each group is added back."""
    table = frozen_table('missing_determinant_split')
    errors = ['error_S', 'error_S_plus_out_of_reach', 'error_plus_never_funded', 'error_A']
    table[[f'{column}_mha' for column in errors]] = table[errors] * MILLIHARTREE_PER_HARTREE
    return table[['system', 'run', 'replicate', 'dim_S', 'dim_A', 'out_of_reach', 'never_funded', 'rest', 'weight_out_of_reach']
                 + [f'{column}_mha' for column in errors]]


def quarter_pi_cancellation() -> tuple[pd.DataFrame, pd.DataFrame]:
    """[2Fe-2S]: the gap in preparation probability below which SDs are out of reach, and zeros left when capped angles are scaled."""
    return frozen_table('review_fe2s2_reach_gap'), frozen_table('review_pi4_scaling_classes')


def fe2s2_verdict_by_hci_rival() -> pd.DataFrame:
    """[2Fe-2S]: in how many of 24 cells S beats each HCI variant at equal or lower dimension."""
    return frozen_table('review_fe2s2_wins_by_rival')
