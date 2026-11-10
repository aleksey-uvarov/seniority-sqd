"""Try to falsify "QSENSE finds better determinants than HCI at matched dimension", with existing states only: no sampling, no HCI growth, projected-space solves only (cached).
At exactly a run's dimension d, build rival sets from cached HCI states and compare lowest roots on the same Hamiltonian and orbitals. Rivals:
  HCI as run: the largest grid state with at most d SDs.
  HCI pruned: the d largest |c| of the smallest grid state with at least d SDs (a larger calculation, then thrown away down to d).
  HCI closed: whole spatial configurations of that same state, largest weight first, up to d SDs, so closed under spin like S.
  FCI ranked, plain and closed: the same two rankings with the FCI vector; an oracle, not achievable, showing the room left.
Also S pruned by its own ground state to HCI's size, so pruning is allowed to both sides. Run from the repo root."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import followup_tables as f

from matched_dimension_deep import top_configurations, top_sds as deep_top_sds, units

b = f.b
grid = pd.read_csv(b.TABLES / 'hci_states.csv')
capped = {n: f.followup_system(n, 'n2_10o_capped_with_export.toml') for n in f.N2_NAMES}
no_cap = {n: f.followup_system(n, 'n2_10o_no_seniority_cap.toml') for n in f.N2_NAMES}


def solved(s, addresses):
    state, _ = b.subspace_ground_state(s, addresses)
    return dict(sds=len(addresses), error_mha=1e3 * (state.energy - s.fci.energy), spin_square=s.spin_square(state), fci_weight_outside=1 - s.fci_weights[addresses].sum(), **units(s, addresses))


def top_sds(s, addresses, coefficients, d):
    return deep_top_sds(addresses, coefficients, d)


def grid_state(s, name, row):
    return b.hci_final_state(f.systems[name], float(row.eps), row.seed)


rows = []
for name, system, label, rounds in [('Fe2S2 10o', f.systems['Fe2S2 10o'], 'as run', 3), ('Fe2S2 10o', f.systems['Fe2S2 10o'], 'as run', 5),
                                    ('N2 10o 1.50', capped['N2 10o 1.50'], 'capped', 3), ('N2 10o 2.50', capped['N2 10o 2.50'], 'capped', 3),
                                    ('N2 10o 1.50', no_cap['N2 10o 1.50'], 'no cap', 3), ('N2 10o 2.50', no_cap['N2 10o 2.50'], 'no cap', 3)]:
    s = f.systems[name]
    S = b.qsense_final_state(system, f.ARM, rounds, f.SHOTS, 2)
    d = len(S.addresses)
    states = grid[grid.system == name].sort_values('dim')
    def add(rival, addresses, source=''):
        rows.append(dict(system=name, run=f'{label}, R = {rounds}', d=d, rival=rival, source=source, **solved(s, addresses)))
    add('QSENSE S', S.addresses)
    below, above = states[states.dim <= d], states[states.dim >= d]
    if len(below):
        add('HCI as run', grid_state(s, name, below.iloc[-1]).addresses, f'{int(below.iloc[-1].dim)} SDs, <S2> {below.iloc[-1].spin_square:.3g}')
    if len(above):
        parent = grid_state(s, name, above.iloc[0])
        source = f'{int(above.iloc[0].dim)} SDs'
        add('HCI pruned', top_sds(s, parent.addresses, parent.coefficients, d), source)
        add('HCI closed', top_configurations(s, parent.addresses, parent.coefficients, d), source)
    add('FCI ranked', top_sds(s, np.arange(len(s.fci_coefficients)), s.fci_coefficients, d), 'oracle')
    add('FCI ranked, closed', top_configurations(s, np.arange(len(s.fci_coefficients)), s.fci_coefficients, d), 'oracle')
    # pruning allowed to S too: down to the HCI grid sizes below d
    for _, x in below.tail(3).iloc[::-1].iterrows():
        target = int(x.dim)
        rows.append(dict(system=name, run=f'{label}, R = {rounds}', d=target, rival='S pruned to the HCI size', source=f'{d} SDs', **solved(s, top_sds(s, S.addresses, S.coefficients, target))))
        rows.append(dict(system=name, run=f'{label}, R = {rounds}', d=target, rival='S closed, pruned to the HCI size', source=f'{d} SDs', **solved(s, top_configurations(s, S.addresses, S.coefficients, target))))
        rows.append(dict(system=name, run=f'{label}, R = {rounds}', d=target, rival='HCI as run, at that size', source=f'<S2> {x.spin_square:.3g}', sds=target, error_mha=1e3 * x.energy_error, spin_square=x.spin_square, fci_weight_outside=1 - x.captured_weight))
# Fe2S2 only. Pruning allowed to HCI below its threshold jump too; and QSENSE's best case: S plus every out-of-reach SD, whole configurations, as if the zeros were fixed at no cost in SDs elsewhere.
name, s = 'Fe2S2 10o', f.systems['Fe2S2 10o']
parent_row = grid[(grid.system == name) & (grid.dim == 15023)].iloc[0]
parent = grid_state(s, name, parent_row)
for target in (8206, 7525, 6922):
    rows.append(dict(system=name, run='as run, R = 3', d=target, rival='HCI pruned to that size', source='15023 SDs', **solved(s, top_sds(s, parent.addresses, parent.coefficients, target))))
    rows.append(dict(system=name, run='as run, R = 3', d=target, rival='HCI closed to that size', source='15023 SDs', **solved(s, top_configurations(s, parent.addresses, parent.coefficients, target))))
S = b.qsense_final_state(s, f.ARM, 3, f.SHOTS, 2)
prepared, _ = b.run_round_preparations(s, f.ARM, 3, f.SHOTS, 2)
history = b.run_history(s, f.ARM, 3, f.SHOTS, 2)
funded = history[history.funded]
versions = {id(prepared[int(r)][uid]): prepared[int(r)][uid] for r, uid in zip(funded['round'], funded.uid)}
repaired = np.union1d(S.addresses, b.out_of_reach_determinants(s, versions.values()))
rows.append(dict(system=name, run='as run, R = 3', d=len(repaired), rival='QSENSE S + every out-of-reach SD', source='13134 SDs', **solved(s, repaired)))
rows.append(dict(system=name, run='as run, R = 3', d=len(repaired), rival='HCI pruned to that size', source='15023 SDs', **solved(s, top_sds(s, parent.addresses, parent.coefficients, len(repaired)))))
rows.append(dict(system=name, run='as run, R = 3', d=len(repaired), rival='HCI closed to that size', source='15023 SDs', **solved(s, top_configurations(s, parent.addresses, parent.coefficients, len(repaired)))))
table = pd.DataFrame(rows)
table.to_csv(f.TABLES / 'matched_dimension_test.csv', index=False)
pd.set_option('display.width', 240, 'display.max_columns', 30, 'display.max_rows', 200, 'display.max_colwidth', 40, 'display.float_format', lambda x: f'{x:.4g}')
print(table.to_string(index=False))
