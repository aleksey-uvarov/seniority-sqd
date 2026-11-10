"""Deeper attempt to falsify "QSENSE finds better determinants than HCI at matched dimension". Run from the repo root; results in tables/matched_dimension_*.csv.
Layer 1, every existing headline cell (1e4-1e7 shots, R = 3 and 5, all replicates, capped and uncapped N2, Fe2S2), against rivals at the cell's own dimension d, for each HCI seed:
  plain: converged HCI run with at most d SDs; growth iterate with at most d SDs (Fe2S2 only, energies from the 2026-10-22 dense scan).
  pruned: d largest |c| of an HCI state; closed: its whole configurations up to d SDs. Parents: the smallest state with at least d SDs, and the largest with at most 2d.
  S is also given its energy after the final rotation, an orbital optimization the rivals do not get, as a benefit of the doubt.
Layer 2, the determinants themselves, at fixed d, in a shared reference with no FCI: the ground state on S + rival. Who holds the larger coefficients, and what swapping n determinants does in each direction.
New computation: 10 small HCI states (Fe2S2 HF seed, and two AF states below the cached range), checked against the dense scan; otherwise projected-space solves, cached. No sampling."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parent))
import followup_tables as f

b = f.b
SINGLET_CSFS = {0: 1, 2: 1, 4: 2, 6: 5, 8: 14, 10: 42}      # C(n, n/2) - C(n, n/2 - 1) for n open shells
FE2S2 = 'Fe2S2 10o'
DENSE = b.REPO_ROOT / 'experiments/fe2s2_hci_threshold_gap_2026-10-22'
NEW_HCI = {'af': [2e-4, 1.5e-4], 'hf': [5e-4, 3e-4, 2e-4, 1.5e-4, 1.2e-4, 1e-4, 8e-5, 5e-5]}
SWAPS = (100, 300, 1000, 3000)


def units(s, addresses):
    _, cid, counts = np.unique(s.fci.configurations, return_inverse=True, return_counts=True)
    present = np.bincount(cid[addresses], minlength=len(counts))
    touched = np.flatnonzero(present)
    complete = present[touched] == counts[touched]
    open_shells = {int(c): int(bin(int(p)).count('1')) for c, p in zip(cid, s.open_shell_patterns)}
    csfs = sum(SINGLET_CSFS[open_shells[int(c)]] for c in touched[complete])
    return dict(configurations=len(touched), complete_configurations=int(complete.sum()), singlet_csfs_if_complete=csfs if complete.all() else np.nan)


def top_sds(addresses, coefficients, d):
    return np.sort(addresses[np.argsort(-np.abs(coefficients), kind='stable')[:d]])


def top_configurations(s, addresses, coefficients, d):
    """Whole configurations in descending weight in the given state; one that would pass d SDs is skipped, so the set stays at or below d."""
    _, cid, counts = np.unique(s.fci.configurations, return_inverse=True, return_counts=True)
    weight = np.bincount(cid[addresses], weights=np.abs(coefficients) ** 2, minlength=len(counts))
    chosen, total = [], 0
    for c in np.argsort(-weight, kind='stable'):
        if weight[c] <= 0:
            break
        if total + counts[c] <= d:
            chosen.append(c)
            total += counts[c]
    return np.flatnonzero(np.isin(cid, chosen))


def error(s, addresses):
    return 1e3 * (b.subspace_energy(s, addresses) - s.fci.energy)


def hci_parents():
    """{system: {seed: table of grid states}}, the new states grown here and checked against the dense scan."""
    trajectories = pd.concat([pd.read_csv(DENSE / 'fe2s2_hci_trajectories.csv'), pd.read_csv(DENSE / 'fe2s2_hci_log_spaced_trajectories.csv')])
    last = trajectories.sort_values('iteration').groupby(['seed', 'eps']).tail(1)
    s = f.systems[FE2S2]
    grid = pd.read_csv(b.TABLES / 'hci_states.csv')[['system', 'seed', 'eps', 'dim', 'energy_error']]
    rows = []
    b.ALLOW_EXPENSIVE_COMPUTATION = True
    for seed, thresholds in NEW_HCI.items():
        for eps in thresholds:
            state = b.hci_final_state(s, eps, seed)
            reference = last[(last.seed == seed) & np.isclose(last.eps, eps, rtol=1e-9)]
            if len(reference) != 1:
                raise ValueError(f'{seed} {eps}: {len(reference)} dense-scan runs')
            err = 1e3 * (state.energy - s.fci.energy)
            if int(reference.dim.iloc[0]) != len(state.addresses) or abs(float(reference.err_mHa.iloc[0]) - err) > 1e-5:
                raise ValueError(f'{seed} {eps}: {len(state.addresses)} SDs, {err} mHa; dense scan {reference.dim.iloc[0]}, {reference.err_mHa.iloc[0]}')
            rows.append(dict(system=FE2S2, seed=seed, eps=eps, dim=len(state.addresses), energy_error=state.energy - s.fci.energy))
    b.ALLOW_EXPENSIVE_COMPUTATION = False
    return pd.concat([grid, pd.DataFrame(rows)], ignore_index=True).sort_values(['system', 'seed', 'dim']), trajectories, last


def headline_cells():
    capped = {n: f.followup_system(n, 'n2_10o_capped_with_export.toml') for n in f.N2_NAMES}
    no_cap = {n: f.followup_system(n, 'n2_10o_no_seniority_cap.toml') for n in f.N2_NAMES}
    rows = []
    def take(name, system, label, keep=lambda t: t):
        runs = system.runs
        chosen = runs[runs.condition.str.endswith(b.HEADLINE) & (runs.method == 'en') & (runs.system == system.key) & (runs.pp_rot == 'analytical_max20')].drop_duplicates(['jsonl', 'line'])
        for _, row in keep(chosen).iterrows():
            rows.append(dict(system=name, cap=label, shots=int(row.shots), rounds=int(row.rounds), replicate=int(row.replicate), d=int(row.dim), s_error_mha=1e3 * (row.E_before - f.systems[name].fci.energy),
                             s_error_after_rotation_mha=1e3 * (row.E_after - f.systems[name].fci.energy), s_spin_square=row.S2_before))
    take(FE2S2, f.systems[FE2S2], 'no cap')
    for name in f.N2_NAMES:
        take(name, f.systems[name], 'seniority <= 6')
        take(name, capped[name], 'seniority <= 6', lambda t: t[(t.rounds == 5) & t.replicate.isin([2, 3])])
        take(name, no_cap[name], 'no cap')
    return pd.DataFrame(rows), capped, no_cap


def parent_state(name, row):
    return b.hci_final_state(f.systems[name], float(row.eps), row.seed)


def cell_rows(cells, parents, trajectories, last):
    rows = []
    done = 0
    for _, cell in cells.iterrows():
        name, d, s = cell.system, int(cell.d), f.systems[cell.system]
        out = cell.to_dict()
        for seed in sorted(parents[parents.system == name].seed.unique()):
            states = parents[(parents.system == name) & (parents.seed == seed)].sort_values('dim')
            if name == FE2S2:
                converged = last[(last.seed == seed) & (last.dim <= d)]
                iterates = trajectories[(trajectories.seed == seed) & (trajectories.dim <= d)]
                out[f'{seed}_converged_error_mha'] = converged.err_mHa.min() if len(converged) else np.nan
                out[f'{seed}_iterate_error_mha'] = iterates.err_mHa.min() if len(iterates) else np.nan
            else:
                converged = states[states.dim <= d]
                out[f'{seed}_converged_error_mha'] = 1e3 * converged.energy_error.min() if len(converged) else np.nan
            above, within = states[states.dim >= d], states[(states.dim >= d) & (states.dim <= 2 * d)]
            sources = {'nearest': above.iloc[0] if len(above) else None, 'within_2d': within.iloc[-1] if len(within) else None}
            for label, parent in sources.items():
                if parent is None:
                    continue
                state = parent_state(name, parent)
                out[f'{seed}_pruned_{label}_error_mha'] = error(s, top_sds(state.addresses, state.coefficients, d))
                out[f'{seed}_closed_{label}_error_mha'] = error(s, top_configurations(s, state.addresses, state.coefficients, d))
                out[f'{seed}_{label}_parent_sds'] = int(parent.dim)
        rows.append(out)
        done += 1
        print(f'cell {done}/{len(cells)}: {name} {cell.cap} {cell.shots:g} shots R={cell.rounds} rep {cell.replicate}, d {d}', flush=True)
    return pd.DataFrame(rows)


def auc(first, second):
    """P(a random member of first exceeds a random member of second); ties count half; 0.5 = no difference."""
    ranks = rankdata(np.concatenate([first, second]))
    return (ranks[:len(first)].sum() - len(first) * (len(first) + 1) / 2) / (len(first) * len(second))


def head_to_head(s, label, S, rival, rival_label, kind='SDs'):
    """S and a rival set of the same size in one shared reference, their union's ground state."""
    size = s.fci.hamiltonian.size
    union = b.subspace_ground_state(s, np.union1d(S.addresses, rival))[0]
    in_union = np.zeros(size)
    in_union[union.addresses] = np.abs(union.coefficients)
    fci = np.abs(s.fci_coefficients)
    common, only_S, only_rival = np.intersect1d(S.addresses, rival), np.setdiff1d(S.addresses, rival), np.setdiff1d(rival, S.addresses)
    state_rival = b.subspace_ground_state(s, rival)[0]
    w = s.fci_weights
    row = dict(system=s.name, run=label, rival=rival_label, s_sds=len(S.addresses), rival_sds=len(rival), common_sds=len(common), only_s_sds=len(only_S), only_rival_sds=len(only_rival),
               s_error_mha=error(s, S.addresses), rival_error_mha=error(s, rival), common_error_mha=error(s, common), union_error_mha=1e3 * (union.energy - s.fci.energy),
               s_infidelity=1 - b.fidelity_with_reference(S.addresses, S.coefficients, s.fci_coefficients), rival_infidelity=1 - b.fidelity_with_reference(state_rival.addresses, state_rival.coefficients, s.fci_coefficients),
               s_fci_weight_outside=1 - w[S.addresses].sum(), rival_fci_weight_outside=1 - w[rival].sum(), only_s_fci_weight=w[only_S].sum(), only_rival_fci_weight=w[only_rival].sum(),
               only_s_above_1e3=int((fci[only_S] > f.CUTOFF).sum()), only_rival_above_1e3=int((fci[only_rival] > f.CUTOFF).sum()),
               p_s_beats_rival_in_union_state=auc(in_union[only_S], in_union[only_rival]), p_s_beats_rival_in_fci=auc(fci[only_S], fci[only_rival]), **{f'rival_{k}': v for k, v in units(s, rival).items()}, **{f's_{k}': v for k, v in units(s, S.addresses).items()})
    top = union.addresses[np.argsort(-np.abs(union.coefficients), kind='stable')[:len(S.addresses)]]
    row.update(top_d_of_union_common=len(np.intersect1d(top, common)), top_d_of_union_only_s=len(np.intersect1d(top, only_S)), top_d_of_union_only_rival=len(np.intersect1d(top, only_rival)), top_d_of_union_error_mha=error(s, top))
    swaps = []
    for n in SWAPS:
        if n > min(len(only_S), len(only_rival)):
            continue
        worst_S, best_rival = only_S[np.argsort(in_union[only_S], kind='stable')[:n]], only_rival[np.argsort(-in_union[only_rival], kind='stable')[:n]]
        worst_rival, best_S = only_rival[np.argsort(in_union[only_rival], kind='stable')[:n]], only_S[np.argsort(-in_union[only_S], kind='stable')[:n]]
        into_S = np.union1d(np.setdiff1d(S.addresses, worst_S), best_rival)
        into_rival = np.union1d(np.setdiff1d(rival, worst_rival), best_S)
        swaps.append(dict(system=s.name, run=label, rival=rival_label, n_sds=n, s_error_mha=row['s_error_mha'], s_with_rival_sds_error_mha=error(s, into_S), rival_error_mha=row['rival_error_mha'], rival_with_s_sds_error_mha=error(s, into_rival)))
    return row, swaps


def closed_swaps(s, label, S, rival, rival_label):
    """The same exchange in whole configurations, largest and smallest weight per SD in the union's state, about n SDs each way; both sets stay closed under spin."""
    _, cid, counts = np.unique(s.fci.configurations, return_inverse=True, return_counts=True)
    union = b.subspace_ground_state(s, np.union1d(S.addresses, rival))[0]
    per_sd = np.bincount(cid[union.addresses], weights=np.abs(union.coefficients) ** 2, minlength=len(counts)) / counts
    configs_S, configs_rival = np.unique(cid[S.addresses]), np.unique(cid[rival])
    only_S, only_rival = np.setdiff1d(configs_S, configs_rival), np.setdiff1d(configs_rival, configs_S)
    def pick(pool, ascending, n):
        order = pool[np.argsort(per_sd[pool] if ascending else -per_sd[pool], kind='stable')]
        chosen, total = [], 0
        for c in order:
            if total + counts[c] <= n:
                chosen.append(c)
                total += counts[c]
        return np.array(chosen, dtype=int)
    rows = []
    for n in SWAPS:
        if n > min(counts[only_S].sum(), counts[only_rival].sum()):
            continue
        out_S, in_S = pick(only_S, True, n), pick(only_rival, False, n)
        out_rival, in_rival = pick(only_rival, True, n), pick(only_S, False, n)
        into_S = np.flatnonzero(np.isin(cid, np.union1d(np.setdiff1d(configs_S, out_S), in_S)))
        into_rival = np.flatnonzero(np.isin(cid, np.union1d(np.setdiff1d(configs_rival, out_rival), in_rival)))
        rows.append(dict(system=s.name, run=label, rival=rival_label, n_sds=n, s_error_mha=error(s, S.addresses), s_with_rival_sds_sds=len(into_S), s_with_rival_sds_error_mha=error(s, into_S), rival_error_mha=error(s, rival), rival_with_s_sds_sds=len(into_rival), rival_with_s_sds_error_mha=error(s, into_rival)))
    return rows


def determinant_tests(parents, capped, no_cap):
    pairs = [(FE2S2, f.systems[FE2S2], 'as run, R = 3', 3, 'af', 15023), (FE2S2, f.systems[FE2S2], 'as run, R = 3', 3, 'hf', 20104), (FE2S2, f.systems[FE2S2], 'as run, R = 5', 5, 'af', 16840), (FE2S2, f.systems[FE2S2], 'as run, R = 5', 5, 'hf', 20104)]
    for name, parent_capped, parent_free in (('N2 10o 1.50', 9001, 10693), ('N2 10o 2.50', 9606, 9606)):
        pairs += [(name, capped[name], 'seniority <= 6, R = 3', 3, 'hf', parent_capped), (name, no_cap[name], 'no cap, R = 3', 3, 'hf', parent_free)]
    head, swaps, closed = [], [], []
    for name, system, label, rounds, seed, parent_sds in pairs:
        s = f.systems[name]
        S = b.qsense_final_state(system, f.ARM, rounds, f.SHOTS, 2)
        d = len(S.addresses)
        row = parents[(parents.system == name) & (parents.seed == seed) & (parents.dim == parent_sds)].iloc[0]
        parent = parent_state(name, row)
        pruned, kept_closed = top_sds(parent.addresses, parent.coefficients, d), top_configurations(s, parent.addresses, parent.coefficients, d)
        h, sw = head_to_head(s, label, S, pruned, f'HCI {seed} {parent_sds} SDs, pruned')
        head.append(h)
        swaps += sw
        h, _ = head_to_head(s, label, S, kept_closed, f'HCI {seed} {parent_sds} SDs, closed')
        head.append(h)
        closed += closed_swaps(s, label, S, kept_closed, f'HCI {seed} {parent_sds} SDs, closed')
        print(f'determinants: {name} {label} {seed}', flush=True)
    return pd.DataFrame(head), pd.DataFrame(swaps), pd.DataFrame(closed)


if __name__ == '__main__':
    parents, trajectories, last = hci_parents()
    parents.to_csv(f.TABLES / 'matched_dimension_hci_parents.csv', index=False)
    print('new HCI states match the dense scan', flush=True)
    cells, capped, no_cap = headline_cells()
    print(len(cells), 'cells', flush=True)
    head, swaps, closed = determinant_tests(parents, capped, no_cap)
    head.to_csv(f.TABLES / 'matched_dimension_head_to_head.csv', index=False)
    swaps.to_csv(f.TABLES / 'matched_dimension_swaps.csv', index=False)
    closed.to_csv(f.TABLES / 'matched_dimension_swaps_closed.csv', index=False)
    table = cell_rows(cells, parents, trajectories, last)
    table.to_csv(f.TABLES / 'matched_dimension_cells.csv', index=False)
    print('done', flush=True)
