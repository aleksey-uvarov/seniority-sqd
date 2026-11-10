"""The owner's five questions of 2026-10-30, as tables in tables/ next to this file. Run from the repo root: .venv/bin/python experiments/but_why_2026-10-29/followup_2026-10-30/followup_tables.py
Reads existing and follow-up runs (each follow-up run's final state comes from its own export); computes projected-space solves only, cached. No HCI, no re-diagonalization of a run.
Energies in the CSV files are in mHa, determinant counts in SDs; weights are FCI weight (1 = the whole FCI state)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO / 'notebooks'))
import but_why_lib as b
from sqdlab.config import load_study
from sqdlab.load import load_runs
from utilcsf import make_and_apply_U_matrix

TABLES = HERE / 'tables'
TABLES.mkdir(exist_ok=True)
ARM, SHOTS = 'fully adaptive', 10**7
CUTOFF = 1e-3
N2_NAMES = {'N2 10o 1.50': '1.50', 'N2 10o 2.50': '2.50'}
SYSTEM_NAMES = [*N2_NAMES, 'Fe2S2 10o']
MATCHED_HCI_SDS = {'N2 10o 1.50': 2756, 'N2 10o 2.50': 2152, 'Fe2S2 10o': 15023}      # the HCI grid state at the headline's energy, replicate 2 (hci_comparison_by_budget.csv)
systems = {name: b.load_system(name) for name in SYSTEM_NAMES}


def followup_system(name: str, toml: str) -> b.System:
    study = load_study(HERE / toml)
    return b.System(name, study, N2_NAMES[name], load_runs(study)[0])


def seniorities(system: b.System) -> np.ndarray:
    return np.array([bin(int(x)).count('1') for x in system.open_shell_patterns])


def final_admitted(system: b.System, rounds: int, replicate: int) -> np.ndarray:
    history = b.run_history(system, ARM, rounds, SHOTS, replicate)
    return history.label[(history['round'] == history['round'].max()) & history.admitted].to_numpy()


def error_mha(system: b.System, addresses: np.ndarray) -> float:
    return 1e3 * (b.subspace_energy(system, addresses) - system.fci.energy)


# Question 1: the seniority cap, in energy
def seniority_floor_rows() -> pd.DataFrame:
    rows = []
    for name in SYSTEM_NAMES:
        s = systems[name]
        weights, patterns, sen = s.fci_weights, s.open_shell_patterns, seniorities(s)
        for cap in (6, 8, 10):
            space = np.flatnonzero(sen <= cap)
            rows.append(dict(system=name, space=f'every SD with seniority <= {cap}', sds=len(space), fci_weight_outside=1 - weights[space].sum(), error_mha=error_mha(s, space)))
        for replicate in (1, 2, 3):
            labels = final_admitted(s, 3, replicate)
            A = np.flatnonzero(np.isin(patterns, labels))
            rows.append(dict(system=name, space=f'admitted sectors, R = 3, replicate {replicate}', sds=len(A), fci_weight_outside=1 - weights[A].sum(), error_mha=error_mha(s, A), sectors=len(labels)))
            if name in N2_NAMES:
                enlarged = np.union1d(A, np.flatnonzero(sen >= 8))
                rows.append(dict(system=name, space=f'admitted sectors + every seniority 8 and 10 SD, R = 3, replicate {replicate}', sds=len(enlarged), fci_weight_outside=1 - weights[enlarged].sum(), error_mha=error_mha(s, enlarged)))
        k = len(final_admitted(s, 3, 2))
        order = pd.Series(weights).groupby(patterns).sum().sort_values(ascending=False).index[:k].to_numpy()
        best = np.flatnonzero(np.isin(patterns, order))
        rows.append(dict(system=name, space=f'largest-FCI-weight {k} sectors, any seniority', sds=len(best), fci_weight_outside=1 - weights[best].sum(), error_mha=error_mha(s, best), sectors=k,
                         sectors_seniority_8_or_10=sum(bin(int(x)).count('1') >= 8 for x in order)))
    return pd.DataFrame(rows)


# Question 2: the FCI weight outside HCI's determinants, beside QSENSE's sets
def hci_coverage_rows() -> pd.DataFrame:
    grid = pd.read_csv(b.TABLES / 'hci_states.csv')
    rows = []
    for name in SYSTEM_NAMES:
        s = systems[name]
        weights, patterns, sen = s.fci_weights, s.open_shell_patterns, seniorities(s)
        for _, x in grid[grid.system == name].sort_values(['seed', 'dim']).iterrows():
            addresses = b.hci_final_state(s, float(x.eps), x.seed).addresses
            touched = np.unique(patterns[addresses])
            whole_sectors = np.flatnonzero(np.isin(patterns, touched))
            rows.append(dict(system=name, seed=x.seed, eps=float(x.eps), hci_sds=len(addresses), error_mha=1e3 * x.energy_error, spin_square=x.spin_square, fci_weight_outside_hci_sds=1 - weights[addresses].sum(),
                             sectors_touched=len(touched), sds_in_touched_sectors=len(whole_sectors), fci_weight_outside_touched_sectors=1 - weights[whole_sectors].sum(),
                             hci_sds_seniority_8_or_10=int((sen[addresses] >= 8).sum()), fci_weight_in_hci_sds_seniority_8_or_10=weights[addresses][sen[addresses] >= 8].sum(),
                             matched_to_headline=len(addresses) == MATCHED_HCI_SDS[name]))
    return pd.DataFrame(rows)


def qsense_set_rows() -> pd.DataFrame:
    rows = []
    for name in SYSTEM_NAMES:
        s = systems[name]
        weights = s.fci_weights
        spaces = b.run_spaces(s, ARM, 3, SHOTS, 2)
        A = np.flatnonzero(np.isin(s.open_shell_patterns, final_admitted(s, 3, 2)))
        rows.append(dict(system=name, run='fully adaptive, R = 3, replicate 2', fci_weight_outside_S=1 - weights[spaces.solve].sum(), s_sds=len(spaces.solve), error_S_mha=error_mha(s, spaces.solve),
                         fci_weight_outside_A=1 - weights[A].sum(), a_sds=len(A), error_A_mha=error_mha(s, A)))
    return pd.DataFrame(rows)


# Question 4: how sharp is "out of reach"?
def reach_rows(system: b.System, name: str, rounds: int, replicate: int, run: str) -> tuple[dict, list[dict]]:
    prepared, _ = b.run_round_preparations(system, ARM, rounds, SHOTS, replicate)
    history = b.run_history(system, ARM, rounds, SHOTS, replicate)
    solve = b.run_spaces(system, ARM, rounds, SHOTS, replicate).solve
    size, weights = system.fci.hamiltonian.size, system.fci_weights
    _, configuration = np.unique(system.fci.configurations, return_inverse=True)
    largest_p, expected_shots, versions = np.zeros(size), np.zeros(configuration.max() + 1), {}
    funded = history[history.funded]
    for r, uid, shots in zip(funded['round'], funded.uid, funded.shots_round_total):
        preparation = prepared[int(r)][uid]
        largest_p[preparation.addresses] = np.maximum(largest_p[preparation.addresses], preparation.probabilities)
        np.add.at(expected_shots, configuration[preparation.addresses], float(shots) * preparation.probabilities)
        versions[id(preparation)] = preparation
    A = np.flatnonzero(np.isin(system.open_shell_patterns, final_admitted(system, rounds, replicate)))
    missing = np.setdiff1d(A, solve)
    out_of_reach = np.isin(missing, b.out_of_reach_determinants(system, versions.values()))
    largest_in_configuration = np.zeros(configuration.max() + 1)
    np.maximum.at(largest_in_configuration, configuration, largest_p)
    p, shots, w = largest_in_configuration[configuration[missing]], expected_shots[configuration[missing]], weights[missing]
    summary = dict(system=name, run=run, sds_of_A_not_in_S=len(missing), fci_weight=w.sum(), out_of_reach_sds=int(out_of_reach.sum()), out_of_reach_fci_weight=w[out_of_reach].sum(),
                   largest_p_out_of_reach=p[out_of_reach].max() if out_of_reach.any() else np.nan, smallest_p_reachable=p[~out_of_reach].min(),
                   reachable_expected_shots_below_1_sds=int(((~out_of_reach) & (shots < 1)).sum()), reachable_expected_shots_below_1_fci_weight=w[(~out_of_reach) & (shots < 1)].sum(),
                   reachable_expected_shots_at_least_1_sds=int(((~out_of_reach) & (shots >= 1)).sum()), reachable_expected_shots_at_least_1_fci_weight=w[(~out_of_reach) & (shots >= 1)].sum())
    edges = [0, 1e-30, 1e-25, 1e-20, 1e-15, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1.01]
    bands = [dict(system=name, run=run, p_from=lo, p_to=hi, sds=int(((p >= lo) & (p < hi)).sum()), fci_weight=w[(p >= lo) & (p < hi)].sum()) for lo, hi in zip(edges[:-1], edges[1:])]
    return summary, bands


# Question 5: the paths behind a zero amplitude
def path_sum(gates: list[np.ndarray], thetas: list[float], reference: np.ndarray) -> dict[int, list[tuple[float, str]]]:
    """{basis index: [(amplitude of one path, which rotations moved)]}: each rotation in turn leaves a basis vector it couples (cos) or moves it (+- sin), and leaves any other alone."""
    now = {int(i): [(float(reference[i]), '')] for i in np.flatnonzero(reference)}
    for j, (gate, theta) in enumerate(zip(gates, thetas)):
        following: dict[int, list] = {}
        for i, paths in now.items():
            partner = np.flatnonzero(np.abs(gate[:, i]) > 1e-12)
            if len(partner) == 0:
                following.setdefault(i, []).extend(paths)
                continue
            assert len(partner) == 1
            for amplitude, moves in paths:
                following.setdefault(i, []).append((amplitude * np.cos(theta), moves))
                following.setdefault(int(partner[0]), []).append((amplitude * gate[partner[0], i] * np.sin(theta), f'{moves} {j}'))
        now = following
    return now


def path_rows() -> tuple[pd.DataFrame, pd.DataFrame]:
    s = systems['Fe2S2 10o']
    row = b.run_row(s, ARM, 3, SHOTS, 2)
    states, export = b.run_states(row), b.round_export_path(row, 3, SHOTS)
    builder, history = states.builder, b.run_history(s, ARM, 3, SHOTS, 2)
    selection = builder.pair_selection
    candidates = []
    with np.load(export) as exported:
        occupations = b.interleaved_occupations(exported['alpha_strings'], exported['beta_strings'], int(exported['norb']))
        exported_rounds = [int(x) for x in exported['round']]
        for r in exported_rounds[1:]:
            uids = sorted(history.uid[(history['round'] == r) & history.candidate].astype(str), key=states.index_of_uid.__getitem__)
            k = exported_rounds.index(r - 1)
            loaded = builder._load(builder._fingerprint(uids, occupations[:int(exported['bag_size'][k])], np.asarray(exported[f'coefficients_round{r - 1}'], dtype=float), float(exported['energy'][k])), uids)
            candidates += [(r, uid, builder.index_of_uid[uid], [float(t) for t in group]) for uid, group in zip(uids, loaded[0])]
    example_rows, summary = [], {}
    for r, uid, index, thetas in candidates:
        if not thetas:
            continue
        reference = np.asarray(selection['sym_CSF_vec'][index], dtype=float)
        final = make_and_apply_U_matrix(selection['list_list_genmat'][index], thetas, True, reference, False)[0] @ reference
        if not (np.abs(final) < 1e-10).any():
            continue
        capped = np.abs(np.abs(np.array(thetas)) - np.pi / 4) < 1e-12
        key = (len(thetas), 'all at pi/4' if capped.all() else 'some not at pi/4')
        summary[key] = summary.get(key, 0) + 1
        if uid.startswith(('ucsf_263|', 'ucsf_269|')) and not any(x['uid'] == uid for x in example_rows):
            gates = [np.asarray(g.toarray(), dtype=float) for g in selection['list_list_genmat'][index]]
            paths = path_sum(gates, thetas, reference)
            for scale in (1.0, 0.99):
                scaled = make_and_apply_U_matrix(selection['list_list_genmat'][index], [t * scale for t in thetas], True, reference, False)[0] @ reference
                if scale == 1.0:
                    assert np.allclose(scaled, [sum(a for a, _ in paths.get(i, [])) for i in range(len(reference))], atol=1e-12)
                for i in range(len(reference)):
                    example_rows.append(dict(uid=uid, round=r, rotations=str([x[0] for x in selection['list_list_ia'][index]]), theta_over_quarter_pi=str(np.round(np.array(thetas) / (np.pi / 4), 6).tolist()), scale_of_angles=scale, basis_vector=i,
                                             total_amplitude=float(scaled[i]), path_amplitudes=str([round(a, 6) for a, _ in paths.get(i, [])]) if scale == 1.0 else ''))
    return pd.DataFrame(example_rows), pd.DataFrame([dict(rotations=k[0], angles=k[1], candidate_states_with_a_zero_amplitude=v) for k, v in sorted(summary.items())])


# Questions 1 and 3: the follow-up runs
def reproduction_rows(capped: dict[str, b.System]) -> pd.DataFrame:
    rows = []
    for name, s in capped.items():
        original = systems[name]
        for rounds, replicates in ((3, (1, 2, 3)), (5, (1,))):
            for replicate in replicates:
                new, old = b.run_row(s, ARM, rounds, SHOTS, replicate), b.run_row(original, ARM, rounds, SHOTS, replicate)
                load = lambda row: np.loadtxt(b.REPO_ROOT / b.repo_relative(b.record_config(row)['read_from'])).astype(np.int64)
                new_bag, old_bag = load(new), load(old)
                [new_history] = b.run_folder(new).glob(f'round_history_*_shots{SHOTS}_*_rounds{rounds}_*.csv')
                [old_history] = b.run_folder(old).glob(f'round_history_*_shots{SHOTS}_*_rounds{rounds}_*.csv')
                rows.append(dict(system=name, rounds=rounds, replicate=replicate, new_sds=len(new_bag), recorded_sds=len(old_bag), same_sampled_determinants=np.array_equal(new_bag, old_bag),
                                 same_round_history=new_history.read_bytes() == old_history.read_bytes(), energy_difference_mha=1e3 * (float(new.E_before) - float(old.E_before))))
    return pd.DataFrame(rows)


def run_summary_rows(by_name: dict[str, b.System], cap: str) -> list[dict]:
    grid = pd.read_csv(b.TABLES / 'hci_states.csv')
    rows = []
    for name, s in by_name.items():
        weights, patterns, sen = s.fci_weights, s.open_shell_patterns, seniorities(s)
        hci = grid[grid.system == name].sort_values('dim')
        for rounds in (3, 5):
            for replicate in (1, 2, 3):
                state = b.qsense_final_state(s, ARM, rounds, SHOTS, replicate)
                labels = final_admitted(s, rounds, replicate)
                history = b.run_history(s, ARM, rounds, SHOTS, replicate)
                A = np.flatnonzero(np.isin(patterns, labels))
                high = history[history.admitted & (history.seniority >= 8)]
                error = 1e3 * (state.energy - s.fci.energy)
                meets = hci[1e3 * hci.energy_error <= error]
                above = int((np.abs(s.fci_coefficients[state.addresses]) > CUTOFF).sum())
                rows.append(dict(system=name, seniority_set=cap, rounds=rounds, replicate=replicate, s_sds=len(state.addresses), error_mha=error, spin_square=s.spin_square(state), fci_weight_outside_S=1 - weights[state.addresses].sum(),
                                 admitted_sectors=len(labels), admitted_sectors_seniority_8=int((np.array([bin(int(x)).count('1') for x in labels]) == 8).sum()), admitted_sectors_seniority_10=int((np.array([bin(int(x)).count('1') for x in labels]) == 10).sum()),
                                 first_round_seniority_8_or_10_admitted=int(high['round'].min()) if len(high) else np.nan, shots_on_seniority_8_or_10=int(history.shots_round_total[history.seniority >= 8].sum()),
                                 a_sds=len(A), fci_weight_outside_A=1 - weights[A].sum(), error_A_mha=error_mha(s, A), s_sds_seniority_8_or_10=int((sen[state.addresses] >= 8).sum()), fci_weight_in_S_seniority_8_or_10=weights[state.addresses][sen[state.addresses] >= 8].sum(),
                                 above_cutoff_sds=above, below_cutoff_sds_per_above=(len(state.addresses) - above) / above, hci_sds_at_equal_or_lower_error=int(meets.dim.iloc[0]) if len(meets) else np.nan, hci_error_mha=1e3 * meets.energy_error.iloc[0] if len(meets) else np.nan,
                                 s_over_hci_sds=len(state.addresses) / meets.dim.iloc[0] if len(meets) else np.nan))
    return rows


def conditional_rows(by_name: dict[str, b.System]) -> pd.DataFrame:
    rows = []
    for name, s in by_name.items():
        for replicate in (1, 2, 3):
            for row in b.conditional_next_batch_rows(s, ARM, 5, [CUTOFF], SHOTS, replicate):
                rows.append(dict(system=name, rounds=5, replicate=replicate, **{k: v for k, v in row.items() if k != 'run_id'}))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    no_cap = {name: followup_system(name, 'n2_10o_no_seniority_cap.toml') for name in N2_NAMES}
    capped = {name: followup_system(name, 'n2_10o_capped_with_export.toml') for name in N2_NAMES}
    def write(name, table):
        table.to_csv(TABLES / f'{name}.csv', index=False)
        print(f'--- {name}: {len(table)} rows')
    write('seniority_floors', seniority_floor_rows())
    write('hci_coverage', hci_coverage_rows())
    write('qsense_sets_at_the_matched_runs', qsense_set_rows())
    write('reproduction_of_recorded_runs', reproduction_rows(capped))
    write('no_cap_vs_capped_runs', pd.DataFrame(run_summary_rows(no_cap, '0-2-4-6-8-10') + run_summary_rows({n: capped[n] for n in N2_NAMES}, '0-2-4-6')))
    write('n2_round_5_conditional', conditional_rows(capped))
    reach = [reach_rows(systems[n], n, 3, 2, 'fully adaptive, R = 3, replicate 2') for n in SYSTEM_NAMES] + [reach_rows(systems['Fe2S2 10o'], 'Fe2S2 10o', 5, 2, 'fully adaptive, R = 5, replicate 2')]
    write('reach_threshold', pd.DataFrame([x[0] for x in reach]))
    write('reach_probability_bands', pd.DataFrame([row for x in reach for row in x[1]]))
    examples, summary = path_rows()
    write('path_sum_examples', examples)
    write('states_with_zero_amplitudes', summary)
