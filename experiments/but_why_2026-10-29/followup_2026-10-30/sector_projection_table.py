"""For every kept sector of a run: how close its QSENSE state is to the FCI state projected onto that sector, next to the probability on important determinants and the expected first-order change of the subspace energy. Owner's request, 2026-10-30. Run from the repo root.
Writes tables/sector_projection.csv (one row per run and final admitted sector) and tables/sector_projection_by_round.csv (one row per run, round and funded sector). Reads run exports and caches only; no sampling, no solves.

For a sector s with FCI weight W_s, projected state Phi_s = P_s Psi_FCI / sqrt(W_s), QSENSE state U_s, probabilities p_d = |<d|U_s>|^2 and q_d = |<d|Phi_s>|^2:
  F_s = |<Phi_s|U_s>|^2, the quantum fidelity; signs count.
  F_dist_s = (sum_d sqrt(p_d q_d))^2, the classical fidelity of the two distributions; F_s <= F_dist_s, and the gap is the part only signs can lose. Sampling sees F_dist_s, not F_s.
  important_mass = sum of p_d over |c_d| > 1e-3 in FCI; the same with q_d is the mass of the exact law in that sector, and the share of important SDs that of the uniform law.
  expected_lowering in round r = sum over d in s outside S_(r-1) of P(d enters in round r) * <d|H|psi_0>^2 / (E_0 - H_dd), psi_0 and E_0 of round r - 1. This is sqdlab's first-order expected subspace energy (owner, 2026-10-24: analytic estimator, no Monte Carlo replay, not the admitted-space floor, not the logged scores), split by sector. Sectors share no configuration, so the split is exact; the sum over sectors is checked against the kernel's round total, and against the study's own csv where one exists.
  available_lowering: the same sum with P = 1. remaining_lowering: the sum over the sector's SDs outside the final bag, from the final round's psi_0."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import followup_tables as f

b = f.b
kernel = b.kernel
CUTOFF = f.CUTOFF
RUNS = [('Fe2S2 10o', 'no seniority cap', (2, 3))] + [(n, c, (1, 2, 3)) for n in f.N2_NAMES for c in ('seniority <= 6', 'no seniority cap')]
STUDY_CSV = {'Fe2S2 10o': 'results/fe2s2/end_to_end/csv/fe2s2_10o10e_expandingsectors_expected_subspace_energy.csv', 'N2 10o 1.50': 'results/n2/end_to_end/csv/n2_10o10e_expandingsectors_expected_subspace_energy.csv', 'N2 10o 2.50': 'results/n2/end_to_end/csv/n2_10o10e_expandingsectors_expected_subspace_energy.csv'}


def run_tables(name: str, system, cap: str, rounds: int, replicate: int) -> tuple[list[dict], list[dict], dict]:
    prepared, _ = b.run_round_preparations(system, f.ARM, rounds, f.SHOTS, replicate)
    history = b.run_history(system, f.ARM, rounds, f.SHOTS, replicate)
    export = b.round_export_path(b.run_row(system, f.ARM, rounds, f.SHOTS, replicate), rounds, f.SHOTS)
    hamiltonian = system.fci.hamiltonian
    size, diagonal = hamiltonian.size, hamiltonian.diagonal()
    coefficients, weights = system.fci_coefficients, system.fci_weights
    _, configurations = np.unique(system.fci.configurations, return_inverse=True)
    identity = dict(system=name, seniorities=cap, rounds=rounds, replicate=replicate)
    by_round, totals, by_uid = [], {}, {}
    with np.load(export) as exported:
        addresses = kernel.string_addresses(exported['alpha_strings'], exported['beta_strings'], hamiltonian.norb, hamiltonian.nelec)
        listed = [int(r) for r in exported['round']]
        for k, r in enumerate(listed):
            if r == 1:
                continue
            before, after = int(exported['bag_size'][k - 1]), int(exported['bag_size'][k])
            energy_before = float(exported['energy'][k - 1])
            sigma = hamiltonian.apply(kernel.embed(exported[f'coefficients_round{r - 1}'], addresses[:before], size))
            outside = np.ones(size, dtype=bool)
            outside[addresses[:before]] = False
            new = np.zeros(size, dtype=bool)
            new[addresses[before:after]] = True
            lowering = kernel.first_order_lowering(sigma, diagonal, energy_before, outside)
            now = history[(history['round'] == r) & history.funded]
            batches = []
            for uid, label, shots in zip(now.uid, now.label, now.shots_round_total):
                prep = prepared[r][uid]
                if prep.label != label:
                    raise ValueError(f'{uid}: state label {prep.label}, history label {label}')
                inclusion = kernel.inclusion_probabilities([(prep.addresses, prep.probabilities, int(shots))], size, configurations)
                free = prep.addresses[outside[prep.addresses]]
                row = dict(identity, round=r, label=int(label), uid=uid, shots=int(shots), expected_lowering_mha=1e3 * float((inclusion[free] * lowering[free]).sum()), available_lowering_mha=1e3 * float(lowering[free].sum()),
                           realized_lowering_mha=1e3 * float(lowering[free[new[free]]].sum()), intruder_sds=int((lowering[free] > 0).sum()))
                by_round.append(row)
                batches.append((prep.addresses, prep.probabilities, int(shots)))
            whole = kernel.inclusion_probabilities(batches, size, configurations)
            result = kernel.expected_round_energy(energy_before=energy_before, energy_after=float(exported['energy'][k]), lowering=lowering, inclusion=whole, outside=outside, new=new, configurations=configurations)
            split = sum(x['expected_lowering_mha'] for x in by_round if x['round'] == r)
            if abs(split - 1e3 * result['expected_first_order_lowering']) > 1e-9:
                raise ValueError(f'{identity} round {r}: sectors sum to {split}, the kernel gives {1e3 * result["expected_first_order_lowering"]}')
            totals[r] = dict(identity, round=r, expected_first_order_lowering_mha=1e3 * result['expected_first_order_lowering'], energy_change_mha=1e3 * (float(exported['energy'][k]) - energy_before), new_sds=int(new.sum()), expected_new_sds=result['expected_new_determinants'])
        final = len(listed) - 1
        bag = addresses[:int(exported['bag_size'][final])]
        energy_final = float(exported['energy'][final])
        sigma_final = hamiltonian.apply(kernel.embed(exported[f'coefficients_round{listed[final]}'], bag, size))
    outside_final = np.ones(size, dtype=bool)
    outside_final[bag] = False
    remaining = kernel.first_order_lowering(sigma_final, diagonal, energy_final, outside_final)
    last = history['round'].max()
    rows = []
    for _, h in history[(history['round'] == last) & history.admitted].iterrows():
        versions = {id(prepared[int(r)][h.uid]) for r in history['round'][(history.uid == h.uid) & history.funded] if h.uid in prepared[int(r)]}
        funded_rounds = history[(history.uid == h.uid) & history.funded]
        admitted_rounds = history[(history.uid == h.uid) & history.admitted]
        prep = prepared[int(last)].get(h.uid) or prepared[int(funded_rounds['round'].max())][h.uid]
        c, p = coefficients[prep.addresses], prep.probabilities
        sector_weight = float(weights[prep.addresses].sum())
        important = np.abs(c) > CUTOFF
        q = c ** 2 / sector_weight if sector_weight > 0 else np.full(len(c), np.nan)
        overlap = abs(float(np.dot(c, prep.amplitudes))) ** 2
        rounds_of_sector = [x for x in by_round if x['uid'] == h.uid]
        rows.append(dict(identity, label=int(h.label), uid=h.uid, seniority=int(h.seniority), sector_sds=len(c), first_admitted_round=int(admitted_rounds['round'].min()), state_versions=len(versions), shots=int(funded_rounds.shots_round_total.sum()), shots_after_round_1=int(funded_rounds.shots_round_total[funded_rounds['round'] > 1].sum()),
                         fci_weight=sector_weight, F_sector=overlap / sector_weight if sector_weight > 0 else np.nan, F_dist_sector=float(np.sqrt(p * q).sum() ** 2), important_sds=int(important.sum()), important_mass=float(p[important].sum()), important_mass_exact_law=float(q[important].sum()), important_share_uniform_law=float(important.mean()),
                         expected_lowering_mha=sum(x['expected_lowering_mha'] for x in rounds_of_sector), available_lowering_first_round_mha=rounds_of_sector[0]['available_lowering_mha'] if rounds_of_sector else 0.0, realized_lowering_mha=sum(x['realized_lowering_mha'] for x in rounds_of_sector), remaining_lowering_mha=1e3 * float(remaining[prep.addresses].sum()), intruder_sds=max((x['intruder_sds'] for x in rounds_of_sector), default=0)))
    return rows, by_round, totals


def check_against_study(name: str, cap: str, totals: pd.DataFrame) -> str:
    """The sector sums against the study's own report, for the capped headline and Fe2S2."""
    if cap != ('seniority <= 6' if name in f.N2_NAMES else 'no seniority cap'):
        return 'no study csv for this arm'
    try:
        table = pd.read_csv(b.REPO_ROOT / STUDY_CSV[name])
    except pd.errors.EmptyDataError:      # the N2 report wrote an empty table
        return 'the study csv is empty; checked against the kernel only'
    table = table[table.condition.str.endswith(b.HEADLINE) & (table.method == 'en') & (table.shots == f.SHOTS) & (table.system.astype(str) == f.systems[name].key)]
    merged = totals.merge(table, on=['rounds', 'replicate', 'round'])
    if merged.empty:
        return 'no matching rows in the study csv'
    worst = (1e3 * merged.expected_first_order_lowering - merged.expected_first_order_lowering_mha).abs().max()
    return f'{len(merged)} rounds, worst difference {worst:.2e} mHa'


if __name__ == '__main__':
    capped = {n: f.followup_system(n, 'n2_10o_capped_with_export.toml') for n in f.N2_NAMES}
    no_cap = {n: f.followup_system(n, 'n2_10o_no_seniority_cap.toml') for n in f.N2_NAMES}
    sectors, rounds_table, totals = [], [], []
    for name, cap, replicates in RUNS:
        system = f.systems[name] if name not in f.N2_NAMES else (capped if cap == 'seniority <= 6' else no_cap)[name]
        run_totals = []
        for rounds in (3, 5):
            for replicate in replicates:
                rows, by_round, total = run_tables(name, system, cap, rounds, replicate)
                sectors += rows
                rounds_table += by_round
                run_totals += list(total.values())
                print(f'{name} | {cap} | R={rounds} | rep {replicate}: {len(rows)} sectors', flush=True)
        totals += run_totals
        print('  check against the study:', check_against_study(name, cap, pd.DataFrame(run_totals)), flush=True)
    sector_table, round_table = pd.DataFrame(sectors), pd.DataFrame(rounds_table)
    sector_table.to_csv(f.TABLES / 'sector_projection.csv', index=False)
    round_table.to_csv(f.TABLES / 'sector_projection_by_round.csv', index=False)
    pd.DataFrame(totals).to_csv(f.TABLES / 'sector_projection_round_totals.csv', index=False)
    print('done', flush=True)
