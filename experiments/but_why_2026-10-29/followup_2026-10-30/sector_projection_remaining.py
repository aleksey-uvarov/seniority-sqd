"""Where the first-order energy still missing after the final round sits among the kept sectors: by the determinant's FCI amplitude, by whether the sector's important mass is short of the exact law's, and whether the determinant is out of reach. Then rank correlations with the sector columns, partial on FCI weight. Reads sector_projection.csv and the run exports. Run from the repo root."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import followup_tables as f

b = f.b
kernel = b.kernel
pd.set_option('display.width', 230, 'display.max_columns', 30, 'display.max_rows', 100, 'display.float_format', lambda x: f'{x:.3g}')
sectors = pd.read_csv(f.TABLES / 'sector_projection.csv')
capped = {n: f.followup_system(n, 'n2_10o_capped_with_export.toml') for n in f.N2_NAMES}
no_cap = {n: f.followup_system(n, 'n2_10o_no_seniority_cap.toml') for n in f.N2_NAMES}
CASES = [('N2 10o 1.50', 'seniority <= 6', capped), ('N2 10o 1.50', 'no seniority cap', no_cap), ('N2 10o 2.50', 'seniority <= 6', capped), ('N2 10o 2.50', 'no seniority cap', no_cap), ('Fe2S2 10o', 'no seniority cap', {'Fe2S2 10o': f.systems['Fe2S2 10o']})]
rows = []
for name, cap, systems in CASES:
    system = systems[name]
    for rounds in (3, 5):
        replicate = 2
        history = b.run_history(system, f.ARM, rounds, f.SHOTS, replicate)
        prepared, _ = b.run_round_preparations(system, f.ARM, rounds, f.SHOTS, replicate)
        funded = history[history.funded]
        out_of_reach = b.out_of_reach_determinants(system, {id(prepared[int(r)][u]): prepared[int(r)][u] for r, u in zip(funded['round'], funded.uid)}.values())
        hamiltonian = system.fci.hamiltonian
        with np.load(b.round_export_path(b.run_row(system, f.ARM, rounds, f.SHOTS, replicate), rounds, f.SHOTS)) as exported:
            addresses = kernel.string_addresses(exported['alpha_strings'], exported['beta_strings'], hamiltonian.norb, hamiltonian.nelec)
            last = len(exported['round']) - 1
            bag = addresses[:int(exported['bag_size'][last])]
            energy = float(exported['energy'][last])
            sigma = hamiltonian.apply(kernel.embed(exported[f'coefficients_round{int(exported["round"][last])}'], bag, hamiltonian.size))
        outside = np.ones(hamiltonian.size, dtype=bool)
        outside[bag] = False
        lowering = 1e3 * kernel.first_order_lowering(sigma, hamiltonian.diagonal(), energy, outside)
        kept = sectors[(sectors.system == name) & (sectors.seniorities == cap) & (sectors.rounds == rounds) & (sectors.replicate == replicate)]
        short = kept.label[(kept.important_sds > 0) & (kept.important_mass < 0.9 * kept.important_mass_exact_law)].to_numpy()
        inside = np.isin(system.open_shell_patterns, kept.label.to_numpy()) & outside
        is_short, c = np.isin(system.open_shell_patterns, short), np.abs(system.fci_coefficients)
        unreachable = np.zeros(hamiltonian.size, dtype=bool)
        unreachable[out_of_reach] = True
        reachable = inside & ~unreachable
        total = lowering[inside].sum()
        rows.append(dict(system=name, seniorities=cap, rounds=rounds, remaining_mha=total, out_of_reach_mha=lowering[inside & unreachable].sum(),
                         above_1e3_mha=lowering[reachable & (c > 1e-3)].sum(), between_1e3_1e4_mha=lowering[reachable & (c <= 1e-3) & (c > 1e-4)].sum(), below_1e4_mha=lowering[reachable & (c <= 1e-4)].sum(),
                         above_1e3_sds=int((reachable & (c > 1e-3)).sum()), between_1e3_1e4_sds=int((reachable & (c <= 1e-3) & (c > 1e-4)).sum()), below_1e4_sds=int((reachable & (c <= 1e-4)).sum()),
                         reachable_in_sectors_mass_short_mha=lowering[reachable & is_short].sum(), reachable_in_sectors_mass_ok_mha=lowering[reachable & ~is_short].sum(), sectors_mass_short=len(short), sectors=len(kept)))
table = pd.DataFrame(rows)
table.to_csv(f.TABLES / 'sector_projection_remaining.csv', index=False)
print(table.to_string(index=False))


def partial(x, y, z):
    x, y, z = rankdata(x), rankdata(y), rankdata(z)
    residual = lambda a: a - np.polyval(np.polyfit(z, a, 1), z)
    return np.corrcoef(residual(x), residual(y))[0, 1]


out = []
for (name, cap, rounds), g in sectors[sectors.replicate == 2].groupby(['system', 'seniorities', 'rounds']):
    g = g[g.fci_weight > 1e-20]
    collect = g[g.available_lowering_first_round_mha < 0]
    gain = -collect.expected_lowering_mha
    out.append(dict(system=name, seniorities=cap, rounds=rounds, F_vs_mass=spearmanr(g.F_sector, g.important_mass).statistic, gain_vs_weight=spearmanr(gain, collect.fci_weight).statistic, gain_vs_mass=spearmanr(gain, collect.important_mass).statistic, gain_vs_F=spearmanr(gain, collect.F_sector).statistic, gain_vs_F_dist=spearmanr(gain, collect.F_dist_sector).statistic,
                    partial_mass_on_weight=partial(gain, collect.important_mass, collect.fci_weight), partial_F_on_weight=partial(gain, collect.F_sector, collect.fci_weight), partial_F_dist_on_weight=partial(gain, collect.F_dist_sector, collect.fci_weight)))
print(pd.DataFrame(out).round(2).to_string(index=False))
