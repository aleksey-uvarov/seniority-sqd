"""Markdown table of the end-to-end comparison (end_to_end_analysis/ of the data directory, written by
analyze_cheap_pair_excitation_orders_end_to_end.py). Usage: .venv/bin/python experiments/<this file> <data directory>"""
import csv, sys, collections
D = sys.argv[1]
pairs = list(csv.DictReader(open(f'{D}/end_to_end_analysis/pairs.csv')))
cells = list(csv.DictReader(open(f'{D}/end_to_end_analysis/cells.csv')))
ORDERS = {'global_energy_lowering_from_secular_equation': 'R0-exact-fast', 'two_state_lowering_vs_pool_ground_state': 'R3b',
          'two_state_lowering_vs_angle_reference': 'R3b-ψ₀', 'fermi_level_distance': 'Fermi distance', 'diagonal_energy_gap': 'diagonal energy gap'}
out = ['| arm / reference | geometry | shots | ratios, replicates 1 / 2 / ... | median | k/n (arm below reference) | dimension / reference dimension, medians | smallest admitted-label Jaccard |',
       '|---|---|---|---|---|---|---|---|']
dims = collections.defaultdict(list)
for p in pairs:
    if p['dimension'] and p['dimension_ref']:
        dims[(p['family'], p['rule'], p['seed'], p['reference'], p['geometry'], p['shots'])].append(float(p['dimension']) / float(p['dimension_ref']))
for c in sorted(cells, key=lambda c: (c['family'], c['rule'], c['geometry'], int(c['shots']))):
    if not c['family'].startswith('n2_14o') or c['rule'] == 'global_energy_lowering' or c['rule'] == 'uniform_random':
        continue
    if c['reference'] not in ('stored R0', 'stored R0 screened'):
        continue
    arm = 'R0-exact-fast unscreened / R0 screened' if c['family'].endswith('unscreened') else f"{ORDERS[c['rule']]} / R0 (screened)"
    d = dims[(c['family'], c['rule'], c['seed'], c['reference'], c['geometry'], c['shots'])]
    d = sorted(d)[len(d) // 2] if d else float('nan')
    out.append(f"| {arm} | {c['geometry']} Å | {int(c['shots']):.0e} | {c['ratios_after']} | {float(c['median_ratio_after']):.3f} | {c['k_below_reference']}/{c['n_replicates']} | {d:.3f} | {float(c['min_jaccard']):.3f} |")
open(f'{D}/end_to_end_analysis/table_14o.md', 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
