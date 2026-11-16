"""Markdown table of the end-to-end comparison (end_to_end_analysis/ of the data directory, written by
analyze_cheap_pair_excitation_orders_end_to_end.py). Usage: .venv/bin/python experiments/<this file> <data directory>"""
import csv, collections, sys
D = sys.argv[1]
cells = list(csv.DictReader(open(f'{D}/end_to_end_analysis/cells.csv')))
noise = {(r['family'], r['cap'], r['geometry'], r['shots']): r for r in csv.DictReader(open(f'{D}/end_to_end_analysis/r0_seed_noise.csv'))}
null = collections.defaultdict(list); r3b = {}
for c in cells:
    if c['reference'] != 'R0 rerun' or not c['family'].endswith('_10o'): continue
    k = (c['family'], c['cap'], c['geometry'], c['shots'])
    if c['rule'] == 'uniform_random': null[k].append(float(c['median_ratio_after']))
    if c['rule'] == 'two_state_lowering_vs_pool_ground_state': r3b[k] = c
out = ['| pool | cap | shots | R3b / R0, replicates 1 / 2 / ... | median R3b / R0 | k/n (R3b below R0) | R0 / R0 at the next replicate\'s seed, 1/2 / 2/3 / ... / n/1 (median) | random / R0, median of each of 5 seeds |', '|---|---|---|---|---|---|---|---|']
for k in sorted(r3b, key=lambda k: (k[0], k[1], k[2], int(k[3]))):
    c = r3b[k]; n = noise.get(k)
    same = ' (identical energies)' if c['all_energies_identical'] == 'True' else ''
    pool = 'Fe2S2' if k[0] == 'fe2s2_10o' else f'N2 {k[2]} Å'
    out.append(f"| {pool} | π/{4 if k[1]=='quarter_pi' else 5} | {int(k[3]):.0e} | {c['ratios_after']}{same} | {float(c['median_ratio_after']):.3f} | {c['k_below_reference']}/{c['n_replicates']} | {n['ratios'] if n else ''} ({float(n['median_ratio']):.3f}) | {' / '.join(f'{m:.3f}' for m in null[k])} |")
open(f'{D}/end_to_end_analysis/table_10o_r3b_vs_r0.md', 'w').write('\n'.join(out) + '\n')
print(len(out))
