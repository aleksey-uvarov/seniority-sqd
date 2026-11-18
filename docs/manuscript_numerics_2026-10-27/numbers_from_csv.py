"""Recompute every number quoted in numerics_revised.tex / si_fe2s2_legacy.tex from the sqdlab report CSVs.
Run from the repository root:  python3 docs/manuscript_numerics_2026-10-27/numbers_from_csv.py
Read-only; standard library only. Errors are geometric means over replicates (sqdlab `geom_mean`), dimensions
arithmetic means (`mean_dim`); matched accuracy is log-log interpolation between tested budgets, as sqdlab
`dimension_at_accuracy.csv`."""
import csv, math, collections

REPORTS = {
    'N2 (10o,10e)': 'results/n2/end_to_end/csv/n2_10o10e_expandingsectors',
    'N2 (14o,10e)': 'results/n2_14o/window0-13_end_to_end/csv/n2_14o10e_expandingsectors',
    'Fe2S2 capped (end_to_end)': 'results/fe2s2/end_to_end/csv/fe2s2_10o10e_expandingsectors',
}
LEGACY = 'results/fe2s2/important_reruns/csv/fe2s2_10o10e_fixedsectors'
TARGET = 1.6e-3

def curves(base):
    C = collections.defaultdict(dict)
    for x in csv.DictReader(open(base + '_cells.csv')):
        for role in ('headline', 'uniform', 'fixed_sectors'):
            if x.get(role) == 'True':
                name = {'headline': 'expanding', 'uniform': 'uniform', 'fixed_sectors': 'fixed'}[role]
                if role == 'headline' and x['senset'] != '0-2-4-6-8-10' and 'fe2s2' in base and 'important' in base:
                    name = 'fixed{6,8,10}'
                if 'important' in base and role == 'headline' and name == 'expanding':
                    name = 'fixed(full)'
                R = x['rounds'].replace('.0', '') if x['rounds'] else ''
                C[(x['system'], name + (f' R{R}' if R else ''))][int(float(x['shots']))] = (
                    float(x['geom_mean']), float(x['mean_dim']), int(x['n']))
    for x in csv.DictReader(open(base + '_headline_comparison.csv')):
        C[(x['system'], 'UCJ-SQD')][int(float(x['shots']))] = (
            float(x['geom_mean_ucj']), float(x['mean_dim_ucj']), int(x['n_ucj']))
    return C

def cross(pts, axis):
    for i, (s, e, d) in enumerate(pts):
        if e <= TARGET:
            if i == 0:
                return f'<= first point ({(s if axis == "shots" else d):.3g})'
            s0, e0, d0 = pts[i - 1]
            v0, v = (s0, s) if axis == 'shots' else (d0, d)
            t = (math.log(TARGET) - math.log(e0)) / (math.log(e) - math.log(e0))
            return f'{math.exp(math.log(v0) + t * (math.log(v) - math.log(v0))):.4g}'
    return 'not reached'

def fmt(r):
    return ', '.join(f'{x:.3g}' for x in r)

def report(label, base, hci=True):
    C = curves(base)
    print(f'\n######## {label}  ({base})')
    for sy in sorted({k[0] for k in C}):
        cs = {k[1]: v for k, v in C.items() if k[0] == sy}
        print(f'\n== {sy}')
        for name, v in sorted(cs.items()):
            print(f'  {name:16s} n={sorted({x[2] for x in v.values()})}  ' +
                  '  '.join(f'{s:.0e}: {1e3*e:.4g} mEh / {d:.0f}' for s, (e, d, n) in sorted(v.items())))
        heads = [n for n in cs if n.startswith(('expanding', 'fixed(full)'))]
        for h in heads:
            H = cs[h]
            for ref in sorted(n for n in cs if n != h):
                Rf = cs[ref]; com = sorted(set(H) & set(Rf))
                if not com:
                    continue
                print(f'  {ref:>16s} / {h:<14s} error: {fmt([Rf[s][0]/H[s][0] for s in com])}'
                      f'   dimension: {fmt([Rf[s][1]/H[s][1] for s in com])}   (shots {fmt(com)})')
        if 'fixed R3' in cs and 'uniform' in cs:
            F, U = cs['fixed R3'], cs['uniform']; com = sorted(set(F) & set(U))
            print(f'  {"uniform / fixed R3":>31s} error: {fmt([U[s][0]/F[s][0] for s in com])}')
        if 'fixed R5' in cs:
            F3, F5 = cs['fixed R3'], cs['fixed R5']; E3, E5 = cs['expanding R3'], cs['expanding R5']
            print(f'  R5/R3 fixed error: {fmt([F5[s][0]/F3[s][0] for s in sorted(F3)])};  expanding error: '
                  f'{fmt([E5[s][0]/E3[s][0] for s in sorted(E3)])};  expanding dimension: {fmt([E5[s][1]/E3[s][1] for s in sorted(E3)])}')
        print(f'  matched accuracy ({1e3*TARGET} mEh), dimension | shots:')
        for name, v in sorted(cs.items()):
            pts = [(s, v[s][0], v[s][1]) for s in sorted(v)]
            print(f'    {name:16s} {cross(pts, "dim"):>22s} | {cross(pts, "shots")}')
    if hci:
        Hc = collections.defaultdict(list)
        for x in csv.DictReader(open(base + '_hci.csv')):
            Hc[x['system']].append((float(x['dim']), float(x['err']), x['seed'], float(x['eps'])))
        print('\n  HCI converged points (dim, mEh, eps):')
        for sy, pts in sorted(Hc.items()):
            for seed in sorted({p[2] for p in pts}):
                print(f'    {sy} {seed}: ' + '; '.join(f'{p[0]:.0f}, {1e3*p[1]:.3g}, {p[3]:.3g}'
                                                      for p in sorted(p for p in pts if p[2] == seed)))
        print('  Q-SENSE points NOT dominated (no HCI point with dim <= and error <=):')
        for (sy, name), v in sorted(C.items()):
            if name == 'UCJ-SQD':
                continue
            for s, (e, d, n) in sorted(v.items()):
                for seed in sorted({p[2] for p in Hc[sy]}):
                    pts = [p for p in Hc[sy] if p[2] == seed]
                    if not [p for p in pts if p[0] <= d and p[1] <= e]:
                        below = [p for p in pts if p[0] <= d]
                        b = min(below, key=lambda p: p[1]) if below else None
                        print(f'    {sy} {name} {s:.0e}: {1e3*e:.3f} mEh at {d:.0f}; best {seed}-HCI with <= dim: '
                              + (f'{1e3*b[1]:.3f} mEh at {b[0]:.0f}' if b else 'none')
                              + f'; lowest {seed}-HCI error tested {1e3*min(p[1] for p in pts):.3f} mEh')

for label, base in REPORTS.items():
    report(label, base)
report('Fe2S2 legacy angle rule (important_reruns)', LEGACY, hci=False)
