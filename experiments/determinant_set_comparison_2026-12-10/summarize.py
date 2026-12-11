"""Tables of the determinant-set comparison, from the pairs.csv / weights.csv that compare_determinant_sets.py wrote per system.

.venv/bin/python -I experiments/determinant_set_comparison_2026-12-10/summarize.py   -> summary.txt
Every number is a mean over the replicates listed in `n` (UCJ-SQD and SQuAD replicate k share only a label); `share a in b` is the fraction
of a's determinants that b also holds, `jaccard` is |a and b| / |a or b|.
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
SYSTEMS = ['n2_10o', 'fe2s2', 'n2_14o']
pd.set_option('display.width', 250, 'display.max_columns', 40, 'display.max_rows', 500, 'display.float_format', '{:.3g}'.format)


def read(name: str) -> pd.DataFrame:
    return pd.concat([pd.read_csv(HERE / system / name) for system in SYSTEMS if (HERE / system / name).exists()], ignore_index=True)


def overlap_table(frame: pd.DataFrame, keys: list[str], first: str, second: str) -> pd.DataFrame:
    table = frame.groupby(keys).agg(n=('replicate', 'nunique'), size_a=('size_first', 'mean'), size_b=('size_second', 'mean'), share_a_in_b=('share_of_first_in_second', 'mean'),
                                    share_b_in_a=('share_of_second_in_first', 'mean'), jaccard=('jaccard', 'mean'), jaccard_sd=('jaccard', 'std'))
    return table.rename(columns={'size_a': f'size {first}', 'size_b': f'size {second}', 'share_a_in_b': f'share {first} in {second}', 'share_b_in_a': f'share {second} in {first}'})


def main() -> None:
    pairs, weights, coverage = read('pairs.csv'), read('weights.csv'), read('coverage.csv')
    pairs['second_kind'] = pairs.second_detail.str.extract(r'\((.*)\)')[0].fillna('')
    out = ['COVERAGE (replicates present / listed)', coverage.groupby(['system', 'geometry', 'method']).present.agg(['sum', 'count']).to_string(), '']
    squad_hci = pairs[(pairs['first'] == 'squad') & (pairs.second == 'hci')]
    out += ['SQuAD final bag against HCI', overlap_table(squad_hci, ['system', 'geometry', 'second_kind'], 'SQuAD', 'HCI').to_string(), '']
    floor = pairs[(pairs['first'] == 'squad') & (pairs.second == 'squad')]
    out += ['SQuAD replicate k against replicate k+1 (what two draws of the same method share)', overlap_table(floor, ['system', 'geometry'], 'SQuAD k', 'SQuAD k+1').to_string(), '']
    ucj = pairs[pairs['first'] == 'ucj'].copy()
    ucj['space'] = ucj.first_detail.str.split(';').str[0]
    ucj['budget'] = ucj.first_detail.str.split('; ').str[1]
    for second, label in (('hci', 'UCJ-SQD against HCI at the nearest dimension (same frame)'), ('squad', 'UCJ-SQD against SQuAD at the round of the nearest dimension')):
        part = ucj[(ucj.second == second) & (ucj.second_kind.isin(['nearest_dimension', 'nearest dimension']))]
        keys = ['system', 'geometry', 'space', 'budget'] + (['same_frame'] if second == 'squad' else [])
        out += [label, overlap_table(part, keys, 'UCJ', second.upper() if second == 'hci' else 'SQuAD').to_string(), '']
    squad_weight = weights[weights.method == 'squad'].groupby(['system', 'geometry']).agg(n=('replicate', 'nunique'), size=('size', 'mean'), reference=('reference', 'first'),
                                                                                         missing_weight=('captured_weight', lambda w: 1 - w.mean()))
    out += ['Weight of the reference state (exact; tightest HCI at 14 orbitals) that each SQuAD bag cannot represent: 1 - sum of c_i^2 over the bag', squad_weight.to_string(), '']
    hci_weight = weights[weights.method == 'hci'].assign(missing_weight=lambda d: 1 - d.captured_weight)
    out += ['HCI: dimension and the same missing weight, per threshold', hci_weight[['system', 'geometry', 'frame', 'detail', 'size', 'missing_weight']].to_string(index=False), '']
    ucj_weight = weights[weights.method == 'ucj'].assign(missing_weight=lambda d: 1 - d.captured_weight)
    ucj_weight = ucj_weight.groupby(['system', 'geometry', 'space', 'detail']).agg(n=('replicate', 'nunique'), size=('size', 'mean'), missing_weight=('missing_weight', 'mean'))
    out += ['UCJ-SQD: mean dimension and missing weight, per space and budget', ucj_weight.to_string(), '']
    (HERE / 'summary.txt').write_text('\n'.join(out))
    print('\n'.join(out))


if __name__ == '__main__':
    main()
