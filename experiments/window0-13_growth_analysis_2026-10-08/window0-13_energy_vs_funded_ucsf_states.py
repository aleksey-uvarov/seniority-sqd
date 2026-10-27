"""Window 0-13: energy error against the number of UCSF states that have received shots (descriptive, one replicate).

Per geometry, budget and arm of studies/n2_14o_window0-13_growth.toml (exact PT without amplitude access, R = 3, even split; growth from {0} at
1.10 and 1.50 A and from {0, 2, 4} at 2.50 A, sector step 4, against all sectors from round 1): after each round, the number of UCSF states with
nonzero cumulative shots (the run's round history) and the error of that round's intermediate diagonalization E0 (report csv round_metrics.csv),
minus the FCI reference E_ref of the raw results. The final reported error (after spin completion and the analytical rotation) is drawn as an open
star at the last round's count. Without growth the even round 1 funds every state, so that arm sits at the total state count in every round.
Reads results/n2_14o/window0-13_growth and the round histories it points to; writes window0-13_energy_vs_funded_ucsf_states.{csv,png,pdf} next to
this script. Run from the repository root.
"""
import glob
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

OUT = Path(__file__).resolve().parent
REPORT = Path('results/n2_14o/window0-13_growth')
SHOTS = [100000, 1000000, 10000000]
CHEMICAL_ACCURACY_MHA = 1.6
SHOTS_COLOURS = dict(zip(SHOTS, plt.cm.Blues([0.45, 0.7, 0.95])))
ARM_STYLES = {True: ('Sector growth', '-', 'o'), False: ('All sectors from round 1', '--', 's')}

rounds = pd.read_csv(REPORT / 'csv/round_metrics.csv')
rounds = rounds[(rounds.method == 'en') & (rounds.amp_access == False) & rounds.shots.isin(SHOTS)]  # noqa: E712
funded_states = pd.concat([
    pd.read_csv(path).groupby('round').shots_cumulative.agg(funded_ucsf_states=lambda s: int((s > 0).sum()), total_ucsf_states='size')
    .reset_index().assign(history_file=path) for path in rounds.history_file.unique()], ignore_index=True)
rounds = rounds.merge(funded_states, on=['history_file', 'round'], validate='one_to_one')

raw = pd.concat([pd.read_csv(path) for path in glob.glob(str(REPORT / 'raw/*window0-13_growth*.csv'))], ignore_index=True)
raw = raw[(raw.method == 'en') & (raw.amp_access == False) & (raw.pp_rot == 'analytical_max20') & raw.shots.isin(SHOTS)]  # noqa: E712
raw['gradual_sector_growth'] = raw.gradual_sector_growth.fillna(False).astype(bool)
final = raw.drop_duplicates(['system', 'gradual_sector_growth', 'shots'])[['system', 'gradual_sector_growth', 'shots', 'E_ref', 'err']]
rounds['gradual_sector_growth'] = rounds.gradual_sector_growth.fillna(False).astype(bool)
rounds = rounds.merge(final, on=['system', 'gradual_sector_growth', 'shots'], validate='many_to_one')
rounds['round_error_mha'] = (rounds.E0 - rounds.E_ref) * 1e3
rounds['final_error_mha'] = rounds.err * 1e3
rounds[['system', 'gradual_sector_growth', 'initial_sectors', 'shots', 'round', 'funded_ucsf_states', 'total_ucsf_states', 'n_active', 'E0', 'E_ref',
        'round_error_mha', 'final_error_mha']].sort_values(['system', 'gradual_sector_growth', 'shots', 'round']).to_csv(
    OUT / 'window0-13_energy_vs_funded_ucsf_states.csv', index=False)

systems = sorted(rounds.system.unique())
fig, axes = plt.subplots(1, len(systems), figsize=(4.2 * len(systems), 3.8), sharex=True, sharey=True)
for ax, system in zip(axes, systems):
    for (growth, shots), run in rounds[rounds.system == system].groupby(['gradual_sector_growth', 'shots']):
        label, linestyle, marker = ARM_STYLES[growth]
        run = run.sort_values('round')
        colour = SHOTS_COLOURS[shots]
        ax.plot(run.funded_ucsf_states, run.round_error_mha, linestyle=linestyle, marker=marker, color=colour, lw=1.5, ms=6)
        last = run.iloc[-1]
        ax.plot(last.funded_ucsf_states, last.final_error_mha, marker='*', ms=11, mfc='none', mec=colour, mew=1.3, linestyle='none')
    ax.axhline(CHEMICAL_ACCURACY_MHA, color='0.5', lw=1, ls=':')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_title(f'N$_2$ {float(system):.2f} Å ({rounds[rounds.system == system].total_ucsf_states.iloc[0]} UCSF states)')
    ax.set_xlabel('UCSF states with nonzero budget')
    ax.grid(alpha=0.25, which='major')
axes[0].set_ylabel('Energy error (mHa)')

handles = [plt.Line2D([], [], color=SHOTS_COLOURS[s], lw=2, label=f'{s:.0e} shots'.replace('e+0', 'e')) for s in SHOTS]
handles += [plt.Line2D([], [], color='0.3', linestyle=ls, marker=m, label=label) for label, ls, m in ARM_STYLES.values()]
handles += [plt.Line2D([], [], color='0.3', marker='*', ms=11, mfc='none', linestyle='none', label='Final (spin completion + rotation)'),
            plt.Line2D([], [], color='0.5', lw=1, ls=':', label='Chemical accuracy')]
fig.legend(handles=handles, loc='lower center', ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.12, 1, 1))
for ext in ('png', 'pdf'):
    fig.savefig(OUT / f'window0-13_energy_vs_funded_ucsf_states.{ext}', dpi=200, bbox_inches='tight')
