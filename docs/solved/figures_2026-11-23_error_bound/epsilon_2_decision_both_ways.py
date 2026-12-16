"""The epsilon_2 decision figure of a grid both ways, for the owner (handoff A.3): left, as the report draws it now (sqrt(epsilon_2) lines,
the rule epsilon = delta^2); right, with the bound's lines (the admission term c eps2^p of each level, horizontal, and the bound
E_adm + Q_gamma of each configuration at its b, dashed, beside the measured geometric mean). Error after the rotation against the
total shots of the run (mean over the seeds). Run's own estimate (arm B): what a run can compute without FCI."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, '.')
from sqdlab import plots  # noqa: E402
from sqdlab.error_bound_runs import SYSTEM_LABEL, admission_allowance, geometric_mean, select_core, with_predictions  # noqa: E402

out = Path(sys.argv[1])
system, gamma, arm, bound_name = sys.argv[2], float(sys.argv[3]), sys.argv[4], sys.argv[5]
names = {'fe2s2': 'fe2s2_10o_rounds_and_shots_decided_during_the_run_grid'}
table = pd.read_csv(out / f'{names.get(system, "n2_10o_rounds_and_shots_decided_during_the_run_grid")}_runs.csv', dtype={'system': str})
table['system'] = table['system'].map(lambda s: f'{float(s):.2f}' if s.replace('.', '', 1).isdigit() else s)
core = select_core(with_predictions(table[table['issue'].isna()] if 'issue' in table else table))
core = core[core.system == system]
constants = pd.read_csv(out / 'readout_admission_constants.csv', dtype={'system': str})
colors = {1e-6: '#D55E00', 1e-7: '#009E73', 1e-8: '#E69F00'}
markers = {'highest_scored_state_gets_b': 'o', 'lowest_scored_state_gets_b': 's'}
plots.set_font_scale(1.4) if hasattr(plots, 'set_font_scale') else None
fig, axes = plt.subplots(1, 2, figsize=(15, 6.2), sharey=True)
for k, ax in enumerate(axes):
    for (policy, eps2), group in core.groupby(['design', 'admission_threshold']):
        cells = group.groupby('b').agg(err=('err_after', geometric_mean), shots=('shots_run', 'mean'),
                                       bound=(f'P_{arm}_{bound_name}_{gamma:g}', geometric_mean)).reset_index()
        ax.plot(cells.shots, cells.err, color=colors[eps2], marker=markers[policy], lw=2, ms=7,
                label=f'$\\epsilon_2 = 10^{{{int(np.log10(eps2))}}}$ Ha$^2$; {"highest" if policy.startswith("highest") else "lowest"}-scored state gets $b$')
        if k == 1:
            ax.plot(cells.shots, cells.bound, color=colors[eps2], marker=markers[policy], mfc='none', ls='--', lw=1.2, ms=6)
    for eps2, color in colors.items():
        if k == 0:
            ax.axhline(np.sqrt(eps2), color=color, ls='--', lw=1.2)
            ax.annotate(f'$\\sqrt{{\\epsilon_2}}$ = {np.sqrt(eps2):.1e} Ha', (1.02, np.sqrt(eps2)), xycoords=('axes fraction', 'data'), color=color,
                        va='center', fontsize=10)
        else:
            floor = admission_allowance(constants, system, arm, eps2)
            ax.axhline(floor, color=color, ls=':', lw=1.5)
            ax.annotate(f'$c\\,\\epsilon_2^p$ = {floor:.1e} Ha', (1.02, floor), xycoords=('axes fraction', 'data'), color=color, va='center', fontsize=10)
    ax.axhline(1.6e-3, color='grey', ls=':', lw=1)
    ax.annotate('Chemical accuracy', (0.98, 1.6e-3), xycoords=('axes fraction', 'data'), ha='right', va='bottom', color='grey', fontsize=10)
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlabel('Total shots of the run (mean)')
    ax.set_title(('(a) now: the rule $\\epsilon = \\delta^2$' if k == 0 else
                  f'(b) the bound: admission term (dotted), $E_{{adm}} + Q_{{1-\\gamma}}$ at $\\gamma$ = {gamma:g} (dashed, open)'), fontsize=12)
axes[0].set_ylabel('Absolute energy error after the rotation (Ha)')
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc='lower center', ncol=3, fontsize=10, frameon=False)
fig.suptitle(f'{SYSTEM_LABEL.get(system, system)}: exact PT, $\\epsilon_1$ = 1e-6 Ha, lowest-scored at the high floor; geometric mean of the error over 7 seeds; '
             f'bound = the run\'s own estimate ({bound_name} bound)', fontsize=11)
fig.tight_layout(rect=(0, 0.1, 0.93, 0.95))
target = out / f'figure_both_ways_epsilon_2_{system}_{arm}_{bound_name}_{gamma:g}.png'
fig.savefig(target, dpi=130)
print(target)
