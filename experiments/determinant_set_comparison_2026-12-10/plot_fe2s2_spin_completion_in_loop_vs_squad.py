"""[2Fe-2S] (10e,10o): energy error against dimension for SQuAD, plain HCI and HCI completed in the loop (post-hoc completion left out, owner 2026-12-11) (owner, 2026-12-11).

PYTHONPATH=. .venv/bin/python -I experiments/determinant_set_comparison_2026-12-10/plot_fe2s2_spin_completion_post_hoc_vs_in_loop.py
All HCI curves: AF seed, the same thresholds, lowest root of any spin (no singlet enforcement). In loop: in_loop_spin_completion_check.in_loop.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]
import compare_determinant_sets as cds                       # noqa: E402
import in_loop_spin_completion_check as check                 # noqa: E402
import manuscript_checks as mc                                # noqa: E402
import plot_hci_spin_completion_vs_squad as base              # noqa: E402

AXIS_LABEL, TICK, LEGEND = 14, 12, 12.3                      # legend <= .9 of the axis labels
SMALLEST_EPSILON = 5e-5                                       # Ha, owner 2026-12-11: the HCI curves stop here
SQUAD, PLAIN, IN_LOOP = '#1F51FF', '#7f7f7f', '#00838F'


def main() -> None:
    c = mc.context('fe2s2')
    geometry = 'fe2s2'
    e_ref = c['runs'].E_ref.iloc[0]
    dump = cds.REPO / c['study'].systems[geometry].fcidump(c['spec']['frame'])
    thresholds = sorted({eps for eps in check.seed_thresholds(c['settings'], 'af') + check.tables_extra if eps >= SMALLEST_EPSILON})
    hci = pd.DataFrame([dict(eps=eps, dim=(h := check.ds.hci_set(dump, c['study'].systems[geometry], c['settings'], 'af', eps, c['cache']))['dim'],
                             err=(check.ds.span_energy(dump, h['keys'], cds.NELEC) - e_ref) * base.MHA) for eps in reversed(thresholds)])
    loop = pd.DataFrame([dict(eps=eps, **{k: v for k, v in check.in_loop(c, geometry, 'af', eps, 'in_loop').items() if k != 'keys'}) for eps in hci.eps])
    loop['err'] = (loop.energy - e_ref) * base.MHA
    squad = base.squad_by_round(c, geometry)
    low, high = base.power(min(thresholds)), base.power(max(thresholds))
    fig, ax = plt.subplots(figsize=(8.5, 7))
    ax.errorbar(squad.dim, squad.err, yerr=np.minimum(squad.sd, squad.err * 0.999), color=SQUAD, marker='o', ms=6, lw=1.4, elinewidth=1.2, ecolor=SQUAD + '8c',
                label=f'SQuAD: PT, b = {base.power(c["spec"]["b"])}, ε$_1$ = {base.power(c["spec"]["eps1"])} Ha,\n    ε$_2$ = {base.power(1e-3)} Ha; mean ± 1 SD of {len(c["runs"])} replicates, before rotation')
    ax.plot(hci.dim, hci.err, color=PLAIN, marker='P', ms=7, lw=1.4, label=f'HCI, AF seed, ε ∈ [{low}, {high}] Ha')
    ax.plot(loop.dim, loop.err, color=IN_LOOP, marker='s', ms=6, lw=1.4,
            label='HCI + spin completion after every iteration,\n    same seed and ε, lowest root of any spin')
    ax.axhline(base.CHEMICAL_ACCURACY, color='k', lw=0.8, ls=':')
    ax.text(0.99, base.CHEMICAL_ACCURACY * 1.12, 'Chemical accuracy', transform=ax.get_yaxis_transform(), ha='right', va='bottom', fontsize=TICK)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Subspace dimension (determinants)', fontsize=AXIS_LABEL)
    ax.set_ylabel('Energy error (mHa)', fontsize=AXIS_LABEL)
    ax.set_title('[2Fe-2S] (10e,10o)', fontsize=AXIS_LABEL + 1)
    ax.tick_params(labelsize=TICK)
    ax.grid(alpha=0.25, which='both', lw=0.4)
    ax.legend(fontsize=LEGEND, loc='lower left', framealpha=0.9, handlelength=1.8)
    fig.tight_layout()
    out = HERE / 'figures'
    for suffix in ('png', 'pdf'):
        fig.savefig(out / f'fe2s2_hci_in_loop_spin_completion_vs_squad_error_vs_dimension.{suffix}', dpi=160)
    print('written', out)


if __name__ == '__main__':
    main()
