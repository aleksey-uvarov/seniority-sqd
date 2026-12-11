"""Energy error against dimension: SQuAD (headline) and HCI from one seed, with and without spin completion (owner, 2026-12-10).

PYTHONPATH=. .venv/bin/python -I experiments/determinant_set_comparison_2026-12-10/plot_hci_spin_completion_vs_squad.py
One figure, four panels: N2 (10o,10e) at 1.10, 1.50, 2.50 A and [2Fe-2S] (10e,10o). HCI seeds: the antiferromagnetic determinant for [2Fe-2S]
(as the benchmark's AF curve), the Hartree-Fock determinant for N2 (no AF seed exists there). Spin completion: every spatial pattern an HCI set
holds is filled with all its M_S = 0 spin assignments (exclusive_and_spin_completion_tables.py). SQuAD: mean +- 1 SD over the replicates, per round,
before the final orbital rotation.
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
import determinant_sets as ds                                 # noqa: E402
import exclusive_and_spin_completion_tables as tables         # noqa: E402
import manuscript_checks as mc                                # noqa: E402
from sqdlab.baselines import seed_thresholds                  # noqa: E402

MHA = 1e3
AXIS_LABEL, TICK, LEGEND = 13, 11, 11.5                      # legend <= .9 of the axis labels
SQUAD_COLOUR, PLAIN_COLOUR, COMPLETED_COLOUR = '#1F51FF', '#7f7f7f', '#CC79A7'
FE2S2_EXTRA_THRESHOLDS = [6e-5, 4e-5, 3e-5, 2.5e-5, 2e-5, 1.5e-5, 1e-5]         # cached by exclusive_and_spin_completion_tables.py
CHEMICAL_ACCURACY = 1.6                                       # mHa


def power(x: float) -> str:
    """1e-12 as 10^-12 (mathtext), 6e-5 as 6×10^-5."""
    mantissa, exponent = f'{x:.0e}'.split('e')
    return (f'{mantissa}×' if mantissa != '1' else '') + f'10$^{{{int(exponent)}}}$'


def squad_by_round(c: dict, geometry: str) -> pd.DataFrame:
    """Mean and SD over the replicates, per round, of the dimension and the error before rotation (rounds every replicate reached)."""
    metrics = pd.read_csv(next((cds.REPO / c['spec']['report'] / 'csv').glob('*round_metrics.csv')))
    runs = c['runs'][c['runs'].geometry == geometry].set_index('run')
    frame = metrics[metrics.run.isin(runs.index)].copy()
    frame['err'] = (frame.E0 - frame.run.map(runs.E_ref)) * MHA
    reached = frame.groupby('round').run.nunique()
    frame = frame[frame['round'].isin(reached[reached == len(runs)].index)]
    return frame.groupby('round').agg(dim=('cumulative_unique_dets', 'mean'), err=('err', 'mean'), sd=('err', 'std')).reset_index()


def hci_curves(c: dict, geometry: str, seed: str) -> tuple[pd.DataFrame, list[float]]:
    study, spec = c['study'], c['spec']
    dump = cds.REPO / study.systems[geometry].fcidump(spec['frame'])
    e_ref = c['runs'][c['runs'].geometry == geometry].E_ref.iloc[0]
    thresholds = seed_thresholds(c['settings'], seed) + (FE2S2_EXTRA_THRESHOLDS if c['name'] == 'fe2s2' else [])
    rows = []
    for eps in sorted(set(thresholds), reverse=True):
        h = ds.hci_set(dump, study.systems[geometry], c['settings'], seed, eps, c['cache'])
        completed = tables.spin_completion(h['keys'])
        rows.append(dict(eps=eps, dim=len(h['keys']), err=(ds.span_energy(dump, h['keys'], cds.NELEC) - e_ref) * MHA,
                         dim_completed=len(completed), err_completed=(ds.span_energy(dump, completed, cds.NELEC) - e_ref) * MHA))
        print(f'{c["name"]} {geometry} eps {eps:g}: {rows[-1]}', flush=True)
    return pd.DataFrame(rows), sorted(set(thresholds))


def panel(ax, c: dict, geometry: str, title: str) -> None:
    seed = 'af' if c['name'] == 'fe2s2' else 'hf'
    n_replicates = int((c['runs'].geometry == geometry).sum())
    squad = squad_by_round(c, geometry)
    hci, thresholds = hci_curves(c, geometry, seed)
    seed_name = 'antiferromagnetic (AF)' if seed == 'af' else 'Hartree–Fock (HF)'
    ax.errorbar(squad.dim, squad.err, yerr=np.minimum(squad.sd, squad.err * 0.999), color=SQUAD_COLOUR, marker='o', ms=6, lw=1.4, elinewidth=1.2, capsize=0,
                ecolor=SQUAD_COLOUR + '8c', label=f'SQuAD: PT, b = {power(c["spec"]["b"])}, ε$_1$ = {power(c["spec"]["eps1"])} Ha, ε$_2$ = {power(1e-3)} Ha;\n    mean ± 1 SD of {n_replicates} replicates, before rotation')
    ax.plot(hci.dim, hci.err, color=PLAIN_COLOUR, marker='P', ms=7, lw=1.4, label=f'HCI, {seed_name} seed, ε ∈ [{power(min(thresholds))}, {power(max(thresholds))}] Ha')
    ax.plot(hci.dim_completed, hci.err_completed, color=COMPLETED_COLOUR, marker='X', ms=7, lw=1.4,
            label='HCI + spin completion, same sets and ε\n    (all M$_S$=0 spin assignments of every spatial pattern)')
    ax.axhline(CHEMICAL_ACCURACY, color='k', lw=0.8, ls=':')
    ax.text(0.99, CHEMICAL_ACCURACY * 1.12, 'Chemical accuracy', transform=ax.get_yaxis_transform(), ha='right', va='bottom', fontsize=TICK)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_title(title, fontsize=AXIS_LABEL + 1)
    ax.tick_params(labelsize=TICK)
    ax.grid(alpha=0.25, which='both', lw=0.4)
    ax.legend(fontsize=LEGEND, loc='lower left', framealpha=0.9, handlelength=1.8)


def main() -> None:
    n2, fe = mc.context('n2_10o'), mc.context('fe2s2')
    fig, axes = plt.subplots(2, 2, figsize=(14, 11))
    for ax, (c, geometry, title) in zip(axes.flat, [(n2, '1.10', 'N$_2$ (10o,10e), 1.10 Å'), (n2, '1.50', 'N$_2$ (10o,10e), 1.50 Å'),
                                                     (n2, '2.50', 'N$_2$ (10o,10e), 2.50 Å'), (fe, 'fe2s2', '[2Fe-2S] (10e,10o)')]):
        panel(ax, c, geometry, title)
    for ax in axes[1]:
        ax.set_xlabel('Subspace dimension (determinants)', fontsize=AXIS_LABEL)
    for ax in axes[:, 0]:
        ax.set_ylabel('Energy error (mHa)', fontsize=AXIS_LABEL)
    fig.tight_layout()
    out = HERE / 'figures'
    out.mkdir(exist_ok=True)
    for suffix in ('png', 'pdf'):
        fig.savefig(out / f'hci_with_and_without_spin_completion_vs_squad_error_vs_dimension.{suffix}', dpi=160)
    print('written', out)


if __name__ == '__main__':
    main()
