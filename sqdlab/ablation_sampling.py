"""Ablation dimensions and distinct draws, kept separate from spin completion.

Only reads retained results. No states are rebuilt and no samples are redrawn.
The UCSF supports in these studies are disjoint spatial-occupation sectors, so
the sum of their cumulative seen_count is the number of distinct sampled SDs.
new_this_round is unsuitable: a newly drawn SD can already be in the completed bag.
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd

from . import benchmark_after_every_round as rounds, benchmark_curves, plots
from .config import Study
from .extension_points import figure_family, table_family
from .figures_policies_after_every_round import arm_curve
from .figures_shared import emit, Made
from .layout import REPO_ROOT
from .store import read

UCJ = 'ucj_sqd_pooled_alpha_and_beta_strings'
SD_COUNT_LABEL = 'Number of SDs'
SHORT_NAMES = {'headline': 'Full', 'uniform_shots_over_active_states': 'Uniform shots',
               'flat_draws_with_adaptive_admission': 'Flat draws', 'fixed_sectors': 'Fixed sectors',
               'uniform': 'Fixed + uniform', UCJ: 'UCJ-SQD'}
IDEAL_SAMPLE_NOTE = ('The dashed grey U=N reference means one new distinct sampled SD per shot. '
                     'It bounds raw sampled counts U, not the admitted dimension D, which can grow through completion. '
                     'The reference is shown only inside the data frame; it does not expand the SD axis to the shot budget.')


def one_distinct_per_shot(ax) -> None:
    """Draw y=x inside the existing frame, preserving both data limits."""
    xlim, ylim = ax.get_xlim(), ax.get_ylim()
    low, high = max(xlim[0], ylim[0]), min(xlim[1], ylim[1])
    # A two-vertex path becomes a misleading straight segment on mixed axes.
    # Sample the identity densely so y=N is curved correctly on a semilog view.
    values = (np.geomspace(low, high, 256) if ax.get_xscale() == 'log' or ax.get_yscale() == 'log'
              else np.linspace(low, high, 256)) if high > low else []
    ax.plot(values, values, color='0.45', ls='--', lw=1.1, zorder=1,
            label='One new sampled SD per shot ($U=N$)')
    ax.set(xlim=xlim, ylim=ylim)


def ablation_blocks(study: Study) -> list[dict]:
    """The method ablations, once each (the baseline-expanded twin is redundant)."""
    return [b for b in rounds.policy_blocks(study)
            if b.get('folder', 'ablations') == 'ablations' and b['name'].startswith('ablation_of_the_method_')
            and not b['name'].startswith('ablation_of_the_method_with_baselines_')]


def draw_counts(history: pd.DataFrame) -> pd.DataFrame:
    """Cumulative distinct raw draws and actual shots per round, before completion."""
    values = history[['seen_count', 'shots_cumulative']]
    if values.isna().any().any() or (values < 0).any().any() or (values % 1 != 0).any().any():
        raise ValueError('Missing, negative or fractional raw sampling counts')
    if history.duplicated(['round', 'uid']).any():
        raise ValueError('Duplicate state in a sampling history round')
    counts = history.groupby('round', sort=True).agg(sampled=('seen_count', 'sum'), shots=('shots_cumulative', 'sum'))
    if counts.isna().any().any() or (counts < 0).any().any() or (counts.diff().dropna() < 0).any().any():
        raise ValueError('Non-cumulative sampling counts')
    if (counts.sampled > counts.shots).any():
        raise ValueError('More distinct samples than shots')
    return counts.reset_index()


def uniform_shots(row: pd.Series) -> tuple[float, str]:
    """Actual allocated shots, including integer truncation of a fixed-N uniform run."""
    sample = row.get('sample_jsonl')
    if pd.isna(sample):
        return np.nan, 'missing sample record for actual shot allocation'
    files = list((REPO_ROOT / str(sample)).parent.glob(f'shot_allocation_*_shots{int(row.shots)}_uniform.txt'))
    if len(files) != 1:
        return np.nan, 'missing or ambiguous uniform shot allocation'
    lines = files[0].read_text().splitlines()
    total = sum(int(line.split()[-1]) for line in lines if line.startswith('ucsf_'))
    declared = [int(line.split()[-1]) for line in lines if line.startswith('TOTAL')]
    if declared != [total]:
        raise ValueError(f'{files[0]}: allocation does not sum to TOTAL')
    return float(total), ''


def ucj_points(study: Study) -> pd.DataFrame:
    """One pooled-string UCJ-SQD run per budget/seed; SDs_pre_split are raw distinct draws."""
    source = benchmark_curves.declared(study).get(UCJ)
    if source is None:
        return pd.DataFrame()
    table = benchmark_curves.read_baseline_runs(source)
    if table is None:
        return pd.DataFrame()
    rows = benchmark_curves.baseline_rows(table, UCJ, study)
    rows = rows[rows.system.astype(str).isin(study.systems)
                & (rows.shots >= benchmark_curves.smallest_shots(study).get(UCJ, 0))]
    points = []
    for filename, group in rows.groupby('source_file', sort=False):
        path = REPO_ROOT / filename
        raw = pd.read_csv(path) if path.exists() else pd.DataFrame()
        for _, row in group.iterrows():
            matches = raw
            if len(raw):
                matches = raw[(raw.shots == row.shots) & (raw.reps == row.ucj_repetitions) & (raw.seed == row.seed)]
                for column in ('split_spins', 'pool_alpha_and_beta_strings'):
                    matches = matches[benchmark_curves._is_true(matches[column])]
                matches = matches[matches.status == 'success']
            sampled = float(matches.iloc[0].SDs_pre_split) if len(matches) == 1 else np.nan
            if len(matches) == 1 and float(matches.iloc[0].SDs_final) != row.dim:
                raise ValueError(f'{filename}: UCJ dimension differs from baseline table')
            points.append(dict(system=str(row.system), arm=UCJ, label=benchmark_curves.KIND_NAMES[UCJ],
                               frame=row.frame, seed=row.seed, point=row.shots, round=np.nan, shots=row.shots,
                               sampled=sampled, dimension=row.dim, final=True, source=filename,
                               issue='' if np.isfinite(sampled) else 'missing or ambiguous UCJ source row'))
    return pd.DataFrame(points)


def sampling_points(study: Study, data: pd.DataFrame, output: Path, block: dict) -> pd.DataFrame:
    """Per-seed points for all existing arms and UCJ, with missing evidence explicit."""
    runs = pd.concat([read(output, 'factorial_runs'), read(output, 'factorial_extension_runs')], ignore_index=True)
    links, histories, metrics = read(output, 'round_run_links'), read(output, 'round_runs'), read(output, 'round_metrics')
    points = []
    for k, arm in enumerate(block['arms']):
        selected = rounds.arm_runs(runs, arm, study, data)
        key = arm.get('role', str(k))
        if arm.get('fixed_total_shots'):
            for _, row in selected.iterrows():
                shots, issue = uniform_shots(row)
                points.append(dict(system=str(row.system), arm=key, label=arm['label'], seed=row.seed,
                                   frame=row.frame,
                                   point=row.shots, round=np.nan, shots=shots, sampled=row.dim_sampled,
                                   dimension=row.dim, final=True, source=str(row.sample_jsonl), issue=issue))
            continue
        if selected.empty:
            continue
        linked = selected.merge(links[['jsonl', 'line', 'run']], on=['jsonl', 'line'], validate='one_to_one')
        if len(linked) != len(selected):
            raise ValueError(f'{key}: selected ablation runs lack round links')
        linked = linked.merge(histories[['run', 'history_file']], on='run', validate='one_to_one')
        for _, row in linked.iterrows():
            path = REPO_ROOT / row.history_file
            bag = metrics[metrics.run == row.run].sort_values('round')
            if bag.empty:
                raise ValueError(f'{path}: no round metrics')
            if float(bag.cumulative_unique_dets.iloc[-1]) != float(row.dim):
                raise ValueError(f'{path}: final round dimension differs from final solve')
            counts = draw_counts(pd.read_csv(path)) if path.exists() else pd.DataFrame(columns=['round', 'sampled', 'shots'])
            bag = bag.merge(counts, on='round', how='left', validate='one_to_one')
            if path.exists() and (bag.shots.isna().any() or not np.array_equal(bag.shots, bag.shots_cumulative)):
                raise ValueError(f'{path}: history shots differ from report metrics')
            export = path.with_name(path.name.replace('round_history_', 'round_psi0_', 1)).with_suffix('.npz')
            if path.exists() and export.exists():
                with np.load(export) as state:
                    raw_count = int((state['first_drawn_round'] > 0).sum())
                if raw_count != int(bag.sampled.iloc[-1]):
                    raise ValueError(f'{export}: distinct drawn counts differ from history')
            for _, value in bag.iterrows():
                points.append(dict(system=str(row.system), arm=key, label=arm['label'], seed=row.seed,
                                   frame=row.frame,
                                   point=value['round'], round=value['round'], shots=value.shots_cumulative,
                                   sampled=value.sampled, dimension=value.cumulative_unique_dets,
                                   final=value['round'] == bag['round'].max(), source=str(row.history_file),
                                   issue='' if pd.notna(value.sampled) else 'missing raw draw history'))
    baseline = ucj_points(study)
    frame = pd.concat([pd.DataFrame(points), baseline], ignore_index=True)
    if frame.empty:
        return frame
    if ((frame.sampled > frame.shots) | (frame.sampled > frame.dimension)).any():
        raise ValueError('Distinct sampled SDs exceed shots or admitted dimension')
    frame['distinct_fraction'] = frame.sampled / frame.shots
    frame['repeat_fraction'] = 1 - frame.distinct_fraction
    frame['added'] = frame.dimension - frame.sampled
    return frame


def point_means(points: pd.DataFrame) -> pd.DataFrame:
    """Means through rounds, carrying stopped seeds forward as in the energy plots."""
    parts = []
    for _, group in points.groupby(['system', 'arm'], sort=False):
        if group['round'].notna().all():
            last = group.groupby('seed')['round'].max()
            indexed = group.set_index(['seed', 'round'])
            group = pd.concat([indexed.loc[[(seed, min(r, end)) for seed, end in last.items()]].reset_index().assign(point=r)
                               for r in range(1, int(last.max()) + 1)], ignore_index=True)
        parts.append(group)
    values = pd.concat(parts, ignore_index=True)
    keys = ['system', 'arm', 'point']
    result = values.groupby(keys, sort=False).agg(seeds=('seed', 'nunique'), label=('label', 'first'))
    for col in ('shots', 'sampled', 'dimension', 'distinct_fraction', 'repeat_fraction'):
        groups = values.groupby(keys, sort=False)[col]
        result[col] = groups.mean()
        result[col + '_sd'] = groups.std(ddof=1)
        # A missing seed's evidence must not become a mean over fewer seeds.
        result.loc[groups.count() != result.seeds, [col, col + '_sd']] = np.nan
    return result.reset_index()


def sampled_and_admitted_figure(study: Study, output: Path, block: dict, means: pd.DataFrame,
                               styles: dict, *, scale: str = 'log_shots_linear_sds') -> Made:
    """Raw draws dotted, admitted SDs solid; log-shots/linear-SDs or log-log."""
    scales = {'log_shots_linear_sds': ('log', 'linear'), 'loglog': ('log', 'log')}
    xscale, yscale = scales[scale]
    systems = [s for s in study.systems if s in set(means.system)]
    fig, axes = plots.grid(1, len(systems), panel=(5.0, 4.8), sharey=False)
    for j, system in enumerate(systems):
        ax = axes[0, j]
        here = means[means.system == system]
        for arm, group in here.groupby('arm', sort=False):
            color, marker, _ = styles[arm]
            group = group.sort_values('point')
            for quantity, linestyle, hollow in [('dimension', '-', False), ('sampled', ':', True)]:
                ax.plot(group.shots, group[quantity], color=color, marker=marker, ls=linestyle,
                        lw=1.2, markersize=plots.MARKER_SIZE, markerfacecolor='none' if hollow else color,
                        label=group.label.iloc[0] if quantity == 'dimension' else '_nolegend_')
                ax.errorbar(group.shots, group[quantity], xerr=group.shots_sd.fillna(0),
                            yerr=group[quantity + '_sd'].fillna(0), fmt='none', color=color,
                            elinewidth=.6, capsize=0, alpha=.3)
        if j == 0:
            ax.plot([], [], color='0.4', ls='-', label='Solid: admitted SDs')
            ax.plot([], [], color='0.4', ls=':', label='Dotted: distinct sampled SDs')
        ax.set(xscale=xscale, yscale=yscale, xlabel='Actual shots drawn', ylabel=SD_COUNT_LABEL if j == 0 else '')
        if yscale == 'linear':
            ax.set_ylim(0, float((here.dimension + here.dimension_sd.fillna(0)).max()) * 1.05)
            ax.ticklabel_format(axis='y', style='sci', scilimits=(0, 0), useMathText=True)
        one_distinct_per_shot(ax)
        ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
    plots.legend_below(fig, axes, columns=block.get('legend_columns', 2))
    scale_text = {'log_shots_linear_sds': 'shots logarithmic and SD counts linear from zero',
                  'loglog': 'both axes logarithmic'}[scale]
    caption = (f'Sampled and admitted determinants against actual shots, {scale_text}. '
               'Each method has the same colour and marker for its two curves: dotted, open markers for distinct sampled SDs U; '
               'solid, filled markers for the admitted dimension D. SQuAD\'s D includes spin completion; UCJ-SQD\'s D includes '
               'the pooled alpha/beta string product. U counts only determinants actually drawn, deduplicated over all shots and rounds. '
               'D-U counts admitted SDs that have never been drawn; a completed SD later drawn is then included in U. '
               'Arithmetic means with one-standard-deviation bars over seeds; stopped adaptive runs keep their last point. '
               'Fixed-budget and UCJ curves connect separate runs. Full shot ranges are retained. '
               + IDEAL_SAMPLE_NOTE)
    return emit(fig, output, f'ablations/{block["name"]}_sampled_and_admitted_vs_shots_{scale}', caption,
                result=False, notes=(f'Setting: {block["title"]}',), plain_titles=True, box=False)


@figure_family(position=186)
def ablation_sampling_figures(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """Dimension and raw-distinct yield against actual shots, every ablation arm plus UCJ."""
    made = []
    for block in ablation_blocks(study):
        points = sampling_points(study, data, output, block)
        if points.empty:
            continue
        (output / 'csv').mkdir(parents=True, exist_ok=True)
        points.to_csv(output / 'csv' / f'{block["name"]}_sampling_by_run.csv', index=False)
        means = point_means(points)
        means.to_csv(output / 'csv' / f'{block["name"]}_sampling_means.csv', index=False)
        made.extend(sampling_figures_from_means(study, output, block, means))
    return made


def sampling_figures_from_means(study: Study, output: Path, block: dict, means: pd.DataFrame) -> list[Made]:
    """Draw every sampling view from the same saved means, without revisiting raw results."""
    made = []
    styles = {arm.get('role', str(k)): arm_curve(float(k), arm, study, k)[2:] for k, arm in enumerate(block['arms'])}
    styles[UCJ] = benchmark_curves.STYLES[UCJ]
    for scale in ('log_shots_linear_sds', 'loglog'):
        made.append(sampled_and_admitted_figure(study, output, block, means, styles, scale=scale))
    return made


@table_family('ablation_sampling', position=35)
def ablation_sampling_tables(study: Study, data: pd.DataFrame, output: Path, out) -> list[str]:
    """Definitions and final-run repetition statistics; ratios computed per seed first."""
    from .tables import write
    blocks = ablation_blocks(study)
    if not blocks:
        return []
    definitions = pd.DataFrame([
        (r'$N$', 'Actual shots drawn, summed over rounds; includes repeated outcomes.'),
        (r'$U$', 'Distinct sampled SDs: raw outcomes deduplicated over shots and rounds.'),
        (r'$D$', 'Admitted SDs: dimension of the diagonalized determinant subspace.'),
        (r'$U/N$', 'Distinct-sample fraction (sampling yield); larger means fewer repetitions.'),
        (r'$1-U/N$', 'Sample repetition: fraction of draws that repeat an earlier outcome.'),
        (r'$D-U$', 'Unobserved admitted SDs added by spin completion or string-product expansion.'),
    ], columns=['Quantity', 'Definition'])
    caption = ('Sample repetition and determinant-count definitions. SD means Slater determinant. SQuAD admits spin partners; '
               'UCJ-SQD admits a pooled alpha/beta string product. Such added SDs are not sampled unless actually drawn. '
               'D/N is not a sampling yield and can exceed one. Sector admission selects prepared states, distinct from admitting SDs to the solve.')
    made = write(out, 'ablation_sampling_definitions', definitions, caption, raw=True, result=False, long=False)
    for name in made:
        path = out.path / f'{name}.tex'
        path.write_text(path.read_text().replace(r'\begin{tabular}{ll}', r'\begin{tabular}{lp{0.72\linewidth}}')
                        .replace(r'\begin{table}', r'\begin{table}[!ht]'))
    for block in blocks:
        points = sampling_points(study, data, output, block)
        if points.empty:
            continue
        final = points[points.final].copy()
        # One endpoint per adaptive arm, one row per budget for fixed-budget arms.
        final.loc[final['round'].notna(), 'point'] = 0
        means = point_means(final.assign(round=np.nan))
        rows = []
        for _, r in means.iterrows():
            count = lambda c: '--' if pd.isna(r[c]) else f'{r[c]:.4g}'
            rows.append({'System': r.system, 'Arm': SHORT_NAMES.get(r.arm, r.label), 'Seeds': int(r.seeds),
                         '$N$': count('shots'), '$U$': count('sampled'), '$D$': count('dimension'),
                         '$U/N$': count('distinct_fraction'),
                         '$1-U/N$': '--' if pd.isna(r.repeat_fraction) else f'{r.repeat_fraction:.8f}'})
        table = pd.DataFrame(rows)
        made += write(out, block['name'] + '_sample_repetition', table,
                      'Sample repetition at each adaptive run\'s final round and at every fixed shot budget. '
                      'Arithmetic means over seeds; ratios are computed per run before averaging. N is actual shots, U distinct sampled '
                      'SDs, D admitted SDs. Adaptive endpoints may have different shot counts and stopping rounds. '
                      'Full: adaptive admission and allocation; uniform shots: adaptive admission, uniform allocation; flat draws: '
                      'uniform sampling within each sector; fixed sectors: adaptive allocation; fixed + uniform: neither adaptive step. '
                      'Missing evidence is shown as --; exact per-seed counts and source paths are in the sampling CSV.', raw=True, result=False)
    # Leave room for LaTeX's caption label beside the existing boxed caption.
    for name in made:
        path = out.path / f'{name}.tex'
        path.write_text(path.read_text().replace(r'\parbox[t]{\linewidth}',
                                                r'\parbox[t]{\dimexpr\linewidth-4em\relax}'))
    return made
