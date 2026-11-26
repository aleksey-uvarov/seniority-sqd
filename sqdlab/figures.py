"""The curated figures of a study: a handful of families, each one function over the run table or the
CSVs the analysis modules wrote, faceted only by the knobs that vary in the data.

    figures/benchmark/     the declared headline scorer (exact PT at the study's default R) against UCJ-SQD, HCI and non-adaptive uniform
                           shot allocation over every state (in every benchmark error figure), with adaptive sampling over a fixed set of
                           sectors when ``[benchmark.fixed_sectors]`` declares it, the headline with flat draws within each state when
                           ``[benchmark.flat_draws_within_each_state]`` declares it and the headline's sector admission with shots uniform
                           over the active states when ``[benchmark.uniform_shots_over_active_states]`` declares it, error against shots and
                           against dimension, one panel per system; the same against every QSENSE configuration [benchmark.variants] keeps
                           (the variants figures); UCJ reps, HCI seeds
    figures/ablations/     one figure per declared ``[[ablation]]`` (one knob switched on/off; ``curves_by`` draws e.g. the scorers as curves)
    figures/diagnostics/   every scorer at every round count (error against shots and dimension), one figure per declared ``[[comparison]]``
                           (categorical variants of one knob); one figure per system (owner, 2026-10-24: more figures, not more panels) of the
                           wrong-spin heatmap, seniority weights, round errors against funded states (and the number of UCSF states), the
                           per-round sector shots and new determinants; one figure per number of rounds R (a row per system, a column per score)
                           of the round scores (mean and median of the allocation and the two admission scores per round) and their
                           distribution; with ``[diagnostics] statistical_and_sampling_figures = true`` also round shares, seniority shot share,
                           runtime, log-normality and residual Q-Q; with ``[diagnostics] subspace_state_analyses = true`` (sqdlab.round_states)
                           one figure per R (a panel per system on one scale) of the infidelity of psi_0 by round, the expected subspace energy by
                           round and the infidelity against it, the final state after the rotation as stars; with ``[diagnostics]
                           baseline_state_analyses = true`` (sqdlab.baseline_states) the first two also draw the UCJ circuit state, the UCJ-SQD
                           final states and the HCI state nearest each final subspace in size

Most figures have systems as columns; each is written as PDF and PNG, with a ``.tex`` next to it (``sqdlab.provenance``). Curves are
means over independent replicates (the geometric mean of an error, ``stats.FIGURE_ERROR_MEAN``; the arithmetic mean of shots and
dimensions) with one-SD error bars, and no replicate is drawn (owner, 2026-11-23); a legend names what tells its curves apart,
and what they share (rounds, angle source, replicate counts, ...) goes to the box above the figure and to the caption (``plots.legend_below``).
Every dimension plot draws a dotted line for the Hilbert-space dimension and a dashed one for the full seniority sectors of each set in use,
named on the line. Line styles follow one convention: the smallest round count is solid, the next dashed (``line_styles``); in a figure of
sector-admission runs the line style is the admission score instead, and the round count is told apart by colour (one scorer) or open
markers (the variants figure); several uniform-sampling seniority sets differ by line style; UCJ-SQD is a solid black line, HCI dotted. The
two headline figures give every curve its own colour and marker (``plots.HEADLINE_STYLES``, :func:`headline_curve_styles`). Nothing
is pooled across settings: a setting that varies inside a panel is an error in the declaration, not something the figure averages over.
"""
from __future__ import annotations
from pathlib import Path
import pandas as pd
from . import plots
from .analysis import prepare, sector_kind_by_condition
from .benchmark import role_curves
from .config import Study
from .provenance import Provenance, all_figures_tex, write_figure_tex
from . import rounds_decided_during_the_run as decided
from .store import headline_selection, read
from .figures_shared import Made, _REPORT_PREFIX, _SECTOR_KINDS, _SPIN_TARGETED, statistical_and_sampling_figures, _STUDY
# read as sqdlab.figures.<name> by scripts under experiments/ (the figures of 2026-11-24)
from .figures_shared import DIMENSION, ERROR, SHOTS_OF_THE_RUN, SHOTS_UP_TO_THE_ROUND, dimension_lines, figure_hci, hci_curves, hci_options  # noqa: F401
from .figures_benchmark import benchmark
from .figures_ablations_and_comparisons import ablations, comparisons
from .figures_diagnostics import (error_vs_funded_ucsf_states, lognormality, round_shares, runtime, sector_rounds, seniority_shares,
                                  seniority_weights, spin)
from .figures_subspace_states_and_round_scores import (expected_energy_by_round, infidelity_by_round, infidelity_vs_expected_energy,
                                                       round_score_distribution, round_score_statistics)
from .figures_rounds_decided_during_the_run import (rounds_decided_during_the_run, rounds_decided_during_the_run_decisions,
                                                    rounds_decided_during_the_run_factor_bars, rounds_decided_during_the_run_factor_decisions,
                                                    rounds_decided_during_the_run_policy_decisions, rounds_decided_during_the_run_scorer_ratios,
                                                    rounds_decided_during_the_run_smallest_and_largest_b, rounds_decided_during_the_run_trajectories)
from .figures_configurations import (rounds_decided_during_the_run_configurations, rounds_decided_during_the_run_supporting_measures,
                                     rounds_decided_during_the_run_surfaces)
from .figures_setting_diagnostics import rounds_decided_during_the_run_setting_diagnostics
from .figures_benchmark_after_every_round import rounds_decided_during_the_run_benchmark_after_every_round


def diagnostics(study: Study, output: Path) -> list[Made]:
    selection = headline_selection(output)
    extra = (round_shares, seniority_shares, runtime, lognormality) if statistical_and_sampling_figures(study) else ()
    made = []
    for draw in (*extra, spin, seniority_weights, error_vs_funded_ucsf_states, sector_rounds, round_score_statistics,
                 round_score_distribution, infidelity_by_round, expected_energy_by_round, infidelity_vs_expected_energy):
        made += draw(study, output, selection)
    return made


def all_figures_name(prefix: str) -> str:
    """The LaTeX document that collects a report's figures, without its extension: ``<prefix>_all_figures`` (``plots.report_prefix``)."""
    return plots.prefixed('all_figures', prefix)


def run(study: Study, runs: pd.DataFrame, *, output_dir: str | Path | None = None, provenance: Provenance | None = None,
        prefix: str | None = None) -> pd.DataFrame:
    """Draw every family and write the ``.tex`` next to each figure and ``figures/<prefix>_all_figures.tex``; returns the index (figure,
    description) the README lists. ``provenance`` (built by the report) states the code regimes of the data in the captions; ``prefix`` is the
    report's file prefix (``plots.report_prefix``, computed here when not given). The module state the figure families read (the study, its spin
    targeting and sector kinds, the prefix, the angle source the legends leave unnamed) holds for this call only."""
    output = Path(output_dir or study.output_dir)
    data = prepare(runs, study)
    headline_angles = role_curves(read(output, 'cells'), 'headline').get('angles', pd.Series(dtype=str)).dropna().unique()
    study_angles = data['angles'].dropna().unique() if 'angles' in data else []
    try:
        _STUDY[:] = [study]
        plots.set_font_scale(study.sections.get('benchmark', {}).get('figures', {}).get('font_scale', plots.DEFAULT_FONT_SCALE))
        plots.UNNAMED_ANGLES = next(iter(headline_angles if len(headline_angles) == 1 else study_angles if len(study_angles) == 1 else []), None)
        if 'enforce_spin_symmetry' in data:
            _SPIN_TARGETED.update(data.groupby('condition')['enforce_spin_symmetry'].agg(lambda v: bool(v.fillna(False).astype(bool).all())))
        _SECTOR_KINDS.update(sector_kind_by_condition(data))
        _REPORT_PREFIX[:] = [prefix or plots.report_prefix(study, data, output)]
        # a study of runs whose rounds and shots are decided during the run: its benchmark and diagnostics figures would hold only the stored
        # references at a definite N and R (the fixed-N headline, UCJ-SQD); they are drawn inside its own figures instead (plan
        # docs/unsolved/plan_2026-11-20_analysis_of_the_factorial_grid_of_the_new_loop.md, section 6)
        references_only = () if decided.is_a_study_of_these_runs(study) else (*benchmark(study, data, output), *diagnostics(study, output))
        made = [*references_only, *ablations(study, data, output), *comparisons(study, data, output),
                *rounds_decided_during_the_run(study, data, output), *rounds_decided_during_the_run_trajectories(study, data, output),
                *rounds_decided_during_the_run_smallest_and_largest_b(study, data, output),
                *rounds_decided_during_the_run_decisions(study, data, output),
                *rounds_decided_during_the_run_factor_decisions(study, data, output), *rounds_decided_during_the_run_factor_bars(study, data, output),
                *rounds_decided_during_the_run_scorer_ratios(study, data, output),
                *rounds_decided_during_the_run_policy_decisions(study, data, output),
                *rounds_decided_during_the_run_configurations(study, data, output), *rounds_decided_during_the_run_supporting_measures(study, data, output),
                *rounds_decided_during_the_run_surfaces(study, data, output), *rounds_decided_during_the_run_setting_diagnostics(study, data, output),
                *rounds_decided_during_the_run_benchmark_after_every_round(study, data, output)]
        provenance = provenance or Provenance.build(study, {})
        (output / 'figures').mkdir(parents=True, exist_ok=True)
        (output / 'csv').mkdir(parents=True, exist_ok=True)
        for entry in made:
            write_figure_tex(output / 'figures' / entry.name, entry.description, provenance.caption(entry.data, entry.selection, entry.result),
                             entry.conditions, entry.replicates)
        (output / 'figures' / f'{all_figures_name(_REPORT_PREFIX[-1])}.tex').write_text(all_figures_tex([entry.name for entry in made]))
    finally:
        for state in (_STUDY, _SPIN_TARGETED, _SECTOR_KINDS, _REPORT_PREFIX):
            state.clear()
        plots.UNNAMED_ANGLES = None
        plots.set_font_scale()
    return pd.DataFrame([(entry.name, entry.description) for entry in made], columns=['figure', 'description'])
