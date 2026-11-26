"""The inputs of the bound on a run's error at probability 1 - gamma (sqdlab.error_bound), per run of a study whose rounds and shots
are decided during the run (its csv/factorial_runs.csv), and their read-out. Plan: docs/unsolved/plan_2026-11-23_error_bound_delta_gamma.md.

    python -m sqdlab.error_bound_runs <study.toml> --output <folder> [--select core|all]
    python -m sqdlab.error_bound_runs <study.toml> [<study.toml> ...] --output <folder> --readout

writes, per run, ``<folder>/runs/<key>.json`` (scalars) and ``<key>.npz`` (per configuration of the admitted sectors: the costs of
arm A and arm B and log pi_C), the key naming the contents of the run's round_history and final_state files, so a second call reads
them back, and ``<folder>/<study>_runs.csv``; ``--readout`` writes the tests and prescriptions of the plan (``readout.md`` and its
CSVs) from those tables. Nothing is written into the study's report or its sweep root.

Per run:
- the states each round drew from, rebuilt from main.py's caches (sqdlab.ucsf_states.RunStates, bug ledger O-41 for states built at
  admission) and checked by drawing the run's draws again (per-state seeding: default_rng([seed, round - 1, rank]).multinomial): every
  state's recorded seen_count in every round must come out; a run that fails is listed and not used;
- arm A (exact): e_D from the FCI vector; E0(B) and E0(B + X) by error_bound.subspace_ground_energy (B the final bag, X every
  determinant of the excluded sectors); E0(B) is checked against the run's energy_before_rotation;
- arm B (the run's own): e_D from the final psi_0 (inside B) and EN-PT2 against it (outside); the admission certificate; the D_res of
  the last scored round recomputed against the psi_0 it was scored against, checked against round_history;
- both quantile bounds at the run's own shots (gamma in error_bound.GAMMAS).

Expensive: the subspace solves (two Davidson solves over the whole determinant space, matrix free), the state rebuild (the pair selection
of every admitted sector; the angles come from the rebuild cache) and H psi_0 twice.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from . import error_bound as bound
from . import subspace_states as kernel
from .config import Study, load_study
from .layout import REPO_ROOT, display_path, fci_cache_dir, repo_relative
from .references import fci_reference
from .round_states import file_hash, rotation_token
from .store import read
from .ucsf_states import RunStates, StateCacheMiss, sector_rank_of_uid

CACHE_VERSION = 1
B_COLUMN = {'highest_scored_state_gets_b': 'fixed_shots_to_highest_scored_state', 'lowest_scored_state_gets_b': 'fixed_shots_to_lowest_scored_state'}
# main.py arguments that differ between the runs of one grid without changing the states a sector gets: runs that agree on the rest
# share one RunStates (its pair selections grow with the sectors asked for). The redraw check guards the sharing.
PER_RUN_ARGUMENTS = ('seed', 'shots', 'shots_per_round_policy', 'shots_per_round_policy_fixed_shots', 'shots_per_round_policy_score_floor',
                     'rounds_policy', 'rounds_policy_energy_lowering_threshold', 'sector_admission_threshold', 'adaptive_sampling_scorer',
                     'explicit_access_to_qsense_amplitudes', 'read_only', 'read_from', 'sample_only', 'nparal')


def grid_runs(study: Study, output: Path | None = None) -> pd.DataFrame:
    """The study's runs (csv/factorial_runs.csv of its report in ``output``, the study's own by default; ``runs_from_raw`` for a report
    without it) with each run's b, its round_history file and its post-processing record."""
    output = Path(output or study.output_dir)
    runs = read(output, 'factorial_runs')
    if runs.empty:
        runs = runs_from_raw(study, output)
    links, histories = read(output, 'round_run_links'), read(output, 'round_runs')
    runs = runs.merge(links[['jsonl', 'line', 'run']], on=['jsonl', 'line'], how='left', validate='one_to_one')
    runs = runs.merge(histories[['run', 'history_file']], on='run', how='left', validate='many_to_one')
    runs['system'] = runs['system'].astype(str)
    runs['b'] = [row[B_COLUMN[row['design']]] if row['design'] in B_COLUMN else np.nan for _, row in runs.iterrows()]
    return runs


def runs_from_raw(study: Study, output: Path | None = None) -> pd.DataFrame:
    """factorial_runs's columns for a report that has no factorial grid (N2 (10e,14o)): its post-processing rows of raw/<experiment>.csv,
    the errors against the study's FCI references (clamped at the eigensolver tolerance, as references.attach_errors does)."""
    from .references import DEFAULT_SOLVER_TOL_HA, study_references
    raw = pd.concat([pd.read_csv(path) for path in sorted((Path(output or study.output_dir) / 'raw').glob('*.csv'))], ignore_index=True)
    raw = raw[(raw['kind'] == 'pp') & raw['shots_per_round_policy'].notna()].copy()
    energies = {name: ref.energy for name, ref in study_references(study).items()}
    raw['system'] = raw['system'].map(lambda s: next(name for name in energies if float(name) == float(s)) if str(s) not in energies else str(s))
    floor = pd.to_numeric(raw['tol']).fillna(DEFAULT_SOLVER_TOL_HA)
    design = raw['shots_per_round_policy'].map({'fixed_shots_to_highest_scored_state': 'highest_scored_state_gets_b',
                                                'fixed_shots_to_lowest_scored_state': 'lowest_scored_state_gets_b'})
    return pd.DataFrame(dict(
        design=design, condition=raw['condition'], system=raw['system'], seed=raw['seed'], replicate=raw['replicate'],
        allocation_scorer=raw['method'] + np.where(raw['amp_access'].astype(bool), '_amp', '_noamp'),
        fixed_shots_to_highest_scored_state=raw['shots_per_round_policy_fixed_shots'].where(design == 'highest_scored_state_gets_b'),
        fixed_shots_to_lowest_scored_state=raw['shots_per_round_policy_fixed_shots'].where(design == 'lowest_scored_state_gets_b'),
        energy_lowering_threshold=raw['rounds_policy_energy_lowering_threshold'], admission_threshold=raw['sector_admission_threshold'],
        score_floor=raw['shots_per_round_policy_score_floor'],
        err_after=(raw['E_after'] - raw['system'].map(energies)).abs().clip(lower=floor),
        err_before=(raw['E_before'] - raw['system'].map(energies)).abs().clip(lower=floor),
        dim=raw['dim'], jsonl=raw['jsonl'], line=raw['line'])).reset_index(drop=True)


def select_core(runs: pd.DataFrame) -> pd.DataFrame:
    """The plan's core set: exact PT, the smallest epsilon_1, every b and epsilon_2; the lowest-scored policy at its high score floor
    (factorial_runs labels the floors high, middle, low)."""
    chosen = runs[(runs.allocation_scorer == 'en_noamp') & (runs.energy_lowering_threshold == runs.energy_lowering_threshold.min())]
    return chosen[(chosen.design != 'lowest_scored_state_gets_b') | (chosen.score_floor == 'high')]


def record(jsonl: str, line: int) -> dict:
    with open(REPO_ROOT / jsonl) as handle:
        for number, text in enumerate(handle, 1):
            if number == int(line):
                return json.loads(text)
    raise ValueError(f'{jsonl} has no line {line}')


def run_files(row: pd.Series) -> dict[str, Any]:
    """The round_history, round_psi0 and final_state files of a run and its sample record's main.py arguments, from its post-processing
    record: the sample record is the one in the history's folder whose sampled-determinant file the post-processing read."""
    processing = record(row['jsonl'], row['line'])['config']
    sampled = Path(processing['read_from']).name
    history = REPO_ROOT / row['history_file']
    # the sample record sits beside the round files, or (runs copied into an sqdlab layout, N2 (10e,14o)) beside the sampled-determinant file
    # (its recorded path: repo_relative would follow the layout's symlink back to the run folder)
    folders = dict.fromkeys(f for f in (history.parent, Path(processing['read_from']).parent, (REPO_ROOT / repo_relative(processing['read_from'])).parent)
                            if f.is_dir())
    configs = [json.loads(text)['config'] for folder in folders for path in sorted(folder.glob('param_sweep_results*sampleonly*.jsonl'))
               for text in open(path) if json.loads(text).get('associated SDs file') == sampled]
    if len(configs) != 1:
        raise ValueError(f'{len(configs)} sample records name {sampled}')
    rotation = rotation_token(f'{processing["rotation_gradient_method"]}_max{processing["rotation_max_macro"]}'
                              if processing.get('rotate_orbitals') else 'none')
    enrich = 'enrich' if processing.get('enrich_samples') else 'noenrich'
    # main.py names it by the sample file's stem, without its sampled_sds_ prefix when the file has the driver's name
    names = [f'final_state_{stem}_{enrich}_{rotation}.npz' for stem in dict.fromkeys([Path(sampled).stem.removeprefix('sampled_sds_'), Path(sampled).stem])]
    found = [path for name in names if (path := (REPO_ROOT / row['jsonl']).parent / name).exists()]
    final = found[0] if found else (REPO_ROOT / row['jsonl']).parent / names[0]
    return dict(history=history, psi0=history.with_name(history.name.replace('round_history_', 'round_psi0_', 1)).with_suffix('.npz'),
                final=final, config=configs[0])


class Space:
    """The full-space quantities of one FCIDUMP that every run on it needs: the FCI reference, H (matrix free) and its diagonal, the
    configuration and open-shell pattern (sector) of every determinant."""

    def __init__(self, study: Study, fcidump: str, system: str):
        spec = study.systems[system]
        reference = fci_reference(fcidump, spec.nelec, spec.spin, fci_cache_dir(study.output_dir))
        self.energy, self.vector = reference.energy, reference.civec().ravel()
        self.hamiltonian = kernel.FullSpaceHamiltonian.from_fcidump(REPO_ROOT / fcidump, spec.nelec)
        self.diagonal = self.hamiltonian.diagonal()
        self.configurations = kernel.configuration_index(self.hamiltonian.norb, self.hamiltonian.nelec)
        from pyscf.fci import cistring
        alpha = cistring.make_strings(range(self.hamiltonian.norb), spec.nelec[0]).astype(np.int64)[:, None]
        beta = cistring.make_strings(range(self.hamiltonian.norb), spec.nelec[1]).astype(np.int64)[None, :]
        self.sectors = (alpha ^ beta).ravel()            # the open-shell pattern (bit p: orbital p singly occupied)


def states_key(config: dict) -> str:
    return json.dumps({k: v for k, v in config.items() if k not in PER_RUN_ARGUMENTS}, sort_keys=True, default=str)


def redraw_mismatches(states: dict[int, dict[str, Any]], history: pd.DataFrame, seed: int) -> int:
    """The (round, state) pairs whose seen_count the run's draws, made again from ``states`` (adaptive_sample's per-state stream
    default_rng([seed, round - 1, rank]) and one multinomial over |amplitude|^2), do not give."""
    seen, wrong = {}, 0
    for r, group in history.groupby('round', sort=True):
        group = group.set_index('uid')
        for uid, state in states[int(r)].items():
            shots = int(group.loc[uid, 'shots_round_total'])
            if shots > 0:
                probabilities = np.abs(np.array(state[2])) ** 2
                counts = np.random.default_rng([seed, int(r) - 1, sector_rank_of_uid(uid)]).multinomial(shots, probabilities / probabilities.sum())
                seen.setdefault(uid, set()).update(np.flatnonzero(counts).tolist())
            wrong += len(seen.get(uid, ())) != int(group.loc[uid, 'seen_count'])
    return wrong


def recorded_d_res_difference(history: pd.DataFrame, exported: Any, space: Space) -> dict[str, float]:
    """The largest relative difference between round_history's D_res (admission_support_residual_norm) of the last scored round and
    D_res recomputed against the psi_0 that round scored against (the round before's export)."""
    scored = history[history['admission_support_residual_norm'].notna()]
    if scored.empty:
        return dict(round=np.nan, sectors=0, largest_relative_difference=np.nan)
    last = int(scored['round'].max())
    rounds = [int(x) for x in exported['round']]
    k = rounds.index(last - 1)
    hamiltonian = space.hamiltonian
    addresses = kernel.string_addresses(exported['alpha_strings'], exported['beta_strings'], hamiltonian.norb, hamiltonian.nelec)
    bag = addresses[:int(exported['bag_size'][k])]
    sigma = hamiltonian.apply(kernel.embed(exported[f'coefficients_round{last - 1}'], bag, hamiltonian.size))
    sigma[bag] = 0.0
    d_res = np.bincount(space.sectors, weights=sigma ** 2, minlength=1 << hamiltonian.norb)
    rows = scored[scored['round'] == last]
    recorded = rows.set_index('uid')['admission_support_residual_norm']
    return dict(round=last, recorded=recorded, recomputed=d_res)


def run_row(row: pd.Series, study: Study, spaces: dict, run_states: dict, exact_admission: bool = True) -> tuple[dict, dict[str, np.ndarray]]:
    """The scalars and per-configuration arrays of one run (module docstring); without ``exact_admission`` the two subspace solves are
    skipped (E_adm_exact and E_samp_exact are NaN)."""
    seconds = {}
    files = run_files(row)
    config = files['config']
    history = pd.read_csv(files['history'])
    start = time.perf_counter()
    key = states_key(config)
    if key not in run_states:
        run_states.clear()            # one RunStates at a time: the grids run one setting after another
        run_states[key] = RunStates(config)
    states_of_run = run_states[key]
    active = {int(r): g.loc[g['active'] == 1, 'uid'].astype(str).tolist() for r, g in history.groupby('round')}
    with np.load(files['psi0']) as exported, np.load(files['final']) as final:
        exported, final = {k: exported[k] for k in exported.files}, {k: final[k] for k in final.files}
    states, missing = states_of_run.round_preparations(active, history, exported)
    if any(missing.values()):
        raise StateCacheMiss(next(why for m in missing.values() for why in m.values()))
    wrong = redraw_mismatches(states, history, int(config['seed']))
    if wrong:
        raise ValueError(f'the rebuilt states do not give the recorded draws ({wrong} (round, state) pairs differ)')
    seconds['states'] = time.perf_counter() - start

    fcidump = repo_relative(str(final['fcidump']))
    if fcidump not in spaces:
        spaces.clear()
        spaces[fcidump] = Space(study, fcidump, row['system'])
    space = spaces[fcidump]
    hamiltonian, norb, nelec = space.hamiltonian, space.hamiltonian.norb, space.hamiltonian.nelec
    start = time.perf_counter()
    # the draws: (addresses, probabilities, shots) of every funded state of every round
    batches, admitted, support = [], set(), {}
    for r, group in history.groupby('round', sort=True):
        shots = group.set_index('uid')['shots_round_total']
        for uid, state in states[int(r)].items():
            if uid not in support:
                support[uid], _ = kernel.ucsf_vector(np.array([np.asarray(o) for o in state[0]]), state[2], norb, nelec)
                admitted.add(int(space.sectors[support[uid][0]]))
            probabilities = np.abs(np.array(state[2])) ** 2
            batches.append((support[uid], probabilities / probabilities.sum(), int(shots[uid])))
    n_configurations = int(space.configurations.max()) + 1
    log_miss = bound.configuration_miss_log_probabilities(batches, space.configurations, n_configurations)
    admitted_sectors = np.zeros(1 << norb, dtype=bool)
    admitted_sectors[list(admitted)] = True
    in_admitted = admitted_sectors[space.sectors]
    bag = kernel.string_addresses(final['alpha_strings'], final['beta_strings'], norb, nelec)
    inside = np.zeros(hamiltonian.size, dtype=bool)
    inside[bag] = True
    if (inside & ~in_admitted).any():
        raise ValueError(f'{int((inside & ~in_admitted).sum())} determinants of the final bag lie outside the admitted sectors')
    drawn_configurations = np.unique(space.configurations[bag])
    undrawable_in_bag = int((log_miss[drawn_configurations] == 0).sum())
    excluded = ~in_admitted
    seconds['law'] = time.perf_counter() - start

    # arm A: the FCI vector's costs and the exact E_adm
    start = time.perf_counter()
    costs_exact = np.clip(bound.second_order_costs(space.vector, space.diagonal, space.energy), 0.0, None)
    guess = kernel.embed(final['coefficients_before_rotation'], bag, hamiltonian.size)
    if exact_admission:
        solve_bag = bound.subspace_ground_energy(hamiltonian, bag, guess)
        solve_all = bound.subspace_ground_energy(hamiltonian, np.flatnonzero(inside | excluded), guess)
    else:
        solve_bag = solve_all = dict(energy=np.nan, s2=np.nan)
    seconds['solves'] = time.perf_counter() - start

    # arm B: the run's final psi_0
    start = time.perf_counter()
    energy_bag = float(final['energy_before_rotation'])
    psi0 = guess / np.linalg.norm(guess)
    sigma = hamiltonian.apply(psi0)
    costs_inside = bound.second_order_costs(psi0, space.diagonal, energy_bag)
    negative_inside = int((costs_inside[inside] < 0).sum())
    costs_outside, intruders = bound.epstein_nesbet_costs(sigma, space.diagonal, energy_bag, ~inside)
    costs_run = np.where(inside, np.clip(costs_inside, 0.0, None), costs_outside)
    certificate = bound.admission_certificate(space.sectors, ~admitted_sectors, sigma, space.diagonal, energy_bag)
    check = recorded_d_res_difference(history, exported, space)
    rank_mask = {uid: int(space.sectors[support[uid][0]]) for uid in support}
    d_res_difference = np.nan
    if isinstance(check.get('recorded'), pd.Series):
        recorded = check['recorded']
        from open_shell_sectors import sector_at_rank
        masks = [rank_mask.get(uid, sector_at_rank(sector_rank_of_uid(uid), *states_of_run.sector_space, states_of_run.run_seniorities))
                 for uid in recorded.index]
        recomputed = check['recomputed'][masks]
        d_res_difference = float(np.max(np.abs(recomputed - recorded.to_numpy()) / np.maximum(np.abs(recorded.to_numpy()), 1e-300)))
    seconds['run_estimate'] = time.perf_counter() - start

    # per configuration of the admitted sectors
    configurations = np.unique(space.configurations[in_admitted])
    per_configuration = lambda costs: np.bincount(space.configurations[in_admitted], weights=costs[in_admitted], minlength=n_configurations)[configurations]
    arrays = dict(configurations=configurations, log_miss=log_miss[configurations], costs_exact=per_configuration(costs_exact),
                  costs_run=per_configuration(costs_run))
    missed = ~np.isin(configurations, drawn_configurations)
    scalars = dict(
        history_file=display_path(files['history']), final_state_file=display_path(files['final']),
        E_FCI=space.energy, E_before=energy_bag, E_after=float(final['energy_after_rotation']), bag_size=int(len(bag)),
        E0_bag=solve_bag['energy'], E0_bag_s2=solve_bag['s2'], E0_bag_minus_E_before=solve_bag['energy'] - energy_bag,
        E0_bag_and_excluded=solve_all['energy'], E0_bag_and_excluded_s2=solve_all['s2'],
        E_adm_exact=solve_bag['energy'] - solve_all['energy'], E_samp_exact=solve_all['energy'] - space.energy,
        E_adm_second_order=float(costs_exact[excluded].sum()), excluded_fci_weight=float(np.sum(space.vector[excluded] ** 2)),
        E_samp_second_order_realized=float(arrays['costs_exact'][missed].sum()),
        E_samp_run_estimate_realized=float(arrays['costs_run'][missed].sum()),
        E_adm_certificate=certificate['certificate'], excluded_summed_d_res=certificate['summed_d_res'],
        excluded_connected_sectors=certificate['connected_sectors'], certificate_intruders=certificate['intruders'],
        admitted_sectors=int(admitted_sectors.sum()), excluded_sectors=int(len(np.unique(space.sectors[excluded]))),
        configurations_of_admitted_sectors=int(len(configurations)), configurations_missed=int(missed.sum()),
        undrawable_configurations_in_bag=undrawable_in_bag, outside_intruders=intruders, negative_costs_inside=negative_inside,
        recorded_d_res_round=check.get('round'), recorded_d_res_largest_relative_difference=d_res_difference,
        shots_run=int(history['shots_round_total'].sum()), rounds_run=int(history['round'].max()), seconds=seconds)
    for arm, costs in (('exact', arrays['costs_exact']), ('run', arrays['costs_run'])):
        scalars[f'certain_cost_{arm}'] = bound.certain_cost(costs, arrays['log_miss'])
        for gamma in bound.GAMMAS:
            union = bound.union_bound_quantile(costs, arrays['log_miss'], gamma)
            scalars[f'union_{arm}_{gamma:g}'] = union['quantile']
            scalars[f'union_costly_{arm}_{gamma:g}'] = union['costly']
            scalars[f'union_declared_cost_order_{arm}_{gamma:g}'] = bound.union_bound_quantile(costs, arrays['log_miss'], gamma, order='cost')['quantile']
            scalars[f'bernstein_{arm}_{gamma:g}'] = bound.bernstein_quantile(costs, arrays['log_miss'], gamma)
    return scalars, arrays


def run_key(row: pd.Series) -> str:
    files = run_files(row)
    return f'{file_hash(files["history"])}_{file_hash(files["final"])}_v{CACHE_VERSION}'


def compute(study: Study, runs: pd.DataFrame, output: Path, exact_admission: bool = True) -> pd.DataFrame:
    """Every run's scalars (cached in ``output``/runs), with the run's settings; the runs that could not be done, with why, as ``issue``."""
    folder = output / 'runs'
    folder.mkdir(parents=True, exist_ok=True)
    spaces, run_states, rows = {}, {}, []
    settings = ['design', 'system', 'seed', 'replicate', 'allocation_scorer', 'b', 'energy_lowering_threshold', 'admission_threshold',
                'score_floor', 'err_after', 'err_before', 'shots_used', 'dim', 'rounds_used', 'jsonl', 'line']
    for _, row in runs.sort_values(['system', 'design', 'b', 'admission_threshold', 'replicate']).iterrows():
        base = {c: row[c] for c in settings if c in row}
        try:
            key = run_key(row)
            target = folder / f'{key}.json'
            if not target.exists():
                start = time.perf_counter()
                scalars, arrays = run_row(row, study, spaces, run_states, exact_admission)
                scalars['seconds']['total'] = time.perf_counter() - start
                np.savez_compressed(folder / f'{key}.npz', **arrays)
                target.write_text(json.dumps(scalars, default=float))
            rows.append({**base, 'key': key, **json.loads(target.read_text())})
        except (StateCacheMiss, ValueError, OSError) as exc:
            rows.append({**base, 'issue': str(exc)})
            print(f'not done: {row["system"]} {row["design"]} b={row["b"]} eps2={row["admission_threshold"]} replicate {row["replicate"]}: {exc}', flush=True)
    return pd.DataFrame(rows)


# ── the report's figures ──────────────────────────────────────────────────────────────────────────────────────────────────────

# the bound's lines of the epsilon_2 figures (owner, 2026-11-23: they replace sqrt(epsilon_2)): every run's own estimate (arm B: what a run
# knows without FCI), the union bound, at the gamma of the figure the owner was shown
FIGURE_GAMMA = 0.35
FIGURE_BOUND = f'P_run_union_{FIGURE_GAMMA:g}'


def report_bounds(study: Study, output: Path) -> pd.DataFrame:
    """Every run of the report in ``output`` (:func:`grid_runs`), for the bound's lines of its figures: the admission certificate
    ``E_adm_certificate`` and the bound :data:`FIGURE_BOUND` (Ha), or the ``issue`` that kept a run out, by its post-processing record
    (``jsonl``, ``line``). Each run's scalars are cached in ``output``/cache/error_bound under :func:`run_key`; the exact admission is
    not computed (its two subspace solves are the expensive part)."""
    table = compute(study, grid_runs(study, output), output / 'cache' / 'error_bound', exact_admission=False)
    if 'E_adm_certificate' in table:
        table = with_predictions(table)
    return table.reindex(columns=['jsonl', 'line', 'system', 'design', 'b', 'admission_threshold', 'key', 'issue', 'E_adm_certificate',
                                  FIGURE_BOUND])


def figure_admission_term(certificates: Any) -> tuple[float, bool]:
    """The admission term's line of a figure at one epsilon_2 level: the geometric mean of the runs' own certificates (E_adm_certificate, Ha)
    at or above 1e-8 Ha, measured at that level (not the pooled fit c eps2^p of the prescriptions: a figure's levels may mix admission
    scorers); 1e-8 Ha and True (an upper bound only) when most runs fall below it; NaN without any run."""
    values = pd.to_numeric(pd.Series(certificates), errors='coerce').dropna()
    if values.empty:
        return np.nan, False
    if (values >= MEASURABLE_HA).mean() < 0.5:
        return MEASURABLE_HA, True
    return geometric_mean(values[values >= MEASURABLE_HA]), False


# ── read-out (plan sections 3 and 4) ─────────────────────────────────────────────────────────────────────────────────────────────

SYSTEM_LABEL = {'1.10': 'N2 1.10 Å', '1.50': 'N2 1.50 Å', '2.50': 'N2 2.50 Å', 'fe2s2': '[2Fe-2S]'}
POLICY_LABEL = {'highest_scored_state_gets_b': 'highest-scored', 'lowest_scored_state_gets_b': 'lowest-scored (high floor)'}
DELTAS = (1.6e-3, 1.6e-4)               # the wanted errors of T4 (Ha)
MEASURABLE_HA = 1e-8                    # below it E_adm or E_samp enters only as a count (plan, T1)
CONSTANT_C_RATIO = 2.0                  # c is constant across the epsilon_2 levels if largest / smallest <= this (plan, T1)
CRITICAL_EXCEEDANCES = {0.35: 6, 0.1: 3}    # of 7 seeds: improbable under Binomial(7, gamma) at 5 % (plan, T2)
BOUNDS = {'union': 'union', 'union_declared_cost_order': 'union, declared cost order', 'bernstein': 'Bernstein'}
ADMISSION = {'exact': 'E_adm_exact', 'run': 'E_adm_certificate'}


def geometric_mean(values) -> float:
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values) & (values > 0)]
    return float(np.exp(np.log(values).mean())) if len(values) else np.nan


def with_predictions(table: pd.DataFrame) -> pd.DataFrame:
    """P_<arm>_<bound>_<gamma> = E_adm (arm A exact, arm B certificate) + the (1 - gamma) quantile bound of E_samp (Ha)."""
    table = table.copy()
    for arm, admission in ADMISSION.items():
        for name in BOUNDS:
            for gamma in bound.GAMMAS:
                table[f'P_{arm}_{name}_{gamma:g}'] = table[admission].clip(lower=0) + table[f'{name}_{arm}_{gamma:g}']
    return table


def admission_constants(core: pd.DataFrame) -> pd.DataFrame:
    """T1: per system and arm, c = E_adm / epsilon_2 (1/Ha) as the geometric mean at each epsilon_2 level over the runs with E_adm >= 1e-8 Ha,
    the largest / smallest level, and the model the prescriptions use: c constant (pooled geometric mean) or E_adm = c eps2^p."""
    rows = []
    for system, group in core.groupby('system'):
        for arm, column in ADMISSION.items():
            levels = {}
            for eps2, level in group.groupby('admission_threshold'):
                measured = level[level[column] >= MEASURABLE_HA]
                levels[eps2] = (geometric_mean(measured[column] / eps2) if len(measured) >= 3 else np.nan, len(measured), len(level))
            usable = {e: v for e, v in levels.items() if np.isfinite(v[0])}
            ratio = max(v[0] for v in usable.values()) / min(v[0] for v in usable.values()) if len(usable) >= 2 else np.nan
            measured = group[group[column] >= MEASURABLE_HA]
            constant = bool(np.isfinite(ratio) and ratio <= CONSTANT_C_RATIO)
            if len(usable) >= 2 and not constant:
                slope, intercept = np.polyfit(np.log(measured['admission_threshold']), np.log(measured[column]), 1)
                model = dict(c=float(np.exp(intercept)), p=float(slope))
            else:
                model = dict(c=geometric_mean(measured[column] / measured['admission_threshold']) if len(measured) else np.nan, p=1.0)
            rows.append(dict(system=system, arm=arm, **{f'c at {e:g} (1/Ha)': v[0] for e, v in sorted(levels.items())},
                             **{f'runs >= 1e-8 Ha at {e:g}': f'{v[1]}/{v[2]}' for e, v in sorted(levels.items())},
                             largest_over_smallest=ratio, constant=constant, model_c=model['c'], model_p=model['p'],
                             upper_bound_only=bool(len(usable) < 2)))
    return pd.DataFrame(rows)


def admission_allowance(constants: pd.DataFrame, system: str, arm: str, eps2: float) -> float:
    """delta_adm = c eps2^p (Ha) from admission_constants; for a system whose E_adm is below 1e-8 Ha in most runs, 1e-8 Ha (the upper bound)."""
    row = constants[(constants.system == system) & (constants.arm == arm)].iloc[0]
    if row.upper_bound_only or not np.isfinite(row.model_c):
        return MEASURABLE_HA
    return float(row.model_c * eps2 ** row.model_p)


def shots_factors(output: Path, key: str, arm: str, gamma: float, target: float) -> dict[str, float]:
    """b' / b at which each bound of one run (its stored arrays) reaches ``target`` (Ha): union (amended and declared) and Bernstein."""
    with np.load(output / 'runs' / f'{key}.npz') as data:
        costs, log_miss = data[f'costs_{arm}'], data['log_miss']
    if target <= 0:
        return dict(union=np.inf, union_declared_cost_order=np.inf, union_closed_form=np.inf, bernstein=np.inf)
    union = bound.union_bound_shots_factor(costs, log_miss, gamma, target)
    return dict(union=union['factor'], union_closed_form=union['closed_form_factor'],
                union_declared_cost_order=bound.union_bound_shots_factor(costs, log_miss, gamma, target, order='cost')['factor'],
                bernstein=bound.smallest_shots_factor(costs, log_miss, gamma, target))


def prescriptions(core: pd.DataFrame, constants: pd.DataFrame, output: Path) -> pd.DataFrame:
    """Section 3 of the plan, per system, policy, delta, gamma, arm and bound (union, Bernstein): for each epsilon_2, delta_adm, delta_samp,
    the smallest grid b at which every seed's bound is at most delta_samp, the largest b' scaled from the runs at that b (worst seed),
    the seeds of that setting within delta (k/n) and their mean shots."""
    rows = []
    for (system, policy), group in core.groupby(['system', 'design']):
        grid = sorted(group['b'].unique())
        for delta in DELTAS:
            for gamma in bound.GAMMAS:
                for arm in ADMISSION:
                    for name in ('union', 'bernstein'):
                        for eps2 in sorted(group['admission_threshold'].unique(), reverse=True):
                            allowance = admission_allowance(constants, system, arm, eps2)
                            target = delta - allowance
                            row = dict(system=system, design=policy, delta=delta, gamma=gamma, arm=arm, bound=name, eps2=eps2,
                                       delta_adm=allowance, delta_samp=target, b_min=np.nan, verdict='')
                            if target <= 0:
                                rows.append({**row, 'verdict': 'eps2 too large'})
                                continue
                            at = {b: group[(group.admission_threshold == eps2) & (group.b == b)] for b in grid}
                            # infeasible: at the largest grid b (the trajectory b' is scaled from) a seed's undrawable configurations cost more than delta_samp
                            certain = at[grid[-1]][f'certain_cost_{arm}'].max() if len(at[grid[-1]]) else np.nan
                            fits = [b for b in grid if len(at[b]) and (at[b][f'{name}_{arm}_{gamma:g}'] <= target).all()]
                            # T4: the b the fixed-trajectory model scales from the runs at the smallest grid b (worst seed)
                            smallest = at[grid[0]]
                            row['scaled_from_smallest_b'] = max((shots_factors(output, k, arm, gamma, target)[name] * grid[0]
                                                                 for k in smallest['key']), default=np.nan)
                            if fits:
                                b_min = fits[0]
                                chosen = at[b_min]
                                factors = [shots_factors(output, k, arm, gamma, target) for k in chosen['key']]
                                scaled = [f[name] * b_min for f in factors]
                                if name == 'union':
                                    row['worst_seed_closed_form_b'] = max((f['union_closed_form'] * b_min for f in factors), default=np.nan)
                                row.update(b_min=b_min, worst_seed_scaled_b=max(scaled, default=np.nan), seeds=len(chosen),
                                           seeds_within_delta=int((chosen['err_after'] <= delta).sum()),
                                           mean_shots=float(chosen['shots_run'].mean()), verdict='b on the grid')
                            else:
                                largest = at[grid[-1]]
                                scaled = [shots_factors(output, k, arm, gamma, target)[name] * grid[-1] for k in largest['key']]
                                row.update(worst_seed_scaled_b=max(scaled, default=np.nan),
                                           verdict='infeasible (undrawable configurations)' if certain > target else 'b above the grid')
                            rows.append(row)
    return pd.DataFrame(rows)


def function_value(table: pd.DataFrame) -> pd.DataFrame:
    """The function's value per system, policy, delta, gamma, arm and bound: the largest epsilon_2 with a grid b, and that b."""
    rows = []
    keys = ['system', 'design', 'delta', 'gamma', 'arm', 'bound']
    for key, group in table.groupby(keys, sort=False):
        found = group[group['b_min'].notna()].sort_values('eps2', ascending=False)
        if len(found):
            best = found.iloc[0]
            rows.append({**dict(zip(keys, key)), 'eps2': best.eps2, 'b': best.b_min, 'seeds_within_delta': f'{int(best.seeds_within_delta)}/{int(best.seeds)}',
                         'meets_1_minus_gamma': best.seeds_within_delta / best.seeds >= 1 - key[3], 'mean_shots': best.mean_shots})
        else:
            rows.append({**dict(zip(keys, key)), 'eps2': np.nan, 'b': np.nan, 'seeds_within_delta': '',
                         'meets_1_minus_gamma': np.nan, 'mean_shots': np.nan,
                         'why': ' / '.join(sorted(set(group['verdict'])))})
    return pd.DataFrame(rows)


def calibration(core: pd.DataFrame) -> pd.DataFrame:
    """T2 (b): per system, policy, arm, bound and gamma: the runs above P_gamma, their fraction against gamma, the configurations
    (system, policy, eps2, b) whose exceedances are improbable under Binomial(7, gamma), and T3's geometric mean of P_gamma / err_after."""
    rows = []
    for (system, policy), group in core.groupby(['system', 'design']):
        for arm in ADMISSION:
            for name in BOUNDS:
                for gamma in bound.GAMMAS:
                    column = f'P_{arm}_{name}_{gamma:g}'
                    above = group['err_after'] > group[column]
                    per_configuration = above.groupby([group['admission_threshold'], group['b']]).sum()
                    rows.append(dict(system=system, design=policy, arm=arm, bound=name, gamma=gamma, runs=len(group), above=int(above.sum()),
                                     fraction_above=float(above.mean()), refuted=bool(above.mean() > gamma),
                                     configurations_flagged=int((per_configuration >= CRITICAL_EXCEEDANCES[gamma]).sum()),
                                     tightness_gm=geometric_mean(group[column] / group['err_after'])))
    return pd.DataFrame(rows)


def second_order_check(core: pd.DataFrame) -> pd.DataFrame:
    """T1 and T2 (a) per system and policy: the certificate against the exact E_adm, the realized second-order E_samp against the exact
    one and against err_after - E_adm, and the runs whose rotation did not raise the energy."""
    rows = []
    for (system, policy), group in core.groupby(['system', 'design']):
        admission = group[group['E_adm_exact'] >= MEASURABLE_HA]
        sampling = group[group['E_samp_exact'] >= MEASURABLE_HA]
        after = group['err_after'] - group['E_adm_exact']
        rows.append(dict(system=system, design=policy, runs=len(group),
                         runs_with_E_adm=len(admission), certificate_over_exact=geometric_mean(admission['E_adm_certificate'] / admission['E_adm_exact']),
                         second_order_E_adm_over_exact=geometric_mean(admission['E_adm_second_order'] / admission['E_adm_exact']),
                         runs_with_E_samp=len(sampling),
                         second_order_E_samp_over_exact=geometric_mean(sampling['E_samp_second_order_realized'] / sampling['E_samp_exact']),
                         run_estimate_E_samp_over_exact=geometric_mean(sampling['E_samp_run_estimate_realized'] / sampling['E_samp_exact']),
                         second_order_E_samp_over_err_after_minus_E_adm=geometric_mean(group['E_samp_second_order_realized'] / after.where(after > 0)),
                         rotation_lowered=int((group['E_after'] <= group['E_before'] + 1e-12).sum()),
                         largest_E0_bag_minus_E_before=float(group['E0_bag_minus_E_before'].abs().max()),
                         largest_recorded_d_res_difference=float(group['recorded_d_res_largest_relative_difference'].max())))
    return pd.DataFrame(rows)


def markdown(frame: pd.DataFrame, digits: int = 3) -> str:
    """A table as GitHub markdown, numbers to ``digits`` significant figures."""
    def cell(value):
        if isinstance(value, (float, np.floating)):
            return '' if not np.isfinite(value) else f'{value:.{digits}g}'
        return str(value)
    lines = ['| ' + ' | '.join(map(str, frame.columns)) + ' |', '|' + '---|' * len(frame.columns)]
    lines += ['| ' + ' | '.join(cell(v) for v in row) + ' |' for row in frame.itertuples(index=False)]
    return '\n'.join(lines)


def readout(output: Path, names: list[str]) -> None:
    """Every table of the read-out from the run tables ``<output>/<name>_runs.csv``: written to ``<output>/readout.md`` and as CSVs."""
    table = pd.concat([pd.read_csv(output / f'{name}_runs.csv', dtype={'system': str}) for name in names], ignore_index=True)
    table['system'] = table['system'].map(lambda s: f'{float(s):.2f}' if s.replace('.', '', 1).isdigit() else s)
    issues = table[table['issue'].notna()] if 'issue' in table else table.iloc[:0]
    table = with_predictions(table[table['issue'].isna()] if 'issue' in table else table)
    core = select_core(table)
    constants = admission_constants(core)
    checks = second_order_check(core)
    calibrated = calibration(core)
    prescribed = prescriptions(core, constants, output)
    values = function_value(prescribed)
    for name, frame in (('admission_constants', constants), ('second_order_check', checks), ('calibration', calibrated),
                        ('prescriptions', prescribed), ('function_value', values)):
        frame.to_csv(output / f'readout_{name}.csv', index=False)
    text = ['# Read-out of the error bound (plan docs/unsolved/plan_2026-11-23_error_bound_delta_gamma.md)', '',
            f'Runs: {len(table)} computed, {len(issues)} not done; core set {len(core)}.', '',
            '## T1 admission constants', markdown(constants), '', '## T1 and T2 (a) second order', markdown(checks), '',
            '## T2 (b) and T3 calibration and tightness', markdown(calibrated), '', '## The function', markdown(values), '',
            '## Prescriptions per epsilon_2', markdown(prescribed)]
    if len(issues):
        text += ['', '## Not done', *[f'- {row.system} {row.design} b={row.b} eps2={row.admission_threshold} replicate {row.replicate}: {row.issue}'
                                     for row in issues.itertuples()]]
    (output / 'readout.md').write_text('\n'.join(text) + '\n')


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('study', nargs='+', help='one study to compute, or with --readout the studies whose run tables to read')
    parser.add_argument('--output', required=True, help='where the per-run results go (never the report or the sweep root)')
    parser.add_argument('--readout', action='store_true', help='read the run tables already computed in --output instead of computing')
    parser.add_argument('--select', choices=['core', 'all'], default='core')
    parser.add_argument('--systems', nargs='*', help='only these systems')
    parser.add_argument('--limit', type=int, help='only the first runs (timing)')
    parser.add_argument('--designs', nargs='*', help='only these shot policies (factorial_runs design)')
    parser.add_argument('--no-exact-admission', action='store_true', help='skip the two subspace solves of arm A (E_adm exact)')
    args = parser.parse_args(argv)
    output = Path(args.output)
    if args.readout:
        readout(output, [load_study(path).name for path in args.study])
        print(output / 'readout.md')
        return
    study = load_study(args.study[0])
    runs = grid_runs(study)
    runs = select_core(runs) if args.select == 'core' else runs
    if args.systems:
        runs = runs[runs.system.isin(args.systems)]
    if args.designs:
        runs = runs[runs.design.isin(args.designs)]
    if args.limit:
        runs = runs.sort_values(['system', 'design', 'b', 'admission_threshold', 'replicate']).head(args.limit)
    table = compute(study, runs, output, exact_admission=not args.no_exact_admission)
    table.to_csv(output / f'{study.name}_runs.csv', index=False)
    print(f'{len(table)} runs, {int(table.get("issue", pd.Series(dtype=str)).notna().sum())} not done; {output / f"{study.name}_runs.csv"}')


if __name__ == '__main__':
    main()
