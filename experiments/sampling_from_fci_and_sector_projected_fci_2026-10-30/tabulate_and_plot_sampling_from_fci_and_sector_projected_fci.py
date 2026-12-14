"""Tables and figures of README.md, the report of this folder's study and of the supporting study ../optimizing_sampling_wave_functions_with_fci_2026-10-31.
Run from the repo root with .venv/bin/python after both runners' stages. Reads the cells, the recorded runs, tables/sector_floors_at_1e7_shots.csv and the HCI
scans of the but_why study; no sampling, no solves. Writes tables/ and figures/ in this folder.

Energies are E - E_FCI (mHa). Before the rotation: the final solve in the FCIDUMP's orbitals. After the rotation: the pipeline's final orbital rotation of that
state (analytical, at most 20 macro-iterations), from the record for QSENSE and from the rotate stage for this folder's arms. HCI is never rotated, as in the
paper's figures; plain HCI is the lowest root of any spin, "closed" is each HCI state completed under spin. The supporting study's arms are before the rotation
and at R = 3 only. A curve is one arm at one setting across budgets (or target sizes): geometric means of size, error and shots over its replicates, in
ascending size. A size at a target error is interpolated log-log at the curve's first crossing, its shots with it; 'met at its smallest point' means the curve
starts below the target, so those values are upper bounds. HCI: the smallest state on the grid at or below the target, never interpolated across a threshold jump.
"""
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SUPPORT = HERE.parent / 'optimizing_sampling_wave_functions_with_fci_2026-10-31'
sys.path.insert(0, str(HERE))
import simulate_sampling_from_fci_and_sector_projected_fci as main
from simulate_sampling_from_fci_and_sector_projected_fci import CASES, MAIN_CASES, L, recorded_run, system_of

from notebooks import plot_style as style
from sqdlab import plots

TABLES, FIGURES = HERE / 'tables', HERE / 'figures'
INTERPRETATION = L.OUT / 'interpretation_2026-10-30'
HCI_GAP_STUDY = L.REPO / 'experiments/fe2s2_hci_threshold_gap_2026-10-22'
RECORDED_SHOTS = (10**4, 10**5, 10**6, 10**7)
ROUNDS = (3, 5)
REPLICATES = (1, 2, 3)
FIGURE_ROUNDS = SUPPORT_ROUNDS = 3
TOP_SHOTS = 10**7
CHEMICAL_ACCURACY_MHA = 1.6
COMMON_TARGET_MHA = 0.1
FONT_SCALE = 1.4
ERROR_COLUMN = {'before': 'error_mha', 'after': 'error_after_rotation_mha'}
SYSTEM_TITLES = {'N2 1.50 A, no seniority cap': 'N$_2$ (10e,10o), 1.50 Å', 'N2 2.50 A, no seniority cap': 'N$_2$ (10e,10o), 2.50 Å', 'Fe2S2': 'Fe$_2$S$_2$ (10e,10o)',
                 'N2 1.50 A, seniority <= 6': 'N$_2$ (10e,10o), 1.50 Å, seniority ≤ 6', 'N2 2.50 A, seniority <= 6': 'N$_2$ (10e,10o), 2.50 Å, seniority ≤ 6'}
FILE_STEMS = {'N2 1.50 A, no seniority cap': 'n2_10o10e_1.50A', 'N2 2.50 A, no seniority cap': 'n2_10o10e_2.50A', 'Fe2S2': 'fe2s2_10o10e',
              'N2 1.50 A, seniority <= 6': 'n2_10o10e_1.50A_seniority_le6', 'N2 2.50 A, seniority <= 6': 'n2_10o10e_2.50A_seniority_le6'}
# the five arms: name in tables, legend entry, colour, marker and line. "Uniform": every UCSF state of the uniform baseline's family the same shots, one batch.
# "Adaptive sectors and shots": both adaptive steps of the headline pipeline, sector admission and shot allocation. Both are defined in the figures' box. Colours:
# the headline figures' blue (adaptive) and red (uniform) for QSENSE; projected FCI dashed
MAIN_ARMS = {'recorded_qsense_uniform': ('QSENSE, uniform', 'QSENSE: UCSF states; uniform shots (recorded runs)', '#E3170A', '^', '-'),
             'recorded_qsense': ('QSENSE, adaptive', 'QSENSE: UCSF states; adaptive sectors and shots (recorded runs)', '#1F51FF', 'o', '-'),
             'projected_fci_uniform': ('Projected FCI, uniform', 'Projected FCI: P$_s$|FCI⟩ in each sector; uniform shots', style.CB_ORANGE, 'v', '--'),
             'projected_fci_adaptive': ('Projected FCI, adaptive', 'Projected FCI: P$_s$|FCI⟩ in each sector; adaptive sectors and shots', style.CB_GREEN, 's', '--'),
             'fci_state': ('FCI state', 'FCI state: |c$_d$|$^2$ over all SDs; one batch, no sectors', 'black', 'D', '-')}
RECORDED_ARMS = {'recorded_qsense_uniform': 'uniform', 'recorded_qsense': 'fully adaptive'}       # but_why_lib's names of the recorded runs
UNIFORM_FAMILY = {'N2 1.50 A, no seniority cap': 'Ω ∈ {0, 2, 4, 6}', 'N2 2.50 A, no seniority cap': 'Ω ∈ {0, 2, 4, 6}', 'Fe2S2': 'every seniority',
                  'N2 1.50 A, seniority <= 6': 'Ω ∈ {0, 2, 4, 6}', 'N2 2.50 A, seniority <= 6': 'Ω ∈ {0, 2, 4, 6}'}
ADAPTIVE = ('adaptive sectors: admission by D$_\\mathrm{res}$ > 1e-6 Ha$^2$ | adaptive shots: allocation by exact PT without amplitude access | '
            'spin-targeted (S = 0), spin completion between rounds')


def uniform_text(case: str) -> str:
    return f'uniform shots: one batch, every UCSF state of {UNIFORM_FAMILY[case]} the same shots'
FCI_STATE_WITHOUT_SPIN_COMPLETION = 'FCI state, no spin completion (lowest root of any spin)'
HCI_NAMES = {'hci_hf': 'HCI, HF seed', 'hci_af': 'HCI, AF seed', 'hci_hf_closed': 'HCI, HF seed, closed under spin', 'hci_af_closed': 'HCI, AF seed, closed under spin',
             'hci_af_iterates': 'HCI, AF seed, growth iterates'}
HCI_STYLES = {'HCI, HF seed': (style.CB_PURPLE, '-'), 'HCI, HF seed, closed under spin': (style.CB_PURPLE, '--'), 'HCI, AF seed': ('#7F7F7F', '-'),
              'HCI, AF seed, closed under spin': ('#7F7F7F', '--')}      # owner: HCI pink (HF seed) and grey (AF seed)


# ── inputs ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def recorded_rows() -> pd.DataFrame:
    """Every recorded uniform and adaptive QSENSE run of each case: size and errors before and after the rotation from its record, the composition of S from
    its final state."""
    rows = []
    for case in CASES:
        reference = system_of(case)
        for rounds in (None, *ROUNDS):
            arm = 'recorded_qsense_uniform' if rounds is None else 'recorded_qsense'
            for shots in RECORDED_SHOTS:
                for replicate in REPLICATES:
                    found = recorded_run(case, rounds, shots, replicate)
                    if found is None:
                        continue
                    system, row = found
                    result = dict(arm=arm, case=case, rounds=rounds, shots=shots, replicate=replicate, seed=int(L.record_config(row)['seed']), dim=int(row.dim),
                                  error_mha=1e3 * (row.E_before - reference.fci.energy), error_after_rotation_mha=1e3 * (row.E_after - reference.fci.energy))
                    if rounds is not None:
                        history = L.run_history(system, RECORDED_ARMS[arm], rounds, shots, replicate)
                        result.update(funded_sectors=int((history.groupby('uid').shots_round_total.sum() > 0).sum()), admitted_sectors=int(history[history.active == 1].uid.nunique()))
                    try:
                        state = L.qsense_final_state(system, RECORDED_ARMS[arm], rounds, shots, replicate)
                    except L.MissingCachedResult:      # a run without an exported final state: no composition
                        rows.append(result)
                        continue
                    composition = L.composition(reference.fci_coefficients, state.addresses, main.AMPLITUDE_CUTOFF)
                    rows.append(dict(**result, fci_weight_outside=1 - float(reference.fci_weights[state.addresses].sum()), above_cutoff=composition['above_cutoff'],
                                     below_per_above=composition['below_per_above']))
    frame = pd.DataFrame(rows)
    if (frame.error_after_rotation_mha > frame.error_mha + 1e-5).any():
        raise ValueError('a recorded rotation raised the energy')
    return frame


def main_cells() -> pd.DataFrame:
    """This folder's cells of the arms in the report; the controls must have reproduced their runs before and after the rotation."""
    cells = main.collect()
    controls = cells[cells.arm.str.startswith('control_')]
    if (set(controls.arm) != {'control_recorded_ucsf_states', 'control_recorded_ucsf_uniform'}
            or not (controls.same_sds_in_same_order.astype(bool) & controls.same_shots_every_round.astype(bool)).all()
            or not (controls.energy_after_rotation_difference_from_record_ha.abs() <= main.ROTATION_CONTROL_TOL_HA).all()):
        raise SystemExit('a control cell is not identical to its recorded run, is not rotated yet, or a kind of control is missing')
    cells = cells[cells.arm.isin(['fci_state', 'projected_fci_uniform', 'projected_fci_adaptive'])]
    if cells.error_after_rotation_mha.isna().any():
        raise SystemExit('cells without a rotated energy: run the rotate stage first')
    return cells


def support_cells() -> tuple[pd.DataFrame, pd.DataFrame]:
    """(every cell of the supporting study, its backward-elimination steps). Rankings other than e_C / |C| were dropped from the report."""
    rows, elimination = [], []
    for path in sorted((SUPPORT / 'cells').glob('*.json')):
        loaded = json.loads(path.read_text())
        (elimination.extend(loaded) if isinstance(loaded, list) else rows.append(loaded))
    cells = pd.DataFrame(rows)
    cells = cells[(cells.arm != 'deterministic_ranking') | (cells.ranking == 'energy_per_sd')]
    cells.to_csv(SUPPORT / 'cells.csv', index=False)
    return cells, pd.DataFrame(elimination)


def hci_curves(key: str) -> dict[str, pd.DataFrame]:
    """{name: dim, error_mha, ascending dim}: converged HF, and for Fe2S2 converged AF, every scan of the but_why study; closed under spin; Fe2S2's AF growth iterates,
    lowest so far. Points at FCI itself (error at solver noise) are left out: they are not points of a log-log curve."""
    system = {'1.50': 'N2 10o 1.50', '2.50': 'N2 10o 2.50', 'fe2s2': 'Fe2S2 10o'}[key]
    scans = [pd.read_csv(INTERPRETATION / name).rename(columns={'err_mHa': 'error_mha'}) for name in ('hci_chem_scan.csv', 'hci_chem_fine.csv')]
    states = pd.read_csv(L.OUT / 'tables_2026-10-30/hci_states.csv').assign(error_mha=lambda d: 1e3 * d.energy_error)
    plain = pd.concat([table[table.system == system][['seed', 'dim', 'error_mha']] for table in (*scans, states)])
    if key != 'fe2s2':
        scan = pd.read_csv(INTERPRETATION / f'hci_uncapped_scan_{key}.csv').rename(columns={'err': 'error_mha'}).assign(seed='hf')
        plain = pd.concat([plain, scan[['seed', 'dim', 'error_mha']]])
    closed = pd.read_csv(L.OUT / 'followup_2026-10-30/tables/hci_spin_completed.csv')
    closed = closed[closed.system == system].rename(columns={'completed_sds': 'dim', 'completed_error_mha': 'error_mha'})
    curves = {f'hci_{seed}': plain[plain.seed == seed] for seed in plain.seed.unique()}
    curves |= {f'hci_{seed}_closed': closed[closed.seed == seed] for seed in closed.seed.unique()}
    if key == 'fe2s2':
        paths = pd.concat([pd.read_csv(HCI_GAP_STUDY / name) for name in ('fe2s2_hci_trajectories.csv', 'fe2s2_hci_log_spaced_trajectories.csv')])
        path = paths[paths.seed == 'af'].rename(columns={'err_mHa': 'error_mha'}).sort_values('dim')
        curves['hci_af_iterates'] = path[path.error_mha == path.error_mha.cummin()]
    return {HCI_NAMES[name]: reference_curve(curve) for name, curve in curves.items()}


# ── curves and the read-outs of a curve ──────────────────────────────────────────────────────────────────────────────────────────────────────

def curve(frame: pd.DataFrame, error: str = 'error_mha', by: str = 'shots') -> pd.DataFrame:
    """Per value of ``by``: geometric means over the replicates of size, error and shots, and the replicate count; ascending size."""
    if not len(frame):
        return pd.DataFrame(columns=['dim', 'error_mha', 'shots', 'replicates'])
    if (frame[error] <= 0).any():
        raise ValueError('an error at or below zero cannot enter a geometric mean')
    shots = frame.shots_used if 'shots_used' in frame and frame.shots_used.notna().all() else frame.shots
    data = frame.assign(log_dim=np.log(frame.dim.astype(float)), log_error=np.log(frame[error].astype(float)), log_shots=np.log(np.maximum(shots.astype(float), 1.0)))
    grouped = data.groupby(by, as_index=False).agg(log_dim=('log_dim', 'mean'), log_error=('log_error', 'mean'), log_shots=('log_shots', 'mean'),
                                                     replicates=('replicate', 'nunique') if 'replicate' in data else ('log_dim', 'size'))
    return pd.DataFrame(dict(dim=np.exp(grouped.log_dim), error_mha=np.exp(grouped.log_error), shots=np.exp(grouped.log_shots), replicates=grouped.replicates)).sort_values('dim', ignore_index=True)


def reference_curve(frame: pd.DataFrame) -> pd.DataFrame:
    """A curve without replicates or shots (HCI, no sampling). The whole set is FCI itself, an error at solver noise of either sign: left out."""
    kept = frame[frame.error_mha > 1e-6]
    return pd.DataFrame(dict(dim=kept.dim.astype(float), error_mha=kept.error_mha.astype(float), shots=0.0, replicates=1)).drop_duplicates('dim').sort_values('dim', ignore_index=True)


def at_target(points: pd.DataFrame, target: float, grid: bool = False) -> dict:
    """SDs and shots at this error. ``grid`` (HCI): the smallest state at or below it. Else log-log at the first downward crossing along ascending size."""
    if grid:
        meets = points.dim[points.error_mha <= target]
        return dict(SDs=float(meets.min()), shots=np.nan, status='smallest state on the grid') if len(meets) else dict(SDs=np.nan, shots=np.nan, status='not reached on the grid')
    if not len(points):
        return dict(SDs=np.nan, shots=np.nan, status='no data')
    errors = np.log(points.error_mha.to_numpy())
    goal = np.log(target) + 1e-9        # slack: a run's own geometric mean is a target
    if errors[0] <= goal:
        return dict(SDs=float(points.dim.iloc[0]), shots=float(points.shots.iloc[0]), status='met at its smallest point')
    crossing = np.flatnonzero((errors[:-1] > goal) & (errors[1:] <= goal))
    if not len(crossing):
        return dict(SDs=np.nan, shots=np.nan, status=f'not reached (lowest {points.error_mha.min():.3f} mHa)')
    i = crossing[0]
    fraction = (errors[i] - goal) / (errors[i] - errors[i + 1])
    interpolate = lambda values: float(np.exp(np.log(values[i]) + fraction * (np.log(values[i + 1]) - np.log(values[i])))) if values[i] > 0 and values[i + 1] > 0 else 0.0
    return dict(SDs=interpolate(points.dim.to_numpy()), shots=interpolate(points.shots.to_numpy()), status='reached')


def error_at_size(points: pd.DataFrame, size: float, grid: bool = False) -> float:
    """The error at this size: log-log inside the curve's range, NaN outside it. ``grid`` (HCI): its largest state at or below the size."""
    if grid:
        below = points[points.dim <= size]
        return float(below.error_mha.iloc[-1]) if len(below) else float('nan')
    if len(points) and points.dim.min() <= size <= points.dim.max():
        return float(np.exp(np.interp(np.log(size), np.log(points.dim), np.log(points.error_mha))))
    return float('nan')


def short(shots: float) -> str:
    """1e4, 3e3: a shot count as the tables write it."""
    return f'{shots:.0e}'.replace('e+0', 'e')


def arm_rows(cells: pd.DataFrame, recorded: pd.DataFrame, arm: str, case: str, rounds: int) -> pd.DataFrame:
    """The rows of one arm at a case; ``rounds`` selects the adaptive arms' R, the uniform arms and the FCI state have none."""
    if arm == 'recorded_qsense':
        return recorded[(recorded.arm == arm) & (recorded.case == case) & (recorded.rounds == rounds)]
    if arm == 'recorded_qsense_uniform':
        return recorded[(recorded.arm == arm) & (recorded.case == case)]
    if arm == 'fci_state':      # one law per geometry: the FCI state knows no seniority cap
        geometry = next(c for c in MAIN_CASES if CASES[c][1] == CASES[case][1])
        return cells[(cells.arm == 'fci_state') & (cells.case == geometry)]
    if arm == 'projected_fci_uniform':
        return cells[(cells.arm == arm) & (cells.case == case)]
    return cells[(cells.arm == arm) & (cells.case == case) & (cells.rounds == rounds)]


def main_curves(cells: pd.DataFrame, recorded: pd.DataFrame, case: str, rounds: int, stage: str) -> dict[str, pd.DataFrame]:
    """The five arms (and, before the rotation, the FCI state without spin completion) at one R of the adaptive arms and one rotation stage, beside HCI (never
    rotated). The uniform arms and the FCI state are the same at every R."""
    curves = {MAIN_ARMS[arm][0]: curve(arm_rows(cells, recorded, arm, case, rounds), ERROR_COLUMN[stage]) for arm in MAIN_ARMS}
    if stage == 'before':
        fci = arm_rows(cells, recorded, 'fci_state', case, rounds).dropna(subset=['dim_without_spin_completion'])
        curves[FCI_STATE_WITHOUT_SPIN_COMPLETION] = curve(fci.assign(dim=fci.dim_without_spin_completion, error_mha=fci.error_without_spin_completion_mha))
    return curves | hci_curves(CASES[case][1])


SUPPORT_NAMES = {'P1 sharpened, α = 0.75': ('sharpened_fci_global', dict(exponent=0.75)), 'P1 sharpened, α = 1.5': ('sharpened_fci_global', dict(exponent=1.5)),
                 'P1 sharpened, α = 2': ('sharpened_fci_global', dict(exponent=2.0)),
                 'P1 sharpened, α = 1.5, in the adaptive pipeline': ('sharpened_fci_adaptive', dict(exponent=1.5)),
                 'P1 sharpened, α = 2, in the adaptive pipeline': ('sharpened_fci_adaptive', dict(exponent=2.0)),
                 'P2 energy per SD, one batch': ('energy_per_sd_global', {}), 'P2 energy per SD, in the adaptive pipeline': ('energy_per_sd_adaptive', {}),
                 'P3a circuit fit to FCI, in the adaptive pipeline': ('circuit_fit_to_fci_adaptive', {})}


def support_curves(cells: pd.DataFrame, elimination: pd.DataFrame, case: str) -> dict[str, pd.DataFrame]:
    """The supporting study's curves of one system, before the rotation, R = 3 where rounds apply."""
    own = cells[cells.case == case]
    curves = {}
    for name, (arm, settings) in SUPPORT_NAMES.items():
        chosen = own[own.arm == arm]
        for key, value in settings.items():
            chosen = chosen[chosen[key] == value]
        curves[name] = curve(chosen)
    water = own[own.arm == 'water_filling_global']
    for shots in sorted(water.shots.unique()):
        curves[f'P2 water-filling, N = {short(shots)}'] = curve(water[water.shots == shots], by='target_size')      # several targets a low N cannot reach share one law
    curves['P3b circuit angles and shots for energy per SD'] = curve(own[own.arm == 'circuit_energy_per_sd'], by='target_size')
    curves['No sampling: configurations ranked by e_C/|C|'] = reference_curve(own[own.arm == 'deterministic_ranking'])
    curves['No sampling: backward elimination'] = reference_curve(elimination[elimination.case == case])
    return curves


# ── tables ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def recorded_top(recorded: pd.DataFrame, arm: str, case: str, rounds: int, stage: str) -> tuple[float, float]:
    """(geometric-mean size, geometric-mean error) of a recorded QSENSE arm at TOP_SHOTS: the targets of the comparisons at this case, R and stage."""
    top = arm_rows(None, recorded, arm, case, rounds)
    top = top[top.shots == TOP_SHOTS]
    return float(np.exp(np.log(top.dim).mean())), float(np.exp(np.log(top[ERROR_COLUMN[stage]]).mean()))


def every_curve(cells, recorded, support, elimination) -> list[tuple[str, int, str, str, pd.DataFrame]]:
    """(case, R, stage, curve name, points): the main arms at every case, R and stage; the supporting curves at R = 3 before the rotation."""
    found = []
    for case in CASES:
        for rounds in ROUNDS:
            for stage in ERROR_COLUMN:
                found += [(case, rounds, stage, name, points) for name, points in main_curves(cells, recorded, case, rounds, stage).items()]
        if case in MAIN_CASES:
            found += [(case, SUPPORT_ROUNDS, 'before', name, points) for name, points in support_curves(support, elimination, case).items()]
    return found


REFERENCES = {'recorded_qsense_uniform': 'QSENSE uniform', 'recorded_qsense': 'QSENSE adaptive'}      # the recorded arms whose 1e7 runs set targets and sizes


def target_table(curves: list, recorded: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for case, rounds, stage, name, points in curves:
        targets = {f'{label} at {short(TOP_SHOTS)} shots': recorded_top(recorded, arm, case, rounds, stage)[1] for arm, label in REFERENCES.items()}
        targets |= {'chemical accuracy': CHEMICAL_ACCURACY_MHA, f'{COMMON_TARGET_MHA} mHa': COMMON_TARGET_MHA}
        for target, error in targets.items():
            rows.append(dict(case=case, R=rounds, rotation=stage, target=target, target_error_mHa=error, curve=name, **at_target(points, error, grid=name.startswith('HCI')),
                             replicates=int(points.replicates.max()) if len(points) else 0))
    return pd.DataFrame(rows)


def equal_size_table(curves: list, recorded: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for case, rounds, stage, name, points in curves:
        for arm, label in REFERENCES.items():
            size, recorded_error = recorded_top(recorded, arm, case, rounds, stage)
            rows.append(dict(case=case, R=rounds, rotation=stage, size_of=f'{label} at {short(TOP_SHOTS)} shots', size_SDs=size, its_error_mHa=recorded_error, curve=name,
                             error_mHa=error_at_size(points, size, grid=name.startswith('HCI'))))
    return pd.DataFrame(rows)


def per_replicate_table(cells: pd.DataFrame, recorded: pd.DataFrame) -> pd.DataFrame:
    """Every replicate of the five arms at TOP_SHOTS. The uniform arms and the FCI state have no rounds (R empty); the FCI state has no sectors either and is
    one set of rows per geometry."""
    columns = ['dim', 'error_mha', 'error_after_rotation_mha', 'fci_weight_outside', 'above_cutoff', 'below_per_above', 'admitted_sectors', 'funded_sectors']
    rows = [recorded[recorded.shots == TOP_SHOTS].assign(method=lambda d: d.arm.map(lambda arm: MAIN_ARMS[arm][0]))]
    for arm in ('projected_fci_uniform', 'projected_fci_adaptive', 'fci_state'):
        rows.append(cells[(cells.arm == arm) & (cells.shots == TOP_SHOTS)].assign(method=MAIN_ARMS[arm][0]))
    frame = pd.concat(rows, ignore_index=True)
    frame = frame[['case', 'rounds', 'method', 'replicate', 'seed', *columns, 'rotation_macro_iterations', 'rotation_converged']]
    return frame.rename(columns=dict(rounds='R', dim='SDs_in_S', error_mha='error_before_rotation_mHa', error_after_rotation_mha='error_after_rotation_mHa',
                                     fci_weight_outside='FCI_weight_outside_S', above_cutoff='SDs_above_cutoff_1e-3', below_per_above='SDs_below_per_SD_above_cutoff'))


def first_order_table(cells: pd.DataFrame) -> pd.DataFrame:
    """The first-order model against the solve, where an arm predicted (one-batch laws and the circuit-and-shots arm)."""
    chosen = cells[cells.predicted_missing_first_order_energy_mha.notna()].copy()
    chosen['predicted_over_solved_error'] = chosen.predicted_missing_first_order_energy_mha / chosen.error_mha
    chosen['predicted_over_solved_size'] = chosen.predicted_size_sds / chosen.dim
    return chosen.groupby(['case', 'arm'], as_index=False).agg(cells=('error_mha', 'size'), **{f'{what}_{statistic}': (f'predicted_over_solved_{what}', statistic)
                                                                                             for what in ('error', 'size') for statistic in ('min', 'median', 'max')})


def circuit_fit_table() -> pd.DataFrame:
    """Classical fidelity of each sector's configuration law with FCI's, weighted by the sector's FCI weight: the fixed-reference UCSF state of the cache and the
    angles fitted to FCI, by rotation count and in all."""
    rows = []
    for case in MAIN_CASES:
        fit = pd.DataFrame(json.loads((SUPPORT / 'cache' / f'circuit_fit_to_fci__{main.case_name(case)}.json').read_text()))
        fit = fit[fit.fci_weight > 0]
        for rotations, group in [*fit.groupby('rotations'), ('all', fit)]:
            weight = group.fci_weight.to_numpy()
            rows.append(dict(case=case, rotations=rotations, sectors=len(group), fci_weight=weight.sum(),
                             fidelity_fixed_reference_angles=float((weight * group.fidelity_fixed_reference).sum() / weight.sum()),
                             fidelity_fitted_angles=float((weight * group.fidelity_fit).sum() / weight.sum()), lowest_fidelity_fitted=float(group.fidelity_fit.min()),
                             unreachable_configurations_fixed_reference=int(group.unreachable_configurations_fixed_reference.sum()),
                             unreachable_configurations_fitted=int(group.unreachable_configurations_fit.sum())))
    return pd.DataFrame(rows)


# ── figures ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def hci_lines(ax, curves: dict[str, pd.DataFrame]) -> None:
    """Converged-HCI curves. No converged state exists inside a threshold jump, so no line crosses one (size ratio above 1.5)."""
    for name, (color, line) in HCI_STYLES.items():
        if name in curves:
            sizes, errors = curves[name].dim.to_numpy(float), curves[name].error_mha.to_numpy(float)
            at = np.flatnonzero(sizes[1:] / sizes[:-1] > 1.5) + 1
            ax.plot(np.insert(sizes, at, np.nan), np.insert(errors, at, np.nan), color=color, ls=line, lw=1.6, zorder=1, label=name, gid=plots.REFERENCE)


def log_axes(ax, xlabel: str) -> None:
    plots.reference_line(ax, CHEMICAL_ACCURACY_MHA, 'chem. acc.', vertical=False)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.grid(True, which='major', color='0.9', lw=0.6, zorder=0)
    ax.set_xlabel(xlabel)


def legend_under(fig, axes) -> None:
    """One legend under the figure, every labelled curve once, the labels as written. (sqdlab's legend_below moves parts shared by every entry to the
    report's box, which these figures do not have: the label would lose them.)"""
    entries = {}
    for ax in np.ravel(axes):
        for handle, label in zip(*ax.get_legend_handles_labels()):
            entries.setdefault(label, handle)
    fig.legend(list(entries.values()), list(entries), loc='outside lower center', ncol=1, frameon=False, fontsize=plots.LEGEND_SIZE)


STAGE_TITLES = {'before': 'Before orbital rotation (FCIDUMP orbitals)', 'after': 'After orbital rotation (analytical, ≤ 20 macro-iterations)'}


def main_figure(cells: pd.DataFrame, recorded: pd.DataFrame, case: str, stage: str, rounds: int = FIGURE_ROUNDS) -> None:
    """One rotation stage: error against shots (left) and against SDs (right), one error axis for both; replicates as small marks. HCI is the same
    unrotated grid in both stages' figures."""
    fig, axes = plots.grid(1, 2, panel=(4.6, 6.0), sharey=True)      # the height holds the legend too
    shots_panel, sds_panel = axes[0]
    error = ERROR_COLUMN[stage]
    lowest = np.inf
    for arm, (_, label, color, marker, line) in MAIN_ARMS.items():
        chosen = arm_rows(cells, recorded, arm, case, rounds)
        points = curve(chosen, error)
        lowest = min(lowest, float(points.error_mha.min()))
        for ax, x in ((shots_panel, 'shots'), (sds_panel, 'dim')):
            ax.scatter(chosen[x], chosen[error], s=14, color=color, marker=marker, alpha=0.35, linewidths=0, zorder=2)
            ordered = points.sort_values(x)
            ax.plot(ordered[x], ordered.error_mha, color=color, marker=marker, ms=7, ls=line, lw=1.8, mec='white', mew=0.8, zorder=3, label=label)
    hci_lines(sds_panel, hci_curves(CASES[case][1]))
    log_axes(shots_panel, 'Shots')
    log_axes(sds_panel, 'SDs in the final solve')
    sds_panel.set_xlim(300, 7e4)       # the whole space is 63,504 SDs: the uniform arms reach most of it
    shots_panel.set_ylim(max(0.5 * lowest, 1e-5), 100)       # the sampled arms' lowest point; HCI's tail below it is not in question here
    shots_panel.set_ylabel('E − E$_\\mathrm{FCI}$ (mHa)')
    fig.suptitle(STAGE_TITLES[stage], fontsize=plots.TITLE_SIZE)
    legend_under(fig, axes)
    capped_r5 = '; recorded QSENSE at 1e5 and 1e6 shots: 1' if rounds == 5 and 'seniority <= 6' in case else ''
    plots.fixed_box(fig, [f'{SYSTEM_TITLES[case]} | {uniform_text(case)} | R = {rounds} | {ADAPTIVE} | HCI: no orbital rotation, 1 state per threshold | '
                          f'Replicates: 3 (small marks){capped_r5}; lines: geometric means'])
    plots.name_reference_lines(fig)
    plots.save(fig, FIGURES / f'{FILE_STEMS[case]}_error_vs_shots_and_sds_{stage}_rotation_rounds{rounds}')


# panel title: {curve name in the tables: (legend entry, colour, marker)}. Every curve of the left panel runs in the adaptive pipeline, so its entries name only the
# sector states; every curve of the right panel is one batch, its shots chosen with the law
SUPPORT_PANELS = {'Only the sector states change\n(adaptive sectors and shots, R = 3)': {
                      'QSENSE, adaptive': ('QSENSE: UCSF states (recorded runs)', '#1F51FF', 'o'),
                      'Projected FCI, adaptive': ('Projected FCI: P$_s$|FCI⟩ in each sector', style.CB_GREEN, 's'),
                      'P2 energy per SD, in the adaptive pipeline': ('P2: e$_C$/|C| in each sector', style.CB_VERMIL, '^'),
                      'P3a circuit fit to FCI, in the adaptive pipeline': ('P3a: same circuits, angles fit to FCI', '#7B2CBF', 'd'),
                      'P1 sharpened, α = 1.5, in the adaptive pipeline': ('P1: sharpened FCI, α = 1.5', '#A6761D', 'v')},
                  'Law and shots chosen together\n(one batch, no rounds)': {
                      'FCI state': ('FCI state: |c$_d$|$^2$ over all SDs', 'black', 'D'),
                      'P2 water-filling, N = 1e4': ('P2: water-filling, 1e4 shots', style.CB_SKY, '<'),
                      'P3b circuit angles and shots for energy per SD': ('P3b: same circuits, angles and shots trained', '#3C096C', 'h'),
                      'P2 energy per SD, one batch': ('P2: e$_C$/|C| over all configurations', '#8B5A2B', 'P')}}


def support_figure(curves: dict[str, pd.DataFrame], case: str) -> None:
    """Error against SDs, before the rotation: the supporting study's laws beside this study's arms, the best no-sampling selection and HCI. The legend has one
    column per panel, under it, with every curve of that panel."""
    fig, axes = plots.grid(1, 2, panel=(4.6, 7.0), sharex=True, sharey=True)      # the height holds the legend too
    columns = []
    for ax, (title, members) in zip(axes[0], SUPPORT_PANELS.items()):
        for name, (label, color, marker) in members.items():
            points = curves[name]
            ax.plot(points.dim, points.error_mha, color=color, marker=marker, ms=6, lw=1.6, mec='white', mew=0.7, zorder=3, label=label)
        best = curves['No sampling: backward elimination']
        ax.plot(best.dim, best.error_mha, color='0.15', lw=1.0, ls=(0, (1, 1)), zorder=2, label='No sampling: backward elimination')
        hci_lines(ax, curves)
        log_axes(ax, 'SDs in the final solve')
        ax.set_title(title, fontsize=plots.TITLE_SIZE)
        ax.set_xlim(200, 4e4)
        ax.set_ylim(3e-3, 30)
        columns.append(list(zip(*ax.get_legend_handles_labels())))
    rows = max(len(column) for column in columns)
    blank = (plt.Line2D([], [], alpha=0), ' ')
    entries = [entry for column in columns for entry in column + [blank] * (rows - len(column))]      # a legend fills its columns first
    fig.legend(*zip(*entries), loc='outside lower center', ncol=2, frameon=False, fontsize=0.85 * plots.LEGEND_SIZE)
    axes[0, 0].set_ylabel('E − E$_\\mathrm{FCI}$ (mHa)')
    plots.fixed_box(fig, [f'{SYSTEM_TITLES[case]} | before orbital rotation | given the FCI state: e$_C$ = c$_C^T$(H$_{{CC}}$ − E$_\\mathrm{{FCI}}$)c$_C$ | '
                          f'{ADAPTIVE} | Replicates: 3, geometric means; no-sampling line and HCI: 1 | HCI: no orbital rotation'])
    plots.name_reference_lines(fig)
    plots.save(fig, FIGURES / f'{FILE_STEMS[case]}_fci_informed_sampling_laws_error_vs_sds')


if __name__ == '__main__':
    TABLES.mkdir(exist_ok=True)
    FIGURES.mkdir(exist_ok=True)
    cells, recorded = main_cells(), recorded_rows()
    support, elimination = support_cells()
    curves = every_curve(cells, recorded, support, elimination)
    target_table(curves, recorded).to_csv(TABLES / 'sds_and_shots_at_target_errors.csv', index=False)
    equal_size_table(curves, recorded).to_csv(TABLES / 'error_at_the_recorded_size.csv', index=False)
    per_replicate_table(cells, recorded).to_csv(TABLES / 'per_replicate_at_1e7_shots.csv', index=False)
    first_order_table(support).to_csv(TABLES / 'first_order_model_against_the_solve.csv', index=False)
    circuit_fit_table().to_csv(TABLES / 'circuit_fit_quality.csv', index=False)
    plots.set_font_scale(FONT_SCALE)
    style.apply_style()
    for case in CASES:
        for stage in ERROR_COLUMN:
            main_figure(cells, recorded, case, stage)
    for case in MAIN_CASES:
        support_figure({name: points for c, rounds, stage, name, points in curves if c == case and rounds == SUPPORT_ROUNDS and stage == 'before'}, case)
    print('written:', sorted(path.name for path in (*TABLES.iterdir(), *FIGURES.glob('*.png'))))
