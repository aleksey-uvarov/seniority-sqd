"""Would better states to sample from give lower energies and fewer determinants? (owner, 2026-10-30; merged report: README.md of this folder)

Shots are simulated from two ideal states instead of the UCSF states. Everything after the draw is the pipeline's: spin completion, the lowest singlet on the SDs
(main.py's ground_state, tol 1e-8) in the FCIDUMP's orbitals, then the pipeline's final orbital rotation (main.py --rotate_orbitals: micro-CASSCF on the fixed SDs,
analytical gradient, at most 20 macro-iterations, singlet re-solves), the recorded runs' own settings. Arms:

  fci_state                        Shots from |c_d|^2 of the FCI state, over every SD, one batch: no sectors, no rounds, no shot allocation (the law never moves).
  projected_fci_uniform            The recorded uniform baseline (main.py without --adaptive_sampling: one batch, every state of its UCSF family the same shots,
                                   per-state seeds) with each sector's UCSF state replaced by the FCI state projected on that sector and normalized,
                                   |P_s> = P_s|FCI> / ||P_s|FCI>||. The family is the uniform baseline's: in N2 its seniorities 0, 2, 4, 6 (the owner's choice for the
                                   uniform arm, 2026-10-31), in Fe2S2 every seniority. Every state of the pool gets N // (states in the pool) shots.
  projected_fci_adaptive           The headline pipeline with the projected states: adaptive_sample with the recorded runs' settings, so adaptive sector admission
                                   (D_res > 1e-6 Ha^2) and adaptive shot allocation (exact PT without amplitude access), spin targeting, spin completion between rounds.
                                   No psi_0 rebuild: there are no angles to rebuild.
  control_recorded_ucsf_states     The adaptive pipeline with the run's own UCSF states and psi_0 rebuild. Must reproduce the recorded run exactly (same SDs in the
                                   same order, same shots per round, same energy before and after the rotation), else the comparison means nothing. Reads the
                                   rebuild cache of the recorded run: pick cells that have one.
  control_recorded_ucsf_uniform    The uniform draw with the run's own UCSF states and seed: must give the recorded uniform run's SDs and energies.

R: 3 or 5 for the adaptive arms, None (R0 in cell names) for the uniform ones and the FCI state. A sector whose FCI amplitudes are all at or below
FCI_NUMERICAL_ZERO has no projected state (symmetry-forbidden in N2) and leaves the pool. Phases do not change
draws, but the replaced coefficients stay in the UCSF states' interleaved convention, so that <P_s|H|P_s> and the admission diagnostics are right;
check_projected_states tests that against the full-space Hamiltonian.

Stages: cells (the arms; a new cell is rotated too), rotate (adds the rotated energy to stored cells that lack it), floors (E(A) of the admitted sectors of the
runs at 1e7 shots, before and after the rotation). Run from the repo root with .venv/bin/python (never `uv run`). A finished cell is kept in cells/ and never
recomputed. Results stay in this folder.
"""
import argparse
import contextlib
import json
import os
import subprocess
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache
from pathlib import Path

for variable in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS', 'PYCI_NUM_THREADS'):
    os.environ[variable] = '1'      # one core per cell, as sqdlab's sweeps

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO), str(REPO / 'notebooks')]
os.chdir(REPO)

import but_why_lib as L
from sqdlab import subspace_states as kernel
from sqdlab.config import load_study
from sqdlab.load import load_runs
from sqdlab.round_states import file_hash
from sqdlab.ucsf_states import RunStates, run_arguments

CELLS = HERE / 'cells'
LOGS = HERE / 'logs'
FOLLOWUP = 'experiments/but_why_2026-10-29/followup_2026-10-30'
# no cap: the uncapped study of 2026-10-31, which reproduces the but_why follow-up's no-cap runs at 1e7 bit for bit and adds 1e4-1e6.
# capped: a verbatim copy, since studies/n2_10o_end_to_end.toml became the uncapped study on 2026-10-31
N2_NO_CAP, N2_CAPPED, FE2S2 = 'studies/n2_10o_end_to_end.toml', 'studies/old_adhoc_and_neg/n2_10o_end_to_end_seniority_capped_2026-10-22.toml', 'studies/fe2s2_10o_end_to_end.toml'
# case: its studies, in the order a recorded run is looked for, and the system's key. The first holds the case's FCI reference.
CASES = {'N2 1.50 A, no seniority cap': ((N2_NO_CAP,), '1.50'),
         'N2 2.50 A, no seniority cap': ((N2_NO_CAP,), '2.50'),
         'Fe2S2': ((FE2S2,), 'fe2s2'),
         'N2 1.50 A, seniority <= 6': ((N2_CAPPED, f'{FOLLOWUP}/n2_10o_capped_with_export.toml'), '1.50'),
         'N2 2.50 A, seniority <= 6': ((N2_CAPPED, f'{FOLLOWUP}/n2_10o_capped_with_export.toml'), '2.50')}
MAIN_CASES = ('N2 1.50 A, no seniority cap', 'N2 2.50 A, no seniority cap', 'Fe2S2')      # the paper's algorithm has no global seniority cap; the capped cases are an appendix
ARMS = ('fci_state', 'projected_fci_uniform', 'projected_fci_adaptive', 'control_recorded_ucsf_states', 'control_recorded_ucsf_uniform')
SOLVER_TOL = 1e-8               # the recorded runs' eigensolver_tol
ROTATION_GRADIENT_METHOD, ROTATION_MAX_MACRO = 'analytical', 20     # the recorded runs' pp_rot analytical_max20
# The rotation stops at 20 macro-iterations unconverged, and where it stops depends on the order of the determinants (summation order): on the control
# N2 1.50 A seniority <= 6, R = 3, 1e5, replicate 2, the sorted order ends 1.48e-6 Ha below the record and the record's own order 2.9e-8 Ha below it
# (2026-11-02); the other six controls agree within 6e-11 Ha. A control after the rotation is held to this, not to the solver's 1e-8 Ha.
ROTATION_CONTROL_TOL_HA = 1e-5
AMPLITUDE_CUTOFF = 1e-3         # |c_d| above it: "above cutoff" SDs, as in the but_why tables
TEMPLATE_SHOTS = 10**7          # a cell without a recorded run takes its settings from the recorded run at this budget, replicate 1
FLOOR_SHOTS = 10**7


@lru_cache(maxsize=None)
def system_of_study(toml: str, key: str) -> L.System:
    study = load_study(REPO / toml)
    return L.System(toml, study, key, load_runs(study)[0])


def system_of(case: str) -> L.System:
    """The case's system in its first study: the FCI reference, FCIDUMP and determinant layout every arm uses."""
    return system_of_study(CASES[case][0][0], CASES[case][1])


def recorded_run(case: str, rounds: int | None, shots: int, replicate: int):
    """(system, record) of the recorded run of ``case``, from the first of its studies that has it; None if none does. ``rounds`` None: the uniform baseline
    (every UCSF state the same shots, one batch, spin-targeted final solve), else the adaptive headline at R = ``rounds``."""
    arm = 'uniform' if rounds is None else 'fully adaptive'
    tomls, key = CASES[case]
    for toml in tomls:
        system = system_of_study(toml, key)
        if L.has_run(system, arm, rounds, shots, replicate):
            return system, L.run_row(system, arm, rounds, shots, replicate)
    return None


def run_config(case: str, rounds: int | None, shots: int, replicate: int, seed: int) -> dict:
    """The recorded settings at this cell: the recorded run's at (rounds, TEMPLATE_SHOTS, replicate 1), this cell's shots and seed (and rounds)."""
    _, row = recorded_run(case, rounds, TEMPLATE_SHOTS, 1)
    config = L.record_config(row)
    if not (config['enforce_spin_symmetry'] and config['per_state_seeding'] and (rounds is None or config['enrich_between_rounds'])):
        raise ValueError(f'{case}, R = {rounds}: the recorded settings are not the headline\'s')
    if not (config['rotate_orbitals'] and config['rotation_gradient_method'] == ROTATION_GRADIENT_METHOD and int(config['rotation_max_macro']) == ROTATION_MAX_MACRO):
        raise ValueError(f'{case}: the recorded rotation is not {ROTATION_GRADIENT_METHOD}, {ROTATION_MAX_MACRO} macro-iterations')
    return {**config, 'shots': shots, 'seed': seed} | ({} if rounds is None else {'adaptive_n_rounds': rounds})


@lru_cache(maxsize=None)
def projected_states(case: str, rounds: int | None) -> tuple[list, list[str], np.ndarray]:
    """(tagged states, uids of the sectors without a projected state, <P_s|H|P_s>) of the case's UCSF family, in its order: the adaptive runs' family at
    R = ``rounds``, the uniform baseline's at None."""
    from csf_span_screen import ucsf_diagonal_energies
    from utils_sample_reallocation_optimized import pyci_to_interleaved_phase
    system = system_of(case)
    family = RunStates(run_config(case, rounds, TEMPLATE_SHOTS, 1, 0))
    tagged, without_weight = [], []
    for ucsf, uid in zip(family.ucsfs, family.uids):
        occupations = np.asarray(ucsf[0])
        alpha, beta = kernel.occupation_strings(occupations)
        addresses = system.addresses(alpha, beta)
        if len(addresses) != system.sector_sizes[int(alpha[0] ^ beta[0])]:
            raise ValueError(f'{case}: {uid} does not list its whole sector, so its projection would not be P_s|FCI>')
        coefficients = system.fci_coefficients[addresses]
        if np.abs(coefficients).max() <= L.FCI_NUMERICAL_ZERO:
            without_weight.append(uid)
            continue
        tagged.append(([ucsf[0], ucsf[1], pyci_to_interleaved_phase(occupations) * coefficients / np.linalg.norm(coefficients)], uid))
    nelec = sum(system.fci.hamiltonian.nelec)
    return tagged, without_weight, ucsf_diagonal_energies([state for state, _ in tagged], str(REPO / system.fcidump), nelec)


def check_projected_states(case: str, rounds: int = 3) -> dict:
    """<P_s|H|P_s> through the states' own interleaved coefficients against the full-space Hamiltonian on PySCF's phases, every state. Wrong phases fail here."""
    system = system_of(case)
    tagged, without_weight, energies = projected_states(case, rounds)
    worst, weight = 0.0, 0.0
    for (state, _), energy in zip(tagged, energies):
        addresses = system.addresses(*kernel.occupation_strings(np.asarray(state[0])))
        coefficients = system.fci_coefficients[addresses]
        weight += float(coefficients @ coefficients)
        vector = kernel.embed(coefficients / np.linalg.norm(coefficients), addresses, system.fci.hamiltonian.size)
        worst = max(worst, abs(system.fci.hamiltonian.energy(vector) - energy))
    if worst > 1e-9:
        raise ValueError(f'{case}: <P_s|H|P_s> differs from the full-space value by {worst:.2e} Ha')
    return dict(case=case, states=len(tagged), sectors_without_projected_state=len(without_weight), fci_weight_in_pool=weight, worst_diagonal_energy_difference_ha=worst)


def final_solve(system: L.System, addresses: np.ndarray, total_spin: int | None = 0) -> L.State:
    """The lowest singlet (``total_spin`` None: lowest root of any spin) on these SDs, as main.py's final solve: PyCI, ground_state, SOLVER_TOL."""
    import pyci
    from utils_sample_reallocation_optimized import ground_state
    wfn, op = L.pyci_subspace_wavefunction(system, addresses)
    energy, coefficients = ground_state(op, wfn, pyci.hamiltonian(str(REPO / system.fcidump)).ecore, tol=SOLVER_TOL, total_spin=total_spin)
    return L.State(addresses, L.normalized_coefficients(coefficients), energy)


@lru_cache(maxsize=None)
def spatial_integrals(fcidump: str) -> tuple:
    from orbital_rotation_utils import load_spatial_integrals_from_fcidump
    return load_spatial_integrals_from_fcidump(str(REPO / fcidump))


def rotate_orbitals(system: L.System, state: L.State) -> dict:
    """main.py --rotate_orbitals on a final state: micro-CASSCF on its fixed SDs, the recorded runs' settings, singlet re-solves. Reproduces recorded E_after
    within 6e-11 Ha in six controls, 1.5e-6 Ha in the seventh (ROTATION_CONTROL_TOL_HA). Variational: refused if the rotated energy is above the state's."""
    from orbital_rotation_utils import micro_casscf, pyci_spin_square
    ecore, one_body, two_body = spatial_integrals(system.fcidump)
    wfn, _ = L.pyci_subspace_wavefunction(system, state.addresses)
    result = micro_casscf(one_body, two_body, ecore, wfn, state.coefficients, gradient_method=ROTATION_GRADIENT_METHOD, max_macro=ROTATION_MAX_MACRO,
                          eigensolver_tol=SOLVER_TOL, verbose=False, total_spin=0)
    if result['E_final'] > state.energy + 1e-8:
        raise ValueError(f'rotated energy {result["E_final"]:.10f} above the unrotated {state.energy:.10f}')
    return dict(energy_after_rotation_ha=float(result['E_final']), error_after_rotation_mha=1e3 * (result['E_final'] - system.fci.energy),
                spin_square_after_rotation=pyci_spin_square(result['wfn'], result['coeffs']), rotation_macro_iterations=int(result['n_macro']),
                rotation_converged=bool(result['converged']))


def spin_completion(system: L.System, drawn: np.ndarray) -> np.ndarray:
    """Every SD of the spatial configurations of ``drawn``, the set utilcsf.spin_complete_determinant_list gives (L.run_spaces checks that on recorded runs)."""
    configurations = system.fci.configurations
    return np.flatnonzero(np.isin(configurations, configurations[drawn]))


def state_row(system: L.System, state: L.State, drawn: np.ndarray | int) -> dict:
    """What every arm reports about its final state before the rotation. The ratio to HCI is left to the collecting table, where every grid is read once."""
    diagnostics = system.diagnostics(state)
    composition = L.composition(system.fci_coefficients, state.addresses, AMPLITUDE_CUTOFF)
    return dict(draws=int(drawn if np.isscalar(drawn) else len(drawn)), dim=diagnostics['dim'], error_mha=1e3 * diagnostics['energy_error'],
                spin_square=diagnostics['spin_square'], fidelity=diagnostics['fidelity'], fci_weight_outside=1 - diagnostics['captured_weight'],
                energy_check_ha=diagnostics['energy_check'], above_cutoff=composition['above_cutoff'], below_cutoff=composition['below_cutoff'],
                below_per_above=composition['below_per_above'], sectors_in_solve=len(np.unique(system.open_shell_patterns[state.addresses])))


def run_fci_state(case: str, shots: int, seed: int) -> tuple[dict, L.State]:
    system = system_of(case)
    drawn = np.flatnonzero(np.random.default_rng(seed).multinomial(shots, system.fci_weights))
    state = final_solve(system, spin_completion(system, drawn))
    row = state_row(system, state, drawn)
    if len(drawn) >= 2:     # what spin completion costs and buys. Lowest root of any spin, as plain HCI
        without = final_solve(system, drawn, total_spin=None)
        row.update(dim_without_spin_completion=len(drawn), error_without_spin_completion_mha=1e3 * (without.energy - system.fci.energy),
                   spin_square_without_spin_completion=system.spin_square(without))
    return row, state


def run_pipeline(case: str, config: dict, tagged: list, diagonal_energies: np.ndarray, rebuild, rebuild_admitted_only: bool):
    """adaptive_sample with main.py's arguments for the headline's settings (main.py's __main__, the "en" branch). Returns its four results."""
    import main
    from utils_sample_reallocation_optimized import ReoptScorerArgs, adaptive_sample, make_en_scorer, make_pyci_diagonalizer
    from utilcsf import spin_complete_determinant_list
    args = run_arguments(config)
    if args.adaptive_sampling_scorer != 'en' or config['explicit_access_to_qsense_amplitudes'] is not False or args.first_round_uniform_frac is not None:
        raise ValueError(f'{case}: only the headline (exact PT without amplitude access, no first-round fraction) is set up here')
    _, Enuc, obt, tbt, _, nelec, _ = main.load_molecular_data(args.input, mo_energy_file=args.mo_energy_file, orbene_source=args.orbene_source)
    seniorities = [int(s) for s in args.seniorities.split(',')] if args.seniorities is not None else None
    schedule_options = main.round_schedule_options(args, seniorities, nelec)
    scorer_args = ReoptScorerArgs(Enuc=Enuc, obt=obt, tbt=tbt, fcidump_path=args.input, nelec=nelec, eigensolver_tol=args.eigensolver_tol,
                                  explicit_access_to_qsense_amplitudes=False)
    scorer_args.diagonalize_fn = make_pyci_diagonalizer(args.input, nelec, total_spin=main.TOTAL_SPIN)
    return adaptive_sample(
        tagged_states=tagged, total_shots=args.shots, wisdom={uid: args.shots // len(tagged) for _, uid in tagged}, scorer=make_en_scorer(scorer_args),
        rng=np.random.default_rng(args.seed), scorer_args=scorer_args, n_rounds=args.adaptive_n_rounds, enrich_list_fn=spin_complete_determinant_list,
        per_state_seed=args.seed, first_round_uniform_frac=None, sector_of={uid: int(uid.rsplit('lead_sen=', 1)[1]) for _, uid in tagged},
        sector_admission_scorer=args.sector_admission_scorer, sector_admission_threshold=args.sector_admission_threshold,
        ucsf_diagonal_energy_by_uid={uid: float(e) for (_, uid), e in zip(tagged, diagonal_energies)}, rebuild_candidates_fn=rebuild,
        rebuild_admitted_only=rebuild_admitted_only, **schedule_options)


def bag_addresses(system: L.System, bag: list) -> np.ndarray:
    return system.addresses(*kernel.occupation_strings(np.array([sd[0][0] for sd in bag])))


def pipeline_row(system: L.System, bag: list, history: list[dict], summary: list[dict]) -> tuple[dict, L.State, pd.DataFrame]:
    """The final state and the numbers of a pipeline run, with its per-state round history (states that got shots or were scored only)."""
    state = final_solve(system, spin_completion(system, bag_addresses(system, bag)))
    frame = pd.DataFrame(history)
    last = frame[frame['round'] == frame['round'].max()]
    row = state_row(system, state, int(last.seen_count.sum()))
    row.update(admitted_sectors=int(last.active.sum()), funded_sectors=int((frame.groupby('uid').shots_round_total.sum() > 0).sum()),
               round_energies_ha=json.dumps([r['E0'] for r in summary]), round_bag_sizes=json.dumps([r['cumulative_unique_dets'] for r in summary]))
    return row, state, frame[(frame.shots_round_total > 0) | frame.admission_score.notna()]


def run_projected_fci_adaptive(case: str, rounds: int, shots: int, seed: int) -> tuple[dict, L.State, pd.DataFrame]:
    tagged, without_weight, energies = projected_states(case, rounds)
    bag, _, history, summary = run_pipeline(case, run_config(case, rounds, shots, 1, seed), tagged, energies, None, False)
    row, state, frame = pipeline_row(system_of(case), bag, history, summary)
    return dict(**row, sectors_without_projected_state=len(without_weight)), state, frame


def run_control(case: str, rounds: int, shots: int, replicate: int) -> tuple[dict, L.State, pd.DataFrame]:
    """The recorded run again, through run_pipeline. Raises unless it comes out identical."""
    from csf_span_screen import ucsf_diagonal_energies
    run_system, row = recorded_run(case, rounds, shots, replicate)
    system = system_of(case)
    config = L.record_config(row)
    family = RunStates(config)
    tagged = list(zip(family.ucsfs, family.uids))
    energies = ucsf_diagonal_energies(family.ucsfs, str(REPO / system.fcidump), sum(system.fci.hamiltonian.nelec))
    bag, _, history, summary = run_pipeline(case, config, tagged, energies, family.builder, family.rebuild_admitted_only)
    frame_row, state, frame = pipeline_row(system, bag, history, summary)
    recorded = L.run_spaces(run_system, 'fully adaptive', rounds, shots, replicate)
    recorded_history = L.run_history(run_system, 'fully adaptive', rounds, shots, replicate)
    new = pd.DataFrame(history).sort_values(['round', 'uid']).reset_index(drop=True)
    old = recorded_history.sort_values(['round', 'uid']).reset_index(drop=True)
    same_bag = np.array_equal(bag_addresses(system, bag), recorded.bag)
    same_shots = new.shots_round_total.tolist() == old.shots_round_total.tolist() and new.uid.tolist() == old.uid.tolist()
    energy_difference = state.energy - float(row.E_before)
    if not (same_bag and same_shots and abs(energy_difference) <= L.ENERGY_TOL_HA):
        raise ValueError(f'{case}: control failed: same bag {same_bag}, same shots {same_shots}, energy difference {energy_difference:.2e} Ha')
    return dict(**frame_row, same_sds_in_same_order=same_bag, same_shots_every_round=same_shots, energy_difference_from_record_ha=energy_difference), state, frame


def uniform_draw(tagged: list, shots: int, seed: int) -> list:
    """main.py without --adaptive_sampling: N // (number of states) shots on every state, per-state seeds [seed, 0, i] (--per_state_seeding), honest
    sampling of |c|^2; the distinct SDs, in the order first drawn."""
    from main import sample_from_csf
    unique = {}
    for i_state, (state, _) in enumerate(tagged):
        for sd in sample_from_csf(state, n_shots=shots // len(tagged), method='honest', rng=np.random.default_rng([seed, 0, i_state])):
            unique.setdefault(sd[1][0], sd)
    return list(unique.values())


def run_projected_fci_uniform(case: str, shots: int, seed: int) -> tuple[dict, L.State]:
    system = system_of(case)
    tagged, without_weight, _ = projected_states(case, None)
    drawn = bag_addresses(system, uniform_draw(tagged, shots, seed))
    state = final_solve(system, spin_completion(system, drawn))
    return dict(**state_row(system, state, drawn), funded_sectors=len(tagged), shots_per_state=shots // len(tagged),
                sectors_without_projected_state=len(without_weight)), state


def run_control_uniform(case: str, shots: int, replicate: int) -> tuple[dict, L.State]:
    """The recorded uniform run again, through uniform_draw. Raises unless it gives the same SDs and energy."""
    run_system, row = recorded_run(case, None, shots, replicate)
    system = system_of(case)
    config = L.record_config(row)
    family = RunStates(config)
    drawn = bag_addresses(system, uniform_draw(list(zip(family.ucsfs, family.uids)), shots, int(config['seed'])))
    state = final_solve(system, spin_completion(system, drawn))
    same_bag = np.array_equal(drawn, L.run_spaces(run_system, 'uniform', None, shots, replicate).bag)      # the sample file's order is the order first drawn
    energy_difference = state.energy - float(row.E_before)
    if not (same_bag and len(state.addresses) == int(row.dim) and abs(energy_difference) <= L.ENERGY_TOL_HA):
        raise ValueError(f'{case}: uniform control failed: same SDs {same_bag}, {len(state.addresses)} against {int(row.dim)}, energy difference {energy_difference:.2e} Ha')
    return dict(**state_row(system, state, drawn), same_sds_in_same_order=same_bag, same_shots_every_round=True, energy_difference_from_record_ha=energy_difference), state


def rotation_of_cell(arm: str, case: str, rounds: int | None, shots: int, replicate: int, state: L.State) -> dict:
    """The rotated energy of a cell's final state; a control cell must reproduce the record's E_after."""
    rotated = rotate_orbitals(system_of(case), state)
    if arm.startswith('control_'):
        difference = rotated['energy_after_rotation_ha'] - float(recorded_run(case, rounds, shots, replicate)[1].E_after)
        if abs(difference) > ROTATION_CONTROL_TOL_HA:
            raise ValueError(f'{case}: control failed after the rotation, energy difference {difference:.2e} Ha')
        rotated['energy_after_rotation_difference_from_record_ha'] = difference
    return rotated


def case_name(case: str) -> str:
    return case.replace(' ', '_').replace(',', '').replace('<=', 'le')


def cell_name(arm: str, case: str, rounds: int | None, shots: int, replicate: int) -> str:
    return f'{arm}__{case_name(case)}__R{rounds or 0}__shots{shots}__replicate{replicate}'


def json_value(value):
    return value.item() if hasattr(value, 'item') else str(value)


def run_cell(arm: str, case: str, rounds: int | None, shots: int, replicate: int) -> str:
    """One cell: its row in cells/<name>.json, final state in cells/<name>.npz, per-state rounds in cells/<name>.csv and the run's prints in logs/<name>.log."""
    name = cell_name(arm, case, rounds, shots, replicate)
    seed = zlib.crc32(name.encode())       # the FCI arms pair with nothing: their laws differ, so a recorded seed would share no draws
    start = time.perf_counter()
    with open(LOGS / f'{name}.log', 'w') as log, contextlib.redirect_stdout(log):
        frame = None
        if arm == 'fci_state':
            row, state = run_fci_state(case, shots, seed)
        elif arm == 'projected_fci_uniform':
            row, state = run_projected_fci_uniform(case, shots, seed)
        elif arm == 'projected_fci_adaptive':
            row, state, frame = run_projected_fci_adaptive(case, rounds, shots, seed)
        else:
            row, state, frame = run_control(case, rounds, shots, replicate) if arm == 'control_recorded_ucsf_states' else (*run_control_uniform(case, shots, replicate), None)
            seed = int(L.record_config(recorded_run(case, rounds, shots, replicate)[1])['seed'])
        if abs(row['energy_check_ha']) > 1e-7:
            raise ValueError(f'{name}: the state\'s energy through the full-space Hamiltonian differs by {row["energy_check_ha"]:.2e} Ha')
        row.update(rotation_of_cell(arm, case, rounds, shots, replicate, state))
    np.savez_compressed(CELLS / f'{name}.npz', addresses=state.addresses, coefficients=state.coefficients, energy=state.energy)
    if frame is not None:
        frame.to_csv(CELLS / f'{name}.csv', index=False)
    row = dict(arm=arm, case=case, rounds=rounds, shots=shots, replicate=replicate, seed=seed, seconds=time.perf_counter() - start, **row)
    (CELLS / f'{name}.json').write_text(json.dumps(row, default=json_value))
    return name


def rotate_stored_cell(path: Path) -> str:
    """Adds the rotated energy to a cell computed before the rotation was part of a cell (2026-10-30/31). The stored final state is checked against its row first."""
    row = json.loads(path.read_text())
    data = np.load(path.with_suffix('.npz'))
    state = L.State(data['addresses'], data['coefficients'], float(data['energy']))
    system = system_of(row['case'])
    if len(state.addresses) != row['dim'] or abs(1e3 * (state.energy - system.fci.energy) - row['error_mha']) > 1e-9:
        raise ValueError(f'{path.name}: the stored final state does not match its row')
    start = time.perf_counter()
    with open(LOGS / f'{path.stem}.rotation.log', 'w') as log, contextlib.redirect_stdout(log):
        row.update(rotation_of_cell(row['arm'], row['case'], row['rounds'], row['shots'], row['replicate'], state), rotation_seconds=time.perf_counter() - start)
    path.write_text(json.dumps(row, default=json_value))
    return path.stem


@lru_cache(maxsize=None)
def sector_addresses(case: str, rounds: int) -> dict:
    """{uid: flat addresses of its whole sector} of the case's UCSF family."""
    system = system_of(case)
    family = RunStates(run_config(case, rounds, FLOOR_SHOTS, 1, 0))
    return {uid: system.addresses(*kernel.occupation_strings(np.asarray(ucsf[0]))) for ucsf, uid in zip(family.ucsfs, family.uids)}


def sector_floor(case: str, rounds: int, replicate: int, arm: str) -> dict:
    """E(A): the lowest singlet on every SD of the run's admitted sectors at FLOOR_SHOTS, the floor no draw from those sectors can beat, before and after
    the rotation. ``arm``: the recorded QSENSE run or this folder's projected-FCI cell of the same R and replicate."""
    system, sectors = system_of(case), sector_addresses(case, rounds)
    if arm == 'recorded QSENSE':
        run_system, record = recorded_run(case, rounds, FLOOR_SHOTS, replicate)
        frame, error_of_s = L.run_history(run_system, 'fully adaptive', rounds, FLOOR_SHOTS, replicate), 1e3 * (record.E_before - system.fci.energy)
        error_of_s_after_rotation = 1e3 * (record.E_after - system.fci.energy)
    else:
        name = cell_name('projected_fci_adaptive', case, rounds, FLOOR_SHOTS, replicate)
        frame, cell = pd.read_csv(CELLS / f'{name}.csv'), json.loads((CELLS / f'{name}.json').read_text())
        error_of_s, error_of_s_after_rotation = cell['error_mha'], cell['error_after_rotation_mha']
        if frame[frame.active == 1].uid.nunique() != cell['admitted_sectors']:
            raise ValueError(f'{name}: the admitted sectors in its rounds are not its row\'s')
    admitted = frame[frame.active == 1].uid.unique()      # admitted states stay admitted, so the union over rounds is the last round's admitted set
    addresses = np.sort(np.concatenate([sectors[uid] for uid in admitted]))
    state = final_solve(system, addresses)
    error_on_a = 1e3 * (state.energy - system.fci.energy)
    if error_on_a > error_of_s + 1e-5:
        raise ValueError(f'{case}, R={rounds}, replicate {replicate}, {arm}: {error_on_a} mHa on A is above {error_of_s} mHa on its subset S')
    return dict(case=case, R=rounds, replicate=replicate, arm=arm, shots=FLOOR_SHOTS, admitted_sectors=len(admitted), SDs_in_A=len(addresses), error_on_A_mHa=error_on_a,
                error_of_S_mHa=error_of_s, error_on_A_after_rotation_mHa=rotate_orbitals(system, state)['error_after_rotation_mha'],
                error_of_S_after_rotation_mHa=error_of_s_after_rotation, fci_weight_outside_A=1 - float(system.fci_weights[addresses].sum()))


def run_in_pool(function, tasks: list[tuple], jobs: int) -> list:
    """function(*task) for every task in a pool. A failed task stays failed and visible, the rest go on; raises at the end if any failed."""
    results, failures = [], []
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        futures = {pool.submit(function, *task): task for task in tasks}
        for done, future in enumerate(as_completed(futures), 1):
            try:
                results.append(future.result())
                print(f'{done}/{len(tasks)} {str(results[-1])[:160]}', flush=True)
            except Exception as error:
                failures.append((futures[future], repr(error)))
                print(f'{done}/{len(tasks)} FAILED {futures[future]}: {error!r}', flush=True)
    if failures:
        raise SystemExit(f'{len(failures)} of {len(tasks)} tasks failed: {json.dumps(failures, default=str)[:2000]}')
    return results


def planned_cells(arguments) -> list[tuple]:
    cells = []
    for arm in arguments.arms:
        for case in arguments.cases:
            for shots in arguments.shots:
                for replicate in arguments.replicates:
                    if arm == 'fci_state':
                        if case in MAIN_CASES:      # the FCI state knows no seniority cap
                            cells.append((arm, case, None, shots, replicate))
                        continue
                    if arm == 'projected_fci_uniform' or (arm == 'control_recorded_ucsf_uniform' and recorded_run(case, None, shots, replicate) is not None):
                        cells.append((arm, case, None, shots, replicate))
                        continue
                    if arm == 'control_recorded_ucsf_uniform':
                        continue
                    for rounds in arguments.rounds:
                        if arm == 'projected_fci_adaptive' or recorded_run(case, rounds, shots, replicate) is not None:
                            cells.append((arm, case, rounds, shots, replicate))
    return cells


def provenance(stage: str, folder: Path = HERE, scripts: tuple[Path, ...] = (Path(__file__),), **extra) -> None:
    """<folder>/provenance.json[stage], written when a stage computes something: date, commit, dirty tracked files, hashes of the scripts and of
    but_why_lib.py, and what the stage adds."""
    git = lambda *a: subprocess.run(['git', *a], cwd=REPO, capture_output=True, text=True).stdout.strip()
    path = folder / 'provenance.json'
    stages = json.loads(path.read_text()) if path.exists() else {}
    stages[stage] = dict(date=pd.Timestamp.now().isoformat(timespec='seconds'), commit=git('rev-parse', 'HEAD'),
                         dirty_tracked_files=git('status', '--porcelain', '--untracked-files=no').splitlines(),
                         script_sha256_16={script.name: file_hash(script) for script in scripts}, but_why_lib_sha256_16=L.LIBRARY_SHA, python=sys.executable,
                         solver_tol=SOLVER_TOL, rotation=dict(gradient_method=ROTATION_GRADIENT_METHOD, max_macro=ROTATION_MAX_MACRO), **extra)
    path.write_text(json.dumps(stages, indent=2, default=str))


def collect() -> pd.DataFrame:
    frame = pd.DataFrame([json.loads(path.read_text()) for path in sorted(CELLS.glob('*.json'))])
    frame.to_csv(HERE / 'cells.csv', index=False)
    return frame


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--stage', choices=('cells', 'rotate', 'floors'), default='cells')
    parser.add_argument('--arms', nargs='+', choices=ARMS, default=['fci_state', 'projected_fci_uniform', 'projected_fci_adaptive'])
    parser.add_argument('--cases', nargs='+', choices=list(CASES), default=list(CASES))
    parser.add_argument('--shots', nargs='+', type=lambda text: int(float(text)), default=[10**4, 10**5, 10**6, 10**7])
    parser.add_argument('--rounds', nargs='+', type=int, default=[3, 5])
    parser.add_argument('--replicates', nargs='+', type=int, default=[1, 2, 3])
    parser.add_argument('--jobs', type=int, default=5)
    arguments = parser.parse_args()
    CELLS.mkdir(exist_ok=True)
    LOGS.mkdir(exist_ok=True)
    if arguments.stage == 'cells':
        todo = [cell for cell in planned_cells(arguments) if not (CELLS / f'{cell_name(*cell)}.json').exists()]
        print(f'{len(todo)} cells to run', flush=True)
        if todo:
            provenance('cells', fcidumps={case: dict(path=system_of(case).fcidump, sha256_16=file_hash(REPO / system_of(case).fcidump)) for case in CASES},
                       amplitude_cutoff=AMPLITUDE_CUTOFF, fci_numerical_zero=L.FCI_NUMERICAL_ZERO, projected_state_checks=[check_projected_states(case) for case in CASES])
            run_in_pool(run_cell, todo, arguments.jobs)
    elif arguments.stage == 'rotate':
        rows = {path: json.loads(path.read_text()) for path in sorted(CELLS.glob('*.json'))}
        todo = [(path,) for path, row in rows.items() if row['arm'] in ARMS and 'error_after_rotation_mha' not in row]      # cells of dropped arms are left as they are
        print(f'{len(todo)} cells to rotate', flush=True)
        if todo:
            provenance('rotate')
            run_in_pool(rotate_stored_cell, todo, arguments.jobs)
    else:
        provenance('floors', floor_shots=FLOOR_SHOTS)
        tasks = [(case, rounds, replicate, arm) for case in arguments.cases for rounds in arguments.rounds for replicate in arguments.replicates
                 for arm in ('recorded QSENSE', 'FCI projected on the sectors; adaptive')]
        rows = run_in_pool(sector_floor, tasks, arguments.jobs)
        (HERE / 'tables').mkdir(exist_ok=True)
        pd.DataFrame(rows).sort_values(['case', 'R', 'replicate', 'arm']).to_csv(HERE / 'tables/sector_floors_at_1e7_shots.csv', index=False)
    collect()
