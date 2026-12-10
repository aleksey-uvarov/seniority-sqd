"""sqdlab.error_bound, the kernel of the bound on a run's error at probability 1 - gamma (plan
docs/unsolved/plan_2026-11-23_error_bound_delta_gamma.md).

Checked:
- the miss probabilities of configurations against prod (1 - P_C)^shots by hand, an undrawable and a certain configuration;
- the union bound's quantile and costly set by hand, in both orders (the declared cost order and the amended ratio order), and both quantile bounds at least the exact (1 - gamma) quantile: of independent
  misses (every outcome enumerated) and of the negatively associated misses of one multinomial (simulated);
- the shots factor: the union condition just met at the factor found, the closed form above it, inf for an undrawable costly
  configuration, Bernstein's factor reaching its target;
- the admission certificate on two excluded sectors by hand (D_res / Delta_S equal to the EN-PT2 energy of the sector);
- the subspace solver: the whole H4 space gives the FCI energy, S = 0.
"""
import itertools
import os

import numpy as np
import pytest

from sqdlab import error_bound as bound

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH_H4 = os.path.join(ROOT, 'benchmark_parallelizations', 'bench_h4.fcidump')


def test_miss_probabilities_by_hand():
    configurations = np.array([0, 0, 1, 2, 3])
    batches = [(np.array([0, 1, 2]), np.array([0.25, 0.25, 0.5]), 3),       # P = 0.5 on C0, 0.5 on C1
               (np.array([2, 3]), np.array([0.2, 0.8]), 2),                  # P = 0.2 on C1, 0.8 on C2
               (np.array([3]), np.array([1.0]), 0)]                          # funded with no shot: draws nothing
    log_miss = bound.configuration_miss_log_probabilities(batches, configurations, 4)
    assert np.allclose(np.exp(log_miss), [0.5 ** 3, 0.5 ** 3 * 0.8 ** 2, 0.2 ** 2, 1.0])
    assert log_miss[3] == 0                       # never drawable: exactly 0, the certain cost
    certain = bound.configuration_miss_log_probabilities([(np.array([4]), np.array([1.0]), 1)], np.arange(5), 5)
    assert certain[4] == -np.inf


def test_union_bound_by_hand():
    costs, misses = np.array([5.0, 3.0, 1.0]), np.array([0.01, 0.02, 0.5])
    out = bound.union_bound_quantile(costs, np.log(misses), 0.05)
    assert out['quantile'] == 1.0 and out['costly'] == 2 and np.isclose(out['smallest_log_exposure'], -np.log(0.02))
    assert bound.union_bound_quantile(costs, np.log(misses), 0.02)['quantile'] == 4.0
    assert bound.union_bound_quantile(costs, np.log(misses), 0.005)['quantile'] == 9.0       # nothing can be promised
    # one costly configuration that is often missed: the declared cost order ends K at it, the ratio order promises the rest
    costs, misses = np.array([5.0, 1.0, 1.0, 1.0]), np.array([0.5, 1e-6, 1e-6, 1e-6])
    assert bound.union_bound_quantile(costs, np.log(misses), 0.1, order='cost')['quantile'] == 8.0
    assert bound.union_bound_quantile(costs, np.log(misses), 0.1)['quantile'] == 5.0


def exact_quantile(costs: np.ndarray, misses: np.ndarray, gamma: float) -> float:
    """The (1 - gamma) quantile of sum e_C X_C, X_C independent Bernoulli(pi_C), every outcome enumerated."""
    values, probabilities = [], []
    for outcome in itertools.product((0, 1), repeat=len(costs)):
        x = np.array(outcome)
        values.append(float(costs @ x))
        probabilities.append(float(np.prod(np.where(x, misses, 1 - misses))))
    order = np.argsort(values)
    cumulative = np.cumsum(np.array(probabilities)[order])
    return float(np.array(values)[order][np.searchsorted(cumulative, 1 - gamma - 1e-12)])


@pytest.mark.parametrize('gamma', [0.35, 0.1, 0.01])
def test_bounds_cover_the_exact_quantile_of_independent_misses(gamma):
    rng = np.random.default_rng(7)
    for _ in range(20):
        costs = rng.exponential(size=10) ** 2
        misses = rng.uniform(0, 0.6, size=10) ** 2
        exact = exact_quantile(costs, misses, gamma)
        assert bound.union_bound_quantile(costs, np.log(misses), gamma)['quantile'] >= exact - 1e-12
        assert bound.bernstein_quantile(costs, np.log(misses), gamma) >= exact - 1e-12


@pytest.mark.parametrize('gamma', [0.35, 0.1])
def test_bounds_cover_the_quantile_of_multinomial_misses(gamma):
    """One state drawn N times over 8 configurations: the misses are negatively associated, not independent."""
    rng = np.random.default_rng(11)
    p = np.array([0.4, 0.2, 0.15, 0.1, 0.08, 0.04, 0.02, 0.01])
    costs = np.array([1.0, 0.8, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05])
    shots = 60
    log_miss = bound.configuration_miss_log_probabilities([(np.arange(8), p, shots)], np.arange(8), 8)
    counts = rng.multinomial(shots, p, size=200_000)
    simulated = np.quantile((counts == 0) @ costs, 1 - gamma)
    assert np.allclose(np.mean(counts == 0, axis=0), np.exp(log_miss), atol=3e-3)
    assert bound.union_bound_quantile(costs, log_miss, gamma)['quantile'] >= simulated
    assert bound.bernstein_quantile(costs, log_miss, gamma) >= simulated


def test_shots_factors():
    costs = np.array([5.0, 3.0, 1.0, 0.5])
    log_miss = np.log(np.array([0.3, 0.6, 0.9, 1.0 - 1e-9]))
    out = bound.union_bound_shots_factor(costs, log_miss, 0.1, target=1.6)       # K = the two costliest (1 + 0.5 <= 1.6)
    assert out['costly'] == 2
    f = out['factor']
    assert np.exp(f * log_miss[:2]).sum() <= 0.1 < np.exp(0.99 * f * log_miss[:2]).sum()
    assert out['closed_form_factor'] >= f
    assert bound.union_bound_quantile(costs, f * log_miss, 0.1)['quantile'] <= 1.6
    undrawable = log_miss.copy()
    undrawable[1] = 0.0
    assert bound.union_bound_shots_factor(costs, undrawable, 0.1, target=1.6)['factor'] == np.inf
    assert bound.smallest_shots_factor(costs, undrawable, 0.1, target=1.6) == np.inf          # 3 Ha certainly paid
    # an undrawable configuration whose cost fits the target: left to the tail first (amended), while the declared cost order
    # puts it in K
    costs_2, log_miss_2 = np.array([5.0, 1.2, 1.0, 0.5]), np.log(np.array([0.3, 1.0, 0.9, 0.95]))
    assert np.isfinite(bound.union_bound_shots_factor(costs_2, log_miss_2, 0.1, target=1.6)['factor'])
    assert bound.union_bound_shots_factor(costs_2, log_miss_2, 0.1, target=1.6, order='cost')['factor'] == np.inf
    g = bound.smallest_shots_factor(costs, log_miss, 0.1, target=1.6)
    assert np.isfinite(g) and bound.bernstein_quantile(costs, g * log_miss, 0.1) <= 1.6


def test_certificate_on_two_excluded_sectors():
    sectors = np.array([0, 0, 1, 1, 2, 2])
    excluded = np.array([False, True, True])
    sigma = np.array([9.0, 9.0, 0.1, 0.2, 0.3, 0.0])
    diagonal = np.array([0.0, 0.0, 1.0, 2.0, 0.5, 3.0])
    out = bound.admission_certificate(sectors, excluded, sigma, diagonal, energy=0.0)
    d_res = {1: 0.1 ** 2 + 0.2 ** 2, 2: 0.3 ** 2}
    delta = {1: d_res[1] / (0.1 ** 2 / 1.0 + 0.2 ** 2 / 2.0), 2: 0.5}         # the D_res-weighted harmonic mean of H_dd - E0
    assert np.isclose(out['certificate'], d_res[1] / delta[1] + d_res[2] / delta[2])
    assert np.isclose(out['summed_d_res'], d_res[1] + d_res[2]) and out['connected_sectors'] == 2 and out['intruders'] == 0


def test_subspace_solver_reaches_fci_on_h4():
    if not os.path.exists(BENCH_H4):
        pytest.skip('H4 benchmark FCIDUMP not present')
    from pyscf import fci
    from pyscf.tools import fcidump
    from sqdlab.subspace_states import FullSpaceHamiltonian
    data = fcidump.read(BENCH_H4, verbose=False)
    energy = fci.direct_spin1.kernel(data['H1'], data['H2'], int(data['NORB']), (2, 2))[0] + data['ECORE']
    hamiltonian = FullSpaceHamiltonian.from_fcidump(BENCH_H4, (2, 2))
    out = bound.subspace_ground_energy(hamiltonian, np.arange(hamiltonian.size))
    assert abs(out['energy'] - energy) < 1e-9 and abs(out['s2']) < 1e-8


def test_subspace_solver_raises_when_davidson_does_not_converge():
    if not os.path.exists(BENCH_H4):
        pytest.skip('H4 benchmark FCIDUMP not present')
    from sqdlab.subspace_states import FullSpaceHamiltonian
    hamiltonian = FullSpaceHamiltonian.from_fcidump(BENCH_H4, (2, 2))
    with pytest.raises(RuntimeError, match='did not converge'):
        bound.subspace_ground_energy(hamiltonian, np.arange(hamiltonian.size), max_cycle=1)


GRID_STUDY = os.path.join(ROOT, 'studies', 'n2_10o_rounds_and_shots_decided_during_the_run_grid.toml')


def test_states_built_at_admission_give_the_recorded_draws():
    """bug ledger O-41: a grid run's states, seed and admitted (rebuilt through SectorStatesAtAdmission from the caches), drawn again with the
    run's per-state streams, give every state's recorded seen_count in every round."""
    import pandas as pd
    from sqdlab.config import load_study
    from sqdlab.error_bound_runs import grid_runs, redraw_mismatches, run_files
    from sqdlab.ucsf_states import RunStates
    try:
        runs = grid_runs(load_study(GRID_STUDY))
    except (FileNotFoundError, OSError, ValueError):
        pytest.skip('the grid report is not present')
    row = runs[(runs.system == '2.50') & (runs.design == 'highest_scored_state_gets_b') & (runs.b == 1000)].iloc[0]
    try:
        files = run_files(row)
    except (FileNotFoundError, OSError):
        pytest.skip('the grid run files are not present')
    history = pd.read_csv(files['history'])
    with np.load(files['psi0']) as exported:
        exported = {k: exported[k] for k in exported.files}
    states_of_run = RunStates(files['config'])
    assert states_of_run.states_built_at_admission
    active = {int(r): g.loc[g['active'] == 1, 'uid'].astype(str).tolist() for r, g in history.groupby('round')}
    states, missing = states_of_run.round_preparations(active, history, exported)
    assert not any(missing.values())
    assert max(len(s) for s in states.values()) > 1          # admitted states, not the seed alone
    assert redraw_mismatches(states, history, int(files['config']['seed'])) == 0
