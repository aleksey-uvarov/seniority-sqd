"""Helpers of but_why.ipynb and but_why_appendix.ipynb: why HCI beats adaptive QSENSE-SQD on N2 (10e,10o) and Fe2S2 (10e,10o). What the notebooks
show (views, figures) is in but_why_views.py; everything that feeds a table under TABLES is here, so the code hash of saved_table covers it.

A state is a set of determinants (flat PySCF addresses, sqdlab.subspace_states) with normalized coefficients and an energy. A sector is
the support of one UCSF state: the determinants of one open-shell pattern (alpha XOR beta, a bit per orbital), which labels it. UCSF
supports are disjoint, so a set of sectors holds the sum of its sectors' determinants.

What is kept on disk (a rerun reads it back):
- FCI vectors: sqdlab's cache, results/<study>/cache/fci (sqdlab.references.fci_reference), shared with the reports;
- QSENSE final states: the run's own final-state export, else a re-diagonalization of its sample file by main.py --read_only, rotation off
  (as experiments/sample_repetition_and_zero_coefficients_2026-10-28), kept in OUT/rediagonalized_final_states; either way the state is
  before the final orbital rotation (the FCIDUMP's orbitals, as FCI and HCI) and its energy must equal the record's pre-rotation energy;
- HCI states and subspace energies: OUT/cache/*.npz, named by the FCIDUMP's content hash and the settings (or the determinants' hash).
A miss of the expensive ones (HCI growth, a re-diagonalization, the all-sector UCSF build) raises MissingCachedResult unless
ALLOW_EXPENSIVE_COMPUTATION is set; projected-space solves stay allowed (seconds) and are counted in NEW_SUBSPACE_SOLVES.

Conventions (all of them on one normalized FCI vector, in the FCIDUMP's orbitals; a state after the final orbital rotation is not comparable
determinant by determinant):
- c_d = <D_d|psi_FCI>, w_d = |c_d|^2. Above the amplitude cutoff: I_eps = {d : |c_d| > eps} (equivalently w_d > eps^2; equality is below).
- D_s: every determinant of the (N_alpha, N_beta) universe with open-shell pattern s. A: the union of the admitted D_s. W(X) = sum of w_d on X.
- Full and thresholded weight differ: W_eps(A) = W(A & I_eps), and 1 - W_eps(A) = [1 - W(A)] + W(A - I_eps). Any normalized state on A has
  1 - F >= 1 - W(A); 1 - W_eps(A) bounds the infidelity only of states confined to A & I_eps.
- Roots: subspace_energy and HCI take the lowest root of H on the space, ANY spin; the recorded QSENSE solves target S = 0. A full-sector energy
  therefore bounds its sampled subsets only with that qualification.
- S_draw: the distinct determinants measured directly; S_solve: the determinants the final solve used (S_draw plus spin completion here, no
  injected determinants: run_spaces checks it). S_draw is unavailable for a run without round_psi0 export (a spin partner later drawn cannot
  be told apart), except for the uniform baseline, whose sample file holds the draws alone.
"""
from __future__ import annotations

import contextlib
import hashlib
import io
import json
import os
import sys
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / 'experiments')]
from sqdlab import subspace_states as kernel
from sqdlab.baselines import hci_state
from sqdlab.config import load_study
from sqdlab.layout import REPO_ROOT, repo_relative
from sqdlab.load import load_runs
from sqdlab.round_states import References, file_hash, final_state_path
from sqdlab.ucsf_states import RunStates, interleaved_occupations

# The capped study these results are about. studies/old_adhoc_and_neg/n2_10o_end_to_end.toml became the uncapped study on 2026-10-31, with the same experiment names: this is its verbatim copy from before, same sweep root and results
N2_10O = 'studies/old_adhoc_and_neg/n2_10o_end_to_end_seniority_capped_2026-10-22.toml'
SYSTEMS = {'N2 10o 1.50': (N2_10O, '1.50'), 'N2 10o 2.50': (N2_10O, '2.50'), 'Fe2S2 10o': ('studies/old_adhoc_and_neg/fe2s2_10o_end_to_end.toml', 'fe2s2')}
# N2 (10e,14o) (studies/old_adhoc_and_neg/n2_14o_window0-13_end_to_end_seniority_capped_2026-10-21.toml, '1.50' and '2.50') left out on 2026-10-29: its CSF-span screen drops sectors with
# real FCI weight, and building those needs a pair-order choice (or hours of main.py warm-up)
HEADLINE = 'spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates'
ARMS = {'fully adaptive': (HEADLINE, 'en'),                                     # D_res > 1e-6 admission, exact PT allocation
        'sector selection only': (HEADLINE, 'uniform_sectors'),                 # D_res > 1e-6 admission, shots uniform over admitted states
        'adaptive sampling only': ('spin_all_states_from_round1', 'en'),        # every state from round 1, exact PT allocation
        'uniform': ('uniform_baseline_spin_targeted_final_solve', 'uniform')}   # every state, uniform shots, no rounds
SCOPE_ARMS = [('fully adaptive', 3), ('fully adaptive', 5), ('sector selection only', 3), ('sector selection only', 5), ('adaptive sampling only', 3),
              ('adaptive sampling only', 5), ('uniform', None)]
BUDGETS = [10**4, 10**5, 10**6, 10**7]
FIXED_BUDGETS = [10**4, 10**5, 10**6, 10**7, 10**8]
EPSILONS = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5]     # amplitude cutoffs on |c_FCI|
REMOVAL_CUTOFFS = [3e-3, 1e-3, 3e-4, 1e-4, 3e-5]
TOLERANCE_ABOVE_FULL_SECTOR_ENERGY_HA = 1e-4     # the target E_full(A) + this of the equal-energy table
MISSING_SPLIT_RUNS = [('fully adaptive', 3), ('fully adaptive', 5), ('adaptive sampling only', 3), ('uniform', None)]
HCI_SEED = {'N2 10o 1.50': 'hf', 'N2 10o 2.50': 'hf', 'Fe2S2 10o': 'af'}
_N2_HCI_THRESHOLDS = [1e-2, 5e-3, 3e-3, 2e-3, 1e-3, 7e-4, 5e-4, 4e-4, 3e-4, 2e-4, 1e-4, 5e-5, 3e-5, 2e-5, 1e-5]
# Fe2S2, AF seed: the study's grid (both sides of its converged-dimension jump from 8.2k to 15.0k SDs), then down to 1e-5
HCI_THRESHOLD_GRID = {'N2 10o 1.50': _N2_HCI_THRESHOLDS, 'N2 10o 2.50': _N2_HCI_THRESHOLDS,
                      'Fe2S2 10o': [1.2e-4, 1e-4, 9e-5, 8.069768403005823e-05, 8.069719410696352e-05, 7e-5, 5e-5, 3e-5, 2e-5, 1e-5]}
OUT = REPO / 'experiments' / 'but_why_2026-10-29'
TABLES = OUT / 'tables_2026-10-30'
ENERGY_TOL_HA = 1e-8
STATE_NORM_TOL = 1e-6           # how far a stored state's norm may be from 1 before it is refused rather than renormalized
PROBABILITY_NORM_TOL = 1e-8     # adaptive_sample's own check on a preparation's probabilities
SUBSPACE_SOLVER_TOL = 1e-9      # PyCI's tolerance of every cached energy_* entry (their names do not hold it: changing it needs new names)
# |c_FCI| at or below it is counted as zero. A clean gap only at N2 1.50 A (47,816 SDs up to 3.9e-10). At 2.50 A there is no gap: 35,761 SDs at or
# below 1e-12, 47,820 at or below 1e-9, so a share of "zero" SDs depends on this value there. Those are tiny amplitudes, not solver noise.
FCI_NUMERICAL_ZERO = 1e-12
# Numerical floor of "out of reach": nonzero p below it is never drawn at any budget here (1e8 shots: 1e-12 expected draws). Not the same as p = 0,
# and not always roundoff: N2 2.50 A has p = 4.0e-21 (amplitude 6.3e-11), and angles near pi/2 without the cap give p down to 1e-28.
TINY_PROBABILITY = 1e-20
ALLOW_EXPENSIVE_COMPUTATION = False      # HCI growth, main.py re-diagonalizations and the all-sector UCSF build; off: a miss raises
NEW_SUBSPACE_SOLVES = [0]       # PyCI solves run in this session (cache misses of subspace_energy)


class MissingCachedResult(LookupError):
    """An expensive result is not on disk and ALLOW_EXPENSIVE_COMPUTATION is off."""


def require_expensive_computation(what: str) -> None:
    if not ALLOW_EXPENSIVE_COMPUTATION:
        raise MissingCachedResult(f'{what} is not cached; set but_why_lib.ALLOW_EXPENSIVE_COMPUTATION = True to compute it')


def cached(name: str, compute) -> dict:
    """The arrays compute() returns, kept in OUT/cache/<name>.npz on the first call and read back after (delete the file to recompute)."""
    path = OUT / 'cache' / f'{name}.npz'
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_name(f'.{path.stem}.{os.getpid()}.tmp.npz')     # a process killed mid-write must not leave a corrupt entry under the real name
        np.savez_compressed(temporary, **compute())
        os.replace(temporary, path)
    with np.load(path) as data:
        return {key: data[key] for key in data.files}


def validated_addresses(addresses: np.ndarray, size: int) -> np.ndarray:
    """``addresses`` if they are distinct integer determinant addresses of a space of ``size`` determinants; else ValueError."""
    addresses = np.asarray(addresses)
    if addresses.ndim != 1 or (len(addresses) and not np.issubdtype(addresses.dtype, np.integer)):
        raise ValueError(f'determinant addresses must be a 1D integer array, got {addresses.dtype} {addresses.shape}')
    if len(addresses) and (addresses.min() < 0 or addresses.max() >= size):
        raise ValueError(f'a determinant address is outside 0..{size - 1}')
    if len(np.unique(addresses)) != len(addresses):
        raise ValueError('a determinant appears twice')
    return addresses


def normalized_coefficients(coefficients: np.ndarray, tolerance: float = STATE_NORM_TOL) -> np.ndarray:
    """``coefficients`` / their norm; ValueError for an empty, non-finite or zero vector, or a norm further than ``tolerance`` from 1."""
    coefficients = np.asarray(coefficients)
    if coefficients.size == 0 or not np.isfinite(coefficients).all():
        raise ValueError('a state with no coefficients or a non-finite one')
    norm = float(np.linalg.norm(coefficients))
    if norm == 0 or abs(norm - 1) > tolerance:
        raise ValueError(f'a state of norm {norm:.12g}: not normalized within {tolerance:g}')
    return coefficients / norm


def state_probabilities(amplitudes: np.ndarray) -> np.ndarray:
    """|amplitude|^2 of a preparation (complex allowed), checked as adaptive_sample checks them (ValueError otherwise) and normalized."""
    return np.abs(normalized_coefficients(amplitudes, PROBABILITY_NORM_TOL)) ** 2


def fidelity_with_reference(addresses: np.ndarray, coefficients: np.ndarray, reference: np.ndarray) -> float:
    """|<reference|state>|^2 of a normalized state on ``addresses`` and a normalized flat reference; complex allowed. Against one reference
    vector, not an eigenspace: a degenerate target needs the projector instead."""
    return float(abs(np.vdot(reference[addresses], coefficients)) ** 2)


def shortest_prefix_meeting(size: int, meets) -> int | None:
    """The smallest n in 1..size with meets(n), for a predicate that is False up to some n and True from there on (nested determinant sets with
    a variational energy); None if meets(size) is False or size is 0. Doubling, then bisection, so a large n is only tried if needed."""
    if size == 0:
        return None
    if meets(1):
        return 1
    low, high = 1, min(2, size)
    while not meets(high):
        if high == size:
            return None
        low, high = high, min(2 * high, size)
    while high - low > 1:
        middle = (low + high) // 2
        low, high = (low, middle) if meets(middle) else (middle, high)
    return high


def oracle_weight(sector_weight: np.ndarray, k: int, eligible: np.ndarray, mandatory: np.ndarray | None = None) -> float:
    """The largest weight any k sectors of ``eligible`` hold (labels); ``sector_weight`` is indexed by label. Sectors are disjoint, so it is the
    sum of the k largest. The ``mandatory`` labels are among the k (every one must be eligible). NaN if k exceeds the eligible sectors or is
    smaller than the mandatory ones: no such selection exists."""
    eligible = np.unique(np.asarray(eligible, dtype=np.int64))
    mandatory = np.unique(np.asarray([] if mandatory is None else mandatory, dtype=np.int64))
    if not np.isin(mandatory, eligible).all():
        raise ValueError('a mandatory sector is not eligible')
    if k > len(eligible) or k < len(mandatory):
        return float('nan')
    free = np.sort(sector_weight[np.setdiff1d(eligible, mandatory)])[::-1]
    return float(sector_weight[mandatory].sum() + free[:k - len(mandatory)].sum())


def smallest_set_for_weight(descending_cumulative_weight: np.ndarray, target: float) -> float:
    """D_min(target): the size of the shortest prefix of the globally descending weights that holds ``target`` (roundoff margin 1e-13), NaN for
    a target <= 0 (undefined, not 0). The exact optimum of this coverage objective, not of the energy."""
    if target <= 0:
        return float('nan')
    return float(min(np.searchsorted(descending_cumulative_weight, target - 1e-13, side='left') + 1, len(descending_cumulative_weight)))


def composition(coefficients: np.ndarray, addresses: np.ndarray, epsilon: float) -> dict:
    """The determinants at ``addresses`` against the amplitude cutoff ``epsilon`` (normalized reference). An empty set has zero counts, and
    its fractions and its ratio are NaN (undefined, as is the ratio of a set with nothing above the cutoff)."""
    magnitudes = np.abs(coefficients)
    above_everywhere = magnitudes > epsilon
    above = above_everywhere[addresses]
    n_above, n_below = int(above.sum()), int((~above).sum())
    weights = magnitudes[addresses] ** 2
    total_above = int(above_everywhere.sum())
    return dict(epsilon=epsilon, above_cutoff=n_above, below_cutoff=n_below,
                below_cutoff_numerically_zero=int((magnitudes[addresses] <= FCI_NUMERICAL_ZERO).sum()),
                important_recall=n_above / total_above if total_above else float('nan'),
                important_fraction=n_above / len(addresses) if len(addresses) else float('nan'),
                below_per_above=n_below / n_above if n_above else float('nan'),
                weight_above_cutoff=float(weights[above].sum()), weight_below_cutoff=float(weights[~above].sum()))


def recovery_sd(weights: np.ndarray, inclusion: np.ndarray, new: np.ndarray, configurations: np.ndarray | None = None) -> tuple[float, float]:
    """The standard deviations of the recovered weight and of the number of new determinants, determinants (or, with ``configurations``, whole
    configurations, which enter together) taken as independent: exact between states, slightly too large within one (its multinomial draws are
    anticorrelated)."""
    groups = np.arange(len(weights))[new] if configurations is None else configurations[new]
    _, position = np.unique(groups, return_inverse=True)
    group_size = np.bincount(position)
    group_weight = np.bincount(position, weights=weights[new])
    group_inclusion = np.bincount(position, weights=inclusion[new]) / group_size
    spread = group_inclusion * (1 - group_inclusion)
    return float(np.sqrt(np.sum(group_weight ** 2 * spread))), float(np.sqrt(np.sum(group_size ** 2 * spread)))


def expected_recovery(coefficients: np.ndarray, batches: list[tuple[np.ndarray, np.ndarray, int]], epsilons, collected: np.ndarray | None = None,
                      configurations: np.ndarray | None = None) -> list[dict]:
    """One row per amplitude cutoff: what independent fixed ``batches`` (addresses, probabilities, shots) newly bring, given the determinants
    already ``collected``: P(d) = 1 - prod_b (1 - p_b,d)^n_b (subspace_states.inclusion_probabilities; with ``configurations``, a determinant
    enters when anything of its configuration is drawn, i.e. spin completion). Expected new FCI weight and its contributions above and below
    the cutoff, expected new distinct determinants above and below it. Exact for fixed batches only: the future batches of an adaptive run
    depend on its draws, so use it for its next batch given the history, or label the schedule a frozen counterfactual."""
    weights = np.abs(coefficients) ** 2
    inclusion = kernel.inclusion_probabilities(batches, len(coefficients), configurations)
    new = np.ones(len(coefficients), dtype=bool)
    if collected is not None:
        new[np.asarray(collected, dtype=np.int64)] = False
    total = float(np.sum(weights[new] * inclusion[new]))
    weight_sd, count_sd = recovery_sd(weights, inclusion, new, configurations)
    rows = []
    for epsilon in epsilons:
        above = np.abs(coefficients) > epsilon
        rows.append(dict(epsilon=epsilon, expected_new_weight=total, expected_new_weight_sd=weight_sd, expected_new_determinants_sd=count_sd,
                         expected_new_weight_above_cutoff=float(np.sum((weights * inclusion)[new & above])),
                         expected_new_weight_below_cutoff=float(np.sum((weights * inclusion)[new & ~above])),
                         expected_new_above_cutoff=float(inclusion[new & above].sum()), expected_new_below_cutoff=float(inclusion[new & ~above].sum())))
    return rows


def uniform_allocation(total: int, n: int) -> np.ndarray:
    """``total`` shots over ``n`` states as evenly as integers allow (the first ones get the remainder)."""
    return np.full(n, total // n, dtype=np.int64) + (np.arange(n) < total % n)


def removal_penalty(sigma_of_removed: np.ndarray, removed_coefficients: np.ndarray, energy: float, core_energy: float = 0.0) -> dict:
    """The energy penalty of deleting a group R of a normalized eigenpair (E, c) of H_S and renormalizing what stays, no re-optimization:
    delta_E_trial(R) = q^dagger (H_S - E) q / (1 - w_R), with q the coefficients on R and zero elsewhere and w_R = q^dagger q. ``sigma_of_removed``:
    (H q) on R, core energy excluded and given apart. A group's penalty is not the sum of its members'. With the same lowest-root constraints,
    0 <= E_reoptimized - E <= delta_E_trial; a small bound proves a small possible loss, a large one does not prove the group indispensable."""
    weight = float(np.sum(np.abs(removed_coefficients) ** 2))
    if weight >= 1 - 1e-14:
        return dict(removed_weight=weight, trial_penalty=float('nan'))
    numerator = float(np.vdot(removed_coefficients, sigma_of_removed).real) + (core_energy - energy) * weight
    return dict(removed_weight=weight, trial_penalty=numerator / (1 - weight))


@dataclass
class State:
    addresses: np.ndarray       # flat PySCF addresses
    coefficients: np.ndarray    # normalized
    energy: float


@dataclass
class System:
    name: str
    study: object
    key: str                    # the study's system key
    runs: pd.DataFrame

    @cached_property
    def fcidump(self) -> str:
        [path] = self.runs[self.runs.system == self.key].fcidump.unique()
        return path

    @cached_property
    def fci(self):
        """sqdlab.round_states.Reference: .energy, .vector (flat), .hamiltonian (FullSpaceHamiltonian), .diagonal."""
        return References(self.study)(self.fcidump, self.key)

    @cached_property
    def fci_coefficients(self) -> np.ndarray:
        """c_d: the FCI vector, checked and normalized."""
        return normalized_coefficients(self.fci.vector)

    @cached_property
    def fci_weights(self) -> np.ndarray:
        """w_d = |c_d|^2 of every determinant; they sum to 1."""
        return np.abs(self.fci_coefficients) ** 2

    @cached_property
    def sector_weights(self) -> np.ndarray:
        """W_s = W(D_s), the whole FCI weight of every sector, indexed by its label (threshold-free)."""
        return np.bincount(self.open_shell_patterns, weights=self.fci_weights, minlength=len(self.sector_sizes))

    @cached_property
    def descending_cumulative_weight(self) -> np.ndarray:
        """Partial sums of the globally descending w_d (smallest_set_for_weight)."""
        return np.cumsum(np.sort(self.fci_weights)[::-1])

    @cached_property
    def sector_addresses(self) -> dict[int, np.ndarray]:
        """D_s of every sector label: all of its determinants, whatever a state lists or can draw."""
        order = np.argsort(self.open_shell_patterns, kind='stable')
        labels, starts = np.unique(self.open_shell_patterns[order], return_index=True)
        return dict(zip(labels.tolist(), np.split(order, starts[1:])))

    @cached_property
    def open_shell_patterns(self) -> np.ndarray:
        """The sector label (open-shell pattern) of every determinant (flat)."""
        from pyscf.fci import cistring
        hamiltonian = self.fci.hamiltonian
        alpha, beta = (cistring.make_strings(range(hamiltonian.norb), n) for n in hamiltonian.nelec)
        return (alpha[:, None] ^ beta[None, :]).ravel()

    @cached_property
    def sector_sizes(self) -> np.ndarray:
        """The number of SDs of every sector, indexed by its label."""
        return np.bincount(self.open_shell_patterns)

    def addresses(self, alpha: np.ndarray, beta: np.ndarray) -> np.ndarray:
        """Flat addresses of determinants given by strings; refused (ValueError) unless every string has the universe's electron count and
        orbitals and no determinant repeats."""
        norb, nelec = self.fci.hamiltonian.norb, self.fci.hamiltonian.nelec
        for strings, electrons in zip((alpha, beta), nelec):
            strings = np.asarray(strings).astype(np.uint64)
            if (strings >> np.uint64(norb)).any() or (np.bitwise_count(strings) != electrons).any():
                raise ValueError(f'a determinant string is outside the ({norb} orbitals, {electrons} electrons) universe')
        return validated_addresses(kernel.string_addresses(alpha, beta, norb, nelec), self.fci.hamiltonian.size)

    def state(self, alpha: np.ndarray, beta: np.ndarray, coefficients: np.ndarray, energy: float) -> State:
        return State(self.addresses(alpha, beta), normalized_coefficients(coefficients), float(energy))

    def spin_square(self, state: State) -> float:
        """<S^2> of a state (embedded in the full space; PySCF's spin_square0)."""
        from pyscf.fci import spin_op
        hamiltonian = self.fci.hamiltonian
        vector = kernel.embed(state.coefficients, state.addresses, hamiltonian.size)
        return float(spin_op.spin_square0(vector.reshape(hamiltonian.shape), hamiltonian.norb, hamiltonian.nelec)[0])

    def diagnostics(self, state: State) -> dict:
        """dim, E - E_FCI (signed; a negative value is a finding, never hidden), <S^2>, fidelity, captured weight, and the check of the stored
        energy through this FCIDUMP's Hamiltonian (it catches a wrong FCIDUMP or determinant layout)."""
        hamiltonian = self.fci.hamiltonian
        vector = kernel.embed(state.coefficients, state.addresses, hamiltonian.size)
        return dict(dim=len(state.addresses), energy_error=state.energy - self.fci.energy, spin_square=self.spin_square(state),
                    fidelity=fidelity_with_reference(state.addresses, state.coefficients, self.fci_coefficients),
                    captured_weight=float(self.fci_weights[state.addresses].sum()), energy_check=hamiltonian.energy(vector) - state.energy)


def load_system(name: str) -> System:
    toml, key = SYSTEMS[name]
    study = load_study(REPO / toml)
    return System(name, study, key, load_runs(study)[0])


def run_row(system: System, arm: str, rounds: int | None = None, shots: int = 10**7, replicate: int = 1) -> pd.Series:
    """The post-processing record of one run (final analytical rotation, as every arm's)."""
    suffix, method = ARMS[arm]
    runs = system.runs
    chosen = runs[runs.condition.str.endswith(suffix) & (runs.method == method) & (runs.system == system.key) & (runs.shots == shots)
                  & (runs.replicate == replicate) & (runs.pp_rot == 'analytical_max20')
                  & (runs.rounds.isna() if rounds is None else runs.rounds == rounds)].drop_duplicates(['jsonl', 'line'])
    if len(chosen) == 0:
        raise LookupError(f'{system.name}: no {arm} run at R={rounds}, {shots:g} shots, replicate {replicate}')
    if len(chosen) > 1:
        raise ValueError(f'{system.name}: {len(chosen)} {arm} records at R={rounds}, {shots:g} shots, replicate {replicate}')
    return chosen.iloc[0]


def has_run(system: System, arm: str, rounds: int | None = None, shots: int = 10**7, replicate: int = 1) -> bool:
    try:
        run_row(system, arm, rounds, shots, replicate)
        return True
    except LookupError:
        return False


def record_config(row: pd.Series) -> dict:
    return json.loads((REPO_ROOT / row.jsonl).read_text().splitlines()[int(row.line) - 1])['config']


def run_id(system: System, arm: str, rounds: int | None, shots: int = 10**7, replicate: int = 1) -> str:
    """The key of a run in the tables under TABLES (its settings: runs.csv)."""
    return f'{system.name} | {arm} | R={rounds} | {shots:g} shots | replicate {replicate}'


def run_folder(row: pd.Series) -> Path:
    """Where a run's sample file and round files are (in this checkout: a recorded worktree path is mapped by repo_relative)."""
    return (REPO_ROOT / repo_relative(record_config(row)['read_from'])).parent


def rediagonalized_final_state(row: pd.Series) -> Path:
    """main.py --read_only on the run's sample file with its record's settings, rotation off, the final state exported (kept in OUT)."""
    stem = row.sds_file.removeprefix('sampled_sds_').removesuffix('.txt')
    target = OUT / 'rediagonalized_final_states' / row.condition / str(row.system) / f'replicate_{row.replicate}' / row.method
    path = target / f'final_state_{stem}_enrich_unrotated.npz'
    if not path.exists():
        require_expensive_computation(f'the re-diagonalized final state of {row.jsonl}:{row.line}')
        from parameter_sweep_naive_grid_search import run_single_experiment
        config = record_config(row)
        config.update({k: str(REPO_ROOT / repo_relative(config[k])) for k in ('read_from', 'input_molecule', 'cache_dir') if config.get(k)})
        config.update(read_only=True, sample_only=False, rotate_orbitals=False, export_subspace_ground_states=True, export_allocation=False,
                      export_round_history=False, export_pair_amplitudes=False)
        target.mkdir(parents=True, exist_ok=True)
        result = run_single_experiment(config, results_dir=str(target))
        if result['status'] != 'success' or not path.exists():
            raise RuntimeError(f'{row.jsonl}:{row.line}: re-diagonalization {result["status"]}: {str(result.get("stderr"))[-600:]}')
    return path


def qsense_final_state(system: System, arm: str, rounds: int | None = None, shots: int = 10**7, replicate: int = 1) -> State:
    row = run_row(system, arm, rounds, shots, replicate)
    data = np.load(final_state_path(row) or rediagonalized_final_state(row))
    energy = float(data['energy_before_rotation'])
    if not abs(energy - row.E_before) <= ENERGY_TOL_HA:     # written this way so that a NaN in the record is refused too
        raise ValueError(f'{row.jsonl}:{row.line}: final state E {energy:.10f}, record {row.E_before:.10f}')
    return system.state(data['alpha_strings'], data['beta_strings'], data['coefficients_before_rotation'], energy)


def hci_final_state(system: System, eps: float, seed: str = 'hf') -> State:
    """The HCI state of the study's [benchmark.hci] settings at threshold ``eps``, grown until a selection adds nothing (not spin-targeted,
    no PT2). The cache name holds the FCIDUMP's hash, seed, %g of eps and tol, not nelec or the AF blocks (those come from the study): see
    hci_cache_provenance. A new entry gets its full identity in a JSON beside it.
    %g keeps 6 digits, so two thresholds can share a name, and the Fe2S2 jump to 15,023 SDs sits inside one such interval: a stored entry is refused
    (ValueError) when its JSON names another eps, or when it has no JSON and %g does not give ``eps`` back. Silently returning a neighbour's state
    here would look like an empty interval in a bisection."""
    settings = system.study.sections['benchmark']['hci']
    name = f'hci_{file_hash(REPO_ROOT / system.fcidump)}_{seed}_eps{eps:g}_tol{settings["tol"]:g}'
    if (OUT / 'cache' / f'{name}.npz').exists():
        identity_file = OUT / 'cache' / f'{name}.json'
        stored_eps = json.loads(identity_file.read_text())['eps'] if identity_file.exists() else float(f'{eps:g}')
        if stored_eps != eps:
            raise ValueError(f'{name} holds threshold {stored_eps!r}, not {eps!r}: %g does not tell them apart')

    def compute() -> dict:
        require_expensive_computation(f'{system.name}: HCI at eps={eps!r}, seed {seed}')
        spec = system.study.systems[system.key]
        identity = dict(fcidump_sha256_16=file_hash(REPO_ROOT / system.fcidump), nelec=spec.nelec, blocks=spec.af_blocks, seed=seed, eps=eps,
                        tol=settings['tol'], date=pd.Timestamp.now().isoformat(timespec='seconds'))
        (OUT / 'cache' / f'{name}.json').write_text(json.dumps(identity, default=str))
        return hci_state(REPO_ROOT / system.fcidump, spec, settings, seed, eps)
    state = cached(name, compute)
    return system.state(state['alpha'], state['beta'], state['coefficients'], state['energy'])


def hci_cache_provenance(system: System, eps: float, seed: str) -> dict:
    """What backs a cached HCI state beyond its name. sqdlab's curves (<study output>/cache/hci/*.csv) are keyed by the full identity (FCIDUMP
    hash, nelec, thresholds, seed, AF blocks, tol): 'matches sqdlab curve' = a curve point at exactly this eps with the same dimension and
    energy to 1e-9 Ha; else 'energy checked only' (diagnostics()['energy_check'] is the remaining evidence)."""
    state = hci_final_state(system, eps, seed)
    for path in sorted((Path(system.study.output_dir) / 'cache' / 'hci').glob('*.csv')):
        curve = pd.read_csv(path)
        last = curve[curve.eps == eps].sort_values('iteration').tail(1)
        if len(last) and int(last.num_sds.iloc[0]) == len(state.addresses) and abs(float(last.energy.iloc[0]) - state.energy) <= 1e-9:
            return dict(hci_provenance='matches sqdlab curve', hci_curve=path.stem[:12])
    return dict(hci_provenance='energy checked only', hci_curve='')


def hci_table(system: System, thresholds, seed: str) -> pd.DataFrame:
    """One row per grid threshold: the state's diagnostics and provenance, sorted by dimension. Each run stops when a selection adds nothing."""
    rows = []
    for eps in thresholds:
        state = hci_final_state(system, eps, seed)
        rows.append(dict(system=system.name, fcidump_sha256_16=file_hash(REPO_ROOT / system.fcidump), seed=seed, eps=eps,
                         tol=system.study.sections['benchmark']['hci']['tol'], energy=state.energy, **system.diagnostics(state),
                         **hci_cache_provenance(system, eps, seed)))
    return pd.DataFrame(rows).sort_values('dim', ignore_index=True)


def hci_grid_bracket(grid: pd.DataFrame, meets: pd.Series) -> dict:
    """The finite grid's answer to 'how small an HCI space meets this target': the smallest dimension that does and the largest smaller one
    that does not, with their ratio. An unresolved interval is not evidence that no better space exists; NaN when the grid never meets it."""
    if not meets.any():
        return dict(hci_dim=float('nan'), hci_dim_below_missing=float(grid.dim.max()), hci_grid_gap=float('nan'))
    smallest = int(grid.dim[meets].min())
    below = grid.dim[~meets & (grid.dim < smallest)]
    return dict(hci_dim=float(smallest), hci_dim_below_missing=float(below.max()) if len(below) else float('nan'),
                hci_grid_gap=smallest / float(below.max()) if len(below) else float('nan'))


def pyci_subspace_wavefunction(system: System, addresses: np.ndarray):
    """PyCI's (Hamiltonian, sparse operator) of the determinants at ``addresses``, in their order (PyCI's phases are PySCF's)."""
    import pyci
    from pyscf.fci import cistring
    norb, nelec = system.fci.hamiltonian.norb, system.fci.hamiltonian.nelec
    n_beta = cistring.num_strings(norb, nelec[1])
    wfn = pyci.fullci_wfn(norb, *nelec)
    for alpha, beta in zip(cistring.addrs2str(norb, nelec[0], addresses // n_beta), cistring.addrs2str(norb, nelec[1], addresses % n_beta)):
        wfn.add_det([int(alpha), int(beta)])
    return wfn, pyci.sparse_op(pyci.hamiltonian(str(REPO_ROOT / system.fcidump)), wfn)


def subspace_energy(system: System, addresses: np.ndarray) -> float:
    """The lowest eigenvalue of H on the SDs at ``addresses``, duplicates dropped (any spin; PyCI's sparse operator, as main.py's final solve,
    to SUBSPACE_SOLVER_TOL). NaN for an empty set, H_dd for one determinant."""
    addresses = np.unique(np.asarray(addresses, dtype=np.int64))
    if len(addresses) < 2:          # PyCI's solve needs two
        return float(system.fci.diagonal[addresses][0]) if len(addresses) else np.nan

    def compute() -> dict:
        NEW_SUBSPACE_SOLVES[0] += 1
        return dict(energy=pyci_subspace_wavefunction(system, addresses)[1].solve(n=1, tol=SUBSPACE_SOLVER_TOL)[0][0])
    name = f'energy_{file_hash(REPO_ROOT / system.fcidump)}_{hashlib.sha256(addresses.tobytes()).hexdigest()[:24]}'
    return float(cached(name, compute)['energy'])


def subspace_ground_state(system: System, addresses: np.ndarray) -> tuple[State, float]:
    """(lowest root of H on these SDs, any spin; its residual norm in the space), for the few cases that need the vector: kept in
    OUT/cache/subspace_state_v1_*.npz, apart from the energy-only entries."""
    addresses = np.unique(np.asarray(addresses, dtype=np.int64))

    def compute() -> dict:
        NEW_SUBSPACE_SOLVES[0] += 1
        energies, vectors = pyci_subspace_wavefunction(system, addresses)[1].solve(n=1, tol=SUBSPACE_SOLVER_TOL)
        return dict(energy=energies[0], coefficients=vectors[0])
    name = f'subspace_state_v1_{file_hash(REPO_ROOT / system.fcidump)}_{hashlib.sha256(addresses.tobytes()).hexdigest()[:24]}'
    stored = cached(name, compute)
    state = State(addresses, normalized_coefficients(stored['coefficients']), float(stored['energy']))
    hamiltonian = system.fci.hamiltonian
    sigma = hamiltonian.apply(kernel.embed(state.coefficients, addresses, hamiltonian.size))[addresses]
    return state, float(np.linalg.norm(sigma + (hamiltonian.ecore - state.energy) * state.coefficients))


def largest_first(system: System, candidates: np.ndarray | None = None) -> np.ndarray:
    """``candidates`` (default: every SD) by decreasing |c_FCI|, ties in their given order."""
    candidates = np.arange(len(system.fci.vector)) if candidates is None else np.asarray(candidates)
    return candidates[np.argsort(-np.abs(system.fci.vector[candidates]), kind='stable')]


def fewest_sds_for_error(system: System, target: float, candidates: np.ndarray | None = None, strict: bool = True) -> tuple[int, float, float]:
    """(N, E - E_FCI, |c_N|): the shortest prefix of ``candidates`` (default: every SD) by decreasing |c_FCI| whose subspace_energy (any spin) is
    within ``target`` of E_FCI (``strict``: error < target, else <=), its error, and the smallest |c| among them. Shortest along THIS ranking,
    not over all sets of determinants. ValueError for no candidates or a target the whole candidate set misses."""
    order = largest_first(system, candidates)
    if len(order) == 0:
        raise ValueError(f'{system.name}: no candidate SDs')
    error = lambda n: subspace_energy(system, order[:n]) - system.fci.energy
    n = shortest_prefix_meeting(len(order), lambda m: error(m) < target if strict else error(m) <= target)
    if n is None:
        raise ValueError(f'{system.name}: these {len(order)} SDs do not reach {target:g} Ha')
    return n, error(n), float(abs(system.fci_coefficients[order[n - 1]]))


def optimal_sector_order(system: System, sds: np.ndarray, by: str = 'count') -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(labels, counts, sizes) of the sectors holding any of ``sds``, in the optimal order, ties broken by the smaller sector (fewest other
    SDs); counts = how many of ``sds`` each holds, sizes = all its SDs. ``by`` 'count': most of ``sds`` first (the best N sectors for their
    number); 'weight': largest FCI weight sum |c_d|^2 of its ``sds`` first (the best N sectors for their weight). Exact either way: the
    sectors are disjoint."""
    labels, inverse, counts = np.unique(system.open_shell_patterns[sds], return_inverse=True, return_counts=True)
    sizes = system.sector_sizes[labels]
    if by not in ('count', 'weight'):
        raise ValueError(f'unknown ranking {by!r}')
    key = counts if by == 'count' else np.bincount(inverse, weights=np.abs(system.fci.vector[sds]) ** 2)
    order = np.lexsort((sizes, -key))
    return labels[order], counts[order], sizes[order]


def sector_rank(system: System, sds: np.ndarray, by: str = 'count') -> np.ndarray:
    """The position of each SD's sector in optimal_sector_order: the SDs of the best N sectors are sds[sector_rank(...) < N]."""
    labels = optimal_sector_order(system, sds, by)[0]
    sorter = np.argsort(labels)
    return sorter[np.searchsorted(labels, system.open_shell_patterns[sds], sorter=sorter)]


def error_by_sectors(system: System, sds: np.ndarray, sector_counts, by: str = 'count') -> np.ndarray:
    """E - E_FCI of the SDs of ``sds`` inside the best N sectors (optimal_sector_order), for each N of ``sector_counts``."""
    rank = sector_rank(system, sds, by)
    return np.array([subspace_energy(system, sds[rank < n]) - system.fci.energy for n in sector_counts])


def fraction_for_error(system: System, sds: np.ndarray, target: float, by: str = 'count') -> tuple[float, int]:
    """(f, N): the fewest sectors N, taken in the optimal order (optimal_sector_order), such that the SDs of ``sds`` inside them have a
    subspace_energy within ``target`` of E_FCI, and the fraction f of ``sds`` they hold. The sets are nested, so the error falls with N."""
    labels, rank = np.unique(system.open_shell_patterns[sds]), sector_rank(system, sds, by)
    error = lambda n: subspace_energy(system, sds[rank < n]) - system.fci.energy
    if error(len(labels)) >= target:
        raise ValueError(f'{system.name}: these {len(sds)} SDs do not reach {target:g} Ha')
    low, high = 0, len(labels)
    while high - low > 1:
        middle = (low + high) // 2
        low, high = (low, middle) if error(middle) < target else (middle, high)
    return float((rank < high).mean()), high


def all_sector_ucsfs(system: System) -> pd.DataFrame:
    """One row per sector of the determinant space with its UCSF state (columns occupations, amplitudes: main.py's cache format,
    interleaved occupation vectors and phase; None when not built), all with the fixed-reference angles of the run's UCSF cache:
    - 'copied': the run's own state (the fixed-sector run's cache entry, which every arm shares);
    - 'built here': a missing sector with at most one pair rotation, built by main.py's own functions with the same reference. Its
      pair order cannot differ from a full build's. Checked on Fe2S2 (all sectors built by main.py): its seniority-10 UCSF is its CSF bit
      for bit, and its 45 one-pair (seniority-8) states rebuilt alone match the full build to 1.1e-16 (42 bit for bit);
    - 'not built': a missing sector with two or more pair rotations, whose pair order depends on the CSF list it is ordered against
      (main.compute_pair_selection; an open choice).
    Kept in OUT/all_sector_ucsfs/<FCIDUMP stem>.npz with a provenance JSON beside it."""
    import subprocess
    path = OUT / 'all_sector_ucsfs' / f'{Path(system.fcidump).stem}.npz'
    data = dict(np.load(path)) if path.exists() else None
    if data is None:
        require_expensive_computation(f'{system.name}: the all-sector UCSF table')
        import main
        from sqdlab.ucsf_states import run_arguments
        row = run_row(system, 'adaptive sampling only', 3)
        config = record_config(row)
        args = run_arguments(config)
        copied = RunStates(config).ucsfs
        label_of = lambda occupations: int(np.bitwise_xor(*kernel.occupation_strings(np.asarray(occupations)[:1]))[0])
        theta_summary = None
        states = {label_of(u[0]): ('copied', u[0], u[2]) for u in copied}
        window = set(range(args.lowest_mo_ucsf, args.highest_mo_ucsf + 1))
        _, Enuc, obt, tbt, orbene, nelec, obt_spatial = main.load_molecular_data(args.input, mo_energy_file=args.mo_energy_file,
                                                                                 orbene_source=args.orbene_source)

        def pairs(label: int) -> int:      # doubly occupied orbitals (the lowest free ones) times the empty ones above them
            free = sorted(window - {p for p in range(obt_spatial.shape[0]) if label >> p & 1})
            doubly = (nelec - bin(label).count('1')) // 2
            return sum(1 for i in free[:doubly] for a in free[doubly:] if i < a)
        missing = [int(x) for x in np.unique(system.open_shell_patterns) if int(x) not in states]
        buildable = sorted({bin(x).count('1') for x in missing if pairs(x) <= 1})
        if buildable:
            csfs, somo_dmo = main.CSFs(obt_spatial.shape[0], nelec, args.lowest_mo_csf, args.highest_mo_csf, max(buildable), l_pair_ex=False,
                                       l_single_spin_coupling=True, seniorities=buildable)
            chosen = [k for k, csf in enumerate(csfs) if label_of(csf[0]) in missing and pairs(label_of(csf[0])) <= 1]
            states |= {label_of(csfs[k][0]): ('built here', csfs[k][0], csfs[k][2]) for k in chosen if pairs(label_of(csfs[k][0])) == 0}
            one_pair = [k for k in chosen if pairs(label_of(csfs[k][0])) == 1]
            if one_pair:
                theta_ref = config['theta_ref_seniority']
                psi_ref, psi_ref_info = main.en_csf_reference_state(theta_ref == 'hf', None if theta_ref == 'hf' else int(theta_ref),
                                                                    obt_spatial.shape[0], nelec, args.lowest_mo_csf, args.highest_mo_csf,
                                                                    Enuc, obt, tbt, 1)
                excluded_mo = [p for p in range(obt_spatial.shape[0]) if p not in window]      # as main.py
                built, theta_summary = main.UCSFs_from_pair_amplitudes(
                    [csfs[k] for k in one_pair], [somo_dmo[k] for k in one_pair], args.lowest_mo_csf, args.highest_mo_csf, Enuc, obt, tbt,
                    orbene, args.mp2_ampld_thrsh, 1, excluded_mo, pair_amplitude_source='en-csf', return_theta_summary=True,
                    psi_ref=psi_ref, psi_ref_info=psi_ref_info, n_spatialmo=obt_spatial.shape[0], nelec=nelec,
                    supplement_en_by_mp2=args.supplement_en_by_mp2)
                states |= {label_of(u[0]): ('built here', u[0], u[2]) for u in built}
        labels = np.unique(system.open_shell_patterns).astype(int)
        found = [states.get(x, ('not built', np.zeros((0, 2 * obt_spatial.shape[0])), np.zeros(0))) for x in labels]
        data = dict(labels=labels, source=np.array([f[0] for f in found]), pairs=np.array([pairs(x) for x in labels]),
                    offsets=np.cumsum([0] + [len(f[2]) for f in found]), occupations=np.concatenate([np.asarray(f[1]) for f in found]).astype(np.int8),
                    amplitudes=np.concatenate([np.asarray(f[2], dtype=float) for f in found]))
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(path, **data)
        git = lambda *a: subprocess.run(['git', *a], cwd=REPO, capture_output=True, text=True).stdout.strip()
        path.with_suffix('.json').write_text(json.dumps(dict(
            system=system.name, fcidump=system.fcidump, fcidump_sha256_16=file_hash(REPO_ROOT / system.fcidump), copied_from=f'{row.jsonl}:{row.line}',
            ucsf_cache_dir=config.get('cache_dir'), angles=f'fixed reference, theta_ref_seniority {config["theta_ref_seniority"]}, every angle capped at pi/4',
            orbene_source=args.orbene_source, built_with='main.CSFs, main.en_csf_reference_state, main.UCSFs_from_pair_amplitudes (sectors with <= 1 pair)',
            theta_summary_of_built_one_pair_states=theta_summary,
            commit=git('rev-parse', 'HEAD'), dirty_files=git('status', '--porcelain', '--untracked-files=no').splitlines(),
            date=pd.Timestamp.now().isoformat(timespec='seconds')), indent=2, default=str))
    occupations = np.split(data['occupations'], data['offsets'][1:-1])
    amplitudes = np.split(data['amplitudes'], data['offsets'][1:-1])
    built = data['source'] != 'not built'
    return pd.DataFrame(dict(label=data['labels'], seniority=[bin(int(x)).count('1') for x in data['labels']], pairs=data['pairs'],
                             source=data['source'], occupations=[o if b else None for o, b in zip(occupations, built)],
                             amplitudes=[a if b else None for a, b in zip(amplitudes, built)]))


def all_sector_provenance(system: System, table: pd.DataFrame) -> dict:
    """The provenance JSON of the all-sector table, checked: its file name holds only the FCIDUMP's stem, so its recorded hash must be this
    FCIDUMP's, the labels distinct and complete, and every 'copied' state bit-identical to the run's own UCSF cache entry. ValueError otherwise."""
    provenance = json.loads((OUT / 'all_sector_ucsfs' / f'{Path(system.fcidump).stem}.json').read_text())
    if provenance['fcidump_sha256_16'] != file_hash(REPO_ROOT / system.fcidump):
        raise ValueError(f'{system.name}: the all-sector table was built from another FCIDUMP of this stem')
    labels = table.label.to_numpy()
    if len(np.unique(labels)) != len(labels) or set(labels.tolist()) != set(system.sector_addresses):
        raise ValueError(f'{system.name}: the all-sector table does not hold each sector of the space once')
    row = run_row(system, 'adaptive sampling only', 3)
    states = {int(np.bitwise_xor(*kernel.occupation_strings(np.asarray(u[0])[:1]))[0]): u for u in run_states(row).ucsfs}
    for label, occupations, amplitudes in zip(labels[table.source == 'copied'], table.occupations[table.source == 'copied'],
                                              table.amplitudes[table.source == 'copied']):
        if not (np.array_equal(np.asarray(states[int(label)][0]).astype(np.int8), occupations)
                and np.array_equal(np.asarray(states[int(label)][2], dtype=float), amplitudes)):
            raise ValueError(f'{system.name}: the copied state of sector {label} is not the run\'s')
    return provenance


RUN_STATES: dict[str, RunStates] = {}


def run_states(row: pd.Series) -> RunStates:
    """sqdlab's RunStates of a run's own record (its UCSF cache entry, uids and psi_0 rebuild), read once per configuration; main.py's parsing
    messages are not shown."""
    key = json.dumps(record_config(row), sort_keys=True, default=str)
    if key not in RUN_STATES:
        with contextlib.redirect_stdout(io.StringIO()):
            RUN_STATES[key] = RunStates(record_config(row))
    return RUN_STATES[key]


def run_family(system: System, arm: str, rounds: int | None, shots: int = 10**7, replicate: int = 1) -> pd.DataFrame:
    """Every state of the run's own UCSF family: uid (main.py's tag), sector label from the state's own determinants, and seniority."""
    states = run_states(run_row(system, arm, rounds, shots, replicate))
    labels = []
    for occupations, _, _ in states.ucsfs:
        alpha, beta = kernel.occupation_strings(np.asarray(occupations))
        if len(set((alpha ^ beta).tolist())) != 1:
            raise ValueError('a UCSF state spans more than one open-shell pattern')
        labels.append(int(alpha[0] ^ beta[0]))
    if len(set(labels)) != len(labels):
        raise ValueError(f'{system.name}: two states of the family share a sector')
    return pd.DataFrame(dict(uid=states.uids, label=labels, seniority=[bin(x).count('1') for x in labels]))


def run_history(system: System, arm: str, rounds: int | None, shots: int = 10**7, replicate: int = 1) -> pd.DataFrame:
    """One row per (round, state) of a run: the round_history file (the uniform baseline, without rounds: its shot allocation file, as round 1)
    with each uid's sector label from the run's own family (an uid must match exactly: same index, determinant count and lead seniority).
    Admitted (``active``) and funded (shots_round_total > 0) are different things; ``candidate``: scored for admission this round."""
    row = run_row(system, arm, rounds, shots, replicate)
    family = run_family(system, arm, rounds, shots, replicate).set_index('uid')
    if rounds is None:
        [allocation_file] = run_folder(row).glob(f'shot_allocation_*_shots{shots}_*')
        lines = [line.split() for line in allocation_file.read_text().splitlines() if line.startswith('ucsf_')]
        history = pd.DataFrame(dict(round=1, uid=[line[0] for line in lines], shots_round_total=[int(line[1]) for line in lines], active=1))
        history['admission_score'] = np.nan
    else:
        [history_file] = run_folder(row).glob(f'round_history_*_shots{shots}_*_rounds{rounds}_*.csv')
        history = pd.read_csv(history_file)
    unknown = set(history.uid) - set(family.index)
    if unknown:
        raise ValueError(f'{row.jsonl}: its round files name states outside its own family: {sorted(unknown)[:3]}')
    return history.assign(label=history.uid.map(family.label), seniority=history.uid.map(family.seniority), funded=history.shots_round_total > 0,
                          admitted=history.active == 1, candidate=history.admission_score.notna())


def active_sectors_by_round(system: System, arm: str, rounds: int, shots: int = 10**7, replicate: int = 1) -> dict[int, np.ndarray]:
    """{round: sector labels of the round's admitted UCSF states}, from the run's own round files. Admitted, not funded: run_history has both."""
    history = run_history(system, arm, rounds, shots, replicate)
    return {int(r): history.label[(history['round'] == r) & history.admitted].to_numpy() for r in sorted(history['round'].unique())}


@dataclass
class RunSpaces:
    """The determinant sets of a run, flat addresses. ``bag``: the sample file, in its order (rounds' draws, each followed by its spin partners);
    ``bag_size_by_round``: its length after each round; ``solve``: the final state's determinants; ``direct_draws``: S_draw, None when
    unavailable (no first_drawn_round export); ``first_drawn_round``: per bag position (0: only a spin partner), None without export;
    ``unique_direct_draws``: |S_draw|, known from the shot records even without the set."""
    bag: np.ndarray
    bag_size_by_round: dict[int, int]
    solve: np.ndarray
    direct_draws: np.ndarray | None
    first_drawn_round: np.ndarray | None
    unique_direct_draws: int


def round_export_path(row: pd.Series, rounds: int | None, shots: int = 10**7) -> Path | None:
    """The run's round_psi0 file (main.py --export_subspace_ground_states), None without one; ValueError for two: they are not "no export"."""
    if rounds is None:
        return None
    found = list(run_folder(row).glob(f'round_psi0_*_shots{shots}_*_rounds{rounds}_*.npz'))
    if len(found) > 1:
        raise ValueError(f'{row.jsonl}:{row.line}: {len(found)} round_psi0 exports in {run_folder(row)}')
    return found[0] if found else None


def run_spaces(system: System, arm: str, rounds: int | None, shots: int = 10**7, replicate: int = 1) -> RunSpaces:
    """The run's sets, checked: distinct determinants, the export's bag is the sample file's, and S_solve is the spin completion of what was drawn
    (each configuration whole; so nothing is injected: no baseline set B, no initial determinants). ValueError on any mismatch."""
    row = run_row(system, arm, rounds, shots, replicate)
    occupations = np.loadtxt(REPO_ROOT / repo_relative(record_config(row)['read_from'])).astype(np.int64)
    bag = system.addresses(*kernel.occupation_strings(occupations))
    solve = qsense_final_state(system, arm, rounds, shots, replicate).addresses
    configurations = system.fci.configurations
    closure = np.flatnonzero(np.isin(configurations, configurations[bag]))
    if not np.array_equal(np.sort(solve), closure):
        raise ValueError(f'{row.jsonl}:{row.line}: S_solve is not the spin completion of its sample file')
    if rounds is None:          # the sample file holds the draws alone
        return RunSpaces(bag, {1: len(bag)}, solve, bag, None, len(bag))
    folder = run_folder(row)
    [summary_file] = folder.glob(f'round_summary_*_shots{shots}_*_rounds{rounds}_*.csv')
    summary = pd.read_csv(summary_file)
    sizes = {int(r): int(n) for r, n in zip(summary['round'], summary.cumulative_unique_dets)}
    history = run_history(system, arm, rounds, shots, replicate)
    unique_draws = int(history[history['round'] == history['round'].max()].seen_count.sum())
    if len(bag) != sizes[max(sizes)]:
        raise ValueError(f'{row.jsonl}: {len(bag)} determinants in the sample file, {sizes[max(sizes)]} in its round summary')
    export = round_export_path(row, rounds, shots)
    if export is None:
        return RunSpaces(bag, sizes, solve, None, None, unique_draws)
    with np.load(export) as exported:
        if not np.array_equal(system.addresses(exported['alpha_strings'], exported['beta_strings']), bag):
            raise ValueError(f'{export.name}: its bag is not the sample file\'s')
        first_drawn = exported['first_drawn_round']
    if int((first_drawn > 0).sum()) != unique_draws:
        raise ValueError(f'{export.name}: {int((first_drawn > 0).sum())} drawn determinants, {unique_draws} in its round history')
    if not np.array_equal(closure, np.flatnonzero(np.isin(configurations, configurations[bag[first_drawn > 0]]))):
        raise ValueError(f'{export.name}: its bag holds determinants that are neither drawn nor spin partners of a drawn one')
    return RunSpaces(bag, sizes, solve, bag[first_drawn > 0], first_drawn, unique_draws)


def set_composition_rows(system: System, spaces: dict[str, np.ndarray], epsilons) -> list[dict]:
    """One row per (named determinant set, amplitude cutoff): dimension, W(X), its size overhead for coverage, |X| / D_min(W(X)), and composition."""
    rows = []
    for name, addresses in spaces.items():
        addresses = validated_addresses(addresses, system.fci.hamiltonian.size)
        weight = float(system.fci_weights[addresses].sum())
        d_min = smallest_set_for_weight(system.descending_cumulative_weight, weight)
        rows += [dict(set=name, dim=len(addresses), weight=weight, d_min=d_min, coverage_size_overhead=len(addresses) / d_min if d_min == d_min else float('nan'),
                      **composition(system.fci_coefficients, addresses, epsilon)) for epsilon in epsilons]
    return rows


def coverage_rows(system: System, arm: str, rounds: int | None, shots: int = 10**7, replicate: int = 1) -> list[dict]:
    """One row per (round, oracle domain) of a run: k admitted sectors, |A|, W(A), the best weight any k sectors of the domain hold and the
    shortfall of the actual selection against it. k includes the mandatory seed sectors. Domains, each inside the one before:
    - 'all physical sectors': every open-shell pattern of the space (for N2, also seniority 8 and 10, which these runs could not admit);
    - 'built family': the study's states (the preprocessing limit is the gap to the domain above);
    - 'built family with seed sectors': the round-1 sectors are forced in (the gap is what the fixed start costs);
    - 'this decision's candidates': what was admitted before stays, the same number of new sectors from this round's scored candidates (the gap
      above mixes earlier choices and sectors H does not connect to psi_0 yet; the gap to W(A) is this round's ranking). Only with admission.
    Checks that the oracles are ordered, so 1 - W(A) = [1 - W*(k)] + [W*(k) - W(A)] telescopes with non-negative steps. No baseline set: run_spaces
    shows none is injected. On the seed-constrained row, the shortfall against that oracle's sectors O by what happened to them: sectors of O never scored as a candidate through
    this round (discovery), scored but not admitted (ranking), less the weight of the admitted sectors outside O; these three add up to the shortfall."""
    history = run_history(system, arm, rounds, shots, replicate)
    family = run_family(system, arm, rounds, shots, replicate)
    config = record_config(run_row(system, arm, rounds, shots, replicate))
    weights, sizes = system.sector_weights, system.sector_sizes
    physical = np.flatnonzero(sizes)
    has_admission = config.get('sector_admission_scorer') is not None
    seeds = (family.label[family.seniority.isin(int(x) for x in str(config['initial_sectors']).split(','))].to_numpy() if has_admission
             else np.array([], dtype=np.int64))
    rows, previous, funded_so_far, ever_candidate = [], np.array([], dtype=np.int64), np.array([], dtype=np.int64), np.array([], dtype=np.int64)
    for r in sorted(history['round'].unique()):
        now = history[history['round'] == r]
        admitted = np.sort(now.label[now.admitted].to_numpy())
        funded_so_far = np.union1d(funded_so_far, now.label[now.funded].to_numpy())
        ever_candidate = np.union1d(ever_candidate, now.label[now.candidate].to_numpy())
        new = np.setdiff1d(admitted, previous)
        k, available = len(admitted), float(weights[admitted].sum())
        domains = {'all physical sectors': oracle_weight(weights, k, physical), 'built family': oracle_weight(weights, k, family.label.to_numpy())}
        if has_admission:
            domains['built family with seed sectors'] = oracle_weight(weights, k, family.label.to_numpy(), seeds)
            candidates = now.label[now.candidate].to_numpy()
            domains["this decision's candidates"] = (available if r == 1 else
                                                     float(weights[previous].sum() + np.sort(weights[candidates])[::-1][:len(new)].sum()))
        values = list(domains.values())
        if not all(a >= b - 1e-12 for a, b in zip(values, values[1:] + [available])):
            raise ValueError(f'{system.name} {arm} R={rounds} round {r}: oracles out of order {values}, W(A) = {available}')
        for domain, oracle in domains.items():
            attribution = {}
            if domain == 'built family with seed sectors':
                free = np.setdiff1d(family.label.to_numpy(), seeds)
                best = np.union1d(seeds, free[np.argsort(-weights[free], kind='stable')[:k - len(seeds)]])
                missed = np.setdiff1d(best, admitted)
                attribution = dict(oracle_sectors_never_candidate=float(weights[np.setdiff1d(missed, ever_candidate)].sum()),
                                   oracle_sectors_rejected_candidate=float(weights[np.intersect1d(missed, ever_candidate)].sum()),
                                   admitted_outside_oracle=float(weights[np.setdiff1d(admitted, best)].sum()))
                if abs(attribution['oracle_sectors_never_candidate'] + attribution['oracle_sectors_rejected_candidate'] - attribution['admitted_outside_oracle'] - (oracle - available)) > 1e-12:
                    raise ValueError('the shortfall attribution does not add up')
            rows.append(dict(run_id=run_id(system, arm, rounds, shots, replicate), round=int(r), oracle_domain=domain, k=k, k_includes_seed_sectors=has_admission,
                             k_funded_through_round=len(funded_so_far), dim_A=int(sizes[admitted].sum()), weight_A=available, missing_available_weight=1 - available,
                             weight_funded_through_round=float(weights[funded_so_far].sum()), oracle_weight=oracle, oracle_missing_weight=1 - oracle,
                             selection_shortfall=oracle - available, **attribution))
        previous = admitted
    return rows


@dataclass
class Preparation:
    """One state's sampling law: ``addresses`` lists its determinants, ``probabilities`` p_s,d (0 only where the state has no support),
    ``amplitudes`` in PySCF's phase (for overlaps only)."""
    label: int
    addresses: np.ndarray
    probabilities: np.ndarray
    amplitudes: np.ndarray
    source: str


def preparation_from_state(system: System, occupations: np.ndarray, amplitudes: np.ndarray, source: str) -> Preparation:
    """A Preparation of a UCSF state (main.py's occupations and amplitudes), checked: its probabilities normalized, its determinants distinct and
    all of one open-shell pattern. ValueError otherwise."""
    hamiltonian = system.fci.hamiltonian
    occupations, amplitudes = np.asarray(occupations), np.asarray(amplitudes, dtype=float)
    probabilities = state_probabilities(amplitudes)
    alpha, beta = kernel.occupation_strings(occupations)
    patterns = np.unique(alpha ^ beta)
    if len(patterns) != 1:
        raise ValueError('a UCSF state spans more than one open-shell pattern')
    addresses = system.addresses(alpha, beta)
    _, phased = kernel.ucsf_vector(occupations, amplitudes, hamiltonian.norb, hamiltonian.nelec)
    return Preparation(int(patterns[0]), addresses, probabilities, phased, source)


def fixed_reference_preparations(system: System) -> dict[int, Preparation]:
    """{sector label: its state} of the all-sector table (fixed-reference angles, never a headline run's adapted states); 'not built' sectors
    are left out, so a missing sector stays missing."""
    table = all_sector_ucsfs(system)
    all_sector_provenance(system, table)
    built = table[table.source != 'not built']
    return {int(row.label): preparation_from_state(system, row.occupations, row.amplitudes, row.source) for row in built.itertuples()}


PREPARATION_CONTROLS = ('actual', 'uniform over full sector', 'uniform over nonzero support', 'uniform over non-tiny support')


def controlled_batch(system: System, preparation: Preparation, shots: int, control: str = 'actual') -> tuple[np.ndarray, np.ndarray, int]:
    """(addresses, probabilities, shots) of a batch from a state's sector with the state's own law, or a control on the same sector with the same
    shots. Controls are diagnostics, neither asserted improvements nor optimal samplers. 'uniform over full sector' reaches zero-support SDs;
    'uniform over nonzero support' keeps the strictly nonzero support; 'uniform over non-tiny support' also leaves out p < TINY_PROBABILITY (roundoff
    amplitudes, or amplitudes too small to matter, never drawn): against it, the actual law differs only by its concentration within what it can really draw."""
    if control == 'actual':
        return preparation.addresses, preparation.probabilities, int(shots)
    if control == 'uniform over full sector':
        addresses = system.sector_addresses[preparation.label]
    elif control == 'uniform over nonzero support':
        addresses = preparation.addresses[preparation.probabilities > 0]
    elif control == 'uniform over non-tiny support':
        addresses = preparation.addresses[preparation.probabilities >= TINY_PROBABILITY]
    else:
        raise ValueError(f'unknown control {control!r}')
    return addresses, np.full(len(addresses), 1 / len(addresses)), int(shots)


def preparation_sector_rows(system: System, preparations: dict[int, Preparation], epsilons) -> list[dict]:
    """One row per (state, amplitude cutoff): FCI weight of its sector and on its zero and tiny probabilities, its probability mass above and below
    the cutoff, how its above-cutoff SDs share it, and F = |<phi|psi_FCI>|^2 with the part of F the sector's own weight allows (auxiliary: a
    fidelity does not determine how efficiently computational-basis draws recover SDs)."""
    coefficients, weights = system.fci_coefficients, system.fci_weights
    rows = []
    for label, preparation in preparations.items():
        addresses, p = preparation.addresses, preparation.probabilities
        full_sector = system.sector_addresses[label]
        if not np.array_equal(np.sort(addresses), full_sector):
            raise ValueError(f'{system.name}: the state of sector {label} does not list its whole sector')
        sector_weight = float(weights[addresses].sum())
        zero, tiny = p == 0, (p > 0) & (p < TINY_PROBABILITY)
        overlap = fidelity_with_reference(addresses, preparation.amplitudes, coefficients)
        common = dict(label=label, seniority=bin(label).count('1'), source=preparation.source, sector_size=len(full_sector), listed=len(addresses),
                      nonzero_support=int((~zero).sum()), tiny_probability=int(tiny.sum()), sector_weight=sector_weight,
                      weight_on_zero_probability=float(weights[addresses][zero].sum()), weight_on_tiny_probability=float(weights[addresses][tiny].sum()),
                      fidelity=overlap, fidelity_over_sector_weight=overlap / sector_weight if sector_weight > 0 else float('nan'))
        for epsilon in epsilons:
            above = np.abs(coefficients[addresses]) > epsilon
            p_above = p[above]
            rows.append(dict(**common, epsilon=epsilon, above_cutoff=int(above.sum()), above_cutoff_zero_probability=int((p_above == 0).sum()),
                             above_cutoff_tiny_probability=int(((p_above > 0) & (p_above < TINY_PROBABILITY)).sum()),
                             probability_above_cutoff=float(p_above.sum()), probability_below_cutoff=float(p[~above].sum()),
                             p_above_median=float(np.median(p_above)) if len(p_above) else float('nan'),
                             p_above_min=float(p_above.min()) if len(p_above) else float('nan'),
                             p_above_max=float(p_above.max()) if len(p_above) else float('nan')))
    return rows


def fixed_batch_rows(system: System, preparations: dict[int, Preparation], shots_by_label: dict[int, int], epsilons, collected: np.ndarray | None = None) -> list[dict]:
    """Expected recovery of fixed batches, ``shots_by_label`` per state, for the actual preparations and both uniform controls, at both levels:
    'direct draws' and 'spin completed' (the completion map of main.py, no initial pool: none exists in these runs). Relative gains are
    against the FCI weight of the funded sectors not yet collected."""
    rows = []
    configurations = system.fci.configurations
    weights = system.fci_weights
    funded = [label for label, n in shots_by_label.items() if n > 0]
    collected_weight = 0.0 if collected is None else float(weights[collected].sum())
    available = float(system.sector_weights[funded].sum()) - collected_weight
    for control in PREPARATION_CONTROLS:
        batches = [controlled_batch(system, preparations[label], shots_by_label[label], control) for label in funded]
        share = {epsilon: sum(n * float(p[np.abs(system.fci_coefficients[a]) > epsilon].sum()) for a, p, n in batches) / max(sum(b[2] for b in batches), 1)
                 for epsilon in epsilons}
        for level, groups in (('direct draws', None), ('spin completed', configurations)):
            for row in expected_recovery(system.fci_coefficients, batches, epsilons, collected, groups):
                rows.append(dict(control=control, level=level, funded_states=len(funded), available_weight=available,
                                 expected_shot_share_above_cutoff=share[row['epsilon']], **row,
                                 expected_fraction_of_available=row['expected_new_weight'] / available if available > 0 else float('nan')))
    return rows


def amplitude_band_rows(system: System, preparations: dict[int, Preparation], shots_by_label: dict[int, int], edges) -> list[dict]:
    """Which FCI amplitudes fixed batches recover. One row per (control, band of |c_FCI| between consecutive ``edges``, descending, last band down to
    FCI_NUMERICAL_ZERO): determinants, FCI weight, how many have p = 0 or tiny p, and over the band the median p and the median inclusion
    probability, the expected number recovered and the expected weight recovered. Total probability mass alone would hide concentration."""
    coefficients, weights = np.abs(system.fci_coefficients), system.fci_weights
    bands = list(zip([np.inf, *edges], [*edges, FCI_NUMERICAL_ZERO]))
    rows = []
    for control in PREPARATION_CONTROLS:
        probability, inclusion = np.zeros(len(weights)), np.zeros(len(weights))
        for label, shots in shots_by_label.items():
            addresses, p, n = controlled_batch(system, preparations[label], shots, control)
            probability[addresses] = p
            with np.errstate(divide='ignore'):      # p = 1: always drawn
                inclusion[addresses] = -np.expm1(n * np.log1p(-p)) if n > 0 else 0.0
        reachable = np.isin(system.open_shell_patterns, list(shots_by_label))
        for upper, lower in bands:
            inside = (coefficients <= upper) & (coefficients > lower) & reachable
            if not inside.any():
                continue
            rows.append(dict(control=control, band_upper=upper, band_lower=lower, determinants=int(inside.sum()), weight=float(weights[inside].sum()),
                             zero_probability=int((probability[inside] == 0).sum()),
                             tiny_probability=int(((probability[inside] > 0) & (probability[inside] < TINY_PROBABILITY)).sum()),
                             median_probability=float(np.median(probability[inside])), median_inclusion=float(np.median(inclusion[inside])),
                             expected_recovered=float(inclusion[inside].sum()), expected_recovered_weight=float(np.sum(weights[inside] * inclusion[inside]))))
    return rows


def run_round_preparations(system: System, arm: str, rounds: int | None, shots: int = 10**7, replicate: int = 1
                           ) -> tuple[dict[int, dict[str, Preparation]], dict[int, dict[str, str]]]:
    """({round: {uid: the state as the round drew from it}}, {round: {uid: why not}}) through sqdlab's RunStates.round_preparations: fixed-reference
    states from the run's cache; a state admitted under psi_0-referenced angles is its rebuild, from the run's exported psi_0 and rebuild cache,
    kept through later rounds. A state that cannot be recovered stays missing, never replaced by its fixed-reference state."""
    row = run_row(system, arm, rounds, shots, replicate)
    history = run_history(system, arm, rounds, shots, replicate)
    active = {int(r): rows.uid[rows.admitted].astype(str).tolist() for r, rows in history.groupby('round')}
    export = round_export_path(row, rounds, shots)
    exported = np.load(export) if export is not None else None
    try:
        states, missing = run_states(row).round_preparations(active, history, exported)
    finally:
        if exported is not None:
            exported.close()
    kept: dict[str, tuple] = {}
    prepared = {}
    for r, by_uid in states.items():
        prepared[r] = {}
        for uid, state in by_uid.items():
            version = hashlib.sha256(np.asarray(state[2], dtype=float).tobytes()).hexdigest()[:16]
            if kept.get(uid, (None,))[0] != version:
                kept[uid] = (version, preparation_from_state(system, np.array([np.asarray(o) for o in state[0]]), state[2], f'round {r} state'))
            prepared[r][uid] = kept[uid][1]
    return prepared, missing


def conditional_next_batch_rows(system: System, arm: str, rounds: int | None, epsilons, shots: int = 10**7, replicate: int = 1) -> list[dict]:
    """One row per (round, level, control, cutoff): what round r's draws bring given the run's history through round r - 1. Exact conditional
    expectations: round r's states and allocation are fixed by that history and its draws are independent. Controls hold the other factor fixed,
    at equal total shots: 'uniform allocation' keeps the actual preparations and splits the round's shots evenly over its admitted states; the two
    uniform preparations keep the realized allocation. Level 'spin completed' compares with the bag; 'direct draws' needs first_drawn_round.
    The realized values come with the actual row. A round with a funded or admitted state that cannot be recovered (the uniform allocation funds every
    admitted one) gets one 'preparation unavailable' row."""
    prepared, missing = run_round_preparations(system, arm, rounds, shots, replicate)
    history = run_history(system, arm, rounds, shots, replicate)
    spaces = run_spaces(system, arm, rounds, shots, replicate)
    identity = dict(run_id=run_id(system, arm, rounds, shots, replicate))
    weights, coefficients, configurations = system.fci_weights, system.fci_coefficients, system.fci.configurations
    rows = []
    for r in sorted(prepared):
        now = history[history['round'] == r]
        funded = now[now.funded]
        if (set(funded.uid) | set(now.uid[now.admitted])) - set(prepared[r]):
            rows.append(dict(identity, round=r, status='preparation unavailable', reason=next(iter(missing[r].values()), 'state not recovered'),
                             shots_round=int(funded.shots_round_total.sum()), funded_states=len(funded)))
            continue
        admitted_labels = now.label[now.admitted].to_numpy()
        available_sector_weight = float(system.sector_weights[admitted_labels].sum())
        total = int(funded.shots_round_total.sum())
        admitted_uids = now.uid[now.admitted].tolist()
        uniform_shots = dict(zip(admitted_uids, uniform_allocation(total, len(admitted_uids))))
        realized_shots = dict(zip(funded.uid, funded.shots_round_total))
        setups = [('actual', 'realized allocation', realized_shots), ('actual', 'uniform allocation', uniform_shots),
                  *((control, 'realized allocation', realized_shots) for control in PREPARATION_CONTROLS[1:])]
        funded_probability = np.zeros(system.fci.hamiltonian.size)
        for uid in funded.uid:
            funded_probability[prepared[r][uid].addresses] = prepared[r][uid].probabilities
        out_of_reach = np.isin(system.open_shell_patterns, funded.label.to_numpy()) & (funded_probability < TINY_PROBABILITY)
        before = 0 if r == min(prepared) else spaces.bag_size_by_round[r - 1]
        levels = [('spin completed', spaces.bag[:before], spaces.bag[before:spaces.bag_size_by_round[r]], configurations)]
        if spaces.first_drawn_round is not None:
            drawn = spaces.first_drawn_round
            levels.append(('direct draws', spaces.bag[(drawn > 0) & (drawn < r)], spaces.bag[drawn == r], None))
        for level, collected, realized_new, groups in levels:
            available = available_sector_weight - float(weights[collected].sum())
            uncollected = np.ones(system.fci.hamiltonian.size, dtype=bool)
            uncollected[collected] = False
            if groups is None:      # no determinant of a configuration without any drawable member can enter; with completion, drawable members bring it
                unreachable = float(weights[uncollected & out_of_reach].sum())
            else:
                drawable = np.unique(groups[~out_of_reach & np.isin(system.open_shell_patterns, funded.label.to_numpy())])
                unreachable = float(weights[uncollected & out_of_reach & ~np.isin(groups, drawable)].sum())
            for control, allocation, allocated in setups:
                batches = [controlled_batch(system, prepared[r][uid], n, control) for uid, n in allocated.items() if n > 0]
                share = {epsilon: sum(n * float(p[np.abs(coefficients[a]) > epsilon].sum()) for a, p, n in batches) / total for epsilon in epsilons}
                for row in expected_recovery(coefficients, batches, epsilons, collected, groups):
                    extra = {}
                    if control == 'actual' and allocation == 'realized allocation':
                        realized = composition(coefficients, realized_new, row['epsilon'])
                        extra = dict(realized_new_weight=float(weights[realized_new].sum()), realized_new_above_cutoff=realized['above_cutoff'],
                                     realized_new_below_cutoff=realized['below_cutoff'])
                    rows.append(dict(identity, round=r, status='ok', reason='', level=level, preparation=control, allocation=allocation, shots_round=total,
                                     funded_states=len(batches), available_weight=available, available_weight_out_of_reach=unreachable,
                                     expected_shot_share_above_cutoff=share[row['epsilon']], **row,
                                     expected_fraction_of_available=row['expected_new_weight'] / available if available > 0 else float('nan'), **extra))
    return rows


def out_of_reach_determinants(system: System, preparations) -> np.ndarray:
    """The SDs of these preparations' sectors no draw can bring, even through spin completion: p < TINY_PROBABILITY in every given preparation and nothing
    drawable in their spatial configuration."""
    probability = np.zeros(system.fci.hamiltonian.size)
    labels = set()
    for preparation in preparations:
        probability[preparation.addresses] = np.maximum(probability[preparation.addresses], preparation.probabilities)
        labels.add(preparation.label)
    inside = np.isin(system.open_shell_patterns, sorted(labels))
    configurations = system.fci.configurations
    return np.flatnonzero(inside & ~np.isin(configurations, configurations[inside & (probability >= TINY_PROBABILITY)]))


def missing_determinant_split_row(system: System, arm: str, rounds: int | None, shots: int = 10**7, replicate: int = 1) -> dict:
    """What lies between a run's S_solve and all of its admitted sectors A, by cause, and what adding each part back does to the energy (lowest root, any
    spin, with <S^2> of the first enlarged state; a re-diagonalization, never a coverage formula; each step adds to the one before, so the energy steps depend on this order):
    X: out of reach of the funded states; U: the sectors admitted but never funded; R: the rest, reachable and funded but not drawn (finite sampling).
    A run whose preparations are not recovered gets status 'preparation unavailable'."""
    prepared, _ = run_round_preparations(system, arm, rounds, shots, replicate)
    history = run_history(system, arm, rounds, shots, replicate)
    identity = dict(run_id=run_id(system, arm, rounds, shots, replicate))
    funded = history[history.funded]
    if any(uid not in prepared[r] for r, uid in zip(funded['round'], funded.uid)):
        return dict(identity, status='preparation unavailable')
    spaces = run_spaces(system, arm, rounds, shots, replicate)
    last = history['round'].max()
    admitted = np.flatnonzero(np.isin(system.open_shell_patterns, history.label[(history['round'] == last) & history.admitted].to_numpy()))
    versions = {id(prepared[r][uid]): prepared[r][uid] for r, uid in zip(funded['round'], funded.uid)}
    out_of_reach = out_of_reach_determinants(system, versions.values())
    if len(np.intersect1d(out_of_reach, spaces.solve)):
        raise ValueError(f'{identity["run_id"]}: its solve space holds determinants its preparations cannot reach')
    never_funded = np.flatnonzero(np.isin(system.open_shell_patterns, np.setdiff1d(history.label[(history['round'] == last) & history.admitted].to_numpy(), funded.label.to_numpy())))
    rest = np.setdiff1d(admitted, np.concatenate([spaces.solve, out_of_reach, never_funded]))
    weights, reference = system.fci_weights, system.fci.energy
    with_reach = np.union1d(spaces.solve, out_of_reach)
    with_unfunded = np.union1d(with_reach, never_funded)
    enlarged_state, enlarged_residual = subspace_ground_state(system, with_reach)      # whole configurations are added, so the space stays spin complete
    return dict(identity, status='ok', spin_square_S_plus_out_of_reach=system.spin_square(enlarged_state), residual_S_plus_out_of_reach=enlarged_residual, dim_S=len(spaces.solve), dim_A=len(admitted), out_of_reach=len(out_of_reach), never_funded=len(never_funded), rest=len(rest),
                weight_outside_A=1 - float(weights[admitted].sum()), weight_out_of_reach=float(weights[out_of_reach].sum()), weight_never_funded=float(weights[never_funded].sum()), weight_rest=float(weights[rest].sum()),
                error_S=subspace_energy(system, spaces.solve) - reference, error_S_plus_out_of_reach=subspace_energy(system, with_reach) - reference,
                error_plus_never_funded=subspace_energy(system, with_unfunded) - reference, error_A=subspace_energy(system, admitted) - reference)


def capped_angle_rows(system: System, arm: str, rounds: int, shots: int = 10**7, replicate: int = 1, scale: float = 0.99) -> list[dict]:
    """Do angles at exactly the pi/4 cap make whole configurations of a rebuilt state unreachable? One row per candidate of each rebuild round (read from the run's
    rebuild cache, built by its own function): its pair count, capped and zero angles, the spatial configurations with total probability below TINY_PROBABILITY, and
    the same count with only the capped angles, or only the others, multiplied by ``scale``. A control on the states; not a proposed cap and no statement about energies.
    Empty for a run without psi_0 rebuild or export. A rebuild-cache miss raises MissingCachedResult: a shorter table would look like fewer unreachable configurations.
    "Unreachable" here sums p over the configuration; out_of_reach_determinants takes its largest member. They differ by at most the configuration's size, and agree on the runs checked."""
    row = run_row(system, arm, rounds, shots, replicate)
    states, export = run_states(row), round_export_path(row, rounds, shots)
    if states.builder is None or export is None:
        return []
    builder, history = states.builder, run_history(system, arm, rounds, shots, replicate)
    cap = np.pi / 4
    is_capped = lambda theta: abs(abs(float(theta)) - cap) < 1e-12

    def unreachable_configurations(state) -> int:
        alpha, beta = kernel.occupation_strings(np.asarray(state[0]))
        _, inverse = np.unique(alpha & beta, return_inverse=True)
        return int((np.bincount(inverse, weights=np.abs(np.asarray(state[2], dtype=float)) ** 2) < TINY_PROBABILITY).sum())
    rows = []
    with np.load(export) as exported:
        occupations = interleaved_occupations(exported['alpha_strings'], exported['beta_strings'], int(exported['norb']))
        exported_rounds = [int(x) for x in exported['round']]
        for r in exported_rounds[1:]:
            uids = sorted(history.uid[(history['round'] == r) & history.candidate].astype(str), key=states.index_of_uid.__getitem__)
            if not uids:
                continue
            k = exported_rounds.index(r - 1)
            # the builder's own fingerprint and loader: its public cached_states returns the states without their angles
            loaded = builder._load(builder._fingerprint(uids, occupations[:int(exported['bag_size'][k])], np.asarray(exported[f'coefficients_round{r - 1}'], dtype=float), float(exported['energy'][k])), uids)
            if loaded is None:
                raise MissingCachedResult(f'{system.name} {arm} R={rounds} replicate {replicate}: the rebuild cache has no entry for round {r}')
            thetas = loaded[0]
            indices = [builder.index_of_uid[u] for u in uids]
            variants = [builder._states(indices, thetas),
                        builder._states(indices, [[float(t) * scale if is_capped(t) else float(t) for t in group] for group in thetas]),
                        builder._states(indices, [[float(t) if is_capped(t) else float(t) * scale for t in group] for group in thetas])]
            for uid, group, as_built, capped_scaled, others_scaled in zip(uids, thetas, *variants):
                rows.append(dict(run_id=run_id(system, arm, rounds, shots, replicate), round=r, uid=uid, seniority=int(uid.split('lead_sen=')[1]), pairs=len(group), capped_angles=sum(map(is_capped, group)),
                                 zero_angles=sum(abs(float(t)) < 1e-14 for t in group), configurations=len(np.unique(np.bitwise_and(*kernel.occupation_strings(np.asarray(as_built[0]))))),
                                 unreachable_configurations=unreachable_configurations(as_built), unreachable_with_capped_scaled=unreachable_configurations(capped_scaled),
                                 unreachable_with_others_scaled=unreachable_configurations(others_scaled)))
    return rows


def repetition_rows(system: System, arm: str, rounds: int | None, shots: int = 10**7, replicate: int = 1) -> list[dict]:
    """Observed repetition per round and in total: shots from the run's records; unique direct draws from seen_count (uniform baseline: its sample
    file); never from the spin-completed dimension. Reported as shots_per_unique_draw = shots / unique, and repeated_shot_fraction = 1 - unique /
    shots; NaN when nothing was drawn. Repetition alone says nothing about the energy."""
    history = run_history(system, arm, rounds, shots, replicate)
    spaces = run_spaces(system, arm, rounds, shots, replicate)
    rows = []
    if rounds is None:
        per_round = [(1, int(history.shots_round_total.sum()), spaces.unique_direct_draws)]
    else:
        pivot = history.pivot(index='uid', columns='round', values='seen_count').fillna(0)
        new_by_round = pivot.diff(axis=1).fillna(pivot).sum().astype(int)
        per_round = [(int(r), int(history.shots_round_total[history['round'] == r].sum()), int(new_by_round[r])) for r in pivot.columns]
    for r, n_shots, unique in per_round + [('total', sum(x[1] for x in per_round), sum(x[2] for x in per_round))]:
        rows.append(dict(run_id=run_id(system, arm, rounds, shots, replicate), round=r, shots=n_shots, new_unique_direct_draws=unique,
                         shots_per_unique_draw=n_shots / unique if unique else float('nan'), repeated_shot_fraction=1 - unique / n_shots if n_shots else float('nan'),
                         spin_completed_dim=len(spaces.solve) if r == 'total' else float('nan')))
    return rows


def run_identity_row(system: System, arm: str, rounds: int | None, shots: int = 10**7, replicate: int = 1) -> dict:
    """One row of runs.csv: what every table's run_id stands for. E_before is the FCIDUMP-frame energy every comparison here uses; E_after, after the
    final orbital rotation, is a different comparison (the manuscript's) and is only listed."""
    row = run_row(system, arm, rounds, shots, replicate)
    config = record_config(row)
    export = round_export_path(row, rounds, shots)
    return dict(run_id=run_id(system, arm, rounds, shots, replicate), system=system.name, fcidump=system.fcidump, fcidump_sha256_16=file_hash(REPO_ROOT / system.fcidump),
                orbital_frame='FCIDUMP orbitals (before the final rotation)', arm=arm, rounds=rounds, shots=shots, replicate=replicate, seed=config.get('seed'),
                condition=row.condition, method=row.method, record=f'{row.jsonl}:{row.line}',
                root_settings='S = 0 targeted (--enforce_spin_symmetry)' if config.get('enforce_spin_symmetry') else 'lowest root, any spin',
                eigensolver_tol=config.get('eigensolver_tol'), energy_before_rotation=row.E_before, energy_after_rotation=row.E_after, spin_square_before_rotation=row.S2_before,
                dim=row.dim, dim_sampled=row.dim_sampled, angle_reference=config.get('en_csf_angle_reference') or 'fixed reference', theta_ref_seniority=config.get('theta_ref_seniority'),
                initial_sectors=config.get('initial_sectors'), sector_step=config.get('sector_step'), admission_scorer=config.get('sector_admission_scorer'),
                admission_threshold=config.get('sector_admission_threshold'), enrich_between_rounds=config.get('enrich_between_rounds'), per_state_seeding=config.get('per_state_seeding'),
                round_export=repo_relative(str(export)) if export else '')


def hci_match(grid: pd.DataFrame, dim: float, energy_error: float) -> dict:
    """A QSENSE space against the HCI grid: the smallest grid state at least as low in energy, with the state below it that misses and the
    dimension ratio. Variational energies, no PT2; no interpolation across the grid's gaps."""
    by_energy = hci_grid_bracket(grid, grid.energy_error <= energy_error)
    row = dict(qsense_dim=dim, qsense_energy_error=energy_error, hci_dim_at_energy=by_energy['hci_dim'], hci_dim_below_missing_energy=by_energy['hci_dim_below_missing'],
               hci_grid_gap_at_energy=by_energy['hci_grid_gap'], dim_over_hci_at_energy=dim / by_energy['hci_dim'] if by_energy['hci_dim'] == by_energy['hci_dim'] else float('nan'))
    if by_energy['hci_dim'] == by_energy['hci_dim']:
        match = grid[grid.dim == by_energy['hci_dim']].iloc[0]
        row.update(hci_spin_square_at_energy=match.spin_square, hci_energy_error_at_energy=match.energy_error, hci_fidelity_at_energy=match.fidelity)
    return row


def sector_composition_rows(system: System, epsilons) -> list[dict]:
    """One row per (sector, amplitude cutoff) of every sector of the space, including those with nothing above the cutoff: the intrinsic capacity."""
    magnitudes, weights, labels = np.abs(system.fci_coefficients), system.fci_weights, system.open_shell_patterns
    sizes, sector_weights = system.sector_sizes, system.sector_weights
    rows = []
    for epsilon in epsilons:
        above = magnitudes > epsilon
        n_above = np.bincount(labels, weights=above, minlength=len(sizes)).astype(np.int64)
        weight_above = np.bincount(labels, weights=weights * above, minlength=len(sizes))
        for label in np.flatnonzero(sizes):
            rows.append(dict(label=int(label), seniority=bin(int(label)).count('1'), sector_size=int(sizes[label]), sector_weight=float(sector_weights[label]), epsilon=epsilon,
                             above_cutoff=int(n_above[label]), below_cutoff=int(sizes[label] - n_above[label]),
                             below_per_above=(sizes[label] - n_above[label]) / n_above[label] if n_above[label] else float('nan'),
                             weight_above_cutoff=float(weight_above[label]), weight_below_cutoff=float(sector_weights[label] - weight_above[label])))
    return rows


def removal_rows(system: System, state: State, epsilons) -> list[dict]:
    """Energetic removability of a state's below-cutoff determinants, one row per cutoff: how many, their weight, the upper bound delta_E_trial on what
    deleting them costs (removal_penalty), and the exact lowest root of H on what stays (any spin). Removing arbitrary determinants need
    not keep spin, so the bound and the re-optimized energy are comparable only with the state being the space's lowest root: ``lowest_root_gap`` is
    E(state) - E_lowest(space), 0 within the solver's tolerance when it is. ``residual``: of the eigenpair in its space."""
    hamiltonian = system.fci.hamiltonian
    vector = kernel.embed(state.coefficients, state.addresses, hamiltonian.size)
    sigma = hamiltonian.apply(vector)[state.addresses]
    residual = float(np.linalg.norm(sigma + (hamiltonian.ecore - state.energy) * state.coefficients))
    lowest_root_gap = state.energy - subspace_energy(system, state.addresses)
    magnitudes = np.abs(system.fci_coefficients)[state.addresses]
    rows = []
    for epsilon in epsilons:
        removed = magnitudes <= epsilon
        q = np.zeros(hamiltonian.size, dtype=state.coefficients.dtype)
        q[state.addresses[removed]] = state.coefficients[removed]
        penalty = removal_penalty(hamiltonian.apply(q)[state.addresses[removed]], state.coefficients[removed], state.energy, hamiltonian.ecore)
        row = dict(epsilon=epsilon, dim=len(state.addresses), removed=int(removed.sum()), retained=int((~removed).sum()), residual=residual, lowest_root_gap=lowest_root_gap, **penalty)
        if removed.any() and (~removed).any():
            row['reoptimized_increase'] = subspace_energy(system, state.addresses[~removed]) - state.energy
        rows.append(row)
    return rows


# This module and the kernels its tables call. Not the run records or the files they point to: a table's ``inputs`` name those it depends on.
TABLE_CODE_FILES = (Path(__file__), REPO / 'sqdlab' / 'subspace_states.py', REPO / 'sqdlab' / 'ucsf_states.py', REPO / 'sqdlab' / 'round_states.py', REPO / 'psi0_referenced_angles.py', REPO / 'utilcsf.py')
LIBRARY_SHA = hashlib.sha256(b''.join(path.read_bytes() for path in TABLE_CODE_FILES)).hexdigest()[:16]
REUSE_TABLES = True     # a table is read back when its JSON names this code's hash and the same inputs; else recomputed


def saved_table(name: str, inputs: dict, compute) -> pd.DataFrame:
    """TABLES/<name>.csv with its provenance in TABLES/<name>.json (the code hash, ``inputs``, commit, dirty files, date). Read back only when the code hash and the
    inputs are the same, so a rerun takes seconds. Any builder of a saved table must live in this module, or the hash does not cover it. Always returns what the CSV
    holds, floats exact, so a first run and a rerun see the same types and values."""
    import subprocess
    path, sidecar = TABLES / f'{name}.csv', TABLES / f'{name}.json'
    identity = dict(library_sha256_16=LIBRARY_SHA, inputs=json.loads(json.dumps(inputs, default=str)))
    stored = json.loads(sidecar.read_text()) if REUSE_TABLES and path.exists() and sidecar.exists() else {}
    if {k: stored.get(k) for k in identity} != identity:
        table = compute()
        if table.empty:
            raise ValueError(f'the table {name} computed no rows')
        TABLES.mkdir(parents=True, exist_ok=True)
        temporary = path.with_name(f'.{name}.{os.getpid()}.tmp.csv')       # a process killed mid-write must not leave a shorter table beside a matching JSON
        table.to_csv(temporary, index=False)
        os.replace(temporary, path)
        git = lambda *a: subprocess.run(['git', *a], cwd=REPO, capture_output=True, text=True).stdout.strip()
        sidecar.write_text(json.dumps(dict(identity, commit=git('rev-parse', 'HEAD'), dirty_files=git('status', '--porcelain', '--untracked-files=no').splitlines(),
                                           date=pd.Timestamp.now().isoformat(timespec='seconds')), indent=1))
    return pd.read_csv(path, float_precision='round_trip')


def load_systems() -> dict[str, System]:
    return {name: load_system(name) for name in SYSTEMS}


def runs_in_scope(systems: dict[str, System]) -> list[tuple]:
    """(system, arm, rounds, replicate) of every run of SCOPE_ARMS on disk at 1e7 shots."""
    return [(name, arm, rounds, replicate) for name, s in systems.items() for arm, rounds in SCOPE_ARMS for replicate in (1, 2, 3)
            if has_run(s, arm, rounds, replicate=replicate)]


def fcidump_identity(systems: dict[str, System]) -> dict[str, str]:
    return {name: s.fci.sha256 for name, s in systems.items()}


def record_of(system: System, arm: str, rounds: int | None, shots: int = 10**7, replicate: int = 1) -> str:
    """Where a run's record is. An ``inputs`` entry: a study edited in place with the same experiment names resolves to other records."""
    row = run_row(system, arm, rounds, shots, replicate)
    return f'{row.jsonl}:{row.line}'


def scope_identity(systems: dict[str, System], scope: list[tuple]) -> dict:
    """The ``inputs`` of a table over the runs in scope: which runs, on which Hamiltonians, and the records they resolve to."""
    records = [record_of(systems[name], arm, rounds, replicate=replicate) for name, arm, rounds, replicate in scope]
    return dict(runs=[list(x) for x in scope], records=records, fcidumps=fcidump_identity(systems))


def run_label(arm: str, rounds) -> str:
    return arm if pd.isna(rounds) else f'{arm}, R={int(rounds)}'


def with_run_label(table: pd.DataFrame) -> pd.DataFrame:
    return table.assign(run=[run_label(arm, rounds) for arm, rounds in zip(table.arm, table.rounds)])


def runs_table(systems: dict[str, System], scope: list[tuple]) -> pd.DataFrame:
    """runs.csv: one row per run in scope, its identity and its state's diagnostics. Each state's energy is checked against the record on load, and here against this FCIDUMP's H."""
    def row_with_state(name, arm, rounds, replicate):
        s = systems[name]
        spaces = run_spaces(s, arm, rounds, replicate=replicate)
        return dict(run_identity_row(s, arm, rounds, replicate=replicate), **{f'state_{k}': v for k, v in s.diagnostics(qsense_final_state(s, arm, rounds, replicate=replicate)).items()},
                    unique_direct_draws=spaces.unique_direct_draws, direct_draws_available=spaces.direct_draws is not None)
    table = saved_table('runs', scope_identity(systems, scope), lambda: pd.DataFrame([row_with_state(*x) for x in scope]))
    if not table.state_energy_check.abs().max() < ENERGY_TOL_HA:
        raise ValueError('a run state\'s stored energy is not its energy under this FCIDUMP')
    return with_run_label(table)


def hci_states_table(systems: dict[str, System]) -> pd.DataFrame:
    """hci_states.csv: diagnostics and provenance of every HCI grid state, by system and dimension."""
    table = saved_table('hci_states', dict(grid=HCI_THRESHOLD_GRID, seeds=HCI_SEED, fcidumps=fcidump_identity(systems)),
                        lambda: pd.concat([hci_table(s, HCI_THRESHOLD_GRID[name], HCI_SEED[name]) for name, s in systems.items()], ignore_index=True))
    if not table.energy_check.abs().max() < ENERGY_TOL_HA:
        raise ValueError('an HCI state\'s stored energy is not its energy under this FCIDUMP')
    return table


def hci_comparison_table(systems: dict[str, System], hci_states: pd.DataFrame) -> pd.DataFrame:
    """hci_comparison_by_budget.csv: every record of SCOPE_ARMS and BUDGETS against the system's HCI grid, by dimension at equal or better energy."""
    cells = [(name, arm, rounds, shots, replicate) for name, s in systems.items() for arm, rounds in SCOPE_ARMS for shots in BUDGETS for replicate in (1, 2, 3)
             if has_run(s, arm, rounds, shots, replicate)]

    def row(name, arm, rounds, shots, replicate):
        s, grid = systems[name], hci_states[hci_states.system == name]
        record = run_row(s, arm, rounds, shots, replicate)
        return dict(run_id=run_id(s, arm, rounds, shots, replicate), system=name, arm=arm, rounds=rounds, shots=shots, replicate=replicate,
                    **hci_match(grid, float(record.dim), float(record.E_before - s.fci.energy)))
    inputs = dict(runs=[list(x) for x in cells], records=[record_of(systems[name], arm, rounds, shots, replicate) for name, arm, rounds, shots, replicate in cells],
                  fcidumps=fcidump_identity(systems), grid=HCI_THRESHOLD_GRID, seeds=HCI_SEED)
    return with_run_label(saved_table('hci_comparison_by_budget', inputs, lambda: pd.DataFrame([row(*x) for x in cells])))


def coverage_table(systems: dict[str, System], scope: list[tuple]) -> pd.DataFrame:
    """coverage.csv: one row per (run, round, oracle domain)."""
    return saved_table('coverage', scope_identity(systems, scope),
                       lambda: pd.DataFrame([row for name, arm, rounds, replicate in scope for row in coverage_rows(systems[name], arm, rounds, replicate=replicate)]))


def composition_table(systems: dict[str, System], scope: list[tuple]) -> pd.DataFrame:
    """composition.csv: one row per (run or HCI state, set, cutoff). Refuses a run whose solve space leaves its admitted sectors."""
    def rows():
        out = []
        for name, arm, rounds, replicate in scope:
            s = systems[name]
            spaces = run_spaces(s, arm, rounds, replicate=replicate)
            admitted = (active_sectors_by_round(s, arm, rounds, replicate=replicate) if rounds else {1: run_family(s, arm, rounds, replicate=replicate).label.to_numpy()})
            final_sectors = admitted[max(admitted)]
            if not np.isin(s.open_shell_patterns[spaces.solve], final_sectors).all():
                raise ValueError(f'{run_id(s, arm, rounds, replicate=replicate)}: its solve space leaves its admitted sectors')
            sets = {'A': np.flatnonzero(np.isin(s.open_shell_patterns, final_sectors)), 'S_solve': spaces.solve}
            if spaces.direct_draws is not None:
                sets |= {'S_draw': spaces.direct_draws, 'spin completion additions': np.setdiff1d(spaces.solve, spaces.direct_draws)}
            out += [dict(run_id=run_id(s, arm, rounds, replicate=replicate), system=name, **row) for row in set_composition_rows(s, sets, EPSILONS)]
        for name, s in systems.items():
            for eps in HCI_THRESHOLD_GRID[name]:
                state = hci_final_state(s, eps, HCI_SEED[name])
                out += [dict(run_id=f'{name} | HCI {HCI_SEED[name]} | eps={eps!r}', system=name, **row) for row in set_composition_rows(s, {'HCI': state.addresses}, EPSILONS)]
        return pd.DataFrame(out)
    return saved_table('composition', dict(scope_identity(systems, scope), epsilons=EPSILONS, grid=HCI_THRESHOLD_GRID, seeds=HCI_SEED), rows)


def conditional_next_batch_table(systems: dict[str, System], scope: list[tuple], runs: pd.DataFrame) -> pd.DataFrame:
    """conditional_next_batch.csv: every run with rounds, by round, level, control and cutoff; 'preparation unavailable' rows name the reason."""
    table = saved_table('conditional_next_batch', dict(scope_identity(systems, scope), epsilons=EPSILONS),
                        lambda: pd.DataFrame([row for name, arm, rounds, replicate in scope if rounds is not None
                                              for row in conditional_next_batch_rows(systems[name], arm, rounds, EPSILONS, replicate=replicate)]
                                             ).merge(runs[['run_id', 'system', 'arm', 'rounds', 'replicate']], on='run_id'))
    return with_run_label(table)


def missing_determinant_split_table(systems: dict[str, System], scope: list[tuple]) -> pd.DataFrame:
    """missing_determinant_split.csv: the parts of A not in S added back in order, replicates 2 and 3 (the ones with every preparation recovered)."""
    inputs = dict(scope_identity(systems, scope), split_runs=[list(x) for x in MISSING_SPLIT_RUNS], replicates=[2, 3])
    return saved_table('missing_determinant_split', inputs, lambda: pd.DataFrame([
        dict(system=name, run=run_label(arm, rounds), replicate=replicate, **missing_determinant_split_row(s, arm, rounds, replicate=replicate))
        for name, s in systems.items() for arm, rounds in MISSING_SPLIT_RUNS for replicate in (2, 3) if has_run(s, arm, rounds, replicate=replicate)]))


def capped_angle_table(systems: dict[str, System], scale: float = 0.99) -> pd.DataFrame:
    """capped_angle_control.csv: rebuilt candidates of fully adaptive R = 3, replicates 2 and 3."""
    records = {name: [record_of(s, 'fully adaptive', 3, replicate=replicate) for replicate in (2, 3)] for name, s in systems.items()}
    return saved_table('capped_angle_control', dict(fcidumps=fcidump_identity(systems), records=records, scale=scale), lambda: pd.DataFrame([
        dict(system=name, replicate=replicate, **row) for name, s in systems.items() for replicate in (2, 3) for row in capped_angle_rows(s, 'fully adaptive', 3, replicate=replicate, scale=scale)]))


def energetic_removal_table(systems: dict[str, System]) -> pd.DataFrame:
    """energetic_removal.csv: the below-cutoff part of S_solve, fully adaptive R = 3 and the uniform arm, replicate 1. Refuses a re-optimized increase outside 0 to delta_E_trial."""
    def rows():
        out = []
        for name, s in systems.items():
            for arm, rounds in (('fully adaptive', 3), ('uniform', None)):
                state = qsense_final_state(s, arm, rounds)
                out += [dict(run_id=run_id(s, arm, rounds), system=name, run=run_label(arm, rounds), energy_error=state.energy - s.fci.energy, **row)
                        for row in removal_rows(s, state, REMOVAL_CUTOFFS)]
        return pd.DataFrame(out)
    records = {name: [record_of(s, arm, rounds) for arm, rounds in (('fully adaptive', 3), ('uniform', None))] for name, s in systems.items()}
    table = saved_table('energetic_removal', dict(cutoffs=REMOVAL_CUTOFFS, fcidumps=fcidump_identity(systems), records=records), rows)
    increase = table.reoptimized_increase.dropna()
    if not ((increase >= -ENERGY_TOL_HA - table.lowest_root_gap.abs().max()).all() and (increase <= table.trial_penalty[increase.index] + ENERGY_TOL_HA).all()):
        raise ValueError('a re-optimized increase is outside the removal bound')
    return table


def sector_composition_table(systems: dict[str, System]) -> pd.DataFrame:
    """sector_composition.csv: every sector at every cutoff."""
    return saved_table('sector_composition', dict(fcidumps=fcidump_identity(systems), epsilons=EPSILONS),
                       lambda: pd.concat([pd.DataFrame(sector_composition_rows(s, EPSILONS)).assign(system=name) for name, s in systems.items()]))


def all_sector_identity(systems: dict[str, System]) -> dict[str, str]:
    return {name: file_hash(OUT / 'all_sector_ucsfs' / f'{Path(s.fcidump).stem}.npz') for name, s in systems.items()}


def fixed_preparation_table(systems: dict[str, System], fixed_preparations: dict, angles: dict[str, str]) -> pd.DataFrame:
    """fixed_reference_preparations.csv: per state and cutoff, zero and tiny probabilities and the probability mass above and below the cutoff."""
    return saved_table('fixed_reference_preparations', dict(fcidumps=fcidump_identity(systems), all_sector_tables=all_sector_identity(systems), epsilons=EPSILONS),
                       lambda: pd.concat([pd.DataFrame(preparation_sector_rows(s, fixed_preparations[name], EPSILONS)).assign(system=name, angles=angles[name]) for name, s in systems.items()]))


def scaled_shots(shots_by_label: dict[int, int], budget: int) -> dict[int, int]:
    """A schedule's shares at another total, each rounded to whole shots, so the total can differ a little from ``budget`` (Fe2S2 at 1e4: 10,177)."""
    total = sum(shots_by_label.values())
    return {label: int(round(n * budget / total)) for label, n in shots_by_label.items()}


def fixed_batch_schedules(system: System) -> dict[str, dict[int, int]]:
    """The fixed-batch schedules of the appendix: the uniform arm's own, and two counterfactuals."""
    family = run_family(system, 'uniform', None).label.tolist()
    frozen = run_history(system, 'adaptive sampling only', 3).groupby('label').shots_round_total.sum()
    final_sectors = active_sectors_by_round(system, 'fully adaptive', 3)[3].tolist()
    return {'uniform over the built family': {x: 1 for x in family}, 'frozen realized schedule, adaptive sampling only R=3 (counterfactual)': {int(k): int(v) for k, v in frozen.items()},
            "uniform over the headline's final sectors, fixed-reference states (counterfactual)": {x: 1 for x in final_sectors}}


def fixed_batch_table(systems: dict[str, System], fixed_preparations: dict, angles: dict[str, str]) -> pd.DataFrame:
    """fixed_batch.csv: one row per (system, schedule, budget, control, level, cutoff)."""
    def rows():
        out = []
        for name, s in systems.items():
            for schedule, shares in fixed_batch_schedules(s).items():
                for budget in FIXED_BUDGETS:
                    if schedule.startswith('uniform'):
                        allocation = dict(zip(shares, uniform_allocation(budget, len(shares)).tolist()))
                    else:
                        allocation = scaled_shots(shares, budget)
                    out += [dict(system=name, schedule=schedule, budget=budget, angles=angles[name], **row) for row in fixed_batch_rows(s, fixed_preparations[name], allocation, EPSILONS)]
        return pd.DataFrame(out)
    records = {name: [record_of(s, arm, rounds) for arm, rounds in (('adaptive sampling only', 3), ('uniform', None), ('fully adaptive', 3))] for name, s in systems.items()}
    inputs = dict(budgets=FIXED_BUDGETS, epsilons=EPSILONS, fcidumps=fcidump_identity(systems), all_sector_tables=all_sector_identity(systems), records=records)
    return saved_table('fixed_batch', inputs, rows)


def uniform_arm_check_table(systems: dict[str, System], scope: list[tuple], fixed_preparations: dict) -> pd.DataFrame:
    """fixed_batch_uniform_arm_check.csv: the uniform arm at 1e7 is a truly fixed schedule, so its realized spaces must lie within the expectation's spread."""
    def rows():
        out = []
        for name, s in systems.items():
            for replicate in (1, 2, 3):
                spaces = run_spaces(s, 'uniform', None, replicate=replicate)
                history = run_history(s, 'uniform', None, replicate=replicate)
                expected = {r['level']: r for r in fixed_batch_rows(s, fixed_preparations[name], dict(zip(history.label, history.shots_round_total)), [EPSILONS[0]]) if r['control'] == 'actual'}
                for level, realized in (('direct draws', spaces.direct_draws), ('spin completed', spaces.solve)):
                    e = expected[level]
                    out.append(dict(system=name, replicate=replicate, level=level, realized_dim=len(realized), expected_dim=e['expected_new_above_cutoff'] + e['expected_new_below_cutoff'], dim_sd=e['expected_new_determinants_sd'],
                                    realized_missing=e['available_weight'] - s.fci_weights[realized].sum(), expected_missing=e['available_weight'] - e['expected_new_weight'], missing_sd=e['expected_new_weight_sd']))
        return pd.DataFrame(out).assign(dim_z=lambda t: (t.realized_dim - t.expected_dim) / t.dim_sd, missing_z=lambda t: (t.realized_missing - t.expected_missing) / t.missing_sd)
    return saved_table('fixed_batch_uniform_arm_check', dict(scope_identity(systems, scope), all_sector_tables=all_sector_identity(systems)), rows)


def amplitude_band_table(systems: dict[str, System], fixed_preparations: dict) -> pd.DataFrame:
    """amplitude_bands.csv: which amplitudes each law recovers, at 1e7 of the uniform schedule."""
    def rows():
        out = []
        for name, s in systems.items():
            family = run_family(s, 'uniform', None).label.tolist()
            out += [dict(system=name, budget=10**7, **row) for row in amplitude_band_rows(s, fixed_preparations[name], dict(zip(family, uniform_allocation(10**7, len(family)).tolist())), EPSILONS)]
        return pd.DataFrame(out)
    records = {name: record_of(s, 'uniform', None) for name, s in systems.items()}
    return saved_table('amplitude_bands', dict(fcidumps=fcidump_identity(systems), all_sector_tables=all_sector_identity(systems), epsilons=EPSILONS, records=records), rows)


def repetition_table(systems: dict[str, System], scope: list[tuple], runs: pd.DataFrame) -> pd.DataFrame:
    """repetition.csv: observed repetition from raw shot totals and unique direct draws, per round and in total."""
    return with_run_label(saved_table('repetition', scope_identity(systems, scope), lambda: pd.DataFrame(
        [row for name, arm, rounds, replicate in scope for row in repetition_rows(systems[name], arm, rounds, replicate=replicate)]).merge(runs[['run_id', 'system', 'arm', 'rounds', 'replicate']], on='run_id')))


def important_determinants(system: System) -> dict[float, np.ndarray]:
    """{epsilon: the SDs with |c_FCI| > epsilon}. A cutoff on the amplitude (equivalently w_d > epsilon^2; equality is below it)."""
    return {epsilon: np.flatnonzero(np.abs(system.fci_coefficients) > epsilon) for epsilon in EPSILONS}


def chemical_accuracy_cutoff(system: System) -> float:
    """The largest epsilon of EPSILONS whose important SDs reach chemical accuracy (lowest root on them, any spin)."""
    return max(epsilon for epsilon, sds in important_determinants(system).items() if subspace_energy(system, sds) - system.fci.energy < system.study.chem_acc_ha)


def largest_first_curve(system: System, candidates: np.ndarray, sector_set: str) -> pd.DataFrame:
    """E - E_FCI of the first N of ``candidates`` by decreasing |c_FCI|, on a log grid of N up to all of them."""
    order = largest_first(system, candidates)
    sizes = np.unique(np.geomspace(1, len(order), 40).astype(int))
    return pd.DataFrame({'system': system.name, 'sectors': sector_set, 'SDs taken': 'largest |c_FCI| first', 'SDs': sizes,
                         'error': [subspace_energy(system, order[:n]) - system.fci.energy for n in sizes]})


def sds_needed_at_full_sector_energy(systems: dict[str, System], hci_states: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(table, curves). A: fully adaptive's final admitted sectors, replicate 1, R = 3 and 5 (one row when both runs end on the same sectors). Table: per A, |A|, E_full(A)
    and the SDs each selection needs to reach E_full(A) + TOLERANCE_ABOVE_FULL_SECTOR_ENERGY_HA. Curves: E - E_FCI against the number of SDs of each selection; each admitted-sector curve
    ends on its full-sector energy."""
    rows, curves = [], [hci_states.rename(columns={'dim': 'SDs', 'energy_error': 'error'})[['system', 'eps', 'SDs', 'error']].sort_values(['system', 'SDs']).assign(**{'sectors': 'HCI', 'SDs taken': 'converged states'})]
    for name, s in systems.items():
        grid = hci_states[hci_states.system == name]
        rounds_of_each_sector_set = {}
        for rounds in (3, 5):
            if has_run(s, 'fully adaptive', rounds):
                by_round = active_sectors_by_round(s, 'fully adaptive', rounds)
                rounds_of_each_sector_set.setdefault(tuple(np.sort(by_round[max(by_round)])), []).append(str(rounds))
        most_sds = int(grid.dim.max())
        for labels, rounds in rounds_of_each_sector_set.items():
            sector_set = 'R = ' + ' and '.join(rounds)
            sds = np.flatnonzero(np.isin(s.open_shell_patterns, np.array(labels)))
            full_sector_error = subspace_energy(s, sds) - s.fci.energy
            target = full_sector_error + TOLERANCE_ABOVE_FULL_SECTOR_ENERGY_HA
            full_sector_state, _ = subspace_ground_state(s, sds)
            bracket = hci_grid_bracket(grid, grid.energy_error < target)
            rows.append({'system': name, 'admitted sectors': sector_set, '|A|': len(sds), 'E_full − E_FCI (mHa)': 1e3 * full_sector_error, '<S²> at E_full': s.spin_square(full_sector_state),
                         'k_A': fewest_sds_for_error(s, target, sds)[0], 'k_all': fewest_sds_for_error(s, target)[0],
                         'd_HCI': bracket['hci_dim'], 'largest grid state missing it': bracket['hci_dim_below_missing'], 'HCI grid gap at d_HCI': bracket['hci_grid_gap'],
                         '<S²> at d_HCI': grid.spin_square[grid.dim == bracket['hci_dim']].iloc[0] if bracket['hci_dim'] == bracket['hci_dim'] else np.nan})
            curves += [largest_first_curve(s, sds, f'admitted sectors {sector_set}'),
                       pd.DataFrame({'system': [name], 'sectors': f'admitted sectors {sector_set}', 'SDs taken': 'all their SDs (E_full)', 'SDs': len(sds), 'error': full_sector_error})]
            most_sds = max(most_sds, len(sds))
        curves.append(largest_first_curve(s, largest_first(s)[:most_sds], 'any sector'))     # every SD of the space, up to the largest HCI state or sector set
    return pd.DataFrame(rows).set_index(['system', 'admitted sectors']), pd.concat(curves)
