"""A bound on the error of an adaptive run at probability 1 - gamma: the numerical kernel of ``sqdlab.error_bound_runs`` (no file I/O).
Plan: docs/unsolved/plan_2026-11-23_error_bound_delta_gamma.md (definitions in its section 2).

To second order the error of a run's final subspace is E_adm + E_samp:
- E_adm, the sectors never admitted (open-shell patterns no state of the run covered): exactly E0(B) - E0(B + X) for the final
  bag B and the excluded sectors' determinants X (``subspace_ground_energy``), or the run's own certificate, the EN-PT2 energy of X
  against the final psi_0 (``admission_certificate``: sum over excluded sectors S of D_res(S) / Delta_S);
- E_samp, the configurations of admitted sectors never drawn: sum_C e_C 1[C missed], e_C a second-order cost (``second_order_costs``)
  and P(C missed) = pi_C = prod over rounds and funded states (1 - P_C)^shots (``configuration_miss_log_probabilities``; spin
  completion between rounds makes the spatial configuration the unit that enters the bag).

The (1 - gamma) quantile of E_samp is bounded two ways (``union_bound_quantile``, ``bernstein_quantile``), both given the run's states and
shots (its trajectory). Every shot count of a round is proportional to b under either shot policy, so the run at another b' has
log pi_C(b') = (b' / b) log pi_C (``smallest_shots_factor``). A configuration with log pi_C = 0 exactly was never drawable: its cost is
certainly paid (``certain_cost``), and a target below it is infeasible.
"""
from __future__ import annotations

import numpy as np

GAMMAS = (0.35, 0.1)          # the failure probabilities tested (plan section 4): 0.35 is what 7 seeds can verify
SPIN_PENALTY = 0.5             # Ha per unit of S^2: the subspace solve targets S = 0, as the runs' spin targeting does
SUBSPACE_SOLVER_TOL = 1e-12    # Davidson's energy tolerance (Ha) of subspace_ground_energy
SHOTS_FACTORS = np.logspace(-3, 6, 181)      # the b' / b scanned by smallest_shots_factor before bisection


def configuration_miss_log_probabilities(batches: list[tuple[np.ndarray, np.ndarray, int]], configurations: np.ndarray,
                                         n_configurations: int) -> np.ndarray:
    """log pi_C of every configuration: the log probability that no draw of the run lands in it. ``batches``: (flat addresses,
    sampling probabilities, shots) of every funded state of every round, each drawn ``shots`` times from one multinomial;
    ``configurations``: the configuration index of every determinant (subspace_states.configuration_index). Exactly 0 where no
    batch puts probability on the configuration; -inf where a batch puts all of its probability there."""
    log_missed = np.zeros(n_configurations)
    for addresses, probabilities, shots in batches:
        if shots <= 0:
            continue
        present, position = np.unique(configurations[addresses], return_inverse=True)
        summed = np.clip(np.bincount(position, weights=np.asarray(probabilities, dtype=float), minlength=len(present)), 0.0, 1.0)
        with np.errstate(divide='ignore'):
            log_missed[present] += shots * np.log1p(-summed)
    return log_missed


def second_order_costs(amplitudes: np.ndarray, diagonal: np.ndarray, energy: float) -> np.ndarray:
    """e_D = |c_D|^2 (H_DD - E) of every determinant (Ha): the second-order energy rise when D is left out of the state c of energy E
    (normalized): the state projected off D rises by |c_D|^2 (H_DD - E) / (1 - |c_D|^2), and the re-optimized subspace by less."""
    return np.abs(amplitudes) ** 2 / np.vdot(amplitudes, amplitudes).real * (diagonal - energy)


def epstein_nesbet_costs(sigma: np.ndarray, diagonal: np.ndarray, energy: float, outside: np.ndarray) -> tuple[np.ndarray, int]:
    """(sigma_D^2 / |H_DD - E| outside the subspace, zero inside; the number of intruders, H_DD < E outside). sigma = H psi_0. The
    first-order amplitude sigma_D / (E - H_DD) in second_order_costs's form; an intruder takes |H_DD - E|."""
    costs = np.zeros(len(sigma))
    costs[outside] = sigma[outside] ** 2 / np.abs(diagonal[outside] - energy)
    return costs, int((outside & (diagonal < energy)).sum())


def admission_certificate(sectors: np.ndarray, excluded: np.ndarray, sigma: np.ndarray, diagonal: np.ndarray, energy: float
                          ) -> dict[str, float]:
    """E_adm^cert = sum over the excluded sectors S of D_res(S) / Delta_S (Ha), with D_res(S) = sum_{d in S} sigma_d^2 (Ha^2) against
    psi_0 (sigma = H psi_0, energy its E0) and Delta_S the D_res-weighted harmonic mean of H_dd - E0 over S, so that D_res / Delta_S is
    the EN-PT2 energy of S's determinants. ``sectors``: the sector index of every determinant; ``excluded``: True for the excluded
    sectors (indexed by sector). Also the summed D_res, the number of excluded sectors H connects to psi_0 and the intruders."""
    members = excluded[sectors]
    weights = sigma[members] ** 2
    denominators = diagonal[members] - energy
    d_res = np.bincount(sectors[members], weights=weights, minlength=len(excluded))
    lowering = np.bincount(sectors[members], weights=weights / np.abs(denominators), minlength=len(excluded))
    return dict(certificate=float(lowering.sum()), summed_d_res=float(d_res.sum()), connected_sectors=int((d_res > 0).sum()),
                intruders=int((denominators < 0).sum()))


def certain_cost(costs: np.ndarray, log_miss: np.ndarray) -> float:
    """The cost of the configurations no draw can reach (log pi_C = 0 exactly): paid at every b."""
    return float(costs[log_miss == 0].sum())


def union_bound_quantile(costs: np.ndarray, log_miss: np.ndarray, gamma: float, order: str = 'ratio') -> dict[str, float]:
    """The union bound on the (1 - gamma) quantile of sum_C e_C 1[C missed]: for any set K of configurations, P(E_samp > the cost
    outside K) <= P(some C in K missed) <= sum_K pi_C, whatever the dependence between misses. K is the longest leading run of the
    configurations, in ``order``, whose miss probabilities sum to at most gamma:
    - 'ratio' (amended 2026-11-23, after the first runs were read): by e_C / pi_C, largest first (a surely drawn configuration costs
      nothing to promise);
    - 'cost' (the plan's declared form): costliest first, so one costly configuration with a large pi_C ends K, and every cheaper one,
      however surely drawn, is counted in the quantile.
    Also M = |K| and the smallest -log pi_C over K."""
    if order == 'ratio':
        with np.errstate(divide='ignore'):
            order = np.argsort(-(np.log(np.maximum(costs, 1e-300)) - log_miss), kind='stable')
    elif order == 'cost':
        order = np.argsort(-costs, kind='stable')
    else:
        raise ValueError(f'order must be ratio or cost, not {order!r}')
    misses = np.exp(log_miss[order])
    m = int(np.searchsorted(np.cumsum(misses), gamma, side='right'))
    return dict(quantile=float(costs[order][m:].sum()), costly=m,
                smallest_log_exposure=float(-log_miss[order][:m].max()) if m else np.nan)


def bernstein_quantile(costs: np.ndarray, log_miss: np.ndarray, gamma: float) -> float:
    """Bernstein's bound on the (1 - gamma) quantile of sum_C e_C X_C, X_C = 1[C missed] ~ Bernoulli(pi_C): mu + sqrt(2 v L) +
    (2/3) e_max L with L = ln(1/gamma), mu = sum e pi, v = sum e^2 pi (1 - pi), e_max the largest e_C with 0 < pi_C < 1. It holds for
    negatively associated X_C: the miss indicators of disjoint configuration sets under multinomial draws, independent between states
    and rounds given the states and shots, are (Dubhashi and Ranjan 1998)."""
    pi = np.exp(log_miss)
    random = (pi > 0) & (pi < 1)
    largest = float(costs[random].max()) if random.any() else 0.0
    spread = np.log(1 / gamma)
    return float(np.sum(costs * pi) + np.sqrt(2 * np.sum(costs ** 2 * pi * (1 - pi)) * spread) + 2 / 3 * largest * spread)


def union_bound_shots_factor(costs: np.ndarray, log_miss: np.ndarray, gamma: float, target: float, order: str = 'exposure'
                             ) -> dict[str, float]:
    """The smallest f = b' / b at which a union bound reaches ``target`` (Ha): the configurations left to chance (the tail T, of cost at
    most ``target``) and the costly set K (the rest) with sum_{C in K} pi_C^f <= gamma; with the closed form
    f_closed = ln(M / gamma) / min_K(-log pi_C) (every C in K missed with probability at most gamma / M), an upper bound of f. T is:
    - 'exposure' (amended 2026-11-23, after the first runs were read): the configurations hardest to draw (smallest -log pi_C, the
      undrawable first) while they fit the target, each taken if it fits; inf when the undrawable alone cost more than the target;
    - 'cost' (the plan's declared form): the cheapest configurations while they fit; inf when K holds an undrawable one."""
    if order == 'exposure':
        exposure_all = -log_miss
        position = np.argsort(exposure_all, kind='stable')
        if certain_cost(costs, log_miss) > target:
            return dict(factor=np.inf, closed_form_factor=np.inf, costly=int(np.sum(exposure_all > 0)))
        in_tail = np.zeros(len(costs), dtype=bool)
        budget = target
        for k in position:                 # skip-and-continue: a configuration that does not fit leaves room for cheaper ones
            if costs[k] <= budget:
                in_tail[k] = True
                budget -= costs[k]
        exposure = exposure_all[~in_tail]
        m = len(exposure)
    elif order == 'cost':
        order_by_cost = np.argsort(-costs, kind='stable')
        tail = np.cumsum(costs[order_by_cost][::-1])[::-1]          # the cost of leaving out the configurations from position k on
        m = int(np.searchsorted(-tail, -target, side='left'))       # the first position whose tail is at most target
        exposure = -log_miss[order_by_cost][:m]
    else:
        raise ValueError(f'order must be exposure or cost, not {order!r}')
    if m == 0:
        return dict(factor=0.0, closed_form_factor=0.0, costly=0)
    if (exposure == 0).any():
        return dict(factor=np.inf, closed_form_factor=np.inf, costly=m)
    closed = float(np.log(m / gamma) / exposure.min())
    low, high = 0.0, closed            # sum exp(-f x) is decreasing in f and below gamma at the closed form
    for _ in range(60):
        middle = (low + high) / 2
        low, high = (middle, high) if np.exp(-middle * exposure).sum() > gamma else (low, middle)
    return dict(factor=high, closed_form_factor=closed, costly=m)


def smallest_shots_factor(costs: np.ndarray, log_miss: np.ndarray, gamma: float, target: float) -> float:
    """The smallest f = b' / b in SHOTS_FACTORS (refined by bisection) at which Bernstein's bound is at most ``target`` (Ha), with
    log pi_C(f) = f log pi_C; inf when it is not reached (the certain cost alone exceeds the target, or f > 1e6). The bound need not be
    monotone in f (pi (1 - pi) grows as pi falls below 1/2), so the scan takes the first factor that reaches the target."""
    if certain_cost(costs, log_miss) > target:
        return np.inf
    values = np.array([bernstein_quantile(costs, f * log_miss, gamma) for f in SHOTS_FACTORS])
    reached = np.flatnonzero(values <= target)
    if not len(reached):
        return np.inf
    k = int(reached[0])
    if k == 0:
        return float(SHOTS_FACTORS[0])
    low, high = SHOTS_FACTORS[k - 1], SHOTS_FACTORS[k]
    for _ in range(40):
        middle = np.sqrt(low * high)
        low, high = (middle, high) if bernstein_quantile(costs, middle * log_miss, gamma) > target else (low, middle)
    return float(high)


def subspace_ground_energy(hamiltonian, addresses: np.ndarray, guess: np.ndarray | None = None,
                           spin_penalty: float = SPIN_PENALTY, tol: float = SUBSPACE_SOLVER_TOL) -> dict[str, float]:
    """The lowest eigenvalue of H + spin_penalty S^2 on the determinants at ``addresses`` (a spin-complete set: whole configurations),
    with its <S^2>; ``hamiltonian`` a subspace_states.FullSpaceHamiltonian (matrix free over the whole space, masked to the subspace);
    ``guess`` a full-space start vector (zero outside is fine). Davidson (pyscf.lib.davidson) to ``tol`` Ha."""
    from pyscf import lib
    from pyscf.fci import spin_op
    norb, nelec = hamiltonian.norb, hamiltonian.nelec
    mask = np.zeros(hamiltonian.size)
    mask[addresses] = 1.0
    diagonal = hamiltonian.diagonal() - hamiltonian.ecore

    def apply(vector: np.ndarray) -> np.ndarray:
        inside = vector * mask
        spin = spin_op.contract_ss(inside.reshape(hamiltonian.shape), norb, nelec).ravel()
        return mask * (hamiltonian.apply(inside) + spin_penalty * spin)

    start = np.asarray(guess, dtype=float) * mask if guess is not None else mask * (diagonal == diagonal[addresses].min())
    if not np.any(start):
        start = mask * (diagonal == diagonal[addresses].min())
    energy, vector = lib.davidson(apply, start / np.linalg.norm(start), lambda r, e, x: mask * r / np.where(np.abs(diagonal - e) > 1e-8, diagonal - e, 1e-8),
                                  tol=tol, max_cycle=300, max_space=24, nroots=1, verbose=0)
    vector = vector * mask
    s2 = float(np.vdot(vector, spin_op.contract_ss(vector.reshape(hamiltonian.shape), norb, nelec).ravel()) / np.vdot(vector, vector))
    return dict(energy=float(energy) - spin_penalty * s2 + hamiltonian.ecore, s2=s2, vector=vector)
