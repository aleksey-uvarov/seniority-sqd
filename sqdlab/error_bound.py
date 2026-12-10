"""The bound on an adaptive run's error at probability 1 - gamma: E_adm (sectors never admitted) plus a quantile bound on E_samp
(configurations of admitted sectors never drawn). The numerical kernel of ``sqdlab.error_bound_runs``, without file I/O."""
from __future__ import annotations

import numpy as np

from .subspace_states import FullSpaceHamiltonian

GAMMAS = (0.35, 0.1)          # the failure probabilities tested: 0.35 is what 7 seeds can verify
SPIN_PENALTY = 0.5             # Ha per unit of S^2: the subspace solve targets S = 0, as the runs' spin targeting does
SUBSPACE_SOLVER_TOL = 1e-12    # Davidson's energy tolerance (Ha) of subspace_ground_energy
SUBSPACE_SOLVER_MAX_CYCLE = 300    # its iteration limit; the solve raises when it is reached without convergence
SHOTS_FACTORS: np.ndarray = np.logspace(-3, 6, 181)      # the b' / b scanned by smallest_shots_factor before bisection


def configuration_miss_log_probabilities(batches: list[tuple[np.ndarray, np.ndarray, int]], configurations: np.ndarray,
                                         n_configurations: int) -> np.ndarray:
    """log pi_C per configuration, the log probability that no draw lands in it: 0 where no batch reaches it, -inf where one is sure to.
    ``batches``: (flat addresses, sampling probabilities, shots) per funded state and round, each one multinomial draw.
    ``configurations``: the configuration index of every determinant (subspace_states.configuration_index)."""
    log_missed = np.zeros(n_configurations)
    for addresses, probabilities, shots in batches:
        if shots <= 0:
            continue
        # spin completion between rounds makes the spatial configuration, not the determinant, the unit that enters the bag
        present, position = np.unique(configurations[addresses], return_inverse=True)
        summed = np.clip(np.bincount(position, weights=np.asarray(probabilities, dtype=float), minlength=len(present)), 0.0, 1.0)
        with np.errstate(divide='ignore'):
            log_missed[present] += shots * np.log1p(-summed)
    return log_missed


def second_order_costs(amplitudes: np.ndarray, diagonal: np.ndarray, energy: float) -> np.ndarray:
    """e_D = |c_D|^2 (H_DD - E) per determinant (Ha): to second order, the energy rise when D is left out of the state c of energy E."""
    return np.abs(amplitudes) ** 2 / np.vdot(amplitudes, amplitudes).real * (diagonal - energy)


def epstein_nesbet_costs(sigma: np.ndarray, diagonal: np.ndarray, energy: float, outside: np.ndarray) -> tuple[np.ndarray, int]:
    """The EN-PT2 cost sigma_D^2 / |H_DD - E| (Ha) outside the subspace, 0 inside, and the intruders (H_DD < E outside).
    ``sigma``: H psi_0; ``outside``: True for the determinants outside the subspace."""
    costs = np.zeros(len(sigma))
    costs[outside] = sigma[outside] ** 2 / np.abs(diagonal[outside] - energy)
    return costs, int((outside & (diagonal < energy)).sum())


def admission_certificate(sectors: np.ndarray, excluded: np.ndarray, sigma: np.ndarray, diagonal: np.ndarray, energy: float
                          ) -> dict[str, float]:
    """E_adm^cert, the EN-PT2 energy (Ha) of the excluded sectors against psi_0, with their summed D_res (Ha^2), connected sectors and
    intruders. ``sectors``: each determinant's sector index; ``excluded``: True per excluded sector; ``sigma``: H psi_0."""
    members = excluded[sectors]
    weights = sigma[members] ** 2
    denominators = diagonal[members] - energy
    d_res = np.bincount(sectors[members], weights=weights, minlength=len(excluded))
    lowering = np.bincount(sectors[members], weights=weights / np.abs(denominators), minlength=len(excluded))
    return dict(certificate=float(lowering.sum()), summed_d_res=float(d_res.sum()), connected_sectors=int((d_res > 0).sum()),
                intruders=int((denominators < 0).sum()))


def certain_cost(costs: np.ndarray, log_miss: np.ndarray) -> float:
    """The cost (Ha) of the configurations no draw can reach (log pi_C = 0 exactly): paid at every b."""
    return float(costs[log_miss == 0].sum())


def union_bound_quantile(costs: np.ndarray, log_miss: np.ndarray, gamma: float, order: str = 'ratio') -> dict[str, float]:
    """The union bound on the (1 - gamma) quantile of E_samp (Ha), with |K| (``costly``) and the smallest -log pi_C over K.
    K: the longest leading run in ``order`` with sum pi_C <= gamma, 'ratio' (e_C / pi_C, largest first) or 'cost' (costliest first)."""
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
    """Bernstein's bound on the (1 - gamma) quantile of E_samp (Ha): mu + sqrt(2 v L) + (2/3) e_max L, L = ln(1/gamma).
    It holds for negatively associated misses, as multinomial draws of disjoint configurations are (Dubhashi and Ranjan 1998)."""
    pi = np.exp(log_miss)
    random = (pi > 0) & (pi < 1)
    largest = float(costs[random].max()) if random.any() else 0.0
    spread = np.log(1 / gamma)
    return float(np.sum(costs * pi) + np.sqrt(2 * np.sum(costs ** 2 * pi * (1 - pi)) * spread) + 2 / 3 * largest * spread)


def union_bound_shots_factor(costs: np.ndarray, log_miss: np.ndarray, gamma: float, target: float, order: str = 'exposure'
                             ) -> dict[str, float]:
    """The smallest f = b' / b at which the union bound reaches ``target`` (Ha), its closed-form upper bound and |K| (``costly``).
    ``order``: the tail left to chance, 'exposure' (hardest to draw first, each taken if it fits) or 'cost' (cheapest first)."""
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
    # every C in K missed with probability at most gamma / M: f = ln(M / gamma) / min_K(-log pi_C)
    closed = float(np.log(m / gamma) / exposure.min())
    low, high = 0.0, closed            # sum exp(-f x) is decreasing in f and below gamma at the closed form
    for _ in range(60):
        middle = (low + high) / 2
        low, high = (middle, high) if np.exp(-middle * exposure).sum() > gamma else (low, middle)
    return dict(factor=high, closed_form_factor=closed, costly=m)


def smallest_shots_factor(costs: np.ndarray, log_miss: np.ndarray, gamma: float, target: float) -> float:
    """The smallest f = b' / b in SHOTS_FACTORS, refined by bisection, at which Bernstein's bound is at most ``target`` (Ha); inf if none."""
    if certain_cost(costs, log_miss) > target:
        return np.inf
    # every shot count of a round is proportional to b, so log pi_C(f) = f log pi_C
    values = np.array([bernstein_quantile(costs, f * log_miss, gamma) for f in SHOTS_FACTORS])
    # the bound need not be monotone in f (pi (1 - pi) grows as pi falls below 1/2): the first factor that reaches the target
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


def subspace_ground_energy(hamiltonian: FullSpaceHamiltonian, addresses: np.ndarray, guess: np.ndarray | None = None,
                           spin_penalty: float = SPIN_PENALTY, tol: float = SUBSPACE_SOLVER_TOL,
                           max_cycle: int = SUBSPACE_SOLVER_MAX_CYCLE) -> dict[str, float | np.ndarray]:
    """The lowest eigenvalue of H + spin_penalty S^2 on the determinants at ``addresses`` (whole configurations), its <S^2> and vector.
    ``guess``: a full-space start vector, zero outside is fine; Davidson (pyscf.lib.davidson1) to ``tol`` Ha, an error when it has not converged."""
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
    converged, energies, vectors = lib.davidson1(lambda xs: [apply(x) for x in xs], start / np.linalg.norm(start),
                                                 lambda r, e, x: mask * r / np.where(np.abs(diagonal - e) > 1e-8, diagonal - e, 1e-8),
                                                 tol=tol, max_cycle=max_cycle, max_space=24, nroots=1, verbose=0)
    if not converged[0]:
        raise RuntimeError(f"Davidson did not converge in {max_cycle} iterations to {tol} Ha ({len(addresses)} determinants)")
    energy, vector = energies[0], vectors[0] * mask
    s2 = float(np.vdot(vector, spin_op.contract_ss(vector.reshape(hamiltonian.shape), norb, nelec).ravel()) / np.vdot(vector, vector))
    return dict(energy=float(energy) - spin_penalty * s2 + hamiltonian.ecore, s2=s2, vector=vector)
