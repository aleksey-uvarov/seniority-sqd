"""Subspace ground states against the FCI ground state, and the expected subspace energy of an adaptive round: the numerical
kernel of ``sqdlab.round_states`` (no file I/O).

Every vector here is a flat CI vector in PySCF's layout: index ``ia * n_beta_strings + ib`` with ``ia``, ``ib`` the alpha and
beta string addresses (``pyscf.fci.cistring.strs2addr``). PyCI's determinants (alpha string, beta string; spin orbitals alpha
0..n-1 then beta 0..n-1, the convention of main.py's exported states) go there without a sign change: ``references._solve``
checks this by energy on every PyCI reference, test_sqdlab_subspace_states.py on H4 determinant by determinant, and
``round_states`` on every exported state (its energy under the FCIDUMP's Hamiltonian must equal the exported E0).

Terms:
- fidelity F = |<psi|Psi_FCI>|^2 of a subspace ground state psi (normalized on its determinant set, zero outside) with the FCI
  ground state; infidelity 1 - F;
- captured weight W = sum over psi's determinants of |c_d^FCI|^2, the FCI weight inside the subspace; W >= F, phase free;
- first-order lowering of an outside determinant d with respect to a subspace state psi_0 of energy E_0: the Epstein-Nesbet
  term <d|H|psi_0>^2 / (E_0 - H_dd) (negative unless d is an intruder, H_dd < E_0);
- expected subspace energy of round r: the mean of the round's subspace ground-state energy E_0(S_r) over the shot noise of
  round r's draws, given everything before them (the bag S_{r-1} and psi_0 of round r - 1, round r's states and shots). Its
  first-order estimate (``expected_round_energy``) corrects the realized E_0(S_r) by the difference between the expected and
  the realized first-order lowering of the round's new determinants;
- preparation phi_j: a UCSF state a round drew shots from, normalized, as the run sampled it (``ucsf_vector`` puts its
  interleaved-phase amplitudes into this layout); w_j = shots_j / total shots of the batches considered (one round, or every
  round through r);
- preparation fidelity F_prep = sum_j w_j |<Psi_FCI|phi_j>|^2: the FCI fidelity of the shot-weighted mixture of preparations
  (never a coherent sum of them);
- raw preparation distribution q_d = sum_j w_j |<d|phi_j>|^2: the distribution the draws come from, before spin completion
  (not the distribution of the collected space);
- distribution fidelity F_dist = (sum_d sqrt(q_d |<d|Psi_FCI>|^2))^2: the classical fidelity (Bhattacharyya coefficient
  squared) of q with the FCI determinant distribution; 1 when q is the FCI distribution, whatever the phases.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np


def string_addresses(alpha: np.ndarray, beta: np.ndarray, norb: int, nelec: tuple[int, int]) -> np.ndarray:
    """Flat PySCF address of each determinant (alpha and beta strings: bit p set when spatial orbital p is occupied)."""
    from pyscf.fci import cistring
    ia = cistring.strs2addr(norb, nelec[0], np.asarray(alpha).astype(np.int64))
    ib = cistring.strs2addr(norb, nelec[1], np.asarray(beta).astype(np.int64))
    return ia.astype(np.int64) * cistring.num_strings(norb, nelec[1]) + ib


def occupation_strings(occupations: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(alpha, beta) strings of interleaved occupation vectors (alpha_0, beta_0, alpha_1, ...: utilcsf's determinant arrays)."""
    occupations = np.asarray(occupations).astype(np.int64)
    weights = np.int64(1) << np.arange(occupations.shape[1] // 2, dtype=np.int64)
    return occupations[:, 0::2] @ weights, occupations[:, 1::2] @ weights


def embed(coefficients: np.ndarray, addresses: np.ndarray, size: int) -> np.ndarray:
    """The full-space vector with ``coefficients`` at ``addresses`` and zero elsewhere."""
    if len(np.unique(addresses)) != len(addresses):
        raise ValueError('a determinant appears twice')
    vector = np.zeros(size, dtype=np.asarray(coefficients).dtype)
    vector[addresses] = coefficients
    return vector


@dataclass
class FullSpaceHamiltonian:
    """H of an FCIDUMP over its whole determinant space (PySCF ``direct_spin1``, matrix free); energies include the core energy."""
    h2e: np.ndarray            # the one-body part absorbed into the two-body integrals (direct_spin1.absorb_h1e)
    h1: np.ndarray
    eri: np.ndarray
    ecore: float
    norb: int
    nelec: tuple[int, int]

    @classmethod
    def from_fcidump(cls, path: str | Path, nelec: tuple[int, int]) -> FullSpaceHamiltonian:
        from pyscf import ao2mo
        from pyscf.fci import direct_spin1
        from pyscf.tools import fcidump
        data = fcidump.read(str(path), verbose=False)
        norb = int(data['NORB'])
        if int(data['NELEC']) != sum(nelec):
            raise ValueError(f'{path}: NELEC = {data["NELEC"]}, expected {sum(nelec)}')
        h1, eri = np.asarray(data['H1']), ao2mo.restore(1, data['H2'], norb)
        return cls(direct_spin1.absorb_h1e(h1, eri, norb, nelec, .5), h1, eri, float(data['ECORE']), norb, tuple(nelec))

    @property
    def shape(self) -> tuple[int, int]:
        from pyscf.fci import cistring
        return cistring.num_strings(self.norb, self.nelec[0]), cistring.num_strings(self.norb, self.nelec[1])

    @property
    def size(self) -> int:
        return int(np.prod(self.shape))

    def apply(self, vector: np.ndarray) -> np.ndarray:
        """H vector without the core energy (flat; a complex vector's real and imaginary parts go through separately, H being real)."""
        from pyscf.fci import direct_spin1
        vector = np.asarray(vector)
        if np.iscomplexobj(vector):
            return self.apply(vector.real) + 1j * self.apply(vector.imag)
        return direct_spin1.contract_2e(self.h2e, vector.reshape(self.shape), self.norb, self.nelec).ravel()

    def energy(self, vector: np.ndarray) -> float:
        """<v|H|v> / <v|v>."""
        return float(np.vdot(vector, self.apply(vector)).real / np.vdot(vector, vector).real) + self.ecore

    def diagonal(self) -> np.ndarray:
        """H_dd of every determinant (flat)."""
        from pyscf.fci import direct_spin1
        return direct_spin1.make_hdiag(self.h1, self.eri, self.norb, self.nelec).ravel() + self.ecore


def fidelity(state: np.ndarray, reference: np.ndarray) -> float:
    """|<state|reference>|^2 of the normalized vectors."""
    return float(abs(np.vdot(reference, state)) ** 2 / (np.vdot(state, state).real * np.vdot(reference, reference).real))


def captured_weight(addresses: np.ndarray, reference: np.ndarray) -> float:
    """The reference's weight on the determinants at ``addresses``: an upper bound on the fidelity of any state on them."""
    return float(np.sum(np.abs(reference[addresses]) ** 2) / np.vdot(reference, reference).real)


def ucsf_vector(occupations: np.ndarray, amplitudes: np.ndarray, norb: int, nelec: tuple[int, int]) -> tuple[np.ndarray, np.ndarray]:
    """(flat PySCF addresses, normalized amplitudes in PySCF's phase) of a UCSF state: interleaved occupation vectors (alpha_0, beta_0,
    alpha_1, ...) and amplitudes in their interleaved phase convention (utilcsf's, a0 b0 a1 b1 ...). Moving a determinant's creation
    operators to alpha-then-beta order costs the sign ``utils_sample_reallocation_optimized.pyci_to_interleaved_phase`` (PyCI's
    convention is PySCF's); the order of the determinants is kept."""
    from utils_sample_reallocation_optimized import pyci_to_interleaved_phase
    occupations = np.asarray(occupations)
    alpha, beta = occupation_strings(occupations)
    amplitudes = pyci_to_interleaved_phase(occupations) * np.asarray(amplitudes, dtype=float)
    return string_addresses(alpha, beta, norb, nelec), amplitudes / np.linalg.norm(amplitudes)


def preparation_quality(preparations: list[tuple[np.ndarray, np.ndarray, int]], reference: np.ndarray) -> dict[str, float]:
    """F_prep and F_dist of shot batches, each (addresses, amplitudes, shots): a preparation over the determinants at ``addresses``
    (normalized here) drawn ``shots`` > 0 times; ``reference`` the FCI vector (flat). Sparse: only the preparations' determinants are
    read; a determinant of several batches (one state in several rounds, or overlapping supports) gets their summed weights. Also the
    number of determinants with q_d > 0 and the FCI weight on them (an upper bound on F_dist)."""
    shots = np.array([n for _, _, n in preparations], dtype=float)
    if not len(shots) or (shots <= 0).any():
        raise ValueError('every preparation must have shots')
    weights = shots / shots.sum()
    norm = np.vdot(reference, reference).real
    amplitudes = [np.asarray(c) / np.linalg.norm(c) for _, c, _ in preparations]
    fidelity = sum(w * abs(np.vdot(reference[a], c)) ** 2 for w, (a, _, _), c in zip(weights, preparations, amplitudes)) / norm
    support, position = np.unique(np.concatenate([a for a, _, _ in preparations]), return_inverse=True)
    q = np.bincount(position, weights=np.concatenate([w * np.abs(c) ** 2 for w, c in zip(weights, amplitudes)]))
    p = np.abs(reference[support]) ** 2 / norm
    return dict(preparation_fidelity=float(fidelity), distribution_fidelity=float(np.sum(np.sqrt(q * p)) ** 2),
                distribution_support=len(support), fci_weight_on_support=float(p.sum()))


def capture_fraction(addresses: np.ndarray, amplitudes: np.ndarray, sigma: np.ndarray) -> float:
    """v^2 / ||r||^2 of a state outside the bag of psi_0: v = <phi|H|psi_0> and r = <d|H|psi_0> on phi's support, from sigma = H psi_0
    (FullSpaceHamiltonian.apply; the core energy drops out off the bag). The capture fraction the run records for every scored candidate
    (utils_sample_reallocation_optimized.capture_fraction, computed in the interleaved phase): equal only when phi's phases are right."""
    residual = sigma[addresses]
    norm = float(residual @ residual)
    return float(np.dot(amplitudes, residual) ** 2 / (np.dot(amplitudes, amplitudes) * norm)) if norm > 0 else float('nan')


def orbital_rotation(vector: np.ndarray, rotation: np.ndarray, norb: int, nelec: tuple[int, int]) -> np.ndarray:
    """ffsim.apply_orbital_rotation (a^dagger_j -> sum_p rotation[p, j] a^dagger_p) of a real vector by a real orthogonal matrix.
    With U of an exported rotation (rotated orbitals phi'_j = sum_p U[p, j] phi_p), ``rotation = U`` re-expresses a vector over
    determinants of the rotated orbitals over determinants of the frame orbitals phi_p, and ``rotation = U.T`` does the reverse.
    The direction is checked by energy in test_sqdlab_subspace_states.py and on every exported rotated state."""
    import ffsim
    if not np.allclose(rotation.T @ rotation, np.eye(norb), atol=1e-10):
        raise ValueError('the orbital rotation is not orthogonal')
    moved = ffsim.apply_orbital_rotation(np.asarray(vector, dtype=complex), rotation, norb, nelec)
    if np.abs(moved.imag).max(initial=0.0) > 1e-10:
        raise ValueError('a real orbital rotation gave a complex vector')
    return moved.real


def configuration_index(norb: int, nelec: tuple[int, int]) -> np.ndarray:
    """The spatial configuration (doubly and singly occupied orbitals) of every determinant (flat), as an index 0..n-1.
    Spin completion (utilcsf.spin_complete_determinant_list) adds every determinant of a drawn determinant's configuration
    with the same alpha count, which is every determinant of the space with the same index."""
    from pyscf.fci import cistring
    alpha = cistring.make_strings(range(norb), nelec[0]).astype(np.int64)[:, None]
    beta = cistring.make_strings(range(norb), nelec[1]).astype(np.int64)[None, :]
    return np.unique((((alpha & beta) << norb) | (alpha ^ beta)).ravel(), return_inverse=True)[1]


def inclusion_probabilities(states: list[tuple[np.ndarray, np.ndarray, int]], size: int,
                            configurations: np.ndarray | None = None) -> np.ndarray:
    """The probability that a round's draws bring each determinant (flat) into the bag. ``states``: (addresses, sampling
    probabilities, shots) of each funded state; each state is drawn ``shots`` times with replacement (adaptive_sample:
    rng.choice), states independently. With ``configurations`` (configuration_index: spin completion between rounds) a
    determinant enters when any determinant of its configuration is drawn: 1 - prod_states (1 - P_C)^shots, P_C the state's
    probability summed over the configuration; without, when it is drawn itself: 1 - prod_states (1 - p_d)^shots."""
    groups = np.arange(size) if configurations is None else configurations
    log_missed = np.zeros(int(groups.max()) + 1)
    for addresses, probabilities, shots in states:
        if shots <= 0:                  # an active state the round funded with no shots draws nothing
            continue
        present, position = np.unique(groups[addresses], return_inverse=True)
        summed = np.clip(np.bincount(position, weights=np.asarray(probabilities, dtype=float), minlength=len(present)), 0.0, 1.0)
        with np.errstate(divide='ignore'):          # a probability of 1: never missed
            log_missed[present] += shots * np.log1p(-summed)
    return -np.expm1(log_missed[groups])


def first_order_lowering(sigma: np.ndarray, diagonal: np.ndarray, energy: float, outside: np.ndarray) -> np.ndarray:
    """The Epstein-Nesbet term sigma_d^2 / (E_0 - H_dd) of every determinant outside the subspace (zero inside), sigma = H psi_0."""
    lowering = np.zeros(len(sigma))
    lowering[outside] = sigma[outside] ** 2 / (energy - diagonal[outside])
    return lowering


def expected_round_energy(*, energy_before: float, energy_after: float, lowering: np.ndarray, inclusion: np.ndarray,
                          outside: np.ndarray, new: np.ndarray, configurations: np.ndarray | None = None) -> dict[str, float]:
    """The first-order expected subspace energy of a round, with the checks that go with it.

    ``energy_before`` E_0(S_{r-1}) and ``lowering`` (first_order_lowering) are of psi_0 of round r - 1; ``inclusion`` is the
    round's inclusion_probabilities (with the same ``configurations``); ``outside`` marks the determinants not in S_{r-1};
    ``new`` the realized round's new determinants (S_r minus S_{r-1}); ``energy_after`` E_0(S_r). With f(S) the summed
    lowering of S's new determinants:
    - expected_energy = E_0(S_r) + E[f] - f(S_r) (the estimate: the realized energy moved by the first-order difference between
      the average and the realized draws);
    - first_order_expected_energy = E_0(S_{r-1}) + E[f] (first order alone);
    - realized_first_order_error = E_0(S_{r-1}) + f(S_r) - E_0(S_r) (how far first order is from the variational energy on
      the realized bag; the estimate neglects only the part of it that differs between draws);
    - first_order_sd = the standard deviation of f over the round's draws and new_determinants_sd that of the number of new
      determinants, configurations (with spin completion; else determinants) taken as independent (exact between states;
      within a state the multinomial draws are anticorrelated, so slightly too large);
    - expected / realized new determinants (the inclusion model's check: they must agree to within a few new_determinants_sd),
      and the realized new determinants the model gives probability zero (must be none)."""
    if (new & ~outside).any():
        raise ValueError('a new determinant of the round is already in the previous bag')
    expected_lowering = float(np.sum(inclusion[outside] * lowering[outside]))
    realized_lowering = float(np.sum(lowering[new]))
    groups = (np.arange(len(outside)) if configurations is None else configurations)[outside]
    count = np.bincount(groups)
    used = count > 0                # a configuration enters whole: its determinants' terms and counts move together
    group_lowering = np.bincount(groups, weights=lowering[outside])[used]
    group_inclusion = np.bincount(groups, weights=inclusion[outside])[used] / count[used]
    spread = group_inclusion * (1 - group_inclusion)
    intruders = outside & (lowering > 0)
    return dict(expected_energy=energy_after + expected_lowering - realized_lowering,
                first_order_expected_energy=energy_before + expected_lowering,
                realized_first_order_error=energy_before + realized_lowering - energy_after,
                expected_first_order_lowering=expected_lowering, realized_first_order_lowering=realized_lowering,
                first_order_sd=float(np.sqrt(np.sum(spread * group_lowering ** 2))),
                expected_new_determinants=float(np.sum(inclusion[outside])), realized_new_determinants=int(new.sum()),
                new_determinants_sd=float(np.sqrt(np.sum(spread * count[used] ** 2))),
                new_determinants_without_probability=int((new & (inclusion <= 0)).sum()),
                intruder_determinants=int(intruders.sum()), intruder_lowering=float(np.sum(lowering[intruders])))
