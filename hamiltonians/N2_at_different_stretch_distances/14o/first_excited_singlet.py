"""The first excited singlet of a FCIDUMP, for the gap E_1 - E_0 in the lower bound on the error of any set of open-shell patterns
(`exact_state_seniority_analysis.local_seniority_sectors`).

In its own module because `exact_state_seniority_analysis.cached_result` keys every stored result on the source of the module that
defines the function: an edit here makes the stored (22e,16o) gap (about an hour) stale, so keep this file unchanged.
"""
from __future__ import annotations

import sys

import numpy as np
from pyscf import fci, lib
from pyscf.fci import cistring, spin_op

from utils_gs_sector_seclection_cheating import determinant_seniorities, read_hamiltonian


def first_excited_singlet(path: str, ground_state: np.ndarray, spin_penalty: float = 0.2, max_space: int = 30, max_cycle: int = 3000,
                          max_memory: int = 4000, tol: float = 1e-9, guess_seed: int = 7) -> tuple[float]:
    """``(E_1 in Ha,)``: the lowest singlet of H orthogonal to ``ground_state`` (the stored FCI vector), any point-group irrep. One-root
    Davidson on (1 - |0><0|) (H + ``spin_penalty`` S^2) (1 - |0><0|), with the S^2 diagonal in the preconditioner as in
    `seniority_truncated_ground_state`. The guess, the lowest diagonal determinant plus 1e-3 of a random vector over the whole space (a
    determinant alone keeps Davidson inside its irrep in symmetry-adapted orbitals), is projected off the ground state. ``tol`` is the
    energy change and sqrt(``tol``) the residual norm at convergence: the gap only needs ~1e-6 Ha. At (22e,16o) a two-root Davidson and
    this solve with tol 1e-12, max_space 16 and a 0.3 random admixture did not converge in 1000 cycles. Prints progress to stderr every
    100 cycles. Raises if it does not converge or the state is not a singlet."""
    h1, eri, ecore, norb, nelec = read_hamiltonian(path)
    h2e = fci.direct_spin1.absorb_h1e(h1, eri, norb, nelec, 0.5)
    shape = (cistring.num_strings(norb, nelec[0]), cistring.num_strings(norb, nelec[1]))
    ground = np.ravel(ground_state) / np.linalg.norm(ground_state)

    def deflate(x):
        return x - ground * np.dot(ground, x)

    def hamiltonian(x):
        x = deflate(x).reshape(shape)
        return deflate((fci.direct_spin1.contract_2e(h2e, x, norb, nelec) + spin_penalty * spin_op.contract_ss(x, norb, nelec)).ravel())

    spin_diagonal = ((nelec[0] - nelec[1]) / 2) ** 2 + determinant_seniorities(norb, nelec) / 2
    hdiag = (fci.direct_spin1.make_hdiag(h1, eri, norb, nelec).reshape(shape) + spin_penalty * spin_diagonal).ravel()
    random_part = np.random.default_rng(guess_seed).standard_normal(hdiag.size)
    guess = 1e-3 * random_part / np.linalg.norm(random_part)
    guess[np.argmin(hdiag)] += 1.0
    guess = deflate(guess)
    def progress(envs):
        if envs['icyc'] % 100 == 99:
            print(f"{path}: cycle {envs['icyc'] + 1}: E {float(envs['e'][0]) + ecore:.10f} Ha, |r| {float(np.max(envs['dx_norm'])):.1e}",
                  file=sys.stderr, flush=True)

    converged, energy, vector = lib.davidson1(lambda xs: [hamiltonian(x) for x in xs], guess / np.linalg.norm(guess),
                                              lib.make_diag_precond(hdiag), tol=tol, max_cycle=max_cycle, max_space=max_space,
                                              max_memory=max_memory, callback=progress)
    if not converged[0]:
        raise RuntimeError(f"{path}: deflated Davidson did not converge in {max_cycle} cycles")
    vector = deflate(vector[0])
    s_squared, _ = spin_op.spin_square0((vector / np.linalg.norm(vector)).reshape(shape), norb, nelec)
    if s_squared > 1e-6:
        raise RuntimeError(f"{path}: first excited state is not a singlet: <S^2> = {s_squared:.2e}; raise spin_penalty")
    return (float(energy[0]) + ecore,)
