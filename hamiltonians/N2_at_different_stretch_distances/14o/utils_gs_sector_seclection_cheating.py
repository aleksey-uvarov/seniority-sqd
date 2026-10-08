"""Exact ground state of a FCIDUMP and its seniority content ("cheating": it uses the exact FCI vector).

Seniority counts the singly occupied orbitals. For one orbital p the local seniority operator is

    omega_p = n_p,up + n_p,dn - 2 n_p,up n_p,dn        (as a FermionOperator: p_up^ p_up + p_dn^ p_dn - 2 p_up^ p_up p_dn^ p_dn)

which is 1 if orbital p holds exactly one electron and 0 otherwise. The global seniority operator is Omega = sum_p omega_p.
Both are evaluated through the reduced density matrices of the ground state instead of building the operators in Fock space.
"""
from __future__ import annotations

import numpy as np
from pyscf import ao2mo, fci, lib
from pyscf.fci import cistring, spin_op
from pyscf.tools import fcidump


def read_hamiltonian(path: str) -> tuple[np.ndarray, np.ndarray, float, int, tuple[int, int]]:
    """``(h1, eri, ecore, number of orbitals, (n_alpha, n_beta))`` of a FCIDUMP."""
    data = fcidump.read(path, verbose=False)
    norb = int(data["NORB"])
    n_alpha = (int(data["NELEC"]) + int(data.get("MS2", 0))) // 2
    nelec = (n_alpha, int(data["NELEC"]) - n_alpha)
    return np.asarray(data["H1"]), ao2mo.restore(1, data["H2"], norb), float(data["ECORE"]), norb, nelec


def ground_state(path: str, max_space: int = 12, max_cycle: int = 1000, max_memory: int = 4000) -> tuple[float, np.ndarray, int, tuple[int, int]]:
    """Exact ground state of a FCIDUMP: ``(energy in Ha, CI vector, number of orbitals, (n_alpha, n_beta))``. With n_alpha = n_beta it is the lowest
    singlet (direct_spin0: even S only, then <S^2> is checked), as in the Fe2S2 scripts; otherwise the lowest state of any S in that M_S sector.
    Raises if Davidson did not converge. Davidson holds about 2 * ``max_space`` CI vectors, in core up to ``max_memory`` MB, on disk beyond."""
    h1, eri, ecore, norb, nelec = read_hamiltonian(path)
    solver = fci.direct_spin0.FCI() if nelec[0] == nelec[1] else fci.direct_spin1.FCI()
    solver.conv_tol, solver.max_cycle, solver.max_space, solver.max_memory = 1e-12, max_cycle, max_space, max_memory
    energy, civec = solver.kernel(h1, eri, norb, nelec)
    if not solver.converged:
        raise RuntimeError(f"{path}: FCI did not converge in {solver.max_cycle} Davidson cycles")
    if nelec[0] == nelec[1]:
        s_squared, _ = spin_op.spin_square0(civec, norb, nelec)
        if s_squared > 1e-6:
            raise RuntimeError(f"{path}: lowest even-spin FCI state is not a singlet: <S^2> = {s_squared:.2e}")
    return float(energy) + ecore, civec, norb, nelec


def determinant_seniorities(norb: int, nelec: tuple[int, int]) -> np.ndarray:
    """Seniority of every determinant, shaped like a PySCF CI vector: the number of orbitals occupied by exactly one electron,
    i.e. the popcount of (alpha string XOR beta string)."""
    alpha = cistring.make_strings(range(norb), nelec[0])
    beta = cistring.make_strings(range(norb), nelec[1])
    singly_occupied = alpha[:, None] ^ beta[None, :]
    return sum((singly_occupied >> p) & 1 for p in range(norb))


def seniority_weights(civec: np.ndarray, norb: int, nelec: tuple[int, int]) -> dict[int, float]:
    """Weight of every global seniority sector, sum of |c_D|^2 over the determinants D of seniority Omega, for Omega = 0, 2, ..."""
    seniorities = determinant_seniorities(norb, nelec)
    return {int(omega): float((civec[seniorities == omega] ** 2).sum()) for omega in range(int(seniorities.max()) + 1)
            if (seniorities == omega).any()}


def seniority_truncated_ground_state(path: str, max_seniority: int, open_shell_orbitals: range | None = None,
                                     spin_penalty: float = 0.2, open_shell_patterns: np.ndarray | None = None,
                                     max_space: int = 20, max_cycle: int = 1000, max_memory: int = 4000) -> tuple[float, np.ndarray]:
    """Lowest singlet of P H P, with P the projector onto the determinants of seniority <= max_seniority: ``(energy in Ha, CI vector)``.
    With ``open_shell_orbitals``, P also drops every determinant with a singly occupied orbital outside them (outside, orbitals are empty or
    doubly occupied: open shells confined to a CSF window). With ``open_shell_patterns`` (a boolean array indexed by the bitmask of singly
    occupied orbitals), P keeps only the determinants whose pattern is True.

    Determinant seniority is a property of the spatial occupations, so P commutes with S^2 (S+ only flips the spin of a singly occupied
    orbital) and the truncated space is spin complete. A ``spin_penalty * S^2`` shift keeps Davidson on the singlet; unlike fci.addons.fix_spin_,
    the preconditioner includes its diagonal, <D|S^2|D> = M_S^2 + seniority / 2, without which Davidson stalls on states dominated by high
    seniority (Fe2S2). Davidson starts from the allowed determinant with the lowest diagonal and raises if it does not converge. The energy is a
    variational upper bound on the FCI energy in this orbital basis.
    """
    h1, eri, ecore, norb, nelec = read_hamiltonian(path)
    seniorities = determinant_seniorities(norb, nelec)
    mask = seniorities <= max_seniority
    if open_shell_orbitals is not None or open_shell_patterns is not None:
        open_shells = cistring.make_strings(range(norb), nelec[0])[:, None] ^ cistring.make_strings(range(norb), nelec[1])[None, :]
    if open_shell_orbitals is not None:
        outside = sum(1 << p for p in range(norb) if p not in open_shell_orbitals)
        mask &= (open_shells & outside) == 0
    if open_shell_patterns is not None:
        mask &= open_shell_patterns[open_shells]
    if not mask.any():
        raise ValueError(f"{path}: no determinant has seniority <= {max_seniority} and an allowed open-shell pattern")
    h2e = fci.direct_spin1.absorb_h1e(h1, eri, norb, nelec, 0.5)

    def projected_hamiltonian(x):
        x = x.reshape(mask.shape) * mask
        hx = fci.direct_spin1.contract_2e(h2e, x, norb, nelec) + spin_penalty * spin_op.contract_ss(x, norb, nelec)
        return (hx * mask).ravel()

    spin_diagonal = ((nelec[0] - nelec[1]) / 2) ** 2 + seniorities / 2
    hdiag = fci.direct_spin1.make_hdiag(h1, eri, norb, nelec).reshape(mask.shape) + spin_penalty * spin_diagonal
    hdiag = np.where(mask, hdiag, 1e6).ravel()
    x0 = np.zeros(mask.size)
    x0[np.argmin(hdiag)] = 1.0
    converged, energies, vectors = lib.davidson1(lambda xs: [projected_hamiltonian(x) for x in xs], x0, lib.make_diag_precond(hdiag),
                                                 tol=1e-12, max_cycle=max_cycle, max_space=max_space, max_memory=max_memory)
    if not converged[0]:
        raise RuntimeError(f"{path}: seniority <= {max_seniority} Davidson did not converge in {max_cycle} cycles")
    civec = vectors[0].reshape(mask.shape) * mask
    civec /= np.linalg.norm(civec)
    s_squared, _ = spin_op.spin_square0(civec, norb, nelec)
    if s_squared > 1e-6:
        raise RuntimeError(f"{path}: seniority <= {max_seniority} ground state is not a singlet: <S^2> = {s_squared:.2e}")
    return float(energies[0]) + ecore, civec


def local_seniority(civec: np.ndarray, norb: int, nelec: tuple[int, int]) -> np.ndarray:
    """<omega_p> for every orbital p: the probability that orbital p is singly occupied.

    PySCF's spin-summed density matrices give <n_p> = dm1[p, p] and <n_p,up n_p,dn> = dm2[p, p, p, p] / 2.
    """
    dm1, dm2 = fci.direct_spin1.make_rdm12(civec, norb, nelec)
    occupation = np.diag(dm1)
    double_occupation = np.array([dm2[p, p, p, p] for p in range(norb)]) / 2
    return occupation - 2 * double_occupation


def global_seniority(civec: np.ndarray, norb: int, nelec: tuple[int, int]) -> float:
    """<Omega>, the expected number of singly occupied orbitals: the sum of the local seniorities."""
    return float(local_seniority(civec, norb, nelec).sum())


def occupation_probabilities(civec: np.ndarray, norb: int, nelec: tuple[int, int]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(P_empty, P_single, P_double)`` of every orbital. <omega_p> is P_single and the occupation is <n_p> = P_single + 2 P_double (the diagonal of
    the one-body density matrix), so P_double = (<n_p> - <omega_p>) / 2 and P_empty = 1 - P_single - P_double."""
    occupation = np.diag(fci.direct_spin1.make_rdm1(civec, norb, nelec))
    single = local_seniority(civec, norb, nelec)
    double = (occupation - single) / 2
    return 1 - single - double, single, double
