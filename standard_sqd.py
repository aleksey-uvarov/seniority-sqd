import argparse
import hashlib
import json
import os
import re
import numpy as np
import pyscf
import pyscf.ao2mo
import pyscf.fci
import ffsim
import sys
import time
import scipy.sparse.linalg as spla
from itertools import chain
import pyci
from typing import Callable, Optional, Any

import sqd
from orbital_rotation_utils import (load_spatial_integrals_from_fcidump, require_the_rotation_engine,
                                    run_rotation_and_report)

# Split-spin solves (pyscf SelectedCI) stop silently at pyscf's default of 100 Davidson iterations, which is
# too few in the RHF basis (bug ledger R-38). The energy is the lowest of several roots: a sampled product of alpha and beta
# strings mixes spins, and its two lowest roots can lie a fraction of a mHa apart (Fe2S2 RHF basis, 54 x 52 strings:
# 0.34 mHa), where a one-root Davidson does not converge in 1000 iterations; with four lowest roots within 1.8 mHa (150 x 150
# strings) four roots do not either, eight do. The solve raises when that lowest root does not converge; a higher root may not,
# inside a cluster of nearly equal roots, without changing the lowest (to 1e-8 Ha).
SPLIT_SPIN_DAVIDSON_MAX_CYCLE = 1000
SPLIT_SPIN_DAVIDSON_NROOTS = 8
# a product space this small is solved densely when its Davidson does not converge (bug ledger O-49: 8 roots of a 16-determinant
# space), and a penalized solve this small always
DENSE_SOLVE_MAX_DIMENSION = 400
# lambda (Ha) of the soft singlet constraint, on by default (owner): Robledo-Moreno et al. 2025, Eq. 12
DEFAULT_SOFT_SINGLET_PENALTY = 0.2


def soft_singlet_penalty_argument(text: str) -> float:
    """--soft_singlet_penalty: lambda (Ha), or 'none' / 0 for the lowest root of any spin (returned as 0.0)."""
    value = 0.0 if text.strip().lower() == "none" else float(text)
    if not value >= 0:
        raise argparse.ArgumentTypeError(f"a lambda >= 0 (Ha) or none, got {text}")
    return value


def resolved_soft_singlet_penalty(given: Optional[float]) -> Optional[float]:
    """The lambda a product-space solve uses: the default when not given, None (any spin) for 0."""
    value = DEFAULT_SOFT_SINGLET_PENALTY if given is None else given
    return value if value > 0 else None


def lowest_root_with_soft_singlet_penalty(hamiltonian: Callable[[np.ndarray], np.ndarray], hdiag: np.ndarray, alpha: np.ndarray,
                                          beta: np.ndarray, norb: int, soft_singlet_penalty: float, *, tol: float,
                                          max_cycle: int) -> tuple[np.ndarray, float]:
    """Lowest root of H + lambda (P S^2 P)^2 over the determinants |alpha[i] beta[i]>: (normalized vector, <S^2>).

    ``hamiltonian`` and ``hdiag``: H and its diagonal in that order. Dense up to DENSE_SOLVE_MAX_DIMENSION, else Davidson for the
    lowest SPLIT_SPIN_DAVIDSON_NROOTS roots; raises when the lowest does not converge."""
    from utils_sample_reallocation_optimized import spin_squared_matrix
    s2 = spin_squared_matrix(alpha, beta, norb, restricted_to_the_set=True)
    s4 = (s2 @ s2).tocsr()
    n = len(alpha)
    if n <= DENSE_SOLVE_MAX_DIMENSION:
        matrix = np.column_stack([hamiltonian(unit) for unit in np.eye(n)]) + soft_singlet_penalty * s4.toarray()
        vector = np.ascontiguousarray(np.linalg.eigh(matrix)[1][:, 0])
    else:
        precond = _spin_block_preconditioner(hdiag, s4, alpha, beta, soft_singlet_penalty)
        nroots = min(SPLIT_SPIN_DAVIDSON_NROOTS, n)
        start = [np.eye(1, n, k).ravel() for k in np.argsort(hdiag + soft_singlet_penalty * s4.diagonal(), kind="stable")[:nroots]]
        converged, energies, vectors = pyscf.lib.davidson1(
            lambda xs: [hamiltonian(x) + soft_singlet_penalty * (s4 @ x) for x in xs], start, precond, tol=tol,
            max_cycle=max_cycle, max_space=pyscf.fci.selected_ci.SelectedCI().max_space, nroots=nroots)
        lowest = int(np.argmin(energies))
        if not converged[lowest]:
            raise RuntimeError(f"Penalized Davidson did not converge in {max_cycle} iterations ({n} determinants, lowest of {nroots} roots)")
        vector = vectors[lowest]
    vector = np.ascontiguousarray(vector / np.linalg.norm(vector))
    return vector, float(vector @ (s2 @ vector))


def _spin_block_preconditioner(hdiag: np.ndarray, s4: Any, alpha: np.ndarray, beta: np.ndarray,
                               soft_singlet_penalty: float) -> Callable[..., np.ndarray]:
    """r -> (h + lambda S^4 - e)^-1 r, S^4 exact in each spatial configuration (its block), h the block's mean H diagonal.

    H's diagonal alone stalls Davidson (195 x 201 [2Fe-2S] strings: unconverged after 1000 iterations, 14 s with this)."""
    alpha, beta = np.asarray(alpha, dtype=np.uint64), np.asarray(beta, dtype=np.uint64)
    configuration = np.unique(np.stack([alpha & beta, alpha ^ beta], axis=1), axis=0, return_inverse=True)[1].ravel()
    order = np.argsort(configuration, kind="stable")
    sizes = np.bincount(configuration)
    starts = np.concatenate([[0], np.cumsum(sizes)[:-1]])
    groups = []                                   # blocks of one size together: (determinants, eigenvectors, eigenvalues, mean H)
    for size in np.unique(sizes):
        members = order[starts[sizes == size][:, None] + np.arange(size)]
        block = s4[members.ravel()][:, members.ravel()].tocoo()
        dense = np.zeros((len(members), size, size))
        dense[block.row // size, block.row % size, block.col % size] = block.data
        eigenvalues, eigenvectors = np.linalg.eigh(dense)
        groups.append((members, eigenvectors, soft_singlet_penalty * eigenvalues, hdiag[members].mean(axis=1)))

    def precond(r: np.ndarray, e: float, *_: Any) -> np.ndarray:
        out = np.empty_like(r)
        for members, u, penalty, hbar in groups:
            denominator = hbar[:, None] + penalty - e
            denominator[np.abs(denominator) < 1e-4] = 1e-4
            out[members] = np.einsum("mij,mj->mi", u, np.einsum("mji,mj->mi", u, r[members]) / denominator)
        return out
    return precond


def lowest_root_in_the_span_of_determinants(op: Any, wfn: Any, ecore: float, *, tol: float,
                                            soft_singlet_penalty: Optional[float] = None) -> tuple[float, np.ndarray, float]:
    """Lowest root in the span of ``wfn``'s determinants (PyCI ``op``): (energy with ``ecore``, coefficients, <S^2>).

    Any spin unless ``soft_singlet_penalty`` (lambda, Ha) is given: then the root of H + lambda (P S^2 P)^2, S^2 restricted to
    the determinants, and its <H>. Other spins are penalized, not excluded: check <S^2>."""
    from utils_sample_reallocation_optimized import spin_squared_matrix
    dets = wfn.to_det_array()
    alpha, beta = dets[:, 0, 0], dets[:, 1, 0]
    if soft_singlet_penalty is None:
        energies, vectors = op.solve(n=1, tol=tol)
        vector, energy = vectors[0], float(energies[0])
        unit = np.asarray(vector, dtype=float) / np.linalg.norm(vector)
        s2 = spin_squared_matrix(alpha, beta, wfn.nbasis, restricted_to_the_set=True)
        return energy, vector, float(unit @ (s2 @ unit))
    hdiag = np.array([op.get_element(i, i) for i in range(op.shape[0])])
    vector, spin_square = lowest_root_with_soft_singlet_penalty(lambda x: op.matvec(np.ascontiguousarray(x, dtype=float)), hdiag,
                                                                alpha, beta, wfn.nbasis, soft_singlet_penalty, tol=tol,
                                                                max_cycle=SPLIT_SPIN_DAVIDSON_MAX_CYCLE)
    return float(vector @ op.matvec(vector)) + ecore, vector, spin_square        # op leaves out the core energy


def lowest_root_in_product_of_strings(ci_strs_a: Any, ci_strs_b: Any, h1: np.ndarray, eri: np.ndarray, norb: int, nelec: Any,
                                      ecore: float, *, eigensolver_tol: Optional[float] = None, max_cycle: Optional[int] = None,
                                      soft_singlet_penalty: Optional[float] = None) -> tuple[float, Any, float, int, float]:
    """Lowest root in the product of sorted, distinct alpha and beta strings: (energy, SCIvector, <S^2>, roots, Davidson tolerance).

    Any spin unless ``soft_singlet_penalty`` (lambda, Ha) is given: then the root of H + lambda (P S^2 P)^2 and its <H>, the soft
    constraint of Robledo-Moreno et al. 2025, Eq. 12. Other spins are penalized, not excluded: check <S^2>."""
    myci = pyscf.fci.selected_ci.SelectedCI()
    myci.max_cycle = SPLIT_SPIN_DAVIDSON_MAX_CYCLE if max_cycle is None else max_cycle
    if eigensolver_tol is not None:
        myci.conv_tol = eigensolver_tol
    strings = (np.asarray(ci_strs_a, dtype=np.int64), np.asarray(ci_strs_b, dtype=np.int64))
    shape = (len(strings[0]), len(strings[1]))
    nroots = min(SPLIT_SPIN_DAVIDSON_NROOTS, shape[0] * shape[1])
    nelec_alpha_beta = pyscf.fci.direct_spin1._unpack_nelec(nelec)
    built: dict[str, Any] = {}

    def hamiltonian(vector: np.ndarray) -> np.ndarray:     # H alone, without the core energy, flat; built when first asked for
        if not built:
            built['h2e'] = pyscf.ao2mo.restore(1, pyscf.fci.direct_spin1.absorb_h1e(h1, eri, norb, nelec_alpha_beta, .5), norb)
            built['link'] = pyscf.fci.selected_ci._all_linkstr_index(strings, norb, nelec_alpha_beta)
        # contiguous: PySCF's C contraction reads the buffer, and a column of eigh's vectors is strided
        civec = pyscf.fci.selected_ci._as_SCIvector(np.ascontiguousarray(np.reshape(vector, shape)), strings)
        return np.asarray(pyscf.fci.selected_ci.SelectedCI.contract_2e(myci, built['h2e'], civec, norb, nelec_alpha_beta,
                                                                        built['link'])).ravel()

    if soft_singlet_penalty is not None:
        hdiag = np.asarray(myci.make_hdiag(h1, eri, strings, norb, nelec_alpha_beta, compress=True)).ravel()
        vector, _ = lowest_root_with_soft_singlet_penalty(hamiltonian, hdiag, np.repeat(strings[0], shape[1]),
                                                          np.tile(strings[1], shape[0]), norb, soft_singlet_penalty,
                                                          tol=myci.conv_tol, max_cycle=myci.max_cycle)
        civec = pyscf.fci.selected_ci._as_SCIvector(vector.reshape(shape), strings)
        energy = float(vector @ hamiltonian(vector)) + ecore
    else:
        energies, civecs = pyscf.fci.selected_ci.kernel_fixed_space(myci, h1, eri, norb, nelec, (ci_strs_a, ci_strs_b),
                                                                    ecore=ecore, nroots=nroots)
        energies = np.atleast_1d(energies)
        lowest = int(np.argmin(energies))
        civec = civecs[lowest] if nroots > 1 else civecs
        energy = float(energies[lowest])
        if not np.atleast_1d(myci.converged)[lowest]:      # only the root kept must converge
            if civec.size > DENSE_SOLVE_MAX_DIMENSION:
                raise RuntimeError(f"Split-spin Davidson did not converge in {myci.max_cycle} iterations "
                                   f"({shape[0]} x {shape[1]} strings, lowest of {nroots} roots)")
            root = np.ascontiguousarray(np.linalg.eigh(np.column_stack([hamiltonian(unit) for unit in np.eye(civec.size)]))[1][:, 0])  # O-49
            civec = pyscf.fci.selected_ci._as_SCIvector(root.reshape(shape), strings)
            energy = float(root @ hamiltonian(root)) + ecore
    spin_square, _ = pyscf.fci.selected_ci.spin_square(civec, norb, nelec)
    return energy, civec, float(spin_square), nroots, float(myci.conv_tol)


def pretty_print_bitstring(sd: str) -> None:
    """Print an ffsim STRING (beta string, then alpha string) as one symbol per orbital, orbital 0 first."""
    if len(sd) % 2 != 0:
        raise ValueError("a Slater determinant must have an even number of spin-orbitals")
    norb = len(sd) // 2
    s = []
    for i in range(norb):
        beta, alpha = sd[i], sd[i + norb]
        if alpha == "1" and beta == "1":
            s.append("*")
        elif alpha == "1":
            s.append("^")
        elif beta == "1":
            s.append("v")
        else:
            s.append("_")
    print("".join(s)[::-1])


def ffsim_string_to_alpha_beta(s: str, norb: int) -> tuple:
    """(alpha, beta) integer strings of an ffsim STRING bitstring, which is the beta string followed by the alpha
    string, each with orbital 0 as its rightmost character."""
    return int(s[norb:], base=2), int(s[:norb], base=2)


def revert_and_interleave(s: str) -> str:
    """ffsim STRING (beta string, then alpha string) to the interleaved order a0 b0 a1 b1 ... of utilcsf."""
    if len(s) % 2 != 0:
        raise ValueError("Only even-length strings accepted")
    s_alpha = s[len(s) // 2:][::-1]
    s_beta = s[:len(s) // 2][::-1]
    return "".join([s_alpha[i] + s_beta[i] for i in range(len(s) // 2)])


def bitstring_to_array(s: str) -> np.ndarray:
    return np.array([int(c) for c in s])


def ucj_interaction_pairs(connectivity: str, norb: int) -> Optional[tuple]:
    """(alpha-alpha, alpha-beta) diagonal-Coulomb pairs of the LUCJ ansatz; None (all-to-all) is the UCJ ansatz. The indices are
    each layer's rotated modes (ffsim applies a layer's diagonal Coulomb in the basis of its orbital rotation, modes ordered by
    the factorization's eigenvalues), not the FCIDUMP orbitals. Same lists as ffsim 0.0.83 variational/util.py
    interaction_pairs_spin_balanced ('square', 'heavy-hex');
    heavy-hex puts alpha-beta pairs on every fourth orbital, the default of ffsim/qiskit/lucj_pass_manager.py and the layout of
    Robledo-Moreno et al. 2025."""
    if connectivity == "all_to_all":
        return None
    pairs_aa = [(p, p + 1) for p in range(norb - 1)]
    if connectivity == "square_lattice":
        return pairs_aa, [(p, p) for p in range(norb)]
    if connectivity == "heavy_hex":
        return pairs_aa, [(p, p) for p in range(norb) if p % 4 == 0]
    raise ValueError(f"unknown connectivity {connectivity}")


SAMPLE_IDENTITY_SUFFIX = ".identity.json"


def sha256_of(path: str) -> str:
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def sample_identity(args: argparse.Namespace) -> dict:
    """What fixes the drawn determinants: Hamiltonian, CCSD input, UCJ ansatz and draw. The solve is not part of it."""
    ccsd_files = [args.ccsd_preparation] if args.ccsd_preparation else [args.ccsd_t1, args.ccsd_t2]
    return dict(fcidump_sha256=sha256_of(args.fcidump), ccsd_sha256=[sha256_of(f) for f in ccsd_files], reps=args.reps,
                connectivity=args.ucj_interaction_pairs_connectivity,
                compressed_double_factorization=args.ucj_compressed_double_factorization,
                shots=args.shots, seed=args.seed, pick_top_sds=args.pick_top_sds)


def write_whole_or_not_at_all(path: str, text: str) -> None:
    temporary = f"{path}.{os.getpid()}.tmp"
    with open(temporary, "w") as f:
        f.write(text)
    os.replace(temporary, path)


def write_sample(path: str, strings: list, identity: dict) -> None:
    """The sampled determinants, one interleaved occupation array per line, and their identity beside them (written first)."""
    write_whole_or_not_at_all(path + SAMPLE_IDENTITY_SUFFIX, json.dumps(identity, indent=1) + "\n")
    write_whole_or_not_at_all(path, "".join(f"{bitstring_to_array(revert_and_interleave(s))}\n" for s in strings))


def read_sample(path: str, identity: dict, norb: int, nelec: tuple) -> list:
    """(alpha, beta) integer strings of a --sample_output file, in its order. Refused unless its identity file matches ``identity``."""
    stored = read_sample_identity(path)
    differing = sorted(k for k in set(stored) | set(identity) if stored.get(k) != identity.get(k))
    if differing:
        raise ValueError(f"{path} was drawn with other settings: {differing}")
    return sample_determinants(path, norb, nelec)


def read_sample_identity(path: str) -> dict:
    """The identity file beside a --sample_output file."""
    identity_path = path + SAMPLE_IDENTITY_SUFFIX
    if not os.path.exists(identity_path):
        raise ValueError(f"{path} has no {SAMPLE_IDENTITY_SUFFIX} file beside it, so what it was drawn from is unknown")
    with open(identity_path) as f:
        return json.load(f)


def sample_determinants(path: str, norb: int, nelec: tuple) -> list:
    """(alpha, beta) integer strings of a --sample_output file, bit p set for spatial orbital p (PyCI's convention), in its order."""
    with open(path) as f:
        occupations = np.array(re.findall(r"[01]", f.read()), dtype=np.int64).reshape(-1, 2 * norb)   # robust to wrapped lines
    weights = 1 << np.arange(norb, dtype=np.int64)
    alpha, beta = occupations[:, 0::2] @ weights, occupations[:, 1::2] @ weights
    if (occupations[:, 0::2].sum(axis=1) != nelec[0]).any() or (occupations[:, 1::2].sum(axis=1) != nelec[1]).any():
        raise ValueError(f"{path} holds a determinant that does not have {nelec} electrons")
    return list(zip(alpha.tolist(), beta.tolist()))


def draw_from_ucj_circuit(args: argparse.Namespace, norb: int, nelec: tuple) -> list:
    """ffsim STRING bitstrings of the distinct determinants drawn from the UCJ circuit state (the costly part of a run)."""
    if args.ccsd_preparation:
        from sqdlab.prepare_ucj import load_preparation
        t1, t2, reference_to_input, preparation = load_preparation(
            args.ccsd_preparation, args.fcidump,
            allow_nonconverged=args.allow_nonconverged_ccsd)
    else:
        t1 = np.loadtxt(args.ccsd_t1)
        with open(args.ccsd_t2, "rb") as f:
            t2 = np.load(f)
        reference_to_input = np.eye(norb)

    rotations = [np.eye(norb)]
    k = len(rotations)
    # Both defaults (None, False) are ffsim's own defaults: the UCJ operator of the stored runs, bit for bit.
    interaction_pairs = ucj_interaction_pairs(args.ucj_interaction_pairs_connectivity, norb)
    t_operator = time.perf_counter()
    operator = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, n_reps=args.reps, t1=t1, interaction_pairs=interaction_pairs,
                                                          optimize=args.ucj_compressed_double_factorization)
    print(f"UCJ operator: connectivity {args.ucj_interaction_pairs_connectivity}, interaction_pairs (aa, ab) {interaction_pairs}, "
          f"optimize {args.ucj_compressed_double_factorization}, built in {time.perf_counter() - t_operator:.2f} s",
          file=sys.stderr)
    reference_state = ffsim.hartree_fock_state(norb, nelec)
    ansatz_state = ffsim.apply_unitary(reference_state, operator, norb=norb, nelec=nelec)
    # CCSD may use an internal HF basis; measurement and every solve use the
    # original FCIDUMP basis. C (not C.T) maps reference creation operators to it.
    ansatz_state = ffsim.apply_orbital_rotation(ansatz_state, reference_to_input, norb, nelec)
    states = [ffsim.apply_orbital_rotation(ansatz_state, rotation, norb, nelec)
              for rotation in rotations]
    p_distributions = [abs(state) ** 2 for state in states]

    # t0 = int(time.time())
    # print("start time", t0)

    if args.pick_top_sds:
        dimensions = [sqd.expected_unique(p, args.shots // k) for p in p_distributions]
        print(dimensions)
        print(sum(dimensions))

        chosen_amplitudes = np.argsort(abs(states[0]))[-dimensions[0]:]
    else:
        rng = np.random.default_rng(args.seed)
        chosen_amplitudes = np.unique(rng.choice(range(states[0].shape[0]),
                                       size=args.shots,
                                       p=p_distributions[0]))
    strings = ffsim.addresses_to_strings(
        chosen_amplitudes, norb=norb, nelec=nelec, bitstring_type=ffsim.BitstringType.STRING
    )
    return strings



if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("fcidump", help="Path to the FCIDUMP file")
    parser.add_argument("ccsd_t1", help="Path to the CCSD T1 file")
    parser.add_argument("ccsd_t2", help="Path to the CCSD T2 file")
    parser.add_argument("--ccsd_preparation", help="CCSD bundle with reference-to-input basis rotation")
    parser.add_argument("--allow_nonconverged_ccsd", action="store_true")
    parser.add_argument("--reps", help="Size of the UCJ ansatz", type=int, default=1)
    parser.add_argument("--ucj_interaction_pairs_connectivity", choices=["all_to_all", "square_lattice", "heavy_hex"],
                        default="all_to_all",
                        help="Diagonal-Coulomb pairs kept (LUCJ); all_to_all is the UCJ ansatz. Without "
                             "--ucj_compressed_double_factorization the other entries are zeroed after the exact factorization")
    parser.add_argument("--ucj_compressed_double_factorization", action="store_true",
                        help="Refit the n_reps-term factorization of t2 (ffsim optimize=True, default optimizer settings)")
    parser.add_argument("--shots", help="Number of measurements", type=int, default=1000)
    parser.add_argument("--seed", help="RNG seed", type=int, default=None)
    parser.add_argument("--eigensolver_tol", type=float, default=None,
                        help="Tolerance for initial and rotated solves; omitted preserves solver defaults")
    parser.add_argument("--pick_top_sds", help="Use deterministic choice of SDs",
                        action="store_true")
    parser.add_argument("--split_spins", help="Treat alpha and beta configurations separately",
                        action="store_true")
    parser.add_argument("--pool_alpha_and_beta_strings", action="store_true",
                        help="With --split_spins: diagonalize in U x U, U = the sorted union of the sampled alpha and beta strings, "
                             "used for both spins (the space of Robledo-Moreno et al. 2025, 'Conservation of spin'; qiskit-addon-sqd "
                             "bitstring_matrix_to_ci_strs(open_shell=False)), instead of A x B. The recipe's soft singlet constraint "
                             "is --soft_singlet_penalty. Off unless given")
    parser.add_argument("--soft_singlet_penalty", type=soft_singlet_penalty_argument, default=None,
                        help=f"lambda (Ha) of the published recipe's soft singlet constraint: the lowest root of H + lambda (S^2)^2, "
                             f"S^2 restricted to the solved space (the product of strings, or the sampled determinants without "
                             f"--split_spins), its <H> reported (Robledo-Moreno et al. 2025, Eq. 12). Default "
                             f"{DEFAULT_SOFT_SINGLET_PENALTY}; 'none' or 0: the lowest root of any spin (the stored runs). Other spins "
                             f"penalized, not excluded: check <S^2> (the [SPIN] line). Refused with --rotate_orbitals")
    parser.add_argument("--sample_only", help="Only sample SDs without diagonalization",
                        action="store_true")
    parser.add_argument("--sample_output", help="File to dump the sampled Slater determinants, with its identity file "
                        "(<file>.identity.json: FCIDUMP, CCSD input, reps, shots, seed) beside it. Without --sample_only the run "
                        "goes on to diagonalize",
                        type=str, default=None)
    parser.add_argument("--sample_input", type=str, default=None,
                        help="Read the sampled Slater determinants of a --sample_output file instead of building the UCJ circuit "
                             "and drawing, refused unless its identity file matches this run's FCIDUMP, CCSD input, reps, shots "
                             "and seed. Same determinants in the same order, so the result is the same. ALWAYS PREFER IT: when an "
                             "ancestor run with the same seed and configuration (differing only after the draw: split_spins, "
                             "pool_alpha_and_beta_strings, soft_singlet_penalty, eigensolver_tol, rotation) stored its samples, "
                             "read them; the circuit is the costly step")
    parser.add_argument(
        "--rotate_orbitals",
        help=(
            "After the final diagonalization, extract RDMs, optimize an orbital "
            "rotation minimizing the frozen-RDM energy, and re-diagonalize in the "
            "same sampled subspace with the rotated integrals (guaranteed to not "
            "increase the energy). Writes a rotated FCIDUMP + orbital-energy "
            "sidecar to --rotation_output_dir. The energy printed to stdout is "
            "still the unrotated one; the rotated result is logged to stderr. "
            "Not implemented with --split_spins."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--rotation_gradient_method",
        help=(
            "Gradient for the orbital-rotation optimizer. 'fd' (default, "
            "recommended): scipy's numerical differentiation of the exact "
            "frozen-RDM energy. 'analytical': the generalized-Fock gradient, "
            "exact only at kappa=0 -- never increases the energy (line-search "
            "safe) but can converge to a materially worse local minimum than "
            "'fd' on realistic (non-contiguous) determinant subspaces."
        ),
        type=str, choices=["fd", "analytical"], default="fd",
    )
    parser.add_argument(
        "--rotation_max_macro",
        help="Max micro-CASSCF (rotate + re-diag) cycles. Default 1 reproduces "
             "the original single-shot rotate-then-re-diag behavior; pass a "
             "larger value to alternate multiple cycles (each logged to stderr "
             "as it runs), monotonically lowering the energy further.",
        type=int, default=1,
    )
    parser.add_argument(
        "--rotation_engine",
        help="With --rotate_orbitals: 'threaded' (default; rotation_threaded_ci.py, numba) or 'pyci' (serial), as in main.py.",
        type=str, choices=["threaded", "pyci"], default="threaded",
    )
    parser.add_argument(
        "--rotation_output_dir",
        help="Directory for the rotated FCIDUMP + orbital-energy sidecar (only used with --rotate_orbitals).",
        type=str, default=".",
    )

    args = parser.parse_args()
    if args.eigensolver_tol is not None and (not np.isfinite(args.eigensolver_tol) or args.eigensolver_tol <= 0):
        parser.error("--eigensolver_tol must be finite and positive")
    if args.pool_alpha_and_beta_strings and not args.split_spins:
        parser.error("--pool_alpha_and_beta_strings needs --split_spins (it pools the strings of the alpha x beta product)")
    if args.sample_input and (args.sample_output or args.sample_only):
        parser.error("--sample_input reads a sample: it cannot be combined with --sample_output or --sample_only")
    if args.sample_only and not args.sample_output:
        parser.error("--sample_only needs --sample_output")
    if args.rotate_orbitals and resolved_soft_singlet_penalty(args.soft_singlet_penalty) is not None:
        parser.error("--rotate_orbitals re-solves for the root of any spin: pass --soft_singlet_penalty none with it")

    mol_data = ffsim.MolecularData.from_fcidump(args.fcidump)
    norb = mol_data.norb
    nelec = mol_data.nelec

    if nelec[0] != nelec[1] and args.split_spins:
        raise NotImplementedError()

    if args.rotate_orbitals and args.split_spins:
        raise NotImplementedError("--rotate_orbitals is not implemented with --split_spins.")

    if args.rotate_orbitals and nelec[0] != nelec[1]:
        raise NotImplementedError(
            "--rotate_orbitals is not implemented for open-shell systems "
            "(write_rotated_fcidump always writes MS2=0)."
        )

    if args.rotate_orbitals:
        require_the_rotation_engine(args.rotation_engine)
    if args.rotate_orbitals and args.rotation_max_macro < 1:
        raise ValueError("--rotation_max_macro must be >= 1.")

    mol_hamiltonian = mol_data.hamiltonian
    hamiltonian = ffsim.linear_operator(mol_hamiltonian, norb=norb, nelec=nelec)

    if args.sample_input:
        ci_dets = read_sample(args.sample_input, sample_identity(args), norb, nelec)
        print("Unique strings sampled:", len(ci_dets))
        print(f"Read {len(ci_dets)} sampled SDs from {args.sample_input}; the UCJ circuit was not built", file=sys.stderr)
    else:
        strings = draw_from_ucj_circuit(args, norb, nelec)
        print("Unique strings sampled:", len(strings))
        ci_dets = [ffsim_string_to_alpha_beta(x, norb) for x in strings]
        if args.sample_output:
            print(f"Writing {len(strings)} unique sampled SDs to {args.sample_output}")
            write_sample(args.sample_output, strings, sample_identity(args))
        if args.sample_only:
            exit(0)

    if not args.split_spins:
        ham = pyci.hamiltonian(args.fcidump)
        # occs = (nelec // 2, nelec - nelec // 2)
        wfn = pyci.fullci_wfn(ham.nbasis, *nelec)
        for a, b in ci_dets:
            # a_str, b_str = spinorb_to_ab_bitstrings(sd[0][0])
            wfn.add_det([a, b])
        #
        op = pyci.sparse_op(ham, wfn)
        solve_tol = args.eigensolver_tol if args.eigensolver_tol is not None else 1.0e-9
        soft_singlet_penalty = resolved_soft_singlet_penalty(args.soft_singlet_penalty)
        energy, vector, spin_square = lowest_root_in_the_span_of_determinants(op, wfn, ham.ecore, tol=solve_tol,
                                                                             soft_singlet_penalty=soft_singlet_penalty)
        print(f"[SPIN] <S^2>={spin_square:.6f} soft_singlet_penalty={'none' if soft_singlet_penalty is None else soft_singlet_penalty}",
              file=sys.stderr)

        if args.rotate_orbitals:
            # pyscf.tools.fcidump.read() prints "Parsing <filename>" to
            # stdout as a side effect -- read it here, before the two
            # trailing stdout lines that downstream tooling parses as
            # SDs_final/E (see experiments/parameter_sweep_standard_sqd.py),
            # so that print never lands after them and corrupts the contract.
            Enuc, obt_spatial, tbt_spatial = load_spatial_integrals_from_fcidump(args.fcidump)

        print(len(ci_dets))
        print(energy)

        if args.rotate_orbitals:
            run_rotation_and_report(
                obt_spatial, tbt_spatial, Enuc, wfn, vector, energy,
                gradient_method=args.rotation_gradient_method, max_macro=args.rotation_max_macro,
                output_dir=args.rotation_output_dir,
                eigensolver_tol=solve_tol,
                filename_tag=f"shots{args.shots}_reps{args.reps}_seed{args.seed}_{args.rotation_gradient_method}",
                engine=args.rotation_engine,
            )

    else:

        ci_strs_a = set()
        ci_strs_b = set()
        for a, b in ci_dets:
            ci_strs_a.add(a)
            ci_strs_b.add(b)

        ci_strs_a = sorted(list(ci_strs_a))  # PySCF doesn't explain it, but apparently something
        ci_strs_b = sorted(list(ci_strs_b))  # bad happens if you have non-unique dets plus you have to sort them
        if args.pool_alpha_and_beta_strings:
            # one sorted list U = A | B for both spins: the space U x U contains A x B (n_alpha == n_beta, checked above)
            ci_strs_a = ci_strs_b = sorted(set(ci_strs_a) | set(ci_strs_b))

        print("unique single-spin SDs")
        print(len(ci_strs_a), len(ci_strs_b))
        print("Total", len(ci_strs_a) * len(ci_strs_b))

        # ci_strs = np.array([int(s, base=2) for s in halved_bitstrings])
        # ci_strs = np.sort(ci_strs) # for some reason this is important
        # print("Unique configurations:", ci_strs.shape[0])
        # print("Subspace dimension:", ci_strs.shape[0]**2)

        fcidump_data = pyscf.tools.fcidump.read(args.fcidump)
        eri = pyscf.ao2mo.restore(1, fcidump_data["H2"],
                                  fcidump_data["NORB"])

        soft_singlet_penalty = resolved_soft_singlet_penalty(args.soft_singlet_penalty)
        energy, _, spin_square, _, _ = lowest_root_in_product_of_strings(
            ci_strs_a, ci_strs_b, fcidump_data["H1"], eri, fcidump_data["NORB"], fcidump_data["NELEC"], fcidump_data["ECORE"],
            eigensolver_tol=args.eigensolver_tol, soft_singlet_penalty=soft_singlet_penalty)
        # the root's <S^2> and the lambda used, which parameter_sweep_standard_sqd.py records
        print(f"[SPIN] <S^2>={spin_square:.6f} soft_singlet_penalty={'none' if soft_singlet_penalty is None else soft_singlet_penalty}",
              file=sys.stderr)
        w = (energy,)
        print(len(ci_dets))
        print(len(ci_strs_a) * len(ci_strs_b))
        print(w[0])


    # print("total time", int(time.time()) - t0)



