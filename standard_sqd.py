import argparse
import numpy as np
import pyscf
import pyscf.ao2mo
import ffsim
import sys
import time
import scipy.sparse.linalg as spla
from itertools import chain
import pyci
from typing import Optional, Any

import framesqd
from orbital_rotation_utils import load_spatial_integrals_from_fcidump, run_rotation_and_report

# Split-spin solves (pyscf SelectedCI) stop silently at pyscf's default of 100 Davidson iterations, which is
# too few in the RHF basis (bug ledger R-38). The energy is the lowest of several roots: a sampled product of alpha and beta
# strings mixes spins, and its two lowest roots can lie a fraction of a mHa apart (Fe2S2 RHF basis, 54 x 52 strings:
# 0.34 mHa), where a one-root Davidson does not converge in 1000 iterations; with four lowest roots within 1.8 mHa (150 x 150
# strings) four roots do not either, eight do. The solve raises when that lowest root does not converge; a higher root may not,
# inside a cluster of nearly equal roots, without changing the lowest (to 1e-8 Ha).
SPLIT_SPIN_DAVIDSON_MAX_CYCLE = 1000
SPLIT_SPIN_DAVIDSON_NROOTS = 8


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
                             "used for both spins (Robledo-Moreno et al. 2025, 'Conservation of spin'; qiskit-addon-sqd "
                             "bitstring_matrix_to_ci_strs(open_shell=False)), instead of A x B. Off unless given")
    parser.add_argument("--sample_only", help="Only sample SDs without diagonalization",
                        action="store_true")
    parser.add_argument("--sample_output", help="File to dump the sampled Slater determinants",
                        type=str, default=None)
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
        "--rotation_output_dir",
        help="Directory for the rotated FCIDUMP + orbital-energy sidecar (only used with --rotate_orbitals).",
        type=str, default=".",
    )

    args = parser.parse_args()
    if args.eigensolver_tol is not None and (not np.isfinite(args.eigensolver_tol) or args.eigensolver_tol <= 0):
        parser.error("--eigensolver_tol must be finite and positive")
    if args.pool_alpha_and_beta_strings and not args.split_spins:
        parser.error("--pool_alpha_and_beta_strings needs --split_spins (it pools the strings of the alpha x beta product)")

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

    if args.rotate_orbitals and args.rotation_max_macro < 1:
        raise ValueError("--rotation_max_macro must be >= 1.")

    mol_hamiltonian = mol_data.hamiltonian
    hamiltonian = ffsim.linear_operator(mol_hamiltonian, norb=norb, nelec=nelec)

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
        dimensions = [framesqd.expected_unique(p, args.shots // k) for p in p_distributions]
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
    print("Unique strings sampled:", len(chosen_amplitudes))

    ci_dets = [ffsim_string_to_alpha_beta(x, norb) for x in strings]
    if args.sample_only:
        print(f"Writing {len(strings)} unique sampled SDs to {args.sample_output}")
        with open(args.sample_output, "w") as f:
            for s in strings:
                s_converted = bitstring_to_array(revert_and_interleave(s))
                f.write(f"{s_converted}\n")
        #     for a, b in ci_dets:
        #         # a_str, b_str = spinorb_to_ab_bitstrings(sd[0][0])
        #         f.write(f"[{a}, {b}]\n")
        #     # for sd in strings:
        #     #     f.write(f"{sd[0][0]}\n")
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
        e_vals, e_vecs5 = op.solve(n=1, tol=solve_tol)
        # print(f"Number of determinants: {len(wfn)}")

        if args.rotate_orbitals:
            # pyscf.tools.fcidump.read() prints "Parsing <filename>" to
            # stdout as a side effect -- read it here, before the two
            # trailing stdout lines that downstream tooling parses as
            # SDs_final/E (see experiments/parameter_sweep_standard_sqd.py),
            # so that print never lands after them and corrupts the contract.
            Enuc, obt_spatial, tbt_spatial = load_spatial_integrals_from_fcidump(args.fcidump)

        print(len(chosen_amplitudes))
        print(e_vals[0])

        if args.rotate_orbitals:
            run_rotation_and_report(
                obt_spatial, tbt_spatial, Enuc, wfn, e_vecs5[0, :], e_vals[0],
                gradient_method=args.rotation_gradient_method, max_macro=args.rotation_max_macro,
                output_dir=args.rotation_output_dir,
                eigensolver_tol=solve_tol,
                filename_tag=f"shots{args.shots}_reps{args.reps}_seed{args.seed}_{args.rotation_gradient_method}",
            )

        # H = framesqd.two_frame_matrix_elements(
        #             hamiltonian,
        #             rotations[0], rotations[0],
        #             chosen_amplitudes, chosen_amplitudes,
        #             norb, nelec)
        #
        # energies = spla.eigsh(H, k=6, which="SA",
        #                       return_eigenvectors=False)
        # print("SQD energy:", np.min(energies))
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

        myci = pyscf.fci.selected_ci.SelectedCI()
        myci.max_cycle = SPLIT_SPIN_DAVIDSON_MAX_CYCLE
        if args.eigensolver_tol is not None:
            myci.conv_tol = args.eigensolver_tol
        nroots = min(SPLIT_SPIN_DAVIDSON_NROOTS, len(ci_strs_a) * len(ci_strs_b))
        energies, _ = pyscf.fci.selected_ci.kernel_fixed_space(myci, fcidump_data["H1"],
                                                               eri,
                                                               fcidump_data["NORB"],
                                                               fcidump_data["NELEC"],
                                                               (ci_strs_a, ci_strs_b),
                                                               ecore=fcidump_data["ECORE"],
                                                               nroots=nroots)
        lowest = int(np.argmin(np.atleast_1d(energies)))
        if not np.atleast_1d(myci.converged)[lowest]:
            raise RuntimeError(f"Split-spin Davidson did not converge in {myci.max_cycle} iterations "
                               f"({len(ci_strs_a)} x {len(ci_strs_b)} strings, lowest of {nroots} roots)")
        w = (float(np.atleast_1d(energies)[lowest]),)
        print(len(chosen_amplitudes))
        print(len(ci_strs_a) * len(ci_strs_b))
        print(w[0])


    # print("total time", int(time.time()) - t0)



