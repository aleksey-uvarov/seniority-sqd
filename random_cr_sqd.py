"""Random-sample SQD with self-consistent configuration recovery (random-CR baseline).

Mirrors standard_sqd.py (UCJ-SQD, --split_spins path): unique sampled configurations
-> product of distinct alpha and beta strings (A x B) -> PySCF kernel_fixed_space, no
spin targeting, same FCIDUMP and ecore handling. The UCJ sampler is replaced by
uniform draws over the full Fock space {0,1}^(2*norb) (all Hamming weights), optionally
plus the HF determinant, followed by qiskit-addon-sqd's recover_configurations
(Robledo-Moreno et al.; random-CR protocol of Vaquero-Sabater et al., arXiv:2605.23697).
Needs qiskit-addon-sqd, which pyproject.toml does not list.

Loop (one CSV row per iteration k = 0..cr_iterations):
  k = 0 : postselect raw draws with correct (n_alpha, n_beta)  [+ HF]
  k >= 1: recover ALL raw draws (original set, every time) with the occupancies
          of iteration k-1, then add the carryover strings of iteration k-1
  then  : A, B = distinct alpha / beta strings; diagonalize in A x B; occupancies.

Bit conventions (qiskit-addon-sqd and ffsim): a raw configuration is the integer
x = (beta << norb) | alpha, i.e. bitstring [b_{N-1} .. b_0 | a_{N-1} .. a_0]; in each
spin integer, bit p is spatial orbital p, as PySCF's CI strings expect.
"""

import argparse
import csv
import os
import time

import numpy as np
import pyscf.ao2mo
import pyscf.tools.fcidump
from pyscf.fci import selected_ci
from qiskit_addon_sqd.configuration_recovery import recover_configurations

from standard_sqd import SPLIT_SPIN_DAVIDSON_MAX_CYCLE, SPLIT_SPIN_DAVIDSON_NROOTS


def ints_to_bool_matrix(x: np.ndarray, nbits: int) -> np.ndarray:
    """Integers -> rows of bits, MSB first (qiskit-addon-sqd layout)."""
    shifts = np.arange(nbits - 1, -1, -1, dtype=np.uint64)
    return ((x[:, None] >> shifts) & np.uint64(1)).astype(bool)


def bool_matrix_to_ints(m: np.ndarray) -> np.ndarray:
    weights = np.uint64(1) << np.arange(m.shape[1] - 1, -1, -1, dtype=np.uint64)
    return (m.astype(np.uint64) * weights).sum(axis=1, dtype=np.uint64)


def popcount(x: np.ndarray) -> np.ndarray:
    return np.array([int(v).bit_count() for v in x], dtype=int)


def split_spins(x: np.ndarray, norb: int):
    mask = np.uint64((1 << norb) - 1)
    return x & mask, x >> np.uint64(norb)  # (alpha, beta)


def solve_product_space(strs_a, strs_b, h1, eri, norb, nelec, ecore, tol=None, max_cycle=None):
    """Lowest root in span(A x B), solved as the --split_spins UCJ path solves it (standard_sqd.py, bug ledger R-38 and
    R-52): SPLIT_SPIN_DAVIDSON_MAX_CYCLE iterations unless ``max_cycle`` is given, the lowest of
    SPLIT_SPIN_DAVIDSON_NROOTS roots (a product of alpha and beta strings mixes spins, and a one-root Davidson stalls
    when its lowest roots are nearly equal), and an error when that root did not converge."""
    strs_a = np.array(sorted(set(int(s) for s in strs_a)), dtype=np.int64)
    strs_b = np.array(sorted(set(int(s) for s in strs_b)), dtype=np.int64)
    myci = selected_ci.SelectedCI()
    myci.max_cycle = SPLIT_SPIN_DAVIDSON_MAX_CYCLE if max_cycle is None else max_cycle
    if tol is not None:
        myci.conv_tol = tol
    nroots = min(SPLIT_SPIN_DAVIDSON_NROOTS, len(strs_a) * len(strs_b))
    energies, civecs = selected_ci.kernel_fixed_space(
        myci, h1, eri, norb, nelec, (strs_a, strs_b), ecore=ecore, nroots=nroots
    )
    if nroots == 1:                    # pyscf returns one energy and one vector, not lists
        energies, civecs = [energies], [civecs]
    lowest = int(np.argmin(energies))
    if not np.atleast_1d(myci.converged)[lowest]:
        raise RuntimeError(f"Davidson did not converge in {myci.max_cycle} iterations "
                           f"({len(strs_a)} x {len(strs_b)} strings, lowest of {nroots} roots)")
    civec = civecs[lowest]
    c = np.asarray(civec).reshape(len(strs_a), len(strs_b))
    c = c / np.linalg.norm(c)
    s2, _ = myci.spin_square(civec, norb, nelec)
    return float(energies[lowest]), c, strs_a, strs_b, float(s2)


def occupancies(c, strs_a, strs_b, norb):
    """Spin-resolved orbital occupations <n_p,alpha>, <n_p,beta> of the solved state."""
    w_a = (c**2).sum(axis=1)
    w_b = (c**2).sum(axis=0)
    bits_a = (strs_a[:, None] >> np.arange(norb)) & 1
    bits_b = (strs_b[:, None] >> np.arange(norb)) & 1
    return w_a @ bits_a, w_b @ bits_b


def carryover_strings(c, strs_a, strs_b, threshold):
    """Same rule as qiskit-addon-sqd's default policy: keep every alpha / beta string
    appearing in a configuration with |c_ij| > threshold (default 1e-4 there)."""
    if threshold is None:
        return np.array([], dtype=np.int64), np.array([], dtype=np.int64)
    ia, ib = np.nonzero(np.abs(c) > threshold)
    return strs_a[np.unique(ia)], strs_b[np.unique(ib)]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("fcidump", help="Path to the FCIDUMP file")
    p.add_argument("--shots", type=int, default=1000, help="Number of uniform random draws")
    p.add_argument("--seed", type=int, default=None, help="RNG seed (draws and recovery)")
    p.add_argument("--cr_iterations", type=int, default=5,
                   help="Recovery iterations after the postselected iteration 0")
    p.add_argument("--carryover_threshold", type=float, default=None,
                   help="|c| threshold for carrying strings to the next iteration; "
                        "default None = off (the addon's default is 1e-4)")
    p.add_argument("--no_hf", action="store_true", help="Do not add the reference determinant")
    p.add_argument("--ref_orbitals", type=str, default=None,
                   help="Comma-separated occupied spatial orbitals of the reference "
                        "(same for alpha and beta). Default: aufbau 0..n-1")
    p.add_argument("--fci_energy", type=float, default=None, help="Optional, for an error column")
    p.add_argument("--davidson_tol", type=float, default=None,
                   help="Davidson convergence tolerance (default: PySCF's, as in standard_sqd.py)")
    p.add_argument("--davidson_max_cycle", type=int, default=None,
                   help=f"Davidson iterations (default: {SPLIT_SPIN_DAVIDSON_MAX_CYCLE}, as in standard_sqd.py)")
    p.add_argument("--output", type=str, required=True, help="CSV file (appended)")
    args = p.parse_args()

    data = pyscf.tools.fcidump.read(args.fcidump)
    norb = data["NORB"]
    nelec_tot = data["NELEC"]
    ms2 = data.get("MS2", 0)
    nelec = ((nelec_tot + ms2) // 2, (nelec_tot - ms2) // 2)
    h1 = data["H1"]
    eri = pyscf.ao2mo.restore(1, data["H2"], norb)
    ecore = data["ECORE"]
    if 2 * norb > 63:
        raise NotImplementedError("uint64 packing assumes 2*norb <= 63")

    # Independent streams: changing cr_iterations / carryover never changes the draws,
    # so arms that share a seed are paired comparisons.
    seed_seq = np.random.SeedSequence(args.seed)
    rng_draw, rng_cr = (np.random.default_rng(s) for s in seed_seq.spawn(2))

    # ---- raw draws: uniform over {0,1}^(2 norb), i.e. every bit iid Bernoulli(1/2)
    nbits = 2 * norb
    draws = rng_draw.integers(0, 1 << nbits, size=args.shots, dtype=np.uint64)
    raw_x, raw_counts = np.unique(draws, return_counts=True)
    a_raw, b_raw = split_spins(raw_x, norb)
    valid = (popcount(a_raw) == nelec[0]) & (popcount(b_raw) == nelec[1])

    if args.no_hf:
        ref_x = None
    else:
        occ = (list(range(max(nelec))) if args.ref_orbitals is None
               else [int(i) for i in args.ref_orbitals.split(",")])
        ref_a = sum(1 << i for i in occ[: nelec[0]])
        ref_b = sum(1 << i for i in occ[: nelec[1]])
        ref_x = np.uint64((ref_b << norb) | ref_a)

    # Append HF as one extra raw configuration (paper's choice). Without subsampling it
    # is always kept: it has the right Hamming weights, so recovery never changes it.
    pool_x, pool_counts = raw_x, raw_counts.astype(float)
    hf_was_sampled = bool(ref_x is not None and np.isin(ref_x, raw_x))
    if ref_x is not None and not hf_was_sampled:
        pool_x = np.append(pool_x, ref_x)
        pool_counts = np.append(pool_counts, 1.0)
    pool_bits = ints_to_bool_matrix(pool_x, nbits)
    pool_probs = pool_counts / pool_counts.sum()

    base = dict(
        fcidump=os.path.basename(args.fcidump), shots=args.shots, seed=args.seed,
        cr_iterations=args.cr_iterations, carryover_threshold=args.carryover_threshold,
        include_hf=ref_x is not None, hf_was_sampled=hf_was_sampled,
        shots_valid=int(raw_counts[valid].sum()),  # draws with correct (na, nb), with multiplicity
        SDs_sampled=len(raw_x),                    # distinct raw configurations, any weight
        SDs_valid=int(valid.sum()),                # distinct raw configurations, correct weights
    )

    rows, occ_prev, e_prev = [], None, None
    carry_a = carry_b = np.array([], dtype=np.int64)
    for k in range(args.cr_iterations + 1):
        t0 = time.time()
        if k == 0:
            ok = (popcount(split_spins(pool_x, norb)[0]) == nelec[0]) & \
                 (popcount(split_spins(pool_x, norb)[1]) == nelec[1])
            it_x = pool_x[ok]
            if len(it_x) == 0:
                raise ValueError("No valid configurations and no reference determinant.")
        else:
            rec_bits, _ = recover_configurations(
                pool_bits, pool_probs, occ_prev, nelec[0], nelec[1], rand_seed=rng_cr
            )
            it_x = np.unique(bool_matrix_to_ints(rec_bits))
        it_a, it_b = split_spins(it_x, norb)
        strs_a = np.union1d(it_a.astype(np.int64), carry_a)
        strs_b = np.union1d(it_b.astype(np.int64), carry_b)

        e, c, strs_a, strs_b, s2 = solve_product_space(strs_a, strs_b, h1, eri, norb, nelec, ecore,
                                                       tol=args.davidson_tol, max_cycle=args.davidson_max_cycle)
        occ_a, occ_b = occupancies(c, strs_a, strs_b, norb)
        n_carry_a, n_carry_b = len(carry_a), len(carry_b)
        carry_a, carry_b = carryover_strings(c, strs_a, strs_b, args.carryover_threshold)

        max_docc = (None if occ_prev is None else
                    float(max(np.abs(occ_a - occ_prev[0]).max(), np.abs(occ_b - occ_prev[1]).max())))
        rows.append(dict(
            base, iteration=k,
            SDs_recovered=len(it_x),             # distinct configurations fed to A x B this iteration
            n_carryover_a=n_carry_a, n_carryover_b=n_carry_b,
            SDs_pre_split=f"{len(strs_a)} {len(strs_b)}",
            SDs_final=len(strs_a) * len(strs_b),  # diagonalized dimension
            E=e, error=None if args.fci_energy is None else e - args.fci_energy,
            # qiskit-addon-sqd reports the lowest energy over all iterations, not the last
            E_best_so_far=min([e] + [r["E"] for r in rows]),
            S2=s2, delta_E=None if e_prev is None else e - e_prev, max_delta_occ=max_docc,
            seconds=time.time() - t0,
        ))
        occ_prev, e_prev = (occ_a, occ_b), e

    write_header = not os.path.exists(args.output)
    with open(args.output, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        if write_header:
            w.writeheader()
        w.writerows(rows)

    # Same trailing stdout contract as standard_sqd.py --split_spins
    # (parameter_sweep_standard_sqd.py parses the last three lines); reports the
    # lowest-energy iteration, as the addon does.
    best = min(rows, key=lambda r: r["E"])
    print(best["SDs_pre_split"])
    print(best["SDs_final"])
    print(best["E"])


if __name__ == "__main__":
    main()
