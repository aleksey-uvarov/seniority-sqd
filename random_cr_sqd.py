"""Random-sample SQD with self-consistent configuration recovery (random-CR baseline).

Mirrors standard_sqd.py (UCJ-SQD, --split_spins path): unique sampled configurations
-> product of distinct alpha and beta strings (A x B) -> PySCF kernel_fixed_space under the soft
singlet constraint (--soft_singlet_penalty, on by default), same FCIDUMP and ecore handling. The UCJ sampler is replaced by
uniform draws over the full Fock space {0,1}^(2*norb), optionally
plus the HF determinant, followed by qiskit-addon-sqd's recover_configurations
(Robledo-Moreno et al.; random-CR protocol of Vaquero-Sabater et al., arXiv:2605.23697).

Loop (one CSV row per iteration k = 0..cr_iterations):
  k = 0 : postselect raw draws with correct (n_alpha, n_beta)  [+ HF]
  k >= 1: recover ALL raw draws (original set, every time) with the occupancies
          of iteration k-1, then add the carryover strings of iteration k-1
  then  : A, B = distinct alpha / beta strings; diagonalize in A x B; occupancies.
          With --pool_alpha_and_beta_strings: U = A | B for both spins, diagonalize in U x U.
          With --diagonalize_in_the_span_of_the_configurations_only: diagonalize in the span of the iteration's
          configurations themselves (no product of their strings), as standard_sqd.py without --split_spins does.

Bit conventions (qiskit-addon-sqd and ffsim): a raw configuration is the integer
x = (beta << norb) | alpha, i.e. bitstring [b_{N-1} .. b_0 | a_{N-1} .. a_0]; in each
spin integer, bit p is spatial orbital p, as PySCF's CI strings expect.
"""

import argparse
import csv
import os
import time
from typing import Any, Dict, List, Optional

import numpy as np
import pyci
import pyscf.ao2mo
import pyscf.tools.fcidump
from pyscf.fci import selected_ci
from qiskit_addon_sqd.configuration_recovery import recover_configurations

from standard_sqd import (
    DEFAULT_SOFT_SINGLET_PENALTY,
    SPLIT_SPIN_DAVIDSON_MAX_CYCLE,
    lowest_root_in_product_of_strings,
    lowest_root_in_the_span_of_determinants,
    resolved_soft_singlet_penalty,
    soft_singlet_penalty_argument,
)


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


def solve_product_space(strs_a, strs_b, h1, eri, norb, nelec, ecore, tol=None, max_cycle=None,
                        soft_singlet_penalty: Optional[float] = None):
    """Lowest root in A x B by standard_sqd.lowest_root_in_product_of_strings: (energy, normalized coefficients, A, B, <S^2>)."""
    strs_a = np.array(sorted(set(int(s) for s in strs_a)), dtype=np.int64)
    strs_b = np.array(sorted(set(int(s) for s in strs_b)), dtype=np.int64)
    energy, civec, s2, _, _ = lowest_root_in_product_of_strings(strs_a, strs_b, h1, eri, norb, nelec, ecore,
                                                                eigensolver_tol=tol, max_cycle=max_cycle,
                                                                soft_singlet_penalty=soft_singlet_penalty)
    c = np.asarray(civec).reshape(len(strs_a), len(strs_b))
    c = c / np.linalg.norm(c)
    return energy, c, strs_a, strs_b, s2


def solve_span_of_configurations(conf_a, conf_b, ham, norb, nelec, tol=None, soft_singlet_penalty: Optional[float] = None):
    """Lowest root of H in the span of the configurations themselves (|conf_a[i], conf_b[i]>, no product of their strings),
    solved as standard_sqd.py's non-split branch solves it: PyCI's sparse_op over the determinants and its Lanczos solve
    (Spectra) for one root at tolerance ``tol`` (1e-9 when None, standard_sqd.py's default there); PyCI raises when it does not
    converge. Returns the energy (ECORE included), the normalized coefficients with the alpha and beta string of each determinant
    (PyCI's order), and <S^2> (pyscf's spin_square on the state embedded in the product of its strings, whose determinant signs
    agree with PyCI's: the tests check that <H> of the embedded state is the PyCI energy). ``soft_singlet_penalty``: the root of
    H + lambda (P S^2 P)^2 instead, its <H> (standard_sqd.lowest_root_in_the_span_of_determinants)."""
    wfn = pyci.fullci_wfn(ham.nbasis, *nelec)
    for a, b in zip(conf_a, conf_b):
        wfn.add_det([int(a), int(b)])
    if len(wfn) != len(conf_a):
        raise ValueError(f"{len(conf_a)} configurations but {len(wfn)} distinct determinants")
    energy, vector, _ = lowest_root_in_the_span_of_determinants(pyci.sparse_op(ham, wfn), wfn, ham.ecore,
                                                                tol=1.0e-9 if tol is None else tol,
                                                                soft_singlet_penalty=soft_singlet_penalty)
    dets = wfn.to_det_array()
    alpha, beta = dets[:, 0, 0].astype(np.int64), dets[:, 1, 0].astype(np.int64)
    coef = np.asarray(vector, dtype=float)
    coef = coef / np.linalg.norm(coef)
    strs_a, strs_b = np.unique(alpha), np.unique(beta)
    grid = np.zeros((len(strs_a), len(strs_b)))
    grid[np.searchsorted(strs_a, alpha), np.searchsorted(strs_b, beta)] = coef
    s2, _ = selected_ci.spin_square(selected_ci._as_SCIvector(grid, (strs_a, strs_b)), norb, nelec)
    return energy, coef, alpha, beta, float(s2)


def occupancies_of_determinants(coef, alpha, beta, norb):
    """<n_p,alpha>, <n_p,beta> of a state given determinant by determinant (alpha[i], beta[i], coefficient coef[i])."""
    w = coef**2
    return w @ ((alpha[:, None] >> np.arange(norb)) & 1), w @ ((beta[:, None] >> np.arange(norb)) & 1)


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


def recovered_configurations(pool_bits, pool_probs, occupancies_alpha_beta, nelec, norb, rng):
    """One recovery step: every raw draw (rows of ``pool_bits``, layout [b_{N-1} .. b_0 | a_{N-1} .. a_0]) corrected by
    qiskit-addon-sqd's recover_configurations with the occupancies (alpha, beta), orbital 0 first, of the iteration before;
    returns the distinct corrected configurations as integers x = (beta << norb) | alpha. Raises if one has the wrong
    numbers of alpha or beta electrons (the package corrects each half to its target weight; checked, not assumed)."""
    rec_bits, _ = recover_configurations(
        pool_bits, pool_probs, occupancies_alpha_beta, nelec[0], nelec[1], rand_seed=rng
    )
    it_x = np.unique(bool_matrix_to_ints(rec_bits))
    it_a, it_b = split_spins(it_x, norb)
    if not ((popcount(it_a) == nelec[0]).all() and (popcount(it_b) == nelec[1]).all()):
        raise RuntimeError(f"recover_configurations returned configurations outside ({nelec[0]}, {nelec[1]}) electrons")
    return it_x


def run_random_configuration_recovery(fcidump, *, shots, seed, cr_iterations, carryover_threshold, include_reference,
                                      ref_orbitals, fci_energy, davidson_tol, davidson_max_cycle, keep_strings=False,
                                      pool_alpha_and_beta_strings=False, diagonalize_in_the_span_of_the_configurations_only=False,
                                      soft_singlet_penalty: Optional[float] = DEFAULT_SOFT_SINGLET_PENALTY,
                                      reference_determinant: Optional[str] = None):
    """The whole baseline for one FCIDUMP and seed: the CSV rows of iterations 0..cr_iterations and, with
    ``keep_strings``, each iteration's (strs_a, strs_b, e) for checks (otherwise an empty list); with the span option,
    (alpha, beta, e, (occ_alpha, occ_beta)) per iteration, one alpha and beta string per determinant.

    ``pool_alpha_and_beta_strings``: diagonalize in U x U, U the distinct strings of both halves (and of both carryovers), as the
    published recipe does for a closed shell (Robledo-Moreno et al. 2025, "Conservation of spin"; qiskit-addon-sqd
    bitstring_matrix_to_ci_strs(open_shell=False), batch_to_ci_strings(symmetrize_spin=True)), instead of A x B. Off by default.

    ``diagonalize_in_the_span_of_the_configurations_only``: diagonalize in the span of the iteration's configurations (after
    postselection or recovery), with no product of their strings (``solve_span_of_configurations``); the next recovery reads the
    occupancies of that ground state. Off by default; refused with pooling and with a carryover (which carries strings, not
    configurations). ``davidson_tol`` is then the Lanczos tolerance and ``davidson_max_cycle`` is not used.

    ``soft_singlet_penalty``: lambda (Ha) of the soft singlet constraint in every solve (product of strings, or span); None or 0: any
    spin.

    ``seed``: None draws fresh entropy, recorded in the seed column so the run can be repeated."""
    data = pyscf.tools.fcidump.read(fcidump)
    norb = data["NORB"]
    nelec_tot = data["NELEC"]
    ms2 = data.get("MS2", 0)
    nelec = ((nelec_tot + ms2) // 2, (nelec_tot - ms2) // 2)
    h1 = data["H1"]
    eri = pyscf.ao2mo.restore(1, data["H2"], norb)
    ecore = data["ECORE"]
    if 2 * norb > 63:
        raise NotImplementedError("uint64 packing assumes 2*norb <= 63")
    if pool_alpha_and_beta_strings and nelec[0] != nelec[1]:
        raise ValueError("pooling the alpha and beta strings needs n_alpha == n_beta")
    span_only = diagonalize_in_the_span_of_the_configurations_only
    if span_only and pool_alpha_and_beta_strings:
        raise ValueError("the span of the configurations and the pooled product of strings exclude each other")
    if span_only and carryover_threshold is not None:
        raise ValueError("a carryover carries strings into a product space; the span option diagonalizes configurations only")
    if reference_determinant is not None:
        if not include_reference or ref_orbitals is not None:
            raise ValueError("reference_determinant needs include_reference and excludes ref_orbitals")
        if len(reference_determinant) != norb or set(reference_determinant) - set("2ab0"):
            raise ValueError("reference_determinant needs one of 2, a, b, 0 per spatial orbital")
        ref_a = sum(1 << i for i, char in enumerate(reference_determinant) if char in "2a")
        ref_b = sum(1 << i for i, char in enumerate(reference_determinant) if char in "2b")
        if (ref_a.bit_count(), ref_b.bit_count()) != nelec:
            raise ValueError(f"reference_determinant has the wrong alpha/beta electron counts; expected {nelec}")
    if soft_singlet_penalty is not None and not soft_singlet_penalty >= 0:
        raise ValueError(f"the soft singlet penalty must be >= 0 (Ha), got {soft_singlet_penalty}")
    soft_singlet_penalty = soft_singlet_penalty or None            # 0: the lowest root of any spin
    ham_pyci = pyci.hamiltonian(fcidump) if span_only else None

    # Independent streams: changing cr_iterations / carryover never changes the draws,
    # so arms that share a seed are paired comparisons.
    # without a seed SeedSequence draws entropy; the rows record it, and passing it back repeats the run
    seed_seq = np.random.SeedSequence(seed)
    rng_draw, rng_cr = (np.random.default_rng(s) for s in seed_seq.spawn(2))

    # ---- raw draws: uniform over {0,1}^(2 norb), i.e. every bit iid Bernoulli(1/2)
    nbits = 2 * norb
    draws = rng_draw.integers(0, 1 << nbits, size=shots, dtype=np.uint64)
    raw_x, raw_counts = np.unique(draws, return_counts=True)
    a_raw, b_raw = split_spins(raw_x, norb)
    valid = (popcount(a_raw) == nelec[0]) & (popcount(b_raw) == nelec[1])

    if not include_reference:
        ref_x = None
    elif reference_determinant is not None:
        ref_x = np.uint64((ref_b << norb) | ref_a)
    else:
        occ = list(range(max(nelec))) if ref_orbitals is None else list(ref_orbitals)
        ref_a = sum(1 << i for i in occ[: nelec[0]])
        ref_b = sum(1 << i for i in occ[: nelec[1]])
        ref_x = np.uint64((ref_b << norb) | ref_a)

    # Append the reference as one extra raw configuration. Without subsampling it
    # is always kept: it has the right Hamming weights, so recovery never changes it.
    pool_x, pool_counts = raw_x, raw_counts.astype(float)
    hf_was_sampled = bool(ref_x is not None and np.isin(ref_x, raw_x))
    if ref_x is not None and not hf_was_sampled:
        pool_x = np.append(pool_x, ref_x)
        pool_counts = np.append(pool_counts, 1.0)
    pool_bits = ints_to_bool_matrix(pool_x, nbits)
    pool_probs = pool_counts / pool_counts.sum()

    base = dict(
        fcidump=os.path.basename(fcidump), shots=shots, seed=seed_seq.entropy,
        cr_iterations=cr_iterations, carryover_threshold=carryover_threshold,
        include_hf=ref_x is not None, hf_was_sampled=hf_was_sampled,
        shots_valid=int(raw_counts[valid].sum()),  # draws with correct (na, nb), with multiplicity
        SDs_sampled=len(raw_x),                    # distinct raw configurations, any weight
        SDs_valid=int(valid.sum()),                # distinct raw configurations, correct weights
    )
    if reference_determinant is not None:
        # Keep old CSV schemas and numerical paths unchanged unless this option is used.
        base.update(include_hf=False, hf_was_sampled=False, include_reference=True,
                    reference_determinant=reference_determinant,
                    reference_was_sampled=hf_was_sampled)
    if pool_alpha_and_beta_strings:                # a column of its own only when on: rows of the default are unchanged
        base["pool_alpha_and_beta_strings"] = True
    if span_only:                                  # likewise
        base["diagonalize_in_the_span_of_the_configurations_only"] = True
    if soft_singlet_penalty is not None:           # likewise
        base["soft_singlet_penalty"] = soft_singlet_penalty

    rows, strings, occ_prev, e_prev = [], [], None, None
    carry_a = carry_b = np.array([], dtype=np.int64)
    for k in range(cr_iterations + 1):
        t0 = time.time()
        if k == 0:
            ok = (popcount(split_spins(pool_x, norb)[0]) == nelec[0]) & \
                 (popcount(split_spins(pool_x, norb)[1]) == nelec[1])
            it_x = pool_x[ok]
            if len(it_x) == 0:
                raise ValueError("No valid configurations and no reference determinant.")
        else:
            it_x = recovered_configurations(pool_bits, pool_probs, occ_prev, nelec, norb, rng_cr)
        it_a, it_b = split_spins(it_x, norb)
        if span_only:
            e, coef, conf_a, conf_b, s2 = solve_span_of_configurations(it_a, it_b, ham_pyci, norb, nelec, tol=davidson_tol,
                                                                       soft_singlet_penalty=soft_singlet_penalty)
            occ_a, occ_b = occupancies_of_determinants(coef, conf_a, conf_b, norb)
            strs_a, strs_b, dim = np.unique(conf_a), np.unique(conf_b), len(conf_a)
            if keep_strings:
                strings.append((conf_a, conf_b, e, (occ_a, occ_b)))
            n_carry_a = n_carry_b = 0
        elif pool_alpha_and_beta_strings:
            strs_a = strs_b = np.union1d(np.union1d(it_a.astype(np.int64), it_b.astype(np.int64)), np.union1d(carry_a, carry_b))
        else:
            strs_a = np.union1d(it_a.astype(np.int64), carry_a)
            strs_b = np.union1d(it_b.astype(np.int64), carry_b)

        if not span_only:
            e, c, strs_a, strs_b, s2 = solve_product_space(strs_a, strs_b, h1, eri, norb, nelec, ecore,
                                                           tol=davidson_tol, max_cycle=davidson_max_cycle,
                                                           soft_singlet_penalty=soft_singlet_penalty)
            if keep_strings:
                strings.append((strs_a, strs_b, e))
            occ_a, occ_b = occupancies(c, strs_a, strs_b, norb)
            n_carry_a, n_carry_b = len(carry_a), len(carry_b)
            carry_a, carry_b = carryover_strings(c, strs_a, strs_b, carryover_threshold)
            dim = len(strs_a) * len(strs_b)

        max_docc = (None if occ_prev is None else
                    float(max(np.abs(occ_a - occ_prev[0]).max(), np.abs(occ_b - occ_prev[1]).max())))
        rows.append(dict(
            base, iteration=k,
            SDs_recovered=len(it_x),             # distinct configurations fed to A x B (or diagonalized, span option) this iteration
            n_carryover_a=n_carry_a, n_carryover_b=n_carry_b,
            SDs_pre_split=f"{len(strs_a)} {len(strs_b)}",   # distinct alpha and beta strings
            SDs_final=dim,                        # diagonalized dimension: |A| x |B|, or the configurations (span option)
            E=e, error=None if fci_energy is None else e - fci_energy,
            # qiskit-addon-sqd reports the lowest energy over all iterations, not the last
            E_best_so_far=min([e] + [r["E"] for r in rows]),
            S2=s2, delta_E=None if e_prev is None else e - e_prev, max_delta_occ=max_docc,
            seconds=time.time() - t0,
        ))
        occ_prev, e_prev = (occ_a, occ_b), e
    return rows, strings


def append_rows(output: str, rows: List[Dict[str, Any]]) -> None:
    """Append rows to a CSV, with a header when new or empty; refuse a file whose header is not the rows' columns."""
    header = None
    if os.path.exists(output):
        with open(output, newline="") as f:
            header = next(csv.reader(f), None)
    columns = list(rows[0].keys())
    if header is not None and header != columns:
        raise ValueError(f"{output} has the columns {header}; this run's rows have {columns}: write them to another file")
    with open(output, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns)
        if header is None:
            w.writeheader()
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("fcidump", help="Path to the FCIDUMP file")
    p.add_argument("--shots", type=int, default=1000, help="Number of uniform random draws")
    p.add_argument("--seed", type=int, default=None,
                   help="RNG seed (draws and recovery); without it fresh entropy, which the seed column records")
    p.add_argument("--cr_iterations", type=int, default=5,
                   help="Recovery iterations after the postselected iteration 0")
    p.add_argument("--carryover_threshold", type=lambda s: None if s.lower() == "none" else float(s), default=None,
                   help="|c| threshold for carrying strings to the next iteration; 'none' (the default) = off "
                        "(the addon's default is 1e-4)")
    p.add_argument("--no_hf", action="store_true", help="Do not add the reference determinant")
    p.add_argument("--ref_orbitals", type=str, default=None,
                   help="Comma-separated occupied spatial orbitals of the reference "
                        "(same for alpha and beta). Default: aufbau 0..n-1")
    p.add_argument("--reference_determinant", type=str, default=None,
                   help="Appended reference, one character per spatial orbital (2, a, b, 0), e.g. aaaaabbbbb for "
                        "antiferromagnetic Fe2S2. Excludes --ref_orbitals and --no_hf. Does not spin-complete the sample.")
    p.add_argument("--fci_energy", type=float, default=None, help="Optional, for an error column")
    p.add_argument("--davidson_tol", type=float, default=None,
                   help="Davidson convergence tolerance (default: PySCF's, as in standard_sqd.py); with the span option the "
                        "tolerance of PyCI's Lanczos solve (default 1e-9, as standard_sqd.py without --split_spins)")
    p.add_argument("--davidson_max_cycle", type=int, default=None,
                   help=f"Davidson iterations (default: {SPLIT_SPIN_DAVIDSON_MAX_CYCLE}, as in standard_sqd.py)")
    p.add_argument("--pool_alpha_and_beta_strings", action="store_true",
                   help="Diagonalize in U x U, U = the distinct alpha and beta strings pooled (the published closed-shell recipe), "
                        "instead of A x B (off unless given)")
    p.add_argument("--diagonalize_in_the_span_of_the_configurations_only", action="store_true",
                   help="Diagonalize each iteration in the span of its configurations themselves (after postselection or recovery), "
                        "with no product of their strings, as standard_sqd.py without --split_spins (PyCI, one root); off unless "
                        "given; refused with --pool_alpha_and_beta_strings and with a carryover")
    p.add_argument("--soft_singlet_penalty", type=soft_singlet_penalty_argument, default=None,
                   help=f"lambda (Ha) of the published recipe's soft singlet constraint in every solve: the lowest "
                        f"root of H + lambda (S^2)^2, S^2 within the solved space, its <H> reported (Robledo-Moreno et al. 2025, "
                        f"Eq. 12). Default {DEFAULT_SOFT_SINGLET_PENALTY}; 'none' or 0: the lowest root of any spin (the stored "
                        f"runs). Other spins penalized, not excluded (the S2 column); with the span option, S^2 restricted to "
                        f"the configurations")
    p.add_argument("--output", type=str, required=True,
                   help="CSV file (appended; refused when the file's columns are not this run's: the options decide them)")
    args = p.parse_args()
    if args.diagonalize_in_the_span_of_the_configurations_only and args.pool_alpha_and_beta_strings:
        p.error("--diagonalize_in_the_span_of_the_configurations_only and --pool_alpha_and_beta_strings exclude each other")
    if args.reference_determinant is not None and (args.ref_orbitals is not None or args.no_hf):
        p.error("--reference_determinant excludes --ref_orbitals and --no_hf")
    soft_singlet_penalty = resolved_soft_singlet_penalty(args.soft_singlet_penalty)

    rows, _ = run_random_configuration_recovery(
        args.fcidump, shots=args.shots, seed=args.seed, cr_iterations=args.cr_iterations,
        carryover_threshold=args.carryover_threshold, include_reference=not args.no_hf,
        ref_orbitals=None if args.ref_orbitals is None else [int(i) for i in args.ref_orbitals.split(",")],
        fci_energy=args.fci_energy, davidson_tol=args.davidson_tol, davidson_max_cycle=args.davidson_max_cycle,
        pool_alpha_and_beta_strings=args.pool_alpha_and_beta_strings,
        diagonalize_in_the_span_of_the_configurations_only=args.diagonalize_in_the_span_of_the_configurations_only,
        soft_singlet_penalty=soft_singlet_penalty, reference_determinant=args.reference_determinant)

    append_rows(args.output, rows)

    # Same trailing stdout contract as standard_sqd.py --split_spins
    # (parameter_sweep_standard_sqd.py parses the last three lines); reports the
    # lowest-energy iteration, as the addon does.
    best = min(rows, key=lambda r: r["E"])
    print(best["SDs_pre_split"])
    print(best["SDs_final"])
    print(best["E"])


if __name__ == "__main__":
    main()
