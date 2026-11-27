"""Checks of random_cr_sqd.py before any production run (TASK.md step 2; bug ledger O-44, "Not checked").

Run from the repository root:
    OMP_NUM_THREADS=2 PYTHONPATH=. .venv/bin/python \
        experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/verification/verify_random_cr_sqd.py \
        | tee experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/verification/verify_random_cr_sqd_output.txt

Checks (each prints PASS or FAIL and the numbers behind it):
  1. the convention: the bitstring layout and the occupancy layout of qiskit-addon-sqd's recover_configurations, shown on a
     constructed case whose occupancies pin chosen orbitals of each spin, through the script's own functions;
  2. particle numbers after recovery;
  3. H4 and H6 (small enough to enumerate): every iteration variational, and the FCI energy whenever every configuration is present;
  4. N2 (10e,10o) at few shots: the same seed gives the same rows twice (two CLI calls), and every product-space solve agrees with an
     independent solver (PyCI's sparse_op on the same alpha x beta product of strings).
Writes the H6 FCIDUMP it builds into this folder (h6_sto3g_chain_1.0A_FCIDUMP); every other output goes to stdout or a scratch folder.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pyci
import pyscf.ao2mo
import pyscf.tools.fcidump
from pyscf.fci import cistring, direct_spin1, spin_op

import random_cr_sqd as rcr
from qiskit_addon_sqd.configuration_recovery import recover_configurations
from qiskit_addon_sqd.fermion import bitstring_matrix_to_ci_strs

REPO = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
H4 = REPO / "benchmark_parallelizations/bench_h4.fcidump"
H6 = HERE / "h6_sto3g_chain_1.0A_FCIDUMP"
N2 = {"1.10": REPO / "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_10o10e_FCIDUMP",
      "2.50": REPO / "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_2_50_ccpvdz_10o10e_FCIDUMP"}
N2_SEEDS = {"1.10": 629624156, "2.50": 2036838584}      # sqdlab seed_for("n2", system, 1): the grid's replicate 1
SETTINGS = dict(cr_iterations=5, carryover_threshold=None, include_reference=True, ref_orbitals=None,
                davidson_tol=1e-8, davidson_max_cycle=1000)
FAILURES = []


def report(name, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    if not ok:
        FAILURES.append(name)


def dense_lowest_energies(fcidump):
    """Every eigenvalue of H in the full (n_alpha, n_beta) determinant space, by dense diagonalization (pyscf's contract_2e on the
    unit vectors), with <S^2> of the lowest few: the exact reference for a space small enough to enumerate."""
    data = pyscf.tools.fcidump.read(str(fcidump))
    norb, ne, ms2 = data["NORB"], data["NELEC"], data.get("MS2", 0)
    nelec = ((ne + ms2) // 2, (ne - ms2) // 2)
    eri = pyscf.ao2mo.restore(1, data["H2"], norb)
    na, nb = cistring.num_strings(norb, nelec[0]), cistring.num_strings(norb, nelec[1])
    h2e = direct_spin1.absorb_h1e(data["H1"], eri, norb, nelec, 0.5)
    ham = np.zeros((na * nb, na * nb))
    for i in range(na * nb):
        unit = np.zeros(na * nb)
        unit[i] = 1.0
        ham[:, i] = direct_spin1.contract_2e(h2e, unit, norb, nelec).ravel()
    assert np.allclose(ham, ham.T, atol=1e-10)
    w, v = np.linalg.eigh(ham)
    s2 = [spin_op.spin_square0(v[:, k].reshape(na, nb), norb, nelec)[0] for k in range(min(6, len(w)))]
    return w + data["ECORE"], s2, na * nb


def pyci_energy_in_product_space(fcidump, strs_a, strs_b, nelec):
    """Lowest eigenvalue of H in span{|a, b> : a in strs_a, b in strs_b} by PyCI (an implementation independent of pyscf's
    selected_ci; its determinant signs differ, its eigenvalues do not)."""
    ham = pyci.hamiltonian(str(fcidump))
    wfn = pyci.fullci_wfn(ham.nbasis, *nelec)
    for a in strs_a:
        for b in strs_b:
            wfn.add_det(np.array([[int(a)], [int(b)]], dtype=np.uint64))
    op = pyci.sparse_op(ham, wfn)
    e, _ = op.solve(n=1, tol=1e-12)
    return float(e[0]), len(wfn)


def build_h6():
    from pyscf import gto, scf
    mol = gto.M(atom=[("H", (0, 0, 1.0 * i)) for i in range(6)], basis="sto-3g", unit="Angstrom", verbose=0)
    mf = scf.RHF(mol).run()
    pyscf.tools.fcidump.from_scf(mf, str(H6))


# ---------------------------------------------------------------------------------------------------------------------------------
def check_1_convention():
    print("\n== 1. The convention ==")
    print("qiskit-addon-sqd 0.14.1, configuration_recovery.recover_configurations (read in the installed source):")
    print("  bitstring_matrix rows: [b_{N-1} .. b_0 | a_{N-1} .. a_0] (beta string on the left, alpha on the right, MSB first);")
    print("  avg_occupancies = (occ_alpha, occ_beta), each orbital 0 first; internally occs_array = np.flip(avg_occupancies).flatten()")
    print("  = [b_{N-1} .. b_0, a_{N-1} .. a_0], the column order of the rows; num_elec_a is the target weight of the right half.")
    norb = 5
    # 1a. the script's packing x = (beta << norb) | alpha against the package's own decoding of the rows
    rng = np.random.default_rng(1)
    x = np.unique(rng.integers(0, 1 << (2 * norb), size=200, dtype=np.uint64))
    rows = rcr.ints_to_bool_matrix(x, 2 * norb)
    alpha, beta = rcr.split_spins(x, norb)
    pkg_alpha, pkg_beta = bitstring_matrix_to_ci_strs(rows, open_shell=True)
    ok = (np.array_equal(np.sort(np.unique(alpha)), np.sort(pkg_alpha)) and np.array_equal(np.sort(np.unique(beta)), np.sort(pkg_beta))
          and np.array_equal(rcr.bool_matrix_to_ints(rows), x))
    report("1a packing", ok, "the package's bitstring_matrix_to_ci_strs(open_shell=True) reads the script's rows as the script's "
           f"(alpha, beta) for {len(x)} random configurations; bool_matrix_to_ints inverts ints_to_bool_matrix")

    # 1b. occupancies that pin orbitals: a solved 'state' of one determinant, alpha {0, 1}, beta {1, 3, 4}, nelec (2, 3)
    nelec = (2, 3)
    pinned_a, pinned_b = 0b00011, 0b11010
    c = np.array([[1.0]])
    occ = rcr.occupancies(c, np.array([pinned_a]), np.array([pinned_b]), norb)
    print(f"  occupancies() of the pinned determinant: alpha {occ[0].tolist()}, beta {occ[1].tolist()} (orbital 0 first)")
    full, empty = (1 << norb) - 1, 0
    valid_a, valid_b = 0b00101, 0b00111            # right weights already: must come back unchanged
    raw = [(full, full), (empty, empty), (full, empty), (empty, full), (full, valid_b), (valid_a, empty), (valid_a, valid_b)]
    pool_x = np.array([(b << norb) | a for a, b in raw], dtype=np.uint64)
    pool_bits = rcr.ints_to_bool_matrix(pool_x, 2 * norb)
    probs = np.full(len(pool_x), 1.0 / len(pool_x))
    out = rcr.recovered_configurations(pool_bits, probs, occ, nelec, norb, np.random.default_rng(0))
    got = set(zip(*(v.tolist() for v in rcr.split_spins(out, norb))))
    expected = {(pinned_a, pinned_b), (pinned_a, valid_b), (valid_a, pinned_b), (valid_a, valid_b)}
    report("1b pinned orbitals", got == expected,
           f"raw (alpha, beta) halves all-occupied / empty / already right -> recovered {sorted((bin(a), bin(b)) for a, b in got)}; "
           f"expected each wrong half replaced by its pinned string alpha {bin(pinned_a)}, beta {bin(pinned_b)}, right halves unchanged")
    # the same call with the occupancies in the wrong layouts gives other strings, so the check above can tell them apart
    wrong = {"alpha and beta swapped": (occ[1], occ[0]), "orbital order reversed": (occ[0][::-1], occ[1][::-1])}
    for name, occ_wrong in wrong.items():
        try:
            bits, _ = recover_configurations(pool_bits, probs, occ_wrong, nelec[0], nelec[1], rand_seed=np.random.default_rng(0))
            alt = set(zip(*(v.tolist() for v in rcr.split_spins(rcr.bool_matrix_to_ints(bits), norb))))
        except ValueError as exc:                    # a layout that cannot even be applied is also distinguishable
            alt = f"error: {exc}"
        report(f"1b sensitivity ({name})", alt != expected, f"occupancies passed {name} give {alt if isinstance(alt, str) else sorted((bin(a), bin(b)) for a, b in alt)}")


def check_2_particle_numbers():
    print("\n== 2. Particle numbers after recovery ==")
    for norb, nelec in [(10, (5, 5)), (6, (3, 2)), (6, (2, 3))]:
        bad = 0
        total = 0
        for seed in range(10):
            rng = np.random.default_rng(seed)
            pool_x = np.unique(rng.integers(0, 1 << (2 * norb), size=5000, dtype=np.uint64))
            pool_bits = rcr.ints_to_bool_matrix(pool_x, 2 * norb)
            probs = np.full(len(pool_x), 1.0 / len(pool_x))
            # fractional occupancies with the right sums, and integral ones (one determinant), the two regimes of the loop
            occ_a = rng.dirichlet(np.ones(norb)) * nelec[0]
            occ_b = rng.dirichlet(np.ones(norb)) * nelec[1]
            occ_a, occ_b = np.minimum(occ_a, 1.0), np.minimum(occ_b, 1.0)
            for occ in [(occ_a, occ_b), (np.array([1.0] * nelec[0] + [0.0] * (norb - nelec[0])),
                                         np.array([0.0] * (norb - nelec[1]) + [1.0] * nelec[1]))]:
                bits, _ = recover_configurations(pool_bits, probs, occ, nelec[0], nelec[1], rand_seed=rng)
                x = rcr.bool_matrix_to_ints(bits)
                a, b = rcr.split_spins(x, norb)
                bad += int(((rcr.popcount(a) != nelec[0]) | (rcr.popcount(b) != nelec[1])).sum())
                total += len(x)
        report(f"2 random draws, norb {norb}, nelec {nelec}", bad == 0,
               f"{total} recovered configurations over 10 seeds x 2 occupancy kinds, {bad} with wrong (n_alpha, n_beta)")
    # inside the loop: every string the N2 runs diagonalize
    bad, n = 0, 0
    for shots in (30, 300, 3000):
        _, strings = rcr.run_random_configuration_recovery(str(N2["2.50"]), shots=shots, seed=N2_SEEDS["2.50"], fci_energy=None,
                                                           keep_strings=True, **SETTINGS)
        for strs_a, strs_b, _ in strings:
            bad += int((rcr.popcount(strs_a) != 5).sum() + (rcr.popcount(strs_b) != 5).sum())
            n += len(strs_a) + len(strs_b)
    report("2 N2 2.50 loop, 30/300/3000 shots", bad == 0, f"{n} alpha and beta strings over 3 runs x 6 iterations, {bad} with the wrong weight")


def check_3_enumerable():
    print("\n== 3. Systems small enough to enumerate ==")
    build_h6()
    for name, path, shot_levels, saturating in [("H4 (4o, 2+2e, 36 dets)", H4, (2, 5, 10, 20, 50, 100), 5000),
                                                ("H6 chain 1.0 A STO-3G (6o, 3+3e, 400 dets)", H6, (5, 20, 50, 200, 1000), 50000)]:
        w, s2, dim = dense_lowest_energies(path)
        e_min = w[0]
        print(f"  {name}: dense lowest eigenvalues {np.round(w[:4], 10).tolist()} Ha, <S^2> {np.round(s2[:4], 6).tolist()}")
        worst, n_rows, full_rows, full_dev = np.inf, 0, 0, 0.0
        for seed in range(1, 6):
            for shots in shot_levels:
                rows, _ = rcr.run_random_configuration_recovery(str(path), shots=shots, seed=seed, fci_energy=e_min, **SETTINGS)
                for r in rows:
                    n_rows += 1
                    worst = min(worst, r["E"] - e_min)
                    if r["SDs_final"] == dim:
                        full_rows += 1
                        full_dev = max(full_dev, abs(r["E"] - e_min))
        report(f"3 {name} variational", worst > -1e-9,
               f"{n_rows} rows (5 seeds x {len(shot_levels)} shot levels x 6 iterations): min(E - E_FCI) = {worst:.3e} Ha")
        report(f"3 {name} full product space", full_rows > 0 and full_dev < 1e-8,
               f"{full_rows} of those rows diagonalize all {dim} determinants: max |E - E_FCI| = {full_dev:.2e} Ha")
        rows, _ = rcr.run_random_configuration_recovery(str(path), shots=saturating, seed=11, fci_energy=e_min, **SETTINGS)
        dev = max(abs(r["E"] - e_min) for r in rows)
        report(f"3 {name} every configuration sampled", rows[0]["SDs_valid"] == dim and dev < 1e-8,
               f"{saturating} shots: SDs_valid {rows[0]['SDs_valid']} of {dim}; every iteration max |E - E_FCI| = {dev:.2e} Ha")


def check_4_n2_few_shots():
    print("\n== 4. N2 (10e,10o), few shots ==")
    with tempfile.TemporaryDirectory() as scratch:
        for system, path in N2.items():
            for shots in (10, 30, 100, 300):
                csvs = []
                for attempt in (1, 2):
                    out = Path(scratch) / f"{system}_{shots}_{attempt}.csv"
                    cmd = [sys.executable, str(REPO / "random_cr_sqd.py"), str(path), "--shots", str(shots), "--seed", str(N2_SEEDS[system]),
                           "--cr_iterations", "5", "--ref_orbitals", "0,1,2,3,4", "--davidson_tol", "1e-08",
                           "--davidson_max_cycle", "1000", "--output", str(out)]
                    done = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
                    if done.returncode != 0:
                        report(f"4 N2 {system} {shots} shots runs", False, done.stderr[-2000:])
                        break
                    csvs.append(pd.read_csv(out).drop(columns=["seconds"]))
                else:
                    report(f"4 N2 {system} {shots} shots same rows twice", csvs[0].equals(csvs[1]),
                           f"{len(csvs[0])} rows, {csvs[0].shape[1]} columns compared (all but seconds); dims "
                           f"{csvs[0]['SDs_final'].tolist()}")
                rows, strings = rcr.run_random_configuration_recovery(str(path), shots=shots, seed=N2_SEEDS[system], fci_energy=None,
                                                                      keep_strings=True, **SETTINGS)
                devs = []
                for strs_a, strs_b, e in strings:
                    e_pyci, n = pyci_energy_in_product_space(path, strs_a, strs_b, (5, 5))
                    devs.append(abs(e - e_pyci))
                report(f"4 N2 {system} {shots} shots solve converges", max(devs) < 1e-7,
                       f"lowest of 8 roots, 1000 iterations, every iteration converged (else the script raises); "
                       f"max |E_pyscf - E_pyci| over the 6 iterations = {max(devs):.1e} Ha; <S^2> {[round(r['S2'], 3) for r in rows]}")


if __name__ == "__main__":
    import qiskit_addon_sqd
    import importlib.metadata as md
    print(f"random_cr_sqd.py: {REPO / 'random_cr_sqd.py'}; qiskit-addon-sqd {md.version('qiskit-addon-sqd')} at {Path(qiskit_addon_sqd.__file__).parent}")
    print(f"settings of the loop runs: {SETTINGS}")
    check_1_convention()
    check_2_particle_numbers()
    check_3_enumerable()
    check_4_n2_few_shots()
    print(f"\n{len(FAILURES)} failed check(s){': ' + ', '.join(FAILURES) if FAILURES else ''}")
    sys.exit(1 if FAILURES else 0)
