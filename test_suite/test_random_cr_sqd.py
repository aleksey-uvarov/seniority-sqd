"""random_cr_sqd.py (the random-CR baseline): the bit and occupancy conventions it passes to qiskit-addon-sqd's
recover_configurations, particle numbers after recovery, variational energies and the FCI limit on H4, reproducible rows and a
converged product-space solve on N2 (10e,10o) (bug ledger O-44, R-38, R-52)."""
import os
import subprocess
import sys

import numpy as np
import pytest

pytest.importorskip("qiskit_addon_sqd")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import random_cr_sqd as rcr  # noqa: E402
from qiskit_addon_sqd.configuration_recovery import recover_configurations  # noqa: E402
from qiskit_addon_sqd.fermion import bitstring_matrix_to_ci_strs  # noqa: E402

REPO = os.path.join(os.path.dirname(__file__), "..")
H4 = os.path.join(REPO, "benchmark_parallelizations/bench_h4.fcidump")
N2_250 = os.path.join(REPO, "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/"
                            "n2_2_50_ccpvdz_10o10e_FCIDUMP")
H4_FCI = -2.166387448634767          # dense diagonalization of the 36-determinant space (lowest root, a singlet)
# the lowest root of any spin (soft_singlet_penalty None), which the references of these checks are
SETTINGS = dict(cr_iterations=5, carryover_threshold=None, include_reference=True, ref_orbitals=None,
                davidson_tol=1e-8, davidson_max_cycle=1000, soft_singlet_penalty=None)


def test_open_shell_reference_appends_the_specified_determinant_not_aufbau():
    rows, states = rcr.run_random_configuration_recovery(
        H4, shots=0, seed=7, fci_energy=H4_FCI, **{**SETTINGS, 'cr_iterations': 0},
        reference_determinant="aabb", diagonalize_in_the_span_of_the_configurations_only=True, keep_strings=True)
    alpha, beta, _, occupations = states[0]
    assert alpha.tolist() == [0b0011] and beta.tolist() == [0b1100]
    assert rows[0]['reference_determinant'] == 'aabb' and rows[0]['include_reference']
    assert not rows[0]['include_hf'] and rows[0]['SDs_final'] == 1
    assert np.array_equal(occupations[0], [1, 1, 0, 0])
    assert np.array_equal(occupations[1], [0, 0, 1, 1])


@pytest.mark.parametrize('reference', ['aab', 'aacb', 'aaab', '2222'])
def test_explicit_reference_rejects_wrong_length_characters_or_electron_counts(reference):
    with pytest.raises(ValueError, match='reference_determinant'):
        rcr.run_random_configuration_recovery(H4, shots=0, seed=7, fci_energy=H4_FCI,
                                              **SETTINGS, reference_determinant=reference)


def test_explicit_closed_shell_reference_replays_the_old_reference_numerically():
    old, _ = rcr.run_random_configuration_recovery(H4, shots=30, seed=7, fci_energy=H4_FCI, **SETTINGS)
    new, _ = rcr.run_random_configuration_recovery(H4, shots=30, seed=7, fci_energy=H4_FCI,
                                                **SETTINGS, reference_determinant='2200')
    for left, right in zip(old, new):
        for key in ['E', 'S2', 'SDs_final', 'SDs_recovered', 'max_delta_occ']:
            assert left[key] == right[key]


def test_rows_are_read_by_the_package_as_beta_left_alpha_right():
    norb = 5
    x = np.unique(np.random.default_rng(1).integers(0, 1 << (2 * norb), size=200, dtype=np.uint64))
    rows = rcr.ints_to_bool_matrix(x, 2 * norb)
    alpha, beta = rcr.split_spins(x, norb)
    pkg_alpha, pkg_beta = bitstring_matrix_to_ci_strs(rows, open_shell=True)
    assert np.array_equal(np.unique(alpha), np.sort(pkg_alpha))
    assert np.array_equal(np.unique(beta), np.sort(pkg_beta))
    assert np.array_equal(rcr.bool_matrix_to_ints(rows), x)


def test_occupancies_that_pin_orbitals_recover_the_pinned_alpha_and_beta_strings():
    # a solved state of one determinant (alpha in orbitals 0, 1; beta in 1, 3, 4) gives 0/1 occupancies, under which the
    # package's correction of a half with the wrong weight is deterministic: it must land on the pinned string of that spin
    norb, nelec = 5, (2, 3)
    pinned_a, pinned_b = 0b00011, 0b11010
    occ = rcr.occupancies(np.array([[1.0]]), np.array([pinned_a]), np.array([pinned_b]), norb)
    full, valid_a, valid_b = (1 << norb) - 1, 0b00101, 0b00111
    raw = [(full, full), (0, 0), (full, 0), (0, full), (full, valid_b), (valid_a, 0), (valid_a, valid_b)]
    pool_x = np.array([(b << norb) | a for a, b in raw], dtype=np.uint64)
    pool_bits = rcr.ints_to_bool_matrix(pool_x, 2 * norb)
    probs = np.full(len(raw), 1.0 / len(raw))
    out = rcr.recovered_configurations(pool_bits, probs, occ, nelec, norb, np.random.default_rng(0))
    got = set(zip(*(v.tolist() for v in rcr.split_spins(out, norb))))
    assert got == {(pinned_a, pinned_b), (pinned_a, valid_b), (valid_a, pinned_b), (valid_a, valid_b)}
    # the check can tell the layouts apart: orbital order reversed lands elsewhere
    bits, _ = recover_configurations(pool_bits, probs, (occ[0][::-1], occ[1][::-1]), *nelec, rand_seed=np.random.default_rng(0))
    assert set(zip(*(v.tolist() for v in rcr.split_spins(rcr.bool_matrix_to_ints(bits), norb)))) != got


@pytest.mark.parametrize("norb,nelec", [(10, (5, 5)), (6, (3, 2)), (6, (2, 3))])
def test_recovery_keeps_the_alpha_and_beta_electron_numbers(norb, nelec):
    rng = np.random.default_rng(3)
    pool_x = np.unique(rng.integers(0, 1 << (2 * norb), size=3000, dtype=np.uint64))
    pool_bits = rcr.ints_to_bool_matrix(pool_x, 2 * norb)
    probs = np.full(len(pool_x), 1.0 / len(pool_x))
    occ = (np.minimum(rng.dirichlet(np.ones(norb)) * nelec[0], 1.0), np.minimum(rng.dirichlet(np.ones(norb)) * nelec[1], 1.0))
    bits, _ = recover_configurations(pool_bits, probs, occ, *nelec, rand_seed=rng)
    a, b = rcr.split_spins(rcr.bool_matrix_to_ints(bits), norb)
    assert (rcr.popcount(a) == nelec[0]).all() and (rcr.popcount(b) == nelec[1]).all()
    # the script's own step checks the same and returns distinct configurations
    x = rcr.recovered_configurations(pool_bits, probs, occ, nelec, norb, rng)
    assert len(np.unique(x)) == len(x)


@pytest.mark.parametrize("shots", [2, 10, 50])
def test_h4_every_iteration_is_variational_and_the_full_space_gives_fci(shots):
    for seed in (1, 2, 3):
        rows, _ = rcr.run_random_configuration_recovery(H4, shots=shots, seed=seed, fci_energy=H4_FCI, **SETTINGS)
        assert len(rows) == 6 and [r["iteration"] for r in rows] == list(range(6))
        for r in rows:
            assert r["E"] >= H4_FCI - 1e-9
            if r["SDs_final"] == 36:
                assert abs(r["E"] - H4_FCI) < 1e-8


def test_h4_every_configuration_sampled_gives_fci_at_every_iteration():
    rows, _ = rcr.run_random_configuration_recovery(H4, shots=5000, seed=11, fci_energy=H4_FCI, **SETTINGS)
    assert rows[0]["SDs_valid"] == 36
    assert max(abs(r["E"] - H4_FCI) for r in rows) < 1e-8


@pytest.mark.skipif(not os.path.exists(N2_250), reason="N2 FCIDUMP not on disk")
def test_n2_few_shots_same_seed_same_rows_and_the_solve_matches_pyci(tmp_path):
    import pandas as pd
    import pyci
    tables = []
    for attempt in (1, 2):
        out = tmp_path / f"run{attempt}.csv"
        subprocess.run([sys.executable, os.path.join(REPO, "random_cr_sqd.py"), N2_250, "--shots", "30", "--seed", "2036838584",
                        "--cr_iterations", "5", "--ref_orbitals", "0,1,2,3,4", "--davidson_tol", "1e-08",
                        "--davidson_max_cycle", "1000", "--output", str(out)], cwd=REPO, check=True, capture_output=True)
        tables.append(pd.read_csv(out).drop(columns=["seconds"]))
    assert len(tables[0]) == 6 and tables[0].equals(tables[1])
    _, strings = rcr.run_random_configuration_recovery(N2_250, shots=30, seed=2036838584, fci_energy=None, keep_strings=True, **SETTINGS)
    ham = pyci.hamiltonian(N2_250)
    for strs_a, strs_b, e in strings:
        wfn = pyci.fullci_wfn(ham.nbasis, 5, 5)
        for a in strs_a:
            for b in strs_b:
                wfn.add_det(np.array([[int(a)], [int(b)]], dtype=np.uint64))
        e_pyci, _ = pyci.sparse_op(ham, wfn).solve(n=1, tol=1e-12)
        assert abs(e - e_pyci[0]) < 1e-7


# --pool_alpha_and_beta_strings (the published U x U product space; TASK.md step 5)

def test_pooling_is_off_unless_asked_and_off_gives_the_unpooled_rows():
    rows_default, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=H4_FCI, **SETTINGS)
    rows_off, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=H4_FCI, pool_alpha_and_beta_strings=False,
                                                        **SETTINGS)
    strip = lambda rows: [{k: v for k, v in r.items() if k != "seconds"} for r in rows]      # noqa: E731
    assert strip(rows_default) == strip(rows_off)
    assert "pool_alpha_and_beta_strings" not in rows_off[0]


@pytest.mark.skipif(not os.path.exists(N2_250), reason="N2 FCIDUMP not on disk")
def test_pooled_iteration_0_diagonalizes_u_times_u_and_is_not_higher():
    kwargs = dict(shots=100, seed=2036838584, fci_energy=None, keep_strings=True, **SETTINGS)
    rows_ab, strings_ab = rcr.run_random_configuration_recovery(N2_250, **kwargs)
    rows_uu, strings_uu = rcr.run_random_configuration_recovery(N2_250, pool_alpha_and_beta_strings=True, **kwargs)
    strs_a, strs_b, e_ab = strings_ab[0]
    pooled_a, pooled_b, e_uu = strings_uu[0]
    union = np.union1d(strs_a, strs_b)
    assert np.array_equal(pooled_a, union) and np.array_equal(pooled_b, union)
    assert rows_uu[0]["SDs_final"] == len(union) ** 2 and rows_uu[0]["pool_alpha_and_beta_strings"] is True
    assert e_uu <= e_ab + 1e-9                       # same draws, U x U contains A x B
    for a, b, _ in strings_uu:                       # every iteration: one set for both spins
        assert np.array_equal(a, b)


def test_pooled_h4_every_configuration_sampled_gives_fci():
    rows, _ = rcr.run_random_configuration_recovery(H4, shots=5000, seed=11, fci_energy=H4_FCI, pool_alpha_and_beta_strings=True,
                                                    **SETTINGS)
    assert max(abs(r["E"] - H4_FCI) for r in rows) < 1e-8
    for shots in (2, 10, 50):
        rows, _ = rcr.run_random_configuration_recovery(H4, shots=shots, seed=1, fci_energy=H4_FCI, pool_alpha_and_beta_strings=True,
                                                        **SETTINGS)
        assert all(r["E"] >= H4_FCI - 1e-9 for r in rows)


# --diagonalize_in_the_span_of_the_configurations_only (2026-11-25): each iteration in the span of its configurations, no product of strings

def _dense_span(fcidump, conf_a, conf_b):
    """Lowest root and its occupancies of H in the span of the determinants |conf_a[i], conf_b[i]>, by dense diagonalization in
    pyscf's convention (contract_2e on the product grid of their strings, restricted to the span): independent of PyCI."""
    import pyscf.ao2mo
    import pyscf.tools.fcidump
    from pyscf.fci import direct_spin1, selected_ci
    data = pyscf.tools.fcidump.read(fcidump)
    norb, nelec = data["NORB"], (data["NELEC"] // 2, data["NELEC"] // 2)
    eri = pyscf.ao2mo.restore(1, data["H2"], norb)
    strs_a, strs_b = np.unique(conf_a), np.unique(conf_b)
    flat = np.searchsorted(strs_a, conf_a) * len(strs_b) + np.searchsorted(strs_b, conf_b)
    cs = (strs_a, strs_b)
    h2e = direct_spin1.absorb_h1e(data["H1"], eri, norb, nelec, 0.5)
    link = selected_ci._all_linkstr_index(cs, norb, nelec)
    ham = np.empty((len(flat), len(flat)))
    for j, f in enumerate(flat):
        unit = np.zeros(len(strs_a) * len(strs_b))
        unit[f] = 1.0
        ham[:, j] = np.asarray(selected_ci.contract_2e(h2e, selected_ci._as_SCIvector(unit.reshape(len(strs_a), -1), cs), norb, nelec,
                                                       link)).ravel()[flat]
    w, v = np.linalg.eigh(ham)
    weight = v[:, 0] ** 2
    occ = (weight @ ((conf_a[:, None] >> np.arange(norb)) & 1), weight @ ((conf_b[:, None] >> np.arange(norb)) & 1))
    return w[0] + data["ECORE"], occ


def test_span_option_off_gives_the_default_rows_and_is_refused_with_pooling_or_a_carryover():
    strip = lambda rows: [{k: v for k, v in r.items() if k != "seconds"} for r in rows]      # noqa: E731
    rows_default, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=H4_FCI, **SETTINGS)
    rows_off, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=H4_FCI,
                                                        diagonalize_in_the_span_of_the_configurations_only=False, **SETTINGS)
    assert strip(rows_default) == strip(rows_off) and "diagonalize_in_the_span_of_the_configurations_only" not in rows_off[0]
    with pytest.raises(ValueError, match="exclude each other"):
        rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=H4_FCI, pool_alpha_and_beta_strings=True,
                                              diagonalize_in_the_span_of_the_configurations_only=True, **SETTINGS)
    with pytest.raises(ValueError, match="carryover"):
        rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=H4_FCI, **{**SETTINGS, "carryover_threshold": 1e-4},
                                              diagonalize_in_the_span_of_the_configurations_only=True)


@pytest.mark.parametrize("shots", [2, 10, 50, 5000])
def test_span_option_on_h4_is_variational_has_the_right_particles_and_the_dense_ground_state(shots):
    for seed in (1, 2, 3):
        rows, kept = rcr.run_random_configuration_recovery(H4, shots=shots, seed=seed, fci_energy=H4_FCI, keep_strings=True,
                                                           diagonalize_in_the_span_of_the_configurations_only=True, **SETTINGS)
        assert rows[0]["diagonalize_in_the_span_of_the_configurations_only"] is True
        for r, (conf_a, conf_b, e, occ) in zip(rows, kept):
            assert r["SDs_final"] == len(conf_a) == r["SDs_recovered"] and r["E"] == e
            assert (rcr.popcount(conf_a) == 2).all() and (rcr.popcount(conf_b) == 2).all()
            assert e >= H4_FCI - 1e-9
            e_dense, occ_dense = _dense_span(H4, conf_a, conf_b)
            assert abs(e - e_dense) < 1e-8
            assert np.allclose(occ[0], occ_dense[0], atol=1e-6) and np.allclose(occ[1], occ_dense[1], atol=1e-6)
            if len(conf_a) == 36:                    # every configuration present: FCI
                assert abs(e - H4_FCI) < 1e-8
        if shots == 5000:
            assert all(r["SDs_final"] == 36 for r in rows)


@pytest.mark.skipif(not os.path.exists(N2_250), reason="N2 FCIDUMP not on disk")
def test_span_option_on_n2_reproduces_its_rows_and_iteration_0_is_not_below_the_product(tmp_path):
    import pandas as pd
    tables = []
    for attempt in (1, 2):
        out = tmp_path / f"span{attempt}.csv"
        subprocess.run([sys.executable, os.path.join(REPO, "random_cr_sqd.py"), N2_250, "--shots", "300", "--seed", "2036838584",
                        "--cr_iterations", "5", "--carryover_threshold", "none", "--ref_orbitals", "0,1,2,3,4",
                        "--davidson_tol", "1e-08", "--davidson_max_cycle", "1000",
                        "--diagonalize_in_the_span_of_the_configurations_only", "--output", str(out)],
                       cwd=REPO, check=True, capture_output=True)
        tables.append(pd.read_csv(out).drop(columns=["seconds"]))
    assert len(tables[0]) == 6 and tables[0].equals(tables[1])
    span, kept = rcr.run_random_configuration_recovery(N2_250, shots=300, seed=2036838584, fci_energy=None, keep_strings=True,
                                                       diagonalize_in_the_span_of_the_configurations_only=True, **SETTINGS)
    product, _ = rcr.run_random_configuration_recovery(N2_250, shots=300, seed=2036838584, fci_energy=None, **SETTINGS)
    assert span[0]["SDs_recovered"] == product[0]["SDs_recovered"]            # the same draws at iteration 0
    assert span[0]["SDs_final"] <= product[0]["SDs_final"] and span[0]["E"] >= product[0]["E"] - 1e-9
    conf_a, conf_b, e, _ = kept[0]
    assert abs(e - _dense_span(N2_250, conf_a, conf_b)[0]) < 1e-8


# the CSV header, the recorded seed, the soft singlet penalty, the span's S^2

def test_rows_of_other_columns_are_not_appended_under_a_file_header(tmp_path):
    """Rows with other columns are refused, not appended under the file's header."""
    import pandas as pd
    out = tmp_path / "rows.csv"
    pooled, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=None, pool_alpha_and_beta_strings=True,
                                                      **SETTINGS)
    default, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=None, **SETTINGS)
    rcr.append_rows(str(out), pooled)
    rcr.append_rows(str(out), pooled)                          # the same columns: appended
    with pytest.raises(ValueError, match="has the columns"):
        rcr.append_rows(str(out), default)
    table = pd.read_csv(out)
    assert len(table) == 2 * len(pooled) and table["E"].notna().all()
    empty = tmp_path / "empty.csv"
    empty.touch()
    rcr.append_rows(str(empty), default)                       # an empty file gets its header
    assert list(pd.read_csv(empty).columns) == list(default[0].keys())


def test_a_run_without_a_seed_records_the_seed_that_repeats_it():
    strip = lambda rows: [{k: v for k, v in r.items() if k != "seconds"} for r in rows]      # noqa: E731
    first, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=None, fci_energy=None, **SETTINGS)
    seed = first[0]["seed"]
    assert isinstance(seed, int) and seed > 0
    again, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=seed, fci_energy=None, **SETTINGS)
    assert strip(again) == strip(first)
    given, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=None, **SETTINGS)
    assert given[0]["seed"] == 4                               # a given seed is written as given


def test_the_soft_singlet_penalty_is_on_by_default_none_or_0_is_any_spin_and_the_span_takes_it():
    strip = lambda rows: [{k: v for k, v in r.items() if k != "seconds"} for r in rows]      # noqa: E731
    settings = {k: v for k, v in SETTINGS.items() if k != "soft_singlet_penalty"}
    default, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=H4_FCI, **settings)
    given, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=H4_FCI, soft_singlet_penalty=0.2, **settings)
    assert strip(default) == strip(given)
    assert all(r["soft_singlet_penalty"] == 0.2 and r["S2"] < 1e-2 and r["E"] >= H4_FCI - 1e-9 for r in default)
    any_spin, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=H4_FCI, **SETTINGS)
    zero, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=H4_FCI, **{**SETTINGS, "soft_singlet_penalty": 0.0})
    assert strip(any_spin) == strip(zero) and "soft_singlet_penalty" not in any_spin[0]
    assert default[0]["E"] >= any_spin[0]["E"] - 1e-9         # iteration 0: the same draws, a constrained root
    span, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=None,
                                                    diagonalize_in_the_span_of_the_configurations_only=True, **settings)
    span_any, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=None,
                                                        diagonalize_in_the_span_of_the_configurations_only=True, **SETTINGS)
    assert all(r["soft_singlet_penalty"] == 0.2 for r in span) and "soft_singlet_penalty" not in span_any[0]
    assert span[0]["SDs_final"] == span_any[0]["SDs_final"] and span[0]["E"] >= span_any[0]["E"] - 1e-9


def test_the_command_line_applies_the_default_and_none_gives_the_stored_rows(tmp_path):
    import pandas as pd

    def command_line_rows(name, *extra):
        out = tmp_path / f"{name}.csv"
        subprocess.run([sys.executable, os.path.join(REPO, "random_cr_sqd.py"), H4, "--shots", "20", "--seed", "4", "--cr_iterations",
                        "5", "--davidson_tol", "1e-08", "--davidson_max_cycle", "1000", "--output", str(out), *extra],
                       cwd=REPO, check=True, capture_output=True)
        return pd.read_csv(out).drop(columns=["seconds"])

    default, none = command_line_rows("default"), command_line_rows("none", "--soft_singlet_penalty", "none")
    assert (default["soft_singlet_penalty"] == 0.2).all() and "soft_singlet_penalty" not in none
    rows, _ = rcr.run_random_configuration_recovery(H4, shots=20, seed=4, fci_energy=None, **SETTINGS)
    assert np.allclose(none["E"], [r["E"] for r in rows], rtol=0, atol=0)
    span = command_line_rows("span", "--diagonalize_in_the_span_of_the_configurations_only")
    span_none = command_line_rows("span_none", "--diagonalize_in_the_span_of_the_configurations_only", "--soft_singlet_penalty", "none")
    assert (span["soft_singlet_penalty"] == 0.2).all() and "soft_singlet_penalty" not in span_none


@pytest.mark.skipif(not os.path.exists(N2_250), reason="N2 FCIDUMP not on disk")
def test_the_span_state_embedded_in_the_product_of_its_strings_has_the_pyci_energy():
    """The span's PyCI vector, placed on the product of its strings, has PyCI's energy under PySCF's H."""
    import pyci
    from pyscf.fci import direct_spin1, selected_ci
    rows, kept = rcr.run_random_configuration_recovery(N2_250, shots=300, seed=2036838584, fci_energy=None, keep_strings=True,
                                                       diagonalize_in_the_span_of_the_configurations_only=True, **SETTINGS)
    import pyscf.ao2mo
    import pyscf.tools.fcidump
    data = pyscf.tools.fcidump.read(N2_250, verbose=0)
    norb, nelec = data["NORB"], (5, 5)
    eri = pyscf.ao2mo.restore(1, data["H2"], norb)
    ham = pyci.hamiltonian(N2_250)
    h2e = direct_spin1.absorb_h1e(data["H1"], eri, norb, nelec, 0.5)

    def pyscf_energy(grid, space):
        hc = selected_ci.contract_2e(h2e, selected_ci._as_SCIvector(grid, space), norb, nelec,
                                     selected_ci._all_linkstr_index(space, norb, nelec))
        return float(grid.ravel() @ np.asarray(hc).ravel() / (grid.ravel() @ grid.ravel())) + data["ECORE"]

    embedded = []
    for conf_a, conf_b, e, _ in kept:
        wfn = pyci.fullci_wfn(ham.nbasis, *nelec)
        for a, b in zip(conf_a, conf_b):
            wfn.add_det([int(a), int(b)])
        _, vectors = pyci.sparse_op(ham, wfn).solve(n=1, tol=1e-10)
        dets = wfn.to_det_array()
        alpha, beta = dets[:, 0, 0].astype(np.int64), dets[:, 1, 0].astype(np.int64)
        space = (np.unique(alpha), np.unique(beta))
        grid = np.zeros((len(space[0]), len(space[1])))
        grid[np.searchsorted(space[0], alpha), np.searchsorted(space[1], beta)] = vectors[0]
        assert abs(pyscf_energy(grid, space) - e) < 1e-8
        embedded.append((np.sort(np.abs(grid).ravel())[-2], grid, space, e))
    # the control: in the iteration whose state is spread the most, one sign flipped moves <H> (the check can fail)
    second, grid, space, e = max(embedded, key=lambda item: item[0])
    assert second > 0.05
    flipped = grid.copy()
    flipped[np.unravel_index(np.argsort(np.abs(grid).ravel())[-2], grid.shape)] *= -1
    assert abs(pyscf_energy(flipped, space) - e) > 1e-4
