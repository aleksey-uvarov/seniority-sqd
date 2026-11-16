"""main.py --ucsf_pair_excitation_order (ucsf_pair_excitation_orders.UCSF_PAIR_EXCITATION_ORDERS).

The order a UCSF's pair rotations are applied in defines it. global_energy_lowering (the default, R0) orders a CSF's pairs by
the energy each lowers among every pool CSF (select_ia_pairs_parallel); the other orders keep the same pairs and order them by
their own key (docs/handoff_2026-11-15_cheap_pair_excitation_orders.md). Pinned here:
- the default adds nothing to the UCSF cache key, and every other order (and seed) has its own;
- the PyCI couplings equal the Python Slater-Condon elements;
- global_energy_lowering_from_secular_equation reproduces R0's order and its lowerings (the bordered problem, solved densely);
- two_state_lowering_vs_pool_ground_state is the m = 0 term; the other orders are what they declare;
- every order keeps R0's pairs and determinant lists, and the UCSF of a permuted order equals the one built on R0's
  excitation-space basis with the (angle, generator) pairs permuted (what the psi_0 rebuild of
  two_state_lowering_vs_angle_reference does).

Fixture: H6/STO-3G at 2.0 A (32 CSFs of seniority 0-6, one per occupation pattern), MP2 pair pool; every pair lies inside the
CSF window, so the default keeps every pair with excited CSFs.
"""
import os
import sys

import numpy as np
import pytest
import scipy.sparse as sp
from pyscf import ao2mo, gto, scf, tools

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import main  # noqa: E402
import ucsf_pair_excitation_orders as orders  # noqa: E402
import utilcsf as u  # noqa: E402
from csf_ucsf_cache import csf_cache_key, ucsf_cache_key  # noqa: E402
from select_ia_pairs_parallel import pairs_with_pair_excited_csfs  # noqa: E402

DEFAULT = "global_energy_lowering"
SEEDED = {"uniform_random": 3}
STATIC = [o for o in orders.UCSF_PAIR_EXCITATION_ORDERS if o not in (DEFAULT, "two_state_lowering_vs_angle_reference")]


@pytest.fixture(scope="module")
def h6(tmp_path_factory):
    mol = gto.M(atom="; ".join(f"H 0 0 {2.0 * k}" for k in range(6)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    path = str(tmp_path_factory.mktemp("h6") / "h6")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff),
                                 mf.mo_coeff.shape[1], mol.nelectron, nuc=mf.energy_nuc(), ms=0)
    np.save(path + "_mo_energy.npy", mf.mo_energy)
    _, Enuc, obt, tbt, orbene, nelec, obt_spatial = main.load_molecular_data(
        path, mo_energy_file=path + "_mo_energy.npy", orbene_source="sidecar")
    norb = obt_spatial.shape[0]
    list_CSF, list_SOMO_DMO = main.CSFs(norb, nelec, 0, norb - 1, 6, l_pair_ex=False, l_single_spin_coupling=True)
    return dict(path=path, Enuc=Enuc, obt=obt, tbt=tbt, orbene=orbene, nelec=nelec, norb=norb, list_CSF=list_CSF,
                list_SOMO_DMO=list_SOMO_DMO)


def _selection(h6, order, orbene=None):
    return main.compute_pair_selection(h6["list_CSF"], h6["list_SOMO_DMO"], 0, h6["norb"] - 1, h6["Enuc"], h6["obt"], h6["tbt"],
                                       h6["orbene"] if orbene is None else orbene, 0.0, 1, excluded_mo=[],
                                       pair_amplitude_source="mp2", ucsf_pair_excitation_order=order,
                                       ucsf_pair_excitation_order_seed=SEEDED.get(order), fcidump_path=h6["path"],
                                       nelec=h6["nelec"])


@pytest.fixture(scope="module")
def selections(h6):
    return {order: _selection(h6, order) for order in [DEFAULT] + STATIC}


def _helm_pool(h6):
    H = u.construct_Hmat_CSFs(h6["list_CSF"], h6["Enuc"], h6["obt"], h6["tbt"])
    return np.asarray(H.toarray() if hasattr(H, "toarray") else H)


def _key(pairs):
    return [tuple(map(tuple, g)) for g in pairs]


def test_default_and_orders_cache_keys():
    _, csf_fields = csf_cache_key("fingerprint", 10, 14, 0, 13, None, 8, mol_stem="mol")
    common = dict(csf_fields=csf_fields, orbene_source="sidecar", mo_energy_fingerprint=None, lowest_mo_ucsf=0,
                  highest_mo_ucsf=13, mp2_ampld_thrsh=0.0, avo=False, mol_stem="mol", pair_amplitude_source="en-csf",
                  theta_ref_seniority=0, csf_span_weight_threshold=1e-12)
    default = ucsf_cache_key(**common)
    assert ucsf_cache_key(**common, ucsf_pair_excitation_order=DEFAULT) == default
    assert "ucsf_pair_excitation_order" not in default[1]
    keys = {(o, s) for o in orders.UCSF_PAIR_EXCITATION_ORDERS for s in ((1, 2) if o == "uniform_random" else (None,))}
    names = {ucsf_cache_key(**common, ucsf_pair_excitation_order=o, ucsf_pair_excitation_order_seed=s)[0] for o, s in keys}
    assert len(names) == len(keys)


def test_pyci_couplings_equal_python_elements(h6):
    pool, diagonal = orders.state_couplings(h6["list_CSF"], h6["list_CSF"], h6["path"], h6["nelec"], max_row_determinants=7)
    expected = _helm_pool(h6) - h6["Enuc"] * np.eye(len(h6["list_CSF"]))
    assert np.abs(pool.toarray() - expected).max() < 1e-12
    assert np.abs(diagonal - np.diag(expected)).max() < 1e-12


def test_secular_equation_reproduces_r0(h6, selections):
    """Same order as R0 in every CSF, and each lowering equals the dense bordered problem's."""
    assert (_key(selections["global_energy_lowering_from_secular_equation"]["list_list_ia"])
            == _key(selections[DEFAULT]["list_list_ia"]))
    record = selections["global_energy_lowering_from_secular_equation"]["pair_order_record"]
    H = _helm_pool(h6)
    e0 = np.linalg.eigvalsh(H)[0]
    pairs, extras = pairs_with_pair_excited_csfs(h6["list_CSF"], [[list(p)] for p in selections[DEFAULT]["sorted_ia"]], 0,
                                                 h6["norb"] - 1)
    worst = 0.0
    for k, xs in enumerate(extras):
        for j, x in enumerate(xs):
            h = np.array([u.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], c, x[0]) for c in h6["list_CSF"]])
            border = np.zeros((len(h) + 1,) * 2)
            border[:-1, :-1], border[-1, :-1], border[:-1, -1] = H, h, h
            border[-1, -1] = u.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], x[0], x[0])
            worst = max(worst, abs((np.linalg.eigvalsh(border)[0] - e0) - record["pair_keys"][k][j]))
    assert worst < 1e-11


def test_secular_lowerings_match_a_dense_solve_including_tiny_and_degenerate_cases():
    rng = np.random.default_rng(1)
    n = 9
    A = rng.standard_normal((n, n))
    H = (A + A.T) / 2
    H[0, :] = H[:, 0] = H[1, :] = H[:, 1] = 0.0
    H[0, 0] = H[1, 1] = -5.0          # a degenerate pair of low states
    E, X = np.linalg.eigh(H)
    hs = [rng.standard_normal(n), 1e-8 * rng.standard_normal(n), np.r_[np.zeros(2), rng.standard_normal(n - 2)]]
    eps = np.array([0.5, 2.0, -6.0])
    got = orders.secular_equation_lowerings(E, X, sp.csr_matrix(np.array(hs)), eps)
    for h, e, g in zip(hs, eps, got):
        border = np.zeros((n + 1, n + 1))
        border[:n, :n], border[n, :n], border[:n, n], border[n, n] = H, h, h, e
        exact = E[0] - np.linalg.eigvalsh(border)[0]
        assert g == pytest.approx(exact, rel=1e-9, abs=1e-15)


def test_two_state_rule_is_the_m0_term(selections):
    for keys in selections["two_state_lowering_vs_pool_ground_state"]["pair_order_record"]["pair_keys"]:
        assert np.all(np.asarray(keys) <= 0.0)
    gap, v, e0 = np.array([0.3, 0.0, -0.2]), np.array([0.1, 0.2, 0.05]), -1.0
    expected = [e0 - np.linalg.eigvalsh([[e0, x], [x, e0 + g]])[0] for g, x in zip(gap, v)]
    assert np.allclose(orders.two_state_lowerings(e0, v, e0 + gap), expected, atol=1e-14)
    # an x inside psi's span lowers nothing; s = 0 is the plain two-state form
    assert orders.generalized_two_state_lowerings(e0, np.array([e0]), np.array([e0]), np.array([1.0]))[0] == 0.0
    assert np.allclose(orders.generalized_two_state_lowerings(e0, v, e0 + gap, np.zeros(3)), expected, atol=1e-14)


@pytest.mark.parametrize("order", STATIC)
def test_orders_keep_the_pairs_and_the_determinant_lists(selections, order):
    reference, selection = selections[DEFAULT], selections[order]
    for a, b, ea, eb in zip(_key(selection["list_list_ia"]), _key(reference["list_list_ia"]), selection["pair_ex_space"],
                            reference["pair_ex_space"]):
        assert sorted(a) == sorted(b)
        assert sorted(tuple(int(k) for k in c[1]) for c in ea) == sorted(tuple(int(k) for k in c[1]) for c in eb)


def test_static_orders_are_what_they_declare(h6, selections):
    gap = selections["diagonal_energy_gap"]
    for k, pairs in enumerate(gap["list_list_ia"]):
        kept = set(_key(pairs))
        pool = [((int(i), int(a)),) for i, a in gap["sorted_ia"] if ((int(i), int(a)),) in kept]
        key = dict(zip(pool, gap["pair_order_record"]["pair_keys"][k]))
        values = [key[g] for g in _key(pairs)]
        assert all(b - a > -1e-10 for a, b in zip(values, values[1:]))
    for k, pairs in enumerate(selections["fermi_level_distance"]["list_list_ia"]):
        somo, dmo = h6["list_SOMO_DMO"][k]
        distances = orders.fermi_level_distances(pairs, dmo, 0, h6["norb"] - 1, somo) if pairs else []
        assert distances == sorted(distances)
    # a label's random order does not depend on the order its pairs come in
    assert (orders.uniform_random_order([[[1, 4]], [[0, 5]], [[2, 3]]], 3, [6, 7])
            == orders.uniform_random_order([[[2, 3]], [[1, 4]], [[0, 5]]], 3, [6, 7]))


def test_own_csf_coupling_is_the_pair_transfer_exchange_integral(h6, selections):
    """|<Phi_b|H|Phi_b^ia>| from the determinant Hamiltonian equals |(ia|ia)| for every pair of every CSF (every seniority)."""
    pairs, extras = pairs_with_pair_excited_csfs(h6["list_CSF"], [[list(p)] for p in selections[DEFAULT]["sorted_ia"]], 0,
                                                 h6["norb"] - 1)
    flat = [x[0] for xs in extras for x in xs]
    owner = np.repeat(np.arange(len(extras)), [len(xs) for xs in extras])
    couplings, _ = orders.state_couplings(flat, h6["list_CSF"], h6["path"], h6["nelec"])
    own = np.abs(couplings.toarray()[np.arange(len(flat)), owner])
    integrals = np.abs(orders.pair_transfer_couplings([g for groups in pairs for g in groups], h6["path"]))
    assert len(flat) > 50 and integrals.min() > 1e-6
    assert np.abs(own - integrals).max() < 1e-12


def test_own_csf_rule_sorts_by_its_two_state_lowering(h6, selections):
    selection = selections["two_state_lowering_vs_own_csf"]
    for k, pairs in enumerate(selection["list_list_ia"]):
        kept = set(_key(pairs))
        pool = [((int(i), int(a)),) for i, a in selection["sorted_ia"] if ((int(i), int(a)),) in kept]
        key = dict(zip(pool, selection["pair_order_record"]["pair_keys"][k]))
        values = [key[g] for g in _key(pairs)]
        assert all(v <= 0.0 for v in values)
        assert all(b - a > -1e-10 for a, b in zip(values, values[1:]))


def test_fermi_order_needs_an_energy_ordered_frame(h6):
    with pytest.raises(ValueError, match="ascend"):
        _selection(h6, "fermi_level_distance", orbene=np.asarray(h6["orbene"])[::-1].copy())


def test_permuting_generators_on_the_r0_basis_is_the_own_basis_ucsf(selections):
    """The psi_0 rebuild of two_state_lowering_vs_angle_reference keeps R0's excitation-space basis and permutes the (angle,
    generator) pairs; that equals building the excitation space in the new order."""
    reference, other = selections[DEFAULT], selections["uniform_random"]
    rng = np.random.default_rng(0)
    compared = 0
    for k in range(len(reference["list_CSF"])):
        p0, p1 = _key(reference["list_list_ia"][k]), _key(other["list_list_ia"][k])
        if p0 == p1:
            continue
        theta = {p: rng.uniform(-0.7, 0.7) for p in p0}
        order = [p0.index(p) for p in p1]

        def build(sel, pairs, genmats):
            ex = [sel["pair_ex_space"][k]]
            U = u.make_Uvec_full([pairs], [[theta[p] for p in p1]], False, [genmats], [[0, len(ex[0])]],
                                 [[sel["sym_CSF_vec"][k]]], ex, debug=False)[3][0][0]
            return dict(zip(map(int, U[1]), U[2]))
        a = build(reference, [reference["list_list_ia"][k][j] for j in order],
                  [reference["list_list_genmat"][k][j] for j in order])
        b = build(other, other["list_list_ia"][k], other["list_list_genmat"][k])
        assert a.keys() == b.keys() and max(abs(a[d] - b[d]) for d in a) < 1e-13
        compared += 1
    assert compared > 0


def test_arguments_are_validated():
    parser = main.make_parser()
    base = ["x", "0", "9", "0", "9", "--ucsf_pair_excitation_order"]
    with pytest.raises(ValueError, match="seed"):
        main.validate_arguments(parser.parse_args(base + ["uniform_random"]))
    with pytest.raises(ValueError, match="seed"):
        main.validate_arguments(parser.parse_args(base + ["diagonal_energy_gap", "--ucsf_pair_excitation_order_seed", "1"]))
    with pytest.raises(ValueError, match="en-csf"):
        main.validate_arguments(parser.parse_args(base + ["two_state_lowering_vs_angle_reference"]))
    with pytest.raises(ValueError, match="--avo"):
        main.validate_arguments(parser.parse_args(base + ["diagonal_energy_gap", "--avo"]))
    main.validate_arguments(parser.parse_args(base + ["uniform_random", "--ucsf_pair_excitation_order_seed", "1"]))
