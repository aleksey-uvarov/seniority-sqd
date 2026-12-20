"""main.py --ucsf_pair_excitation_order (ucsf_pair_excitation_orders.UCSF_PAIR_EXCITATION_ORDERS).

The order a UCSF's pair rotations are applied in defines it. global_energy_lowering (the default, R0) orders a CSF's pairs by
the energy each lowers among every pool CSF (select_ia_pairs_parallel); the other orders keep the same pairs and order them by
their own key (docs/solved/2026-11-16_order_of_pair_excitations_in_ucsfs.md). Pinned here:
- the default adds nothing to the UCSF cache key, and every other order (and seed) has its own;
- the PyCI couplings equal the Python Slater-Condon elements;
- global_energy_lowering_from_secular_equation reproduces R0's order and its lowerings (the bordered problem, solved densely);
- two_state_lowering_vs_pool_ground_state is the m = 0 term; the other orders are what they declare;
- every order keeps R0's pairs and determinant lists, and the UCSF of a permuted order equals the one built on R0's
  excitation-space basis with the (angle, generator) pairs permuted (what the psi_0 rebuild of
  two_state_lowering_vs_angle_reference does);
- three_state_lowering_vs_own_csf_and_angle_reference is the lowest eigenvalue on span{psi, Phi_b, x} (generalized problem,
  Python elements; a psi overlapping Phi_b or x, psi = Phi_0 as the runs build it, psi inside span{Phi_b, x}); its ties take
  the two-dimensional subspace order; its couplings share one phase convention, and so do the psi_0 rebuild's inputs.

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
STATIC = [o for o in orders.UCSF_PAIR_EXCITATION_ORDERS if o not in (DEFAULT, *orders.ORDERS_NEEDING_ANGLE_REFERENCE)]
THREE_STATE = "three_state_lowering_vs_own_csf_and_angle_reference"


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


def _selection(h6, order, orbene=None, psi_ref=None):
    return main.compute_pair_selection(h6["list_CSF"], h6["list_SOMO_DMO"], 0, h6["norb"] - 1, h6["Enuc"], h6["obt"], h6["tbt"],
                                       h6["orbene"] if orbene is None else orbene, 0.0, 1, excluded_mo=[],
                                       pair_amplitude_source="mp2", ucsf_pair_excitation_order=order,
                                       ucsf_pair_excitation_order_seed=SEEDED.get(order), fcidump_path=h6["path"],
                                       nelec=h6["nelec"], psi_ref=psi_ref)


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


def test_fermi_order_runs_where_the_orbital_energies_do_not_ascend(h6):
    """A distance in orbital index: the order of every CSF's pairs is the same whatever the orbital energies (the refusal outside
    the HF frame was removed on 2026-11-19, by the owner's word)."""
    ordered = _selection(h6, "fermi_level_distance")
    reversed_frame = _selection(h6, "fermi_level_distance", orbene=np.asarray(h6["orbene"])[::-1].copy())
    assert [_key(pairs) for pairs in reversed_frame["list_list_ia"]] == [_key(pairs) for pairs in ordered["list_list_ia"]]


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


# --------------------------------------------------------------------------------------------------------------------------
# three_state_lowering_vs_own_csf_and_angle_reference: lambda_min(span{psi, Phi_b}) - lambda_min(span{psi, Phi_b, x}), ties by
# two_state_lowering_vs_own_csf; brute force = the generalized eigenproblem on the span with Helm_between_CSFs elements
# (Python Slater-Condon, interleaved convention), independent of the PyCI path the order uses
# --------------------------------------------------------------------------------------------------------------------------

def _combined_state(states, coefficients):
    """sum_k c_k state_k as one utilcsf state (the states' determinants are disjoint)."""
    onvecs, decimals, values = [], [], []
    for state, c in zip(states, coefficients):
        onvecs += list(state[0]); decimals += list(state[1]); values += list(c * np.asarray(state[2], dtype=float))
    values = np.array(values)
    return [onvecs, decimals, values / np.linalg.norm(values)]


def _overlap(a, b):
    other = {int(k): c for k, c in zip(b[1], b[2])}
    return sum(c * other.get(int(k), 0.0) for k, c in zip(a[1], a[2]))


def _lowest_on_span(H, S):
    """Lowest eigenvalue of H on the span of possibly dependent vectors (canonical orthogonalization)."""
    s, U = np.linalg.eigh(S)
    X = U[:, s > 1e-10] / np.sqrt(s[s > 1e-10])
    return np.linalg.eigvalsh(X.T @ H @ X)[0]


def _span_lowering(h6, reference_states, x):
    """lambda_min(span reference_states) - lambda_min(span reference_states + [x]) from Helm_between_CSFs elements."""
    states = list(reference_states) + [x]
    H = np.array([[u.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], a, b) for b in states] for a in states])
    S = np.array([[_overlap(a, b) for b in states] for a in states])
    return _lowest_on_span(H[:-1, :-1], S[:-1, :-1]) - _lowest_on_span(H, S)


@pytest.fixture(scope="module")
def pair_excited_csfs(h6, selections):
    return pairs_with_pair_excited_csfs(h6["list_CSF"], [[list(p)] for p in selections[DEFAULT]["sorted_ia"]], 0, h6["norb"] - 1)


@pytest.fixture(scope="module")
def three_state_references(h6, pair_excited_csfs):
    """psi_ref as the runs build it (the seniority-0 reference: the closed-shell CSF Phi_0 of the pool), a psi overlapping
    several CSFs and pair-excited CSFs, and a psi inside span{Phi_b, x} of one pair."""
    import per_csf_thetas
    _, extras = pair_excited_csfs
    closed_shell, _ = per_csf_thetas.build_seniority_reference_state(
        n_spatialmo=h6["norb"], nelec=h6["nelec"], actmo_start=0, actmo_end=h6["norb"] - 1, seniority=0, Enuc=h6["Enuc"],
        obt=h6["obt"], tbt=h6["tbt"], nparal=1, verbose=False)
    rng = np.random.default_rng(7)
    csfs = list(rng.choice(len(h6["list_CSF"]), 5, replace=False))
    excited = [extras[k][0][0] for k in rng.choice(len(h6["list_CSF"]), 8, replace=False) if extras[k]]
    overlapping = _combined_state([h6["list_CSF"][k] for k in csfs] + excited, rng.uniform(-1, 1, len(csfs) + len(excited)))
    k_in = next(k for k in range(len(extras)) if len(extras[k]) >= 2)
    in_plane = _combined_state([h6["list_CSF"][k_in], extras[k_in][0][0]], [0.6, -0.8])
    return {"closed-shell reference": closed_shell, "overlapping": overlapping, "inside span{Phi_b, x}": in_plane,
            "k_in": k_in}


@pytest.fixture(scope="module")
def three_state_selections(h6, three_state_references):
    return {name: _selection(h6, THREE_STATE, psi_ref=psi) for name, psi in three_state_references.items() if name != "k_in"}


def test_three_state_lowering_is_the_lowest_eigenvalue_on_the_span(h6, pair_excited_csfs, three_state_references,
                                                                    three_state_selections):
    _, extras = pair_excited_csfs
    for name, selection in three_state_selections.items():
        psi = three_state_references[name]
        keys = selection["pair_order_record"]["pair_keys"]
        exact = [[_span_lowering(h6, [psi, h6["list_CSF"][k]], x[0]) for x in xs] for k, xs in enumerate(extras)]
        assert max(abs(-key - e) for ks, es in zip(keys, exact) for key, e in zip(ks, es)) < 1e-12, name
        assert all(key <= 0.0 for ks in keys for key in ks)
    psi = three_state_references["closed-shell reference"]
    assert max(abs(_overlap(psi, c)) for c in h6["list_CSF"]) == pytest.approx(1.0)       # psi_ref is the pool's Phi_0
    overlapping = three_state_references["overlapping"]
    assert sum(abs(_overlap(overlapping, x[0])) > 1e-3 for xs in extras for x in xs) >= 3
    k_in = three_state_references["k_in"]
    assert three_state_selections["inside span{Phi_b, x}"]["pair_order_record"]["pair_keys"][k_in][0] == 0.0


def test_three_state_ties_follow_the_own_csf_order(h6, selections, three_state_selections):
    """With psi_ref the closed-shell CSF most labels are out of its reach: every pair ties and the label takes the
    two-dimensional subspace order; the other labels are sorted by their three-state lowering."""
    selection = three_state_selections["closed-shell reference"]
    record = selection["pair_order_record"]
    own_order = selections["two_state_lowering_vs_own_csf"]["list_list_ia"]
    tied = untied = 0
    for k, pairs in enumerate(selection["list_list_ia"]):
        if len(pairs) < 2:
            continue
        keys = np.asarray(record["pair_keys"][k])
        if np.ptp(keys) <= 1e-10:
            assert _key(pairs) == _key(own_order[k])
            tied += 1
        else:
            kept = set(_key(pairs))
            pool = [((int(i), int(a)),) for i, a in selection["sorted_ia"] if ((int(i), int(a)),) in kept]
            by_pair = dict(zip(pool, keys))
            values = [by_pair[g] for g in _key(pairs)]
            assert all(b - a > -1e-10 for a, b in zip(values, values[1:]))
            untied += 1
    assert tied > 0 and untied > 0
    pairs = [[[0, 5]], [[1, 5]], [[0, 6]]]
    assert orders.order_by_improvement_then_tie_break(pairs, [0.0, 0.0, -1.0], [-0.1, -0.3, 0.0]) == [[[0, 6]], [[1, 5]], [[0, 5]]]


def test_three_state_couplings_share_one_phase_convention(h6, pair_excited_csfs, three_state_references,
                                                         three_state_selections):
    """The stored <Phi_b|H|x> carry the sign of the Helm element between the same vectors; that sign moves the eigenvalue
    (unlike in the two-state forms), and flipping x everywhere does not."""
    pairs, extras = pair_excited_csfs
    stored = three_state_selections["overlapping"]["pair_order_record"]["own_csf_couplings_by_pair"]
    psi = three_state_references["overlapping"]
    rows = []
    for k, (groups, xs) in enumerate(zip(pairs, extras)):
        phi = h6["list_CSF"][k]
        for group, x in zip(groups, xs):
            v = u.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], phi, x[0])
            assert stored[k][(int(group[0][0]), int(group[0][1]))] == pytest.approx(v, abs=1e-12)
            rows.append([u.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], phi, phi),
                         u.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], x[0], x[0]),
                         u.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], psi, phi),
                         u.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], psi, x[0]), v, _overlap(psi, phi),
                         _overlap(psi, x[0])])
    e_b, eps, h_b, h_x, v, s_b, s_x = np.array(rows).T
    e_psi = u.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], psi, psi)
    right = orders.three_state_lowerings(e_psi, e_b, eps, h_b, h_x, v, s_b, s_x)
    assert np.abs(orders.three_state_lowerings(e_psi, e_b, eps, h_b, -h_x, -v, s_b, -s_x) - right).max() < 1e-14
    assert np.abs(orders.three_state_lowerings(e_psi, e_b, eps, h_b, h_x, -v, s_b, s_x) - right).max() > 1e-3


def test_three_state_rebuild_orders_against_psi0_with_one_phase_convention(h6, three_state_references, tmp_path):
    """The psi_0 rebuild: every input (the angle rows' energies and couplings to psi_0 through the residual, the stored
    <Phi_b|H|x>) equals the Helm element between explicit vectors, and the stored rebuild orders are the brute-force ones."""
    import pickle
    import pyci
    import per_csf_thetas
    import psi0_referenced_angles as rebuild
    from utilcsf import occupation_decimals
    from utils_sample_reallocation_optimized import InterleavedDeterminantVector, _spinorb_to_ab, pyci_to_interleaved_phase
    selection = _selection(h6, THREE_STATE, psi_ref=three_state_references["closed-shell reference"])
    seniority = [int((np.asarray(c[0][0])[0::2] != np.asarray(c[0][0])[1::2]).sum()) for c in selection["list_CSF"]]
    # round 1 of a seed-{0} run: the seniority-0 UCSF's support diagonalized
    bag_occupations = np.unique(np.array([o for c in selection["pair_ex_space"][seniority.index(0)] for o in c[0]],
                                         dtype=float), axis=0)
    ham = pyci.hamiltonian(h6["path"]); wfn = pyci.fullci_wfn(ham.nbasis, 3, 3)
    for occupation in bag_occupations:
        wfn.add_det(list(_spinorb_to_ab(occupation)))
    energies, vectors = pyci.sparse_op(ham, wfn).solve(n=1, tol=1e-12)
    E0, psi0 = float(energies[0]), vectors[0]
    decimals = [int(d) for d in occupation_decimals(bag_occupations)]
    psi0_state = [list(bag_occupations), decimals, pyci_to_interleaved_phase(bag_occupations) * psi0]
    assert u.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], psi0_state, psi0_state) == pytest.approx(E0, abs=1e-10)
    bag = [[[o], [d], np.array([1.0])] for o, d in zip(bag_occupations, decimals)]
    uids = [f"ucsf_{k}" for k in range(len(selection["list_CSF"]))]
    candidates = [k for k, s in enumerate(seniority) if s in (2, 4)]
    builder = rebuild.Psi0ReferencedUcsfBuilder(
        pair_selection=selection, uids=uids, Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"], n_spatialmo=h6["norb"],
        nelec=h6["nelec"], actmo_start=0, actmo_end=h6["norb"] - 1, fcidump_path=h6["path"], cache_dir=str(tmp_path),
        verbose=False, donors_from_rebuilt_candidates=True, reorder_pairs_by_three_state_lowering_against_psi0=True)
    # the angle rows the rebuild orders by, through the residual as __call__ computes them
    requests = builder._coupling_requests(candidates)
    needed = builder._needed_occupations(requests, (0,))
    residual = InterleavedDeterminantVector.from_pyci(
        needed, rebuild.pyci_residual_on_determinants(needed, bag_occupations, psi0, h6["path"], h6["nelec"]))
    _, _, rows = per_csf_thetas.compute_per_csf_thetas(
        list_CSF=[selection["list_CSF"][k] for k in candidates], list_list_ia=[selection["list_list_ia"][k] for k in candidates],
        psi_ref=None, ref_info={"ref_sen": 0, "ref_ncsf": 0, "ref_ndets": len(decimals), "E_ref": E0,
                                "reference_seniorities": (0,)},
        Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"], n_spatialmo=h6["norb"], nelec=h6["nelec"], actmo_start=0,
        actmo_end=h6["norb"] - 1, pool_lookup=builder.pool_lookup, nparal=1, verbose=False, reference_residual=residual,
        donors_from_these_csfs=True, want_rows=True)
    helm = lambda a, b: u.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], a, b)
    own = selection["pair_order_record"]["own_csf_couplings_by_pair"]
    start, expected, reordered = 0, [], 0
    for k in candidates:
        phi, groups = selection["list_CSF"][k], selection["list_list_ia"][k]
        lowerings, tie_break = [], []
        for row, group in zip(rows[start:start + len(groups)], groups):
            x = per_csf_thetas.csf_pair_excitation(phi, int(group[0][0]), int(group[0][1]))
            assert row[9] == pytest.approx(helm(phi, phi), abs=1e-10) and row[10] == pytest.approx(helm(x, x), abs=1e-10)
            assert row[11] == pytest.approx(helm(psi0_state, phi), abs=1e-12)
            assert row[12] == pytest.approx(helm(psi0_state, x), abs=1e-12)
            assert own[k][(int(group[0][0]), int(group[0][1]))] == pytest.approx(helm(phi, x), abs=1e-12)
            lowerings.append(_span_lowering(h6, [psi0_state, phi], x))
            tie_break.append(_span_lowering(h6, [phi], x))
        start += len(groups)
        tagged = [(list(map(list, g)), j) for j, g in enumerate(groups)]
        order = [j for _, j in orders.order_by_improvement_then_tie_break(tagged, list(-np.array(lowerings)),
                                                                         list(-np.array(tie_break)))]
        expected.append(order)
        reordered += order != list(range(len(groups)))
    builder([uids[k] for k in candidates], bag, E0, psi0)
    stored = [pickle.load(open(p, "rb")) for p in (tmp_path / "psi0_referenced_ucsfs").glob("*.pkl")]
    assert len(stored) == 1 and stored[0]["orders"] == expected
    assert reordered > 0
    with pytest.raises(ValueError, match="signed"):
        rebuild.Psi0ReferencedUcsfBuilder(
            pair_selection=_selection(h6, "diagonal_energy_gap"), uids=uids, Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"],
            n_spatialmo=h6["norb"], nelec=h6["nelec"], actmo_start=0, actmo_end=h6["norb"] - 1, fcidump_path=h6["path"],
            reorder_pairs_by_three_state_lowering_against_psi0=True)


def test_three_state_order_keeps_the_pairs_and_the_determinant_lists(selections, three_state_selections):
    reference, selection = selections[DEFAULT], three_state_selections["overlapping"]
    for a, b, ea, eb in zip(_key(selection["list_list_ia"]), _key(reference["list_list_ia"]), selection["pair_ex_space"],
                            reference["pair_ex_space"]):
        assert sorted(a) == sorted(b)
        assert sorted(tuple(int(k) for k in c[1]) for c in ea) == sorted(tuple(int(k) for k in c[1]) for c in eb)


def test_arguments_are_validated():
    parser = main.make_parser()
    base = ["x", "0", "9", "0", "9", "--ucsf_pair_excitation_order"]
    with pytest.raises(ValueError, match="seed"):
        main.validate_arguments(parser.parse_args(base + ["uniform_random"]))
    with pytest.raises(ValueError, match="seed"):
        main.validate_arguments(parser.parse_args(base + ["diagonal_energy_gap", "--ucsf_pair_excitation_order_seed", "1"]))
    with pytest.raises(ValueError, match="en-csf"):
        main.validate_arguments(parser.parse_args(base + ["two_state_lowering_vs_angle_reference"]))
    with pytest.raises(ValueError, match="en-csf"):
        main.validate_arguments(parser.parse_args(base + [THREE_STATE]))
    with pytest.raises(ValueError, match="--avo"):
        main.validate_arguments(parser.parse_args(base + ["diagonal_energy_gap", "--avo"]))
    main.validate_arguments(parser.parse_args(base + ["uniform_random", "--ucsf_pair_excitation_order_seed", "1"]))
