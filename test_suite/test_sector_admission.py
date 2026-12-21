"""Sector admission: the residual H psi_0 outside the bag, the admission score, the states built at
admission, the seed given as one determinant, and the CSF-span screen.

Residuals are checked against Helm_between_SDs element by element; states built at admission against the
states rebuilt from a pool of every sector; the seed against the sector seed it replaces.
"""
import itertools
import os
from typing import Any, List

import numpy as np
import pytest
from pyscf import ao2mo, fci, gto, scf, tools
from pyscf.fci import cistring
from pyscf.tools import fcidump

import open_shell_sectors as sectors
import per_csf_thetas
import seed_reference_determinant as seed_module
import utils_sample_reallocation_optimized as sampler
from csf_span_screen import csf_span_ground_state, ucsf_diagonal_energies
from fcidump_orbene import fcidump_to_utilcsf
from psi0_referenced_angles import Psi0ReferencedUcsfBuilder
from residual_outside_bag_across_rounds import ResidualOutsideBagAcrossRounds
from sector_states_at_admission import SectorStatesAtAdmission
from utilcsf import Helm_between_SDs, obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin
from utils_sample_reallocation_optimized import make_pyci_diagonalizer, open_shell_masks


# --- Sector admission


def _chain(tmp_path_factory, n):
    mol = gto.M(atom="; ".join(f"H 0 0 {1.1 * i}" for i in range(n)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    path = str(tmp_path_factory.mktemp(f"h{n}") / f"h{n}_sector_admission")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff), norb,
                                 mol.nelectron, nuc=mf.energy_nuc(), ms=0)
    Enuc, obt_s, tbt_s, _, nelec = fcidump_to_utilcsf(tools.fcidump.read(path), mo_energy_file=None, verbose=False, source="diag_h1")
    return dict(path=path, norb=norb, nelec=nelec, Enuc=Enuc, obt=obt_phys_spatial_to_spin(obt_s), tbt=tbt_phys_spatial_to_spin(tbt_s))


@pytest.fixture(scope="module")
def h4(tmp_path_factory):
    return _chain(tmp_path_factory, 4)


@pytest.fixture(scope="module")
def h6(tmp_path_factory):
    return _chain(tmp_path_factory, 6)


def _det(norb, alpha, beta):
    occ = np.zeros(2 * norb, dtype=int)
    occ[[2 * p for p in alpha]] = 1
    occ[[2 * p + 1 for p in beta]] = 1
    return occ


def _sd(occ):
    return [[occ], [int("".join(map(str, occ)), 2)], np.array([1.0])]


def _args(system):
    return sampler.ReoptScorerArgs(Enuc=system["Enuc"], obt=system["obt"], tbt=system["tbt"], fcidump_path=system["path"],
                                   nelec=system["nelec"], diagonalize_fn=sampler.make_pyci_diagonalizer(system["path"], system["nelec"]),
                                   eigensolver_tol=1e-12)


def _helm(system, bra, ket):
    return Helm_between_SDs(system["Enuc"], system["obt"], system["tbt"], bra, ket, lrdm=False)


def test_ucsf_diagonal_energies_are_helm_elements_and_are_cached(h6, tmp_path):
    norb, n = h6["norb"], h6["nelec"] // 2
    states = [_sd(_det(norb, a, b)) for a, b in itertools.islice(itertools.product(itertools.combinations(range(norb), n), repeat=2), 30)]
    energies = ucsf_diagonal_energies(states, h6["path"], h6["nelec"], str(tmp_path))
    assert (tmp_path / "ucsf_diagonal_energies.npy").exists()
    again = ucsf_diagonal_energies(states, h6["path"], h6["nelec"], str(tmp_path))
    assert np.array_equal(energies, again)
    assert all(energy == pytest.approx(_helm(h6, state[0][0], state[0][0]), abs=1e-10) for energy, state in zip(energies, states))


def test_the_residuals_match_helm_and_a_candidate_in_the_bag_is_refused(h4):
    norb, n = h4["norb"], h4["nelec"] // 2
    dets = [_det(norb, a, b) for a, b in itertools.product(itertools.combinations(range(norb), n), repeat=2)]
    bag, support = dets[::2], dets[1::2][:6]
    args = _args(h4)
    E0, psi0 = args.diagonalize_fn([_sd(o) for o in bag], tol=1e-12)
    helm_psi0 = sampler.pyci_to_interleaved_phase(np.array(bag)) * psi0
    [residual] = sampler.ucsf_support_residuals([[support, None, None]], [_sd(o) for o in bag], psi0, h4["path"], h4["nelec"])
    expected = [sum(c * _helm(h4, d, b) for c, b in zip(helm_psi0, bag)) for d in support]
    assert np.allclose(residual, expected, atol=1e-12) and np.abs(expected).max() > 1e-3
    with pytest.raises(ValueError, match="shares a determinant with the bag"):
        sampler.ucsf_support_residuals([[support + bag[:1], None, None]], [_sd(o) for o in bag], psi0, h4["path"], h4["nelec"])


def _decimal(occ):
    return int("".join(map(str, occ)), 2)


def test_the_residual_outside_the_bag_is_the_signed_sum_over_the_bag_on_every_determinant_h_connects(h6):
    """residual_outside_bag against explicit Helm sums over every determinant of H6 outside the bag: the listed ones match,
    the others have no coupling; grouped by open-shell pattern it gives each sector's D_res; ucsf_support_residuals gives the
    same numbers for the determinants it is asked for."""
    norb, n = h6["norb"], h6["nelec"] // 2
    dets = [_det(norb, a, b) for a, b in itertools.product(itertools.combinations(range(norb), n), repeat=2)]
    bag = dets[::7]
    rest = [d for d in dets if _decimal(d) not in {_decimal(b) for b in bag}]
    args = _args(h6)
    _, psi0 = args.diagonalize_fn([_sd(o) for o in bag], tol=1e-12)
    helm_psi0 = sampler.pyci_to_interleaved_phase(np.array(bag)) * psi0
    outside = sampler.residual_outside_bag([_sd(o) for o in bag], psi0, h6["path"], h6["nelec"])
    explicit = {_decimal(d): sum(c * _helm(h6, d, b) for c, b in zip(helm_psi0, bag)) for d in rest}
    assert outside.bag_decimals == {_decimal(b) for b in bag} and set(outside.residual_of) <= set(explicit)
    assert len(outside.residual_of) == len(outside.decimals) == len(outside.sectors) == len(outside.residual)
    assert all(outside.residual_of.get(d, 0.0) == pytest.approx(r, abs=1e-12) for d, r in explicit.items())
    assert max(map(abs, explicit.values())) > 1e-3
    # the operator built for a few bag determinants at a time (a memory bound) gives the same determinants in the same order
    # and the same residuals to the last bit as one operator over the whole bag, whatever the block (bug ledger O-43)
    one_operator = sampler.residual_outside_bag([_sd(o) for o in bag], psi0, h6["path"], h6["nelec"], rows_per_operator=None)
    assert len(bag) > sampler.RESIDUAL_ROWS_PER_OPERATOR or np.array_equal(outside.residual, one_operator.residual)
    for rows in (1, 3, len(bag) - 1, len(bag), len(bag) + 5):
        blocks = sampler.residual_outside_bag([_sd(o) for o in bag], psi0, h6["path"], h6["nelec"], rows_per_operator=rows)
        assert np.array_equal(blocks.decimals, one_operator.decimals) and np.array_equal(blocks.sectors, one_operator.sectors)
        assert blocks.residual.tobytes() == one_operator.residual.tobytes()
        assert sampler.sector_residual_norms(blocks) == sampler.sector_residual_norms(one_operator)
    # from one determinant H reaches its single and double excitations only: the others are not listed and have no coupling
    single = sampler.residual_outside_bag([_sd(dets[0])], np.array([1.0]), h6["path"], h6["nelec"])
    unlisted = [d for d in dets[1:] if _decimal(d) not in single.residual_of]
    assert unlisted and all(abs(_helm(h6, d, dets[0])) < 1e-12 for d in unlisted)

    by_sector = {}
    for d, mask in zip(rest, sampler.open_shell_masks(np.array(rest)).tolist()):
        by_sector[mask] = by_sector.get(mask, 0.0) + explicit[_decimal(d)] ** 2
    norms = sampler.sector_residual_norms(outside)
    assert set(norms) <= set(by_sector) and all(norms.get(m, 0.0) == pytest.approx(v, abs=1e-12) for m, v in by_sector.items())

    states = [[group, [_decimal(d) for d in group], None] for group in (rest[:7], rest[7:60], rest[60:61])]
    listed = sampler.ucsf_support_residuals(states, [_sd(o) for o in bag], psi0, h6["path"], h6["nelec"])
    read = [np.array([outside.residual_of.get(d, 0.0) for d in state[1]]) for state in states]
    assert all(a.shape == b.shape and np.allclose(a, b, atol=1e-12) for a, b in zip(read, listed))


def test_contributions_from_two_bag_determinants_cancel_in_the_residual(h6):
    """The residual of a determinant is the signed sum over the bag: with c_2 = -c_1 H_D1 / H_D2 it vanishes on D, while the
    sum of the squared contributions (which would admit D's sector on its own) does not."""
    norb, n = h6["norb"], h6["nelec"] // 2
    dets = [_det(norb, a, b) for a, b in itertools.product(itertools.combinations(range(norb), n), repeat=2)]
    first = dets[0]
    second, target, h1, h2 = next((s, d, _helm(h6, d, first), _helm(h6, d, s)) for s in dets[1:] for d in dets[1:]
                                  if d is not s and abs(_helm(h6, d, first)) > 1e-3 and abs(_helm(h6, d, s)) > 1e-3)
    in_bag = {_decimal(first), _decimal(second)}
    helm_psi0 = np.array([1.0, -h1 / h2]) / np.hypot(1.0, h1 / h2)
    bag = [first, second]
    psi0 = sampler.pyci_to_interleaved_phase(np.array(bag)) * helm_psi0
    outside = sampler.residual_outside_bag([_sd(o) for o in bag], psi0, h6["path"], h6["nelec"])
    assert (h1 * helm_psi0[0]) ** 2 + (h2 * helm_psi0[1]) ** 2 > 1e-7
    assert abs(outside.residual_of.get(_decimal(target), 0.0)) < 1e-12
    # the sector still gets the other determinants' residuals, each a signed sum too
    mask = int(sampler.open_shell_masks(np.array([target]))[0])
    expected = sum(sum(c * _helm(h6, d, b) for c, b in zip(helm_psi0, bag)) ** 2 for d in dets
                   if _decimal(d) not in in_bag and int(sampler.open_shell_masks(np.array([d]))[0]) == mask)
    assert sampler.sector_residual_norms(outside).get(mask, 0.0) == pytest.approx(expected, abs=1e-12)


def test_bitstrings_are_exact_beyond_53_orbitals_and_main_agrees():
    from main import spinorb_to_ab_bitstrings
    occ = np.zeros(120)
    occ[[0, 118]] = 1.0          # alpha in orbitals 0 and 59
    assert sampler._spinorb_to_ab(occ) == spinorb_to_ab_bitstrings(occ) == (1 + 2 ** 59, 0)
    with pytest.raises(ValueError, match="at most 64"):
        sampler._spinorb_to_ab(np.zeros(130))


# --- States built at admission


SPACE = dict(n_spatialmo=6, nelec=6, actmo_start=0, actmo_end=5)


SENIORITIES = [0, 2, 4, 6]


ORDERS = ["fermi_level_distance", "two_state_lowering_vs_own_csf", "diagonal_energy_gap"]


@pytest.fixture(scope="module")
def h6_sector_states_at_admission(tmp_path_factory):
    import main as M
    mol = gto.M(atom="; ".join(f"H 0 0 {1.4 * i}" for i in range(6)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    path = str(tmp_path_factory.mktemp("h6_sector_states_at_admission") / "h6_sector_states")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff), 6, 6,
                                 nuc=mf.energy_nuc(), ms=0)
    _, Enuc, obt, tbt, orbene, nelec, _ = M.load_molecular_data(path, orbene_source="diag_h1")
    csfs, somo_dmo = M.CSFs(6, nelec, 0, 5, 6, l_pair_ex=False, l_single_spin_coupling=True)
    masks = [sum(1 << p for p in open_shells) for open_shells, _ in somo_dmo]

    def pair_selection_of(order):
        return lambda some_csfs, some_somo_dmo: M.compute_pair_selection(
            some_csfs, some_somo_dmo, 0, 5, Enuc, obt, tbt, orbene, 0.0, 1, pair_amplitude_source="en-csf",
            ucsf_pair_excitation_order=order, fcidump_path=path, nelec=nelec)

    # psi_0 of a bag that holds every closed-shell determinant: every open-shell sector is outside it
    closed = [[[np.asarray(csf[0][0], dtype=float)], [int(csf[1][0])], np.array([1.0])] for csf in
              M.CSFs(6, nelec, 0, 5, 0, l_pair_ex=True, l_single_spin_coupling=True, seniorities=[0])[0]]
    E0, psi0 = make_pyci_diagonalizer(path, nelec)(closed, tol=1e-12)
    return dict(path=path, Enuc=Enuc, obt=obt, tbt=tbt, nelec=nelec, csfs=csfs, somo_dmo=somo_dmo, masks=masks,
                pair_selection_of=pair_selection_of, bag=closed, E0=E0, psi0=psi0)


def _tag(mask):
    return sectors.sector_uid(mask, **SPACE, seniorities=SENIORITIES), sectors.sector_rank(mask, **SPACE, seniorities=SENIORITIES)


def _settings(h6_sector_states_at_admission):
    return dict(Enuc=h6_sector_states_at_admission["Enuc"], obt=h6_sector_states_at_admission["obt"], tbt=h6_sector_states_at_admission["tbt"], n_spatialmo=6, nelec=h6_sector_states_at_admission["nelec"], actmo_start=0, actmo_end=5,
                fcidump_path=h6_sector_states_at_admission["path"], verbose=False)


@pytest.mark.parametrize("order", ORDERS)
def test_states_built_at_admission_are_the_pools_rebuilt_states(h6_sector_states_at_admission, order):
    pair_selection_of = h6_sector_states_at_admission["pair_selection_of"](order)
    pool = Psi0ReferencedUcsfBuilder(pair_selection=pair_selection_of(h6_sector_states_at_admission["csfs"], h6_sector_states_at_admission["somo_dmo"]),
                                     uids=[_tag(m)[0] for m in h6_sector_states_at_admission["masks"]], donors_from_rebuilt_candidates=True, **_settings(h6_sector_states_at_admission))
    builder = SectorStatesAtAdmission(
        pair_selection=pair_selection_of(h6_sector_states_at_admission["csfs"][:1], h6_sector_states_at_admission["somo_dmo"][:1]), uids=[_tag(h6_sector_states_at_admission["masks"][0])[0]], sector_tag=_tag,
        sector_csf=lambda mask: sectors.sector_csf(mask, **SPACE), pair_selection_of=pair_selection_of, **_settings(h6_sector_states_at_admission))
    open_shell = h6_sector_states_at_admission["masks"][1:]
    # two admission rounds against the same bag: the second one adds sectors to a selection that already holds the first's
    for admitted in (open_shell[3:40:5], open_shell[1:60:7][::-1]):
        in_rank_order = sorted(admitted, key=lambda m: _tag(m)[1])
        expected, _, expected_summary = pool([_tag(m)[0] for m in in_rank_order], h6_sector_states_at_admission["bag"], h6_sector_states_at_admission["E0"], h6_sector_states_at_admission["psi0"])
        states, summary = builder.states_of_sectors(admitted, h6_sector_states_at_admission["bag"], h6_sector_states_at_admission["E0"], h6_sector_states_at_admission["psi0"])
        assert sorted(states) == sorted(admitted) and summary["rebuilt"] == expected_summary["rebuilt"] == len(admitted)
        assert {k: summary[k] for k in ("direct", "donor", "discarded", "capped")} == \
               {k: expected_summary[k] for k in ("direct", "donor", "discarded", "capped")}
        for mask in admitted:
            mine, theirs = states[mask], expected[_tag(mask)[0]]
            assert list(mine[1]) == list(theirs[1]) and np.array_equal(np.asarray(mine[0]), np.asarray(theirs[0]))
            assert np.array_equal(np.asarray(mine[2]), np.asarray(theirs[2]))                      # the same amplitudes, bit for bit
            assert set(open_shell_masks(np.asarray(mine[0])).tolist()) == {mask}
            assert len(mine[0]) == sectors.sector_determinant_count(mask, **SPACE)
        assert np.abs(np.concatenate([np.asarray(s[2]) for s in states.values()])).max() < 1.0     # some pair rotation acted


# --- Residual kept across rounds


FCIDUMP = os.path.join(os.path.dirname(__file__), "..", "hamiltonians", "N2_at_different_stretch_distances", "10o",
                       "minimal_examples_no_cheating_orbenes", "n2_1_10_ccpvdz_10o10e_FCIDUMP")


NELEC, NORB = 10, 10


BAG_SIZES = [40, 300, 301, 1200, 1200]


ROWS_PER_OPERATOR = 64


NO_MEMORY_LIMIT = 2 ** 40


def every_determinant() -> np.ndarray:
    import pyci
    wfn = pyci.fullci_wfn(NORB, NELEC // 2, NELEC // 2)
    wfn.add_all_dets()
    return wfn.to_det_array()


def bag_of(determinants: np.ndarray) -> List[Any]:
    orbitals = np.arange(NORB, dtype=np.uint64)
    occupations = np.zeros((len(determinants), 2 * NORB))
    occupations[:, 0::2] = (determinants[:, 0, :1] >> orbitals) & np.uint64(1)
    occupations[:, 1::2] = (determinants[:, 1, :1] >> orbitals) & np.uint64(1)
    return [[[occ]] for occ in occupations]


def assert_byte_identical(got: sampler.ResidualOutsideBag, expected: sampler.ResidualOutsideBag) -> None:
    for field in ("decimals", "sectors", "residual"):
        assert getattr(got, field).dtype == getattr(expected, field).dtype
        assert getattr(got, field).tobytes() == getattr(expected, field).tobytes()
    assert got.residual_of == expected.residual_of and got.bag_decimals == expected.bag_decimals
    assert sampler.sector_residual_norms(got) == sampler.sector_residual_norms(expected)


@pytest.mark.parametrize("orbital_window", [None, (1, 8)])
def test_a_growing_bag_gives_residual_outside_bags_bytes_every_round(orbital_window: Any) -> None:
    rng = np.random.default_rng(7)
    determinants = every_determinant()[rng.permutation(63504)[:max(BAG_SIZES)]]
    across_rounds = ResidualOutsideBagAcrossRounds(FCIDUMP, NELEC, orbital_window, ROWS_PER_OPERATOR, NO_MEMORY_LIMIT)
    for round_number, n_bag in enumerate(BAG_SIZES):
        bag = bag_of(determinants[:n_bag])
        psi0 = rng.normal(size=n_bag)
        # zero weights on the newest determinants: their couplings are still needed later
        if round_number == 1:
            psi0[-100:] = 0.0
        expected = sampler.residual_outside_bag(bag, psi0, FCIDUMP, NELEC, orbital_window, ROWS_PER_OPERATOR)
        assert len(expected.residual) > 0
        assert_byte_identical(across_rounds(bag, psi0), expected)
        # without a limit every row is kept, so no round evaluates a row's couplings twice
        assert across_rounds.n_kept_rows() == n_bag
    assert len(across_rounds.bag_ranks) == max(BAG_SIZES)


def kept_bytes_after_the_first_rows(determinants: np.ndarray, n_rows: int) -> int:
    """The kept memory once the first ``n_rows`` of ``determinants`` are in the bag, without a limit."""
    unlimited = ResidualOutsideBagAcrossRounds(FCIDUMP, NELEC, None, ROWS_PER_OPERATOR, NO_MEMORY_LIMIT)
    unlimited(bag_of(determinants[:n_rows]), np.ones(n_rows))
    return unlimited.kept_bytes()


def test_past_the_memory_limit_the_kept_rows_stay_and_later_rows_are_evaluated_every_round() -> None:
    rng = np.random.default_rng(13)
    determinants = every_determinant()[rng.permutation(63504)[:max(BAG_SIZES)]]
    # room for the first round's couplings, not the second's
    limit = kept_bytes_after_the_first_rows(determinants, BAG_SIZES[1]) - 1
    limited = ResidualOutsideBagAcrossRounds(FCIDUMP, NELEC, None, ROWS_PER_OPERATOR, limit)
    for round_number, n_bag in enumerate(BAG_SIZES):
        bag, psi0 = bag_of(determinants[:n_bag]), rng.normal(size=n_bag)
        expected = sampler.residual_outside_bag(bag, psi0, FCIDUMP, NELEC, None, ROWS_PER_OPERATOR)
        assert_byte_identical(limited(bag, psi0), expected)
        assert limited.past_memory_limit == (round_number >= 1)
        assert limited.kept_bytes() <= limit and limited.couplings != []
        if round_number == 1:
            n_kept_rows = limited.n_kept_rows()
        if round_number >= 1:
            assert BAG_SIZES[0] <= limited.n_kept_rows() == n_kept_rows < BAG_SIZES[1]
    assert len(limited.bag_ranks) == max(BAG_SIZES)


# --- Seed given as one determinant


_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


N2_2_50 = os.path.join(_ROOT, "hamiltonians", "N2_at_different_stretch_distances", "10o", "minimal_examples_no_cheating_orbenes",
                       "n2_2_50_ccpvdz_10o10e_FCIDUMP")


BENCH_H4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")


def test_the_seed_state_of_the_hf_string_is_the_sector_seed_and_its_reference_bit_for_bit():
    import main
    _, Enuc, obt, tbt, _, nelec, obt_spatial = main.load_molecular_data(N2_2_50, orbene_source="sidecar")
    seed = seed_module.parse("2222200000", obt_spatial.shape[0], nelec, 0, 9, [0, 2, 4, 6, 8, 10])
    csfs, somo_dmo = main.CSFs(obt_spatial.shape[0], nelec, 0, 9, 10, l_pair_ex=False, l_single_spin_coupling=True, seniorities=[0])
    [csf] = csfs
    mine = seed.csf()
    assert np.array_equal(mine[0][0], csf[0][0]) and mine[0][0].dtype == csf[0][0].dtype and mine[1] == csf[1]
    assert np.array_equal(mine[2], csf[2]) and mine[2].dtype == csf[2].dtype
    assert [seed.somo_dmo()] == somo_dmo
    old_psi, old_info = per_csf_thetas.build_seniority_reference_state(obt_spatial.shape[0], nelec, 0, 9, 0, Enuc, obt, tbt,
                                                                       nparal=1, verbose=False)
    psi, info = seed_module.reference_state(seed, Enuc, obt, tbt)
    assert info == old_info and psi[1] == old_psi[1]
    assert all(np.array_equal(x, y) for x, y in zip(psi[0], old_psi[0])) and np.array_equal(psi[2], old_psi[2])


def test_an_open_shell_reference_is_the_determinant_itself_and_nothing_is_diagonalized(monkeypatch):
    import main
    _, Enuc, obt, tbt, _, nelec, obt_spatial = main.load_molecular_data(BENCH_H4, orbene_source="diag_h1")
    monkeypatch.setattr(per_csf_thetas, "build_seniority_reference_state",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("dense reference built")))
    seed = seed_module.parse("ab20", obt_spatial.shape[0], nelec, 0, 3, [0, 2, 4])
    psi, info = seed_module.reference_state(seed, Enuc, obt, tbt)
    assert info["ref_sen"] == 2 and info["ref_ndets"] == 1 and info["ref_ncsf"] == 1
    import utilcsf
    assert info["E_ref"] == float(utilcsf.Helm_between_CSFs(Enuc, obt, tbt, seed.csf(), seed.csf()))
    assert len(psi[0]) == 1 and np.array_equal(psi[0][0], seed.occupation)


# --- CSF-span screen


H2O = os.path.join(_ROOT, "hamiltonians", "H2O_Symmetric_stretches", "h2o_0_96_ccpvdz_6o8e_FCIDUMP")


@pytest.fixture(scope="module")
def h2o():
    from main import CSFs, load_molecular_data
    csfs, somo_dmo = CSFs(6, 8, 0, 5, 4, l_pair_ex=False, l_single_spin_coupling=True)
    _, Enuc, obt, tbt, _, _, _ = load_molecular_data(H2O, orbene_source="diag_h1")
    energy, weights = csf_span_ground_state(csfs, H2O, 8)
    return dict(csfs=csfs, somo_dmo=somo_dmo, Enuc=Enuc, obt=obt, tbt=tbt, energy=energy, weights=weights)


def test_span_ground_state_matches_a_dense_utilcsf_diagonalization(h2o):
    import utilcsf
    csfs = h2o["csfs"]
    hmat = np.array([[utilcsf.Helm_between_CSFs(h2o["Enuc"], h2o["obt"], h2o["tbt"], bra, ket) for ket in csfs] for bra in csfs])
    energies, vectors = np.linalg.eigh(hmat)
    assert len(csfs) == 31
    assert h2o["energy"] == pytest.approx(energies[0], abs=1e-9)
    np.testing.assert_allclose(h2o["weights"], vectors[:, 0] ** 2, atol=1e-9)


def test_zero_span_weight_is_zero_fci_weight_on_the_pattern(h2o):
    data = fcidump.read(H2O)
    _, civec = fci.direct_spin1.kernel(data["H1"], data["H2"], data["NORB"], (4, 4), ecore=data["ECORE"], tol=1e-12)
    strings = cistring.make_strings(range(data["NORB"]), 4)
    pattern_weight = np.bincount((strings[:, None] ^ strings[None, :]).ravel(), weights=civec.ravel() ** 2,
                                 minlength=1 << data["NORB"])
    patterns = np.array([sum(1 << p for p in somo) for somo, _ in h2o["somo_dmo"]])
    zero = h2o["weights"] < 1e-16
    assert zero.sum() == 23                                   # C2v: 23 of the 31 patterns have the wrong symmetry
    assert pattern_weight[patterns[zero]].max() < 1e-20
    assert h2o["weights"][~zero].min() > 1e-6 and pattern_weight[patterns[~zero]].min() > 1e-8
