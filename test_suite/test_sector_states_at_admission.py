"""sector_states_at_admission.SectorStatesAtAdmission: the states it builds for admitted sectors, from their open-shell patterns
alone, are the states Psi0ReferencedUcsfBuilder rebuilds for the same sectors out of a pool that was built for every sector."""
import os
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from pyscf import ao2mo, gto, scf, tools  # noqa: E402

import open_shell_sectors as sectors  # noqa: E402
from psi0_referenced_angles import Psi0ReferencedUcsfBuilder  # noqa: E402
from sector_states_at_admission import SectorStatesAtAdmission  # noqa: E402
from utils_sample_reallocation_optimized import make_pyci_diagonalizer, open_shell_masks  # noqa: E402

SPACE = dict(n_spatialmo=6, nelec=6, actmo_start=0, actmo_end=5)
SENIORITIES = [0, 2, 4, 6]
ORDERS = ["fermi_level_distance", "two_state_lowering_vs_own_csf", "diagonal_energy_gap"]


@pytest.fixture(scope="module")
def h6(tmp_path_factory):
    import main as M
    mol = gto.M(atom="; ".join(f"H 0 0 {1.4 * i}" for i in range(6)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    path = str(tmp_path_factory.mktemp("h6") / "h6_sector_states")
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


def _settings(h6):
    return dict(Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"], n_spatialmo=6, nelec=h6["nelec"], actmo_start=0, actmo_end=5,
                fcidump_path=h6["path"], verbose=False)


@pytest.mark.parametrize("order", ORDERS)
def test_states_built_at_admission_are_the_pools_rebuilt_states(h6, order):
    pair_selection_of = h6["pair_selection_of"](order)
    pool = Psi0ReferencedUcsfBuilder(pair_selection=pair_selection_of(h6["csfs"], h6["somo_dmo"]),
                                     uids=[_tag(m)[0] for m in h6["masks"]], donors_from_rebuilt_candidates=True, **_settings(h6))
    builder = SectorStatesAtAdmission(
        pair_selection=pair_selection_of(h6["csfs"][:1], h6["somo_dmo"][:1]), uids=[_tag(h6["masks"][0])[0]], sector_tag=_tag,
        sector_csf=lambda mask: sectors.sector_csf(mask, **SPACE), pair_selection_of=pair_selection_of, **_settings(h6))
    open_shell = h6["masks"][1:]
    # two admission rounds against the same bag: the second one adds sectors to a selection that already holds the first's
    for admitted in (open_shell[3:40:5], open_shell[1:60:7][::-1]):
        in_rank_order = sorted(admitted, key=lambda m: _tag(m)[1])
        expected, _, expected_summary = pool([_tag(m)[0] for m in in_rank_order], h6["bag"], h6["E0"], h6["psi0"])
        states, summary = builder.states_of_sectors(admitted, h6["bag"], h6["E0"], h6["psi0"])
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


def test_a_sector_asked_for_again_is_not_computed_again(h6):
    calls = []
    pair_selection_of = h6["pair_selection_of"]("fermi_level_distance")
    builder = SectorStatesAtAdmission(
        pair_selection=pair_selection_of(h6["csfs"][:1], h6["somo_dmo"][:1]), uids=[_tag(h6["masks"][0])[0]], sector_tag=_tag,
        sector_csf=lambda mask: sectors.sector_csf(mask, **SPACE),
        pair_selection_of=lambda csfs, somo_dmo: calls.append(len(csfs)) or pair_selection_of(csfs, somo_dmo), **_settings(h6))
    first, _ = builder.states_of_sectors(h6["masks"][2:5], h6["bag"], h6["E0"], h6["psi0"])
    again, _ = builder.states_of_sectors(h6["masks"][3:7], h6["bag"], h6["E0"], h6["psi0"])
    assert calls == [3, 2] and len(builder.pair_selection["list_CSF"]) == 6
    assert np.array_equal(np.asarray(first[h6["masks"][3]][0]), np.asarray(again[h6["masks"][3]][0]))
