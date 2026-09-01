"""
test_suite/test_en_amplitudes.py
---------------------------------
Physical-correctness tests for prepare_en_amplitudes_actmo and
build_closed_shell_onvec (utilcsf.py), cross-validated against PySCF's own
RHF energy rather than hand-derived integrals, so a bug in this repo's own
Slater-Condon implementation (Helm_between_SDs/energy_SD) would also be
caught, not just a bug in the new wrapper.
"""

import os
import sys
import numpy as np
import pytest
from pyscf import gto, scf, ao2mo, tools

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from main import load_molecular_data  # noqa: E402
from utilcsf import (  # noqa: E402
    Helm_between_SDs,
    build_closed_shell_onvec,
    prepare_mp2_amplitudes_actmo,
    prepare_en_amplitudes_actmo,
)


@pytest.fixture(scope="module")
def h4_chain(tmp_path_factory):
    """Closed-shell H4/STO-3G RHF: 2 occupied + 2 virtual spatial orbitals,
    with real (nonzero) two-electron coupling among all four -- enough
    structure to exercise occ-virt pairs alongside the occ-occ/virt-virt
    pairs EN must reject."""
    mol = gto.M(atom="H 0 0 0; H 0 0 1.0; H 0 0 2.0; H 0 0 3.0",
                basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    h2 = ao2mo.kernel(mol, mf.mo_coeff)
    tmpdir = tmp_path_factory.mktemp("h4")
    path = str(tmpdir / "h4_test")
    tools.fcidump.from_integrals(path, h1, h2, norb, mol.nelectron,
                                  nuc=mf.energy_nuc(), ms=0)
    sidecar = path + "_mo_energy.npy"
    np.save(sidecar, mf.mo_energy)
    return {"path": path, "sidecar": sidecar, "e_tot": mf.e_tot}


@pytest.fixture(scope="module")
def h4_integrals(h4_chain):
    """Load exactly the way main.py's pipeline does, so the test exercises
    the real Enuc/obt/tbt/onvec_ref that UCSFs_from_pair_amplitudes/ucsfs_from_avo see."""
    _, Enuc, obt, tbt, orbene, nelec, obt_spatial = load_molecular_data(
        h4_chain["path"], mo_energy_file=h4_chain["sidecar"], orbene_source="sidecar")
    norb = obt_spatial.shape[0]
    onvec_ref = build_closed_shell_onvec(norb, nelec)
    return {"Enuc": Enuc, "obt": obt, "tbt": tbt, "orbene": orbene,
            "nelec": nelec, "norb": norb, "onvec_ref": onvec_ref}


def test_build_closed_shell_onvec_rejects_open_shell_electron_count():
    with pytest.raises(ValueError):
        build_closed_shell_onvec(4, 3)


def test_closed_shell_onvec_matches_rhf_occupation(h4_integrals):
    onvec_ref = h4_integrals["onvec_ref"]
    # 4 electrons -> spatial orbitals 0,1 doubly occupied, 2,3 empty.
    assert list(onvec_ref) == [1, 1, 1, 1, 0, 0, 0, 0]


def test_en_reference_energy_matches_pyscf_rhf(h4_chain, h4_integrals):
    E_ref = Helm_between_SDs(h4_integrals["Enuc"], h4_integrals["obt"], h4_integrals["tbt"],
                              h4_integrals["onvec_ref"], h4_integrals["onvec_ref"], lrdm=False)
    assert E_ref == pytest.approx(h4_chain["e_tot"], abs=1e-8)


def test_en_pool_is_strict_subset_of_mp2_pool(h4_integrals):
    norb = h4_integrals["norb"]
    _, _, mp2_pairs = prepare_mp2_amplitudes_actmo(
        hole_upbound=norb - 1, part_lowbound=0,
        orbene=h4_integrals["orbene"], tbt=h4_integrals["tbt"], l_no_sym=True)
    _, en_Ecorr, en_pairs = prepare_en_amplitudes_actmo(
        hole_upbound=norb - 1, part_lowbound=0,
        Enuc=h4_integrals["Enuc"], obt=h4_integrals["obt"], tbt=h4_integrals["tbt"],
        onvec_ref=h4_integrals["onvec_ref"], l_no_sym=True)

    mp2_set = set(map(tuple, mp2_pairs))
    en_set = set(map(tuple, en_pairs))

    # MP2 sweeps every i<a blindly (no occupation check); EN only proposes
    # occ->virt pairs relative to onvec_ref, so it must exclude the occ-occ
    # (0,1) and virt-virt (2,3) pairs MP2 includes.
    assert en_set == {(0, 2), (0, 3), (1, 2), (1, 3)}
    assert en_set < mp2_set

    # Aufbau closed shell is the lowest-energy single determinant in this
    # window, so every occ->virt EN pair energy must be stabilizing (<=0).
    assert all(e <= 1e-10 for e in en_Ecorr)


def test_en_amplitude_matches_manual_slater_condon_construction(h4_integrals):
    """Recompute prepare_en_amplitudes_actmo's (0,2) pair amplitude directly
    from Helm_between_SDs, independent of trusting the wrapper's own
    numerator/denominator bookkeeping, plus a Hermiticity check on H_ia."""
    Enuc, obt, tbt = h4_integrals["Enuc"], h4_integrals["obt"], h4_integrals["tbt"]
    onvec_ref = h4_integrals["onvec_ref"]
    i, a = 0, 2

    onvec_ia = onvec_ref.copy()
    onvec_ia[2*i], onvec_ia[2*i+1] = 0.0, 0.0
    onvec_ia[2*a], onvec_ia[2*a+1] = 1.0, 1.0

    E_ref = Helm_between_SDs(Enuc, obt, tbt, onvec_ref, onvec_ref, lrdm=False)
    E_ia = Helm_between_SDs(Enuc, obt, tbt, onvec_ia, onvec_ia, lrdm=False)
    H_ia = Helm_between_SDs(Enuc, obt, tbt, onvec_ref, onvec_ia, lrdm=False)
    H_ai = Helm_between_SDs(Enuc, obt, tbt, onvec_ia, onvec_ref, lrdm=False)
    assert H_ia == pytest.approx(H_ai)  # Hermiticity of a real Hamiltonian

    expected_ampld = H_ia / (E_ref - E_ia)
    expected_Ecorr = H_ia * expected_ampld

    en_ampld, en_Ecorr, en_pairs = prepare_en_amplitudes_actmo(
        hole_upbound=h4_integrals["norb"] - 1, part_lowbound=0,
        Enuc=Enuc, obt=obt, tbt=tbt, onvec_ref=onvec_ref, l_no_sym=True)
    k = en_pairs.index([i, a])
    assert en_ampld[k] == pytest.approx(expected_ampld)
    assert en_Ecorr[k] == pytest.approx(expected_Ecorr)


def test_prepare_en_amplitudes_actmo_rejects_missing_onvec_ref():
    with pytest.raises(ValueError):
        prepare_en_amplitudes_actmo(
            hole_upbound=1, part_lowbound=0,
            Enuc=0.0, obt=np.zeros((4, 4)), tbt=np.zeros((4, 4, 4, 4)),
            onvec_ref=None)


def _toy_two_orbital_integrals(e0, e1, U0, U1, K):
    """Minimal 2-spatial-orbital (4-spin-orbital), 2-electron synthetic
    Hamiltonian: diagonal one-body energies e0/e1, same-spatial-orbital
    opposite-spin Coulomb repulsion U0/U1, and the single two-electron
    integral K coupling the closed-shell reference [1,1,0,0] to its (0,1)
    paired double excitation [0,0,1,1] (H_ia = 2*K here, verified against
    Helm_between_SDs directly -- see test_en_amplitude_matches_manual_
    slater_condon_construction for the general cross-check). Lets the
    degenerate/near-degenerate branches be forced on demand instead of
    hoping a real molecule's orbital spacing happens to land there.
    """
    obt = np.zeros((4, 4))
    obt[0, 0] = obt[1, 1] = e0
    obt[2, 2] = obt[3, 3] = e1
    tbt = np.zeros((4, 4, 4, 4))
    tbt[0, 1, 1, 0] = U0
    tbt[2, 3, 3, 2] = U1
    tbt[0, 1, 3, 2] = K
    return 0.0, obt, tbt


def test_prepare_en_amplitudes_actmo_exact_degeneracy_uses_placeholder():
    Enuc, obt, tbt = _toy_two_orbital_integrals(e0=1.0, e1=1.0, U0=0.3, U1=0.3, K=0.05)
    onvec_ref = np.array([1., 1., 0., 0.])

    ampld, Ecorr, pairs = prepare_en_amplitudes_actmo(
        hole_upbound=1, part_lowbound=0, Enuc=Enuc, obt=obt, tbt=tbt,
        onvec_ref=onvec_ref, l_no_sym=True)

    assert pairs == [[0, 1]]
    assert ampld[0] == pytest.approx(0.25 * np.pi)
    assert Ecorr[0] == -1.0


def test_prepare_en_amplitudes_actmo_near_degenerate_clips_ampld_not_ecorr():
    # e0 vs e1 differ by 2e-6 Ha; both electrons of the pair move together,
    # so the true denominator is ~4e-6 Ha -- inside the default 1e-5 clip
    # threshold. K=0.5 makes the *raw* amplitude (~2.5e5) wildly exceed the
    # 0.25*pi rotation-angle cap it feeds downstream.
    Enuc, obt, tbt = _toy_two_orbital_integrals(e0=1.0, e1=1.0 + 2e-6, U0=0.3, U1=0.3, K=0.5)
    onvec_ref = np.array([1., 1., 0., 0.])

    ampld, Ecorr, pairs = prepare_en_amplitudes_actmo(
        hole_upbound=1, part_lowbound=0, Enuc=Enuc, obt=obt, tbt=tbt,
        onvec_ref=onvec_ref, l_no_sym=True)

    assert pairs == [[0, 1]]
    # Clipped to the rotation-angle cap, sign preserved (raw ampld is negative
    # since E_ia > E_ref here).
    assert ampld[0] == pytest.approx(-0.25 * np.pi)
    # Ecorr must still report the true (uncapped) 2nd-order pair energy,
    # H_ia^2/denominator -- large and negative, not derived from the clipped
    # amplitude.
    H_ia = 2 * 0.5
    denominator = 2 * (1.0 - (1.0 + 2e-6))
    assert Ecorr[0] == pytest.approx(H_ia**2 / denominator)
    assert abs(Ecorr[0]) > 1e4
