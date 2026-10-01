"""
test_suite/test_orbene.py
-------------------------
Tests for the orbital-energy resolution in fcidump_orbene.py.

Layout note: this file lives in test_suite/ and imports fcidump_orbene from the
repository root, so it adds the parent directory to sys.path first.

Two tiers:
  * Fast (default): build a tiny H4/STO-3G FCIDUMP in a tmp dir and exercise both
    paths. No CASSCF, runs in well under a second.
  * Slow ([2Fe-2S]): regenerate the (10e,10o) FCIDUMP from the 20-orbital `fe2s2`
    dump and check the FCI/CASSCF anchor, exact sidecar round-trip, and that the
    old HF reconstruction is pathological. Marked `slow` and skipped automatically
    if the `fe2s2` dump is not found (set FE2S2_FCIDUMP to its path to enable).

Run:
    pytest -q test_suite/test_orbene.py
    FE2S2_FCIDUMP=/path/to/fe2s2 pytest -q test_suite/test_orbene.py    # + slow
    pytest -q -m "not slow" test_suite/test_orbene.py                   # fast only
"""

import os
import sys
import numpy as np
import pytest

# make the repo-root modules importable when run from anywhere
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from pyscf import gto, scf, mcscf, ao2mo, tools, fci  # noqa: E402
from fcidump_orbene import get_orbital_energies        # noqa: E402

FE2S2 = os.environ.get("FE2S2_FCIDUMP", os.path.join(_ROOT, "fe2s2"))
ACTIVE_INDICES = [2, 3, 4, 5, 6, 13, 14, 15, 16, 17]


# ----------------------------------------------------------------------------
# Fast tier: tiny synthetic FCIDUMP, no CASSCF
# ----------------------------------------------------------------------------

@pytest.fixture(scope="module")
def tiny_dump(tmp_path_factory):
    """H4 chain / STO-3G FCIDUMP + an mf.mo_energy sidecar."""
    mol = gto.M(atom="H 0 0 0; H 0 0 1.0; H 0 0 2.0; H 0 0 3.0",
                basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    h2 = ao2mo.kernel(mol, mf.mo_coeff)
    tmpdir = tmp_path_factory.mktemp("tiny")
    path = str(tmpdir / "h4_test")
    tools.fcidump.from_integrals(path, h1, h2, norb, mol.nelectron,
                                 nuc=mf.energy_nuc(), ms=0)
    sidecar = path + "_mo_energy.npy"
    np.save(sidecar, mf.mo_energy)
    return {"path": path, "sidecar": sidecar, "norb": norb,
            "mo_energy": mf.mo_energy.copy()}


def test_path1_sidecar_roundtrip_exact(tiny_dump):
    dump = tools.fcidump.read(tiny_dump["path"])
    orbene = get_orbital_energies(dump, mo_energy_file=tiny_dump["sidecar"], verbose=False)
    assert orbene.shape == (tiny_dump["norb"],)
    assert np.allclose(orbene, tiny_dump["mo_energy"], atol=1e-12)


def test_path1_wrong_shape_raises(tiny_dump, tmp_path):
    bad = str(tmp_path / "bad_mo_energy.npy")
    np.save(bad, np.zeros(tiny_dump["norb"] + 1))  # wrong length
    dump = tools.fcidump.read(tiny_dump["path"])
    with pytest.raises(ValueError, match="shape"):
        get_orbital_energies(dump, mo_energy_file=bad, verbose=False)   # auto no longer falls back


def test_auto_without_sidecar_raises_instead_of_falling_back(tiny_dump):
    dump = tools.fcidump.read(tiny_dump["path"])
    with pytest.raises(ValueError, match="diag_h1 explicitly"):
        get_orbital_energies(dump, verbose=False)


def test_explicit_diag_h1_runs_with_a_deprecation_warning(tiny_dump):
    dump = tools.fcidump.read(tiny_dump["path"])
    with pytest.warns(DeprecationWarning, match="not physical orbital energies.*en-csf or uniform"):
        orbene = get_orbital_energies(dump, verbose=False, source="diag_h1")
    assert orbene.shape == (tiny_dump["norb"],) and np.all(np.isfinite(orbene))


def test_legacy_diag_h1_rows_still_parse_in_the_registry():
    from sqdlab.registry import KNOBS
    assert KNOBS["orbene"].check(["diag_h1"]) == ["diag_h1"]


# ----------------------------------------------------------------------------
# Slow tier: [2Fe-2S] (10e,10o), regenerated from the 20-orbital dump
# ----------------------------------------------------------------------------

@pytest.fixture(scope="module")
def fe2s2_dump(tmp_path_factory):
    if not os.path.exists(FE2S2):
        pytest.skip(f"fe2s2 dump not found at '{FE2S2}' (set FE2S2_FCIDUMP)")
    tmpdir = tmp_path_factory.mktemp("fe2s2")
    mf = tools.fcidump.to_scf(FE2S2)
    mf.mol.verbose = 0
    mf.kernel()
    for _ in range(10):
        moi, _, si, se = mf.stability(return_status=True)
        mf.kernel(mf.make_rdm1(moi, mf.mo_occ))
        if si and se:
            break
    mf.mo_coeff = np.eye(20)
    mf.mol.symmetry = False
    mycas = mcscf.CASSCF(mf, 10, (5, 5))
    mycas.fix_spin_(ss=0)
    mycas.kernel(mycas.sort_mo(ACTIVE_INDICES, base=0))

    path = str(tmpdir / "fe2s2_10e10o")
    h1, ecore = mycas.get_h1eff()
    tools.fcidump.from_integrals(path, h1, mycas.get_h2eff(), 10, 10, nuc=ecore, ms=0)
    active = slice(mycas.ncore, mycas.ncore + mycas.ncas)
    sidecar = path + "_mo_energy.npy"
    np.save(sidecar, mycas.mo_energy[active])
    return {"path": path, "sidecar": sidecar,
            "mo_energy_active": mycas.mo_energy[active].copy(), "e_tot": mycas.e_tot}


@pytest.mark.slow
def test_fe2s2_fcidump_matches_casscf(fe2s2_dump):
    dump = tools.fcidump.read(fe2s2_dump["path"])
    eri = ao2mo.restore(1, dump["H2"], 10)
    e, _ = fci.direct_spin0.kernel(dump["H1"], eri, 10, dump["NELEC"])
    assert abs(dump["ECORE"] + e - fe2s2_dump["e_tot"]) < 1e-6


@pytest.mark.slow
def test_fe2s2_path1_exact(fe2s2_dump):
    # Historical numerical round trip only: production CASSCF sidecar names are
    # rejected separately below; this generic fixture does not certify provenance.
    dump = tools.fcidump.read(fe2s2_dump["path"])
    orbene = get_orbital_energies(dump, mo_energy_file=fe2s2_dump["sidecar"], verbose=False)
    assert np.allclose(orbene, fe2s2_dump["mo_energy_active"], atol=1e-12)


@pytest.mark.slow
def test_fe2s2_broken_reconstruction_is_pathological(fe2s2_dump):
    dump = tools.fcidump.read(fe2s2_dump["path"])
    g = ao2mo.restore(1, dump["H2"], 10)
    n = dump["NELEC"] // 2
    V = (2 * np.einsum("prqq -> pr", g[:, :, :n, :n])
         -    np.einsum("pqqr -> pr", g[:, :n, :n, :]))
    broken = np.diag(dump["H1"] + V)
    correct = fe2s2_dump["mo_energy_active"]
    assert np.ptp(correct) < 0.1
    assert np.ptp(broken) > 1.0
    assert (broken > 0).any() and (broken < 0).any()


def test_known_correlated_ffp_sidecar_and_symlink_rejected(tiny_dump, tmp_path):
    from fcidump_orbene import validate_sidecar_source
    dump = tools.fcidump.read(tiny_dump['path'])
    bad = tmp_path / 'fe2s2_10e10o_casscf_mo_energy_20260805.npy'
    np.save(bad, np.zeros(dump['NORB']))
    alias = tmp_path / 'innocent_name.npy'
    alias.symlink_to(bad)
    for path in (bad, alias):
        with pytest.raises(ValueError, match='correlated 1-RDM'):
            validate_sidecar_source(path)
        with pytest.raises(ValueError, match='correlated 1-RDM'):
            get_orbital_energies(dump, mo_energy_file=str(path), verbose=False)


def test_explicit_sidecar_does_not_silently_fallback(tiny_dump, tmp_path):
    dump = tools.fcidump.read(tiny_dump['path'])
    bad = tmp_path / 'wrong_length.npy'
    np.save(bad, [0.0])
    with pytest.raises(ValueError, match='shape'):
        get_orbital_energies(dump, mo_energy_file=str(bad), source='sidecar', verbose=False)


@pytest.mark.parametrize("source", ["en-csf", "uniform"])
def test_pair_pool_does_not_depend_on_orbital_energies(source):
    """EN-CSF and uniform angles build their (i,a) pool with the MP2 routine but never use its
    amplitudes as angles (en-csf: supplement_en_by_mp2 off; uniform: overwritten with pi/4), and
    the pool is unpruned at mp2_thrsh=0. So a recipe may declare orbene='diag_h1' there."""
    from utilcsf import prepare_grouped_ia_pair_amplitudes
    rng = np.random.default_rng(1)
    n = 6
    tbt = rng.normal(size=(2 * n,) * 4)
    pools = []
    # ordered, unordered, and every pair degenerate (the pi/4 placeholder branch)
    for orbene in (np.sort(rng.normal(size=n)), rng.normal(size=n), np.zeros(n)):
        ampld, pairs, _ = prepare_grouped_ia_pair_amplitudes(
            source, 1, 4, 0.0, None, tbt, orbene, None, 0.0, list(range(1, 5)))
        pools.append((ampld, pairs))
    expected = sorted(map(tuple, pools[0][1]))
    assert len(expected) == 15          # holes 0-4, particles 1-5, hole < particle
    for ampld, pairs in pools:
        assert sorted(map(tuple, pairs)) == expected
        if source == "uniform":
            assert pairs == pools[0][1] and np.allclose(ampld, np.pi / 4)
