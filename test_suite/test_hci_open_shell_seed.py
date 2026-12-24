"""The open-shell HCI seed of experiments/fe2s2_hci_seed_comparison.py on [2Fe-2S] (10e,10o): 'af' is the one determinant aaaaabbbbb
(owner, 2026-12-23), checked against PySCF's energy of that determinant and the closed-form size of its spin completion."""
import os
from math import comb

import numpy as np
import pyci
import pytest

import seed_reference_determinant
from experiments.fe2s2_hci_seed_comparison import add_seed, run_pyci_hci, spin_complete_pyci

REPO = os.path.join(os.path.dirname(__file__), "..")
FE2S2_CASSCF_FCIDUMP = os.path.join(REPO, "hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805")
FE1_ORBS, FE2_ORBS = (0, 1, 2, 3, 4), (5, 6, 7, 8, 9)       # the study's af_blocks


def determinant_energy_by_pyscf(path, alpha, beta):
    """<D|H|D> (Ha) of one (5, 5) determinant, bit p for orbital p, from the FCIDUMP's integrals by PySCF's FCI energy."""
    import pyscf.ao2mo
    import pyscf.tools.fcidump
    from pyscf.fci import cistring, direct_spin1
    data = pyscf.tools.fcidump.read(path, verbose=0)
    norb = data["NORB"]
    vector = np.zeros((cistring.num_strings(norb, 5), cistring.num_strings(norb, 5)))
    vector[cistring.str2addr(norb, 5, alpha), cistring.str2addr(norb, 5, beta)] = 1.0
    return direct_spin1.energy(data["H1"], pyscf.ao2mo.restore(1, data["H2"], norb), vector, norb, (5, 5)) + data["ECORE"]


@pytest.mark.skipif(not os.path.exists(FE2S2_CASSCF_FCIDUMP), reason="[2Fe-2S] FCIDUMP not on disk")
def test_the_af_seed_is_the_one_determinant_aaaaabbbbb_with_the_energy_pyscf_gives_it():
    """The seed space is aaaaabbbbb as main.py parses it (--theta_ref_determinant); HCI starts from it at its PySCF energy."""
    wfn = pyci.fullci_wfn(10, 5, 5)
    add_seed(wfn, "af", FE1_ORBS, FE2_ORBS)
    (alpha, beta), = wfn.to_det_array()[:, :, 0].tolist()
    occupation = seed_reference_determinant.parse("aaaaabbbbb", 10, 10, 0, 9, [10]).occupation
    assert alpha == sum(1 << p for p in range(10) if occupation[2 * p])
    assert beta == sum(1 << p for p in range(10) if occupation[2 * p + 1])
    trajectory = run_pyci_hci(FE2S2_CASSCF_FCIDUMP, (5, 5), 1e-3, seed="af", fe1_orbs=FE1_ORBS, fe2_orbs=FE2_ORBS, tol=1e-8)
    assert trajectory.num_dets.iloc[0] == 1
    assert trajectory.energy.iloc[0] == pytest.approx(determinant_energy_by_pyscf(FE2S2_CASSCF_FCIDUMP, alpha, beta), abs=1e-10)


def test_both_open_shell_seeds_spin_complete_to_the_same_252_determinants():
    """Ten open shells, five alpha: C(10, 5) determinants, the same for the seed and the old pair (so their completed curves agree)."""
    completed = {}
    for seed in ("af", "af_pair"):
        wfn = pyci.fullci_wfn(10, 5, 5)
        add_seed(wfn, seed, FE1_ORBS, FE2_ORBS)
        spin_complete_pyci(wfn, set())
        completed[seed] = {tuple(det) for det in wfn.to_det_array()[:, :, 0].tolist()}
    assert len(completed["af"]) == comb(10, 5) == 252
    assert completed["af"] == completed["af_pair"]
