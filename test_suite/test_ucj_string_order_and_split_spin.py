"""standard_sqd.py: ffsim bitstring order (bug ledger R-39) and the split-spin Davidson cap and roots (R-38)."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import standard_sqd  # noqa: E402

REPO = os.path.join(os.path.dirname(__file__), "..")
FE2S2_RHF_BASIS_FCIDUMP = os.path.join(
    REPO, "hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP")
FE2S2_SINGLET_FCI = -116.5171803042


def test_ffsim_string_is_beta_then_alpha():
    import ffsim
    norb, nelec = 3, (2, 1)  # alpha in orbitals 0, 1; beta in orbital 0
    address = int(np.argmax(abs(ffsim.hartree_fock_state(norb, nelec))))
    (string,) = ffsim.addresses_to_strings([address], norb, nelec, bitstring_type=ffsim.BitstringType.STRING)
    assert string == "001011"
    assert standard_sqd.ffsim_string_to_alpha_beta(string, norb) == (0b011, 0b001)
    assert standard_sqd.revert_and_interleave(string) == "111000"  # a0 b0 a1 b1 a2 b2


def test_alpha_beta_split_matches_ffsim_for_every_address():
    import ffsim
    norb, nelec = 4, (3, 1)
    addresses = np.arange(ffsim.dim(norb, nelec))
    strings = ffsim.addresses_to_strings(addresses, norb, nelec, bitstring_type=ffsim.BitstringType.STRING)
    alpha, beta = ffsim.addresses_to_strings(addresses, norb, nelec, concatenate=False)
    split = [standard_sqd.ffsim_string_to_alpha_beta(s, norb) for s in strings]
    assert split == [(int(a), int(b)) for a, b in zip(alpha, beta)]
    assert all(bin(a).count("1") == 3 and bin(b).count("1") == 1 for a, b in split)


@pytest.mark.skipif(not os.path.exists(FE2S2_RHF_BASIS_FCIDUMP), reason="Fe2S2 RHF-basis FCIDUMP not on disk")
def test_split_spin_cap_reaches_fci_on_full_fe2s2_rhf_basis_space():
    import pyscf.ao2mo
    from pyscf.fci import cistring, selected_ci
    from pyscf.tools import fcidump
    data = fcidump.read(FE2S2_RHF_BASIS_FCIDUMP)
    eri = pyscf.ao2mo.restore(1, data["H2"], data["NORB"])
    strings = sorted(cistring.make_strings(range(10), 5).tolist())  # all 252 x 252 determinants
    results = {}
    for max_cycle in (100, standard_sqd.SPLIT_SPIN_DAVIDSON_MAX_CYCLE):
        myci = selected_ci.SelectedCI()
        myci.max_cycle = max_cycle
        energy, _ = selected_ci.kernel_fixed_space(myci, data["H1"], eri, 10, data["NELEC"], (strings, strings),
                                                   ecore=data["ECORE"])
        results[max_cycle] = (myci.converged, energy)
    assert not results[100][0] and results[100][1] - FE2S2_SINGLET_FCI > 1e-4  # the old silent stop
    converged, energy = results[standard_sqd.SPLIT_SPIN_DAVIDSON_MAX_CYCLE]
    assert converged and abs(energy - FE2S2_SINGLET_FCI) < 1e-6


# The alpha and beta strings sampled by the Fe2S2 RHF-basis UCJ (reps 1, 1e5 shots, seed 645016387; 2026-10-22): a product space whose
# two lowest roots lie 0.34 mHa apart
NEAR_DEGENERATE_ALPHA = [31, 47, 55, 59, 61, 62, 79, 87, 91, 93, 94, 103, 107, 110, 115, 121, 143, 151, 155, 157, 158, 167, 171, 173, 174,
                         199, 203, 217, 233, 271, 279, 283, 285, 299, 327, 331, 339, 345, 395, 527, 535, 539, 541, 542, 551, 555, 557, 558,
                         587, 595, 647, 651, 775, 779]
NEAR_DEGENERATE_BETA = [31, 47, 55, 59, 61, 79, 87, 91, 93, 94, 103, 107, 110, 143, 151, 155, 157, 158, 171, 173, 199, 203, 206, 211, 217,
                        271, 279, 283, 285, 286, 299, 301, 302, 327, 331, 339, 341, 397, 409, 527, 535, 539, 551, 555, 557, 583, 587, 595,
                        601, 611, 651, 779]


def test_split_spin_roots_converge_where_one_root_does_not():
    import pyscf.ao2mo
    from pyscf.fci import selected_ci
    from pyscf.tools import fcidump
    data = fcidump.read(FE2S2_RHF_BASIS_FCIDUMP)
    eri = pyscf.ao2mo.restore(1, data["H2"], data["NORB"])
    strings = (NEAR_DEGENERATE_ALPHA, NEAR_DEGENERATE_BETA)
    results = {}
    for nroots in (1, standard_sqd.SPLIT_SPIN_DAVIDSON_NROOTS):
        myci = selected_ci.SelectedCI()
        myci.max_cycle, myci.conv_tol = standard_sqd.SPLIT_SPIN_DAVIDSON_MAX_CYCLE, 1e-8
        energies, _ = selected_ci.kernel_fixed_space(myci, data["H1"], eri, 10, data["NELEC"], strings, ecore=data["ECORE"],
                                                     nroots=nroots)
        lowest = int(np.argmin(np.atleast_1d(energies)))
        results[nroots] = (bool(np.atleast_1d(myci.converged)[lowest]), float(np.atleast_1d(energies)[lowest]))      # the root kept
    assert not results[1][0]                                    # one root stalls between the two nearly equal roots
    converged, lowest = results[standard_sqd.SPLIT_SPIN_DAVIDSON_NROOTS]
    assert converged and lowest < results[1][1] - 1e-4          # and stops above the lowest root
    assert abs(lowest - (-116.29738862)) < 1e-7
