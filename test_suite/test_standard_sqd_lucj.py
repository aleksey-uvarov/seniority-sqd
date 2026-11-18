"""standard_sqd.py LUCJ options: interaction pairs, truncation without refit, the all-to-all default unchanged, compressed refit."""
import os
import subprocess
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import standard_sqd  # noqa: E402

REPO = os.path.join(os.path.dirname(__file__), "..")
# The t1 sidecar is untracked, so it exists only in the main checkout.
N2_STEM = ("/Users/rodrigo/Desktop/my_repos/seniority-sqd/hamiltonians/N2_at_different_stretch_distances/10o/"
           "minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_10o10e")
N2_FILES = (N2_STEM + "_FCIDUMP", N2_STEM + "_t1.txt", N2_STEM + "_t2.npy")
needs_n2 = pytest.mark.skipif(not all(os.path.exists(f) for f in N2_FILES), reason="N2 1.10 A FCIDUMP / CCSD amplitudes not on disk")
NORB, NELEC = 10, (5, 5)


def n2_amplitudes():
    return np.loadtxt(N2_FILES[1]), np.load(N2_FILES[2])


def pair_mask(pairs):
    mask = np.zeros((NORB, NORB), dtype=bool)
    for i, j in pairs:
        mask[i, j] = mask[j, i] = True
    return mask


def test_pair_lists_at_10_orbitals():
    from ffsim.variational.util import interaction_pairs_spin_balanced
    chain = [(p, p + 1) for p in range(9)]
    assert standard_sqd.ucj_interaction_pairs("all_to_all", NORB) is None
    assert standard_sqd.ucj_interaction_pairs("square_lattice", NORB) == (chain, [(p, p) for p in range(10)])
    assert standard_sqd.ucj_interaction_pairs("heavy_hex", NORB) == (chain, [(0, 0), (4, 4), (8, 8)])
    assert standard_sqd.ucj_interaction_pairs("square_lattice", NORB) == interaction_pairs_spin_balanced("square", NORB)
    assert standard_sqd.ucj_interaction_pairs("heavy_hex", NORB) == interaction_pairs_spin_balanced("heavy-hex", NORB)


@needs_n2
@pytest.mark.parametrize("n_reps", [1, 3])
def test_heavy_hex_truncation_zeroes_only_entries_outside_the_pairs(n_reps):
    import ffsim
    t1, t2 = n2_amplitudes()
    full = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, n_reps=n_reps, t1=t1)
    pairs = standard_sqd.ucj_interaction_pairs("heavy_hex", NORB)
    lucj = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, n_reps=n_reps, t1=t1, interaction_pairs=pairs)
    assert lucj.diag_coulomb_mats.shape == (n_reps, 2, NORB, NORB)  # channel 0 alpha-alpha, channel 1 alpha-beta
    np.testing.assert_array_equal(lucj.orbital_rotations, full.orbital_rotations)
    for channel, channel_pairs in enumerate(pairs):
        mask = pair_mask(channel_pairs)
        kept, dropped = lucj.diag_coulomb_mats[:, channel], full.diag_coulomb_mats[:, channel]
        assert np.all(kept[:, ~mask] == 0) and np.abs(dropped[:, ~mask]).max() > 1e-3
        np.testing.assert_array_equal(kept[:, mask], dropped[:, mask])  # no refit
        assert np.all(np.abs(kept[:, mask]).max(axis=1) > 1e-3)


@needs_n2
def test_all_to_all_default_gives_the_old_ucj_state():
    import ffsim
    t1, t2 = n2_amplitudes()
    reference = ffsim.hartree_fock_state(NORB, NELEC)
    old = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, n_reps=3, t1=t1)
    new = ffsim.UCJOpSpinBalanced.from_t_amplitudes(
        t2, n_reps=3, t1=t1, interaction_pairs=standard_sqd.ucj_interaction_pairs("all_to_all", NORB), optimize=False)
    assert np.array_equal(ffsim.apply_unitary(reference, new, norb=NORB, nelec=NELEC),
                          ffsim.apply_unitary(reference, old, norb=NORB, nelec=NELEC))


@needs_n2
def test_compressed_heavy_hex_operator_is_finite_and_keeps_the_pairs():
    import ffsim
    t1, t2 = n2_amplitudes()
    pairs = standard_sqd.ucj_interaction_pairs("heavy_hex", NORB)
    op = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, n_reps=3, t1=t1, interaction_pairs=pairs, optimize=True)
    assert np.isfinite(op.diag_coulomb_mats).all() and np.isfinite(op.orbital_rotations).all()
    for channel, channel_pairs in enumerate(pairs):
        assert np.all(op.diag_coulomb_mats[:, channel][:, ~pair_mask(channel_pairs)] == 0)
    for u in op.orbital_rotations:
        np.testing.assert_allclose(u.conj().T @ u, np.eye(NORB), atol=1e-10)
    state = ffsim.apply_unitary(ffsim.hartree_fock_state(NORB, NELEC), op, norb=NORB, nelec=NELEC)
    assert np.isclose(np.linalg.norm(state), 1.0)


@needs_n2
@pytest.mark.parametrize("flags, described", [
    ([], "connectivity all_to_all, interaction_pairs (aa, ab) None, optimize False"),
    (["--ucj_interaction_pairs_connectivity", "heavy_hex", "--ucj_compressed_double_factorization"],
     "connectivity heavy_hex, interaction_pairs (aa, ab) ([(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), "
     "(8, 9)], [(0, 0), (4, 4), (8, 8)]), optimize True"),
])
def test_cli_options_reach_ffsim_and_are_described_on_stderr(tmp_path, flags, described):
    out = tmp_path / "sampled.txt"
    result = subprocess.run([sys.executable, os.path.join(REPO, "standard_sqd.py"), *N2_FILES, "--reps", "3", "--shots", "200",
                             "--seed", "1", "--sample_only", "--sample_output", str(out), *flags],
                            capture_output=True, text=True, cwd=REPO)
    assert result.returncode == 0, result.stderr
    assert described in result.stderr
    assert "UCJ operator" not in result.stdout and out.exists()
