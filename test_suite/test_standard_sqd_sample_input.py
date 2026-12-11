"""standard_sqd.py --sample_input: a stored draw is read back as the same determinants, and refused when it is another draw."""
import os
import subprocess
import sys

import numpy as np
import pytest

REPO = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, REPO)
import standard_sqd  # noqa: E402

N2_14O = os.path.join(REPO, "hamiltonians/N2_at_different_stretch_distances/14o/minimal_examples_no_cheating_orbenes")
N2_14O_FILES = [os.path.join(N2_14O, f"n2_1_10_ccpvdz_14o10e{tail}") for tail in ("_FCIDUMP", "_t1.txt", "_t2.npy")]
IDENTITY = dict(fcidump_sha256="a", ccsd_sha256=["b", "c"], reps=1, connectivity="all_to_all",
                compressed_double_factorization=False, shots=10, seed=1, pick_top_sds=False)


def strings_of(norb, nelec):
    import ffsim
    addresses = np.arange(ffsim.dim(norb, nelec))
    return ffsim.addresses_to_strings(addresses, norb, nelec, bitstring_type=ffsim.BitstringType.STRING)


def test_a_written_sample_is_read_back_as_the_same_alpha_and_beta_strings(tmp_path):
    norb, nelec = 5, (2, 2)
    strings = strings_of(norb, nelec)
    path = str(tmp_path / "sample.txt")
    standard_sqd.write_sample(path, strings, IDENTITY)
    expected = [standard_sqd.ffsim_string_to_alpha_beta(s, norb) for s in strings]
    assert standard_sqd.read_sample(path, IDENTITY, norb, nelec) == expected


def test_a_sample_whose_lines_wrap_is_read_back_the_same(tmp_path):
    norb, nelec = 20, (1, 1)          # 40 entries per determinant: numpy wraps the line at 75 characters
    strings = strings_of(norb, nelec)[:7]
    path = str(tmp_path / "sample.txt")
    standard_sqd.write_sample(path, strings, IDENTITY)
    assert len(open(path).read().splitlines()) > len(strings)
    assert standard_sqd.read_sample(path, IDENTITY, norb, nelec) == [standard_sqd.ffsim_string_to_alpha_beta(s, norb) for s in strings]


def test_a_sample_is_refused_when_its_identity_differs_or_is_missing(tmp_path):
    norb, nelec = 4, (2, 2)
    path = str(tmp_path / "sample.txt")
    standard_sqd.write_sample(path, strings_of(norb, nelec), IDENTITY)
    with pytest.raises(ValueError, match=r"\['seed', 'shots'\]"):
        standard_sqd.read_sample(path, {**IDENTITY, "seed": 2, "shots": 11}, norb, nelec)
    os.remove(path + standard_sqd.SAMPLE_IDENTITY_SUFFIX)
    with pytest.raises(ValueError, match="no .identity.json"):
        standard_sqd.read_sample(path, IDENTITY, norb, nelec)


def test_a_sample_with_the_wrong_electron_count_is_refused(tmp_path):
    norb = 4
    path = str(tmp_path / "sample.txt")
    standard_sqd.write_sample(path, strings_of(norb, (2, 2)), IDENTITY)
    with pytest.raises(ValueError, match="electrons"):
        standard_sqd.read_sample(path, IDENTITY, norb, (3, 1))


@pytest.mark.skipif(not all(os.path.exists(f) for f in N2_14O_FILES), reason="N2 14o files not on disk")
@pytest.mark.parametrize("split_spins", [False, True])
def test_reading_the_sample_gives_the_energy_and_dimensions_of_drawing_it(tmp_path, split_spins):
    sample = str(tmp_path / "sample.txt")
    command = [sys.executable, os.path.join(REPO, "standard_sqd.py"), *N2_14O_FILES, "--shots", "10000", "--reps", "1", "--seed", "5",
               "--eigensolver_tol", "1e-08", *(["--split_spins"] if split_spins else [])]
    run = lambda *extra: subprocess.run([*command, *extra], capture_output=True, text=True, check=True, cwd=REPO)
    drawn = run("--sample_output", sample)
    read = run("--sample_input", sample)
    assert "the UCJ circuit was not built" in read.stderr
    last = 3 if split_spins else 2          # the drawn and subspace dimensions, then the energy, to the last digit
    assert read.stdout.splitlines()[-last:] == drawn.stdout.splitlines()[-last:]
