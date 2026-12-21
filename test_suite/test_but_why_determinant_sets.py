"""notebooks/but_why/determinant_sets.py: a UCJ sample file in interleaved orbital order is read with bit p as orbital p."""
import os
import sys

REPO = os.path.join(os.path.dirname(__file__), "..")
sys.path[:0] = [REPO, os.path.join(REPO, "notebooks")]
from but_why import determinant_sets as ds  # noqa: E402
from but_why import systems  # noqa: E402


SAMPLE = "[1 0 0 1 1 0 0 1]\n[1 1 0 0 0 0 1 1]\n"      # norb 4, a0 b0 a1 b1 ...: (alpha, beta) = (0b0101, 0b1010) and (0b1001, 0b1001)


def test_a_ucj_sample_file_in_interleaved_occupation_order_is_read_as_bit_p_is_orbital_p(tmp_path):
    path = tmp_path / "sample.txt"
    path.write_text(SAMPLE)
    alpha, beta = systems.from_keys(ds.ucj_spaces(path, 4, (2, 2))["raw"])
    assert sorted(zip(alpha.tolist(), beta.tolist())) == [(5, 10), (9, 9)]
