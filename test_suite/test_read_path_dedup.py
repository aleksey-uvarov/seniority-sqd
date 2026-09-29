"""
test_suite/test_read_path_dedup.py
----------------------------------
Regression tests for the --read_only --enrich_samples determinant keys.

main.read_sds_from_file used to stamp each determinant with (alpha_str << norb) | beta_str, while
utilcsf.check_and_enrich_ucsf stamps the partners it creates with int(binary string of the
interleaved occupation vector).  main.py deduplicates the union on that stamp (sd[1][0]), so two
DIFFERENT determinants with the same stamp were merged and one was silently dropped.
"""

import itertools
import os
import sys

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import main as m  # noqa: E402
import utilcsf as u  # noqa: E402


def _interleaved_int(sd):
    return int("".join(str(int(x)) for x in sd), 2)


def _all_ms0_dets(norb, nelec_each):
    """Every determinant with nelec_each alpha and nelec_each beta electrons, interleaved."""
    dets = []
    for alpha in itertools.combinations(range(norb), nelec_each):
        for beta in itertools.combinations(range(norb), nelec_each):
            sd = np.zeros(2 * norb)
            for p in alpha:
                sd[2 * p] = 1
            for p in beta:
                sd[2 * p + 1] = 1
            dets.append(sd)
    return dets


def test_key_matches_the_one_enrichment_uses():
    for sd in _all_ms0_dets(4, 2):
        assert m._sd_to_decimal(sd) == _interleaved_int(sd)


def test_key_is_injective():
    dets = _all_ms0_dets(5, 2)
    keys = {m._sd_to_decimal(sd) for sd in dets}
    assert len(keys) == len(dets)


def test_key_handles_more_than_64_spin_orbitals():
    sd = np.zeros(80)
    sd[[0, 1, 78, 79]] = 1
    assert m._sd_to_decimal(sd) == _interleaved_int(sd)


def test_spin_flip_partners_get_different_keys():
    # X = alpha on orbital 0, beta on orbital 1 ; Y = its spin-flip partner.
    # Under the old packing the reader gave X key 6 and enrichment gave Y key 6.
    X = np.array([1., 0., 0., 1.])
    Y = np.array([0., 1., 1., 0.])
    assert m._sd_to_decimal(X) != _interleaved_int(Y)
    assert m._sd_to_decimal(Y) != _interleaved_int(X)


def test_read_then_enrich_dedup_keeps_every_distinct_determinant(tmp_path):
    """The read-only block of main(): the read SDs plus their enrichment, deduplicated on sd[1][0]."""
    norb = 4
    dets = _all_ms0_dets(norb, 2)
    rng = np.random.default_rng(0)
    chosen = [dets[k] for k in rng.choice(len(dets), size=len(dets) // 2, replace=False)]
    path = tmp_path / "sds.txt"
    with open(path, "w") as f:
        for sd in chosen:
            np.savetxt(f, sd.reshape(1, -1), fmt="%.1f")

    read = m.read_sds_from_file(str(path))
    assert len(read) == len(chosen)

    union = list(read)                       # keys stamped by the reader
    for sd in read:
        union.extend(u.check_and_enrich_ucsf(sd))   # keys stamped by enrichment (or the reader, for the input)
    distinct = {tuple(int(x) for x in sd[0][0]) for sd in union}
    kept = {}
    for sd in union:
        kept.setdefault(sd[1][0], sd)

    assert len(kept) == len(distinct)        # no distinct determinant merged away, no duplicate kept
    assert {tuple(int(x) for x in sd[0][0]) for sd in kept.values()} == distinct
