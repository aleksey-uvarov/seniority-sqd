"""The representation invariant for determinant phases (utils_sample_reallocation_optimized.InterleavedDeterminantVector).

PyCI's vectors are in its alpha-string-then-beta-string convention; Helm_between_SDs and the CSF/UCSF coefficients use the
interleaved one. Checked:
- the physics: on full CI for H4, <psi_0|H|psi_0> from Helm_between_SDs with the converted vector equals PyCI's E_0, and
  with PyCI's raw vector it does not (H4 has determinants of both phases, so the check can fail);
- the type: only from_pyci builds one, it is read-only, and _h_coupling_to_bag refuses bare arrays;
- _h_coupling_to_bag through the type equals the explicit sum over the converted vector.
"""
import os
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import utils_sample_reallocation_optimized as sampler  # noqa: E402
from utils_sample_reallocation_optimized import InterleavedDeterminantVector  # noqa: E402

BENCH_H4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")


@pytest.fixture(scope="module")
def h4():
    if not os.path.exists(BENCH_H4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    import pyci
    import main as M
    _, Enuc, obt, tbt, _, nelec, obt_spatial = M.load_molecular_data(BENCH_H4, orbene_source="diag_h1")
    ham = pyci.hamiltonian(BENCH_H4)
    wfn = pyci.fullci_wfn(ham.nbasis, nelec // 2, nelec - nelec // 2)
    wfn.add_all_dets()
    energies, vectors = pyci.sparse_op(ham, wfn).solve(n=1, tol=1e-12)
    dets = wfn.to_det_array()
    occupations = np.array([M.ab_bitstrings_to_spinorb(int(a[0]), int(b[0]), ham.nbasis) for a, b in dets], dtype=float)
    return dict(Enuc=Enuc, obt=obt, tbt=tbt, E0=float(energies[0]), psi=vectors[0], occupations=occupations)


def _energy(h4, coefficients):
    from utilcsf import Helm_between_SDs
    occ = h4["occupations"]
    H = np.array([[Helm_between_SDs(h4["Enuc"], h4["obt"], h4["tbt"], a, b, lrdm=False) for b in occ] for a in occ])
    return float(coefficients @ H @ coefficients)


def test_the_converted_vector_gives_pycis_energy_and_the_raw_one_does_not(h4):
    phases = sampler.pyci_to_interleaved_phase(h4["occupations"])
    assert (phases < 0).any() and (phases > 0).any()           # both phases occur, so the check is sensitive
    psi = InterleavedDeterminantVector.from_pyci(h4["occupations"], h4["psi"])
    assert _energy(h4, psi.coefficients) == pytest.approx(h4["E0"], abs=1e-10)
    assert abs(_energy(h4, h4["psi"]) - h4["E0"]) > 1e-4


def test_only_from_pyci_builds_one_and_it_is_read_only(h4):
    with pytest.raises(TypeError):
        InterleavedDeterminantVector(h4["occupations"], h4["psi"])
    psi = InterleavedDeterminantVector.from_pyci(h4["occupations"], h4["psi"])
    with pytest.raises(ValueError):
        psi.coefficients[0] = 1.0
    with pytest.raises(AttributeError):
        psi.coefficients = np.zeros(3)
    with pytest.raises(ValueError):
        InterleavedDeterminantVector.from_pyci(h4["occupations"][0], h4["psi"][:1])


def test_the_coupling_takes_only_the_typed_vector_and_equals_the_explicit_sum(h4):
    from utilcsf import Helm_between_SDs
    args = sampler.ReoptScorerArgs(Enuc=h4["Enuc"], obt=h4["obt"], tbt=h4["tbt"])
    bag, candidate = h4["occupations"][:-1], h4["occupations"][-1]
    psi = InterleavedDeterminantVector.from_pyci(bag, h4["psi"][:-1])
    with pytest.raises(TypeError):
        sampler._h_coupling_to_bag(args, candidate, h4["psi"][:-1], coeff_floor=0.0)
    explicit = sum(c * Helm_between_SDs(h4["Enuc"], h4["obt"], h4["tbt"], candidate, d, lrdm=False)
                   for c, d in zip(psi.coefficients, bag))
    assert sampler._h_coupling_to_bag(args, candidate, psi, coeff_floor=0.0) == pytest.approx(explicit, abs=1e-12)


def test_it_pickles_and_does_not_alias_the_callers_arrays(h4):
    import pickle
    occupations = h4["occupations"].copy()
    psi = InterleavedDeterminantVector.from_pyci(occupations, h4["psi"])
    occupations[0, 0] = 7.0
    assert psi.occupations[0, 0] != 7.0
    back = pickle.loads(pickle.dumps(psi))
    assert np.array_equal(back.coefficients, psi.coefficients) and np.array_equal(back.occupations, psi.occupations)
