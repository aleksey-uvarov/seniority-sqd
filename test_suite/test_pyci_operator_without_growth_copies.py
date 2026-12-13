"""PyCI operators built into reserved room: the excitation count is the longest row, and the operator equals pyci.sparse_op
bit for bit, built at once or extended in steps."""
import os
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import pyci  # noqa: E402
from pyscf import ao2mo, gto, scf, tools  # noqa: E402

import utils_sample_reallocation_optimized as sampler  # noqa: E402


@pytest.fixture(scope="module")
def h6_path(tmp_path_factory: pytest.TempPathFactory) -> str:
    mol = gto.M(atom="; ".join(f"H 0 0 {1.4 * i}" for i in range(6)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    path = str(tmp_path_factory.mktemp("h6") / "h6_1.4")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff), 6, 6,
                                 nuc=mf.energy_nuc(), ms=0)
    return path


def _arrays(op) -> tuple:
    return (op.shape, op.size, np.array(op.data(), copy=True), np.array(op.indices(), copy=True),
            np.array(op.indptr(), copy=True))


def _assert_same_operator(got, expected) -> None:
    for a, b in zip(_arrays(got), _arrays(expected)):
        assert (np.array_equal(a, b) if isinstance(a, np.ndarray) else a == b)


@pytest.mark.parametrize("n_up, n_dn", [(3, 3), (4, 2)])
def test_every_row_of_the_full_space_has_the_excitation_count_plus_the_diagonal(h6_path: str, n_up: int, n_dn: int) -> None:
    ham = pyci.hamiltonian(h6_path)
    wfn = pyci.fullci_wfn(ham.nbasis, n_up, n_dn)
    wfn.add_all_dets()
    row_lengths = np.diff(np.asarray(pyci.sparse_op(ham, wfn, symmetric=False).indptr()))
    assert set(row_lengths.tolist()) == {sampler.determinants_reached_by_single_and_double_excitations(6, n_up, n_dn) + 1}


def test_built_at_once_or_extended_in_steps_it_is_pyci_sparse_op_bit_for_bit(h6_path: str) -> None:
    ham = pyci.hamiltonian(h6_path)
    full = pyci.fullci_wfn(ham.nbasis, 3, 3)
    full.add_all_dets()
    dets = full.to_det_array()[np.random.default_rng(0).permutation(len(full))]
    wfn = pyci.fullci_wfn(ham.nbasis, 3, 3)
    op = None
    for end in (1, 37, 150, len(dets)):
        for det in dets[len(wfn):end]:
            wfn.add_det(det)
        if op is None:
            op = sampler.new_pyci_operator_without_growth_copies(ham, wfn)
        else:
            sampler.extend_pyci_operator_without_growth_copies(op, ham, wfn)
        _assert_same_operator(op, pyci.sparse_op(ham, wfn))
        _assert_same_operator(sampler.new_pyci_operator_without_growth_copies(ham, wfn), pyci.sparse_op(ham, wfn))
