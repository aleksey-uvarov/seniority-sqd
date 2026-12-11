"""experiments.fe2s2_hci_seed_comparison.grow_pyci_hci_spin_completed (owner, 2026-12-11): HCI with the set spin completed after every iteration."""
from math import comb

import numpy as np
import pytest

pyci = pytest.importorskip('pyci')
from test_suite.study_data import load_study_or_skip  # noqa: E402

from experiments.fe2s2_hci_seed_comparison import grow_pyci_hci_spin_completed, run_pyci_hci  # noqa: E402


def test_the_final_set_is_spin_complete_and_its_energy_is_the_lowest_root_of_that_set():
    system = load_study_or_skip('studies/n2_10o_rounds_and_shots_decided_during_the_run_grid.toml').systems['1.10']
    path = system.fcidump('HF')
    trajectory, wfn, vector = grow_pyci_hci_spin_completed(str(path), system.nelec, 1e-2, seed='hf')
    plain = run_pyci_hci(str(path), system.nelec, 1e-2, seed='hf')
    dets = wfn.to_det_array()[:, :, 0]
    closed, opened = dets[:, 0] & dets[:, 1], dets[:, 0] ^ dets[:, 1]
    patterns = {}
    for c, o in zip(closed.tolist(), opened.tolist()):
        patterns.setdefault((c, o), 0)
        patterns[(c, o)] += 1
    assert all(count == comb(bin(o).count('1'), bin(o).count('1') // 2) for (c, o), count in patterns.items())     # every spatial pattern holds all its M_S = 0 assignments
    assert len(wfn) == trajectory.num_dets.iloc[-1] > plain.num_dets.iloc[-1]
    hamiltonian = pyci.hamiltonian(str(path))
    again = pyci.fullci_wfn(hamiltonian.nbasis, *system.nelec)
    for alpha, beta in zip(dets[:, 0].tolist(), dets[:, 1].tolist()):
        again.add_det([alpha, beta])
    energy = pyci.sparse_op(hamiltonian, again).solve(n=1, tol=1e-9)[0][0]
    assert np.isclose(trajectory.energy.iloc[-1], energy, atol=1e-9) and trajectory.energy.is_monotonic_decreasing
