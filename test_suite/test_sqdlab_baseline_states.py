"""sqdlab.baseline_states (the UCJ circuit, UCJ-SQD and HCI states rebuilt from their records) and the baselines of the per-round state
figures (sqdlab.figures_subspace_states_and_round_scores.nearest_hci).

Checked:
- a UCJ-SQD run rebuilt from its seed is standard_sqd.py's run (H4, random CCSD-like amplitudes, split spins on and off): the same drawn
  and subspace dimensions and the same energy, and its state passes the layout's energy check;
- an HCI state rebuilt at one threshold is run_pyci_hci's last iterate (dimension and energy) and passes the energy check;
- the full-space Hamiltonian takes a complex vector (the UCJ circuit state): its energy equals ffsim's;
- the HCI state drawn for a final subspace is, per seed, the one nearest in size by ratio, in the panel's frame when HCI ran in it;
- ``[diagnostics] baseline_state_analyses`` must be true or false.
"""
import os
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from sqdlab import baseline_states
from sqdlab import subspace_states as kernel
from sqdlab.figures_subspace_states_and_round_scores import nearest_hci

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH_H4 = os.path.join(ROOT, 'benchmark_parallelizations', 'bench_h4.fcidump')
needs_h4 = pytest.mark.skipif(not os.path.exists(BENCH_H4), reason='H4 benchmark FCIDUMP not present')


@pytest.fixture
def h4_amplitudes(tmp_path):
    """An H4 FCIDUMP with t1 / t2 files next to it, named as parameter_sweep_standard_sqd.py looks for them (random, t2 with the pair symmetry
    t2[i,j,a,b] = t2[j,i,b,a] of CCSD amplitudes)."""
    rng = np.random.default_rng(7)
    fcidump = tmp_path / 'h4_FCIDUMP'
    fcidump.write_bytes(open(BENCH_H4, 'rb').read())
    t1, t2 = .1 * rng.standard_normal((2, 2)), .1 * rng.standard_normal((2, 2, 2, 2))
    t2 = (t2 + t2.transpose(1, 0, 3, 2)) / 2
    np.savetxt(tmp_path / 'h4_t1.txt', t1)
    np.save(tmp_path / 'h4_t2.npy', t2)
    return fcidump


@needs_h4
@pytest.mark.parametrize('split_spins, soft_singlet_penalty', [(True, '0.2'), (True, 'none'), (False, '0.2'), (False, 'none')])
def test_a_rebuilt_ucj_sqd_run_is_standard_sqds_run(h4_amplitudes, split_spins, soft_singlet_penalty):
    fcidump, shots, seed, tol = h4_amplitudes, 40, 12345, 1e-10
    command = [sys.executable, os.path.join(ROOT, 'standard_sqd.py'), str(fcidump), str(fcidump.with_name('h4_t1.txt')),
               str(fcidump.with_name('h4_t2.npy')), '--reps', '2', '--shots', str(shots), '--seed', str(seed), '--eigensolver_tol', str(tol),
               '--soft_singlet_penalty', soft_singlet_penalty, *(['--split_spins'] if split_spins else [])]
    lines = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip().splitlines()
    sampled, dim, energy = (int(lines[-3]), int(lines[-2]), float(lines[-1])) if split_spins else (int(lines[-2]), int(lines[-2]), float(lines[-1]))

    t1, t2, rotation, files = baseline_states.ucj_amplitudes(None, fcidump)
    assert [f.name for f in files] == ['h4_t1.txt', 'h4_t2.npy']
    state = baseline_states.ucj_circuit_state(fcidump, t1, t2, rotation, 2)
    penalty = 0.0 if soft_singlet_penalty == 'none' else float(soft_singlet_penalty)
    rebuilt = baseline_states.ucj_sqd_state(state, fcidump, shots=shots, seed=seed, split_spins=split_spins, tol=tol,
                                            soft_singlet_penalty=penalty)
    assert (rebuilt['sampled'], rebuilt['dim']) == (sampled, dim)
    assert rebuilt['energy'] == pytest.approx(energy, abs=1e-9)
    hamiltonian = kernel.FullSpaceHamiltonian.from_fcidump(fcidump, (2, 2))
    addresses = kernel.string_addresses(rebuilt['alpha'], rebuilt['beta'], 4, (2, 2))
    assert hamiltonian.energy(kernel.embed(rebuilt['coefficients'], addresses, hamiltonian.size)) == pytest.approx(rebuilt['energy'], abs=1e-9)


@needs_h4
def test_a_rebuilt_hci_state_is_the_runs_last_iterate():
    from experiments.fe2s2_hci_seed_comparison import run_pyci_hci
    from sqdlab.baselines import hci_state
    system, settings = SimpleNamespace(nelec=(2, 2), af_blocks=None), {'tol': 1e-10}
    trajectory = run_pyci_hci(BENCH_H4, (2, 2), 1e-2, seed='hf', tol=1e-10)
    rebuilt = hci_state(BENCH_H4, system, settings, 'hf', 1e-2)
    assert rebuilt['dim'] == trajectory.num_dets.iloc[-1] < 36           # a selected space, not the whole one
    assert rebuilt['energy'] == pytest.approx(trajectory.energy.iloc[-1], abs=1e-12)
    hamiltonian = kernel.FullSpaceHamiltonian.from_fcidump(BENCH_H4, (2, 2))
    addresses = kernel.string_addresses(rebuilt['alpha'], rebuilt['beta'], 4, (2, 2))
    assert hamiltonian.energy(kernel.embed(rebuilt['coefficients'], addresses, hamiltonian.size)) == pytest.approx(rebuilt['energy'], abs=1e-9)


@needs_h4
def test_the_full_space_hamiltonian_takes_a_complex_vector():
    import ffsim
    rng = np.random.default_rng(3)
    vector = rng.standard_normal(36) + 1j * rng.standard_normal(36)
    vector /= np.linalg.norm(vector)
    mol = ffsim.MolecularData.from_fcidump(BENCH_H4)
    expected = np.vdot(vector, ffsim.linear_operator(mol.hamiltonian, norb=4, nelec=(2, 2)) @ vector).real
    assert kernel.FullSpaceHamiltonian.from_fcidump(BENCH_H4, (2, 2)).energy(vector) == pytest.approx(expected, abs=1e-12)


def test_the_hci_state_drawn_is_the_nearest_in_size_per_seed_and_frame():
    states = pd.DataFrame([dict(state='hci', system='a', frame='HF', hci_seed='hf', bag_size=n, eps=e) for n, e in [(1000, 1e-3), (4000, 1e-4), (9000, 1e-5)]]
                          + [dict(state='hci', system='a', frame='HF', hci_seed='af', bag_size=2500, eps=1e-4),
                             dict(state='hci', system='a', frame='NO', hci_seed='hf', bag_size=2000, eps=1e-4),
                             dict(state='hci', system='b', frame='HF', hci_seed='hf', bag_size=2000, eps=1e-4),
                             dict(state='ucj_sqd', system='a', frame='HF', hci_seed=None, bag_size=2000, eps=None)])
    found = nearest_hci(states, 'a', 'HF', 2100)
    assert found.set_index('hci_seed').bag_size.to_dict() == {'hf': 4000, 'af': 2500}       # by ratio: 4000 / 2100 < 2100 / 1000
    assert nearest_hci(states, 'a', 'HF', 5500).set_index('hci_seed').bag_size.to_dict() == {'hf': 4000, 'af': 2500}   # 5500 / 4000 < 9000 / 5500
    assert nearest_hci(states, 'a', 'NO', 9000).bag_size.tolist() == [2000]          # the panel's frame when HCI ran in it
    assert nearest_hci(states, 'c', 'HF', 2000).empty


def test_baseline_state_analyses_must_be_a_flag(tmp_path):
    from sqdlab.config import ConfigError, _check_analysis
    with pytest.raises(ConfigError, match='baseline_state_analyses'):
        _check_analysis({'diagnostics': {'baseline_state_analyses': 'yes'}}, set(), set())
