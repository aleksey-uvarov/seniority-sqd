"""UCJ sampling is expressed in the one declared input Hamiltonian basis."""
import hashlib
import json

import numpy as np
from test_suite.study_data import load_study_or_skip
import pytest

from sqdlab.prepare_ucj import load_preparation


def test_ucj_state_rotation_preserves_molecular_expectation():
    import ffsim
    from pyscf import ao2mo, gto
    # Actual molecular integrals, orthogonalized AO input basis; no SCF/CCSD run.
    mol = gto.M(atom='H 0 0 0; H 0 0 1; H 0 0 2; H 0 0 3', basis='sto-3g', verbose=0)
    eig, vec = np.linalg.eigh(mol.intor('int1e_ovlp'))
    orth = (vec / np.sqrt(eig)) @ vec.T
    h = orth.T @ (mol.intor('int1e_kin') + mol.intor('int1e_nuc')) @ orth
    g = ao2mo.restore(1, ao2mo.kernel(mol, orth), 4)
    c, _ = np.linalg.qr(np.random.default_rng(23).normal(size=(4, 4)))
    gr = np.einsum('ijkl,ia,jb,kc,ld->abcd', g, c, c, c, c, optimize=True)
    hin = ffsim.linear_operator(ffsim.MolecularHamiltonian(h, g, mol.energy_nuc()), 4, (2, 2))
    href = ffsim.linear_operator(ffsim.MolecularHamiltonian(c.T @ h @ c, gr, mol.energy_nuc()), 4, (2, 2))
    t1 = np.array([[.04, -.03], [.02, .01]])
    t2 = np.zeros((2, 2, 2, 2)); t2[0, 0, 0, 0] = -.1; t2[1, 1, 1, 1] = -.08
    op = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, t1=t1, n_reps=1)
    state = ffsim.apply_unitary(ffsim.hartree_fock_state(4, (2, 2)), op, 4, (2, 2))
    translated = ffsim.apply_orbital_rotation(state, c, 4, (2, 2))
    np.testing.assert_allclose(np.vdot(translated, hin @ translated), np.vdot(state, href @ state), atol=1e-11)
    wrong = ffsim.apply_orbital_rotation(state, c.T, 4, (2, 2))
    assert abs(np.vdot(wrong, hin @ wrong) - np.vdot(state, href @ state)) > .01
    assert not np.allclose(abs(translated)**2, abs(state)**2)


def test_bundle_checks_hamiltonian_and_convergence(tmp_path):
    dump = tmp_path / 'FCIDUMP'; dump.write_text('test Hamiltonian')
    metadata = {'fcidump_sha256': hashlib.sha256(dump.read_bytes()).hexdigest(), 'ccsd_converged': False}
    bundle = tmp_path / 'ccsd.npz'
    np.savez(bundle, t1=np.zeros((1, 1)), t2=np.zeros((1, 1, 1, 1)), rotation=np.eye(2), metadata=json.dumps(metadata))
    with pytest.raises(RuntimeError, match='did not converge'):
        load_preparation(bundle, dump)
    with pytest.warns(RuntimeWarning, match='did not converge'):
        load_preparation(bundle, dump, allow_nonconverged=True)
    dump.write_text('changed Hamiltonian')
    with pytest.raises(ValueError, match='does not match'):
        load_preparation(bundle, dump, allow_nonconverged=True)


@pytest.mark.parametrize('study_name,reference', [('old_adhoc_and_neg/n2', None), ('old_adhoc_and_neg/fe2s2', 'input'), ('old_adhoc_and_neg/h2o', 'input')])
def test_production_recipes_share_one_input_per_system(study_name, reference):
    from sqdlab.sweep import plan
    study = load_study_or_skip(f'studies/{study_name}_important_reruns.toml')
    # N2's UCJ experiment (split spins on, owner 2026-10-20) reads the CCSD sidecars next to each FCIDUMP, computed in the FCIDUMP's
    # own RHF orbitals, so it declares no preparation and samples on the QSENSE recipes' FCIDUMP. Fe2S2 keeps the input orbitals and
    # their Aufbau reference, like the earlier UCJ_SQD data, in its CASSCF frame and in the RHF-basis (reopt) form of the same Hamiltonian.
    # since 2026-11-26 a UCJ curve may be stored runs (a `dir` entry: the singlet-penalized replay), checked by its recorded calls
    ucj = [e for e in study.experiments.values() if e.driver == 'ucj']
    assert ucj
    qsense_input = {system: study.systems[system].fcidump(e.frame) for e in study.experiments.values()
                    if e.generate and e.driver == 'qsense' for system in e.systems}
    for exp in ucj:
        calls = ([(call.group, call.argv) for call in plan(study, exp, replicates=[1])] if exp.generate
                 else recorded_ucj_calls(exp.path))
        assert calls
        if reference is None:
            assert 'ccsd_reference' not in exp.knobs
            for group, argv in calls:
                assert '--ccsd-reference' not in argv
                assert argv[2].endswith(qsense_input[group])
            continue
        if exp.generate:
            assert exp.knobs['ccsd_reference'] == (reference,)
        for _, argv in calls:
            assert argv[argv.index('--ccsd-reference') + 1] == reference
            assert '--allow-nonconverged-ccsd' in argv


def recorded_ucj_calls(path: str) -> list[tuple[str, list[str]]]:
    """(system, argv) of every UCJ call a stored experiment's sweep manifest records; the system is the output's parent folder."""
    from pathlib import Path
    manifest = Path(__file__).resolve().parents[1] / path / 'sweep_manifest.jsonl'
    records = [json.loads(line) for line in manifest.read_text().splitlines()]
    return [(Path(r['argv'][r['argv'].index('--output_dir') + 1]).parent.name, r['argv'])
            for r in records if r.get('stage') == 'ucj' and 'argv' in r]


@pytest.mark.parametrize('name', ['old_adhoc_and_neg/n2', 'old_adhoc_and_neg/fe2s2', 'old_adhoc_and_neg/n2_important_reruns', 'old_adhoc_and_neg/fe2s2_important_reruns'])
def test_every_generation_recipe_uses_same_input_frame(name):
    """QSENSE recipes of a system share one input; only a UCJ comparison may run in another frame (Fe2S2's RHF-basis form of the Hamiltonian)."""
    from sqdlab.config import load_study
    study = load_study_or_skip(f'studies/{name}.toml')
    for system in study.systems:
        inputs = {study.systems[system].fcidump(e.frame) for e in study.experiments.values()
                  if e.generate and e.driver == 'qsense' and system in e.systems}
        assert len(inputs) <= 1
        if name.startswith('fe2s2') and inputs:
            assert next(iter(inputs)).startswith('hamiltonians/Fe2S2/FFP/')


def test_preparation_forwarded_to_ucj_process(monkeypatch):
    from types import SimpleNamespace
    from experiments import parameter_sweep_standard_sqd as driver
    commands = []
    def run(argv, **kwargs):
        commands.append(argv)
        return SimpleNamespace(returncode=0, stdout='12\n-1.0\n', stderr='')
    monkeypatch.setattr(driver.subprocess, 'run', run)
    result = driver.run_single_experiment('FCIDUMP', None, None, 1000, False, 1,
                                         ccsd_preparation='initialization.npz', allow_nonconverged_ccsd=True)
    assert result['status'] == 'success'
    assert '--ccsd_preparation' in commands[0]
    assert '--allow_nonconverged_ccsd' in commands[0]


def test_preparation_cache_reuses_amplitudes_without_writing_hamiltonian(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from pyscf.tools import fcidump
    from hamiltonians import make_fcidump_and_ccsd as source
    from sqdlab.prepare_ucj import prepare
    dump = tmp_path / 'FCIDUMP'; dump.write_text('unchanged input')
    mf = SimpleNamespace(mo_coeff=np.eye(2), e_tot=-1., converged=True)
    calls = []
    monkeypatch.setattr(fcidump, 'read', lambda _: {'NORB': 2, 'NELEC': 2, 'MS2': 0})
    monkeypatch.setattr(fcidump, 'to_scf', lambda _: mf)
    monkeypatch.setattr(source, 'freeze_reference_from_fcidump', lambda *a: None)
    def ccsd(*args):
        calls.append(args)
        return (SimpleNamespace(converged=True, e_tot=-1.1, max_cycle=300, conv_tol=1e-7),
                np.zeros((1, 1)), np.zeros((1, 1, 1, 1)))
    monkeypatch.setattr(source, 'run_ccsd', ccsd)
    first = prepare(dump, tmp_path / 'cache', 'input')
    second = prepare(dump, tmp_path / 'cache', 'input')
    assert first == second and len(calls) == 1
    assert dump.read_text() == 'unchanged input'
    assert list(tmp_path.rglob('*FCIDUMP*')) == [dump]
