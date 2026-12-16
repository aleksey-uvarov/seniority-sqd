"""Fixed-sector angle references can be one determinant without solving a seniority space."""
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import main as M
import per_csf_thetas
import seed_reference_determinant as seed_module

H4 = ROOT / 'benchmark_parallelizations/bench_h4.fcidump'


def test_single_determinant_reference_uses_its_diagonal_without_a_sector_solve(monkeypatch):
    import pyci
    _, ecore, one, two, _, nelec, _ = M.load_molecular_data(str(H4), orbene_source='diag_h1')
    seed = seed_module.parse('aabb', 4, nelec, 0, 3, [0, 2, 4])

    def forbidden(*args, **kwargs):
        raise AssertionError('a determinant reference must not diagonalize a seniority space')

    monkeypatch.setattr(per_csf_thetas, 'build_seniority_reference_state', forbidden)
    reference, info = M.en_csf_reference_state(False, None, 4, nelec, 0, 3, ecore, one, two, 1,
                                              reference_determinant=seed)
    ham = pyci.hamiltonian(str(H4))
    wfn = pyci.fullci_wfn(4, 2, 2)
    wfn.add_det([3, 12])
    expected = pyci.sparse_op(ham, wfn).get_element(0, 0) + ham.ecore
    assert len(reference[0]) == info['ref_ndets'] == info['ref_ncsf'] == 1
    assert info['E_ref'] == pytest.approx(expected, abs=1e-12)
    assert np.array_equal(reference[0][0], [1, 0, 1, 0, 0, 1, 0, 1])


@pytest.mark.parametrize('extra', [['--theta_ref_seniority', '4'], ['--theta_ref_hf'],
                                  ['--sector_admission_scorer', 'support_residual_norm']])
def test_fixed_reference_rejects_a_conflicting_reference_or_sector_admission(extra):
    args = M.make_parser().parse_args([str(H4), '0', '3', '0', '3', '--shots', '64',
                                      '--pair_amplitude_source', 'en-csf', '--theta_ref_determinant', 'aabb', *extra])
    with pytest.raises(ValueError, match='theta_ref_determinant'):
        M.validate_arguments(args)


def test_fixed_sector_cli_keeps_all_sectors_and_cache_replays_identical_draws(tmp_path):
    env = {**os.environ, 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'PYCI_NUM_THREADS': '1'}
    samples = []
    for name in ['cold', 'warm']:
        sample = tmp_path / f'{name}.txt'
        command = [sys.executable, str(ROOT / 'main.py'), str(H4), '0', '3', '0', '3',
                   '--shots', '64', '--seed', '7', '--nparal', '1', '--pair_amplitude_source', 'en-csf',
                   '--theta_ref_determinant', 'aabb', '--orbene_source', 'diag_h1',
                   '--en_csf_angle_cap_magnitude', 'fifth_pi',
                   '--mp2_ampld_thrsh', '0', '--ucsf_pair_excitation_order', 'fermi_level_distance',
                   '--cache_dir', str(tmp_path / 'cache'), '--output_dir', str(tmp_path / name),
                   '--sample_only', '--sample_output', str(sample)]
        done = subprocess.run(command, cwd=ROOT, env=env, capture_output=True, text=True, check=True)
        samples.append(sample.read_bytes())
        if name == 'cold':
            assert '[ANGLE_REFERENCE] determinant=aabb ndets=1' in done.stdout
        else:
            assert 'Loaded 8 UCSFs from cache' in done.stdout
    assert samples[0] == samples[1]
    manifests = list((tmp_path / 'cache').rglob('manifest.json'))
    assert any('det_aabb' in json.dumps(json.loads(f.read_text())) for f in manifests)
    from sqdlab.sweep import cache_key
    knobs = dict(csf_space='0-3', ucsf_space='0-3', senset='0-2-4', angles='en-csf',
                 theta_ref_determinant='aabb', orbene='diag_h1', mp2_thrsh=0.0,
                 en_csf_angle_cap_magnitude='fifth_pi', pair_order='fermi_level_distance')
    predicted = cache_key(H4, knobs)
    assert (tmp_path / 'cache' / predicted / 'manifest.json').is_file()
    assert predicted != cache_key(H4, {k: v for k, v in knobs.items() if k != 'theta_ref_determinant'})
