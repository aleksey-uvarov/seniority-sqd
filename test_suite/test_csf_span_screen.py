"""main.py --csf_span_weight_threshold (csf_span_screen.py): Q-SENSE's epsilon_1 screen over the CSFs main.py builds.

On H2O (6o, 8e; 31 CSFs, seniority <= 4):
- the PyCI span ground state equals a dense diagonalization of Helm_between_CSFs in the same CSF basis (an independent phase convention);
- the CSFs with zero span weight are exactly the patterns with zero FCI weight (wrong point-group symmetry), and the others are not tiny;
- the screen keeps the CSFs above the threshold, in order, with their SOMO/DMO lists;
- main.py screens before the UCSFs are built.
- the solve's start sector is checked against a random start: a start in a sector without the span's ground state is refused.
Plus the plumbing: the UCSF cache key carries the threshold only when it is set, and the sweep driver and sqdlab forward and key it
(including the report's cache lookup that dates a run's angles).
"""
import json
import os
import subprocess
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _p in (_ROOT, os.path.join(_ROOT, "experiments")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from pyscf import fci  # noqa: E402
from pyscf.fci import cistring  # noqa: E402
from pyscf.tools import fcidump  # noqa: E402

import csf_ucsf_cache  # noqa: E402
from csf_span_screen import csf_span_ground_state, screen_csfs, span_ground_state_in_start_sector  # noqa: E402

H2O = os.path.join(_ROOT, "hamiltonians", "H2O_Symmetric_stretches", "h2o_0_96_ccpvdz_6o8e_FCIDUMP")


@pytest.fixture(scope="module")
def h2o():
    from main import CSFs, load_molecular_data
    csfs, somo_dmo = CSFs(6, 8, 0, 5, 4, l_pair_ex=False, l_single_spin_coupling=True)
    _, Enuc, obt, tbt, _, _, _ = load_molecular_data(H2O, orbene_source="diag_h1")
    energy, weights = csf_span_ground_state(csfs, H2O, 8)
    return dict(csfs=csfs, somo_dmo=somo_dmo, Enuc=Enuc, obt=obt, tbt=tbt, energy=energy, weights=weights)


def test_span_ground_state_matches_a_dense_utilcsf_diagonalization(h2o):
    import utilcsf
    csfs = h2o["csfs"]
    hmat = np.array([[utilcsf.Helm_between_CSFs(h2o["Enuc"], h2o["obt"], h2o["tbt"], bra, ket) for ket in csfs] for bra in csfs])
    energies, vectors = np.linalg.eigh(hmat)
    assert len(csfs) == 31
    assert h2o["energy"] == pytest.approx(energies[0], abs=1e-9)
    np.testing.assert_allclose(h2o["weights"], vectors[:, 0] ** 2, atol=1e-9)


def test_zero_span_weight_is_zero_fci_weight_on_the_pattern(h2o):
    data = fcidump.read(H2O)
    _, civec = fci.direct_spin1.kernel(data["H1"], data["H2"], data["NORB"], (4, 4), ecore=data["ECORE"], tol=1e-12)
    strings = cistring.make_strings(range(data["NORB"]), 4)
    pattern_weight = np.bincount((strings[:, None] ^ strings[None, :]).ravel(), weights=civec.ravel() ** 2,
                                 minlength=1 << data["NORB"])
    patterns = np.array([sum(1 << p for p in somo) for somo, _ in h2o["somo_dmo"]])
    zero = h2o["weights"] < 1e-16
    assert zero.sum() == 23                                   # C2v: 23 of the 31 patterns have the wrong symmetry
    assert pattern_weight[patterns[zero]].max() < 1e-20
    assert h2o["weights"][~zero].min() > 1e-6 and pattern_weight[patterns[~zero]].min() > 1e-8


def test_screen_keeps_the_csfs_above_the_threshold_in_order(h2o):
    threshold = 1e-4
    kept, kept_somo_dmo, weights = screen_csfs(h2o["csfs"], h2o["somo_dmo"], H2O, 8, threshold)
    expected = np.flatnonzero(weights > threshold)
    assert 0 < len(expected) < 8
    assert [id(c) for c in kept] == [id(h2o["csfs"][i]) for i in expected]
    assert kept_somo_dmo == [h2o["somo_dmo"][i] for i in expected]


def test_the_weights_are_solved_once_per_csf_cache_entry_whatever_the_threshold(h2o, tmp_path, monkeypatch):
    import csf_span_screen
    entry = tmp_path / "csf__entry"
    entry.mkdir()
    first = screen_csfs(h2o["csfs"], h2o["somo_dmo"], H2O, 8, 1e-4, str(entry))
    assert [p.name for p in entry.iterdir()] == [f"csf_span_weights_tol{csf_span_screen.SPAN_TOL:g}.npy"]
    np.testing.assert_array_equal(first[2], h2o["weights"])

    def no_solve(*args, **kwargs):
        raise AssertionError("solved again although the weights are cached")
    monkeypatch.setattr(csf_span_screen, "csf_span_ground_state", no_solve)
    for threshold in (1e-4, 1e-12):
        kept, _, weights = screen_csfs(h2o["csfs"], h2o["somo_dmo"], H2O, 8, threshold, str(entry))
        np.testing.assert_array_equal(weights, h2o["weights"])
        assert [id(c) for c in kept] == [id(h2o["csfs"][i]) for i in np.flatnonzero(h2o["weights"] > threshold)]
    with pytest.raises(ValueError, match="not the weights of this CSF entry"):
        screen_csfs(h2o["csfs"][:-1], h2o["somo_dmo"][:-1], H2O, 8, 1e-4, str(entry))


def test_main_screens_before_the_ucsfs_are_built(tmp_path):
    out = subprocess.run(
        [sys.executable, os.path.join(_ROOT, "main.py"), H2O, "0", "5", "0", "5", "--max_seniority", "4", "--shots", "1000",
         "--pair_amplitude_source", "en-csf", "--theta_ref_seniority", "0", "--orbene_source", "diag_h1", "--seed", "3",
         "--csf_span_weight_threshold", "1e-12", "--output_dir", str(tmp_path)],
        cwd=_ROOT, capture_output=True, text=True, timeout=600)
    assert out.returncode == 0, out.stderr[-2000:]
    assert "CSF-span screen: kept 8 of 31 CSFs" in out.stdout
    assert "Qty of UCSFs 8" in out.stdout


def test_main_keeps_the_weights_in_the_csf_cache_entry(tmp_path):
    cache = tmp_path / "cache"
    for threshold, kept in (("1e-12", 8), ("1e-4", None)):
        out = subprocess.run(
            [sys.executable, os.path.join(_ROOT, "main.py"), H2O, "0", "5", "0", "5", "--max_seniority", "4", "--shots", "1000",
             "--pair_amplitude_source", "en-csf", "--theta_ref_seniority", "0", "--orbene_source", "diag_h1", "--seed", "3",
             "--csf_span_weight_threshold", threshold, "--cache_dir", str(cache), "--output_dir", str(tmp_path / threshold)],
            cwd=_ROOT, capture_output=True, text=True, timeout=600)
        assert out.returncode == 0, out.stderr[-2000:]
        assert kept is None or f"CSF-span screen: kept {kept} of 31 CSFs" in out.stdout
    assert [p.parent.name.startswith("csf__") for p in cache.glob("*/csf_span_weights_tol*.npy")] == [True]


def test_ucsf_cache_key_carries_the_threshold_only_when_set():
    _, fields = csf_ucsf_cache.csf_cache_key("fp", 8, 6, 0, 5, None, 4, "h2o")
    args = (fields, "diag_h1", None, 0, 5, 0.0, False, "h2o", "en-csf", 0, False)
    unscreened = csf_ucsf_cache.ucsf_cache_key(*args)
    assert csf_ucsf_cache.ucsf_cache_key(*args, csf_span_weight_threshold=None) == unscreened
    assert "csf_span_weight_threshold" not in unscreened[1]
    screened = csf_ucsf_cache.ucsf_cache_key(*args, csf_span_weight_threshold=1e-12)
    assert screened[0] != unscreened[0] and "__csfspan1e-12__" in screened[0]
    assert csf_ucsf_cache.ucsf_cache_key(*args, csf_span_weight_threshold=1e-14)[0] != screened[0]


def test_sweep_driver_keys_it_and_forwards_it_only_when_set(monkeypatch):
    import parameter_sweep_naive_grid_search as sw
    base = {"input_molecule": "x", "shots": 10, "seed": 1}
    assert sw.config_to_key(base) == sw.config_to_key({**base, "csf_span_weight_threshold": None})
    assert sw.config_to_key(base) != sw.config_to_key({**base, "csf_span_weight_threshold": 1e-12})
    commands = []

    class _Result:
        returncode = 0
        stdout = "Generated 1 CSFs\n1\n-1.0\n"
        stderr = ""

    monkeypatch.setattr(sw.subprocess, "run", lambda cmd, **kwargs: commands.append(cmd) or _Result())
    for value in (None, 1e-12):
        sw.run_single_experiment(dict(
            input_molecule=H2O, lowest_mo_csf=0, highest_mo_csf=5, lowest_mo_ucsf=0, highest_mo_ucsf=5, max_seniority=4,
            shots=1000, mp2_ampld_thrsh=0.0, nparal=1, pair_amplitude_source="mp2", avo=False, seed=5,
            csf_span_weight_threshold=value))
    assert "--csf_span_weight_threshold" not in commands[0]
    assert commands[1][commands[1].index("--csf_span_weight_threshold") + 1] == "1e-12"


def test_sqdlab_encodes_it_and_keys_the_warm_up_cache_like_main():
    from pathlib import Path
    from sqdlab.registry import KNOBS
    from sqdlab.sweep import cache_key
    knob = KNOBS["csf_span_weight_threshold"]
    assert knob.argv([1e-12]) == ["--csf-span-weight-threshold", "1e-12"] and knob.ucsf_key and not knob.defaults()
    values = dict(csf_space="0-5", ucsf_space="0-5", senset="0-2-4", angles="en-csf", theta_ref="0", orbene="diag_h1")
    _, fields = csf_ucsf_cache.csf_cache_key(csf_ucsf_cache.file_fingerprint(H2O), 8, 6, 0, 5, None, 4, Path(H2O).stem)
    expected = csf_ucsf_cache.ucsf_cache_key(fields, "diag_h1", None, 0, 5, 0.0, False, Path(H2O).stem, "en-csf", 0, False,
                                             csf_span_weight_threshold=1e-12)[0]
    assert cache_key(Path(H2O), {**values, "csf_span_weight_threshold": 1e-12}) == expected
    assert cache_key(Path(H2O), values) != expected


def test_report_angle_window_lookup_finds_screened_cache_entries():
    """sqdlab.legacy.windows rebuilds a run's UCSF key to date its angles; a screened run's key carries the threshold."""
    from pathlib import Path
    from sqdlab.legacy.windows import _expected_keys_for
    rel = os.path.relpath(H2O, _ROOT)
    args = (rel, None, "0-5", "0-5", "0-2-4", "en-csf", "0", False, "diag_h1", 0.0, False)
    _, fields = csf_ucsf_cache.csf_cache_key(csf_ucsf_cache.file_fingerprint(H2O), 8, 6, 0, 5, None, 4, Path(H2O).stem)
    for threshold in (None, 1e-12):
        _, key_fields = csf_ucsf_cache.ucsf_cache_key(fields, "diag_h1", None, 0, 5, 0.0, False, Path(H2O).stem, "en-csf", 0, False,
                                                      csf_span_weight_threshold=threshold)
        keys = _expected_keys_for(*args, threshold)
        assert any(json.loads(k).get("csf_span_weight_threshold") == threshold for k in keys)
        assert ('"csf_span_weight_threshold"' in " ".join(keys)) == (threshold is not None)


def _two_sectors(ground_first: bool):
    """Block-diagonal symmetric matrix, two 40-dim sectors: G holds the lowest eigenvalue but no low diagonal; L holds the lowest
    diagonal entry (-1) but a higher lowest eigenvalue. ``ground_first`` puts the lowest diagonal entry in G instead."""
    import scipy.sparse as sparse
    rng = np.random.default_rng(7)
    g = rng.standard_normal((40, 40)); g = (g + g.T) / 2; np.fill_diagonal(g, 0.0)
    low = np.diag(np.linspace(-1.0, 1.0, 40)) + 0.01 * np.eye(40, k=1) + 0.01 * np.eye(40, k=-1)
    if ground_first:
        g[0, 0] = -2.0
    return sparse.csr_matrix(sparse.block_diag([g, low])), np.linalg.eigvalsh(g)[0]


def test_a_start_outside_the_ground_sector_is_refused():
    span, _ = _two_sectors(ground_first=False)
    with pytest.raises(ValueError, match="symmetry sector does not hold the ground state"):
        span_ground_state_in_start_sector(span)


def test_a_start_in_the_ground_sector_passes_with_zero_weight_elsewhere():
    span, ground = _two_sectors(ground_first=True)
    energy, vector = span_ground_state_in_start_sector(span)
    assert energy == pytest.approx(ground, abs=1e-8)
    assert np.abs(vector[40:]).max() < 1e-12
