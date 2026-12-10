"""The seed's angles under sector admission (bug ledger O-55, 2026-12-03).

Checked:
- a seed with no selected pair (H6 at the maximum attainable seniority) builds with no reference, no donor table and no angle
  code, and its states are the arrays of the old path (dense reference, donor lists);
- a seed with pairs (H6 at seniority 0) builds with no donor table, and its angles are those of the old path where the old
  path's rows were all direct;
- the seed's donors are its own rows: nothing depends on the order of the seed CSFs, and the donor lists are never built;
- a cache entry made when the seed borrowed from every sector (donor angles) is refused;
- the [THETA] line: ``ref=not_built_no_seed_pair`` for a seed without a pair, ``donors=seed_states`` otherwise, and the sweep
  driver parses the old and the new lines;
- main.py end to end on H4 with a seed of each kind, and with a cache entry holding donor angles.
"""
import glob
import json
import os
import subprocess
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _path in (_ROOT, os.path.join(_ROOT, "experiments")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from pyscf import ao2mo, gto, scf, tools  # noqa: E402

import per_csf_thetas  # noqa: E402

BENCH_H4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")
# what sector admission needs of the states it builds (main.validate_arguments)
ADMITTED_STATES = ["--en_csf_angle_reference", "previous_round_psi0", "--ucsf_pair_excitation_order", "two_state_lowering_vs_own_csf"]


@pytest.fixture(scope="module")
def h6(tmp_path_factory):
    import main as M
    mol = gto.M(atom="; ".join(f"H 0 0 {1.4 * i}" for i in range(6)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    path = str(tmp_path_factory.mktemp("h6") / "h6_seed_angles")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff), 6, 6,
                                 nuc=mf.energy_nuc(), ms=0)
    _, Enuc, obt, tbt, orbene, nelec, _ = M.load_molecular_data(path, orbene_source="diag_h1")
    return dict(M=M, path=path, Enuc=Enuc, obt=obt, tbt=tbt, orbene=orbene, nelec=nelec)


def _seed(h6, seniorities):
    return h6["M"].CSFs(6, h6["nelec"], 0, 5, 6, l_pair_ex=False, l_single_spin_coupling=True, seniorities=seniorities)


def _seed_selection_and_reference(h6, csfs, somo_dmo, seniority):
    return h6["M"].seed_selection_and_reference(
        csfs, somo_dmo, 0, 5, h6["Enuc"], h6["obt"], h6["tbt"], h6["orbene"], 0.0, 1, (), "en-csf", None, "fermi_level_distance",
        None, h6["path"], h6["nelec"], False, seniority, 6)


def _ucsfs(h6, csfs, somo_dmo, selection, psi_ref, psi_ref_info, donors_from_these_csfs):
    return h6["M"].UCSFs_from_pair_amplitudes(
        csfs, somo_dmo, 0, 5, h6["Enuc"], h6["obt"], h6["tbt"], h6["orbene"], 0.0, 1, (), pair_amplitude_source="en-csf",
        return_pair_diagnostics=True, return_theta_summary=True, psi_ref=psi_ref, psi_ref_info=psi_ref_info, n_spatialmo=6,
        nelec=h6["nelec"], pair_selection=selection, donors_from_these_csfs=donors_from_these_csfs)


def _old_path(h6, csfs, somo_dmo, selection, seniority):
    """The seed's angles as before: the reference at ``seniority`` and the donor lists of every connected seniority."""
    psi_ref, info = per_csf_thetas.build_seniority_reference_state(
        n_spatialmo=6, nelec=h6["nelec"], actmo_start=0, actmo_end=5, seniority=seniority, Enuc=h6["Enuc"], obt=h6["obt"],
        tbt=h6["tbt"], nparal=1, verbose=False)
    return _ucsfs(h6, csfs, somo_dmo, selection, psi_ref, info, False)


def _raises(name):
    def refuse(*args, **kwargs):
        raise AssertionError(f"{name} was called")
    return refuse


def _forbid_the_dense_reference_the_donor_lists_and_the_angles(monkeypatch, donor_lists_only=False):
    names = ["build_donor_theta_table"] if donor_lists_only else [
        "build_seniority_reference_state", "build_hf_reference_state", "build_donor_theta_table", "compute_per_csf_thetas"]
    for name in names:
        monkeypatch.setattr(per_csf_thetas, name, _raises(name))


def _same_states(first, second):
    assert len(first) == len(second)
    for a, b in zip(first, second):
        assert np.array_equal(np.asarray(a[0]), np.asarray(b[0])) and np.array_equal(np.asarray(a[2]), np.asarray(b[2]))


def test_a_seed_without_a_pair_builds_with_no_reference_donor_lists_or_angle_code(h6, monkeypatch):
    csfs, somo_dmo = _seed(h6, [6])            # every orbital singly occupied: no orbital to move a pair from
    selection, psi_ref, info = _seed_selection_and_reference(h6, csfs, somo_dmo, 6)
    old_ucsfs, old_summary, _ = _old_path(h6, csfs, somo_dmo, selection, 6)
    assert old_summary["direct"] == old_summary["donor"] == old_summary["pool"] == old_summary["discarded"] == 0

    with monkeypatch.context() as patched:
        _forbid_the_dense_reference_the_donor_lists_and_the_angles(patched)
        selection, psi_ref, info = _seed_selection_and_reference(h6, csfs, somo_dmo, 6)
        assert psi_ref is None and info is None and not any(len(groups) for groups in selection["list_list_ia"])
        ucsfs, summary, diagnostics = _ucsfs(h6, csfs, somo_dmo, selection, None, None, True)
    _same_states(ucsfs, old_ucsfs)
    assert summary == per_csf_thetas.theta_summary_without_a_reference() and diagnostics[1] == []      # no selection row
    line = per_csf_thetas.format_theta_summary(summary)
    assert "ref=not_built_no_seed_pair" in line and "ref_sen" not in line and "E_ref" not in line and "donors=" not in line


def test_a_seed_with_pairs_builds_with_no_donor_lists_and_the_old_angles_where_every_row_was_direct(h6, monkeypatch):
    csfs, somo_dmo = _seed(h6, [0])
    selection, psi_ref, info = _seed_selection_and_reference(h6, csfs, somo_dmo, 0)
    assert psi_ref is not None and any(len(groups) for groups in selection["list_list_ia"])
    old_ucsfs, old_summary, _ = _old_path(h6, csfs, somo_dmo, selection, 0)
    assert old_summary["direct"] > 0 and old_summary["donor"] == 0       # the precondition of the comparison

    with monkeypatch.context() as patched:
        _forbid_the_dense_reference_the_donor_lists_and_the_angles(patched, donor_lists_only=True)
        ucsfs, summary, _ = _ucsfs(h6, csfs, somo_dmo, selection, psi_ref, info, True)
    _same_states(ucsfs, old_ucsfs)
    assert {k: v for k, v in summary.items() if k != "donors"} == old_summary and summary["donors"] == "seed_states"
    assert per_csf_thetas.format_theta_summary(summary).endswith(" donors=seed_states")
    assert "donors=" not in per_csf_thetas.format_theta_summary(old_summary)


def test_the_donors_of_a_seed_are_its_own_rows_whatever_their_order(h6, monkeypatch):
    csfs, somo_dmo = _seed(h6, [0, 2])         # the closed-shell CSF and the 15 CSFs one pair apart
    selection, psi_ref, info = _seed_selection_and_reference(h6, csfs, somo_dmo, 0)
    pool_lookup = {tuple(p): a for p, a in zip(selection["sorted_ia"], selection["sorted_ampld"])}

    def angles(order):
        return per_csf_thetas.compute_per_csf_thetas(
            list_CSF=[selection["list_CSF"][k] for k in order], list_list_ia=[selection["list_list_ia"][k] for k in order],
            psi_ref=psi_ref, ref_info=info, Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"], n_spatialmo=6, nelec=h6["nelec"],
            actmo_start=0, actmo_end=5, pool_lookup=pool_lookup, nparal=1, verbose=False, donors_from_these_csfs=True)

    with monkeypatch.context() as patched:
        _forbid_the_dense_reference_the_donor_lists_and_the_angles(patched, donor_lists_only=True)
        order = list(range(len(csfs)))
        thetas, summary, _ = angles(order)
        reversed_thetas, _, _ = angles(order[::-1])
    assert summary["donors"] == "seed_states" and summary["direct"] > 0
    assert thetas == reversed_thetas[::-1]
    assert max(abs(t) for row in thetas for t in row) <= per_csf_thetas.THETA_CAP + 1e-15


def test_a_cache_entry_holding_donor_angles_is_refused(h6):
    M = h6["M"]
    M.refuse_a_cached_seed_built_with_donors(None, "entry")
    M.refuse_a_cached_seed_built_with_donors({"direct": 3, "donor": 0, "ref_sen": 10}, "entry")
    with pytest.raises(RuntimeError, match=r"entry_with_donors holds 4 donor angles"):
        M.refuse_a_cached_seed_built_with_donors({"direct": 3, "donor": 4, "ref_sen": 0}, "entry_with_donors")
    # the current rule's entry of a multi-CSF seed with pairs: donor angles from the seed states, read back (review 2026-12-07, F1)
    M.refuse_a_cached_seed_built_with_donors({"direct": 32, "donor": 683, "ref_sen": 0, "donors": "seed_states"}, "entry")


def test_the_sweep_driver_parses_the_old_and_the_new_theta_lines():
    import parameter_sweep_naive_grid_search as sweep
    old = ("[THETA] direct=0 donor=0 pool=0 discarded=0 ref_sen=10 ref_ndets=252 E_ref=-104.0000000001 source=computed "
           "intruders_direct=0 intruders_donor=0 capped=0")
    parsed = sweep.parse_theta_tiers_from_stderr(old)
    assert parsed["ref_sen"] == 10 and parsed["ref_ndets"] == 252 and parsed["E_ref"] == -104.0000000001
    assert "reference" not in parsed and "donors" not in parsed
    without = per_csf_thetas.format_theta_summary(per_csf_thetas.theta_summary_without_a_reference(), source="cache")
    parsed = sweep.parse_theta_tiers_from_stderr(without)
    assert parsed["reference"] == "not_built_no_seed_pair" and parsed["ref_sen"] is None and parsed["E_ref"] is None
    assert parsed["source"] == "cache" and parsed["total"] == 0 and parsed["capped"] == 0
    seeded = per_csf_thetas.format_theta_summary({"direct": 25, "donor": 0, "pool": 0, "discarded": 0, "ref_sen": 0, "ref_ndets": 1,
                                                  "E_ref": -1.5, "capped": 2, "donors": "seed_states"})
    parsed = sweep.parse_theta_tiers_from_stderr(seeded)
    assert parsed["donors"] == "seed_states" and parsed["direct"] == 25 and parsed["capped"] == 2


def _h4(out, cache, initial_sector, *extra):
    return ([sys.executable, "main.py", BENCH_H4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3",
             "--per_state_seeding", "--pair_amplitude_source", "en-csf", "--theta_ref_seniority", str(initial_sector),
             "--orbene_source", "diag_h1", "--nparal", "1", "--adaptive_sampling", "--adaptive_sampling_scorer", "en",
             "--adaptive_n_rounds", "3", "--export_round_history", "--cache_dir", str(cache), "--output_dir", str(out),
             "--initial_sectors", str(initial_sector), "--sector_admission_scorer", "support_residual_norm",
             "--sector_admission_threshold", "1e-8", "--enforce_spin_symmetry", "--enrich_samples", "--enrich_between_rounds"]
            + ADMITTED_STATES + list(extra))


def _theta_line(run):
    [line] = [l for l in run.stderr.splitlines() if l.startswith("[THETA] ")]
    return line


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_main_builds_a_seed_at_the_maximum_seniority_with_no_reference_and_a_cache_hit_says_so(tmp_path):
    def run(out):
        return subprocess.run(_h4(out, tmp_path / "cache", 4), cwd=_ROOT, capture_output=True, text=True, timeout=600)

    first = run(tmp_path / "first")
    assert first.returncode == 0, first.stderr[-3000:]
    assert "[THETA] direct=0 donor=0 pool=0 discarded=0 ref=not_built_no_seed_pair source=computed " in _theta_line(first) + " "
    assert "psi_ref_construction" not in first.stderr
    second = run(tmp_path / "second")
    assert second.returncode == 0, second.stderr[-3000:]
    assert "ref=not_built_no_seed_pair source=cache" in _theta_line(second)
    assert second.stdout.strip().splitlines()[-1] == first.stdout.strip().splitlines()[-1]       # the energy


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_main_builds_a_seed_with_pairs_from_its_own_rows_and_refuses_an_entry_with_donor_angles(tmp_path):
    first = subprocess.run(_h4(tmp_path / "first", tmp_path / "cache", 0), cwd=_ROOT, capture_output=True, text=True, timeout=600)
    assert first.returncode == 0, first.stderr[-3000:]
    line = _theta_line(first)
    assert "ref_sen=0 " in line and "source=computed" in line and line.endswith(" donors=seed_states")
    assert "Building donor theta table" not in first.stdout
    [entry] = glob.glob(str(tmp_path / "cache" / "ucsf__*"))
    manifest_path = os.path.join(entry, "manifest.json")
    manifest = json.load(open(manifest_path))
    manifest["theta_summary"]["donor"] = 5            # an entry made when the seed borrowed from every sector:
    del manifest["theta_summary"]["donors"]           # donor angles and no donors field (review 2026-12-07, F1)
    json.dump(manifest, open(manifest_path, "w"))
    second = subprocess.run(_h4(tmp_path / "second", tmp_path / "cache", 0), cwd=_ROOT, capture_output=True, text=True,
                            timeout=600)
    assert second.returncode != 0 and "holds 5 donor angles" in second.stderr and entry in second.stderr
