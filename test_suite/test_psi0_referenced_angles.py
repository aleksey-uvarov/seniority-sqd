"""EN-CSF angles referenced to the previous round's psi_0 (main.py --en_csf_angle_reference previous_round_psi0,
psi0_referenced_angles.py, per_csf_thetas reference_residual).

Checked:
- the residual path reproduces the Helm_between_CSFs path exactly: the closed-shell reference served through an
  InterleavedDeterminantVector residual (one-determinant bag) gives bit-identical angles, tiers and summary on H6;
- without the PyCI -> interleaved phase the same residual changes the angles (the check above is sensitive to conventions);
- the representation invariant: an InterleavedDeterminantVector is built only by from_pyci, and compute_per_csf_thetas
  refuses any other coupling source; a determinant whose residual was never computed raises;
- the donor seniorities of a single-seniority reference are connected_donor_seniorities of it;
- the builder builds states from a multi-determinant psi_0 with the pair selection's supports, normalized, with <U|H|U>
  equal to ucsf_diagonal_energies', and a cached build (angles only) returns the same states;
- every psi_0-referenced angle is capped at pi/4 after the donor mean (O-31), and the summary counts the capped ones;
- main.py end to end on H4: the round summary carries the rebuild columns, round 2 builds the states of the sectors it
  admits, the pair selection is kept in the UCSF cache entry when the UCSFs are built, stderr carries [THETA_REBUILD]
  lines, and a second run reuses both caches with the same energy; the default reference keeps the pair selection too and
  writes no token;
- donors among the states built in one call (O-29, 2026-10-20): the donor table is their direct rows only, every other row
  borrows from it, and nothing depends on their order; the builder computes no donor-sector coupling (that computation
  left with the pool of states, 2026-11-18: a builder for those donors only reads its cached rebuilds) and refuses a
  state with a determinant in the bag; psi_0 angles are refused without spin targeting (O-28);
- the option rules are one function (en_csf_angle_options) that main.py, the sweep driver and sqdlab share; main.py file
  names round-trip through sqdlab's round-file parser, legacy tokens included; the driver exits non-zero on a refused cell.
"""
import glob
import itertools
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from pyscf import ao2mo, gto, scf, tools  # noqa: E402

import en_csf_angle_options  # noqa: E402
import per_csf_thetas  # noqa: E402
import psi0_referenced_angles  # noqa: E402
from utilcsf import occupation_decimals  # noqa: E402
from utils_sample_reallocation_optimized import InterleavedDeterminantVector  # noqa: E402

BENCH_H4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")


def _decimal(occupation):
    return int(occupation_decimals(np.asarray(occupation)[None, :])[0])


@pytest.fixture(scope="module")
def h6(tmp_path_factory):
    import main as M
    mol = gto.M(atom="; ".join(f"H 0 0 {1.4 * i}" for i in range(6)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    path = str(tmp_path_factory.mktemp("h6") / "h6_psi0_angles")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff), 6, 6,
                                 nuc=mf.energy_nuc(), ms=0)
    _, Enuc, obt, tbt, orbene, nelec, obt_spatial = M.load_molecular_data(path, orbene_source="diag_h1")
    list_CSF, list_SOMO_DMO = M.CSFs(6, nelec, 0, 5, 6, l_pair_ex=False, l_single_spin_coupling=True)
    ps = M.compute_pair_selection(list_CSF, list_SOMO_DMO, 0, 5, Enuc, obt, tbt, orbene, 0.0, 1,
                                  pair_amplitude_source="en-csf")
    psi_ref, ref_info = per_csf_thetas.build_seniority_reference_state(
        n_spatialmo=6, nelec=nelec, actmo_start=0, actmo_end=5, seniority=0, Enuc=Enuc, obt=obt, tbt=tbt, nparal=1,
        verbose=False)
    pool_lookup = {tuple(p): a for p, a in zip(ps["sorted_ia"], ps["sorted_ampld"])}
    return dict(path=path, Enuc=Enuc, obt=obt, tbt=tbt, nelec=nelec, ps=ps, psi_ref=psi_ref, ref_info=ref_info,
                pool_lookup=pool_lookup, uids=[f"ucsf_{k}" for k in range(len(list_CSF))])


def _thetas(h6, **kwargs):
    kwargs.setdefault("list_CSF", h6["ps"]["list_CSF"])
    kwargs.setdefault("list_list_ia", h6["ps"]["list_list_ia"])
    return per_csf_thetas.compute_per_csf_thetas(
        Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"], n_spatialmo=6, nelec=h6["nelec"], actmo_start=0, actmo_end=5,
        pool_lookup=h6["pool_lookup"], verbose=False, **{"nparal": 1, **kwargs})


def _builder(h6, **kwargs):
    return psi0_referenced_angles.Psi0ReferencedUcsfBuilder(
        pair_selection=h6["ps"], uids=h6["uids"], Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"], n_spatialmo=6,
        nelec=h6["nelec"], actmo_start=0, actmo_end=5, fcidump_path=h6["path"], verbose=False, **kwargs)


def _closed_shell_reference_residual(h6, phase=True):
    """The closed-shell reference's residual on every determinant the angles (and the self-row seeding) ask for."""
    builder = _builder(h6)
    pool_pairs = sorted(h6["pool_lookup"])
    requests = builder._coupling_requests(list(range(len(h6["uids"]))))
    # the canonical CSFs of the donor seniority sectors, which the fixed-reference donor table asks for
    for sen in per_csf_thetas.donor_seniorities_for((0,)):
        sector = per_csf_thetas.donor_csf_items(6, h6["nelec"], 0, 5, sen, pool_pairs, remember=True)
        if sector is not None:
            requests.extend((CSF, pairs) for _tag, CSF, pairs in sector[1])
    requests.append((h6["psi_ref"], pool_pairs))   # psi_ref's own rows seed the donor table
    needed = builder._needed_occupations(requests, (0,))
    from utils_sample_reallocation_optimized import pyci_to_interleaved_phase
    bag = np.asarray(h6["psi_ref"][0], dtype=float)
    # psi_ref is +|HF> in the interleaved convention, i.e. D_HF |HF> in PyCI's: a self row's angle is clip(c2), which
    # flips with the reference's sign (H6's HF determinant has D = -1)
    psi0_pyci = pyci_to_interleaved_phase(bag) * np.asarray(h6["psi_ref"][2], dtype=float)
    values = psi0_referenced_angles.pyci_residual_on_determinants(needed, bag, psi0_pyci, h6["path"], h6["nelec"])
    if phase:
        return InterleavedDeterminantVector.from_pyci(needed, values)
    return InterleavedDeterminantVector(needed, values, _token=InterleavedDeterminantVector._TOKEN)


def test_the_residual_path_reproduces_the_helm_path_exactly(h6):
    helm_thetas, helm_summary, _ = _thetas(h6, psi_ref=h6["psi_ref"], ref_info=h6["ref_info"])
    residual = _closed_shell_reference_residual(h6)
    res_thetas, res_summary, _ = _thetas(h6, psi_ref=h6["psi_ref"],
                                         ref_info={**h6["ref_info"], "reference_seniorities": (0,)},
                                         reference_residual=residual)
    assert res_thetas == helm_thetas
    res_summary.pop("reference_seniorities")
    assert res_summary == helm_summary
    assert helm_summary["direct"] > 0 and helm_summary["donor"] > 0


def test_without_the_phase_the_angles_change(h6):
    helm_thetas, _, _ = _thetas(h6, psi_ref=h6["psi_ref"], ref_info=h6["ref_info"])
    wrong, _, _ = _thetas(h6, psi_ref=h6["psi_ref"], ref_info={**h6["ref_info"], "reference_seniorities": (0,)},
                          reference_residual=_closed_shell_reference_residual(h6, phase=False))
    assert wrong != helm_thetas


def test_the_residual_is_interleaved_by_construction(h6):
    with pytest.raises(TypeError):
        InterleavedDeterminantVector(np.zeros((1, 12)), [0.5])
    with pytest.raises(TypeError):
        _thetas(h6, psi_ref=None, ref_info={**h6["ref_info"], "reference_seniorities": (0,)}, reference_residual={1: 0.5})
    with pytest.raises(ValueError):
        _thetas(h6, psi_ref=None, ref_info=h6["ref_info"], reference_residual=_closed_shell_reference_residual(h6))
    occ = np.array([[1, 1, 1, 0, 0, 1, 0, 0, 1, 0, 0, 0]], dtype=float)   # 0 doubly occupied, 1 alpha, 2 beta, 4 alpha
    from utils_sample_reallocation_optimized import pyci_to_interleaved_phase
    residual = InterleavedDeterminantVector.from_pyci(occ, [0.25])
    csf = [list(occ), [_decimal(occ[0])], np.array([2.0])]
    assert residual.contract_with_csf(csf) == pytest.approx(0.5 * pyci_to_interleaved_phase(occ)[0])
    with pytest.raises(KeyError):
        residual.contract_with_csf([list(occ), [7], np.array([1.0])])
    with pytest.raises(AttributeError):
        residual.coefficients = np.zeros(1)


@pytest.mark.parametrize("seniority", range(0, 11, 2))
def test_one_reference_seniority_gives_the_existing_donor_seniorities(seniority):
    assert per_csf_thetas.donor_seniorities_for((seniority,)) == per_csf_thetas.connected_donor_seniorities(seniority)


def test_the_builder_rebuilds_candidates_from_a_multideterminant_psi0(h6, tmp_path):
    from csf_span_screen import ucsf_diagonal_energies

    ps = h6["ps"]
    bag, E0, psi0, candidates = _seed0_round(h6)
    builder = _builder(h6, cache_dir=str(tmp_path), ucsf_cache_key="h6", donors_from_rebuilt_candidates=True)
    states, energies, summary = builder(candidates, bag, E0, psi0)
    assert summary["rebuilt"] == len(candidates) and summary["cache"] == "miss"
    assert summary["reference_seniorities"] == "0"
    assert summary["direct"] > 0
    for u in candidates:
        k = h6["uids"].index(u)
        support = [_decimal(d) for CSF in ps["pair_ex_space"][k] for d in CSF[0]]
        assert set(int(d) for d in states[u][1]) <= set(support)
        assert np.isclose(np.sum(np.asarray(states[u][2]) ** 2), 1.0)
    assert np.allclose([energies[u] for u in candidates],
                       ucsf_diagonal_energies([states[u] for u in candidates], h6["path"], h6["nelec"], None))
    again, again_energies, again_summary = builder(candidates, bag, E0, psi0)
    assert again_summary["cache"] == "hit"
    for u in candidates:
        assert np.array_equal(np.asarray(again[u][2]), np.asarray(states[u][2]))
        assert [int(d) for d in again[u][1]] == [int(d) for d in states[u][1]]
        assert again_energies[u] == energies[u]


def test_every_rebuilt_angle_is_capped_at_quarter_pi_after_the_donor_mean(h6, monkeypatch):
    """With the cap made the identity the rebuild's angles are the uncapped ones; the real rebuild's are their clip, row by
    row (so the donor mean is taken over uncapped direct angles), and the summary counts the angles the cap changed."""
    bag, E0, psi0, candidates = _seed0_round(h6)
    seen = []
    real = psi0_referenced_angles.make_Uvec_full

    def spy(list_list_ia, thetas, *args, **kwargs):
        seen.append([list(t) for t in thetas])
        return real(list_list_ia, thetas, *args, **kwargs)
    monkeypatch.setattr(psi0_referenced_angles, "make_Uvec_full", spy)
    _, _, capped_summary = _builder(h6, donors_from_rebuilt_candidates=True)(candidates, bag, E0, psi0)
    monkeypatch.setattr(per_csf_thetas, "THETA_CAP", np.inf)
    _builder(h6, donors_from_rebuilt_candidates=True)(candidates, bag, E0, psi0)
    monkeypatch.undo()
    capped_thetas, uncapped_thetas = seen
    assert capped_thetas == [[per_csf_thetas.clip_to_quarter_pi(t) for t in row] for row in uncapped_thetas]
    assert capped_summary["capped"] == sum(abs(t) > per_csf_thetas.THETA_CAP for row in uncapped_thetas for t in row) > 0
    assert max(abs(t) for row in capped_thetas for t in row) <= per_csf_thetas.THETA_CAP
    assert set(capped_summary) == set(psi0_referenced_angles.Psi0ReferencedUcsfBuilder.SUMMARY_FIELDS)


def test_a_builder_with_an_angle_cap_rebuilds_at_that_cap_and_keys_its_cache_apart(h6, tmp_path, monkeypatch):
    """angle_cap = pi/6 (main.py --en_csf_angle_cap_magnitude sixth_pi): every rebuilt angle is the uncapped one clipped at
    pi/6; the fingerprint differs from the default builder's only when a cap is given."""
    bag, E0, psi0, candidates = _seed0_round(h6)
    seen = []
    real = psi0_referenced_angles.make_Uvec_full

    def spy(list_list_ia, thetas, *args, **kwargs):
        seen.append([list(t) for t in thetas])
        return real(list_list_ia, thetas, *args, **kwargs)
    monkeypatch.setattr(psi0_referenced_angles, "make_Uvec_full", spy)
    sixth = _builder(h6, cache_dir=str(tmp_path), ucsf_cache_key="h6", angle_cap=np.pi / 6, donors_from_rebuilt_candidates=True)
    _, _, summary = sixth(candidates, bag, E0, psi0)
    monkeypatch.setattr(per_csf_thetas, "THETA_CAP", np.inf)
    _builder(h6, donors_from_rebuilt_candidates=True)(candidates, bag, E0, psi0)
    monkeypatch.setattr(per_csf_thetas, "THETA_CAP", 0.25 * np.pi)
    capped, uncapped = seen
    assert capped == [[per_csf_thetas.clip_angle(t, np.pi / 6) for t in row] for row in uncapped]
    assert summary["capped"] == sum(abs(t) > np.pi / 6 for row in uncapped for t in row) > 0
    bag_occupations = np.array([sd[0][0] for sd in bag], dtype=float)
    fingerprints = [b._fingerprint(candidates, bag_occupations, psi0, E0) for b in (
        _builder(h6, ucsf_cache_key="h6", donors_from_rebuilt_candidates=True),
        _builder(h6, ucsf_cache_key="h6", angle_cap=None, donors_from_rebuilt_candidates=True), sixth,
        _builder(h6, ucsf_cache_key="h6", angle_cap=np.pi / 3, donors_from_rebuilt_candidates=True))]
    assert fingerprints[0] == fingerprints[1] and len(set(fingerprints)) == 3


# what sector admission needs of the states it builds when it admits a sector (main.validate_arguments)
ADMITTED_STATES = ["--en_csf_angle_reference", "previous_round_psi0", "--ucsf_pair_excitation_order", "two_state_lowering_vs_own_csf"]


def _h4_command(out, cache, *extra, spin=True, admission=True):
    """main.py on H4: with sector admission from the closed-shell sector (its states are built at admission), or over the
    fixed set of every sector up to seniority 4."""
    return ([sys.executable, "main.py", BENCH_H4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3",
             "--per_state_seeding", "--pair_amplitude_source", "en-csf", "--theta_ref_seniority", "0",
             "--orbene_source", "diag_h1", "--nparal", "1",
             "--adaptive_sampling", "--adaptive_sampling_scorer", "en", "--adaptive_n_rounds", "3", "--export_round_history",
             "--cache_dir", str(cache), "--output_dir", str(out)]
            + (["--initial_sectors", "0", "--sector_admission_scorer", "support_residual_norm",
                "--sector_admission_threshold", "1e-8"] if admission else [])
            + (["--enforce_spin_symmetry", "--enrich_samples", "--enrich_between_rounds"] if spin else []) + list(extra))


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_main_runs_with_psi0_referenced_angles_end_to_end(tmp_path):
    import pandas as pd
    import csf_ucsf_cache
    from sqdlab.layout import parse_round_file
    reference, donor_source, token = "previous_round_psi0", "round_admitted_candidates", "_anglerefpsi0_donorsadm"

    def run(out):
        return subprocess.run(_h4_command(out, tmp_path / "cache", *ADMITTED_STATES),
                              cwd=_ROOT, capture_output=True, text=True, timeout=600)

    first = run(tmp_path / "first")
    assert first.returncode == 0, first.stderr[-3000:]
    [summary_file] = glob.glob(str(tmp_path / "first" / "round_summary_*.csv"))
    assert re.search(rf"_admitDres1e-08{token}[_.]", summary_file)
    parsed = parse_round_file(os.path.basename(summary_file))
    assert parsed["en_csf_angle_reference"] == reference
    assert parsed["en_csf_angle_donor_source"] == donor_source
    summary = pd.read_csv(summary_file)
    assert {f"rebuild_{k}" for k in psi0_referenced_angles.Psi0ReferencedUcsfBuilder.SUMMARY_FIELDS} <= set(summary)
    assert summary.rebuild_rebuilt.iloc[1] > 0 and summary.rebuild_cache.iloc[1] == "miss"
    assert summary.rebuild_rebuilt.iloc[1] == summary.n_newly_admitted.iloc[1]        # only the admitted sectors are built
    # the cache holds the seed sector's state alone, with its pair selection: no state of another sector was built before
    # the round that admitted it
    [entry] = glob.glob(str(tmp_path / "cache" / "ucsf__*"))
    assert os.path.exists(os.path.join(entry, psi0_referenced_angles.PAIR_SELECTION_FILE))
    assert len(csf_ucsf_cache.load_entries(str(tmp_path / "cache"), os.path.basename(entry))[0]) == 1
    history = pd.read_csv(summary_file.replace("round_summary_", "round_history_"))
    states = pd.read_csv(summary_file.replace("round_summary_", "ucsf_states_"))
    assert (history[history["round"] == 1].active == 1).sum() == 1 and set(states.uid) == set(history.uid)
    assert (states.first_active_round.notna().sum() == summary.n_admitted.iloc[-1]) and states.shots_total.sum() == 600
    assert re.search(r"\[THETA_REBUILD\] round=2 rebuilt=\d+ direct=\d+ donor=\d+ discarded=\d+ capped=\d+ cache=miss",
                     first.stderr)
    assert re.search(r"\[THETA\] .* capped=\d+", first.stderr)
    second = run(tmp_path / "second")
    assert second.returncode == 0, second.stderr[-3000:]
    [summary_file] = glob.glob(str(tmp_path / "second" / "round_summary_*.csv"))
    assert pd.read_csv(summary_file).rebuild_cache.iloc[1] == "hit"
    energy = lambda r: float(r.stdout.strip().splitlines()[-1])   # main.py prints the energy last
    assert energy(second) == energy(first)


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
@pytest.mark.parametrize("extra, message", [
    (["--ucsf_pair_excitation_order", "two_state_lowering_vs_own_csf"], "needs --en_csf_angle_reference previous_round_psi0"),
    (ADMITTED_STATES[:2] + ["--ucsf_pair_excitation_order", "global_energy_lowering"], "needs a pair order computed from the sector alone"),
    # what the pool of pre-built states had and sector admission cannot (removed 2026-11-18)
    (ADMITTED_STATES + ["--en_csf_angle_donor_source", "round_candidates"], "unrecognized arguments: --en_csf_angle_donor_source"),
    # the CSF-span screen stays for runs over a fixed set of sectors; sector admission has no list of every sector's CSF to screen
    (ADMITTED_STATES + ["--csf_span_weight_threshold", "1e-12"], "there is no such list")])
def test_main_with_sector_admission_refuses_what_needs_states_of_sectors_not_admitted(tmp_path, extra, message):
    run = subprocess.run(_h4_command(tmp_path / "out", tmp_path / "cache", *extra), cwd=_ROOT, capture_output=True, text=True,
                         timeout=300)
    assert run.returncode != 0 and message in run.stderr and not glob.glob(str(tmp_path / "cache" / "ucsf__*"))


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_main_with_the_fixed_reference_keeps_the_pair_selection_and_writes_no_angle_token(tmp_path):
    from sqdlab.layout import parse_round_file
    run = subprocess.run(_h4_command(tmp_path / "out", tmp_path / "cache", admission=False), cwd=_ROOT, capture_output=True,
                         text=True, timeout=600)
    assert run.returncode == 0, run.stderr[-3000:]
    [summary_file] = glob.glob(str(tmp_path / "out" / "round_summary_*.csv"))
    assert "_angleref" not in summary_file and "_donors" not in summary_file
    parsed = parse_round_file(os.path.basename(summary_file))
    assert parsed["en_csf_angle_reference"] == en_csf_angle_options.DEFAULT_EN_CSF_ANGLE_REFERENCE
    assert parsed["en_csf_angle_donor_source"] == en_csf_angle_options.DEFAULT_EN_CSF_ANGLE_DONOR_SOURCE
    [entry] = glob.glob(str(tmp_path / "cache" / "ucsf__*"))
    assert os.path.exists(os.path.join(entry, psi0_referenced_angles.PAIR_SELECTION_FILE))
    assert "[THETA_REBUILD]" not in run.stderr and re.search(r"\[THETA\] .* source=computed .* capped=\d+", run.stderr)


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_main_with_an_angle_cap_magnitude_builds_its_own_ucsf_entry(tmp_path):
    """--en_csf_angle_cap_magnitude sixth_pi beside the default, into one cache: a second UCSF entry (only it records the
    magnitude) and its own rebuild cache. No H4 angle reaches pi/6 (capped=0 in every [THETA] line), so the energy is the
    default's: the cap is the only difference."""
    def run(out, *extra):
        return subprocess.run(_h4_command(out, tmp_path / "cache", *ADMITTED_STATES, *extra),
                              cwd=_ROOT, capture_output=True, text=True, timeout=600)
    default, sixth = run(tmp_path / "default"), run(tmp_path / "sixth", "--en_csf_angle_cap_magnitude", "sixth_pi")
    assert default.returncode == 0, default.stderr[-3000:]
    assert sixth.returncode == 0, sixth.stderr[-3000:]
    import json
    fields = [json.load(open(os.path.join(entry, "manifest.json")))["key_fields"]
              for entry in sorted(glob.glob(str(tmp_path / "cache" / "ucsf__*")))]
    assert sorted(f.get("en_csf_angle_cap_magnitude", "-") for f in fields) == ["-", "sixth_pi"]
    assert re.search(r"\[THETA_REBUILD\] round=2 .* cache=miss", sixth.stderr)
    assert set(re.findall(r"capped=(\d+)", default.stderr + sixth.stderr)) == {"0"}
    energy = lambda r: float(r.stdout.strip().splitlines()[-1])
    assert energy(sixth) == energy(default)


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_main_refuses_psi0_angles_without_spin_targeting(tmp_path):
    run = subprocess.run(_h4_command(tmp_path / "out", tmp_path / "cache", *ADMITTED_STATES, spin=False),
                         cwd=_ROOT, capture_output=True, text=True, timeout=300)
    assert run.returncode != 0 and "needs enforce_spin_symmetry" in run.stderr


_ROUND_FILE = ("round_summary_n2_1_10_ccpvdz_14o10e_FCIDUMP_csf0-13_ucsf0-13_sen8_shots100000_uniform_adaptive_scoreren_expl0.0"
               "_adapt1.0_rounds3_tol1e-08_enrichrounds_spinS0_sectors0_step8_admitDres1e-06{infix}.csv")


@pytest.mark.parametrize("reference", sorted(en_csf_angle_options.EN_CSF_ANGLE_REFERENCES))
@pytest.mark.parametrize("donor_source", sorted(en_csf_angle_options.EN_CSF_ANGLE_DONOR_SOURCES))
def test_the_stored_file_names_of_every_reference_and_donor_source_read_back(reference, donor_source):
    """The names main.py wrote while the donor source was its option (until 2026-11-18): each token only for a non-default value."""
    from sqdlab.layout import parse_round_file
    tokens = (en_csf_angle_options.EN_CSF_ANGLE_REFERENCES[reference].file_token,
              en_csf_angle_options.EN_CSF_ANGLE_DONOR_SOURCES[donor_source].file_token)
    infix = (f"_angleref{tokens[0]}" if tokens[0] else "") + (f"_donors{tokens[1]}" if tokens[1] else "")
    parsed = parse_round_file(_ROUND_FILE.format(infix=infix))
    assert (parsed["en_csf_angle_reference"], parsed["en_csf_angle_donor_source"]) == (reference, donor_source)


@pytest.mark.parametrize("reference", sorted(en_csf_angle_options.EN_CSF_ANGLE_REFERENCES))
def test_main_s_file_names_round_trip_through_sqdlab_s_parser(reference):
    """A run with psi_0-referenced angles borrows among the sectors admitted in the round: its name keeps that donor token."""
    from sqdlab.layout import parse_round_file
    infix = en_csf_angle_options.en_csf_angle_file_infix(reference)
    assert infix == {"fixed_reference": "", "previous_round_psi0": "_anglerefpsi0_donorsadm"}[reference]
    parsed = parse_round_file(_ROUND_FILE.format(infix=infix))
    donor_source = {"fixed_reference": en_csf_angle_options.DEFAULT_EN_CSF_ANGLE_DONOR_SOURCE,
                    "previous_round_psi0": en_csf_angle_options.EN_CSF_ANGLE_DONOR_SOURCE_OF_STATES_BUILT_AT_ADMISSION}[reference]
    assert (parsed["en_csf_angle_reference"], parsed["en_csf_angle_donor_source"]) == (reference, donor_source)


@pytest.mark.parametrize("token, reference", [("_anglerefpsi0cap", "previous_round_psi0"), ("_anglerefcscap", "fixed_reference"),
                                              ("_anglerefpsi0cap_donorscand", "previous_round_psi0")])
def test_legacy_file_tokens_read_as_current_references(token, reference):
    from sqdlab.layout import parse_round_file
    assert parse_round_file(_ROUND_FILE.format(infix=token))["en_csf_angle_reference"] == reference


@pytest.mark.parametrize("config, reference, cap", [
    ({}, "fixed_reference", "psi_ref_own_rows"),
    ({"en_csf_angle_reference": "closed_shell_reference"}, "fixed_reference", "psi_ref_own_rows"),
    ({"en_csf_angle_reference": "closed_shell_reference_capped"}, "fixed_reference", "every_angle"),
    ({"en_csf_angle_reference": "previous_round_psi0"}, "previous_round_psi0", "psi_ref_own_rows"),
    ({"en_csf_angle_reference": "previous_round_psi0_capped"}, "previous_round_psi0", "rebuilt_angles"),
    ({"en_csf_angle_reference": "previous_round_psi0", "en_csf_angle_cap": "every_angle"}, "previous_round_psi0", "every_angle"),
])
def test_sqdlab_reads_legacy_records_as_the_current_reference_and_their_cap_rule(config, reference, cap):
    from sqdlab.registry import KNOBS
    config = {"pair_amplitude_source": "en-csf", **config}
    assert KNOBS["en_csf_angle_reference"].read(config) == reference
    assert KNOBS["en_csf_angle_cap"].read(config) == cap


def test_sqdlab_refuses_a_legacy_declaration_and_a_misdeclared_arm(tmp_path):
    from sqdlab.config import ConfigError, load_study
    source = open(os.path.join(_ROOT, "studies", "old_adhoc_and_neg", "n2_14o_window0-13_psi0_angles_spin_targeted.toml")).read()
    for old, new, message in [
            ('en_csf_angle_reference = "fixed_reference"', 'en_csf_angle_reference = "closed_shell_reference_capped"',
             "not among the current values"),
            ('enforce_spin_symmetry = true', 'enforce_spin_symmetry = false', "needs enforce_spin_symmetry")]:
        assert old in source
        path = tmp_path / "study.toml"
        path.write_text(source.replace(old, new))
        with pytest.raises(ConfigError, match=message):
            load_study(path)


def _seed0_round(h6):
    """Round 1 of a seed-{0} run on H6: the seniority-0 UCSF's support diagonalized; (bag, E_0, psi_0, candidates)."""
    import pyci
    from utils_sample_reallocation_optimized import _spinorb_to_ab
    ps = h6["ps"]
    seniority = [int((np.asarray(c[0][0])[0::2] != np.asarray(c[0][0])[1::2]).sum()) for c in ps["list_CSF"]]
    bag_occupations = np.unique(np.array([o for CSF in ps["pair_ex_space"][seniority.index(0)] for o in CSF[0]], dtype=float), axis=0)
    ham = pyci.hamiltonian(h6["path"]); wfn = pyci.fullci_wfn(ham.nbasis, 3, 3)
    for occ in bag_occupations:
        wfn.add_det(list(_spinorb_to_ab(occ)))
    e, v = pyci.sparse_op(ham, wfn).solve(n=1, tol=1e-10)
    bag = [[[occ], [_decimal(occ)], np.array([1.0])] for occ in bag_occupations]
    candidates = [u for u, s in zip(h6["uids"], seniority) if s in (2, 4)]
    return bag, float(e[0]), v[0], candidates


def test_donors_from_the_candidates_are_their_direct_rows_in_two_passes(h6):
    bag, E0, psi0, candidates = _seed0_round(h6)
    builder = _builder(h6, donors_from_rebuilt_candidates=True)
    index = [h6["uids"].index(u) for u in candidates]
    requests = builder._coupling_requests(index)
    assert len(requests) == len(index)                     # no donor-sector CSF is asked for
    needed = builder._needed_occupations(requests, (0,))
    bag_occupations = np.array([sd[0][0] for sd in bag], dtype=float)
    residual = InterleavedDeterminantVector.from_pyci(
        needed, psi0_referenced_angles.pyci_residual_on_determinants(needed, bag_occupations, psi0, h6["path"], h6["nelec"]))
    ref_info = {**h6["ref_info"], "E_ref": E0, "reference_seniorities": (0,)}

    def angles(order):
        return _thetas(h6, psi_ref=None, ref_info=ref_info, reference_residual=residual, donors_from_these_csfs=True,
                       want_rows=True, list_CSF=[h6["ps"]["list_CSF"][k] for k in order],
                       list_list_ia=[h6["ps"]["list_list_ia"][k] for k in order])

    thetas, summary, rows = angles(index)
    assert summary["direct"] > 0 and summary["donor"] > 0
    # rows: (sen, i, a, theta, c1, c1_reason, c2, c2_reason, tier, ...); theta is capped at pi/4 after the donor mean, so the
    # table holds the uncapped direct angles
    table = {}
    for row in rows:
        if row[8] == per_csf_thetas.TIER_DIRECT:
            table.setdefault((row[1], row[2]), []).append((per_csf_thetas.theta_from_coefs(row[4], row[6]), abs(row[4])))
    for row in rows:
        if row[8] == per_csf_thetas.TIER_DONOR:
            assert row[3] == per_csf_thetas.clip_to_quarter_pi(per_csf_thetas.donor_theta(table, row[1], row[2]))
        elif row[8] == per_csf_thetas.TIER_DISCARDED:
            assert (row[1], row[2]) not in table and row[3] == 0.0
    reversed_thetas, _, _ = angles(index[::-1])
    assert [np.allclose(a, b, rtol=0, atol=1e-15) for a, b in zip(thetas, reversed_thetas[::-1])] == [True] * len(thetas)
    # exactly one of a residual and a CSF psi_ref (a CSF psi_ref alone is the seed's: test_seed_angles_under_sector_admission)
    with pytest.raises(ValueError, match="donors_from_these_csfs needs"):
        _thetas(h6, psi_ref=None, ref_info=ref_info, donors_from_these_csfs=True)
    with pytest.raises(ValueError, match="donors_from_these_csfs needs"):
        _thetas(h6, psi_ref=h6["psi_ref"], ref_info=ref_info, reference_residual=residual, donors_from_these_csfs=True)


def test_the_builder_with_candidate_donors_keys_its_cache_apart_and_refuses_candidates_in_the_bag(h6, tmp_path):
    bag, E0, psi0, candidates = _seed0_round(h6)
    default, own = _builder(h6, cache_dir=str(tmp_path), ucsf_cache_key="h6"), _builder(
        h6, cache_dir=str(tmp_path), ucsf_cache_key="h6", donors_from_rebuilt_candidates=True)
    bag_occupations = np.array([sd[0][0] for sd in bag], dtype=float)
    assert default._fingerprint(candidates, bag_occupations, psi0, E0) != own._fingerprint(candidates, bag_occupations, psi0, E0)
    # the donor sectors' canonical CSFs (the default's donors, runs until 2026-11-17) are no longer computed: such a builder
    # reads the rebuilds those runs cached, and has none here
    assert default.cached_states(candidates, bag_occupations, E0, psi0) is None
    with pytest.raises(NotImplementedError, match="read with cached_states"):
        default(candidates, bag, E0, psi0)
    states, _, summary = own(candidates, bag, E0, psi0)
    cached = own.cached_states(candidates, bag_occupations, E0, psi0)
    assert all(np.array_equal(np.asarray(cached[u][2]), np.asarray(states[u][2])) for u in candidates)
    assert summary["rebuilt"] == len(candidates) and summary["discarded"] + summary["donor"] + summary["direct"] > 0
    # a candidate's own determinant put into the bag: refused
    k = h6["uids"].index(candidates[0])
    occ = np.asarray(h6["ps"]["list_CSF"][k][0][0], dtype=float)
    poisoned = bag + [[[occ], [_decimal(occ)], np.array([1.0])]]
    with pytest.raises(RuntimeError, match="lie in the bag"):
        _builder(h6, donors_from_rebuilt_candidates=True)(candidates, poisoned, E0, np.append(psi0, 0.0))


def test_the_builder_passes_supplement_en_by_mp2_to_the_angles(h6, monkeypatch):
    seen = {}
    real = per_csf_thetas.compute_per_csf_thetas
    def spy(*args, **kwargs):
        seen["supplement_en_by_mp2"] = kwargs.get("supplement_en_by_mp2")
        return real(*args, **kwargs)
    monkeypatch.setattr(per_csf_thetas, "compute_per_csf_thetas", spy)
    bag_occupation = np.asarray(h6["psi_ref"][0][0], dtype=float)
    bag = [[[bag_occupation], [_decimal(bag_occupation)], np.array([1.0])]]
    from utils_sample_reallocation_optimized import pyci_to_interleaved_phase
    psi0 = pyci_to_interleaved_phase(bag_occupation[None, :])
    _builder(h6, supplement_en_by_mp2=True, donors_from_rebuilt_candidates=True)(
        [h6["uids"][1]], bag, float(h6["ref_info"]["E_ref"]), psi0)
    assert seen["supplement_en_by_mp2"] is True


def test_the_kept_pair_selection_is_used_only_for_its_csf_list_and_a_corrupt_file_is_a_miss(tmp_path):
    csfs = [[[np.array([1.0, 1.0, 0.0, 0.0])], [12], np.array([1.0])]]
    other = [[[np.array([0.0, 0.0, 1.0, 1.0])], [3], np.array([1.0])]]
    selection = psi0_referenced_angles.stamped_pair_selection({"list_list_ia": [[]]}, csfs)
    assert psi0_referenced_angles.read_pair_selection(str(tmp_path), csfs) is None
    psi0_referenced_angles.write_pair_selection(str(tmp_path), selection)
    assert psi0_referenced_angles.read_pair_selection(str(tmp_path), csfs)["csf_fingerprint"] == selection["csf_fingerprint"]
    assert psi0_referenced_angles.read_pair_selection(str(tmp_path), other) is None
    (tmp_path / psi0_referenced_angles.PAIR_SELECTION_FILE).write_bytes(b"not a pickle")
    assert psi0_referenced_angles.read_pair_selection(str(tmp_path), csfs) is None
    with pytest.raises(ValueError):
        psi0_referenced_angles.stamped_pair_selection({"list_list_ia": [[], []]}, csfs)


def test_a_cache_entry_is_published_with_its_extra_files(tmp_path):
    """csf_ucsf_cache.save_entries writes the caller's files before the rename: the entry never exists without them."""
    import csf_ucsf_cache
    seen = []

    def extra(directory):
        seen.append(os.path.isdir(os.path.join(str(tmp_path), "key")))
        (Path(directory) / "extra.txt").write_text("x")
    csf_ucsf_cache.save_entries(str(tmp_path), "key", {"f": 1}, [[[np.zeros(4)], [0], np.array([1.0])]], write_extra_files=extra)
    assert seen == [False] and (tmp_path / "key" / "extra.txt").read_text() == "x"


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_main_with_psi0_angles_refuses_an_entry_without_its_pair_selection(tmp_path):
    first = subprocess.run(_h4_command(tmp_path / "out", tmp_path / "cache", *ADMITTED_STATES), cwd=_ROOT, capture_output=True,
                           text=True, timeout=600)
    assert first.returncode == 0, first.stderr[-3000:]
    [entry] = glob.glob(str(tmp_path / "cache" / "ucsf__*"))
    os.remove(os.path.join(entry, psi0_referenced_angles.PAIR_SELECTION_FILE))
    run = subprocess.run(_h4_command(tmp_path / "out2", tmp_path / "cache", *ADMITTED_STATES),
                         cwd=_ROOT, capture_output=True, text=True, timeout=600)
    assert run.returncode != 0 and "holds no pair selection" in run.stderr


def _sweep_config(**overrides):
    config = dict(lowest_mo_csf=0, highest_mo_csf=5, lowest_mo_ucsf=0, highest_mo_ucsf=5, max_seniority=4, shots=1000,
                  pair_amplitude_source="en-csf", avo=False, no_pairs=False, adaptive_sampling=True,
                  adaptive_sampling_scorer="en", enrich_samples=True, enrich_between_rounds=True, enforce_spin_symmetry=True,
                  split_spins=False, initial_sectors="0",
                  sector_admission_scorer="support_residual_norm", sector_admission_threshold=1e-6,
                  en_csf_angle_reference="previous_round_psi0")
    return {**config, **overrides}


@pytest.mark.parametrize("overrides, valid", [
    ({}, True),
    ({"pair_amplitude_source": "mp2"}, False),                                   # main.py: psi_0 angles are en-csf angles
    ({"avo": True}, False),
    ({"en_csf_angle_reference": "previous_round_psi0_capped"}, True),             # a legacy record value reads as current
    ({"en_csf_angle_reference": "no_such_reference"}, False),
    ({"enforce_spin_symmetry": False, "enrich_between_rounds": False}, False),   # O-28
    ({"sector_admission_scorer": None, "sector_admission_threshold": None, "initial_sectors": None}, False),   # psi_0 angles need admission
    ({"en_csf_angle_cap_magnitude": "sixth_pi"}, True),
    ({"en_csf_angle_cap_magnitude": "quarter_pi"}, True),
    ({"en_csf_angle_cap_magnitude": "pi_over_seven"}, False),
    ({"en_csf_angle_cap_magnitude": "sixth_pi", "avo": True, "en_csf_angle_reference": None}, False),   # caps en-csf angles only
])
def test_the_sweep_driver_refuses_what_main_refuses(overrides, valid):
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sweep
    assert sweep.validate_config(_sweep_config(**overrides), n_orbitals=6, n_electrons=6) is valid


def test_a_failed_rebuild_cache_write_does_not_end_the_run(h6, tmp_path, monkeypatch):
    import errno
    bag, E0, psi0, candidates = _seed0_round(h6)

    def full(*args, **kwargs):
        raise OSError(errno.ENOSPC, "No space left on device")
    monkeypatch.setattr(psi0_referenced_angles, "atomic_pickle", full)
    states, _, summary = _builder(h6, cache_dir=str(tmp_path), ucsf_cache_key="h6",
                                  donors_from_rebuilt_candidates=True)(candidates, bag, E0, psi0)
    assert summary["cache"] == "miss" and len(states) == len(candidates)


def test_the_sweep_driver_exits_non_zero_on_a_requested_cell_with_invalid_angle_options(tmp_path):
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sweep
    h4 = dict(highest_mo_csf=3, highest_mo_ucsf=3)
    ranges = {k: [v] for k, v in _sweep_config(enforce_spin_symmetry=False, enrich_between_rounds=False, **h4).items()}
    with pytest.raises(SystemExit) as exit_info:
        sweep.generate_parameter_grid(Path(BENCH_H4), ranges)
    assert exit_info.value.code not in (0, None)
    valid = sweep.generate_parameter_grid(Path(BENCH_H4), {k: [v] for k, v in _sweep_config(**h4).items()})
    assert len(valid) == 1 and valid[0]["en_csf_angle_cap"] == en_csf_angle_options.EN_CSF_ANGLE_CAP


def test_the_sweep_driver_keys_runs_of_different_cap_rules_apart():
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sweep
    new = _sweep_config(en_csf_angle_cap=en_csf_angle_options.EN_CSF_ANGLE_CAP)
    legacy = _sweep_config(en_csf_angle_reference="previous_round_psi0_capped")
    assert sweep.config_to_key(new) != sweep.config_to_key(legacy)
    assert (sweep.config_to_key(_sweep_config(en_csf_angle_reference="previous_round_psi0", en_csf_angle_cap="rebuilt_angles"))
            == sweep.config_to_key(legacy))
    fixed = _sweep_config(en_csf_angle_reference="fixed_reference")
    assert sweep.config_to_key(fixed) == sweep.config_to_key({**fixed, "en_csf_angle_reference": None})
    assert (sweep.config_to_key({**fixed, "en_csf_angle_reference": "closed_shell_reference"})
            == sweep.config_to_key({**fixed, "en_csf_angle_reference": None}))


def test_the_sweep_driver_keys_runs_of_different_cap_magnitudes_apart_and_forwards_the_flag():
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sweep
    default = sweep.config_to_key(_sweep_config())
    assert sweep.config_to_key(_sweep_config(en_csf_angle_cap_magnitude="quarter_pi")) == default
    assert sweep.config_to_key(_sweep_config(en_csf_angle_cap_magnitude=None)) == default
    assert sweep.config_to_key(_sweep_config(en_csf_angle_cap_magnitude="sixth_pi")) not in (
        default, sweep.config_to_key(_sweep_config(en_csf_angle_cap_magnitude="third_pi")))
    ranges = {k: [v] for k, v in _sweep_config(highest_mo_csf=3, highest_mo_ucsf=3, en_csf_angle_cap_magnitude="sixth_pi").items()}
    [config] = sweep.generate_parameter_grid(Path(BENCH_H4), ranges)
    assert config["en_csf_angle_cap_magnitude"] == "sixth_pi"
    mp2 = {**ranges, "pair_amplitude_source": ["mp2"], "en_csf_angle_reference": [None]}
    assert all(c.get("en_csf_angle_cap_magnitude") is None for c in sweep.generate_parameter_grid(Path(BENCH_H4), mp2))


def test_the_sweep_driver_reads_the_cap_magnitudes_of_a_results_directory(tmp_path):
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import json
    import parameter_sweep_naive_grid_search as sweep
    (tmp_path / "old.jsonl").write_text(
        json.dumps({"config": _sweep_config(), "status": "success"}) + "\n"
        + json.dumps({"config": _sweep_config(en_csf_angle_cap_magnitude="third_pi"), "status": "success"}) + "\n")
    of = lambda c: en_csf_angle_options.current_en_csf_angle_cap_magnitude(c.get("en_csf_angle_cap_magnitude"))
    assert sweep.en_csf_angle_cap_rules_of_sampling_records(str(tmp_path / "new.jsonl"), of=of) == {"quarter_pi", "third_pi"}


def test_the_sweep_driver_refuses_a_results_directory_of_another_cap_rule(tmp_path):
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import json
    import parameter_sweep_naive_grid_search as sweep
    (tmp_path / "old.jsonl").write_text(json.dumps({"config": _sweep_config(en_csf_angle_reference="previous_round_psi0_capped"),
                                                    "status": "success"}) + "\n")
    assert sweep.en_csf_angle_cap_rules_of_sampling_records(str(tmp_path / "new.jsonl")) == {"rebuilt_angles"}


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
@pytest.mark.parametrize("extra, message", [
    (["--adaptive_sampling", "--adaptive_sampling_scorer", "en_banditt_loo"], "needs --adaptive_sampling_scorer"),
    (["--adaptive_sampling"], "needs --adaptive_sampling_scorer"),
    (["--en_csf_angle_reference", "previous_round_psi0"], "needs adaptive_sampling")])
def test_main_refuses_before_any_setup(tmp_path, extra, message):
    run = subprocess.run([sys.executable, "main.py", BENCH_H4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600",
                          "--pair_amplitude_source", "en-csf", "--orbene_source", "diag_h1", "--nparal", "1",
                          "--output_dir", str(tmp_path), *extra],
                         cwd=_ROOT, capture_output=True, text=True, timeout=300)
    assert run.returncode != 0 and message in run.stderr


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_main_refuses_to_export_pair_amplitudes_with_psi0_referenced_angles(tmp_path):
    run = subprocess.run(_h4_command(tmp_path / "out", tmp_path / "cache", *ADMITTED_STATES, "--export_pair_amplitudes"),
                         cwd=_ROOT, capture_output=True, text=True, timeout=300)
    assert run.returncode != 0 and "--export_pair_amplitudes is not implemented" in run.stderr


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_the_cache_rebuild_script_turns_an_old_entry_into_the_current_one(tmp_path):
    """An entry built now, renamed and relabelled as one built before every angle was capped (key field
    en_csf_selfrow_clip, a hash of those fields), is rebuilt by the script from its pair selection into the same states."""
    import json
    import shutil
    import csf_ucsf_cache
    # the entries the script rebuilds were built before the pair order existed: the energy loop's order
    run = subprocess.run(_h4_command(tmp_path / "out", tmp_path / "cache", "--ucsf_pair_excitation_order", "global_energy_lowering",
                                     admission=False), cwd=_ROOT, capture_output=True,
                         text=True, timeout=600)
    assert run.returncode == 0, run.stderr[-3000:]
    [entry] = glob.glob(str(tmp_path / "cache" / "ucsf__*"))
    with open(os.path.join(entry, "manifest.json")) as f:
        manifest = json.load(f)
    fields = manifest["key_fields"]
    old_fields = {k: v for k, v in fields.items() if k != "en_csf_angle_cap"} | {"en_csf_selfrow_clip": "pi/4"}
    old_key = csf_ucsf_cache._key_digest(os.path.basename(entry).rsplit("__", 1)[0], old_fields)
    shutil.move(entry, str(tmp_path / "cache" / old_key))
    manifest["key_fields"] = old_fields
    with open(tmp_path / "cache" / old_key / "manifest.json", "w") as f:
        json.dump(manifest, f)
    script = os.path.join(_ROOT, "experiments", "rebuild_en_csf_ucsf_cache_entries_capped_at_quarter_pi.py")
    rebuilt = subprocess.run([sys.executable, script, "--cache_dir", str(tmp_path / "cache"), "--fcidump", BENCH_H4],
                             cwd=_ROOT, capture_output=True, text=True, timeout=600)
    assert rebuilt.returncode == 0, rebuilt.stderr[-3000:]
    assert os.path.basename(entry) in rebuilt.stdout
    new_states, _ = csf_ucsf_cache.load_entries(str(tmp_path / "cache"), os.path.basename(entry))
    old_states, _ = csf_ucsf_cache.load_entries(str(tmp_path / "cache"), old_key)
    for a, b in zip(new_states, old_states):
        assert [int(d) for d in a[1]] == [int(d) for d in b[1]] and np.allclose(a[2], b[2], rtol=0, atol=1e-14)
    assert os.path.exists(os.path.join(entry, psi0_referenced_angles.PAIR_SELECTION_FILE))


def test_the_sweep_driver_drops_invalid_cross_product_cells_but_runs_the_valid_ones():
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sweep
    ranges = {k: [v] for k, v in _sweep_config(highest_mo_csf=3, highest_mo_ucsf=3).items()}
    ranges["en_csf_angle_reference"] = ["fixed_reference", "previous_round_psi0"]
    ranges["enforce_spin_symmetry"] = [True, False]
    configs = sweep.generate_parameter_grid(Path(BENCH_H4), ranges)
    # psi_0-referenced angles without spin targeting are dropped (O-28); the driver records the donor source of the others
    assert sorted((c["en_csf_angle_reference"], c["enforce_spin_symmetry"], c.get("en_csf_angle_donor_source")) for c in configs) == [
        ("fixed_reference", False, None), ("fixed_reference", True, None),
        ("previous_round_psi0", True, "round_admitted_candidates")]


def test_the_sweep_driver_resumes_from_several_results_files_and_refuses_legacy_requests(tmp_path):
    import json
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sweep
    first, second = _sweep_config(shots=1000), _sweep_config(shots=2000)
    for name, config in (("a.jsonl", first), ("b.jsonl", second)):
        (tmp_path / name).write_text(json.dumps({"config": config, "status": "success"}) + "\n")
    completed, failed = sweep.load_completed_configs(str(tmp_path / "a.jsonl"))
    assert completed == {sweep.config_to_key(first), sweep.config_to_key(second)} and not failed
    with (tmp_path / "b.jsonl").open("a") as f:
        f.write(json.dumps({"config": _sweep_config(en_csf_angle_reference="future_value"), "status": "success"}) + "\n")
    with pytest.raises(SystemExit, match="cannot read"):
        sweep.load_completed_configs(str(tmp_path / "a.jsonl"))
    ranges = {k: [v] for k, v in _sweep_config(highest_mo_csf=3, highest_mo_ucsf=3,
                                               en_csf_angle_reference="previous_round_psi0_capped").items()}
    with pytest.raises(SystemExit, match="not current ones"):
        sweep.generate_parameter_grid(Path(BENCH_H4), ranges)


def test_theta_worker_pools_take_a_new_psi_ref_without_comparing_arrays(h6):
    """joblib compares a reused loky pool's initargs with ==; two different psi_ref (lists of arrays) used to raise."""
    first, _, _ = _thetas(h6, psi_ref=h6["psi_ref"], ref_info=h6["ref_info"], nparal=2)
    copy_of_psi_ref = [list(h6["psi_ref"][0]), list(h6["psi_ref"][1]), np.array(h6["psi_ref"][2], copy=True)]
    second, _, _ = _thetas(h6, psi_ref=copy_of_psi_ref, ref_info=h6["ref_info"], nparal=2)
    assert first == second


def _spin_patterns(occupation):
    """Every M_s = 0 determinant of the spatial pattern of ``occupation`` (its spin completion)."""
    occupation = np.asarray(occupation)
    norb = len(occupation) // 2
    spatial = occupation[0::2] + occupation[1::2]
    open_orbitals = [p for p in range(norb) if spatial[p] == 1]
    out = []
    for alpha in itertools.combinations(open_orbitals, len(open_orbitals) // 2):
        determinant = np.zeros(2 * norb)
        for p in range(norb):
            if spatial[p] == 2:
                determinant[2 * p] = determinant[2 * p + 1] = 1
            elif p in alpha:
                determinant[2 * p] = 1
            elif p in open_orbitals:
                determinant[2 * p + 1] = 1
        out.append(determinant)
    return out


def test_multideterminant_multiseniority_psi0_couplings_match_an_independent_route(h6, monkeypatch):
    """psi_0 over a spin-complete bag of seniorities 0 and 2 (H6): every <psi_0|H|X> the rebuild contracts from the PyCI
    residual equals Helm_between_CSFs(psi_0, X) with psi_0 written as an interleaved determinant sum, and is exactly 0 for an
    X touching the bag; E_0 from PyCI is <psi_0|H|psi_0> by Helm (hostile review 2026-10-20)."""
    import pyci
    import utilcsf
    from utils_sample_reallocation_optimized import _spinorb_to_ab, pyci_to_interleaved_phase
    ps = h6["ps"]
    seniority = [int((np.asarray(c[0][0])[0::2] != np.asarray(c[0][0])[1::2]).sum()) for c in ps["list_CSF"]]
    chosen = [seniority.index(0)] + [k for k, s in enumerate(seniority) if s == 2][:2]
    determinants = {}
    for k in chosen:
        for CSF in ps["pair_ex_space"][k]:
            for occupation in CSF[0]:
                for determinant in _spin_patterns(occupation):
                    determinants[_decimal(determinant)] = determinant
    bag_occupations = np.array(list(determinants.values()), dtype=float)
    hamiltonian = pyci.hamiltonian(h6["path"])
    wfn = pyci.fullci_wfn(hamiltonian.nbasis, 3, 3)
    for occupation in bag_occupations:
        wfn.add_det(list(_spinorb_to_ab(occupation)))
    energies, vectors = pyci.sparse_op(hamiltonian, wfn).solve(n=1, tol=1e-12)
    E0, psi0 = float(energies[0]), vectors[0]
    psi0_as_csf = [list(bag_occupations), [_decimal(o) for o in bag_occupations], pyci_to_interleaved_phase(bag_occupations) * psi0]
    assert utilcsf.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], psi0_as_csf, psi0_as_csf) == pytest.approx(E0, abs=1e-10)
    held = {int((o[0::2] != o[1::2]).sum()) for o in bag_occupations[np.abs(psi0) > 1e-13]}
    assert held == {0, 2}
    candidates = []
    for k in range(len(ps["list_CSF"])):
        occupation = per_csf_thetas.csf_spatial_occupation(ps["list_CSF"][k])
        groups = [np.asarray(ps["list_CSF"][k][0], dtype=float)] + [
            psi0_referenced_angles.pair_moved_occupations(ps["list_CSF"][k][0], int(g[0][0]), int(g[0][1]))
            for g in ps["list_list_ia"][k] if per_csf_thetas.pair_is_applicable(occupation, int(g[0][0]), int(g[0][1]))]
        if k not in chosen and not any(_decimal(d) in determinants for group in groups for d in group):
            candidates.append(h6["uids"][k])
    real = per_csf_thetas._reference_coupling
    checked = []

    def compared(CSF):
        value = real(CSF)
        if any(int(d) in determinants for d in CSF[1]):
            assert value == 0.0
        else:
            reference = utilcsf.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], psi0_as_csf, CSF)
            assert value == pytest.approx(reference, abs=1e-13)
            checked.append(abs(reference) > 1e-10)
        return value
    monkeypatch.setattr(per_csf_thetas, "_reference_coupling", compared)
    bag = [[[o], [_decimal(o)], np.array([1.0])] for o in bag_occupations]
    _, _, summary = _builder(h6, donors_from_rebuilt_candidates=True)(candidates, bag, E0, psi0)
    assert summary["reference_seniorities"] == "0-2" and summary["direct"] > 0
    assert len(checked) > 50 and sum(checked) > 20


def test_a_cap_magnitude_reads_as_pi_over_4_when_absent_and_is_its_own_angle_method_level():
    from sqdlab.registry import KNOBS
    knob = KNOBS["en_csf_angle_cap_magnitude"]
    assert knob.read({}) == knob.read({"en_csf_angle_cap_magnitude": None}) == "quarter_pi"
    assert knob.read({"en_csf_angle_cap_magnitude": "third_pi"}) == "third_pi"
    assert knob.argv(["sixth_pi"]) == ["--en-csf-angle-cap-magnitude", "sixth_pi"]
    method = en_csf_angle_options.en_csf_angle_method
    assert (method("previous_round_psi0", "every_angle") == method("previous_round_psi0", "every_angle", "quarter_pi")
            == "previous_round_psi0__cap_every_angle")
    assert method("previous_round_psi0", "every_angle", "sixth_pi") == "previous_round_psi0__cap_every_angle_sixth_pi"
    assert en_csf_angle_options.EN_CSF_ANGLE_CAP_MAGNITUDES["quarter_pi"].radians == per_csf_thetas.THETA_CAP
