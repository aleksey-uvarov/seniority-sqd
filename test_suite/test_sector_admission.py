"""Sector admission (--sector_admission_scorer, --sector_admission_threshold): from round 2 on, an envelope state joins the active
set only once H connects its open-shell pattern to psi_0 and its admission score exceeds the threshold.

Checked:
- the two-state score equals the lowest eigenvalue of the 2x2 problem [[E0, v], [v, eps]] built from Helm matrix elements, for a
  multi-determinant candidate with mixed signs (so a phase slip between PyCI's psi_0 and the interleaved coefficients shows), and
  adding the candidate's whole support to the bag lowers E0 at least that much;
- the residuals <d|H|psi_0> from the PyCI operator equal Helm sums (one state on H4, three on H6), and a candidate determinant
  already in the bag is refused;
- on H6 (single-determinant states, seniority 0..6), the open-shell connectivity filter drops candidates and admits exactly what
  scoring every envelope state would; a tiny threshold admits every coupled candidate, a huge one keeps round 1's states only,
  and a round with no connected candidate admits nothing;
- every scored candidate carries both scores and the capture fraction; spin enrichment between rounds runs with real UCSFs
  and is refused where a partner falls in a candidate (single-determinant states);
- validation (a zero or NaN threshold, missing settings), the CSV fields, the sweep driver and file names, and main.py end to end;
- alpha/beta bitstrings are exact beyond 53 orbitals.
"""
import glob
import itertools
import os
import subprocess
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from pyscf import ao2mo, gto, scf, tools  # noqa: E402

import utils_sample_reallocation_optimized as sampler  # noqa: E402
from csf_span_screen import ucsf_diagonal_energies  # noqa: E402
from fcidump_orbene import fcidump_to_utilcsf  # noqa: E402
from utilcsf import Helm_between_SDs, obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin  # noqa: E402

SHOTS = 3000


def _chain(tmp_path_factory, n):
    mol = gto.M(atom="; ".join(f"H 0 0 {1.1 * i}" for i in range(n)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    path = str(tmp_path_factory.mktemp(f"h{n}") / f"h{n}_sector_admission")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff), norb,
                                 mol.nelectron, nuc=mf.energy_nuc(), ms=0)
    Enuc, obt_s, tbt_s, _, nelec = fcidump_to_utilcsf(tools.fcidump.read(path), mo_energy_file=None, verbose=False, source="diag_h1")
    return dict(path=path, norb=norb, nelec=nelec, Enuc=Enuc, obt=obt_phys_spatial_to_spin(obt_s), tbt=tbt_phys_spatial_to_spin(tbt_s))


@pytest.fixture(scope="module")
def h4(tmp_path_factory):
    return _chain(tmp_path_factory, 4)


@pytest.fixture(scope="module")
def h6(tmp_path_factory):
    return _chain(tmp_path_factory, 6)


def _det(norb, alpha, beta):
    occ = np.zeros(2 * norb, dtype=int)
    occ[[2 * p for p in alpha]] = 1
    occ[[2 * p + 1 for p in beta]] = 1
    return occ


def _sd(occ):
    return [[occ], [int("".join(map(str, occ)), 2)], np.array([1.0])]


def _args(system):
    return sampler.ReoptScorerArgs(Enuc=system["Enuc"], obt=system["obt"], tbt=system["tbt"], fcidump_path=system["path"],
                                   nelec=system["nelec"], diagonalize_fn=sampler.make_pyci_diagonalizer(system["path"], system["nelec"]),
                                   eigensolver_tol=1e-12)


def _helm(system, bra, ket):
    return Helm_between_SDs(system["Enuc"], system["obt"], system["tbt"], bra, ket, lrdm=False)


def test_the_two_state_score_is_the_exact_two_state_lowering_and_a_lower_bound(h4):
    norb, n = h4["norb"], h4["nelec"] // 2
    # the bag: every determinant whose open shells are not {0, 2}, so psi_0 carries both signs of the PyCI-to-interleaved phase
    bag = [_det(norb, a, b) for a, b in itertools.product(itertools.combinations(range(norb), n), repeat=2) if set(a) ^ set(b) != {0, 2}]
    # candidate: orbitals 0 and 2 open (gerade x gerade on the chain, so it can couple), one of 1 and 3 doubly occupied
    # (2 spin arrangements x 2 pairs), mixed-sign coefficients
    support = [_det(norb, (a, d), (b, d)) for d in (1, 3) for a, b in ((0, 2), (2, 0))]
    coefficients = np.array([0.6, -0.5, 0.4, -0.48])
    coefficients /= np.linalg.norm(coefficients)
    candidate = [support, [int("".join(map(str, o)), 2) for o in support], coefficients]
    args = _args(h4)
    E0, psi0 = args.diagonalize_fn([_sd(o) for o in bag], tol=1e-12)
    eps = float(ucsf_diagonal_energies([candidate], h4["path"], h4["nelec"])[0])
    scored = sampler._connected_candidates(["a"], {"a": int(sampler.open_shell_masks(np.array(support[:1]))[0])},
                                           [_sd(o) for o in bag], psi0)
    scores = sampler._score_admission_candidates(scored, {"a": candidate}, [_sd(o) for o in bag], E0, psi0, args, {"a": eps})

    helm_bag = np.array([[_helm(h4, x, y) for y in bag] for x in bag])
    energies, vectors = np.linalg.eigh(helm_bag)
    v = coefficients @ np.array([[_helm(h4, x, y) for y in bag] for x in support]) @ vectors[:, 0]
    eps_helm = coefficients @ np.array([[_helm(h4, x, y) for y in support] for x in support]) @ coefficients
    two_state = energies[0] - np.linalg.eigvalsh(np.array([[energies[0], v], [v, eps_helm]]))[0]
    assert abs(v) > 1e-3 and eps == pytest.approx(eps_helm, abs=1e-10) and E0 == pytest.approx(energies[0], abs=1e-10)
    assert scores["a"]["two_state_energy_lowering"] == pytest.approx(two_state, rel=1e-8, abs=1e-12)
    residual_norm = scores["a"]["support_residual_norm"]
    assert scores["a"]["capture_fraction"] == pytest.approx(v ** 2 / residual_norm) and 0 < v ** 2 <= residual_norm + 1e-15
    enlarged = args.diagonalize_fn([_sd(o) for o in bag + support], tol=1e-12)[0]
    assert enlarged <= E0 - scores["a"]["two_state_energy_lowering"] + 1e-10


def test_the_two_state_formula_has_no_cancellation_for_a_weak_coupling():
    lowering = sampler.two_state_energy_lowering(np.array([1e-9]), np.array([1.0]), 1.0, 0.0)
    assert lowering == pytest.approx(1e-18, rel=1e-12)          # v^2 / gap; the difference form gives 0
    assert sampler.two_state_energy_lowering(np.array([0.1]), np.array([1.0]), -1.0, 0.0) == pytest.approx((np.sqrt(1.04) + 1) / 2)


@pytest.fixture(scope="module")
def h6_states(h6):
    norb, n = h6["norb"], h6["nelec"] // 2
    tagged, sector_of = [], {}
    for i, (a, b) in enumerate(itertools.product(itertools.combinations(range(norb), n), repeat=2)):
        tagged.append((_sd(_det(norb, a, b)), f"s{i}"))
        sector_of[f"s{i}"] = len(set(a) ^ set(b))
    return tagged, sector_of


def _admission_run(system, states, threshold, *, scorer_name="support_residual_norm", rounds=3, enrich_list_fn=None):
    tagged, sector_of = states
    energies = ucsf_diagonal_energies([state for state, _ in tagged], system["path"], system["nelec"])
    _, used, history, summary = sampler.adaptive_sample(
        tagged_states=tagged, total_shots=SHOTS, wisdom={uid: 1.0 for _, uid in tagged}, scorer=sampler.make_uniform_scorer(),
        rng=np.random.default_rng(0), scorer_args=_args(system), adaptation=1.0, n_rounds=rounds, per_state_seed=5,
        sector_of=sector_of, gradual_sector_growth=True, initial_sectors=[0], sector_step=6,
        sector_admission_scorer=scorer_name, sector_admission_threshold=threshold, enrich_list_fn=enrich_list_fn,
        ucsf_diagonal_energy_by_uid={uid: float(e) for (_, uid), e in zip(tagged, energies)})
    assert sum(used.values()) == SHOTS
    return history, summary


def _active(history, r):
    return {row["uid"] for row in history if row["round"] == r and row["active"]}


def test_the_connectivity_filter_drops_candidates_but_admits_what_scoring_all_of_them_would(h6, h6_states, monkeypatch):
    history, summary = _admission_run(h6, h6_states, 1e-12)
    with monkeypatch.context() as patch:
        patch.setattr(sampler, "connected_to_psi0", lambda masks, *_: np.ones(len(masks), dtype=bool))
        everything, summary_everything = _admission_run(h6, h6_states, 1e-12)
    assert [_active(history, r) for r in (1, 2, 3)] == [_active(everything, r) for r in (1, 2, 3)]
    assert summary[1]["n_candidates"] < summary_everything[1]["n_candidates"]
    scored = [row for row in everything if row["round"] == 2 and row["admission_score"] is not None]
    dropped = {row["uid"] for row in scored} - {row["uid"] for row in history if row["round"] == 2 and row["admission_score"] is not None}
    assert dropped and all(row["admission_score"] == 0.0 for row in scored if row["uid"] in dropped)


def test_a_tiny_threshold_admits_every_coupled_candidate_and_a_huge_one_none(h6, h6_states):
    tagged, sector_of = h6_states
    history, summary = _admission_run(h6, h6_states, 1e-12)
    seed = {u for u, s in sector_of.items() if s == 0}
    assert _active(history, 1) == seed
    positive = {row["uid"] for row in history if row["round"] == 2 and (row["admission_score"] or 0) > 1e-12}
    assert _active(history, 2) == seed | positive and positive
    assert summary[1]["n_newly_admitted"] == len(positive) and summary[1]["n_admitted"] == len(seed | positive)
    assert all(row["shots_round_total"] == 0 for row in history if not row["active"])
    frozen, frozen_summary = _admission_run(h6, h6_states, 1e9)
    assert all(_active(frozen, r) == seed for r in (1, 2, 3))
    assert [row["n_newly_admitted"] for row in frozen_summary] == [0, 0, 0]


def test_a_round_that_admits_more_states_than_it_has_shots_stops_the_run(h6, h6_states):
    """60 shots over 3 rounds fund the 20 seed states of round 1; round 2 admits more states than its 20 shots (owner,
    2026-11-17: a round with fewer shots than active states is refused, here at the round, where the count first exists)."""
    tagged, sector_of = h6_states
    energies = ucsf_diagonal_energies([state for state, _ in tagged], h6["path"], h6["nelec"])
    with pytest.raises(ValueError, match="round 2 has 20 shots for [0-9]+ active states"):
        sampler.adaptive_sample(
            tagged_states=tagged, total_shots=60, wisdom={uid: 1.0 for _, uid in tagged}, scorer=sampler.make_uniform_scorer(),
            rng=np.random.default_rng(0), scorer_args=_args(h6), adaptation=1.0, n_rounds=3, per_state_seed=5,
            sector_of=sector_of, gradual_sector_growth=True, initial_sectors=[0], sector_step=6,
            sector_admission_scorer="support_residual_norm", sector_admission_threshold=1e-12,
            ucsf_diagonal_energy_by_uid={uid: float(e) for (_, uid), e in zip(tagged, energies)})


def test_the_two_state_score_runs_with_cached_diagonal_energies(h6, h6_states, tmp_path):
    tagged, _ = h6_states
    energies = ucsf_diagonal_energies([state for state, _ in tagged], h6["path"], h6["nelec"], str(tmp_path))
    assert (tmp_path / "ucsf_diagonal_energies.npy").exists()
    again = ucsf_diagonal_energies([state for state, _ in tagged], h6["path"], h6["nelec"], str(tmp_path))
    assert np.array_equal(energies, again)
    first = tagged[0][0][0][0]
    assert energies[0] == pytest.approx(_helm(h6, first, first), abs=1e-10)
    history, summary = _admission_run(h6, h6_states, 1e-6, scorer_name="two_state_energy_lowering")
    assert 0 < summary[1]["n_newly_admitted"] < summary[1]["n_candidates"]
    scored = [row for row in history if row["admission_score"] is not None]
    assert all(row["admission_score"] == row["admission_two_state_energy_lowering"] for row in scored)
    assert all(row["admission_support_residual_norm"] is not None and row["admission_capture_fraction"] is not None for row in scored)


def test_admission_is_refused_without_its_requirements(h6, h6_states):
    tagged, sector_of = h6_states
    base = dict(tagged_states=tagged, total_shots=SHOTS, wisdom={}, scorer=sampler.make_uniform_scorer(),
                rng=np.random.default_rng(0), scorer_args=_args(h6), adaptation=1.0, n_rounds=3, sector_of=sector_of)
    growth = dict(gradual_sector_growth=True, initial_sectors=[0], sector_step=6)
    with pytest.raises(ValueError, match="both its scorer and its threshold"):
        sampler.adaptive_sample(**base, **growth, sector_admission_scorer="support_residual_norm")
    with pytest.raises(ValueError, match="needs gradual sector growth"):
        sampler.adaptive_sample(**base, sector_admission_scorer="support_residual_norm", sector_admission_threshold=1e-6)
    with pytest.raises(ValueError, match="needs ucsf_diagonal_energy_by_uid"):
        sampler.adaptive_sample(**base, **growth, sector_admission_scorer="support_residual_norm", sector_admission_threshold=1e-6)


def test_enrichment_partners_inside_a_candidate_are_refused_not_scored(h6, h6_states):
    """Single-determinant states put several states on one open-shell pattern, so a spin partner of a sampled one is another
    state's support: the overlap check refuses it. Real UCSFs (one per pattern) never trigger it."""
    from utilcsf import spin_complete_determinant_list
    with pytest.raises(ValueError, match="shares a determinant with the bag"):
        _admission_run(h6, h6_states, 1e-4, enrich_list_fn=spin_complete_determinant_list)


def _main_args(*extra):
    from main import make_parser
    return make_parser().parse_args(["x", "0", "9", "0", "9", "--adaptive_sampling", "--adaptive_sampling_scorer", "en", *extra])


# sector admission with everything it needs: the states of admitted sectors are built with en-csf angles referenced to psi_0
# (spin targeted), a pair order from the sector alone, and donors among the admitted sectors
ADMISSION = ("--initial_sectors", "0", "--sector_admission_scorer", "support_residual_norm", "--sector_admission_threshold", "1e-6",
             "--pair_amplitude_source", "en-csf", "--en_csf_angle_reference", "previous_round_psi0",
             "--en_csf_angle_donor_source", "round_admitted_candidates", "--ucsf_pair_excitation_order", "fermi_level_distance",
             "--enforce_spin_symmetry", "--enrich_samples", "--enrich_between_rounds")


def _without(flags, flag, n_values=1):
    k = flags.index(flag)
    return flags[:k] + flags[k + 1 + n_values:]


def test_main_validates_the_admission_flags():
    from main import make_parser, validate_arguments
    validate_arguments(_main_args(*ADMISSION))
    with pytest.raises(ValueError, match="go together"):
        validate_arguments(_main_args(*_without(ADMISSION, "--sector_admission_threshold")))
    with pytest.raises(ValueError, match="needs --initial_sectors"):
        validate_arguments(_main_args(*_without(ADMISSION, "--initial_sectors")))
    with pytest.raises(ValueError, match="scores a sector's state"):
        validate_arguments(_main_args(*ADMISSION, "--sector_admission_scorer", "two_state_energy_lowering"))
    with pytest.raises(ValueError, match="needs --pair_amplitude_source en-csf"):
        validate_arguments(_main_args(*ADMISSION, "--pair_amplitude_source", "mp2"))
    with pytest.raises(ValueError, match="needs a pair order computed from the sector alone"):
        validate_arguments(_main_args(*_without(ADMISSION, "--ucsf_pair_excitation_order")))      # the default order needs every sector's CSF
    with pytest.raises(ValueError, match="needs --en_csf_angle_reference previous_round_psi0"):
        validate_arguments(_main_args(*_without(_without(ADMISSION, "--en_csf_angle_reference"), "--en_csf_angle_donor_source")))
    with pytest.raises(ValueError, match="it is refused with --sector_admission_scorer"):
        validate_arguments(_main_args(*ADMISSION, "--adaptive_sampling_scorer", "en_bandit_loo"))
    with pytest.raises(ValueError, match="needs the pair window"):       # CSF window 0-9, pair window 0-7
        validate_arguments(make_parser().parse_args(["x", "0", "9", "0", "7", "--adaptive_sampling", "--adaptive_sampling_scorer",
                                                     "en", *ADMISSION]))


BENCH_H4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")


def test_main_runs_sector_admission_end_to_end(tmp_path):
    import pandas as pd
    if not os.path.exists(BENCH_H4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    def run(out, *extra):
        return subprocess.run(
            [sys.executable, "main.py", BENCH_H4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3",
             "--per_state_seeding", "--theta_ref_seniority", "0", "--orbene_source", "diag_h1", "--nparal", "1",
             "--adaptive_sampling", "--adaptive_sampling_scorer", "en", "--no_explicit_access_to_qsense_amplitudes",
             "--adaptive_n_rounds", "3", "--export_round_history", *ADMISSION, "--fermi_level_distance_in_any_frame",
             "--cache_dir", str(tmp_path / "cache"), "--output_dir", str(out), *extra],
            cwd=_ROOT, capture_output=True, text=True, timeout=300)

    result = run(tmp_path / "plain")
    assert result.returncode == 0, result.stderr[-3000:]
    [history_file] = glob.glob(str(tmp_path / "plain" / "round_history_*.csv"))
    assert "_admitDres1e-06" in history_file and "_sectors" not in history_file
    history = pd.read_csv(history_file)
    summary = pd.read_csv(history_file.replace("round_history_", "round_summary_"))
    states = pd.read_csv(history_file.replace("round_history_", "ucsf_states_"))
    assert {"active", "admission_score", "admission_two_state_energy_lowering", "admission_support_residual_norm",
            "admission_capture_fraction"} <= set(history) and {"n_admitted", "n_candidates", "n_newly_admitted"} <= set(summary)
    # one row per sector that was ever active or scored: round 1 has the seed sector alone, a state exists from its admission on
    assert len(states) == history.uid.nunique() and (history[history["round"] == 1].uid.nunique() == 1)
    assert (states.first_active_round == 1).sum() == (history[history["round"] == 1].active == 1).sum() == 1
    assert (states.shots_total.sum() == 600) and (history[history.active == 0].shots_round_total == 0).all()
    assert summary.n_newly_admitted.iloc[1] > 0 and summary.n_admitted.iloc[-1] == states.first_active_round.notna().sum()
    scored = history[history.admission_score.notna()]
    assert (scored.admission_score == scored.admission_support_residual_norm).all() and scored.admission_capture_fraction.isna().all()
    assert not glob.glob(str(tmp_path / "cache" / "*" / "ucsf_diagonal_energies.npy"))        # no state of a candidate is read

    # a command written for the pool of states still runs when its growth opens every sector at round 2, to the same energy
    energy = lambda r: float(r.stdout.strip().splitlines()[-1])
    as_before = run(tmp_path / "growth", "--gradual_sector_growth", "--sector_step", "4")
    assert as_before.returncode == 0, as_before.stderr[-3000:]
    assert energy(as_before) == energy(result) and glob.glob(str(tmp_path / "growth" / "round_history_*_sectors0_step4_admitDres1e-06*"))
    narrower = run(tmp_path / "narrow", "--gradual_sector_growth", "--sector_step", "2")
    assert narrower.returncode != 0 and "every sector is a candidate from round 2" in narrower.stderr


def test_sweep_validates_keys_and_forwards_the_admission_knobs(h4, monkeypatch):
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sw
    config = dict(input_molecule=h4["path"], lowest_mo_csf=0, highest_mo_csf=3, lowest_mo_ucsf=0, highest_mo_ucsf=3,
                  max_seniority=2, shots=1000, mp2_ampld_thrsh=0.0, nparal=1, pair_amplitude_source="mp2", avo=False,
                  seed=5, adaptive_sampling=True, adaptive_sampling_scorer="en", exploration=0.0, adaptation=1.0,
                  adaptive_n_rounds=3, gradual_sector_growth=True, initial_sectors="0", sector_step=4)
    admitted = dict(config, sector_admission_scorer="two_state_energy_lowering", sector_admission_threshold=1e-5)
    assert sw.validate_config(admitted, 4, 4)
    assert not sw.validate_config(dict(admitted, sector_admission_threshold=None), 4, 4)
    assert not sw.validate_config(dict(admitted, gradual_sector_growth=False, initial_sectors=None, sector_step=None), 4, 4)
    assert sw.config_to_key(config) == sw.config_to_key(dict(config, sector_admission_scorer=None))
    assert sw.config_to_key(config) != sw.config_to_key(admitted)
    assert sw.config_to_key(admitted) != sw.config_to_key(dict(admitted, sector_admission_threshold=1e-6))
    box = {}

    class _Result:
        returncode = 0
        stdout = "Generated 1 CSFs\n1\n-1.0\n"
        stderr = ""

    monkeypatch.setattr(sw.subprocess, "run", lambda cmd, **kwargs: box.update(cmd=cmd) or _Result())
    sw.run_single_experiment(dict(config))
    assert "--sector_admission_scorer" not in box["cmd"]
    sw.run_single_experiment(dict(admitted))
    cmd = box["cmd"]
    assert cmd[cmd.index("--sector_admission_scorer") + 1] == "two_state_energy_lowering"
    assert float(cmd[cmd.index("--sector_admission_threshold") + 1]) == 1e-5


def test_round_file_names_carry_the_admission_knobs():
    from sqdlab.layout import parse_round_file
    stem = ("_mol_csf0-9_ucsf0-9_sen6_shots10000_uniform_adaptive_scoreren_expl0.0_adapt1.0_rounds3_tol1e-08_sectors0_step10"
            "_admitD2state1e-05_noqsenseamp.csv")
    for kind in ("round_history", "round_summary", "ucsf_states"):
        parsed = parse_round_file(kind + stem)
        assert parsed["sector_admission_scorer"] == "two_state_energy_lowering"
        assert parsed["sector_admission_threshold"] == 1e-5 and parsed["sector_step"] == 10
    plain = parse_round_file("round_history" + stem.split("_admit")[0] + "_noqsenseamp.csv")
    assert parse_round_file("round_history" + stem.replace("D2state1e-05", "Dres1e-08"))["sector_admission_scorer"] == "support_residual_norm"
    from sqdlab.registry import SECTOR_ADMISSION_SCORER_OF_FILE_TOKEN
    assert {v: k for k, v in SECTOR_ADMISSION_SCORER_OF_FILE_TOKEN.items()} == sampler.SECTOR_ADMISSION_FILE_TOKENS
    assert plain["sector_admission_scorer"] is None and plain["sector_admission_threshold"] is None


def test_the_residuals_match_helm_and_a_candidate_in_the_bag_is_refused(h4):
    norb, n = h4["norb"], h4["nelec"] // 2
    dets = [_det(norb, a, b) for a, b in itertools.product(itertools.combinations(range(norb), n), repeat=2)]
    bag, support = dets[::2], dets[1::2][:6]
    args = _args(h4)
    E0, psi0 = args.diagonalize_fn([_sd(o) for o in bag], tol=1e-12)
    helm_psi0 = sampler.pyci_to_interleaved_phase(np.array(bag)) * psi0
    [residual] = sampler.ucsf_support_residuals([[support, None, None]], [_sd(o) for o in bag], psi0, h4["path"], h4["nelec"])
    expected = [sum(c * _helm(h4, d, b) for c, b in zip(helm_psi0, bag)) for d in support]
    assert np.allclose(residual, expected, atol=1e-12) and np.abs(expected).max() > 1e-3
    with pytest.raises(ValueError, match="shares a determinant with the bag"):
        sampler.ucsf_support_residuals([[support + bag[:1], None, None]], [_sd(o) for o in bag], psi0, h4["path"], h4["nelec"])


def test_a_zero_or_nan_threshold_is_refused():
    from main import validate_arguments
    growth = ("--gradual_sector_growth", "--initial_sectors", "0", "--sector_step", "4", "--sector_admission_scorer", "support_residual_norm")
    for bad in ("0", "nan"):
        with pytest.raises(ValueError, match="must be > 0"):
            validate_arguments(_main_args(*growth, "--sector_admission_threshold", bad))


def test_a_round_with_no_connected_candidate_admits_nothing(h6, h6_states):
    tagged, sector_of = h6_states
    far = ([(state, uid) for state, uid in tagged if sector_of[uid] in (0, 6)], sector_of)       # 6 open shells: > 4 from every seniority-0 source
    history, summary = _admission_run(h6, far, 1e-12)
    assert [row["n_candidates"] for row in summary] == [0, 0, 0] and [row["n_newly_admitted"] for row in summary] == [0, 0, 0]
    assert all(_active(history, r) == {u for u, s in sector_of.items() if s == 0} for r in (1, 2, 3))


def test_the_residuals_split_over_several_states_on_a_wider_system(h6, monkeypatch):
    import pyci

    norb, n = h6["norb"], h6["nelec"] // 2
    dets = [_det(norb, a, b) for a, b in itertools.product(itertools.combinations(range(norb), n), repeat=2)]
    args = _args(h6)
    operator_rows = []
    sparse_op = pyci.sparse_op

    def recording_sparse_op(*positional, **keywords):
        operator_rows.append(keywords.get("nrow"))
        return sparse_op(*positional, **keywords)

    monkeypatch.setattr(pyci, "sparse_op", recording_sparse_op)
    # a large bag with small supports, then a small bag with large supports: the rows are the smaller side either way
    for bag, rest in ((dets[::3], [d for i, d in enumerate(dets) if i % 3]), (dets[:6], dets[6:])):
        states = [[rest[:7], None, None], [rest[7:20], None, None], [rest[20:21], None, None]] if len(bag) > 21 else \
                 [[rest[:150], None, None], [rest[150:], None, None]]
        _, psi0 = args.diagonalize_fn([_sd(o) for o in bag], tol=1e-12)
        helm_psi0 = sampler.pyci_to_interleaved_phase(np.array(bag)) * psi0
        operator_rows.clear()
        residuals = sampler.ucsf_support_residuals(states, [_sd(o) for o in bag], psi0, h6["path"], h6["nelec"])
        assert operator_rows == [min(len(bag), sum(len(state[0]) for state in states))]
        for state, residual in zip(states, residuals):
            expected = [sum(c * _helm(h6, d, b) for c, b in zip(helm_psi0, bag)) for d in state[0]]
            assert residual.shape == (len(state[0]),) and np.allclose(residual, expected, atol=1e-12)
        assert np.abs(np.concatenate(residuals)).max() > 1e-3
    assert sampler.ucsf_support_residuals([], [_sd(o) for o in bag], psi0, h6["path"], h6["nelec"]) == []


def _decimal(occ):
    return int("".join(map(str, occ)), 2)


def test_the_residual_outside_the_bag_is_the_signed_sum_over_the_bag_on_every_determinant_h_connects(h6):
    """residual_outside_bag against explicit Helm sums over every determinant of H6 outside the bag: the listed ones match,
    the others have no coupling; grouped by open-shell pattern it gives each sector's D_res; read per state it gives
    ucsf_support_residuals' arrays."""
    norb, n = h6["norb"], h6["nelec"] // 2
    dets = [_det(norb, a, b) for a, b in itertools.product(itertools.combinations(range(norb), n), repeat=2)]
    bag = dets[::7]
    rest = [d for d in dets if _decimal(d) not in {_decimal(b) for b in bag}]
    args = _args(h6)
    _, psi0 = args.diagonalize_fn([_sd(o) for o in bag], tol=1e-12)
    helm_psi0 = sampler.pyci_to_interleaved_phase(np.array(bag)) * psi0
    outside = sampler.residual_outside_bag([_sd(o) for o in bag], psi0, h6["path"], h6["nelec"])
    explicit = {_decimal(d): sum(c * _helm(h6, d, b) for c, b in zip(helm_psi0, bag)) for d in rest}
    assert outside.bag_decimals == {_decimal(b) for b in bag} and set(outside.residual_of) <= set(explicit)
    assert len(outside.residual_of) == len(outside.decimals) == len(outside.sectors) == len(outside.residual)
    assert all(outside.residual_of.get(d, 0.0) == pytest.approx(r, abs=1e-12) for d, r in explicit.items())
    assert max(map(abs, explicit.values())) > 1e-3
    # the operator built for a few bag determinants at a time (a memory bound) gives the same determinants in the same order
    # and the same residuals to the last bit as one operator over the whole bag, whatever the block (bug ledger O-43)
    one_operator = sampler.residual_outside_bag([_sd(o) for o in bag], psi0, h6["path"], h6["nelec"], rows_per_operator=None)
    assert len(bag) > sampler.RESIDUAL_ROWS_PER_OPERATOR or np.array_equal(outside.residual, one_operator.residual)
    for rows in (1, 3, len(bag) - 1, len(bag), len(bag) + 5):
        blocks = sampler.residual_outside_bag([_sd(o) for o in bag], psi0, h6["path"], h6["nelec"], rows_per_operator=rows)
        assert np.array_equal(blocks.decimals, one_operator.decimals) and np.array_equal(blocks.sectors, one_operator.sectors)
        assert blocks.residual.tobytes() == one_operator.residual.tobytes()
        assert sampler.sector_residual_norms(blocks) == sampler.sector_residual_norms(one_operator)
    # from one determinant H reaches its single and double excitations only: the others are not listed and have no coupling
    single = sampler.residual_outside_bag([_sd(dets[0])], np.array([1.0]), h6["path"], h6["nelec"])
    unlisted = [d for d in dets[1:] if _decimal(d) not in single.residual_of]
    assert unlisted and all(abs(_helm(h6, d, dets[0])) < 1e-12 for d in unlisted)

    by_sector = {}
    for d, mask in zip(rest, sampler.open_shell_masks(np.array(rest)).tolist()):
        by_sector[mask] = by_sector.get(mask, 0.0) + explicit[_decimal(d)] ** 2
    norms = sampler.sector_residual_norms(outside)
    assert set(norms) <= set(by_sector) and all(norms.get(m, 0.0) == pytest.approx(v, abs=1e-12) for m, v in by_sector.items())

    states = [[group, [_decimal(d) for d in group], None] for group in (rest[:7], rest[7:60], rest[60:61])]
    listed = sampler.ucsf_support_residuals(states, [_sd(o) for o in bag], psi0, h6["path"], h6["nelec"])
    read = sampler.support_residuals_outside_bag(states, outside)
    assert all(a.shape == b.shape and np.allclose(a, b, atol=1e-12) for a, b in zip(read, listed))
    with pytest.raises(ValueError, match="shares a determinant with the bag"):
        sampler.support_residuals_outside_bag([[bag[:1], [_decimal(bag[0])], None]], outside)


def test_contributions_from_two_bag_determinants_cancel_in_the_residual(h6):
    """The residual of a determinant is the signed sum over the bag: with c_2 = -c_1 H_D1 / H_D2 it vanishes on D, while the
    sum of the squared contributions (which would admit D's sector on its own) does not."""
    norb, n = h6["norb"], h6["nelec"] // 2
    dets = [_det(norb, a, b) for a, b in itertools.product(itertools.combinations(range(norb), n), repeat=2)]
    first = dets[0]
    second, target, h1, h2 = next((s, d, _helm(h6, d, first), _helm(h6, d, s)) for s in dets[1:] for d in dets[1:]
                                  if d is not s and abs(_helm(h6, d, first)) > 1e-3 and abs(_helm(h6, d, s)) > 1e-3)
    in_bag = {_decimal(first), _decimal(second)}
    helm_psi0 = np.array([1.0, -h1 / h2]) / np.hypot(1.0, h1 / h2)
    bag = [first, second]
    psi0 = sampler.pyci_to_interleaved_phase(np.array(bag)) * helm_psi0
    outside = sampler.residual_outside_bag([_sd(o) for o in bag], psi0, h6["path"], h6["nelec"])
    assert (h1 * helm_psi0[0]) ** 2 + (h2 * helm_psi0[1]) ** 2 > 1e-7
    assert abs(outside.residual_of.get(_decimal(target), 0.0)) < 1e-12
    # the sector still gets the other determinants' residuals, each a signed sum too
    mask = int(sampler.open_shell_masks(np.array([target]))[0])
    expected = sum(sum(c * _helm(h6, d, b) for c, b in zip(helm_psi0, bag)) ** 2 for d in dets
                   if _decimal(d) not in in_bag and int(sampler.open_shell_masks(np.array([d]))[0]) == mask)
    assert sampler.sector_residual_norms(outside).get(mask, 0.0) == pytest.approx(expected, abs=1e-12)


def test_admission_and_the_exact_pt_scorer_of_a_round_share_one_residual(h6, h6_states, monkeypatch):
    calls = []
    residual_outside_bag = sampler.residual_outside_bag
    monkeypatch.setattr(sampler, "residual_outside_bag", lambda *a, **k: calls.append(len(a[0])) or residual_outside_bag(*a, **k))
    tagged, sector_of = h6_states
    args = _args(h6)
    energies = ucsf_diagonal_energies([state for state, _ in tagged], h6["path"], h6["nelec"])
    _, _, _, summary = sampler.adaptive_sample(
        tagged_states=tagged, total_shots=SHOTS, wisdom={uid: 1.0 for _, uid in tagged}, scorer=sampler.make_en_scorer(args),
        rng=np.random.default_rng(0), scorer_args=args, adaptation=1.0, n_rounds=3, per_state_seed=5,
        sector_of=sector_of, gradual_sector_growth=True, initial_sectors=[0], sector_step=6,
        sector_admission_scorer="support_residual_norm", sector_admission_threshold=1e-12,
        ucsf_diagonal_energy_by_uid={uid: float(e) for (_, uid), e in zip(tagged, energies)})
    # one residual per round with a ground state (rounds 2 and 3), on that round's bag
    assert calls == [row["cumulative_unique_dets"] for row in summary[:2]]


def test_bitstrings_are_exact_beyond_53_orbitals_and_main_agrees():
    from main import spinorb_to_ab_bitstrings
    occ = np.zeros(120)
    occ[[0, 118]] = 1.0          # alpha in orbitals 0 and 59
    assert sampler._spinorb_to_ab(occ) == spinorb_to_ab_bitstrings(occ) == (1 + 2 ** 59, 0)
    with pytest.raises(ValueError, match="at most 64"):
        sampler._spinorb_to_ab(np.zeros(130))


def test_the_sector_selection_column_tells_the_arms_apart():
    import pandas as pd
    from types import SimpleNamespace
    from sqdlab.analysis import prepare
    rows = pd.DataFrame(dict(shots=[1e5] * 4, method=["en"] * 3 + ["uniform"], amp_access=[False] * 3 + [None],
                             pp_rot=["none"] * 4, S2_before=[0.0] * 4, S2_after=[0.0] * 4, rounds=[3, 3, 3, None],
                             exploration=[0.0] * 3 + [None], initial_sectors=[None, "0", "0", None],
                             gradual_sector_growth=[False, True, True, None],
                             sector_admission_scorer=[None, None, "support_residual_norm", None],
                             sector_admission_threshold=[None, None, 1e-6, None]))
    out = prepare(rows, SimpleNamespace(min_shots=1))
    assert out.sector_selection.tolist()[:3] == ["all_states", "growth", "support_residual_norm_1e-06"]
    assert pd.isna(out.sector_selection.iloc[3])


def test_fermi_distance_frame_check_does_not_depend_on_the_cache(tmp_path):
    """Without --fermi_level_distance_in_any_frame, the Fermi-distance order is refused where the orbital energies do not ascend,
    whether or not the UCSF cache holds the run's seed state. The check sat in compute_pair_selection, which a cache hit skips,
    and the flag is not in the cache key: on a warm cache the run sampled round 1 and failed at round 2 (bug ledger O-42)."""
    import shutil
    if not os.path.exists(BENCH_H4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    fcidump = str(tmp_path / "h4.fcidump")
    shutil.copy(BENCH_H4, fcidump)
    np.save(fcidump + "_mo_energy.npy", np.array([0.3, -0.5, 0.1, 0.9]))        # not ascending: not an HF frame
    def run(out, *extra):
        return subprocess.run(
            [sys.executable, "main.py", fcidump, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3",
             "--per_state_seeding", "--theta_ref_seniority", "0", "--orbene_source", "sidecar", "--nparal", "1",
             "--adaptive_sampling", "--adaptive_sampling_scorer", "en", "--no_explicit_access_to_qsense_amplitudes",
             "--adaptive_n_rounds", "3", *ADMISSION, "--cache_dir", str(tmp_path / "cache"), "--output_dir", str(out), *extra],
            cwd=_ROOT, capture_output=True, text=True, timeout=300)

    cold = run(tmp_path / "cold")
    assert cold.returncode != 0 and "needs orbital energies that ascend" in cold.stderr
    with_flag = run(tmp_path / "with_flag", "--fermi_level_distance_in_any_frame")        # fills the cache
    assert with_flag.returncode == 0, with_flag.stderr[-3000:]
    warm = run(tmp_path / "warm")
    assert warm.returncode != 0 and "needs orbital energies that ascend" in warm.stderr and "Loaded" not in warm.stdout
