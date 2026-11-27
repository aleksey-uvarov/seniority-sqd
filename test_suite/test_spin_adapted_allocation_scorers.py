"""Allocation scorers for a spin-pure psi_0 (en_config, residual_norm; bug ledger O-22).

Under --enforce_spin_symmetry psi_0 is the bag's lowest singlet, not its lowest root, and make_en_scorer's determinant
denominator h_dd - E_0 goes negative for open-shell determinants whose singlet lies above E_0 (their diagonal is a spin
average). en_config scores whole spatial configurations with the energy of the residual direction psi_0 couples to and the
two-state formula. Checked on an H6 chain against dense matrices built independently of the scorer (PyCI's full-space H
in the interleaved convention, cross-checked against Helm_between_SDs), on a spin-complete bag with no closed shell whose
lowest root is not a singlet: the scores match the formula, never go negative, never exceed the exact singlet energy drop,
and the bag holds both kinds of negative determinant denominator (spin artifacts and genuine singlets below E_0)."""
import itertools
import os
import sys

import numpy as np
import pytest
import scipy.sparse as sp

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from pyscf import ao2mo, gto, scf, tools  # noqa: E402

import utils_sample_reallocation_optimized as sampler  # noqa: E402
from fcidump_orbene import fcidump_to_utilcsf  # noqa: E402
from utilcsf import Helm_between_SDs, obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin  # noqa: E402


def _decimal(occ):
    return int("".join(str(int(x)) for x in occ), 2)


@pytest.fixture(scope="module")
def h6(tmp_path_factory):
    import pyci

    z = np.concatenate([[0.0], np.cumsum([1.9, 2.0, 1.85, 2.05, 1.95])])     # unequal: no symmetry zeros by accident
    mol = gto.M(atom="; ".join(f"H 0 0 {x}" for x in z), basis="sto-3g", unit="angstrom", verbose=0)
    mf = scf.RHF(mol).run()
    n = mol.nao
    path = str(tmp_path_factory.mktemp("h6") / "h6_chain")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff), n, n,
                                 nuc=mf.energy_nuc(), ms=0)
    occs = []
    for a in itertools.combinations(range(n), n // 2):
        for b in itertools.combinations(range(n), n // 2):
            occ = np.zeros(2 * n, dtype=int)
            occ[[2 * i for i in a]] = 1
            occ[[2 * i + 1 for i in b]] = 1
            occs.append(occ)
    occs = np.array(occs)
    ham = pyci.hamiltonian(path)
    wfn = pyci.fullci_wfn(ham.nbasis, n // 2, n // 2)
    for occ in occs:
        wfn.add_det(list(sampler._spinorb_to_ab(occ)))
    op = pyci.sparse_op(ham, wfn, symmetric=False)
    phase = sampler.pyci_to_interleaved_phase(occs)
    H = phase[:, None] * sp.csr_matrix((op.data(), op.indices(), op.indptr()), shape=op.shape).toarray() * phase[None, :]
    H += ham.ecore * np.eye(len(occs))
    ab = [sampler._spinorb_to_ab(occ) for occ in occs]
    S2 = sampler.spin_squared_matrix([a for a, _ in ab], [b for _, b in ab], n).toarray()
    S2 = phase[:, None] * S2 * phase[None, :]
    Enuc, obt_s, tbt_s, _, _ = fcidump_to_utilcsf(tools.fcidump.read(path), mo_energy_file=None, verbose=False,
                                                  source="diag_h1")
    obt, tbt = obt_phys_spatial_to_spin(obt_s), tbt_phys_spatial_to_spin(tbt_s)
    groups = sampler.spatial_configuration_groups(occs)
    seniority = [int(np.count_nonzero(occs[g[0]][0::2] != occs[g[0]][1::2])) for g in groups]
    # a spin-complete bag with no closed shell: the all-open configuration plus random seniority-4 and -2 ones (seed 0)
    rng = np.random.default_rng(0)
    picked = ([k for k, s in enumerate(seniority) if s == 6] + [k for k, s in enumerate(seniority) if s == 4 and rng.random() < 0.25]
              + [k for k, s in enumerate(seniority) if s == 2 and rng.random() < 0.1])
    bag_rows = np.concatenate([groups[k] for k in picked])
    return dict(path=path, n=n, occs=occs, dec=np.array([_decimal(o) for o in occs]), H=H, S2=S2, Enuc=Enuc, obt=obt,
                tbt=tbt, h2=ao2mo.restore(1, ao2mo.kernel(mol, mf.mo_coeff), n), groups=groups, seniority=seniority,
                picked=picked, bag_rows=bag_rows)


def _bag(sys_, rows):
    return [[[sys_["occs"][i]], [int(sys_["dec"][i])], np.array([1.0])] for i in rows]


def _lowest_singlet(sys_, rows):
    H, S2 = sys_["H"][np.ix_(rows, rows)], sys_["S2"][np.ix_(rows, rows)]
    vec = np.linalg.eigh(H + S2)[1][:, 0]
    assert abs(vec @ S2 @ vec) < 1e-8
    return float(vec @ H @ vec), vec


def _state(sys_, rows, amplitudes=None):
    amplitudes = np.ones(len(rows)) if amplitudes is None else np.asarray(amplitudes, dtype=float)
    amplitudes = amplitudes / np.linalg.norm(amplitudes)
    return [[sys_["occs"][i] for i in rows], [int(sys_["dec"][i]) for i in rows], amplitudes]


def _snapshot(uid, state):
    probs = np.asarray(state[2]) ** 2
    return sampler.StateSnapshot(uid=uid, state=state, seen_indices=set(), unseen_probs={}, samples_drawn=0, prior_weight=1.0,
                                 probabilities=probs, det_arrays=state[0], det_decimals=list(state[1]))


@pytest.fixture(scope="module")
def targeted(h6):
    bag = _bag(h6, h6["bag_rows"])
    E0, vec = sampler.make_pyci_diagonalizer(h6["path"], h6["n"], total_spin=0)(bag, tol=1e-12)
    ctx = sampler.GlobalContext(all_discovered_sds=bag, all_discovered_decimals={sd[1][0] for sd in bag}, round_number=1,
                                total_rounds=3, ground_state_energy=E0, ground_state_vector=vec, extra={})
    args = sampler.ReoptScorerArgs(Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"], fcidump_path=h6["path"], nelec=h6["n"],
                                   diagonalize_fn=lambda *a, **k: None, explicit_access_to_qsense_amplitudes=False)
    psi = sampler.pyci_to_interleaved_phase(h6["occs"][h6["bag_rows"]]) * vec     # psi_0 in the interleaved convention
    return dict(bag=bag, E0=E0, vec=vec, psi=psi, ctx=ctx, args=args)


def _independent_D(h6, targeted, rows):
    r = h6["H"][np.ix_(rows, h6["bag_rows"])] @ targeted["psi"]
    v2 = float(r @ r)
    gap = float(r @ h6["H"][np.ix_(rows, rows)] @ r) / v2 - targeted["E0"] if v2 > 0 else np.inf
    return r, v2, gap, (0.5 * (np.sqrt(gap * gap + 4 * v2) - gap) if v2 >= sampler.COUPLING2_FLOOR else 0.0)


def test_the_bag_is_a_spin_trap_and_the_targeted_e0_is_its_lowest_singlet(h6, targeted):
    rows = h6["bag_rows"]
    assert np.linalg.eigvalsh(h6["H"][np.ix_(rows, rows)])[0] < targeted["E0"] - 0.1      # lowest root far below: not a singlet
    assert targeted["E0"] == pytest.approx(_lowest_singlet(h6, rows)[0], abs=1e-9)


def test_configuration_blocks_are_the_hamiltonian_in_the_interleaved_convention(h6):
    for k in (0, 25, 60, 140):                                   # one configuration of each seniority
        rows = h6["groups"][k]
        [(block_rows, block)] = sampler.configuration_hamiltonian_blocks([h6["occs"][i] for i in rows], h6["path"], h6["n"])
        assert np.array_equal(block_rows, np.arange(len(rows)))
        helm = np.array([[Helm_between_SDs(h6["Enuc"], h6["obt"], h6["tbt"], h6["occs"][i], h6["occs"][j], lrdm=False)
                          for j in rows] for i in rows])
        assert np.allclose(block, helm, atol=1e-10) and np.allclose(block, h6["H"][np.ix_(rows, rows)], atol=1e-10)


def test_two_open_shells_split_by_twice_the_exchange_integral(h6):
    k = next(k for k, s in enumerate(h6["seniority"]) if s == 2)
    rows = h6["groups"][k]
    occ = h6["occs"][rows[0]]
    i, j = np.nonzero(occ[0::2] != occ[1::2])[0]
    K = h6["h2"][i, j, j, i]
    [(_, block)] = sampler.configuration_hamiltonian_blocks([h6["occs"][r] for r in rows], h6["path"], h6["n"])
    h_dd = block[0, 0]
    assert block[1, 1] == pytest.approx(h_dd) and abs(block[0, 1]) == pytest.approx(K, abs=1e-12)
    values, vectors = np.linalg.eigh(block)
    s2 = h6["S2"][np.ix_(rows, rows)]
    spins = [vectors[:, m] @ s2 @ vectors[:, m] for m in range(2)]
    assert values == pytest.approx([h_dd - K, h_dd + K]) and spins == pytest.approx([2.0, 0.0], abs=1e-12)   # triplet low


def test_en_config_scores_are_the_formula_never_negative_and_bounded_by_the_exact_drop(h6, targeted):
    out = [k for k in range(len(h6["groups"])) if k not in h6["picked"]]
    states = {f"P{k}": _state(h6, h6["groups"][k]) for k in out}
    ctx = targeted["ctx"]
    ctx.extra = {"active_states": states}                               # the batched path, as adaptive_sample provides it
    batched = sampler.make_en_config_scorer(targeted["args"])
    single = sampler.make_en_config_scorer(targeted["args"])
    artifacts = genuine = 0
    for k in out:
        rows = h6["groups"][k]
        score = batched(_snapshot(f"P{k}", states[f"P{k}"]), ctx)
        r, v2, gap, expected = _independent_D(h6, targeted, rows)
        assert score == pytest.approx(expected, abs=1e-10) and score >= 0
        exact_drop = targeted["E0"] - _lowest_singlet(h6, np.concatenate([h6["bag_rows"], rows]))[0]
        assert score <= exact_drop + 1e-9
        if v2 >= sampler.COUPLING2_FLOOR:
            below = np.diag(h6["H"])[rows] < targeted["E0"]
            artifacts += int(gap >= 0 and below.any())
            genuine += int(gap < 0)
    ctx.extra = {}
    for k in out[:20]:                                                  # the one-state path gives the same scores
        assert single(_snapshot(f"P{k}", states[f"P{k}"]), ctx) == pytest.approx(
            batched.diagnostics[out.index(k)]["score"], abs=1e-12)
    assert artifacts > 0 and genuine > 0                                # the test covers both kinds of negative denominator


def test_a_closed_shell_configuration_is_the_two_state_formula_on_its_determinant(h6, targeted):
    for k in [k for k, s in enumerate(h6["seniority"]) if s == 0][:5]:
        [row] = h6["groups"][k]
        r, v2, _, _ = _independent_D(h6, targeted, [row])
        score = sampler.make_en_config_scorer(targeted["args"])(_snapshot("c", _state(h6, [row])), targeted["ctx"])
        assert score == pytest.approx(sampler.two_state_lowering(v2, h6["H"][row, row] - targeted["E0"]) if v2 >= sampler.COUPLING2_FLOOR
                                      else 0.0, abs=1e-12)


def test_amplitude_access_weights_each_configuration_by_its_probability(h6, targeted):
    out = [k for k in range(len(h6["groups"])) if k not in h6["picked"]][:6]
    rows = np.concatenate([h6["groups"][k] for k in out])
    amplitudes = np.random.default_rng(3).normal(size=len(rows))
    state = _state(h6, rows, amplitudes)
    probs = np.asarray(state[2]) ** 2
    expected_noamp = expected_amp = 0.0
    start = 0
    for k in out:
        size = len(h6["groups"][k])
        D = _independent_D(h6, targeted, h6["groups"][k])[3]
        expected_noamp += D
        expected_amp += probs[start:start + size].sum() * D
        start += size
    import dataclasses
    with_amp = dataclasses.replace(targeted["args"], explicit_access_to_qsense_amplitudes=True)
    assert sampler.make_en_config_scorer(targeted["args"])(_snapshot("s", state), targeted["ctx"]) == pytest.approx(expected_noamp, abs=1e-12)
    assert sampler.make_en_config_scorer(with_amp)(_snapshot("s", state), targeted["ctx"]) == pytest.approx(expected_amp, abs=1e-12)
    r = h6["H"][np.ix_(rows, h6["bag_rows"])] @ targeted["psi"]
    assert sampler.make_residual_norm_scorer(targeted["args"])(_snapshot("s", state), targeted["ctx"]) == pytest.approx(r @ r, abs=1e-12)
    assert sampler.make_residual_norm_scorer(with_amp)(_snapshot("s", state), targeted["ctx"]) == pytest.approx(probs @ r ** 2, abs=1e-12)


def test_a_configuration_partly_in_the_bag_is_refused(h6, targeted):
    k = next(k for k in range(len(h6["groups"])) if k not in h6["picked"] and len(h6["groups"][k]) > 1)
    rows = h6["groups"][k]
    bag = targeted["bag"] + _bag(h6, rows[:1])
    E0, vec = sampler.make_pyci_diagonalizer(h6["path"], h6["n"])(bag, tol=1e-12)        # not spin complete: plain solve
    ctx = sampler.GlobalContext(all_discovered_sds=bag, all_discovered_decimals={sd[1][0] for sd in bag}, round_number=1,
                                total_rounds=3, ground_state_energy=E0, ground_state_vector=vec, extra={})
    with pytest.raises(ValueError, match="partly in the bag"):
        sampler.make_en_config_scorer(targeted["args"])(_snapshot("p", _state(h6, rows)), ctx)


def test_the_en_scorer_reports_the_candidates_its_guard_drops(h6, targeted):
    out = [k for k in range(len(h6["groups"])) if k not in h6["picked"]]
    rows = np.concatenate([h6["groups"][k] for k in out])
    scorer = sampler.make_en_scorer(targeted["args"])
    scorer(_snapshot("all", _state(h6, rows)), targeted["ctx"])
    [row] = scorer.diagnostics
    assert row["candidates"] == len(rows)
    assert row["skipped_by_guard"] == int(np.count_nonzero(np.diag(h6["H"])[rows] - targeted["E0"] < sampler.DIV_GUARD)) > 0


@pytest.mark.parametrize("scorer", ["en_config", "residual_norm"])
def test_main_runs_the_new_scorers_spin_targeted_end_to_end(tmp_path, scorer):
    import glob
    import re
    import subprocess

    import pandas as pd

    bench_h4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")
    if not os.path.exists(bench_h4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    common = [sys.executable, "main.py", bench_h4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3",
              "--per_state_seeding", "--pair_amplitude_source", "mp2", "--orbene_source", "diag_h1", "--nparal", "1",
              "--adaptive_sampling", "--adaptive_sampling_scorer", scorer, "--adaptive_n_rounds", "3", "--export_round_history",
              "--no_explicit_access_to_qsense_amplitudes", "--enrich_samples", "--enforce_spin_symmetry",
              "--cache_dir", str(tmp_path / "cache"), "--output_dir", str(tmp_path)]
    result = subprocess.run(common + ["--enrich_between_rounds"], cwd=_ROOT, capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, result.stderr[-3000:]
    [spin] = re.findall(r"\[SPIN\] <S\^2>=(\S+) .*\(enforced S=0\)", result.stderr)
    assert abs(float(spin)) < 1e-6 and "diag hiccup" not in result.stdout
    from main import ADAPTIVE_SAMPLING_SCORER_FILE_TOKENS          # residual_norm's files say res_norm (owner, 2026-11-26)
    token = ADAPTIVE_SAMPLING_SCORER_FILE_TOKENS.get(scorer, scorer)
    [diagnostics] = glob.glob(str(tmp_path / f"scorer_diagnostics_*_scorer{token}_*_noqsenseamp.csv"))
    table = pd.read_csv(diagnostics)
    assert len(table) > 0 and (table.score >= 0).all() and set(table["round"]) == {2, 3}
    if scorer == "en_config":
        untargeted = [arg for arg in common if arg != "--enforce_spin_symmetry"]     # else the spin check refuses first
        refused = subprocess.run(untargeted, cwd=_ROOT, capture_output=True, text=True, timeout=300)
        assert refused.returncode != 0 and "en_config needs --enrich_between_rounds" in refused.stderr


@pytest.mark.parametrize("scorer", ["en_config", "residual_norm"])
def test_the_sweep_driver_sweeps_and_forwards_amplitude_access_for_the_new_scorers(scorer, monkeypatch):
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sw

    monkeypatch.setattr(sys, "argv", ["sweep", "--adaptive-sampling", "true", "--adaptive-sampling-scorer", scorer,
                                      "--explicit-access-to-qsense-amplitudes", "true,false"])
    assert sw.build_param_ranges_from_args(sw.parse_args(), 4)["explicit_access_to_qsense_amplitudes"] == [True, False]
    box = {}

    class _Result:
        returncode = 0
        stdout = "Generated 1 CSFs\n1\n-1.0\n"
        stderr = ""

    monkeypatch.setattr(sw.subprocess, "run", lambda cmd, **kwargs: box.update(cmd=cmd) or _Result())
    config = dict(input_molecule=os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump"), lowest_mo_csf=0,
                  highest_mo_csf=3, lowest_mo_ucsf=0, highest_mo_ucsf=3, max_seniority=2, shots=1000, mp2_ampld_thrsh=0.0,
                  nparal=1, pair_amplitude_source="mp2", avo=False, seed=5, adaptive_sampling=True,
                  adaptive_sampling_scorer=scorer, exploration=0.0, adaptation=1.0, adaptive_n_rounds=3)
    sw.run_single_experiment(dict(config, explicit_access_to_qsense_amplitudes=False))
    assert "--no_explicit_access_to_qsense_amplitudes" in box["cmd"]
    sw.run_single_experiment(dict(config, explicit_access_to_qsense_amplitudes=True))
    assert "--no_explicit_access_to_qsense_amplitudes" not in box["cmd"]
