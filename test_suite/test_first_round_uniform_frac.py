"""Golden fixtures for the round-1 refactor (docs/solved/plan_2026-10-06_unify_first_round_share.md, S1; git show 437cf4b8d:<path>).

test_suite/data/round_one_fixtures.json was recorded from the code BEFORE the refactor (old options: --exploration_first_round,
--first_round_share). For every run it holds the old settings, the new settings of the plan's mapping table, and the
per-round, per-state shots_round_total and draw_counts. The runs it also held under gradual sector growth (implicit growth
through --initial_sectors) left with the growth schedule (2026-11-18, bug ledger O-40): their cases were taken out of the
file, the others are as recorded.

H4 (sto-3g), 12 multi-determinant states of three determinants each with disjoint supports (two of seniority 0, eight of 2,
two of 4), per-state seeding, N in {1e3, 1e4}, exact PT.

Record (only from the pre-refactor code): .venv/bin/python test_suite/test_first_round_uniform_frac.py --record

Also: the pairing that motivates the knob (R = 9 at "1/3" has R = 3's round 1, draw for draw), the round-1 guard, the retired
--exploration, and main.py's check of the seed sectors before any CSF is built.
"""
import itertools
import json
import os
import sys
from fractions import Fraction

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _p in (_ROOT, os.path.join(_ROOT, "experiments")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from pyscf import ao2mo, gto, scf, tools  # noqa: E402

import utils_sample_reallocation_optimized as sampler  # noqa: E402
from fcidump_orbene import fcidump_to_utilcsf  # noqa: E402
from utilcsf import obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin  # noqa: E402

FIXTURES = os.path.join(_ROOT, "test_suite", "data", "round_one_fixtures.json")
SEED = 11


def _h4(directory):
    mol = gto.M(atom="H 0 0 0; H 0 0 1.0; H 0 0 2.1; H 0 0 3.3", basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    h2 = ao2mo.kernel(mol, mf.mo_coeff)
    path = os.path.join(str(directory), "h4_round_one")
    tools.fcidump.from_integrals(path, h1, h2, norb, mol.nelectron, nuc=mf.energy_nuc(), ms=0)
    Enuc, obt_s, tbt_s, _, nelec = fcidump_to_utilcsf(
        tools.fcidump.read(path), mo_energy_file=None, verbose=False, source="diag_h1")
    return dict(path=path, norb=norb, nelec=nelec, Enuc=Enuc,
                obt=obt_phys_spatial_to_spin(obt_s), tbt=tbt_phys_spatial_to_spin(tbt_s))


def _states(norb):
    """Three determinants per state, all of one seniority, disjoint supports; amplitudes from a fixed generator."""
    by_sector = {}
    for a, b in itertools.product(itertools.combinations(range(norb), 2), repeat=2):
        occ = np.zeros(2 * norb, dtype=int)
        occ[[2 * p for p in a]] = 1
        occ[[2 * p + 1 for p in b]] = 1
        by_sector.setdefault(len(set(a) ^ set(b)), []).append(occ)
    amplitudes = np.random.default_rng(2026)
    tagged, sector_of = [], {}
    for sector in sorted(by_sector):
        dets = by_sector[sector]
        for k in range(0, len(dets), 3):
            group = dets[k:k + 3]
            c = amplitudes.uniform(0.2, 1.0, size=len(group)) * amplitudes.choice([-1.0, 1.0], size=len(group))
            uid = f"s{len(tagged)}|lead_sen={sector}"
            tagged.append(([list(group), [int("".join(map(str, o)), 2) for o in group], c / np.linalg.norm(c)], uid))
            sector_of[uid] = sector
    return tagged, sector_of


class _RecordingRandom:
    """Stands in for ``np.random`` inside the sampler: every per-state generator records its draws by (round, state)."""

    def __init__(self, log):
        self._log = log

    def default_rng(self, seed=None):
        generator = np.random.default_rng(seed)
        if not isinstance(seed, list):
            return generator
        log, (_, r, i) = self._log, seed

        class _Recording:
            def choice(self, n, size, p):
                drawn = generator.choice(n, size=size, p=p)
                values, counts = np.unique(drawn, return_counts=True)
                log[(r + 1, i)] = {int(v): int(c) for v, c in zip(values, counts)}
                return drawn
        return _Recording()

    def __getattr__(self, name):
        return getattr(np.random, name)


class _NumpyWithRecordingRandom:
    def __init__(self, log):
        self.random = _RecordingRandom(log)

    def __getattr__(self, name):
        return getattr(np, name)


# The plan's mapping table (section 2): exploration e spent in round 1 at R rounds -> first_round_uniform_frac.
FLAG_TO_FRAC = {("0.1", 3): "0.4", ("0.25", 3): "0.5", ("0.1", 9): "0.2", ("0.25", 9): "1/3"}


def _cases():
    """The old settings of the mapping table, with their new settings."""
    cases = []
    for shots, rounds in itertools.product((1000, 10000), (3, 9)):
        for e in ("0.1", "0.25"):
            cases.append(dict(name=f"flag_e{e}_R{rounds}_N{shots}", shots=shots, rounds=rounds, scorer="en",
                              old=dict(exploration=float(e), adaptation=1 - float(e), exploration_first_round=True),
                              new=dict(first_round_uniform_frac=FLAG_TO_FRAC[(e, rounds)])))
        for f in ("0.1", "0.25"):
            cases.append(dict(name=f"share_f{f}_en_R{rounds}_N{shots}", shots=shots, rounds=rounds, scorer="en",
                              old=dict(exploration=0.0, adaptation=1.0, first_round_share=float(f)),
                              new=dict(first_round_uniform_frac=f)))
        cases.append(dict(name=f"default_R{rounds}_N{shots}", shots=shots, rounds=rounds, scorer="en",
                          old=dict(exploration=0.0, adaptation=1.0), new=dict()))
    return cases


def _run(h4, case, settings, monkeypatch):
    """One adaptive_sample run; returns {round: {uid: shots}} and {round: {uid: {det index: draws}}}."""
    tagged, _ = _states(h4["norb"])
    args = sampler.ReoptScorerArgs(Enuc=h4["Enuc"], obt=h4["obt"], tbt=h4["tbt"], fcidump_path=h4["path"], nelec=h4["nelec"],
                                   eigensolver_tol=1e-10)
    if case["scorer"] == "en":
        args.diagonalize_fn = sampler.make_pyci_diagonalizer(h4["path"], h4["nelec"])
        scorer = sampler.make_en_scorer(args)
    else:
        scorer = sampler.make_uniform_scorer()
    log = {}
    monkeypatch.setattr(sampler, "np", _NumpyWithRecordingRandom(log))
    try:
        _, used, history, _ = sampler.adaptive_sample(
            tagged_states=tagged, total_shots=case["shots"], wisdom={uid: 1.0 for _, uid in tagged}, scorer=scorer,
            rng=np.random.default_rng(0), scorer_args=args, n_rounds=case["rounds"], per_state_seed=SEED, **settings)
    finally:
        monkeypatch.undo()
    assert sum(used.values()) == case["shots"]
    uids = [uid for _, uid in tagged]
    shots = {str(r): {} for r in range(1, case["rounds"] + 1)}
    for row in history:
        shots[str(row["round"])][row["uid"]] = int(row["shots_round_total"])
    draws = {}
    for (r, i), counts in sorted(log.items()):
        draws.setdefault(str(r), {})[uids[i]] = {str(k): v for k, v in counts.items()}
    return shots, draws


@pytest.fixture(scope="module")
def h4(tmp_path_factory):
    return _h4(tmp_path_factory.mktemp("h4"))


@pytest.fixture(scope="module")
def fixtures():
    with open(FIXTURES) as handle:
        return json.load(handle)


def test_the_mapping_table_is_e_plus_the_even_share_of_the_rest():
    for (e, rounds), u in FLAG_TO_FRAC.items():
        assert Fraction(u) == Fraction(e) + (1 - Fraction(e)) / rounds


def test_the_fixtures_cover_every_case(fixtures):
    assert sorted(c["name"] for c in fixtures["cases"]) == sorted(c["name"] for c in _cases())


@pytest.mark.parametrize("case", _cases(), ids=lambda c: c["name"])
def test_new_settings_reproduce_the_old_runs_draw_for_draw(h4, fixtures, case, monkeypatch):
    recorded = next(c for c in fixtures["cases"] if c["name"] == case["name"])
    assert recorded["new"] == case["new"]
    shots, draws = _run(h4, case, dict(adaptation=1.0, **case["new"]), monkeypatch)
    assert shots == recorded["shots_round_total"]
    assert draws == recorded["draw_counts"]


def test_r9_at_one_third_has_the_round_one_of_r3_unset_draw_for_draw(h4, monkeypatch):
    for shots in (1000, 10000):
        base = dict(name="pairing", shots=shots, scorer="en")
        _, draws_r9 = _run(h4, dict(base, rounds=9), dict(adaptation=1.0, first_round_uniform_frac="1/3"), monkeypatch)
        _, draws_r3 = _run(h4, dict(base, rounds=3), dict(adaptation=1.0), monkeypatch)
        assert draws_r9["1"] == draws_r3["1"] and len(draws_r9["1"]) == 12


def test_the_text_of_a_decimal_is_exact():
    assert sampler.parse_first_round_uniform_frac(0.1) == Fraction(1, 10)
    assert sampler.parse_first_round_uniform_frac("1/3") == Fraction(1, 3)
    plan = sampler._round_schedule(10000, 9, 0.1, 12, adaptation=1.0)
    assert plan[0]["uniform"] == 1000 and [r["scorer"] for r in plan[1:]] == sampler._split_budget(9000, 8)


@pytest.mark.parametrize("u, short, enough, hint", [(None, 99, 108, "--shots >= 100"),
                                                     ("0.1", 110, 111, "--shots >= 111 or first_round_uniform_frac >= 12/110")])
def test_round_one_must_fund_every_active_state(u, short, enough, hint):
    with pytest.raises(ValueError, match=hint):
        sampler._round_schedule(short, 9, u, 12, adaptation=1.0)
    sampler._round_schedule(enough, 9, u, 12, adaptation=1.0)


def test_every_later_round_must_fund_every_active_state_too():
    """100 shots over 9 rounds are 12 in round 1 and 11 in the others: 12 states are funded in round 1 only (owner, 2026-11-17:
    a round with fewer shots than active states is refused)."""
    with pytest.raises(ValueError, match="round 2 has 11 shots for 12 active states"):
        sampler._round_schedule(100, 9, None, 12, adaptation=1.0)
    # under sector admission the later rounds' states are the admitted ones, known only at run time
    assert len(sampler._round_schedule(100, 9, None, 12, adaptation=1.0, sector_admission=True)) == 9


def _main_args(*extra):
    from main import make_parser
    return make_parser().parse_args(["x", "0", "9", "0", "9", "--adaptive_sampling", "--adaptive_sampling_scorer", "en", *extra])


def test_main_retires_exploration():
    from main import validate_arguments
    with pytest.raises(ValueError, match="--exploration is retired"):
        validate_arguments(_main_args("--exploration", "0.1"))
    validate_arguments(_main_args("--exploration", "0"))
    validate_arguments(_main_args("--exploration", "0.25", "--read_only", "--read_from", "x"))   # old samples still post-process


def test_main_refuses_a_seed_sector_outside_the_runs_seniorities_before_any_csf_is_built():
    from main import round_schedule_options
    admission = ("--initial_sectors", "8", "--sector_admission_scorer", "support_residual_norm", "--sector_admission_threshold", "1e-6")
    with pytest.raises(ValueError, match=r"initial sectors \[8\] are not among the run's seniorities \[0, 2, 4, 6\]"):
        round_schedule_options(_main_args(*admission, "--seniorities", "0,2,4,6"), [0, 2, 4, 6], 10)
    # round 1 of sector admission funds the seed sectors' states alone: here one stand-in state per seed sector
    options = round_schedule_options(_main_args(*admission[:1], "0-2", *admission[2:], "--seniorities", "0,2,4,6", "--shots", "6",
                                                "--adaptive_n_rounds", "3"), [0, 2, 4, 6], 10)
    assert options == {"adaptation": 1.0}
    with pytest.raises(ValueError, match="round 1 has 1 shots for 2 active states"):
        round_schedule_options(_main_args(*admission[:1], "0-2", *admission[2:], "--seniorities", "0,2,4,6", "--shots", "3",
                                          "--adaptive_n_rounds", "3"), [0, 2, 4, 6], 10)


def test_main_has_no_growth_schedule():
    from main import make_parser, validate_arguments
    for removed in (("--gradual_sector_growth",), ("--sector_step", "2"), ("--en_csf_angle_donor_source", "round_admitted_candidates")):
        with pytest.raises(SystemExit):
            make_parser().parse_args(["x", "0", "9", "0", "9", "--adaptive_sampling", "--adaptive_sampling_scorer", "en", *removed])
    with pytest.raises(ValueError, match="--initial_sectors names the seed sectors of --sector_admission_scorer"):
        validate_arguments(_main_args("--initial_sectors", "0"))
    # a sample drawn under a growth schedule still post-processes: its config's initial sectors are forwarded
    validate_arguments(_main_args("--initial_sectors", "0", "--read_only", "--read_from", "x"))


def test_sqdlab_refuses_exploration_in_a_sweep():
    from sqdlab.registry import KNOBS, SchemaError
    assert KNOBS["exploration"].check([0.0]) == [0.0]
    with pytest.raises(SchemaError):
        KNOBS["exploration"].check([0.1])


def _record():
    import tempfile

    class _Patch:
        def __init__(self):
            self._undo = []

        def setattr(self, target, name, value):
            self._undo.append((target, name, getattr(target, name)))
            setattr(target, name, value)

        def undo(self):
            while self._undo:
                target, name, value = self._undo.pop()
                setattr(target, name, value)

    with tempfile.TemporaryDirectory() as directory:
        h4 = _h4(directory)
        out = []
        for case in _cases():
            shots, draws = _run(h4, case, case["old"], _Patch())
            out.append({**case, "shots_round_total": shots, "draw_counts": draws})
    os.makedirs(os.path.dirname(FIXTURES), exist_ok=True)
    with open(FIXTURES, "w") as handle:
        json.dump({"recorded_from": "pre-refactor code (plan_2026-10-06_unify_first_round_share.md, S1)", "seed": SEED,
                   "cases": out}, handle, indent=1, sort_keys=True)
    print(f"wrote {len(out)} cases to {FIXTURES}")


if __name__ == "__main__":
    if sys.argv[1:] == ["--record"]:
        _record()


BENCH_H4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")


@pytest.mark.parametrize("extra", [(), ("--first_round_uniform_frac", "1/3")])
def test_main_runs_an_adaptive_sample_end_to_end(tmp_path, extra):
    """main.py as a real subprocess: the schedule options reach adaptive_sample once (a duplicated keyword broke every
    adaptive run on 2026-10-07 while the unit tests passed), and the round history shows the requested round 1."""
    import glob
    import subprocess
    import pandas as pd
    if not os.path.exists(BENCH_H4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    result = subprocess.run(
        [sys.executable, "main.py", BENCH_H4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3",
         "--per_state_seeding", "--pair_amplitude_source", "mp2", "--orbene_source", "diag_h1", "--nparal", "1",
         "--adaptive_sampling", "--adaptive_sampling_scorer", "en", "--adaptive_n_rounds", "3", "--export_round_history",
         "--output_dir", str(tmp_path), *extra],
        cwd=_ROOT, capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, result.stderr[-3000:]
    float(result.stdout.strip().splitlines()[-1])
    history = pd.read_csv(glob.glob(str(tmp_path / "round_history_*.csv"))[0])
    totals = history.groupby("round").shots_round_total.sum().tolist()
    assert totals == [200, 200, 200]      # unset: ceil(600/3); "1/3": ceil(600/3) in round 1, the rest split evenly
    funded = history[history.shots_round_total > 0]
    sectors = funded.assign(sen=funded.uid.str.extract(r"lead_sen=(\d+)", expand=False).astype(int)).groupby("round").sen.unique()
    assert len(set(sectors[1])) > 1          # every state of the run's seniorities from round 1
    name = os.path.basename(glob.glob(str(tmp_path / "round_history_*.csv"))[0])
    assert ("_firstrounduniformfrac1-3" in name) == bool(extra) and "_sectors" not in name
