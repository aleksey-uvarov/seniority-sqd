"""--per_state_seeding (docs/per_state_seeding.tex).

With the flag, state i's shots in round r come from default_rng([seed, r, i]) instead of one
stream shared by all states. Consequences checked here, on two states with disjoint supports
so every draw can be attributed to its state:
- a state's draws do not depend on the OTHER states' shot counts (off: they do);
- a state's sample at a smaller budget is contained in its sample at a larger one.
Plus the plumbing: main.py needs --seed for it, and the sweep driver forwards and keys it.
"""
import itertools
import os
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _p in (_ROOT, os.path.join(_ROOT, "experiments")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from pyscf import ao2mo, gto, scf, tools  # noqa: E402

from fcidump_orbene import fcidump_to_utilcsf  # noqa: E402
from utilcsf import obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin  # noqa: E402
from utils_sample_reallocation_optimized import (  # noqa: E402
    ReoptScorerArgs, adaptive_sample, make_pyci_diagonalizer,
)


@pytest.fixture(scope="module")
def h4(tmp_path_factory):
    mol = gto.M(atom="H 0 0 0; H 0 0 1.0; H 0 0 2.1; H 0 0 3.3", basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    h2 = ao2mo.kernel(mol, mf.mo_coeff)
    path = str(tmp_path_factory.mktemp("h4") / "h4_per_state_seeding")
    tools.fcidump.from_integrals(path, h1, h2, norb, mol.nelectron, nuc=mf.energy_nuc(), ms=0)
    Enuc, obt_s, tbt_s, _, nelec = fcidump_to_utilcsf(
        tools.fcidump.read(path), mo_energy_file=None, verbose=False, source="diag_h1")
    return dict(path=path, norb=norb, nelec=nelec, Enuc=Enuc,
                obt=obt_phys_spatial_to_spin(obt_s), tbt=tbt_phys_spatial_to_spin(tbt_s))


def _occ(alpha, beta, norb):
    occ = np.zeros(2 * norb, dtype=int)
    occ[[2 * p for p in alpha]] = 1
    occ[[2 * p + 1 for p in beta]] = 1
    return occ


def _state(dets):
    """A normalized state over `dets` with geometrically decaying amplitudes, so small
    budgets miss many determinants."""
    amps = 0.8 ** np.arange(len(dets))
    return [list(dets), [int("".join(map(str, d)), 2) for d in dets], amps / np.linalg.norm(amps)]


@pytest.fixture(scope="module")
def two_states(h4):
    norb = h4["norb"]
    dets = [_occ(a, b, norb) for a in itertools.combinations(range(norb), 2)
            for b in itertools.combinations(range(norb), 2)]              # all 36 (2a, 2b) dets
    first, second = _state(dets[:18]), _state(dets[18:])
    return [(first, "other"), (second, "watched")], set(second[1])


def _sampled(h4, states, shots, wisdom, seed, per_state):
    args = ReoptScorerArgs(Enuc=h4["Enuc"], obt=h4["obt"], tbt=h4["tbt"],
                           fcidump_path=h4["path"], nelec=h4["nelec"],
                           diagonalize_fn=make_pyci_diagonalizer(h4["path"], h4["nelec"]),
                           eigensolver_tol=1e-10)
    sds, _, _, _ = adaptive_sample(
        tagged_states=states, total_shots=shots, wisdom=wisdom,
        scorer=lambda snap, ctx: 1.0, rng=np.random.default_rng(seed), scorer_args=args,
        exploration=0.0, adaptation=0.0, n_rounds=1,
        per_state_seed=seed if per_state else None)
    return {sd[1][0] for sd in sds}


def test_a_states_draws_ignore_the_other_states_shot_count(h4, two_states):
    # "watched" (index 1) gets 40 shots in both runs; "other" (index 0) gets 40, then 120.
    states, watched = two_states
    changed_without_the_flag = 0
    for seed in range(5):
        runs = {per_state: [_sampled(h4, states, shots, wisdom, seed, per_state) & watched
                            for shots, wisdom in ((80, {"other": 0.5, "watched": 0.5}),
                                                  (160, {"other": 0.75, "watched": 0.25}))]
                for per_state in (True, False)}
        assert runs[True][0] == runs[True][1]
        changed_without_the_flag += runs[False][0] != runs[False][1]
    assert changed_without_the_flag > 0     # the shared stream does feel the other state


def test_samples_nest_across_budgets(h4, two_states):
    states, _ = two_states
    wisdom = {"other": 0.5, "watched": 0.5}
    strictly_smaller = 0
    for seed in range(5):
        small = _sampled(h4, states, 40, wisdom, seed, per_state=True)
        large = _sampled(h4, states, 400, wisdom, seed, per_state=True)
        assert small <= large
        strictly_smaller += small < large
    assert strictly_smaller > 0


def test_main_needs_a_seed_for_it(h4):
    from main import make_parser, validate_arguments
    parser = make_parser()
    base = [h4["path"], "0", "3", "0", "3", "--shots", "100", "--per_state_seeding"]
    validate_arguments(parser.parse_args(base + ["--seed", "3"]))
    with pytest.raises(ValueError, match="per_state_seeding needs an explicit --seed"):
        validate_arguments(parser.parse_args(base))


def test_sweep_keys_it_and_treats_false_and_absent_alike():
    import parameter_sweep_naive_grid_search as sw
    base = {"input_molecule": "x", "shots": 10, "seed": 1}
    assert sw.config_to_key(base) == sw.config_to_key({**base, "per_state_seeding": False})
    assert sw.config_to_key(base) != sw.config_to_key({**base, "per_state_seeding": True})


@pytest.mark.parametrize("value, expected", [(True, True), (False, False), (None, False)])
def test_sweep_forwards_it_only_when_set(h4, monkeypatch, value, expected):
    import parameter_sweep_naive_grid_search as sw
    box = {}

    class _Result:
        returncode = 0
        stdout = "Generated 1 CSFs\n1\n-1.0\n"
        stderr = ""

    def _fake_run(cmd, **kwargs):
        box["cmd"] = cmd
        return _Result()

    monkeypatch.setattr(sw.subprocess, "run", _fake_run)
    sw.run_single_experiment(dict(
        input_molecule=h4["path"], lowest_mo_csf=0, highest_mo_csf=3, lowest_mo_ucsf=0,
        highest_mo_ucsf=3, max_seniority=2, shots=1000, mp2_ampld_thrsh=0.0, nparal=1,
        pair_amplitude_source="mp2", avo=False, seed=5, per_state_seeding=value))
    assert ("--per_state_seeding" in box["cmd"]) is expected
