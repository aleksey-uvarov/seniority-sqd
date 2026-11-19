"""Record test_suite/data/sector_admission_without_a_pool_fixtures.json from the code BEFORE the pool path was removed
(commit 219b9ba5): what a run of sector admission draws on H6, checked there to be what the same run over a pool of every
sector's pre-built state draws (the assertions of test_a_run_without_a_pool_draws_what_the_same_run_over_a_pool_draws).

Usage, from a checkout of 219b9ba5 (this file copied into it; it does not run on later code, which has no pool):
    python record_sector_admission_without_a_pool_fixtures.py <output json>
"""
import itertools, json, os, sys, tempfile

import numpy as np
from pyscf import ao2mo, gto, scf, tools

sys.path.insert(0, os.getcwd())
sys.path.insert(0, os.path.join(os.getcwd(), "test_suite"))
import test_sector_admission_without_a_pool as T          # the test module of the checkout: its helpers and its states
import utils_sample_reallocation_optimized as sampler

assert hasattr(sampler, "_admit_candidates"), "record from the code that still has the pool path"


def h6(directory):
    mol = gto.M(atom="; ".join(f"H 0 0 {1.3 * i}" for i in range(6)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    path = os.path.join(directory, "h6_no_pool")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff), 6, 6,
                                 nuc=mf.energy_nuc(), ms=0)
    Enuc, obt_s, tbt_s, _, nelec = T.fcidump_to_utilcsf(tools.fcidump.read(path), mo_energy_file=None, verbose=False, source="diag_h1")
    by_sector = {}
    for alpha, beta in itertools.product(itertools.combinations(range(6), 3), repeat=2):
        occupation = np.zeros(12)
        occupation[[2 * p for p in alpha]] = 1.0
        occupation[[2 * p + 1 for p in beta]] = 1.0
        by_sector.setdefault(sum(1 << p for p in set(alpha) ^ set(beta)), []).append(occupation)
    masks = sorted(by_sector, key=lambda m: (bin(m).count("1"), [p for p in range(6) if m >> p & 1]))
    states, tags = {}, {}
    for rank, mask in enumerate(masks):
        amplitudes = np.random.default_rng([11, rank]).normal(size=len(by_sector[mask]))
        states[mask] = [by_sector[mask], T.occupation_decimals(np.array(by_sector[mask])).tolist(), amplitudes / np.linalg.norm(amplitudes)]
        tags[mask] = (f"ucsf_{rank}|ndets={len(by_sector[mask])}|lead_sen={bin(mask).count('1')}", rank)
    return dict(path=path, nelec=nelec, Enuc=Enuc, obt=T.obt_phys_spatial_to_spin(obt_s), tbt=T.tbt_phys_spatial_to_spin(tbt_s),
                masks=masks, states=states, tags=tags)


SCORERS = {"exact_pt": sampler.make_en_scorer, "uniform": lambda args: sampler.make_uniform_scorer()}
cases = []
with tempfile.TemporaryDirectory() as directory:
    system = h6(directory)
    for (name, scorer), (shots, rounds) in itertools.product(SCORERS.items(), [(3000, 3), (20000, 5)]):
        bag_pool, used_pool, history_pool, summary_pool = T._with_a_pool(system, shots, rounds, scorer)
        built = []
        bag, used, history, summary = T._without_a_pool(system, shots, rounds, scorer, built)
        # the assertions of the test at 219b9ba5: the two runs draw the same
        assert [int(sd[1][0]) for sd in bag] == [int(sd[1][0]) for sd in bag_pool] and len(bag) > 100
        assert used == {uid: n for uid, n in used_pool.items() if uid in used} and sum(used.values()) == shots
        assert all(n == 0 for uid, n in used_pool.items() if uid not in used)
        for mine, theirs in zip(summary, summary_pool):
            assert all(mine[k] == theirs[k] for k in ("E0", "n_admitted", "n_newly_admitted", "new_this_round", "cumulative_unique_dets"))
        rows = {(row["round"], row["uid"]): row for row in history}
        rows_pool = {(row["round"], row["uid"]): row for row in history_pool}
        active_pool = {key for key, row in rows_pool.items() if row["active"]}
        assert {key for key, row in rows.items() if row["active"]} == active_pool
        for key in active_pool:
            assert all(rows[key][k] == rows_pool[key][k] for k in ("shots_round_total", "shots_cumulative", "new_dets_this_round", "seen_count"))
        cases.append(dict(
            scorer=name, shots=shots, rounds=rounds, bag=[int(sd[1][0]) for sd in bag], shots_by_uid=used,
            built_ranks=[[system["tags"][mask][1] for mask in masks] for masks in built],
            summary=[{k: row[k] for k in ("round", "E0", "n_active", "n_admitted", "n_candidates", "n_newly_admitted", "new_this_round",
                                         "cumulative_unique_dets")} for row in summary],
            history=[{k: row[k] for k in ("round", "uid", "score", "shots_round_total", "shots_cumulative", "new_dets_this_round",
                                         "seen_count", "active", "admission_score")} for row in history]))
        print(name, shots, rounds, len(bag), "determinants,", len(used), "states,", len(history), "history rows")
with open(sys.argv[1], "w") as handle:
    json.dump({"recorded_from": "commit 219b9ba5, before the pool of pre-built states was removed: each run was checked there to draw what "
                                "the same run over a pool of every sector's state (gradual sector growth with every sector open from "
                                "round 2, D_res admission) drew", "threshold": T.THRESHOLD, "cases": cases}, handle, indent=1, sort_keys=True)
print("wrote", sys.argv[1])
