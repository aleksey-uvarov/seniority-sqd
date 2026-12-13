# Profiling PyCI threads, the residual's stages and the subspace solves on stored bags (2026-12-12)

Owner (2026-12-12): "for now let's run profiling experiments in the background", after the runtime and memory analysis of the
(22e,16o) round-4 run; "I wouldn't change the source tree yet" (no PyCI or repository code changes). Reads stored round bags
and writes only here. Code: `code_commit_and_tracked_changes.txt`; Python, NumPy, SciPy, PyCI and machine: `environment.txt`.

## Questions

1. Which parts of a round use more than one core, and how do they scale with PyCI threads (1/2/5/10; the M5 Pro has 5
   performance and 10 efficiency cores)? PyCI 0.6.1's `sparseop.cpp` has no threads (operator build, `update`, symmetric matvec);
   `add_hci` and the wave-function constructors do.
2. Is the symmetric matvec faster or different with 8 threads? (12-07 timed 4.64 s with 1 thread and 3.01 s with 8 at 555k.)
3. How many matvecs does a singlet solve take as the run makes it (warm start plus the fixed random vector at weight
   `SINGLET_SOLVE_START_PERTURBATION` = 1.0), without the random part, and cold? How large is the subspace operator per row?
4. What does one sector's pair selection cost at (22e,16o) (the work a per-sector cache, O-65, would save on a repeat run)?

## Cases (`run_profiles.sh`, one process at a time under `/usr/bin/time -l`, cheapest first)

| Case | Bag | What |
|---|---|---|
| `fe2s2_22e16o_pair_selection_sen4-10` | 10 random sectors per seniority 4/6/8/10, window 0-15, `fermi_level_distance`, `en-csf` | `time_pair_selection_per_sector.py` |
| `n2_14o_1.10_r17_residual_t{1,2,5,10}`, `_solve` | 1.10 Å headline replicate 1, round 17 (103,564), from the O-67 study | `profile_one_bag.py` |
| `n2_14o_2.50_r25_residual_t{1,2,5,10}`, `_solve` | 2.50 Å headline replicate 1, round 25 (248,083) | same |
| `fe2s2_22e16o_r3_solve`, `_residual_t{1,5,10}` | (22e,16o) run to round 4, round 3 (434,776) | same |

`profile_one_bag.py residual`: the stages of `residual_outside_bag` (bag wave function, `add_hci`, block wave functions, operator
builds, product), each with wall and CPU seconds (CPU / wall = cores used), and a digest of r_D sorted by determinant (equal
across thread counts if only the generated order changes). `solve`: the operator as the run's diagonalizer builds it, its stored
elements, matvecs at 1 and 8 threads alternated (bitwise compared), and three singlet solves with matvec counts.

Outputs: `results.jsonl` (one line per case), `cases/<case>.{stdout,stderr}` (stderr ends with `/usr/bin/time -l`, including the
peak footprint), `run.log` (start, end, return code), `system.log` (free memory, swap, battery, load every 60 s; measurements
made under memory pressure are flagged from it). The launcher stops before the next case on battery below 25 %.

## Smoke test (scratchpad, before launch)

N2 (10e,14o) 1.10 Å round 3 (79,370 determinants):
- the "as the run" solve reproduced the stored round-3 ψ0 bit for bit (energy difference 0.0);
- 52 matvecs as the run, 32 without the random part, 72 cold;
- matvec bitwise equal at 1 and 8 threads, one core either way;
- operator 92 stored elements per row, build 4.2 s on one core.

Pair selection at (22e,16o): 9 ms for one seniority-8 sector (7 pairs), 4 ms for one seniority-10 sector.

## Results (14:56 to 15:41; free memory 51-70 %, swap flat at 6.4 GB, charging: in-RAM numbers)

All 15 cases exit 0 (`run.log`). One measurement per case.

Residual stages, wall seconds (cores used in brackets when above 1):

| Bag (outside determinants; nonzero couplings per bag det) | PyCI threads | add_hci | block wfns | operator builds | product | total |
|---|---|---|---|---|---|---|
| N2 14o 1.10 Å r17, 103,564 (3.37M; 1,142) | 1 | 7.9 | 4.1 | 40.6 | 1.1 | 53.7 |
| | 10 | 2.4 [8.0] | 2.4 | 39.4 | 1.0 | 45.2 |
| N2 14o 2.50 Å r25, 248,659 (3.70M; 1,600) | 1 | 24.5 | 5.5 | 109.7 | 2.5 | 142.2 |
| | 10 | 7.1 [8.6] | 24.9 | 111.1 | 2.4 | 145.6 |
| (22e,16o) r3, 434,776 (13.35M; 3,520) | 1 | 131.2 | 148.5 | 327.5 | 7.8 | 615.1 |
| | 5 | 55.4 [4.3] | 324.0 | 271.1 | 7.0 | 657.5 |
| | 10 | 31.6 [8.5] | 47.0 | 265.0 | 6.8 | 350.4 |

(2 and 5 threads at 14o in `results.jsonl`.) Operator builds always use one core: 75-77 % of the residual at 14o, 43-53 % at
(22e,16o). Block wave functions use one core too, but swing 47-324 s at (22e,16o) and 5.5-25 s at 14o 2.50 Å with no
monotone trend in threads: unexplained, one measurement each. r_D per determinant is identical at every thread count
(digest equal); only the generated order changes.

Subspace operator and singlet solves:

| Bag | Build (one core) | Stored elements per row | Elements × 16 B | Matvec, 1 or 8 threads | Matvecs: as the run / no random part / cold | Solve as the run |
|---|---|---|---|---|---|---|
| N2 14o 1.10 Å r17 | 7.5 s | 107 | 0.18 GB | 8 ms | 52 / 32 / 82 | 0.49 s |
| N2 14o 2.50 Å r25 | 15.9 s | 165 | 0.65 GB | 31 ms | 92 / 52 / 142 | 3.2 s |
| (22e,16o) r3 | 72 s | 358 | 2.49 GB | 131 ms | 132 / 122 / 182 | 18.7 s |

- The solve "as the run" reproduced the stored ψ0 bit for bit and the stored energy exactly on all three bags.
- Matvec: bitwise equal and one core at 1 and 8 threads. The 12-07 timing (4.64 s / 3.01 s at 555k) was under memory pressure;
  in RAM the 435k matvec takes 0.13 s.
- Pair selection at (22e,16o), per sector: 4 / 9 / 15 / 89 ms at seniority 10 / 8 / 6 / 4 (7 / 16 / 27 pairs at 8 / 6 / 4).

Memory of the operator build (`memory_by_step.txt`, `operator_build_repeated_*.txt`, `operator_build_with_reserve_*.txt`):
- Usual build: footprint 2.5 GB for 0.65 GB of elements (14o 2.50 Å); peak 7.7 GB for 2.49 GB ((22e,16o) r3).
- Not a leak: built and deleted three times, the footprint stays at or below the first build's. The memory is kept by the
  allocator after `del`.
- Built with its arrays reserved first (an empty `pyci.sparse_op(ham, wfn, nrow=0, ncol=0)`, `op.reserve(n)`,
  `op.update(ham, wfn)`; PyCI's own Python methods). Data, indices, indptr and one matvec are bit-identical to the usual
  build. vmmap prints GiB; converted to GB here (the usual-build peaks above are /usr/bin/time bytes):
  - reserve exactly n: 1.4 GB (14o 2.50 Å), 5.0 GB ((22e,16o) r3), still 2× the elements. PyCI's `append` grows when
    `size + 1 >= capacity`, so the last element triggers one 1.5× copy.
  - reserve n + 1: 0.75 GB (14o 2.50 Å), 2.6 GB ((22e,16o) r3): the elements plus the wave function, no copy.
  - reserve 2n (14o 2.50 Å): 0.75 GB, the same as n + 1. Space reserved and never written is not in the footprint.
  (`operator_build_with_reserve_{n_plus_one,twice_n}_*.txt`, 2026-12-12 evening, no other runs live.)
- Residual at (22e,16o) r3: `add_hci`'s wave function (13.8M determinants) 2.3 GB resident; one block operator 0.3 GB; whole
  residual peak 6.8-8.9 GB.

## The diagonalizer now builds into reserved room (2026-12-12, 22:00-23:10)

Owner, after the explanation of the growth copies: "we should incorporate your proposed solution. Do that, and then run the
other test you mentioned, and then update the documentation". Bug ledger O-69. Code under test (uncommitted, on `c31c9784f`):
`code_for_the_diagonalizer_replays.txt`.

Change, in `utils_sample_reallocation_optimized.py`:
- `new_pyci_operator_without_growth_copies(ham, wfn)` is `pyci.sparse_op(ham, wfn)` built as an empty operator, then
  `op.reserve`, then `op.update`.
- `extend_pyci_operator_without_growth_copies(op, ham, wfn)` is `op.update(ham, wfn)` after `op.reserve`.
- How much is reserved: every new row at its longest, which is `determinants_reached_by_single_and_double_excitations` + 1
  (4,236 at (22e,16o), 2,836 at N2 (10e,14o)), plus 1 element because PyCI grows when size + 1 reaches the capacity.
- `make_pyci_diagonalizer` uses them for its first build, its cold builds and every round's extension. `main.py`'s final
  solve uses `new_pyci_operator_without_growth_copies`.

Room reserved and never written is free at these sizes (`reserve_far_beyond_the_operator_fe2s2_22e16o_r3.txt`):
- Reserving 29.5 GB or 99 GB (the bound for round 4's bag) took no time and left the footprint unchanged.
- Filling the round-3 operator into the 29.5 GB gave a 2.4 GiB footprint, the operator itself.

Stored runs replayed through `make_pyci_diagonalizer` (singlet, the run's tolerances), round 1 to R in one chain
(`replay_the_diagonalizer_over_stored_rounds.py`, `run_diagonalizer_replays.sh`, `replays.log`). Arm "before" puts back
`pyci.sparse_op` and the plain `op.update` by monkeypatch. One process at a time, 49-61 % free memory, swap flat:

| Stored run, rounds | Arm | ψ0 and energy against the stored run | Peak footprint | Wall |
|---|---|---|---|---|
| N2 (10e,14o) 2.50 Å replicate 1, rounds 1-25 (248,659) | before | bit-identical, every round | 2.82 GB | 101 s |
| | reserved | bit-identical, every round | 2.16 GB | 101 s |
| | diagnostic: room for the last bag reserved once | bit-identical, every round | 1.86 GB | |
| (22e,16o) run to round 4, rounds 1-3 (434,776) | before | bit-identical, every round | 6.37 GB | 92 s |
| | reserved | bit-identical, every round | 3.85 GB | 88 s |

- Smoke test (N2 (10e,14o) 1.10 Å, rounds 1-3): both arms bit-identical; 0.45 against 0.65 GB at round 3.
- The reserved chain's footprint still rises from round to round at 14o: 1.29 GB at round 5, 2.15 GB at round 25, for a
  0.65 GB operator.
  - With room for the last bag reserved once, it rises the same way (1.29 to 1.72 GB). So the arrays moving when a round's
    room passes the old capacity account for at most about 0.3 GB.
  - The rest comes from the round's other allocations (the S² matrix, the solve, Python lists). Not traced further.
- One move per round remains: when a round's room passes the capacity, std::vector moves the elements already stored once.
  From round 3 to 4 of (22e,16o) that is the 2.49 GB of round 3, instead of growth copies of the whole round-4 operator.
- Not replayed: round 4 of (22e,16o) (1,456,060 determinants). The "before" arm there is the swap-bound case of 2026-12-11.
- Tests: 243 passed over the 17 test files that reach the diagonalizer or `main.py`'s solve, including
  `test_suite/test_pyci_operator_without_growth_copies.py` (new) and the stored-round-file match in `test_sector_admission.py`.
  Before `main.py`'s final solve was changed, 164 passed over 13 of those files.
