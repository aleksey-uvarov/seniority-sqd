# Plan, 2026-12-10: past the memory cap, keep the couplings that fit (bug ledger O-67)

The owner (2026-12-10): "Let's try the fix, but in a new session."

## Decisions (taken; do not reopen)

1. **Behaviour past the cap.** When the kept couplings would pass `--residual_couplings_kept_across_rounds_gib`, the run keeps
   the couplings already kept and stops keeping new ones. It no longer drops everything. Every later round:
   - multiplies the kept rows (a prefix of the bag) by ψ₀, as now;
   - then evaluates the remaining bag rows' couplings again with `residual_outside_bag`'s own block loop;
   - accumulates both into the same array, in bag order.
2. **The block that crosses the cap is not kept.** That block and the determinant ids it added are undone, so `kept_bytes()`
   never exceeds the cap.
3. **No new flag.** The flag keeps its name and its default of 4 GiB. 0 still keeps nothing and calls `residual_outside_bag`.
   The drop-everything behaviour dates from 2026-12-10, is uncommitted, and was used by one run only. Replace it; do not gate it.
4. **Results must stay byte-identical** to `residual_outside_bag` in every mode. Any difference stops the work (see "Stop points").

## Why the result stays byte-identical

`residual_outside_bag` (`utils_sample_reallocation_optimized.py`) accumulates values[D] += H_DI c_I one bag row I after
another, in bag order. It uses SciPy's `csc_matvec`, one block of rows after another, and its docstring states that block
boundaries do not change the bits.

The kept path already reproduces this for rows it keeps:
- the same H_DI doubles;
- exact zeros left out (adding ±0 does not change a sum that starts at +0.0);
- the same order.

Under this plan, rows [0, k) go through the kept couplings and rows [k, D) through the plain loop. Both write into the same
array, in that order, so every r_D still receives its terms in bag order.

The destinations ℰ and their order still come from the unchanged `pyci.add_hci(ham, wfn, psi0, eps=0.0)` on the bag.

## Changes

### `utils_sample_reallocation_optimized.py`

Extract the block loop of `residual_outside_bag` (the `for first in range(0, n_bag, rows):` loop) into:

```python
def add_bag_rows_to_residual(ham: Any, n_up: int, n_dn: int, row_determinants: np.ndarray,
                             generated_determinants: np.ndarray, psi0_of_rows: np.ndarray, values: np.ndarray,
                             rows_per_operator: Optional[int]) -> None:
    """values[D] += H_DI c_I over the given bag rows I in order; D indexes generated_determinants (bug ledger O-67)."""
```

- Keep the body exactly as it is. Replace `determinants[first:last]` with `row_determinants[first:last]`, `determinants[n_bag:]`
  with `generated_determinants`, and `psi0[first:last]` with `psi0_of_rows[first:last]`.
- Keep `rows = rows_per_operator or max(len(row_determinants), 1)`.
- Pass `len(values)` as `csc_matvec`'s row count. The kept path's array has one extra dummy slot at the end; the loop's
  destinations never reach it.
- `residual_outside_bag` then calls
  `add_bag_rows_to_residual(ham, n_up, n_dn, determinants[:n_bag], determinants[n_bag:], psi0, values, rows_per_operator)`.
- Keep the loop's existing comments; they explain the bit-identity argument.

### `residual_outside_bag_across_rounds.py`

- `ResidualOutsideBagAcrossRounds.__call__`:
  - Remove the early `if self.past_memory_limit: return residual_outside_bag(...)`.
  - Keep the extension check. A bag that does not extend `self.bag_ranks` still calls `residual_outside_bag` and changes no state.
  - Call `_keep_couplings` only while `not self.past_memory_limit`.
  - Set `self.bag_ranks = bag_ranks` on every call that extends the bag, kept or not. Move this from the end of `_keep_couplings`
    into `__call__`.
  - Look up the generated determinants' ids, tolerating determinants that have none:
    - `generated_ranks = determinant_ranks(generated, ...)`
    - `has_id = in_sorted(self.determinant_ids.sorted_ranks, generated_ranks)`
    - `position[self.determinant_ids.ids(generated_ranks[has_id])] = np.flatnonzero(has_id)`

    A determinant without an id is reached only by rows that were not kept.
  - Keep today's `RuntimeError("add_hci generated a determinant no kept coupling reaches")` for the case where every bag row is
    kept. It is a correctness check.
  - After the kept product, run
    `add_bag_rows_to_residual(ham, n_up, n_dn, bag_determinants[n_kept_rows:], generated, psi0[n_kept_rows:], values, self.rows_per_operator)`.
    When every row is kept, this has no rows and does nothing.
  - `n_kept_rows` is `couplings[-1].first_row + len(couplings[-1].row_start) - 1`, or 0 when `couplings` is empty. Add it as a
    method or property.
- `_keep_couplings`:
  - Before each block, keep references to `determinant_ids.sorted_ranks` and `ids_of_sorted_ranks`. `np.insert` returns new
    arrays, so these references are snapshots.
  - When `kept_bytes()` passes the limit:
    - pop the block just appended;
    - restore both id arrays from the snapshot;
    - set `past_memory_limit = True`;
    - print on stderr:
      `[RESIDUAL] kept couplings reached {cap:.2f} GiB at bag determinant {first row of the popped block} of {len(bag_ranks)}: later rows are evaluated every round`;
    - return.
  - Whatever happens, it no longer resets `couplings`, `determinant_ids` or `bag_ranks`.
- Per-call stderr line, printed every call, kept or not:
  `[RESIDUAL] couplings kept for {n_kept_rows} of {n_bag} bag determinants: {kept_bytes GiB:.2f} GiB`.
  The new session's monitor reads these lines.
- Rewrite the module and class docstrings: the cap keeps the prefix that fits, not nothing. Comments stay at 20 words or fewer.

### `main.py`

In the help of `--residual_couplings_kept_across_rounds_gib` (around line 1431), replace "A run whose kept couplings would pass it
drops them and evaluates every round's again" with: "Past it, a run keeps the couplings that fit and evaluates the later bag
determinants' every round." Nothing else changes in `main.py`.

### Tests: `test_suite/test_residual_outside_bag_across_rounds.py`

- Replace `test_kept_couplings_past_the_memory_limit_are_dropped_and_the_residual_is_unchanged` with
  `test_past_the_memory_limit_the_kept_rows_stay_and_later_rows_are_evaluated_every_round`. Same set-up: the limit fits round 1's
  rows but not round 2's. It checks:
  - every round is byte-identical to `residual_outside_bag`;
  - from round 2 on, `past_memory_limit` is set, `kept_bytes() <= limit`, `couplings` is not empty, and the number of kept rows
    never changes again.
- Add `test_a_limit_below_one_block_keeps_nothing_and_the_residual_is_unchanged` with a limit of 1 byte. It checks that every
  round is byte-identical, `couplings == []`, and `len(determinant_ids) == 0` (the snapshot was restored).
- Add a case for a bag that does not extend the last one while past the limit: the residual matches and the kept rows are
  unchanged. Parametrize the existing non-extending test by the limit, or write a separate test.
- `test_bit_identical_speedups.py` and the main-driven tests below pin `residual_outside_bag` after the extraction.

### Docs (after the checks)

- `docs/21_CODE__BUG_LEDGER.md` O-67: the memory-cap bullets and the "Past the cap the run drops everything" bullet describe the
  new behaviour. Add the new checks with their numbers.
- `docs/20_CODE__ARCHITECTURE.md` line 334: add "past the cap, the rows that fit stay kept".
- `experiments/residual_couplings_across_rounds_o67_2026-12-10/README.md`: new table rows.

## Checks, in order

1. **Unit and main-driven tests**, run from the repository root:
   ```
   .venv/bin/python -m pytest -q test_suite/test_residual_outside_bag_across_rounds.py test_suite/test_bit_identical_speedups.py test_suite/test_adaptive_sampling_defaults.py
   .venv/bin/python -m pytest -q -p no:cacheprovider test_suite/test_sector_admission.py test_suite/test_sector_admission_without_a_pool.py test_suite/test_rounds_policies_in_main.py test_suite/test_seed_reference_determinant.py test_suite/test_subspace_ground_state_export.py test_suite/test_spin_targeting.py test_suite/test_per_state_seeding.py
   ```
   Both passed on 2026-12-10 before the change; the second gave 119 passed.
2. **Stored bags, past the cap.** `experiments/residual_couplings_across_rounds_o67_2026-12-10/check_against_residual_outside_bag.py`
   still builds the class with 4 arguments. It predates the cap and fails as it is.
   - Make the memory limit in GiB its 6th argument and move the optional round list to 7th. Update the usage line.
   - Run it on the stored N2 (10e,14o) 1.10 Å headline bags (all 17 rounds, window 0–13, last round 17) at 0.5 GiB. That limit
     crosses mid-run; 1.37 GiB is kept at round 17 without a cap.
   - The npz is
     `experiments/pair_selection_cache_o65_2026-12-10/n2_14o_1.10_headline_exact_pt_b1e5_eps2_1e-3_replicate1/samples/round_psi0_n2_1_10_ccpvdz_14o10e_FCIDUMP_csf0-13_ucsf0-13_sen10_shotsbmax100000_uniform_adaptive_scoreren_expl0.0_adapt1.0_roundsdE1e-05_tol1e-08_enrichrounds_spinS0_sectors0_admitDres1e-06_anglerefpsi0_donorsadm_noqsenseamp.npz`;
     nelec 10.
   - Save the output as `check_against_residual_outside_bag_n2_14o_1.10_rounds1-17_cap_0.5_gib.txt`.
   - Expect every round byte-identical. The plain path takes about 1,100 s over all rounds, so the run takes roughly 25 min.
3. **End to end, 2.50 Å.** Run the N2 (10e,14o) 2.50 Å headline cell's sample stage with arms `default` (4 GiB) and `off` at the
   same time, fresh caches. Use `run_sample_stage.py` with the stored command
   `experiments/pair_selection_cache_o65_2026-12-10/n2_14o_2.50_headline_exact_pt_b1e5_eps2_1e-3_replicate1/sample.cmd`.
   - Write a launcher modelled on `run_headline_cell_with_and_without_kept_couplings.sh`: `caffeinate -i`, `PYTHONUNBUFFERED`
     (already set by `run_sample_stage.py`), and no `wait` on a memory guard.
   - Output folders: `n2_14o_2.50_headline_replicate1_default_keeps_what_fits`, `n2_14o_2.50_headline_replicate1_off`.
   - Before launching, copy the changed files and `git diff` into `code_at_2.50_keeps_what_fits_run/`.
   - Compare each arm with the stored samples, and the two arms with each other, using `compare_sample_outputs.py`. Save each
     comparison to a file.
   - Report:
     - wall time of each arm, against 4,321 s for today's drop-everything run (alone);
     - peak memory footprint from `/usr/bin/time -l` (today: 8.9 GB);
     - the `[RESIDUAL]` lines. Expected: the cap is reached in round 4 near bag determinant 211,000, and the run then keeps about
       85 % of the final 248,659 rows.
   - Cost: about 1.2–2 h and about 15 GB at peak for the two together.

## Before you start, and stop points

- **Another session is running the iron-sulfur work from this folder.** The sweep driver starts a fresh `main.py` for each stage,
  and that process imports whatever is on disk.
  - Before editing any `.py` file here, check `pgrep -fl "main.py|parameter_sweep"`.
  - If a run from this folder is live, ask the owner how to proceed. The options are to wait, or to use a worktree (ask before
    creating one; see the memory note on worktrees).
  - Check 3 needs about 15 GB, so it cannot overlap a (22e,16o) run. Before launching check 3, check `pmset -g batt`,
    `memory_pressure` and `pgrep`, then tell the owner the runs, the wall time and the memory, and ask before launching.
- **Stop and report**, without changing the tests to pass, if:
  - any byte comparison fails;
  - `add_hci` order differs between the paths;
  - extracting the loop changes any pinned test.
- Never commit, push or merge. Never use `uv run`. Do not delete any run folder.
