# Phase B review notes: the evidence and the records (reviewer "records", 2026-11-18)

Scope: commits d1a008f8, 694970d3, f15a2c67, afa5079b on main (HEAD afa5079b). Read-only review. Notes are appended as I go.

## Log

- started; read PHASE_B_ACCEPTANCE_DESIGN.md.

## Batch 1 (`residual_from_generated_determinants`), recomputed from raw files (my own script, not compare_phase_b_acceptance.py)

Provenance read: launch 2026-11-18T00:55:01 at commit f15a2c67, tree clean except the notebook (`code_diff_at_launch.patch` 465 bytes),
`code_hashes.log` has one hash at launch and the same at end (01:19:34). 28 jobs, exit 0. Reference files are dated 2026-11-11.

CHECKED AND CORRECT (all 102 cells = 34 cells x 3 replicates; N2 10o 1.10/1.50/2.50 A at 1e4-1e7 shots, Fe2S2 10o at 1e3-1e7 shots, R = 3 and 5):
- one sampling record and one post-processing record per cell on both sides (no duplicates, so "last record wins" never chose);
- sampling config differs from the stored one in `cache_dir` only; post-processing config in `cache_dir` and `read_from` only; seeds equal;
- post-processing `read_from` points into the acceptance run's own folder and to the file the sampling record names;
- `sampled_sds_*.txt` text identical (102/102);
- `round_psi0_*.npz`: alpha/beta strings identical in the same order, `first_drawn_round` identical, per-round E0 identical as float64
  (unrounded), psi_0 coefficients identical as float64 in every round, active uids and active shots identical (102/102);
- `round_history`: 512 rows per round on both sides; active (round, uid) sets equal; shots_explore/wisdom/adapt/round_total/cumulative,
  new_dets_this_round, seen_count equal on every active row; no shots on an inactive row;
- exact PT scores: never bit-identical, largest relative difference 9.3e-14 (same as comparison.md);
- admission D_res: bit-identical on every scored (round, uid); same set of scored candidates;
- `round_summary`: counts equal, E0 equal; rebuild counts equal;
- post-processing: E_before and E_after differences 0 at the precision the record keeps, determinant counts equal, same n_macro/converged.
- The closest an admission score comes to the 1e-6 Ha^2 threshold in these cells: relative distance 1.6e-4 (N2 1.50 A rep 1, 1e4 shots,
  R = 3). Score round-off is ~1e-13, so no admission in this batch sits near a flip.

NOTE (wording, changes no number): `rotation_info.E_before/E_after` are parsed from a stderr line printed with `.10f`
(rotation_stderr_format.py:31). compare_phase_b_acceptance.py's "Identical to the last bit: before N, after N" is therefore
"identical at 1e-10 Ha", not bit-identical floats. For E before the rotation the npz gives the real bit-level check (done above, passes).
For E after the rotation only the 1e-10 Ha statement is supported by the jsonl.

WHAT BATCH 1 DID NOT EXERCISE (round_summary `rebuild_cache` column):
- 87 of 102 cells read every rebuilt state from the cloned UCSF cache (`hit` in every admission round): all N2 cells and Fe2S2 R = 3.
- 15 cells (Fe2S2 R = 5, all 5 budgets x 3 replicates) had misses (rounds 3-5, or 2-5 at 1e3 and 1e4 shots), so the default-order
  psi_0-referenced rebuild ran in those and reproduced the stored bag/psi_0 bit for bit.
- Batch 1 ran commit f15a2c67. HEAD is afa5079b, which changed main.py (201 lines) and adaptive_sample again. See finding on that.

## Batch 2 (`states_built_at_admission`), partial read at 01:30 (still running)

Provenance read: launch 2026-11-18T01:24:01 at commit afa5079b (HEAD), tree clean except the notebook; `code_hashes.log` has the launch line
only so far (no CHANGED line). Reference: `iteration1_runs/end_to_end/tractable__fermi_level_distance/`, launched 2026-11-17 09:13 from
the worktree `seniority-sqd-cheap-pair-excitation-orders` at 85736be7 plus a 466 kB uncommitted diff (kept in that launch folder); that
worktree's code, not main's, ran those jobs and its hash did not change during them. So the reference is older code.

Cells read (finished at the time): all 72 N2 cells (sampling + post-processing), 27 Fe2S2 cells sampling only (replicates 1, 2 complete, 3 partly).

CHECKED AND CORRECT on those cells (my own script):
- commands: sampling config differs from the reference in `cache_dir` and `input_molecule` only; the two FCIDUMP paths (worktree / main)
  have the same sha256 (N2 1.10 A a7b33e68..., Fe2S2 a8cf4205...); seeds equal;
- `sampled_sds_*.txt` identical text (99/99); bag strings identical in the same order, per-round E0 and psi_0 coefficients identical as
  float64, active uids and shots identical (99/99); shots/new determinants/seen counts equal on every active row (99/99);
- exact PT scores: largest relative difference 5.7e-13; admission D_res on rows both runs list: 5.0e-13; a candidate listed by one run
  only has score exactly 0 (up to 196 such rows per cell: the pool run lists pattern-neighbours with no residual);
- closest admission score to the threshold: relative distance 3.6e-5, against a round-off of 5e-13;
- post-processing (72 N2 cells): E_before, E_after equal at the record's 1e-10 Ha, determinant counts equal, same n_macro.
- `round_summary.n_candidates` differs in 72 of 99 cells (expected: see the finding on what "candidates" now counts).
- 16 of the 99 cells show `rebuild_cache = hit` at round 2 although the cache started empty: round 1 saturates the seed sector at
  1e6-1e7 shots, so several cells of the batch share one (bag, psi_0) and the later one reads the entry the earlier one wrote. The entry
  was written by this batch (new code). The reference shows the same pattern.
