# Manuscript datapoints, 2026-10-26 (owner)

Inventory before launch (successful post-processed records on disk, 2026-10-26 17:30):

| study / arm | on disk | added by this queue |
|---|---|---|
| N2 (10e,10o), headline: D_res > 1e-6, psi_0 angles, exact PT, R = 3 | replicate 1 at 1e5-1e7 | replicate 1 at 1e4; replicates 2-3 at 1e4-1e7 (27 runs) |
| N2 (10e,10o), spin-targeted uniform baseline | replicate 1 at 1e5-1e7 | the same 27 runs |
| N2 (10e,10o), every state from round 1, exact PT, R = 3 | replicate 1 at 1e5-1e7 (also R = 5) | the same 27 runs, R = 3 only |
| N2 (10e,14o), UCJ-SQD, split spins on, unrotated | replicates 1-5, reps 1-3, 1e4-1e7 | 1e8 for reps 1-3, replicates 1-5 (15 calls, 45 rows), stitched into the record |
| Fe2S2 (10e,10o): headline, spin-targeted uniform baseline, every state from round 1 | replicates 1-3 at 1e4-1e7 | nothing (complete) |

Not run, by the owner's decision: `uniform_sectors` (uniform over the admitted states) stays at one replicate (it is in the
allocation ablations, supporting information); R = 5 for every state from round 1 on N2 (10e,14o) is an overnight job for later
(docs/unsolved/extensions_and_future_plans/pending_experiments.md).

Run: `write_run_copies.py` (run copy `n2_10o_replicates_and_1e4.toml`), then `run_manuscript_datapoints_chain.sh <scratch folder>`,
launched 2026-10-26 17:57 at 5978c8c0 + `logs/code_diff_at_launch.patch`. UCJ: `run_ucj_1e8_in_scratch.py` (the record's commands with
only --shots and --output_dir changed; a 1e7 reproduction check first), then `stitch_ucj_1e8.py <scratch> check` and `... stitch` by hand.

Reports (owner: regenerate every figure and table once done): `python -m sqdlab.report studies/<study>.toml --compile-tex` for the three
end-to-end studies, then a second version of each without the box at the top of the figures, its lines in each figure's caption
(`report_fixed_conditions_in_caption.py`, owner 2026-10-26): `results/<system>/<report>_fixed_conditions_in_caption/`. Checks:
`logs/stitch_check.txt` (UCJ), `check_new_cells.py` (N2 (10e,10o) cells: one successful record each, <S^2>, the rotation's 20-iteration cap).
