# Pending experiments

Started 2026-10-22 (owner). Experiments the owner wants run, declared here and not yet launched. Each entry gives why it is
pending, what is known, and a rough cost from the 2026-10-22 runs. Hypotheses are recorded as the owner's, with context, not as
targets. When an entry runs, move it to the experiment inventory (`2026-10-21_experiment_inventory.md`, § 1) and delete it here.

## 1. N2 (10e,14o) end to end: 1e8 for the arms that stop at 1e7

The 2026-10-22 extension (inventory rows 33-34) gave 1e8 shots only to D_res > 1e-6 (fixed and psi_0 angles; exact PT, residual
norm, `uniform_sectors`) and to the spin-targeted uniform baseline. At 1e8 there is therefore no every-state point and no
looser-threshold point, and the admission comparisons stop at 1e7. Study: `studies/n2_14o_window0-13_end_to_end.toml` (add 1e8 to
each experiment's `shots`; sqdlab resumes per cell).

| arm | cells | estimated cost |
|---|---|---|
| D_res > 1e-7, fixed and psi_0 angles, exact PT | 6 | ~2-3 call-h |
| D_2state > 1e-6, fixed and psi_0 angles, exact PT and `uniform_sectors` | 12 | ~4-5 call-h |
| every state from round 1, exact PT | 3 | the expensive one: 9.75 h wall to reach 1e7; at 1e8 the bag nears the pools' 0.78-0.87M determinants |

Dropped 2026-10-23 (owner): the uniform baseline whose final solve is not spin-targeted. Spin targeting is part of the method's
definition, so arms without it are not run or replicated again. Agent's assessment after the 2026-10-23 replicates (inventory
row 37), not the owner's: the remaining arms here add supporting information rather than a main-text claim; D_res > 1e-7 against
1e-6 at 1e7 is ×0.95 / 0.96 / 0.98 at 1.10 / 1.50 / 2.50 A (geometric mean of three seeds).

Memory on the 24 GB laptop: 2 at once at 1e8 (largest process 5.1 GB on 2026-10-22, 43 % free at the lowest); every state from
round 1 alone.

## 2. Seeds 2 and 3 for the headline ratios (queued 2026-10-23, to run after the per-round psi_0 export)

**Launched 2026-10-24 00:23** with the export on (`experiments/seed_queue_with_states_2026-10-24/run_seed_queue_with_states_chain.sh`,
uncommitted code of that night in its `logs/code_diff_at_launch.patch`), every cell below plus replicate 1 of the N2 psi_0 arm at 1e7
(R = 3 and 5, 3 geometries) rerun in its own sweep root for its states. **Finished 2026-10-24 09:29**, every step exit 0, lowest free
memory 34 %, no guard pause; the 6 reruns reproduce the record in every recorded digit (`logs/check_reruns_and_state_files.txt`). Still to
do: the inventory rows (with the seed results), then delete this entry.

Owner, 2026-10-23: quantitative main-text claims need seeds on both sides of every headline ratio, R = 5 on both systems, and seeds
at 1e8 for 1.10 and 1.50 A. Run with the per-round psi_0 export of `docs/handoff_2026-10-23_round_state_export_and_replicate_queue.md`
switched on, so these runs also feed the state comparison without reruns. Exact PT without amplitude access, spin-targeted,
replicates 2 and 3 (seed 1 exists; 1e7 for N2 and 2.50 A at 1e8 are inventory row 37).

| cells (seeds 2 and 3) | count | estimated cost |
|---|---|---|
| N2 14o headline (D_res > 1e-6, psi_0 angles), R = 3 and 5, 1e5 and 1e6, 3 geometries | 24 | 11-19 call-h (longest cell ~1.4 h) |
| N2 14o headline, R = 3 and 5, 1e8, 1.10 and 1.50 A | 8 | 8-14 call-h (longest ~2.4 h, more for slow seeds) |
| N2 14o spin-targeted uniform baseline, 1e5-1e7 | 18 | 4-7 call-h |
| N2 14o spin-targeted uniform baseline, 1e8 | 6 | 3-6 call-h (up to 6.3 GB per process) |
| Fe2S2 (10e,10o) D_res > 1e-6, fixed and psi_0 angles, R = 3 and 5, 1e5-1e7 | 24 | under 1 call-h (cells of 1-3 min) |
| Fe2S2 spin-targeted uniform baseline, 1e5-1e7 | 6 | under 0.5 call-h |

Total about 28-47 call-h. The range is seed 1's measured time ×1.0-1.7: seeds 2-3 at 1e7 took ×1.2 (R = 3) to ×1.7 (R = 5 at 1.50 and
2.50 A) of seed 1. The 1e8 cells set the wall time: at 2 at once about 6-10 h, beside a 1e5-1e7 lane. Not in the owner's list but
the same shape, if the psi_0-against-fixed-angles ratio is a main-text claim: N2 fixed-angle D_res > 1e-6, R = 3 and 5, 1e5-1e7
(17-29 call-h) and 1e8 (12-21 call-h).
