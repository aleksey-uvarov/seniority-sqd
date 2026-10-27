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

## 3. Replicates for a spread band across seeds and a log-normality check (owner, 2026-10-24)

The owner asked for a shaded band (the spread across seeds) on the per-round figures of the end-to-end reports: the round scores, the
expected subspace energy and the infidelity by round (`sqdlab.figures`, `sqdlab.round_states`). Decision 2026-10-24: no band until there
are enough replicates; the figures draw each seed as a point and the geometric mean over seeds as the line.

Why not now. A band of one standard deviation only means what it seems to (about 68 % of seeds inside, a multiplicative band around the
geometric mean) if the seed-to-seed distribution has a known shape, here presumably log-normal, and that cannot be checked with the seeds
there are:

| replicates per cell | 95 % interval of an estimated standard deviation | largest possible standardized value (no tail is visible below it) |
|---|---|---|
| 2 | 0.45× to 32× | 0.71 |
| 3 | 0.52× to 6.3× | 1.15 |
| 5 | 0.60× to 2.9× | 1.79 |
| 10 | 0.69× to 1.8× | 2.85 |
| 20 | 0.76× to 1.5× | 4.25 |

Now: the round scores have 3 seeds per cell (N2 (10e,14o) psi_0 D_res > 1e-6 arm at 1e5-1e8, R = 3 and 5; Fe2S2 at 1e5-1e7); the saved
subspace states have 2 seeds (1 at 1e7; seed 1 elsewhere and 2.50 A at 1e8 ran before the export). The report's per-cell log-normality
tests (`sqdlab.diagnose`) reject in no cell, which with n = 3 says nothing (its own note: non-rejection with small n is inconclusive).

Proposal (agent's, not yet the owner's): 10 seeds (7 more) in a few headline cells, with `--export_subspace_ground_states`, then pool the
within-cell standardized log values over the cells (60 values for 6 cells) for a normal Q-Q and a Shapiro-Wilk test, and decide the band
on that (the benchmark figures already use a geometric-SD band, which this would justify or replace).

| cells (7 more seeds each, exact PT, spin-targeted) | runs | estimated cost (seed 1-3 medians of sample + processing) |
|---|---|---|
| N2 14o headline, R = 3, 1e6 and 1e7, 3 geometries | 42 | about 9 call-h (13-33 min a run); 5-6 at once: about 2 h wall |
| the same at R = 5 | 42 | about 63 call-h (33 min to 3.1 h a run) |
| Fe2S2 (10e,10o) psi_0 D_res > 1e-6, R = 3 and 5, 1e6 and 1e7 | 28 | about 1 call-h (cells of 1-3 min) |


## 4. N2 (10e,14o): every state from round 1 at R = 5 (owner, 2026-10-26: overnight, not now)

The fixed-sector curve of the headline figures (`[benchmark.fixed_sectors]`, adaptive shot allocation over every sector from round 1,
exact PT) has R = 3 only on N2 (10e,14o), where the headline is drawn at R = 3 and 5. The owner wants R = 5 too, as an overnight run.
Study: `studies/n2_14o_window0-13_end_to_end.toml`, experiment `spin_all_states_from_round1` (`rounds = [3, 5]`, `--only en`; sqdlab
resumes per cell), then `rounds = [3, 5]` in `[benchmark.fixed_sectors]`.

Cost, from the R = 3 run of 2026-10-21 (one replicate, 1e5-1e7): sampling 3.4 h at 1.10 A and 5.0 h at 1.50 A (2.50 A not in the
manifest), post-processing 0.4-0.6 h. Exact PT scores every state after each round, and R = 5 has four scoring rounds against two, so
at least twice that: roughly 7-10 h per geometry, one night with the three geometries at once (the study allows 2 at once: then about
15-20 h). For comparison, the headline (sector admission) took 0.2-0.4 h at R = 3 and 1.75-3.6 h at R = 5.
