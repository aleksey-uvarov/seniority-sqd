# Pending experiments

Started 2026-10-22 (owner). Experiments the owner wants run, declared here and not yet launched. Each entry gives why it is
pending, what is known, and a rough cost from the 2026-10-22 runs. Hypotheses are recorded as the owner's, with context, not as
targets. When an entry runs, move it to the experiment inventory (`2026-10-21_experiment_inventory.md`, § 1) and delete it here.

**Status 2026-12-13** (checked against the bug ledger, the studies and the stored runs; the entries below are left as written):

| entry | status |
|---|---|
| 1. N2 (10e,14o) end to end at 1e8 | superseded, never run: the fixed-round end-to-end studies it extends gave way to the loop that decides its own rounds and shots (owner's verdicts, 2026-11-23) |
| 2. Seeds 2 and 3 for the headline ratios | done 2026-10-24 (every step exit 0); only its inventory row is missing |
| 3. Replicates for a spread band | answered by the owner's figure rule of 2026-11-23: no bands, replicate points or per-seed lines in any figure, the mean with one-SD error bars; the 10-seed log-normality check was not run |
| 5. A probabilistic angle cap | addressed in part: on 2026-11-11 the owner chose fixed caps (π/5, π/6, π/3) and no random cap (`experiments/angle_cap_magnitudes_2026-11-11/`); every study since passes π/5; the code default stays π/4 (bug ledger O-36) |
| 7. Sector-selected CI with no sampling | partly done: `experiments/direct_selection_against_squad_at_matched_dimension_2026-12-03/` diagonalized every determinant of SQuAD's admitted sectors on [2Fe-2S] (final 18,772 SDs, 0.0965 mHa, against SQuAD's 18,700 and 0.0983) and ran direct selection restricted to them; the fully classical admission loop proposed here was not run |
| the cut-off request | open: the owner to say what was meant |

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

## 5. A probabilistic angle cap (owner, 2026-10-30)

**Status 2026-11-10 (owner): pending decision.** Nothing is launched and the π/4 rule is unchanged.

Owner's hypothesis: Fe2S2 loses determinants because amplitudes cancel, they cancel because many angles share one magnitude, and they share it because they are all capped at exactly pi/4; so cap each angle at a random value instead. Owner's range was "3pi/5 to 7pi/5 or something like that", read here as pi/4 x (3/5 to 7/5), because a cap above pi/2 never binds on rebuilt angles (arctan). The cap is O-31's rule, with no option today, so this needs an off-by-default flag, the cap seed in the UCSF cache key and the rebuild fingerprint, and fresh sweep roots.

**Added 2026-10-31 (hostile review).** Two inputs for this decision, on the states only (`docs/unsolved/2026-10-30_why_hci_is_smaller.md` §10). Of Fe2S2's 399 unreachable cases, 366 vanish only at exactly π/4 and 33 at any common magnitude, so a fixed cap at or below π/4 cannot remove those 33, though at frozen allocation all zeros together cost at most about 0.003 mHa (`interpretation_2026-10-30/fixed_cap_classes.csv`). And rotation order is a second variable: `ucsf_263`'s own four angles give no zero in 8 of the 24 orders. A count of zeros per order needs no sampling and could come before any cap sweep.

Screen, not a run (`experiments/but_why_2026-10-29/interpretation_2026-10-30/random_cap_screen.py`, `random_cap_seeds.py`, `random_cap_modes.py`): replicate 2 of the D_res > 1e-6 psi_0 arm, Fe2S2 (it never had a seniority cap) and N2 without the seniority cap, R = 3; its own sectors, per-state shots and psi_0; only the cap on rebuilt states changes, round 1 left as run; ten draws of the cap (two for no cap). The as-run rule reproduces the real runs at 1e7. Error in mHa before rotation:

| Rule | Fe2S2, 1e7 | Fe2S2, 1e5 shots (allocation scaled) | N2 1.50 A, 1e7 | N2 2.50 A, 1e7 | Fe2S2 configurations of 9,850 with p = 0 / p < 1e-4 |
|---|---|---|---|---|---|
| pi/4, as run | 0.459-0.460 | 0.483-0.521 | 0.122-0.173 | 0.269-0.436 | 399 / 994 |
| Random 0.6-1.4 x pi/4 | 0.218-0.234 | 0.305-0.421 | 0.103-0.178, one earlier draw 0.688 | 0.239-0.283 | 0 / 764 |
| Random 0.6-1.0 x pi/4 | 0.212-0.228 | 0.247-0.371 | 0.108-0.155 | 0.244-0.286 | 0 / 406 |
| Random 0.9-1.0 x pi/4 | 0.213-0.237 | 0.356-0.449 | 0.121-0.194, one draw 2.76 | 0.202-0.298 | 0 / 559 |
| Fixed 0.9 x pi/4 | 0.214-0.215 | 0.267-0.335 | 0.114-0.155 | 0.246-0.304 | 40 / 460 |
| No cap | 0.283-0.287 | 0.483-0.510 | 0.671-0.694 | 0.333-0.352 | 565 / 4,602 |

Fe2S2's floor on all of A is 0.212 mHa, so every rule off exact pi/4 reaches about the floor at 1e7, at about 14.5k SDs against 13.1k. The N2 extremes each trace to one configuration: at 1.50 A a seniority-2 configuration (2 SDs, |c| = 0.027, FCI weight 1.5e-3) falls from 17 to 0.12 expected shots in the 2.76 mHa draw, and adding it back gives 0.125 mHa; at 2.50 A, under the as-run rule, a seniority-2 configuration (2 SDs, |c| = 0.0075, FCI weight 1.1e-4) has 0.32 expected shots and decides 0.39 against 0.26 mHa.

Figures, in `experiments/but_why_2026-10-29/interpretation_2026-10-30/figures/`: `angle_cap_screen_error_by_rule.png` and `raw_angle_cumulative_distribution.png`. The first also draws the first pass's two draws per rule (`random_cap_screen.csv`); they fall inside the ranges above, except 0.445 and 0.448 mHa for pi/4 at N2 2.50 A, the 0.688 mHa above, and five others that extend a range by at most 0.005 mHa.

Agent's assessment, not the owner's: moving off exact pi/4 does the work, and randomness adds little beyond clearing the last exact zeros, which cost at most about 0.003 mHa here. A random draw can land near a cancellation on a heavy configuration, and a fixed value is simpler to reproduce. Above pi/4 adds nothing here and risks the reference: five rotations at 1.4 x pi/4 leave amplitude 0.019 on the reference, against 0.177 at pi/4. The screen freezes psi_0, admission and allocation and leaves round 1 as run, so a real run is needed.

Proposed arms: fixed 0.9 x pi/4, random 0.6-1.0 x pi/4, and the owner's random 0.6-1.4 x pi/4, each on Fe2S2 and N2 (10e,10o) uncapped at 1.10, 1.50 and 2.50 A, D_res > 1e-6 psi_0 angles and exact PT, R = 3, 1e4-1e7, 3 replicates with a separate cap seed per replicate for the random arms. Estimated about 2 h wall (Fe2S2 cells 1-3 min, N2 10o minutes), not measured. The N2 reruns of `docs/handoff_2026-10-30_n2_no_seniority_cap_reruns.md` ran first, 2026-10-31 to 11-03, with exact pi/4 (inventory rows 43-46); at 2.50 A every rule off pi/4 changes the error, so a change of rule repeats them.

## 7. Sector-selected CI with no sampling (proposed by the agent, 2026-10-30; not yet the owner's decision)

Listed at the owner's request; the owner has not decided to run it. The question is what sampling adds at this size, which a referee could ask directly: admission scores whole sectors classically, and all of A can be diagonalized here. From `docs/unsolved/2026-10-30_why_hci_is_smaller.md`, § 7.1, at R = 3 (S lies inside A, so A is lower by construction):

| Case | Size of S (SDs) | Error of S (mHa) | Size of A (SDs) | Error on all of A (mHa) |
|---|---|---|---|---|
| Fe2S2 | 13,134 | 0.459 | 14,652 | 0.212 |
| N2 1.50 A, capped | 8,782 | 0.451 | 13,852 | 0.341 |
| N2 2.50 A, capped | 7,763 | 0.555 | 13,992 | 0.164 |
| N2 1.50 A, no cap (mean) | 10,148 | 0.129 | 15,579 | 0.001 |
| N2 2.50 A, no cap (mean) | 8,253 | 0.420 | 14,665 | 0.004 |

These A come from runs whose admission used a psi_0 built from samples, so a fully classical loop is untested. Proposed loop: start from the headline arm's seed sectors, solve on every SD of the admitted sectors, score the other sectors with the same D_res > 1e-6 and spin targeting, admit, repeat, with no shots and every seniority allowed. Record size and energy at every step, against QSENSE's S and A and the fine HCI grid at the same size. No state is prepared, so the loop does not depend on the pi/4 rule, although the QSENSE curve it is compared with does.

Limit: sampling can only earn its place where A is too large to diagonalize, which 10o cannot show. A loss for sampling at 10o does not settle larger systems.

| step | count | estimated cost |
|---|---|---|
| Fe2S2 and N2 (10e,10o) at 1.10, 1.50 and 2.50 A | 4 systems | minutes each, not measured; a small script, no sweep |

## Open: a request that was cut off (not an experiment)

Entries 4 and 6 ran 2026-10-31 to 11-03 (inventory rows 43-46) and are no longer listed here.

The owner's request of 2026-10-30 stopped at "add the uncapped N2 (14o,10e) to the pending experiments doc, together with". Entry 4 (N2 14o without the seniority cap) was added alone. What was meant to go with it is not known; entry 6 (N2 10o without it) was a guess, not an answer. Owner to say, then delete this section.
