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
| uniform baseline, final solve not spin-targeted | 3 | ~1.7 call-h (as its spin-targeted twin, row 34) |

Memory on the 24 GB laptop: 2 at once at 1e8 (largest process 5.1 GB on 2026-10-22, 43 % free at the lowest); every state from
round 1 alone.

## 2. N2 (10e,14o) end to end at R = 5

**Owner's hypothesis (2026-10-22):** five rounds bring the headline (D_res > 1e-6, psi_0 angles, exact PT) to chemical accuracy at
2.50 Å.

Context:
- At R = 3 the headline reaches 1.90 mHa at 1e8, ×1.19 above chemical accuracy (1.6 mHa); fixed angles 2.81 mHa.
- Admission spreads over the rounds: 199-225 states are admitted after round 2 and 835-1,131 after round 3 (fixed angles, 1e7), so
  most admitted states get a single round of shots.
- On Fe2S2 (10e,10o), R = 5 against R = 3 gave ×0.84 at D_res > 1e-6 (with ×1.28 the dimension) and ×0.98-0.99 at looser thresholds
  (inventory row 31).
- Earlier R = 9 runs at 14o gave ×0.89-1.03 (inventory rows 6 and 14), under older settings (not singlet-targeted, or before every
  angle was capped at π/4).
- N2 (10e,10o) end to end, every arm at R = 3 and 5 (`studies/n2_10o_end_to_end.toml`, inventory row 35, 2026-10-22): R = 5 against
  R = 3 with exact PT is ×0.80-1.03 (fixed angles) and ×0.69-1.09 (psi_0), with the gains mostly at 1e5 and unresolved at 1e7
  (×0.86-1.10 over all arms); every D_res arm there is already below chemical accuracy at R = 3.

Grid: D_res > 1e-6 with psi_0 and with fixed angles, exact PT, R = 5, 1e5-1e8 (other allocations optional). Cost estimate: an R = 5
cell takes ~1.5-2× an R = 3 cell, so ~5 call-h for the 18 cells at 1e5-1e7 (6 at once) and ~3-4 call-h for the 6 cells at 1e8
(2 at once).
