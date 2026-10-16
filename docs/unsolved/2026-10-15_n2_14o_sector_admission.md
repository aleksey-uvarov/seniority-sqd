# Sector admission on N2 (10e,14o), window 0-13: three replicates at R = 3, 1e8 for the headline, 2026-10-15/16

Status (2026-10-16): replicate 1 for every arm, R = 3, 1e5–1e7.
- Replicates 2–3 for D_res > 1e-6 and D_2state > 1e-6 (§6).
- 1e8 shots for D_res > 1e-6, with exact PT and with `uniform_sectors`.
- D_res > 1e-4, D_res > 1e-8 and D_2state > 1e-5 stopped at replicate 1 (owner).
- R = 9 not run.

Awaiting the owner. Branch
`sector-admission` (worktree `../seniority-sqd-sector-admission`), not merged. Study `studies/n2_14o_window0-13_sector_admission.toml`.
Report: `results/n2_14o/window0-13_sector_admission/` (README index, `figures/all_figures.pdf`, `tables/all_tables.pdf`, `csv/`).
Pilot at 10o: `docs/unsolved/2026-10-14_sector_admission_pilot.md`.

## 1. What was tested

**Sector admission** (pilot §1): each round's active UCSFs are chosen from the previous round's SQD ground state psi_0, with a
scorer separate from the shot allocation.

- **Candidates.** Only the cached UCSFs: one fixed spin coupling (EN-CSF angles) per open-shell pattern, after the CSF-span screen at
  1e-12. That is 1,432 / 1,544 / 1,620 states at 1.10 / 1.50 / 2.50 Å. No new states are proposed.
- **Round 1.** The seed is admitted whole: {0} at 1.10 and 1.50 Å, the whole sectors {0, 2, 4} at 2.50 Å.
- **Rounds 2 and later.** A UCSF not yet admitted is scored only if its open-shell pattern is within 4 orbitals of the pattern of a
  psi_0 determinant with |c| ≥ 1e-13. That is the Slater–Condon condition: a double excitation changes the open/closed status of at
  most 4 orbitals.
- **Scores.** From the residual r(d) = <d|H|psi_0> on the UCSF's own determinants:
  - D_res = Σ r² (Ha²);
  - D_2state, the exact energy drop from diagonalizing H in span{psi_0, U} (Ha).
- **Admission.** A candidate is admitted if its score passes the threshold, and admitted states stay. `sector_step = 8` opens every
  seniority from round 2, so admission alone decides.
- **Allocation** among the admitted states:
  - exact PT without amplitude access;
  - or, as a negative control, `uniform_sectors`: uniform over the admitted states.

**Arms** (owner, 2026-10-15). Every other knob is the 14o growth study's: EN-CSF angles, `theta_ref = 0`, sidecar orbital energies,
W = 1, enrichment, analytical rotation (20).

- **Admission by D_res:**
  - above 1e-4 and 1e-6 Ha² at every geometry;
  - above 1e-8 Ha² at 1.10 and 1.50 Å only. At 2.50 Å it admits ~1,600 of the 1,620 states and equals growth, so it was dropped there
    after the timing call.
- **Admission by D_2state:** above 1e-5 and 1e-6 Ha.
- **Read only, from the 14o growth study** (`studies/n2_14o_window0-13_growth.toml`, symlinked from the main folder):
  - no growth, exact PT and non-adaptive uniform over every state;
  - growth from the same seed, step 4, exact PT.
- **Baselines:** UCJ-SQD (window 0-9 study, reps 3, split spins on) and HCI.

**Pairing.** `seed_salt = "n2_14o_window0-13_growth"`, so every admission run draws the same random numbers as the growth study's
replicate 1. The seeds were checked: 2213607565 at 1.10 Å and 2098030577 at 2.50 Å match. At 2.50 Å, D_res > 1e-8 reproduces growth's
energies exactly at all three budgets.

## 2. Results (replicate 1, R = 3, after the analytical rotation)

Error in mHa / diagonalized dimension (determinants), exact PT unless stated. Chemical accuracy is 1.6 mHa.

**1e7 shots**

| arm | 1.10 Å | 1.50 Å | 2.50 Å |
|---|---|---|---|
| no growth (all 1,432 / 1,544 / 1,620 states) | 0.537 / 194,224 | 1.092 / 255,798 | 3.583 / 285,802 |
| non-adaptive uniform, all states | 2.63 / 243,725 | 3.51 / 291,742 | 7.37 / 329,927 |
| growth, step 4 | 0.569 / 121,932 | 1.410 / 152,405 | 3.668 / 225,980 |
| D_res > 1e-8 | 0.570 / 119,212 | 1.410 / 152,125 | = growth (timing call) |
| **D_res > 1e-6** (provisional headline) | 0.595 / 88,884 | 1.439 / 124,981 | 3.687 / 196,740 |
| D_res > 1e-4 | 2.105 / 16,953 | 3.720 / 32,461 | 6.323 / 85,826 |
| D_2state > 1e-6 | 1.915 / 31,159 | 4.851 / 39,853 | 11.13 / 78,838 |
| D_2state > 1e-5 | 4.092 / 13,877 | 10.84 / 20,783 | 15.82 / 55,726 |
| UCJ-SQD (reps 3, 5 replicates, geometric mean) | 19.6 / 61,104 | 27.3 / 65,846 | 16.3 / 120,557 |

**Admitted states at 1e7, exact PT** (end of round 3). For growth and no growth the count is the states funded in round 3.

| arm | 1.10 Å | 1.50 Å | 2.50 Å |
|---|---|---|---|
| growth (funded) | 1,310 | 1,421 | 1,607 |
| D_res > 1e-8 | 1,264 | 1,420 | 1,601 |
| D_res > 1e-6 | 834 | 1,047 | 1,313 |
| D_res > 1e-4 | 136 | 222 | 480 |
| D_2state > 1e-6 | 241 | 280 | 483 |
| D_2state > 1e-5 | 113 | 141 | 334 |

**Against growth** (same seed and knobs): error ratio / dimension ratio at 1e5, 1e6, 1e7.

| arm | 1.10 Å | 1.50 Å | 2.50 Å |
|---|---|---|---|
| D_res > 1e-8 | 1.00 1.00 1.00 / 1.00 1.00 0.98 | 1.00 1.00 1.00 / 1.00 1.00 1.00 | 1.00 (identical) |
| D_res > 1e-6 | 1.00 1.02 1.05 / 0.91 0.73 0.73 | 1.00 1.01 1.02 / 0.99 0.85 0.82 | 1.00 1.00 1.01 / 0.99 0.88 0.87 |
| D_res > 1e-4 | 1.53 2.33 3.70 / 0.13 0.14 0.14 | 1.42 2.00 2.64 / 0.25 0.23 0.21 | 1.25 1.35 1.72 / 0.42 0.35 0.38 |
| D_2state > 1e-6 | 1.45 2.11 3.36 / 0.27 0.25 0.26 | 1.65 2.41 3.44 / 0.31 0.28 0.26 | 1.63 2.04 3.03 / 0.39 0.32 0.35 |
| D_2state > 1e-5 | 2.35 4.11 7.19 / 0.11 0.12 0.11 | 2.94 5.20 7.69 / 0.16 0.15 0.14 | 2.05 2.72 4.31 / 0.28 0.23 0.25 |

**Allocation inside each selection**: `uniform_sectors` error / exact-PT error at 1e5, 1e6, 1e7. Above 1, exact PT is better.

| selection | 1.10 Å | 1.50 Å | 2.50 Å |
|---|---|---|---|
| D_res > 1e-8 | 1.11 1.17 1.10 | 1.26 1.36 0.98 | (not run) |
| D_res > 1e-6 | 1.10 1.13 1.05 | 1.25 1.17 0.98 | 1.53 1.35 1.64 |
| D_res > 1e-4 | 1.04 1.01 0.99 | 1.15 1.01 1.03 | 2.02 1.15 1.31 |
| D_2state > 1e-6 | 1.04 1.05 1.00 | 1.09 1.02 1.00 | 1.73 1.08 1.17 |
| D_2state > 1e-5 | 1.03 1.02 1.00 | 1.04 1.01 1.01 | 1.77 1.08 1.10 |

**Spin caveat (added 2026-10-16).** Four final energies are quintets, not singlets (<S²> = 6 before and after the rotation).
All four are at 2.50 Å, 1e5, with uniform allocation:
- `uniform_sectors` under D_res > 1e-6, D_res > 1e-4 and D_2state > 1e-6;
- the growth study's non-adaptive uniform.

Every exact-PT run ends a singlet. So the 2.50 Å 1e5 column above (×1.53–2.02) partly compares a quintet with the singlet FCI.
The per-round psi_0 spin is not recorded in these runs (see §8).

For scale: exact PT over all states against non-adaptive uniform is ×9.5 / 9.6 / 4.9 (1.10 Å), ×8.3 / 5.5 / 3.2 (1.50 Å) and
×1.6 / 1.4 / 2.1 (2.50 Å) at 1e5 / 1e6 / 1e7.

## 3. The three questions of the handoff (B4)

**1. Does residual-norm admission still equal growth at low thresholds? Almost, and less exactly than at 10o.**
- D_res > 1e-8 is growth: identical energies at 2.50 Å and at every budget except 1.10 Å 1e7 (0.570 vs 0.569 mHa, 2 % fewer
  determinants).
- D_res > 1e-6 is no longer identical, as it was at 10o.
  - It admits 834 / 1,047 / 1,313 states where growth funds 1,310 / 1,421 / 1,607.
  - The dimension at 1e7 is ×0.73 / 0.82 / 0.87 of growth's, for an error ×1.05 / 1.02 / 1.01.
  - Against no growth it halves the dimension at 1.10 and 1.50 Å (×0.46 / 0.49 at 1e7; ×0.69 at 2.50 Å). The error is ×1.11 /
    1.32 / 1.03, about growth's own cost.
- So with 14 orbitals exact PT funds about 300–500 states whose residual on psi_0 is below 1e-6 Ha². D_res > 1e-6 drops them at
  almost no cost.
- Stricter thresholds trade error for dimension along the growth curve, as at 10o:
  - D_res > 1e-4: ×1.7–3.7 the error for 14–38 % of the dimension at 1e7;
  - D_2state: ×3–8 the error.
- **D_res is again the better gate.** At comparable dimension D_2state is worse: at 2.50 Å, D_2state > 1e-6 gives 11.1 mHa at 79k
  determinants against D_res > 1e-4's 6.3 mHa at 86k.
  - The median capture fraction f (how much of the support's residual the fixed UCSF captures) is 0.013 at 2.50 Å in round 2, as
    at 10o (0.01).
  - So D_2state undercounts sectors whose single spin coupling fits psi_0's residual poorly.

**2. Does the selection still carry the gain (`uniform_sectors` ≈ exact PT)? At 1.10 and 1.50 Å mostly yes at 1e7, less below it; at
2.50 Å no.**
- Under the strict selections (D_res > 1e-4, both D_2state) at 1.10 and 1.50 Å, uniform shots match exact PT within 0–5 % from 1e6
  on, as at 10o.
- Under the broad selections (D_res > 1e-6 and 1e-8), exact PT is ×1.10–1.36 better at 1e5–1e6 and equal at 1e7 (0.98–1.10). At
  10o the same control was within 0.97–1.12 at 1e6–1e7 over three replicates (pilot §4, §6). With ~1,000 admitted states the allocation has work to do until the
  budget saturates them.
- The selection alone is still most of the gain. Under D_res > 1e-6, uniform shots beat non-adaptive uniform over all states
  ×8.6 / 8.8 / 4.2 (1.10 Å) and ×7.5 / 4.6 / 2.5 (1.50 Å).
- At 2.50 Å exact PT wins inside every selection: ×1.1–2.0, ×1.35–1.64 under D_res > 1e-6. There, uniform over the admitted states is
  no better than non-adaptive uniform over all states (×1.0–1.2). The {0, 2, 4} seed puts 279 states in round 1, so the selection is
  broad. This is the same as the 10o finding (×1.4–1.6).

**3. Does any arm bring 2.50 Å to chemical accuracy? No, not even at 1e8 (2.69 mHa, §6).**
- The best at 1e7 is 3.51 mHa: D_res > 1e-8, R = 9 (timing call). Growth is 3.67 and no growth 3.58 at R = 3. No admission arm
  beats no growth there.
- At 1.10 Å, chemical accuracy is reached from 1e6 (D_res ≤ 1e-6: 1.09 mHa) and at 1.50 Å at 1e7 (1.44 mHa), as with growth.
- D_res > 1e-4 and both D_2state thresholds never reach it at ≤ 1e7.

## 4. Against the two earlier 14o policies, at equal shots and at equal dimension

The earlier policies are the 14o growth study's arms, on the same space and seeds (replicate 1, R = 3, exact PT):
- **fixed set:** all sectors from round 1, exact PT allocating the shots;
- **timetable growth:** seniority sectors opened on a schedule (step 4) from the same seed.

**At equal shots, admission beats neither.** At 1e7: fixed set 0.54 / 1.09 / 3.58 mHa, growth 0.57 / 1.41 / 3.67, D_res > 1e-6
0.60 / 1.44 / 3.69. Every admission arm equals growth or is worse, and neither restriction beats the fixed set per shot.

**At equal dimension, D_res > 1e-6 is the most compact.** Each competitor's error-vs-dimension curve (its three budgets) is
interpolated log-log at the admission point's dimension. Ratio admission / competitor (below 1, admission is better):

| D_res > 1e-6 against | 1e6: 1.10 / 1.50 / 2.50 Å | 1e7: 1.10 / 1.50 / 2.50 Å |
|---|---|---|
| timetable growth | 0.75 / 0.89 / 0.94 | 0.79 / 0.90 / 0.86 |
| fixed set | outside its range | 0.34 / 0.46 / 0.60 |

- Other arms against growth, where the dimensions overlap:
  - D_res > 1e-8: 0.98–1.00;
  - D_res > 1e-4 at 2.50 Å, 1e7: 0.77;
  - D_2state > 1e-6 at 1e7: 0.94 / 1.25 / 1.29.
- **Caveat:** at the same dimension the competitor runs at fewer shots (between 1e6 and 1e7). So admission buys a smaller matrix for a
  given error, not fewer shots.
- The 10–20 % margin over growth is within the 10o replicate spread. The ×1.7–3 over the fixed set is not.

The window 0-9 study (`N2_14o_sweep_sector_growth`: CSF window 0-9, seniority ≤ 6) cannot rank policies. Every arm sits on the window
floor (24.0 / 37.6 / 40.9 mHa at 1e7, fixed set, growth and `uniform_sectors` alike).

## 5. The two admission scores at 14o

The two scores are computed from the same residual r(d) = <d|H|psi_0>, but measure different things.

- **D_res = ||r||²** on the UCSF's determinants. It is the squared size of what psi_0 leaves unexplained there: half the steepest
  first-order energy slope any state on those determinants could give. It does not depend on the UCSF's own coefficients.
- **D_2state** is the energy drop from adding the fixed UCSF as one configuration (≈ v² / (<U|H|U> − E_0), v = <U|H|psi_0>). It
  depends on how well that single spin coupling, with its EN-CSF angles, matches the residual. The capture fraction f = v² / ||r||²
  measures that match.

Round-2 and round-3 candidates of the D_res > 1e-6 runs at 1e7 (both scores are recorded for every candidate):

| geometry, round | candidates | Spearman(D_res, D_2state) | median f | of those with D_res > 1e-6: D_2state > 1e-6 / > 1e-5 |
|---|---|---|---|---|
| 1.10 Å, round 2 | 268 | 0.94 | 0.19 | 126 / 92 of 198 |
| 1.10 Å, round 3 | 1,233 | 0.80 | 0.05 | 101 / 8 of 635 |
| 1.50 Å, round 2 | 277 | 0.92 | 0.11 | 144 / 106 of 224 |
| 1.50 Å, round 3 | 1,319 | 0.75 | 0.02 | 126 / 24 of 822 |
| 2.50 Å, round 2 | 1,341 | 0.70 | 0.013 | 187 / 48 of 864 |
| 2.50 Å, round 3 | 477 | 0.49 | 0.010 | 0 / 0 of 170 |

**What the table shows:**
- At 10o the scores ranked candidates alike (Spearman 0.91–0.99). At 14o they diverge for the higher-seniority candidates that enter
  in round 3 and at 2.50 Å.
- One fixed spin coupling captures 1–5 % of those sectors' residual. So D_2state scores them low, and it rejects most sectors that
  D_res admits: at 1.10 Å in round 3, 8 of 635.
- That is why D_2state gives ×3–8 growth's error, and is worse than D_res > 1e-4 at equal dimension.

**What the thresholds do (1e7, against growth):**
- **D_res > 1e-8** admits nearly everything growth funds: 1,264 / 1,420 / 1,601 states. It is growth.
- **D_res > 1e-6** drops the ~300–500 states with almost no residual on psi_0, which exact PT still funds a little: ×1.01–1.05 the
  error at ×0.73–0.87 the dimension. This is the best trade.
- **D_res > 1e-4** keeps 136 / 222 / 480 states. Its dimension is ×0.14–0.38 of growth's, its error ×1.7–3.7, and it reaches chemical
  accuracy nowhere.
- **D_2state > 1e-6 and 1e-5** keep 113–483 states. Their error is ×3–8, and worse than D_res at the same dimension.

**If admission is kept:** D_res between 1e-6 and 1e-5 is the range to test. D_2state would need a UCSF whose spin coupling fits
psi_0's residual, or a sum over a sector's couplings, before it can rank higher-seniority sectors.

## 6. Three replicates and 1e8 (2026-10-16)

The remaining arms:
- **D_res > 1e-6** (headline): 1e5–1e8 shots;
- **D_2state > 1e-6**: 1e5–1e7.

Both use 3 replicates, exact PT and `uniform_sectors`, R = 3, and the same seeds as the growth study's replicates 1–3. The growth and
fixed-set runs on this machine are replicate 1 only, so §2–§4 stay one paired draw. This section adds the replicate spread.

**Error (mHa), geometric mean over 3 replicates [lowest, highest], exact PT; dimension in thousands of determinants:**

| arm | shots | 1.10 Å | 1.50 Å | 2.50 Å |
|---|---|---|---|---|
| D_res > 1e-6 | 1e5 | 2.42 [2.36, 2.50] / 24k | 4.50 [4.27, 4.88] / 35k | 9.56 [9.20, 9.88] / 61k |
| | 1e6 | 1.08 [1.05, 1.11] / 44k | 2.16 [2.12, 2.19] / 68k | 6.55 [6.55, 6.55] / 119k |
| | 1e7 | 0.590 [0.583, 0.595] / 89k | 1.35 [1.23, 1.44] / 125k | 3.73 [3.65, 3.85] / 197k |
| | **1e8** | **0.441 [0.439, 0.444] / 162k** | **1.02 [0.89, 1.17] / 207k** | **2.69 [2.61, 2.80] / 311k** |
| D_2state > 1e-6 | 1e5 | 3.48 [3.42, 3.54] / 7k | 6.97 [6.73, 7.15] / 11k | 15.7 [15.3, 16.1] / 24k |
| | 1e6 | 2.28 [2.26, 2.32] / 15k | 5.13 [5.13, 5.14] / 22k | 13.2 [13.2, 13.3] / 43k |
| | 1e7 | 1.90 [1.87, 1.92] / 31k | 4.77 [4.67, 4.85] / 40k | 11.2 [11.1, 11.3] / 79k |

**Chemical accuracy (1.6 mHa), in all three replicates:**
- 1.10 Å from 1e6 (D_res > 1e-6);
- 1.50 Å from 1e7 (D_res > 1e-6);
- **not at 2.50 Å even at 1e8: 2.61–2.80 mHa.** The earlier extrapolation (2.0–2.1) was optimistic. The error falls ×0.68 and ×0.57
  per decade up to 1e7, then only ×0.72 from 1e7 to 1e8.
- 1.10 Å flattens too (×0.75 from 1e7 to 1e8, at 0.44 mHa). The CSF-span screen's floor is 0.045 mHa there.
- D_2state > 1e-6 never reaches it.

**Paired folds over 3 replicates**: geometric mean [95 % t-interval]. Above 1, the reference (exact PT, or D_res) is better.

| contrast | shots | 1.10 Å | 1.50 Å | 2.50 Å |
|---|---|---|---|---|
| `uniform_sectors` / exact PT under D_res > 1e-6 | 1e5 | 1.12 [0.99, 1.27] | 1.25 [1.06, 1.48] | 1.25 [0.82, 1.93]* |
| | 1e6 | 1.20 [1.05, 1.38] | 1.23 [1.10, 1.36] | 1.32 [1.22, 1.43] |
| | 1e7 | 1.03 [0.98, 1.08] | 1.03 [0.84, 1.26] | 1.57 [1.38, 1.78] |
| | 1e8 | 0.97 [0.97, 0.98] | 1.08 [0.76, 1.55] | 1.34 [1.19, 1.51] |
| `uniform_sectors` / exact PT under D_2state > 1e-6 | 1e5 | 1.06 [1.02, 1.09] | 1.12 [0.99, 1.27] | 1.25 [0.63, 2.49]* |
| | 1e6 | 1.07 [1.01, 1.13] | 1.03 [1.00, 1.06] | 1.10 [1.06, 1.14] |
| | 1e7 | 1.00 [0.99, 1.01] | 1.01 [0.95, 1.08] | 1.14 [1.07, 1.21] |
| D_2state > 1e-6 / D_res > 1e-6 (exact PT) | 1e5 | 1.43 [1.33, 1.55] | 1.55 [1.34, 1.79] | 1.64 [1.58, 1.70] |
| | 1e6 | 2.10 [2.01, 2.21] | 2.38 [2.28, 2.49] | 2.02 [1.98, 2.06] |
| | 1e7 | 3.22 [3.18, 3.27] | 3.53 [3.01, 4.14] | 3.00 [2.87, 3.14] |

\* At 2.50 Å, 1e5 these include quintet finals (<S²> = 6) in the `uniform_sectors` runs.

**What three replicates add:**
- **The replicate spread is small:** 1–15 % between lowest and highest at every cell. So the replicate-1 contrasts against growth
  and the fixed set (§2–§4: ×1.01–1.05 per shot, ×0.79–0.90 at equal dimension) are probably real, though they are not
  replicated here.
- **Allocation, under the headline selection:**
  - At 1.10 and 1.50 Å, exact PT beats uniform shots ×1.1–1.25 at 1e5–1e6. From 1e7 on the two are equal: 0.97–1.08, and the
    intervals include 1. This is the 10o finding moved to higher budgets.
  - At 2.50 Å exact PT wins ×1.3–1.6 at every budget from 1e6 to 1e8.
- **D_2state is ×1.4–3.5 worse than D_res** at the same threshold and budget, with tight intervals. The gap grows with shots, because
  D_2state's selection is small (7k–79k determinants) and saturates.
- **1e8 cost:** sampling plus post-processing took ~72 min for an exact-PT cell at 2.50 Å. The largest process footprint was 9.6 GB
  (13.9 GB in total at 2–5 processes), and free memory stayed ≥ 42 %.

## 7. Baselines

- **UCJ-SQD** (reps 3, split spins on, unrotated). The headline (D_res > 1e-6) is ×10 / 19 / 33 lower in error at 1.10 Å
  (1e5 / 1e6 / 1e7), ×9 / 15 / 19 at 1.50 Å and ×4.8 / 4.3 / 4.4 at 2.50 Å. It uses ×1.5–5 the dimension.
- **HCI** (HF seed) reaches chemical accuracy at 12,690 / 20,195 / 32,906 determinants (ε = 3e-4). Admission needs ~43,000 (1.10 Å,
  1e6) and ~125,000 (1.50 Å, 1e7) determinants, and does not reach it at 2.50 Å. At matched dimension HCI is about an order of
  magnitude lower in error, as at 10o.

## 8. What did not run, and caveats

- **One replicate against growth and the fixed set.** Those runs are replicate 1 only on this machine, so §2–§4 are one paired draw.
  The admission arms' own replicate spread is 1–15 % (§6).
- **R = 9 only for the timing call** (2.50 Å, D_res > 1e-8, exact PT): 9.70 / 6.27 / 3.51 mHa against 9.87 / 6.53 / 3.67 at R = 3
  (×0.96–0.98). The `rounds` ablation has no other pairs.
- **The growth study's Trillium data is not on this machine.**
  - The main folder's growth-study directories hold only the local replicate 1 at R = 3 (exact PT; non-adaptive uniform for no
    growth).
  - So `uniform_sectors` under growth, R = 9, replicates 2–3, Good-Turing and 1e8 are not in this report.
  - The handoff (B2) places them in those directories; they are not there.
- **With R = 3, admission from {0} has two scoring rounds.** Round 2 sees only patterns connected to the seniority-0 psi_0 (268 / 277
  candidates at 1.10 / 1.50 Å, seniority ≤ 4). Seniority 6 and 8 can enter only in round 3.
- **D_res is restricted to the UCSF's determinants**, not the whole sector (a deferred review Medium).
- **Spin of the intermediate psi_0 is not recorded.** `enforce_spin_symmetry` is off and there is no enrichment between rounds, so
  each round's bag is not closed under S² and its lowest state need not be a singlet.
  - Only the final <S²> (after enrichment) is recorded. It is 0 for every exact-PT run and 6 for four uniform-allocation runs at
    2.50 Å, 1e5 (§2).
  - A non-singlet psi_0 does not stop admission. It stalls only if psi_0 is an exact eigenstate of the full H, as in the Fe2S2 S = 5
    trap. Otherwise residuals stay nonzero and candidates are scored against the wrong spin state:
    - D_res is blind to spin;
    - D_2state sees only psi_0's singlet part, since the UCSFs are singlets and H conserves S;
    - exact PT funds determinants that couple to the contaminant.
  - Checking would take a rerun with `--export_per_round_reference_states` (branch `candidate-proposals`), which saves each round's
    psi_0 with its <S²>.
  - **Measured effect (2026-10-16): small.** The comparison is against the candidate-proposals branch's reference runs, which use
    singlet targeting with enrichment between rounds. They use the same seeds and arm: D_res > 1e-4, 1e6 shots, R = 3, exact PT,
    no rotation. The figures are an upper bound on the spin effect, since those runs also diagonalize larger, spin-closed bags.
    - **Round 2 at 1.10 and 1.50 Å is bit-identical.** The round-1 bag is seniority 0 (closed shells), so psi_0 is an exact singlet.
    - **Later rounds, and 2.50 Å:**
      - D_res moves ×1.04–1.06 at the median and ×1.3–2.1 at the 90th percentile;
      - D_2state moves ×1.06–1.16 at the median and ×2.3–3.7 at the 90th percentile;
      - 0–7 admit decisions flip per round, out of 268–1,408 candidates.
    - **Admitted sets:** 136 = 136, 225 vs 221 (221 shared), 480 vs 483 (478 shared), at most ~1.5 % apart.
    - **Final energies:** within 0.25 mHa, against errors of 2.5 / 4.3 / 8.8 mHa.
    - So spin contamination of the intermediate psi_0 does not change the trends. The four quintet finals (uniform allocation, 2.50 Å,
      1e5) are the real spin failures: flag or drop them.

## 9. Run record: memory, the reboot and the residual fix

- **Timing call** (2.50 Å, D_res > 1e-8, exact PT, R = 3 and 9): 3 h 51 min.
  - Sampling took 211 min. R = 3 cells took ≤ 49 min; R = 9 at 1e6 and 1e7 took ~3.5 h each on one core.
  - Post-processing took 20 min.
  - <U|H|U> for 2.50 Å took ~2 min and is cached in the cloned UCSF entry.
- **First launch** (10:52, three parallel chains, 24 `main.py`) rebooted the laptop at 10:57.
  - The cause was memory: jetsam event 10:54, then a kernel panic.
  - Each process's real footprint (top MEM, including compressed pages) reached 6–16 GB. `ps` RSS showed ~2.6 GB.
- **Relaunched at 4 processes** (owner). Stopped at 12:15 (owner) after another agent found the cause.
  - `ucsf_support_residuals` put the candidate supports first in the PyCI operator. It built the support × support block (≈700k ×
    700k at 2.50 Å) and then kept only the bag columns.
  - The fix (36785f52, other agent) puts the smaller of bag and supports on the rows.
- **Verification.** The 1.10 Å D_res > 1e-6 1e5 cell rerun on 36785f52 is byte-identical in all five output files (scores, admitted
  states, samples, allocation, UCSF states). It took 36 s with a 1.5 GB peak, so the data finished before the stop was kept.
- **Replicates 2–3 and 1e8** (2026-10-16, 02:40–09:00):
  - phase 1 ran 1e5–1e7 at 5 processes from a copy of the study (`logs/study_phase1_replicates2-3_1e5-1e7.toml`);
  - phase 2 ran 1e8 and the 2.50 Å D_res > 1e-6 cells at 2 processes, from the study;
  - a memory guard would pause the youngest `main.py` below 15 % free; it never had to;
  - all 76 calls exited 0;
  - the 2.50 Å D_res > 1e-6 experiment was skipped in phase 1, because the 1e8 probe held its sweep lock, and phase 2 ran it;
  - the chain logs' own `exit` lines always print 0 (a `$?` bug in the launcher); sqdlab's per-call lines are the record.
- **After the fix** (19:14–23:50, 4 processes) every call exited 0. Memory stayed comfortable:
  - free memory never below 38 %;
  - the largest single footprint was 6.1 GB, and all processes together at most 10.7 GB;
  - swap peaked at 4.1 GB.
  - Logs are in `experiments/N2_14o_sweep_sector_admission/logs/` (`chain.log`, `memory_footprint.log`).
- 36785f52 also adds `--enforce_spin_symmetry` (off here) and intruder counts for EN-CSF angles (diagnostics only).

## 10. Open decisions (owner)

1. **Fetch the growth study's Trillium data** into the main folder: R = 9, replicates 2–3, `uniform_sectors` under growth and 1e8.
   Then §2–§4 become three-replicate contrasts, and 1e8 admission gets its growth and fixed-set pairs.
2. **2.50 Å.** Not at chemical accuracy at 1e8, and the error curve flattens. Remaining levers:
   - R = 9 (×0.96 at 1e7 in the timing call);
   - 1e9 (several hours per cell);
   - a better orbital frame (open issue #6, orbital rotation objective).
3. **Merge** `sector-admission` into `main`.
   - `main` has 2 commits the branch lacks (a6760542, a6198f6e). They don't conflict.
   - `candidate-proposals` branched at 36785f52, so it merges after this one.
   - 034c981e is a wrong-scope study commit, superseded a minute later by 4c772ef1. It can be squashed at merge time.
4. **Then reorganize `experiments/`**, updating the study `dir` paths in the same commit.
5. **Singlet targeting** (`--enforce_spin_symmetry`): off here. Its measured effect on admission is small (§8). If adopted, it is a
   new arm, not a change to these runs.

## 11. Data and regeneration

Data is on disk in the worktree, not committed:
- `experiments/N2_14o_sweep_sector_admission/` (9 experiments + the timing call; `ucsf_cache` is an APFS clone of the growth study's,
  with `ucsf_diagonal_energies.npy` added);
- the growth study's directories and UCJ, symlinked from the main folder.

```
python -m sqdlab.sweep studies/n2_14o_window0-13_sector_admission.toml <experiment>   # one experiment at a time
python -m sqdlab.report studies/n2_14o_window0-13_sector_admission.toml --compile-tex
```

The launchers actually used are in `experiments/N2_14o_sweep_sector_admission/logs/`:
- `run_replicate1_rounds3_after_residual_fix.sh` (replicate 1, at most 4 `main.py`);
- `run_replicates2-3_and_1e8.sh` (two phases), with `memory_guard.sh`.

Memory on a 24 GB laptop at 14o, as measured:
- since the residual fix, 5 processes at 1e5–1e7 or 2 at 1e8 are safe (≤ 9.6 GB each);
- before it, 24 processes ran the machine out of memory.

Figures:
- `benchmark/error_vs_{shots,dimension}_{headline,variants}`;
- `ablations/` (admission vs growth for each score, allocation within selection, exact PT vs uniform, growth vs all states, rounds);
- `diagnostics/error_vs_funded_ucsf_states`, `diagnostics/sector_{new_dets,shots}_round_rounds{3,9}`.

In the residual-norm ablation the growth curve lies under D_res > 1e-8. The R = 9 panel reuses growth's colour; this is the known
short palette.
