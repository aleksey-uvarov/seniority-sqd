# Sector admission on N2 (10e,14o), window 0-13: results report, 2026-10-15/16

Status: done; awaiting the owner. Branch `sector-admission` (worktree `../seniority-sqd-sector-admission`, removed 2026-10-21), merged into `main` 2026-10-21 (`6492103e`).
- Study: `studies/old_adhoc_and_neg/n2_14o_window0-13_sector_admission.toml`.
- Report: `results/n2_14o/window0-13_sector_admission/` (README index, `figures/all_figures.pdf`, `tables/all_tables.pdf`, `csv/`).
- Pilot at 10o: `docs/unsolved/2026-10-14_sector_admission_pilot.md`.

## Summary

- **Sector admission** chooses each round's sampled states from the previous round's SQD ground state psi_0, by a score and a
  threshold. It was run on N2 cc-pVDZ (10e,14o), CSF window 0-13, seniority ≤ 8. It is paired with the earlier 14o growth study
  (same states, seeds and knobs).
- **The residual-norm score at 1e-6 Ha² is the best setting.**
  - At equal shots it matches timetable growth (×1.01–1.05 the error at 1e7).
  - At equal dimension it is 10–20 % below growth and 1.7–3× below the fixed set of all sectors.
  - It never beats the fixed set per shot.
- **Chemical accuracy (1.6 mHa) holds in all three replicates** at 1.10 Å from 1e6 shots and at 1.50 Å from 1e7.
- **2.50 Å never reaches chemical accuracy:** 2.69 mHa at 1e8. There the curve flattens mainly because the fixed-reference EN-CSF
  angles give important determinants zero sampling probability. About 77 % of the missing FCI weight at 1e8 is unreachable by
  sampling (§6). Solving the angles comes first (owner, 2026-10-18).
- **The two-state energy lowering is a poor gate at 14o.** It is ×1.4–3.5 worse than the residual norm at the same threshold: one
  fixed spin coupling per sector captures only 1–5 % of a high-seniority sector's residual.
- **Shot allocation matters less than selection.** Inside the selected states, exact PT beats uniform shots ×1.1–1.25 at 1e5–1e6
  at 1.10 and 1.50 Å, and equals them from 1e7. At 2.50 Å exact PT wins ×1.3–1.6 at every budget.
- **Three limitations bound these results (§2):**
  - the EN-CSF angles come from a fixed closed-shell reference; this is the main one;
  - no spin symmetry is enforced;
  - the negative-PT-score problem under enforced symmetry is not fixed, though it was measured nearly empty offline.

## 1. What was run

**Method.** Each round, sector admission:
1. **Proposes candidates:** the cached UCSFs not yet admitted.
   - A UCSF is one fixed spin coupling per open-shell pattern, with EN-CSF angles, after the CSF-span screen at 1e-12. That leaves
     1,432 / 1,544 / 1,620 states at 1.10 / 1.50 / 2.50 Å.
   - A candidate is scored only if its open-shell pattern is within 4 orbitals of the pattern of some psi_0 determinant with
     |c| ≥ 1e-13. This is the Slater–Condon condition: a double excitation changes the open/closed status of at most 4 orbitals.
     The test is per pattern, so it can pass a state none of whose determinants actually couples to psi_0. Such a state scores 0.
2. **Scores each candidate** from the residual r(d) = <d|H|psi_0> on its own determinants:
   - **D_res = Σ r²** (Ha²): how much of psi_0's residual lands on those determinants, whatever the UCSF's coefficients;
   - **D_2state** (Ha): the energy drop from diagonalizing H in span{psi_0, U}, ≈ v²/(<U|H|U> − E_0) with v = <U|H|psi_0>. It
     depends on how well the fixed spin coupling matches the residual. The capture fraction f = v²/||r||² measures that match.
3. **Admits** candidates above the threshold. Admitted states stay.
4. **Allocates the round's shots** among the admitted states:
   - by exact PT without amplitude access;
   - or, as a control, uniformly (`uniform_sectors`).

Round 1 admits the seed whole: {0} at 1.10 and 1.50 Å, the whole sectors {0, 2, 4} at 2.50 Å. `sector_step = 8` opens every
seniority from round 2, so admission alone decides. With R = 3 rounds there are two admission rounds.
- From {0}, round 2 can reach only seniority ≤ 4 patterns (268 / 277 candidates at 1.10 / 1.50 Å).
- Seniority 6 and 8 enter in round 3.

**Fixed settings**, the same as the 14o growth study's:
- EN-CSF angles, `theta_ref_seniority = 0`, sidecar orbital energies;
- W = 1, no enrichment between rounds, enrichment before the final solve;
- final analytical orbital rotation (20 macro-iterations);
- R = 3.

**Arms:**

| admission score and threshold | replicates | shots |
|---|---|---|
| D_res > 1e-6 Ha² (headline) | 3 | 1e5–1e8 |
| D_2state > 1e-6 Ha | 3 | 1e5–1e7 |
| D_res > 1e-4 Ha², D_2state > 1e-5 Ha | 1 (dropped after replicate 1, owner) | 1e5–1e7 |
| D_res > 1e-8 Ha², 1.10 and 1.50 Å only | 1 (dropped: it equals growth) | 1e5–1e7 |

Each arm runs with exact PT and with `uniform_sectors`. At 2.50 Å, D_res > 1e-8 was run once, before replicate 1, to measure what one
sweep call costs: the **timing call** (exact PT only, R = 3 and 9, replicate 1). It is the study's only R = 9 data. D_res > 1e-8 is
not in the report folder (owner, 2026-10-16); its numbers are in this note.

**Comparisons**, read only from the 14o growth study (`studies/old_adhoc_and_neg/n2_14o_window0-13_growth.toml`):
- the **fixed set:** all sectors from round 1, exact PT, plus non-adaptive uniform over every state;
- **timetable growth:** sectors opened on a schedule, step 4, from the same seed, exact PT.

On this machine those runs are replicate 1 at R = 3 only. Their R = 9, replicate 2–3, `uniform_sectors` and 1e8 runs are on
Trillium.

**Baselines:** UCJ-SQD (window 0-9 study's runs, reps 3, split spins on, unrotated) and HCI (HF seed).

**Pairing.** `seed_salt = "n2_14o_window0-13_growth"`, so replicate k draws the growth study's replicate-k random numbers. Checked:
the seeds match, and at 2.50 Å D_res > 1e-8 reproduces growth's energies exactly at all three budgets.

## 2. Limitations

1. **Spin symmetry is not enforced** (`--enforce_spin_symmetry` off, no enrichment between rounds).
   - Each round's determinant set is not closed under S², so the intermediate psi_0 can be spin-contaminated.
   - Every score and every exact-PT allocation is computed against that psi_0. Spin contamination is possible and was not monitored:
     only the final <S²>, after enrichment, is recorded.
   - **Final <S²>:** 0 for every exact-PT run. **Four final energies are quintets** (<S²> = 6), all at 2.50 Å, 1e5, with uniform
     allocation:
     - `uniform_sectors` under D_res > 1e-6, D_res > 1e-4 and D_2state > 1e-6;
     - the growth study's non-adaptive uniform.

     They are kept in the figures and flagged in the tables below.
   - **A non-singlet psi_0 does not stop admission.** It stalls only if psi_0 is an exact eigenstate of the full H (the Fe2S2 S = 5
     trap). Otherwise candidates are scored against the wrong spin state:
     - D_res is blind to spin;
     - D_2state sees only psi_0's singlet part, since the UCSFs are singlets and H conserves S;
     - exact PT funds determinants that couple to the contaminant.
   - **Measured effect: small.** The comparison is with the singlet-targeted reference runs on branch `candidate-proposals`: same
     seeds, D_res > 1e-4, 1e6 shots, R = 3, exact PT, no rotation. Those runs also enrich between rounds, so these figures are an
     upper bound on the spin effect.
     - Round 2 at 1.10 and 1.50 Å is bit-identical. The round-1 set is seniority 0, closed shells, so psi_0 is an exact singlet.
     - In later rounds and at 2.50 Å, D_res moves ×1.04–1.06 at the median (×1.3–2.1 at the 90th percentile). D_2state moves
       ×1.06–1.16 (×2.3–3.7).
     - 0–7 admit decisions flip per round, out of 268–1,408 candidates.
     - The admitted sets differ by at most ~1.5 % (136 = 136; 225 vs 221; 480 vs 483). Final energies agree within 0.25 mHa, against
       errors of 2.5–8.8 mHa.
2. **The negative PT scores under enforced spin symmetry are not fixed**, which is one reason enforcement was left off.
   - With singlet targeting, psi_0 can be an excited root of the determinant set. Then h_dd − E_0 < 0 for some determinants (an
     M_s = 0 open-shell determinant lies about an exchange integral below its singlet).
   - The Epstein–Nesbet denominators then go negative. The exact-PT scorer skips such determinants: it scores them 0, exactly where
     they would lower the energy most. The deflated scorers clamp them at 0.
   - The denominator policy under targeting is undecided (bug ledger O-22; `docs/unsolved/spin_targeting_and_spin_traps.md`).
   - In these unconstrained runs E_0 is the set's lowest root. Out-of-set intruders with h_dd < E_0 are still possible, and they are
     skipped the same way.
   - **Measured nearly empty (blockers audit, 2026-10-16, offline, another session):**
     - N2 10o 2.50 Å: 15 final bags, 12 of them with a non-singlet lowest root. No determinant, in or out of the bag, has h_dd below
       the singlet E_0. Spin-projected denominators give the same state ranking (Spearman 1.000).
     - Fe2S2: only 2 in-bag determinants, which matter to the deflated scorers only.
     - So for exact PT and D_res it is probably not a blocker. It is not measured at 14o.
   - A fix exists (2026-10-16 to 18, committed `8b0a618b`): `en_config`, a two-state EN per
     configuration (≥ 0 by construction), and `residual_norm` (the gradient). With targeting on at 14o (window 0-13,
     D_res > 1e-6, 1.10 and 1.50 Å, R = 3 and 9, one replicate), exact PT's guard dropped 0 candidates and en_config found 0
     configurations below E0. The three scorers agree within 3% (`experiments/spin_targeted_allocation_scorers_2026-10-16/README.md`).
3. **The EN-CSF angles are not recomputed as the reference improves.**
   - Each UCSF's pair angles are first-order (Epstein–Nesbet) coefficients relative to one fixed reference, `theta_ref_seniority = 0`:
     the lowest-diagonal-energy seniority-0 CSF, a single closed-shell determinant.
   - They are computed once per geometry, cached with the UCSFs, and used in every round. They are never recomputed from the round's
     psi_0.
   - At 2.50 Å the closed-shell reference is a poor zeroth-order state, and the angles are poor there. They affect three things:
     - which determinants each UCSF can sample at all: a row whose angle is discarded (θ = 0) gives its determinants zero sampling
       probability;
     - D_2state, through the fixed UCSF coefficients. The median capture fraction there is 0.01;
     - **the flattening at 2.50 Å (§6).** This is the main limitation of the study.
   - Many direct angles at 2.50 Å come from noise-level couplings: 24 of 58 have |c| < 1e-6 from the HF reference. These are
     seniority-2 single excitations that Brillouin's theorem sets to zero (bug ledger O-23, branch numbering).
   - **Addressed 2026-10-19 (branch `psi0-referenced-angles`):** angles referenced to the previous round's psi_0 and capped at π/4
     remove the unreachable floor and cut the 1e8 error ×0.51 / ×0.43 / ×0.65 (1.10 / 1.50 / 2.50 Å; 2.50 Å: 2.89 → 1.87 mHa
     against a seed-{0} control; not spin-targeted). The spin-targeted rerun (2026-10-20, to 1e7) attributes most of the gain before the
     final orbital rotation to the π/4 cap at 1.10 / 1.50 Å and to the new reference at 2.50 Å; after the 20-step rotation 2.50 Å
     shows no gain at 1e7 (×1.03). `docs/unsolved/2026-10-18_psi0_referenced_angles.md`.
   - D_res itself does not use the UCSF coefficients, but the sampling it steers does.
4. **The comparisons with growth and the fixed set are one paired draw** (replicate 1), up to 1e7. The admission arms' own replicate
   spread is 1–15 % (§5), so those contrasts are probably real, but they are not replicated.
5. **D_res is restricted to the UCSF's determinants**, not the whole sector (a deferred review Medium).
6. **Open engineering items that could touch these runs** (bug ledger, branch numbering; none seen in the data):
   - **O-24:** a warm-started round solve can stay in the previous ground state's spatial symmetry. No round summary here shows its
     signature.
   - **O-27:** the cached <U|H|U> file is checked by length only, so a stale cache could feed D_2state wrong diagonal energies. Our
     cache was cloned from the growth study and its energies computed once by this code, so this is unlikely here.

## 3. Results at 1e7 shots (replicate 1)

Error in mHa / diagonalized dimension (determinants), after the analytical rotation, exact PT unless stated. These are paired with
the growth study's replicate 1.

| arm | 1.10 Å | 1.50 Å | 2.50 Å |
|---|---|---|---|
| fixed set (all 1,432 / 1,544 / 1,620 states) | 0.537 / 194,224 | 1.092 / 255,798 | 3.583 / 285,802 |
| non-adaptive uniform, all states | 2.63 / 243,725 | 3.51 / 291,742 | 7.37 / 329,927 |
| timetable growth, step 4 | 0.569 / 121,932 | 1.410 / 152,405 | 3.668 / 225,980 |
| D_res > 1e-8 | 0.570 / 119,212 | 1.410 / 152,125 | = growth |
| **D_res > 1e-6** | 0.595 / 88,884 | 1.439 / 124,981 | 3.687 / 196,740 |
| D_res > 1e-4 | 2.105 / 16,953 | 3.720 / 32,461 | 6.323 / 85,826 |
| D_2state > 1e-6 | 1.915 / 31,159 | 4.851 / 39,853 | 11.13 / 78,838 |
| D_2state > 1e-5 | 4.092 / 13,877 | 10.84 / 20,783 | 15.82 / 55,726 |
| UCJ-SQD (geometric mean, 5 replicates) | 19.6 / 61,104 | 27.3 / 65,846 | 16.3 / 120,557 |

**Admitted states at 1e7, exact PT, end of round 3.** For growth, the count is the states funded in round 3.

| arm | 1.10 Å | 1.50 Å | 2.50 Å |
|---|---|---|---|
| growth (funded) | 1,310 | 1,421 | 1,607 |
| D_res > 1e-8 | 1,264 | 1,420 | 1,601 |
| D_res > 1e-6 | 834 | 1,047 | 1,313 |
| D_res > 1e-4 | 136 | 222 | 480 |
| D_2state > 1e-6 | 241 | 280 | 483 |
| D_2state > 1e-5 | 113 | 141 | 334 |

**Against growth at equal shots**, same seed: error ratio / dimension ratio at 1e5, 1e6 and 1e7.

| arm | 1.10 Å | 1.50 Å | 2.50 Å |
|---|---|---|---|
| D_res > 1e-8 | 1.00 1.00 1.00 / 1.00 1.00 0.98 | 1.00 1.00 1.00 / 1.00 1.00 1.00 | identical |
| D_res > 1e-6 | 1.00 1.02 1.05 / 0.91 0.73 0.73 | 1.00 1.01 1.02 / 0.99 0.85 0.82 | 1.00 1.00 1.01 / 0.99 0.88 0.87 |
| D_res > 1e-4 | 1.53 2.33 3.70 / 0.13 0.14 0.14 | 1.42 2.00 2.64 / 0.25 0.23 0.21 | 1.25 1.35 1.72 / 0.42 0.35 0.38 |
| D_2state > 1e-6 | 1.45 2.11 3.36 / 0.27 0.25 0.26 | 1.65 2.41 3.44 / 0.31 0.28 0.26 | 1.63 2.04 3.03 / 0.39 0.32 0.35 |
| D_2state > 1e-5 | 2.35 4.11 7.19 / 0.11 0.12 0.11 | 2.94 5.20 7.69 / 0.16 0.15 0.14 | 2.05 2.72 4.31 / 0.28 0.23 0.25 |

**At equal dimension.** I interpolated each competitor's error-vs-dimension curve log-log at the admission point. Ratio admission /
competitor; below 1, admission is better:

| D_res > 1e-6 against | 1e6: 1.10 / 1.50 / 2.50 Å | 1e7: 1.10 / 1.50 / 2.50 Å |
|---|---|---|
| timetable growth | 0.75 / 0.89 / 0.94 | 0.79 / 0.90 / 0.86 |
| fixed set | outside its range | 0.34 / 0.46 / 0.60 |

Other arms against growth, where the dimensions overlap:
- D_res > 1e-8: 0.98–1.00;
- D_res > 1e-4 at 2.50 Å, 1e7: 0.77;
- D_2state > 1e-6 at 1e7: 0.94 / 1.25 / 1.29.

At the same dimension the competitor runs at fewer shots, so admission buys a smaller matrix for a given error, not fewer shots.

**What this shows:**
- **D_res > 1e-8 is growth.** Exact PT already gives almost no shots to the states it would reject.
- **D_res > 1e-6 drops the 300–500 states with almost no residual on psi_0**, at almost no cost. At 10o this threshold equalled
  growth exactly; with 14 orbitals it does not.
- **Stricter thresholds trade error for dimension along the growth curve.**
- **Per shot, the fixed set is still best:** at 1.50 Å growth and admission are ~30 % worse at 1e7.

## 4. The two scores and the thresholds

Round-2 and round-3 candidates of the D_res > 1e-6 runs at 1e7. Both scores are recorded for every candidate.

| geometry, round | candidates | Spearman(D_res, D_2state) | median f | with D_res > 1e-6: also D_2state > 1e-6 / > 1e-5 |
|---|---|---|---|---|
| 1.10 Å, round 2 | 268 | 0.94 | 0.19 | 126 / 92 of 198 |
| 1.10 Å, round 3 | 1,233 | 0.80 | 0.05 | 101 / 8 of 635 |
| 1.50 Å, round 2 | 277 | 0.92 | 0.11 | 144 / 106 of 224 |
| 1.50 Å, round 3 | 1,319 | 0.75 | 0.02 | 126 / 24 of 822 |
| 2.50 Å, round 2 | 1,341 | 0.70 | 0.013 | 187 / 48 of 864 |
| 2.50 Å, round 3 | 477 | 0.49 | 0.010 | 0 / 0 of 170 |

- **The scores diverge at 14o.** At 10o they ranked candidates alike (Spearman 0.91–0.99). At 14o they diverge for the higher-seniority
  candidates that enter in round 3, and at 2.50 Å.
- **D_2state rejects most of what D_res admits.** One fixed spin coupling captures 1–5 % of those sectors' residual (Limitation 3),
  so D_2state scores them low: 8 of 635 at 1.10 Å in round 3.
- **The thresholds, at 1e7 against growth:**
  - **D_res > 1e-8** admits nearly everything growth funds: it is growth.
  - **D_res > 1e-6:** ×1.01–1.05 the error at ×0.73–0.87 the dimension. This is the best trade.
  - **D_res > 1e-4** keeps 136–480 states: ×1.7–3.7 the error, never at chemical accuracy.
  - **D_2state > 1e-6 and 1e-5** keep 113–483 states: ×3–8 the error, worse than D_res at the same dimension.
- **If admission is kept,** D_res between 1e-6 and 1e-5 is the range to test.

## 5. Three replicates and 1e8

D_res > 1e-6 (1e5–1e8) and D_2state > 1e-6 (1e5–1e7), 3 replicates each. Error in mHa: geometric mean [lowest, highest], exact PT.
Dimension in thousands of determinants.

| arm | shots | 1.10 Å | 1.50 Å | 2.50 Å |
|---|---|---|---|---|
| D_res > 1e-6 | 1e5 | 2.42 [2.36, 2.50] / 24k | 4.50 [4.27, 4.88] / 35k | 9.56 [9.20, 9.88] / 61k |
| | 1e6 | 1.08 [1.05, 1.11] / 44k | 2.16 [2.12, 2.19] / 68k | 6.55 [6.55, 6.55] / 119k |
| | 1e7 | 0.590 [0.583, 0.595] / 89k | 1.35 [1.23, 1.44] / 125k | 3.73 [3.65, 3.85] / 197k |
| | **1e8** | **0.441 [0.439, 0.444] / 162k** | **1.02 [0.89, 1.17] / 207k** | **2.69 [2.61, 2.80] / 311k** |
| D_2state > 1e-6 | 1e5 | 3.48 [3.42, 3.54] / 7k | 6.97 [6.73, 7.15] / 11k | 15.7 [15.3, 16.1] / 24k |
| | 1e6 | 2.28 [2.26, 2.32] / 15k | 5.13 [5.13, 5.14] / 22k | 13.2 [13.2, 13.3] / 43k |
| | 1e7 | 1.90 [1.87, 1.92] / 31k | 4.77 [4.67, 4.85] / 40k | 11.2 [11.1, 11.3] / 79k |

**Paired folds** over 3 replicates: geometric mean [95 % t-interval]. Above 1, exact PT (or D_res) is better.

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

\* Includes quintet finals (<S²> = 6) in the `uniform_sectors` runs at 2.50 Å, 1e5 (Limitation 1).

- **Chemical accuracy, in all three replicates:**
  - 1.10 Å from 1e6;
  - 1.50 Å from 1e7;
  - **never at 2.50 Å: 2.61–2.80 mHa at 1e8.**
- **Allocation:**
  - At 1.10 and 1.50 Å exact PT helps ×1.1–1.25 at 1e5–1e6 and nothing from 1e7 on (0.97–1.08, intervals include 1). This is
    the 10o finding, where uniform equalled exact PT under residual-norm admission, moved to higher budgets.
  - At 2.50 Å exact PT wins ×1.3–1.6 from 1e6 to 1e8. The {0, 2, 4} seed puts 279 states in round 1, so the selection is broad
    and the allocation has work to do.
- **D_2state's gap to D_res grows with shots.** Its selection is small (7k–79k determinants) and saturates.

**Rounds (R = 9 against R = 3)**, from the timing call only: 2.50 Å, D_res > 1e-8, exact PT, one replicate, paired seed.

| shots | error R = 3 → R = 9 (mHa) | ratio | dimension R = 3 → R = 9 |
|---|---|---|---|
| 1e5 | 9.87 → 9.70 | ×0.98 | 61k → 54k |
| 1e6 | 6.53 → 6.27 | ×0.96 | 135k → 134k |
| 1e7 | 3.67 → 3.51 | ×0.96 | 226k → 217k |

- **The gain is 2–4 %, with a slightly smaller matrix.** Rounds 4–9 admit only a few dozen more states (1,543 → 1,579 at 1e5).
- At 10o, R = 9 equalled R = 3 over three replicates (×0.97–1.02).
- **With singlet targeting (2026-10-18; D_res > 1e-6, one replicate at 14o, three at 10o; `experiments/spin_targeted_allocation_scorers_2026-10-16/README.md`):**
  - At 14o, 1.10 and 1.50 Å: R = 9 is ×0.89–0.96 at 1e6 and ×0.97–1.03 at 1e5 for exact PT, en_config and the gradient. It
    admits 5–16% more states. Exact PT took 0.6–1.9 h per run at R = 9 (on the Mac).
  - At 10o, R = 9 is ×0.87–1.00 at 1e5–1e6 with the same admitted set. This is more than the ×0.97–1.02 above, and the cause
    of the difference (targeting, scorer, or noise) is not tested.
- **Sampling time was ×2.8–4.5,** but that run predates the residual fix: the wasted candidate × candidate block was built in each
  of its 8 admission rounds against 2 for R = 3. The cost of R = 9 on the fixed code is not measured.

## 6. Why the curves flatten

The error per decade of shots at 2.50 Å falls ×0.68 (1e5 → 1e6), ×0.57 (1e6 → 1e7), then only ×0.72 (1e7 → 1e8). At 1.10 Å it
falls ×0.75 from 1e7 to 1e8.

**It is not the CSF-span screen.** The screen keeps a state if its weight in the ground state of H in the span of all CSFs exceeds
1e-12. Its floor is the lowest energy the kept states' determinants allow, without rotation: 0.045 / 0.047 / 0.229 mHa. That is
about 10× below the 1e8 errors.

**At 2.50 Å it is mainly unreachable determinants: the fixed EN-CSF angles (Limitation 3).** From the blockers audit
(2026-10-16, offline, another session; scripts not in the repo). It used the D_res > 1e-6 runs, replicate 1, exact PT, and the FCI
vector, in the HF frame before rotation.

- **Unreachable FCI weight:** determinants of admitted states whose sampling probability is exactly 0, because the row that would
  produce them has a discarded angle (θ = 0). Mostly seniority-4 single pair moves. This weight is 1.8e-3 at 2.50 Å, 77 % of the
  missing weight at 1e8. It is 2.3e-4 at 1.50 Å and 5.2e-5 at 1.10 Å.
- **Adding those determinants at 2.50 Å, 1e7** lowers the unrotated error from 5.75 to 2.47 mHa. Adding 2.4× as many of the heaviest
  *reachable* determinants only reaches 3.56 mHa. More shots cannot fix this, because those determinants are never drawn.
- **At 1.10 and 1.50 Å, coverage matters more.** Reachable but unsampled determinants carry more of the missing weight there.

**Coverage, as measured here.** These are the fraction of the admitted states' determinants that the samples have seen (D_res > 1e-6,
replicate 1, exact PT, before enrichment). The denominators include the unreachable determinants, so these fractions understate the
coverage of what is reachable:

| geometry | admitted states | their determinants | seen at 1e6 / 1e7 / 1e8 |
|---|---|---|---|
| 1.10 Å | 837 | 500k | 4 % / 8 % / 14 % |
| 1.50 Å | 1,050 | 608k | 4 % / 9 % / 17 % |
| 2.50 Å | 1,320 | 733k | 6 % / 13 % / 22 % |

At 2.50 Å the distinct determinants grow ×2.1, then ×1.7, per decade: more shots mostly resample the same high-probability
determinants.

**So the main lever at 2.50 Å is the angles, not the shots or the selection.** Options:
- EN-CSF angles referenced to the current psi_0, recomputed as it improves (owner's direction, 2026-10-15; done 2026-10-19, see
  `docs/unsolved/2026-10-18_psi0_referenced_angles.md`: with the π/4 cap, 2.50 Å at 1e8 goes from 2.89 to 1.87 mHa without spin
  targeting; spin-targeted, before the rotation, 1e7: 5.77 → 4.11 mHa, after it no gain);
- or keep the discarded rows with a nonzero angle.

Then, for 1.10 and 1.50 Å: tempered sampling or deterministic extension of the determinant set.

## 7. Baselines

- **UCJ-SQD** (reps 3, split spins on, unrotated): the headline is ×4–33 lower in error at 1e5–1e7, at ×1.5–5 the dimension.
- **HCI** (HF seed) reaches chemical accuracy at 12,690 / 20,195 / 32,906 determinants (ε = 3e-4).
  - Admission needs ~43,000 determinants at 1.10 Å (1e6) and ~125,000 at 1.50 Å (1e7), and never reaches it at 2.50 Å.
  - At matched dimension HCI is about an order of magnitude lower in error, as at 10o.

## 8. Open decisions (owner)

1. **Fetch the growth study's Trillium data** into the main folder: R = 9, replicates 2–3, `uniform_sectors` under growth, 1e8.
   Then §3 becomes three-replicate contrasts, and 1e8 admission gets its growth and fixed-set pairs.
2. **The angles first (owner, 2026-10-18).** At 2.50 Å, most of the missing weight is in determinants the fixed EN-CSF angles make
   unreachable (§6).
   - Reference the angles to the current psi_0, or stop discarding rows.
   - Then rerun the headline arm.
   - R = 9 (×0.96 at 1e7) and a better orbital frame (open issue #6) are secondary.
3. **Spin:** O-22 measured nearly empty for exact PT and D_res (Limitation 2), so singlet targeting can be run as its own arm.
   Check O-22 at 14o in that run. **Checked 2026-10-18 at 1.10 and 1.50 Å, not at 2.50 Å:** empty with targeting on
   (Limitation 2).
4. **Next step of this investigation: why HCI wins, by comparing ground-state vectors** (owner, 2026-10-16; not started).
   - HCI is ~10× lower in error at equal dimension (§7), so its determinant set is much better chosen. Its selection is
     deterministic and follows the current wavefunction (heat-bath: add d when |H_dj c_j| > ε). Ours is sampled from fixed UCSF
     distributions with fixed-reference angles (Limitation 3), which make important determinants unreachable at 2.50 Å (§6). The
     blockers audit has already done part of this comparison (FCI weight by reachability); fold it in.
   - **Compare in one orbital frame, HF, before rotation:** the final SQD vector (D_res > 1e-6, 1e6–1e8), the HCI vector
     (ε = 1e-3 … 1e-4), the UCJ-SQD vector (reps 3), and the FCI vector (4.0 M determinants; the report's FCI cache).
   - **Quantities:**
     - overlap |<psi|FCI>|²;
     - FCI weight captured by each determinant set, Σ_{d ∈ set} |c_FCI(d)|²;
     - missing FCI weight by seniority sector and by UCSF;
     - overlap of the HCI and SQD determinant sets, and the FCI weight in each one's exclusive part;
     - for the important FCI determinants we never sampled, their sampling probability under the EN-CSF angles. Does the sampler
       miss them, or is the admission threshold excluding their states?
   - **Needs:** the final SQD and UCJ-SQD vectors saved, behind an off-by-default flag (today only energies and determinant files
     are kept), and the HCI vector from the benchmark.
5. **Merge** `sector-admission` into `main`.
   - `main` has 2 commits the branch lacks (a6760542, a6198f6e).
   - **They conflict** in `docs/unsolved/README.md` (checked with `git merge-tree`, 2026-10-18).
   - `main` had its own O-22 (UCSF warm-up cost); at the 2026-10-21 merge that item became O-32, so the branch's O-22 to O-27
     keep their numbers.
   - `candidate-proposals` branched at 36785f52, so it merges after this one.
   - 034c981e is a wrong-scope study commit, superseded a minute later by 4c772ef1. It can be squashed.
   - The `en_config` and `residual_norm` allocation scorers and the scorer diagnostics were committed in `8b0a618b` (2026-10-21).
6. **Then reorganize `experiments/`**, updating the study `dir` paths in the same commit.

## 9. Run record

- **Timing call** (2.50 Å, D_res > 1e-8, exact PT, R = 3 and 9): 3 h 51 min.
  - Most of it is R = 9 at 1e6–1e7, ~3.5 h each on one core.
  - <U|H|U> for the 1,620 states took ~2 min. It is cached in the UCSF entry (an APFS clone of the growth study's cache).
- **First launch** (2026-10-15 10:52, 24 `main.py`) ran the 24 GB laptop out of memory and rebooted it at 10:57.
  - The cause was `ucsf_support_residuals`. It put the candidate supports first in the PyCI operator, so it built the support ×
    support block (≈700k × 700k at 2.50 Å) and kept only the bag columns.
  - Real footprints reached 6–16 GB per process. `ps` RSS hides the compressed pages and showed ~2.6 GB.
  - The fix (36785f52, another session) puts the smaller of bag and supports on the rows. A finished 1.10 Å cell rerun on the fix is
    byte-identical in all five output files, so the earlier data was kept.
- **Replicate 1** (2026-10-15, 19:14–23:50, 4 processes): every call exited 0. The largest footprint was 6.1 GB.
- **Replicates 2–3 and 1e8** (2026-10-16, 02:40–09:00): all 76 calls exited 0.
  - Phase 1 ran 1e5–1e7 at 5 processes, from `logs/study_phase1_replicates2-3_1e5-1e7.toml`.
  - Phase 2 ran 1e8 at 2 processes.
  - A 1e8 cell takes ~72 min at 2.50 Å and peaks at 9.6 GB. Free memory never fell below 42 %, and the memory guard never paused a
    process.
  - The chain logs' own `exit` lines always print 0 (a `$?` bug in the launcher); sqdlab's per-call lines are the record.
- **Stray launch.** A rejected tool call still ran for 4 s at 02:36 and committed 034c981e. Its two killed calls wrote nothing.

## 10. Data and regeneration

Data is on disk in the main folder (moved from the worktree on 2026-10-21), not committed:
- `experiments/N2_14o_sweep_sector_admission/` (experiments, timing call, UCSF cache, `logs/`);
- the growth study's directories and the UCJ runs, in the main folder too (the worktree reached them through symlinks).

```
python -m sqdlab.sweep studies/old_adhoc_and_neg/n2_14o_window0-13_sector_admission.toml <experiment>   # one experiment at a time
python -m sqdlab.report studies/old_adhoc_and_neg/n2_14o_window0-13_sector_admission.toml --compile-tex
```

Launchers used are in `logs/`:
- `run_replicate1_rounds3_after_residual_fix.sh`;
- `run_replicates2-3_and_1e8.sh` with `memory_guard.sh`.

On a 24 GB laptop, after the residual fix, 5 processes at 1e5–1e7 or 2 at 1e8 are safe.

**Figures.** D_res > 1e-8 (both of its experiments) is not in the report folder (owner, 2026-10-16); its data stays on disk.
The `rounds` ablation is therefore empty. In every figure with admission runs, the line style tells the admission score: dashed for residual norm, dotted for
two-state lowering, solid for none (growth, fixed set, uniform, UCJ). HCI is also dotted, in purple. Colour tells the experiment,
and the short palette repeats colours.
- `benchmark/error_vs_{shots,dimension}_{headline,variants}`;
- `ablations/`: admission vs growth for each score, allocation within selection, exact PT vs uniform, growth vs all states,
  rounds;
- `diagnostics/error_vs_funded_ucsf_states`, `diagnostics/sector_{new_dets,shots}_round_rounds{3,9}`.
