# Notes: P2, P3 (seniority cap), C1, C3, C4, C7

Agent: read-only fan-out, started 2026-11-16 ~03:33. Labels: CODE / DOC / RAW.
MAIN = /Users/rodrigo/Desktop/my_repos/seniority-sqd
CHEAP = /Users/rodrigo/Desktop/my_repos/seniority-sqd-cheap-pair-excitation-orders

Status: IN PROGRESS (findings appended as they are found).

## 1. Bug ledger entries read (DOC = MAIN/docs/21_CODE__BUG_LEDGER.md, working tree)

- **O-21 (line 171) — OPEN (2026-10-08).** "The notebook CSF-span screen keeps weights far below its Davidson accuracy".
  Notebook: `lib.davidson(tol=1e-10)` => residual tolerance sqrt(1e-10)=1e-5, but CSFs kept down to |c|^2 > 1e-12 (amplitude 1e-6),
  below the eigenvector error. 1.50 A: 1e-10 -> 1e-12 rows differ sharply: 1,135 -> 1,544 CSFs kept, missing weight 4.3e-4 -> 9.5e-6,
  floor 1.50 -> 0.047 mHa. Production screen (`csf_span_screen.py`, `--csf_span_weight_threshold`) uses ARPACK eigsh(tol=1e-10), a
  relative eigenvalue tolerance, "not measured against the 1e-12 cut, so the window 0-13 study at epsilon_1 = 1e-12 may depend on it".
  Owner "is testing epsilon_1 and the eigensolver tolerance on the cluster (2026-10-08)" — no result recorded in the entry.
  NOTE: O-21 is about the CSF-span screen (P3's other half), not about the seniority cap as such. The seniority-cap evidence is
  in README #11 + inventory rows 43-46 + O-36.
- **O-22 (line 208) — OPEN (owner decision).** EN-family scorers assume E0 is the lowest root; `--enforce_spin_symmetry` breaks that.
  - Evidence (hostile review 2026-10-15): with a singlet-targeted psi_0 that is not the bag's lowest root, h_dd >= E0 no longer
    holds. H8 1.9 A STO-3G, bags whose lowest root had S=3 or 4: 2-10 bag dets per bag with h_dd < E0; 54-154 of ~2,200 coupled
    out-of-bag dets with h_dd < E0.
  - Code: `make_en_scorer` skips (drops) out-of-bag dets with EN denominator below `DIV_GUARD`; deflated-LOO and Good-Turing clamp
    max(h_dd - E0, 0).
  - Status 2026-10-18 (`8b0a618b`): new scorers that cannot go negative: `en_config` (two-state EN per unseen spatial config,
    D_P = (sqrt(gap^2 + 4|r_P|^2) - gap)/2; needs --enrich_between_rounds) and `residual_norm` (sum <d|H|psi0>^2 over unseen dets).
    `make_en_scorer` now counts what its guard drops (`scorer_diagnostics_<stem>.csv`).
  - Measured with targeting, D_res > 1e-6, R = 3 or 9: guard dropped 0 candidates and en_config found 0 configs below E0 in every
    Fe2S2 {10}, N2 10o (1.10, 1.50, 2.50 A) and N2 14o (1.10, 1.50 A) run. Only the Fe2S2 {0} stress test: 2,524-3,742 candidates
    dropped per run. Where nothing is dropped en_config matches en within 1 %.
  - Caveat (review 2026-10-21): below E0, en_config's D_P tends to |gap| as coupling vanishes; on an N2 10o singlet spin-trap bag
    such configs held 41 % of the score at tol 1e-8 and 81 % at 1e-6, D_P exceeded the exact drop once (1 mHa).
  - Memory note: `make_en_config_scorer` keeps dense H_PP blocks; est. ~7.5 GB at full N2 14o, ~9.4 GB Fe2S2 22e16o (estimates).
  - "The item stays OPEN until the owner picks the policy."
  - NOTE: N2 14o 2.50 A is NOT in the list of runs where the guard was measured empty (list says 14o 1.10, 1.50 A).
- **O-25 (line 280) — OPEN (no data impact).** `connected_to_psi0` keeps only candidates whose open-shell pattern is within 4 flips
  of a psi_0 determinant with |c| >= COEFF_CUTOFF; the rest never scored. For them v=0, D_res=0 but D_2state = max(E0 - eps, 0) > 0
  when the UCSF lies below psi_0. No pilot round had one (closest 0.85 Ha above E0). Reachable: Fe2S2 seeded at seniority 0
  (E0 = -115.843 Ha over 252 closed-shell dets): 13 of 210 seniority-6, 41 of 45 seniority-8 and the seniority-10 UCSF lie below
  it, all more than 4 flips away. Proposed fix: give dropped candidates max(E0 - eps, 0) from cached eps.
- **O-33 (line 406) — OPEN (definition; owner decision).** Scores without amplitude access count support determinants of zero
  amplitude. A UCSF's det list = whole pair-excitation space (`utilcsf.make_Uvec_full` + `LC_CSFs` keeps zero coefficients).
  Without amplitude access `make_en_scorer` gives every out-of-bag support det weight 1; `make_residual_norm_scorer` sums r(d)^2
  over all. Measured: Fe2S2 10o end-to-end cache: 3,500 of 25,200 seniority-6 support dets (13.9 %, 94 of 210 states) |c| < 1e-14.
  N2 14o fixed-ref 2.50 A: 93,790 of 867,542 cached coefficients zero, in 692 of 1,620 UCSFs.
  "Not affected. Admission's D_res (`support_residual_norm`) scores the whole sector on purpose."
  Data impact: every run with `en`/`residual_norm` without amplitude access; "Size not measured."
  => O-33 is about the ALLOCATION score definition (C2), not directly about the admission threshold value; its link to P2 is that
  D_res admission also scores the whole sector (deliberately).
- **O-36 (line 503) — OPEN.** pi/4 cap exact cancellation; real runs 2026-11-11 row 50: Fe2S2 R=3 1e7 0.450 mHa (pi/4) -> 0.203
  (pi/5, pi/6, pi/3; every replicate 0.203); R=5 0.375 -> 0.094-0.095 mHa. (Relevant to C1: R=5 vs R=3 on Fe2S2 at pi/5.)
- **O-37 (line 514) — OPEN (reproducibility caveat, 2026-11-02).** `micro_casscf` (analytical gradient, `--rotation_max_macro 20`)
  stops at 20 macro-iterations without converging in most cells: 444 of 504 arm cells of the FCI-sampling study stopped at 20.
  17 control cells: 12 reproduce recorded E_after within 6e-11 Ha, other 5 differ by 4e-7 to 3e-6 Ha (SD-order dependence).
  "Data impact. At most about 0.003 mHa on any after-rotation energy." "Not tested: whether more macro-iterations remove the spread."

## 2. docs/unsolved/README.md (DOC)

- **#1** headline R: 2026-10-23 end-to-end (spin-targeted, D_res > 1e-6, psi_0 angles, exact PT; inventory rows 36-37):
  R=5 / R=3 error ratio on N2 14o at 1e7, seeds 1/2/3: 0.82/0.81/0.82 (1.10 A), 0.79/0.76/0.71 (1.50 A), 0.78/0.72/0.73 (2.50 A),
  9 of 9 below 1. At 1e8, 2.50 A at R=5: 1.235/1.297/1.200 mHa; R=3: 1.895/1.860/1.942 mHa. "Costs x5-10 an R = 3 cell (per
  round, not per shot)". Fe2S2 R=5: one seed (x0.84).
  2026-10-25 owner's rule for (10e,10o) important reruns: R=9 only if it beats R=3 in both error and subspace dimension.
  Result: Fe2S2 R=9 (error x0.82-0.90, dimension x0.79-0.99, 10 seeds) and N2 R=3 (R=9 error x2.38 / 1.54 at 2.50 A, 1e4 / 1e5).
- **#3** statistics: "All-tied contrasts get p = 1 and stay in the BH family; `win_rate` counts ties as losses; wrong-spin rows
  enter every statistic (bug ledger O-16)". Handoff `handoff_2026-10-01_sqdlab_report_revisions.md` §6, "implemented but never closed".
  Next step: "decide the tie and wrong-spin policy, fix, regenerate the reports, close the handoff".
- **#4** spin: 10 of 30 N2 2.50 A low-budget runs wrong-spin at R=3, completion off (important reruns, untargeted).
  Targeting frees Fe2S2 admission from the S=5 trap (15.78 -> 0.22 mHa).
- **#6** rotation objective: at N2 1.50 A DMRG- and FCI-referenced rotations lower F by 24 % while <Omega> grows x4.9
  (w(Omega=0) 0.91 -> 0.39). NOTE: this README item is about the PRE-SAMPLING frame rotation (commutator cost F), which is a
  different thing from the post-sampling `micro_casscf` rotation of O-37. "No headline result uses rotated frames".
- **#11** seniority cap: "Every N2 10o number in the manuscript rests on seniority <= 6, which set an energy floor
  (0.340, 0.163 mHa)"; no-cap reruns ran with exact pi/4 (rows 43-46), "so a change of rule repeats them".

## 3. P2 — admission threshold on D_res: where each was run (DOC so far)

Definition (DOC, inventory "Terms"; 14o admission page §1): D_res = sum_d <d|H|psi_0>^2 over the candidate UCSF's determinants
(Ha^2), from the previous round's SQD ground state psi_0; candidates above the threshold are admitted and stay.

Inventory rows (MAIN/docs/unsolved/2026-10-21_experiment_inventory.md §1):
- Row 2 (10-14, pilot rep 1, N2 + Fe2S2 10o): D_res {1e-4, 1e-6, 1e-8}, D_2state {1e-4,1e-5,1e-6}, R = 3 and 9, 1e5-1e7.
  Result: "D_res <= 1e-6 equals growth exactly. Stricter thresholds lie on the growth error-vs-dimension curve (x1.6-3.3 the
  error at 2-3x smaller spaces)... Fe2S2 admission never leaves the S = 5 seed (15.78 mHa)... R = 9 against R = 3: x0.97-1.02."
  NOT spin-targeted (pre-flag), fixed-reference angles, pre-cap.
- Row 5: pilot reps 2-3: "Every replicate-1 conclusion held." scatter x1.02-1.15.
- Row 8 (10-15, 14o rep 1, R=3): D_res {1e-4, 1e-6, 1e-8 (1.10, 1.50 A only)}: "D_res > 1e-6 gives x1.01-1.05 growth's error at
  x0.73-0.87 its dimension. D_res > 1e-8 equals growth. D_res > 1e-4 and D_2state are x1.7-8 worse." -> decision: D_res > 1e-6
  headline at 14o and then 10o (`15987ebc`).
- Row 10: 14o reps 2-3 for D_res > 1e-6 only. D_res > 1e-4 has ONE replicate at 14o ("dropped after replicate 1, owner").

14o per-cell table (DOC: MAIN/docs/unsolved/2026-10-15_n2_14o_sector_admission.md §3; replicate 1, 1e7 shots, R=3, exact PT without
amplitude access, NOT spin-targeted, fixed-reference angles pre-cap, after 20-iteration rotation). error mHa / dimension (dets):
| arm | 1.10 A | 1.50 A | 2.50 A |
| D_res > 1e-8 | 0.570 / 119,212 | 1.410 / 152,125 | = growth (3.668 / 225,980) |
| D_res > 1e-6 | 0.595 / 88,884 | 1.439 / 124,981 | 3.687 / 196,740 |
| D_res > 1e-4 | 2.105 / 16,953 | 3.720 / 32,461 | 6.323 / 85,826 |
=> 1e-4 / 1e-6 at 1e7 (my arithmetic from the DOC table): error ratio 3.54 / 2.59 / 1.71; dimension ratio 0.191 / 0.260 / 0.436.
Admitted states end of round 3 at 1e7: 1e-6: 834 / 1,047 / 1,313; 1e-4: 136 / 222 / 480; 1e-8: 1,264 / 1,420 / 1,601.
Equal-dimension (DOC, same page): "D_res > 1e-4 at 2.50 A, 1e7: 0.77" (admission/growth error at interpolated equal dimension) —
so at 2.50 A 1e-4 lies BELOW growth's error-vs-dimension curve; 1.10/1.50 not in overlapping range.
"Stricter thresholds trade error for dimension along the growth curve."

### P2 continued: D_res > 1e-7 (spin-targeted, capped pi/4, psi_0 angles) — inventory rows 32, 35, 37 (DOC)
- Row 32 (N2 14o, 1 replicate, 1e5-1e7, R=3): "D_res > 1e-7: x0.95-1.00 the 1e-6 error at x1.0-1.3 its dimension (unresolved)".
- Row 35 (N2 10o, seniority set 0-2-4-6, 1 replicate): "D_res > 1e-7 admits nearly what 1e-6 does (error x0.99-1.01, dimension
  x1.00-1.07)".
- Row 37 (N2 14o, 3 seeds, 1e7, R=3): "D_res > 1e-7 against 1e-6 at R = 3, geometric mean over seeds x0.95 / 0.96 / 0.98 (9 of 9
  below 1, p = 0.004, fold 0.97)". And R=5 at 1e-6 beats R=3 at 1e-7: error x0.85/0.87/0.86 (1.10), x0.82/0.78/0.74 (1.50),
  x0.81/0.73/0.74 (2.50) at dimension x0.87, x1.04-1.05, x1.07-1.08.
- Row 2 pilot (10o, untargeted): "D_res <= 1e-6 equals growth exactly. Stricter thresholds ... x1.6-3.3 the error at 2-3x
  smaller spaces".
=> SUMMARY OF WHERE: 1e-4: pilot 10o (N2+Fe2S2, 3 reps, untargeted, pre-cap); 14o (1 rep, untargeted, pre-cap, fixed angles);
   candidate-proposals reference runs (D_res > 1e-4, 1e6 shots, singlet-targeted, exact PT; O-22 text). 1e-6: everything since
   2026-10-15 (headline). 1e-7: N2 14o (3 seeds at 1e7, R=3) and N2 10o (1 rep). 1e-8: pilot 10o; 14o rep 1 (= growth).
   NO 1e-4 run exists under the current method (spin targeting + cap-all + psi_0 angles) on MAIN as far as the inventory shows
   (to check: CHEAP branch studies).

## 4. P3 — seniority cap (rows 41-46, DOC)

- Row 41 (N2 10o, 12 cells, R=3 and 5, 1e7, reps 1-3, 1.50 and 2.50 A): "The error falls in all 12 pairs: R = 3, 0.451-0.465 to
  0.118-0.142 mHa (1.50 A) and 0.555-0.609 to 0.401-0.454 mHa (2.50 A), with 8-17 % more SDs; ... HCI still 2.6-3.7x smaller".
  9 min wall.
- Row 43 (N2 10o, every arm, 378 cells): "At R = 3, 1e7, after rotation, geometric means: 0.047, 0.126, 0.295 mHa (capped 0.097,
  0.365, 0.450) for 8.3k, 10.1k, 8.3k SDs (capped 7.4k, 8.8k, 7.6k). At R = 5: 0.041, 0.075, 0.204 mHa." 2 h 24 min wall at up
  to 12 main.py, warm-ups included.
  => uncapped/capped error (my arithmetic): 0.485 / 0.345 / 0.656 at 1.10 / 1.50 / 2.50 A; SDs x1.12 / 1.15 / 1.09.
  NOTE floor of capped (README #11): "seniority <= 6 ... set an energy floor (0.340, 0.163 mHa)".
- Row 44: correction — uniform + fixed-sector arms run at senset 0-2-4-6 only; equal to capped study's cells (energy diff 0 in 81).
- Row 45 (N2 14o, 225 cells, 1e5-1e7): 14o capped = seniority <= 8 (window 0-13 has up to seniority 10). Rigorous bound on the
  cap's effect: 0.002 / 0.011 / 0.034 mHa (1.10/1.50/2.50 A). "Headline uncapped / capped error before rotation 0.9725-1.0209 per
  cell; 18 of 168 cells differ by more than the bound, at most 0.087 mHa, both signs (12 lower, 6 higher)". Seniority-10 states
  drew at most 0.129 % of shots, only at R=5. Screen keeps a different list (1.50 A: 1,627 vs 1,544 states: +87 sen-10, +1 sen-6,
  -5 sen-8). "Pair order and sampling noise are not separated by these runs."
  WALL-TIME COST: "warm-ups: every seniority 3 h 15 min / 4 h 15 min / 5 h 38 min at 5 workers, {0,2,4,6} 65 min in all;
  sampling 15 h 45 min wall at up to 12 main.py".
- Row 46 (14o at 1e8, 45 cells): "Headline uncapped / capped error before rotation at 1e8, geometric mean (lowest-highest),
  R = 3 / 5: 1.10 A 1.000 / 0.996, 1.50 A 1.003 (1.000-1.006) / 0.988 (0.980-0.993), 2.50 A 0.984 (0.961-0.997) / 0.972
  (0.970-0.973)". After rotation, R = 3 / 5 (mHa): 0.233 / 0.156, 0.456 / 0.339, 1.867 / 1.208 (capped 0.233 / 0.157,
  0.455 / 0.343, 1.899 / 1.243). Cost: "57.4 call-h recorded, about 36 without the sleeps; capped 35.7". Peak 11 GB per process.
  R=5/R=3 error at 1e8: 0.668, 0.742, 0.647.

## 5. C1 — rounds (DOC, inventory rows)

- Row 2 (10o pilot, untargeted): R=9 against R=3: x0.97-1.02.
- Row 14 (10-18, spin-targeted admission, exploratory): R=9/R=3: N2 10o x0.87-1.00 at 1e5-1e6 (same admitted set); Fe2S2
  x0.34-0.49 "confounded with admission reach"; 14o x0.89-1.03; 7 runs missing.
- Row 35 (N2 10o capped, 1 replicate): R=5/R=3 exact PT: x0.80-1.03 (fixed), x0.69-1.09 (psi_0), "gains mostly at 1e5,
  unresolved at 1e7 (all arms x0.86-1.10)"; `uniform_sectors` worse at R=5 (median x1.06-1.08).
- Row 36 (N2 14o, 1 replicate, 1e5-1e8): headline 1e8: 0.155 / 0.349 / 1.235 mHa at R=5 = x0.66 / 0.78 / 0.65 the R=3 error
  (0.233 / 0.446 / 1.895). Fixed angles 1e8: x0.92/0.93/0.90. 1e7: x0.82/0.79/0.78 (psi_0), x0.86/0.88/0.94 (fixed). "Every R = 5
  cell diagonalizes more determinants than its R = 3 twin (headline at 1e8: x1.08 / 1.22 / 1.26)". Log-log extension of the R=3
  curve to the R=5 dimension: x0.97/1.02/0.96 (fixed), x0.74/1.08/0.90 (psi_0) "so the per-shot gain comes mostly with the larger
  admitted space". Cost: "An R = 5 sampling call costs x6-10 an R = 3 one (1e8: 57-125 min against 6-14 min)".
  "the final rotation stops at the 20-macro-iteration cap in every cell, R = 3 and 5 alike".
- Row 37 (seeds 2,3): 9 of 9 below 1 at 1e7 (paired Wilcoxon p = 0.004; fold 0.78). 2.50 A at 1e8: R=5 1.235/1.297/1.200 mHa;
  R=3 1.895/1.860/1.942; R5/R3 x0.65/0.70/0.62 at dimension x1.25-1.26.
- Row 40 (14o fixed sectors every state from round 1, 1 replicate): R=5/R=3 error x0.94/0.90/0.95 (1.10), x0.90/0.94/0.98
  (1.50), x1.03/0.94/0.97 (2.50) at 1e5/1e6/1e7; dimension x0.92-0.95 in all 9. Cost ~26 call-h.
- Row 43 (N2 10o no cap, 3 reps): R=3 1e7: 0.047/0.126/0.295 mHa; R=5: 0.041/0.075/0.204 mHa => R5/R3 0.87/0.60/0.69 (my
  arithmetic from DOC geometric means).
- Row 45 (14o no cap, 1e7, before rotation): R=3/R=5: 0.501/0.401, 1.158/0.820, 4.288/3.100 mHa.
- Row 46 (14o no cap, 1e8, after rotation): R5/R3 0.668, 0.742, 0.647.
- README #1: 10o important reruns under the owner's R9-vs-R3 rule (2026-10-25): Fe2S2 -> R=9 (error x0.82-0.90, dim x0.79-0.99,
  10 seeds); N2 -> R=3 (R=9 error x2.38 / 1.54 at 2.50 A, 1e4 / 1e5).
- O-36 real runs (row 50), Fe2S2 at 1e7, mean of 3 reps, after rotation: pi/4: R=3 0.450, R=5 0.375 mHa; pi/5: R=3 0.203,
  R=5 0.094-0.095 mHa (R5/R3 ~0.47 at pi/5 vs 0.83 at pi/4).

### C1 continued (DOC, rows 49-51) and a C3 finding in row 47
- Row 49 (Fe2S2 fixed sectors, 3 reps, R=5/R=3 after rotation, mHa): 0.349/0.352, 0.303/0.303, 0.290/0.290, 0.282/0.281 at
  1e4/1e5/1e6/1e7 (ratio x0.992-1.005), dimension x0.931-0.987. "more rounds do not move the fixed-sector curve; the Fe2S2
  plateau is the pi/4 cap cancellation (O-36), not the round count."
- Row 50 (angle caps, 3 reps): Fe2S2 R=3 1e7: 0.450 (pi/4) -> 0.203 mHa; R=5: 0.375 -> 0.094-0.095 mHa. N2 2.50 A R=3 1e7:
  0.296 (pi/4) -> 0.230 (pi/5) / 0.249 (pi/6); R=5: 0.210 -> 0.191 / 0.190; pi/3: 0.326, 0.280.
  => at pi/5: Fe2S2 R5/R3 ~0.47; N2 10o 2.50 A R5/R3 0.191/0.230 = 0.83.
- Row 51 (uniform over active states vs exact PT): R=5 widens the gap: "exact PT gains from the extra rounds, the uniform split
  barely does".
- **C3 FINDING in row 47 (flat draws):** "Failure: 54 cells end 31-727 mHa off (N2 10o fixed sectors and uniform at 1e4-1e5,
  14o uniform at 1e5-1e6). In the cells checked, round 1 missed HF ..., and exact PT never refunds it because the O-22 intruder
  guard skips unseen candidates with h_dd < E_0 (`skipped_by_guard` = 1 for ucsf_0). Scorer unchanged (the O-22 policy is the
  owner's)." => This is a stored case where the O-22 guard changes a result by tens to hundreds of mHa (only under flat draws,
  in fixed-sector arms; uniform arm has no scorer so its failures have a different cause: HF simply never drawn).
  CONFLICT with O-22 status text ("0 dropped in every realistic setup"): the 2026-10-18 measurement was for |c|^2 sampling with
  admission; under flat sampling (S1 option) the guard is hit. To spot-check in RAW (scorer_diagnostics).
- candidate-proposals C1: 6 singlet-targeted reference runs at D_res > 1e-4, 1e6, R=3 (only spin-targeted 1e-4 runs known).

### C1: the 2026-10-04 main-text default page (DOC: MAIN/docs/unsolved/2026-10-04_main_text_default_configuration.md)
Population = LEGACY important reruns (no admission, no spin targeting, fixed sectors, seniority set N2 0-2-4-6 / Fe2S2 0-...-10,
EN-CSF fixed-reference angles pre-cap-all), N2 5 replicates per geometry, Fe2S2 10; budgets 1e4-1e7; R in {3, 9, 12}.
- Step 1 regret table: R=3,W=1,off GMR pooled 1.131 (N2 1.061, Fe2S2 1.368); R=9,W=1,off 1.362 (N2 1.339, Fe2S2 1.435);
  R=12,W=1,off 1.437. "Every R = 9 and R = 12 configuration is worse than the best by 17 to 36 % (point estimates), outside the
  replicate uncertainty." Recommendation c1 = R=3, W=1, completion off.
- "the one scorer that does not prefer R = 3 is exact PT on Fe2S2. It is best at R = 9 with completion on (1.054)".
  "R = 9 and R = 12 lose to R = 3 for the bandit scorers in both systems and for exact PT on N2. They win only for exact PT on
  Fe2S2 (fold 0.86)."
- Step 4.3 spin trap N2 2.50 A, 1e4 and 1e5, wrong-spin runs out of 30: R3 off 10, R3 on 21, R9 off 26, R9 on 27, R12 off
  25-26, R12 on 30. (C7 relevance: the R comparison in the legacy data is confounded with wrong-spin landings at N2 2.50 A.)
- Step 4.4 cost (t_end_to_end geometric mean, s/run, exact PT, completion off): Fe2S2 974 / 2375 / 3286 s at R = 3 / 9 / 12;
  N2 298 / 561 / 443 s.
- Update 2026-10-05 (blockquote, line 185): superseded by part 2: R=9 with 25 % of budget uniform in round 1 "beats R = 3, e = 0
  on Fe2S2 and shows no detectable difference on N2 (pooled fold 0.90, p = 0.02, Fe2S2-driven)... the confirmation reuses the
  selecting replicates".
- The "R = 9 only if it beats R = 3 in BOTH error and subspace size" rule is the owner's 2026-10-25 rule recorded in
  docs/unsolved/README.md #1 (not in this page). Outcome there (DOC): Fe2S2 -> R = 9 (error x0.82-0.90, dimension x0.79-0.99,
  10 seeds); N2 -> R = 3 (R = 9 error x2.38 / 1.54 at 2.50 A, 1e4 / 1e5).

## 6. C3 / C7 — spin page (DOC: MAIN/docs/unsolved/spin_targeting_and_spin_traps.md)

- Status "open, partly addressed". `--enforce_spin_symmetry`: every diagonalization returns the lowest root of H + lambda S^2
  (lambda = SPIN_PENALTY_HA = 1 Ha) on a spin-complete set; needs --enrich_samples (final) and --enrich_between_rounds (rounds).
  Raises SpinTargetingError if |<S^2>| > 1e-6.
- "wrong-spin rows enter every statistic of the reports" (handoff_2026-10-01 §6). Proposed fix 3: "Decide how reports treat
  wrong-spin rows (keep, drop, or report separately); today they are kept."
- Wrong-spin counts (legacy, untargeted) N2 2.50 A 1e4+1e5 out of 30: R3 off 10; R3 on 21; R9 off 26; R9 on 27; R12 off 25-26;
  R12 on 30.
- Mechanism: exact-PT numerator <d|H|psi0> is exactly zero for every closed-shell determinant when psi0 has S > 0.
- O-22 open sub-item (Proposed fixes 2): "The denominator policy under targeting is undecided". Measured: "With the seeds in
  use, nothing goes negative. Exact PT's guard dropped 0 candidates in every Fe2S2 {10}, N2 10o and N2 14o (1.10, 1.50 A) run
  with targeting. In Fe2S2 {10} no out-of-bag determinant lies below the seed singlet (the closest is 180 mHa above)."
  `en_config` and `residual_norm` "match exact PT within a few percent and are 2-30x cheaper. The gradient is lower in error at
  N2 2.50 A (x0.88-0.95 at R = 3)."
- Manuscript must say (bottom): untargeted important reruns include wrong-spin runs at N2 2.50 A low budget.

## 7. C4 — README #6 page is about the PRE-sampling frame rotation (DOC: 2026-10-08_orbital_rotation_objective.md)
- Pre-sampling rotation minimizes F(kappa) = sum_i ||[H(kappa), s_i] Psi_rot||^2. N2 1.50 A: F 2.338 -> 1.781 (DMRG-rotated)
  while <Omega> 0.348 -> 1.708 and w(Omega=0) 0.905 -> 0.390; low-BD DMRG error doubles (BD 10: 35.5 -> 71.1 mHa).
  2.50 A: Omega<=4 projected error 2.93 -> 1.27 mHa. Fe2S2: unchanged. "No rotation was re-run"; all exact (10e,10o) FCI numbers.
  README #6: "No headline result uses rotated frames, so it is a Methods/appendix item."
- The POST-sampling rotation (`--rotate_orbitals`, `micro_casscf`, pp_rot = analytical_max20) is the object of O-37. Two
  different rotations: do not merge them in the ledger.

## 8. C4 — post-sampling rotation: stored convergence table (RAW, derived CSV)

Source: MAIN/experiments/cost_anatomy_2026-10-25/rotation_convergence.csv (README there: "per-iteration [micro-CASSCF] energies of
the 258 N2 (10e,14o) end-to-end records (all hit the 20-iteration cap)"). My pandas summary (helper rotconv.py):
- n_iter = 20 in 258 of 258 records.
- gain_total_mHa (energy lowering over the 20 macro-iterations): min 0.0005, median 0.593, max 23.3 mHa (max = non-adaptive
  uniform baseline 2.50 A 1e5 replicate 1).
- last_step_mHa (lowering in the 20th iteration alone): min 0.00003, median 0.0134, max 0.62 mHa => NOT converged at 20.
- Headline arm (D_res > 1e-6, psi_0 angles, exact PT; 6 records per cell = R 3 and 5 x seeds), median gain_total / gain in
  iterations 11-20 / last step (mHa):
  | geom | 1e5 | 1e6 | 1e7 | 1e8 |
  | 1.10 A | 0.255 / 0.101 / 0.0080 | 0.063 / 0.022 / 0.0008 | 0.0060 / 0.0030 / 0.0002 | 0.0016 / 0.0009 / 0.0001 |
  | 1.50 A | 2.60 / 0.778 / 0.047 | 0.438 / 0.179 / 0.0145 | 0.149 / 0.069 / 0.0061 | 0.034 / 0.016 / 0.0014 |
  | 2.50 A | 1.02 / 0.255 / 0.017 | 0.611 / 0.197 / 0.0152 | 0.341 / 0.135 / 0.0105 | 0.109 / 0.048 / 0.0043 |
  => At 2.50 A 1e7 the rotation lowers the headline energy by a median 0.34 mHa (range 0.26-0.47 over 6 records) out of an
  error of ~2.8-3.9 mHa; iterations 11-20 still contribute 0.135 mHa and the last iteration 0.0105 mHa, so the "converged"
  value is lower by an unmeasured amount (no stored run with more than 20 macro-iterations found so far).
  At 1e8 the rotation gain is 0.002 / 0.03 / 0.11 mHa (1.10 / 1.50 / 2.50 A).

### C4 cost share (DOC: MAIN/docs/handoff_2026-10-26_proposals_bottleneck_lucj_krylov.md §3; median seconds per cell;
"Rotation time = execution_time - [TIMING] total")
| cell | sampling s | final diag s | rotation s | total s | D | rotation share (my arithmetic) |
| N2 14o 1.10 A 1e5 R=3 headline | 266 | 2 | 66 | 338 | 30k | 20 % |
| N2 14o 2.50 A 1e7 R=3 headline | 612 | 12 | 470 | 1,099 | 155k | 43 % |
| N2 14o 2.50 A 1e8 R=3 headline | 835 | 20 | 748 | 1,610 | 246k | 46 % |
| N2 14o 2.50 A 1e8 R=5 headline | 7,458 | 29 | 1,249 | 8,743 | 308k | 14 % |
| N2 14o 2.50 A 1e8 R=3 residual-norm allocation | 225 | 20 | 710 | 962 | 256k | 74 % |
| N2 14o 2.50 A 1e8 uniform baseline | 287 | 45 | 1,862 | 2,203 | 494k | 85 % |
| Fe2S2 10o 1e7 R=3 psi_0 exact PT | 32 | 0.6 | 21 | 54 | 13k | 39 % |
| N2 10o 1.50 A 1e7 R=3 psi_0 exact PT | 16 | 0.2 | 8.5 | 25 | 8.8k | 34 % |
Quotes: "The final diagonalization is 0-3 % of wall time in every measured cell. Two things dominate: the exact-PT allocation
scorer (35-45 % of an N2 14o cell at R = 3, 80-85 % at R = 5) and, with cheap allocators, the orbital rotation (50-97 %)."
"`micro_casscf` runs 20 macro-iterations. Each builds RDMs, a new pyci.sparse_op and solves cold ... 30-43x the final
diagonalization." "It is not converged at the cap... The 20th step still gains a median 0.013 mHa (max 0.62). The energy still
to come after iteration 10 is a median 0.19 mHa (p90 0.84, max 9.7). So lowering the cap costs energy. A warm start leaves the
target unchanged and should remove most of the solve time (unmeasured)."
(The doc's phrase "energy still to come after iteration 10" = gain in iterations 11-20, per the CSV column left_after_10_mHa;
it is NOT the distance to a converged rotation, which no stored run measures.)
Also C1 cost (same table): R=5 headline 8,743 s vs R=3 1,610 s at 2.50 A 1e8 = x5.4 total; sampling stage x8.9.

## 9. RAW spot-check 1: N2 (10e,14o) capped end-to-end headline, R = 5 vs R = 3 and D_res 1e-7 vs 1e-6

Record: MAIN/results/n2_14o/window0-13_end_to_end/raw/n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20_spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates.csv
(192 rows = 96 pp + 96 sample; method en 144; enforce_spin_symmetry True in all; en_csf_angle_cap = every_angle; senset 0-2-4-6-8;
sector_admission_threshold 1e-6; pp rows: pp_rot = analytical_max20, rot_n_macro = 20, rot_converged = False in 96 of 96.)
Helper: admission_cap_rounds_rotation_stats/spot14o_b.py. err = after rotation, mHa. 3 seeds per cell at every budget.

R5/R3 error ratio (seed 1 / 2 / 3) and dimension ratio:
| geom | 1e5 | 1e6 | 1e7 | 1e8 |
| 1.10 A err | 0.954/0.890/0.925 | 0.969/0.890/0.923 | 0.821/0.806/0.819 | 0.664/0.657/0.693 |
| 1.10 A dim | 1.12/1.11/1.15 | 1.05/1.08/1.07 | 1.08/1.09/1.08 | 1.08/1.08/1.08 |
| 1.50 A err | 0.884/0.798/0.888 | 0.912/0.981/0.849 | 0.789/0.757/0.712 | 0.783/0.742/0.735 |
| 1.50 A dim | 1.36/1.41/1.34 | 1.25/1.28/1.26 | 1.24/1.22/1.24 | 1.22/1.23/1.23 |
| 2.50 A err | 0.869/0.887/0.874 | 0.898/0.887/0.881 | 0.782/0.716/0.733 | 0.652/0.697/0.618 |
| 2.50 A dim | 1.72/1.70/1.66 | 1.41/1.39/1.39 | 1.30/1.30/1.28 | 1.26/1.25/1.24 |
=> RAW CONFIRMS the DOC: at 1e7, 9 of 9 below 1 (0.82/0.81/0.82, 0.79/0.76/0.71, 0.78/0.72/0.73). In fact 36 of 36
   (geometry, budget, seed) cells have R5 error < R3 error. And 36 of 36 have R5 dimension > R3 dimension (x1.05-1.72).
   So R = 5 wins on error at equal shots but LOSES on subspace size at equal shots in every cell: under a literal "better in BOTH
   error and subspace size" rule (the owner's 2026-10-25 R9-vs-R3 rule for the 10o important reruns) R = 5 at 14o would not pass.
   The DOC's argument for R = 5 is at equal dimension instead (row 37: vs D_res > 1e-7 at R = 3, error x0.73-0.87 at dimension
   x0.87-1.08).
Absolute, 2.50 A at 1e8 (mHa, seeds 1/2/3): R=5 1.2351 / 1.2966 / 1.2004; R=3 1.8954 / 1.8600 / 1.9424 (matches DOC to 3 digits).
Dimensions at 2.50 A 1e8: R=3 246,488 / 245,537 / 246,919; R=5 310,554 / 307,658 / 306,736 determinants.
max |S2| in table: 2.5e-15.

D_res > 1e-7 vs > 1e-6 at R = 3 (record: same folder, ..._support_residual_norm_1e-7_angleref_previous_round_psi0_donors_round_candidates.csv;
30 rows; 1 seed at 1e5-1e6, 3 seeds at 1e7), error ratio 1e-7/1e-6 and dimension ratio:
| geom | 1e5 (seed 1) | 1e6 (seed 1) | 1e7 (seeds 1/2/3) |
| 1.10 A | 0.996 ; dim 1.13 | 0.979 ; 1.26 | 0.969/0.926/0.954 ; 1.25/1.25/1.25 |
| 1.50 A | 1.000 ; 1.01 | 0.983 ; 1.17 | 0.958/0.967/0.956 ; 1.18/1.18/1.18 |
| 2.50 A | 0.999 ; 1.02 | 0.991 ; 1.16 | 0.971/0.982/0.985 ; 1.21/1.21/1.19 |
=> RAW confirms DOC ("x0.95 / 0.96 / 0.98 geometric mean, 9 of 9 below 1"): 1e-7 lowers the error by 1.5-7 % at 1e7 while the
   diagonalized dimension grows 18-25 %. Absolute at 1e7 seed 1: 0.479 -> 0.464, 0.908 -> 0.870, 3.662 -> 3.554 mHa.

Rotation gain (err_before - err, mHa) from the same table, headline R=3 (seed 1/2/3):
 1.10 A: 1e5 0.41/0.24/0.29; 1e6 0.092/0.065/0.082; 1e7 0.019/0.007/0.018; 1e8 0.003/0.003/0.002
 1.50 A: 1e5 3.36/2.95/3.26; 1e6 0.53/0.61/0.64; 1e7 0.20/0.20/0.21; 1e8 0.070/0.065/0.059
 2.50 A: 1e5 1.18/1.62/1.34; 1e6 0.85/0.75/0.85; 1e7 0.45/0.48/0.53; 1e8 0.18/0.15/0.16
 R=5 gains are smaller (2.50 A 1e8: 0.077/0.061/0.087). => "dropping" the rotation would raise the headline error at 2.50 A
 1e8 from 1.90/1.86/1.94 to 2.07/2.01/2.11 mHa (R=3) and from 1.235/1.297/1.200 to 1.312/1.358/1.287 mHa (R=5): R=5 stays below
 1.6 mHa without the rotation in all three seeds.

## 10. RAW spot-check 2: R = 5 vs R = 3 per angle cap, Fe2S2 (10e,10o) and N2 (10e,10o) without the seniority cap

Records: MAIN/results/fe2s2/angle_cap_magnitudes/raw/*.csv (336 rows) and MAIN/results/n2/angle_cap_magnitudes/raw/*.csv (648 rows).
Headline arm (D_res > 1e-6, psi_0 angles, exact PT without amplitude access, spin-targeted; N2 senset 0-2-4-6-8-10), pp rows,
3 replicates per cell, geometric mean of err (after rotation, mHa); helper spot_caps.py.

Fe2S2 (geometric mean of 3; err R=3 -> R=5 ; R5/R3 error ; R5/R3 dimension):
| cap | 1e3 | 1e4 | 1e5 | 1e6 | 1e7 |
| pi/4 | 0.654 -> 0.511 ; 0.78 ; 1.53 | 0.537 -> 0.417 ; 0.78 ; 1.43 | 0.409 -> 0.390 ; 0.95 ; 1.29 | 0.452 -> 0.381 ; 0.84 ; 1.25 | 0.450 -> 0.375 ; 0.83 ; 1.26 |
| pi/5 | 0.626 -> 0.490 ; 0.78 ; 1.52 | 0.379 -> 0.149 ; 0.39 ; 1.54 | 0.226 -> 0.100 ; 0.44 ; 1.35 | 0.209 -> 0.096 ; 0.46 ; 1.26 | 0.203 -> 0.095 ; 0.47 ; 1.24 |
| pi/6 | 0.617 -> 0.411 ; 0.67 ; 1.55 | 0.370 -> 0.118 ; 0.32 ; 1.59 | 0.237 -> 0.102 ; 0.43 ; 1.34 | 0.203 -> 0.095 ; 0.47 ; 1.26 | 0.203 -> 0.094 ; 0.46 ; 1.25 |
| pi/3 | 0.562 -> 0.447 ; 0.80 ; 1.49 | 0.392 -> 0.158 ; 0.40 ; 1.50 | 0.247 -> 0.106 ; 0.43 ; 1.34 | 0.204 -> 0.096 ; 0.47 ; 1.25 | 0.203 -> 0.094 ; 0.47 ; 1.25 |
Dimensions at pi/5 1e7: R=3 14,990; R=5 18,636 determinants (space is 63,504).
=> RAW confirms DOC (O-36 / row 50: 0.450 -> 0.203; 0.375 -> 0.094-0.095). New reading for C1: off the exact pi/4 cap the
   R5/R3 error ratio on Fe2S2 goes from ~0.8 to ~0.4-0.5 (from 1e4 shots), at x1.24-1.54 the dimension.

N2 10o, cap pi/5 (the owner's fixed cap for further tests), err R=3 -> R=5 (mHa); R5/R3 error; R5/R3 dimension:
| geom | 1e4 | 1e5 | 1e6 | 1e7 |
| 1.10 A | 1.865 -> 1.695 ; 0.91 ; 1.08 | 0.570 -> 0.461 ; 0.81 ; 1.09 | 0.170 -> 0.147 ; 0.87 ; 1.03 | 0.0470 -> 0.0407 ; 0.87 ; 1.04 |
| 1.50 A | 3.035 -> 3.125 ; 1.03 ; 1.07 | 1.030 -> 0.802 ; 0.78 ; 1.05 | 0.323 -> 0.270 ; 0.84 ; 1.05 | 0.1155 -> 0.0770 ; 0.67 ; 1.05 |
| 2.50 A | 1.459 -> 1.286 ; 0.88 ; 1.41 | 0.931 -> 0.859 ; 0.92 ; 1.12 | 0.466 -> 0.403 ; 0.86 ; 1.10 | 0.230 -> 0.189 ; 0.82 ; 1.10 |
N2 10o, cap pi/4 (row 43 values): 1e7 R=3 0.0473 / 0.1259 / 0.2952 mHa; R=5 0.0408 / 0.0750 / 0.2040 mHa (matches DOC 0.047,
0.126, 0.295; 0.041, 0.075, 0.204). R5/R3 at pi/4: 1.10 A 0.92/0.81/0.92/0.86; 1.50 A 0.83/0.85/0.84/0.60; 2.50 A
0.96/0.97/0.88/0.69 (1e4..1e7), dimension x1.03-1.36.
pi/3 at 2.50 A 1e4: R=5 geometric mean 3.55 mHa vs R=3 1.85 (ratio 1.91) = the one failed-to-admit cell (DOC: 16.1 mHa, rep 3).
=> In every 10o cell R = 5 has a LARGER dimension than R = 3 (x1.03-1.59); error lower in 55 of 56 (cap, system/geometry,
   budget) cells of geometric means at caps pi/4, pi/5, pi/6 (exception: N2 1.50 A 1e4 at pi/5 and pi/6, x1.03-1.04), and pi/3
   has 2 more exceptions (1.50 A 1e4 x1.00; 2.50 A 1e4 x1.91).

Rotation gain at 10o (err_before - err, geometric means, mHa), cap pi/5, R=3: Fe2S2 0.664 (1e3), 0.084 (1e4), 0.021, 0.004,
0.004 (1e7); N2 1.50 A 1.61 (1e4), 0.25 (1e5), 0.047, 0.0014; N2 2.50 A 0.10, 0.04, 0.016, 0.002; N2 1.10 A 0.02, 0.002,
0.001, 0.0002. => the rotation matters at low budgets (up to 1.6 mHa at N2 1.50 A 1e4, i.e. half of the 3.0 mHa error) and
is below 0.05 mHa from 1e6 at 10o.

## 11. CODE (CHEAP = /Users/rodrigo/Desktop/my_repos/seniority-sqd-cheap-pair-excitation-orders, head 76f8c1a5)

- P2 threshold has NO code default: `main.py:1350` `--sector_admission_threshold`, `type=float, default=None` ("the score a
  candidate must exceed to be admitted, in the scorer's units"); `main.py:701-707` requires scorer and threshold together and
  threshold > 0. The value 1e-6 lives in the study TOMLs only.
- Admission step: `utils_sample_reallocation_optimized.py:1143-1173` `_admit_candidates`: candidates = envelope states not yet
  admitted -> `_connected_candidates` (4-flip filter) -> (optional rebuild of all connected, or of admitted only) ->
  `_score_admission_candidates` -> `newly = [u for u, s in admission_scores.items() if s[sector_admission_scorer] >
  sector_admission_threshold]` (line 1169).
- O-25 is still in the code: `utils...py:1098-1106` `connected_to_psi0` ("their open-shell pattern differs in at most 4
  orbitals from that of a bag determinant with |c| >= COEFF_CUTOFF ... Every candidate it drops has r = 0 up to the bag
  coefficients below the cutoff."). Dropped candidates are never scored, so D_2state = max(E0 - eps, 0) is not given to them.
  For the D_res gate (the one in use) a dropped candidate has D_res = 0 < threshold anyway, so O-25 changes nothing for D_res
  (CODE-level reasoning; matches the ledger's "no data impact").
- D_res definition: `utils...py:1057-1062` `support_residual_norm`: `return float(residual @ residual)` "over the UCSF's
  support (Ha^2), every determinant weighted alike whatever its amplitude" -> needs NO amplitudes (not a diagnostic in the
  contract's sense), but the residual is built by `ucsf_support_residuals` (`utils...py:1040-1048`) on
  `np.concatenate(supports)` = EVERY determinant of every connected candidate label, coupled to the bag through PyCI.
  TRACTABILITY NOTE: as coded this enumerates every determinant of each candidate label (contract: "No step may enumerate ...
  every determinant of a label"). D_res itself equals the norm of (H psi_0) restricted to the label, and H psi_0 has at most
  D x (number of single+double excitations) nonzero entries, so the same number could be had by generating H psi_0 from the D
  bag determinants and binning by open-shell pattern (polynomial in D, n, N) — that is NOT what the code does today.
  The candidate list itself = every not-yet-admitted envelope label (P1, other reader).
- C3 guard: `utils...py:40` `DIV_GUARD = 1e-13`; `utils...py:1275-1279`:
      en_denominator = _cached_hdiag(candidate_occ_vec, candidate_decimal) - ground_state_energy
      n_candidates += 1
      if en_denominator < DIV_GUARD:
          n_skipped_by_guard += 1
          continue
  Comment at 1266-1274: "For an UNSEEN candidate, h_dd <= E_0 is physically possible ... EN is undefined there, so the candidate
  is skipped -- which scores it 0 exactly when it would lower the energy most ... The 2x2 form sqrt((D/2)^2 + V^2) - D/2 is
  finite for any sign of D and reduces to V^2/D for D >> |V|; it is deliberately NOT used yet (it would change the oracle's
  values vs every past run)." [code comment's own word "oracle" = exact PT]. Diagnostics row per scored state at 1287-1288
  (`skipped_by_guard`), written to `scorer_diagnostics_<stem>.csv`.
  Also: the scorer loops `for det_idx, candidate_decimal in enumerate(snap.det_decimals)` (line 1257) = every determinant the
  label lists (exact PT without amplitude access gives each weight 1, line 1260) -> enumerates every determinant of each
  active label (contract issue for C2; flagged for the allocation reader).
- C4: `main.py:1460-1466` `--rotation_max_macro` default 1 ("Max micro-CASSCF (rotate + re-diag) cycles"); studies pass 20
  through pp_rot = analytical_max20; run tables store `rot_converged` and `rot_n_macro`.

## 12. C7 — statistics (CODE + DOC)

CODE: sqdlab/stats.py is byte-identical in MAIN (working tree) and CHEAP (`diff -q` says same). Lines 129-144, `paired_effect`:
    d = np.log(b) - np.log(a)
    n_nonzero = int(np.count_nonzero(d))
    out = {**power_warning(n_nonzero), **paired_power(d), 'n': len(d),
           'fold': float(np.exp(d.mean())) ...,
           'win_rate': float((d < 0).mean()) ..., 'p': np.nan}
    if len(d) >= 2:
        if not n_nonzero:
            out['p'] = 1.0
        else:
            out['p'] = float(stats.wilcoxon(d, method=stats.PermutationMethod(n_resamples=9999, random_state=0)).pvalue)
- Ties: `win_rate = (d < 0).mean()` over ALL pairs -> a tie (d == 0) counts as a non-win, i.e. like a loss.
- All-tied contrast: p = 1.0 (finite), so `bh_adjust` (lines 117-126, skips only non-finite p) keeps it in the family and makes
  the other q values more conservative.
- Partly tied contrast: scipy `wilcoxon` default zero_method = "wilcox" drops the zero differences (scipy behaviour, not
  verified by running); `power_warning` is called with n_nonzero.
- Non-positive errors: `paired_effect` raises ValueError (line 132-133) ("finite, positive errors"); `geometric_summary`
  returns NaN if any error <= 0 (line 19).
- Wrong-spin rows: no filter anywhere in sqdlab's analysis path. `sqdlab/analysis.py:43` only sets
  `S2_headline = S2_before.where(unrotated, S2_after)`; `sqdlab/diagnose.py:24-75` writes `spin_fractions.csv` (count of
  replicates in the target spin state; "<S^2> is within 1e-3 of S(S+1); a replicate with any wrong-spin run counts as wrong",
  figures.py:1210) for the heatmap; `sqdlab/benchmark.py:308` warns only on unknown spin. So wrong-spin rows are counted and
  drawn, not excluded.
DOC: bug ledger O-16 "Paired statistics: ties — OPEN (analysis)": same two facts, "checked in the code 2026-10-06. Wrong-spin
  rows are included in every statistic (O-2)". Handoff_2026-10-01 §6: also "3 replicates cannot give a significant exact
  Wilcoxon (smallest two-sided p = 0.25 at n = 3), and the clustered OLS needs 10 clusters (N2 has 9, Fe2S2 has 3), so every OLS
  row is descriptive"; "`rot_converged` is False for 566/576 N2 rows and 287/576 Fe2S2 rows (the 'after' level is mostly the
  20-macro-iteration cap)". O-35 (OPEN): ablation "Result" caption sentences pool rows that differ only in a panel-row knob.
  README #3 next step: "decide the tie and wrong-spin policy, fix, regenerate the reports, close the handoff".
What changed since: every QSENSE arm since 2026-10-21 is singlet-targeted (RAW: max |S2| 2.5e-15 in the 14o headline table),
  so wrong-spin rows now exist only in (i) the legacy important reruns (N2 2.50 A 1e4-1e5: 10 of 30 at R=3 ... 30 of 30 at
  R=12 on), (ii) baselines without targeting: HF-seeded HCI at N2 14o 2.50 A (row 45: 41 of 70 fine-grid thresholds not
  singlet, <S^2> up to 6.0; "Ratios to HCI read singlets only"), UCJ-SQD.
  With 3 replicates per cell the smallest two-sided Wilcoxon p is 0.25; the "p = 0.004" of row 37 pools 9 pairs (3 geometries x
  3 seeds), the smallest p 9 pairs allow (2/2^9 = 0.0039).

## 13. RAW spot-check 3: the R9-vs-R3 rule outcome (legacy important reruns, untargeted, fixed sectors, exact PT w/o amplitudes)

Records: MAIN/results/fe2s2/important_reruns/raw/fe2s2_CASSCF_sen0-2-4-6-8-10_angles-en-csf_window1_noenrichrounds_enrich_nosplitspins.csv
(1,320 rows; enforce_spin_symmetry False in all; 10 replicates) and
MAIN/results/n2/important_reruns/raw/n2_HF_sen0-2-4-6_angles-en-csf_window1_noenrichrounds_enrich_nosplitspins_pprot-analytical_max20.csv
(1,440 rows; enforce_spin_symmetry False; 5 replicates per geometry). pp rows, method en, amp_access False, after rotation;
geometric mean over replicates; helper spot_r9.py. wrong = |S2_after| > 1e-3.
| system | shots | err R=3 (mHa) | err R=9 (mHa) | R9/R3 err | R9/R3 dim | wrong-spin R3 / R9 |
| Fe2S2 | 1e4 | 0.479 | 0.394 | 0.82 | 0.79 | 0/10, 0/10 |
| Fe2S2 | 1e5 | 0.207 | 0.179 | 0.87 | 0.88 | 0, 0 |
| Fe2S2 | 1e6 | 0.0515 | 0.0433 | 0.84 | 0.95 | 0, 0 |
| Fe2S2 | 1e7 | 0.0158 | 0.0142 | 0.90 | 0.98 | 0, 0 |
| N2 1.10 A | 1e4/1e5/1e6/1e7 | 2.71/0.600/0.235/0.126 | 1.99/0.639/0.232/0.126 | 0.73/1.06/0.98/1.00 | 0.90/0.91/0.87/0.84 | 0 |
| N2 1.50 A | 1e4..1e7 | 4.21/1.92/0.793/0.609 | 4.49/1.76/0.819/0.625 | 1.07/0.92/1.03/1.03 | 0.83/0.88/0.84/0.91 | 0 |
| N2 2.50 A | 1e4 | 2.37 | 5.64 | 2.38 | 0.77 | 2 of 5, 5 of 5 |
| N2 2.50 A | 1e5 | 1.38 | 2.13 | 1.54 | 0.89 | 1 of 5, 4 of 5 |
| N2 2.50 A | 1e6 / 1e7 | 0.776 / 0.451 | 0.756 / 0.441 | 0.97 / 0.98 | 0.87 / 0.92 | 0, 0 |
=> RAW CONFIRMS the DOC outcome (Fe2S2: error x0.82-0.90, dimension x0.79-0.98, 10 seeds -> R = 9 passes both; N2: R = 9 error
   x2.38 / 1.54 at 2.50 A 1e4 / 1e5 -> fails).
   WANTED FINDING (conflict in what the rule's N2 outcome rests on): the two N2 cells that fail R = 9 are exactly the cells with
   wrong-spin final states (5 of 5 and 4 of 5 at R = 9 against 2 of 5 and 1 of 5 at R = 3), in runs WITHOUT spin targeting.
   Spin targeting is now always on (owner rule), so that failure mode is not part of the current method; in the other 10 N2
   cells R9/R3 error is 0.73-1.07 at dimension x0.83-0.92. The rule has NOT been re-evaluated on spin-targeted admission runs.
   Also the sign of the dimension effect flips with the method: legacy fixed sectors: more rounds -> SMALLER dimension
   (x0.77-0.98); admission (sections 9-10): more rounds -> LARGER dimension (x1.03-1.72).
   The Fe2S2 legacy errors at 1e7 (0.016 mHa) are far below the current capped headline (0.45 mHa at pi/4, 0.20 at pi/5):
   legacy runs capped only psi_ref's own rows (O-36 "Legacy runs ... 0.014-0.029 mHa at 1e7") and used all 512 states.

## 14. C1 — R = 9 under spin-targeted admission (DOC only; exploratory study of 2026-10-18, row 14)

Source: MAIN/experiments/spin_targeted_allocation_scorers_2026-10-16/README.md §"More rounds: R = 9 against R = 3"
(per-run rows `runs_R9.csv`; NOT spot-checked in RAW by me). Settings: D_res > 1e-6 admission, singlet targeting, fixed-reference
angles BEFORE the cap-all rule of 2026-10-20 and before psi_0 angles; N2 10o seniority-capped (0-2-4-6).
- Fe2S2 {10}, unrotated, 3 replicates, exact PT ("en"): R=9 error 0.173 / 0.118 / 0.109 mHa at 1e5 / 1e6 / 1e7; R9/R3 paired
  fold 0.34 (3/3), 0.42 (3/3), 0.49 (3/3). "Admitted states at the end: 104-117 at R = 3, 146-149 at R = 9. Dimension:
  11.5-14.6k at R = 3, 16.4-18.1k at R = 9." -> lower error, LARGER dimension ("confounded with admission reach", row 14).
- N2 10o after rotation, 3 replicates (cells * fewer): R9/R3 fold for en: 1.10 A 0.89 (2/3), 0.87 (3/3), 0.98 (2/2);
  1.50 A 0.94 (3/3), 0.94 (3/3), 1.02 (0/1); 2.50 A en missing (all 9 runs hit the cloud time limit); en_config at 2.50 A
  0.92 (3/3), 0.91 (3/3), 0.97 (2/3). "Admitted states are the same at R = 3 and R = 9 (107, 113 and 307...)".
- N2 14o, 1 replicate, 1e5 and 1e6 only, en: 1.10 A 0.98, 0.96; 1.50 A 1.03, 0.90. Admitted: 818-839 (R=3) vs 864-884 (R=9)
  at 1.10 A; 1016-1044 vs 1169-1191 at 1.50 A.
- Cost: "From R = 3 to R = 9 on the same machine (Fe2S2, N2 10o), en grows 5-18x"; N2 14o en at R = 9: 2264-6994 s per run.
- 7 runs missing; labelled exploratory.
=> There is NO R = 9 run under the current headline configuration (psi_0 angles, cap on every angle, no seniority cap, pi/5):
   CODE/CONFIG check: CHEAP/studies/*_end_to_end.toml and *_angle_cap_magnitudes.toml declare rounds = [3, 5] or [3] only
   (grep "rounds *=" over CHEAP/studies/*.toml; R = 9 appears only in legacy fe2s2.toml filters and the on-hold 22e16o sketch).

O-22 measurement text in that README (DOC): "None in any realistic setup: 0 candidates dropped by the en guard and 0
configurations below E0 in all Fe2S2 {10}, N2 10o (all geometries) and N2 14o runs. ... N2 2.50 A seeded {0}: E0 reaches the
closed-shell optimum in round 1, below every determinant diagonal. They appear only in the Fe2S2 {0} stress test, where E0 =
-115.837 Ha ... the en guard dropped 2,524-3,742 candidates per run, and en_config found 848-913 configurations below E0".

