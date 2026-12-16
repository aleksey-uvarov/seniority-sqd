# Review 2 (Fable 5.1, independent recomputation) of the final verdicts of the new loop, 2026-11-23

> Annotated 2026-11-23 at the owner's request: every threshold this review reports in Ha² (ε2, and the squared residual norm's score floor) also carries its square root in Ha in parentheses, the form admission is stated in since the owner's decision of that day (√D_res > √ε2; verdict page, section 0). Nothing else was changed; the scripts in the appendix are as written.

Reviewer 2 of two (`docs/handoff_2026-11-22_adversarial_review_of_the_final_verdicts.md`, "Reviewer 2"). Read-only except this file.
Started 2026-11-23 04:23 local. Scratch work (scripts, CSVs, test runs) in the session scratchpad
`/private/tmp/claude-501/-Users-rodrigo-Desktop-my-repos-seniority-sqd/f5d32297-a4e9-4748-a6a8-4ef1118772c3/scratchpad/review_fable/`;
the scripts' text is reproduced at the end of this file so the numbers can be redone after the scratchpad is gone.

Order kept: section 1 (recomputation) was written before the verdict page, the plan for b/epsilon rules, the verdict session's readout
scripts or reviewer 1's file were opened. Section 2 was written after reading the page; the time of that read is stated there.

## Summary for the owner (written last, 04:58; the whole review ran 04:23-05:00)

- **The page's numbers hold.** Every count and ratio I could recompute from the run records matches the page (section 2.1), with one
  exception: [2Fe-2S] "beats the headline at the same dimension" in every seed, 18 on the page against 21 here, and "both" 0 against 3: three
  configurations whose ratios are 0.99994 and 0.99999 in all 7 seeds, a tie that the last digit of the interpolation decides. The "beats" rule
  needs a tie band (section 2.2, item 1; question 2).
- **Policy (owner's question 1):** highest-scored state gets b (b_max), at every system, by the energy-for-the-shots criterion (b_min 0 of 7
  seeds at N2 1.10 A, 1.50 A and [2Fe-2S], 2 of 7 at 2.50 A; paired by seed, p = 0.016). The dimension criterion splits (b_min at 1.10 and
  2.50 A, b_max at 1.50 A, unscored at [2Fe-2S]), so the owner's rule as written separates the policies only at 1.50 A; which reading of the
  rule to apply is question 1 of section 6. The page's own [2Fe-2S] exception (b_min cheaper at 1.6 and 0.5 mHa) is the grid's lowest b_max
  level, not the policy: b_max at b = 10 (a new 7-seed run, test F) reaches 0.5 mHa with fewer shots than the cheapest b_min configuration.
  Best setting: exact PT (the residual norm within 5 %; its square root worse on both criteria at N2 and at 14o), b = 1e3-1e5 (1e3 at 1.10 A,
  1e5 at 1.50 A; nothing beats the headline at 2.50 A), epsilon_1 = 1e-6 or below, epsilon_2 = 1e-8 Ha² (1e-4 Ha) at [2Fe-2S] (irrelevant at N2).
- **epsilon_1, epsilon_2 for delta (question 2):** delta = 1.6 mHa: any epsilon_1 in 1e-4..1e-6 and any epsilon_2 at b >= 1e4 (10o, 7/7 at every
  system; at 14o only 1.10 and 1.50 A with epsilon_1 <= 1e-5, never 2.50 A). delta = 0.16 mHa: b = 1e5 with epsilon_1 <= 1e-5 at N2 1.10 and
  1.50 A (or b = 1e4 with epsilon_1 = 1e-8, 6 of 7, test N); unreachable at N2 2.50 A (10o: 0.19 mHa at best) and at 14o; at [2Fe-2S]
  epsilon_2 <= 1e-6 Ha² (1e-3 Ha) alone (floor 0.095 mHa; 0.010 at 1e-7 Ha² (3.2e-4 Ha), 0.003 at 1e-8 Ha² (1e-4 Ha)). **The thresholds do not map onto delta:** the N2 error at the stop is
  2-15,000 times epsilon_1 and is set by the shots the run spent (ratio to the fixed-N headline at the same shots 0.92-0.93 at every epsilon_1
  from 1e-4 to 1e-8), because the stop fires on one round whose lowering collapsed (3-25 x below the previous round; 5 of 14 test runs stopped
  on a round of lowering 0 to 6e-11 Ha). epsilon_2 is no lever at N2 (< 5 %) and the only lever at [2Fe-2S] (error = sum of D_res left
  outside / 0.5 Ha).
- **14o scorer:** 6 seeds per geometry; D3 (residual norm not squared) has the lower error in 18 of 18 pairs (GM 0.72 / 0.76 / 0.86, p = 0.031
  per geometry, the smallest possible) but spends 3.7-4.9 x the shots and is worse than exact PT on both criteria (1.36 / 1.25 / 1.23 at the
  same shots, 0 of 6; 1.79 at the same dimension at 1.10 A) and at matched shots along its own rounds (1.9 / 1.5 / 1.5, 6 of 6). Exact PT.
- **Explanation tests (section 4):** 10 verdicts; 6 tests run (T1, T2, T4 on records; F, N as 28 new 10o calls; the b = 100 record check), 5
  support the explanation given, 1 refutes the smooth-decay picture of the epsilon_1 stop (T1) and supports the fluctuation picture instead;
  4 proposed with cost, not run (HCI pruning, HCI spin, the 14o 2.50 A run, the rotation at 100 macro-iterations).
- **Reorganization (section 5):** all 28 moved folders are named in the READMEs; all 14 current studies load.

## 0. Sources and definitions used

- Run records: every run under the five sweep roots the studies name
  (`experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/first_runs_of_the_new_loop/sqdlab_layout/{n2_10o,fe2s2_10o,n2_14o}`,
  `.../grid_2026-11-20/sweep_root_{n2,fe2s2}`): the `param_sweep_results_*_sampleonly_*.jsonl` line (seed, policy knobs, `rounds_info`:
  rounds, shots used, stop reason) joined to the `param_sweep_results_*_full_*.jsonl` line of the same run folder and the same
  (seed, scorer, b, epsilon_1, epsilon_2, score floor) (`rotation_info.E_before`, `E_after`, `converged`; `Total SDs` = dimension).
  Where a key has several lines (the grid's first launch failed on an argument bug and was rerun), the last `status = success` line is used.
- Error after rotation = `E_after - E_ref`, E_ref the exact ground-state energy the reports carry (`csv/*_round_runs.csv`, column `E_ref`,
  one value per system: N2 10o 1.10/1.50/2.50 A: -109.048232 / -108.923020 / -108.757034 Ha; [2Fe-2S] -116.51718 Ha;
  N2 14o 1.10/1.50/2.50 A: -109.114736 / -108.992211 / -108.820523 Ha).
- Reference curves: the stored fixed-N headline (R = 5) as the report's cells (`csv/*_cells.csv`, rows `headline == True`: per system and
  shots budget, the geometric-mean error over its 5 seeds (3 at 14o) and the mean dimension); HCI as `csv/*_hci.csv` (per system and HCI seed,
  dimension and error per threshold). Both interpolated linearly in log-log between stored points; a run outside the stored range of the
  reference is "missing" on that criterion (neither a win nor a miss), as the handoff rules.
- Ratios (lower is better): err_after / headline error at the same shots used ("energy for the shots"); err_after / headline error at
  the same dimension; err_after / HCI (HF seed) error at the same dimension; err_after / HCI (AF seed) error at the same dimension
  ([2Fe-2S] only). Per configuration and system: geometric mean over seeds, k of n seeds with ratio < 1.
- Chemical accuracy: err_after <= 1.6 mHa; k of n seeds.
- The smallest two-sided p of a paired sign-flip test with n paired seeds is 2 / 2^n (one-sided 1 / 2^n).

## 1. Recomputation (written before reading the page)

Written 04:23-04:45 local, before the verdict page was opened (the page's mtime is 04:11; it was read at 04:46).

### 1.1 What was read, and the run counts

12,592 runs, every one with a sample-only and a full (post-processing) record; no run has a negative error after rotation. Counts per
study against the declarations: N2 10o first runs 285 (19 arms x 3 geometries x 5 seeds), [2Fe-2S] 10o first runs 95 (19 x 5), N2 14o
first runs 116 (A: 3 + 15 extra A2 = 24; B: 6 + 29 = 35, the B2 run of replicate 6 at 2.50 A missing; D: 6 + 15 extra D3 = 21; the rest 36 single
seeds), N2 10o grid 9,072 (108 b_max + 324 b_min configurations x 3 geometries x 7 seeds), [2Fe-2S] grid 3,024 (432 x 7). The grid's sample-only
record files hold 72 lines for 36 configurations: the first launch failed on an argument bug (`int('the closed')` in `main.py`, `--initial-sectors`)
and was rerun; the last `success` line per configuration is used. The reports' `csv/*_round_runs.csv` hold more rows (N2 10o 500, grid 9,288,
[2Fe-2S] 185 / 3,114, 14o 197) because they also list the reference studies' runs.

The 14o report regenerated at 03:55 holds the new seeds: in its `round_runs.csv`, A2 (b = 1e4) 6/6/6 seeds, D3 6/6/6, B1 6/6/6, B2 6/6/5
(1.10/1.50/2.50 A), the same counts as in the sweep root's records.

The orbital rotation (analytical, 20 macro-iterations) did not converge in 91-100 % of the N2 runs and 78-89 % of the [2Fe-2S] runs (its
`converged` flag); it lowers the error by 3-22 % (GM of err_after / err_before: N2 10o 0.95 / 0.88 / 0.78 at 1.10 / 1.50 / 2.50 A; 14o 0.91 /
0.86 / 0.92; [2Fe-2S] 0.84-0.97).

### 1.2 Evidence per configuration: the first runs (5 seeds at 10o; 14o as run)

Columns: GM over seeds of the error after rotation; k of n seeds at or below 1.6 mHa; mean dimension; GM shots used; each ratio as
"GM (k below 1 / seeds scored)", a dash where the run lies outside the reference's stored range in every seed.

**N2 (10e,10o), reference: stored headline R = 5 (1e4-1e7 shots, 2,149-9,163 determinants), HCI HF seed (109-13,643 determinants).**

| system | arm | setting | n | error GM (mHa) | max (mHa) | chem. acc. k/n | dim (mean) | shots GM | vs headline, same shots | vs headline, same dim | vs HCI HF, same dim |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.1 | A1 | b_max 1e3 | 5 | 1.29 | 1.93 | 2/5 | 2727 | 1.54e+04 | 0.83 (3/5) | 0.97 (3/5) | 30.68 (0/5) |
| 1.1 | A2 | b_max 1e4 | 5 | 0.364 | 0.461 | 5/5 | 4626 | 1.4e+05 | 0.92 (4/5) | 0.82 (5/5) | 41.54 (0/5) |
| 1.1 | A3 | b_max 1e5 | 5 | 0.108 | 0.134 | 5/5 | 7202 | 1.62e+06 | 0.98 (3/5) | 1.03 (2/5) | 56.42 (0/5) |
| 1.1 | A4 | b_min 1, floor | 5 | 2.16 | 2.56 | 0/5 | 2275 | 2.54e+04 | 1.92 (0/5) | 1.17 (2/4) | 34.02 (0/5) |
| 1.1 | A5 | b_min 10, floor | 5 | 0.761 | 1.26 | 5/5 | 3452 | 3.95e+05 | 3.31 (0/5) | 0.94 (3/5) | 34.99 (0/5) |
| 1.1 | A6 | b_min 100, floor | 5 | 0.209 | 0.221 | 5/5 | 5021 | 5.55e+06 | 3.67 (0/5) | 0.60 (5/5) | 30.78 (0/5) |
| 1.1 | A7 | b_min 1, no floor | 5 | 1.08 | 1.44 | 5/5 | 6978 | 8.24e+07 | - | 9.12 (0/5) | 504.38 (0/5) |
| 1.1 | A8 | b_min 10, no floor | 5 | 0.576 | 0.994 | 5/5 | 8617 | 4.08e+09 | - | 6.56 (0/2) | 787.68 (0/5) |
| 1.1 | B1 | b_max 1e4, e1 1e-4 | 5 | 0.52 | 0.761 | 5/5 | 4184 | 8.32e+04 | 0.98 (4/5) | 0.94 (4/5) | 43.51 (0/5) |
| 1.1 | B2 | b_max 1e4, e1 1e-6 | 5 | 0.25 | 0.268 | 5/5 | 5179 | 3.05e+05 | 0.95 (3/5) | 0.79 (5/5) | 40.71 (0/5) |
| 1.1 | B3 | b_min 10, e1 1e-4 | 5 | 0.761 | 1.26 | 5/5 | 3452 | 3.89e+05 | 3.29 (0/5) | 0.94 (3/5) | 34.99 (0/5) |
| 1.1 | B4 | b_min 10, e1 1e-6 | 5 | 0.761 | 1.26 | 5/5 | 3460 | 3.97e+05 | 3.32 (0/5) | 0.94 (3/5) | 35.21 (0/5) |
| 1.1 | C1 | b_max 1e4, e1 1e-6, e2 1e-7 Ha² (3.2e-4 Ha) | 5 | 0.249 | 0.267 | 5/5 | 5621 | 3.05e+05 | 0.95 (3/5) | 1.02 (2/5) | 52.30 (0/5) |
| 1.1 | C2 | b_max 1e5, e1 1e-6, e2 1e-7 Ha² (3.2e-4 Ha) | 5 | 0.0606 | 0.0698 | 5/5 | 8241 | 3.65e+06 | 0.85 (5/5) | 1.04 (1/5) | 60.17 (0/5) |
| 1.1 | D1 | b_max 1e4, sqrt(D_res) > 1e-3 | 5 | 0.364 | 0.461 | 5/5 | 4626 | 1.4e+05 | 0.92 (4/5) | 0.82 (5/5) | 41.54 (0/5) |
| 1.1 | D2 | b_max 1e4, residual norm | 5 | 0.372 | 0.436 | 5/5 | 4743 | 1.34e+05 | 0.92 (3/5) | 0.90 (4/5) | 45.89 (0/5) |
| 1.1 | D3 | b_max 1e4, residual norm not squared | 5 | 0.253 | 0.293 | 5/5 | 6995 | 5.15e+05 | 1.27 (0/5) | 2.14 (0/5) | 118.80 (0/5) |
| 1.1 | D4 | b_min 10, residual norm | 5 | 0.755 | 1.21 | 5/5 | 4782 | 4.84e+05 | 3.66 (0/5) | 1.89 (1/5) | 95.12 (0/5) |
| 1.1 | D5 | b_min 10, res. norm not squared | 5 | 2.31 | 2.77 | 0/5 | 4074 | 3e+04 | 2.28 (0/5) | 3.94 (0/5) | 177.63 (0/5) |
| 1.5 | A1 | b_max 1e3 | 5 | 1.06 | 1.37 | 5/5 | 5227 | 5.49e+04 | 0.83 (4/5) | 0.81 (4/5) | 23.02 (0/5) |
| 1.5 | A2 | b_max 1e4 | 5 | 0.36 | 0.407 | 5/5 | 7622 | 4.81e+05 | 0.92 (4/5) | 0.97 (4/5) | 35.00 (0/5) |
| 1.5 | A3 | b_max 1e5 | 5 | 0.097 | 0.11 | 5/5 | 9921 | 3.8e+06 | 0.76 (5/5) | 0.85 (5/5) | 39.56 (0/5) |
| 1.5 | A4 | b_min 1, floor | 5 | 17 | 18.2 | 0/5 | 3777 | 2.34e+05 | 29.03 (0/5) | 6.80 (0/4) | 140.73 (0/5) |
| 1.5 | A5 | b_min 10, floor | 5 | 2.61 | 16.3 | 1/5 | 6332 | 1.71e+06 | 13.43 (0/5) | 3.38 (0/5) | 112.39 (0/5) |
| 1.5 | A6 | b_min 100, floor | 5 | 0.509 | 2.26 | 4/5 | 8618 | 1.2e+07 | - | 2.32 (0/5) | 89.97 (0/5) |
| 1.5 | A7 | b_min 1, no floor | 5 | 16.6 | 17.7 | 0/5 | 7220 | 1.63e+08 | - | 35.07 (0/5) | 1244.65 (0/5) |
| 1.5 | A8 | b_min 10, no floor | 5 | 2.24 | 16.2 | 1/5 | 9793 | 4.01e+08 | - | 25.03 (0/4) | 846.64 (0/5) |
| 1.5 | B1 | b_max 1e4, e1 1e-4 | 5 | 0.651 | 0.8 | 5/5 | 6835 | 1.92e+05 | 0.99 (2/5) | 1.11 (1/5) | 37.70 (0/5) |
| 1.5 | B2 | b_max 1e4, e1 1e-6 | 5 | 0.276 | 0.372 | 5/5 | 8129 | 8.98e+05 | 1.01 (3/5) | 0.97 (3/5) | 36.65 (0/5) |
| 1.5 | B3 | b_min 10, e1 1e-4 | 5 | 2.63 | 16.3 | 1/5 | 6298 | 1.66e+06 | 13.35 (0/5) | 3.34 (0/5) | 111.28 (0/5) |
| 1.5 | B4 | b_min 10, e1 1e-6 | 5 | 2.58 | 16.3 | 1/5 | 6350 | 1.73e+06 | 13.37 (0/5) | 3.38 (0/5) | 112.28 (0/5) |
| 1.5 | C1 | b_max 1e4, e1 1e-6, e2 1e-7 Ha² (3.2e-4 Ha) | 5 | 0.259 | 0.372 | 5/5 | 8234 | 8.96e+05 | 0.94 (4/5) | 0.96 (2/5) | 36.45 (0/5) |
| 1.5 | C2 | b_max 1e5, e1 1e-6, e2 1e-7 Ha² (3.2e-4 Ha) | 5 | 0.0603 | 0.0749 | 5/5 | 10632 | 8.46e+06 | 0.74 (4/4) | 0.74 (4/4) | 38.80 (0/5) |
| 1.5 | D1 | b_max 1e4, sqrt(D_res) > 1e-3 | 5 | 0.36 | 0.407 | 5/5 | 7622 | 4.81e+05 | 0.92 (4/5) | 0.97 (4/5) | 35.00 (0/5) |
| 1.5 | D2 | b_max 1e4, residual norm | 5 | 0.349 | 0.445 | 5/5 | 7632 | 4.58e+05 | 0.87 (4/5) | 0.94 (4/5) | 34.00 (0/5) |
| 1.5 | D3 | b_max 1e4, residual norm not squared | 5 | 0.262 | 0.318 | 5/5 | 9699 | 1.16e+06 | 1.10 (1/5) | 2.07 (0/5) | 92.20 (0/5) |
| 1.5 | D4 | b_min 10, residual norm | 5 | 2.43 | 16.3 | 1/5 | 7218 | 1.27e+06 | 10.71 (0/5) | 5.13 (0/5) | 182.81 (0/5) |
| 1.5 | D5 | b_min 10, res. norm not squared | 5 | 3.84 | 17.8 | 1/5 | 6025 | 6.25e+04 | 3.20 (1/5) | 4.20 (0/5) | 135.87 (0/5) |
| 2.5 | A1 | b_max 1e3 | 5 | 0.957 | 1.03 | 5/5 | 5391 | 4.74e+04 | 1.04 (1/5) | 1.07 (0/5) | 30.62 (0/5) |
| 2.5 | A2 | b_max 1e4 | 5 | 0.718 | 0.771 | 5/5 | 6268 | 3.02e+05 | 1.26 (0/5) | 1.13 (1/5) | 41.25 (0/5) |
| 2.5 | A3 | b_max 1e5 | 5 | 0.248 | 0.308 | 5/5 | 8515 | 3.49e+06 | 1.00 (3/5) | 1.08 (1/5) | 61.56 (0/5) |
| 2.5 | A4 | b_min 1, floor | 5 | 50.9 | 89.7 | 0/5 | 3095 | 5.17e+05 | 106.58 (0/5) | - | 264.89 (0/5) |
| 2.5 | A5 | b_min 10, floor | 5 | 0.9 | 1.12 | 5/5 | 5441 | 5.65e+06 | 3.44 (0/4) | 1.03 (2/5) | 29.99 (0/5) |
| 2.5 | A6 | b_min 100, floor | 5 | 0.536 | 0.662 | 5/5 | 7482 | 5e+06 | 2.44 (0/5) | 1.42 (0/5) | 62.17 (0/5) |
| 2.5 | A7 | b_min 1, no floor | 5 | 50.2 | 89.1 | 0/5 | 7832 | 6.6e+09 | - | 160.32 (0/5) | 7832.13 (0/5) |
| 2.5 | A8 | b_min 10, no floor | 5 | 0.681 | 0.988 | 5/5 | 10236 | 1.56e+09 | - | - | 582.29 (0/5) |
| 2.5 | B1 | b_max 1e4, e1 1e-4 | 5 | 0.776 | 0.895 | 5/5 | 6099 | 2.07e+05 | 1.21 (0/5) | 1.13 (1/5) | 40.05 (0/5) |
| 2.5 | B2 | b_max 1e4, e1 1e-6 | 5 | 0.572 | 0.748 | 5/5 | 6560 | 6.37e+05 | 1.28 (0/5) | 1.03 (2/5) | 39.33 (0/5) |
| 2.5 | B3 | b_min 10, e1 1e-4 | 5 | 0.9 | 1.12 | 5/5 | 5441 | 5.65e+06 | 3.44 (0/4) | 1.03 (2/5) | 29.99 (0/5) |
| 2.5 | B4 | b_min 10, e1 1e-6 | 5 | 0.895 | 1.12 | 5/5 | 5459 | 5.69e+06 | 3.42 (0/4) | 1.02 (2/5) | 30.17 (0/5) |
| 2.5 | C1 | b_max 1e4, e1 1e-6, e2 1e-7 Ha² (3.2e-4 Ha) | 5 | 0.56 | 0.676 | 5/5 | 6941 | 6.74e+05 | 1.27 (0/5) | 1.19 (1/5) | 48.24 (0/5) |
| 2.5 | C2 | b_max 1e5, e1 1e-6, e2 1e-7 Ha² (3.2e-4 Ha) | 5 | 0.222 | 0.264 | 5/5 | 9037 | 4.92e+06 | 1.00 (3/5) | 1.16 (1/4) | 80.47 (0/5) |
| 2.5 | D1 | b_max 1e4, sqrt(D_res) > 1e-3 | 5 | 0.718 | 0.771 | 5/5 | 6268 | 3.02e+05 | 1.26 (0/5) | 1.13 (1/5) | 41.25 (0/5) |
| 2.5 | D2 | b_max 1e4, residual norm | 5 | 0.686 | 0.782 | 5/5 | 6505 | 3.62e+05 | 1.28 (0/5) | 1.21 (1/5) | 45.66 (0/5) |
| 2.5 | D3 | b_max 1e4, residual norm not squared | 5 | 0.627 | 0.702 | 5/5 | 7933 | 7.83e+05 | 1.50 (0/5) | 2.08 (0/5) | 99.10 (0/5) |
| 2.5 | D4 | b_min 10, residual norm | 5 | 1 | 1.21 | 5/5 | 6503 | 8.36e+05 | 2.45 (0/5) | 1.76 (0/5) | 66.47 (0/5) |
| 2.5 | D5 | b_min 10, res. norm not squared | 5 | 2 | 10.8 | 4/5 | 5590 | 3.87e+04 | 2.10 (0/5) | 2.37 (0/5) | 72.95 (0/5) |

Reading: at 1.10 and 1.50 A the b_max arms with exact PT or the residual norm (A1-A3, B1, B2, C1, C2, D1, D2) beat the headline at the same
shots by 2-25 % (GM 0.74-0.98), most of them also at the same dimension; at 2.50 A nothing beats the headline but A3 (0.996, 3/5), and most
b_max arms are 4-26 % worse at the same shots. No N2 arm comes near HCI at the same dimension (ratios 23-800: HCI with the same number of
determinants is 20-60 times more accurate than any of our subspaces; the known "HCI is smaller at equal energy" of the but_why notebook). The
b_min arms (A4-A8, B3, B4, D4, D5) are 2-100 times worse than the headline at the same shots wherever scored, and the no-floor ones (A7, A8)
spend 1e8-4e9 shots (the highest-scored state gets score_max / score_min x b). Chemical accuracy in every seed: every b_max arm except A1 at
1.10 A (2/5); A4 (b_min 1) never, D5 never at 1.10 A, A7 never at 1.50 and 2.50 A.

**[2Fe-2S] (10e,10o), CASSCF frame; references: headline R = 5 (1e3-1e7 shots, 9,270-18,652 determinants), HCI HF (2,169-20,104) and AF
(6,009-29,587 determinants).**

| system | arm | setting | n | error GM (mHa) | max (mHa) | chem. acc. k/n | dim (mean) | shots GM | vs headline, same shots | vs headline, same dim | vs HCI HF, same dim | vs HCI AF, same dim |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| fe2s2 | A1 | b_max 1e3 | 5 | 0.0993 | 0.103 | 5/5 | 18545 | 4.11e+04 | 0.91 (5/5) | 1.03 (0/5) | 0.22 (5/5) | 0.56 (5/5) |
| fe2s2 | A2 | b_max 1e4 | 5 | 0.0961 | 0.0979 | 5/5 | 18604 | 2.69e+05 | 1.00 (3/5) | 1.01 (1/4) | 0.22 (5/5) | 0.54 (5/5) |
| fe2s2 | A3 | b_max 1e5 | 5 | 0.0946 | 0.0946 | 5/5 | 18641 | 2.01e+06 | 1.00 (0/5) | 1.00 (4/5) | 0.22 (5/5) | 0.54 (5/5) |
| fe2s2 | A4 | b_min 1, floor | 5 | 0.204 | 0.215 | 5/5 | 15019 | 2.3e+04 | 1.73 (0/5) | 1.17 (0/5) | 0.23 (5/5) | 0.73 (5/5) |
| fe2s2 | A5 | b_min 10, floor | 5 | 0.133 | 0.14 | 5/5 | 17192 | 2.17e+05 | 1.37 (0/5) | 1.00 (2/5) | 0.21 (5/5) | 0.63 (5/5) |
| fe2s2 | A6 | b_min 100, floor | 5 | 0.104 | 0.105 | 5/5 | 18259 | 2.16e+06 | 1.10 (0/5) | 1.01 (2/5) | 0.22 (5/5) | 0.57 (5/5) |
| fe2s2 | A7 | b_min 1, no floor | 5 | 0.1 | 0.108 | 5/5 | 18493 | 9.71e+04 | 0.97 (5/5) | 1.03 (0/3) | 0.22 (5/5) | 0.56 (5/5) |
| fe2s2 | A8 | b_min 10, no floor | 5 | 0.0946 | 0.0946 | 5/5 | 18633 | 2.9e+06 | 1.00 (3/4) | 1.00 (5/5) | 0.22 (5/5) | 0.54 (5/5) |
| fe2s2 | B1 | b_max 1e4, e1 1e-4 | 5 | 0.0961 | 0.0979 | 5/5 | 18604 | 2.69e+05 | 1.00 (3/5) | 1.01 (1/4) | 0.22 (5/5) | 0.54 (5/5) |
| fe2s2 | B2 | b_max 1e4, e1 1e-6 | 5 | 0.095 | 0.096 | 5/5 | 18667 | 3.01e+05 | 0.99 (5/5) | 1.00 (2/2) | 0.22 (5/5) | 0.54 (5/5) |
| fe2s2 | B3 | b_min 10, e1 1e-4 | 5 | 0.138 | 0.143 | 5/5 | 16977 | 2.17e+05 | 1.42 (0/5) | 1.01 (2/5) | 0.21 (5/5) | 0.63 (5/5) |
| fe2s2 | B4 | b_min 10, e1 1e-6 | 5 | 0.125 | 0.13 | 5/5 | 17400 | 2.18e+05 | 1.29 (0/5) | 0.96 (4/5) | 0.21 (5/5) | 0.61 (5/5) |
| fe2s2 | C1 | b_max 1e4, e1 1e-6, e2 1e-7 Ha² (3.2e-4 Ha) | 5 | 0.0103 | 0.0116 | 5/5 | 35482 | 3.64e+05 | 0.11 (5/5) | - | - | - |
| fe2s2 | C2 | b_max 1e5, e1 1e-6, e2 1e-7 Ha² (3.2e-4 Ha) | 5 | 0.00863 | 0.00878 | 5/5 | 35865 | 2.36e+06 | 0.09 (5/5) | - | - | - |
| fe2s2 | D1 | b_max 1e4, sqrt(D_res) > 1e-3 | 5 | 0.0961 | 0.0979 | 5/5 | 18604 | 2.69e+05 | 1.00 (3/5) | 1.01 (1/4) | 0.22 (5/5) | 0.54 (5/5) |
| fe2s2 | D2 | b_max 1e4, residual norm | 5 | 0.0953 | 0.0976 | 5/5 | 18634 | 2.63e+05 | 0.99 (4/5) | 1.00 (2/3) | 0.22 (5/5) | 0.54 (5/5) |
| fe2s2 | D3 | b_max 1e4, residual norm not squared | 5 | 0.0951 | 0.0958 | 5/5 | 18652 | 4.08e+05 | 0.99 (5/5) | 1.00 (2/4) | 0.22 (5/5) | 0.54 (5/5) |
| fe2s2 | D4 | b_min 10, residual norm | 5 | 0.146 | 0.157 | 5/5 | 16838 | 1.96e+05 | 1.50 (0/5) | 1.05 (0/5) | 0.21 (5/5) | 0.66 (5/5) |
| fe2s2 | D5 | b_min 10, res. norm not squared | 5 | 0.163 | 0.174 | 5/5 | 16562 | 7.87e+03 | 1.09 (0/5) | 1.13 (0/5) | 0.22 (5/5) | 0.71 (5/5) |

Reading: at epsilon_2 = 1e-6 Ha^2 (1e-3 Ha) every arm ends at 0.095-0.20 mHa, the headline's own floor (its 1e5-1e7 shot cells sit at 0.095-0.098 mHa);
so "beats the headline at the same shots" is a 0-10 % effect (A1 0.91, A7 0.97, B2 0.99, D3 0.99) that comes from stopping earlier on the flat
part of the headline curve, and C1 / C2 (epsilon_2 = 1e-7 Ha² (3.2e-4 Ha)) beat it 10-fold (0.107, 0.091; 0.0103 and 0.0086 mHa) by lifting that floor,
at twice the dimension (35,500-35,900, outside every stored dimension range, so unscored there). Every scored arm beats both HCI seeds at the
same dimension (HF 0.21-0.23, AF 0.54-0.73, 5/5 each). Chemical accuracy: every arm, every seed.

**N2 (10e,14o), CSF window 0-13; references: headline R = 5 at 1e5-1e7 shots (3 seeds; 36,866-231,105 determinants), HCI HF (295-94,983
determinants).** Seeds: 6 for A2, D3, B1 (1.10, 1.50, 2.50 A) and B2 (1.10, 1.50 A), 5 for B2 at 2.50 A, 1 for every other arm.

| system | arm | setting | n | error GM (mHa) | max (mHa) | chem. acc. k/n | dim (mean) | shots GM | vs headline, same shots | vs headline, same dim | vs HCI HF, same dim |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.1 | A1 | b_max 1e3 | 1 | 1.87 | 1.87 | 0/1 | 33390 | 1.05e+05 | 0.95 (1/1) | - | - |
| 1.1 | A2 | b_max 1e4 | 6 | 0.951 | 1.15 | 6/6 | 57281 | 7.48e+05 | 1.01 (2/6) | 0.86 (6/6) | - |
| 1.1 | A3 | b_max 1e5 | 1 | 0.376 | 0.376 | 1/1 | 103564 | 6.84e+06 | 0.97 (1/1) | 0.82 (1/1) | - |
| 1.1 | A4 | b_min 1, floor | 1 | 4.64 | 4.64 | 0/1 | 17406 | 2.66e+05 | 3.36 (0/1) | - | 10.74 (0/1) |
| 1.1 | A5 | b_min 10, floor | 1 | 2.72 | 2.72 | 0/1 | 26908 | 2.26e+06 | 4.48 (0/1) | - | 12.05 (0/1) |
| 1.1 | A6 | b_min 100, floor | 1 | 0.945 | 0.945 | 1/1 | 55128 | 1.37e+07 | - | 0.82 (1/1) | - |
| 1.1 | A7 | b_min 1, no floor | 1 | 3.98 | 3.98 | 0/1 | 132003 | 3.2e+09 | - | - | - |
| 1.1 | A8 | b_min 10, no floor | 1 | 2.36 | 2.36 | 0/1 | 221803 | 5.12e+11 | - | - | - |
| 1.1 | B1 | b_max 1e4, e1 1e-4 | 6 | 1.58 | 1.83 | 3/6 | 45177 | 2.07e+05 | 1.04 (2/6) | 1.04 (2/6) | - |
| 1.1 | B2 | b_max 1e4, e1 1e-6 | 6 | 0.682 | 0.829 | 6/6 | 66956 | 1.87e+06 | 1.04 (0/6) | 0.76 (6/6) | - |
| 1.1 | B3 | b_min 10, e1 1e-4 | 1 | 2.74 | 2.74 | 0/1 | 26632 | 2.2e+06 | 4.45 (0/1) | - | 11.92 (0/1) |
| 1.1 | B4 | b_min 10, e1 1e-6 | 1 | 2.69 | 2.69 | 0/1 | 27165 | 2.42e+06 | 4.56 (0/1) | - | 12.09 (0/1) |
| 1.1 | C1 | b_max 1e4, e1 1e-6, e2 1e-7 Ha² (3.2e-4 Ha) | 1 | 0.567 | 0.567 | 1/1 | 113644 | 2.43e+06 | 0.96 (1/1) | 1.43 (0/1) | - |
| 1.1 | C2 | b_max 1e5, e1 1e-6, e2 1e-7 Ha² (3.2e-4 Ha) | 1 | 0.201 | 0.201 | 1/1 | 182190 | 1.77e+07 | - | - | - |
| 1.1 | D1 | b_max 1e4, sqrt(D_res) > 1e-3 | 1 | 1.15 | 1.15 | 1/1 | 54413 | 5.93e+05 | 1.12 (0/1) | 0.97 (1/1) | - |
| 1.1 | D2 | b_max 1e4, residual norm | 1 | 1.31 | 1.31 | 1/1 | 53718 | 3.91e+05 | 1.09 (0/1) | 1.09 (0/1) | - |
| 1.1 | D3 | b_max 1e4, residual norm not squared | 6 | 0.68 | 0.772 | 6/6 | 116638 | 3.63e+06 | 1.36 (0/6) | 1.79 (0/6) | - |
| 1.1 | D4 | b_min 10, residual norm | 1 | 2.56 | 2.56 | 0/1 | 51700 | 3.22e+06 | 4.86 (0/1) | 2.02 (0/1) | - |
| 1.1 | D5 | b_min 10, res. norm not squared | 1 | 4.59 | 4.59 | 0/1 | 46073 | 1.66e+05 | 2.78 (0/1) | 3.11 (0/1) | - |
| 1.5 | A1 | b_max 1e3 | 1 | 2.49 | 2.49 | 0/1 | 68811 | 2.06e+05 | 0.87 (1/1) | 0.73 (1/1) | - |
| 1.5 | A2 | b_max 1e4 | 6 | 1.14 | 1.26 | 6/6 | 125999 | 2.45e+06 | 0.99 (3/6) | 0.80 (6/6) | - |
| 1.5 | A3 | b_max 1e5 | 1 | 0.431 | 0.431 | 1/1 | 212546 | 2.35e+07 | - | - | - |
| 1.5 | A4 | b_min 1, floor | 1 | 22.7 | 22.7 | 0/1 | 33586 | 4.53e+05 | 10.46 (0/1) | - | 31.46 (0/1) |
| 1.5 | A5 | b_min 10, floor | 1 | 13.6 | 13.6 | 0/1 | 51865 | 4.06e+06 | 14.42 (0/1) | - | - |
| 1.5 | A6 | b_min 100, floor | 1 | 0.743 | 0.743 | 1/1 | 130291 | 1.98e+07 | - | 0.55 (1/1) | - |
| 1.5 | A7 | b_min 1, no floor | 1 | 21.4 | 21.4 | 0/1 | 520355 | 4.02e+15 | - | - | - |
| 1.5 | A8 | b_min 10, no floor | 1 | 12.9 | 12.9 | 0/1 | 452211 | 9e+13 | - | - | - |
| 1.5 | B1 | b_max 1e4, e1 1e-4 | 6 | 2.16 | 2.97 | 0/6 | 96638 | 5.31e+05 | 1.05 (0/6) | 1.02 (3/6) | - |
| 1.5 | B2 | b_max 1e4, e1 1e-6 | 6 | 0.747 | 0.823 | 6/6 | 149837 | 6.64e+06 | 0.96 (4/6) | 0.70 (6/6) | - |
| 1.5 | B3 | b_min 10, e1 1e-4 | 1 | 13.6 | 13.6 | 0/1 | 51579 | 3.91e+06 | 14.21 (0/1) | - | - |
| 1.5 | B4 | b_min 10, e1 1e-6 | 1 | 13.5 | 13.5 | 0/1 | 52448 | 4.8e+06 | 15.31 (0/1) | - | - |
| 1.5 | C1 | b_max 1e4, e1 1e-6, e2 1e-7 Ha² (3.2e-4 Ha) | 1 | 0.635 | 0.635 | 1/1 | 205789 | 9.3e+06 | 0.93 (1/1) | - | - |
| 1.5 | C2 | b_max 1e5, e1 1e-6, e2 1e-7 Ha² (3.2e-4 Ha) | 1 | 0.303 | 0.303 | 1/1 | 297011 | 4.67e+07 | - | - | - |
| 1.5 | D1 | b_max 1e4, sqrt(D_res) > 1e-3 | 1 | 1.17 | 1.17 | 1/1 | 128071 | 2.56e+06 | 1.03 (0/1) | 0.84 (1/1) | - |
| 1.5 | D2 | b_max 1e4, residual norm | 1 | 1.25 | 1.25 | 1/1 | 128812 | 1.87e+06 | 0.98 (1/1) | 0.91 (1/1) | - |
| 1.5 | D3 | b_max 1e4, residual norm not squared | 6 | 0.864 | 1.01 | 6/6 | 224928 | 9.05e+06 | 1.25 (0/5) | - | - |
| 1.5 | D4 | b_min 10, residual norm | 1 | 13.3 | 13.3 | 0/1 | 102405 | 6.36e+06 | 16.85 (0/1) | 6.83 (0/1) | - |
| 1.5 | D5 | b_min 10, res. norm not squared | 1 | 15 | 15 | 0/1 | 91835 | 4.12e+05 | 6.70 (0/1) | 6.60 (0/1) | - |
| 2.5 | A1 | b_max 1e3 | 1 | 4.48 | 4.48 | 0/1 | 107028 | 1.56e+05 | 0.74 (1/1) | 0.70 (1/1) | - |
| 2.5 | A2 | b_max 1e4 | 6 | 3.41 | 3.83 | 0/6 | 170293 | 1.63e+06 | 0.97 (4/6) | 0.91 (6/6) | - |
| 2.5 | A3 | b_max 1e5 | 1 | 1.77 | 1.77 | 0/1 | 248659 | 1.72e+07 | - | - | - |
| 2.5 | A4 | b_min 1, floor | 1 | 101 | 101 | 0/1 | 50824 | 1.67e+06 | 28.80 (0/1) | - | 106.53 (0/1) |
| 2.5 | A5 | b_min 10, floor | 1 | 3.77 | 3.77 | 0/1 | 124680 | 3.43e+06 | 1.27 (0/1) | 0.70 (1/1) | - |
| 2.5 | A6 | b_min 100, floor | 1 | 2.27 | 2.27 | 0/1 | 187866 | 1.34e+07 | - | 0.70 (1/1) | - |
| 2.5 | A7 | b_min 1, no floor | 1 | 101 | 101 | 0/1 | 523336 | 4.36e+14 | - | - | - |
| 2.5 | A8 | b_min 10, no floor | 1 | 1.81 | 1.81 | 0/1 | 589681 | 3.62e+12 | - | - | - |
| 2.5 | B1 | b_max 1e4, e1 1e-4 | 6 | 4.21 | 4.46 | 0/6 | 155067 | 7.07e+05 | 0.99 (3/6) | 1.00 (3/6) | - |
| 2.5 | B2 | b_max 1e4, e1 1e-6 | 5 | 2.64 | 2.95 | 0/5 | 186802 | 3.94e+06 | 0.92 (5/5) | 0.81 (5/5) | - |
| 2.5 | B3 | b_min 10, e1 1e-4 | 1 | 4.09 | 4.09 | 0/1 | 121072 | 3.19e+06 | 1.35 (0/1) | 0.73 (1/1) | - |
| 2.5 | B4 | b_min 10, e1 1e-6 | 1 | 3.54 | 3.54 | 0/1 | 125935 | 3.67e+06 | 1.21 (0/1) | 0.66 (1/1) | - |
| 2.5 | C1 | b_max 1e4, e1 1e-6, e2 1e-7 Ha² (3.2e-4 Ha) | 1 | 2.8 | 2.8 | 0/1 | 224307 | 3.4e+06 | 0.94 (1/1) | 1.14 (0/1) | - |
| 2.5 | C2 | b_max 1e5, e1 1e-6, e2 1e-7 Ha² (3.2e-4 Ha) | 1 | 1.38 | 1.38 | 1/1 | 325670 | 3.17e+07 | - | - | - |
| 2.5 | D1 | b_max 1e4, sqrt(D_res) > 1e-3 | 1 | 3.35 | 3.35 | 0/1 | 169523 | 1.65e+06 | 0.96 (1/1) | 0.88 (1/1) | - |
| 2.5 | D2 | b_max 1e4, residual norm | 1 | 3.36 | 3.36 | 0/1 | 174771 | 1.71e+06 | 0.97 (1/1) | 0.93 (1/1) | - |
| 2.5 | D3 | b_max 1e4, residual norm not squared | 6 | 2.91 | 3.31 | 0/6 | 266157 | 7.55e+06 | 1.23 (0/4) | - | - |
| 2.5 | D4 | b_min 10, residual norm | 1 | 3.37 | 3.37 | 0/1 | 212968 | 3.66e+06 | 1.15 (0/1) | 1.27 (0/1) | - |
| 2.5 | D5 | b_min 10, res. norm not squared | 1 | 5.47 | 5.47 | 0/1 | 174947 | 3.96e+05 | 1.12 (0/1) | 1.52 (0/1) | - |

Reading: with 6 seeds, A2 (exact PT, b = 1e4) ties the headline at the same shots (1.01 / 0.99 / 0.97; 2, 3, 4 of 6 below 1) and beats it at the
same dimension (0.86 / 0.80 / 0.91, 6/6 each); B2 (epsilon_1 = 1e-6) the same at the same shots (1.04 / 0.96 / 0.92) and better at the same
dimension (0.76 / 0.70 / 0.81, 6/6 and 5/5); B1 (1e-4) ties both (1.04 / 1.05 / 0.99; 1.04 / 1.02 / 0.995); D3 is 23-36 % worse at the same
shots (0/6 everywhere) and 79 % worse at the same dimension at 1.10 A (unscored at 1.50 and 2.50 A: 218,000-266,000 determinants lie above the
headline's stored range). HCI is unscored for nearly every arm (our 14o subspaces are larger than HCI's largest stored point); where scored
(b_min at 1.10 A) HCI is 11-12 times better. Chemical accuracy at 1.10 and 1.50 A: A2, B2, D3 in 6/6; B1 in 3/6 at 1.10 A and 0/6 at 1.50 A. At
2.50 A no arm reaches it in any seed (A2 3.4 mHa, B2 2.6, D3 2.9, B1 4.2 mHa; C2's single seed 1.38 mHa is the only 14o run at 2.50 A under
1.6 mHa, at 1.8e7 shots and 326,000 determinants).

### 1.3 The 10o grid (7 seeds): the shot allocation policy and its best setting

Configurations: b_max (highest-scored state gets b) x {exact PT, residual norm, residual norm not squared} x b {1e2, 1e3, 1e4, 1e5} x
epsilon_1 {1e-4, 1e-5, 1e-6} x epsilon_2 {1e-6, 1e-7, 1e-8} Ha² ({1e-3, 3.2e-4, 1e-4} Ha) = 108; b_min (lowest-scored funded state gets b) adds three score floors and
b {1, 10, 100, 1000} = 324. The full per-configuration table is `grid_config_summary.csv` in the scratch folder (432 x 4 systems rows); the
exact-PT, epsilon_2 = 1e-6 Ha² (1e-3 Ha) slice of b_max:

| system | b | floor | eps1 | error GM (mHa) | chem k/7 | shots GM | dim | vs headline, same shots | vs headline, same dim | vs HCI HF, same dim | vs HCI AF, same dim |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.1 | 100 | - | 1e-06 | 5.2 | 0/7 | 1.77e+03 | 648 | - | - | 9.69 (0/7) | - |
| 1.1 | 100 | - | 1e-05 | 5.58 | 0/7 | 1.41e+03 | 611 | - | - | 9.58 (0/7) | - |
| 1.1 | 100 | - | 0.0001 | 6.92 | 0/7 | 820 | 498 | - | - | 9.65 (0/7) | - |
| 1.1 | 1000 | - | 1e-06 | 0.883 | 7/7 | 2.69e+04 | 3162 | 0.81 (5/7) | 0.91 (5/7) | 31.23 (0/7) | - |
| 1.1 | 1000 | - | 1e-05 | 1.42 | 3/7 | 1.5e+04 | 2620 | 0.90 (3/7) | 1.00 (4/7) | 30.75 (0/7) | - |
| 1.1 | 1000 | - | 0.0001 | 2.06 | 1/7 | 8.13e+03 | 2093 | - | 0.95 (2/3) | 26.87 (0/7) | - |
| 1.1 | 10000 | - | 1e-06 | 0.252 | 7/7 | 2.87e+05 | 5102 | 0.93 (5/7) | 0.76 (7/7) | 39.05 (0/7) | - |
| 1.1 | 10000 | - | 1e-05 | 0.356 | 7/7 | 1.45e+05 | 4636 | 0.92 (6/7) | 0.81 (7/7) | 40.85 (0/7) | - |
| 1.1 | 10000 | - | 0.0001 | 0.528 | 7/7 | 8.31e+04 | 4143 | 1.00 (5/7) | 0.93 (6/7) | 42.81 (0/7) | - |
| 1.1 | 100000 | - | 1e-06 | 0.0605 | 7/7 | 3.55e+06 | 7753 | 0.84 (7/7) | 0.79 (7/7) | 44.74 (0/7) | - |
| 1.1 | 100000 | - | 1e-05 | 0.103 | 7/7 | 1.72e+06 | 7281 | 0.97 (4/7) | 1.03 (3/7) | 56.80 (0/7) | - |
| 1.1 | 100000 | - | 0.0001 | 0.174 | 7/7 | 9.31e+05 | 6896 | 1.18 (1/7) | 1.38 (0/7) | 76.99 (0/7) | - |
| 1.5 | 100 | - | 1e-06 | 3.85 | 0/7 | 5.83e+03 | 2182 | - | - | 8.38 (0/7) | - |
| 1.5 | 100 | - | 1e-05 | 4.55 | 0/7 | 4.4e+03 | 1920 | - | - | 7.88 (0/7) | - |
| 1.5 | 100 | - | 0.0001 | 7.11 | 0/7 | 2.53e+03 | 1424 | - | - | 7.34 (0/7) | - |
| 1.5 | 1000 | - | 1e-06 | 0.914 | 7/7 | 7.28e+04 | 5388 | 0.82 (7/7) | 0.74 (7/7) | 22.10 (0/7) | - |
| 1.5 | 1000 | - | 1e-05 | 1.14 | 7/7 | 4.84e+04 | 5076 | 0.84 (6/7) | 0.82 (6/7) | 22.26 (0/7) | - |
| 1.5 | 1000 | - | 0.0001 | 1.92 | 1/7 | 2.03e+04 | 4232 | 0.91 (6/7) | 0.93 (5/7) | 21.53 (0/7) | - |
| 1.5 | 10000 | - | 1e-06 | 0.26 | 7/7 | 9.19e+05 | 8207 | 0.96 (5/7) | 0.95 (5/7) | 36.13 (0/7) | - |
| 1.5 | 10000 | - | 1e-05 | 0.364 | 7/7 | 4.56e+05 | 7582 | 0.91 (6/7) | 0.96 (5/7) | 34.50 (0/7) | - |
| 1.5 | 10000 | - | 0.0001 | 0.627 | 7/7 | 1.96e+05 | 6864 | 0.97 (3/7) | 1.09 (2/7) | 36.98 (0/7) | - |
| 1.5 | 100000 | - | 1e-06 | 0.0659 | 7/7 | 8.17e+06 | 10545 | 0.76 (6/6) | 0.76 (6/6) | 40.18 (0/7) | - |
| 1.5 | 100000 | - | 1e-05 | 0.1 | 7/7 | 3.88e+06 | 9927 | 0.80 (7/7) | 0.89 (7/7) | 41.16 (0/7) | - |
| 1.5 | 100000 | - | 0.0001 | 0.204 | 7/7 | 1.7e+06 | 9103 | 1.05 (1/7) | 1.20 (1/7) | 48.07 (0/7) | - |
| 2.5 | 100 | - | 1e-06 | 1.43 | 7/7 | 7.05e+03 | 3479 | - | - | 10.23 (0/7) | - |
| 2.5 | 100 | - | 1e-05 | 1.47 | 7/7 | 5.81e+03 | 3387 | - | - | 9.57 (0/7) | - |
| 2.5 | 100 | - | 0.0001 | 1.73 | 0/7 | 3.29e+03 | 2837 | - | - | 7.30 (0/7) | - |
| 2.5 | 1000 | - | 1e-06 | 0.931 | 7/7 | 5.79e+04 | 5435 | 1.05 (2/7) | 1.05 (1/7) | 30.63 (0/7) | - |
| 2.5 | 1000 | - | 1e-05 | 0.965 | 7/7 | 4.42e+04 | 5356 | 1.04 (1/7) | 1.07 (0/7) | 30.22 (0/7) | - |
| 2.5 | 1000 | - | 0.0001 | 1.12 | 7/7 | 2.49e+04 | 5018 | 1.10 (0/7) | 1.13 (0/7) | 28.49 (0/7) | - |
| 2.5 | 10000 | - | 1e-06 | 0.556 | 7/7 | 6.46e+05 | 6590 | 1.25 (0/7) | 1.02 (3/7) | 38.96 (0/7) | - |
| 2.5 | 10000 | - | 1e-05 | 0.687 | 7/7 | 3.29e+05 | 6321 | 1.24 (0/7) | 1.11 (1/7) | 40.79 (0/7) | - |
| 2.5 | 10000 | - | 0.0001 | 0.778 | 7/7 | 2.06e+05 | 6106 | 1.21 (0/7) | 1.14 (1/7) | 40.33 (0/7) | - |
| 2.5 | 100000 | - | 1e-06 | 0.234 | 7/7 | 5.03e+06 | 8685 | 1.07 (3/7) | 1.10 (1/7) | 65.80 (0/7) | - |
| 2.5 | 100000 | - | 1e-05 | 0.262 | 7/7 | 3.6e+06 | 8504 | 1.06 (3/7) | 1.14 (1/7) | 64.37 (0/7) | - |
| 2.5 | 100000 | - | 0.0001 | 0.371 | 7/7 | 1.9e+06 | 8036 | 1.20 (0/7) | 1.29 (0/7) | 63.61 (0/7) | - |
| fe2s2 | 100 | - | 1e-06 | 0.109 | 7/7 | 1.16e+04 | 18146 | 0.84 (7/7) | 1.02 (0/7) | 0.22 (7/7) | 0.58 (7/7) |
| fe2s2 | 100 | - | 1e-05 | 0.118 | 7/7 | 7.61e+03 | 17835 | 0.78 (7/7) | 1.02 (1/7) | 0.22 (7/7) | 0.61 (7/7) |
| fe2s2 | 100 | - | 0.0001 | 0.138 | 7/7 | 5.34e+03 | 17215 | 0.75 (7/7) | 1.05 (0/7) | 0.22 (7/7) | 0.65 (7/7) |
| fe2s2 | 1000 | - | 1e-06 | 0.0971 | 7/7 | 5.15e+04 | 18627 | 0.91 (7/7) | 1.03 (0/5) | 0.22 (7/7) | 0.55 (7/7) |
| fe2s2 | 1000 | - | 1e-05 | 0.0989 | 7/7 | 4.11e+04 | 18558 | 0.90 (7/7) | 1.03 (0/7) | 0.22 (7/7) | 0.56 (7/7) |
| fe2s2 | 1000 | - | 0.0001 | 0.102 | 7/7 | 3.54e+04 | 18448 | 0.91 (7/7) | 1.03 (0/7) | 0.22 (7/7) | 0.56 (7/7) |
| fe2s2 | 10000 | - | 1e-06 | 0.0953 | 7/7 | 2.94e+05 | 18668 | 0.99 (7/7) | 1.00 (2/3) | 0.22 (7/7) | 0.54 (7/7) |
| fe2s2 | 10000 | - | 1e-05 | 0.0962 | 7/7 | 2.66e+05 | 18620 | 1.00 (4/7) | 1.01 (1/5) | 0.22 (7/7) | 0.55 (7/7) |
| fe2s2 | 10000 | - | 0.0001 | 0.0962 | 7/7 | 2.66e+05 | 18620 | 1.00 (4/7) | 1.01 (1/5) | 0.22 (7/7) | 0.55 (7/7) |
| fe2s2 | 100000 | - | 1e-06 | 0.0946 | 7/7 | 2.02e+06 | 18641 | 1.00 (0/7) | 1.00 (5/7) | 0.22 (7/7) | 0.54 (7/7) |
| fe2s2 | 100000 | - | 1e-05 | 0.0946 | 7/7 | 2e+06 | 18640 | 1.00 (0/7) | 1.00 (6/7) | 0.22 (7/7) | 0.54 (7/7) |
| fe2s2 | 100000 | - | 0.0001 | 0.0946 | 7/7 | 2e+06 | 18640 | 1.00 (0/7) | 1.00 (6/7) | 0.22 (7/7) | 0.54 (7/7) |

and the exact-PT, epsilon_2 = 1e-8 Ha² (1e-4 Ha) slice of b_max at [2Fe-2S] (the floor lifted):

| system | b | floor | eps1 | error GM (mHa) | chem k/7 | shots GM | dim | vs headline, same shots | vs headline, same dim | vs HCI HF, same dim | vs HCI AF, same dim |
|---|---|---|---|---|---|---|---|---|---|---|---|
| fe2s2 | 100 | - | 1e-06 | 0.0166 | 7/7 | 1.59e+04 | 38478 | 0.14 (7/7) | - | - | - |
| fe2s2 | 100 | - | 1e-05 | 0.0266 | 7/7 | 1.01e+04 | 34065 | 0.20 (7/7) | - | - | - |
| fe2s2 | 100 | - | 0.0001 | 0.0527 | 7/7 | 6.39e+03 | 28228 | 0.32 (7/7) | - | - | 0.92 (6/6) |
| fe2s2 | 1000 | - | 1e-06 | 0.00696 | 7/7 | 7.31e+04 | 45653 | 0.07 (7/7) | - | - | - |
| fe2s2 | 1000 | - | 1e-05 | 0.0108 | 7/7 | 5.34e+04 | 42670 | 0.10 (7/7) | - | - | - |
| fe2s2 | 1000 | - | 0.0001 | 0.0134 | 7/7 | 4.68e+04 | 40802 | 0.12 (7/7) | - | - | - |
| fe2s2 | 10000 | - | 1e-06 | 0.00327 | 7/7 | 4.22e+05 | 49505 | 0.03 (7/7) | - | - | - |
| fe2s2 | 10000 | - | 1e-05 | 0.00406 | 7/7 | 3.49e+05 | 48263 | 0.04 (7/7) | - | - | - |
| fe2s2 | 10000 | - | 0.0001 | 0.00707 | 7/7 | 2.82e+05 | 43979 | 0.07 (7/7) | - | - | - |
| fe2s2 | 100000 | - | 1e-06 | 0.00116 | 7/7 | 3.6e+06 | 51308 | 0.01 (7/7) | - | - | - |
| fe2s2 | 100000 | - | 1e-05 | 0.00158 | 7/7 | 2.7e+06 | 49928 | 0.02 (7/7) | - | - | - |
| fe2s2 | 100000 | - | 0.0001 | 0.00166 | 7/7 | 2.5e+06 | 49696 | 0.02 (7/7) | - | - | - |

**Counts.** Configurations whose GM ratio is below 1 (of 108 b_max / 324 b_min): beats the headline at the same shots: N2 1.10 A 42 / 0,
1.50 A 46 / 0, 2.50 A 0 / 0, [2Fe-2S] 104 / 66; at the same dimension: 19 / 75, 39 / 36, 0 / 45, 9 / 39; both: 15 / 0, 39 / 0, 0 / 0, 6 / 1;
beats HCI (HF seed) at the same dimension: 0 / 0 at every N2 geometry, 36 / 240 at [2Fe-2S] (AF seed 40 / 222; the others unscored above
HCI's range, none above 1). Chemical accuracy in 7/7 seeds: 60 / 205, 69 / 81, 99 / 162, 108 / 315; in 0/7: 30 / 72, 27 / 93, 6 / 84, 0 / 0.
No b_min configuration beats the headline at the same shots at any N2 geometry (best GM ratios 1.64, 1.36, 1.22), and 66 do at [2Fe-2S] only by
stopping on the flat part of the headline curve or by epsilon_2 = 1e-8 Ha² (1e-4 Ha).

**Policy, paired by seed (A2 in `grid_analysis.txt`).** Best configuration of each policy by the energy-for-the-shots criterion, then the
ratios lowest / highest of the same 7 seeds:

| system | best b_max | best b_min | error after rotation | vs headline, same shots | vs HCI HF, same dim | vs headline, same dim | shots | dim | wall time |
|---|---|---|---|---|---|---|---|---|---|
| N2 1.10 | exact PT, b 1e3, e1 1e-6, e2 1e-8 Ha² (1e-4 Ha) | residual norm, b 1, floor 1e-5 Ha² (3.2e-3 Ha), e1 1e-6, e2 1e-8 Ha² (1e-4 Ha) | 2.85 (0/7, p 0.016) | 2.05 (0/7, p 0.016) | 0.48 (7/7, p 0.016) | unscored (b_min dims below the headline's range) | 0.60 (6/7) | 0.44 (7/7) | 0.61 (7/7) |
| N2 1.50 | exact PT, b 1e5, e1 1e-6, e2 1e-8 Ha² (1e-4 Ha) | res. norm not squared, b 1e3, floor 1e-3, e1 1e-6, e2 1e-8 Ha² (1e-4 Ha) | 2.80 (0/7, p 0.016) | 1.76 (0/7, p 0.016) | 2.53 (0/7, p 0.016) | 2.73 (0/6) | 0.42 (7/7) | 0.98 (5/7) | 1.00 (4/7) |
| N2 2.50 | exact PT, b 1e5, e1 1e-6, e2 1e-8 Ha² (1e-4 Ha) | res. norm not squared, b 100, floor 3.16e-3, e1 1e-5, e2 1e-6 Ha² (1e-3 Ha) | 4.67 (0/7, p 0.016) | 1.20 (2/7, p 0.062) | 0.22 (7/7, p 0.016) | 0.76 (3/3) | 0.016 (7/7) | 0.50 (7/7) | 0.47 (7/7) |
| [2Fe-2S] | res. norm not squared, b 1e5, e1 1e-4, e2 1e-8 Ha² (1e-4 Ha) | res. norm not squared, b 1e3, floor 3.16e-4, e1 1e-6, e2 1e-8 Ha² (1e-4 Ha) | 9.60 (0/7, p 0.016) | 9.60 (0/7, p 0.016) | unscored (both above HCI's range) | unscored | 0.24 (7/7) | 0.70 (7/7) | 0.66 (7/7) |

p = exact two-sided sign-flip test on the paired log ratios; 0.016 is the smallest value 7 pairs can give. Marginally, over every
configuration of a policy (A4 in `grid_analysis.txt`): GM vs headline at the same shots, b_max / b_min: 1.10 / 2.73, 0.97 / 6.54, 1.17 / 5.91,
0.19 / 1.39; vs HCI HF at the same dimension 62 / 60, 38 / 101, 47 / 92, 0.22 / 0.27; vs headline at the same dimension 1.82 / 1.68, 1.35 / 3.32,
1.42 / 2.38, 1.01 / 1.02. Per (scorer, epsilon_1, epsilon_2) cell with the best b (and floor) of each policy, b_max wins both criteria in 5, 11, 0
and 4 of 27 cells, b_min in 0, 0, 0 and 2, the rest split (b_max at the same shots, b_min at the same dimension) or unscored.

**What the two energy criteria say.** At the same shots, b_max wins every system, unanimously by seed at three of four (the exception 2.50 A:
5/7, p 0.062). At the same dimension the criteria split: b_min's best-by-shots settings stop earlier, in subspaces 0.44-0.70 as large, at 2.8-9.6
times the error, and on the steep HCI and headline curves a smaller subspace at a higher error gives the lower ratio at 1.10 and 2.50 A (7/7),
not at 1.50 A (0/7), and cannot be scored at [2Fe-2S] (the best settings of both policies lie above every stored dimension range). So "both
criteria agree" holds only at N2 1.50 A (for b_max). Under the literal tie-break rule, 1.10 and 2.50 A go to cost, where the b_min setting is
cheaper (fewer shots: 0.60 and 0.016; less time: 0.61 and 0.47), i.e. b_min; [2Fe-2S] cannot complete step 1. The literal rule thus gives
b_max at 1.50 A, b_min at 1.10 and 2.50 A, nothing at [2Fe-2S]: a result that follows from which configuration is called "best" and from the
cost step rewarding a run that stops early with 3-5 times the error. The dimension criterion compares a run against a reference at the run's own
final size; the shots criterion against the reference at the run's own shots. Only the second is a budget the loop controls (b and
epsilon_1 set the shots), so my reading is: **b_max, at every system**, by the energy-for-the-shots criterion (0/7 seeds for b_min at three
systems), with the dimension criterion recorded as split rather than as a tie-break victory for b_min. Which reading the owner wants is
question 1 of section 6.

**Best setting of b_max** (by the same criterion; the top configurations differ by less than the seed spread, so the setting is "a family",
not one point): N2 1.10 A: exact PT, b = 1e3, epsilon_1 = 1e-6 (0.80, 5/7; epsilon_2 irrelevant: 0.80 / 0.80 / 0.81), with b = 1e5 close
(0.84, 7/7, and 0.80 at the same dimension); 1.50 A: exact PT, b = 1e5, epsilon_1 = 1e-6 (0.77, 7/7), residual norm within 3 %; 2.50 A: no
setting beats the headline (best 1.02, exact PT, b = 1e5, epsilon_1 = 1e-6, 4/7); [2Fe-2S]: epsilon_2 = 1e-8 Ha² (1e-4 Ha) with b = 1e5 (0.011-0.02, 7/7,
any scorer, any epsilon_1), a win over the headline's admission floor, not over its allocation. **Scorer** at the A2 setting (b = 1e4,
epsilon_1 = 1e-5, epsilon_2 = 1e-6 Ha² (1e-3 Ha)): exact PT and the residual norm within 5 % of each other (0.92 / 0.96 at 1.10 A, 0.91 / 0.86 at 1.50 A,
1.24 / 1.24 at 2.50 A, 1.00 / 0.99 at [2Fe-2S]); the residual norm not squared has the lowest raw error (0.28 vs 0.36 mHa at 1.10 A) but uses
3.3 times the shots and 1.5 times the determinants, so it is worse at the same shots (1.35, 0/7; 1.07, 2/7; 1.48, 0/7) and at the same
dimension (2.25, 1.97, 2.09; 0/7 each) at every N2 geometry, a tie at [2Fe-2S]. **b**: at the A2 setting with exact PT, b = 100 never reaches
1.6 mHa at 1.10 and 1.50 A (0/7; 5.6 and 4.6 mHa) and is unscored against the headline (1.4e3-5.8e3 shots, below its 1e4 range); b = 1e3-1e5
are within 0.80-0.97 of the headline at 1.10 and 1.50 A and 1.04-1.24 at 2.50 A.

### 1.4 Rules for epsilon_1 and epsilon_2 against a wanted error delta (10o grid, b_max, exact PT; 7 seeds)

| delta | system | (epsilon_1, epsilon_2) with error <= delta in 7/7 seeds |
|---|---|---|
| 1.6 mHa | N2 1.10 A | every epsilon_1 and epsilon_2 at b >= 1e4; at b = 1e3 only epsilon_1 = 1e-6 (1e-5: 3/7, 1e-4: 1/7); none at b = 100 (0/7 even at 1e-6) |
| 1.6 mHa | N2 1.50 A | every epsilon_1 and epsilon_2 at b >= 1e4; at b = 1e3 epsilon_1 <= 1e-5 (1e-4: 1/7); none at b = 100 |
| 1.6 mHa | N2 2.50 A | every epsilon_1 and epsilon_2 at b >= 1e3; at b = 100 epsilon_1 <= 1e-5 |
| 1.6 mHa | [2Fe-2S] | every setting (the floor at epsilon_2 = 1e-6 Ha² (1e-3 Ha) is 0.095 mHa) |
| 0.16 mHa | N2 1.10 A | only b = 1e5 with epsilon_1 <= 1e-5 (1e-4: 1/7); any epsilon_2 |
| 0.16 mHa | N2 1.50 A | only b = 1e5 with epsilon_1 <= 1e-5 (1e-4: 1/7); any epsilon_2 |
| 0.16 mHa | N2 2.50 A | none: the smallest error of all 108 b_max exact-PT configurations is 0.19 mHa (the headline needs 1e7 shots for 0.17 mHa) |
| 0.16 mHa | [2Fe-2S] | every setting but (epsilon_1 1e-4, epsilon_2 1e-6 Ha² (1e-3 Ha)) at b = 100 (6/7) |

How the error depends on the two thresholds (B2, B3 in `grid_analysis.txt`):

- **epsilon_1 is a weak lever.** err_after / epsilon_1 ranges from 1.5 to 7,000 and is set by b: at N2 1.10 A, epsilon_2 = 1e-6 Ha² (1e-3 Ha), b = 1e4, the
  median is 5.0 (epsilon_1 = 1e-4), 35 (1e-5), 248 (1e-6): a 100-fold smaller epsilon_1 lowers the error 2.1-fold (0.53 -> 0.36 -> 0.25 mHa);
  at b = 1e5 the factor is 1.7-3.5, at b = 100 the error stays 4.5-5.6 mHa at every epsilon_1 (1.10 and 1.50 A). The error at the stop is
  not the last lowering (that is below epsilon_1 by construction) but the sum of all the lowerings the stopped run would still have had, and
  those decay slowly; section 4 tests this.
- **epsilon_2 is no lever at N2 and the only lever at [2Fe-2S].** N2 1.10 A, b = 1e4, epsilon_1 = 1e-6: 0.252 / 0.251 / 0.251 mHa at
  epsilon_2 = 1e-6 / 1e-7 / 1e-8 Ha² (1e-3 / 3.2e-4 / 1e-4 Ha) (1.50 A: 0.260 / 0.249 / 0.249; 2.50 A: 0.556 / 0.541 / 0.548). [2Fe-2S]: 0.095 / 0.0102 / 0.0033 mHa, with
  18,700 / 35,500 / 49,500 determinants and 1.0 / 1.2 / 1.4 times the shots.
- **The prefix structure holds in the grid**: in all 4,032 (configuration, seed) triples, rounds and shots used are monotone in epsilon_1 and the
  error before rotation is monotone (0 violations); after rotation 184 of 8,064 ordered pairs are not (the unconverged rotation). In 408
  triples all three epsilon_1 levels stopped at the same round.
- **Out of sample (14o, b = 1e4, exact PT, epsilon_2 = 1e-6 Ha² (1e-3 Ha)).** delta = 1.6 mHa: epsilon_1 = 1e-5 passes 6/6 at 1.10 and 1.50 A and 0/6 at
  2.50 A (3.4 mHa); 1e-4 passes 3/6, 0/6, 0/6; 1e-6 passes 6/6, 6/6, 0/5 (2.6 mHa). delta = 0.16 mHa: never (smallest 14o error 0.20 mHa, C2 at
  1.10 A, 1.8e7 shots).

So a rule of the form "given delta, choose epsilon_1 and epsilon_2" does not exist in these data without b and the system: at N2 the error at the
stop is 50-7,000 times epsilon_1 and depends mostly on b; epsilon_2 does nothing at N2 and everything at [2Fe-2S]. What the data support:
(i) delta = 1.6 mHa at 10o needs b >= 1e4 at any epsilon_1 >= 1e-6, or b = 1e3 with epsilon_1 = 1e-6 (N2 1.10 A), and epsilon_2 is free;
(ii) delta = 0.16 mHa at 10o needs b = 1e5 and epsilon_1 <= 1e-5 at 1.10 and 1.50 A and is out of reach at 2.50 A; (iii) at [2Fe-2S] delta sets
epsilon_2 alone (0.095 mHa floor at 1e-6 Ha² (1e-3 Ha), 0.01 at 1e-7 Ha² (3.2e-4 Ha), 0.003 at 1e-8 Ha² (1e-4 Ha)).

### 1.5 The 14o allocation scorer with the new seeds (exact PT = A2 against the residual norm not squared = D3), and epsilon_1

| comparison | geometry | n (seeds) | error GM A (mHa) | error GM B (mHa) | GM ratio B/A | k (B lower) | two-sided p | smallest p | dim B/A | shots B/A | time B/A | chem. acc. A, B | per-seed ratios |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D3/A2 | 1.1 | 6 (1,2,3,4,5,6) | 0.951 | 0.68 | 0.715 | 6/6 | 0.031 | 0.031 | 2.04 | 4.85 | 1.66 | 6/6, 6/6 | 0.67 0.73 0.86 0.65 0.67 0.73 |
| D3/A2 | 1.5 | 6 (1,2,3,4,5,6) | 1.14 | 0.864 | 0.760 | 6/6 | 0.031 | 0.031 | 1.79 | 3.70 | 1.76 | 6/6, 6/6 | 0.85 0.86 0.66 0.70 0.80 0.72 |
| D3/A2 | 2.5 | 6 (1,2,3,4,5,6) | 3.41 | 2.91 | 0.855 | 6/6 | 0.031 | 0.031 | 1.56 | 4.62 | 1.95 | 0/6, 0/6 | 0.75 0.90 0.86 0.86 0.90 0.87 |
| B1/A2 | 1.1 | 6 (1,2,3,4,5,6) | 0.951 | 1.58 | 1.663 | 0/6 | 0.031 | 0.031 | 0.79 | 0.28 | 0.38 | 6/6, 3/6 | 1.40 1.54 2.04 1.53 1.87 1.70 |
| B1/A2 | 1.5 | 6 (1,2,3,4,5,6) | 1.14 | 2.16 | 1.899 | 0/6 | 0.031 | 0.031 | 0.77 | 0.22 | 0.33 | 6/6, 0/6 | 1.50 1.99 1.94 1.92 2.35 1.79 |
| B1/A2 | 2.5 | 6 (1,2,3,4,5,6) | 3.41 | 4.21 | 1.235 | 0/6 | 0.031 | 0.031 | 0.91 | 0.43 | 0.48 | 0/6, 0/6 | 1.30 1.43 1.08 1.25 1.22 1.17 |
| B2/A2 | 1.1 | 6 (1,2,3,4,5,6) | 0.951 | 0.682 | 0.717 | 6/6 | 0.031 | 0.031 | 1.17 | 2.49 | 2.37 | 6/6, 6/6 | 0.61 0.84 0.74 0.59 0.86 0.71 |
| B2/A2 | 1.5 | 6 (1,2,3,4,5,6) | 1.14 | 0.747 | 0.658 | 6/6 | 0.031 | 0.031 | 1.19 | 2.71 | 2.74 | 6/6, 6/6 | 0.62 0.73 0.66 0.62 0.59 0.74 |
| B2/A2 | 2.5 | 5 (1,2,3,4,5) | 3.34 | 2.64 | 0.790 | 5/5 | 0.062 | 0.062 | 1.09 | 2.37 | 2.35 | 0/5, 0/5 | 0.77 0.92 0.68 0.83 0.78 |
| B2/B1 | 1.1 | 6 (1,2,3,4,5,6) | 1.58 | 0.682 | 0.431 | 6/6 | 0.031 | 0.031 | 1.48 | 8.99 | 6.27 | 3/6, 6/6 | 0.44 0.54 0.36 0.39 0.46 0.42 |
| B2/B1 | 1.5 | 6 (1,2,3,4,5,6) | 2.16 | 0.747 | 0.346 | 6/6 | 0.031 | 0.031 | 1.55 | 12.50 | 8.32 | 0/6, 6/6 | 0.41 0.36 0.34 0.32 0.25 0.41 |
| B2/B1 | 2.5 | 5 (1,2,3,4,5) | 4.18 | 2.64 | 0.633 | 5/5 | 0.062 | 0.062 | 1.20 | 5.57 | 4.85 | 0/5, 0/5 | 0.59 0.64 0.63 0.66 0.64 |

Seeds per geometry: 6, 6, 6 for D3 / A2 and B1 / A2 (replicates 1-6), 6, 6, 5 for B2 / A2 and B2 / B1 (the B2 sample of replicate 6 at 2.50 A
was stopped at 02:48 and does not exist). The smallest two-sided p a paired sign-flip test can give is 2 / 2^6 = 0.031 (6 pairs) and
2 / 2^5 = 0.062 (5 pairs); pooled over geometries, 18 pairs give 7.6e-6 and 17 give 1.5e-5. D3 has the lower error after rotation in 18 of 18
pairs (GM ratio 0.72 / 0.76 / 0.86; p = 0.031 at each geometry), but with 3.7-4.9 times the shots, 1.6-2.0 times the determinants and 1.7-2.0
times the wall time. On the criteria of the handoff it loses: against the headline at the same shots D3 is at 1.36 / 1.25 / 1.23 (0/6 below 1 at
each geometry) and A2 at 1.01 / 0.99 / 0.97; at the same dimension A2 is at 0.86 / 0.80 / 0.91 (6/6) and D3 at 1.79 (0/6) at 1.10 A, unscored
at 1.50 and 2.50 A. Both criteria agree, so the scorer verdict at 14o is **exact PT**, as at 10o; the raw-error win of D3 is the shots it spends.
epsilon_1 at 14o: 1e-6 lowers the error 1.3-1.5 times for 2.4-2.7 times the shots (ties the headline at the same shots: 1.04 / 0.96 / 0.92;
beats it at the same dimension: 0.76 / 0.70 / 0.81); 1e-4 raises it 1.2-1.9 times for 0.22-0.43 the shots (1.04 / 1.05 / 0.99 at the same shots).

### 1.6 Answers to the two owner questions, from this recomputation

1. **Policy and setting.** Highest-scored state gets b (b_max) at every system by the energy-for-the-shots criterion (b_min 0/7 seeds at N2 1.10 A,
   1.50 A and [2Fe-2S], 2/7 at 2.50 A); the dimension criterion splits (b_min at 1.10 and 2.50 A, b_max at 1.50 A, unscored at [2Fe-2S]), so
   the owner's rule separates them only at 1.50 A; if the split is read as a tie, cost gives b_min at 1.10 and 2.50 A (it stops earlier). Setting:
   exact PT (the residual norm within 5 %; its square root worse on both criteria at N2), b = 1e3-1e5 (1e3 best at 1.10 A, 1e5 at 1.50 A, none
   beats the headline at 2.50 A), epsilon_1 = 1e-6 where the error matters, epsilon_2 = 1e-8 Ha² (1e-4 Ha) at [2Fe-2S] (irrelevant at N2). Scorer out of
   sample (14o): exact PT on both criteria, 6/6 seeds each geometry.
2. **epsilon_1, epsilon_2 for delta.** delta = 1.6 mHa: any epsilon_1 in {1e-4, 1e-5, 1e-6} and any epsilon_2 at b >= 1e4 (10o, every system,
   7/7); at 14o only 1.10 and 1.50 A with epsilon_1 <= 1e-5 (6/6), 2.50 A in no run but one single-seed C2. delta = 0.16 mHa: b = 1e5 and
   epsilon_1 <= 1e-5 at N2 1.10 and 1.50 A; unreachable at N2 2.50 A (10o) and at 14o; at [2Fe-2S] epsilon_2 <= 1e-6 Ha² (1e-3 Ha) suffices (0.095 mHa).
   The thresholds do not map onto delta by themselves: the error at the stop is 2-7,000 times epsilon_1, set by b and the system.


## 2. Comparison with the page

The page `docs/unsolved/2026-11-22_final_verdicts_of_the_new_loop.md` was read 2026-11-23 04:46-04:50 (its mtime 04:11; it was not edited
between my start at 04:23 and the read). Its tables count "beats" as k = n (every seed scored and below 1) and "GM below 1"; I recomputed
both for every table I could match.

### 2.1 Numbers that agree

| page | page's value | mine | 
|---|---|---|
| section 1, grid, beat the headline at the same shots (k = n / GM < 1; not scored) | 3 / 42 (97); 13 / 46 (102); 0 / 0 (75); 157 / 170 (58) | 3 / 42 (97); 13 / 46 (102); 0 / 0 (75); 157 / 170 (58) |
| grid, beat the headline at the same dimension | 46 / 94 (103); 26 / 75 (92); 15 / 45 (169); **18** / 48 (241) | 46 / 94 (103); 26 / 75 (92); 15 / 45 (169); **21** / 48 (241) |
| grid, both at once (k = n) | 1; 5; 0; **0** | 1 (exact PT, b 1e5, e1 1e-6, e2 1e-6 Ha² (1e-3 Ha)); 5 (the same five); 0; **3** |
| grid, beat HCI HF / AF at the same dimension, [2Fe-2S] | 276 / 276 (156); 255 / 262 (158) | 276 / 276 (156); 255 / 262 (158); N2 0 everywhere |
| grid, chemical accuracy every / no seed | 265 / 102; 150 / 120; 261 / 90; 423 / 0 | the same |
| section 1, first runs, same shots k = n / GM (not scored) | 1 / 9 (2); 1 / 8 (3); 0 / 1 (2); 6 / 11 | the same (C2; A3; -; A1, A7, B2, C1, C2, D3) |
| first runs, same dimension; both; HCI; chemical accuracy | 4 / 10; 1 / 8; 0 / 0 (2); 1 / 5 (2); both 0 / 1 / 0 / 0; HCI 17 / 17; 16-1-2, 10-7-2, 16-1-2, 19-0-0 | the same |
| section 2, pooled: beat the headline at the same dimension at every system | 9: b_min, exact PT, b 1e3, high floor, all (e1, e2) | the b_min best-by-dimension setting at every system is exactly that (0.26 / 0.28 / 0.53 / 0.74) |
| section 5.1, 14o, the twelve arm x geometry cells | every k of n and GM | the same to the second decimal (D3 at 1.50 A: 1.25 against 1.26) |
| section 5.2, D3 / A2: error, shots, dimension, time | 0.72 / 0.76 / 0.85; 4.9 / 3.7 / 4.6; 2.04 / 1.79 / 1.56; 1.67 / 1.77 / 1.95 | 0.715 / 0.760 / 0.855; 4.85 / 3.70 / 4.62; 2.04 / 1.79 / 1.56; 1.66 / 1.76 / 1.95 (the measured sample + processing time) |
| section 5.2, D3 / A2 at the same shots and the same dimension | 1.34, 1.28, 1.21; 2.07 | 1.35 (6 pairs), 1.27 (5), 1.27 (all 6; 1.21 on the 4 scored pairs), 2.07 |
| section 5.3, the epsilon_1 rule at 14o | fails, 18 of 30 above T (4 of 15 at 1e-4, all at 1.50 A; 14 of 15 at 1e-5) | fails: with replicate 1 included 21 of 34 (4 of 17 at 1e-4, all at 1.50 A; 17 of 17 at 1e-5); the 2.50 A pair at 1e-5 nearest T sits at 5.0 against T = 4.9 |
| section 4, [2Fe-2S] epsilon_2 floor c ~ 90-95 1/Ha, Delta ~ 0.6 Ha | | error before rotation 0.0985 / 0.0102 / 0.0034 mHa at e2 = 1e-6 / 1e-7 / 1e-8 Ha² (1e-3 / 3.2e-4 / 1e-4 Ha) (b 1e4, e1 1e-6): c = 95; sum of D_res left outside 5.1e-5 / 5.1e-6 / 3.1e-7 Ha^2: Delta = 0.52 / 0.50 Ha (section 4, T2) |
| section 3, cause 5: the rotation unconverged in 97 % of N2 grid runs, 78 % of [2Fe-2S] | | 95-99 % per geometry, 78 % |
| section 3 and 4: N2's error is set by the shots, not by epsilon_2 | | epsilon_2 changes the N2 error by < 5 % (section 1.4); the b = 100 class never reaches 1.6 mHa at 1.10 / 1.50 A (0/7 in 27 of 27 configurations) |

### 2.2 Mismatches and findings

1. **[2Fe-2S], "beat the headline at the same dimension", k = n: page 18, mine 21; "both" at [2Fe-2S]: page 0, mine 3.** The three are
   the residual-norm-not-squared, b = 1e5, epsilon_2 = 1e-6 Ha² (1e-3 Ha) configurations (every epsilon_1): their final subspace is the headline's own
   saturated subspace (18,652 determinants, the same at every seed) and their error (0.0946 mHa) is the headline's 1e6-1e7 cell to five digits;
   my ratios are 0.99994 (shots) and 0.99999 (dimension) in all 7 seeds. Whether they count as "below 1 in every seed" is the last digit of the
   interpolation (the page's `with_criteria` reads the headline's `mean_dim` and `geom_mean` from the same cells; a per-cell shots value that
   differs in the 5th digit between the two code paths flips them). **Not a win either way: a ratio of 0.9999 is a tie**, and the page's rule
   "below 1 in every seed" has no tolerance (the code's RELATIVE_TIE is 1e-9, for identical runs). Suggest a tie band (the page already uses
   0.9-1.11 for "within 10 %") on every k = n count; with it, [2Fe-2S] "both" is 0 on both computations, and the k = n counts at
   [2Fe-2S] "same shots" (157) would also shrink, since many of those runs sit on the headline's plateau at ratios 0.98-1.00.
2. **The page's "beats" is k = n, one-sided, with no size.** 3 and 13 configurations beating the headline at the same shots in 7/7 seeds out
   of 108 b_max ones is what the page's own false-positive floor (432 / 128 = 3.4 configurations per table) predicts for N2 1.10 A; the page
   says this in "How a cell reads" but not beside the counts. My GM-with-k table (section 1.3) puts the same 42 / 46 configurations at GM
   0.77-0.99; the strongest are 20-25 % better than the headline (exact PT, b = 1e5, e1 = 1e-6 at 1.50 A: 0.77, 7/7), i.e. the loop is
   within the seed scatter of the fixed-N headline at N2 and better than it only by stopping at a good point of the same curve. Not a
   numerical mismatch; a reading the page could state.
3. **Section 6.1, the policy at a wanted error on [2Fe-2S] ("the lowest-scored policy at 1.6 and 0.5 mHa, 0.22 to 0.62 of the shots").**
   Every [2Fe-2S] configuration but 9 reaches 1.6 mHa in 7/7 seeds, so this comparison is cost alone, and the cheapest b_max configuration is
   b = 100 (its smallest grid level; 5.5e3 shots) while the cheapest b_min one is b = 1-10 (1.2e3-3.4e3 shots). The two policies' b grids are
   not matched at the low end (b_max {1e2..1e5}, b_min {1..1e3}); the "win" is the grid's lowest level, not the policy. **Test run (section 4,
   test F):** b_max with b = 1 and 10 on [2Fe-2S], same seeds. If it reaches 0.5 mHa in 7/7 with fewer shots than 1.2e3, the [2Fe-2S] line of
   section 6.1 at 1.6 and 0.5 mHa is a grid artifact. **Result (section 4.1): it does**, 7 of 7 at 0.31 mHa with 1,105 shots against the
   cheapest b_min configuration's 1,189 and 0.97 of its wall time; the [2Fe-2S] line of section 6.1 should read "tie (b_max at step 3)" at 1.6
   and 0.5 mHa, and its stated shot ratios (0.22-0.62) are the ratio of two b levels.
4. **Section 6.1's N2 picks and my paired reading agree (b_max), by different routes**; the owner's rule as the handoff states it (energy with
   both criteria agreeing, then cost) gives, on my best-by-shots pairs, b_max only at 1.50 A, a split at 1.10 and 2.50 A (cost then favours
   b_min, which stops earlier) and no step 1 at [2Fe-2S] (section 1.3). The page's route (equal energy by construction at a wanted delta, then
   cost) avoids the split. Both routes depend on which configuration is called "best"; neither is paired by seed on the page (its medians are
   not paired; mine are). The page should say which route the owner's rule means; question 1 of section 6.
5. **Section 4, the epsilon_1 rule, and section 5.3's "why".** The page fits L / epsilon_1 (lowering still to come up to the 1e-6 stop) and finds
   it not proportional to epsilon_1; my section 1.4 reads the same from the error itself (err / epsilon_1 = 2-7,000, set by b). The page's
   "why" (3-5 times as many rounds follow a 14o stop) is tested against rounds; my T1 (section 4) tests the alternative "the stop fires on a
   fluctuation": at the stop the last lowering is 3-25 times smaller than the one before it (median ratio 0.04-0.30), and the error still
   to come is 20-4,400 times the last lowering, 10^2-10^6 times a geometric tail. Consistent with the page's sentence "the stop fires on one small
   lowering among many of the same size"; the page draws no consequence from it for the rule (a stop on a single round's lowering cannot be
   mapped to an error; a rule needs a lowering averaged over several rounds, or the shots). Finding, not a mismatch.
6. **Section 5.2's second test** (D3's error at A2's final dimension along D3's rounds, 2.29 / 2.48 / 1.46) matches in direction my matched-shots
   test (T4: D3's error at A2's final shots along D3's rounds, 1.88 / 1.49 / 1.53, D3 higher 6/6 at each geometry). Both support "D3's
   lower error is bought with shots". Agree.
7. **Section 3, "cause 2 never"** holds for 1.6 mHa; at [2Fe-2S] the admission threshold is the whole error at every setting (0.095 mHa at
   1e-6 Ha² (1e-3 Ha) against 0.0034 at 1e-8 Ha² (1e-4 Ha)), which section 4 of the page says. The two sections read together: epsilon_2 is a cause of the floor, not of a
   miss of 1.6 mHa. Agree; a cross-reference would help.
8. **Section 5.1 text "B2 at 2.50 A is the one arm that beats it in both at once"**: correct on k = n (5/5, 5/5); its same-shots GM is 0.92 and
   the pooled p with 5 pairs is 0.062 two-sided (0.031 one-sided), the smallest possible, so this is a direction, not a result at the 0.05 level
   two-sided. Agree with the number, note the size.
9. **Page section 1 header "Factorial grid... 432 configurations x 7 seeds per system (smallest one-sided p 0.0078)"**: with 7 pairs the
   smallest two-sided sign-flip p is 0.016 (one-sided 0.0078); the page uses one-sided throughout and says so. Fine; my section 1 reports two-sided.
10. **Not on the page, from my recomputation**: (a) at N2 the b_min policy without a floor (A7, A8; grid b_min at low floors) spends
    1e8-4e15 shots because the top-scored state gets score_max / score_min x b; a cap on the round's shots is missing from the method
    (an engineering entry for the ledger); (b) the N2 error after rotation is non-monotone in epsilon_1 in 184 of 8,064 prefix pairs
    (the rotation's 20 macro-iterations do not converge in 95-99 % of runs); (c) [2Fe-2S] C1 / C2 and every epsilon_2 <= 1e-7 Ha² (3.2e-4 Ha) run lie above every
    stored dimension range, so the page's HCI and headline-at-the-same-dimension verdicts at [2Fe-2S] are verdicts on the epsilon_2 = 1e-6 Ha² (1e-3 Ha) runs only
    (the page says "156 not scored" but the text "almost always on [2Fe-2S]" reads as every configuration).

## 3. The 14o scorer comparison with the new seeds

Recomputed from the run records of the sweep root (not from the report), section 1.5 has the table. In short, for the owner:

- **Seeds per geometry**: 6, 6, 6 for D3 against A2 (replicates 1-6 at 1.10, 1.50, 2.50 A; every pair finished). The smallest two-sided
  p of a paired sign-flip test with 6 pairs is 2 / 2^6 = 0.031 (one-sided 1 / 64 = 0.016).
- **Error after rotation, D3 / A2**: GM 0.72 / 0.76 / 0.86, D3 lower in 6 of 6 at each geometry (p = 0.031 at each; pooled 18 of 18,
  p = 7.6e-6). D3's lower error costs 4.9 / 3.7 / 4.6 times the shots, 2.0 / 1.8 / 1.6 times the determinants and 1.7 / 1.8 / 2.0 times the
  wall time.
- **On the criteria**: against the headline at the same shots D3 is at 1.36 / 1.25 / 1.23 (0 of 6 below 1 at each geometry; A2 1.01 / 0.99 /
  0.97); at the same dimension D3 1.79 (0 of 6) at 1.10 A, unscored at 1.50 and 2.50 A (218,000-266,000 determinants, above the headline's
  stored range); A2 0.86 / 0.80 / 0.91 (6 of 6). Both criteria agree where scored: **exact PT**. At matched shots along D3's own round
  trajectory (section 4, T4), D3's error before rotation is 1.9 / 1.5 / 1.5 times A2's (D3 higher in 6 of 6 at each geometry).
- **epsilon_1 at 14o** (B1 1e-4, A2 1e-5, B2 1e-6; 6 / 6 / 5 seeds at 2.50 A for B2): the error falls 1.6-1.9 times from 1e-4 to 1e-5
  (0/6 seeds otherwise, p 0.031) and 1.3-1.5 times from 1e-5 to 1e-6 (6/6, 6/6, 5/5), for 2.3-4.6 and 2.4-2.7 times the shots. Chemical
  accuracy: 1e-5 and 1e-6 in 6/6 at 1.10 and 1.50 A, 1e-4 in 3/6 and 0/6; none at 2.50 A (2.6-4.2 mHa).
- **The page's section 5** has the same numbers (section 2.1); nothing was pending in it at the time of my read.

## 4. Verdict, why, test, result

"Why" marks whether the explanation is the page's or mine, and whether a record shows it or it is argued after the fact. Tests T1, T2, T4 read
the stored records (`tests.py`, output `tests.txt`); tests F and N are new 10o `main.py` runs in the scratch folder (`testruns/run_tests.sh`;
2 processes at a time, 7 seeds each, the grid's seeds and commands with one level changed). Everything else is proposed with its cost.

| verdict | why | test | result |
|---|---|---|---|
| **No N2 configuration beats HCI (HF seed) at the same dimension** (GM 5-800; 0 of 432 per geometry) | Page: none on this page (its section 1 states the fact). Mine, argued from earlier work (but_why notebook): a sampled subspace carries every determinant its states produced, most of them at coefficients far below HCI's selection threshold at that dimension; HCI keeps only determinants above its threshold. | Classical, from a stored `final_state` (10o, seconds): keep the N largest-coefficient determinants of a run's final vector, N = HCI's dimension at the run's error (from `hci.csv`), re-diagonalize in that subspace. Supports if the pruned subspace's error is within a factor 2 of the full one (the extra determinants were dead weight); refutes if it rises by more than 10 x (the sampled determinants are all needed and HCI's advantage is in which ones). | **Not run** (time: the pruning needs the subspace Hamiltonian in PyCI's layout; about an hour of scripting). Proposed. |
| **Every scored [2Fe-2S] configuration beats HCI, HF and AF seeds, at the same dimension** (GM 0.19-0.73; 276 / 255 of 432; every epsilon_2 <= 1e-7 Ha² (3.2e-4 Ha) run unscored) | Page: none. Mine, from earlier records (bug ledger / but_why): HF-seeded HCI at [2Fe-2S] follows a spin-contaminated sequence below its jump and the AF seed only partly repairs it; the loop targets S = 0 (spin targeting + completion), so at equal dimension it holds the right state. | Classical: <S^2> of the HF- and AF-seeded HCI vectors along their stored curves (their vectors or a rerun of HCI at 2-3 thresholds with spin printed, minutes at 10o) against the loop's `spin_info.S2` (0.0 in every run here). Refutes if HCI's vectors are pure singlets at the dimensions where it loses. | **Not run** (the stored `hci.csv` has no <S^2>; a rerun of HCI at 10o is minutes but needs the HCI driver's options). Proposed. |
| **At N2 the loop beats the fixed-N headline at the same shots only at 1.10 and 1.50 A, by 3-25 % (GM 0.77-0.97), never at 2.50 A (>= 1.02)** | Mine, shown by the records: the loop samples with the same states, admission and angles as the headline, so its error at a shot total is the headline's error at that total; it only chooses where to stop. Over every b (1e3-1e5) and epsilon_1 at the A2 setting the ratio to the headline at the same shots is 0.80-0.97 (1.10, 1.50 A) and 1.04-1.24 (2.50 A); the wins are where a stop lands on the favourable side of the headline's log-log interpolation between 1e4, 1e5, 1e6, 1e7 shots. | From the records (done): if the loop sits on the headline's curve, its ratio should not depend on b or epsilon_1 beyond the seed scatter (0.8-1.2). A ratio falling steadily with b or epsilon_1 would refute it (the loop would then allocate better than fixed N at larger budgets). | **Supports** at 1.10 and 1.50 A (0.90 / 0.92 / 0.97 at b = 1e3 / 1e4 / 1e5; 0.80 / 0.91 / 0.80 at 1.50 A); at 2.50 A the loop is 4-24 % worse than fixed N at every b, which this explanation does not cover (the headline's five rounds at 2.50 A get something the many small rounds do not; open). |
| **Chemical accuracy never at N2 14o 2.50 A** (A2 3.4, B2 2.6, D3 2.9, B1 4.2 mHa in 0 of 6 / 5 seeds) | Page: the shots (cause 3), one seed: 10 x b lowers the error 1.9 x. Mine, from the records: the 2.50 A runs sit on the headline's shots curve (0.92-0.97), which reaches 2.3 mHa at 1e7 shots; its slope (6.7 -> 3.9 -> 2.3 mHa per decade, error ~ shots^-0.23) puts 1.6 mHa near 1e8 shots. | A 14o run at 2.50 A with epsilon_1 = 1e-7 (b = 1e4, exact PT), or b = 1e5 with epsilon_1 = 1e-6, 2-3 seeds: predicted error 1.5-2.0 mHa at 2e7-5e7 shots. Refutes if the error plateaus above 2 mHa while shots pass 5e7 (then the floor is the CSF window or the angles, not the shots). Cost: 3-6 h per run (B2 took 1.6-2.8 h at 4e6 shots). | **Not run** (14o, hours; outside the review's compute). Proposed, with its command = the A2 command of `n2_14o_more_seeds_2026-11-22/study_as_launched.toml` with `--rounds-policy-energy-lowering-threshold 1e-07`. Record-based direction: C2 (b = 1e5, epsilon_2 = 1e-7 Ha² (3.2e-4 Ha), one seed) reaches 1.38 mHa at 3.2e7 shots. |
| **epsilon_1: L (lowering still to come) is not proportional to epsilon_1; the declared rule fails at 14o; the error is a weak function of epsilon_1 (2-4 x per 100 x)** | Page: at 14o 3-5 times as many rounds follow a stop (tested on rounds: supports at 1.10, 1.50 A, half at 2.50 A); "the stop fires on one small lowering among many of the same size". Mine, shown by T1: the stop fires on a fluctuation of the per-round lowering, not at the end of a decaying tail. | **T1 (records, done):** at the stop the last lowering is < epsilon_1 in 336 of 336 b_max exact-PT runs (eps2 1e-6 Ha² (1e-3 Ha)), the ratio of the last two lowerings has median 0.04-0.30 (a 3-25 x drop in one round) and the error still to come is 20-4,400 times the last lowering (median by b) and 10^2-10^6 times the geometric tail last x r / (1 - r). A smooth decay would give ratios near 1 and a tail near the error: **refuted** for the smooth-tail picture, **supports** the fluctuation picture. **Test N (new runs):** N2 1.10 A, b = 1e4, exact PT, epsilon_2 = 1e-6 Ha² (1e-3 Ha), epsilon_1 = 1e-7 and 1e-8, 7 seeds. Prediction: the error keeps falling along the headline's shots curve (ratio to the headline at the same shots 0.8-1.1) and the prefix of the 1e-6 run holds; refutes if the error floors (the same at 1e-7 and 1e-8 while shots grow) or the ratio rises above 1.2. | T1 done (above). **Test N (4.1): supports.** At epsilon_1 = 1e-7 and 1e-8 the error keeps falling (0.25 -> 0.18 -> 0.15 mHa) at the headline's per-shot efficiency (0.93 / 0.92), the prefix holds exactly, and the stop still fires on a round whose lowering collapsed (ratio to the previous round 0.00-0.10 in 13 of 14; 5 of 14 on a round of lowering 0 to 6e-11 Ha). No floor; epsilon_1 acts only through the shots it lets the run spend. |
| **epsilon_2: no floor at N2 (1e-8 to 1e-6 Ha², 1e-4 to 1e-3 Ha); floor = c x epsilon_2 at [2Fe-2S], c ~ 90 1/Ha** | Page: the lowering the left-out sectors would give, Delta = S_out / E_out ~ 0.6 Ha (fitted). Mine: the same, read per run from `summed_dres_left_outside`. | **T2 (records, done):** b = 1e4, epsilon_1 = 1e-6, exact PT, 7 seeds: sum of D_res left outside at the last round against the error before rotation. Supports if the two are proportional across epsilon_2 with one Delta; refutes if the error does not follow the left-out weight. | **Supports at [2Fe-2S]** for 1e-6 and 1e-7: 5.1e-5 Ha^2 -> 0.0985 mHa and 5.1e-6 -> 0.0102 mHa, Delta = 0.52 and 0.50 Ha, c = 95 and 99 1/Ha; at 1e-8 the error (0.0034 mHa) is 5 x the floor estimate (3.1e-7 Ha^2 / 0.5 Ha = 0.0006 mHa): there the shots set it. **Supports "no floor" at N2**: the left-out weight at epsilon_2 = 1e-6 Ha² (1e-3 Ha) is 4.8e-6 / 5.2e-7 / 1.3e-6 Ha^2 (1.10 / 1.50 / 2.50 A), a floor of at most 0.01 mHa against errors of 0.25-0.57 mHa, and the error does not move with epsilon_2 (section 1.4). |
| **Allocation scorer: exact PT beats the residual norm not squared at 14o on both criteria although D3's error is lower in 18 of 18 pairs** | Page, shown by a record: D3's flatter score ratios fund every state (sum s_i / s_max 20-35 against 3.4-7.0), 4.7-5.9 x the shots per round. | **T4 (records, done):** D3's error before rotation read along its own rounds at A2's final shot total (interpolated in log shots), against A2's final error, same seed. Supports if D3 is higher at equal shots in most seeds; refutes if equal or lower. | **Supports**: D3 / A2 at matched shots 1.88 / 1.49 / 1.53 (GM), D3 higher in 6 of 6 seeds at each geometry; D3's final error is lower only after 3.7-4.9 x the shots. The page's own matched-dimension test (2.29 / 2.48 / 1.46) says the same. |
| **Policy on N2: highest-scored (b_max) at every geometry; on [2Fe-2S] the page's section 6.1 gives the lowest-scored at 1.6 and 0.5 mHa by cost** | Page (argued, not shown): N2's weight is concentrated, so b_min's score-proportional shots land on exhausted states; [2Fe-2S]'s is spread. Mine for [2Fe-2S]: a grid artifact: the cheapest b_max configuration is its smallest grid level b = 100 (5.5e3 shots) and the cheapest b_min one is b = 1-10 (1.2e3-3.4e3 shots); the b grids are not matched at the low end, and every configuration meets 1.6 and 0.5 mHa by 8-16 x. | **Test F (new runs):** [2Fe-2S], b_max with b = 1 and 10, exact PT, epsilon_1 = 1e-4, epsilon_2 = 1e-6 Ha² (1e-3 Ha), the grid's 7 seeds. Prediction: error <= 0.5 mHa in 7 of 7 with fewer shots than the cheapest b_min configuration (1.2e3) -> the [2Fe-2S] line of section 6.1 at 1.6 and 0.5 mHa is the grid's lowest level, not the policy. Refutes if b_max at b <= 10 misses 0.5 mHa in a seed or needs more shots than 1.2e3. For N2 the page's own proposed test (new determinants per shot per policy at equal b) is the right one; not run here. | **Test F (4.1): supports the artifact.** b_max at b = 10 reaches 1.6 and 0.5 mHa in 7 of 7 with 1,105 shots (median) against 1,189 for the cheapest b_min configuration, 0.97 of its wall time: a tie within 10 %, which step 3 gives to b_max. The page's [2Fe-2S] cost pick is the grid's lowest b_max level (100), not the policy. |
| **b: b = 100 never reaches 1.6 mHa at N2 1.10 / 1.50 A (27 of 27 configurations, 0/7); the grid page's pick b = 100 won on the HCI ratio at the same dimension** | Page: cause 3, the shots: the last round adds 4 determinants from 130-225 shots and epsilon_1 fires. Mine, the same, with the fluctuation of T1: at b = 100 a round adds few determinants, so a round with a lowering under epsilon_1 comes early (round 11-22, 1.4e3-5.8e3 shots). | From the records (done): the b = 100 runs stop at 1.4e3-5.8e3 shots with 4.5-5.6 mHa (1.10, 1.50 A) at every epsilon_1 (1e-6 included); the error at those shot totals is what the headline curve extrapolates to. Refutes if epsilon_1 = 1e-6 at b = 100 ran much longer and still missed. | **Supports**: at b = 100 epsilon_1 = 1e-6 runs 11-22 rounds (1.4e3-5.8e3 shots), 0/7 at 1.6 mHa; the ratio err / epsilon_1 = 4,000-6,500 at 1e-6 (section 1.4) shows the stop is fired by small per-round lowerings, not by a converged energy. The pick of b = 100 by the HCI ratio is the dimension criterion rewarding the smallest subspace (section 1.3). |
| **The rotation**: unconverged in 95-99 % of N2 runs and 78-89 % of [2Fe-2S] runs; it lowers the error 3-22 % | Page: cause 5, cannot read from the records whether convergence would lift misses. Mine: the 184 non-monotone err_after prefix pairs (section 1.4) are its noise. | Re-run the processing stage of a few stored samples with `--rotation-max-macro 100` (10o, seconds each) and compare err_after; refutes "it does not matter" if the error moves by more than the seed scatter (> 20 %). | **Not run** (the processing command is in the manifests; a dozen runs would take minutes). Proposed. |

### 4.1 Results of the new 10o test runs (F and N)

Both chains ran 04:50-04:56 (28 `main.py` calls: 14 sampling, 14 processing; every exit 0; 2 processes at a time; the grid's seeds, FCIDUMPs
and commands from its `sweep_manifest.jsonl` with the levels, output dir, cache dir and `--n-jobs 1` changed; `testruns/run_tests.sh`,
scored by `analyze_tests.py`, output `analyze_tests.txt`, per-run CSVs `test_F_runs.csv`, `test_N_runs.csv`). Fresh UCSF caches in the
scratch folder; the first [2Fe-2S] sampling call took 73 s (cache build), the others 5-14 s.

**Test F, [2Fe-2S], highest-scored policy below the grid's smallest b** (exact PT, epsilon_1 = 1e-4, epsilon_2 = 1e-6 Ha² (1e-3 Ha), 7 seeds):

| b | error after rotation GM (max), mHa | <= 1.6 / 0.5 / 0.16 mHa, k of 7 | shots, median (GM) | dimension, mean | vs headline, same shots | wall time GM (s) |
|---|---|---|---|---|---|---|
| 1 | 2.05 (3.76) | 2 / 0 / 0 | 49 (51) | 2,181 | unscored (below 1e3 shots) | 12 |
| 10 | 0.308 (0.349) | 7 / 7 / 0 | 1,105 (1,056) | 12,576 | 0.69 (4 of 4 scored) | 30 |
| grid's cheapest b_max reaching 0.5 mHa in 7/7 (page 6.1): residual norm, b = 100, e1 1e-4, e2 1e-6 Ha² (1e-3 Ha) | | 7 / 7 | 5,508 | | | 39 |
| grid's cheapest b_min reaching 0.5 mHa in 7/7 (page 6.1): res. norm not squared, b = 1, floor 1e-3, e1 1e-4, e2 1e-7 Ha² (3.2e-4 Ha) | | 7 / 7 | 1,189 | | | 31 |

**Result: supports the grid-artifact explanation.** With b matched at the low end, the highest-scored policy reaches 1.6 and 0.5 mHa in
every seed with 0.93 of the shots (1,105 against 1,189) and 0.97 of the wall time of the cheapest lowest-scored configuration: a tie within the
page's own 0.9-1.11 band, which step 3 of the owner's rule (fewest new formalism: no score floor) gives to the highest-scored policy. The
page's section 6.1 line "[2Fe-2S]: the lowest-scored policy at 1.6 and 0.5 mHa (0.22 to 0.62 of the shots)" compares b_max at b = 100
(its smallest grid level) with b_min at b = 1; it should be read as "the grid's b_max levels start too high for [2Fe-2S] at these errors", and
the policy verdict there becomes a tie or b_max. At 0.16 mHa (floor-limited, needs epsilon_2 <= 1e-7 Ha² (3.2e-4 Ha)) the test says nothing (b = 10 at
epsilon_2 = 1e-6 Ha² (1e-3 Ha) sits at 0.28-0.35 mHa, the admission floor region). b = 1 is too few shots (27-106 in all) and misses 1.6 mHa in 5 of 7.

**Test N, N2 1.10 A, epsilon_1 below the grid's smallest level** (highest-scored, b = 1e4, exact PT, epsilon_2 = 1e-6 Ha² (1e-3 Ha), 7 seeds; the grid's
1e-4 / 1e-5 / 1e-6 runs of the same seeds beside):

| epsilon_1 (Ha) | source | error after rotation GM (max), mHa | <= 0.16 mHa, k of 7 | shots GM | rounds, mean | dimension, mean | vs headline, same shots GM (k < 1) | vs headline, same dim GM (k < 1) | err_before / epsilon_1, median |
|---|---|---|---|---|---|---|---|---|---|
| 1e-4 | grid | 0.528 (0.761) | 0 | 8.3e4 | 5.4 | 4,143 | 1.00 (5/7) | 0.93 (6/7) | 5 |
| 1e-5 | grid | 0.356 (0.461) | 0 | 1.45e5 | 8.9 | 4,636 | 0.92 (6/7) | 0.81 (7/7) | 35 |
| 1e-6 | grid | 0.252 (0.268) | 0 | 2.87e5 | 16.1 | 5,102 | 0.93 (5/7) | 0.76 (7/7) | 249 |
| 1e-7 | test | 0.181 (0.232) | 3 | 5.46e5 | 29.7 | 5,547 | 0.93 (5/7) | 0.71 (7/7) | 1,925 |
| 1e-8 | test | 0.153 (0.207) | 6 | 7.24e5 | 38.6 | 5,784 | 0.92 (5/7) | 0.68 (7/7) | 14,752 |

Prefix: the E0 trajectory of every 1e-7 and 1e-8 run equals the grid's 1e-6 run of the same seed over the shared rounds to the last digit
(max |dE0| = 0 in 14 of 14). **Result: supports the fluctuation picture and refutes a floor.** The error keeps falling with epsilon_1 at the
headline's per-shot efficiency (0.92-0.93 at every level), by a factor 0.70 / 0.72 / 0.85 per decade of epsilon_1 (error ~ epsilon_1^0.15 at
the small end), so epsilon_1 is a lever only through the shots it lets the run spend. The stop still fires on a collapsed round: the last
lowering over the one before it is 0.00-0.10 in 13 of 14 runs (0.54 in one), and in 5 of the 14 the 1e-7 and 1e-8 runs stopped at the same
round, one whose lowering was 0 to 6e-11 Ha (a round that drew no new determinant of weight), after rounds that lowered the energy by 1e-6 to
1e-5 Ha each. A stop that compared the mean lowering of the last few rounds with epsilon_1, or the lowering per shot, would not fire there
(section 6, question 5). For delta = 0.16 mHa at N2 1.10 A, b = 1e4 with epsilon_1 = 1e-8 reaches it in 6 of 7 (the grid's b = 1e5 with
epsilon_1 <= 1e-5 in 7/7 at 1.7e6-3.6e6 shots; here 7.2e5 shots).

## 5. Reorganization of results/ and study loading

Checked 04:38 (`experiments/results_reorganization_2026-11-22/moves_applied_2026-11-22.log` against the three READMEs, programmatically; then
`sqdlab.config.load_study` on every `studies/*.toml`):

- The log lists 28 `mv` into `results/<system>/old_adhoc_and_neg/` (8 N2, 17 [2Fe-2S], 3 N2 14o) plus 15 nested 14o reports moved out of
  `results/n2_14o/final_improved_supercharged_end_to_end/` and moved back on 2026-11-23. **Every one of the 28 destination folders exists and is
  named in its system's README** (a `_fixed_conditions_in_caption` twin is named with its base folder). Every folder that sits in an
  `old_adhoc_and_neg/` today, including those moved before 2026-11-22 (N2: `end_to_end`, `angle_cap_magnitudes`, `exploration_first_round`,
  two snapshots, four earlier end-to-end variants), is named in the README. No moved-from path still exists. The 15 moved-back reports are in
  the 14o final folder and listed in its README section "Not here".
- `results/<system>/` now holds exactly the folders the READMEs say are kept: N2 and [2Fe-2S] 8 each (3 studies' output_dirs + twins,
  the two new-loop reports), N2 14o 4 (+ a `.DS_Store`).
- **All 14 current studies load** (`studies/*.toml`, not `old_adhoc_and_neg/`). One note: `n2_10o_final_improved_supercharged_end_to_end_fixed_sectors_allowed_by_symmetry.toml`
  names `results/n2/final_improved_supercharged_end_to_end_fixed_sectors_allowed_by_symmetry` as its output_dir, which does not exist (no report
  generated yet); not a reorganization error.
- `git status --short results/` is empty: the moves are not visible to git (results/ data are not tracked), so nothing needs committing there.

## 6. Questions for the owner

Each with the options the data can settle; nothing here needs an answer tonight.

1. **Which reading of the tie-break rule picks the policy?** (a) Best setting of each policy by the energy-for-the-shots criterion, then both
   criteria on that pair, paired by seed (section 1.3): b_max at 1.50 A, a split at 1.10 and 2.50 A (cost then gives b_min, which stops
   earlier at 3-5 x the error), no step 1 at [2Fe-2S]. (b) The page's route: at a wanted delta the energy is equal by construction, then cost
   (section 6.1 of the page): b_max on N2, b_min on [2Fe-2S] at 1.6 and 0.5 mHa (test F below says whether that [2Fe-2S] pick survives a
   matched b grid). (c) The energy-for-the-shots criterion alone: b_max everywhere (b_min 0/7 seeds at three systems). My recommendation is (c),
   because shots are the budget the loop sets and the dimension criterion rewards stopping early; the page should state which one the rule means.
2. **A tie band for "beats" (k = n).** The [2Fe-2S] counts (157 at the same shots, 18 or 21 at the same dimension, 0 or 3 "both") include
   runs that sit on the headline's plateau at ratios 0.98-0.99999. Options: (i) the page's existing 0.9-1.11 band, (ii) 1 %, (iii) none (as
   now, with the false-positive floor stated beside every count).
3. **A cap on a round's shots under the lowest-scored policy.** Without a floor the top-scored state gets score_max / score_min x b: 1e8-4e9
   shots at 10o (A7, A8), 3e9-4e15 at 14o. Options: (i) cap each round at b_max-equivalent shots (a new knob), (ii) require the floor and
   drop the no-floor arms from every table, (iii) leave as a documented failure mode (bug ledger entry).
4. **The 14o 2.50 A chemical-accuracy miss: shots or a floor?** The proposed run (section 4: epsilon_1 = 1e-7 at b = 1e4, or b = 1e5 at
   epsilon_1 = 1e-6, 2-3 seeds, 3-6 h each) separates them: 1.5-2.0 mHa at 2e7-5e7 shots means shots; a plateau above 2 mHa means the window or
   the angles. Options: run it (2 seeds, overnight), or extrapolate C2's single seed (1.38 mHa at 3.2e7 shots) and move on.
5. **epsilon_1 as a stop at all.** T1 shows the stop fires on one round's lowering, 3-25 x below the previous round's, so the error at the stop
   is 20-4,000 x the last lowering. Options to test at 10o (seconds per run): (i) stop when the mean lowering over the last k rounds (k = 3, 5)
   falls below epsilon_1, (ii) stop when the lowering per 1e4 shots falls below epsilon_1 (a shots-normalized rule, b-independent), (iii) keep
   the rule and give epsilon_1 per b from the grid (section 1.4's table). Each is a one-line change in `adaptive_round_policies.py` and 7 x 3
   runs per level at 10o.

## Appendix: scripts

Scratch folder at the time of writing: `/private/tmp/claude-501/-Users-rodrigo-Desktop-my-repos-seniority-sqd/f5d32297-a4e9-4748-a6a8-4ef1118772c3/scratchpad/review_fable` (lost with the session). Order to redo everything from the repository root with
`PYTHONPATH=. .venv/bin/python <script>`: gather.py -> score.py -> grid_analysis.py, scorer14o.py, tests.py (independent) -> testruns/run_tests.sh -> analyze_tests.py;
write_section1.py fills section 1's tables from the CSVs. Each script writes its CSV/text output next to itself.

### `gather.py`

```python
"""Gather every run of the new loop from the run records (not from the reports): one row per run.

For each sweep root -> experiment -> system -> replicate -> method folder, read every ``param_sweep_results_*_sampleonly_*.jsonl`` line
(seed, policy knobs, rounds_info) and every ``param_sweep_results_*_full_*.jsonl`` line (rotation_info, dimension), key both by
(seed, scorer, policy, b, eps1, eps2, floor, admission scorer), keep the last ``status == success`` line per key, join.
E_ref per system from the report's round_runs.csv (one value per system). Writes runs_all.csv next to this script.
"""
import glob, json, os, sys
import pandas as pd

REPO = "/Users/rodrigo/Desktop/my_repos/seniority-sqd"
OUT = os.path.dirname(os.path.abspath(__file__))
ROOTS = {
    "n2_10o_first": "experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/first_runs_of_the_new_loop/sqdlab_layout/n2_10o",
    "fe2s2_10o_first": "experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/first_runs_of_the_new_loop/sqdlab_layout/fe2s2_10o",
    "n2_14o_first": "experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/first_runs_of_the_new_loop/sqdlab_layout/n2_14o",
    "n2_10o_grid": "experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/grid_2026-11-20/sweep_root_n2",
    "fe2s2_10o_grid": "experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/grid_2026-11-20/sweep_root_fe2s2",
}
REPORTS = {
    "n2_10o_first": "results/n2/rounds_and_shots_decided_during_the_run",
    "fe2s2_10o_first": "results/fe2s2/rounds_and_shots_decided_during_the_run",
    "n2_14o_first": "results/n2_14o/rounds_and_shots_decided_during_the_run",
    "n2_10o_grid": "results/n2/rounds_and_shots_decided_during_the_run_grid",
    "fe2s2_10o_grid": "results/fe2s2/rounds_and_shots_decided_during_the_run_grid",
}


def key_of(c):
    return (c["seed"], c["adaptive_sampling_scorer"], c["shots_per_round_policy"], c["shots_per_round_policy_fixed_shots"],
            c["rounds_policy_energy_lowering_threshold"], c["sector_admission_threshold"], c.get("shots_per_round_policy_score_floor"),
            c["sector_admission_scorer"])


def last_success(files):
    out, n_fail, n_all = {}, 0, 0
    for f in sorted(files):
        for line in open(f):
            line = line.strip()
            if not line:
                continue
            d = json.loads(line)
            n_all += 1
            if d.get("status") != "success":
                n_fail += 1
                continue
            out[key_of(d["config"])] = d
    return out, n_fail, n_all


def e_ref(report_dir):
    f = glob.glob(os.path.join(REPO, report_dir, "csv", "*_round_runs.csv"))[0]
    r = pd.read_csv(f, usecols=["system", "E_ref"])
    vals = r.groupby("system")["E_ref"].agg(["min", "max"])
    assert (vals["max"] - vals["min"]).abs().max() < 1e-9, vals
    return {str(s): v for s, v in vals["min"].items()}


def to_int(s):
    try:
        return int(str(s).split()[-1])
    except Exception:
        return None


rows = []
for study, root in ROOTS.items():
    refs = e_ref(REPORTS[study])
    root = os.path.join(REPO, root)
    for exp in sorted(os.listdir(root)):
        exp_dir = os.path.join(root, exp)
        if not os.path.isdir(exp_dir):
            continue
        condition = exp.split("max20_", 1)[1]
        for system in sorted(os.listdir(exp_dir)):
            sys_dir = os.path.join(exp_dir, system)
            if not os.path.isdir(sys_dir):
                continue
            for rep in sorted(os.listdir(sys_dir)):
                rep_dir = os.path.join(sys_dir, rep)
                if not rep.startswith("replicate_"):
                    continue
                for method in sorted(os.listdir(rep_dir)):
                    run_dir = os.path.join(rep_dir, method)
                    if not os.path.isdir(run_dir):
                        continue
                    samples = glob.glob(os.path.join(run_dir, "**", "param_sweep_results_*sampleonly*.jsonl"), recursive=True)
                    fulls = glob.glob(os.path.join(run_dir, "**", "param_sweep_results_*_full_*.jsonl"), recursive=True)
                    S, sfail, sall = last_success(samples)
                    F, ffail, fall = last_success(fulls)
                    for k, s in S.items():
                        f = F.get(k)
                        c = s["config"]
                        ri = s.get("rounds_info") or {}
                        row = dict(study=study, condition=condition, system=system, replicate=int(rep.split("_")[1]), method=method,
                                   seed=k[0], scorer=k[1], policy=k[2], b=k[3], eps1=k[4], eps2=k[5], floor=k[6], admission_scorer=k[7],
                                   rounds=ri.get("rounds"), shots_used=ri.get("shots"), stop=ri.get("stop"),
                                   dim_sample=to_int(s.get("Total SDs (pre-split-spins)")), t_sample=s.get("execution_time"),
                                   E_ref=refs[str(float(system))] if system != "fe2s2" else refs["fe2s2"],
                                   run_dir=os.path.relpath(run_dir, REPO), n_sample_lines=sall, n_sample_failed=sfail,
                                   n_full_lines=fall, n_full_failed=ffail, has_full=f is not None)
                        if f is not None:
                            ro = f.get("rotation_info") or {}
                            sp = f.get("spin_info") or {}
                            row.update(dim=to_int(f.get("Total SDs (pre-split-spins)")), E_before=ro.get("E_before"), E_after=ro.get("E_after"),
                                       rot_converged=ro.get("converged"), rot_macro=ro.get("n_macro"), t_pp=f.get("execution_time"),
                                       S2=sp.get("S2"), E_calc=f.get("calculated_ground_state_energy"))
                        rows.append(row)
                    for k in F:
                        if k not in S:
                            rows.append(dict(study=study, condition=condition, system=system, replicate=int(rep.split("_")[1]), method=method,
                                             seed=k[0], scorer=k[1], policy=k[2], b=k[3], eps1=k[4], eps2=k[5], floor=k[6], admission_scorer=k[7],
                                             run_dir=os.path.relpath(run_dir, REPO), has_full=True, orphan_full=True))

df = pd.DataFrame(rows)
df["err_after"] = df["E_after"] - df["E_ref"]
df["err_before"] = df["E_before"] - df["E_ref"]
df.to_csv(os.path.join(OUT, "runs_all.csv"), index=False)
print(len(df), "runs;", df["has_full"].sum(), "with a full record;", df.get("orphan_full", pd.Series(dtype=bool)).fillna(False).sum(), "orphan full records")
print(df.groupby(["study"]).agg(n=("seed", "size"), full=("has_full", "sum"), neg_err=("err_after", lambda x: (x < 0).sum()),
                                  sample_failed=("n_sample_failed", "sum")).to_string())
print(df.groupby(["study", "condition"]).size().to_string())
```

### `score.py`

```python
"""Score every run against the stored references: ratios of CRITERIA recomputed from scratch (log-log interpolation of the stored
headline cells and the HCI table of the study's report), then per configuration x system: geometric mean over seeds, k of n below 1,
chemical accuracy k of n. Writes runs_scored.csv and config_summary.csv. Prints the first-runs arm tables."""
import glob, os
import numpy as np
import pandas as pd

REPO = "/Users/rodrigo/Desktop/my_repos/seniority-sqd"
OUT = os.path.dirname(os.path.abspath(__file__))
REPORTS = {
    "n2_10o_first": "results/n2/rounds_and_shots_decided_during_the_run",
    "fe2s2_10o_first": "results/fe2s2/rounds_and_shots_decided_during_the_run",
    "n2_14o_first": "results/n2_14o/rounds_and_shots_decided_during_the_run",
    "n2_10o_grid": "results/n2/rounds_and_shots_decided_during_the_run_grid",
    "fe2s2_10o_grid": "results/fe2s2/rounds_and_shots_decided_during_the_run_grid",
}
CHEM_ACC = 0.0016


def loglog(x, px, py):
    px, py = np.asarray(px, float), np.asarray(py, float)
    ok = np.isfinite(px) & np.isfinite(py) & (px > 0) & (py > 0)
    px, py = px[ok], py[ok]
    o = np.argsort(px)
    px, py = px[o], py[o]
    x = np.asarray(x, float)
    out = np.full(x.shape, np.nan)
    inside = np.isfinite(x) & (x >= px[0]) & (x <= px[-1])
    out[inside] = np.exp(np.interp(np.log(x[inside]), np.log(px), np.log(py)))
    return out


def sysname(s):
    return "fe2s2" if s == "fe2s2" else str(float(s))


runs = pd.read_csv(os.path.join(OUT, "runs_all.csv"), low_memory=False)
runs["sys"] = runs["system"].map(sysname)
for col in ["r_shots_headline", "r_dim_headline", "r_dim_hci_hf", "r_dim_hci_af"]:
    runs[col] = np.nan
for study, rep in REPORTS.items():
    cells = pd.read_csv(glob.glob(os.path.join(REPO, rep, "csv", "*_cells.csv"))[0], low_memory=False)
    head = cells[cells["headline"] == True]
    hci = pd.read_csv(glob.glob(os.path.join(REPO, rep, "csv", "*_hci.csv"))[0])
    m = runs["study"] == study
    for s in runs.loc[m, "sys"].unique():
        mm = m & (runs["sys"] == s)
        h = head[head["system"].astype(str).map(lambda v: sysname(v)) == s]
        if len(h):
            runs.loc[mm, "r_shots_headline"] = runs.loc[mm, "err_after"] / loglog(runs.loc[mm, "shots_used"], h["shots"], h["geom_mean"])
            runs.loc[mm, "r_dim_headline"] = runs.loc[mm, "err_after"] / loglog(runs.loc[mm, "dim"], h["mean_dim"], h["geom_mean"])
        for seed, col in [("hf", "r_dim_hci_hf"), ("af", "r_dim_hci_af")]:
            c = hci[(hci["system"].astype(str).map(sysname) == s) & (hci["seed"] == seed)]
            if len(c):
                runs.loc[mm, col] = runs.loc[mm, "err_after"] / loglog(runs.loc[mm, "dim"], c["dim"], c["err"])
runs["chem_acc"] = runs["err_after"] <= CHEM_ACC
runs["t_total"] = runs["t_sample"].fillna(0) + runs["t_pp"].fillna(0)

# arm labels for the first runs (the studies' [rounds_decided_during_the_run.arms])
def arm(r):
    if "grid" in r["study"]:
        return ""
    c, b, e1, sc = r["condition"], r["b"], r["eps1"], r["scorer"]
    if c == "highest_scored_state_gets_b":
        return {1000: "A1", 10000: "A2", 100000: "A3"}[int(b)]
    if c == "lowest_scored_state_gets_b_with_floor":
        return {1: "A4", 10: "A5", 100: "A6"}[int(b)]
    if c == "lowest_scored_state_gets_b_without_floor":
        return {1: "A7", 10: "A8"}[int(b)]
    if c == "highest_scored_state_gets_b_energy_lowering_threshold":
        return "B1" if np.isclose(e1, 1e-4) else "B2"
    if c == "lowest_scored_state_gets_b_energy_lowering_threshold":
        return "B3" if np.isclose(e1, 1e-4) else "B4"
    if c == "highest_scored_state_gets_b_admission_threshold_1e-7":
        return {10000: "C1", 100000: "C2"}[int(b)]
    if c == "highest_scored_state_gets_b_admission_not_squared":
        return "D1"
    if c == "highest_scored_state_gets_b_residual_norm_scorers":
        return "D2" if sc == "residual_norm" else "D3"
    if c == "lowest_scored_state_gets_b_residual_norm_scorers":
        return "D4" if sc == "residual_norm" else "D5"
    raise ValueError(c)


runs["arm"] = runs.apply(arm, axis=1)
runs.to_csv(os.path.join(OUT, "runs_scored.csv"), index=False)

CFG = ["study", "condition", "arm", "policy", "scorer", "b", "eps1", "eps2", "floor", "admission_scorer"]
RATIOS = ["r_shots_headline", "r_dim_headline", "r_dim_hci_hf", "r_dim_hci_af"]


def gm(x):
    x = x.dropna()
    return float(np.exp(np.log(x).mean())) if len(x) else np.nan


def summarize(g):
    out = dict(n=len(g), seeds=",".join(str(int(v)) for v in sorted(g["replicate"])), gm_err_mHa=gm(g["err_after"]) * 1e3,
               max_err_mHa=g["err_after"].max() * 1e3, chem_k=int(g["chem_acc"].sum()), mean_dim=g["dim"].mean(),
               mean_shots=g["shots_used"].mean(), gm_shots=gm(g["shots_used"]), mean_rounds=g["rounds"].mean(),
               gm_t_total=gm(g["t_total"]), rot_unconverged=int((g["rot_converged"] == False).sum()))
    for r in RATIOS:
        v = g[r]
        out[r + "_gm"] = gm(v)
        out[r + "_k"] = int((v < 1).sum())
        out[r + "_scored"] = int(v.notna().sum())
    return pd.Series(out)


summary = runs.groupby(CFG + ["sys"], dropna=False).apply(summarize).reset_index()
summary.to_csv(os.path.join(OUT, "config_summary.csv"), index=False)

pd.set_option("display.width", 250)
ARMS = ["A1", "A2", "A3", "A4", "A5", "A6", "A7", "A8", "B1", "B2", "B3", "B4", "C1", "C2", "D1", "D2", "D3", "D4", "D5"]
for study in ["n2_10o_first", "fe2s2_10o_first", "n2_14o_first"]:
    t = summary[summary["study"] == study].copy()
    t["arm"] = pd.Categorical(t["arm"], ARMS, ordered=True)
    t = t.sort_values(["sys", "arm"])
    cols = ["sys", "arm", "n", "gm_err_mHa", "max_err_mHa", "chem_k", "mean_dim", "gm_shots", "mean_rounds",
            "r_shots_headline_gm", "r_shots_headline_k", "r_shots_headline_scored", "r_dim_headline_gm", "r_dim_headline_k", "r_dim_headline_scored",
            "r_dim_hci_hf_gm", "r_dim_hci_hf_k", "r_dim_hci_hf_scored"]
    if study.startswith("fe2s2"):
        cols += ["r_dim_hci_af_gm", "r_dim_hci_af_k", "r_dim_hci_af_scored"]
    print("=====", study)
    print(t[cols].to_string(index=False, float_format=lambda v: f"{v:.3g}"))
```

### `grid_analysis.py`

```python
"""The 10o factorial grid (7 seeds): (A) the shot allocation policy (highest-scored state gets b_max, or lowest-scored funded state gets
b_min) at its best setting per system by the owner's tie-break rule; (B) the rules for epsilon_1 and epsilon_2 against a wanted error delta."""
import itertools, os
import numpy as np
import pandas as pd

OUT = os.path.dirname(os.path.abspath(__file__))
pd.set_option("display.width", 320)
runs = pd.read_csv(os.path.join(OUT, "runs_scored.csv"), low_memory=False)
g = runs[runs["study"].str.endswith("_grid")].copy()
g["floor"] = g["floor"].fillna(-1)
CFG = ["policy", "scorer", "b", "floor", "eps1", "eps2"]
RAT = {"rS": "r_shots_headline", "rDh": "r_dim_headline", "rHF": "r_dim_hci_hf", "rAF": "r_dim_hci_af"}


def gm(x):
    x = pd.Series(x).dropna()
    return float(np.exp(np.log(x).mean())) if len(x) else np.nan


def signflip(d):
    d = np.asarray(d, float)
    d = d[np.isfinite(d)]
    n = len(d)
    if n == 0:
        return np.nan, np.nan, 0
    s = d.sum()
    sums = np.array([np.dot(signs, np.abs(d)) for signs in itertools.product([-1, 1], repeat=n)])
    return float(np.mean(np.abs(sums) >= abs(s) - 1e-12)), float(np.mean(sums <= s + 1e-12)), n


def summarize(x):
    out = dict(n=len(x), err_gm_mHa=gm(x["err_after"]) * 1e3, err_max_mHa=x["err_after"].max() * 1e3, chem_k=int((x["err_after"] <= 1.6e-3).sum()),
               shots_gm=gm(x["shots_used"]), dim_mean=x["dim"].mean(), t_gm=gm(x["t_total"]), rounds_mean=x["rounds"].mean())
    for k, c in RAT.items():
        out[k] = gm(x[c]); out[k + "_k"] = int((x[c] < 1).sum()); out[k + "_n"] = int(x[c].notna().sum())
    return pd.Series(out)


S = g.groupby(CFG + ["sys"]).apply(summarize).reset_index()
S.to_csv(os.path.join(OUT, "grid_config_summary.csv"), index=False)
systems = ["1.1", "1.5", "2.5", "fe2s2"]

print("################ A. POLICY: highest-scored gets b_max vs lowest-scored funded gets b_min")
print("\n--- A1. Best configuration per policy and system by each energy criterion (GM over 7 seeds; only configurations scored in all 7 seeds)")
best_rows = []
for s in systems:
    for crit in ["rS", "rDh", "rHF", "rAF"]:
        if s != "fe2s2" and crit == "rAF":
            continue
        for pol in ["fixed_shots_to_highest_scored_state", "fixed_shots_to_lowest_scored_state"]:
            t = S[(S["sys"] == s) & (S["policy"] == pol) & (S[crit + "_n"] == 7)]
            if t.empty:
                continue
            b = t.sort_values(crit).iloc[0]
            best_rows.append(dict(sys=s, criterion=crit, policy=pol.split("_to_")[1].replace("_scored_state", ""), scorer=b["scorer"], b=b["b"],
                                  floor=b["floor"], eps1=b["eps1"], eps2=b["eps2"], gm=b[crit], k=b[crit + "_k"], err_gm_mHa=b["err_gm_mHa"],
                                  shots_gm=b["shots_gm"], dim_mean=b["dim_mean"], t_gm=b["t_gm"], rS=b["rS"], rDh=b["rDh"], rHF=b["rHF"], rAF=b["rAF"]))
B = pd.DataFrame(best_rows)
print(B.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
B.to_csv(os.path.join(OUT, "grid_best_per_policy.csv"), index=False)

print("\n--- A2. Paired by seed: the best b_max configuration (by rS) against the best b_min configuration (by rS), per system; ratios lowest/highest")
for s in systems:
    hb = B[(B.sys == s) & (B.criterion == "rS") & (B.policy == "highest")].iloc[0]
    lb = B[(B.sys == s) & (B.criterion == "rS") & (B.policy == "lowest")].iloc[0]
    def pick(row, pol):
        m = (g["sys"] == s) & (g["policy"] == pol) & (g["scorer"] == row["scorer"]) & np.isclose(g["b"], row["b"]) & np.isclose(g["eps1"], row["eps1"]) & np.isclose(g["eps2"], row["eps2"])
        if pol.endswith("lowest_scored_state"):
            m &= np.isclose(g["floor"], row["floor"])
        return g[m].set_index("seed").sort_index()
    H = pick(hb, "fixed_shots_to_highest_scored_state"); L = pick(lb, "fixed_shots_to_lowest_scored_state")
    idx = H.index.intersection(L.index); H, L = H.loc[idx], L.loc[idx]
    line = f"{s}: n = {len(idx)}; highest = ({hb.scorer}, b {hb.b:g}, e1 {hb.eps1:g}, e2 {hb.eps2:g}); lowest = ({lb.scorer}, b {lb.b:g}, floor {lb.floor:g}, e1 {lb.eps1:g}, e2 {lb.eps2:g})"
    print(line)
    for name, col in [("err_after", "err_after"), ("rS", RAT["rS"]), ("rDh", RAT["rDh"]), ("rHF", RAT["rHF"]), ("rAF", RAT["rAF"]), ("shots", "shots_used"), ("dim", "dim"), ("time", "t_total")]:
        ratio = (L[col] / H[col]).to_numpy(float)
        two, one, n = signflip(np.log(ratio[np.isfinite(ratio)]))
        if n:
            print(f"    {name:9s} GM(lowest/highest) = {gm(ratio):.3f}  k(lowest better) = {(ratio < 1).sum()}/{n}  two-sided p = {two:.3f}")

print("\n--- A3. Per (scorer, eps1, eps2) cell: best b within b_max vs best (b, floor) within b_min, on rS and on the dimension criterion (rHF; rAF too for fe2s2); who wins")
for s in systems:
    t = S[(S["sys"] == s)]
    wins = {"highest_both": 0, "lowest_both": 0, "split": 0, "unscored": 0}
    details = []
    for (sc, e1, e2), c in t.groupby(["scorer", "eps1", "eps2"]):
        hi = c[(c.policy == "fixed_shots_to_highest_scored_state") & (c["rS_n"] == 7)]
        lo = c[(c.policy == "fixed_shots_to_lowest_scored_state") & (c["rS_n"] == 7)]
        if hi.empty or lo.empty:
            wins["unscored"] += 1; continue
        hbest, lbest = hi.sort_values("rS").iloc[0], lo.sort_values("rS").iloc[0]
        dcrit = "rHF"
        a = hbest["rS"] < lbest["rS"]
        bb = (hbest[dcrit] < lbest[dcrit]) if np.isfinite(hbest[dcrit]) and np.isfinite(lbest[dcrit]) else None
        if bb is None:
            wins["split"] += 1; tag = "dimension criterion unscored"
        elif a and bb:
            wins["highest_both"] += 1; tag = "highest"
        elif (not a) and (not bb):
            wins["lowest_both"] += 1; tag = "lowest"
        else:
            wins["split"] += 1; tag = "split"
        details.append(f"      {sc:32s} e1 {e1:g} e2 {e2:g}: highest best b {hbest.b:g} rS {hbest.rS:.2f} {dcrit} {hbest[dcrit]:.2f} | lowest best b {lbest.b:g} floor {lbest.floor:g} rS {lbest.rS:.2f} {dcrit} {lbest[dcrit]:.2f} -> {tag}")
    print(s, wins)
    print("\n".join(details))

print("\n--- A4. Marginal view: GM over all configurations of each policy (every b, floor, scorer, eps1, eps2), per system")
for s in systems:
    t = g[g.sys == s]
    for pol, c in t.groupby("policy"):
        print(f"{s} {pol.split('_to_')[1]:28s} runs {len(c):5d} err_gm {gm(c.err_after)*1e3:.3f} mHa  rS {gm(c[RAT['rS']]):.2f} (k {int((c[RAT['rS']]<1).sum())}/{int(c[RAT['rS']].notna().sum())})  "
              f"rDh {gm(c[RAT['rDh']]):.2f}  rHF {gm(c[RAT['rHF']]):.2f}  rAF {gm(c[RAT['rAF']]):.2f}  shots_gm {gm(c.shots_used):.3g}  chem {int((c.err_after<=1.6e-3).sum())}/{len(c)}")

print("\n################ B. RULES FOR eps1 AND eps2 AGAINST A WANTED ERROR delta (10o grid)")
print("\n--- B1. Highest-scored policy, exact PT scorer: k of 7 seeds with err_after <= delta, by eps1 (rows) and (b, eps2) (columns); per system")
for s in systems:
    for delta in [1.6e-3, 1.6e-4]:
        t = g[(g.sys == s) & (g.policy == "fixed_shots_to_highest_scored_state") & (g.scorer == "en")]
        p = t.assign(ok=t.err_after <= delta).pivot_table(index="eps1", columns=["eps2", "b"], values="ok", aggfunc="sum")
        print(f"{s}, delta = {delta*1e3:g} mHa (k of 7 seeds at or below delta)"); print(p.to_string())

print("\n--- B2. err_after / eps1 (dimensionless) for the highest-scored policy, exact PT: median and max over seeds, by system, eps1, b (eps2 = 1e-6)")
t = g[(g.policy == "fixed_shots_to_highest_scored_state") & (g.scorer == "en") & np.isclose(g.eps2, 1e-6)]
t = t.assign(ratio=t.err_after / t.eps1)
print(t.groupby(["sys", "eps1", "b"])["ratio"].agg(median="median", max="max", min="min").unstack("b").to_string(float_format=lambda v: f"{v:.1f}"))
print("\n     the same with every eps2 and scorer pooled (highest policy): quantiles of err_after/eps1 by system and eps1")
t = g[(g.policy == "fixed_shots_to_highest_scored_state")]
t = t.assign(ratio=t.err_after / t.eps1)
print(t.groupby(["sys", "eps1"])["ratio"].quantile([0.5, 0.9, 1.0]).unstack().to_string(float_format=lambda v: f"{v:.1f}"))

print("\n--- B3. eps2: GM err_after (mHa) and k of 7 at chemical accuracy / at 0.16 mHa, by eps2, for the highest policy, exact PT, b = 1e4, eps1 = 1e-6; and the best over b, eps1")
for s in systems:
    t = g[(g.sys == s) & (g.policy == "fixed_shots_to_highest_scored_state") & (g.scorer == "en")]
    for e2 in [1e-6, 1e-7, 1e-8]:
        c = t[np.isclose(t.eps2, e2) & np.isclose(t.b, 1e4) & np.isclose(t.eps1, 1e-6)]
        allc = t[np.isclose(t.eps2, e2)]
        print(f"{s} eps2 {e2:g}: b1e4,e1 1e-6: err_gm {gm(c.err_after)*1e3:.4f} mHa, max {c.err_after.max()*1e3:.4f}, k<=1.6: {int((c.err_after<=1.6e-3).sum())}/7, k<=0.16: {int((c.err_after<=1.6e-4).sum())}/7, dim {c.dim.mean():.0f}, shots_gm {gm(c.shots_used):.3g}; "
              f"all b/e1 at this eps2: min err {allc.err_after.min()*1e3:.4f} mHa, share<=0.16 {np.mean(allc.err_after<=1.6e-4):.2f}")

print("\n--- B4. Which (eps1, eps2) keep err_after <= delta in ALL 7 seeds, for every b of the highest policy with exact PT? (per system; the smallest eps1 that passes)")
for s in systems:
    t = g[(g.sys == s) & (g.policy == "fixed_shots_to_highest_scored_state") & (g.scorer == "en")]
    for delta in [1.6e-3, 1.6e-4]:
        ok = t.assign(ok=t.err_after <= delta).groupby(["eps1", "eps2", "b"])["ok"].sum().unstack("b")
        passing = ok[(ok == 7).all(axis=1)].index.tolist()
        passing_b1e4 = ok[ok[10000.0] == 7].index.tolist()
        print(f"{s} delta {delta*1e3:g} mHa: (eps1, eps2) passing 7/7 at every b: {passing}; at b = 1e4: {passing_b1e4}")

print("\n--- B5. Prefix check of eps1 within the grid: for the same (policy, scorer, b, floor, eps2, seed), do the eps1 = 1e-4 and 1e-5 runs have fewer rounds and no more shots than eps1 = 1e-6?")
k = g.set_index(["sys", "policy", "scorer", "b", "floor", "eps2", "seed", "eps1"])[["rounds", "shots_used", "err_before", "err_after"]].unstack("eps1")
viol_r = ((k["rounds"][1e-4] > k["rounds"][1e-5]) | (k["rounds"][1e-5] > k["rounds"][1e-6])).sum()
viol_s = ((k["shots_used"][1e-4] > k["shots_used"][1e-5]) | (k["shots_used"][1e-5] > k["shots_used"][1e-6])).sum()
same_r = ((k["rounds"][1e-4] == k["rounds"][1e-5]) & (k["rounds"][1e-5] == k["rounds"][1e-6])).sum()
print(f"triples: {len(k)}; rounds not monotone: {viol_r}; shots not monotone: {viol_s}; all three stopped at the same round: {same_r}")
print("  err_before monotone (1e-6 <= 1e-5 <= 1e-4) violations:", int(((k["err_before"][1e-6] > k["err_before"][1e-5] + 1e-12) | (k["err_before"][1e-5] > k["err_before"][1e-4] + 1e-12)).sum()),
      "; err_after monotone violations:", int(((k["err_after"][1e-6] > k["err_after"][1e-5] + 1e-12) | (k["err_after"][1e-5] > k["err_after"][1e-4] + 1e-12)).sum()))
```

### `scorer14o.py`

```python
"""The 14o scorer comparison (A2: exact PT vs D3: residual norm not squared; b = 1e4 to the highest-scored state, eps1 1e-5, eps2 1e-6)
and the eps1 comparison (B1 1e-4, A2 1e-5, B2 1e-6), paired by seed and geometry from the run records. Sign-flip test: exact,
two-sided (and one-sided) on the paired differences of log(err_after); the smallest p with n pairs is 2/2^n (one-sided 1/2^n)."""
import itertools, os
import numpy as np
import pandas as pd

OUT = os.path.dirname(os.path.abspath(__file__))
runs = pd.read_csv(os.path.join(OUT, "runs_scored.csv"), low_memory=False)
r = runs[runs["study"] == "n2_14o_first"]


def signflip(d):
    """Exact sign-flip test on the paired differences d: two-sided p = share of the 2^n sign assignments whose |sum| >= |sum(d)|;
    one-sided (A better, d < 0) p = share with sum <= sum(d)."""
    d = np.asarray(d, float)
    n = len(d)
    s = d.sum()
    sums = np.array([np.dot(signs, np.abs(d)) for signs in itertools.product([-1, 1], repeat=n)])
    two = float(np.mean(np.abs(sums) >= abs(s) - 1e-12))
    one = float(np.mean(sums <= s + 1e-12))
    return two, one


def paired(arm_a, arm_b, label):
    a = r[r["arm"] == arm_a].set_index(["system", "seed"])
    b = r[r["arm"] == arm_b].set_index(["system", "seed"])
    both = a.index.intersection(b.index)
    a, b = a.loc[both], b.loc[both]
    print(f"\n=== {label}: {arm_b} / {arm_a}, pairs where both finished")
    rows = []
    for sysname in ["1.10", "1.50", "2.50"]:
        ia = a[a.index.get_level_values(0) == sysname]
        ib = b.loc[ia.index]
        n = len(ia)
        ratio_err = ib["err_after"].to_numpy() / ia["err_after"].to_numpy()
        ratio_dim = ib["dim"].to_numpy() / ia["dim"].to_numpy()
        ratio_shots = ib["shots_used"].to_numpy() / ia["shots_used"].to_numpy()
        ratio_t = ib["t_total"].to_numpy() / ia["t_total"].to_numpy()
        two, one = signflip(np.log(ratio_err))
        rows.append(dict(system=sysname, n=n, seeds=",".join(str(int(x)) for x in sorted(ia["replicate"])),
                         err_a_mHa=np.exp(np.log(ia["err_after"]).mean()) * 1e3, err_b_mHa=np.exp(np.log(ib["err_after"]).mean()) * 1e3,
                         gm_ratio_err=np.exp(np.log(ratio_err).mean()), k_b_better=int((ratio_err < 1).sum()),
                         p_two_sided=two, p_one_sided_b_better=one, p_min_two_sided=2 / 2 ** n,
                         gm_ratio_dim=np.exp(np.log(ratio_dim).mean()), gm_ratio_shots=np.exp(np.log(ratio_shots).mean()),
                         gm_ratio_time=np.exp(np.log(ratio_t).mean()),
                         chem_a=int((ia["err_after"] <= 0.0016).sum()), chem_b=int((ib["err_after"] <= 0.0016).sum()),
                         per_seed_ratio_err=" ".join(f"{v:.2f}" for v in ratio_err)))
    t = pd.DataFrame(rows)
    pd.set_option("display.width", 300)
    print(t.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    # pooled over geometries (seeds x geometries as units)
    ratio = (b["err_after"] / a["err_after"]).to_numpy()
    two, one = signflip(np.log(ratio))
    print(f"pooled: n = {len(ratio)}, gm ratio = {np.exp(np.log(ratio).mean()):.3f}, k below 1 = {(ratio < 1).sum()}, "
          f"two-sided p = {two:.4f}, one-sided ({arm_b} better) p = {one:.4f}, smallest two-sided p = {2 / 2 ** len(ratio):.2e}")
    return t


t1 = paired("A2", "D3", "allocation scorer: residual norm not squared (D3) against exact PT (A2)")
t2 = paired("A2", "B1", "eps1: 1e-4 (B1) against 1e-5 (A2)")
t3 = paired("A2", "B2", "eps1: 1e-6 (B2) against 1e-5 (A2)")
t4 = paired("B1", "B2", "eps1: 1e-6 (B2) against 1e-4 (B1)")
pd.concat([t1.assign(cmp="D3/A2"), t2.assign(cmp="B1/A2"), t3.assign(cmp="B2/A2"), t4.assign(cmp="B2/B1")]).to_csv(os.path.join(OUT, "scorer14o_pairs.csv"), index=False)

print("\n=== per-seed values of A2, D3, B1, B2 at 14o (err after rotation in mHa, dim, shots used, rounds)")
cols = ["system", "replicate", "arm", "err_after", "err_before", "dim", "shots_used", "rounds", "stop", "rot_converged", "t_sample", "t_pp"]
v = r[r["arm"].isin(["A2", "D3", "B1", "B2"])][cols].copy()
v["err_after"] *= 1e3
v["err_before"] *= 1e3
print(v.sort_values(["system", "arm", "replicate"]).to_string(index=False, float_format=lambda x: f"{x:.4g}"))
```

### `tests.py`

```python
"""Record-based tests of the explanations (section 4): T1 the epsilon_1 stop and the remaining error; T2 [2Fe-2S] weight left outside the
admitted sectors (epsilon_2 floor); T4 D3 against A2 at matched shots from the round trajectories (14o)."""
import glob, os
import numpy as np
import pandas as pd

REPO = "/Users/rodrigo/Desktop/my_repos/seniority-sqd"
OUT = os.path.dirname(os.path.abspath(__file__))
pd.set_option("display.width", 300)
runs = pd.read_csv(os.path.join(OUT, "runs_scored.csv"), low_memory=False)


def summary_file(row):
    e1 = f"{row.eps1:g}" if row.eps1 >= 1e-4 else f"{row.eps1:.0e}".replace("e-0", "e-0")
    e1 = {1e-4: "0.0001", 1e-5: "1e-05", 1e-6: "1e-06", 1e-7: "1e-07"}[round(row.eps1, 12)]
    e2 = {1e-6: "1e-06", 1e-7: "1e-07", 1e-8: "1e-08", 1e-3: "0.001"}[round(row.eps2, 12)]
    pat = os.path.join(REPO, row.run_dir, "**", f"round_summary_*shotsbmax{int(row.b)}_*roundsdE{e1}_*admitDres{e2}_*.csv")
    f = glob.glob(pat, recursive=True)
    return f[0] if len(f) == 1 else None


print("################ T1. epsilon_1: the error at the stop against the last lowering (10o grid, b_max, exact PT, eps2 = 1e-6)")
g = runs[(runs.study == "n2_10o_grid") | (runs.study == "fe2s2_10o_grid")]
g = g[(g.policy == "fixed_shots_to_highest_scored_state") & (g.scorer == "en") & np.isclose(g.eps2, 1e-6)]
rows = []
for _, r in g.iterrows():
    f = summary_file(r)
    if f is None:
        rows.append(dict(sys=r.sys, b=r.b, eps1=r.eps1, seed=r.seed, missing=True)); continue
    t = pd.read_csv(f)
    E0 = t["E0"].to_numpy(float)
    low = -np.diff(E0)          # lowering per round (positive when E0 falls)
    last = low[-1] if len(low) else np.nan
    prev = low[-2] if len(low) > 1 else np.nan
    ratio = last / prev if len(low) > 1 and prev > 0 else np.nan
    geo_tail = last * ratio / (1 - ratio) if np.isfinite(ratio) and 0 < ratio < 1 else np.nan
    err0 = E0[-1] - r.E_ref
    rows.append(dict(sys=r.sys, b=r.b, eps1=r.eps1, seed=r.seed, rounds=len(E0), last_lowering=last, ratio_last_prev=ratio,
                     err_before=err0, err_over_last=err0 / last if last > 0 else np.nan, geo_tail=geo_tail,
                     err_over_geo_tail=err0 / geo_tail if np.isfinite(geo_tail) and geo_tail > 0 else np.nan,
                     stop_lowering_below_eps1=last < r.eps1, mean_lowering_last5=low[-5:].mean() if len(low) >= 5 else np.nan))
T = pd.DataFrame(rows)
print("runs:", len(T), "; summary file not found:", int(T.get("missing", pd.Series(dtype=bool)).fillna(False).sum()))
print("stop rule holds (last lowering < eps1):", int(T["stop_lowering_below_eps1"].sum()), "of", T["stop_lowering_below_eps1"].notna().sum())
print("\nerr_before / last lowering (how many 'last lowerings' are still missing at the stop): median [min, max] by system, b (eps1 pooled)")
print(T.groupby(["sys", "b"])["err_over_last"].agg(median="median", min="min", max="max").to_string(float_format=lambda v: f"{v:.0f}"))
print("\nby system and eps1 (b pooled):")
print(T.groupby(["sys", "eps1"])["err_over_last"].agg(median="median", min="min", max="max").to_string(float_format=lambda v: f"{v:.0f}"))
print("\nratio of the last two lowerings (decay per round at the stop): median by system, b")
print(T.groupby(["sys", "b"])["ratio_last_prev"].agg(median="median", q10=lambda x: x.quantile(0.1), q90=lambda x: x.quantile(0.9)).to_string(float_format=lambda v: f"{v:.2f}"))
print("\nactual remaining error / geometric-tail prediction last*r/(1-r) (1 = the tail predicts the error): quantiles by system")
print(T.groupby("sys")["err_over_geo_tail"].quantile([0.1, 0.5, 0.9]).unstack().to_string(float_format=lambda v: f"{v:.2f}"))
print("share of runs where the geometric tail is defined (0 < r < 1):", T["err_over_geo_tail"].notna().mean().round(2))
T.to_csv(os.path.join(OUT, "test_T1_eps1_tail.csv"), index=False)

print("\n################ T2. [2Fe-2S]: weight left outside the admitted sectors (summed_dres_left_outside at the last round) against the error, by eps2")
f = runs[(runs.study == "fe2s2_10o_grid") & (runs.policy == "fixed_shots_to_highest_scored_state") & (runs.scorer == "en") & np.isclose(runs.b, 1e4) & np.isclose(runs.eps1, 1e-6)]
rows = []
for _, r in f.iterrows():
    sf = summary_file(r)
    t = pd.read_csv(sf)
    rows.append(dict(eps2=r.eps2, seed=r.seed, rounds=len(t), dres_outside_last=t["summed_dres_left_outside"].iloc[-1], dres_outside_max=t["summed_dres_left_outside"].max(),
                     n_admitted=t["n_admitted"].iloc[-1], n_candidates_last=t["n_candidates"].iloc[-1], err_before_mHa=r.err_before * 1e3, err_after_mHa=r.err_after * 1e3, dim=r.dim))
T2 = pd.DataFrame(rows).sort_values(["eps2", "seed"])
print(T2.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
print("\nmedian by eps2:"); print(T2.groupby("eps2")[["dres_outside_last", "n_admitted", "err_before_mHa", "err_after_mHa", "dim"]].median().to_string(float_format=lambda v: f"{v:.4g}"))
# N2 for contrast
n = runs[(runs.study == "n2_10o_grid") & (runs.policy == "fixed_shots_to_highest_scored_state") & (runs.scorer == "en") & np.isclose(runs.b, 1e4) & np.isclose(runs.eps1, 1e-6)]
rows = []
for _, r in n.iterrows():
    t = pd.read_csv(summary_file(r))
    rows.append(dict(sys=r.sys, eps2=r.eps2, dres_outside_last=t["summed_dres_left_outside"].iloc[-1], n_admitted=t["n_admitted"].iloc[-1], err_before_mHa=r.err_before * 1e3))
print("\nN2 for contrast, median by system and eps2:")
print(pd.DataFrame(rows).groupby(["sys", "eps2"]).median().to_string(float_format=lambda v: f"{v:.4g}"))

print("\n################ T4. 14o: D3 (residual norm not squared) against A2 (exact PT) at matched shots, from D3's round trajectory")
r14 = runs[(runs.study == "n2_14o_first") & runs.arm.isin(["A2", "D3"])]
rows = []
for (sysname, seed), grp in r14.groupby(["sys", "seed"]):
    if set(grp.arm) != {"A2", "D3"}:
        continue
    a = grp[grp.arm == "A2"].iloc[0]; d = grp[grp.arm == "D3"].iloc[0]
    td = pd.read_csv(summary_file(d)); ta = pd.read_csv(summary_file(a))
    cum_d = td["shots_round"].cumsum().to_numpy(float); E_d = td["E0"].to_numpy(float); dets_d = td["cumulative_unique_dets"].to_numpy(float)
    cum_a = ta["shots_round"].cumsum().to_numpy(float); E_a = ta["E0"].to_numpy(float)
    assert abs(cum_a[-1] - a.shots_used) < 1 and abs(cum_d[-1] - d.shots_used) < 1
    # D3's last round with cumulative shots <= A2's total (D3 at no more shots than A2)
    i = np.searchsorted(cum_d, cum_a[-1], side="right") - 1
    # linear interpolation of D3's E0 in log shots at A2's total (between rounds i and i+1)
    if i + 1 < len(cum_d):
        w = (np.log(cum_a[-1]) - np.log(cum_d[i])) / (np.log(cum_d[i + 1]) - np.log(cum_d[i]))
        E_interp = E_d[i] + w * (E_d[i + 1] - E_d[i])
    else:
        E_interp = E_d[i]
    # and A2's E0 at D3's final shots is not available (A2 stopped earlier), so also: A2 final vs D3 at <= shots
    rows.append(dict(sys=sysname, seed=seed, A2_shots=cum_a[-1], A2_err0_mHa=(E_a[-1] - a.E_ref) * 1e3, A2_dim=a.dim,
                     D3_round_at_A2_shots=i + 1, D3_shots_there=cum_d[i], D3_err0_there_mHa=(E_d[i] - a.E_ref) * 1e3, D3_dets_there=dets_d[i],
                     D3_err0_interp_mHa=(E_interp - a.E_ref) * 1e3, D3_final_err0_mHa=(E_d[-1] - a.E_ref) * 1e3, D3_final_shots=cum_d[-1],
                     ratio_matched=(E_interp - a.E_ref) / (E_a[-1] - a.E_ref)))
T4 = pd.DataFrame(rows).sort_values(["sys", "seed"])
print(T4.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
print("\nGM of D3/A2 error before rotation at matched shots (interpolated), k(D3 lower), by geometry:")
print(T4.groupby("sys")["ratio_matched"].agg(gm=lambda x: np.exp(np.log(x).mean()), k_lower=lambda x: int((x < 1).sum()), n="size").to_string(float_format=lambda v: f"{v:.3f}"))
T4.to_csv(os.path.join(OUT, "test_T4_matched_shots.csv"), index=False)
```

### `testruns/run_tests.sh`

```zsh
#!/bin/zsh
# Two 10o test chains for section 4 (reviewer 2), each sequential over the grid's 7 seeds, run in parallel (2 main.py at a time).
# Chain F: [2Fe-2S], highest-scored policy at b = 1 and 10 (below the grid's smallest b_max level of 100), exact PT, eps1 1e-4, eps2 1e-6.
# Chain N: N2 1.10 A, highest-scored policy, b = 1e4, exact PT, eps2 1e-6, eps1 = 1e-7 and 1e-8 (below the grid's smallest level).
# Everything (output, cache) under this folder. Commands copied from the grid's sweep_manifest.jsonl (exit 0 records), with the levels,
# output dir, cache dir and --n-jobs changed.
set -u
REPO=/Users/rodrigo/Desktop/my_repos/seniority-sqd
PY=$REPO/.venv/bin/python
SCRIPT=$REPO/experiments/parameter_sweep_naive_grid_search.py
HERE=$(cd "$(dirname "$0")" && pwd)
cd $REPO
export PYTHONPATH=$REPO

chain_fe2s2() {
  local seeds=(2689948329 645016387 3034352549 4096056212 1240680377 3174756934 1023430327)
  local k=0
  for seed in $seeds; do
    k=$((k+1))
    local out=$HERE/fe2s2_bmax_small_b/replicate_$k/en
    mkdir -p $out
    echo "$(date '+%H:%M:%S') F sample replicate $k seed $seed" >> $HERE/run_tests.log
    $PY $SCRIPT --molecule-input $REPO/experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/grid_2026-11-20/fcidump_copy/fe2s2_10e10o_casscf_FCIDUMP \
      --adaptive-sampling true --adaptive-sampling-scorer en --export-round-history --csf-active-spaces "[[0, 9]]" --lowest-mo-ucsf 0 --highest-mo-ucsf 9 \
      --max-seniority 10 --pair-amplitude-source en-csf --theta-ref-seniority 10 --supplement-en-by-mp2 false --orbene-source diag_h1 --mp2-ampld-thrsh 0.0 --avo false \
      --rounds-policy until_energy_lowering_below_threshold --rounds-policy-energy-lowering-threshold 0.0001 \
      --shots-per-round-policy fixed_shots_to_highest_scored_state --shots-per-round-policy-fixed-shots 1,10 \
      --exploration 0.0 --adaptation 1.0 --explicit-access-to-qsense-amplitudes false --enrich-between-rounds true --enforce-spin-symmetry true \
      --initial-sectors 10 --sector-admission-scorer support_residual_norm --sector-admission-threshold 1e-06 \
      --en-csf-angle-reference previous_round_psi0 --en-csf-angle-cap-magnitude fifth_pi --ucsf-pair-excitation-order fermi_level_distance \
      --per-state-seeding true --flat-sampling-within-each-state false --eigensolver-tol 1e-08 --enrich-samples true --split-spins false \
      --rotate-orbitals true --rotation-gradient-method analytical --rotation-max-macro 20 \
      --output-dir $out --cache-dir $HERE/ucsf_cache_fe2s2 --seed $seed --match-seed --export-allocation --n-jobs 1 --nparal 1 --sample-only \
      --export-round-history --export-subspace-ground-states > $out/sample.log 2>&1
    echo "$(date '+%H:%M:%S') F sample replicate $k exit $?" >> $HERE/run_tests.log
    $PY $SCRIPT --molecule-input $REPO/experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/grid_2026-11-20/fcidump_copy/fe2s2_10e10o_casscf_FCIDUMP \
      --csf-active-spaces "[[0, 9]]" --lowest-mo-ucsf 0 --highest-mo-ucsf 9 --max-seniority 10 --pair-amplitude-source en-csf --theta-ref-seniority 10 \
      --supplement-en-by-mp2 false --orbene-source diag_h1 --mp2-ampld-thrsh 0.0 --avo false --enrich-samples true --split-spins false \
      --rotate-orbitals true --rotation-gradient-method analytical --rotation-max-macro 20 --from-samples \
      --jsonl-dir $out/Results_unknown_stretch --sds-dir $out/Results_unknown_stretch --output-dir $out/Results_unknown_stretch \
      --seed $seed --match-seed --n-jobs 1 --nparal 1 --export-subspace-ground-states > $out/pp.log 2>&1
    echo "$(date '+%H:%M:%S') F pp replicate $k exit $?" >> $HERE/run_tests.log
  done
  echo "$(date '+%H:%M:%S') F done" >> $HERE/run_tests.log
}

chain_n2() {
  local seeds=(629624156 1076780865 2539639446 726606687 3684508567 3700248256 836989479)
  local k=0
  for seed in $seeds; do
    k=$((k+1))
    local out=$HERE/n2_110_eps1_small/replicate_$k/en
    mkdir -p $out
    echo "$(date '+%H:%M:%S') N sample replicate $k seed $seed" >> $HERE/run_tests.log
    $PY $SCRIPT --molecule-input $REPO/hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_10o10e_FCIDUMP \
      --adaptive-sampling true --adaptive-sampling-scorer en --export-round-history --csf-active-spaces "[[0, 9]]" --lowest-mo-ucsf 0 --highest-mo-ucsf 9 \
      --max-seniority 10 --pair-amplitude-source en-csf --theta-ref-seniority 0 --supplement-en-by-mp2 false --orbene-source sidecar --mp2-ampld-thrsh 0.0 --avo false \
      --rounds-policy until_energy_lowering_below_threshold --rounds-policy-energy-lowering-threshold 1e-07,1e-08 \
      --shots-per-round-policy fixed_shots_to_highest_scored_state --shots-per-round-policy-fixed-shots 10000 \
      --exploration 0.0 --adaptation 1.0 --explicit-access-to-qsense-amplitudes false --enrich-between-rounds true --enforce-spin-symmetry true \
      --initial-sectors 0 --sector-admission-scorer support_residual_norm --sector-admission-threshold 1e-06 \
      --en-csf-angle-reference previous_round_psi0 --en-csf-angle-cap-magnitude fifth_pi --ucsf-pair-excitation-order fermi_level_distance \
      --per-state-seeding true --flat-sampling-within-each-state false --eigensolver-tol 1e-08 --enrich-samples true --split-spins false \
      --rotate-orbitals true --rotation-gradient-method analytical --rotation-max-macro 20 \
      --output-dir $out --cache-dir $HERE/ucsf_cache_n2 --seed $seed --match-seed --export-allocation --n-jobs 1 --nparal 1 --sample-only \
      --export-round-history --export-subspace-ground-states > $out/sample.log 2>&1
    echo "$(date '+%H:%M:%S') N sample replicate $k exit $?" >> $HERE/run_tests.log
    $PY $SCRIPT --molecule-input $REPO/hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_10o10e_FCIDUMP \
      --csf-active-spaces "[[0, 9]]" --lowest-mo-ucsf 0 --highest-mo-ucsf 9 --max-seniority 10 --pair-amplitude-source en-csf --theta-ref-seniority 0 \
      --supplement-en-by-mp2 false --orbene-source sidecar --mp2-ampld-thrsh 0.0 --avo false --enrich-samples true --split-spins false \
      --rotate-orbitals true --rotation-gradient-method analytical --rotation-max-macro 20 --from-samples \
      --jsonl-dir $out/Results_1.10A_stretch --sds-dir $out/Results_1.10A_stretch --output-dir $out/Results_1.10A_stretch \
      --seed $seed --match-seed --n-jobs 1 --nparal 1 --export-subspace-ground-states > $out/pp.log 2>&1
    echo "$(date '+%H:%M:%S') N pp replicate $k exit $?" >> $HERE/run_tests.log
  done
  echo "$(date '+%H:%M:%S') N done" >> $HERE/run_tests.log
}

echo "$(date '+%H:%M:%S') start" > $HERE/run_tests.log
chain_fe2s2 &
chain_n2 &
wait
echo "$(date '+%H:%M:%S') all done" >> $HERE/run_tests.log
```

### `analyze_tests.py`

```python
"""Read the two test chains (F: [2Fe-2S] b_max at b = 1, 10; N: N2 1.10 A at eps1 = 1e-7, 1e-8) and score them like the grid runs."""
import glob, json, os
import numpy as np
import pandas as pd

REPO = "/Users/rodrigo/Desktop/my_repos/seniority-sqd"
OUT = os.path.dirname(os.path.abspath(__file__))
pd.set_option("display.width", 300)
runs = pd.read_csv(os.path.join(OUT, "runs_scored.csv"), low_memory=False)
E_REF = {"fe2s2": runs[runs.sys == "fe2s2"].E_ref.iloc[0], "1.1": runs[runs.sys == "1.1"].E_ref.iloc[0]}


def loglog(x, px, py):
    px, py = np.asarray(px, float), np.asarray(py, float)
    o = np.argsort(px); px, py = px[o], py[o]
    x = np.asarray(x, float); out = np.full(x.shape, np.nan)
    inside = (x >= px[0]) & (x <= px[-1])
    out[inside] = np.exp(np.interp(np.log(x[inside]), np.log(px), np.log(py)))
    return out


def headline(report):
    c = pd.read_csv(glob.glob(os.path.join(REPO, report, "csv", "*_cells.csv"))[0], low_memory=False)
    return c[c["headline"] == True]


HEAD = {"fe2s2": headline("results/fe2s2/rounds_and_shots_decided_during_the_run_grid"),
        "1.1": headline("results/n2/rounds_and_shots_decided_during_the_run_grid")}
HEAD["1.1"] = HEAD["1.1"][HEAD["1.1"]["system"].astype(str).astype(float) == 1.1]


def key(c):
    return (c["seed"], c["shots_per_round_policy_fixed_shots"], c["rounds_policy_energy_lowering_threshold"])


def read_chain(folder, sysname):
    rows = []
    for rep_dir in sorted(glob.glob(os.path.join(OUT, "testruns", folder, "replicate_*", "en"))):
        S, F = {}, {}
        for f in glob.glob(os.path.join(rep_dir, "**", "param_sweep_results_*sampleonly*.jsonl"), recursive=True):
            for line in open(f):
                d = json.loads(line)
                if d["status"] == "success":
                    S[key(d["config"])] = d
        for f in glob.glob(os.path.join(rep_dir, "**", "param_sweep_results_*_full_*.jsonl"), recursive=True):
            for line in open(f):
                d = json.loads(line)
                if d["status"] == "success":
                    F[key(d["config"])] = d
        for k, s in S.items():
            f = F.get(k)
            ri = s["rounds_info"]
            row = dict(sys=sysname, replicate=int(rep_dir.split("replicate_")[1].split("/")[0]), seed=k[0], b=k[1], eps1=k[2], rounds=ri["rounds"],
                       shots_used=ri["shots"], stop=ri["stop"], t_sample=s["execution_time"], run_dir=rep_dir)
            if f:
                ro = f["rotation_info"]
                row.update(dim=int(f["Total SDs (pre-split-spins)"]), E_before=ro["E_before"], E_after=ro["E_after"], rot_converged=ro["converged"], t_pp=f["execution_time"])
            rows.append(row)
    t = pd.DataFrame(rows)
    t["err_after"] = t["E_after"] - E_REF[sysname]; t["err_before"] = t["E_before"] - E_REF[sysname]
    h = HEAD[sysname]
    t["rS"] = t["err_after"] / loglog(t["shots_used"], h["shots"], h["geom_mean"])
    t["rDh"] = t["err_after"] / loglog(t["dim"], h["mean_dim"], h["geom_mean"])
    return t


def gm(x):
    x = pd.Series(x).dropna(); return float(np.exp(np.log(x).mean())) if len(x) else np.nan


print("################ Test F: [2Fe-2S], highest-scored policy, b = 1 and 10, exact PT, eps1 1e-4, eps2 1e-6, 7 seeds")
F = read_chain("fe2s2_bmax_small_b", "fe2s2")
F["err_after_mHa"] = F.err_after * 1e3
print(F[["replicate", "seed", "b", "rounds", "shots_used", "dim", "err_after_mHa", "rS", "rDh", "rot_converged", "t_sample", "t_pp"]].sort_values(["b", "replicate"]).to_string(index=False, float_format=lambda v: f"{v:.4g}"))
for b, g in F.groupby("b"):
    print(f"b = {b:g}: n {len(g)}, err GM {gm(g.err_after)*1e3:.4f} mHa, max {g.err_after.max()*1e3:.4f}, <= 1.6 mHa {int((g.err_after<=1.6e-3).sum())}/7, <= 0.5 mHa {int((g.err_after<=5e-4).sum())}/7, <= 0.16 mHa {int((g.err_after<=1.6e-4).sum())}/7, "
          f"shots median {g.shots_used.median():.0f} GM {gm(g.shots_used):.0f}, dim mean {g.dim.mean():.0f}, rS GM {gm(g.rS):.3f} ({int((g.rS<1).sum())}/{int(g.rS.notna().sum())}), time GM {gm(g.t_sample.fillna(0)+g.t_pp.fillna(0)):.1f} s")
# the grid's cheapest configurations (page 6.1): b_min cheapest reaching 0.5 mHa in 7/7 and b_max b = 100 cheapest
gfe = runs[(runs.study == "fe2s2_10o_grid")]
cfg = ["policy", "scorer", "b", "floor", "eps1", "eps2"]
agg = gfe.groupby(cfg, dropna=False).agg(n=("seed", "size"), err_max=("err_after", "max"), shots_med=("shots_used", "median"), shots_gm=("shots_used", lambda x: gm(x)), t_med=("t_total", "median")).reset_index()
for delta in [1.6e-3, 5e-4, 1.6e-4]:
    ok = agg[(agg.n == 7) & (agg.err_max <= delta)]
    for pol, g in ok.groupby("policy"):
        c = g.sort_values("shots_med").iloc[0]
        print(f"grid cheapest reaching {delta*1e3:g} mHa in 7/7, {pol.split('_to_')[1]}: {c.scorer}, b {c.b:g}, floor {c.floor}, e1 {c.eps1:g}, e2 {c.eps2:g}: shots median {c.shots_med:.0f}, time median {c.t_med:.1f} s")

print("\n################ Test N: N2 1.10 A, highest-scored, b = 1e4, exact PT, eps2 1e-6, eps1 = 1e-7 and 1e-8, 7 seeds; the grid's 1e-4/1e-5/1e-6 runs of the same seeds beside")
N = read_chain("n2_110_eps1_small", "1.1")
gn = runs[(runs.study == "n2_10o_grid") & (runs.sys == "1.1") & (runs.policy == "fixed_shots_to_highest_scored_state") & (runs.scorer == "en") & np.isclose(runs.b, 1e4) & np.isclose(runs.eps2, 1e-6)]
gn = gn[["replicate", "seed", "b", "eps1", "rounds", "shots_used", "dim", "err_after", "err_before", "r_shots_headline", "r_dim_headline", "rot_converged"]].rename(columns={"r_shots_headline": "rS", "r_dim_headline": "rDh"})
both = pd.concat([gn.assign(source="grid"), N[gn.columns.drop("replicate").tolist() + ["replicate"]].assign(source="test")], ignore_index=True)
both["err_after_mHa"] = both.err_after * 1e3; both["err_before_mHa"] = both.err_before * 1e3
print(both.sort_values(["replicate", "eps1"], ascending=[True, False])[["replicate", "seed", "eps1", "source", "rounds", "shots_used", "dim", "err_before_mHa", "err_after_mHa", "rS", "rDh", "rot_converged"]].to_string(index=False, float_format=lambda v: f"{v:.4g}"))
print("\nby eps1: GM error after (mHa), <= 0.16 mHa k/7, shots GM, rounds mean, dim mean, rS GM (k<1), rDh GM (k<1), err/eps1 median")
for e1, g in both.groupby("eps1"):
    print(f"eps1 {e1:g}: err {gm(g.err_after)*1e3:.4f} mHa (max {g.err_after.max()*1e3:.4f}), <=0.16: {int((g.err_after<=1.6e-4).sum())}/7, <=1.6: {int((g.err_after<=1.6e-3).sum())}/7, shots GM {gm(g.shots_used):.3g}, rounds {g.rounds.mean():.1f}, dim {g.dim.mean():.0f}, "
          f"rS {gm(g.rS):.3f} ({int((g.rS<1).sum())}/{int(g.rS.notna().sum())}), rDh {gm(g.rDh):.3f} ({int((g.rDh<1).sum())}/{int(g.rDh.notna().sum())}), err_before/eps1 median {np.median(g.err_before/e1):.0f}")
# prefix check: the 1e-7 and 1e-8 runs' round_summary E0 against the grid's 1e-6 run, same seed
print("\nprefix check (E0 per round of the test runs against the grid's eps1 = 1e-6 run, same seed): max |dE0| over the shared rounds, rounds")
for _, r in N.iterrows():
    e1s = {1e-7: "1e-07", 1e-8: "1e-08"}[round(r.eps1, 12)]
    tf = glob.glob(os.path.join(r.run_dir, "**", f"round_summary_*shotsbmax10000_*roundsdE{e1s}_*admitDres1e-06_*.csv"), recursive=True)[0]
    grow = runs[(runs.study == "n2_10o_grid") & (runs.sys == "1.1") & (runs.seed == r.seed) & (runs.policy == "fixed_shots_to_highest_scored_state") & (runs.scorer == "en") & np.isclose(runs.b, 1e4) & np.isclose(runs.eps2, 1e-6) & np.isclose(runs.eps1, 1e-6)].iloc[0]
    gf = glob.glob(os.path.join(REPO, grow.run_dir, "**", "round_summary_*shotsbmax10000_*roundsdE1e-06_*admitDres1e-06_*.csv"), recursive=True)[0]
    a, b_ = pd.read_csv(tf), pd.read_csv(gf)
    n = min(len(a), len(b_))
    d = np.abs(a.E0.to_numpy()[:n] - b_.E0.to_numpy()[:n]).max()
    low = -np.diff(a.E0.to_numpy())
    print(f"seed {r.seed} eps1 {r.eps1:g}: test rounds {len(a)}, grid 1e-6 rounds {len(b_)}, shared {n}, max|dE0| {d:.2e} Ha; last lowering {low[-1]:.2e}, previous {low[-2]:.2e}, ratio {low[-1]/low[-2]:.2f}, mean of last 5 {low[-5:].mean():.2e}")
N.to_csv(os.path.join(OUT, "test_N_runs.csv"), index=False); F.to_csv(os.path.join(OUT, "test_F_runs.csv"), index=False)
```

### `write_section1.py`

```python
"""Write section 1 (tables generated from the scratch CSVs) into the review file, replacing the placeholder."""
import os
import numpy as np
import pandas as pd

OUT = os.path.dirname(os.path.abspath(__file__))
DOC = "/Users/rodrigo/Desktop/my_repos/seniority-sqd/docs/unsolved/review_2026-11-23_final_verdicts_fable.md"
s = pd.read_csv(os.path.join(OUT, "config_summary.csv")); s["arm"] = s["arm"].astype(str)
gs = pd.read_csv(os.path.join(OUT, "grid_config_summary.csv"))
p14 = pd.read_csv(os.path.join(OUT, "scorer14o_pairs.csv"))
ARMS = ["A1", "A2", "A3", "A4", "A5", "A6", "A7", "A8", "B1", "B2", "B3", "B4", "C1", "C2", "D1", "D2", "D3", "D4", "D5"]
ARM_DESC = {"A1": "b_max 1e3", "A2": "b_max 1e4", "A3": "b_max 1e5", "A4": "b_min 1, floor", "A5": "b_min 10, floor", "A6": "b_min 100, floor",
            "A7": "b_min 1, no floor", "A8": "b_min 10, no floor", "B1": "b_max 1e4, e1 1e-4", "B2": "b_max 1e4, e1 1e-6", "B3": "b_min 10, e1 1e-4",
            "B4": "b_min 10, e1 1e-6", "C1": "b_max 1e4, e1 1e-6, e2 1e-7", "C2": "b_max 1e5, e1 1e-6, e2 1e-7", "D1": "b_max 1e4, sqrt(D_res) > 1e-3",
            "D2": "b_max 1e4, residual norm", "D3": "b_max 1e4, residual norm not squared", "D4": "b_min 10, residual norm", "D5": "b_min 10, res. norm not squared"}


def f3(v):
    return "-" if (v is None or (isinstance(v, float) and not np.isfinite(v))) else f"{v:.3g}"


def ratio_cell(gm, k, n):
    return "-" if not np.isfinite(gm) or n == 0 else f"{gm:.2f} ({int(k)}/{int(n)})"


def arm_table(study, af=False):
    t = s[s["study"] == study].copy()
    t["arm"] = pd.Categorical(t["arm"], ARMS, ordered=True)
    t = t.sort_values(["sys", "arm"])
    head = "| system | arm | setting | n | error GM (mHa) | max (mHa) | chem. acc. k/n | dim (mean) | shots GM | vs headline, same shots | vs headline, same dim | vs HCI HF, same dim |"
    sep = "|---|---|---|---|---|---|---|---|---|---|---|---|"
    if af:
        head += " vs HCI AF, same dim |"; sep += "---|"
    rows = [head, sep]
    for _, r in t.iterrows():
        row = (f"| {r['sys']} | {r['arm']} | {ARM_DESC[str(r['arm'])]} | {int(r['n'])} | {r['gm_err_mHa']:.3g} | {r['max_err_mHa']:.3g} | {int(r['chem_k'])}/{int(r['n'])} | "
               f"{r['mean_dim']:.0f} | {r['gm_shots']:.3g} | {ratio_cell(r['r_shots_headline_gm'], r['r_shots_headline_k'], r['r_shots_headline_scored'])} | "
               f"{ratio_cell(r['r_dim_headline_gm'], r['r_dim_headline_k'], r['r_dim_headline_scored'])} | {ratio_cell(r['r_dim_hci_hf_gm'], r['r_dim_hci_hf_k'], r['r_dim_hci_hf_scored'])} |")
        if af:
            row += f" {ratio_cell(r['r_dim_hci_af_gm'], r['r_dim_hci_af_k'], r['r_dim_hci_af_scored'])} |"
        rows.append(row)
    return "\n".join(rows)


def grid_table(policy, scorer, eps2, systems=("1.1", "1.5", "2.5", "fe2s2")):
    t = gs[(gs.policy == policy) & (gs.scorer == scorer) & np.isclose(gs.eps2, eps2) & gs.sys.isin(systems)].copy()
    rows = ["| system | b | floor | eps1 | error GM (mHa) | chem k/7 | shots GM | dim | vs headline, same shots | vs headline, same dim | vs HCI HF, same dim | vs HCI AF, same dim |",
            "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in t.sort_values(["sys", "b", "floor", "eps1"]).iterrows():
        rows.append(f"| {r.sys} | {r.b:g} | {'-' if r.floor < 0 else f'{r.floor:g}'} | {r.eps1:g} | {r.err_gm_mHa:.3g} | {int(r.chem_k)}/7 | {r.shots_gm:.3g} | {r.dim_mean:.0f} | "
                    f"{ratio_cell(r.rS, r.rS_k, r.rS_n)} | {ratio_cell(r.rDh, r.rDh_k, r.rDh_n)} | {ratio_cell(r.rHF, r.rHF_k, r.rHF_n)} | {ratio_cell(r.rAF, r.rAF_k, r.rAF_n)} |")
    return "\n".join(rows)


def pairs14_table():
    rows = ["| comparison | geometry | n (seeds) | error GM A (mHa) | error GM B (mHa) | GM ratio B/A | k (B lower) | two-sided p | smallest p | dim B/A | shots B/A | time B/A | chem. acc. A, B | per-seed ratios |",
            "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in p14.iterrows():
        rows.append(f"| {r.cmp} | {r.system} | {int(r.n)} ({r.seeds}) | {r.err_a_mHa:.3g} | {r.err_b_mHa:.3g} | {r.gm_ratio_err:.3f} | {int(r.k_b_better)}/{int(r.n)} | {r.p_two_sided:.3f} | {r.p_min_two_sided:.3f} | "
                    f"{r.gm_ratio_dim:.2f} | {r.gm_ratio_shots:.2f} | {r.gm_ratio_time:.2f} | {int(r.chem_a)}/{int(r.n)}, {int(r.chem_b)}/{int(r.n)} | {r.per_seed_ratio_err} |")
    return "\n".join(rows)


text = open(os.path.join(OUT, "section1_text.md")).read()
text = text.replace("{{N2_10O_FIRST}}", arm_table("n2_10o_first")).replace("{{FE2S2_10O_FIRST}}", arm_table("fe2s2_10o_first", af=True)) \
           .replace("{{N2_14O_FIRST}}", arm_table("n2_14o_first")).replace("{{PAIRS14}}", pairs14_table()) \
           .replace("{{GRID_HIGH_EN_E6}}", grid_table("fixed_shots_to_highest_scored_state", "en", 1e-6)) \
           .replace("{{GRID_HIGH_EN_E8_FE}}", grid_table("fixed_shots_to_highest_scored_state", "en", 1e-8, ("fe2s2",)))
doc = open(DOC).read()
assert "(being written)" in doc
open(DOC, "w").write(doc.replace("(being written)", text))
print("section 1 written:", len(text), "chars")
```

