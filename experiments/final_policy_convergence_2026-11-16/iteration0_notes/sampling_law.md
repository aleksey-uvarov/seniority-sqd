# Notes: S1 (sampling law) and C2 (allocation) — read-only fan-out, 2026-11-16

Labels: CODE = read in code (checkout + path:line); DOC = a document says so; RAW = read/recomputed from a stored record.
Vocabulary: "exact PT" (with / without amplitude access). Ratios always numerator / denominator.

Status: started. Findings are appended below as they are obtained.

## 1. DOC claims in the inventory (MAIN/docs/unsolved/2026-10-21_experiment_inventory.md, working tree, lines 143-147)

All DOC until spot-checked below.

Row 47 (flat draws, 11-04..11-09; 3 replicates, paired seeds with the |c|^2 cells):
- "Per shot, flat draws win wherever round 1 draws HF."
- Headline after rotation at top budget, flat / |c|^2 error, R = 3 (R = 5): N2 10o at 1e7: 0.034 / 0.012 / 0.016 (0.029 / 0.0017 / 0.0010) at 1.10 / 1.50 / 2.50 A; Fe2S2 at 1e7: 0.45 (0.25); N2 14o at 1e8: 0.37 / 0.29 / 0.19 (0.47 / 0.18 / 0.17), i.e. flat 0.087 / 0.131 / 0.362 mHa (0.073 / 0.061 / 0.205) against |c|^2 0.233 / 0.456 / 1.867 (0.156 / 0.339 / 1.208).
- 14o flat headline reaches 1.6 mHa by 1e6 shots in all six (geometry, R) pairs; |c|^2 misses at 2.50 A R = 3 at 1e8.
- At matched SDs |c|^2 wins in N2: flat / |c|^2 error at same SD count 1.4-3.3 (10o headline R=3, 1.10 and 1.50 A, 8-10k SDs), 4.2-7.6 (14o headline R=3, 0.15-0.25M SDs). SDs at 1.6 mHa flat / |c|^2 at 14o: 4.17 / 2.83 / none (R=3), <=6.25 / <=2.76 / 1.54 (R=5).
- Fe2S2: flat wins at matched SDs (0.57-0.77, headline R=3): holds 1700-1940 of the 3500 zero-amplitude listed SDs against 380-400; fixed sectors and uniform under flat give the whole 63,504-SD space (FCI) from 1e6.
- "A 14o flat cell costs about x10 a |c|^2 cell (x10 the determinants)."
- Draws cover 64-84 % of funded states' listed SDs at 1e7, 90-98 % at 1e8; spin completion (--enrich_samples) brings the final space to 97-100 % of the listed count at 1e7.
- 14o fixed sectors and uniform under flat draws sit at the Omega in {0,2,4,6} floor from 1e6 and 1e7 (0.381 / 1.643 / 4.367 mHa); at 1e5 14o fixed sectors flat is x1.2-3.2 the |c|^2 error (x0.74 at 2.50 A, R=5).
- Failure: 54 cells end 31-727 mHa off (N2 10o fixed sectors and uniform at 1e4-1e5, 14o uniform at 1e5-1e6). Round 1 missed HF (10o seniority-0 state lists 252 SDs; 72 round-1 draws miss HF with prob 75 %), exact PT never refunds it (O-22 intruder guard, skipped_by_guard = 1 for ucsf_0).

Row 48 (Fe2S2 1e3 shots, 11-11): GM of 3 reps after rotation, 1e3 (1e4) mHa: headline R=3 0.654 (0.537), 6.3k SDs; R=5 0.511 (0.417), 9.6k SDs; flat R=3 0.567, 6.5k SDs; flat R=5 0.420 (0.097), 10.1k SDs; uniform 3.05 (0.386), 9.0k SDs. Fixed sectors refused at 1e3 (334 shots for 512 states).

Row 49 (Fe2S2 fixed sectors R=5): GM 3 reps after rotation R=5 / R=3 (mHa): 0.349/0.352, 0.303/0.303, 0.290/0.290, 0.282/0.281 at 1e4..1e7; dimension 27.1k-56.3k determinants.

Row 51 (uniform shots over active states, 11-12; 3 reps; "uniform over the active states / exact PT (error ratio; dimension ratio)"):
- R=5: N2 10o x1.84-2.43 at 1.10 and 1.50 A (dimension x1.07-1.75), x1.04-1.76 at 2.50 A; N2 14o x1.21-2.32 (dimension x1.18-1.51), at 2.50 A 1e8 2.80 / 1.21 mHa; Fe2S2 x0.99-1.03 from 1e4 (dimension x1.01-1.02), x1.33 at 1e3.
- R=3: N2 10o x0.99-1.75, N2 14o x1.05-1.46, Fe2S2 x0.88-1.13.
NOTE: row 51 gives ranges, not per-geometry-per-budget values; the per-cell values must come from the records (section below).

## 2. CODE: how flat draws are implemented (MAIN; CHEAP has the same lines, sampler module unchanged vs main)

- CODE MAIN/main.py:1335-1339: flag help: "Draw each state's shots with probability 1/n over the n determinants it lists, whatever their amplitudes, instead of |c|^2 (a classical control: no prepared state). The states, the shot allocation and sector admission are unchanged; scorers with amplitude access weight by the flat probabilities."
- CODE MAIN/main.py: the flag is read in exactly two places: 2053 (non-adaptive / uniform baseline: `sample_from_csf(..., flat=...)`) and 2178 (adaptive: `adaptive_sample(..., flat_sampling_within_each_state=...)`). Nothing upstream is skipped: pair selection, angles, dense UCSF construction (make_Uvec_full, main.py:440-442) all run exactly as under |c|^2.
- CODE MAIN/main.py:500-504 (`sample_from_csf`): `probabilities = abs(np.array(csf[2]))**2; assert isclose(sum,1); if flat: probabilities = np.full(len(probabilities), 1.0/len(probabilities))`, then `rng.choice(probabilities.shape[0], n_shots, p=probabilities)`.
- CODE MAIN/utils_sample_reallocation_optimized.py:626-646: per state `probs = |state[2]|^2` (asserted normalised) then `if flat_sampling_within_each_state: probs = np.full(len(probs), 1.0/len(probs))`; `det_decimals_arr = np.fromiter(state[1])`; draw at :793-797 `state_rng.choice(len(probs), size=budget, p=probs)`, gather `det_decimals[unique_indices_drawn]`.
  => The flat sampler draws an INDEX into a LISTED ARRAY: the determinant list of the built dense UCSF (state[0] occupations, state[1] decimals). It is not a combinatorial sampler. The list is the one the dense UCSF construction produces.
- CODE what the list is: MAIN/main.py:251-255 comment "list_all_CSFs_ex_space contains all csfs you get from the CSFs at hand by all possible pair excitations (Combinatorially many in the number of inactive MOs and frozen electron pairs)"; MAIN/utilcsf.py:628-636 `make_pair_ex_space_fast`: "Build the CSF's excitation basis: reference plus k-fold pair excitations", SOMOs fixed. MAIN/utils_sample_reallocation_optimized.py:1057-1061 (`support_residual_norm` docstring): "When the support is its open-shell pattern's whole M_s = 0 determinant set...". DOC row 47: "the 10o seniority-0 state lists 252 SDs" = C(10,5); DOC row 47: Fe2S2 fixed sectors under flat reach "the whole 63,504-SD space (FCI)" = C(10,5)^2 from 512 states. So a label's list = every M_S = 0 determinant with that set of singly occupied orbitals: size C(n-s, (N-s)/2) * C(s, s/2). Exponential in n (pairs over closed orbitals) and in s (spin patterns).
- CODE `_replace_state` (utils_sample_reallocation_optimized.py:257-272): on a psi_0-referenced rebuild the support must be identical ("same support in the same order"); under flat the probabilities stay 1/n ("unchanged under flat draws, which read only the support"). So under flat draws the psi_0-referenced angle rebuild still RUNS (cost) and changes nothing that is sampled.
- CODE admission: `support_residual_norm` (utils...:1057-1062) returns `residual @ residual`, coefficients unused: amplitude-independent. `_score_admission_candidates` (:1131-1141) also evaluates the other ADMISSION_DIAGNOSTICS with the coefficients, but only `sector_admission_scorer` decides (:1172).
- CODE allocation (exact PT, `make_en_scorer`, :1183-1300): loops `for det_idx, candidate_decimal in enumerate(snap.det_decimals)` over EVERY listed determinant of the state; `sampling_prob = snap.probabilities[det_idx] if args.explicit_access_to_qsense_amplitudes else 1.0`. Without amplitude access the score is sum over unseen listed determinants of |<d|H|psi_0>|^2/(h_dd - E_0), amplitude-independent, the same under both laws.
  => TRACTABILITY NOTE (C2, CODE): exact PT without amplitude access as implemented enumerates every unseen determinant of every active label each round (the dense list), i.e. the cost is the label's determinant count, exponential in n. Not a device quantity, but not polynomial either. It also sums zero-amplitude listed determinants that |c|^2 can never draw (Fe2S2 pi/4 cancellations, DOC row 47, O-36).
  => D_res admission (`ucsf_support_residuals`, :1032-1049) likewise evaluates r(d) on every determinant of every connected candidate's support.
- CONSEQUENCE (CODE): in a flat-draw headline run (D_res admission + exact PT without amplitude access + flat draws) no method step reads an amplitude or an angle: admission (support), allocation (support), draws (index into the list). The angles/UCSF unitaries are computed and discarded. The only UCSF-derived object used is the determinant LIST, which equals the label's M_S = 0 determinant set and can be written down from the label alone.

## 3. RAW (stored derived tables): flat vs |c|^2, MAIN/experiments/flat_sampling_within_each_state_2026-11-04/tables/ (written 11-09 22:14 by flat_against_squared.py)

Source script reads the three studies' run records via sqdlab.load (pp_rot = analytical_max20, exact PT without amplitude access for 'en' arms), pairs by (study, curve, system, R, shots, replicate) with equal seed asserted. Errors relative to each system's FCI, mHa, after the final orbital rotation; SDs = final solve's determinants. Geometric mean of errors, arithmetic mean of SDs.
NOTE: tables written 11-09, so they do NOT contain the Fe2S2 1e3 cells (row 48, 11-11) nor Fe2S2 fixed sectors R = 5 under |c|^2 (row 49). 345 pairs in paired_cells.csv, 127 conditions in per_condition.csv.

### 3a. HEADLINE curve (D_res > 1e-6 admission from seed, psi_0 angles, exact PT without amplitude access); 3 replicates per cell
Columns: error |c|^2 (mHa), error flat (mHa), error ratio flat / |c|^2, SDs |c|^2, SDs flat, SD ratio flat / |c|^2

Fe2S2 (10e,10o)
R=3 1e4: 0.5371  0.3390  0.631 | 10097  11527  1.14
R=3 1e5: 0.4093  0.2191  0.535 | 12166  14017  1.15
R=3 1e6: 0.4522  0.2007  0.444 | 12937  15052  1.16
R=3 1e7: 0.4498  0.2028  0.451 | 13099  15012  1.15
R=5 1e4: 0.4168  0.0973  0.233 | 14433  18410  1.28
R=5 1e5: 0.3895  0.0945  0.243 | 15678  18692  1.19
R=5 1e6: 0.3812  0.0946  0.248 | 16172  18652  1.15
R=5 1e7: 0.3751  0.0946  0.252 | 16439  18652  1.13

N2 (10e,10o) 1.10 A
R=3 1e4: 1.8626 0.1889 0.101 | 2091 8007 3.83 ; 1e5: 0.5759 0.0031 0.0054 | 3977 13919 3.50 ; 1e6: 0.1657 0.0018 0.011 | 6404 14263 2.23 ; 1e7: 0.0473 0.0016 0.034 | 8347 14350 1.72
R=5 1e4: 1.7049 0.0102 0.0060 | 2243 12755 5.69 ; 1e5: 0.4651 0.0010 0.0022 | 4330 14695 3.39 ; 1e6: 0.1529 0.0013 0.0084 | 6649 14572 2.19 ; 1e7: 0.0408 0.0012 0.029 | 8793 14612 1.66
N2 (10e,10o) 1.50 A
R=3 1e4: 3.6281 0.4579 0.126 | 3094 8859 2.86 ; 1e5: 1.1246 0.0111 0.0099 | 5434 14901 2.74 ; 1e6: 0.3200 0.0015 0.0046 | 7957 15446 1.94 ; 1e7: 0.1259 0.0015 0.012 | 10148 15444 1.52
R=5 1e4: 3.0223 0.0675 0.022 | 3231 13212 4.09 ; 1e5: 0.9560 0.0001 0.0001 | 5727 15792 2.76 ; 1e6: 0.2687 0.0002 0.0007 | 8209 15752 1.92 ; 1e7: 0.0750 0.0001 0.0017 | 10731 15792 1.47
N2 (10e,10o) 2.50 A
R=3 1e4: 1.6067 0.3690 0.230 | 3003 8812 2.93 ; 1e5: 1.0251 0.0212 0.021 | 4715 13389 2.84 ; 1e6: 0.5599 0.0051 0.0091 | 6668 14384 2.16 ; 1e7: 0.2952 0.0046 0.016 | 8253 14450 1.75
R=5 1e4: 1.5355 0.0400 0.026 | 4093 13322 3.25 ; 1e5: 0.9909 0.0002 0.0002 | 5447 15456 2.84 ; 1e6: 0.4905 0.0002 0.0004 | 7098 15384 2.17 ; 1e7: 0.2040 0.0002 0.0010 | 8961 15344 1.71

N2 (10e,14o) window 0-13, 1.10 A
R=3 1e5: 2.3370 2.3118 0.989 | 30568 146109 4.78 ; 1e6: 1.0139 0.2106 0.208 | 59173 420495 7.11 ; 1e7: 0.4862 0.0891 0.183 | 105796 498905 4.72 ; 1e8: 0.2333 0.0869 0.372 | 176442 502034 2.85
R=5 1e5: 2.1562 0.7603 0.353 | 34968 270415 7.73 ; 1e6: 0.9384 0.0722 0.077 | 63460 524603 8.27 ; 1e7: 0.3953 0.0724 0.183 | 114914 529205 4.61 ; 1e8: 0.1559 0.0729 0.468 | 191120 528365 2.76
N2 (10e,14o) 1.50 A
R=3 1e5: 4.7708 4.4249 0.928 | 41387 171445 4.14 ; 1e6: 1.9137 0.4084 0.213 | 81424 490021 6.02 ; 1e7: 0.9544 0.1408 0.148 | 147133 608565 4.14 ; 1e8: 0.4564 0.1312 0.287 | 229813 613467 2.67
R=5 1e5: 4.0802 1.4519 0.356 | 59229 306576 5.18 ; 1e6: 1.7549 0.0612 0.035 | 104993 680809 6.48 ; 1e7: 0.7114 0.0608 0.085 | 184344 686739 3.73 ; 1e8: 0.3388 0.0610 0.180 | 283857 686229 2.42
N2 (10e,14o) 2.50 A
R=3 1e5: 8.2085 12.0031 1.462 (FLAT LOSES) | 49479 217433 4.39 ; 1e6: 5.3530 0.8778 0.164 | 97820 479236 4.90 ; 1e7: 3.8025 0.3882 0.102 | 156364 639690 4.09 ; 1e8: 1.8671 0.3620 0.194 | 247395 658471 2.66
R=5 1e5: 7.1961 4.2211 0.587 | 94436 329760 3.49 ; 1e6: 4.7037 0.2058 0.044 | 147791 753017 5.10 ; 1e7: 2.8095 0.2052 0.073 | 213397 757925 3.55 ; 1e8: 1.2083 0.2051 0.170 | 320013 757940 2.37

=> matches row 47's quoted ratios (0.034/0.012/0.016; 0.029/0.0017/0.0010; 0.45 (0.25); 0.37/0.29/0.19 (0.47/0.18/0.17)) and its mHa values. No DOC/RAW conflict on those numbers.

### 3b. FIXED SECTORS (every state from round 1; N2: Omega in {0,2,4,6}; Fe2S2: {0..10}); N2 10o and Fe2S2 3 replicates; N2 14o ONE replicate per cell (table column replicates = 1)
Error |c|^2, error flat (mHa), ratio flat/|c|^2 | SDs |c|^2, SDs flat
Fe2S2 R=3: 1e4 0.3519 0.0234 0.067 | 29143 40128 ; 1e5 0.3031 ~0 (<5e-5) | 43230 63083 ; 1e6, 1e7: |c|^2 0.2897, 0.2811, flat = FCI (63,504 SDs, error not positive, GM undefined)
N2 10o 1.10 A R=3: 1e4 2.05 vs 317.3 (x155, FAIL) ; 1e5 0.61 vs 372.2 (x611, FAIL) ; 1e6 0.2301 0.0508 0.221 ; 1e7 0.1259 0.0508 0.403  (flat SDs 56,952 = whole Omega<=6 list)
N2 10o 1.10 A R=5: 1e4 2.05 vs 402.5 (FAIL) ; 1e5 0.57 vs 418.9 (FAIL) ; 1e6 0.2095 0.0508 0.243 ; 1e7 0.1256 0.0508 0.404
N2 10o 1.50 A R=3: 1e4 3.78 vs 44.2 (x11.7) ; 1e5 1.41 vs 198.7 (x141) ; 1e6 0.6112 0.2608 0.427 ; 1e7 0.4998 0.2608 0.522
N2 10o 1.50 A R=5: 1e4 3.63 vs 3.14 (0.865) ; 1e5 1.18 vs 198.7 (x168) ; 1e6 0.5943 0.2608 0.439 ; 1e7 0.5001 0.2608 0.522
N2 10o 2.50 A R=3: 1e4 1.88 vs 39.96 (x21) ; 1e5 1.1026 0.1644 0.149 ; 1e6 0.7828 0.1634 0.209 ; 1e7 0.4460 0.1634 0.366
N2 10o 2.50 A R=5: 1e4 1.83 vs 211.9 (x116) ; 1e5 1.0514 0.1634 0.155 ; 1e6 0.7686 0.1634 0.213 ; 1e7 0.4530 0.1634 0.361
N2 14o (1 replicate) 1.10 A R=3: 1e5 2.5527 6.3705 2.50 ; 1e6 1.3770 0.4107 0.298 ; 1e7 0.7914 0.3814 0.482 | SDs 32.5k/361.5k, 58.3k/573.9k, 116.4k/582.0k
N2 14o 1.10 A R=5: 1e5 2.3919 2.8468 1.19 ; 1e6 1.3024 0.3814 0.293 ; 1e7 0.7784 0.3814 0.490
N2 14o 1.50 A R=3: 1e5 5.6707 18.1095 3.19 ; 1e6 3.1785 1.7151 0.540 ; 1e7 2.5972 1.6434 0.633
N2 14o 1.50 A R=5: 1e5 5.2483 6.1879 1.18 ; 1e6 3.1962 1.6445 0.515 ; 1e7 2.5537 1.6437 0.644
N2 14o 2.50 A R=3: 1e5 12.841 23.190 1.81 ; 1e6 9.9408 4.3784 0.440 ; 1e7 7.5688 4.3669 0.577
N2 14o 2.50 A R=5: 1e5 12.715 9.4442 0.743 ; 1e6 9.5133 4.3669 0.459 ; 1e7 7.4356 4.3669 0.587

### 3c. UNIFORM baseline (spin-targeted final solve; one round, uniform shots over every state); 3 replicates
Fe2S2: 1e4 0.3859 0.1180 0.306 ; 1e5 0.3068 0.0001 0.0003 ; 1e6/1e7 flat = FCI
N2 10o 1.10 A: 1e4 26.66 vs 348.8 (x13, FAIL) ; 1e5 9.25 vs 4.80 (0.519) ; 1e6 3.5936 0.0508 0.014 ; 1e7 0.7037 0.0508 0.072
N2 10o 1.50 A: 1e4 32.24 vs 183.9 (x5.7) ; 1e5 18.90 vs 11.75 (0.622) ; 1e6 4.1753 0.2608 0.063 ; 1e7 0.9507 0.2608 0.274
N2 10o 2.50 A: 1e4 6.01 vs 154.0 (x25.6) ; 1e5 1.90 vs 57.93 (x30.5) ; 1e6 1.3001 0.1634 0.126 ; 1e7 0.8431 0.1634 0.194
N2 14o 1.10 A: 1e5 21.77 vs 611.3 (x28) ; 1e6 9.07 vs 43.64 (x4.8) ; 1e7 2.5845 0.3815 0.148
N2 14o 1.50 A: 1e5 28.60 vs 250.3 (x8.7) ; 1e6 12.15 vs 70.76 (x5.8) ; 1e7 4.4067 1.7694 0.402
N2 14o 2.50 A: 1e5 19.92 vs 165.7 (x8.3) ; 1e6 12.76 vs 62.91 (x4.9) ; 1e7 10.2311 4.3678 0.427

### 3d. Pair-level win/loss counts (RAW, paired_cells.csv, flat error < |c|^2 error at the same seed, after rotation)
study / curve: pairs, flat lower
fe2s2 fixed sectors 12, 12 ; fe2s2 headline 24, 24 ; fe2s2 uniform 12, 12
n2_10o fixed sectors 72, 46 ; n2_10o headline 72, 72 ; n2_10o uniform 36, 23
n2_14o fixed sectors 18, 13 ; n2_14o headline 72, 68 ; n2_14o uniform 27, 9
Catastrophic flat cells (flat error > 30 mHa): 54 pairs, 31.3-726.9 mHa: n2_10o fixed sectors 1e4 (14), 1e5 (12); n2_10o uniform 1e4 (9), 1e5 (3); n2_14o uniform 1e5 (9), 1e6 (7). MATCHES row 47 ("54 cells end 31-727 mHa off").
Non-catastrophic flat losses (ratio >= 1, flat error <= 30 mHa): 12 pairs:
 - n2_14o HEADLINE R=3 1e5: 1.10 A rep 1 (2.2305 vs 2.4841, x1.11); 2.50 A reps 1,2,3 (8.34 vs 11.94 x1.43; 7.96 vs 11.51 x1.45; 8.33 vs 12.58 x1.51)
 - n2_14o fixed sectors 1e5 (1 replicate): 1.10 A R=5 x1.19, R=3 x2.50; 1.50 A R=5 x1.18, R=3 x3.19; 2.50 A R=3 x1.81
 - n2_14o uniform 1e6 1.10 A reps 2,3 (x1.70, x2.08) ; n2_10o uniform 1.50 A 1e5 rep 2 (x1.32)

## 4. DOC: handoff 2026-11-10, D10, sampling-from-FCI README

- DOC MAIN/docs/handoff_2026-11-10_flat_draws_in_headline_and_uniform_relabel.md §1: "|c|^2: the state's own probabilities, which is what a device preparing the state gives. ... Flat: probability 1/n over the n determinants the state lists, whatever their amplitude ... This is a classical control, with no prepared state." "today's 'uniform' means equal shots across states, never flat draws. The flat law is the new, separate axis."
- DOC same §2 table of what was run: headline flat: N2 10o 1e4-1e7 R=3,5, 3 reps; Fe2S2 1e4-1e7 R=3,5, 3 reps; N2 14o 1e5-1e8 R=3,5, 3 reps. Fixed sectors flat: N2 10o R=3,5 3 reps; Fe2S2 R=3 3 reps; N2 14o 1e5-1e7 R=3,5 ONE replicate. Uniform flat: 3 reps each (14o 1e5-1e7). [consistent with RAW table replicates column; row 47's blanket "3 replicates" is imprecise for 14o fixed sectors]
- DOC same §2 "short version": "Per shot, flat wins wherever round 1 draws HF. For example, N2 14o headline at 1e8, flat / |c|^2 error 0.19-0.47. At the same number of SDs, |c|^2 wins in N2: flat / |c|^2 1.4-3.3 at 10o and 4.2-7.6 at 14o, R = 3. In Fe2S2, flat wins at the same number of SDs (0.57-0.77): it draws the zero-amplitude SDs that the pi/4 cap creates (bug ledger O-36)."
- DOC MAIN/docs/31_RESULTS__NEGATIVE_RESULTS.md D10 (10o only, FCI-knowing arms, R=3 before rotation, N2 1.50 / N2 2.50 / Fe2S2): error at 1e7 adaptive QSENSE / adaptive projected FCI = 4.0 / 16 / 2.2; SDs at adaptive QSENSE's own 1e7 error, adaptive QSENSE / adaptive projected FCI = 1.04 / 1.27 / 1.34; adaptive QSENSE / FCI state = 1.97 / 2.57 / 1.28; SDs FCI state / spin-closed HCI = 1.06 and 1.14 in N2 (0.96 at 2.50 A after rotation). "Better states lower the energy a lot. They barely lower the size." "Only a law chosen with FCI gets below N2 HCI ... water-filling on e_C/|C| ... It is selection by another name: SDs, water-filling / taking configurations outright by e_C/|C| = 0.99-1.003." Limits: "none is a method. 10o only, and noiseless ... Replicates do not pair across arms. Exact PT with amplitude access was not tested." Reopen with: "a preparation that needs no FCI and gives the water-filling law's nearly flat shot shares over the configurations it keeps."
- DOC README (experiments/sampling_from_fci_and_sector_projected_fci_2026-10-30/README.md, "Supporting" section): "The kept law is nearly flat: near chemical accuracy the largest share of shots on one configuration is 0.43 % / 0.41 % / 1.2 %, against 79.6 % / 12.2 % / 90.7 % under the Born law." "With both chosen, sampling becomes selection." "Changing only the sector states does not shrink S ... Size needs the shots per sector chosen with the law."
  => relevance to S1 (DOC, not verified here): the FCI-informed optimum is a nearly flat law over a SELECTED subset of configurations; a flat law over a label's WHOLE determinant list is the unselected version of it. This is consistent with the RAW pattern in §3: flat over whole lists lowers error per shot but inflates the subspace x1.5-8 in N2.

## 5. RAW spot-checks against run records

### 5a. N2 14o 2.50 A, headline, R=3, 1e8 shots (the cell row 47 quotes: flat 0.362 mHa vs |c|^2 1.867 mHa, ratio 0.19)
Records: MAIN/experiments/N2_14o_sweep_end_to_end_no_seniority_cap_2026-10-31/<arm>/2.50/replicate_{1,2,3}/en/Results_2.50A_stretch/Results_2.50A_stretch/param_sweep_results_*_full_*.jsonl (rotation_info.E_after), arms
 flat    = ..._spin_admission_Dres_1e-6_psi0_angles_flat_draws_within_each_state
 squared = ..._spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates
E_FCI = -108.82052344375998 Ha (MAIN/results/n2_14o/window0-13_end_to_end_no_seniority_cap_with_1e8_and_flat_draws_in_headline_rounds_3_and_5_for_headline_only_with_uniform_over_active_states/cache/fci/0c6e088f04838d21_5_5_S0.npz meta; pyscf direct_spin1 tol 1e-12)
 flat    E_after: -108.8201622944 / -108.8201610632 / -108.8201609873 -> errors 0.3611 / 0.3624 / 0.3625 mHa, GM 0.3620 mHa; SDs 659,120 / 658,274 / 658,018
 squared E_after: -108.8186357697 / -108.8186772590 / -108.8186558401 -> errors 1.8877 / 1.8462 / 1.8676 mHa, GM 1.8671 mHa; SDs 247,832 / 246,871 / 247,481
 ratio flat / |c|^2 = 0.194; SD ratio flat / |c|^2 = 2.66. CONFIRMS table and row 47. Same seeds in both arms (2098030577, 578632195, 475087029). All rotations: n_macro 20, converged False.
 Rotation gain dE: flat -0.015 mHa, |c|^2 -0.150 to -0.179 mHa (rotation helps |c|^2 x10 more in mHa).

### 5b. Does "flat wins wherever round 1 draws HF" hold? Counter-example found (RAW)
Record: same flat arm, 2.50/replicate_1/en/Results_2.50A_stretch/round_summary_*shots100000_*rounds3_*.csv and round_history_*:
 round 1: 1 active state (ucsf_0, ndets = 2002, seniority 0), 33,334 shots, 2002 new determinants = the WHOLE seniority-0 list, HF included. E0 = -108.605728.
 round 2: 208 funded states, 21,209 new + 36,705 spin partners -> 59,916 ; round 3: 722 funded, 23,659 new + 133,443 spin partners -> 217,018.
 |c|^2 partner (same seed): round 1 101 dets (E0 -108.602689), round 2 +3,638 +2,817 -> 6,556 ; round 3 953 funded, +8,606 +33,629 -> 48,791.
 Final error after rotation (paired_cells.csv): flat 11.94 mHa at 217,018 SDs vs |c|^2 8.34 mHa at 48,791 SDs. All 3 replicates lose (x1.43, x1.45, x1.51), plus 1 of 3 at 1.10 A (x1.11); 1.50 A: flat lower by x0.91-0.96 (a near tie).
 => The inventory/handoff sentence "Per shot, flat draws win wherever round 1 draws HF" is NOT supported as written: in the 14o headline at 1e5 shots, R = 3, round 1 draws HF (the whole seniority-0 label) and flat still loses at 2.50 A in 3/3 replicates. The loss regime is thin coverage: 33,333 shots over 722 funded labels (about 46 shots per label) whose lists are far larger. (Row 47 does report the 14o fixed-sector 1e5 losses, but not this headline one.)
 What the records support instead: flat is lower per shot in every paired headline cell at 10o (N2 72/72, Fe2S2 24/24) and at 14o from 1e6 shots (54/54 pairs at 1e6-1e8) and at 1e5 with R = 5 (9/9); at 14o 1e5 R = 3 it is 5 lower / 4 higher of 9 pairs.

### 5c. Catastrophic flat cells: mechanism checked in one cell (RAW)
Record: MAIN/experiments/N2_sweep_end_to_end_no_seniority_cap_2026-10-31/n2_10o_end_to_end_HF_sen0-2-4-6_angles-en-csf_pprot-analytical_max20_spin_fixed_sectors_flat_draws_within_each_state/1.10/replicate_1/en/Results_1.10A_stretch/{round_summary,round_history,scorer_diagnostics}_*shots10000_*rounds3_*.csv
 round 1: 466 active states share 3,334 shots; ucsf_0 (ndets = 252, seniority 0) gets 8 shots, 8 determinants seen. E0 after round 1 = -108.4312 Ha.
 rounds 2,3: ucsf_0 score 1.9e-19 and 2.6e-19, shots 0; scorer_diagnostics: candidates 244, skipped_by_guard 1. E0 after round 3 = -108.5246 Ha.
 => consistent with row 47's explanation (HF not drawn in round 1; exact PT never refunds the seniority-0 state; the one guarded candidate is the HF-like determinant with h_dd < E_0, bug ledger O-22). One cell checked, not all 54.

### 5d. Round-1 compactness (RAW, same 14o 2.50 A files, 1e8, R=3): the seniority-0 label
 flat round 1: 2002 determinants (whole list), E0 = -108.605727737 Ha ; |c|^2 round 1: 546 determinants, E0 = -108.605719778 Ha. Difference 0.008 mHa with 3.7x fewer determinants (2002 / 546).
 flat final: 659,120 determinants = 16.4 % of the 4,008,004-determinant FCI space ; |c|^2 final 247,832 = 6.2 %.

## 6. Wall time flat / |c|^2 at 14o (question 2)

DOC row 47: "A 14o flat cell costs about x10 a |c|^2 cell (x10 the determinants)."
RAW source A: MAIN/results/n2_14o/window0-13_end_to_end_no_seniority_cap_with_1e8_and_flat_draws_in_headline_rounds_3_and_5_for_headline_only_with_uniform_over_active_states/csv/n2_14o10e_expandingsectors_runtime_summary.csv (geometric mean over replicates of each call's recorded seconds; metrics t_end_to_end = t_sample_total + t_processing; t_sampling = the round loop incl. scoring; t_processing = final solve + 20-macro-iteration orbital rotation; t_diag).
RAW source B: execution_time in the param_sweep_results_*.jsonl of the two arms (my helper sampling_law/times14o.py; means agree with A up to pause outliers).

HEADLINE (3 replicates), t_end_to_end flat / |c|^2 (s / s -> ratio):
 1.10 A R=3: 1e5 1278/485 = 2.6 ; 1e6 3557/572 = 6.2 ; 1e7 135685/962 = 141 (OUTLIER: battery pause inside a flat call; one call 105,703 s processing) ; 1e8 4691/1081 = 4.3
 1.10 A R=5: 1e5 5300/1715 = 3.1 ; 1e6 7608/2832 = 2.7 ; 1e7 11522/4591 = 2.5 ; 1e8 3975/19861 = 0.2 (|c|^2 cells from an earlier launch, not comparable)
 1.50 A R=3: 2.8 ; 5.6 ; 5.0 ; 4.0     R=5: 2.5 ; 5.5 (one paused call) ; 1.2 ; 1.2
 2.50 A R=3: 3.2 ; 4.7 ; 4.5 ; 4.3     R=5: 2.3 ; 2.0 ; 1.9 ; 0.6 (earlier-launch |c|^2 cells)
 By step: t_processing flat / |c|^2 = 4.3-13.5 (non-outlier cells; e.g. 2.50 A R=3: 5.9 / 6.0 / 6.5 / 5.1 at 1e5..1e8); t_sampling = 2.5-4.3 at R=3, 0.4-2.7 at R=5; t_diag (one solve) = 3.4-13.1.
FIXED SECTORS (1 replicate): t_end_to_end ratio 3.4-6.4 at 1e5 (one paused 29), 1.0-1.8 at 1e6, 0.5-0.8 at 1e7. t_processing ratio 5.8-18.1. t_sampling ratio at 1e7 = 0.1 (flat is ~10x FASTER in the round loop once every listed determinant is in the bag: exact PT has no unseen candidate left to score).
UNIFORM (3 replicates; no rounds, the time is all processing): t_end_to_end ratio 1.10 A 23.6 / 16.2 / 5.8 ; 1.50 A 11.6 / 8.6 / 4.7 ; 2.50 A 11.9 / 63.5 (paused) / 5.8 at 1e5 / 1e6 / 1e7.

=> CONFLICT (DOC vs RAW, mild): "about x10" is not the headline's ratio. In the records the headline end-to-end ratio is 2.0-6.2 where no pause contaminates it; x10 and above appears for the uniform arm at 1e5-1e6 (11.6-23.6) and for the processing step alone (up to 13.5 headline, 18 fixed sectors). "x10 the determinants" likewise: headline SD ratio flat / |c|^2 is 2.4-8.3 (section 3a); fixed sectors 3.8-11.1; uniform 3.2-12.0.
Cause (RAW + CODE): the extra time is the larger subspace, paid in the final solve and above all in the orbital rotation (20 macro-iterations, each a re-diagonalisation, none converged: rotation_info n_macro 20, converged False in the 6 records read), and in the per-round solve + exact-PT loop over more funded labels. The draw itself is negligible (uniform arm t_sampling <= 30 s at 1e7 under both laws).
Confounders that the records cannot remove: calls ran at different concurrency (flat headline at 2 processes for 1e5-1e7, 4 for 1e8; |c|^2 cells on other dates, some R = 5 / 1e8 cells from 2026-10-23), about 77 h of battery pauses fell inside flat calls (DOC row 47), wall time not CPU time.

## 7. RAW (stored tables): matched SDs and chemical accuracy, headline (tables/matched_sds.csv, chemical_accuracy.csv)

Error at the SAME SD count (log-log interpolation of the other law between its budgets), flat / |c|^2, R = 3, after rotation, GM of 3 replicates:
 N2 10o 1.10 A: at 8,347 SDs 0.139 / 0.047 = 2.94 ; at 8,007 SDs 0.189 / 0.058 = 3.28
 N2 10o 1.50 A: at 10,148 SDs 0.173 / 0.126 = 1.38 ; at 8,859 SDs 0.458 / 0.212 = 2.16      (2.50 A: the two curves share no SD count)
 N2 14o 1.10 A: at 176,442 SDs 1.508 / 0.233 = 6.46 ; at 146,109 SDs 2.312 / 0.306 = 7.56
 N2 14o 1.50 A: at 229,813 SDs 2.276 / 0.456 = 4.99 ; at 171,445 SDs 4.425 / 0.741 = 5.97
 N2 14o 2.50 A: at 247,395 SDs 7.830 / 1.867 = 4.19 ; at 217,433 SDs 12.003 / 2.281 = 5.26
 Fe2S2 (pi/4): 0.73 / 0.58 / 0.57 at 12,166 / 12,937 / 13,099 SDs ; 0.77 at 11,527 SDs
 At R = 5 the curves share no SD count (no row). Only two overlap points per geometry; the overlap is the |c|^2 curve's top budget against the flat curve's lowest budget.
 => matches row 47 (1.4-3.3 at 10o; 4.2-7.6 at 14o; 0.57-0.77 Fe2S2).
SDs (shots) at 1.6 mHa after rotation, headline:
 N2 14o 1.10 A R=3: |c|^2 41,248 SDs (2.8e5 shots) ; flat 171,868 SDs (1.4e5 shots) ; SD ratio flat / |c|^2 4.17
 N2 14o 1.10 A R=5: |c|^2 43,300 (2.3e5) ; flat <= 270,415 (<= 1e5, already below at the first budget) ; <= 6.25
 N2 14o 1.50 A R=3: |c|^2 94,815 (1.8e6) ; flat 268,432 (2.7e5) ; 2.83      R=5: 111,220 (1.3e6) ; flat <= 306,576 (<= 1e5) ; <= 2.76
 N2 14o 2.50 A R=3: |c|^2 never by 1e8 ; flat 399,734 SDs (5.9e5 shots)   R=5: |c|^2 279,641 (4.6e7) ; flat 429,884 (2.1e5) ; 1.54
 N2 10o: flat below 1.6 mHa at its first budget (1e4) in all six (geometry, R); SD ratio (upper bounds) 1.9-5.5.
 => in shots, flat reaches 1.6 mHa with x2 (1.10 A R=3) to x220 (2.50 A R=5) fewer shots at 14o; in SDs it needs x1.5-4.2 more.

## 8. Derived cross-check at the pi/5 cap (owner's fixed cap from 2026-11-16) — MY combination of two stored tables, not in any document

CODE premise: a flat-draw headline run reads no amplitude (section 2), so its result does not depend on the angle cap; the flat pi/4 cells stand for flat at any cap. (Not re-run to confirm; it is a code-reading inference.)
|c|^2 at pi/5: MAIN/results/{fe2s2,n2}/angle_cap_magnitudes/csv/*_cells.csv (en, amp_access False, analytical_max20, en_csf_angle_cap_magnitude = fifth_pi; n = 3; inventory row 50). UNPAIRED across roots (fresh UCSF caches, same seeds and grids per row 50).
Error after rotation (mHa): flat | |c|^2 pi/4 | |c|^2 pi/5 | flat / |c|^2(pi/5) ; SDs flat / SDs |c|^2(pi/5)
 Fe2S2 R=3 1e4: 0.3390 | 0.5371 | 0.3786 | 0.895 ; 1.08
 Fe2S2 R=3 1e5: 0.2191 | 0.4093 | 0.2258 | 0.971 ; 1.03
 Fe2S2 R=3 1e6: 0.2007 | 0.4522 | 0.2086 | 0.962 ; 1.03
 Fe2S2 R=3 1e7: 0.2028 | 0.4498 | 0.2031 | 0.999 ; 1.00
 Fe2S2 R=5 1e4: 0.0973 | 0.4168 | 0.1485 | 0.655 ; 1.12
 Fe2S2 R=5 1e5: 0.0945 | 0.3895 | 0.1002 | 0.943 ; 1.02
 Fe2S2 R=5 1e6: 0.0946 | 0.3812 | 0.0963 | 0.982 ; 1.01
 Fe2S2 R=5 1e7: 0.0946 | 0.3751 | 0.0951 | 0.994 ; 1.00
 => at pi/5 the Fe2S2 flat advantage (0.23-0.63 at pi/4) shrinks to 0.90-1.00 at R=3 and 0.94-0.99 at R=5 from 1e5 (0.66 at 1e4): the Fe2S2 "flat wins" result was the pi/4 cancellation (O-36), consistent with row 47's own explanation and row 50.
 N2 10o: pi/5 changes |c|^2 by at most ~20 % (2.50 A 1e7 R=3 0.2952 -> 0.2298), so flat / |c|^2(pi/5) stays 0.0002-0.25, with SDs flat / |c|^2(pi/5) = 1.5-5.7. Per cell: 1.10 A R=3 0.101 / 0.0055 / 0.011 / 0.034 at 1e4..1e7 ; 1.50 A R=3 0.151 / 0.011 / 0.0046 / 0.013 ; 2.50 A R=3 0.253 / 0.023 / 0.011 / 0.020 ; R=5 1.10 A 0.0060 / 0.0022 / 0.0088 / 0.029 ; 1.50 A 0.022 / 0.0002 / 0.0007 / 0.0017 ; 2.50 A 0.031 / 0.0002 / 0.0005 / 0.0010.
 N2 14o at pi/5: no finished records (the 14o pi/5 runs in CHEAP are the screened pair-order runs, 5 of 63 done at 03:32).

