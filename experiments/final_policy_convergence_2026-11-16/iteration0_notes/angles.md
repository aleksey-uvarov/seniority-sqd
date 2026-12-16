# S2 angles — notes (agent: angles, 2026-11-16)

Labels: CODE = read in code; DOC = a document says so; RAW = read / recomputed from a stored record.
Checkouts: MAIN = /Users/rodrigo/Desktop/my_repos/seniority-sqd ; CHEAP = /Users/rodrigo/Desktop/my_repos/seniority-sqd-cheap-pair-excitation-orders

Status: started. Findings appended as they come.

## 0. Inventory of record folders (RAW, ls)
- MAIN/experiments/angle_cap_magnitudes_2026-11-11/ : frozen_screen, logs, logs_launcher.out, run_angle_cap_magnitudes.sh
- MAIN/experiments/N2_sweep_angle_cap_magnitudes_2026-11-11/ : RENAMED_2026-11-11.json, n2_10o_angle_cap_magnitudes_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates, ucsf_cache
- MAIN/experiments/Fe2S2_sweep_angle_cap_magnitudes_2026-11-11/ : RENAMED_2026-11-11.json, fe2s2_10o_angle_cap_magnitudes_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates, ucsf_cache


## 1. DOC findings read so far (not verified unless marked RAW later)

### 1.1 psi_0-referenced vs fixed angles — DOC MAIN/docs/solved/2026-10-18_psi0_referenced_angles.md
- System measured: N2 (10e,14o) window 0-13, D_res > 1e-6, R = 3, seed {0}, spin-targeted, ONE replicate, 1e5-1e7 shots (§7.2, 72 runs 2026-10-20). Arms: baseline (fixed closed-shell ref, only psi_ref's own rows capped), cap-all control (fixed ref, every angle capped pi/4), method (psi_0 ref, capped pi/4, candidate donors), cheaper variant (admitted-candidate donors).
- §7.3 table, final error AFTER rotation (20 macro iterations, unconverged in all 72), exact PT, mHa:
  | geom, shots | baseline | cap-all (fixed ref, pi/4) | psi_0 (pi/4) | psi_0/baseline | psi_0/cap-all |
  | 1.10 A 1e6 | 1.091 | 1.089 | 0.981 | 0.90 | 0.90 |
  | 1.10 A 1e7 | 0.606 | 0.550 | 0.479 | 0.79 | 0.87 |
  | 1.50 A 1e6 | 2.200 | 1.895 | 1.833 | 0.83 | 0.97 |
  | 1.50 A 1e7 | 1.442 | 1.136 | 0.908 | 0.63 | 0.80 |
  | 2.50 A 1e6 | 6.338 | 6.340 | 5.238 | 0.83 | 0.83 |
  | 2.50 A 1e7 | 3.568 | 3.477 | 3.662 | 1.03 | 1.05 |
  "One replicate: ratios within ~0.9-1.1 are not resolved." (§7.3)
- Before rotation (exact PT, 1e6/1e7): cap alone x0.72/0.56 (1.10), x0.62/0.54 (1.50), x0.91/0.91 (2.50); new reference on top x0.96/0.90, x1.02/0.84, x0.69/0.79.
- uniform_sectors: psi_0 / cap-all AFTER rotation x1.01-1.22 at 1.10/1.50 A and x0.36/0.78/0.92 at 2.50 A (1e5/1e6/1e7): "with uniform allocation the new reference pays clearly only at 2.50 A."
- psi_0 angles reach 4-32 % more distinct determinants at the same shots (control +0-5 %); "no matched-dimension comparison is made here."
- Cost (DOC §7.3, §7.4): round-3 rebuild 157-194 s with candidate donors (whole-sector donors ~690 s); admitted-candidate donors 63-103 s. Fixed reference has no per-round rebuild (cached UCSFs). (Cost audit belongs to another agent.)
- §6 older runs (NOT spin-targeted, whole-sector donors, 3 replicates, to 1e8): psi_0/fixed after rotation at 1e8 = 0.51 / 0.43 / 0.65 (1.10/1.50/2.50 A). Doc says the spin-targeted rerun replaces them as evidence "so far to 1e7 only".
- §8 item 1 mentions "the hard pi/4 cap against a softer function" as an open lever.
- §8.0: first runs under new default are end-to-end studies 2026-10-21 (n2_14o_window0-13_end_to_end.toml, fe2s2_10o_end_to_end.toml).
- Phase 0 (shot-free gate, N2 10o 2.50 A): FCI weight with p=0 in admitted states 4.5e-4 (fixed) -> 1.6e-8 (psi_0); N2 14o 2.50 A: 1.8e-3 -> 4.8e-5.
- Uncapped psi_0 angles are worse than fixed (§1, §5, §6: x0.90-1.69 mostly worse): "The pi/4 cap is part of the method".

### 1.2 Bug ledger O-31 (FIXED 2026-10-20, 5a9e7f66) — DOC MAIN/docs/21_CODE__BUG_LEDGER.md:355-380
- Before 2026-10-20 only psi_ref's own rows were capped. Decision: cap every en-csf angle at pi/4 in every path, round 1 included, no CLI option; after the donor mean.
- "The cap is an empirical regularizer, not a first-order validity bound".
- Line 379-380: "Since 2026-11-11 the cap's magnitude is an option (--en_csf_angle_cap_magnitude, default pi/4; O-36); which angles are capped is still not."

### 1.3 Bug ledger O-36 (OPEN) — DOC MAIN/docs/21_CODE__BUG_LEDGER.md:503-512
- Mechanism: with all angles +-phi, route sum e.g. -sin(phi) cos(2 phi) = 0 at phi = pi/4. Whole configurations get p ~ 1e-34.
- Fe2S2 (10e,10o) D_res>1e-6 psi_0 R=3 1e7 rep 2: 220 of 713 candidate states have a zero-amplitude configuration; 67.6 % of angles at the cap (N2 10o 1.50/2.50 A: 1.8 % / 5.9 %).
- Data impact: 1,460 SDs, 1.04e-3 FCI weight, 0.245 of the 0.247 mHa between solve space and all admitted sectors at R=3.
- 399 unreachable cases; 366 vanish only at exactly pi/4, 33 at any common magnitude ("No fixed cap at or below pi/4 removes them"); all zeros together cost <= ~0.003 mHa at frozen allocation.
- Frozen-run screen 2026-11-11 (4 draws per fixed rule): every fixed clip pi/8..pi/3 reaches the floor at 1e7 (0.212-0.218 mHa); at 1e5: pi/6 0.249-0.256, pi/5 0.243-0.313, pi/3 0.254-0.287 vs pi/4 0.483-0.513 mHa. Random cap per angle: no exact zero but worse at 1e5: U(pi/6,pi/3) 0.295-0.372, U(0.6,1.0)xpi/4 0.265-0.366 mHa (10 draws each). tanh soft cap and per-state rescale "are worse too". Source: experiments/angle_cap_magnitudes_2026-11-11/frozen_screen/README.md
- Status: `main.py --en_csf_angle_cap_magnitude {quarter_pi, fifth_pi, sixth_pi, third_pi}`; default pi/4; non-default adds cache key field en_csf_angle_cap_magnitude + rebuild fingerprint field angle_cap; NO file token -> one value per output directory, sweep driver refuses a second one. "Not rerun: the other curves, the N2 14o studies and the no-cap reruns (inventory rows 43-46, exact pi/4)."
- Real runs (row 50; after the rotation, mean of 3 replicates): Fe2S2 R=3 1e7 0.450 mHa (pi/4) -> 0.203 at pi/5, pi/6, pi/3 alike; R=5 0.375 -> 0.094-0.095; 11-17 % more SDs. N2 2.50 A R=3 1e7: 0.296 (pi/4) -> 0.230 (pi/5) / 0.249 (pi/6); pi/3 0.326; one pi/3 cell did not grow (R=5, 1e4, replicate 3: 16.1 mHa at 2,829 SDs). N2 1.10/1.50: no change beyond replicate spread. "The default is the owner's decision; until then every other run stays at pi/4."

### 1.4 Inventory row 50 — DOC MAIN/docs/unsolved/2026-10-21_experiment_inventory.md line 146
- 11-11 15:21-16:13; headline experiment only: D_res > 1e-6, psi_0 angles, candidate donors, spin-targeted, exact PT without amplitude access, R = 3 and 5, replicates 1-3. Fe2S2 (10e,10o) 1e3-1e7 and N2 (10e,10o) 1.10/1.50/2.50 A 1e4-1e7: 306 cells, every record success. pi/4 "read in place from the end-to-end roots".
- N2 2.50 A R=5 1e7: 0.210 (pi/4) -> 0.191 (pi/5) / 0.190 (pi/6); pi/3 0.280.
- Reports results/{fe2s2,n2}/angle_cap_magnitudes/.

### 1.5 Probabilistic cap — DOC MAIN/docs/unsolved/extensions_and_future_plans/pending_experiments.md entry 5
- Definition (owner, 2026-10-30): cap each angle at a RANDOM value instead of exactly pi/4; owner's range "3pi/5 to 7pi/5 or something like that", read as pi/4 x (3/5 to 7/5).
- "Status 2026-11-10 (owner): pending decision. Nothing is launched and the pi/4 rule is unchanged."
- Only data = frozen screens (not runs): replicate 2 of D_res>1e-6 psi_0 arm, sectors/shots/psi_0 frozen, only the cap on rebuilt states changed, round 1 as run, error BEFORE rotation, mHa:
  | rule | Fe2S2 1e7 | Fe2S2 1e5 | N2 1.50 1e7 | N2 2.50 1e7 | Fe2S2 configs of 9,850 with p=0 / p<1e-4 |
  | pi/4 as run | 0.459-0.460 | 0.483-0.521 | 0.122-0.173 | 0.269-0.436 | 399 / 994 |
  | Random 0.6-1.4 x pi/4 | 0.218-0.234 | 0.305-0.421 | 0.103-0.178 (one earlier draw 0.688) | 0.239-0.283 | 0 / 764 |
  | Random 0.6-1.0 x pi/4 | 0.212-0.228 | 0.247-0.371 | 0.108-0.155 | 0.244-0.286 | 0 / 406 |
  | Random 0.9-1.0 x pi/4 | 0.213-0.237 | 0.356-0.449 | 0.121-0.194 (one draw 2.76) | 0.202-0.298 | 0 / 559 |
  | Fixed 0.9 x pi/4 | 0.214-0.215 | 0.267-0.335 | 0.114-0.155 | 0.246-0.304 | 40 / 460 |
  | No cap | 0.283-0.287 | 0.483-0.510 | 0.671-0.694 | 0.333-0.352 | 565 / 4,602 |
  (N2 here = N2 10o WITHOUT the seniority cap.) Ten draws of the cap (two for no cap).
- Needs (not implemented per DOC): off-by-default flag, cap seed in UCSF cache key and rebuild fingerprint, fresh sweep roots.
- Owner 11-11 (O-36 status, row 50): "these three caps, no random cap, headline curve only".

## 2. CODE: angle options (MAIN/en_csf_angle_options.py)
- CODE MAIN/en_csf_angle_options.py:24-32: `--en_csf_angle_reference` values = {fixed_reference (default, no rebuild, no file token), previous_round_psi0 (rebuilds candidates each admission round, file token `psi0`)}. DEFAULT_EN_CSF_ANGLE_REFERENCE = "fixed_reference".
- CODE :44-55: `--en_csf_angle_donor_source` = {connected_seniority_sectors (default), round_candidates (token `cand`), round_admitted_candidates (token `adm`, rebuild after admission; needs support_residual_norm :205-208)}.
- CODE :83-89: `--en_csf_angle_cap_magnitude` = {quarter_pi (default), fifth_pi, sixth_pi, third_pi}. ONLY these four fixed values. No random / probabilistic / soft cap value exists in the code (CODE: nothing else in EN_CSF_ANGLE_CAP_MAGNITUDES). Comment :79-82: "No file token: an experiment directory holds one value."
- CODE :119-123: analysis level `angle_method` = `<reference>__cap_<rule>[_<magnitude>]`, magnitude suffix only when not pi/4.
- CODE :194-200: psi_0 reference needs enforce_spin_symmetry and a sector_admission_scorer.
- CODE :63-69: cap rule today = "every_angle"; legacy "psi_ref_own_rows" (before 2026-10-20), "rebuilt_angles".
- Stored run config (RAW, Fe2S2 fifth_pi replicate_1 sampleonly jsonl last line): en_csf_angle_cap_magnitude='fifth_pi', en_csf_angle_reference='previous_round_psi0', en_csf_angle_donor_source='round_candidates', en_csf_angle_cap='every_angle', enforce_spin_symmetry=True, sector_admission_scorer='support_residual_norm', threshold 1e-06, flat_sampling_within_each_state=False, explicit_access_to_qsense_amplitudes=False, rotation analytical max_macro 20; theta_tiers: direct 885 / donor 2635 / total 3520, capped 3044 (round-1 cached states at pi/5: 86 % of angles sit at the cap).

## 3. RAW: cap ablation table (item 1)
Source: MAIN/results/{fe2s2,n2}/angle_cap_magnitudes/raw/*.csv (sqdlab collation; every row carries the jsonl path + line of its record under MAIN/experiments/{Fe2S2,N2}_sweep_angle_cap_magnitudes_2026-11-11/ for pi/5, pi/6, pi/3 and MAIN/experiments/{Fe2S2_sweep_end_to_end_2026-10-21,N2_sweep_end_to_end_...}/ for pi/4). Helper: angles/cap_table2.py; outputs angles/cap_agg.csv, angles/cap_ratios.csv.
Filter: kind == pp, method == en, amp_access == False (exact PT WITHOUT amplitude access), psi_0 reference, round_candidates donors, D_res > 1e-6, spin targeting on, |c|^2 sampling (flat off), every_angle cap rule. 3 replicates in EVERY cell (checked: all 34 x 4 cells have n = 3). All finals singlet (max |S2_after| 3.9e-15). Rotation = analytical_max20 (Fe2S2: unconverged in 168/168 pp rows incl. other methods; N2: 302 unconverged, 22 converged).
Errors below = E_after - E_ref (FCI), AFTER the rotation, mHa, mean of 3 [min, max]; dim = mean number of determinants (SDs).

### Fe2S2 (10e,10o), E_ref = -116.51718030417176 Ha
| R | shots | pi/3 | pi/4 | pi/5 | pi/6 |
| 3 | 1e3 | 0.563 [0.531,0.608] dim 6469 | 0.655 [0.643,0.673] dim 6295 | 0.629 [0.578,0.724] dim 6095 | 0.619 [0.542,0.683] dim 6039 |
| 3 | 1e4 | 0.393 [0.371,0.417] dim 10822 | 0.537 [0.530,0.541] dim 10097 | 0.379 [0.373,0.390] dim 10674 | 0.370 [0.366,0.376] dim 10843 |
| 3 | 1e5 | 0.247 [0.235,0.256] dim 13465 | 0.410 [0.400,0.426] dim 12166 | 0.226 [0.216,0.242] dim 13560 | 0.238 [0.225,0.260] dim 13678 |
| 3 | 1e6 | 0.204 [0.200,0.206] dim 14833 | 0.452 [0.451,0.453] dim 12937 | 0.209 [0.206,0.212] dim 14673 | 0.203 [0.198,0.205] dim 14851 |
| 3 | 1e7 | 0.203 [0.203,0.203] dim 14969 | 0.450 [0.448,0.453] dim 13099 | 0.203 [0.203,0.203] dim 14990 | 0.203 [0.203,0.203] dim 14992 |
| 5 | 1e3 | 0.448 [0.426,0.489] dim 9633 | 0.511 [0.494,0.533] dim 9631 | 0.493 [0.454,0.562] dim 9254 | 0.411 [0.407,0.417] dim 9373 |
| 5 | 1e4 | 0.158 [0.156,0.159] dim 16228 | 0.417 [0.412,0.420] dim 14433 | 0.149 [0.143,0.158] dim 16425 | 0.118 [0.115,0.123] dim 17199 |
| 5 | 1e5 | 0.106 [0.102,0.109] dim 18095 | 0.390 [0.388,0.391] dim 15678 | 0.100 [0.098,0.102] dim 18299 | 0.102 [0.100,0.104] dim 18369 |
| 5 | 1e6 | 0.096 [0.096,0.097] dim 18607 | 0.381 [0.380,0.383] dim 16172 | 0.096 [0.095,0.097] dim 18553 | 0.095 [0.094,0.096] dim 18658 |
| 5 | 1e7 | 0.094 [0.094,0.094] dim 18702 | 0.375 [0.375,0.376] dim 16439 | 0.095 [0.095,0.095] dim 18636 | 0.094 [0.094,0.094] dim 18736 |
Paired ratio error(cap) / error(pi/4), geometric mean of 3 replicates [min, max], and dim(cap)/dim(pi/4):
| R | shots | pi/3 | pi/5 | pi/6 |
| 3 | 1e3 | 0.86 [0.83,0.90] dim 1.03 | 0.96 [0.86,1.13] dim 0.97 | 0.94 [0.84,1.06] dim 0.96 |
| 3 | 1e4 | 0.73 [0.68,0.79] dim 1.07 | 0.70 [0.69,0.74] dim 1.06 | 0.69 [0.68,0.71] dim 1.07 |
| 3 | 1e5 | 0.60 [0.59,0.64] dim 1.11 | 0.55 [0.54,0.57] dim 1.11 | 0.58 [0.56,0.61] dim 1.12 |
| 3 | 1e6 | 0.45 [0.44,0.46] dim 1.15 | 0.46 [0.46,0.47] dim 1.13 | 0.45 [0.44,0.46] dim 1.15 |
| 3 | 1e7 | 0.45 [0.45,0.45] dim 1.14 | 0.45 [0.45,0.45] dim 1.14 | 0.45 [0.45,0.45] dim 1.14 |
| 5 | 1e3 | 0.88 [0.85,0.92] dim 1.00 | 0.96 [0.90,1.05] dim 0.96 | 0.81 [0.76,0.83] dim 0.97 |
| 5 | 1e4 | 0.38 [0.37,0.38] dim 1.12 | 0.36 [0.34,0.38] dim 1.14 | 0.28 [0.28,0.29] dim 1.19 |
| 5 | 1e5 | 0.27 [0.26,0.28] dim 1.15 | 0.26 [0.25,0.26] dim 1.17 | 0.26 [0.26,0.27] dim 1.17 |
| 5 | 1e6 | 0.25 [0.25,0.25] dim 1.15 | 0.25 [0.25,0.25] dim 1.15 | 0.25 [0.25,0.25] dim 1.15 |
| 5 | 1e7 | 0.25 [0.25,0.25] dim 1.14 | 0.25 [0.25,0.25] dim 1.13 | 0.25 [0.25,0.25] dim 1.14 |
Reading (RAW): at pi/4 the Fe2S2 error does NOT fall with shots from 1e5 to 1e7 (R=3: 0.410 / 0.452 / 0.450; R=5: 0.390 / 0.381 / 0.375 mHa) = the floor. At pi/5, pi/6, pi/3 it falls to 0.203 mHa (R=3) and 0.094-0.095 mHa (R=5) and is flat between 1e6 and 1e7, i.e. a new, lower plateau, R-dependent (0.203 at R=3 -> 0.094 at R=5). So "the pi/4 floor is gone" = yes (x0.45 at R=3, x0.25 at R=5, all three replicates, every non-pi/4 cap alike at 1e6-1e7), but a smaller, shot-independent, round-dependent plateau remains (DOC O-36 calls 0.212 mHa "the floor on all admitted sectors" at R=3 before rotation: i.e. the remaining plateau is the admitted-sector set, not sampling).
At 1e3 the caps are NOT separated from pi/4 on Fe2S2: pi/5 / pi/4 = 0.96 [0.86,1.13] (R=3), 0.96 [0.90,1.05] (R=5).
The gain comes with 13-17 % more determinants at 1e5-1e7 (dim ratio 1.11-1.17); no matched-dimension comparison in these records.
DOC vs RAW small conflict: O-36 / row 50 say "from 1e4 up the three caps agree within 0.03 mHa"; RAW at R=5, 1e4: pi/3 0.158, pi/5 0.149, pi/6 0.118 mHa (spread 0.040 mHa). Holds from 1e5 up (max spread 0.021 mHa at R=3 1e5).

### N2 (10e,10o) — errors after rotation, mHa, mean of 3 [min,max]; dim mean
1.10 A (E_ref -109.0482316438802):
| R | shots | pi/3 | pi/4 | pi/5 | pi/6 |
| 3 | 1e4 | 1.899 [1.592,2.183] dim 1984 | 1.880 [1.560,2.173] dim 2091 | 1.881 [1.570,2.164] dim 2089 | 1.869 [1.556,2.158] dim 2088 |
| 3 | 1e5 | 0.594 [0.459,0.678] dim 3899 | 0.585 [0.445,0.669] dim 3977 | 0.579 [0.443,0.675] dim 4028 | 0.567 [0.429,0.659] dim 4093 |
| 3 | 1e6 | 0.176 [0.166,0.188] dim 6219 | 0.166 [0.158,0.175] dim 6404 | 0.170 [0.156,0.183] dim 6479 | 0.168 [0.159,0.179] dim 6470 |
| 3 | 1e7 | 0.059 [0.056,0.062] dim 8187 | 0.047 [0.043,0.051] dim 8347 | 0.047 [0.044,0.051] dim 8380 | 0.052 [0.045,0.061] dim 8339 |
| 5 | 1e4 | 1.722 [1.454,1.982] dim 2128 | 1.718 [1.453,1.977] dim 2243 | 1.708 [1.451,1.963] dim 2254 | 1.695 [1.439,1.945] dim 2264 |
| 5 | 1e5 | 0.474 [0.381,0.531] dim 4172 | 0.470 [0.375,0.526] dim 4330 | 0.465 [0.379,0.516] dim 4393 | 0.462 [0.369,0.514] dim 4360 |
| 5 | 1e6 | 0.160 [0.150,0.175] dim 6461 | 0.155 [0.135,0.191] dim 6649 | 0.148 [0.126,0.179] dim 6704 | 0.151 [0.139,0.174] dim 6618 |
| 5 | 1e7 | 0.040 [0.038,0.043] dim 8691 | 0.041 [0.039,0.043] dim 8793 | 0.041 [0.039,0.042] dim 8739 | 0.040 [0.037,0.044] dim 8794 |
1.50 A (E_ref -108.92301971830987):
| 3 | 1e4 | 3.243 [2.391,4.038] dim 2979 | 3.661 [3.017,4.155] dim 3094 | 3.125 [2.201,3.997] dim 3240 | 2.940 [2.169,3.898] dim 3277 |
| 3 | 1e5 | 1.128 [1.045,1.243] dim 5369 | 1.127 [1.041,1.202] dim 5434 | 1.032 [0.944,1.118] dim 5831 | 1.040 [0.940,1.186] dim 5850 |
| 3 | 1e6 | 0.345 [0.340,0.349] dim 7764 | 0.320 [0.312,0.324] dim 7957 | 0.323 [0.315,0.331] dim 7983 | 0.312 [0.310,0.315] dim 7995 |
| 3 | 1e7 | 0.130 [0.122,0.140] dim 10074 | 0.126 [0.116,0.137] dim 10148 | 0.116 [0.109,0.121] dim 10235 | 0.119 [0.118,0.121] dim 10224 |
| 5 | 1e4 | 3.316 [2.363,4.688] dim 3110 | 3.171 [2.424,4.626] dim 3231 | 3.250 [2.408,4.571] dim 3476 | 3.091 [2.340,4.431] dim 3552 |
| 5 | 1e5 | 0.885 [0.808,0.954] dim 5741 | 0.963 [0.838,1.113] dim 5727 | 0.802 [0.769,0.845] dim 6110 | 0.815 [0.758,0.883] dim 6164 |
| 5 | 1e6 | 0.303 [0.279,0.319] dim 8039 | 0.269 [0.247,0.283] dim 8209 | 0.271 [0.244,0.294] dim 8347 | 0.268 [0.237,0.283] dim 8434 |
| 5 | 1e7 | 0.089 [0.084,0.096] dim 10535 | 0.075 [0.069,0.080] dim 10731 | 0.077 [0.073,0.082] dim 10773 | 0.075 [0.070,0.078] dim 10797 |
2.50 A (E_ref -108.75703369194126):
| 3 | 1e4 | 1.857 [1.767,2.009] dim 2647 | 1.607 [1.547,1.648] dim 3003 | 1.460 [1.382,1.502] dim 3110 | 1.313 [1.274,1.359] dim 2987 |
| 3 | 1e5 | 1.303 [1.263,1.329] dim 4579 | 1.025 [1.011,1.040] dim 4715 | 0.931 [0.916,0.955] dim 5004 | 0.865 [0.845,0.903] dim 4993 |
| 3 | 1e6 | 0.677 [0.607,0.741] dim 6543 | 0.569 [0.437,0.676] dim 6668 | 0.469 [0.429,0.537] dim 6856 | 0.511 [0.453,0.562] dim 6817 |
| 3 | 1e7 | 0.326 [0.291,0.359] dim 8225 | 0.296 [0.278,0.330] dim 8253 | 0.230 [0.221,0.242] dim 8360 | 0.249 [0.244,0.252] dim 8424 |
| 5 | 1e4 | 6.491 [1.658,16.143] dim 3559 | 1.536 [1.489,1.564] dim 4093 | 1.288 [1.239,1.376] dim 4369 | 1.165 [1.141,1.187] dim 4209 |
| 5 | 1e5 | 1.294 [1.225,1.370] dim 5312 | 0.991 [0.969,1.024] dim 5447 | 0.859 [0.833,0.882] dim 5621 | 0.752 [0.736,0.780] dim 5795 |
| 5 | 1e6 | 0.650 [0.575,0.719] dim 7044 | 0.493 [0.441,0.550] dim 7098 | 0.403 [0.393,0.421] dim 7562 | 0.416 [0.379,0.481] dim 7505 |
| 5 | 1e7 | 0.280 [0.251,0.330] dim 8988 | 0.210 [0.146,0.252] dim 8961 | 0.191 [0.166,0.225] dim 9208 | 0.190 [0.158,0.220] dim 9174 |
Paired ratio error(cap)/error(pi/4), after rotation, geometric mean of 3 [min,max] (before-rotation gm in parentheses):
N2 1.10 A: pi/3: R3 1.01/1.02/1.06/1.25 [1.21,1.32 at 1e7]; R5 1.00/1.01/1.04/0.98. pi/5: R3 1.00/0.99/1.02/0.99; R5 0.99/0.99/0.96/1.00. pi/6: R3 0.99/0.97/1.01/1.09 [1.01,1.21 at 1e7]; R5 0.99/0.98/0.98/0.98. (shots 1e4/1e5/1e6/1e7)
N2 1.50 A: pi/3: R3 0.87 [0.63,1.09]/1.00/1.08 [1.07,1.09]/1.03 [0.89,1.12]; R5 1.05/0.92 [0.73,1.06]/1.12 [1.11,1.13]/1.19 [1.16,1.21]. pi/5: R3 0.84 [0.58,1.05]/0.92 [0.91,0.93]/1.01/0.92 [0.80,1.04]; R5 1.03/0.84 [0.69,0.95]/1.01/1.03 [0.99,1.06]. pi/6: R3 0.79 [0.57,0.94]/0.92 [0.88,0.99]/0.98/0.95; R5 0.98/0.85 [0.68,0.96]/0.99/1.00.
N2 2.50 A: pi/3: R3 1.15 [1.07,1.24]/1.27 [1.25,1.29]/1.21 [1.10,1.39]/1.10 [0.88,1.29]; R5 2.31 [1.06,10.84]/1.30 [1.26,1.34]/1.32 [1.05,1.49]/1.36 [0.99,2.26]. pi/5: R3 0.91 [0.89,0.92]/0.91 [0.89,0.94]/0.83 [0.74,0.98]/0.78 [0.67,0.86]; R5 0.84 [0.80,0.88]/0.87 [0.85,0.89]/0.82 [0.72,0.89]/0.93 [0.72,1.14]. pi/6: R3 0.82 [0.77,0.88]/0.84 [0.81,0.89]/0.91 [0.83,1.04]/0.85 [0.74,0.91]; R5 0.76 [0.73,0.78]/0.76 [0.75,0.76]/0.84 [0.69,1.09]/0.92 [0.68,1.32].
Reading (RAW):
- pi/3 on N2 2.50 A: worse than pi/4 in the mean in all 8 cells (gm ratio 1.10-2.31). In 5 of the 8 cells every replicate is worse (R3 1e4, 1e5, 1e6; R5 1e4, 1e5, 1e6 -> actually min ratio > 1 in R3 1e4 (1.07), 1e5 (1.25), 1e6 (1.10), R5 1e4 (1.06), 1e5 (1.26), 1e6 (1.05)); at 1e7 one replicate is not worse (R3 min 0.88; R5 min 0.99). One pi/3 cell failed to grow: R=5, 1e4, replicate 3: 16.143 mHa.
- pi/3 at 1.10 A R=3 1e7: 1.25 [1.21,1.32] (0.059 vs 0.047 mHa, all 3 replicates worse) and at 1.50 A R=5 1e6-1e7: 1.12 / 1.19 (all replicates worse). So pi/3 is also resolvably worse at some near-equilibrium high-shot cells, not only at 2.50 A.
- pi/5 on N2 2.50 A: better than pi/4 in the mean in all 8 cells (0.78-0.93); every replicate better in 7 of 8 (exception R5 1e7: [0.72,1.14]).
- pi/6 on N2 2.50 A: better in the mean in all 8 cells (0.76-0.92); max ratio > 1 at R3 1e6 (1.04), R5 1e6 (1.09), R5 1e7 (1.32).
- pi/5 vs pi/6 on N2 2.50: pi/6 lower at 1e4-1e5 (e.g. R5 1e5: 0.752 vs 0.859), pi/5 lower or equal at 1e6-1e7 in R=3 (0.469 vs 0.511; 0.230 vs 0.249); R=5 1e7 tie (0.191 vs 0.190). Not ordered consistently.
- N2 1.10 A: pi/5 and pi/6 within 0.96-1.02 of pi/4 in gm except pi/6 R3 1e7 1.09 [1.01,1.21]. N2 1.50 A: pi/5 0.84-1.03, mostly inside replicate spread; before the rotation pi/5 is x0.55-0.64 at 1e5 but the rotation erases most of it (after: 0.84-0.92).

## 4. RAW spot-checks against the jsonl records themselves (helper angles/spot.py)
Each line = the jsonl record the report row points to (rotation_info.E_after, E_before; "Total SDs (pre-split-spins)"; config). E_ref from the report CSV column (FCI; not independently recomputed here).
- Fe2S2 R=3 1e7 pi/4 (root MAIN/experiments/Fe2S2_sweep_end_to_end_2026-10-21/, record config has NO en_csf_angle_cap_magnitude field = pi/4): rep1 E_after -116.5167320978 -> 0.448 mHa, dim 13,094; rep2 -116.5167274094 -> 0.453 mHa, dim 13,134; rep3 -116.5167320094 -> 0.448 mHa, dim 13,070. Before rotation 0.460 / 0.459 / 0.460 mHa.
- Fe2S2 R=3 1e7 pi/5 (root MAIN/experiments/Fe2S2_sweep_angle_cap_magnitudes_2026-11-11/.../fe2s2_anglecap-fifth_pi/replicate_{1,2,3}/en/Results_unknown_stretch/Results_unknown_stretch/param_sweep_results_..._full_scoreren_2026111115.jsonl line 9): E_after -116.5169774029 / -116.5169774226 / -116.5169769326 -> 0.203 / 0.203 / 0.203 mHa; dim 14,988 / 14,994 / 14,988. Before rotation 0.207 / 0.207 / 0.208 mHa.
  => ratio pi/5 / pi/4 = 0.45 in each replicate; dim ratio 1.14. CONFIRMS DOC (0.450 -> 0.203).
- Fe2S2 R=5 1e7 rep1: pi/4 0.376 mHa dim 16,358; pi/5 E_after -116.5170853256 -> 0.095 mHa dim 18,640. CONFIRMS DOC (0.375 -> 0.094-0.095).
- N2 2.50 A R=3 1e7 pi/4: 0.280 / 0.278 / 0.330 mHa (dim 8,203 / 8,353 / 8,203); before rotation 0.404 / 0.401 / 0.454. **Root = MAIN/experiments/N2_sweep_end_to_end_no_seniority_cap_2026-10-31/** (NOT the 2026-10-22 capped-seniority end-to-end root).
- N2 2.50 A R=3 1e7 pi/5: 0.242 / 0.227 / 0.221 mHa (dim 8,181 / 8,276 / 8,623); before rotation 0.244 / 0.229 / 0.224. Ratio after = 0.86 / 0.82 / 0.67; ratio before = 0.60 / 0.57 / 0.49.
- N2 2.50 A R=3 1e7 pi/3: 0.326 / 0.359 / 0.291 mHa (dim 8,242 / 8,032 / 8,401). Ratio after = 1.16 / 1.29 / 0.88.
- N2 2.50 A R=5 1e4 pi/3: rep1 1.658 mHa (3,928 SDs), rep2 1.673 mHa (3,921 SDs), rep3 **16.143 mHa (2,829 SDs)** = the failed-to-grow cell. CONFIRMS DOC.
- Same seeds across caps per replicate (rep1 Fe2S2 seed 2689948329 at pi/4 and pi/5; N2 rep1 seed 2036838584): the comparison is paired by seed.
- All checked cells: reference previous_round_psi0, donors round_candidates, cap rule every_angle, spin targeting True, amplitude access False, D_res (support_residual_norm) > 1e-6, rotation n_macro 20 unconverged.
- Observation (RAW): at N2 2.50 A the 20-iteration rotation recovers ~0.12 mHa at pi/4 (0.404 -> 0.280) but ~0.002 mHa at pi/5 (0.244 -> 0.242): the cap's gain before the rotation (x0.49-0.60) shrinks after it (x0.67-0.86). Same pattern as DOC psi0 §7.5 (rotation compensates for missing determinants).

## 5. Which N2 10o configuration the cap ablation uses (CODE/RAW)
- CODE MAIN/studies/n2_10o_angle_cap_magnitudes.toml:48: pi/4 cells read in place from `experiments/N2_sweep_end_to_end_no_seniority_cap_2026-10-31/n2_10o_end_to_end_HF_sen0-2-4-6-8-10_...angleref_previous_round_psi0_donors_round_candidates` (generate = false). :69 senset = "0-2-4-6-8-10" (admission over every seniority), :72 theta_ref = "0", :87 initial_sectors "0", :74-75 shots 1e4-1e7, R = [3, 5], :91-93 psi_0 reference, round_candidates donors, caps [fifth_pi, sixth_pi, third_pi].
- So the N2 10o cap ablation is on the NO-seniority-cap headline (rows 43-46 family), not on the 2026-10-22 seniority-capped N2 10o end-to-end root. RAW confirms: the pi/4 jsonl records sit under N2_sweep_end_to_end_no_seniority_cap_2026-10-31.
- CODE MAIN/studies/fe2s2_10o_angle_cap_magnitudes.toml: pi/4 from `experiments/Fe2S2_sweep_end_to_end_2026-10-21/fe2s2_10o_end_to_end_CASSCF_sen0-2-4-6-8-10_...psi0_donors_round_candidates`; initial_sectors "10" (seed = seniority-10 sector), theta_ref "10", shots 1e3-1e7, R [3,5], replicates 3, seed_salt "fe2s2" (same seeds as the end-to-end study).

## 6. Probabilistic cap: the only data = frozen-run screens (RAW MAIN/experiments/angle_cap_magnitudes_2026-11-11/frozen_screen/*.csv; DOC its README.md)
What is frozen (DOC README): one recorded run per system (D_res > 1e-6, psi_0 angles, exact PT, R = 3, 1e7, replicate 2); admitted sectors, per-state shots, round psi_0 kept; only the rule raw angle -> gate angle changes, on states rebuilt in rounds 2-3; round 1 as run. Energies BEFORE the orbital rotation. "This is not a run."
RAW recomputed from cap_rule_screen_owner_set.csv / cap_rule_screen_random_set.csv / cap_rule_screen.csv (column err, mHa; size = draws; min-max; mean):
| system, shots | clip pi/3 | clip pi/4 as run | clip pi/5 | clip pi/6 | random U(0.6,1.0)xpi/4 (10 draws) | random U(0.6,1.2)xpi/4 (10) | random U(pi/6,pi/3) (10) |
| Fe2S2 1e5 | 0.254-0.287 (0.269) | 0.483-0.513 (0.499) | 0.243-0.313 (0.269) | 0.249-0.256 (0.253) | 0.265-0.366 (0.307) | 0.284-0.396 (0.339) | 0.295-0.372 (0.335) |
| Fe2S2 1e7 | 0.212-0.218 (0.214) | 0.458-0.461 (0.460) | 0.212-0.212 (0.212) | 0.216-0.216 (0.216) | 0.213-0.216 (0.215) | 0.212-0.243 (0.222) | 0.212-0.230 (0.220) |
| N2 10o 1.50 A 1e7 | 0.148-0.178 (0.160) | 0.122-0.163 (0.140) | 0.144-0.168 (0.154) | 0.134-0.156 (0.143) | 0.120-0.184 (0.148) | 0.122-0.177 (0.148) | 0.120-0.184 (0.153) |
| N2 10o 2.50 A 1e7 | 0.233-0.290 (0.267) | 0.321-0.448 (0.412) | 0.253-0.288 (0.272) | 0.243-0.290 (0.262) | 0.249-0.293 (0.275) | 0.239-0.366 (0.284) | 0.272-0.405 (0.295) |
Other rules in cap_rule_screen.csv (4 draws): Fe2S2 1e5: clip 0.9xpi/4 0.281-0.339; clip pi/8 0.258-0.350; no cap 0.469-0.510; per-state rescale 0.437-0.469; tanh soft cap 0.368-0.406. Fe2S2 1e7: tanh 0.214-0.215; no cap 0.280-0.287; per-state rescale 0.277-0.298. N2 1.50 1e7 no cap 0.299-0.731.
=> DOC numbers in O-36 and README CONFIRMED against the CSVs.
- "Probabilistic cap" definition (DOC pending_experiments §5; README): each angle's cap is drawn at random (uniform) from an interval, e.g. U(0.6,1.4) x pi/4 (owner's range as read), U(0.6,1.0) x pi/4, U(0.6,1.2) x pi/4, U(pi/6,pi/3), U(0.9,1.0) x pi/4, instead of one shared cap magnitude; the aim is that pair-rotation angles stop sharing one magnitude so that route amplitudes cannot cancel exactly.
- Data status: frozen screens only (two: 2026-10-30 in experiments/but_why_2026-10-29/interpretation_2026-10-30/, and 2026-11-11 here). NO real run (admission, allocation, psi_0 responding) of any random cap exists. CODE: no random-cap value in EN_CSF_ANGLE_CAP_MAGNITUDES (MAIN/en_csf_angle_options.py:83-88); the screen applies rules offline in cap_rule_screen.py. Owner 2026-11-11 (DOC row 50 / launcher header): "these three caps, no random cap".
- In the screens the random caps reach the same 1e7 plateau as the fixed clips on Fe2S2 (0.212-0.243 vs 0.212-0.218 mHa) and are worse at 1e5 (means 0.307-0.339 vs 0.253-0.269 mHa); they remove all exact zeros (0 of 9,850 configurations with p < 1e-20, vs 24-53 for the fixed clips and 399 at pi/4) but leave more near-zeros than pi/6 (DOC README table).
- **Screen vs run conflict (RAW vs RAW)**: the frozen screen put clip pi/3 level with pi/5 and pi/6 on N2 2.50 A at 1e7 (means 0.267 / 0.272 / 0.262 mHa, before rotation, R = 3, replicate 2). The real runs (same R = 3, 1e7, BEFORE rotation: pi/3 0.328 / 0.362 / 0.294; pi/5 0.244 / 0.229 / 0.224 mHa; pi/4 0.404 / 0.401 / 0.454) put pi/3 worse than pi/5 by x1.3-1.6 (pi/3 / pi/5) and still better than pi/4 before rotation (x0.65-0.90) but worse than pi/4 after rotation in 2 of 3 replicates. So the frozen screen did not predict the pi/3 ranking of the real run; by the same token the screen-only evidence on random caps is not a substitute for a run.

## 7. DOC: the pi/4 exact cancellation on Fe2S2 (why-HCI documents)
- DOC MAIN/docs/unsolved/2026-10-30_why_hci_is_smaller.md §5.5: one rotation at pi/4 kills nothing (cos = sin = 0.707); with >= 2 pair rotations several routes reach one pair configuration and their amplitudes add; with every angle of size phi the two-route sum is -sin(phi) cos(2 phi), zero at exactly pi/4. Worked example `ucsf_263` (seniority 6, round 2): 4 rotations +-pi/4 -> p = 0 for all 20 SDs of one configuration. At 0.99 x pi/4 p = 1.2e-4.
- §3.7 table: Fe2S2 713 rebuilt states (per round), 4,256 angles, 2,877 at exactly pi/4 (67.6 %), 399 unreachable configurations; scaling the capped angles by 0.99 -> 33; scaling the others -> 399. N2 10o 1.50 / 2.50 A: 99 / 326 angles of 5,482 / 5,484 at pi/4; 2 / 7 unreachable configurations.
- §5.5 correction 2026-10-31: 33 of 399 stay unreachable at every common scaling 0.3-0.99 (routes of equal size and opposite sign); "No fixed cap at or below pi/4 removes them, and all 33 stay up to 1.05 x pi/4"; cost of all zeros at frozen allocation <= ~0.003 mHa. 366 vanish only at exactly pi/4.
- §7.3: "67.6 % of Fe2S2's angles sit at the cap ... A random cap fills the zeros but would not restore that information. So the zeros may be a symptom, and the angle formula may be the problem for strongly correlated open-shell references." Legacy Fe2S2 runs capped only on psi_ref's rows (R = 9, NO spin targeting): 0.029 mHa (uniform) and 0.014 mHa (exact PT) at 1e7 vs 0.281 mHa capped; but the cap helps at 1e4 (uniform 0.386 vs 0.737 mHa). "Quoted, not rechecked here."
- §7.4: "Exact cancellation needs exact rotations" (noiseless emulation): on hardware the out-of-reach set might partly refill.
- §7.8: "Fe2S2 needs more than a cap fix": with every out-of-reach SD added, S is at 0.213 mHa, with 0.212 mHa remaining on all admitted sectors A (R = 3). (RAW agrees with this as the post-cap plateau: real runs at pi/5/pi/6/pi/3 give 0.207-0.208 mHa before rotation, 0.203 after, R = 3, 1e7.)
- DOC MAIN/docs/unsolved/2026-10-30_why_hci_is_smaller_than_qsense_report.md line 16: Fe2S2 "zero probability from exact pi/4 cancellation: 0.25-0.27 of 0.459 mHa at R = 3"; line 21 / §5.9: "any cap off exact pi/4 takes Fe2S2 from 0.46 to 0.21-0.24 mHa at 1e7 [frozen screen] ... No real run has tested this" (written before 2026-11-11; the row-50 runs are that real test). Line 343: "55.4 % of Fe2S2's raw angles exceed even 1.4 x pi/4 (median 70 deg) ... The gain is reach, not better preparations." Line 345: "Above pi/4 adds nothing here and risks the reference. Five rotations at 1.4 x pi/4 leave amplitude 0.019 on it, against 0.177 at pi/4."
- Line 167 (probabilistic cap, owner's idea): "Moving off exact pi/4 does the work, and a fixed 0.9 x pi/4 does as well as random. Taken literally, a cap of 3pi/5 to 7pi/5 never binds, since rebuilt angles stay below pi/2".

## 8. pi/5 vs pi/4 in the cheap pair-order study (CHEAP doc + RAW)
- DOC CHEAP/docs/unsolved/2026-11-15_cheap_pair_excitation_orders.md §1 settings (line 57-61): psi_0-referenced EN-CSF angles (donors round_candidates), D_res > 1e-6, exact PT without amplitude access, spin targeting, per-state seeding, R = 3 only; caps pi/4 and pi/5; 5 replicates at 10o, 3 at 14o.
- DOC §4 table (median error after rotation at 1e7, mHa): Fe2S2 pi/4: R0 0.448, R3b-psi0 0.699, diagonal gap 0.239, random seeds 0.769 / 0.422 / 0.464 / 0.741 / 0.677; Fe2S2 pi/5: every order 0.203-0.206. N2 2.50 A: R0 0.280 (pi/4) vs 0.242 (pi/5). "At pi/5 every order and seed reaches 14,908-14,994 determinants (medians) and 0.203-0.206 mHa."
- DOC line 42-46, §9 item 4: "Under the pi/4 cap, R0's order is not the best order" (Fe2S2: diagonal gap x0.53 with 11 % more determinants) — "which configurations the pi/4 cap cancels exactly depends on the order"; "14o at pi/5 was not run, so that is untested there".
- DOC line 13, 314-318: 2026-11-16 02:09-02:16 runs started at pi/5 ("the owner's cap for every further test"): own-CSF order at 10o (5 replicates) against the pi/5 R0 reruns; diagonal gap + own-CSF at screened 14o, 1e5-1e7, 3 replicates, against R0-exact-fast at pi/5 ("no R0 exists at 14o pi/5; its warm-up is 3-5.6 h per geometry"). "Results: not yet."
- DOC line 53: R0 bit-identity "every N2 and Fe2S2 10o cell at pi/4 and pi/5 (102 cells ...), all identical" with the stored headline records (i.e. row 50's pi/5 records = the R0 pi/5 reference of the pair-order study, replicates 1-3).
- RAW MAIN/experiments/cheap_pair_excitation_orders_2026-11-15/end_to_end_analysis/runs.csv (written 11-15 23:25; 1,876 rows; column error_after_mHa), R0 order (rule global_energy_lowering), R = 3, FIVE replicates, paired ratio error(pi/5)/error(pi/4), geometric mean [min,max], replicates with pi/5 better:
  | system | 1e3 | 1e4 | 1e5 | 1e6 | 1e7 |
  | Fe2S2 10o | 0.94 [0.86,1.13] 4/5 | 0.70 [0.68,0.74] 5/5 | 0.54 [0.48,0.58] 5/5 | 0.46 [0.46,0.47] 5/5 | 0.45 [0.45,0.45] 5/5 (0.449 -> 0.203 mHa; dim 13,095 -> 14,989) |
  | N2 10o 1.10 A | — | 1.00 [1.00,1.01] 2/5 | 0.99 [0.97,1.01] 3/5 | 1.00 [0.93,1.16] 3/5 | 0.95 [0.80,1.04] 4/5 (0.050 -> 0.047) |
  | N2 10o 1.50 A | — | 0.89 [0.58,1.05] 4/5 | 0.94 [0.91,0.98] 5/5 | 0.99 [0.96,1.02] 2/5 | 0.95 [0.80,1.04] 2/5 (0.123 -> 0.118) |
  | N2 10o 2.50 A | — | 0.89 [0.82,0.92] 5/5 | 0.90 [0.89,0.95] 5/5 | 0.89 [0.74,1.14] 4/5 | 0.82 [0.67,0.94] 5/5 (0.287 -> 0.236; dim 8,347 -> 8,409) |
  => with 5 replicates the R = 3 picture of §3 holds: pi/5 better than pi/4 on Fe2S2 from 1e4 up and on N2 2.50 A at every budget (19 of 20 paired cells), no resolved difference at N2 1.10 A, small and mostly unresolved at 1.50 A.
- RAW pi/5 coverage in that runs.csv: fifth_pi rows exist ONLY for families n2_10o and fe2s2_10o (R0 5 reps; R0-exact-fast, R3b [two_state_lowering_vs_pool_ground_state], R3b-psi0 [two_state_lowering_vs_angle_reference], diagonal gap 5 reps; Fermi (N2 only) 5 reps; random 5 seeds x 3 reps). n2_14o_screened and n2_14o_unscreened rows are quarter_pi only.
- RAW directory state at 2026-11-16 03:38 (ls + line counts of *full*.jsonl): MAIN/experiments/cheap_pair_excitation_orders_2026-11-15/end_to_end/fe2s2_10o__fifth_pi__two_state_lowering_vs_own_csf: 25 full records (5 budgets x 5 replicates); n2_10o__fifth_pi__two_state_lowering_vs_own_csf: 60 full records (3 geometries x 4 budgets x 5 replicates); n2_14o_screened__fifth_pi__global_energy_lowering_from_secular_equation: 7 full records, 9 sample-only records (still running). No other n2_14o fifth_pi directory existed yet (diagonal gap and own-CSF at 14o pi/5 not started or no output dir yet). Not yet in runs.csv / no table_fifth_pi_one_sided.md yet.

## 9. Angle settings of every existing headline record (item 4) — CODE + RAW
CODE (flags): MAIN/main.py:1302 `--en_csf_angle_reference`, :1313 `--en_csf_angle_cap_magnitude`, :1320 `--en_csf_angle_donor_source`; :1806-1807 the cap is passed as None (pi/4) for the default and radians otherwise; MAIN/per_csf_thetas.py:1080 `cap = THETA_CAP if angle_cap is None else float(angle_cap)`, :972 same for the donor entries seeded from psi_ref's rows. Code defaults (MAIN and CHEAP alike, CHEAP/en_csf_angle_options.py:32,55,89): reference = fixed_reference, donors = connected_seniority_sectors, cap = quarter_pi. `git diff main..HEAD --stat` in CHEAP touches main.py and psi0_referenced_angles.py but not en_csf_angle_options.py / per_csf_thetas.py: the code default cap is still pi/4 on the newest branch; pi/5 is set per run (`--caps fifth_pi` in the pair-order runner).
=> The headline setting (psi_0 reference + round_candidates donors) is NOT the code default; it is set in the study TOMLs.

CODE headline figure composition (MAIN/studies/{n2_10o_end_to_end,n2_14o_window0-13_end_to_end,fe2s2_10o_end_to_end}.toml, [benchmark.*] blocks; working tree, these three files have uncommitted edits):
- [benchmark.qsense] (headline curve, R = 3 and 5) = experiment `...spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates`, exact PT. en_csf_angle_reference = "previous_round_psi0", donors "round_candidates" (n2_10o toml:218-219; n2_14o toml:203-204; fe2s2 toml:213-214). No en_csf_angle_cap_magnitude key => pi/4.
- [benchmark.uniform_shots_over_active_states] (R = 5) = the SAME experiment, method uniform_sectors => psi_0 angles, pi/4.
- [benchmark.flat_draws_within_each_state] (R = 5) = `...spin_admission_Dres_1e-6_psi0_angles_flat_draws_within_each_state` => psi_0 reference recorded, pi/4 recorded, draws 1/n per listed determinant (whether the cap can change this curve at all is S1's question; DOC O-36 says the flat arm reaches the whole 63,504-SD Fe2S2 space, i.e. the listed determinants include those with zero amplitude).
- [benchmark.fixed_sectors] (R = 5) = `...spin_all_states_from_round1` (no admission) => no en_csf_angle_reference in the record (= fixed_reference; psi_0 reference requires sector admission, CODE en_csf_angle_options.py:198-200), pi/4.
- uniform baseline `uniform_baseline_spin_targeted_final_solve` => fixed-reference cached states, pi/4.
- UCJ-SQD / HCI baselines: no EN-CSF angles (unaffected by the cap).
- Title label of the N2 10o study (toml:47) says "every EN-CSF angle capped at $\pi/4$".

RAW (every *full*.jsonl record under the three headline sweep roots; config fields counted):
- MAIN/experiments/N2_14o_sweep_end_to_end_no_seniority_cap_2026-10-31/: all 447 full records have en_csf_angle_cap = 'every_angle' and NO en_csf_angle_cap_magnitude field (= pi/4). Headline experiment (D_res 1e-6 psi_0): 156 records, all previous_round_psi0 + round_candidates. Fixed-reference D_res 1e-6 arm: 48 records. Flat-draw headline: 72. Uniform baseline 36; flat uniform 27; all-states-from-round-1 18; fixed sectors flat 18; D_res 1e-7 (9 fixed + 27 psi_0); D_2state (18 + 18).
- MAIN/experiments/N2_sweep_end_to_end_no_seniority_cap_2026-10-31/ (N2 10o): every full record 'every_angle', no magnitude field (= pi/4). Headline experiment 162 records psi_0 + round_candidates; fixed-reference D_res 1e-6 arm 54.
- MAIN/experiments/Fe2S2_sweep_end_to_end_2026-10-21/: every full record 'every_angle', no magnitude field (= pi/4). Headline experiment 84 records psi_0 + round_candidates; fixed-reference D_res 1e-6 arm 72.
=> Every headline-figure QSENSE record today is at the pi/4 cap; the headline curve and the uniform-over-active-states curve use psi_0-referenced angles with round_candidates donors; the fixed-sector and uniform-baseline curves use fixed-reference angles. A cap change touches every QSENSE curve of the three headline figures (headline, uniform over active states, fixed sectors, uniform baseline; flat-draw curve to be confirmed by S1), not the UCJ/HCI baselines.
- The only records at another cap: (i) row 50 roots MAIN/experiments/{Fe2S2,N2}_sweep_angle_cap_magnitudes_2026-11-11/ (pi/5, pi/6, pi/3; headline experiment only; 10o only); (ii) MAIN/experiments/cheap_pair_excitation_orders_2026-11-15/end_to_end/*__fifth_pi__* (pi/5; R = 3 only; 10o complete, 14o screened running).

## 10. psi_0-referenced vs fixed-reference angles, both capped at pi/4 (item 2) — RAW from the three end-to-end reports' raw CSVs
Source: MAIN/results/{fe2s2/end_to_end_with_flat_draws_in_headline_rounds_3_and_5_for_headline_only_from_1e3_shots_fixed_sectors_rounds_5_with_uniform_over_active_states, n2/end_to_end_admission_every_seniority_fixed_and_uniform_sen0-2-4-6_with_flat_draws_in_headline_rounds_3_and_5_for_headline_only_with_uniform_over_active_states, n2_14o/window0-13_end_to_end_no_seniority_cap_with_1e8_and_flat_draws_in_headline_rounds_3_and_5_for_headline_only_with_uniform_over_active_states}/raw/*support_residual_norm_1e-6_angleref_{fixed_reference,previous_round_psi0_donors_round_candidates}.csv (rows point to jsonl records in the three headline sweep roots). Helper angles/psi0_vs_fixed.py; per-cell CSVs angles/psi0_vs_fixed_{fe2s2_10o,n2_10o,n2_14o}.csv.
Settings: D_res > 1e-6 admission, spin targeting, every angle capped at pi/4, |c|^2 sampling, error AFTER the 20-iteration rotation (mHa). Ratio = error(psi_0 reference) / error(fixed reference), paired by seed. psi_0 arm donors = round_candidates.

### Fe2S2 (10e,10o), 3 replicates, exact PT without amplitude access: fixed -> psi_0 (mHa), ratio gm [min,max], dim ratio psi_0/fixed
| R | 1e4 | 1e5 | 1e6 | 1e7 |
| 3 | 0.539 -> 0.537, 1.00 [0.95,1.02], dim 1.01 | 0.390 -> 0.410, 1.05 [1.00,1.09], 1.03 | 0.418 -> 0.452, 1.08 [1.04,1.13], 1.03 | 0.412 -> 0.450, 1.09 [1.04,1.12], 1.03 |
| 5 | 0.409 -> 0.417, 1.02 [1.01,1.03], 1.03 | 0.379 -> 0.390, 1.03 [1.03,1.03], 1.03 | 0.369 -> 0.381, 1.03 [1.03,1.04], 1.02 | 0.361 -> 0.375, 1.04 [1.04,1.04], 1.01 |
uniform_sectors (uniform shots over active states): 1.03-1.14 in every cell, every replicate > 1 (min 1.023).
=> On Fe2S2 at pi/4 the psi_0 reference is NOT better than the fixed reference: it is 3-9 % worse in error at 1e5-1e7 in all 3 replicates (R = 3 and 5), with 1-3 % more determinants. Both sit on the pi/4 floor (0.36-0.45 mHa). No fixed-reference arm exists at pi/5, so whether this ordering survives off pi/4 is not measured.

### N2 (10e,10o), no seniority cap, ONE replicate of the fixed arm (per-geometry values), exact PT: fixed -> psi_0 (mHa), ratio
| geom | R | 1e5 | 1e6 | 1e7 |
| 1.10 A | 3 | 0.641 -> 0.641, 1.00 | 0.186 -> 0.158, 0.85 | 0.077 -> 0.043, 0.55 |
| 1.10 A | 5 | 0.558 -> 0.375, 0.67 | 0.136 -> 0.138, 1.02 | 0.072 -> 0.039, 0.54 |
| 1.50 A | 3 | 1.359 -> 1.041, 0.77 | 0.410 -> 0.324, 0.79 | 0.268 -> 0.116, 0.43 |
| 1.50 A | 5 | 1.193 -> 0.838, 0.70 | 0.374 -> 0.283, 0.76 | 0.258 -> 0.076, 0.30 |
| 2.50 A | 3 | 0.938 -> 1.024, 1.09 | 0.552 -> 0.437, 0.79 | 0.233 -> 0.280, 1.20 |
| 2.50 A | 5 | 0.861 -> 0.969, 1.13 | 0.569 -> 0.487, 0.86 | 0.235 -> 0.231, 0.98 |
dim ratio psi_0/fixed: 1.10 A 1.06-1.37; 1.50 A 1.05-1.15; 2.50 A 0.93-1.02.
(2.50 A replicate spread of the psi_0 arm at 1e7 is 0.278-0.330 mHa at R = 3 and 0.146-0.252 at R = 5, so the 2.50 A ratios are inside one-replicate noise.) uniform_sectors at 2.50 A 1e7: 1.21 (R = 3), 1.29 (R = 5) = psi_0 worse; at 1.50 A 1e5: 1.35 / 1.86 worse, 1e6-1e7: 0.44-0.56 better.

### N2 (10e,14o) window 0-13, no seniority cap, ONE replicate of the fixed arm, exact PT: fixed -> psi_0 (mHa), ratio; dim ratio
| geom | R | 1e5 | 1e6 | 1e7 | 1e8 |
| 1.10 A | 3 | 2.329 -> 2.230, 0.96 | 1.089 -> 0.981, 0.90 | 0.550 -> 0.479, 0.87 | 0.370 -> 0.233, 0.63 |
| 1.10 A | 5 | 2.224 -> 2.128, 0.96 | 0.957 -> 0.950, 0.99 | 0.470 -> 0.393, 0.84 | 0.340 -> 0.154, 0.45 |
| 1.50 A | 3 | 4.243 -> 4.883, 1.15 | 1.896 -> 1.830, 0.97 | 1.137 -> 0.908, 0.80 | 0.870 -> 0.449, 0.52 |
| 1.50 A | 5 | 3.830 -> 4.313, 1.13 | 1.642 -> 1.702, 1.04 | 0.988 -> 0.711, 0.72 | 0.807 -> 0.342, 0.42 |
| 2.50 A | 3 | 10.163 -> 8.338, 0.82 | 6.322 -> 5.222, 0.83 | 3.464 -> 3.605, 1.04 | 2.793 -> 1.888, 0.68 |
| 2.50 A | 5 | 9.629 -> 7.246, 0.75 | 5.559 -> 4.622, 0.83 | 3.236 -> 2.906, 0.90 | 2.477 -> 1.199, 0.48 |
dim ratio psi_0/fixed: 1.03-1.31 (psi_0 sets larger in every exact-PT cell; e.g. 1.50 A R = 5 1e8: 252,859 -> 284,048 determinants).
uniform_sectors, R = 3 (1e5/1e6/1e7/1e8): 1.10 A 1.01/1.03/1.09/0.68; 1.50 A 1.20/1.03/1.22/0.64; 2.50 A 0.36/0.78/0.92/0.88.
=> At 14o the psi_0 reference wins clearly at 1e8 at all three geometries with exact PT (x0.42-0.68), at 1e7 at 1.10 / 1.50 A (x0.72-0.87), and is unresolved or worse at 1e5-1e6 at 1.50 A (1.15 / 0.97 at R = 3) and at 2.50 A 1e7 R = 3 (1.04). With uniform shots it loses at 1.10 / 1.50 A up to 1e7 and wins at 1e8.
- Cross-check with DOC psi0 §7.3 (2026-10-20, seniority-capped root): 1.10 A 1e6 1.089 -> 0.981, 1e7 0.550 -> 0.479; 1.50 A 1e7 1.136 -> 0.908; 2.50 A 1e7 3.477 -> 3.662. The no-seniority-cap root gives 1.089 -> 0.981, 0.550 -> 0.479, 1.137 -> 0.908, 3.464 -> 3.605: same to 3 digits at 1.10 / 1.50 A, within 2 % at 2.50 A. CONSISTENT.
- No matched-dimension comparison exists (psi_0 sets are larger in most cells); DOC psi0 §7.3 says the same.
