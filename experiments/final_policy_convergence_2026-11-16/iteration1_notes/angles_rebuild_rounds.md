# Verifier notes: angle cap (pi/4 vs pi/5), angle reference, admitted-only rebuild, rounds

Started 2026-11-16. Independent verifier; read-only on MAIN / CHEAP / PROPOSALS.
Helper scripts: `angles_rebuild_rounds/` next to this file.

Conventions: error = (E_after - E_ref) in mHa, E_after = `rotation_info.E_after` of the
post-processing jsonl record (after the 20-iteration orbital rotation). Ratios are always
named numerator / denominator. "raw" = read from the run's own jsonl / csv; "derived" = read
from results/*/raw/*.csv.

## Status log (appended as results arrive)

### Inventory of raw post-processing records (script inventory.py; all RAW)
- Fe2S2 cap study (FE_CAP): 90 records = 3 caps (fifth_pi, sixth_pi, third_pi) x 3 replicates x R in {3,5} x shots 1e3..1e7; all written 2026-11-11 15-16h. Seeds per replicate 2689948329 / 645016387 / 3034352549.
- Fe2S2 pi/4 partner (end-to-end root, psi_0 arm, donors round_candidates): 30 records, but a PATCHWORK of dates: 1e5-1e7 shots from 2026-10-21 (rep 1, R=3), 2026-10-22 (rep 1, R=5), 2026-10-24 (reps 2,3); 1e4 shots from 2026-10-25; 1e3 shots from 2026-11-11 13h. Same seeds per replicate as the cap study. Config has NO key en_csf_angle_cap_magnitude (absent), en_csf_angle_cap = every_angle.
- Fe2S2 fixed-reference arm (pi/4): 24 records; 1e5-1e7 from 10-21/22/24, 1e4 from 10-25; NO 1e3 record. en_csf_angle_donor_source = None.
- N2 cap study (N2_CAP): 216 records = 3 geometries x 3 caps x 3 reps x R {3,5} x shots 1e4..1e7; written 2026-11-11 16h.
- N2 pi/4 partner (no-seniority-cap root, psi_0 arm): 72 records, all 2026-10-31 02h; same seeds per (geometry, replicate) as the cap study.
- N2 fixed-reference arm: 18 records (replicate 1 only, 1e5..1e7, R 3 and 5), 2026-10-31 03h.

### Pairing audit pi/4 vs pi/5 (scripts cfgdiff.py, manifest.py; RAW config blocks + sweep_manifest.jsonl)
- Seeds: identical per replicate (and per geometry for N2) in every pi/4 / pi/5 pair (30 Fe2S2 pairs, 72 N2 pairs).
- Config fields that differ, Fe2S2 (30 pairs): en_csf_angle_cap_magnitude (absent at pi/4, 'fifth_pi' at pi/5; 30/30), cache_dir (30/30), read_from (sample file; 30/30), flat_sampling_within_each_state (absent at pi/4 vs False; 24/30 - the six 1e3-shot pi/4 records have it), export_subspace_ground_states (12/30: absent or False at pi/4 vs True at pi/5), input_molecule (3/30: replicate 1, R = 3, 1e5-1e7 were run from the worktree seniority-sqd-psi0-angles; same file name).
- Config fields that differ, N2 (72 pairs): en_csf_angle_cap_magnitude (absent vs fifth_pi), cache_dir, read_from, flat_sampling_within_each_state (absent vs False). Nothing else.
- CODE COMMIT IS NOT THE SAME (sweep_manifest git_commit of the sampling stage):
  - Fe2S2 pi/5: 21414fd5 (2026-11-11 20h UTC). The cap-magnitude option was only committed in ee3f0f52 on 11-12, so the tree was dirty at run time.
  - Fe2S2 pi/4: 5a9e7f66 (10-21; rep 1, R=3, 1e5-1e7), 089967b9 (10-22; rep 1, R=5, 1e5-1e7), 332f496b (10-24; reps 2-3, 1e5-1e7), 39be7b9e (10-25; all 1e4), 21414fd5 (11-11 18h UTC; all 1e3). FIVE code states inside the pi/4 "curve".
  - N2 pi/5: 21414fd5 (11-11). N2 pi/4: ba3a2037 (10-31).
  => only the Fe2S2 1e3-shot pairs share a HEAD commit; every cell that shows a gain compares code 2-3 weeks apart. No pi/4 control was rerun with the 11-11 code at >= 1e4 shots in these folders.

### A1 (Fe2S2 pi/5 vs pi/4) - RAW jsonl, all 60 cells (script a1.py, output a1_out.txt)
error after rotation, mHa; ratio = error(pi/5) / error(pi/4), seed-paired; GM = geometric mean of 3
| R | shots | err pi/4 r1 r2 r3 (mHa) | err pi/5 r1 r2 r3 (mHa) | ratio r1 r2 r3 | GM ratio | median ratio | pi/4 self max/min | GM err pi/4 -> pi/5 (mHa) | GM dets pi/5 / pi/4 |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 1e3 | 0.6731 0.6425 0.6479 | 0.5784 0.7239 0.5853 | 0.859 1.127 0.903 | 0.956 | 0.903 | 1.048 | 0.6544 -> 0.6258 | 0.967 |
| 3 | 1e4 | 0.5396 0.5415 0.5302 | 0.3729 0.3731 0.3900 | 0.691 0.689 0.735 | 0.705 | 0.691 | 1.021 | 0.5371 -> 0.3786 | 1.057 |
| 3 | 1e5 | 0.4262 0.4019 0.4004 | 0.2424 0.2156 0.2202 | 0.569 0.536 0.550 | 0.552 | 0.550 | 1.065 | 0.4093 -> 0.2258 | 1.114 |
| 3 | 1e6 | 0.4523 0.4509 0.4534 | 0.2064 0.2122 0.2071 | 0.456 0.471 0.457 | 0.461 | 0.457 | 1.005 | 0.4522 -> 0.2086 | 1.134 |
| 3 | 1e7 | 0.4482 0.4529 0.4483 | 0.2029 0.2029 0.2034 | 0.453 0.448 0.454 | 0.451 | 0.453 | 1.010 | 0.4498 -> 0.2031 | 1.144 |
| 5 | 1e3 | 0.5329 0.4945 0.5062 | 0.5617 0.4617 0.4541 | 1.054 0.934 0.897 | 0.959 | 0.934 | 1.078 | 0.5109 -> 0.4902 | 0.961 |
| 5 | 1e4 | 0.4122 0.4184 0.4200 | 0.1448 0.1427 0.1584 | 0.351 0.341 0.377 | 0.356 | 0.351 | 1.019 | 0.4168 -> 0.1485 | 1.138 |
| 5 | 1e5 | 0.3906 0.3878 0.3901 | 0.1020 0.1009 0.0978 | 0.261 0.260 0.251 | 0.257 | 0.260 | 1.007 | 0.3895 -> 0.1002 | 1.167 |
| 5 | 1e6 | 0.3825 0.3815 0.3797 | 0.0966 0.0971 0.0952 | 0.253 0.255 0.251 | 0.253 | 0.253 | 1.007 | 0.3812 -> 0.0963 | 1.147 |
| 5 | 1e7 | 0.3755 0.3749 0.3749 | 0.0950 0.0950 0.0955 | 0.253 0.253 0.255 | 0.254 | 0.253 | 1.002 | 0.3751 -> 0.0951 | 1.134 |
VERDICT A1: REPRODUCED (claimed 0.96/0.70/0.55/0.46/0.45 and 0.96/0.36/0.26/0.25/0.25; 0.450 -> 0.203 and 0.375 -> 0.095 mHa; dets ratio 1.11-1.17 from 1e5: recomputed 1.114/1.134/1.144 at R=3, 1.167/1.147/1.134 at R=5).
Replacement rule (X = pi/5, reference = pi/4): (i) median > 1.05? no cell (largest median 0.934). (ii) median > pi/4 self max/min? no cell. pi/5 is not worse anywhere on Fe2S2; at 1e3 shots single replicates are worse (R=3 rep 2: 1.127; R=5 rep 1: 1.054).
Notes: every rotation stopped at n_macro = 20 with converged = False (all 60 records). pi/4 at R = 3 is NOT monotonic in shots: 0.409 mHa at 1e5 -> 0.452 at 1e6 -> 0.450 at 1e7 (error rises 10 % from 1e5 to 1e6, all three replicates), so the 1e6/1e7 ratios are helped by pi/4 getting worse.
Before the rotation (E_before) the GM ratios pi/5 / pi/4 are R=3: 1.067 / 0.760 / 0.509 / 0.459 / 0.451; R=5: 1.058 / 0.364 / 0.262 / 0.258 / 0.259 -> at 1e3 shots pi/5 is WORSE before rotation (1.06-1.07) and the rotation hides it.

### A3 (plateau) - RAW, same records
GM error (mHa) at 1e6 -> 1e7 shots: pi/5 R=3 0.2086 -> 0.2031; R=5 0.0963 -> 0.0951 (claimed 0.209 -> 0.203, 0.096 -> 0.095: REPRODUCED).
Plateau at 1e7 (GM of 3, mHa): R=3 pi/6 0.2029, pi/5 0.2031, pi/3 0.2029; R=5 pi/6 0.0940, pi/5 0.0951, pi/3 0.0944. Per replicate at 1e7: pi/6 and pi/3 give the SAME energy in all three seeds to 4 digits (0.2029 / 0.0940 / 0.0944), pi/5 0.2029 0.2029 0.2034 / 0.0950 0.0950 0.0955. GM dets at 1e7: R=3 14992 / 14990 / 14969 (pi/6, pi/5, pi/3); R=5 18736 / 18636 / 18702.
Attack: the plateau is seed-independent and R-dependent (0.203 at R=3, 0.095 at R=5), i.e. it is the saturated determinant set of the labels admitted in R rounds, not a cap-specific floor; "same at the three caps" holds to 0.1 % at R=3 and 1.2 % at R=5 (pi/5 is the highest of the three at R=5).

### A2 (N2 (10e,10o) caps vs pi/4) - RAW jsonl, all 288 records (script a2.py, full table a2_out.txt)
ratio = error(cap) / error(pi/4), seed-paired, error after rotation, mHa. GM = geometric mean of 3 replicates.
- pi/5 / pi/4 at 2.50 A, R = 3: GM 0.908 / 0.908 / 0.833 / 0.779 at 1e4 / 1e5 / 1e6 / 1e7 shots (claimed 0.91 / 0.91 / 0.83 / 0.78: REPRODUCED). Per replicate: 1e4 0.907 0.924 0.893; 1e5 0.895 0.886 0.945; 1e6 0.981 0.741 0.795; 1e7 0.862 0.816 0.671. GM error 1.6067 -> 1.4585, 1.0251 -> 0.9309, 0.5599 -> 0.4663, 0.2952 -> 0.2298 mHa.
- pi/5 / pi/4 at 2.50 A, R = 5 (not in the claim): GM 0.838 / 0.867 / 0.822 / 0.927; at 1e7 the median is 0.976 and replicate 2 is 1.136 (pi/5 worse) while the pi/4 seeds spread by 1.73x.
- pi/5 / pi/4 at 1.10 A, 8 cells: GM R=3 1.001 / 0.990 / 1.024 / 0.994; R=5 0.994 / 0.990 / 0.960 / 0.997 (claimed "within 0.96-1.02": REPRODUCED; single replicates span 0.927-1.157).
- pi/5 / pi/4 at 1.50 A (not in the claim): GM R=3 0.837 / 0.916 / 1.010 / 0.917; R=5 1.034 / 0.839 / 1.006 / 1.026 (0.837 is one replicate at 0.578).
- pi/3 / pi/4 at 2.50 A, 8 cells: GM R=3 1.154 / 1.270 / 1.205 / 1.099; R=5 2.312 / 1.305 / 1.319 / 1.362 (claimed 1.10-2.31: REPRODUCED). The failed cell: R=5, 1e4 shots, replicate 3 (seed 2344553581): error 16.1429 mHa, 2829 determinants against 3928 / 3921 in the other two replicates (claimed 16.1: REPRODUCED). The GM 2.31 is that one cell; the MEDIAN ratio of the cell is 1.076.
- Two verdicts for "pi/3 worse than pi/4 at 2.50 A": (i) median > 1.05: 8/8 cells worse (medians 1.161 1.278 1.150 1.165 | 1.076 1.313 1.477 1.125). (ii) median > largest pi/4 seed-to-seed ratio of the cell: 5/8 worse; NOT resolved from seed noise at R=3 1e6 (1.150 vs 1.547), R=3 1e7 (1.165 vs 1.187), R=5 1e7 (1.125 vs 1.729). Single replicates where pi/3 is better: R=3 1e7 rep 3 (0.882), R=5 1e7 rep 3 (0.994).
- Two verdicts for "pi/5 worse than pi/4" on N2: (i) 0/24 cells; (ii) 0/24 cells. For pi/6: (i) 1/24 (1.10 A, R=3, 1e7: median 1.064), (ii) 0/24.
- pi/6 / pi/4 at 2.50 A (not claimed; larger gain than pi/5): R=3 0.817 / 0.843 / 0.910 / 0.845; R=5 0.759 / 0.758 / 0.842 / 0.924.
- Rotation flags over the 288 N2 records: 270 stopped at 20 macro-iterations unconverged, 18 converged.
VERDICT A2: REPRODUCED. Attack: (a) commits differ (pi/4 ba3a2037 on 10-31, caps 21414fd5+uncommitted on 11-11) and no pi/4 control was rerun; (b) the 1.10 A cells agreeing to 0.96-1.02 with the same seeds is indirect evidence that the code drift alone moves errors by < ~4 % there, since few angles are clipped at 1.10 A; (c) at 2.50 A the gain at 1e6-1e7 is inside the pi/4 seed spread (1.19-1.73x) - only the 1e4-1e5 cells (seed spread 1.03-1.07x) resolve it; (d) "pi/3 worse in all 8" is a GM statement; by the seed-noise rule 3 of 8 are unresolved.

### Derived-vs-raw cross-check (script xcheck.py)
All 408 "pp / en" rows of the four derived CSVs (results/{fe2s2,n2}/angle_cap_magnitudes/raw/*.csv) match the raw jsonl line they name in E_after, E_before, determinants, seed, shots, rounds (0 mismatches); E_ref matches the task's values to 1e-14 Ha. My verdicts use the raw jsonl throughout; the CSVs were only used to confirm the record paths.

### A6 (rounds at pi/5: R = 5 vs R = 3, equal shots) - RAW jsonl (script a6.py, output a6_out.txt)
ratio = error(R=5) / error(R=3), seed-paired, after rotation; GM of 3; dets = determinants R=5 / R=3 (GM)
| system | 1e4 | 1e5 | 1e6 | 1e7 | dets R5/R3 (GM) 1e4..1e7 |
|---|---|---|---|---|---|
| Fe2S2 | 0.392 | 0.444 | 0.462 | 0.469 | 1.539 / 1.350 / 1.264 / 1.243 |
| N2 1.10 A | 0.909 | 0.808 | 0.866 | 0.866 | 1.078 / 1.090 / 1.034 / 1.043 |
| N2 1.50 A | 1.030 | 0.779 | 0.837 | 0.667 | 1.073 / 1.048 / 1.045 / 1.053 |
| N2 2.50 A | 0.882 | 0.923 | 0.865 | 0.823 | 1.405 / 1.123 / 1.103 / 1.102 |
(Fe2S2 at 1e3 shots, not claimed: GM 0.783, dets 1.520.) All claimed numbers REPRODUCED.
"R = 5 has more determinants than R = 3 in every 10-orbital cell": true for the GM of every cell (smallest GM 1.034, N2 1.10 A 1e6), but NOT for every replicate: N2 1.10 A, 1e4 shots, replicate 1 has 2068 (R=5) < 2095 (R=3) determinants (ratio 0.987).
Replacement rule (X = R=5, reference = R=3): (i) median > 1.05: 0/17 cells; (ii) median > R=3 self max/min: 0/17. Single replicates where R=5 is worse: N2 1.50 A 1e4 rep 1 (2.077: 4.571 vs 2.201 mHa), N2 1.10 A 1e5 rep 2 (1.164), N2 1.10 A 1e6 rep 2 (1.047). The 1.50 A / 1e4 GM of 1.030 is that one replicate (median 0.872).
Per-replicate ratios: Fe2S2 1e4 0.388 0.382 0.406; 1e5 0.421 0.468 0.444; 1e6 0.468 0.458 0.460; 1e7 0.468 0.468 0.469. N2 1.10: 0.907 0.895 0.924 | 0.613 1.164 0.740 | 0.770 1.047 0.805 | 0.874 0.817 0.910. N2 1.50: 2.077 0.872 0.603 | 0.840 0.756 0.744 | 0.907 0.876 0.737 | 0.624 0.751 0.632. N2 2.50: 0.921 0.825 0.903 | 0.942 0.904 0.923 | 0.982 0.899 0.732 | 0.931 0.730 0.819.
Context, same ratio at pi/4 (GM): Fe2S2 0.776 / 0.952 / 0.843 / 0.834 at 1e4..1e7 - so the large R5/R3 gain on Fe2S2 (0.39-0.47) EXISTS ONLY AT pi/5; at pi/4 it is 0.78-0.95. N2 at pi/4: 1.10 A 0.915 / 0.808 / 0.923 / 0.864; 1.50 A 0.833 / 0.850 / 0.840 / 0.596; 2.50 A 0.956 / 0.967 / 0.876 / 0.691.

ATTACK A6 - equal determinants (log-log interpolation of the R=5 curve of the same replicate at the R=3 determinant count; ratio = error R=5 (interpolated) / error R=3; GM over replicates with overlap):
| system | R=3 point 1e4 | 1e5 | 1e6 | 1e7 |
|---|---|---|---|---|
| Fe2S2 | 0.961 | 0.983 | 0.900 | 0.884 |
| N2 1.10 A | 0.883 (1 replicate; 2 outside) | 0.957 | 0.947 | 1.055 |
| N2 1.50 A | no overlap | 0.874 | 0.972 | 0.855 |
| N2 2.50 A | no overlap | 1.111 | 1.106 | 1.197 |
=> at equal determinants the R=5 advantage on Fe2S2 shrinks from 0.39-0.47 to 0.88-0.98, and at N2 2.50 A it REVERSES (R=5 is 1.11-1.20x worse at the same determinant count; replicates 1.152 1.094 1.088 | 1.350 1.104 0.907 | 1.384 1.199 1.035). Caveats: Fe2S2 R=3 points (10.5k-15.0k determinants) all fall on ONE segment of the R=5 curve (between its 1e3 point at ~9.3k and its 1e4 point at ~16.4k determinants), so the Fe2S2 equal-determinant numbers rest on a 2-point interpolation. R=3 saturates at ~14,990 determinants (Fe2S2, 1e7) and R=5 at ~18,640: above 15k determinants there is no R=3 record to compare with.

ATTACK A1/A3 - equal determinants, pi/5 vs pi/4 (interpolate the pi/4 curve of the same replicate and same R at the pi/5 determinant count; ratio = error pi/5 / error pi/4 (interpolated)):
- Fe2S2 R=3: overlap ONLY for the pi/5 1e4-shot point (10.5k-10.8k determinants): 0.741 0.752 0.802, GM 0.764 (equal shots: 0.705). The pi/5 points at 1e5-1e7 shots (13.25k-14.99k determinants) lie ABOVE the largest pi/4 R=3 space (13.07k-13.13k at 1e7): no overlap; pi/4 R=3 never gets there.
- Fe2S2 R=5: overlap only at the pi/5 1e4 point for 2 replicates (16.3k-16.5k determinants): 0.381 0.419 (equal shots 0.356). pi/5 at 1e5-1e7 has 18.2k-18.6k determinants, pi/4 R=5 stops at 16.36k-16.49k: no overlap.
- Fe2S2 pi/5 R=3 against the pi/4 R=5 curve (the only pi/4 records with 13k-16k determinants): GM 0.780 / 0.524 / 0.507 / 0.503 for the pi/5 1e4 / 1e5 / 1e6 / 1e7 points -> the gain survives at equal determinants where a pi/4 record exists (pi/5 R=3 at ~15.0k determinants 0.203 mHa vs pi/4 R=5 ~0.40 mHa interpolated at the same count), but it is a cross-R comparison.
- N2 2.50 A R=3: 0.939 / 1.010 / 0.908 / 0.823 (2 replicates) at the pi/5 1e4..1e7 points (equal shots 0.908 / 0.908 / 0.833 / 0.779); R=5: 0.929 / 0.938 / 1.053 / no overlap (equal shots 0.838 / 0.867 / 0.822 / 0.927). At N2 2.50 A about half of the equal-shot gain is "more determinants"; at 1e5 (R=3) and 1e6 (R=5) the equal-determinant gain is gone.
- N2 1.50 A: equal-determinant ratios 0.931 / 1.151 / 1.025 (R=3), 1.149 / 1.054 / 1.095 / 1.013 (R=5): pi/5 is WORSE at equal determinants in 6 of 7 cells with overlap. N2 1.10 A: 1.029 / 1.024 / 1.078 (R=3), 1.035 / 1.027 / 1.002 / 0.962 (R=5).

### A5 (psi_0-referenced vs fixed-reference angles, pi/4) - RAW jsonl (script a5.py, output a5_out.txt)
ratio = error(psi_0 arm) / error(fixed arm), seed-paired, after rotation.
Fe2S2 (3 replicates; both arms of each pair were run in the SAME sweep, same date, same git_commit, same seed):
| R | shots | psi0 err r1 r2 r3 (mHa) | fixed err r1 r2 r3 (mHa) | ratio r1 r2 r3 | GM | median | fixed self max/min | dets psi0/fixed (GM) | GM ratio before rotation |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 1e4 | 0.5396 0.5415 0.5302 | 0.5302 0.5326 0.5556 | 1.018 1.017 0.954 | 0.996 | 1.017 | 1.048 | 1.011 | 0.994 |
| 3 | 1e5 | 0.4262 0.4019 0.4004 | 0.3897 0.3823 0.3994 | 1.094 1.051 1.003 | 1.049 | 1.051 | 1.045 | 1.032 | 1.021 |
| 3 | 1e6 | 0.4523 0.4509 0.4534 | 0.4205 0.4325 0.4004 | 1.075 1.043 1.132 | 1.083 | 1.075 | 1.080 | 1.034 | 1.013 |
| 3 | 1e7 | 0.4482 0.4529 0.4483 | 0.4296 0.4058 0.4012 | 1.043 1.116 1.117 | 1.092 | 1.116 | 1.071 | 1.030 | 1.015 |
| 5 | 1e4 | 0.4122 0.4184 0.4200 | 0.4096 0.4064 0.4101 | 1.006 1.029 1.024 | 1.020 | 1.024 | 1.009 | 1.030 | 1.019 |
| 5 | 1e5 | 0.3906 0.3878 0.3901 | 0.3802 0.3777 0.3783 | 1.027 1.027 1.031 | 1.028 | 1.027 | 1.007 | 1.033 | 1.027 |
| 5 | 1e6 | 0.3825 0.3815 0.3797 | 0.3683 0.3700 0.3684 | 1.038 1.031 1.031 | 1.033 | 1.031 | 1.005 | 1.022 | 1.033 |
| 5 | 1e7 | 0.3755 0.3749 0.3749 | 0.3617 0.3598 0.3614 | 1.038 1.042 1.038 | 1.039 | 1.038 | 1.005 | 1.012 | 1.039 |
Claimed 1.05 / 1.08 / 1.09 (R=3) and 1.03 / 1.03 / 1.04 (R=5) at 1e5 / 1e6 / 1e7: REPRODUCED. "Every replicate above 1 at 1e5-1e7": true (smallest 1.003, R=3 1e5 rep 3). At 1e4 (not claimed) R=3 is 0.996 with rep 3 at 0.954. No fixed-arm record exists at 1e3 shots.
Two verdicts (X = psi_0, reference = fixed): (i) median > 1.05: worse at R=3 1e5 (1.051, marginal), 1e6 (1.075), 1e7 (1.116); NOT worse at R=3 1e4 and at all four R=5 cells (1.024-1.038). (ii) median > fixed seed-to-seed max/min: worse at R=3 1e5 (1.051 vs 1.045, marginal), R=3 1e7 (1.116 vs 1.071) and all four R=5 cells (1.024-1.038 vs 1.005-1.009); NOT worse at R=3 1e4 and R=3 1e6 (1.075 vs 1.080). The two rules disagree in 5 of 8 cells: at R=5 the effect is small (3-4 %) but ~5x the fixed arm's seed spread.
The psi_0 arm has 1-3 % MORE determinants and still a higher error, so this is not a determinant-count effect. The gap is partly made by the rotation at R=3 (before-rotation GM ratio 1.01-1.02 against 1.05-1.09 after) but not at R=5 (1.03-1.04 both).
N2 (10e,10o), ONE replicate of the fixed arm (replicate 1), ratio error psi_0 / error fixed, R=3: 1.10 A 1.000 / 0.852 / 0.551; 1.50 A 0.766 / 0.789 / 0.434; 2.50 A 1.092 / 0.792 / 1.204 at 1e5 / 1e6 / 1e7 (claimed 1.00/0.85/0.55, 0.77/0.79/0.43, 1.09/0.79/1.20: REPRODUCED). R=5 (not claimed): 1.10 A 0.672 / 1.019 / 0.538; 1.50 A 0.702 / 0.755 / 0.295; 2.50 A 1.126 / 0.855 / 0.983.
N2 verdict (i) per cell (single replicate): psi_0 worse (> 1.05) at 2.50 A R=3 1e5 (1.092), 2.50 A R=3 1e7 (1.204), 2.50 A R=5 1e5 (1.126); not worse in the other 15 cells. Verdict (ii): UNRESOLVED everywhere (one fixed replicate). For scale, the psi_0 arm's own seed-to-seed max/min in the 2.50 A cells is 1.03 (R=3 1e5), 1.19 (R=3 1e7), 1.06 (R=5 1e5): the 1e7 "1.20" is the size of the seed spread; the two 1e5 values are 2-3x the psi_0 seed spread.
"No fixed-reference record at a cap other than pi/4": in the four roots named in the task, 336 (Fe2S2) + 216 (N2) fixed_reference records, ALL without en_csf_angle_cap_magnitude (= the then hard-coded pi/4); the cap-study roots contain only previous_round_psi0 records (plus warm-ups). Wider scan of MAIN/experiments: see below.
Config fields differing between the arms (24 Fe2S2 + 18 N2 pairs): en_csf_angle_reference (previous_round_psi0 vs fixed_reference), en_csf_angle_donor_source (round_candidates vs absent), read_from. Nothing else.

### A7 (admitted-only vs every-candidate rebuild, N2 (10e,14o) window 0-13) - RAW round_summary_*.csv, round_history_*.csv and final jsonl (scripts a7.py, a7b.py; output a7_out.txt)
Records: MAIN/experiments/N2_14o_sweep_psi0_angles_spin_targeted/..._angleref_previous_round_psi0_capped_donors_round_candidates ("cand") and ..._donors_round_admitted_candidates ("adm"). 18 cells = 3 geometries x 3 budgets (1e5, 1e6, 1e7 shots) x 2 shot-allocation methods (en = exact PT without amplitude access; uniform_sectors = uniform shots over active states), R = 3, ONE seed per geometry reused for all budgets and both methods (2213607565 / 235887696 / 2098030577). Only config difference between arms: en_csf_angle_donor_source (+ read_from). Both run 2026-10-20 at git_commit 8e2c3446 with dirty = True (cand 07h UTC, adm 09-10h UTC), sharing one ucsf cache directory.
- Admitted labels: n_admitted per round identical in 18/18 cells (e.g. 2.50 A en 1e7: 1 / 223 / 1132 in both). Stronger check from round_history: the SETS of active labels are identical in rounds 1-3 in 18/18 cells, and the round-3 shot allocations are identical (L1 difference 0.0000 of the round's shots). REPRODUCED.
- Round-3 E_0, adm - cand, microhartree: 1.10 A en +0.00 / +0.01 / +0.00; 1.10 A uniform +0.00 / +0.01 / -0.02; 1.50 A en +0.00 / -0.10 / -0.00; 1.50 A uniform +0.09 / +0.18 / -1.09; 2.50 A en -0.02 / -50.72 / +0.00; 2.50 A uniform -0.00 / +0.34 / -38.18 (1e5 / 1e6 / 1e7). 16 cells within 1.09 microhartree; two cells at 2.50 A at -50.7 (en, 1e6) and -38.2 (uniform, 1e7), admitted-only lower. REPRODUCED.
- FINAL energies after the rotation (rotation_info.E_after, Ha; d = adm - cand, microhartree; determinants cand/adm):
  | cell | E_after cand (Ha) | E_after adm (Ha) | d (microHa) | determinants cand / adm |
  |---|---|---|---|---|
  | 1.10 en 1e5 | -109.112505816 | -109.112505816 | +0.00 | 30973 / 30973 |
  | 1.10 en 1e6 | -109.113755144 | -109.113755135 | +0.01 | 59495 / 59487 |
  | 1.10 en 1e7 | -109.114257146 | -109.114257146 | +0.00 | 105465 / 105465 |
  | 1.10 uniform 1e5 | -109.112202524 | -109.112202524 | +0.00 | 41297 / 41297 |
  | 1.10 uniform 1e6 | -109.113475080 | -109.113475072 | +0.01 | 70464 / 70522 |
  | 1.10 uniform 1e7 | -109.114101929 | -109.114101957 | -0.03 | 127935 / 127865 |
  | 1.50 en 1e5 | -108.987325572 | -108.987325553 | +0.02 | 41091 / 41091 |
  | 1.50 en 1e6 | -108.990377642 | -108.990377722 | -0.08 | 82860 / 82860 |
  | 1.50 en 1e7 | -108.991303184 | -108.991303200 | -0.02 | 146589 / 146603 |
  | 1.50 uniform 1e5 | -108.985547991 | -108.985547975 | +0.02 | 65926 / 66028 |
  | 1.50 uniform 1e6 | -108.989597294 | -108.989597253 | +0.04 | 115109 / 115323 |
  | 1.50 uniform 1e7 | -108.990786284 | -108.990786809 | -0.52 | 188014 / 187994 |
  | 2.50 en 1e5 | -108.812164201 | -108.812164223 | -0.02 | 48293 / 48339 |
  | 2.50 en 1e6 | -108.815285070 | -108.815332757 | -47.69 | 97837 / 97861 |
  | 2.50 en 1e7 | -108.816861860 | -108.816861860 | +0.00 | 154929 / 154929 |
  | 2.50 uniform 1e5 | -108.811509857 | -108.811509857 | -0.00 | 86504 / 86544 |
  | 2.50 uniform 1e6 | -108.815018770 | -108.815018334 | +0.44 | 136827 / 136689 |
  | 2.50 uniform 1e7 | -108.816071427 | -108.816081627 | -10.20 | 199577 / 199543 |
  All 36 rotations stopped at 20 macro-iterations unconverged. With E_ref from a DERIVED table (results/n2_14o/window0-13_end_to_end/raw: -108.82052344375998 Ha at 2.50 A) the two outliers are errors of 5.238 vs 5.191 mHa (adm / cand = 0.991) and 4.452 vs 4.442 mHa (0.998): <= 1 % of the error.
- Rebuild cost (round_summary rebuild_seconds_total, rounds 2+3): cand 179-221 s vs adm 79-126 s per cell (adm / cand 0.42-0.57); states rebuilt in round 3: cand 1233-1401 vs adm 619-911.
VERDICT A7: REPRODUCED. Attacks:
  (a) NOT the current cap rule: the recorded reference value is the legacy "previous_round_psi0_capped" = cap rule "rebuilt_angles" (rebuilt angles capped at pi/4, round 1 only psi_ref's own rows; en_csf_angle_options.LEGACY_EN_CSF_ANGLE_REFERENCES), code of 2026-10-20 before the every-angle cap, before the arctan switch (10-21) and before the cap-magnitude option. No admitted-only record exists at the every-angle rule, at pi/5, at 10 orbitals, on Fe2S2 or at R = 5.
  (b) "18 cells" = 9 exact-PT-allocation cells + 9 uniform-allocation cells, 3 seeds in total; the 18 are not independent.
  (c) "Identical admitted labels" is close to true by construction: admission uses support_residual_norm, which the code documents as the one scorer that does not depend on the angles; it only depends on psi_0 of the previous round, and the round-2 E_0 already agrees to <= 0.06 microhartree. The test therefore says little about admission scorers that do depend on the angles (two_state_energy_lowering), where admitted-only rebuild is not even allowed by the option validator.
  (d) The two outliers are both at 2.50 A, the geometry with the most capped angles (rebuild_capped in round 3: cand 1556-1659 vs adm 1101-1206); one replicate cannot say whether "admitted-only lower" is a direction or noise.

### A4 (number of clipped angles) - RAW [THETA] lines (script a4.py, a4b.py; output a4_out.txt)
[THETA] lines of logs/warmups and logs/r0_warmup_timing_2026-11-16 of the cheap-pair-orders study AND the stderr field of the cap study's own jsonl records (30 Fe2S2 + 24x3 N2 runs per cap) all agree:
- Fe2S2: direct=885 donor=2635 (3,520 angles, 0 discarded, ref_sen=10, ref_ndets=252); capped = 1,408 at pi/4 (40.0 %), 3,044 at pi/5 (86.5 %), 3,252 at pi/6 (92.4 %), 583 at pi/3 (16.6 %). REPRODUCED (3,044 / 3,520 = 86 %; 1,408 = 40 %).
- N2 10o 2.50 A: direct=58 donor=3256 (3,314 angles, 206 discarded); capped = 70 at pi/4, 178 at pi/5, 181 at pi/6, 6 at pi/3. REPRODUCED (178 vs 70). 1.50 A: 256 / 312 / 366 / 127 of 3,314; 1.10 A: 57 / 59 / 59 / 0 of 3,123 (pi/4 / pi/5 / pi/6 / pi/3).
VERDICT A4: REPRODUCED as a count. Attacks on what the count means:
  (a) These [THETA] counts are for the FIXED-reference build of every label (the cache warm-up; ref_sen=10 / 0), not for the states the psi_0 arm samples. In the psi_0 arm round 1 has ONE admitted state and no rebuild; every later state is rebuilt from psi_0 and its own counts are in round_summary (rebuild_capped / (rebuild_direct + rebuild_donor)). Fe2S2 replicate 1, 1e7 shots, R=5, rounds 2 / 3 / 4 / 5: pi/4 560/885 (63 %), 2311/3371 (69 %), 2401/3144 (76 %), 2251/2960 (76 %); pi/5 660/885 (75 %), 2700/3371 (80 %), 2631/3132 (84 %), 2469/2943 (84 %); pi/6 78 / 83 / 86 / 86 %; pi/3 49 / 65 / 70 / 71 %. So in the states actually sampled the contrast is ~69-76 % (pi/4) against ~80-84 % (pi/5), not 40 % against 86 %.
  (b) The count does not order the gain: on Fe2S2 pi/3 clips FEWER angles than pi/4 (583 < 1,408 fixed-reference; 65-71 % < 69-76 % rebuilt) and gives the same error as pi/5 and pi/6 (0.2029 / 0.2031 / 0.2029 mHa at R=3, 1e7). Whatever makes pi/4 worse on Fe2S2 is specific to the value pi/4 (the code comment in en_csf_angle_options.py attributes it to exact cancellation at cos = sin, ledger O-36), not to how many angles are clipped. At N2 2.50 A the order IS monotonic in the cap (pi/3 worse, pi/5 and pi/6 better), and at N2 1.50 A pi/5 clips 56 more angles than pi/4 with no consistent gain (GM 0.84-1.03).
  (c) Admitted labels differ slightly between caps (Fe2S2 rep 1, 1e7: round 3 114 at pi/4 vs 117 at pi/5-pi/3; round 5 144 vs 147-148), so the +11-17 % determinants at pi/5 are mostly more determinants per label, with +2-3 % labels.

### CONTROL for the "different code commit" attack (scripts control.py, control2.py) - RAW jsonl
MAIN/experiments/cheap_pair_excitation_orders_2026-11-15/end_to_end/{fe2s2_10o,n2_10o}__{quarter_pi,fifth_pi}__global_energy_lowering are real reruns made 2026-11-15 from the CHEAP worktree (own sampled_sds / round files, no symlinks), R = 3 only, 5 replicates (replicates 1-3 use the same seeds as the claim's records; 4-5 are new seeds).
- Fe2S2 pi/4: 15 matched cells (3 reps x 5 budgets) are BIT-IDENTICAL (E_before, E_after, determinants, seed) to the claim's pi/4 records written 10-21 / 10-24 / 10-25 / 11-11 under four different commits. Fe2S2 pi/5: 15/15 bit-identical to the cap study. N2 pi/4: 36/36 bit-identical to the 10-31 records; N2 pi/5: 36/36 bit-identical to the cap study.
=> the commit mismatch is real but harmless at R = 3: one code state (2026-11-15) reproduces both sides of every R = 3 pair exactly. R = 5 has no such rerun (the pi/4 R = 5 records stay at commits 089967b9 / 332f496b / 39be7b9e / ba3a2037 against 21414fd5+dirty), so for R = 5 the pairing rests on the R = 3 evidence that the code path is unchanged.
- Two extra seeds (replicates 4, 5; same-code pi/4 and pi/5), ratio error pi/5 / error pi/4, R = 3:
  Fe2S2 1e3..1e7: rep 4 0.865 0.715 0.575 0.462 0.454; rep 5 0.966 0.680 0.476 0.456 0.453. Five-replicate GM 0.939 / 0.702 / 0.540 / 0.460 / 0.452 (claim, 3 reps: 0.96 / 0.70 / 0.55 / 0.46 / 0.45) -> A1 holds out of sample.
  N2 2.50 A 1e4..1e7: rep 4 0.905 0.906 0.829 0.940; rep 5 0.815 0.890 1.143 0.855. Five-replicate GM 0.888 / 0.904 / 0.886 / 0.824 (claim, 3 reps: 0.91 / 0.91 / 0.83 / 0.78): the 1e6 and 1e7 gains are smaller with five seeds, and replicate 5 at 1e6 has pi/5 WORSE (1.143).
  N2 1.10 A: five-replicate GM 1.001 / 0.993 / 1.002 / 0.949 (rep 5 at 1e7: 0.803). N2 1.50 A: 0.891 / 0.941 / 0.994 / 0.954.

### A5 confound: reference vs donor source vs cap (RAW round_summary, replicate 1, 1e7 shots, R = 5, pi/4)
- The validator (en_csf_angle_options.py) only allows a non-default donor source with a reference that rebuilds, so the two arms differ in THREE coupled things: reference state (psi_0 of the previous round vs fixed), donor pool (the round's rebuilt candidates vs "connected seniority sectors"), and rebuilding every admission round vs building once. No record in MAIN/experiments separates them at 10 orbitals (no psi_0 + connected_seniority_sectors record with spin targeting; fixed + round_candidates is refused by the validator).
- Fe2S2: the psi_0 arm uses almost NO donor angles: rebuild_direct / rebuild_donor = 885 / 0 (round 2), 3298 / 73 (round 3), 3144 / 0 (round 4), 2960 / 0 (round 5). The fixed arm's states come from the fixed-reference build with direct = 885, donor = 2,635 (75 % donor means). Round 2 is IDENTICAL in both arms (E_0 = -116.515729210267 Ha, 6,232 determinants, 53 admitted: psi_0 of round 1 is the seniority-10 reference itself); they diverge from round 3 (13,094 vs 12,630 determinants; E_0 -116.516720933 vs -116.516725971 Ha).
  => On Fe2S2 "psi_0 worse" cannot be the psi_0 arm's donor source (round_candidates supplies <= 2 % of its angles). But it is NOT a clean test of the reference either: what the fixed arm does differently for 75 % of its angles is donor averaging. The contrast is "direct psi_0 angles" against "mostly donor-mean angles inherited from connected seniority sectors".
  Second confound, the cap: the fraction of angles sitting exactly at pi/4 is 63-76 % in the psi_0 arm's rebuilt states against 40 % (1,408 / 3,520) in the fixed arm's states. Since pi/4 is the one cap value with the Fe2S2 penalty (A1/A3: pi/3, pi/5, pi/6 all give 0.45x / 0.25x of the pi/4 error), the 3-9 % deficit of the psi_0 arm at pi/4 may be a cap interaction and need not survive at another cap. No fixed-reference record at another cap exists to test this.
- N2 2.50 A: the psi_0 arm is 60-70 % donor angles (direct / donor = 1057 / 1553, 1000 / 1919, 783 / 1891, 803 / 1865 in rounds 2-5), so at N2 the donor source IS a material part of the arm difference, with one fixed-arm replicate.
- Wider scan (6,765 param_sweep_results*.jsonl under MAIN/experiments): every adaptive record with en_csf_angle_cap_magnitude in {fifth_pi, sixth_pi, third_pi} has en_csf_angle_reference = previous_round_psi0 and donor source round_candidates (Fe2S2 cap study 180, N2 cap study 432, cheap-pair-orders study 1,744); the only other non-pi/4 records are 65 non-adaptive cache warm-ups. CONFIRMED: no fixed-reference run at a cap other than pi/4.

### A5 addendum: before the orbital rotation (RAW rotation_info.E_before, Fe2S2, pi/4)
ratio error psi_0 / error fixed BEFORE rotation, GM of 3: R=3 0.994 / 1.021 / 1.013 / 1.015 at 1e4 / 1e5 / 1e6 / 1e7 (per replicate at 1e7: 1.013 1.016 1.016); R=5 1.019 / 1.027 / 1.033 / 1.039.
Energy lowering by the 20-iteration (unconverged) rotation at R=3: psi_0 arm 0.0122 0.0123 0.0115 mHa (1e6) and 0.0120 0.0060 0.0120 mHa (1e7); fixed arm 0.0372 0.0252 0.0586 mHa (1e6) and 0.0246 0.0458 0.0520 mHa (1e7).
=> At R = 3 about two thirds of the claimed 5-9 % deficit of the psi_0 arm is created by the rotation step (1-2 % before it), and the fixed arm's rotation gain varies 2x between seeds. At R = 5 the deficit is 3-4 % before and after. Before rotation verdicts: (i) > 1.05: no cell; (ii) > fixed seed spread: R=3 1e6 (1.013 vs 1.003), R=3 1e7 (1.016 vs 1.006), all four R=5 cells; not R=3 1e4 / 1e5.

## SUMMARY OF VERDICTS (2026-11-16)
| claim | verdict | decisive cells read RAW | strongest attack | changes conclusion? |
|---|---|---|---|---|
| A1 | reproduced | all 60 Fe2S2 jsonl records (pi/4 + pi/5), plus 50 rerun records | equal determinants: overlap only at the 1e4 points (0.76 at R=3, 0.40 at R=5, vs 0.70 / 0.36 at equal shots); above ~13.1k (R=3) / ~16.5k (R=5) determinants no pi/4 record exists | no |
| A2 | reproduced | all 288 N2 jsonl records, plus 120 rerun records | 2.50 A gain at 1e6-1e7 is inside the pi/4 seed spread and shrinks with five seeds (0.89 / 0.82); "pi/3 worse in all 8" fails the seed-noise rule in 3 cells; at equal determinants half of the 2.50 A gain goes | unresolved for the size at 1e6-1e7, no for the sign |
| A3 | reproduced | same Fe2S2 records (pi/5, pi/6, pi/3 at 1e6, 1e7) | the plateau is seed-independent and R-dependent: it is the saturated determinant set of the admitted labels, and pi/5 is 1.2 % above pi/6 at R=5 | no |
| A4 | reproduced (count) | [THETA] lines of warm-up logs and of the stderr of the cap study's own jsonl | the count is for fixed-reference states the psi_0 arm does not sample (rebuilt states: 69-76 % vs 80-84 %); pi/3 clips fewer than pi/4 and gains the same | yes for the reading "more clipping = gain"; no for the count |
| A5 | reproduced | all 24 + 24 Fe2S2 and 18 + 18 N2 jsonl records; round_summary for direct/donor counts | Fe2S2: two thirds of the R=3 deficit appears only after the unconverged rotation; arms also differ in donor averaging (0-2 % vs 75 % donor angles) and in the fraction of angles at exactly pi/4 (63-76 % vs 40 %); N2 has one fixed replicate | unresolved |
| A6 | reproduced; "more determinants in every cell" only as a 3-replicate GM | all 102 pi/5 jsonl records of both systems | at equal determinants the R=5 gain shrinks to 0.88-0.98 on Fe2S2 and reverses at N2 2.50 A (1.11-1.20); the 0.39-0.47 on Fe2S2 exists only at pi/5 (0.78-0.95 at pi/4) | yes for "R=5 is better per determinant"; no at equal shots |
| A7 | reproduced | 36 round_summary + 36 round_history csv + 36 jsonl records | legacy cap rule (rebuilt_angles, 2026-10-20 dirty tree), 3 seeds, half the cells with uniform allocation; identical labels follow from an admission score that does not depend on the angles | unresolved for the current cap rule / pi/5 / 10 orbitals |
