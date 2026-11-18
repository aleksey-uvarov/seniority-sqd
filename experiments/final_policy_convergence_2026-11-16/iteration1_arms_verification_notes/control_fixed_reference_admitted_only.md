# Independent verification: control + two one-knob arms (reference_rerun, admitted_only_rebuild, fixed_reference)

Verifier notes, 2026-11-17. All numbers recomputed from raw param_sweep_results*.jsonl records with my own scripts
(in the subfolder `control_fixed_reference_admitted_only/`). Nothing was written inside the checkouts.

Status: COMPLETE (all three claims checked; verdict summary at the end).


## 0. Records read (raw `param_sweep_results*_full_*.jsonl`, post-processing records: read_only true, status success)

- 374 records, no duplicates per (source, family, group, replicate, shots, R), no null E_after / determinant count.
- stored reference reps 1-3: 72 (N2) + 30 (Fe2S2); reference reps 4-5 (R = 3 only): 24 + 10; reference_rerun rep 1: 24 + 10;
  admitted_only_rebuild: 72 + 30; fixed_reference: 72 + 30.
- Seeds equal between each arm and the reference for every paired run-cell (asserted in `claims.py`).
- Config fields in the post-processing records: all five sources agree on cap (every_angle, fifth_pi), admission
  (support_residual_norm, 1e-6), spin targeting True, per-state seeding True, flat draws False, scorer en, amplitude access
  False, growth True, rotation analytical / 20, eigensolver tol 1e-8. Differences: `en_csf_angle_reference`
  (fixed_reference in that arm, previous_round_psi0 elsewhere) and `en_csf_angle_donor_source`
  (round_admitted_candidates in admitted_only_rebuild; round_candidates in reference/rerun; ABSENT (null) in fixed_reference).
- Energies are stored rounded to 1e-10 Ha (e.g. -109.0460679752), so "difference exactly 0" means "equal at 1e-10 Ha".

## A1. Control (reference_rerun vs stored reference, replicate 1) -- REPRODUCED

- 34 of 34 run-cells (N2 24 = 3 geometries x 4 budgets x 2 R; Fe2S2 10 = 5 budgets x 2 R): E_after difference 0 Ha,
  E_before difference 0 Ha, determinant-count difference 0 determinants. Also n_macro, S2_before, S2_after equal in 34/34.
- Limits of the control (attack): replicate 1 only; "exact" is at the stored 1e-10 Ha rounding; the rerun used the
  copy-on-write clone of the round-1 UCSF cache, so it does not test that round-1 states are rebuilt identically from scratch
  (design says so). To be checked below: that the rerun really re-sampled (sample log) rather than re-reading stored samples.

## A2 (numbers). admitted_only_rebuild vs stored reference -- PARTLY REPRODUCED (one count differs by 1)

- Fe2S2: identical E_after, E_before and determinant count in 30 of 30 run-cells. Reproduced.
- N2: identical in ALL THREE quantities in **60 of 72** run-cells, not 61. E_after is identical in 61 of 72; one run-cell
  (1.10 A, 1e6 shots, R = 3, replicate 1) has E_after and E_before equal at 1e-10 Ha but +20 determinants. So "61" is the
  count for the energy alone; with the determinant count included it is 60.
- Largest |E_after difference| on N2: 3.34 microhartree (2.50 A, 1e4 shots, R = 3, replicate 1); largest |E_before diff|
  3.53 microhartree (same run-cell). Reproduced.
- Largest determinant-count difference: +266 determinants (2.50 A, 1e4 shots, R = 5, replicate 2; 4789 arm vs 4523
  reference). Reproduced. Note the claim's wording "(2.50 angstrom, R = 5)" omits that it is the 1e4-shot cell.
- The 12 non-identical N2 run-cells (dN = determinants arm - reference; dE in microhartree):
  1.10/1e4/R3/rep1 dN +6 dEa -0.0002 | 1.10/1e4/R5/rep1 +6, -0.268 | 1.10/1e6/R3/rep1 +20, 0 | 1.10/1e4/R5/rep2 0, -2.858 |
  1.10/1e6/R5/rep2 0, -0.0003 | 1.10/1e5/R3/rep3 +14, +0.188 | 1.10/1e5/R5/rep3 +20, -0.0008 | 1.10/1e6/R3/rep3 +20, -0.0001 |
  1.50/1e4/R5/rep3 0, +0.0003 | 2.50/1e4/R3/rep1 0, +3.336 | 2.50/1e4/R5/rep1 +50, -0.0042 | 2.50/1e4/R5/rep2 +266, -1.267.
  All determinant differences are >= 0 (arm never has fewer). None at 1e7 shots.
- Cell medians of error(admitted_only_rebuild)/error(reference), after rotation: min 0.99986, max 1.00000 over 34 cells;
  all round to 1.000. Per-replicate ratios: min 0.99833, max 1.00223. Before rotation: medians 0.99978 to 1.00000. Reproduced.
- Rule (i): 0 of 34 cells worse. Rule (ii): 0 of 34 cells worse (medians <= 1.000 < every bound).

## A3 (numbers). fixed_reference vs stored reference -- see table; details and attacks further below

Cell medians of error(fixed_reference)/error(reference) after rotation; bound = largest ratio between two reference
replicates (5 at R = 3, 3 at R = 5); bound_123 = same with reference replicates 1-3 only.

| family | group | shots | R | median | min..max of 3 ratios | bound (ii) | bound_123 | rule (i) worse | rule (ii) worse | median before rotation | dets(arm)/dets(ref), median of ratios |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Fe2S2 | - | 1e3 | 3 | 0.986 | 0.961..1.006 | 1.491 | 1.252 | no | no | 0.997 | 1.000 |
| Fe2S2 | - | 1e3 | 5 | 1.003 | 0.947..1.040 | 1.237 | 1.237 | no | no | 0.979 | 1.006 |
| Fe2S2 | - | 1e4 | 3 | 1.002 | 0.998..1.003 | 1.104 | 1.046 | no | no | 0.999 | 1.000 |
| Fe2S2 | - | 1e4 | 5 | 1.030 | 0.989..1.122 | 1.110 | 1.110 | no | no | 1.023 | 0.990 |
| Fe2S2 | - | 1e5 | 3 | 0.965 | 0.955..1.026 | 1.165 | 1.125 | no | no | 0.993 | 0.995 |
| Fe2S2 | - | 1e5 | 5 | 1.026 | 1.002..1.035 | 1.043 | 1.043 | no | no | 1.026 | 0.993 |
| Fe2S2 | - | 1e6 | 3 | 1.000 | 0.993..1.006 | 1.029 | 1.028 | no | no | 1.000 | 0.998 |
| Fe2S2 | - | 1e6 | 5 | 0.993 | 0.985..1.010 | 1.021 | 1.021 | no | no | 0.992 | 0.997 |
| Fe2S2 | - | 1e7 | 3 | 1.007 | 1.003..1.008 | 1.003 | 1.002 | no | YES | 1.007 | 0.995 |
| Fe2S2 | - | 1e7 | 5 | 0.997 | 0.991..0.997 | 1.005 | 1.005 | no | no | 0.997 | 0.998 |
| N2 | 1.10 | 1e4 | 3 | 0.961 | 0.958..0.995 | 1.590 | 1.379 | no | no | 0.990 | 0.925 |
| N2 | 1.10 | 1e4 | 5 | 0.995 | 0.978..1.014 | 1.353 | 1.353 | no | no | 1.002 | 0.852 |
| N2 | 1.10 | 1e5 | 3 | 1.031 | 0.928..1.059 | 1.627 | 1.523 | no | no | 1.061 | 0.797 |
| N2 | 1.10 | 1e5 | 5 | 1.044 | 0.979..1.462 | 1.360 | 1.360 | no | no | 1.061 | 0.753 |
| N2 | 1.10 | 1e6 | 3 | 1.121 | 0.932..1.180 | 1.176 | 1.174 | YES | no | 1.121 | 0.784 |
| N2 | 1.10 | 1e6 | 5 | 1.012 | 0.961..1.165 | 1.422 | 1.422 | no | no | 1.012 | 0.803 |
| N2 | 1.10 | 1e7 | 3 | 1.759 | 1.573..1.770 | 1.143 | 1.143 | YES | YES | 1.775 | 0.910 |
| N2 | 1.10 | 1e7 | 5 | 1.810 | 1.765..1.934 | 1.092 | 1.092 | YES | YES | 1.827 | 0.916 |
| N2 | 1.50 | 1e4 | 3 | 0.876 | 0.871..1.314 | 1.816 | 1.816 | no | no | 1.084 | 0.890 |
| N2 | 1.50 | 1e4 | 5 | 0.977 | 0.891..1.287 | 1.898 | 1.898 | no | no | 1.223 | 0.883 |
| N2 | 1.50 | 1e5 | 3 | 1.052 | 0.937..1.177 | 1.276 | 1.184 | YES | no | 1.159 | 0.851 |
| N2 | 1.50 | 1e5 | 5 | 1.094 | 0.968..1.391 | 1.098 | 1.098 | YES | no | 1.202 | 0.851 |
| N2 | 1.50 | 1e6 | 3 | 1.124 | 1.096..1.213 | 1.107 | 1.053 | YES | YES | 1.077 | 0.954 |
| N2 | 1.50 | 1e6 | 5 | 1.272 | 1.240..1.443 | 1.204 | 1.204 | YES | YES | 1.308 | 0.949 |
| N2 | 1.50 | 1e7 | 3 | 2.240 | 2.173..2.382 | 1.124 | 1.109 | YES | YES | 2.351 | 0.962 |
| N2 | 1.50 | 1e7 | 5 | 3.364 | 3.124..3.457 | 1.118 | 1.118 | YES | YES | 3.556 | 0.936 |
| N2 | 2.50 | 1e4 | 3 | 1.082 | 0.940..1.085 | 1.127 | 1.087 | YES | no | 1.463 | 0.932 |
| N2 | 2.50 | 1e4 | 5 | 1.146 | 1.105..1.203 | 1.111 | 1.111 | YES | YES | 1.406 | 0.901 |
| N2 | 2.50 | 1e5 | 3 | 1.001 | 0.995..1.071 | 1.054 | 1.043 | no | no | 1.369 | 0.949 |
| N2 | 2.50 | 1e5 | 5 | 0.999 | 0.973..1.030 | 1.059 | 1.059 | no | no | 1.393 | 0.971 |
| N2 | 2.50 | 1e6 | 3 | 1.065 | 0.832..1.147 | 1.309 | 1.253 | YES | no | 1.825 | 0.982 |
| N2 | 2.50 | 1e6 | 5 | 1.295 | 1.179..1.326 | 1.071 | 1.071 | YES | YES | 2.162 | 0.946 |
| N2 | 2.50 | 1e7 | 3 | 0.891 | 0.871..0.944 | 1.121 | 1.092 | no | no (better than spread: 0.891 < 1/1.121 = 0.892) | 2.562 | 1.095 |
| N2 | 2.50 | 1e7 | 5 | 1.060 | 0.967..1.171 | 1.358 | 1.358 | YES | no | 3.143 | 1.036 |

Tallies (recomputed):
- Fe2S2: 10 medians in [0.965, 1.030]; rule (i) worse 0/10; rule (ii) worse 1/10 (R = 3, 1e7 shots: 1.0071 vs bound 1.0027;
  the three ratios are 1.0071, 1.0076, 1.0025, i.e. the excess is 0.4-0.8 % = about 1 microhartree on a 0.203 mHa error). REPRODUCED.
- N2 R = 3: rule (i) worse 7/12; rule (ii) worse 3/12. N2 R = 5: rule (i) worse 7/12; rule (ii) worse 5/12. REPRODUCED.
- 1e7 medians: 1.10 A 1.759 (R3), 1.810 (R5); 1.50 A 2.240 (R3), 3.364 (R5); 2.50 A 0.891 (R3), 1.060 (R5). REPRODUCED.
- 1.50 A, R = 5, 1e7 shots geometric means: 0.2549 mHa (fixed reference) vs 0.0770 mHa (reference). REPRODUCED.
- N2 determinants(arm)/determinants(reference) per cell: mean of the 3 replicate ratios ranges 0.786..1.079 (R3) and
  0.760..1.035 (R5); mean over the 12 cells 0.917 (R3), 0.903 (R5). REPRODUCED (claim: 0.76 to 1.08, means 0.917 / 0.903).
  NOT "fewer" everywhere: at 2.50 A, 1e7 shots the arm has MORE determinants (1.095 at R3, 1.036 at R5).
- N2 2.50 A before rotation: medians 1.369..3.143 (8 cells); after rotation 0.891..1.295. REPRODUCED (claim 1.37 to 3.14).
- Rule (ii) with the R = 3 bound from reference replicates 1-3 only: counts do not change (Fe2S2 1, N2 R3 3, N2 R5 5).
  Closest call: N2 1.10 A, 1e6, R3: median 1.121 vs bound_123 1.174 (still not worse).

Three replicate ratios in the six N2 1e7 cells (error(fixed_reference)/error(reference), after rotation; errors in mHa):
- 1.10 A R3: 1.770 (0.0783/0.0442), 1.573 (0.0795/0.0505), 1.759 (0.0816/0.0464)
- 1.10 A R5: 1.810 (0.0700/0.0387), 1.934 (0.0799/0.0413), 1.765 (0.0745/0.0422)
- 1.50 A R3: 2.173 (0.2633/0.1212), 2.382 (0.2604/0.1093), 2.240 (0.2602/0.1162)
- 1.50 A R5: 3.364 (0.2543/0.0756), 3.124 (0.2565/0.0821), 3.457 (0.2538/0.0734)
- 2.50 A R3: 0.871 (0.2105/0.2417), 0.891 (0.2022/0.2269), 0.944 (0.2090/0.2214)  -> fixed reference BETTER in 3/3
- 2.50 A R5: 0.967 (0.2176/0.2251), 1.171 (0.1941/0.1657), 1.060 (0.1922/0.1814)  -> mixed, 2 of 3 above 1
So the loss at 1e7 is present in every replicate at 1.10 and 1.50 A (12 of 12 ratios > 1.57) and absent/reversed at 2.50 A.

## Admitted labels per round (round_history CSVs, `active == 1` = admitted so far), arm vs stored reference, same seed

(script `labels.py`; 102 run-cells per 3-replicate arm, 34 for the control)

- reference_rerun: admitted sets identical in every round, 34/34; shots per label per round identical 34/34.
- admitted_only_rebuild: admitted sets identical to the reference's in EVERY round in 102 of 102 run-cells
  (Fe2S2 30/30, N2 72/72). REPRODUCED. (This is by construction: the arm scores with support_residual_norm BEFORE
  rebuilding, and that score is the same function of psi_0 and the label's determinant list in both arms as long as the
  bag and psi_0 are the same; it is an independent check only where the earlier rounds drew the same bag.)
- fixed_reference: admitted sets are NOT always identical, but nearly: final-round Jaccard >= 0.984 (Fe2S2) and >= 0.960 (N2);
  the two arms differ by 0-2 labels out of ~107-143 (Fe2S2) / ~114-127 (N2). Fe2S2 R = 3: identical in 15/15 run-cells;
  Fe2S2 R = 5: 9/15 (first difference in round 4). N2: identical in all rounds in 8/12 (1.10 A R3), 3/12 (1.10 R5),
  2/12 (1.50 R3), 2/12 (1.50 R5), 0/12 (2.50 R3), 0/12 (2.50 R5); the first difference is always in round 3
  (round 2 admits from the same round-1 psi_0, which is the same in both arms: same cache, same seed).
  => fixed reference changes the ANGLES (and through them the bag), and only marginally WHICH labels are admitted.
- File-name tokens: admitted_only_rebuild files carry `_anglerefpsi0_donorsadm`, reference and rerun `_anglerefpsi0_donorscand`,
  fixed_reference carries neither token (102/102, 102/102, 34/34 files checked).

## A2 attack: is admitted_only_rebuild a silent no-op? -- NO, it took a different code path; the outcome is equal for a structural reason

Evidence (scripts `labels.py`, `rebuild.py`; sources: round_summary CSVs `rebuild_*` columns, [THETA_REBUILD] lines in the
sampling records' stderr, file names, code):

1. Commands/logs: the arm's sample command carries `--en-csf-angle-donor-source round_admitted_candidates`, the reference/rerun
   `round_candidates`; every output file of the arm carries `_anglerefpsi0_donorsadm` (reference: `_donorscand`).
2. Code (CHEAP): `en_csf_angle_options.py` maps round_admitted_candidates -> rebuild_admitted_candidates_only=True,
   donors_from_rebuilt_candidates=True; `main.py` ~2267 passes `rebuild_admitted_only=` into `adaptive_sample`;
   `utils_sample_reallocation_optimized._admit_candidates` then scores the connected candidates first, takes
   `newly = score > threshold`, calls `rebuild(newly)` and scores `newly` again. Reference path: `rebuild(connected)` then score.
3. Labels rebuilt per round (306 admission rounds, all run-cells): arm `rebuild_rebuilt == n_newly_admitted` in 306/306
   (36 of them rebuilt 0 labels: nothing admitted); reference `rebuild_rebuilt == n_candidates` in 306/306. In no round did
   the two rebuild the same number of labels.
   Totals: Fe2S2 3,708 labels rebuilt (arm) vs 32,813 (reference) = 11.3 %; N2 8,615 vs 79,222 = 10.9 %.
   Rebuild wall time summed over run-cells: Fe2S2 118 s vs 499 s; N2 151 s vs 1,082 s (median per run-cell 3.9 s vs 16.1 s
   and 2.1 s vs 14.8 s). Residual determinants requested: Fe2S2 0.40 M vs 2.71 M; N2 0.69 M vs 6.09 M.
   Example Fe2S2 (replicate 1, 1e7 shots, R = 5), labels rebuilt in rounds 2/3/4/5: arm 52/64/30/0, reference 255/458/395/365;
   direct rows 124/264/189/0 vs 885/3371/3132/2943; donor rows 0/0/0/0 vs 0/0/0/0; capped 120/231/174/0 vs 660/2700/2631/2469.
   Example N2 1.50 A (replicate 1, 1e7 shots, R = 5): arm 58/66/1/1, reference 255/452/387/386; direct rows 574/268/1/4 vs
   574/277/9/8; donor rows 4/0/0/0 vs 2036/2639/214/208; discarded 0/0/0/0 vs 0/1/2426/2432.
   Example N2 2.50 A (replicate 2, 1e4 shots, R = 5; the +266-determinant run): arm 57/59/5/0, reference 255/453/395/390; direct
   rows 365/187/10/0 vs 754/910/784/806; donor rows 203/54/0/0 vs 1826/2007/1893/1862.
4. Why bit-identical on Fe2S2: in the arm, the admitted labels have ZERO donor rows and ZERO discarded rows in all 90
   admission rounds of the 30 run-cells (every angle of every admitted label is a "direct" row, computed from psi_0 and the
   label's own CSF/pair excitation). A direct row does not depend on which other labels are rebuilt, so the admitted
   labels' states are the same in both arms; the non-admitted candidates (which hold all 5,252 donor rows of the reference)
   are never sampled. Same states + same seeds -> same draws -> same bag -> same psi_0 each round -> identical records.
   N2: admitted labels do have donor rows (7,456 in the arm, in 122 of 216 rounds). A donor row borrows from the direct rows
   of the labels rebuilt in the same call: in the reference this includes direct rows of NON-admitted candidates, in the arm
   it cannot. Where non-admitted candidates hold no direct row for the borrowed pairs the result is still identical (60/72);
   where they do, angles differ slightly (12/72 run-cells; round energies differ by up to 9.96 microhartree in a round,
   3.3 microhartree in the final E_after).
5. Round-level check: n_candidates, n_newly_admitted and n_admitted are equal in 306/306 rounds; round E0 identical in
   282/306 rounds (the 24 others lie in the 12 non-identical N2 run-cells plus none elsewhere); shots per label per round
   identical in 30/30 Fe2S2 and 68/72 N2 run-cells.
6. Cache: the rebuild cache fingerprint contains the uid list, the bag, psi_0 and E0. Arm: 251 misses (computed today), 19 hits,
   all 19 on Fe2S2 round 2 (the round-1 bag of the seniority-10 seed sector is the same for every budget >= 1e5 / R / seed,
   so the arm re-reads ITS OWN earlier 52-label entry; never a reference entry: the uid lists differ).

Residual attacks on A2 (do not overturn the numbers):
- The three replicates are not three independent tests where the runs are bit-identical (90/102): the equality is
  deterministic. The claim is an identity, not a statistical equivalence; the rule (i)/(ii) medians add nothing to it.
- The identity rests on a regime property: admitted labels have no donor rows (Fe2S2) or their donors are themselves
  admitted (N2, mostly). That was observed for 10 orbitals, threshold 1e-6 Ha^2, default pair order, cap pi/5; nothing here
  shows it for 14 or 16 orbitals or another threshold. Where it fails the effect so far is one-directional in the
  determinant count: in all 8 run-cells where the count differs the arm has MORE determinants (+6 to +266), all at <= 1e6
  shots, and the largest is at the smallest budget (1e4) at 2.50 A.
- "61 of 72" should read 60 of 72 when the determinant count is part of "identical" (see above).

## A1 attack: what the control did and did not re-execute

- First lines of the logs: the rerun's sample command has the same flags as the declared reference command
  (`--en-csf-angle-reference previous_round_psi0 --en-csf-angle-donor-source round_candidates --en-csf-angle-cap-magnitude
  fifth_pi`, same seeds), `--sample-only`, i.e. it re-sampled; post-processing was a separate `--from-samples` job.
- BUT the psi_0-referenced rebuild was mostly NOT recomputed by the rerun: `rebuild_cache` in its round_summary files says
  **hit in 85 of 102 admission rounds** (N2: 72 of 72 hits; Fe2S2: 13 hits, 17 misses, the misses all at R = 5). The cache
  folder `ARMS/ucsf_cache_*/psi0_referenced_ucsfs` is a clone that still holds the entries written on 2026-11-11 by the
  stored reference runs themselves (648 N2 entries dated Nov 11 = 216 rounds x 3 cap magnitudes). So on N2 the control
  loaded the stored run's own rebuilt angles; today's rebuild code was exercised by the control only in 17 Fe2S2 rounds
  (5 of 34 run-cells), where it reproduced the stored tier counts (direct/donor equal in 17/17) and the final records.
- What a hit does prove: the fingerprint hashes the bag, psi_0 (bytes) and repr(E0), so in those 85 rounds today's sampling,
  enrichment, diagonalisation and exact-PT allocation reproduced the stored bag and psi_0 bit for bit.
- Independent cover for the gap: the admitted_only_rebuild arm recomputed every N2 rebuild today (0 hits on N2) and is
  bit-identical with the stored reference in 60/72 N2 run-cells, which it could not be if today's direct-row angles
  differed from the stored ones. The donor-mean path over non-admitted candidates is the only part of the reference's N2
  rebuild that no run of today re-executed.

## A3 attacks

### (a) Do the two arms differ only in the declared flags? -- YES (script `configs.py`)
- Config dicts of all 102 sampling records and all 102 post-processing records of fixed_reference against the stored
  reference's (same family, group, replicate, shots, R), every key except the three path keys: the only differing keys are
  `en_csf_angle_reference` (fixed_reference vs previous_round_psi0) and `en_csf_angle_donor_source` (absent vs round_candidates).
  Cap magnitude fifth_pi, cap rule every_angle, admission support_residual_norm at 1e-06, seeds, shots, spin targeting True,
  per-state seeding True, flat draws False, scorer en, no amplitude access, rotation analytical/20: all equal. FCIDUMP
  basenames equal. Same for admitted_only_rebuild (only the donor source differs) and for the rerun (no differing key).
- First lines of the 12 fixed_reference sample logs against the rerun's: only `--en-csf-angle-reference` and the absent
  `--en-csf-angle-donor-source` differ (plus output dir). All arms used the same `ARMS/ucsf_cache_*`.
- `code_hashes.log` has two lines (launch 09:13:49 and end 12:45:51), same hash 3bd352c73138753f. The design promised a
  hash every minute; only launch and end are on file, so a transient edit in between cannot be excluded from this log alone.

### (b) What the default donor source does in the fixed-reference arm
- Default = `connected_seniority_sectors`. With `fixed_reference`, `rebuilds_candidates_each_admission_round` is False, so
  `rebuild_candidates_fn` is None: no label is ever rebuilt (0 of 408 round_summary rows of the arm carry `rebuild_*`
  values; `theta_tiers_rebuilt` is null). The donor source is then only the donor tier of the round-1 (fixed-reference)
  angle table, which every arm shares: the [THETA] line is identical in all three sources (e.g. N2 1.50 A: direct=36
  donor=3278 pool=0 discarded=206 capped=312, source=cache). So the missing flag changes nothing by itself; the arm is
  "round-1 angles kept for every label, forever".
- Consequence for reading the comparison: the contrast fixed_reference vs reference is not "which reference state" alone; it
  is (angles from the single-determinant/CSF reference with donors from connected seniority sectors, never updated) vs
  (angles rebuilt each admission round from psi_0, donors = the round's candidates). Two things change together by design.

### (c) Is the N2 loss at 1e7 shots present in every replicate? (listed above)
- 1.10 A and 1.50 A: yes, 12 of 12 replicate ratios are > 1.57 (same shots, after rotation).
- 2.50 A: no loss at R = 3 (3 of 3 ratios < 1: 0.871, 0.891, 0.944); mixed at R = 5 (0.967, 1.171, 1.060).

### (d) Does it survive at equal determinants? (script `equal_dets.py`; reference error against its own determinant count,
log-log interpolation along the 4-point shots ladder of the SAME seed; no extrapolation)
Median over replicates of error(fixed_reference) / error(reference interpolated at the arm's determinant count), after rotation:

| N2 cell | same shots | equal determinants (3 replicate values) |
|---|---|---|
| 1.10 A, 1e7, R3 | 1.759 | 1.151 (1.234, 0.847, 1.151) |
| 1.10 A, 1e7, R5 | 1.810 | 1.246 (1.246, 1.055, 1.409) |
| 1.50 A, 1e7, R3 | 2.240 | 1.907 (1.699, 2.129, 1.907) |
| 1.50 A, 1e7, R5 | 3.364 | 2.396 (2.396, 2.406, 2.367) |
| 2.50 A, 1e7, R3 / R5 | 0.891 / 1.060 | not available: the arm has MORE determinants than the reference's largest run |
| 1.10 A, 1e5, R3 / R5 | 1.031 / 1.044 | 0.629 / 0.692 |
| 1.10 A, 1e6, R3 / R5 | 1.121 / 1.012 | 0.622 / 0.596 |
| 1.50 A, 1e5, R3 / R5 | 1.052 / 1.094 | 0.720 / 0.772 |
| 1.50 A, 1e6, R3 / R5 | 1.124 / 1.272 | 0.999 / 1.061 |
| 2.50 A, 1e5, R3 / R5 | 1.001 / 0.999 | 0.989 / 0.947 |
| 2.50 A, 1e6, R3 / R5 | 1.065 / 1.295 | 1.019 / 1.126 |

- 1.50 A at 1e7: the loss survives (x1.9 at R3, x2.4 at R5; every replicate).
- 1.10 A at 1e7: it shrinks to x1.15 (R3; one replicate of three is below 1) and x1.25 (R5; all three above 1).
- At 1e5-1e6 shots the sign REVERSES at equal determinants for 1.10 A (0.60-0.69) and for 1.50 A at 1e5 (0.72-0.77): the
  fixed-reference arm reaches about the same error with 15-25 % fewer determinants.
- In-range N2 cells (8 per R): equal-determinant median > 1.05 in 2 (R3) and 4 (R5); < 0.95 in 3 (R3) and 4 (R5).
- Fe2S2 at equal determinants: 0.968-1.018 in all 9 in-range cells (nothing).
- Limits: 4-point curves a decade apart; the 1e4 cells are out of range (arm below the reference's smallest run);
  95 % of the reference replicate curves are monotonic.

### (e) Which labels are admitted: see "Admitted labels per round" above. At 1.50 A, 1e7 shots, R = 5 the final admitted
label sets are IDENTICAL in 3 of 3 replicates (127 labels) while the error ratio is 3.1-3.5: the loss there comes from the
angles of the same labels, not from the selection.

### (f) Rule (ii) asymmetry between R = 3 and R = 5
- The R = 3 bound takes the max over 20 ordered pairs (5 replicates), the R = 5 bound over 6 (3 replicates), so the R = 3
  bound can only be >= the 3-replicate bound: it is larger in 15 of 17 cells (e.g. Fe2S2 1e3: 1.491 vs 1.252; N2 1.10 A 1e4:
  1.590 vs 1.379; N2 1.50 A 1e6: 1.107 vs 1.053). Rule (ii) is therefore more lenient at R = 3 than at R = 5 by construction.
- With the R = 3 bound from replicates 1-3 only, NO verdict changes: Fe2S2 1 cell, N2 R3 3 cells, N2 R5 5 cells. So the
  3-vs-5 difference in the "worse" counts (3 vs 5 on N2) is not produced by the asymmetry; the two extra R = 5 cells are
  2.50 A 1e4 (1.146 vs 1.111) and 2.50 A 1e6 (1.295 vs 1.071).
- "Better than seed spread": one cell, N2 2.50 A, 1e7, R = 3 (0.891 < 1/1.121 = 0.892, by 0.001); with the 3-replicate bound
  (1.092) it is better by a wider margin (0.891 < 0.916).

### (g) Other attacks on A3
- Orbital rotation is NOT converged in almost every run: n_macro = 20 (the cap) with converged = False in 72/72
  fixed_reference N2 runs, 67/72 reference N2 runs and 30/30 Fe2S2 runs of each arm. "After rotation" compares two
  truncated optimisations.
- N2 2.50 A, 1e7 shots: the rotation lowers the fixed-reference arm by 0.3834-0.3839 mHa in all 6 runs (R3 and R5,
  3 replicates; errors 0.576-0.601 -> 0.192-0.218 mHa) and the reference by 0.0012-0.0024 mHa (0.167-0.244 ->
  0.166-0.242 mHa). So "the rotation removes most of that" is reproduced (before: medians 1.37-3.14; after 0.89-1.30), and
  the 2.50 A after-rotation verdicts hang entirely on that step. Before rotation, at equal determinants, 2.50 A is still
  x1.32-1.87 worse (1e5, 1e6).
- Sizes: the 1.10 A loss at 1e7 is 0.03-0.04 mHa in absolute terms (0.075-0.082 vs 0.039-0.051 mHa); 1.50 A: 0.14-0.18 mHa
  (0.25-0.26 vs 0.073-0.121 mHa). All these errors are below 0.3 mHa.
- Pairing: same seed is not common random numbers after round 1 (round 2 already samples different states), so each ratio
  is a ratio of two noisy runs; the 1e7 cells have tight replicate spreads (min..max given in the table), the 1e4-1e5
  cells do not (e.g. 1.50 A 1e4 R3: 0.871..1.314).
- Fe2S2 rule (ii) flag (1e7, R3): ratios 1.0071, 1.0076, 1.0025 against a bound of 1.0027: a consistent 0.25-0.76 % =
  0.5-1.5 microhartree effect, flagged only because the reference's seed spread at 1e7 is 0.27 %. At R = 5, 1e7, the sign
  is opposite (0.9970, 0.9965, 0.9913).

### (h) Fe2S2: the knob is mostly inactive there (why "no difference" on Fe2S2 is a weak test of the angle reference)
- Round 2 is IDENTICAL between fixed_reference and the reference in 30 of 30 Fe2S2 run-cells (round-2 E0 and cumulative
  determinants bit-equal). Reason: on Fe2S2 the fixed reference is the seed-sector state (`ref_sen=10 ref_ndets=252` in the
  [THETA] line), and psi_0 after round 1 is the ground state of the same 252-determinant seed sector, so the labels
  admitted in round 2 get the same angles from either reference. The arms can only differ from round 3 on (round-3 E0
  identical in 1/30, rounds 4-5 in 0/15). At R = 3 that is one sampling round out of three.
  On N2 the fixed reference is the single closed-shell determinant (`ref_sen=0 ref_ndets=1`), psi_0 after round 1 is not,
  and round 2 already differs in 72/72 run-cells.
- The cap fixes most Fe2S2 angles whatever the reference: 90.6 % of the psi_0-referenced angles of admitted labels are at
  the pi/5 cap (11,934 of 13,177 rows; 96.8 % in round 2), and 86.5 % of the fixed-reference table (3,044 of 3,520 rows).
  N2: 10.5 % (1.10 A), 12.4 % (1.50 A), 16.5 % (2.50 A) of the rebuilt rows; 1.9 %, 9.4 %, 5.4 % of the fixed table.
- Round-level energy of psi_0, fixed_reference minus reference (microhartree; min / median / max over run-cells):
  Fe2S2 round 3: -15.7 / +0.02 / +23.7; round 5: -43.4 / -0.3 / +17.6.
  N2 2.50 A round 2: +143 / +334 / +1610; round 5: +337 / +432 / +550 (fixed reference higher in every run-cell).
  N2 1.50 A round 5: +32 / +182 / +1486. N2 1.10 A round 5: -14.5 / +26.0 / +187.

## Cross-check against ARMS/analysis.md (read only after the recomputation)

- Control table: agrees (max dE 0 Ha, same dimension in all 34 cells).
- Reference self-ratio bounds (17 R = 3 cells, 17 R = 5 cells): agree to 3 decimals in every cell.
- fixed_reference per-cell medians (after and before rotation), rule (i)/(ii) flags, better-than-seed-spread flag, geometric
  mean errors, summary counts (0/1, 0/0, 7/3, 7/5) and mean dimension ratios (0.998, 0.996, 0.917, 0.903): agree.
- `dimension_ratio` there is the mean of the three replicate ratios (my median-of-ratios differs in the third decimal).
- `ratio_at_equal_determinants` there differs from mine in the second decimal (e.g. 1.10 A 1e7 R3: 1.054 there, 1.151 mine as
  the median of per-seed interpolations; 1.50 A 1e7 R5: 2.401 vs 2.396; 1.10 A 1e6 R3: 0.581 vs 0.622): a different way of
  building the reference curve, same direction in every cell. Not part of the claims.
- `same_admitted_labels` (replicates with identical admitted sets in every round): agree (fixed_reference: Fe2S2 15/15 at
  R3, 9/15 at R5; N2 8, 3, 2, 2, 0, 0 of 12; admitted_only_rebuild: 3 of 3 in all 34 cells).
- admitted_only_rebuild table: medians 1.000 everywhere, agree. analysis.md does not print the "identical run-cells" count;
  the claim's "61 of 72" is not in it. My count: E_after identical 61, E_before identical 62, determinant count identical
  64, both energies 61, all three 60 of 72.
- Unconverged rotations: 102/102 (fixed_reference), 97/102 (admitted_only_rebuild): agree.
- No disagreement found other than the 61-vs-60 count.

## Verdict summary

| claim | verdict | key recomputed values | strongest attack | changes the conclusion? |
|---|---|---|---|---|
| A1 control | reproduced | 34/34 run-cells: dE_after = dE_before = 0 Ha (at the stored 1e-10 Ha), d determinants = 0 | the rerun loaded the stored run's own rebuilt angles from the cloned cache in 85 of 102 admission rounds (N2 72/72); today's rebuild code ran only in 17 Fe2S2 rounds; replicate 1 only | no (covered indirectly by the admitted-only arm's fresh rebuilds and the 17 recomputed rounds), but the control is weaker than it reads |
| A2 admitted_only_rebuild | partly reproduced | Fe2S2 30/30 identical; N2 60/72 identical in all three quantities (61/72 in E_after); max dE_after 3.34 microhartree; max +266 determinants; medians 0.99986-1.00000; admitted labels identical in every round in 102/102 | not a no-op: 3,708 vs 32,813 (Fe2S2) and 8,615 vs 79,222 (N2) labels rebuilt; identity is structural (admitted labels have 0 donor rows on Fe2S2), so it is a property of this regime (10 orbitals, 1e-6, default order, pi/5), not shown elsewhere; replicates are not independent tests of an identity | no |
| A3 fixed_reference | reproduced | all quoted numbers reproduced (table above) | Fe2S2: round 2 identical by construction and ~91 % of angles capped, so the test has little power there; N2 at equal determinants: 1.50 A loss survives (x1.9-2.4), 1.10 A shrinks to x1.15-1.25, and at 1e5-1e6 the sign reverses (0.60-0.77); rotations unconverged; 2.50 A after-rotation verdict hangs on a 0.384 mHa rotation gain | unresolved for "worse on N2" as a general statement (depends on equal shots vs equal determinants and on geometry); no for the numbers |
