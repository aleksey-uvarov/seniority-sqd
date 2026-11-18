# Verifier notes: residual equivalence (R1-R4)

Started 2026-11-16. Independent verifier. Read-only on MAIN / CHEAP / PROPOSALS.
Helper scripts: `residual_equivalence/` next to this file.

Status legend: [raw] = read from a run's own output; [derived] = read from an analysis table; [code] = read in source.

## Log

- Notes file created (tool call 3).

## Code facts confirmed [code] (CHEAP/utils_sample_reallocation_optimized.py, head 76f8c1a5)

- `COEFF_CUTOFF = 1e-13`, `DIV_GUARD = 1e-13` (lines 39-40).
- `support_residual_norm` (1057): returns `residual @ residual` over the state's stored support, nothing else (coefficients, diagonal energy, E0 unused).
- `ucsf_support_residuals` (1032): r(d) = <d|H|psi_0> for every stored determinant of every scored state via ONE PyCI sparse operator (`pyci_coupling_to_bag`, 1005), times a per-determinant sign (irrelevant for r^2). No coefficient cutoff inside `pyci_coupling_to_bag` (psi0 used whole). Raises if a support determinant is in the bag.
- Admission (`_admit_candidates`, 1143): candidates = envelope states not yet admitted; PREFILTER `connected_to_psi0` (1098): keep a candidate when its open-shell mask differs in <= 4 orbitals from the open-shell mask of some bag determinant with |c| >= COEFF_CUTOFF. Only those get a recorded score. Admit when score > threshold.
- `make_en_scorer` (1183): loop over `snap.det_decimals` (the state's stored list); skip when in `snap.seen_indices` or in `enrichment_only_decimals`; `sampling_prob = 1.0` without amplitude access; skip (count as skipped_by_guard) when h_dd - E0 < DIV_GUARD; h_coupling via `_h_coupling_to_bag` with bag coefficients below COEFF_CUTOFF dropped; score += h^2/(h_dd - E0). Diagnostics row: round = ctx.round_number + 1, uid, candidates, skipped_by_guard, score.

## Records found for the numerical check [raw]

Run used: MAIN/experiments/but_why_2026-10-29/followup_2026-10-30/n2_10o_no_seniority_cap/n2_10o_no_seniority_cap_HF_sen0-2-4-6-8-10_..._admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates/2.50/replicate_1/en/Results_2.50A_stretch/
- N2 (10e,10o) 2.50 A, max_seniority 10 (512 labels), 1e7 shots, seed 2036838584, R = 3 and R = 5 files, exact PT without amplitude access (`explicit_access_to_qsense_amplitudes False`), spin targeting on, enrich_between_rounds on, admission D_res threshold 1e-6.
- `round_psi0_*rounds5*.npz`: alpha_strings/beta_strings (8920 dets), first_drawn_round, bag_size per round [142, 2668, 7706, 8618, 8920], coefficients_round1..5 (PyCI phase), energy per round, active_uids_round*.
- `round_history_*rounds5*.csv`: per (round, uid) admission_support_residual_norm.
- `scorer_diagnostics_*rounds5*.csv`: round, uid, candidates, skipped_by_guard, score.
- `round_summary_*rounds5*.csv`: n_candidates (connected candidates scored) = 255 at round 2, 453 at round 3.

## R1 result (script r1_whole_sets.py, r1_failures.py) [raw: every ucsf__* cache folder under MAIN/experiments with n_spatialmo = 10; manifest.json offsets + dets.npy]

Checked per label: stored length == C(n-s,(N-s)/2)*C(s,s/2); one open-shell pattern per list; no repeated determinant; M_S = 0; N electrons; no label repeated; no determinant shared between labels of one cache.

- 224 caches with 10 spatial orbitals (N2 (10e,10o) at 1.10/1.50/2.50 A, canonical and rotated FCIDUMPs; Fe2S2 (10e,10o) FCIDUMP 20260805 and 20260827 and rotated).
- 221 of 224 caches PASS every check: all cache_version 2 caches, all `en-csf`, `mp2`, `uniform` amplitude sources, all pair-order variants. Sizes: 512 labels / 63,504 determinants (no cap; 63,504 = C(10,5)^2, the whole M_S = 0 space), 466 labels / 56,952 determinants (seniority <= 6), 256 / 31,752 (sen 6-8-10), 46 / 6,552 (sen 8-10). Lengths: s=0: 252, s=2: 140, s=4: 120, s=6: 120, s=8: 140, s=10: 252 determinants.
- 3 of 224 caches FAIL the length check (all other checks pass, lists still disjoint and single-pattern): MAIN/experiments/Fe2S2_sweep/ucsf_cache/ucsf__fe2s2_10e10o_casscf_FCIDUMP_20260827__...__ampen__{eb9d0aaf (senmax10), 6d6166f2 (sen6-8-10), 827cbcf2 (sen8-10)}: cache_version 1, written 2026-08-31, `pair_amplitude_source = 'en'` (not en-csf), orbene_source diag_h1. In eb9d0aaf 260 of 512 labels store a strict subset: s=2: 20 labels with 70 of 140 determinants; s=4: 10 labels with 24 of 120 and 100 with 60 of 120; s=6: 10 with 20 of 120 and 100 with 60 of 120; s=8: 20 with 70 of 140. Stored 46,744 of 63,504 determinants.
- Side fact: in the N2 2.50 A no-cap en-csf cache 5,720 of 63,504 listed determinants have coefficient exactly 0 (listed, never drawn under |c|^2 sampling, still counted by D_res and exact PT).

R1 verdict so far: holds for every cache of the current code path (cache v2, en-csf/mp2/uniform) on disk; NOT for "every label of a 10-orbital study": the legacy Fe2S2 `en` amplitude source produced short lists (some pair rotations dropped).

## R2 / R3 numerical check, first cell (script r2_r3_check.py; output out_n2_nocap_2.50_rep1_rounds5.txt)

Method (mine, independent of the repo code): bag and psi_0 of round r from the exported npz [raw]; all single + double excitations of every bag determinant by my own string enumeration; <d|H|psi_0> with a PyCI sparse operator whose columns are the WHOLE M_S = 0 space (63,504 dets), so "r vanishes off the bag-connected set" is tested, not assumed; h_dd from my own Slater-Condon diagonal (agrees with PyCI to 4e-14 Ha); grouping by alpha XOR beta. No label list is used to compute a score (label sizes only used to check the run's candidate counts). Compared with round_history (admission_support_residual_norm) and scorer_diagnostics of round r+1 [raw].

Cell: N2 (10e,10o) 2.50 A, no seniority cap (512 labels), 1e7 shots, R = 5, seed 2036838584, replicate_1, exact PT without amplitude access, spin targeting, spin completion between rounds.
Sanity: <psi0|H|psi0> - E0 = 0 Ha; |(H - E0) psi0| inside the bag <= 1.1e-7 Ha (eigensolver tol 1e-8).

| psi_0 of round | bag (dets) | dets outside bag | bag-connected outside bag (dets) | max abs r off the connected set (Ha) | admission records at r+1: scored / nonzero / matched | max abs diff D_res (Ha^2) | max rel diff D_res | run admitted / one-pass above 1e-6 / missed / extra | exact-PT states / candidate counts equal | max abs diff PT (Ha) | max rel diff PT |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 142 | 63,362 | 28,861 | 0 | 255 / 189 / 189 | 6.5e-18 | 5.1e-15 | 57 / 57 / 0 / 0 | 58 / 58 | 1.5e-16 | 3.5e-14 |
| 2 | 2,668 | 60,836 | 60,310 | 0 | 453 / 451 / 451 | 6.5e-19 | 4.3e-15 | 60 / 60 / 0 / 0 | 118 / 118 | 3.7e-18 | 2.4e-14 |
| 3 | 7,706 | 55,798 | 55,792 | 0 | 394 / 394 / 394 | 6.4e-21 | 4.6e-15 | 4 / 4 / 0 / 0 | 122 / 122 | 1.3e-19 | 8.7e-15 |
| 4 | 8,618 | 54,886 | 54,880 | 0 | 390 / 390 / 390 | 6.4e-22 | 5.0e-15 | 1 / 1 / 0 / 0 | 123 / 123 | 1.4e-19 | 7.8e-15 |

- Sum of exact-PT scores per round: recorded = one pass to 13 digits (7.412983954643e-02, 4.265949072962e-03, 3.184626130909e-04, 2.478847371620e-04 Ha).
- Exact-PT candidates recorded per round (determinants): 7,130 / 11,904 / 7,518 / 6,726 = sum over active labels of (listed size - determinants of that label in the bag), all states; the bag-connected determinants outside the bag carrying those labels: 6,539 / 11,872 / 7,518 / 6,726 (the difference has r = 0 exactly).
- Spin-completion partners (593 added in round 2, 1,493 in round 3 [raw round_summary]) are in the bag and are not candidates: confirmed by the candidate counts (ndets - in-bag count for every state).
- skipped_by_guard: 0 recorded in every round of this cell, 0 in mine. Bag coefficients below 1e-13: 0 in every round. So this cell does NOT exercise the guard or the coefficient cutoff.
- Stored labels dropped by the prefilter connected_to_psi0 (no recorded score): 256 at round 2, 1 at round 3, 0 later; largest recomputed D_res among them: exactly 0 Ha^2.
- Closest recorded admission score to the threshold 1e-6 Ha^2: relative distance 1.2e-2 (round 4): differences of 1e-15 cannot flip an admission here.
- At 10 orbitals the bag-connected set saturates: from round 2 on it is 99.1-99.99 % of everything outside the bag (60,310 of 60,836; 55,792 of 55,798; 54,880 of 54,886), so "one pass over the bag-connected determinants" visits MORE determinants than the code's lists of the scored labels (admission lists: 453 labels ~ 56 k dets at round 3, similar; exact PT: 11,904 dets vs 55,792). No cost advantage is demonstrated at 10 orbitals.

## R2 / R3 batch over both N2 (10e,10o) follow-up studies with exports (script r2_r3_batch.py; list_n2_10o_butwhy.txt; out_batch_n2_10o_butwhy.txt) [raw]

24 exported runs = {no seniority cap (512 labels), seniority cap 6 (466 labels)} x {1.50, 2.50 A} x 3 replicates x {R = 3, R = 5}, 1e7 shots, exact PT without amplitude access, D_res threshold 1e-6 Ha^2, angles referenced to previous-round psi_0. 72 (run, round) pairs.

- Admission: 25,342 recorded scores, 22,631 nonzero, 22,631 matched (relative 1e-9 test); largest absolute difference 5.4e-17 Ha^2; largest relative difference 5.7e-15 (over records > 1e-14 Ha^2).
- Admissions made by the runs: 2,815 label admissions; missed by the one-pass recomputation: 0; extra (stored, not-yet-admitted label above threshold that the run did not admit): 0.
- Stored labels the prefilter dropped (no recorded score): 5,604 label-rounds; largest recomputed D_res among them: exactly 0 Ha^2. So connected_to_psi0 never hid a nonzero residual in these runs.
- max |r| on any determinant that is not a single/double excitation of a bag determinant: exactly 0 Ha (all 72 rounds).
- Exact PT without amplitude access: 7,077 (state, round) scores; candidate count == listed size - determinants of the label in the bag for 7,077 of 7,077; largest absolute difference 5.2e-16 Ha; largest relative difference 3.6e-14.
- Guard and cutoff NOT exercised: skipped_by_guard recorded 0 in all 7,077 rows; bag coefficients below 1e-13: 0 in all 72 rounds.
- Admitted labels without a determinant in the bag: 0 (so "label has a determinant in the bag" == "admitted" in these runs).
- Closest recorded admission score to the threshold: relative distance 2.9e-3 (>> 1e-14), so no admission can flip from the recomputation noise.

ATTACK HIT (seniority cap): in the capped study (466 labels, seniority <= 6) the label-free pass over the bag-connected determinants produces labels the run does not store with D_res > 1e-6 Ha^2: 226 label-rounds in total; per round with psi_0 of round >= 2: 12-13 labels at 1.50 A, 5-7 labels at 2.50 A (seniority 8). The code never scores them (they are not in the envelope). So "no label list" reproduces the run's admissions only if the cap/envelope is applied as a predicate on the pattern; without it the one pass admits extra labels.

## R2 / R3 batch, Fe2S2 (10e,10o) (list_fe2s2_anglecap_fifth.txt; out_batch_fe2s2_anglecap_fifth.txt) [raw]

Study: MAIN/experiments/Fe2S2_sweep_angle_cap_magnitudes_2026-11-11/..._admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates/fe2s2_anglecap-fifth_pi/ (code of 2026-11-11). 30 exported runs = 3 replicates x {1e3, 1e4, 1e5, 1e6, 1e7 shots} x {R = 3, R = 5}; 512 labels (no cap), initial sector seniority 10, exact PT without amplitude access. 90 (run, round) pairs.

- Admission: 32,813 recorded scores, all nonzero, 32,813 matched; largest absolute difference 8.7e-18 Ha^2; largest relative difference 5.2e-15.
- Admissions by the runs: 3,708; missed by one pass 0; extra 0. Closest recorded score to threshold: relative distance 5.9e-4.
- Prefilter-dropped stored labels: 7,984 label-rounds, largest recomputed D_res exactly 0 Ha^2. max |r| off the bag-connected set: exactly 0 Ha.
- Exact PT (no amplitude access): 8,991 (state, round) scores; candidate counts equal 8,991 of 8,991; largest absolute difference 3.9e-16 Ha; largest relative difference 1.4e-13.
- Guard still not exercised (skipped_by_guard recorded 0 everywhere); bag coefficients below 1e-13: 0.
- NEW: 449 (admitted label, round) pairs where an admitted label has NO determinant in the bag (low budgets: admitted, then drew nothing or got 0 shots). So "label has a bag determinant" is not the same as "admitted": a label-free pass must carry the admitted set explicitly, otherwise it re-scores admitted labels as candidates (harmless for D_res, but the bookkeeping is a set of labels).

## R3 with the denominator guard and the coefficient cutoff exercised (list_guard_en_npz.txt; out_batch_guard_en.txt + out_batch_guard_en_rest.txt) [raw]

Search: all 2,919 scorer_diagnostics_*.csv of 10-orbital runs under MAIN/experiments; 142 files have skipped_by_guard > 0; 93 of them have a matching round_psi0 export; 21 of those use the exact-PT scorer (`scoreren`, no amplitude access): MAIN/experiments/N2_sweep_end_to_end_no_seniority_cap_2026-10-31/n2_10o_end_to_end_HF_sen0-2-4-6_..._flat_draws_within_each_state/{1.10 (13 runs), 1.50 (6), 2.50 (2)}/replicate_*/en, 466 labels (seniority <= 6), every state active from round 1 (no admission), flat draws, 1e4-1e6 shots, R = 3 or 5. All 21 recomputed (run 14 of the list twice).

- 21 runs, 66 (run, round) pairs, 30,756 (state, round) exact-PT scores. Candidate count equal in 30,756 of 30,756; skipped_by_guard equal in 30,756 of 30,756 (492 skipped determinants recorded; 490 of them have |r| > 1e-12 Ha, i.e. they are bag-connected determinants with a real residual that the guard drops in BOTH formulations).
- Largest absolute difference 2.6e-11 Ha, on a single-state score of 6.266 Ha (2.50 A, replicate_3, 1e4 shots, R = 5, psi_0 of round 1; smallest positive denominator in that label 3.5e-3 Ha, relative difference 4e-12). Next: 1.9e-12 Ha on a score of 1.143 Ha (1.50 A, replicate_1; denominator 8.2e-3 Ha). All other rounds <= 2e-14 Ha.
- Largest relative difference 9.7e-8, on rows whose absolute difference is <= 2e-14 Ha (scores built from residuals that cancel to eigensolver noise).
- Bag coefficients below COEFF_CUTOFF = 1e-13: about 4,400 over these rounds (flat draws put symmetry-zero determinants in the bag); dropping them changes any exact-PT score by at most 5.3e-23 Ha. The code's cutoff is immaterial.
- Caveat that is not an R3 failure but travels with it: single-state exact-PT scores of 1.1 and 6.3 Ha come from denominators of 3-8 mHa just above the guard (bug ledger O-22 regime); the one-pass form reproduces them, pathology included.

## R4 result (script r4_counts.py) [own computation, no record needed]

Spin-conserving single + double excitations of one M_S = 0 determinant with N/2 alpha and N/2 beta electrons, closed formula 2*o*v + 2*C(o,2)*C(v,2) + (o*v)^2 and brute-force string count agree:
- (10e,10o): 50 singles + 200 same-spin doubles + 625 opposite-spin doubles = 875 determinants (whole M_S = 0 space 63,504 determinants).
- (10e,14o): 90 + 720 + 2,025 = 2,835 determinants (whole space 4,008,004).
- (22e,16o): 110 + 1,100 + 3,025 = 4,235 determinants (whole space 19,079,424).
Also counted in r2_r3_check.py from the 252 x 252 string table: X = 875 at (10e,10o).

Attack on R4 as a cost statement: X is per source determinant BEFORE deduplication and before symmetry. (a) At 10 orbitals the whole space is 72.6 X, so the pass saturates: N2 2.50 A no-cap replicate_1, psi_0 of round 2: bag 2,668 dets -> 2,668 * 875 = 2.33e6 excitations generated for 60,310 unique connected determinants outside the bag (39 visits per unique determinant). (b) X is an upper bound on nonzero couplings: psi_0 of round 1 (bag 142): 28,861 connected determinants outside the bag, 20,177 with r != 0 exactly, 8,287 with |r| > 1e-10 Ha (point-group zeros).

Incident: the first version of r4_counts.py also called PyCI `add_excited_dets(1, 2)`; it ran past 120 s without output and I killed it (my own process only; nothing written outside my notes folder). The PyCI cross-check of X was dropped.

## PROPOSALS code facts [code] (git show 16a00eed:candidate_sector_proposals.py, read-only)

- `determinant_labels` = alpha_strings XOR beta_strings (int64). `number_of_ms0_determinants(label, norb, nelec)` = C(s, s/2) * C(norb - s, (nelec - s)/2). `excitations_per_source_determinant` = same closed formula as R4.
- `heat_bath_destination_determinants`: pyci.add_hci(ham, wfn, coefficients, eps): destinations outside the bag with max_j |H_dj c_j| > eps. This is a PER-EDGE test, not a test on r_d = sum_j H_dj c_j: at eps = 0 it returns a superset of the support of r (fine for R2); at eps > 0 (policy heat_bath_screened) it can drop determinants whose edges are each small, so grouped sums would then be lower bounds, not D_res.
- `ProposalResult.residual_status = "absent"`: "no generator here returns a residual; scores come from the separate scorer". So at 16a00eed the proposers return LABELS only; D_res is still computed by the existing scorer over stored lists. R2's "one pass gives D_res" is not what that code does; it is what my scripts do.
- `LabelFilter` / `_finalize` drop destination labels that are already_active, represented_in_bag, infeasible, outside_window, seniority_not_eligible: the cap and the window are applied as predicates on the pattern (consistent with the attack hit above: without them the pass yields labels the run does not store).

## Attack on R1 beyond the 10-orbital caches (r1_attack_other_sizes.py; round_history uids) 

- [raw: manifests + first determinant of each entry] All 14-orbital ucsf caches still on disk (window 0-13, about 60 caches): every stored list is the label's whole set. The CSF-span screen (csf_span_weight_threshold 1e-12) removes LABELS, not determinants: 1,492 / 1,627 / 1,753 labels stored (three geometries) against 8,100 labels without the screen (cap 10); with cap 8: 1,432 / 1,544 / 1,620; cap 6: 951 / 965 / 971. A label-free pass would also reach labels the screen removed.
- [raw: uid strings `ndets=` in round_history_*.csv, round 1 rows] Older N2 (10e,14o) studies where the CSF window is narrower than the UCSF window store SHORT lists. Whole-set sizes at 14 orbitals: s=0: 2,002; s=2: 990; s=4: 720; s=6: 560; s=8: 420 determinants.
  - MAIN/experiments/N2_14o_sweep_sector_growth (csf0-9, ucsf0-13, 2.50 A sample file): s=2: 1 label with 978 and 15 with 988 of 990; s=4: 3 with 672, 5 with 708, 39 with 714 of 720; s=6: 2 with 500, 33 with 540 of 560.
  - MAIN/experiments/N2_14o_sweep_window2-13_growth (csf2-13, ucsf0-13): s=2: 6 labels with 988; s=4: 1 with 672, 1 with 696, 2 with 708, 44 with 714; s=6: 1 with 420, 4 with 500, 3 with 520, 80 with 540.
  - MAIN/experiments/N2_14o_sweep_window0-13_growth (csf0-13): all whole (990, 720, 560, 420).
  For a short list, D_res(code) = sum over the stored list < the pattern-grouped sum whenever the missing determinants carry residual, so R2/R3 are identities only where R1 holds.

## R2 / R3 batch, Fe2S2 (10e,10o) at admission threshold 1e-10 Ha^2 (list_fe2s2_1e-10.txt; out_batch_fe2s2_1e-10.txt) [raw]

Study: MAIN/experiments/Fe2S2_sweep_end_to_end_2026-10-21/..._admission_support_residual_norm_1e-10_angleref_{fixed_reference, previous_round_psi0_donors_round_candidates}/fe2s2/replicate_{1,2,3}/en. 36 exported runs, 108 (run, round) pairs, 512 labels, initial sector seniority 10.
- Admission: 21,979 recorded scores, all nonzero, all matched; largest absolute difference 8.7e-18 Ha^2; largest relative difference 5.5e-15. Admissions by the runs 17,120; missed 0; extra 0. Closest record to the threshold: relative distance 1.1e-3.
- Exact PT (no amplitude access): 41,185 (state, round) scores, candidate counts equal 41,185 of 41,185; largest absolute difference 3.8e-16 Ha; largest relative difference 1.4e-13. Guard never recorded; no sub-cutoff bag coefficients.
- Admitted labels with no determinant in the bag: 7,802 (label, round) pairs.

## Totals over everything recomputed [raw records vs my recomputation]

- D_res: 90 exported runs (24 N2 (10e,10o) + 66 Fe2S2 (10e,10o)), 270 (run, round) pairs, 80,134 recorded admission scores, 77,423 nonzero, 77,423 matched; largest absolute difference 5.4e-17 Ha^2, largest relative difference 5.7e-15; 23,643 admissions made by the runs, 0 missed and 0 extra among stored labels; r exactly 0 Ha on every determinant outside the bag-connected set in all 270 rounds.
- Exact PT without amplitude access: 111 runs (the 90 above + 21 N2 flat-draw runs with guard skips), 88,009 (state, round) scores; candidate counts and guard counts equal in all; outside the guard regime largest absolute difference 5.2e-16 Ha and relative 1.4e-13; in the guard regime 2.6e-11 Ha absolute (on a 6.27 Ha score) and 9.7e-8 relative (on rows with absolute difference <= 2e-14 Ha).

## Stale-code check [code, read-only git diff in CHEAP]

- utils_sample_reallocation_optimized.py at CHEAP head 76f8c1a5 is byte-identical to ee3f0f52 (the commit of the 2026-11-11 angle-cap runs): empty diff. Against 7c809f0b (era of the 2026-10-30 N2 follow-up runs) it differs by 12 inserted / 3 deleted lines, all in _replace_state and adaptive_sample's flat-sampling option (lines 259-643); the admission functions and make_en_scorer are unchanged. The records I recomputed were produced by the admission / exact-PT code that is at CHEAP head.

## Does the replacement change a run? Shot allocation recomputed from the one-pass scores (r2_r3_batch_alloc.py; out_alloc_*.txt) [raw: shots_adapt in round_history, scores in scorer_diagnostics]

Allocator re-implemented from `_distribute_weighted` (floor + largest remainder, order of scoring). Validation: from the RECORDED scores it returns the recorded shots_adapt for every state (0 differences).
From my one-pass scores:
- N2 (10e,10o) follow-up studies: 72 rounds, 7,077 (state, round) allocations, 175,999,992 shots: 0 states differ, 0 shots moved.
- Fe2S2 (10e,10o) angle-cap fifth_pi: 90 rounds, 8,991 allocations, 48,888,390 shots: 0 states differ, 0 shots moved.
- N2 (10e,10o) guard-regime flat-draw runs (7 runs incl. the 6.27 Ha score): 22 rounds, 10,252 allocations, 51,998 shots: 0 states differ, 0 shots moved.
Total: 184 rounds, 26,320 allocations, 0 shots moved. With admissions also identical (0 of 23,643 flipped), the sampler would receive the same active set and the same integer budgets, so under per-state seeding the draws, bag and energies would be the run's own: error(one pass) / error(stored lists) = 1 by construction in these cells. No run of the one-pass form exists in the records, so this ratio is inferred from identical inputs, not measured from two runs.

## Extra code facts for the attacks [code, CHEAP head]

- main.py 1105: `--pair_amplitude_source` choices are still ["mp2", "en", "en-csf", "uniform"]; main.py 736-739 forces `--mp2_ampld_thrsh 0.0` only for en-csf. utilcsf.remove_mp2_amplitudes (1197) removes a pair excitation when |amplitude| < threshold, when an orbital is in list_mo_exclud, or (flag) when both orbitals are active. So lists shorter than the whole set remain reachable by flags; why the three legacy Fe2S2 `en` caches are short was NOT established (at threshold 0.0 the amplitude test removes nothing).
- Raw round_summary of the first cell: rebuild_rebuilt = 255 and 453 at rounds 2 and 3 = n_candidates; rebuild_residual_determinants 14,130 / 38,244 / 32,456 / 31,824; rebuild_seconds_residual 0.04 / 0.21 / 0.48 / 0.49 s; rebuild_seconds_total 2.55 / 8.52 / 2.42 / 2.27 s; [TIMING] adaptive_sampling 47.8 s for the R = 5 run. In the `donors_round_candidates` arm every connected candidate is rebuilt (angles, UCSF, <U|H|U>) before scoring, so D_res is not the only consumer of candidate lists there.
- Every scored candidate also gets admission_two_state_energy_lowering and admission_capture_fraction in round_history (ADMISSION_DIAGNOSTICS). Both use v = coefficients @ residual and <U|H|U>: they need the candidate's coefficients on its list. The one pass gives D_res only.
- With amplitude access the exact-PT score weights each candidate by its sampling probability and skips p < p_min: needs the prepared state's amplitudes per determinant. R3 is about the no-amplitude-access form only; not checked with amplitude access.

## Verdicts

- R1: PARTLY REPRODUCED. 221 of 224 ten-orbital caches (every cache_version 2, every en-csf / mp2 / uniform source): whole sets, disjoint. 3 legacy Fe2S2 (10e,10o) `en` caches: 260 of 512 labels store a strict subset.
- R2: REPRODUCED at 10 orbitals where lists are whole: 77,423 nonzero recorded D_res matched (max relative difference 5.7e-15), 23,643 admissions, 0 missed, 0 extra among stored labels; r = 0 exactly off the bag-connected set in 270 rounds. Conditions found by attack: (a) the pass also returns labels the run does not store (seniority cap: 226 label-rounds above 1e-6 Ha^2, 5-13 per round; CSF-span screen and windows by the same logic), (b) the admitted set must be carried (8,251 admitted (label, round) pairs have no bag determinant), (c) grouping must exclude bag determinants, (d) identity needs R1.
- R3: REPRODUCED: 88,009 exact-PT scores matched (max abs 5.2e-16 Ha outside the guard regime; 2.6e-11 Ha on a 6.27 Ha score inside it), candidate and guard counts equal everywhere, shot allocations identical (26,320 allocations, 0 shots moved).
- R4: REPRODUCED: 875 / 2,835 / 4,235 determinants.
- Rule-5 verdicts for "one pass replaces stored lists": (i) threshold 1.05: not worse, ratio error(one pass)/error(stored lists) = 1 inferred from identical admissions and budgets; (ii) reference-against-itself: a self-ratio is >= 1, so not worse by the same identity; as a MEASURED ratio both are unresolved, because no run of the one-pass form exists.
- Not checked: any 14- or 16-orbital numerics (rule: 10 orbitals only); exact PT with amplitude access; D_2state admission; the PyCI cross-check of X.
