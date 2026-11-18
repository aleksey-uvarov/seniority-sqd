# Notes: S4 (pool that sets the pair-excitation order) and history of S3 before 2026-11-15

Agent: order_pool_history. Read-only fan-out. Started 2026-11-16.
Labels: CODE = read in code (checkout + path:line); DOC = a document says so; RAW = read/recomputed from a stored record.

Checkouts: MAIN = /Users/rodrigo/Desktop/my_repos/seniority-sqd ; CHEAP = ...-cheap-pair-excitation-orders ;
PROPOSALS = ...-candidate-proposals ; LUCJ = ...-lucj-krylov-sample-quality

## Log of findings (appended as found)

### F1. DOC: the 2026-10-26 plan + results + 2026-11-13 review (read in full)
File: PROPOSALS/docs/unsolved/2026-10-26_ucsf_pair_order_rules_for_on_demand_sectors.md (291 lines).
Data: MAIN/experiments/ucsf_pair_order_rules_2026-10-26/ (PROPOSALS/experiments/ucsf_pair_order_rules_2026-10-26 is a symlink to it; RAW ls -la).

Rule definitions as the DOC states them (§3 table, lines 37-42; verdict lines 133-143):
- R0 `global_energy_lowering`: "today's: energy lowering in the space of all pool CSFs plus the pair's excited CSFs"; needs "every pool CSF and Hmat_CSF".
  Step 1 once: Hamiltonian over every pool CSF, lowest root E0_CSF. Step 3 per CSF, per pair i->a: build pair-excited CSFs, couple each to every pool CSF
  (Python Helm_between_CSFs), lowest root of the enlarged matrix E0_extra, rank by E0_extra - E0_CSF, largest lowering first. Ethrsh = 0 keeps every pair -> only the ORDER is set.
- R1 `pair_pool_amplitude`: the pair pool's own order (prepare_grouped_ia_pair_amplitudes sorts by increasing |amplitude|; used reversed, largest first); "nothing beyond the pool; identical for every sector".
- R2 `sector_angle_magnitude`: the sector's own EN-CSF angles, largest |theta| first; needs "that sector's pair-excited CSFs and angles only".
- R3 (declared, later called R3a) `two_state_lowering_vs_reference`: two-state lowering of each pair's excited CSFs against the angle reference state psi_ref; sector-local.
- R3b (post-hoc): two-state lowering of the pair-excited CSF against the POOL's CSF-space ground state psi_GS_CSF (the vector R0's Step 1 computes).
- R3b-psi0: NOT in this document (appears later, 2026-11-15 handoff; see below).

Settings of the 10-26 test (DOC §5): R = 3; admission D_res > 1e-4 Ha^2; allocation exact PT without amplitude access; --enforce_spin_symmetry; EN-CSF angles from the FIXED reference;
replicate-1 seeds, 1e5/1e6/1e7 shots, no orbital rotation; branch predates main's pi/4 cap and psi_0-referenced angles (DOC line 79-80: "worst case for H2/H3").

DOC verdict (lines 133-143): R1 and R2 fail the declared rule; R3a fails offline; post-hoc R3b reproduces today's order in 99.6-100 % of CSFs, UCSF overlaps >= 0.9964 except
one Fe2S2 label (0.82; R0's own order there is decided by a 4e-11 Ha near-tie); R3b needs 2-3 s per 10o pool, 117 s at 14o 2.50 A vs R0 313-604 s (10o) and 6,600-9,440 s (14o).
"It has not been run end to end." (as of 10-26).

DOC offline table (min UCSF overlap with R0 / labels below 0.99):
| pool | R1 | R2 | R3a | R3b |
| N2 10o 1.10 | 0.949 / 1 | 0.949 / 1 | 0.995 / 0 | 1.000 / 0 |
| N2 10o 1.50 | 0.030 / 81 | 0.038 / 90 | 0.063 / 25 | 1.000 / 0 |
| N2 10o 2.50 | 0.42 / 118 | 0.51 / 118 | 0.563 / 52 | 1.000 / 0 |
| N2 14o 2.50 | 0.25 / 198 | 0.30 / 291 | 0.443 / 208 | 0.9964 / 0 |
| Fe2S2 10o | 8e-10 / 379 | 3e-6 / 353 | 0.000 / 187 | 0.824 / 1 |
N2 14o 1.10 and 1.50: R1, R2 min 0.51-0.89 with 15-31 labels below 0.99; R3a and R3b NOT run there.
"The determinant lists are identical under every order. Only the amplitudes change." (line 157)

DOC end-to-end pass counts for §7 rule (|dE| <= max(5 % of R0 error, 0.05 mHa); Jaccard >= 0.9), replicate 1 (policies x budgets) . replicates 2-3:
| N2 10o 1.10 | R1 10/15 . 6/6 | R2 15/15 . 6/6 |
| N2 10o 1.50 | R1 5/15 . 6/6 | R2 5/15 . 4/6 |
| N2 10o 2.50 | R1 10/15 . 3/6 | R2 5/15 . 3/6 |
| Fe2S2 10o | 15/15 . 6/6 | 15/15 . 6/6 |
| N2 14o 1.10/1.50/2.50 | R1 9/9 . 6/9 . 3/9 | R2 9/9 . 6/9 . 6/9 |
Systematic outlier (DOC line 175-179): R1, N2 10o 2.50 A, 1e5 shots, replicate 3: 9.66 mHa vs R0 2.12 mHa; misses one closed-shell determinant (orbitals 0-1-2-3-6 doubly occupied,
FCI weight 0.024); R1's order cuts its probability in the seniority-0 UCSF from 0.054 to 3.5e-5; adding it alone gives 2.14 mHa. Worst 14o miss (R1, 2.50 A, 1e5): 24.3 vs 17.7 mHa, same determinant.
Fe2S2 cannot tell orders apart: 57 of 63 runs the final subspace is the complete determinant list of the 19 admitted labels (2,732 determinants).

DOC 2026-11-13 review (lines 230-291):
- flat-draw statement: "In the headline arm, no step reads a UCSF amplitude except the |c|^2 draws"; with --flat_sampling_within_each_state "nothing reads one at all".
- Check 2026-11-13 (read-only): in all 13 headline UCSF cache entries every UCSF lists exactly one open-shell label's complete M_S = 0 determinant set,
  C(s, s/2) * C(n-s, (N-s)/2) determinants. Script MAIN/experiments/ucsf_pair_order_rules_2026-10-26/review_2026-11-13/listed_vs_label.py.
- "So for flat draws: a sector is defined by its label alone; steps 3-5 and the per-round psi_0 rebuild produce nothing the run uses; building a sector on demand means enumerating its determinants, at no cost."
- Verdict: |c|^2 sampling: bottleneck is step 4 (pair selection + order); R3b removes it; "Not implemented in main.py yet; the end to end confirmation is pending." (as of 11-13)
  Flat draws ("a classical control today"): no pre-processing bottleneck.

### F2. RAW: offline records of the 10-26 study (spot-check of the DOC table)
Paths (all under MAIN/experiments/ucsf_pair_order_rules_2026-10-26/):
- comparison/summary.csv (R1, R2 vs R0; uncapped angles, branch's fixed-reference convention)
- posthoc_r3/summary.csv, posthoc_r3/summary_14o.csv (R3a = two_state_lowering_vs_reference, R3b = two_state_lowering_vs_pool_ground_state)
- posthoc_r3/order_agreement.csv (fraction of CSFs with identical pair order vs R0; Kendall tau)
- posthoc_r3/timings.jsonl

RAW min UCSF overlap |<U_rule|U_R0>|^2 / number of labels below 0.99 / labels in pool (uncapped):
| pool | R1 | R2 | R3a | R3b |
| N2 10o 1.10 A (466 labels) | 0.9490 / 1 | 0.9490 / 1 | 0.9950 / 0 | 1.0000 / 0 |
| N2 10o 1.50 A (466) | 0.0296 / 81 | 0.0376 / 90 | 0.0627 / 25 | 0.99999 / 0 |
| N2 10o 2.50 A (466) | 0.4234 / 118 | 0.5101 / 118 | 0.5628 / 52 | 0.99999 / 0 |
| Fe2S2 10o CASSCF (512) | 8.1e-10 / 379 | 3.2e-6 / 353 | 3.0e-6 / 187 | 0.8237 / 1 |
| N2 14o 1.10 A (1,432) | 0.6532 / 28 | 0.8850 / 15 | not run | not run |
| N2 14o 1.50 A (1,544) | 0.5099 / 31 | 0.8109 / 15 | not run | not run |
| N2 14o 2.50 A (1,620) | 0.2502 / 198 | 0.3024 / 291 | 0.4432 / 208 | 0.9964 / 0 |
=> DOC offline table reproduced from the stored CSVs (the DOC's Fe2S2 R3a "0.000" is 3.0e-6).
Median overlap: Fe2S2 R1 0.668, R2 0.564 (matches DOC "0.56-0.67"); N2 medians >= 0.9992.

RAW fraction of CSFs whose pair order is identical to R0's (posthoc_r3/order_agreement.csv):
| pool | R1 | R2 | R3a | R3b |
| N2 10o 1.10 | 15/466 = 3.2 % | 28/466 = 6.0 % | 354/466 = 76.0 % | 466/466 = 100 % |
| N2 10o 1.50 | 19/466 | 30/466 | 353/466 = 75.8 % | 465/466 = 99.79 % |
| N2 10o 2.50 | 19/466 | 30/466 | 337/466 = 72.3 % | 464/466 = 99.57 % |
| Fe2S2 10o | 56/511 | 73/511 | 235/511 = 46.0 % | 509/511 = 99.61 % (R0's enlarged matrix re-evaluated itself: 510/511) |
| N2 14o 2.50 | 167/1620 | 45/1620 | 548/1620 = 33.8 % | 1590/1620 = 98.15 % |
**CONFLICT (DOC vs RAW):** the DOC says R3b "gives the same order in 99.6-100 % of CSFs" (line 139, repeated in the 11-13 review line 257).
That range holds for the four 10-orbital pools only. At N2 14o 2.50 A the stored record says 1,590 of 1,620 CSFs = 98.15 % (30 CSFs differ; these are the 30 labels
"n_labels_assembled" in summary_14o.csv; min overlap of those 0.9964, 2 labels below 0.999). The UCSF-overlap claim (>= 0.9964) is right; the order-identity range is not.

RAW timings (posthoc_r3/timings.jsonl), R3b ordering step: N2 10o: hamiltonian_pyci 1.42 / 1.41 / 1.68 s + pool ground state 0.010 s + two-state lowerings 0.024-0.027 s
(+ extra CSFs 0.69-0.83 s); Fe2S2 10o: 2.19 s + 0.017 s + 0.029 s (psi_ref 55.9 s there is R3a's reference, not R3b); N2 14o 2.50: "hamiltonian_and_two_state_lowerings_s" 109.8 s + extra CSFs 6.9 s
(= the DOC's "117 s"). n_pool_states 3,942 (N2 10o) / 4,033 (Fe2S2) = pool CSFs + pair-excited CSFs.

Note on "support": comparison/summary.csv has two columns: n_listed_equal (= all labels, every rule: the LISTED determinant set of each UCSF is identical under every order)
and n_support_equal (coefficients above 1e-12; differs in a few labels, e.g. R1 N2 10o 1.10: 442/466). The DOC sentence "the determinant lists are identical under every order" refers to the listed set.

### F3. CODE: precise definitions of R0, R1, R2 (PROPOSALS, commit df21872f) and R3a, R3b (post-hoc script)
Commit df21872f (2026-10-26 03:13, branch candidate-proposals): "Sector-local UCSF pair orders (--ucsf_pair_excitation_order) and their declared test plan";
touches csf_ucsf_cache.py (+7), main.py (+148/-34), select_ia_pairs_parallel.py (+107), test_suite/test_ucsf_pair_excitation_order.py (+237), runner, plan doc. (git show --stat)
Follow-ups on the branch: c70d3ecc (replicates 2-3 runner), 52455181 (results), 64c7c5ad (review 2026-11-13).

Standard-language frame. A UCSF of label b is |Phi_b(theta)> = prod_k exp(theta_k G_k) |CSF_b>, where each G_k is the anti-Hermitian generator of a PAIR (doubly-occupied -> empty,
i i-bar -> a a-bar) excitation ("pair excitation i->a"). The generators of pairs that share an orbital do not commute, so the ORDER of the product is part of the state definition.
Every rule keeps the same pair set (Ethrsh = 0 keeps every pair with a non-empty excitation space); a rule only fixes the order in which the rotations are applied.

- **R0 `global_energy_lowering`** — CODE PROPOSALS/select_ia_pairs_parallel.py:391-438 (normal branch of _process_one_csf).
  For CSF b and pair i->a: build the pair-excited CSF(s) x (prepare_UCSF_for_one_CSF, :404-410); form the bordered matrix [[H_pool, h],[h^T, H_xx]] where H_pool is
  the Hamiltonian over EVERY pool CSF (one CSF per label of the candidate pool; Step 1) and h_j = <CSF_j|H|x> for every pool CSF j (Python Helm_between_CSFs loop, :420-424);
  E0_extra = its lowest eigenvalue (:426); improve = E0_extra - E0_CSF (:427). Pairs sorted by ascending improve = largest variational energy lowering first; lowerings within
  1e-10 Ha are ties ordered by pair index (order_by_improvement, :123-134; IMPROVE_TIE_HA :95).
  Quantity: variational lowering of the pool's CSF-space ground-state energy when the single pair-excited CSF is added. Pool: ALL labels of the candidate pool.
  Matrix elements: <CSF_j|H|CSF_k> for all pool pairs (nCSF^2/2) plus <CSF_j|H|x> for every (CSF, pair, pool CSF): cost ~ nCSF x n_pairs x nCSF Python calls + one eigensolve of dimension nCSF+1 per (CSF, pair).
- **R1 `pair_pool_amplitude`** — CODE PROPOSALS/select_ia_pairs_parallel.py:137-155: "|pool amplitude| of the pair (prepare_grouped_ia_pair_amplitudes), the same for every CSF"; decreasing magnitude,
  ties within 1e-12 by pair index. Quantity: a per-pair amplitude from the pair pool (MP2/CCSD-type amplitude prior for i->a; one number per pair, label-independent).
  Pool: none (no label enters). Matrix elements: none beyond integrals behind the amplitude.
- **R2 `sector_angle_magnitude`** — same block: "|angle| the UCSF rotates the pair by (per_csf_thetas, en-csf only)"; decreasing |theta|. Quantity: the label's own EN-CSF rotation angle for that pair.
  Pool: the label only (+ the angle reference state the angles are computed from: psi_ref on that branch). Matrix elements: <x|H|x>, <CSF_b or reference|H|x>.
- **R3a `two_state_lowering_vs_reference`** — CODE MAIN/experiments/ucsf_pair_order_rules_2026-10-26/posthoc_r3/r3_pair_orders.py:6-9, 103-110, 236:
  lowering = E_ref - lowest root of [[E_ref, v^T],[v, H_xx]], v_k = <x_k|H|psi_ref>; for one extra CSF (sqrt(gap^2 + 4 v^2) - gap)/2 with gap = <x|H|x> - E_ref.
  psi_ref = the fixed angle reference (per_csf_thetas.build_seniority_reference_state; seniority 0 for N2, 10 for Fe2S2). Pool: none (the label's pair-excited CSFs + psi_ref).
  NOT orthogonalized against psi_ref (:13-14).
- **R3b `two_state_lowering_vs_pool_ground_state`** — same script :10-11, :206-207, :228, :237: same 2x2 formula with psi_ref -> psi_GS_CSF = lowest eigenvector of H over EVERY pool CSF
  (R0's Step 1 vector), E_ref -> E0_pool, v = <x|H|psi_GS_CSF> = sum_j gs_j <x|H|CSF_j>. Pool: all labels of the candidate pool, but only through ONE vector.
  Matrix elements: the pool CSF Hamiltonian (once; PyCI sparse operator over the union of determinants, :64-89) and one coupling vector per pair-excited CSF.
  i.e. R3b is R0 with the (nCSF+1)-dimensional eigenproblem replaced by its 2x2 (two-state, second-order-like) model against the frozen pool ground state.
- Diagnostic in the same script: `r0_enlarged_matrix_reevaluated` (R0's bordered matrix re-solved exactly with PyCI elements): identical order to the stored R0 in 466/466 (N2 10o x3) and 510/511 (Fe2S2). (RAW order_agreement.csv)

### F4. DOC: CHEAP/docs/unsolved/2026-11-15_cheap_pair_excitation_orders.md (read in full; needed for R3b-psi0 and for "cheapest pool")
(This is the sequel; my brief is S4 + history before 11-15, but R3b-psi0 exists only here.)
- Settings there (§2): psi_0-referenced EN-CSF angles (donors round_candidates), D_res > 1e-6 admission, exact PT without amplitude access, --enforce_spin_symmetry,
  per-state seeding, enrichment between rounds, orbital rotation in post-processing; caps pi/4 AND pi/5; R = 3; |c|^2 draws. Errors after the rotation vs FCI.
- R3b-psi0 knob value = `two_state_lowering_vs_angle_reference` (§8 line 257 commands; §3 line 88 `offline_two_state_lowering_vs_angle_reference/summary.csv`).
- §3 offline (10o, round-1 states, 512 labels): R3b-psi0 identical order in 399 / 399 / 383 of 512 CSFs (N2 1.10 / 1.50 / 2.50) and 236 of 512 (Fe2S2);
  smallest overlap with R0 at pi/4: 0.9950 / 0.7713 / 0.5628 / 0.2500 (Fe2S2); labels below 0.99: 0 / 24 / 51 / 190. At pi/5: 0.9950 / 0.9088 / 0.8117 / 0.5028; 0 / 22 / 42 / 189.
  => in round 1 R3b-psi0 IS R3a of 10-26 (same numbers as posthoc_r3 capped: N2 10o 1.50 0.7713 / 24; 2.50 0.5628 / 52 vs 51; Fe2S2 0.2500 / 190) — the angle reference in round 1 is psi_ref.
  "R3b-psi0 fails on the states it actually changes": vs R0's rebuilds of the same exported psi_0 (rounds 2-3) smallest overlaps 0.23-0.67 (N2), 0.23-0.48 (Fe2S2), 136-418 admitted states below 0.99 per pool.
  "The declared design did not run it end to end; the owner's amendment did (§4), and it fails there too."
- §4 end to end 10o, 5 replicates, paired ratio error_order / error_R0:
  | R3b-psi0 | N2 10o | pi/4 | 6/12 cells in [0.95,1.05] | worst median 2.448 | Jaccard min 0.966 | fail |
  | R3b-psi0 | N2 10o | pi/5 | 9/12 | 1.095 | 0.975 | fail |
  | R3b-psi0 | Fe2S2 | pi/4 | 0/5 | 1.589 | 0.948 | fail |
  | R3b-psi0 | Fe2S2 | pi/5 | 3/5 | 1.108 | 0.955 | fail |
  Median error at 1e7 shots: Fe2S2 pi/4: R0 0.448 mHa, R3b-psi0 0.699 mHa (R3b 0.448, diagonal gap 0.239); Fe2S2 pi/5: all 0.203 mHa. Median determinants at 1e7 Fe2S2 pi/4: R3b-psi0 12,426 vs R0 13,094 vs diagonal gap 14,596.
  §1: "R3b-psi0 is worse than R0 where it differs (Fe2S2 pi/4: x1.38-1.59 at 1e4-1e7, 0 of 5 replicates below R0)."
- §8: "R3b-psi0 at 14o (not started)" — cancelled by the owner 23:25 on 11-15. So R3b-psi0 ran end to end ONLY at 10 orbitals (N2 10o x3 geometries, Fe2S2 10o), both caps, 5 replicates.
- §10 one-sided re-score: R3b-psi0 worse than R0 (median > 1.05) in 6 (pi/4), 2 (pi/5) of 12 N2 10o cells; 5 (pi/4), 2 (pi/5) of 5 Fe2S2 cells; 14o not run.
- §10 "On-demand building": "R0, R0-exact-fast and R3b need the pool Hamiltonian (all K labels; K ~ 2^(n-1) at half filling without a seniority cap), so they do not qualify.
  Of the local orders tested, only the diagonal gap comes close". New local order two_state_lowering_vs_own_csf (launched 02:09-02:16 on 11-16, results not in the doc).
- §10 cost: R0-exact-fast "O(K^3 + K^2 * Pbar) instead of O(K^3 * Pbar)" (K = pool labels/CSFs, Pbar = mean pairs per CSF).
- §1: R3b "is needed only where the pool Hamiltonian cannot be diagonalized (Fe2S2 22e16o, 30,827 states)".
- §5 14o screened pi/4: R3b 9/9 cells in band, worst median 1.007; at 2.50 A 0-1.4 % ABOVE R0 in every replicate (0/3 below in all three budget cells). R0-exact-fast: per-replicate ratios 0.991-1.001.
- §5 14o offline (pools here are 1,492 / 1,627 / 1,753 CSFs, different from the 10-26 pools 1,432 / 1,544 / 1,620): R3b identical order 1,480/1,492; 1,615/1,627; 1,728/1,753 (= 99.2 %, 99.3 %, 98.6 %).

### F5. CODE: the order rules as implemented in CHEAP (head 76f8c1a5), CHEAP/ucsf_pair_excitation_orders.py
- Module docstring :1-29 defines every rule. Knob values :42-51. `ORDERS_NEEDING_POOL_HAMILTONIAN = ("global_energy_lowering_from_secular_equation", "two_state_lowering_vs_pool_ground_state")` (:53).
- R0 (:5-9): Delta_b(ia) = lambda_min [[H_P, h],[h^T, eps]] - E_0, h_c = <Phi_c|H|Phi_b^ia>, eps = <Phi_b^ia|H|Phi_b^ia>; "It costs K * P bordered problems with Python Slater-Condon elements (bug ledger O-32)".
- R0-exact-fast `global_energy_lowering_from_secular_equation` (:11-13, :162-191, :305-319): one eigh of dense H_P (K x K), per pair the root of lambda - eps = sum_m g_m^2/(lambda - E_m), g = X^T h, by 80 bisection steps.
  Needs: H_P over ALL pool CSFs (state_couplings(list_CSF, list_CSF), :306), couplings of every pair-excited CSF to every pool CSF (:310), dense eigh (:314).
- R3b `two_state_lowering_vs_pool_ground_state` (:14, :320-326): lowest eigenpair of H_P only (sparse, lowest_eigenpair), then two-state lowering with v = couplings @ ground_state. Still needs H_P and every pair coupling row.
- diagonal_energy_gap (:15, :328-332): ascending eps - <Phi_b|H|Phi_b>; needs only the label's CSF and its pair-excited CSFs (diagonals).
- two_state_lowering_vs_own_csf (:16-18, :333-338, :208-220): two-state lowering of Phi_b^ia against Phi_b with coupling (ia|ia) from the FCIDUMP; "Sector-local: it needs nothing beyond the label, so it can order a label built on demand."
- fermi_level_distance (:19-21, :236-243): ascending (i_F - i) + (a - a_F) in orbital index; label-local, no matrix element; energy-ordered frames only.
- uniform_random (:22, :228-233): seeded per label bitmask; label-local, null distribution.
- **R3b-psi_0 `two_state_lowering_vs_angle_reference`** (:23-25, :339-348, :270-281): "the two-state lowering of each pair-excited CSF against the state the angles are referenced to:
  psi_ref for the round-1 states, the round's psi_0 for the states the psi_0-referenced angles rebuild (psi0_referenced_angles). It needs no pool solve."
  Implemented with ORTHOGONALIZATION of the pair-excited CSF against the reference (generalized_two_state_lowerings, s = <x|psi>), unlike R3a of 10-26
  (r3_pair_orders.py:13-14: "NOT orthogonalized"). Matrix elements: <x|H|psi>, <x|H|x>, <psi|H|psi>, <x|psi>. Pool: no label pool; one reference vector (psi_ref or psi_0, D determinants).
  => R3a (10-26) and R3b-psi0 round 1 (11-15) are the same idea (reference = psi_ref); they differ by the orthogonalization and by the angle convention of the branch.
  Their round-1 offline numbers agree: posthoc_r3 "capped" R3a N2 10o 1.50: min 0.7713 / 24 below 0.99; 2.50: 0.5628 / 52; Fe2S2 0.2500 / 190  vs  11-15 §3 R3b-psi0 pi/4: 0.7713 / 24; 0.5628 / 51; 0.2500 / 190.
- Cost structure in code: state_couplings builds a PyCI wave function over the UNION of determinants of the row states plus every column determinant (:112-155). For the pool rules the columns are every pool CSF.
  Every rule asserts one pair-excited CSF per pair (:298-300).

### F6. RAW spot-check: R3b-psi0 end to end (MAIN/experiments/cheap_pair_excitation_orders_2026-11-15/end_to_end_analysis/cells.csv, pairs.csv)
Snippet: order_pool_history/spot_r3b_psi0.py (read-only pandas).
- Where it ran: rule `two_state_lowering_vs_angle_reference` appears ONLY for families fe2s2_10o and n2_10o (caps fifth_pi and quarter_pi; N2 geometries 1.10 / 1.50 / 2.50 A), 5 replicates each.
  No n2_14o row; no end_to_end/n2_14o_*__two_state_lowering_vs_angle_reference directory exists (RAW ls of end_to_end/). => 10 orbitals only. Confirms DOC §8 ("R3b-psi0 at 14o (not started)").
- Fe2S2 (10e,10o), pi/4 cap, R = 3, |c|^2 draws, 5 replicates, ratio = error(R3b-psi0) / error(R0 rerun), after rotation, per replicate:
  | shots | per-replicate ratios | median | replicates below R0 | median error R3b-psi0 (mHa) | median error R0 (mHa) | median dets R3b-psi0 / R0 |
  | 1e3 | 1.084 / 1.224 / 1.112 / 1.135 / 0.898 | 1.112 | 1/5 | 0.730 | 0.648 | 6,267 / 6,267 |
  | 1e4 | 1.363 / 1.383 / 1.392 / 1.489 / 1.373 | 1.383 | 0/5 | 0.738 | 0.535 | 10,138 / 10,150 |
  | 1e5 | 1.589 / 1.690 / 1.698 / 1.555 / 1.444 | 1.589 | 0/5 | 0.679 | 0.414 | 11,696 / 12,136 |
  | 1e6 | 1.537 / 1.547 / 1.534 / 1.539 / 1.545 | 1.539 | 0/5 | 0.696 | 0.452 | 12,250 / 12,934 |
  | 1e7 | 1.562 / 1.527 / 1.560 / 1.548 / 1.560 | 1.560 | 0/5 | 0.699 | 0.448 | 12,429 / 13,094 |
  min admitted-label Jaccard 0.948. => DOC "x1.38-1.59 at 1e4-1e7, 0 of 5 below R0" and "0.699 vs 0.448 mHa at 1e7" VERIFIED from the CSV.
  Note: R3b-psi0's error does not fall with shots at pi/4 (0.73 -> 0.70 mHa from 1e3 to 1e7): a floor, as R0's 0.448 mHa floor (O-36 family).
  Minor DOC/RAW mismatch: DOC §4 says median determinants 12,426 for R3b-psi0 at 1e7; pairs.csv median over 5 replicates is 12,429.
- Fe2S2 pi/5: ratios median 1.017 (1e3), 1.089 (1e4; 0/5 below), 1.108 (1e5; 1/5), 1.040 (1e6; 0/5), 1.000 (1e7; per replicate 1.000 / 1.001 / 0.998 / 0.998 / 1.001). Error 0.203 mHa at 1e7 for both.
- N2 10o pi/4, median ratio (k/5 below R0): 2.50 A 1e4 1.795 (0/5), 1e5 2.448 (1/5; replicates 2.660 / 2.448 / 2.625 / 2.394 / 0.905), 1e6 0.976 (3/5), 1e7 1.052 (2/5);
  1.50 A 1e5 1.158 (1/5), 1e7 1.244 (1/5); 1.10 A all within 0.979-1.051. N2 10o pi/5: worst median 1.095 (2.50 A 1e7, 2/5), 0.925 (2.50 A 1e5, 5/5 below).
- Controls on the same Fe2S2 cells: R3b and R0-exact-fast: median ratio 1.000, all_energies_identical = True in all 10 cells (both caps, 5 budgets, 5 replicates).
  diagonal_energy_gap at pi/4: 0.944 / 0.729 / 0.639 / 0.535 / 0.534 (1e3..1e7), 5/5 below R0 at every budget.

### F7. RAW spot-check: 10-26 end-to-end failures of R1 and R2 (analysis/table_rule_vs_r0.csv, analysis/runs_all.csv)
Snippet: order_pool_history/spot_1026.py. Settings of these runs (DOC §5): R = 3, D_res > 1e-4 Ha^2, exact PT without amplitude access, spin targeting on, FIXED-reference EN-CSF angles,
NO angle cap, NO orbital rotation, |c|^2 draws. Error = final E - FCI in mHa. 222 rule-vs-R0 rows: 159 pass, 63 fail (energy); min admitted-label Jaccard 0.932 (matches DOC).
Pass counts recomputed = DOC table exactly (R1: 10/15.6/6, 5/15.6/6, 10/15.3/6, 15/15.6/6, 9/9, 6/9, 3/9; R2: 15/15.6/6, 5/15.4/6, 5/15.3/6, 15/15.6/6, 9/9, 6/9, 6/9).

Baseline policy (existing envelope), error_rule / error_R0 per replicate (1/2/3 at 10o; replicate 1 only at 14o), with errors in mHa where decisive:
| cell | shots | R1 ratio | R2 ratio |
| N2 10o 1.10 A | 1e5 | 1.097 / 1.015 / 0.993 (R0 1.018 / 0.895 / 1.113 mHa) | 1.033 / 1.019 / 0.978 |
| | 1e6 | 1.012 / 0.999 / 1.017 | 1.013 / 0.993 / 1.001 |
| | 1e7 | 0.994 / 0.998 / 0.992 | 0.998 / 0.998 / 0.992 |
| N2 10o 1.50 A | 1e5 | 0.997 / 0.980 / 0.991 (R0 3.840 / 4.672 / 4.372 mHa) | 1.198 / 1.002 / 0.862 (+0.759 / +0.009 / -0.604 mHa) |
| | 1e6 | 1.145 / 1.016 / 1.049 (+0.350 mHa rep 1) | 1.037 / 1.015 / 1.054 |
| | 1e7 | 1.062 / 1.005 / 1.048 | 0.823 / 1.049 / 1.049 |
| N2 10o 2.50 A | 1e5 | 1.003 / 1.138 / **4.557** (R1 9.664 vs R0 2.121 mHa, rep 3: +7.543 mHa) | 0.927 / 0.876 / 0.831 (all BELOW R0) |
| | 1e6 | 0.862 / 0.995 / 0.966 | 0.847 / 0.968 / 0.903 (all below) |
| | 1e7 | 1.023 / 1.051 / 1.035 | 1.000 / 0.965 / 0.986 |
| Fe2S2 10o | all | 1.007 / 1.007 / 1.000 at 1e5; 1.000 otherwise | 1.000 in every run |
| N2 14o 1.10 A | 1e5; 1e6; 1e7 | 0.989; 1.002; 0.998 | 1.004; 1.004; 1.003 |
| N2 14o 1.50 A | | 1.027; 0.968; 1.071 (+0.432 mHa at 1e7, R0 6.090) | 1.008; 1.001; 1.102 (+0.620 mHa at 1e7) |
| N2 14o 2.50 A | | **1.372** (24.284 vs 17.706 mHa, +6.578); 1.023; 1.123 (+1.180 mHa) | 0.957; 0.996; 1.056 (+0.539 mHa) |
=> DOC outlier values VERIFIED (9.664 vs 2.121 mHa; 24.28 vs 17.71 mHa).
Largest worsening vs R0 per (cell, rule) over all policies and replicates (mHa): R1: N2 10o 1.10 +0.099; 1.50 +0.352; 2.50 +7.543; Fe2S2 +0.021; 14o 1.10 +0.009; 1.50 +0.432; 2.50 +6.578.
R2: N2 10o 1.10 +0.034; 1.50 +0.769; 2.50 +0.0001 (never worse); Fe2S2 0; 14o 1.10 +0.018; 1.50 +0.620; 2.50 +0.539.
OBSERVATION (mine, RAW): the declared 10-26 rule was TWO-sided (|dE| <= max(5 %, 0.05 mHa)). Under the owner's later one-sided reading (better than R0 is never a miss; DOC 11-15 §10),
R2's N2 10o 2.50 A "fails" are all below R0 (7 of 9 replicate cells by > 5 %), so R2's one-sided misses are N2 10o 1.50 (1.198 at 1e5 rep 1; 1.054 at 1e6 rep 3) and N2 14o 1.50 / 2.50 at 1e7 (1.102 / 1.056, one replicate each).
R1 still fails one-sided: the 4.557 and 1.372 outliers trace to one closed-shell determinant (structural, DOC lines 175-180). Nobody re-scored the 10-26 table one-sided; these runs use superseded settings (no cap, fixed reference, D_res 1e-4, no rotation).
Fe2S2 10-26 is a NULL test: all 63 runs give 2.9575 mHa (2.9787 in two R1 runs at 1e5); 57/63 runs have exactly 2,732 determinants = all determinants of the 19 admitted labels of a 512-label pool. It cannot rank orders.
(Compare 11-15 Fe2S2 at D_res > 1e-6 with psi_0-referenced capped angles: 12,000-15,000 determinants and errors 0.2-0.7 mHa; there Fe2S2 DOES discriminate orders.)

### F8. RAW (new read-only check, mine): does the order depend on the pool? Screened vs unscreened pool at N2 (10e,14o), R0-exact-fast, pi/4
No document reports a test in which the pool that sets the order was varied (grep of the 10-26 report, 11-15 report, 11-15 handoff, DECLARED_DESIGN.md: nothing on "proposed labels only" as a pool).
The only natural experiment on disk: MAIN/experiments/cheap_pair_excitation_orders_2026-11-15/ucsf_cache_n2_14o/ holds, for each geometry, an R0-exact-fast UCSF cache built on the
CSF-span-screened pool and one built on the unscreened pool (8,100 labels), same cap (pi/4, key field en_csf_angle_cap_magnitude = None), round-1 states.
Snippet: order_pool_history/pool_dependence_14o.py (memory-mapped dets.npy, coeffs.npy, manifest offsets; labels matched by open-shell pattern; < 2 s each).
| geometry | screened entry (labels) | unscreened entry (labels) | shared labels | determinant lists differ | min |<U_scr|U_unscr>|^2 | labels < 0.99 | labels < 0.999999 |
| 2.50 A | ...abc3aaf1 (1,753) | ...7fbbad46 (8,100) | 1,753 | 0 | 0.999285 (one seniority-4 label) | 0 | 1 |
| 1.50 A | ...d201bcf6 (1,627) | ...7ce3fef1 (8,100) | 1,627 | 0 | 1.000000 | 0 | 0 |
| 1.10 A | ...5263450c (1,492) | ...d72c2d5b (8,100) | 1,492 | 0 | 0.999998 | 0 | 2 |
Reading: enlarging the order pool from ~1,500-1,750 to 8,100 labels changes no shared label's round-1 UCSF beyond 7e-4 in overlap. So R0-exact-fast's order is insensitive to THIS pool change.
CAVEAT (must travel with the number): the screened pool is not a tractable or arbitrary sub-pool. It is selected by the CSF-span screen (a ground-state-informed filter, needs a solve over the whole CSF span),
so this does not test "proposed labels only" (a psi_0-connected, round-dependent subset). It shows only that labels the screen drops do not influence the order of the labels it keeps.
Not a test of energies; state-level only; round-1 states only.

### F9. CODE: details that qualify F8 and the R1 / R3b-psi0 definitions
- CSF-span screen (CHEAP/csf_span_screen.py:1-9): "A CSF whose open-shell pattern has the wrong point-group symmetry has exactly zero weight in that ground state ... so a threshold just above zero
  drops only states that cannot contribute". => The screened pool = the labels of the ground state's point-group symmetry. A pair move keeps the label, hence the symmetry, so a pair-excited CSF
  couples only to same-symmetry pool CSFs: H_P is block diagonal and the dropped block cannot change a kept label's lowering. F8's agreement is therefore EXPECTED BY SYMMETRY and is
  NOT evidence that a smaller same-symmetry pool (e.g. proposed labels only) would reproduce the order. (The one label at 0.999285 at 2.50 A is unexplained; plausible cause: near-tie; not checked.)
- R1's "pool amplitude" (PROPOSALS/utilcsf.py:1138-1168): with pair_amplitude_source "en-csf" the pair pool is the MP2 pool ("uses the MP2 pool here"), i.e. the orbital-energy-denominator MP2
  amplitude of the pair double excitation i i-bar -> a a-bar; "sorted by increasing ampld magnitude". So R1 = decreasing |t_MP2(ii->aa)|, one number per orbital pair, the same for every label.
- R3b-psi0 in rounds >= 2 (CHEAP/psi0_referenced_angles.py:140-145, :305-327; main.py:2083 `reorder_pairs_against_psi0=args.ucsf_pair_excitation_order == "two_state_lowering_vs_angle_reference"`):
  "Each rebuilt state's pair rotations are applied in decreasing two-state lowering of their pair-excited CSF x against psi_0, E_0 - lowest root of [[E_0, <x|H|psi_0>],[<x|H|psi_0>, <x|H|x>]]
  (the angle rows' H_ref_csf_ia and E_csf_ia; x lies outside the bag, so it is orthogonal to psi_0), ties by pair index."
  It REUSES the matrix elements the psi_0-referenced EN-CSF angles already compute (no extra Hamiltonian work). "a row without them has no coupling: lowering 0" (:307, :317-320):
  every pair whose pair-excited CSF does not couple to psi_0 gets lowering 0 and falls back to pair-index order. (Whether this fallback explains its failures was not analysed in any document: GAP.)
  Applies to the rebuilt states only = the candidates H connects to psi_0 each round (class docstring :124-126); round-1 states use psi_ref (ucsf_pair_excitation_orders.py:339-348).
- Cache key: the order enters the UCSF cache key only when not the default (CHEAP/csf_ucsf_cache.py:169-191), so each order has separate cache entries.
- Flat draws (CHEAP/utils_sample_reallocation_optimized.py:633-634): `if flat_sampling_within_each_state: probs = np.full(len(probs), 1.0 / len(probs))`;
  help text (CHEAP/main.py:1405-1409): "Draw each state's shots with probability 1/n over the n determinants it lists, whatever their amplitudes, instead of |c|^2 (a classical control: no prepared state)."
  The states are still built by the same warm-up in the code today (flat only replaces the probability vector); "no preparation is needed" is a statement about what the result depends on, not about what the code skips.

