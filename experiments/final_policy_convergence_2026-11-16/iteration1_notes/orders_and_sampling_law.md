# Independent verification: pair-excitation orders and sampling law (10 orbitals)

Verifier notes, started 2026-11-16. Read-only on MAIN / CHEAP / PROPOSALS.
Helper scripts: `orders_and_sampling_law/` next to this file.

Conventions: error = E_after - E_FCI in mHa (after the orbital rotation) unless "before rotation" is stated
(then E_before - E_FCI). Ratios always numerator / denominator. "exact PT" for method en.

Status log (appended as results arrive)
---------------------------------------
- [start] notes file created; pair-order study arms listed (fifth_pi arms present for n2_10o and fe2s2_10o).

## Raw records read (pair-order study)
Script `orders_and_sampling_law/collect_orders.py` read every post-processing record (config.read_only = True, rotation_info.E_after / E_before,
"Total SDs (pre-split-spins)", config.seed) under MAIN/experiments/cheap_pair_excitation_orders_2026-11-15/end_to_end/{n2_10o,fe2s2_10o}__*:
1565 records, all status success, all R = 3. N2 10o budgets 1e4, 1e5, 1e6, 1e7 shots x 3 geometries = 12 cells; Fe2S2 budgets 1e3 ... 1e7 = 5 cells.
5 replicates for the named orders, 3 for uniform_random seeds. Seeds: every (cell, replicate) of every order has the SAME config.seed as R0
(0 mismatches). FCI energies = FCI_HA constants of CHEAP/experiments/analyze_cheap_pair_excitation_orders_end_to_end.py lines 36-41.
All rotations report n_macro = 20, converged = False (checked on the first record; rotation is the 20-iteration capped one).
Full output: `orders_and_sampling_law/o1_o2_o3_fifth_pi.txt`.

## O1 (pi/5, R = 3, 5 replicates, ratio error(order)/error(R0) same seed, after rotation) -- REPRODUCED from raw
- two_state_lowering_vs_own_csf / R0: cell medians > 1.05 in 5 of 12 N2 10o cells:
  1.10 A 1e4 shots 1.057; 1.10 A 1e6 1.061; 1.50 A 1e5 1.078; 1.50 A 1e6 1.068; 2.50 A 1e7 1.086. Fe2S2: 0 of 5 (0.986, 0.954, 1.048, 0.981, 1.001).
- diagonal_energy_gap / R0: 2 of 12 N2 cells: 2.50 A 1e6 1.053, 2.50 A 1e7 1.123. Fe2S2 0 of 5.
- fermi_level_distance / R0: 2 of 12 N2 cells: 1.10 A 1e5 1.087, 2.50 A 1e7 1.054.
- BEFORE the rotation (E_before): own_csf 3 of 12 N2 cells > 1.05 (not 5); diag gap 2 of 12; fermi 2 of 12.
  Fe2S2 before rotation: own_csf and diag gap 1 of 5 cells > 1.05: 1e3 shots median 1.186 (after rotation 0.986). So the rotation hides a
  difference at Fe2S2 1e3 shots, and on N2 it creates 2 of the own_csf "worse" cells (1.50 A 1e5: 1.031 before -> 1.078 after; 1.50 A 1e6: 1.036 -> 1.068).
- Context that weakens "5 of 12" as evidence against own_csf: uniform_random orders (3 replicates) exceed 1.05 in 1, 5, 5, 3, 4 of 12 cells
  (seeds 1..5), and R0 against itself exceeds in 3 of 12 (O2).

## O2 (R0 vs itself, cyclic next-replicate pairs, pi/5) -- REPRODUCED from raw
- N2 10o: cyclic median > 1.05 in 3 of 12 cells (1.10 A 1e4: 1.108; 1.10 A 1e6: 1.074; 1.50 A 1e5: 1.081). Single ratios span 0.629 to 1.709 (60 ratios).
- Fe2S2 (not in the claim): 1 of 5 (1e3 shots, 1.086); single ratios 0.671 to 1.389.
- Caveat: cyclic pairs reuse each replicate once as numerator and once as denominator, so the 5 ratios multiply to 1; the median is not the
  median of 5 independent pairs.

## O3 (rule ii: worse = cell median > largest ratio R0 shows against itself in that cell), pi/5, after rotation -- NEW NUMBERS
Two readings of "largest ratio": (c) the 5 cyclic pairs used by r0_seed_noise.csv; (a) all 20 ordered pairs of the 5 replicates.
| order | pool | rule (i) worse | rule (ii), cyclic bound | rule (ii), all-pairs bound |
| own_csf | N2 10o | 5/12 | 1/12 (2.50 A 1e7: 1.086 > 1.065) | 0/12 (bound 1.121) |
| own_csf | Fe2S2 | 0/5 | 0/5 | 0/5 |
| diagonal_energy_gap | N2 10o | 2/12 | 1/12 (2.50 A 1e7: 1.123 > 1.065) | 1/12 (1.123 > 1.121, margin 0.002) |
| diagonal_energy_gap | Fe2S2 | 0/5 | 0/5 | 0/5 |
| fermi_level_distance | N2 10o | 2/12 | 0/12 | 0/12 |
(fermi_level_distance has no Fe2S2 arm.) No cell is "unresolved" by replicate count: R0 has 5 replicates in all 17 cells.

### Decisive cell for O1/O3: N2 2.50 A, 1e7 shots, pi/5 (all from raw records)
R0 errors (mHa, replicates 1-5): 0.24169 0.22692 0.22136 0.24813 0.24263. Largest R0/R0 ratio: cyclic 1.065 (rep 1 / rep 2); all ordered pairs 1.1209 (rep 4 / rep 3).
- own_csf errors 0.26310 0.24633 0.24738 0.23442 0.25847 mHa; ratios own_csf / R0 = 1.089 1.086 1.118 0.945 1.065; median 1.0855.
  Ratio of the two arms' median errors (unpaired) = 1.024; ratio of means 1.058.
- diagonal_energy_gap errors 0.27141 0.28170 0.24273 0.29267 0.25248 mHa; ratios 1.123 1.241 1.097 1.180 1.041; median 1.1230 (5 of 5 above 1).
  Ratio of medians 1.123; ratio of means 1.136. Against the all-pairs bound 1.1209 the margin is 0.002 -> verdict hinges on the pairing convention.
- fermi_level_distance errors 0.25913 0.22754 0.23327 0.26468 0.23558 mHa; ratios 1.072 1.003 1.054 1.067 0.971; median 1.054; ratio of medians 0.975.
Before rotation the same cell gives own_csf 1.089, diag gap 1.121, fermi 1.057: the rotation does not create or hide this one.

Bit-identical E_after against R0 at the same seed (pi/5): global_energy_lowering_from_secular_equation 60/60 (N2) and 25/25 (Fe2S2);
two_state_lowering_vs_pool_ground_state 20/60 (N2), 25/25 (Fe2S2); every other order 0. So for own_csf, diag gap, fermi the "same seed" pairs
are NOT common random numbers in any run (the draws differ), consistent with compare()'s own docstring in the analysis script.

## O4 (Fe2S2, pi/5) -- REPRODUCED from raw
- own_csf vs diagonal_energy_gap, same seed: E_after identical (as printed, 1e-10 Ha) in 22 of 25 runs; E_before identical in the same 22; dimension
  identical in the same 22. The 3 that differ: 1e5 shots replicate 5 (dE_after 9e-6 mHa, dims 13,944 vs 13,924 determinants), 1e6 shots replicates 1 and 4
  (dE_after 6.4e-5 mHa, dims 14,918 vs 14,898 and 14,912 vs 14,892 determinants) -- always 20 determinants apart.
- Errors after rotation at 1e7 shots, all orders, all replicates (mHa): R0 0.2029-0.2034; secular-equation 0.2029-0.2034; pool-ground-state 0.2029-0.2034;
  angle-reference 0.2029-0.2030; own_csf 0.2031; diag gap 0.2031; uniform_random seeds 1-5: 0.2042-0.2043, 0.2041, 0.2039-0.2044, 0.2032-0.2033, 0.2056-0.2061.
  Overall span 0.2029 to 0.2061 mHa -> "0.203-0.206" reproduced. Before rotation 0.2070-0.2103 mHa.
- Attack: the 0.2056-0.2061 end of the span is one random-order seed (seed5), i.e. a random order is about 0.003 mHa (1.5 %) above R0 at 1e7 shots;
  the spread within an order (0.0005 mHa) is 5x smaller than that between orders, so "every order ends at the same place" is true to 1.5 %, not to the noise.
  "Bit-identical" is at the 10-decimal precision of the record; dims confirm it. The 22/25 identity says the two orders coincide on almost every
  drawn label of Fe2S2 -> on Fe2S2 own_csf and diag gap are one experiment, not two independent confirmations.

## O5 (flat draws vs |c|^2 draws, headline arm, pi/4, same seed) -- REPRODUCED from raw; scope caveats
Raw: `collect_flat.py` read every post-processing record (read_only = True, method en, no amplitude access, split spins off, rotation analytical max 20,
spin targeting on, admission support_residual_norm 1e-6, angle reference previous_round_psi0, donors round_candidates -- all identical between the two arms)
of the flat arm (..._spin_admission_Dres_1e-6_psi0_angles_flat_draws_within_each_state, flat_sampling_within_each_state = True) and the |c|^2 arm
(..._support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates). 3 replicates, R = 3 and 5. Full output `o5.txt`.
All 96 derived headline pairs of tables/paired_cells.csv match my raw values to 2e-16 (mHa, SDs) and carry the same seed in both arms.
- Flat lower error: N2 10o 72 of 72 pairs after rotation AND 72 of 72 before rotation. Fe2S2: 24 of 24 at 1e4-1e7 shots (after and before).
  The derived table drops the Fe2S2 1e3-shot records that exist in both arms: with them 30 of 30 after rotation, 28 of 30 before rotation
  (R = 3, 1e3 shots: flat / |c|^2 before rotation = 0.964, 1.047, 1.154; after = 0.871, 0.886, 0.842).
- Determinants flat / |c|^2 (ratio of 3-replicate means) over the 24 N2 10o cells: 1.472 (1.50 A, R = 5, 1e7 shots) to 5.687 (1.10 A, R = 5, 1e4 shots).
  Per replicate 1.450 to 5.978. Fe2S2: 1.04 to 1.28.
- Same number of determinants (log-log interpolation in SDs of geometric-mean errors), R = 3:
  N2 1.10 A: 2.936 (at the |c|^2 1e7-shot point, 8,347 SDs) and 3.283 (at the flat 1e4-shot point, 8,007 SDs);
  N2 1.50 A: 1.376 (|c|^2 1e7 point, 10,148 SDs) and 2.159 (flat 1e4 point, 8,859 SDs). Error flat / |c|^2.
- ATTACKS
  1. The two curves overlap in SDs at ONE place per geometry: the flat curve's SMALLEST budget (1e4 shots) against the |c|^2 curve's LARGEST (1e7 shots).
     The two numbers per geometry are two interpolations around that single overlap, not two independent points. At N2 2.50 A (R = 3) and at
     every geometry for R = 5 there is no overlap, so "worse at equal determinants" is untested there. In shots the same comparison is 1e4 flat vs 1e7 |c|^2.
  2. Reverses on Fe2S2 (same interpolation, my computation from raw): flat / |c|^2 at equal SDs = 0.71, 0.73, 0.58, 0.57 (R = 3, at the |c|^2 points
     1e4..1e7 shots) and 0.42, 0.37, 0.35, 0.34 (R = 5). But this Fe2S2 |c|^2 arm is the pi/4 one with the known 0.45 mHa floor (O7 compares to pi/5).
  3. Saturation: at N2 10o the flat dimension stops growing after 1e5 shots (1.10 A R = 3: 13,919 -> 14,263 -> 14,350 SDs for 1e5 -> 1e6 -> 1e7 shots;
     errors 0.003 -> 0.0018 -> 0.0016 mHa). So above 1e5 shots flat = "every listed determinant of every admitted label": 72/72 is partly a statement that
     exhausting the lists beats sampling them at 10 orbitals, and it is the same comparison repeated at 3 budgets, not independent evidence.
  4. Same seed is not common random numbers here either (different law -> different draws); with error ratios 0.0001-0.24 on N2 that does not matter.
  5. Nothing is hidden by the rotation on N2 (before-rotation ratios within the same order of magnitude; 72/72 both ways).

## O6 (can flat-draw results depend on the cap or the pair order?) -- code read + cached states checked; claim PARTLY right
Code (CHEAP, head 76f8c1a5):
- utils_sample_reallocation_optimized.py 628-646: per state probs = |c|^2, and if flat_sampling_within_each_state: probs = 1/len(list). Draw (795-800):
  state_rng = default_rng([per_state_seed, round, i_state]); indices = state_rng.choice(len(probs), size=budget[uid], p=probs);
  determinant = det_decimals[index]. So a flat draw depends on (seed, round, state index, state budget, list LENGTH) and maps an index to a
  determinant through the list ORDER. The coefficient values are not read by the draw.
- utilcsf.make_UCSF_state concatenates the excitation-space states in order (no sort, no pruning of zero coefficients);
  make_pair_ex_space_fast builds that space from the pair list it is given: sorted(pairs, key=hole)[::-1] (stable sort, so pairs sharing a hole
  keep the REVERSED input order), list_vmo in first-appearance order, itertools.product over the per-hole groups, first duplicate kept.
  -> the SET is order-independent, the list ORDER depends on the pair order. select_ia_pairs_parallel._pair_excitation_space_in_order /
  main.compute_pair_selection pass the pairs in their final (rule) order. The cap never enters (orders are angle-free; psi_0 rebuild
  "only the (angle, generator) pairs are permuted: the excitation-space basis, hence the support and its order, stays the pair selection's").
Cached states of the pair-order study (manifest.json decimals/offsets, coeffs.npy; script o6_cache_orders.py, output o6_cache_orders.txt),
compared with R0 pi/5, 512 states, 63,504 listed determinants (= the whole 10o determinant space; lists are disjoint):
| pool | compared entry | same determinant SET | same list ORDER | positions holding the same determinant |
| N2 1.10 A | R0 at pi/4, pi/3, pi/6 | 512/512 | 512/512 | 100 % |
| N2 1.10 A | diagonal_energy_gap pi/5 | 512/512 | 276/512 | 79.6 % |
| N2 1.10 A | own_csf pi/5 | 512/512 | 186/512 | 69.8 % |
| N2 1.10 A | fermi_level_distance pi/5 | 512/512 | 432/512 | 92.6 % |
| N2 1.10 A | secular equation pi/5 | 512/512 | 512/512 | 100 % |
| N2 1.10 A | pool ground state pi/5 | 512/512 | 512/512 | 100 % |
| N2 1.10 A | uniform_random seeds 1-5 pi/5 | 512/512 | 91-108/512 | 55-57 % |
| N2 2.50 A | R0 at pi/4, pi/3, pi/6 | 512/512 | 512/512 | 100 % |
| N2 2.50 A | diag gap / own_csf / fermi pi/5 | 512/512 | 261 / 242 / 448 of 512 | 79.8 / 76.2 / 94.4 % |
| N2 2.50 A | pool ground state pi/5 | 512/512 | 510/512 | 99.9 % |
| Fe2S2 | R0 at pi/4, pi/3, pi/6 | 512/512 | 512/512 | 100 % |
| Fe2S2 | diag gap / own_csf pi/5 | 512/512 | 79 / 80 of 512 | 50.2 / 50.3 % |
| Fe2S2 | secular equation, pool ground state pi/5 | 512/512 | 511/512 | 100.0 % (rounded) |
So: across CAPS (same order) the list and its order are identical -> same seed + same budgets = the same determinants drawn.
Across ORDERS the set is identical but the list order is not -> same seed draws other determinants: statistically equal, not bit-identical.
(Remaining question, checked next: do the BUDGETS of a flat run depend on the coefficients through the exact-PT scorer / admission / rebuild?)
N2 lists contain exact-zero coefficients: 7,852 of 63,504 listed determinants at 1.10 A (129 of 512 states), 5,720 at 2.50 A; Fe2S2 none.
Flat draws give those determinants the same 1/n as the rest; |c|^2 draws never return them.

### O6 continued: do a flat run's BUDGETS read the coefficients? (code read, CHEAP head)
- Admission score support_residual_norm = residual @ residual over the support: coefficient-free (utils_sample_reallocation_optimized.py 1057-1062).
  two_state_energy_lowering (1072-1077) and capture_fraction DO read coefficients and <U|H|U> -> a flat run with that admission scorer would depend on angles.
- Exact PT scorer without amplitude access: sampling_prob = 1.0 for every unseen listed determinant (line 1260) -> coefficient-free. With amplitude access it
  would read snap.probabilities, which in flat mode are 1/n (also coefficient-free).
- _replace_state (255-272): rebuilt psi_0-referenced states keep "same support in the same order"; under flat the probabilities stay 1/n.
=> For the configuration of the records (support_residual_norm admission, exact PT without amplitude access, R0 order) a flat run reads only each
   label's determinant list and its order. What stays identical:
   * across angle caps, same pair order: lists, list order, random indices, drawn determinants, budgets, energies (bit-identical expected; not
     tested by a run -- no flat record at a cap other than pi/4 exists at 10 orbitals);
   * across pair orders: each label's determinant SET and list LENGTH, the random index stream for a given (seed, round, state index, budget), and
     the round-1 draw only where the list order coincides. The index -> determinant map differs (20-50 % of positions at 10o), so drawn determinants,
     later budgets and energies differ: equal in distribution, not bit-identical. Floating-point summation order of the scorer also follows list order.
   Not checked by an experiment: no pair of flat runs with different orders exists in the records named.
- Side fact for O5: in exported final states (coefficients_before_rotation, replicate 1) the share of determinants with |c| < 1e-6 is 16-17 % for flat
  vs 10-11 % for |c|^2 at N2 1.10 A (7-9 % vs 5 % at 1.50 A; 11-13 % vs 4-5 % at 2.50 A): flat carries more dead determinants, but that is a
  6-8 point difference, far too small to explain the 1.4-3.3x error ratio at equal determinants.

## O7 (Fe2S2 10o, flat [pi/4 records] / |c|^2 at pi/5) -- REPRODUCED from raw; seed-paired in conditions
Raw: flat arm of Fe2S2_sweep_end_to_end_2026-10-21 and the fifth_pi group of Fe2S2_sweep_angle_cap_magnitudes_2026-11-11 (3 replicates, R = 3 and 5).
Seeds per replicate are the SAME in both arms: 2689948329, 645016387, 3034352549 (replicates 1, 2, 3) at every budget and R.
Error ratio flat / |c|^2(pi/5), per replicate (1, 2, 3) and ratio of geometric means, after rotation:
| R | shots | per replicate | GM ratio | before rotation GM ratio | SDs flat / pi5 |
| 3 | 1e3 | 1.013 0.786 0.932 | 0.906 | 0.987 | 1.074 |
| 3 | 1e4 | 0.868 0.929 0.890 | 0.895 | 0.826 | 1.080 |
| 3 | 1e5 | 0.926 1.023 0.964 | 0.971 | 0.930 | 1.034 |
| 3 | 1e6 | 0.952 0.956 0.979 | 0.962 | 0.962 | 1.026 |
| 3 | 1e7 | 1.000 1.000 0.997 | 0.999 | 0.999 | 1.001 |
| 5 | 1e3 | 0.842 0.898 0.834 | 0.858 | 0.871 | 1.090 |
| 5 | 1e4 | 0.676 0.682 0.610 | 0.655 | 0.654 | 1.121 |
| 5 | 1e5 | 0.927 0.935 0.967 | 0.943 | 0.944 | 1.021 |
| 5 | 1e6 | 0.979 0.974 0.994 | 0.982 | 0.982 | 1.005 |
| 5 | 1e7 | 0.996 0.996 0.991 | 0.994 | 0.994 | 1.001 |
Claimed 0.90 / 0.97 / 0.96 / 1.00 (R = 3) and 0.66 / 0.94 / 0.98 / 0.99 (R = 5): all eight match (they are ratios of geometric means).
Absolute errors (mHa): flat 0.2028 at 1e7 (R = 3) vs pi/5 0.2029-0.2034; R = 5: 0.0946 vs 0.0950-0.0955.
Stale-code check: the 51 stored pi/5 headline records (R = 3, replicates 1-3, both systems) have the same seed and bit-identical E_after as the
pair-order study's R0 rerun -> the pi/5 reference did not move between the two code states.

### O7 extras (my computation from the same raw records)
- At EQUAL determinants (log-log interpolation in SDs of geometric-mean errors) the flat advantage on Fe2S2 mostly disappears:
  R = 3: flat / pi5 = 0.965 (6,545 SDs), 1.057 (11,527 SDs), 1.003 (14,017 SDs) at the flat points 1e3, 1e4, 1e5 shots; 0.960, 1.045, 0.993, 0.993 at the pi/5 points 1e4..1e7.
  R = 5: 1.027 (10,089 SDs), 0.988 (18,410 SDs) at the flat points 1e3, 1e4; 0.865, 0.985, 0.995, 0.999 at the pi/5 points 1e4..1e7.
  So the 0.66 at 1e4 shots (R = 5) is flat reaching 18,410 SDs where |c|^2 reaches 16,425 SDs: a shots effect, not a per-determinant effect.
- At 1e7 shots both arms sit on the same set: 15,012 vs 14,988-14,994 SDs (R = 3), 18,652 vs 18,634-18,640 SDs (R = 5): the 1.00 / 0.99 is saturation.
- R0-vs-R0 noise at Fe2S2 pi/5 (O2 table): single ratios 0.948-1.087 at 1e4, 0.877-1.128 at 1e5, 0.972-1.025 at 1e6, 0.998-1.003 at 1e7 shots.
  Flat / pi5 = 0.971 (1e5) is inside that noise; 0.895 (1e4), 0.962 (1e6), 0.999 (1e7) are at or just outside its lower edge.
- "Seed-paired" holds as same config.seed per replicate; it is not common random numbers (different law -> different draws from round 1 on).

### O3 extras
(a) Like-for-like bound (my addition, not the literal rule): the largest MEDIAN of 5 ratios R0[i] / R0[p(i)] over the 44 derangements p of the 5 replicates
    (a median of 5 compared with medians of 5, instead of with the largest single ratio). Anti-conservative: within-set ratios multiply to 1.
    N2 10o worse cells: own_csf 2/12 (1.50 A 1e6: 1.068 > 1.023; 2.50 A 1e7: 1.086 > 1.027); diag gap 2/12 (1.10 A 1e7: 1.040 > 1.025; 2.50 A 1e7: 1.123 > 1.027);
    fermi 2/12 (1.10 A 1e5: 1.087 > 1.068; 2.50 A 1e7: 1.054 > 1.027). Fe2S2: own_csf and diag gap 2/5 (1e5: 1.048 > 1.032; 1e7: 1.001 > 1.000, i.e. 0.2031 vs 0.2029 mHa).
    Share of derangement medians above 1.05 (R0 vs itself): 0.32, 0.16, 0.18, 0.00 (1.10 A, 1e4..1e7); 0.32, 0.32, 0.00, 0.00 (1.50 A); 0.00, 0.00, 0.18, 0.00 (2.50 A).
(b) The one cell that is "worse" under every reading for diag gap -- N2 2.50 A, 1e7 shots, pi/5 -- all orders, raw records:
    R0 mean error 0.2361 mHa (sd 0.0114, n = 5). diag gap 0.2682 (sd 0.0205; Welch t = +3.05); own_csf 0.2499 (sd 0.0113; t = +1.93);
    fermi 0.2440 (t = +0.87); angle_reference 0.2486 (t = +0.81); pool_ground_state 0.2391 (t = +0.33);
    uniform_random seeds 1-5 (n = 3): median ratio random / R0 = 0.929, 1.050, 0.915, 0.949, 1.049 (seed1 t = -3.69: a random order BEATS R0).
(c) REVERSAL at the other cap, same cell (N2 2.50 A, 1e7 shots, pi/4, raw records): diag gap / R0 median 0.936; fermi 1.004; pool_ground_state 0.916;
    uniform_random seeds 1-5 / R0 = 0.788, 0.862, 0.804, 0.867, 0.672 (every random order better than R0, t = -1.8 to -3.8).
    So at pi/4 R0 is the WORST order in this cell and at pi/5 diag gap is; "diag gap is worse than R0 at 2.50 A" is cap-specific, and R0 is not a
    stable best reference there. (own_csf has no pi/4 arm.)
(d) Multiple cells: 17 cells x 3 orders are tested; one t = 3 cell among ~46 is weak evidence by itself.

### Cross-checks of derived tables against raw
- end_to_end_analysis/cells.csv (reference "R0 rerun", 10 orbitals): 347 cells, my raw medians agree to 2e-16.
- end_to_end_analysis/r0_seed_noise.csv: 3 of 12 N2 10o pi/5 rows with median > 1.05, as from raw.
- flat tables/paired_cells.csv headline: 96 pairs agree with raw to 2e-16 (mHa, SDs), same seeds. matched_sds.csv values 2.936, 3.283, 1.376, 2.159 reproduced from raw.

### O4 extra: why 22 of 25 are identical
Cached round-1 states at pi/5: own_csf and diagonal_energy_gap give the identical state (list order and coefficients) for 480 of 512 Fe2S2 labels
(same list order for 491). On N2 only 101 / 103 / 115 of 512 labels (1.10 / 1.50 / 2.50 A). So on Fe2S2 the two arms are almost one order.

### Rotation ("after rotation" numbers)
803 of 825 pi/5 pair-order records report converged = False at n_macro = 20 (all 225 Fe2S2 records; 578 of 600 N2 records).
R0 rotation gain E_before - E_after (mean, sd over 5 replicates) against the error after rotation:
N2 1.50 A 1e4 shots: gain 2.10 mHa (sd 1.37) on an error of 3.28 mHa; Fe2S2 1e3 shots: gain 0.61 mHa (sd 0.18) on 0.65 mHa; at >= 1e6 shots the gain
is below 0.05 mHa everywhere. So at the smallest budgets the after-rotation ratio is largely a ratio of unconverged rotation gains; that is where
before- and after-rotation verdicts differ (Fe2S2 1e3: own_csf and diag gap 1.186 before -> 0.986 after; N2 1.50 A 1e4: own_csf 0.830 -> 0.962).

## Other findings
1. Flat draws outside the headline arm (derived table tables/paired_cells.csv; one run checked raw): at N2 10o flat has the lower error in only 46 of 72
   "fixed sectors" pairs and 23 of 36 "uniform" pairs; the flat errors there reach 190-522 mHa at 1e4 and 1e5 shots. Raw check, fixed-sectors flat arm,
   N2 1.10 A replicate 1: 1e4 shots R = 3 error 225.7 mHa after / 523.6 mHa before rotation with 30,426 SDs and <S^2> = 0; 1e5 shots 365.6 mHa with 54,495 SDs;
   1e6 shots 0.051 mHa with 56,952 SDs. A singlet 0.2-0.5 Ha above FCI in a space of 30,000-54,000 determinants is a wrong root, not a sampling error.
   "Flat lower in 72 of 72" is a statement about the admission (headline) arm only.
2. At N2 2.50 A, 1e7 shots, pi/4, every uniform_random order beats R0 (median ratio random / R0 = 0.67-0.87 over 5 order seeds, 3 replicates each),
   and at pi/5 one random order does (0.929, Welch t = -3.7). R0 is not a stable optimum, so "worse than R0" in that cell is not "worse than a good order".
3. N2 labels list determinants with exactly zero coefficient (7,852 of 63,504 at 1.10 A); flat draws them, |c|^2 never does.
4. The 12 N2 cells x 5 replicates for R0-exact-fast (secular equation) are bit-identical to R0 (60/60, and 25/25 on Fe2S2): that order IS R0 at 10 orbitals.

## Verdicts
- O1 reproduced (all listed medians and counts). Attack: counts are within what R0-vs-R0 (3/12) and random orders (1-5/12) give; 2 of the 5 own_csf
  cells are not above 1.05 before the rotation; Fe2S2 own_csf = diag gap.
- O2 reproduced (3/12; 0.629-1.709).
- O3 computed: literal rule (ii) with the 5 cyclic R0 pairs -> own_csf 1/12 N2 worse, diag gap 1/12, fermi 0/12, Fe2S2 0/5 for both; with all 20 ordered
  pairs -> own_csf 0/12, diag gap 1/12 (margin 0.002), fermi 0/12. The only cell is N2 2.50 A, 1e7 shots; it reverses at pi/4 for diag gap (0.936).
- O4 reproduced (22/25; 0.2029-0.2061 mHa).
- O5 reproduced (72/72, 24/24, 1.472-5.687, 2.94/3.28/1.38/2.16). Scope: matched-determinant numbers rest on one overlap per geometry; none at 2.50 A or R = 5.
- O6 partly reproduced: cap cannot matter (lists and order identical across caps, budgets coefficient-free in this configuration); pair order DOES change
  the list order (20-50 % of positions), so equal in distribution only. Not tested by any run.
- O7 reproduced (same seeds per replicate; ratios are ratios of geometric means). At equal determinants the ratio is 0.96-1.06 except one point (0.865).
