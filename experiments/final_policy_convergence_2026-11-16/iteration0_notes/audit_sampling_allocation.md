# Tractability audit: sampling, allocation, exact PT, spin completion (code read only)

Agent: audit_sampling_allocation. Started 2026-11-16 ~03:35. Read-only on the four checkouts.
Code audited: CHEAP = /Users/rodrigo/Desktop/my_repos/seniority-sqd-cheap-pair-excitation-orders (head 76f8c1a5).
Labels on every statement: CODE (read the code, path:line), DOC (a document says so), RAW (read from a stored record).

Symbols: n = spatial orbitals, N = electrons, L = labels proposed, D = subspace dimension (determinants),
S = shots, s = seniority of a label (number of singly occupied orbitals), M = number of M_S = 0 determinants of a label,
P = pair excitations in a UCSF.

Status: IN PROGRESS (findings appended as they are obtained).


## 1. Q2 sampling and flat draws (first pass; CODE, CHEAP)

- CODE main.py:522-574 `sample_from_csf` (the non-adaptive path): a state is a triplet `(det occupation arrays, det decimals, amplitudes)`;
  `probabilities = abs(np.array(csf[2]))**2` (line 544), `rng.choice(len, n_shots, p=probabilities)` (554). With `flat=True`,
  `probabilities = np.full(len(probabilities), 1.0 / len(probabilities))` (549). So the stored object is the FULL amplitude
  vector over the label's determinant list; a flat draw indexes the same stored list, uniform.
- CODE utils_sample_reallocation_optimized.py (USR below):626-647, per-state bookkeeping of `adaptive_sample`:
  `probs = np.abs(np.array(state[2])) ** 2` (627); `if flat_sampling_within_each_state: probs = np.full(len(probs), 1.0 / len(probs))` (633-634);
  `det_decimals_arr = np.fromiter(... state[1] ...)` (639-641); `info[uid] = dict(state, probs, flat, det_arrays=state[0], det_decimals, seen=set(), k=0, draw_counts={})`.
  This loop runs over EVERY tagged state (all labels generated, admitted or not), before round 1: time and memory O(sum_b M_b) over the whole
  envelope, not over the admitted labels.
- CODE USR:790-837, the draw itself: `indices = state_rng.choice(len(probs), size=budget, p=probs)` (796-800); `np.unique(indices, return_counts=True)` (803);
  novelty loop over unique outcomes only (826-837). Cost per state per round: O(S_b + M_b) (numpy `choice` with p builds a CDF of length M_b) and
  O(u_b) Python work, u_b = unique outcomes <= min(S_b, M_b).
- Under flat draws the amplitudes are still read once (USR:627, assert of normalisation) and `_replace_state` (USR:257-272) still takes the rebuilt
  coefficients; they are not used for the draw (USR:271 `np.full(...) if state_info["flat"]`).
- CODE main.py:2123-2129 non-adaptive path passes `flat=args.flat_sampling_within_each_state`; main.py:2254 adaptive path passes the same flag.


## 2. What a stored UCSF is (CODE, CHEAP) -- decides (a), (b), (c)

- CODE utilcsf.py:628-880 `make_pair_ex_space_fast`: the support of a UCSF is built as "reference CSF plus every k-fold pair
  excitation": `for nex in range(1,max_nex+1): comb_occ = list(combinations(list_dmo,nex)); comb_vir = list(combinations(list_vmo,nex))`
  (704-707), then `itertools.product` over the pairs grouped by hole orbital (725) with a quadratic duplicate scan
  (`for jtem in list_tmp[:idx_item]`, 741). SOMO orbitals are excluded from the pairs (656-668), so every excited configuration keeps
  the label's singly occupied set. With all (i,a) pairs selected the number of spatial configurations is
  sum_k C(n_d,k) C(n_v,k) = C(n_d+n_v, n_d) = C(n-s, (N-s)/2): the label's WHOLE closed-shell configuration set.
- CODE utilcsf.py:2387-2413 `make_UCSF_state`: concatenates `onlist`, `idx_list` and `coef_vec*coef_state` of every excitation
  state. No pruning of zero coefficients. So `state = [determinant occupation vectors, decimals, amplitudes]` is a dense vector over
  (number of spatial configurations of the label) x (determinants of the reference CSF). M_b = C(n-s,(N-s)/2) x (dets of the CSF, at most C(s,s/2)).
- Consequence: the "support list" that flat draws, D_res admission and the exact-PT scorer walk is the label's (near-)whole
  M_S = 0 determinant list, exponential in n at fixed filling. It exists only because Q1 is emulated densely.

## 3. Exact PT WITHOUT amplitude access: what the sum runs over (CODE, CHEAP)  [deciding finding]

- CODE USR:1257-1285, `make_en_scorer.scorer`:
  ```
  for det_idx, candidate_decimal in enumerate(snap.det_decimals):
      if candidate_decimal in snap.seen_indices or candidate_decimal in enrichment_only:
          continue
      sampling_prob = float(snap.probabilities[det_idx]) if args.explicit_access_to_qsense_amplitudes else 1.0
      if sampling_prob < args.p_min:
          continue
      candidate_occ_vec = snap.det_arrays[det_idx]
      en_denominator = _cached_hdiag(candidate_occ_vec, candidate_decimal) - ground_state_energy
      ...
      h_coupling = _h_coupling_to_bag(args, candidate_occ_vec, psi0, coeff_floor=COEFF_CUTOFF)
      en_correction = (h_coupling ** 2) / en_denominator
      total_en_gain += en_correction * sampling_prob
  ```
  `snap.det_decimals` is the state's full stored determinant list (USR:759 `det_decimals=[int(d) for d in curr_state_info["det_decimals"]]`).
  VERDICT ON THE QUESTION ASKED: the perturbative sum runs over the LABEL'S WHOLE STORED DETERMINANT LIST minus (i) the
  determinants this state has already drawn (`snap.seen_indices`) and (ii) spin partners already in the bag
  (`enrichment_only`). It does NOT run over determinants generated by excitation from psi_0, and not only over sampled ones.
  "Unseen determinants weighted 1" = `sampling_prob = 1.0` for every determinant of that list not yet drawn: the amplitude is not
  read as a weight, but the list itself is the dense-emulation support (section 2).
- CODE USR:953-991 `_h_coupling_to_bag`: per candidate d, `ndiff = np.count_nonzero(candidate_occ[None, :] != bag_occ_matrix, axis=1)`
  (980) = O(D * 2n) numpy, then a Python loop of `Helm_between_SDs` over the connected bag determinants (986-990), at most
  min(D, number of single+double excitations of d) terms.
  Complexity per round: sum over active labels b of (M_b - seen_b) x [O(D n) + conn_b(d) x cost(Helm_between_SDs)].
  Total over a run: O(sum_r M_active,r x D_{r-1} x n). Memory: O(D n) for the stacked bag + the label lists already held.
  This is exactly the model of MAIN/experiments/cost_anatomy_2026-10-25/pt_cost.py ("time ~ c sum_r N_cand,r x D_{r-1}", README line 10).
- CODE USR:745-761: the StateSnapshot handed to ANY scorer (also `uniform_sectors`) is rebuilt for every active state every
  scored round with two O(M_b) Python comprehensions: `unseen_probs={... for j, dec in enumerate(det_decimals) if ... probs[j] > p_min}`
  (749-754) and `det_decimals=[int(d) for d in ...]` (759). `unseen_probs` is read by no scorer in the file (grep: only the
  dataclass field at USR:69 and this construction at USR:749). It reads `probs` (|c|^2, or 1/n under flat draws) whatever the
  amplitude-access flag: a dead amplitude read, no effect on results, O(M_b) Python time and memory per state per round.
- The diagonal `<d|H|d>` is cached per determinant for the whole run (USR:935-950): memory O(number of candidates ever scored)
  = O(sum_b M_b) floats in a Python dict.


## 4. RAW spot-check: the exact-PT scorer walks whole label lists (decisive)

Record: MAIN/experiments/N2_14o_sweep_end_to_end_2026-10-21/n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20_spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates/2.50/replicate_1/en/Results_2.50A_stretch/
files `round_history_*`, `round_summary_*`, `scorer_diagnostics_*` with stem `..._shots100000000_..._scoreren_..._rounds3_..._admitDres1e-06_anglerefpsi0_donorscand_noqsenseamp.csv`
(N2 (10e,14o), 2.50 A, R = 3, 1e8 shots, exact PT without amplitude access: config in the jsonl says
`'explicit_access_to_qsense_amplitudes': False, 'enforce_spin_symmetry': True, 'enrich_between_rounds': True`).

- RAW envelope: 1,620 labels, sum of list sizes = 867,542 determinants, largest list 2,002 determinants.
  List size by seniority (uid field `ndets=`): s=0: 2,002; s=2: 990; s=4: 720; s=6: 560; s=8: 420 determinants.
  These equal C(n-s,(N-s)/2) x C(s,s/2) at n=14, N=10 exactly (C(14,5)=2002; C(12,4)x2=990; C(10,3)x6=720; C(8,2)x20=560; C(6,1)x70=420):
  a stored UCSF lists the label's WHOLE M_S = 0 determinant set (confirms section 2 from data).
- RAW round 2: 222 active labels, sum of their list sizes 165,982 determinants, 546 already drawn -> 165,436;
  `scorer_diagnostics` candidates in round 2 = 165,436 (exact match).
- RAW round 3: 1,145 active labels, sum of list sizes 652,982, drawn before 21,937, spin partners added in round 2 = 10,927
  -> 652,982 - 21,937 - 10,927 = 620,118; `scorer_diagnostics` candidates in round 3 = 620,118 (exact match).
- So the number of perturbers scored per round is (sum of the whole lists of the active labels) minus (what is already in the
  bag from those labels). Subspace sizes in the same run: D = 546 / 32,864 / 246,488 determinants after rounds 1/2/3.
  In round 3 the scorer evaluated 620,118 perturbers against a psi_0 of 32,864 determinants.
- Same two numbers appear in MAIN/experiments/cost_anatomy_2026-10-25/pt_cost.csv (row N2_14o, psi0 arm, 1e8 shots, R=3:
  cand_by_round 165436/620118, bag_by_round 546/32864/246488, work = 2.05e10 candidate x bag-determinant pairs).


## 5. Measured costs (RAW unless marked), MAIN/experiments/cost_anatomy_2026-10-25/

Stage = `[TIMING] adaptive_sampling` of main.py (covers: draws + per-round spin completion + per-round singlet solve + admission scoring +
psi_0 angle rebuild + allocation scorer). Threads pinned to 1, 2-6 processes at once (DOC: README.md line 8). One number per replicate.

N2 (10e,14o) 2.50 A, arm "D_res 1e-6 admission, psi_0-referenced angles", spin targeting on, exact PT WITHOUT amplitude access
(RAW timings.csv, column `t:adaptive_sampling`, rows of exp N2_14o_sweep_end_to_end_2026-10-21):
| scorer | R | shots | adaptive_sampling stage, s (each replicate) |
| exact PT no-amp (`en`) | 3 | 1e5 | 343.3 / 369.5 / 373.2 |
| exact PT no-amp | 3 | 1e8 | 835.1 / 852.0 / 867.7 |
| exact PT no-amp | 5 | 1e5 | 2412.5 / 2497.7 / 2743.5 |
| exact PT no-amp | 5 | 1e8 | 7390.1 / 7458.0 / 7485.2 |
| residual_norm (same sum, PyCI operator) | 3 | 1e8 | 225.1 (1 replicate) |
| uniform_sectors (no allocation score) | 3 | 1e8 | 219.9 (1 replicate) |
Spot-check against the raw sweep record: `param_sweep_results_..._scoreren_2026102206.jsonl` (replicate_1) stderr holds
`[TIMING] adaptive_sampling: 835.117s` for R=3, 1e8 shots and `..._2026102310.jsonl` holds `7485.248s` for R=5, 1e8 shots; both
match timings.csv. So at R = 3, 1e8 shots the exact-PT Python loop costs about 835 - 220 = 615 s on top of everything else in the stage
(one replicate each; difference of two runs with different bags, indicative only), for 785,554 perturbers and 2.05e10
perturber x bag-determinant pairs (pt_cost.csv) = about 3e-8 s per pair. At R = 5 the loop dominates: 7485 s vs D = 310,554 determinants.

Other stages, same system and arm (RAW n2_14o_agg.csv, medians over the n_p post-processing records):
spin completion at read (`t_enr`) 0.2-0.8 s; final diagonalization (`t_diag`) 4.1-29.2 s; `[SPIN]` dense-FCI <S^2> (`t_spin`) 3.6-6.0 s;
orbital rotation (`t_rot`) 147-1249 s. Fe2S2 (10e,10o) same arm (fe2s2_agg.csv): adaptive_sampling 22.5-31.7 s (R=3), 69.7-75.2 s (R=5)
for exact PT no-amp; 9.1-10.1 s (R=3) residual_norm; 9.4-9.7 s (R=3) uniform_sectors; t_enr <= 0.1 s; t_spin 0.1 s.
N2 (10e,10o) 2.50 A (n2_10o_agg.csv, 1 replicate): exact PT no-amp 13.5-14.4 s (R=3), 30.7-34.7 s (R=5); residual_norm 9.4-9.9 s (R=3);
uniform_sectors 9.2-9.8 s (R=3). "Every state from round 1" arm (no admission), exact PT: 231.9-273.4 s (R=3) at 10o, 5045-8327 s (R=3) at 14o.

pt_cost.csv (RAW; perturbers scored and bag sizes per round; R = 5, 1e8 shots, psi0 arm, three replicates):
N2 14o: cand_total 1,744,365 / 1,632,016 / 1,345,746 perturbers; final D 310,554 / 280,984 / 190,886 determinants.
Fe2S2 10o (R=5, 1e7 shots, 1 row): cand_total 22,372 perturbers; cand_by_round 6800/8420/5198/1954; D 252/6232/13094/16338/16358.
N2 10o (R=5, 1e7): cand_total 28,886-31,494; D about 7,800-9,100.
Note: in every row the number of perturbers scored over a run exceeds the final D by x1.4 (Fe2S2) to x5.6 (N2 14o R=5):
the scorer touches more determinants than the subspace ever holds.

## 6. Existing pieces for an excitation-generated (listing-free) version (CODE)

- CODE PROPOSALS candidate_sector_proposals.py:202-221 `heat_bath_destination_determinants`: `pyci.add_hci(ham, wfn, coefficients, eps)`
  on a throwaway copy of the bag returns every determinant OUTSIDE the bag with max_j |H_dj c_j| > eps (eps = 0: every connected one),
  generated by excitation from the bag: `excitations_per_source_determinant` (195-199) = Na*va + Nb*vb + C(Na,2)C(va,2) + C(Nb,2)C(vb,2) + Na*va*Nb*vb
  per source determinant, i.e. O(D N^2 n^2) elements, no label list. Labels by `alpha ^ beta` (determinant_labels, :67).
  `residual_status: str = "absent"` (:168): it returns determinants, not r_d.
- CODE CHEAP USR:1005-1029 `pyci_coupling_to_bag`: r_d = <d|H|psi_0> for any explicit determinant list, one PyCI operator.
- Since H|psi_0> vanishes on every determinant not connected to the bag, sum over a label's whole list of |r_d|^2/(h_dd-E_0) equals the
  sum over the excitation-generated determinants that carry that label (up to COEFF_CUTOFF = 1e-13 on |c_j|). The two pieces composed
  give the SAME score with cost O(D N^2 n^2) and no label enumeration. Not wired into the allocation scorer in any checkout I read.
- CODE PROPOSALS candidate_sector_proposals.py:152-155 `number_of_ms0_determinants`: M = C(s,s/2) x C(norb-s,(N-s)/2) from the label
  alone (no list). The same two binomials define a listing-free flat sampler (section 7).


## 7. (b) Flat draws (--flat_sampling_within_each_state): list, size, listing-free sampler

- CODE: the list is the stored UCSF support (section 2), built combinatorially by `make_pair_ex_space_fast` (utilcsf.py:704-776) and
  concatenated by `make_UCSF_state` (utilcsf.py:2387-2413). The flat draw is `rng.choice(M_b, size=S_b, p=1/M_b)` on it
  (main.py:549-554; USR:633-634, 796-800). Time O(M_b + S_b) per label per round, memory O(M_b) per label for every envelope label.
- List size M_b = C(n-s,(N-s)/2) x C(s,s/2) (RAW-confirmed at N2 14o, section 4). Computed from the binomials (my arithmetic, not a record):
  N2 (10e,14o): 2002 / 990 / 720 / 560 / 420 / 252 determinants for s = 0/2/4/6/8/10; 8,100 labels in all.
  Fe2S2 (22e,16o): 4368 / 2002 / 1320 / 900 / 560 / 252; 30,827 labels in all.
  Half filling: s = 0 list = C(n,n/2) = 184,756 (n=20), 1.55e8 (n=30), 1.38e11 (n=40) determinants: exponential in n.
- Listing-free sampler: POSSIBLE whenever the list is the label's whole M_S = 0 set (every (i,a) pair present; CSF window = pair window =
  all orbitals; true for the N2 14o window 0-13 and Fe2S2 10o studies per DOC ledger O-33 and RAW section 4). The set is a Cartesian
  product {D subset of the n-s non-open orbitals, |D| = (N-s)/2} x {A subset of the s open shells, |A| = s/2}, so a uniform draw is two
  independent uniform subsets: O(n) time per shot, O(1) memory, no list. Same law as the coded flat draw. NOT implemented in any checkout
  I read; only the count exists (PROPOSALS candidate_sector_proposals.py:152-155). Caveats: (i) the random stream differs, so stored flat
  runs would not be reproduced draw for draw (per-state seeding is `default_rng([seed, r, i_state])`, USR:795, with i_state the envelope
  index); (ii) when pairs are restricted (mp2_ampld_thrsh > 0, a pair window narrower than the CSF window, `excluded_mo`) the list is a
  strict subset of the label set and the product-set sampler would need a reachability test.
- Under flat draws the coded pipeline still builds every UCSF densely (Q1 emulation) although the draws read only the support
  (`_replace_state` USR:271; main.py builds `ucsfs` regardless of the flag, main.py:1951-2016). With D_res admission and exact PT without
  amplitude access, no method input then depends on the angles, pair order or cap: the run is a classical procedure on label lists.
  What would falsify "no dependence": two flat-draw runs at the same seed with different angle settings giving different admitted
  labels, allocations or bags (not checked here unless noted in section 14).
- DOC (studies/n2_14o_window0-13_end_to_end.toml lines 52-61, CHEAP): "a classical control, no prepared state"; "Exact PT without
  amplitude access and D_res read no amplitude, so only the draws change"; coverage needs "about n ln n shots, 1.5e4 for the largest, 2002".

## 8. (d) Exact PT WITH amplitude access (diagnostic): where amplitudes are read

- CODE USR:1260 `sampling_prob = float(snap.probabilities[det_idx]) if args.explicit_access_to_qsense_amplitudes else 1.0` and
  USR:1285 `total_en_gain += en_correction * sampling_prob`; candidates with p < P_MIN = 1e-16 skipped (USR:1261, USR:38).
  `snap.probabilities` = `info[uid]["probs"]` = |c|^2 of the stored UCSF (USR:627, 757). Same loop, same cost as section 3.
- Also read with the flag on: `en_config` USR:1434 (`np.sum(snap.probabilities[rows])`), `residual_norm` USR:1461-1464.
- DEFAULT POLARITY (CODE): `ReoptScorerArgs.explicit_access_to_qsense_amplitudes: bool = True` (USR:60); the CLI switch is the opt-OUT
  `--no_explicit_access_to_qsense_amplitudes` (main.py:1270-1272), wired at main.py:2154. A run that omits the flag allocates shots
  with UCSF amplitudes, i.e. the diagnostic is the code default. The headline records carry the flag: RAW config of the spot-check
  record has `'explicit_access_to_qsense_amplitudes': False`, and output names get `_noqsenseamp` only then (main.py:2330-2332).
- Under flat draws `probs` are the flat 1/M_b values (USR:633-634), so amplitude access then weights by a constant.

## 9. (e) Shot allocation across states and rounds

- CODE `_round_schedule` USR:338-425: round 1 = one uniform pool (`ceil(u*N)` shots if --first_round_uniform_frac u, else an even 1/R share
  of the adaptation pool, USR:399-403); rounds 2..R split the rest evenly, all scorer-driven; prior ("wisdom") share = 1 - adaptation, 0 at the
  CLI default --adaptation 1.0 (main.py:1277-1279, passed through `schedule_options`, main.py:789). `--exploration` is retired (must be 0,
  main.py:691-693). The library default `adaptation: float = 0.30` (USR:438) differs from the CLI default 1.0; main always passes it.
- CODE USR:692-775: (a) `_distribute_uniform(act_uids, budgets["uniform"])`; (b) `_distribute_weighted(act_uids, w_act, budgets["prior"])`;
  (c) scores -> `_distribute_weighted(act_uids, sarr / sarr.sum(), adapt_budget)` (largest-remainder rounding, USR:286-302); all scores zero
  -> prior weights (USR:771-773); no ground state -> uniform (USR:709-719). Arithmetic O(L_active log L_active) per round.
- "Uniform shots over active states": `make_uniform_scorer` returns 1.0 (USR:1178-1180); with sector admission the round diagonalizer is
  still set so admission has psi_0 (main.py:2173-2176). The non-adaptive uniform baseline is `shots // len(tagged_states)` per state, one
  pass (main.py:2103-2104, 2123-2129).
- Per-state seeding: `np.random.default_rng([per_state_seed, r, i_state])` (USR:795), i_state = position in `tagged_states`, i.e. in the
  whole envelope list. An on-demand build has no envelope index; the uniform_random pair order already keys its stream by the label's
  open-shell bitmask (main.py:1387-1389 help text).
- Whole-envelope loops inside the round loop (CODE): `act_idx` scan over `all_uids` (USR:665), `budget = {u: 0 for u in all_uids}` (690),
  totals (782-783), draw loop over `tagged_states` (790), one `round_history` row per envelope uid per round (855-870). O(L_envelope) per
  round whatever is admitted. `info` (probs, decimals, state) is built for every envelope state before round 1 (USR:625-647).
- Inputs of the allocation at headline settings: psi_0 and E_0 of the previous round's bag (classical), the label lists (section 3), the
  per-label drawn sets. No amplitude enters the score with the flag off (USR:1260). RAW spot-check record: `skipped_by_guard` = 0 of
  165,436 (round 2) and 0 of 620,118 (round 3) perturbers, so the EN-denominator guard (O-22, DIV_GUARD = 1e-13) dropped nothing there.

## 10. (f) Spin completion (--enrich_samples, --enrich_between_rounds)

- CODE utilcsf.py:4421-4457 `check_and_enrich_ucsf`: for one determinant, every determinant with the same spatial occupation and the same
  M_S: `for up_orbitals in itertools.combinations(open_orbitals, n_up)` (4447): C(k, n_up) determinants, k = its open shells.
- CODE utilcsf.py:4477-4554 `spin_complete_determinant_list`: inputs deduplicated by (spatial occupation, n_up) first (4488-4495), so
  work scales with the OUTPUT; vectorized in chunks of 2000 inputs (SPIN_COMPLETION_CHUNK, 4474); per (k, n_up) class a
  (members x C(k,n_up) x 2n) int32 block (4535). Time O(D_out x n); peak memory about 2000 x C(k,k/2) x 2n x 4 B
  (56 MB at k = 10, n = 14; 6.6 GB at k = 16, n = 32: my arithmetic).
- Where it runs: every round on that round's new determinants before the round solve (USR:839-848, enabled by main.py:2242) and once
  after sampling / at read (main.py:2404-2407, 2430-2433). Required by spin targeting (main.py:675-683).
- The factor exponential in seniority: C(s, s/2) per sampled spatial configuration; D <= (sampled spatial configurations) x C(s_max, s_max/2).
  Bound in code: s <= min(N, 2n-N) and the seniority set of the run (--seniorities / --max_seniority). For all four systems in scope
  min(N, 2n-N) = 10, so the factor is at most C(10,5) = 252; with a cap at seniority 8 it is 70. Without a cap it grows as
  C(min(N,2n-N), .), not polynomial in n.
- RAW (spot-check record, section 4): round 2 drew 21,391 new determinants and added 10,927 partners; round 3 drew 116,233 and added
  97,391. RAW n2_14o_agg.csv, spin-targeted uniform baseline at 1e8 shots: 264,347 determinants before completion, 494,387 after
  (medians of 3). Measured time of the completion at read: 0.2-1.1 s at N2 14o, <= 0.2 s at 10o (t_enr).
- Partners are tracked as `enrichment_only_decimals` (USR:653, 846) and excluded from the exact-PT candidates (USR:1255-1258).

## 11. (g) Good-Turing / coverage estimates

- CODE USR:1943-2064 `make_en_bandit_loo_goodturing_scorer`: score from singletons `{d : draw_counts[d] == 1}` (2004), psi_0 coefficient
  c_d, h_dd and cumulative shots (2048-2058). Inputs are sampled counts and the classical psi_0 only; no UCSF amplitude. It builds a
  lookup `{int(d): i for i, d in enumerate(snap.det_decimals)}` over the label's whole list per call (2035-2037) only to fetch
  occupation vectors.
- It is NOT an input at the headline settings: SCORERS_BLIND_TO_NEVER_SAMPLED_STATES (USR:309) are refused under gradual sector growth
  (USR:381-383), which sector admission requires (USR:589-590). `draw_counts` is nevertheless maintained for every state by every run
  (USR:816-819), O(unique outcomes).
- `sqd.expected_unique` (sqd.py:4-7, sum over the full probability vector) is used only by `sample_from_csf(method="pick_top")`
  (main.py:555-560); main.py calls it with method="honest" only (main.py:2127). Not an input.
- grep "coverage" in main.py / USR / sqdlab: only reporting code (sqdlab/inventory.py, sqdlab/preparation_states.py). No coverage
  estimate feeds admission, allocation or a stopping rule.

## 12. (h) --split_spins (off for QSENSE)

- CODE main.py:2448-2460 (off): PyCI wave function of exactly the sampled + spin-completed determinants, `ground_state(..., total_spin=target_total_spin)`.
- CODE main.py:2526-2556 (on): `ci_strs_a`, `ci_strs_b` = distinct alpha and beta strings of the samples; PySCF
  `selected_ci.kernel_fixed_space` on their Cartesian product: dimension D_a x D_b <= D^2. Polynomial in D, but quadratic.
- Refused with spin targeting (`NotImplementedError`, main.py:677-678), with the rotation (727-728) and with the state export (665-666).
  Spin targeting is always on for QSENSE, so split spins cannot be on in a QSENSE run; it is a baseline (UCJ-SQD) knob.
- RAW study TOML (CHEAP studies/n2_14o_window0-13_end_to_end.toml:146, 210): `split_spins = false` in both D_res arms.

## 13. Other classical steps read on the way

- Singlet-targeted solve: `spin_squared_matrix` (USR:197-231) loops `itertools.permutations(range(norb), 2)` with O(D) numpy per pair:
  O(n^2 D) time, rebuilt from scratch at every round and at the final solve (USR:2093); H + lambda S^2 by ARPACK (USR:2101-2111), dense
  below 200 determinants (USR:2097-2099). Incremental PyCI operator (USR:2284-2314). Polynomial in D, n. Measured final solve 4.1-29.2 s
  at N2 14o (t_diag, n2_14o_agg.csv).
- `[SPIN]` diagnostic: `compute_spin_expectation` (main.py:603-638) embeds the subspace vector in a dense
  `np.zeros((na, nb))` FCI array, na = C(n,N_alpha), nb = C(n,N_beta) (625-630): memory exponential in n; skipped above 2e7 elements
  (605, 627-628). It runs after every final solve of a non-split-spin run (main.py:2463-2473). 4.0e6 elements at N2 14o (measured
  3.6-6.0 s, t_spin); 19,079,424 elements at Fe2S2 (22e,16o), just under the guard, so it would run there (153 MB). Under spin targeting
  the singlet solve has already checked <S^2> on the subspace (USR:2115-2119).

