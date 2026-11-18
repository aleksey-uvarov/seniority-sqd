# Tractability audit: proposal, admission, rebuild, CSF-span screen, sector growth

Agent: audit_proposal_admission. Started 2026-11-16 ~03:33. READ-ONLY code audit, no timing runs.

Checkouts: MAIN = seniority-sqd (main), CHEAP = seniority-sqd-cheap-pair-excitation-orders (76f8c1a5),
PROPOSALS = seniority-sqd-candidate-proposals (16a00eed for the generators).

Labels on statements: CODE (read the code; checkout + path:line), DOC (a document says so), RAW (read from a stored record).

Symbols: n = spatial orbitals, N = electrons, L = labels proposed, D = subspace dimension (determinants),
S = shots, s = seniority of a label (number of singly occupied orbitals), M = determinants of a label,
P = pair excitations (generators) of a label.

Status: IN PROGRESS (findings appended as they are obtained).

---

## (a) Global-seniority envelope of labels  [first pass, 03:45]

CODE (CHEAP main.py:1823-1829): `filtered_CSFs, filtered_SOMO_DMO = CSFs(n, nelec, lowest_mo_csf, highest_mo_csf, args.max_seniority, l_pair_ex=False, l_single_spin_coupling=True, seniorities=target_seniorities)`.
CODE (CHEAP main.py:175): `target_seniorities = list(seniorities) if seniorities is not None else list(range(0, max_seniority + 1, 2))`.
CODE (CHEAP utilcsf.py:3141-3165): for every seniority N_SOMO in the list: `list_SOMO_comb = list(combinations(list_actmo,N_SOMO))` then one CSF per SOMO combination
(l_single_spin_coupling=True keeps `list_CSF_prototype[:1]`, utilcsf.py:3150-3151; l_pair_ex=False keeps only the first, lowest-index DMO assignment, utilcsf.py:3198-3202).

=> number of envelope labels  L_env = sum_{s in seniority list} C(n_w, s), n_w = orbitals of the CSF window, s = 0,2,...,s_max (singlet).
   - Polynomial O(n_w^{s_max}) only if s_max is a fixed constant (the seniority cap, P3). Without a cap (s_max = min(N, 2n-N)) it is exponential: sum_s C(n,s) ~ 2^(n-1).
   - Check against a DOC number: N2 (10e,14o) window 0-13, s <= 8: 1+91+1001+3003+3003 = 7099 labels; csf_span_screen.py:8 docstring says "about 5,300 of 7,099" (DOC, consistent with the formula).
   - Each CSF holds its genealogical determinants: C(s, s/2) determinants for a singlet (exponential in s only; bounded by cap).
   - The whole list is materialised in memory AND written to the CSF cache (main.py:1832-1834), keyed by molecule + window + seniorities.

What it enumerates: EVERY label of the envelope (this IS the "enumerate every label" step when no cap is set).
Then: one UCSF is built for EVERY envelope CSF up front (CHEAP main.py:1983-1997 `UCSFs_from_pair_amplitudes(filtered_CSFs, ...)`), before any sampling round.
So today Q1 emulation (dense per-label build) runs over the whole envelope, not over admitted labels (owner decision 2026-11-16: on demand in the final method).

Also over the whole envelope in adaptive_sample (CHEAP utils_sample_reallocation_optimized.py):
 - :598-599 `masks = open_shell_masks(np.array([state[0][0] for state, _ in tagged_states]))` (one bit mask per envelope label)
 - :626-647 per-state bookkeeping for every tagged state: `probs = np.abs(np.array(state[2])) ** 2`, det_decimals array (L_env x M memory)
 - :665 `act_idx = [i for i, u in enumerate(all_uids) if sector_of[u] in active_sectors]` (every round)
 - :855-870 one round_history record per (round, envelope state): R x L_env rows
 - main.py:2070-2074 `ucsf_diagonal_energies(ucsfs, ...)` : <U|H|U> of EVERY envelope UCSF whenever --sector_admission_scorer is set (needs amplitudes; see (d)).

## (b)+(d) first pass: baseline proposal + D_res admission (CHEAP utils_sample_reallocation_optimized.py)

CODE :672-685 round r>=2: `_admit_candidates([all_uids[i] for i in act_idx if all_uids[i] not in admitted], ...)` -> candidate pool = every envelope label in the active global-seniority sectors that is not yet admitted.
CODE :1098-1106 connected_to_psi0: `sources = np.unique(open_shell_masks(bag_occ_matrix[np.abs(psi0) >= COEFF_CUTOFF]))`; loop `for source in sources: connected |= np.bitwise_count(candidate_masks ^ source) <= 4`.
   cost O(L_cand x L_src) bit ops, L_src = distinct open-shell patterns in the bag (<= D). Bitstring/psi_0 only. But it iterates over the whole not-yet-admitted envelope.
CODE :1131-1140 _score_admission_candidates: `residuals = ucsf_support_residuals([state_by_uid[u] for u in scored], bag, psi0, ...)`; then for each uid ALL of ADMISSION_DIAGNOSTICS (D_res, D_2state, capture fraction) are computed with `np.asarray(state_by_uid[uid][2])` = the UCSF coefficients.
CODE :1032-1048 ucsf_support_residuals: concatenates every determinant of every scored state's support, one PyCI sparse_op (pyci_coupling_to_bag :1005-1029) rows = smaller side, cols = bag + supports.
CODE :1057-1062 support_residual_norm: `return float(residual @ residual)` -> D_res = sum_{d in support(U_b)} <d|H|psi_0>^2 (Ha^2). Coefficients argument unused.
   => D_res needs: psi_0 (classical, D-dim), H, and the LIST of determinants of the label's UCSF support. No amplitudes. But it enumerates every determinant of the label's support (M per label) and the support list today comes from the prebuilt UCSF object.
   => D_2state (two_state_energy_lowering :1072-1077) uses `coefficients @ residual` and <U|H|U>: needs amplitudes -> DIAGNOSTIC under the contract (or a method input only if it gates: flag --sector_admission_scorer two_state_energy_lowering).
   => capture_fraction :1109-1113 uses coefficients -> DIAGNOSTIC; computed inline for every scored candidate whichever score gates (:1116-1118, :1138).
CODE :1169 `newly = [u for u, s in admission_scores.items() if s[sector_admission_scorer] > sector_admission_threshold]`.

## (e) rebuild of candidates each admission round (CHEAP psi0_referenced_angles.py, Psi0ReferencedUcsfBuilder) [first pass 03:55]

Flags: --en_csf_angle_reference previous_round_psi0 (rebuilds_candidates_each_admission_round=True, en_csf_angle_options.py:26-32);
 --en_csf_angle_donor_source {connected_seniority_sectors (default) | round_candidates | round_admitted_candidates} (en_csf_angle_options.py:46-56);
 only `round_admitted_candidates` sets rebuild_admitted_candidates_only=True (adaptive_sample(rebuild_admitted_only=True), main.py:2251-2252).
CODE utils_sample_reallocation_optimized.py:1167-1172:
```
rebuild_summary = {} if rebuild_admitted_only else rebuild(connected)   # EVERY connected candidate rebuilt before scoring
admission_scores = score(connected)
newly = [u for u, s in admission_scores.items() if s[sector_admission_scorer] > sector_admission_threshold]
if rebuild_admitted_only:
    rebuild_summary = rebuild(newly)            # only the admitted ones
    admission_scores.update(score(newly))       # scored a second time (diagnostics describe the sampled states)
```
rebuild_admitted_only is refused unless the admission scorer is support_residual_norm (:605-608; D_res depends on the support only).

What one rebuild call does (psi0_referenced_angles.py:335-404), for the uids handed in (L_c labels):
 1. `_check_candidates_outside_bag` (:200-213): set of bag decimals (D) + for each candidate (1+P) x C(s,s/2) determinants -> O(D + L_c P 2^s).
 2. `_coupling_requests` (:184-198): candidates + (default donor source only) `per_csf_thetas.donor_csf_items(..., sen, pool_pairs, remember=True)` for each donor seniority:
    per_csf_thetas.py:801 `generate_CASCI_space(n_spatialmo, nelec, nactorb, nelact, 0, [int(sen)], l_pair_ex=False, l_single_spin_coupling=True)`
    => ENUMERATES EVERY LABEL OF A WHOLE GLOBAL-SENIORITY SECTOR (C(n_w, sen) CSFs) x pool pairs, independent of --seniorities/--max_seniority (per_csf_thetas.py:836 comment). Contract: enumerates labels of the donor sectors. With donors `round_candidates` / `round_admitted_candidates` this is skipped (:191).
 3. `_needed_occupations` (:215-236) + `pyci_residual_on_determinants` (:48-59): r(d)=<d|H|psi_0> on the distinct determinants of every requested CSF and its pair excitations: O(L_c (1+P) 2^s) determinants (+ donors), one PyCI sparse_op against the bag.
 4. `compute_per_csf_thetas` (angles; S2 agent's step).
 5. `_states` (:283-304) -> `make_Uvec_full` over pair_selection["pair_ex_space"][k], genmats: Q1 EMULATION (dense per-label exponentials) for every rebuilt label.
    NOTE: uses pair_selection (pair_ex_space, list_list_genmat, sym_CSF_vec) which was computed UP FRONT for the whole envelope (main.py:2051, compute_pair_selection over filtered_CSFs) -> the rebuild itself is per-candidate, but its inputs are per-envelope.
 6. `ucsf_diagonal_energies(new_states, ...)` (:382; csf_span_screen.py:56-71): <U|H|U> of every rebuilt state via span_hamiltonian([state]) = PyCI sparse_op over the state's M determinants -> needs amplitudes (classical emulation of an energy expectation value), M-dim operator per label. Only D_2state / capture fraction use it (see (d)).
Counts per label: every candidate (default / round_candidates) = L_connected per round, each round again for the non-admitted ("a candidate that is not admitted is rebuilt again at the next admission round", psi0_referenced_angles.py:6-7); admitted only = L_newly per round, once.

## Measured costs, RAW from MAIN/experiments/cost_anatomy_2026-10-25/timings.csv (15,252 sweep records; my own pandas groupby, 04:05)

Stage timers are main.py `[TIMING]` checkpoints, one thread per process, 2-6 processes at once (README.md of the folder, DOC).
| stage (column) | system | records | seconds (min / median / max) |
|---|---|---|---|
| t:csf_generation (cache miss) = envelope enumeration | N2 10o (466 labels, s<=6) | 2 per geometry | 0.021-0.023 s |
| | Fe2S2 10o (s 0..10) | 5 | 0.247 / 0.276 / 0.289 s |
| | N2 14o window 0-13, s<=8 (7,099 labels) | 1 per geometry | 1.049 (1.10 A), 1.032 (1.50 A), 1.058 (2.50 A) s |
| | N2 14o window 2-13, s<=6 | 1 each | 0.078 s (1.50, 2.50 A) |
| t:csf_generation (cache hit) | N2 14o | 289-315 | median 0.042-0.043 s |
| t:ucsf_generation (cache miss) = pair selection + angles + UCSF build for EVERY (screened) envelope label | N2 10o | 2 per geometry | 67.2-87.9 s |
| | Fe2S2 10o | 8 | 26.5 / 91.0 / 169.9 s |
| | N2 14o window 0-13 (after CSF-span screen 1e-12) | 1 per geometry | 6,599 s (1.10 A), 7,681 s (1.50 A), 9,442 s (2.50 A)  [rows 1597, 1578, 1553] |
| | N2 14o window 2-13 s<=6 | 1 per geometry | 2,202 / 2,221 / 2,344 s |
| t:csf_span_screen (the span solve; ~0 on a weights-cache hit) | N2 14o window 0-13 | 47 records > 1 s | 27.5 (1.10 A), 30.2 (1.50 A), 31.8 (2.50 A) s in the three warm-up runs; up to 115.1 / 111.4 / 268.4 s in runs that solved concurrently |
| t:ucsf_diagonal_energies (<U|H|U> of every envelope UCSF, cache miss) | N2 14o | | 44-99 s (1.10 A), 48-97 s (1.50 A), 50-55 s (2.50 A) |
| | N2 10o / Fe2S2 10o | | max 1.06-1.14 s / 1.09 s; cache hit 0.010-0.014 s |

=> DOC "6,600-9,440 s per geometry at 14o" (handoff_2026-10-26 §3 item 5, §1 table row O-32) CONFIRMED against RAW rows 1597/1578/1553 (6,599.1 / 7,681.5 / 9,441.5 s).
=> DOC "27-268 s per run on N2 (10e,14o)" (csf_span_screen.py:20 docstring) CONFIRMED as the min/max of the RAW column (27.45 .. 268.35 s). Note the 268 s values are 6 concurrent 2.50 A runs each solving the span (weights cache not yet written), not a single-solve cost; the single warm-up solves are 27-32 s.
=> No per-round timer exists for admission scoring or connectivity in MAIN/CHEAP round summaries (DOC handoff_2026-10-26 §3 "There are no per-round timers today"); only the PROPOSALS branch (16a00eed) writes `admission_scoring_s`.

## (c) the four generators of 16a00eed (PROPOSALS; file copied read-only to audit_proposal_admission/candidate_sector_proposals_16a00eed.py)

CODE fact 1: candidate_sector_proposals.py does NOT exist in CHEAP (ls: No such file; grep for candidate_label_proposer / existing_envelope_connected_to_psi0 in CHEAP *.py: no hits). The four generators and the name `existing_envelope_connected_to_psi0` live only on branch candidate-proposals (base 36785f52, 52 commits behind main). In CHEAP the baseline is hard-wired (`_admit_candidates` -> `_connected_candidates`).
CODE fact 2 (16a00eed utils diff, adaptive_sample): `candidates = [all_uids[i] for i in act_idx if all_uids[i] not in admitted]` then `candidates = [u for u in candidates if open_shell_mask_by_uid[u] in proposed]` -> a proposer only FILTERS the prebuilt envelope pool; labels proposed outside the pool are counted (`proposal_n_labels_outside_pool`) and dropped. So in 16a00eed no generator removes the envelope enumeration or the up-front UCSF build.
CODE fact 3 (:471-472): `existing_envelope_connected_to_psi0` -> `return set(label_by_uid.values()), dict(proposal_policy=policy)`: proposes every envelope label; the connectivity prefilter then runs as before.

Per generator (line numbers of the 16a00eed file):
 P1 all_determinant_connected (:224-240, heat_bath_epsilon = 0) and P2 heat_bath_screened (eps > 0):
   `heat_bath_destination_determinants` (:202-221): builds a PyCI wfn of the bag (D add_det), `pyci.add_hci(ham, wfn, coefficients, eps)`, reads back the added determinants.
   add_hci "evaluates every single and double excitation of every source whatever epsilon is (no sorted-integral screening)" (docstring :16-19; DOC, PyCI internals not read).
   Cost: time O(D x X) matrix elements, X = excitations per determinant = N_a V_a + N_b V_b + C(N_a,2)C(V_a,2) + C(N_b,2)C(V_b,2) + N_a V_a N_b V_b (:195-199) = O(N^2 (n-N/2)^2); memory O(number of selected destination determinants) <= D x X.
     X = 1,225 for (10e,10o)?  -> computed below; 2,835 at (10e,14o) and 4,235 at (22e,16o) are DOC numbers (handoff_2026-10-26 §1) - check by formula below.
   Enumerates: singles and doubles of the D bag determinants. NOT the envelope, NOT a label's determinant list. Classical, bitstrings + psi_0 only. Polynomial in D, n, N.
   Then `_finalize` (:171-190): np.unique of destination labels, isin against active and bag labels: O(D X log).
 P3 hamiltonian_term_masks (:295-307): catalog (:260-278) = distinct XOR masks of nonzero h_pq and (pq|rs): one pass over n^2 + n^4 integrals, at most C(n,2)+C(n,4) distinct masks; proposals = `sources[:, None] ^ catalog.masks[None, :]` -> L_src x F labels, F <= C(n,2)+C(n,4) = O(n^4). Time/memory O(n^4 + L_src n^4). No psi_0 amplitudes needed beyond which labels are present (source choice `nonzero_reference_weight_labels` uses |c_j|^2 of psi_0, classical). Polynomial.
 P4 bounded_hamiltonian_term_masks (:310-365): draws max_attempts (source, mask) pairs; O(T_attempts) + catalog O(n^4). Output <= max_unique_labels. Polynomial and bounded by construction.
 exhaustive_label_scores (:379-435): diagnostic/offline table over a DECLARED POOL (every pool state external to the reference, no prefilter), batched at 200,000 support determinants: enumerates every pool label and every determinant of each -> diagnostic only.

DOC (PROPOSALS docs/unsolved/2026-10-15_candidate_proposals_offline.md):
 - §1: "No policy changed any result": 54 paired runs (6 cells x 3 budgets x 3 arms), both finalists admitted exactly the baseline's labels, energies bit-identical. N2 only, one replicate, R = 3, D_res > 1e-4 Ha^2 (§5).
 - §1/§4: heat-bath eps = 1e-4 Ha scored 19-77 % of the baseline's labels end to end; per cell (labels scored in rounds 2-3, baseline / P3 / P2): 10o 1.10 A 690/142/138; 10o 1.50 A 676/128/128; 10o 2.50 A 409/409/97; 14o 1.10 A 1,600/1,573/1,071; 14o 1.50 A 1,685/1,663/1,247; 14o 2.50 A 2,523/2,522/1,933.
 - §4: admission scoring time (s), baseline / P2: 10o 1.10 A 0.27-0.32 / 0.06-0.10; 10o 1.50 A 0.28-0.40 / 0.07-0.13; 10o 2.50 A 0.85-1.88 / 0.38-0.44; 14o 1.10 A 2.6-3.6 / 1.8-2.8; 14o 1.50 A 2.8-4.4 / 2.1-3.4; 14o 2.50 A 6.4-13.3 / 4.8-12.9 (ranges over the three shot budgets 1e5/1e6/1e7).
 - §2: P1/P2 generation time "<= 2.4 s everywhere here".
 - §3: exhaustive scoring 0.15 s (10o 1.10 A) to 9.9 s and 1.2 GB (14o 2.50 A, 660,520 support determinants in 4 batches).
 - §3: at 14o 2.50 A P1 proposes 1,341 labels in the pool and 5,254 OUTSIDE the pool; P3 (tol 1e-10) 1,341 in / 1,937 outside; P2 eps=1e-4 1,038 in / 29 outside. "the 14o pools are CSF-span screened, so labels outside the pool are mostly ones the screen removed" (§5).
 - §3 line 9: "every UCSF support is the label's whole M_S = 0 determinant set (checked for all six pools)" -> M = C(s,s/2) x C(n-s,(N-s)/2) (function number_of_ms0_determinants :152-155).
 - handoff_2026-10-26 §2 (MAIN docs): at Fe2S2 (22e,16o) the term-mask catalog has 1,940 masks at tolerances 0, 1e-10, 1e-6 Ha = every weight-2 (120) and weight-4 (1,820) mask, so P3 prunes nothing there [meas in that doc]; P4 "lost admitted labels (recall 0.17-0.46 at B = 100-300)" on N2 14o 2.50 A.

### Formula checks (my own arithmetic with math.comb, 04:10)
 - excitations per determinant X = 875 (10e,10o), 2,835 (10e,14o), 4,235 (22e,16o): the two DOC numbers (2,835; 4,235; handoff_2026-10-26 §1) reproduce from the 16a00eed formula (:195-199).
 - envelope labels: N2 10o s<=6: 1+45+210+210 = 466 (DOC "466 states" ok); N2 14o s<=8: 7,099; Fe2S2 (22e,16o) s<=10: 1+120+1,820+8,008+12,870+8,008 = 30,827 (DOC table ok).
 - determinants per label M = C(s,s/2) C(n-s,(N-s)/2): N2 14o: 2,002 / 990 / 720 / 560 / 420 (s = 0..8); 22e16o: 4,368 / 2,002 / 1,320 / 900 / 560 / 252 (matches the DOC table).
 - Sum over the envelope of M: N2 14o s<=8: 3,755,752 of the 4,008,004 M_S=0 determinants (94 %); N2 10o s<=6: 56,952 of 63,504 (90 %); 22e16o s<=10 (= no cap): 19,079,424 = the whole FCI space.
   => building every envelope UCSF up front stores (and exponentiates over) essentially every determinant of the active space. This is the contract's "enumerate every determinant of the active space", done once in the warm-up (before the CSF-span screen prunes: screen happens BEFORE the UCSF build, main.py:1836-1846, so the build covers only the screened labels).

## (e) measured: every candidate vs admitted only  (RAW)

Source 1: MAIN/experiments/cost_anatomy_2026-10-25/rebuild.csv (704 rows; 464 with rb_hits = 0). Every row with rebuild seconds has donors = round_candidates (every connected candidate rebuilt before scoring). Median rb_total per run (sum over the run's admission rounds), R = 3 / R = 5:
   N2 10o 1.10 A D_res>1e-6: 9.0 s / 13.2 s; Fe2S2 10o D_res>1e-6: 14.8 s / 20.3 s;
   N2 14o D_res>1e-6: 172.3 s / 242.7 s (1.10 A), 185.9 s / 252.9 s (1.50 A), 197.2 s / 249.2 s (2.50 A).
   Split at 14o 2.50 A, R = 3 (medians): residual 2.6 s, angles 134.1 s, UCSFs + <U|H|U> 59.1 s. (consistent with DOC "165-260 s per 14o run ... compute_per_csf_thetas is 110-155 s of it", handoff_2026-10-26 §3 item 3.)
Source 2 (spot-check, read by me from the round summaries): MAIN/experiments/N2_14o_sweep_psi0_angles_spin_targeted/<arm>/<geom>/replicate_1/uniform_sectors/Results_*/round_summary_*shots1000000*_admitDres1e-06_anglerefpsi0cap_donors{cand,adm}.csv
   (N2 (10e,14o) window 0-13, 1e6 shots, R = 3, uniform shots over active states, D_res > 1e-6 Ha^2, one replicate)
   | geom | round | connected candidates | newly admitted | rebuilt: every candidate | seconds | residual dets | rebuilt: admitted only | seconds | residual dets |
   | 1.10 A | 2 | 268 | 198 | 268 | 21.83 | 34,122 | 198 | 16.42 | 24,882 |
   | 1.10 A | 3 | 1,233 | 630 | 1,233 | 162.25 | 389,060 | 630 | 63.20 | 174,200 |
   | 1.50 A | 2 | 277 | 224 | 277 | 22.65 | 35,376 | 224 | 17.96 | 28,380 |
   | 1.50 A | 3 | 1,319 | 810 | 1,319 | 180.48 | 428,156 | 810 | 88.10 | 236,552 |
   | 2.50 A | 2 | 278 | 222 | 278 | 22.26 (cache hit: replayed) | 35,508 | 222 | 18.17 (hit) | 28,116 |
   | 2.50 A | 3 | 1,397 | 909 | 1,397 | 176.45 | 459,412 | 909 | 100.55 | 273,204 |
   Ratio admitted-only seconds / every-candidate seconds in round 3: 0.39 (1.10 A), 0.49 (1.50 A), 0.57 (2.50 A). Admissions identical in the two arms (same n_newly_admitted), as the code guarantees for D_res (support only).
   ~0.13 s per rebuilt label (162.25 s / 1,233) on one thread among several processes.
RAW side finding: in round 3 the "connected" candidates are EVERY not-yet-admitted pool label: 1.10 A pool 1,432 - 199 admitted = 1,233 = n_candidates; 1.50 A 1,544 - 225 = 1,319; 2.50 A 1,620 - 223 = 1,397 (pool sizes: DOC, PROPOSALS report §2 and rebuild.csv n_admitted_last of the all-states rows 1432/1544/1620). So after one admission round `connected_to_psi0` prunes nothing at 14o: the baseline proposal = the whole (screened) envelope.

## (f) CSF-span screen (CHEAP csf_span_screen.py; flag --csf_span_weight_threshold; headline setting 1e-12 at N2 14o, NOT set at N2 10o / Fe2S2 10o)

Headline settings read from CHEAP/studies: n2_14o_window0-13_end_to_end.toml has `csf_span_weight_threshold = 1e-12` in every arm (lines 122, 185, ...); n2_10o_end_to_end.toml and fe2s2_10o_end_to_end.toml contain 0 occurrences (no screen); fe2s2_22e16o_growth.toml declares 1e-12 and 1e-10 arms (study on hold).
CODE main.py:1836-1846: screen runs on `filtered_CSFs` = the WHOLE generated envelope, after the CSF cache write and before `_round_schedule` and the UCSF build.
CODE csf_span_screen.py:134-148 screen_csfs -> csf_span_ground_state (:42-53) -> span_hamiltonian (:86-113):
   loop `for mu, (onvecs, _, coefficients) in enumerate(list_states): for onvec, coefficient in zip(onvecs, coefficients): ... wfn.add_det(...)` -> the union of the determinants of EVERY envelope CSF;
   `op = pyci.sparse_op(ham, wfn)` over that union; `(basis.T @ dets @ basis)` = C^T H C, an L_env x L_env sparse matrix;
   span_ground_state_in_start_sector (:116-131): two `eigsh(span, k=1, which='SA', tol=1e-10)` solves (deterministic start + random start check).
   keeps `weights > threshold` (:147).
Inputs: CSF coefficients are the analytic genealogical (Clebsch-Gordan) ones: no UCSF amplitude, no sampling. Purely classical pre-processing.
Complexity: U = number of determinants in the union = sum_s C(n_w,s) * d(s), d(s) = determinants of one singlet CSF of s open shells (<= C(s,s/2));
   time O(U * X) for the PyCI operator (X = connected determinants per row actually present, <= min(U, O(N^2 n^2))) + O(iters * nnz(C^T H C)), memory O(nnz(H_union)) * 16 B + L_env^2-ish for the span matrix (sparse).
   With a seniority cap s_max: O(n^{s_max} 2^{s_max}); without a cap: exponential in n.
Enumerates: every label of the envelope and every determinant of each label's seed CSF (not the label's whole M_S = 0 set).
RAW size check (file sizes only, nothing loaded): CHEAP experiments/cheap_pair_excitation_orders_2026-11-15/ucsf_cache_n2_14o/csf__n2_2_50_ccpvdz_14o10e_FCIDUMP__csf0-13__senmax10__c02155b4/
   coeffs.npy = 4,229,816 B -> (4,229,816 - 128)/8 = 528,711 CSF coefficients = determinants of the union; csf_span_weights_tol1e-10.npy = 64,928 B -> 8,100 weights (= 8,100 labels, no cap, s <= 10).
   Formula: sum_s C(14,s) C(s,s/2) = 1 + 182 + 6,006 + 60,060 + 210,210 + 252,252 = 528,711. Exact match -> d(s) = C(s,s/2) and the union is 528,711 determinants (13 % of the 4,008,004 M_S = 0 determinants).
   CONFLICT (DOC vs RAW/CODE): bug ledger O-32 note of 2026-10-31 says "the CSF-span solve before the pair ordering (PyCI operator over about 4M SDs) peaks at 15-21 GB per geometry". The stored CSF entry and span_hamiltonian's loop give 528,711 determinants for the unscreened, uncapped 14o envelope, not ~4M. The 15-21 GB (DOC, not re-measured) is then the operator over 0.53M determinants. csf_span_screen.py:13 docstring ("The cost follows that union (sum of 2^Omega-ish CSF sizes), not the FCI space") agrees with the cache, not with the ledger note.
Measured: RAW timings.csv t:csf_span_screen 27.5 / 30.2 / 31.8 s in the three single warm-up solves (capped s<=8 envelope, 7,099 CSFs, 2026-10 runs); DOC O-32: "about 3 min" and 15-21 GB peak per geometry for the uncapped 8,100-CSF envelope (2026-10-31).
DOC counts kept by the screen at 1e-12 (N2 14o, s<=8 envelope of 7,099): 1,432 / 1,544 / 1,620 states at 1.10 / 1.50 / 2.50 A (PROPOSALS report §2; RAW cross-check: rebuild.csv n_admitted_last of the all-states arms = 1432 / 1544 / 1620).
DOC (O-32 note 2026-10-29): the 1e-12 screen drops 5,555 / 5,479 CSFs (1.50 / 2.50 A) "mostly symmetry-forbidden, but 237 / 152 of them hold real FCI weight (7.6e-6 / 5.3e-5 in all)".
DOC (PROPOSALS report §3, 14o 2.50 A): heat-bath eps = 1e-4 Ha proposes 29 labels OUTSIDE the screened pool (1 at 1.10 A, 0 at 1.50 A); all-determinant-connected proposes 5,254 outside (noise integrals up to 1.9e-7). Their D_res was never computed (not in the pool), so whether the screen removes labels that D_res > 1e-6 would admit is NOT established by that report.

## (b)+(d) RAW spot-check: what the baseline scores each round, screened vs unscreened (read by me 04:35)

Files: CHEAP experiments/cheap_pair_excitation_orders_2026-11-15/end_to_end/{n2_14o_unscreened,n2_14o_screened}__quarter_pi__global_energy_lowering_from_secular_equation/1.10/replicate_1/en/Results_1.10A_stretch/round_history_*shots1000000_*.csv and round_summary_*.csv
Cell: N2 (10e,14o) window 0-13, 1.10 A, 1e6 shots, R = 3, exact PT without amplitude access, D_res > 1e-6 Ha^2, seed sector {0}, sector_step 10, no seniority cap (sen10), cap pi/4, one replicate (replicate 1).
(unscreened arm: donors = round_admitted_candidates [file token donorsadm]; screened arm: donors = round_candidates [donorscand].)

| pool | labels in pool | sum of M over the pool (determinants) | round | labels scored (connected candidates) | support determinants scored | admitted (D_res > 1e-6) | D_res <= 1e-12 (of them exactly 0) | bag D of the psi_0 used |
| unscreened | 8,100 | 4,008,004 (= every M_S=0 determinant of (10e,14o)) | 2 | 1,092 (= C(14,2)+C(14,4): sen 2: 91, sen 4: 1,001) | 810,810 | 199 | 846 (502) | 104 |
| unscreened | | | 3 | 6,896 (sen 2: 72, 4: 821, 6: 3,003, 8: 3,000) | 3,604,080 (89.9 % of 4,008,004) | 649 (sen 4: 51, 6: 491, 8: 107) | 5,514 (1,576) | 4,812 |
| screened 1e-12 | 1,492 | 799,236 | 2 | 268 | 198,090 | 198 | 25 (25) | 104 |
| screened 1e-12 | | | 3 | 1,236 | 635,180 | 633 | 40 (32) | 4,694 |

Readings (RAW):
 1. Unscreened, the round-3 admission computes <d|H|psi_0> on 3,604,080 determinants (90 % of the active space) from a psi_0 of 4,812 determinants, to admit 649 labels. 5,514 of the 6,896 scored labels (80 %) have D_res <= 1e-12 Ha^2 (symmetry-forbidden or noise). => "every not-yet-admitted label of the envelope each round" is, in practice, "nearly every determinant of the active space each round".
 2. Round 2 (identical psi_0 in both arms: same seed, one seed label): unscreened admits 199, screened 198 -> the 1e-12 CSF-span screen removed 1 label that D_res > 1e-6 admits. Totals after round 3: 849 vs 832 (17 more unscreened; DOC pair-order report §5 "17-26 of them outside the screened pool": this cell = 17, consistent). Round-3 psi_0 differs between arms (different pools and donor sources), so only round 2 is a clean paired comparison.
 3. Seniority-10 labels (1,001) are in the pool but were never scored: after round 2 psi_0 holds seniority <= 4, and `connected_to_psi0` reaches open-shell distance <= 4, i.e. seniority <= 8 in round 3. From seed {0} the reachable seniority after admission round r (r >= 2) is <= 4 (r - 1). With R = 3 the "no seniority cap" runs at 14o are capped at seniority 8 by connectivity; seniority 10 needs R >= 4. (CODE: utils :1098-1106; RAW: 'by seniority scored' above.)
 4. Rebuild cost in these two runs (round 3): unscreened admitted-only 649 labels 64.07 s; screened every-candidate 1,236 labels 147.90 s (rebuild_seconds_total, cache miss).
