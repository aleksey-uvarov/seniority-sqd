# Tractability audit: solve, spin targeting, EN denominator, psi_0, orbital rotation, residuals, diagnostics + measured cost table

Agent: audit_solve_rotation_costs (read-only fan-out, 2026-11-16).
Code read in CHEAP = /Users/rodrigo/Desktop/my_repos/seniority-sqd-cheap-pair-excitation-orders (branch cheap-pair-excitation-orders).
Run data in MAIN = /Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments/.

Labels: CODE = read in code (path:line), DOC = a document says so, RAW = read/recomputed from a stored record.
Symbols: n orbitals, N electrons, L labels proposed, D subspace dimension (determinants), S shots, s seniority of a label,
M determinants of a label, P pair excitations of a label.

Status: COMPLETE (see end of file).


## 0. Sources located (first pass)

- DOC MAIN/experiments/cost_anatomy_2026-10-25/README.md: timings from logs only (nothing rerun); 15,252 `param_sweep_results*.jsonl`
  records from 2026-10-21 onward; "Rotation time = execution_time − [TIMING] total, because total is printed before the rotation
  (main.py ~2367 vs ~2389). Threads pinned to 1 (sqdlab/sweep.py), 2-6 processes at once." `rebuild_seconds_*` "replay the original
  run's seconds on a rebuild-cache hit".
- DOC MAIN/docs/handoff_2026-10-26_proposals_bottleneck_lucj_krylov.md §3 "The rate-limiting step (measured)": code revisions of the
  timed runs = 089967b9, 6360ae82, 332f496b, 39be7b9e "each with its launch diff"; one thread per process, 2-6 processes at once.
  DOC table (median seconds per cell; "Sampling" = whole `adaptive_sampling` stage: rounds, round solves, admission and allocation scoring):

  | cell (N2 14o window 0-13 unless stated) | sampling s | of it psi_0-angle rebuild s | final diag s | rotation s | total s | D dets |
  |---|---|---|---|---|---|---|
  | 1.10 A, 1e5 shots, R=3, headline (psi_0 angles, D_res>1e-6, exact PT) | 266 | 205 | 2 | 66 | 338 | 30k |
  | 2.50 A, 1e7, R=3, headline | 612 | 192 | 12 | 470 | 1,099 | 155k |
  | 2.50 A, 1e8, R=3, headline | 835 | 199 | 20 | 748 | 1,610 | 246k |
  | 2.50 A, 1e8, R=5, headline | 7,458 | 251 | 29 | 1,249 | 8,743 | 308k |
  | 2.50 A, 1e8, R=3, residual-norm allocation | 225 | - | 20 | 710 | 962 | 256k |
  | 2.50 A, 1e8, uniform baseline | 287 | - | 45 | 1,862 | 2,203 | 494k |
  | Fe2S2 10o, 1e7, R=3, psi_0 exact PT | 32 | - | 0.6 | 21 | 54 | 13k |
  | N2 10o 1.50 A, 1e7, R=3, psi_0 exact PT | 16 | - | 0.2 | 8.5 | 25 | 8.8k |

  DOC findings there: final diagonalization 0-3 % of wall time in every measured cell; exact-PT allocation scorer 35-45 % of an N2 14o
  cell at R=3, 80-85 % at R=5; rotation 50-97 % with cheap allocators; exact-PT cost model time ~ c * sum_r N_cand,r * D_{r-1},
  c = 27-41 ns in all 40 14o cells; rotation = 30-43 x the final diagonalization; all 258 N2 14o records hit the 20-iteration cap, 20th
  step still gains median 0.013 mHa (max 0.62), energy left after iteration 10 median 0.19 mHa (p90 0.84, max 9.7); psi_0-angle rebuild
  165-260 s per 14o run flat in shots; one-time warm-up 6,600-9,440 s per geometry at 14o (O-32), cached; "There are no per-round timers today."
  (All DOC; RAW spot-checks in section 9 below.)

## 1. (a) Subspace diagonalization — CODE (CHEAP)

- Final solve, default path (`--split_spins` off = QSENSE setting): CHEAP main.py:2448-2461.
  `ham = pyci.hamiltonian(args.input)`; `wfn = pyci.fullci_wfn(...)`; one `wfn.add_det` per sampled determinant (Python loop over D);
  `op = pyci.sparse_op(ham, wfn)` (explicit sparse CI matrix); `ground_state(op, wfn, ham.ecore, tol=final_tol, total_spin=target_total_spin)`
  with `final_tol = args.eigensolver_tol or 1e-9` (main.py:2457).
- `ground_state` CHEAP utils_sample_reallocation_optimized.py:2123-2137: without spin targeting `op.solve(n=1, tol)` (PyCI's own sparse
  eigensolver); with `total_spin=0` it calls `singlet_ground_state` (2069-2120).
- Round solves (psi_0 each round): `make_pyci_diagonalizer` CHEAP utils_sample_reallocation_optimized.py:2140-2319. Keeps `ham`, `wfn`,
  `op` alive; each round adds only the new determinants (`wfn.add_det`, 2289-2299), `state["op"].update(ham, wfn)` (2302), warm start
  = previous vector zero-padded (2306-2312). Cold path (2245-2254) for a non-prefix set (block leave-out scorers only).
- Split-spin path (UCJ-SQD baseline, `--split_spins`): PySCF `selected_ci.kernel_fixed_space` over (unique alpha strings) x (unique beta
  strings), main.py:2527-2558. Dimension = |A| x |B| <= D^2: polynomial in D, but quadratic blow-up of the subspace; baseline only.
- Cost (derived from these loops, not timed here): operator build = for each of D determinants, its nonzero couplings to the other D
  determinants: O(D * min(D, N_conn)) elements, N_conn = single + double excitations of one determinant = O(N^2 (n-N/2)^2)
  (DOC handoff 10-26 §1: 2,835 at 14o, 4,235 at 22e16o [est]); memory 16 bytes per stored element (DOC same §1 row "Round and final
  diagonalization"). Solve = Lanczos/ARPACK iterations x nnz. Polynomial in D and n; nothing beyond the D sampled determinants is
  enumerated. Contract verdict: within contract.
- Memory note DOC (handoff 10-26 §1): "Fine up to ~1e6 determinants; ~35 GB at 3e6 [est]".

## 2. (b) Spin targeting (`--enforce_spin_symmetry`) — CODE (CHEAP)

- Flag -> `target_total_spin = TOTAL_SPIN if args.enforce_spin_symmetry else None` main.py:1745; TOTAL_SPIN = 0 (main.py:80).
  Passed to (i) round solves `make_pyci_diagonalizer(args.input, nelec, total_spin=target_total_spin)` main.py:2158, (ii) final solve
  main.py:2458, (iii) rotation `run_rotation_and_report(..., total_spin=target_total_spin)` main.py:2496-2503.
- Mechanism = S^2 PENALTY on a determinant set CLOSED under spin flips (not a projector):
  `_singlet_ground_state` utils_sample_reallocation_optimized.py:2085-2120: builds `s2 = spin_squared_matrix(alpha, beta, nbasis)`,
  solves lowest root of `H + SPIN_PENALTY_HA * S^2` with SPIN_PENALTY_HA = 1.0 Ha (line 41); dense `eigh` if D < 200
  (DENSE_SPIN_SOLVE_MAX_DETS, line 43; builds the dense matrix column by column via op.matvec, O(D^2) with D<200), else scipy ARPACK
  `eigsh(LinearOperator, k=1, which="SA", v0=start, tol)` (2101-2111). Start vector = fixed random vector (rng seed 0) + warm start
  with weight SINGLET_SOLVE_START_PERTURBATION = 1.0 (2106-2109): the warm start is deliberately diluted.
  Afterwards `<S^2>` of the returned vector is checked: `abs(spin) > SPIN_TOL (1e-6)` raises SpinTargetingError (2115-2119).
  Energy returned = `vec @ op.matvec(vec) + ecore` (bare H expectation, no penalty) (2120).
- Closure is REQUIRED and checked: `spin_squared_matrix` utils_sample_reallocation_optimized.py:197-231 raises
  "the determinants are not closed under S^2 (a spin flip of an open-shell determinant is missing)" (224-225). It loops over all
  ordered orbital pairs (p,q) (`itertools.permutations(range(norb), 2)`, line 216) = n(n-1) vectorized passes over D with a
  `searchsorted` -> time O(n^2 * D log D); nnz(S^2) <= D * (1 + (s/2)^2) for a determinant with s open shells at M_S = 0
  (one off-diagonal element per (alpha-only p, beta-only q) pair). Limit: norb <= 32 (line 202-203).
- Docstring caveat (2075-2076), CODE: "Not caught: ARPACK can stop on an excited singlet when the start has too little weight on the
  lowest one; the random part of the start makes that unlikely, not impossible."

### 2b. Spin completion (closure under spin flips) — CODE (CHEAP)

- Between rounds (`--enrich_between_rounds`): `enrich_list_fn=spin_complete_determinant_list` main.py:2242; applied to each round's newly
  sampled determinants BEFORE the round solve, utils_sample_reallocation_optimized.py:839-848. After sampling (`--enrich_samples`):
  main.py:2404-2407 (sampling run) and 2430-2433 (read-only post-processing run).
- `spin_complete_determinant_list` CHEAP utilcsf.py:4477-4510 (+ `_spin_completed_sequence` 4513-): for each distinct
  (spatial occupation, n_alpha) pattern among the inputs, every placement of the n_up alpha electrons among the k open shells:
  C(k, n_up) determinants (`math.comb(k, up)` line 4529; scalar reference `check_and_enrich_ucsf` 4421-4457 uses
  `itertools.combinations(open_orbitals, n_up)`). Input patterns already seen are skipped (4488-4495), so the work scales with the
  OUTPUT (the completed set = the subspace actually diagonalized), not inputs x C(k,k/2).
- NAMED EXPONENTIAL-IN-s COST: each sampled spatial configuration with s open shells contributes C(s, s/2) determinants to D
  (s=2: 2, 4: 6, 6: 20, 8: 70, 10: 252, 14: 3,432). Bounded by s <= min(N, 2n-N) and by the seniority set of the run
  (N2 10o {0,2,4,6}: <= 20; N2 14o {0..8}: <= 70; Fe2S2 10o s<=10: <= 252). It is not a hidden cost: it IS the subspace dimension D
  (D = sum over sampled configurations of C(s, s/2)), and every later step is polynomial in that D. It never enumerates a label
  (a label's doubly-occupied arrangements are not completed, only the open-shell spin patterns of configurations that were sampled).
- Round ordering guarantee CODE (utils:839-848): partners are appended after the round's sampled determinants, so the incremental
  diagonalizer's prefix contract holds.

### 2c. Residual fix and intruder counts (spin targeting commit 36785f52) — CODE + DOC

- CODE utils_sample_reallocation_optimized.py:1252, 1275-1279: `make_en_scorer` counts candidates and those skipped by the guard:
  `en_denominator = _cached_hdiag(...) - ground_state_energy`; `if en_denominator < DIV_GUARD: n_skipped_by_guard += 1; continue`
  (DIV_GUARD = 1e-13 Ha, line 40). Written per (round, state) to `scorer_diagnostics_<stem>.csv` with columns round, uid, candidates,
  skipped_by_guard, score (1287-1288; main.py:2365-2367 behind `--export_round_history`). These are the "intruder counts".
  Bookkeeping only: "the scores are unchanged" (1218).
- DOC bug ledger O-22 (CHEAP docs/21_CODE__BUG_LEDGER.md:228-262), status OPEN (owner decision): "Measured with targeting, admission
  D_res > 1e-6 and R = 3 or 9: the guard dropped 0 candidates, and en_config found 0 configurations below E0, in every Fe2S2 {10},
  N2 10o (1.10, 1.50, 2.50 A) and N2 14o (1.10, 1.50 A) run. Only the Fe2S2 {0} stress test had them: 2,524-3,742 candidates dropped
  per run." (DOC, RAW spot-check in section 9.)
- "Residual fix" = the admission/allocation residual r = <d|H|psi_0> is taken in the UCSF (interleaved) phase convention:
  `ucsf_support_residuals` multiplies PyCI's H psi_0 by `pyci_to_interleaved_phase` (utils:1046-1047), and psi_0 passed to
  Helm-element contractions must be an `InterleavedDeterminantVector` (utils:143-195, enforced at 974-975).

## 3. (c) EN denominator under spin targeting (bug ledger O-22) — CODE (CHEAP)

- WHERE: utils_sample_reallocation_optimized.py:1275 inside `make_en_scorer.scorer`:
  `en_denominator = _cached_hdiag(candidate_occ_vec, candidate_decimal) - ground_state_energy`
  = determinant diagonal h_dd (scalar `Helm_between_SDs(d, d)`, cached per determinant, 935-950) minus E_0 of the previous round's
  psi_0 (under spin targeting: the bag's lowest SINGLET, not necessarily its lowest root). Guard: skip when < 1e-13 Ha (1277-1279).
  The 2x2 (two-state) form is named in the comment but "deliberately NOT used yet (it would change [exact PT]'s values vs every past
  run)" (1266-1274).
- Alternatives implemented, selectable with `--adaptive_sampling_scorer`:
  - `en_config` (utils:1403-1448): per unseen spatial configuration P, r_P on its determinants, eps_P = r_P.H_PP.r_P/|r_P|^2,
    D_P = two_state_lowering(|r_P|^2, eps_P - E_0) >= 0. Needs dense H_PP of EVERY configuration of every scored state
    (`configuration_hamiltonian_blocks(snap.det_arrays, ...)`, 1339-1360, 1418-1419) -> enumerates every determinant of each active
    label; memory DOC O-22: "~7.5 GB at full N2 14o; ~9.4 GB at Fe2S2 22e16o up to seniority 10" [est].
  - `residual_norm` (utils:1451-1472): sum of r_d^2 over the state's out-of-bag determinants, no denominator.
- COST of the headline scorer (`en`, exact PT; without amplitude access `sampling_prob = 1.0`, line 1260): the loop at 1257 runs over
  `snap.det_decimals` = EVERY determinant of the label (M per label), for every active label, every scored round; per candidate a
  bag-wide numpy comparison `np.count_nonzero(candidate_occ[None,:] != bag_occ_matrix, axis=1)` (980) = O(D * 2n), then scalar
  `Helm_between_SDs` on the connected ones (986-990). Time O(sum_active M_b * D * n) per round; memory O(D * 2n) + the label lists.
  => It ENUMERATES EVERY DETERMINANT OF EVERY ACTIVE LABEL (contract: not allowed for a non-Q1/Q2 step). Without amplitude access it
  reads no amplitude, but it reads the label's full determinant list `state[0]`, `state[1]` (the support stored with the emulated UCSF).
  The denominator itself (h_dd - E_0) is O(N^2) per determinant. (Allocation is another agent's step; recorded here because the
  denominator lives in this loop.)

## 4. (d) psi_0: what it is and how it is updated — CODE (CHEAP)

- psi_0 = eigenvector of the round's subspace solve, a float vector of length D_r (the bag after round r, spin-completed),
  in PyCI's phase convention: `diag_cache['_E0'], diag_cache['_vec']` set at utils_sample_reallocation_optimized.py:875-886 after each
  round's draws + spin completion, by `scorer_args.diagonalize_fn` = `make_pyci_diagonalizer(...)` (main.py:2158). Purely classical
  (D numbers); contract: allowed.
- Consumers of psi_0 in the next round: (i) sector admission `_admit_candidates(..., diag_cache['_E0'], diag_cache['_vec'], ...)`
  utils:675-679; (ii) the allocation scorer via `ctx.ground_state_energy/vector` utils:738-740; (iii) psi_0-referenced angles
  `rebuild_candidates_fn(uids, bag, E0, psi0)` utils:1157 -> `Psi0ReferencedUcsfBuilder.__call__` psi0_referenced_angles.py:335-404;
  (iv) export callback `on_round_ground_state` (utils:897-900; "nothing it does reaches the sampling", docstring 508-513).
- A failed round solve clears psi_0 (`diag_cache.clear()`, utils:893) and the next round falls back to uniform; under spin targeting a
  `SpinTargetingError` is re-raised and stops the run (utils:887-888).
- psi_0-angle rebuild (`--en_csf_angle_reference previous_round_psi0`), psi0_referenced_angles.py:335-404, steps and what they enumerate:
  1. `needed` = distinct determinants of each candidate CSF and of each of its selected pair-excited CSFs
     (`_needed_occupations`, 215-236): <= L_cand * (1 + P) * (determinants of one CSF, <= C(s, s/2)). Label-local; NOT the label's
     whole determinant list. (seconds_residual)
  2. r(d) = <d|H|psi_0> on `needed` by ONE PyCI sparse operator, rows = the smaller of bag / requested, columns both
     (`pyci_coupling_to_bag`, utils:1005-1029): time/memory O(min(D, |needed|) * couplings into the other set).
  3. angles: `per_csf_thetas.compute_per_csf_thetas(... reference_residual=residual, angle_cap=..., donors_from_these_csfs=...)`
     (368-375). (seconds_angles; DOC handoff 10-26 §3: 110-155 s of the 165-260 s rebuild at 14o.)
     With the DEFAULT donor source (not `round_candidates`), `_coupling_requests` adds "the canonical CSFs of the donor sectors"
     (`per_csf_thetas.donor_csf_items(n_spatialmo, nelec, actmo_start, actmo_end, sen, pool_pairs)`, 191-197) = every CSF of whole
     global-seniority sectors -> enumerates every label of those sectors. The headline arm uses donors = round candidates
     (file token `anglerefpsi0_donorscand`), where this branch is skipped (191).
  4. `_states` -> `make_Uvec_full` (283-304): the UCSF vector itself = Q1 emulation (dense generators over the label's pair-excitation
     space); then `ucsf_diagonal_energies(new_states, ...)` (382) = <U|H|U> from the UCSF AMPLITUDES (csf_span_screen.py:56-70,
     C^T H C over the state's determinants). (seconds_ucsfs_and_energies)
     -> <U|H|U> needs amplitudes: a DIAGNOSTIC under D_res gating (D_res ignores it, utils:1057-1062), but a METHOD INPUT under
     `--sector_admission_scorer two_state_energy_lowering` (utils:1072-1077) and it is computed in both cases, with no flag.
- New on CHEAP (pair orders, 2026-11-15/16): `reorder_pairs_against_psi0` (main.py:2083, flag value
  `--ucsf_pair_excitation_order two_state_lowering_vs_angle_reference`) reorders each rebuilt state's pair rotations by the two-state
  lowering of the pair-excited CSF against psi_0, from quantities already in the angle rows (`_orders_against_psi0`, 306-332):
  O(P log P) per label, no new enumeration.

## 5. (e) Orbital rotation after sampling (`--rotate_orbitals --rotation_gradient_method analytical --rotation_max_macro 20`) — CODE (CHEAP)

- Entry: main.py:2478-2503 -> `run_rotation_and_report` orbital_rotation_utils.py:518-591 -> `micro_casscf` 400-448.
- Inputs: the final subspace state (PyCI wfn over the D determinants + coefficient vector), spatial integrals. NO UCSF amplitude,
  no reference state. Classical; contract: within.
- Per macro-iteration (loop 425-442, at most `max_macro` = 20; stop when |dE| < energy_tol = 1e-8 Ha, line 439):
  1. `extract_rdms_from_pyci` (263-282): `pyci.compute_rdms(wfn, coeffs)` + `pyci.spinize_rdms` -> spin-orbital 1-RDM (2n)^2 and
     2-RDM reshaped ((2n)^2, (2n)^2), DENSE. Time ~ the connected determinant pairs inside the subspace (same scaling as building H:
     O(D * min(D, N_conn))); memory (2n)^4 * 8 B (n=14: 4.9 MB; n=16: 8.4 MB).
  2. `optimize_orbitals_for_sqd` (285-345): L-BFGS-B, `max_iter=100`, over n(n-1)/2 pair angles (all spatial pairs, 309-310), RDMs
     frozen. Each objective call: integral transform O(n^5) (84-115), inflation to spin orbitals (2n)^4, and the generalized Fock
     `X = V @ G.T` with V, G dense (2n)^2 x (2n)^2 (160-166) = O((2n)^6) flops. Independent of D.
  3. `rediag_in_rotated_frame` (365-397): a NEW `pyci.hamiltonian`, NEW `pyci.sparse_op(ham_rot, wfn_rot)` (395) and a COLD
     `ground_state(..., total_spin)` (396, no c0): under spin targeting it rebuilds S^2 and starts ARPACK from the fixed random vector.
  => rotation cost ~ max_macro * (one RDM build + one operator build + one cold solve) + max_macro * n_lbfgs * O(n^6).
     Polynomial in D and n. Enumerates nothing beyond the D determinants.
- Memory: `op` of the final solve (main.py:2456) is still referenced while `op_rot` is built (no `del`), so two sparse operators are
  alive (DOC handoff 10-26 §3 finding 2 says the same: "Two operators stay alive during it ... the post-processing memory peak").
- Gradient caveat CODE (docstring 203-219; parser help main.py "--rotation_gradient_method"): the analytical gradient is "exact only
  at kappa=0 ... can converge to a materially worse local minimum than 'fd'"; default is 'fd', the headline uses 'analytical'.
- Not converged at 20: DOC handoff 10-26 §3 + RAW rotation_convergence.csv (section 9). Bug ledger O-37 (DOC, CHEAP
  docs/21_CODE__BUG_LEDGER.md:534-542), OPEN: an unconverged rotation ends at a point that depends on the ORDER of the determinants;
  "444 of 504 of its arm cells stopped at 20 macro-iterations"; of 17 control cells 12 reproduce within 6e-11 Ha, 5 differ by
  4e-7 to 3e-6 Ha; "Data impact. At most about 0.003 mHa on any after-rotation energy"; "Not tested: whether more macro-iterations
  remove the spread."
- Timing gap CODE: `[TIMING] total` is printed at main.py:2474, BEFORE the rotation (2478-2503); there is still no rotation
  checkpoint in CHEAP. Rotation seconds = record execution_time - [TIMING] total (as the cost-anatomy README does).
- `<S^2>` before/after rotation: `pyci_spin_square` (488-515), ||S+ psi||^2 with a Python loop over D determinants x beta-only bits:
  O(D * n), no FCI embedding; printed as `[ROTATION] S2_before= S2_after=` (590). Report only.

## 6. (f) Residual norms / D_res inputs — CODE (CHEAP)

- D_res(b) = ||r||^2 with r(d) = <d|H|psi_0> for every determinant d of the candidate state's SUPPORT
  (`support_residual_norm`, utils:1057-1062: `float(residual @ residual)`; coefficients and <U|H|U> are ignored).
- Inputs: psi_0 (D numbers), E_0 not used, the Hamiltonian, and the candidate's determinant LIST `state[0]`
  (`ucsf_support_residuals`, utils:1032-1048: `supports = [np.asarray(state[0]) for state in states]`, concatenated, ONE
  `pyci_coupling_to_bag` call for all scored candidates of the round).
- What it enumerates: EVERY DETERMINANT OF EVERY CONNECTED CANDIDATE LABEL (the support of the stored UCSF; when the UCSF holds every
  pair excitation this is the label's whole M_s = 0 determinant set, docstring 1058-1060). No amplitude is read, but the list is the
  one stored with the emulated state. Contract: "No step may enumerate ... every determinant of a label" -> violation as written.
- Candidates scored = envelope labels not yet admitted whose open-shell mask is within 4 orbitals of an open-shell mask present in
  psi_0 (`connected_to_psi0`, utils:1098-1106; `_connected_candidates` 1121-1128): loop over every not-yet-admitted envelope label
  (the list `[all_uids[i] for i in act_idx if all_uids[i] not in admitted]`, utils:677) x distinct source masks.
  -> enumerates the whole envelope each round (proposal rule P1; other agent).
- Cost: PyCI operator with rows = smaller of (bag, sum of candidate supports), columns = both (utils:1016-1026): time and memory
  O(min(D, sum_b M_b) * couplings). DOC handoff 10-26 §1: "~7 GB per copy at a 1e5 bag, ~34 GB at 5e5, with 2-3 copies alive [est]" at 22e16o.
- A tractable form exists in principle and in the repo: H|psi_0> has support only on determinants connected to the bag (<= D * N_conn
  singles/doubles), so sum_d r_d^2 grouped by open-shell mask gives D_res for every label that has ANY nonzero residual, without
  listing a label. PROPOSALS branch generators P1 (all determinant-connected) / P2 (heat-bath) do the connected enumeration
  (DOC handoff 10-26 §2); not on CHEAP's main path. (Proposal agent's step; noted only.)
- Recorded with every scored candidate, whichever score gates: D_res, D_2state and the capture fraction
  (`ADMISSION_DIAGNOSTICS`, utils:1117-1118, 1138-1140). D_2state and capture fraction use the UCSF coefficients
  (`coefficients @ residual`, 1076, 1113) = amplitude access. Gate = `s[sector_admission_scorer] > threshold` only (1169).

## 7. (g) References and diagnostics computed inside a run: flag / report-only / fed back? — CODE (CHEAP) unless marked

| item | where | behind a flag? | fed back into the method? |
|---|---|---|---|
| FCI solve of the whole active space | main.py:1854-1866 (`FCIAnalyzer.load_and_solve_fci`) | yes, `--clairvoyant` (off by default; comment "didn't work") | YES when the flag is on: `calculate_optimal_sample_allocation(fci_state_df=df_fci, ...)` main.py:2105-2106 sets the shot allocation. RAW: `clairvoyant: False` in the timed records' config. |
| FCI-fitted allocation constants | `--approx_clairvoyance_exp` (`--exp_gamma` default -11.1), `--approx_clairvoyance_boltzmann` (`--boltzmann_beta` default 4.638282), help text "fitted ... from FCI" main.py:1216-1222; used at 2093-2102 | yes (off by default) | yes when on (prior weights). RAW: both False in the timed records. |
| FCI / DMRG / HCI reference energies for errors | not computed by main.py (no match for fci_energy / reference_energy in main.py); reporting package sqdlab | n/a | no (post-hoc) |
| `<S^2>` of the final state, dense | `compute_spin_expectation` main.py:603-638, called at 2463-2473 | NO flag: runs in every final solve | no: printed `[SPIN] <S^2>=...` to stderr only. Embeds the vector in a dense C(n,N_a) x C(n,N_b) array = the WHOLE determinant space (exponential memory in n), skipped above 2e7 elements (returns None, "[SPIN] skipped"). 22e16o: 4,368^2 = 19,079,424 < 2e7, so it would run (153 MB). RAW time: 0.0-0.1 s at 10o, 3.2-6.0 s at 14o (t_spin, agg CSVs). A polynomial equivalent exists in the repo: `pyci_spin_square` orbital_rotation_utils.py:488-515, and `vec @ (s2 @ vec)` utils:2115. |
| `<S^2>` check inside each spin-targeted solve | utils:2115-2119 | part of `--enforce_spin_symmetry` | it only raises (SpinTargetingError) when |<S^2>| > 1e-6; no value is fed back |
| `<S^2>` before/after rotation | orbital_rotation_utils.py:547, 554, 590 | with `--rotate_orbitals` | no: `[ROTATION] S2_before= S2_after=` to stderr |
| capture fraction f = v^2/||r||^2 and D_2state of every scored candidate | `ADMISSION_DIAGNOSTICS` utils:1117-1118, computed at 1138-1140; written as round_history columns `admission_capture_fraction`, `admission_two_state_energy_lowering` (main.py:1506) | NO flag: always computed when sector admission is on | not fed back when the gate is D_res (utils:1169 reads only `s[sector_admission_scorer]`). Both use UCSF coefficients (amplitude access) and <U|H|U>. With `--sector_admission_scorer two_state_energy_lowering` the amplitude-dependent score IS the gate (method input from amplitudes). |
| <U|H|U> of every envelope state | warm-up `ucsf_diagonal_energies` main.py:2070-2074 (cached in the UCSF entry) and every rebuild psi0_referenced_angles.py:382 | NO flag (whenever admission is on) | only through D_2state / capture fraction (see row above). RAW: first compute up to 44-50 s at N2 14o, ~1 s at 10o (timings.csv `t:ucsf_diagonal_energies` max); part of rebuild `seconds_ucsfs_and_energies` (55-63 s per R=3 14o run, 83-102 s at R=5). |
| F_prep (preparation fidelity) | not in main.py (grep: no match); sqdlab/preparation_states.py, sqdlab/subspace_states.py, sqdlab/figures.py, sqdlab/tables.py | report package | no (post-hoc from exported states; those modules were not read line by line here) |
| state export | `--export_subspace_ground_states` main.py:1233-1239 ("Results are unchanged"); round callback `keep_round_ground_state` 2221-2232 copies only; npz written 2369-2380 and 2505-2526 | yes | no (utils docstring 508-513: "nothing it does reaches the sampling") |
| round history, scorer diagnostics, allocation, pair amplitudes | `--export_round_history`, `--export_allocation`, `--export_pair_amplitudes` | yes | no (writes only) |
| exact PT WITH amplitude access | `explicit_access_to_qsense_amplitudes=not args.no_explicit_access_to_qsense_amplitudes` main.py:2154; weight `snap.probabilities[det_idx]` utils:1260 | the DEFAULT of main.py is amplitude access ON; the no-amplitude form needs `--no_explicit_access_to_qsense_amplitudes` | yes: it is the allocation. RAW: every `en` file of the three end-to-end experiments carries the `noqsenseamp` token (0 of 156 + 180 + 288 round_summary files without it), config `explicit_access_to_qsense_amplitudes: False`. |
| `unseen_probs` of every active state | utils:749-754 (dict over every determinant of every active label, from `probs`) | no | built every scored round even without amplitude access; `make_en_scorer` does not read it (reads `snap.probabilities` only with amplitude access). Dead weight under the headline, O(sum_b M_b) Python per round. |
| utils_gs_sector_seclection_cheating.py | hamiltonians/N2_at_different_stretch_distances/14o/ | n/a | not imported by main.py or the run-path modules (grep "cheating" in *.py: hamiltonians/, experiments/, a path string in make_fcidump_and_ccsd.py) |
| utils_ferm.py, framesqd.py, sqd.py | OpenFermion operator helpers (get_on_idx used by the sampler key); framesqd = NOCI/frame code, not imported by main.py; sqd.py = `expected_unique` only (main.py:559) | n/a | no diagnostic fed back found |

## 8. Measured cost table (RAW from MAIN/experiments/cost_anatomy_2026-10-25/*.csv, recombined here)

Provenance (DOC README + handoff 10-26 §3; RAW config of the spot-checked records):
- Code: commits 089967b9 (2026-10-22 01:19), 6360ae82 (10-22 17:52), 332f496b (10-23 23:43), 39be7b9e (10-24 11:55), "each with its
  launch diff" (DOC). Machine: the owner's laptop, 1 thread per process (`nparal 1` in the sampling and post-processing records, RAW),
  2-6 processes at once (DOC) -> wall times are loaded-machine values.
- Settings of the headline cells (RAW config, record of N2 14o 2.50 A, 1e8 shots): `enforce_spin_symmetry True`,
  `enrich_between_rounds True`, `enrich_samples True` (post-processing), `eigensolver_tol 1e-08`, scorer `en` with
  `explicit_access_to_qsense_amplitudes False` (exact PT without amplitude access), admission `support_residual_norm` > 1e-06,
  `en_csf_angle_reference previous_round_psi0`, donors `round_candidates`, `en_csf_angle_cap every_angle` (pi/4, before the cap
  flag), `csf_span_weight_threshold 1e-12` (14o), `gradual_sector_growth True, initial_sectors 0, sector_step 8`,
  `per_state_seeding True`, |c|^2 draws (flat draws did not exist), default pair order R0, rotation `analytical`, `max_macro 20`.
- Two processes per result: a `--sample_only` run (stage `adaptive_sampling`) and a `--read_only` post-processing run
  (read, enrichment, final diagonalization, dense <S^2>, rotation). Rotation s = execution_time - `[TIMING] total`.
- "sampling stage" = draws + spin completion between rounds + round solves + admission (D_res residual) + psi_0-angle rebuild +
  allocation scoring. NOT separately timed (no per-round timers; still none on CHEAP).
- Derived columns (mine): `rebuild` = median of round_summary `rebuild_seconds_total` (rebuild.csv). It REPLAYS the original
  run's seconds on a rebuild-cache hit, so it is an upper bound where hits > 0: RAW proof = the uniform_sectors arm's whole sampling
  stage is shorter than its recorded rebuild in Fe2S2 (9.4-9.7 s stage vs 14.5-14.8 s "rebuild") and in three 14o cells
  (negative `rest` below). `exact PT by difference` = sampling stage(en) - sampling stage(residual_norm), same arm, R, shots
  (different runs; n = 1 for the residual_norm arm at N2). `exact PT + rest` = sampling stage - rebuild (same cell).
- Units: seconds (median over n records), % of total = sampling stage + read + enrichment + final diag + <S^2> + rotation.

| sys | R | shots | n | D | admitted | total_s | sampling_stage_s | sampling_pct | rebuild_s | rebuild_pct | rb_angles_s | rb_ucsf_and_UHU_s | exactPT_plus_rest_s | exactPT_plus_rest_pct | exactPT_by_diff_s | exactPT_by_diff_pct | rest_cheap_arm_s | final_diag_s | diag_pct | enrich_s | S2_dense_s | S2_pct | rotation_s | rot_pct | n_macro |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| n2_1_10 10o | 3 | 1e+05 | 1 | 3389 | 107 | 16.9 | 11.8 | 70 | 8.8 | 52 | 6.7 | 1.9 | 3.0 | 18 | 2.5 | 15.0 | 0.4 | 0.1 | 0.6 | 0.0 | 0.1 | 0.6 | 4.9 | 29 | 20.0 |
| n2_1_10 10o | 3 | 1e+06 | 1 | 5674 | 108 | 18.6 | 12.4 | 67 | 10.0 | 54 | 7.8 | 1.9 | 2.4 | 13 | 2.7 | 15.0 | 0.6 | 0.1 | 0.5 | 0.0 | 0.1 | 0.5 | 6.0 | 32 | 20.0 |
| n2_1_10 10o | 3 | 1e+07 | 1 | 7400 | 107 | 16.1 | 14.0 | 87 | 9.7 | 60 | 7.6 | 1.9 | 4.3 | 27 | 4.0 | 25.0 | 0.9 | 0.2 | 1.2 | 0.0 | 0.1 | 0.6 | 1.8 | 11 | 2.0 |
| n2_1_10 10o | 5 | 1e+05 | 1 | 3476 | 107 | 35.1 | 29.8 | 85 | 12.9 | 37 | 8.2 | 4.0 | 16.9 | 48 | 15.7 | 45.0 | 1.2 | 0.1 | 0.3 | 0.0 | 0.0 | 0.0 | 5.1 | 15 | 20.0 |
| n2_1_10 10o | 5 | 1e+06 | 1 | 5464 | 108 | 40.7 | 34.7 | 85 | 14.2 | 35 | 9.2 | 3.9 | 20.6 | 50 | 19.6 | 48.0 | 1.6 | 0.1 | 0.2 | 0.0 | 0.0 | 0.0 | 5.8 | 14 | 20.0 |
| n2_1_10 10o | 5 | 1e+07 | 1 | 7780 | 107 | 39.1 | 37.0 | 95 | 13.8 | 35 | 8.8 | 3.8 | 23.2 | 59 | 21.2 | 54.0 | 2.2 | 0.2 | 0.5 | 0.0 | 0.1 | 0.3 | 1.8 | 5 | 2.0 |
| n2_1_50 10o | 3 | 1e+05 | 1 | 4430 | 113 | 18.0 | 13.3 | 74 | 8.8 | 49 | 6.6 | 1.9 | 4.5 | 25 | 4.0 | 22.0 | 0.5 | 0.1 | 0.6 | 0.0 | 0.1 | 0.6 | 4.5 | 25 | 20.0 |
| n2_1_50 10o | 3 | 1e+06 | 1 | 6804 | 113 | 23.3 | 14.1 | 61 | 9.9 | 42 | 7.7 | 1.9 | 4.2 | 18 | 4.2 | 18.0 | 0.7 | 0.2 | 0.9 | 0.0 | 0.1 | 0.4 | 8.9 | 38 | 20.0 |
| n2_1_50 10o | 3 | 1e+07 | 1 | 8765 | 113 | 24.8 | 16.0 | 65 | 9.6 | 39 | 7.4 | 1.9 | 6.4 | 26 | 5.9 | 24.0 | 1.0 | 0.2 | 0.8 | 0.0 | 0.1 | 0.4 | 8.5 | 34 | 20.0 |
| n2_1_50 10o | 5 | 1e+05 | 1 | 4647 | 114 | 38.3 | 33.3 | 87 | 13.9 | 36 | 9.1 | 3.8 | 19.4 | 51 | 19.0 | 50.0 | 1.5 | 0.1 | 0.3 | 0.0 | 0.1 | 0.3 | 4.8 | 13 | 20.0 |
| n2_1_50 10o | 5 | 1e+06 | 1 | 6934 | 114 | 48.5 | 38.6 | 80 | 14.0 | 29 | 9.1 | 3.8 | 24.6 | 51 | 23.1 | 48.0 | 1.9 | 0.3 | 0.6 | 0.0 | 0.1 | 0.2 | 9.6 | 20 | 20.0 |
| n2_1_50 10o | 5 | 1e+07 | 1 | 9119 | 113 | 49.1 | 39.8 | 81 | 13.8 | 28 | 8.8 | 3.7 | 26.0 | 53 | 23.4 | 48.0 | 2.5 | 0.2 | 0.4 | 0.0 | 0.1 | 0.2 | 9.0 | 18 | 20.0 |
| n2_2_50 10o | 3 | 1e+05 | 1 | 4384 | 113 | 18.3 | 13.5 | 74 | 8.7 | 47 | 6.6 | 1.8 | 4.8 | 26 | 4.1 | 22.0 | 0.5 | 0.1 | 0.5 | 0.0 | 0.0 | 0.0 | 4.6 | 25 | 20.0 |
| n2_2_50 10o | 3 | 1e+06 | 1 | 6014 | 112 | 21.6 | 14.4 | 67 | 9.6 | 45 | 7.5 | 1.9 | 4.8 | 22 | 4.9 | 23.0 | 0.7 | 0.2 | 0.9 | 0.0 | 0.1 | 0.5 | 7.0 | 32 | 20.0 |
| n2_2_50 10o | 3 | 1e+07 | 1 | 7569 | 113 | 21.0 | 13.9 | 66 | 8.8 | 42 | 6.8 | 1.8 | 5.1 | 24 | 4.0 | 19.0 | 1.1 | 0.2 | 1.0 | 0.0 | 0.1 | 0.5 | 6.8 | 32 | 20.0 |
| n2_2_50 10o | 5 | 1e+05 | 1 | 4514 | 113 | 35.6 | 30.7 | 86 | 13.3 | 37 | 8.7 | 3.8 | 17.4 | 49 | 16.5 | 46.0 | 1.4 | 0.1 | 0.3 | 0.0 | 0.0 | 0.0 | 4.7 | 13 | 20.0 |
| n2_2_50 10o | 5 | 1e+06 | 1 | 6130 | 113 | 41.1 | 33.6 | 82 | 13.0 | 32 | 8.3 | 3.6 | 20.6 | 50 | 18.7 | 45.0 | 1.8 | 0.2 | 0.5 | 0.0 | 0.1 | 0.2 | 7.2 | 18 | 20.0 |
| n2_2_50 10o | 5 | 1e+07 | 1 | 7954 | 115 | 42.2 | 34.7 | 82 | 12.3 | 29 | 7.7 | 3.5 | 22.4 | 53 | 19.9 | 47.0 | 2.2 | 0.2 | 0.5 | 0.0 | 0.0 | 0.0 | 7.2 | 17 | 20.0 |
| n2_1_10 14o | 3 | 1e+05 | 3 | 30430 | 817 | 338.4 | 265.7 | 79 | 205.5 | 61 | 140.1 | 62.9 | 60.2 | 18 | 86.9 | 26.0 | 5.8 | 1.7 | 0.5 | 0.1 | 4.1 | 1.2 | 66.5 | 20 | 20.0 |
| n2_1_10 14o | 3 | 1e+06 | 3 | 59115 | 830 | 419.9 | 279.2 | 66 | 179.5 | 43 | 120.4 | 56.7 | 99.7 | 24 | 107.5 | 26.0 | 7.8 | 3.5 | 0.8 | 0.2 | 3.9 | 0.9 | 132.9 | 32 | 20.0 |
| n2_1_10 14o | 3 | 1e+07 | 4 | 105695 | 837 | 754.9 | 355.4 | 47 | 173.1 | 23 | 115.2 | 55.4 | 182.3 | 24 | 171.3 | 23.0 | 12.2 | 9.6 | 1.3 | 0.3 | 4.8 | 0.6 | 384.2 | 51 | 20.0 |
| n2_1_10 14o | 3 | 1e+08 | 3 | 176818 | 843 | 1015.2 | 495.3 | 49 | 172.3 | 17 | 112.3 | 56.5 | 323.0 | 32 | 303.9 | 30.0 | 11.6 | 13.1 | 1.3 | 0.5 | 5.0 | 0.5 | 500.4 | 49 | 20.0 |
| n2_1_10 14o | 5 | 1e+05 | 3 | 34735 | 869 | 1305.1 | 1224.1 | 94 | 250.2 | 19 | 140.1 | 101.5 | 973.9 | 75 |  |  |  | 2.0 | 0.2 | 0.1 | 3.2 | 0.2 | 75.6 | 6 | 20.0 |
| n2_1_10 14o | 5 | 1e+06 | 3 | 63184 | 885 | 1980.3 | 1825.1 | 92 | 225.8 | 11 | 119.9 | 93.2 | 1599.3 | 81 |  |  |  | 3.9 | 0.2 | 0.2 | 3.9 | 0.2 | 146.9 | 7 | 20.0 |
| n2_1_10 14o | 5 | 1e+07 | 4 | 114181 | 891 | 3421.0 | 2962.2 | 87 | 243.7 | 7 | 126.3 | 95.4 | 2718.5 | 79 |  |  |  | 11.7 | 0.3 | 0.4 | 4.3 | 0.1 | 441.8 | 13 | 20.0 |
| n2_1_10 14o | 5 | 1e+08 | 3 | 190886 | 893 | 4517.3 | 3895.4 | 86 | 242.7 | 5 | 113.0 | 89.3 | 3652.7 | 81 |  |  |  | 15.8 | 0.3 | 0.5 | 4.3 | 0.1 | 600.3 | 13 | 20.0 |
| n2_1_50 14o | 3 | 1e+05 | 3 | 41597 | 1018 | 433.9 | 321.0 | 74 | 226.8 | 52 | 156.3 | 66.1 | 94.2 | 22 | 125.4 | 29.0 | -6.9 | 2.8 | 0.6 | 0.2 | 4.3 | 1.0 | 105.3 | 24 | 20.0 |
| n2_1_50 14o | 3 | 1e+06 | 3 | 80796 | 1030 | 572.0 | 345.9 | 60 | 189.2 | 33 | 127.7 | 59.0 | 156.7 | 27 | 153.6 | 27.0 | -6.6 | 5.6 | 1.0 | 0.2 | 4.0 | 0.7 | 215.8 | 38 | 20.0 |
| n2_1_50 14o | 3 | 1e+07 | 4 | 146589 | 1045 | 911.8 | 468.8 | 51 | 181.9 | 20 | 122.4 | 56.4 | 286.9 | 31 | 270.2 | 30.0 | 5.4 | 11.3 | 1.2 | 0.4 | 5.0 | 0.5 | 425.5 | 47 | 20.0 |
| n2_1_50 14o | 3 | 1e+08 | 3 | 229964 | 1053 | 1392.6 | 672.0 | 48 | 184.8 | 13 | 121.9 | 58.5 | 487.2 | 35 | 454.8 | 33.0 | 12.0 | 18.3 | 1.3 | 0.6 | 4.8 | 0.3 | 695.9 | 50 | 20.0 |
| n2_1_50 14o | 5 | 1e+05 | 3 | 56072 | 1172 | 2213.2 | 1996.3 | 90 | 259.9 | 12 | 156.1 | 92.1 | 1736.4 | 78 |  |  |  | 5.5 | 0.2 | 0.2 | 3.6 | 0.2 | 207.4 | 9 | 20.0 |
| n2_1_50 14o | 5 | 1e+06 | 3 | 103034 | 1191 | 3518.0 | 3152.9 | 90 | 234.5 | 7 | 131.2 | 86.6 | 2918.4 | 83 |  |  |  | 9.4 | 0.3 | 0.3 | 4.0 | 0.1 | 351.0 | 10 | 20.0 |
| n2_1_50 14o | 5 | 1e+07 | 4 | 181057 | 1199 | 5898.2 | 5250.7 | 89 | 252.9 | 4 | 137.1 | 88.5 | 4997.8 | 85 |  |  |  | 16.7 | 0.3 | 0.5 | 4.7 | 0.1 | 624.7 | 11 | 20.0 |
| n2_1_50 14o | 5 | 1e+08 | 3 | 280984 | 1205 | 7417.2 | 6438.5 | 87 | 246.7 | 3 | 125.5 | 83.1 | 6191.8 | 83 |  |  |  | 23.4 | 0.3 | 0.8 | 4.7 | 0.1 | 948.5 | 13 | 20.0 |
| n2_2_50 14o | 3 | 1e+05 | 3 | 49564 | 1097 | 524.9 | 369.5 | 70 | 204.7 | 39 | 140.4 | 61.6 | 164.8 | 31 | 153.1 | 29.0 | -6.2 | 4.1 | 0.8 | 0.2 | 3.6 | 0.7 | 147.3 | 28 | 20.0 |
| n2_2_50 14o | 3 | 1e+06 | 3 | 97682 | 1117 | 761.3 | 449.9 | 59 | 195.8 | 26 | 134.1 | 59.1 | 254.1 | 33 | 239.1 | 31.0 | -1.7 | 8.3 | 1.1 | 0.3 | 4.1 | 0.5 | 298.3 | 39 | 20.0 |
| n2_2_50 14o | 3 | 1e+07 | 4 | 154929 | 1133 | 1099.2 | 611.8 | 56 | 192.4 | 18 | 130.7 | 58.5 | 419.4 | 38 | 400.3 | 36.0 | 23.2 | 12.2 | 1.1 | 0.5 | 4.4 | 0.4 | 469.6 | 43 | 20.0 |
| n2_2_50 14o | 3 | 1e+08 | 5 | 246488 | 1145 | 1610.2 | 835.1 | 52 | 198.8 | 12 | 134.0 | 59.9 | 636.3 | 40 | 610.0 | 38.0 | 21.0 | 19.8 | 1.2 | 0.7 | 6.0 | 0.4 | 747.6 | 46 | 20.0 |
| n2_2_50 14o | 5 | 1e+05 | 3 | 83070 | 1326 | 2741.3 | 2497.7 | 91 | 243.9 | 9 | 143.0 | 88.5 | 2253.8 | 82 |  |  |  | 6.2 | 0.2 | 0.3 | 4.6 | 0.2 | 232.2 | 8 | 20.0 |
| n2_2_50 14o | 5 | 1e+06 | 3 | 136040 | 1324 | 4546.6 | 4148.0 | 91 | 244.2 | 5 | 141.3 | 85.1 | 3903.8 | 86 |  |  |  | 10.2 | 0.2 | 0.4 | 4.3 | 0.1 | 383.1 | 8 | 20.0 |
| n2_2_50 14o | 5 | 1e+07 | 4 | 201193 | 1336 | 7086.6 | 6310.5 | 89 | 259.9 | 4 | 147.9 | 86.7 | 6050.6 | 85 |  |  |  | 20.9 | 0.3 | 0.6 | 4.8 | 0.1 | 748.8 | 11 | 20.0 |
| n2_2_50 14o | 5 | 1e+08 | 3 | 307658 | 1344 | 8743.0 | 7458.0 | 85 | 250.6 | 3 | 134.8 | 82.6 | 7207.4 | 82 |  |  |  | 29.2 | 0.3 | 0.8 | 4.9 | 0.1 | 1248.7 | 14 | 20.0 |
| fe2s2_10e10o | 3 | 1e+04 | 3 | 10136 | 99 | 35.1 | 22.5 | 64 | 14.3 | 41 | 12.1 | 1.8 | 8.2 | 23 | 13.4 | 38.0 | -5.4 | 0.4 | 1.1 | 0.0 | 0.1 | 0.3 | 12.1 | 34 | 20.0 |
| fe2s2_10e10o | 3 | 1e+05 | 3 | 12136 | 109 | 48.6 | 29.5 | 61 | 15.7 | 32 | 13.1 | 1.9 | 13.8 | 28 | 19.8 | 41.0 | -5.2 | 0.6 | 1.2 | 0.0 | 0.1 | 0.2 | 18.4 | 38 | 20.0 |
| fe2s2_10e10o | 3 | 1e+06 | 3 | 12936 | 114 | 51.3 | 30.4 | 59 | 15.5 | 30 | 13.0 | 1.9 | 14.9 | 29 | 20.3 | 40.0 | -5.2 | 0.6 | 1.2 | 0.1 | 0.1 | 0.2 | 20.1 | 39 | 20.0 |
| fe2s2_10e10o | 3 | 1e+07 | 3 | 13094 | 114 | 53.5 | 31.7 | 59 | 15.7 | 29 | 13.2 | 1.9 | 16.0 | 30 | 21.6 | 40.0 | -4.8 | 0.6 | 1.1 | 0.1 | 0.1 | 0.2 | 20.9 | 39 | 20.0 |
| fe2s2_10e10o | 5 | 1e+04 | 3 | 14464 | 144 | 89.7 | 69.7 | 78 | 15.7 | 17 | 9.7 | 4.1 | 54.0 | 60 | 52.8 | 59.0 | -3.6 | 0.6 | 0.7 | 0.1 | 0.1 | 0.1 | 19.2 | 21 | 20.0 |
| fe2s2_10e10o | 5 | 1e+05 | 3 | 15704 | 145 | 97.8 | 73.7 | 75 | 21.4 | 22 | 14.7 | 4.3 | 52.3 | 54 | 55.4 | 57.0 | -2.7 | 0.7 | 0.7 | 0.1 | 0.1 | 0.1 | 23.2 | 24 | 20.0 |
| fe2s2_10e10o | 5 | 1e+06 | 3 | 16124 | 144 | 96.4 | 72.1 | 75 | 21.2 | 22 | 14.2 | 4.4 | 50.9 | 53 | 53.9 | 56.0 | -2.4 | 0.7 | 0.7 | 0.1 | 0.1 | 0.1 | 23.3 | 24 | 20.0 |
| fe2s2_10e10o | 5 | 1e+07 | 3 | 16468 | 145 | 100.5 | 75.2 | 75 | 22.3 | 22 | 15.0 | 4.5 | 52.9 | 53 | 57.1 | 57.0 | -1.9 | 0.7 | 0.7 | 0.1 | 0.1 | 0.1 | 24.3 | 24 | 20.0 |

(Table generated by audit_solve_rotation_costs/cost_table.py; arm = admission D_res > 1e-6, psi_0-referenced angles, exact PT
without amplitude access, spin targeting. `n_macro` 20 = rotation stopped at the cap; 2 = converged, only N2 10o 1.10 A at 1e7.)

Reading of the table (RAW, per system; one arm, laptop under load):
- N2 10o (D 3.4k-9.1k determinants, 107-115 admitted labels): total 16-25 s at R=3, 35-49 s at R=5. Rebuild 8.7-10.0 s (39-60 %)
  at R=3; exact PT by difference 2.5-5.9 s (15-25 %) at R=3 and 15.7-23.4 s (45-54 %) at R=5; rotation 1.8-8.9 s (11-38 % at R=3);
  final diagonalization 0.1-0.3 s (0.2-1.2 %); dense <S^2> 0.0-0.1 s.
- N2 14o (D 30k-308k determinants, 817-1,344 admitted labels): total 338-1,610 s at R=3, 1,305-8,743 s at R=5. Rebuild 172-227 s
  (12-61 % at R=3, 3-19 % at R=5; flat in shots). Exact PT by difference 87-610 s (23-38 %) at R=3; exact PT + rest 974-7,207 s
  (75-86 %) at R=5. Rotation 66-748 s (20-51 %) at R=3, 76-1,249 s (6-14 %) at R=5. Final diagonalization 1.7-29.2 s (0.2-1.3 %).
  Dense <S^2> 3.2-6.0 s. Post-sample enrichment 0.1-0.8 s.
- Fe2S2 10o (D 10k-16k determinants, 99-145 admitted labels): total 35-54 s at R=3, 90-101 s at R=5. Exact PT by difference
  13.4-21.6 s (38-41 %) at R=3, 52.8-57.1 s (56-59 %) at R=5. Rotation 12.1-24.3 s (34-39 % at R=3, 21-24 % at R=5). Rebuild
  <= 14.3-22.3 s recorded (replayed on hits; the cheap-allocator arm's whole stage is 9.4-9.7 s at R=3). Final diag 0.4-0.7 s (0.7-1.2 %).
- Cheap allocators (RAW agg CSVs): N2 14o 2.50 A 1e8 R=3 residual_norm: stage 225.1 s, diag 20.5 s, rotation 709.8 s, total 961.8 s
  (rotation 74 %); uniform baseline with spin-targeted final solve, 1e8: sampling 287.4 s, diag 45.2 s, rotation 1,862.4 s, total
  2,202.9 s, D = 494,387 (rotation 85 %). Fe2S2 uniform baseline 1e7: 21.9 / 6.0 / 176.6 / 205.2 s, D = 58,155 (rotation 86 %).
  rotation / final diagonalization (s / s) over all N2 14o cells: min 34.6, median 37.6, max 42.8.
- Every-state arm ("allstates", exact PT over every envelope state from round 1), 1e7, R=3: sampling stage 273-295 s at N2 10o
  (vs 14-16 s with admission), 171 s at Fe2S2 (vs 32 s) -> the exact-PT loop scales with the number of label determinants scored.

Warm-up (one-time, cached; RAW timings.csv cache-miss records, stage `ucsf_generation (cache miss)`; default pair order R0):
| system | warm-up s | workers | run tag | other warm-up stages |
|---|---|---|---|---|
| N2 10o 1.10 / 1.50 / 2.50 A | 84.7 / 87.9 / 87.4 | 6 | 2026-10-22 | csf generation 0.0 s |
| N2 10o (older) | 67.2 / 68.4 / 68.8 | 15 | 2026-10-14 | |
| Fe2S2 10o | 169.9 | 6 | 2026-10-21 | psi_ref construction 21.5 s |
| N2 14o window 0-13 (screened 1e-12), 1.10 / 1.50 / 2.50 A | 6,599 / 7,682 / 9,442 | 6 | 2026-10-08 | CSF-span screen 27.5 / 30.2 / 31.8 s; csf generation 1.0-1.1 s; <U|H|U> first compute up to 44-50 s |
DOC for the new orders on CHEAP (docs/unsolved/2026-11-15_cheap_pair_excitation_orders.md §6, loaded machine): warm-up with the new
rules 24-29 s (N2 10o), 118-129 s (Fe2S2 10o, psi_ref ~56 s), 1,310-1,690 s (N2 14o screened, 3 workers), 3,249 s (N2 14o
unscreened 2.50 A, 2 workers, peak 8.2 GB resident); pair ordering alone 2-3 s / 2-3 s / 35-72 s / 740 s. DOC bug ledger O-32:
R0's warm-up "N2 10o 575-581 s and Fe2S2 10o 667 s per warm-up at 512 labels (1 worker); screened N2 14o 11,697 / 15,315 /
20,267 s (2026-10-31 builds, 5 workers each)". The 2026-10-31 14o figures are a different (no-seniority-cap) pool than the 2026-10-08
6,599-9,442 s builds, so the two sets are not the same quantity.

Peak memory (RAW, `logs/memory_footprint*.log`, one sample per minute per process, NOT attributed to a step or cell: the
pid-to-cell matching of mem_pids.py was not stored):
| system / queue | largest per-process value GiB | log |
|---|---|---|
| N2 14o end-to-end, R=5 queue 2026-10-23 | 6.19 | N2_14o_sweep_end_to_end_2026-10-21/logs/memory_footprint_rounds5_2026-10-23.log |
| N2 14o end-to-end, 1e8 extension 2026-10-22 | 5.96 | .../memory_footprint_extension_2026-10-22.log |
| N2 14o replicates 2026-10-23 | 4.48 | .../memory_footprint_replicates_2026-10-23.log |
| N2 10o end-to-end 2026-10-22 | 0.82 | N2_sweep_end_to_end_2026-10-22/logs/memory_footprint.log |
| Fe2S2 10o end-to-end | not recorded (no memory log in Fe2S2_sweep_end_to_end_2026-10-21/logs) | |
DOC (owner memory note feedback_local_concurrency_and_memory.md): "1e8 peaks 9.6 GB" (check of 2026-10-22) and "Peak that day:
6.3 GB per process" (2026-10-23). The 9.6 GB value was not found in the logs read here (largest 5.96 GiB in the 10-22 extension
log): unresolved; the note says `ps` RSS undercounts and `top` MEM was used, so the two may be different measures.

Exact-PT work (RAW pt_cost.csv, headline arm): number of out-of-bag label determinants scored per round ("candidates") and bag size:
- N2 14o 2.50 A, 1e8, R=5: candidates 165,479 / 621,711 / 513,863 / 443,312 (rounds 2-5), bags 503 / 28,871 / 225,219 / 299,270 /
  310,554 determinants; work = sum_r candidates_r x D_(r-1) = 2.66e11; (7,458.0 - 250.6) s / 2.66e11 = 27 ns per pair, inside the
  DOC's 27-41 ns.
- N2 10o: 6.8k-13.0k candidates per round; Fe2S2 10o: 2.0k-9.6k per round.
- For scale: the M_s = 0 determinant space is C(14,5)^2 = 4,008,004 at N2 (10e,14o) and C(10,5)^2 = 63,504 at the two 10-orbital
  systems, so one scored round lists 4-16 % (14o), 11-20 % (N2 10o), 3-15 % (Fe2S2 10o) of the whole space.

## 9. Spot-checks of the deciding numbers (RAW)

1. N2 14o 2.50 A, 1e8 shots, R=5, headline: three raw sampling records (replicates 1-3, files
   `.../spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates/2.50/replicate_{1,2,3}/en/Results_2.50A_stretch/param_sweep_results_*_sampleonly_scoreren_20261023{10,20}.jsonl`)
   have `[TIMING] adaptive_sampling` = 7,485.2 / 7,458.0 / 7,390.1 s (median 7,458.0 = table); post-processing records
   `[TIMING] diagonalization` 48.3 / 28.6 / 29.2 s (median 29.2), execution_time - total = 1,280.2 / 1,204.2 / 1,248.7 s
   (median 1,248.7), `rotation_info.n_macro` = 20 in all three; D = 310,554 / 307,658 / 306,736. Matches n2_14o_agg.csv and the DOC table.
2. rotation_convergence.csv recomputed: 258 records, every one with n_iter = 20; last-step gain median 0.0134 mHa (max 0.6212);
   energy still to come after iteration 10: median 0.1889 mHa, p90 0.8384, max 9.7357; after iteration 5: median 0.3693 mHa.
   By budget (median total gain / left after 10 / last step, mHa): 1e5 1.4956 / 0.2984 / 0.0204; 1e6 0.6570 / 0.2086 / 0.0152;
   1e7 0.3685 / 0.1414 / 0.0100; 1e8 0.0622 / 0.0298 / 0.0026. Matches the DOC statement; N2 14o only.
3. EN-denominator guard (O-22): summed `skipped_by_guard` over every stored `scorer_diagnostics_*scoreren_*.csv` of the three
   end-to-end experiments (564 files; all spin-targeted, exact PT without amplitude access): 0 skipped of 46.9M (N2 14o 2.50 A,
   34 files) + 44.3M (1.50 A) + 36.8M (1.10 A) + 24.6M (every-state arm, 14o) + 3.1M (N2 10o admission arms) + 4.1M (N2 10o
   every-state) + 13.9M (Fe2S2) candidate evaluations; 0 files with any skip. The ledger's statement covered N2 14o 1.10 and
   1.50 A; the stored records extend it to 2.50 A.
4. DOC table of handoff 10-26 §3 vs agg CSVs: all eight rows reproduce (e.g. Fe2S2 1e7 R=3: 31.7 / 0.6 / 20.9 / 53.5 s,
   D 13,094; N2 10o 1.50 A 1e7 R=3: 16.0 / 0.2 / 8.5 / 24.8 s, D 8,765).

## 10. What has changed since the timed commits (stale rows)

CODE: `git log 39be7b9e..76f8c1a5` on the run-path files gives 4 commits: 934a5f11 (10-26, psi0_referenced_angles.py +11 lines),
ee3f0f52 (11-12: angle-cap flag, flat draws), 01c68f49 (11-15: pair orders), c23b6ab1 (11-16: own-CSF order).
`orbital_rotation_utils.py`, `utilcsf.py`, `csf_span_screen.py`: NO commit since 39be7b9e.
| step | code changed since the timings? | are the stored seconds still representative? |
|---|---|---|
| warm-up (UCSF generation) | yes for non-default orders (01c68f49, c23b6ab1); the default is still R0's Python loop | STALE for any run with `--ucsf_pair_excitation_order` other than the default: use the DOC numbers above (24-29 s, 118-129 s, 1,310-1,690 s). Whole step disappears in its present form under the 2026-11-16 decision to build states on demand. |
| state preparation (Q1 emulation, `make_Uvec_full`) | no | not separately timed: inside warm-up and inside rebuild `seconds_ucsfs_and_energies` |
| sampling (Q2 emulation, `rng.choice`) | yes: flat option (ee3f0f52, utils:633-634) | per-shot cost unchanged; under flat draws D per shot budget changes, so every D-dependent row (round solves, exact PT, final diag, rotation) is stale for flat-draw runs |
| psi_0-angle rebuild | yes: `angle_cap` (ee3f0f52), `reorder_pairs_against_psi0` (01c68f49) | same loops; O(P log P) extra per label for the reorder. Seconds roughly valid; a cap other than pi/4 changes admitted labels and D |
| admission (D_res residual) | no | valid (never separately timed) |
| exact PT scoring | no (Python loop at utils:1257-1285 unchanged; the vectorized form proposed on 10-26 is not implemented) | valid for |c|^2 draws at pi/4 |
| round and final diagonalization, spin penalty | no | valid |
| spin completion | no | valid |
| orbital rotation | no (cold re-solve per macro-iteration unchanged; warm start not implemented; no rotation `_checkpoint`) | valid |
All rows are for the pi/4 cap; the owner's 2026-11-16 decision (pi/5 everywhere, label-local orders, states built on demand)
means no stored timing row corresponds to the final-method settings. Fresh wall times exist only as DOC (pair-order report §5-6,
"sampling 680-1,550 s, post-processing 650-770 s per (geometry, replicate)" unscreened 14o, loaded machine).

## 11. Conflicts and other findings

1. collect_timings.py reads `cfg.get("no_explicit_access_to_qsense_amplitudes")`, but the records store
   `explicit_access_to_qsense_amplitudes`; RAW: the `noamp` column of timings.csv is empty in all 15,252 rows. The aggregates
   therefore cannot separate exact PT with / without amplitude access; for the three end-to-end experiments it does not matter
   (every `en` file is without amplitude access), for the older experiments in timings.csv it was not checked.
2. timings_agg.csv is byte-identical to n2_10o_agg.csv (`cmp`): it is the last aggregate run, not an all-system table.
3. Handoff 10-26 cites `[TIMING] total` at main.py:2367 and the rotation at :2389; on CHEAP they are main.py:2474 and 2496-2503
   (line drift only; the timing gap itself is unchanged).
4. `rebuild_seconds_*` overstates incurred time on cache hits (section 8): the DOC column "of it: psi_0-angle rebuild" is an upper
   bound in cells with hits (N2 14o 2.50 A 1e8 R=3: 5 hits over 5 files, i.e. round 2 of each; round 3, the larger one, was a miss).
5. The handoff's "exact PT 35-45 % of an N2 14o cell at R = 3" vs my paired difference 23-38 % (per cell: 1.10 A 26/26/23/30 %,
   1.50 A 29/27/30/33 %, 2.50 A 29/31/36/38 % at 1e5/1e6/1e7/1e8) and "exact PT + rest" 18-40 %: the DOC range is not reproduced
   by either derivation; it may come from the c x work model. "80-85 % at R = 5": exact PT + rest is 75-86 % (upper bound).
6. main.py's default is exact PT WITH amplitude access (the contract's diagnostic form); the tractable-in-amplitudes form is opt-in.
7. `compute_spin_expectation` (unflagged) allocates the full determinant space; it is the only place in the final solve path
   that does. At 22e16o it sits 4.7 % under its own 2e7-element skip threshold.
8. The round solve's ARPACK start is diluted by a unit-weight random vector under spin targeting (utils:2106-2109), and each
   rotation macro-iteration re-solves cold: the spin-targeted path gives up most of the warm-start saving by design (bug ledger O-24).
9. Analytical rotation gradient: the code's own docstring and parser help call it the lower-quality option ("exact only at
   kappa=0 ... can converge to a materially worse local minimum than 'fd'"); the headline uses it with the 20-iteration cap.

Status: COMPLETE (2026-11-16).
