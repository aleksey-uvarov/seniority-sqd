# Proposal rule (P1, P4, proposal side of S4) — working notes

Agent: read-only fan-out, 2026-11-16. Labels: CODE / DOC / RAW.
Checkouts: MAIN = /Users/rodrigo/Desktop/my_repos/seniority-sqd ; CHEAP = ...-cheap-pair-excitation-orders ;
PROPOSALS = ...-candidate-proposals ; LUCJ = ...-lucj-krylov-sample-quality.

## 0. First facts (RAW from git, MAIN checkout)

- `git show --stat 16a00eed` (commit of 2026-10-15 23:08, "Candidate-sector proposals: four generators, per-round
  reference export, offline and end-to-end drivers"). Files:
  - candidate_sector_proposals.py  +496 (new)
  - experiments/candidate_proposals_offline_comparison.py +350 (new)
  - experiments/run_candidate_proposals_end_to_end.py +102 (new)
  - experiments/run_candidate_proposals_reference_states.sh +47 (new)
  - main.py  +127 / -? (127 changed lines)
  - test_suite/test_candidate_sector_proposals.py +365 (new)
  - utils_sample_reallocation_optimized.py  33 changed lines
  - total 1517 insertions, 3 deletions.
- Parent base of the branch: 36785f52 ("Singlet targeting (--enforce_spin_symmetry), cheaper admission residuals,
  intruder counts for en-csf angles").
- `git diff --stat 36785f52..main -- main.py utils_sample_reallocation_optimized.py`:
  main.py 445 changed lines; utils_sample_reallocation_optimized.py 515 changed lines; 821 insertions, 139 deletions.
  => both files touched by 16a00eed have changed substantially on main since the branch base.

(more below, appended as found)

## 1. DOC: PROPOSALS/docs/unsolved/2026-10-15_candidate_proposals_offline.md (150 lines, read in full)

- Terms (lines 7-12): label = set of singly occupied spatial orbitals (bit p = n_pα XOR n_pβ). Proposal policy = which labels
  the admission score is computed for in a round. Baseline = "scores every label of the global-seniority envelope that is not
  yet admitted and passes `connected_to_psi0` (open-shell distance ≤ 4 from a reference determinant)".
- §1 verdict (lines 16-31), all DOC:
  - "No policy changed any result. In the paired end-to-end runs (54 runs: 6 cells × 3 budgets × 3 arms) both finalists admitted
    exactly the baseline's labels in every round, so the energies are bit-identical (spread 0.0 Ha)". NOTE: only THREE arms ran
    end to end: baseline, P3 (tolerance 1e-10), P2 (eps = 1e-4). P1 and P4 were offline only (§2 "End to end" row, line 47).
  - P2 eps=1e-4 scored 19-77 % of the baseline's labels end to end (690 → 138 at 10o 1.10 Å; 2,523 → 1,933 at 14o 2.50 Å)
    and 22-86 % of support determinants offline.
  - "The saving is seconds. Admission scoring is 0.3-13 s per run against 5-15 min of sampling and diagonalization at 14o 2.50 Å."
  - FCIDUMP noise: |value| ~1e-14 at 10o, up to 1.9e-7 at 14o 2.50 Å; "nonzero" policies (P1; P3 at tol 0) reach up to 5,254
    labels outside the pool at 14o 2.50 Å.
  - P4 bounded: recall 0.17-0.46 at 14o 2.50 Å for B = 100-300.
  - Line 33-35: "Before relying on ε = 1e-4 elsewhere, check it on Fe2S2 and on a larger window, where the saving would matter."
- §2 setup: N2 only. (10e,10o) window 0-9 seniorities 0-6 (466 states); (10e,14o) window 0-13, seniorities 0-8, CSF-span screen
  1e-12 (1,432 / 1,544 / 1,620 states at 1.10/1.50/2.50 Å). Reference = round-1 Ritz vector, 1e6 shots, R=3, D_res > 1e-4 Ha²,
  spin targeting on, NO orbital rotation, exact PT without amplitude access, EN-CSF angles. End to end: 1e5/1e6/1e7 shots,
  replicate-1 seeds, paired.
- §2 line 49-51: P1 and P2 run PyCI `add_hci` on a throwaway copy of the bag; "evaluates every single and double excitation
  whatever ε is (no sorted-integral screening)"; ≤ 2.4 s everywhere here.
- §4 end-to-end table (DOC): labels scored (rounds 2-3) baseline / P3 / P2:
  10o 1.10: 690/142/138; 10o 1.50: 676/128/128; 10o 2.50: 409/409/97; 14o 1.10: 1,600/1,573/1,071; 14o 1.50: 1,685/1,663/1,247;
  14o 2.50: 2,523/2,522/1,933. Admission scoring time (s) baseline / P2: 0.27-0.32 / 0.06-0.10 ... 6.4-13.3 / 4.8-12.9.
  Error vs FCI (mHa) 1e5/1e6/1e7, same for the three arms: 10o 1.10 1.02/0.65/0.57 ... 14o 2.50 17.71/13.01/9.61.
- §5 limits (DOC): one replicate, R = 3, D_res > 1e-4 admission (NOT the later headline 1e-6); recall at 1e-6 is offline only;
  14o pools are CSF-span screened; "Only N2. Fe2S2 (the formerly wrong-spin system) was not run."; references generated with the
  then-uncommitted code on 36785f52, end-to-end with 16a00eed.

## 2. DOC: MAIN/docs/handoff_2026-10-26_proposals_bottleneck_lucj_krylov.md (§0-§2 relevant)

- §0 row 1: "The proposal policy is not what blocks it. Today every label's UCSF state is built up front in the warm-up; proposals
  only filter which labels admission scores." At 22e16o "an exhaustive D_res table over all 30,827 labels costs one full-space
  sigma (~10-20 s [est])" — NB this full-space sigma is exponential (19,079,424 determinants) → violates the tractability
  contract as a method step (the doc itself flags the paper caveat, §1 last paragraph).
- §1 consequence: "The proposals reach scoring only after the whole pool is built, and they are intersected with it
  (`main.py:1992-2005` and `utils:577-582` in the worktree [code])."
- §2: P3 at 22e16o [meas, on both 22e16o FCIDUMPs]: 1,940 masks at tol 0, 1e-10, 1e-6 = every weight-2 (120) + weight-4 (1,820)
  mask → reaches every label within open-shell distance 4 = today's envelope; prunes only at 1e-4 (1,320-1,364 masks) or 1e-3
  (192-229), psi_0-blind. P4 dropped (recall 0.17-0.46). P1 = envelope with a different enumeration; add_hci time ∝ bag × 4,235.
  "P2, heat-bath ... is untested on Fe2S2. On N2 14o, ε = 1e-4 still handed 80 % of the support determinants to scoring."
- §2 Recommendation item 1 (key code fact to verify): D_res is ‖r‖² over the label's whole M_S=0 determinant set and never
  reads UCSF coefficients (`support_residual_norm`, utils:1046-1051) → a label can be scored and admitted before its UCSF exists.
  D_2state needs the UCSF.
- §2 item 5: offline checks proposed "before any end-to-end 22e16o run": Fe2S2 10o with its existing pool; 22e16o with frozen psi_0.
- §2 Porting: "The branch is 3 commits ahead of and 41 behind main. A dry-run three-way merge gives 17 conflict hunks: main.py 9,
  utils 7, README 1. Main's --export_subspace_ground_states (c30e8b4f) duplicates the branch's
  --export_per_round_reference_states. Port estimate: 3-5 h." (as of 2026-10-25; main has moved since.)
- §3 table: psi_0-angle rebuild = 165-260 s per 14o run (of 266-835 s sampling at R=3) — relevant to P4.

## 3. DOC: MAIN/docs/handoff_2026-10-26_adaptive_sector_generation_22e16o.md

- §0 status: Phase A (offline test), Phase B, Phase C all "not started". (Need to check whether
  experiments/adaptive_sector_generation_22e16o_2026-10-26/ exists.)
- §3 Phase A step 4 would have been the P2/P3 recall test at 22e16o (eps ∈ {1e-5,1e-4,1e-3}); not started per §0.
- 22e16o: 30,827 labels (1/120/1,820/8,008/12,870/8,008 for s=0..10), 19,079,424 M_S=0 dets, 4,235 single+double excitations
  per determinant.

## 4. CODE: generators at 16a00eed (`git show 16a00eed:candidate_sector_proposals.py`, line numbers of that blob)

Common: every generator works against ONE frozen round reference psi_r = Σ_j c_j |j> (normalized Ritz vector of the previous
round; D = len(bag)). `_finalize` (l.171-190) dedups, drops active labels, labels already represented in the bag, infeasible /
outside-window labels. Cost of `_finalize`: O(L_dest log L_dest) (np.unique + np.isin). None returns a residual
(`residual_status = "absent"`, l.168): scoring is separate.

HOW THE PROPOSALS ENTER THE LOOP (16a00eed utils hunk, `adaptive_sample`):
```
candidates = [all_uids[i] for i in act_idx if all_uids[i] not in admitted]
if candidate_label_proposer is not None:
    proposed, proposal_info = candidate_label_proposer(dict(round=r, bag=unique_sds, energy=..., vector=..., active_uids=...))
    candidates = [u for u in candidates if open_shell_mask_by_uid[u] in proposed]
```
=> CODE fact: the proposer only FILTERS the pre-built pool (`all_uids`, one UCSF per label, all built in the warm-up). A proposed
label outside the pool is dropped and only counted (`proposal_n_labels_outside_pool`, l.492). The envelope list comprehension
over `act_idx` still runs every round (O(L_pool)), and `open_shell_masks` is computed for all `tagged_states` in main.py
(hunk at @@ -1898: `_masks = open_shell_masks(np.array([state[0][0] for state, _ in tagged_states]))`). So in 16a00eed NO policy
removes the envelope enumeration; they only reduce what `_score_admission_candidates` scores.

| policy | what it proposes (CODE) | cost derived from code | enumerates envelope? |
|---|---|---|---|
| baseline `existing_envelope_connected_to_psi0` | l.471-472: `return set(label_by_uid.values())` = every pool label; then the scorer's own `connected_to_psi0` prefilter (open-shell distance ≤ 4, per DOC) | O(L_pool) per round for the list; scoring = residual over the supports of all connected candidates: operator bag × (bag ∪ supports), Σ_b n_det(b) rows; n_det(b) = C(s,s/2)·C(n−s,(N−s)/2) (l.152-155) | YES: every not-yet-admitted pool label each round; the pool itself is the global-seniority envelope, built up front |
| P1 `all_determinant_connected` | l.224-240: labels (alpha^beta) of every determinant outside the bag that `pyci.add_hci(..., eps=0)` adds, i.e. H_dj c_j != 0 in floating point | l.195-199: per source determinant n_exc = Nα·vα + Nβ·vβ + C(Nα,2)C(vα,2) + C(Nβ,2)C(vβ,2) + Nα vα Nβ vβ = O(N² (n−N/2)²) matrix elements; total D_nonzero × n_exc time; memory = the selected determinant list, up to min(D × n_exc, det space). (2,835 at 10e14o; 4,235 at 22e16o per DOC.) Building the throwaway wfn: Python loop `wfn.add_det` over D (l.208-209). | No list of all labels; but at eps = 0 it materializes every connected determinant (D × n_exc upper bound: polynomial in n, N, D) |
| P2 `heat_bath_screened` | same routine with eps > 0: max_j |H_dj c_j| > eps (l.13, l.16-19, l.238) | Same TIME as P1 (module docstring l.18-19: "evaluates every single and double excitation of every source whatever epsilon is (no sorted-integral screening)"); output shrinks with eps. A true heat-bath (sorted integrals) would be sublinear in n_exc; not implemented. | No |
| P3 `hamiltonian_term_masks` | l.295-307: every source label XOR every catalog flip mask; catalog (l.260-278) = distinct e_p^e_q (one-body) and e_i^e_j^e_k^e_l (two-body) masks with |integral| > tolerance, zero mask dropped | catalog once per run: O(n^4) entries scanned (np.nonzero on the n^4 two-body tensor), ≤ C(n,2)+C(n,4) distinct masks F (1,940 at n=16 = 120+1,820 per DOC); per round: K source labels × F XORs (dense K×F int64 array, l.300) then np.unique. K = labels in bag ∪ active. Time/memory O(K·F) = O(K n^4). psi_0-independent beyond the source set. | Not explicitly, but K·F reaches every label within open-shell distance 4 of any source: it reproduces the envelope when F is complete (DOC: complete at 22e16o for tol ≤ 1e-6) |
| P4 `bounded_hamiltonian_term_masks` | l.310-365: T_attempts draws of (source a ~ (1−η_s) w_a/Σw + η_s/K, mask f ~ (1−η_f) W_f/ΣW + η_f/F), b = a^f, stop at B_unique eligible labels | O(T_attempts) Python loop + catalog O(n^4) once + source weights O(D). Bounded by construction (B_unique, T_attempts user caps). | No ("No destination is enumerated before drawing", l.320) |

`exhaustive_label_scores` (l.379-435) is the OFFLINE ground-truth table: every pool label not in bag/active, batched
`ucsf_support_residuals` (≤ 200,000 support determinants per batch). It enumerates the pool and every determinant of each label:
a diagnostic, not a method step.

Feasibility filter (l.126-149): even s, (N−s)/2 pairs fit in n−s orbitals, inside window, optional allowed seniorities.
NOTE (CODE, main.py hunk @@ -1898): `make_candidate_label_proposer` is called WITHOUT allowed_seniorities → LabelFilter has
`allowed_seniorities=None`; the seniority cap is then enforced only by intersecting with the pool.

main.py at 16a00eed (hunks): validate_arguments (+ flag checks), make_parser (+9 arguments), write_round_summary (+ extra
columns `admission_scoring_s`, `proposal_*`), new functions candidate_sector_proposal_file_token and
write_round_reference_states, `__main__` block (build proposer + round_reference_callback, pass both to adaptive_sample, file
token into `_adaptive_sampling_infix`, write reference states). utils at 16a00eed: `import time`; adaptive_sample signature (+2
kwargs), docstring, ValueError guard, the admission block (candidates filter + timing), the round_reference_callback call after the
round solve, round_summary extra keys. 33 changed lines.

## 5. CODE: P4 — "every candidate rebuilt" vs "admitted only" (CHEAP checkout, head 76f8c1a5; same structure on main)

Knob: `--en_csf_angle_donor_source` (only with `--en_csf_angle_reference previous_round_psi0`). Three values,
CHEAP/en_csf_angle_options.py:44-55:
```
"connected_seniority_sectors": EnCsfAngleDonorSource(donors_from_rebuilt_candidates=False, rebuild_admitted_candidates_only=False, file_token=None, ...)   # DEFAULT (l.55)
"round_candidates":            EnCsfAngleDonorSource(donors_from_rebuilt_candidates=True,  rebuild_admitted_candidates_only=False, file_token="cand", ...)
"round_admitted_candidates":   EnCsfAngleDonorSource(donors_from_rebuilt_candidates=True,  rebuild_admitted_candidates_only=True,  file_token="adm", ...)
```
The branch point is CHEAP/utils_sample_reallocation_optimized.py:1143-1174 (`_admit_candidates`):
```
connected = _connected_candidates(candidates, open_shell_mask_by_uid, bag, psi0)          # l.1152
rebuild_summary = {} if rebuild_admitted_only else rebuild(connected)                    # l.1167
admission_scores = score(connected)                                                       # l.1168
newly = [u for u, s in admission_scores.items() if s[sector_admission_scorer] > sector_admission_threshold]
if rebuild_admitted_only:
    rebuild_summary = rebuild(newly)                                                      # l.1171
    admission_scores.update(score(newly))                                                 # l.1172
```
So the differences are exactly:
1. WHICH states are rebuilt (new psi_0-referenced angles + state construction = Q1-type emulation work):
   every candidate H connects to psi_0 (`connected`) vs only the newly admitted ones (`newly`).
2. ORDER of score and rebuild: every-candidate = rebuild then score (scores see rebuilt coefficients);
   admitted-only = score (stale/cached coefficients) → admit → rebuild → score again (the second scoring only refreshes the
   recorded diagnostics D_2state / capture fraction; admission is already decided).
3. ADMISSION SCORER restriction: admitted-only requires `support_residual_norm` (D_res), "the only score that does not depend
   on the coefficients" (CHEAP/en_csf_angle_options.py:57-58; guard utils:605-608; validation en_csf_angle_options.py:205-208).
   D_res = float(residual @ residual) (utils:1057-1062) — the `coefficients` argument is unused → admission needs no UCSF
   amplitudes. CODE-verified.
4. ANGLE DONORS (bug ledger O-29): a rebuilt row whose c1 or c2 vanishes borrows its angle. Default: canonical CSFs of the
   donor seniority sectors (psi0_referenced_angles.py:191-197: `per_csf_thetas.donor_seniorities_for(...)` then
   `donor_csf_items(..., sen, ...)` for every CSF of those seniority sectors → enumerates whole global-seniority sectors).
   `round_candidates`: donors = direct rows of ALL the round's connected candidates (two passes). `round_admitted_candidates`:
   donors = direct rows of the ADMITTED candidates only (rebuild(newly) is one call, and donors come "from the candidates
   rebuilt in the same call", psi0_referenced_angles.py:135-137). → the donor pool shrinks from all connected candidates to the
   admitted ones, so angles of rows that need a donor can differ. This is the science change the handoff flags.
- Every-candidate path still iterates `[all_uids[i] for i in act_idx if all_uids[i] not in admitted]` (utils:677) and
  `connected_to_psi0` loops over the distinct source labels of the bag × all candidate masks (utils:1098-1106): O(K_src × L_pool).
  The baseline therefore enumerates the envelope each round in BOTH P4 options; P4 only changes how many states are rebuilt.
- `ucsf_support_residuals` (utils:1032-1048) concatenates the WHOLE support of every scored state
  (`np.concatenate(supports)`) → enumerates every determinant of every scored label: n_det(b) = C(s,s/2)·C(n−s,(N−s)/2).
  That is exponential in s AND in the closed-shell part (C(n−s,(N−s)/2)); contract-relevant: D_res as coded enumerates every
  determinant of a label. (22e16o: 4,368 dets at s=0 ... 252 at s=10, DOC.)

## 6. DOC: cheap-pair-order handoff §9 item 7 and what was run

- MAIN/docs/handoff_2026-11-15_cheap_pair_excitation_orders.md §9 row 7: "per-round psi_0 rebuild without the screen | every
  candidate (headline donors) · admitted only (`round_admitted_candidates`) · both | Every candidate costs ~5× more per round
  without the screen. Admitted-only changes the angle donors." §3 l.99-101: rebuild "Today 165-260 s per 14o run, ~5× more
  candidates without the screen (estimate)".
- MAIN/experiments/cheap_pair_excitation_orders_2026-11-15/DECLARED_DESIGN.md l.23: owner's answer to #7 = "admitted candidates
  only (`--en_csf_angle_donor_source round_admitted_candidates`)"; l.47-49: stored headline records use donors `round_candidates`;
  "Unscreened 14o: donors `round_admitted_candidates`".
- CHEAP/docs/unsolved/2026-11-15_cheap_pair_excitation_orders.md l.32-37: screen-can-go claim: unscreened / screened error-ratio
  medians per cell (N2 14o, π/4, R = 3, 3 replicates): 1.10 Å 1.006 / 0.982 / 0.908; 1.50 Å 0.939 / 1.023 / 0.983; 2.50 Å
  0.968 / 1.009 / 0.994 at 1e5 / 1e6 / 1e7 shots; "The unscreened runs rebuild only the admitted candidates (owner's choice), so
  the comparison mixes the screen and the donor source (measured 2026-10-20 at µHa level, `2026-10-18_psi0_referenced_angles`
  § 7.4)." → CONFOUND: numerator arm = no screen + R0-exact-fast order + admitted-only donors; denominator arm = screen + R0
  order + round_candidates donors. Three factors changed at once (order claimed equivalent to R0 within 0.9 %).

## 7. RAW: stored end-to-end proposal runs (PROPOSALS/experiments/candidate_proposals/end_to_end/)

Source: `runs.jsonl` (81 lines, all exit_code 0) + every `n2_*/<arm>/<leaf>/round_summary_*.csv`
(helper: proposal_rule/spot_end_to_end.py). MAIN/experiments holds NO candidate-proposal run and no
`adaptive_sector_generation_22e16o_2026-10-26/` folder (`find experiments -maxdepth 3 -iname "*propos*"` and
`*adaptive_sector_generation*`: empty).

### 7a. The 54 documented runs (git_commit 16a00eed, clean tree, 2026-10-15 23:14 →)
6 cells (N2 10o and 14o window 0-13 at 1.10 / 1.50 / 2.50 Å) × 3 budgets (1e5, 1e6, 1e7 shots) × 3 arms
(baseline `existing_envelope_connected_to_psi0`, P3 `hamiltonian_term_masks` tol 1e-10, P2 `heat_bath_screened` ε = 1e-4).
Settings from argv (row 0): `--pair_amplitude_source en-csf --theta_ref_seniority 0 --adaptive_sampling_scorer en
--no_explicit_access_to_qsense_amplitudes --adaptive_n_rounds 3 --enforce_spin_symmetry --enrich_between_rounds
--gradual_sector_growth --sector_admission_scorer support_residual_norm --sector_admission_threshold 1e-4 --per_state_seeding`;
no orbital rotation flag; 14o adds `--max_seniority 8 --csf_span_weight_threshold 1e-12`; 10o `--max_seniority 6`.
One seed per cell (10o: 629624156 / 2795045191 / 2036838584).

RAW check of "no policy changed any result" (finalists): in all 18 (cell, budget) groups, the three arms have IDENTICAL E0
strings in every round and identical `n_admitted` and `active_sectors` per round. VERIFIED for the 54 runs.
Spot values (round-3 E0 in Ha, determinants, labels scored in rounds 2-3 baseline / P3 / P2, admission scoring s baseline / P2):
- 14o 2.50 Å 1e7: E0 = −108.810917983103 (all 3 arms), 86,305 dets, n_admitted per round [279, 438, 480];
  scored 2,523 / 2,523 / 1,933 labels; scoring 13.286 / 12.851 s; P2 generation 0.204 s (sum of rounds 2-3).
- 14o 2.50 Å 1e5: scored 2,539 / 2,539 / 1,938; scoring 6.352 / 4.755 s. 1e6: 2,522 / 2,522 / 1,937; 8.372 / 7.029 s.
- 14o 1.10 Å 1e7: scored 1,600 / 1,573 / 1,071; scoring 3.557 / 2.753 s.  14o 1.50 Å 1e7: 1,685 / 1,663 / 1,247; 4.382 / 3.405 s.
- 10o 1.10 Å 1e5: E0 = −109.047213403504, 743 dets; scored 690 / 142 / 138; scoring 0.268 / 0.057 s.
- 10o 2.50 Å 1e7: scored 408 / 408 / 96; scoring 1.878 / 0.437 s.
Largest saving in admission scoring time, baseline − P2, over the 18 groups: 1.60 s (14o 2.50 Å, 1e5 shots); at 14o 2.50 Å 1e7
it is 0.43 s (0.23 s net of the 0.204 s generation). "The saving is seconds" VERIFIED (it is ≤ 1.6 s per run).
Minor DOC-vs-RAW: doc §4 row 14o 2.50 Å "2,523 / 2,522 / 1,933" mixes budgets (P3 scored 2,523 at 1e7, 2,522 at 1e6); the
counts vary by ≤ 17 labels across budgets. Immaterial.
P3 at 14o 2.50 Å and 10o 2.50 Å scores exactly as many labels as the baseline (no pruning when the seed has many labels).

### 7b. 27 UNDOCUMENTED later runs (git_commit 3e553d04, git_dirty_tracked_files = True, 2026-10-16 01:49-02:05)
Launcher edit is uncommitted in PROPOSALS (`git diff experiments/run_candidate_proposals_end_to_end.py`: "per-round comparison
arms (2026-10-16, owner: new sectors per round per policy, R = 3 and 9)"). N2 10o only, 1e6 shots:
- R = 3: P1, P2 ε = 1e-3, P4 B=100/T=1000, P4 B=300/T=3000 (tol 1e-10) at 1.10, 1.50, 2.50 Å.
- R = 9: all 7 arms at 1.10 and 1.50 Å; at 2.50 Å only the baseline exists (362 s) → the R = 9 sweep stopped there.
RAW results (E0 of the last round vs baseline, same seed):
- P1 and P2 ε = 1e-3: identical E0 and admissions in every round in every group where they ran (10o, R = 3 ×3 geometries, R = 9 ×2).
- P4 (bounded) CHANGED results:
  - 10o 1.50 Å R = 3: B=100 E0 = −108.920382746701 vs baseline −108.920613830804 → +0.231 mHa, admitted [1, 44, 52] vs [1, 45, 57];
    B=300 −108.920588622469 → +0.025 mHa, [1, 45, 56].
  - 10o 1.50 Å R = 9: B=100 +0.045 mHa (58 vs 59 admitted at the end); B=300 +0.051 mHa.
  - 10o 2.50 Å R = 3: B=100 −108.755354737276 vs −108.755368342203 → +0.014 mHa; B=300 identical.
  - 10o 1.10 Å: identical at R = 3 and R = 9.
  → The doc's headline "No policy changed any result" is true only of the two finalists (as its next sentence says). The stored
  P4 runs are a recorded negative for bounded proposals end to end (not just offline recall).
- These 27 runs are not in the doc and not in `end_to_end_summary.csv` (54 data rows).

### 7c. What was NOT run end to end with any proposal policy (RAW: runs.jsonl covers N2 only)
- Fe2S2 (10o or 22e16o): none. H2O: none. N2 14o windows other than 0-13, or unscreened 14o (8,100 labels): none.
- Admission threshold 1e-6 Ha² (today's headline): none end to end (all 81 runs: 1e-4).
- psi_0-referenced angles, π/5 cap, flat draws, orbital rotation, R = 5, 1e8 shots: none (branch predates all of them).
- Replicates: one seed per cell.

## 8. RAW: offline comparison spot-checks (PROPOSALS/.../offline_comparison/proposals_all_cells.csv, 558 rows)

| cell | policy | labels in pool / outside | recall of run's admitted set (D_res>1e-4) | recall of exhaustive D_res>1e-6 set | support dets scored | generation s |
|---|---|---|---|---|---|---|
| 14o 2.50 Å | P1 | 1,341 / 5,254 | 1 (160) | 1 (865) | 660,520 | 2.348 |
| 14o 2.50 Å | P2 ε=1e-5 | 1,259 / 82 | 1 | 1 | 625,380 (94.7 %) | 0.105 |
| 14o 2.50 Å | P2 ε=1e-4 | 1,038 / 29 | 1 | 0.995376 (= 861 of 865: 4 labels lost) | 528,920 (80.1 %) | 0.049 |
| 14o 2.50 Å | P2 ε=1e-3 | 307 / 3 | 1 | 0.354913 | 162,820 (24.7 %) | 0.036 |
| 14o 1.10 Å | P2 ε=1e-4 | 214 / 1 | 1 (99) | 1 (198) | 159,210 of 180,090 (P1) | 0.0013 |
| 10o 1.10 Å | P2 ε=1e-4 | 56 / 0 | 1 (30) | 1 (54) | 6,880 | 0.0003 |
| 10o 2.50 Å | P2 ε=1e-4 | 54 / 5 | 1 (11) | 1 (50) | 6,480 | 0.0095 |
All match the doc's §3 table. Reference bag sizes (n_source_determinants): 61 / 96 / 11,928 (10o), 104 / 178 / 22,147 (14o);
visited excitations at 14o 2.50 Å: 62,786,745 = 22,147 × 2,835. Exhaustive table at 14o 2.50 Å: 9.92 s, 4 batches, 1,341 labels,
peak 1.17 GB (`exhaustive_scores_timing.json`) — matches doc "9.9 s and 1.2 GB".

CONFLICT (CODE docstring + DOC vs RAW): the module docstring (l.18-19) and doc §2 say add_hci "evaluates every single and
double excitation whatever ε is ... so its wall time is close to policy 1's at every epsilon". Stored `cost_generation_s` at
14o 2.50 Å is 2.348 s (ε = 0) → 0.105 s (1e-5) → 0.049 s (1e-4) → 0.036 s (1e-3): a factor 48 between P1 and P2 ε=1e-4. The time
tracks the number of selected determinants (2,395,181 → 54,303), not the visited excitations. So the measured P2 generation
cost is NOT flat in ε here. (Does not change the conclusion that generation is negligible at these sizes.)

KEY LIMIT for P1 decision: at the headline admission threshold (1e-6 Ha²) P2 ε = 1e-4 already loses 4 of 865 labels offline at
14o 2.50 Å (one reference, one seed); ε = 1e-5 loses none but scores 94.7 % of the baseline's determinants.

## 9. RAW/CODE: porting 16a00eed

- `git branch -a --contains 16a00eed` → only `candidate-proposals`. `git ls-tree -r main` and `... cheap-pair-excitation-orders`
  have no `candidate_sector_proposals.py`; `git grep candidate_sector_proposal_policy|candidate_label_proposer` on both: no hit.
  → the generators are on NEITHER main NOR the newest method branch.
- Branch position now: merge-base 36785f52; candidate-proposals is 7 ahead / 52 behind main (DOC of 10-25 said 3 ahead / 41
  behind). Later branch commits b90e3bcb, 3e553d04 add only docs/figures/experiment scripts (git diff --stat 16a00eed 3e553d04:
  no main.py / utils change); df21872f.. are the pair-order work (ported separately into CHEAP).
- Changes since the base, numstat: main.py +376/−69 (main), +461/−78 (CHEAP); utils_sample_reallocation_optimized.py
  +445/−70 (main = CHEAP, CHEAP did not touch utils).
- Functions 16a00eed touches and whether main changed them since 36785f52 (hunk headers of `git diff 36785f52..main`):
  | file | function / region touched by 16a00eed | changed on main since? |
  |---|---|---|
  | main.py | import from utils (`open_shell_masks`) | yes (hunks @-40, @-48) |
  | main.py | `validate_arguments` (2 inserts) | yes (3 hunks @-539, -556, -573) |
  | main.py | `make_parser` (10 new arguments in 2 places) | yes (3 hunks) |
  | main.py | `write_round_summary` (extra columns) | yes (2 hunks: main added `rebuild_*` columns the same way) |
  | main.py | new `candidate_sector_proposal_file_token`, `write_round_reference_states` after `write_ucsf_states` | yes (main inserted its own function at the same spot, @-1356) |
  | main.py | `__main__`: build proposer + callback before `adaptive_sample(...)`; 2 kwargs; export condition; file-name infix; write | yes (hunks at the same anchors @-1898, -1906, -1914, -1924, -1961, -2012) |
  | utils | `import time` | yes (@-24) |
  | utils | `adaptive_sample` signature, docstring, guard, admission block, post-solve callback, round_summary row | yes (hunks @-369, -405, -491, -551, -774, -787) |
  The admission block 16a00eed edits inline no longer exists there: main moved it into `_admit_candidates`
  (CHEAP utils:1143-1174) with `_connected_candidates` + optional rebuild. The proposer filter must now go before
  `_connected_candidates(...)` (and before the rebuild), as the 10-25 handoff says.
  main's `on_round_ground_state` / `--export_subspace_ground_states` (c30e8b4f) overlaps the branch's
  `round_reference_callback` / `--export_per_round_reference_states` (DOC; the CHEAP docstring at utils:508-512 confirms the
  callback exists with bag, coefficients, energy, active_uids).
- Dry-run three-way FILE merge done in my scratch folder (no repo state touched: `git show` of base 36785f52, theirs 3e553d04,
  ours main / CHEAP into proposal_rule/merge_dry_run/, then `git merge-file -p --diff3`):
  main.py: 10 conflict hunks (validate_arguments 1, make_parser 2, write_round_summary 3, after write_ucsf_states 1, __main__ 3);
  utils: 7 conflict hunks (all inside adaptive_sample). Same counts onto main and onto CHEAP. (DOC 10-25: main.py 9, utils 7.)
- New files port without conflict (they do not exist on main): candidate_sector_proposals.py (496 lines),
  test_suite/test_candidate_sector_proposals.py (365 lines, 16 tests per DOC), 3 experiment drivers. But the module imports
  `capture_fraction, spin_squared_matrix, support_residual_norm, two_state_energy_lowering, ucsf_support_residuals,
  _pyci_hamiltonian` from utils: `support_residual_norm`, `ucsf_support_residuals`, `_pyci_hamiltonian`, `capture_fraction`,
  `two_state_energy_lowering` exist on CHEAP (utils:1032-1113); `spin_squared_matrix` not checked.

## 10. RAW: which stored runs used "every candidate" vs "admitted only" (P4)

File-name token: `_donorscand` = `round_candidates` (every connected candidate rebuilt), `_donorsadm` =
`round_admitted_candidates` (admitted only). CODE default `connected_seniority_sectors` has no token.
- studies/*.toml on CHEAP (`grep en_csf_angle_donor_source`): every psi_0-referenced arm of fe2s2_10o_end_to_end,
  n2_10o_end_to_end, n2_14o_window0-13_end_to_end, {fe2s2,n2}_10o_angle_cap_magnitudes uses `round_candidates`.
  → all headline / report runs = every candidate rebuilt, donors = all round candidates.
- MAIN/experiments/cheap_pair_excitation_orders_2026-11-15/end_to_end (count of round_summary files by token):
  - n2_14o_unscreened__quarter_pi__global_energy_lowering_from_secular_equation: 27 files, 27 `_donorsadm`, 0 `_donorscand`.
  - n2_14o_screened__quarter_pi__global_energy_lowering_from_secular_equation: 27, all `_donorscand`.
  - n2_14o_screened__quarter_pi__global_energy_lowering (R0 rerun): 3, all `_donorscand`.
  - n2_14o_screened__fifth_pi__...secular_equation (live): 9 so far, all `_donorscand`.
  - n2_10o__fifth_pi__two_state_lowering_vs_own_csf: 60, all `_donorscand`; fe2s2_10o__fifth_pi__...own_csf: 25, all `_donorscand`.
  → the ONLY unscreened 14o end-to-end records are admitted-only; the ONLY admitted-only records in that study are unscreened.
    No stored run separates the two factors there (no "unscreened + every candidate", no "screened + admitted only" with the
    same order).
- The one clean paired test of P4 is older: MAIN/experiments/N2_14o_sweep_psi0_angles_spin_targeted/ (2026-10-20, screened 14o,
  π/4, D_res > 1e-6, R = 3, replicate 1, 3 geometries × {exact PT without amplitude access (`en`), uniform_sectors} × {1e5, 1e6,
  1e7} = 18 cells; folders `..._donors_round_candidates` and `..._donors_round_admitted_candidates`).
  RAW recomputed from the 36 round_summary files (last-round E0, i.e. BEFORE the final solve and orbital rotation),
  admitted-only minus every-candidate:
  - 16 of 18 cells: |ΔE0| ≤ 1.1 µHa (max: 1.50 Å uniform_sectors 1e7, −1.1 µHa).
  - 2.50 Å exact PT 1e6: −50.7 µHa; 2.50 Å uniform_sectors 1e7: −38.2 µHa (admitted-only lower in both).
  - n_admitted after round 3 identical in all 18 cells (e.g. 1.10 Å 1e7: 837 = 837; 2.50 Å 1e7 exact PT: 1,132 = 1,132).
  - states rebuilt in round 3: 1,233 / 1,319 / 1,397-1,401 (every candidate) vs 619-638 / 796-820 / 889-911 (admitted only) at
    1.10 / 1.50 / 2.50 Å; round-3 rebuild time 157-165 / 168-182 / 176-194 s vs 63-65 / 86-91 / 99-103 s.
  DOC (MAIN/docs/unsolved/2026-10-18_psi0_referenced_angles.md §7.4) says final energies equal "to 1 µHa in 16 of 18 cells; the
  other two ... (exact PT 1e6: −48 µHa; uniform_sectors 1e7: −10 µHa)". Same 16/18 and the same two cells; the magnitudes differ
  (−50.7 vs −48; −38.2 vs −10) because the doc quotes final energies (after rotation) and I read round-3 E0. Not a conflict in
  kind; the −10 µHa figure is not what the round summaries show before rotation.
- Unscreened 14o (8,100 labels), admitted-only, replicate 1 (RAW, round summaries):
  round 2 scores 1,092 candidates (= C(14,2) + C(14,4) = 91 + 1,001, every label within open-shell distance 4 of the s = 0 seed),
  rebuilds 199-223 in 17-23 s; round 3 scores 6,875-6,896 candidates (of 7,876-7,900 not yet admitted: the connectivity
  prefilter keeps ~87 %), admits and rebuilds 632-657 (1.10 Å) / 913-941 (2.50 Å) in 64-65 / 99-107 s.
  Screened 14o, every candidate, same cells: round 3 scores AND rebuilds 1,236 (1.10 Å) / 1,399-1,403 (2.50 Å) in 142-148 /
  173-181 s. → unscreened/screened candidate count in round 3 = 6,896 / 1,236 = 5.6 (1.10 Å), 6,875 / 1,399 = 4.9 (2.50 Å,
  1e7): the handoff's "~5× more candidates" estimate is confirmed by stored counts. "Every candidate" at unscreened 14o was
  never run; at the screened per-state rate (145 s / 1,236 = 0.117 s; 181 s / 1,399 = 0.129 s per state) it would be roughly
  800-890 s for round 3 (MY ESTIMATE, not measured).
