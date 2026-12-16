# Plan 2026-11-23: sector admission in round 1, against the reference

Status 2026-12-13: decided by the owner on 2026-11-23 and never implemented: neither `--skip_admission_in_first_round` nor the file
token `_admitinround1` exists in the code, and every admission run since samples the seed alone in round 1.

Owner, 2026-11-23: "the default behavior from now on should be to admit at each round, just compute the connected sectors to the
current reference, even if the current reference was given classically"; "round one should not start with an empty subspace. It
should have a subspace spanned by all the determinants of the current reference"; round 1 "more like any other round". The current
behavior stays available behind a new flag, `--skip_admission_in_first_round`, and must replicate stored runs exactly.

Implementation and checks only. No sweep is part of this plan; the owner gives the runs afterwards. Do not commit unless the owner
asks. The working tree holds uncommitted changes of earlier sessions (sqdlab, docs, studies): leave them as they are.

## 1. Why (measured 2026-11-23)

Round 1 of a sector-admission run samples only the seed states (`--initial_sectors`); the sectors H connects to the reference are
scored first at the start of round 2, against round 1's psi_0 (`utils_sample_reallocation_optimized.adaptive_sample`, the
`if r > 0 and '_vec' in diag_cache` branch). On [2Fe-2S] (10e,10o) the seed is the single seniority-10 sector; its state
`ucsf_511` lists all 252 determinants, and the reference (`--theta_ref_seniority 10`) is the singlet ground state over those same
252 determinants (`per_csf_thetas.build_seniority_reference_state` diagonalizes over every spin coupling at the top seniority). In
every run of `experiments/Fe2S2_sweep_final_improved_supercharged_end_to_end_2026-11-18` (admission arm, replicate 1, exact PT,
residual norm, uniform over the admitted states; 1e3 to 1e7 shots; R = 3 and 5), round 1 has 1 state, 252 determinants and
E = -116.477187 Ha = E_ref, at a cost of 1/R of the budget (2,000,000 of 1e7 shots at R = 5). Round 1 recomputes a state already
computed classically before the run.

## 2. The algorithm (owner's write-up, Section "New Adaptive Sampling with Expanding Sector Set", with round 1 changed)

- Step 0 is unchanged (the pool starts empty). Each round begins (step 4.2, before candidates are proposed and scored, since D_res
  is computed outside the pool) by adding to the pool every determinant on which psi_ref^(r-1) has support, spin-completed when
  `--enrich_between_rounds` is on (as every determinant entering the pool is). After round 1 this adds nothing: psi_ref^(r-1) is
  solved in the span of the pool. So round 1 adds the given reference's support and no round is special (owner, 2026-11-23).
- Step 3 changes: psi_ref^(0) = the reference as given, E_ref^(0) = <psi_ref|H|psi_ref> (the write-up's own definition of
  E_ref^(r)), replacing E^(0) = 0. There is no solve before round 1. For the two shipped references (the HF determinant; the
  [2Fe-2S] seniority-10 ground state) a solve in the span of the reference's support would return the reference itself; for a
  general reference (e.g. one fixed-genealogy CSF) it would not, and the reference is used as given.
- Step 4.3 changes: no exception for r = 1. Round 1 proposes the sectors H connects to psi^(0), scores them (D_res outside S^(0)),
  admits above the threshold, builds the admitted sectors' states against psi^(0) (donors among the sectors admitted in that call,
  as in every round), scores every active state with the allocation scorer against psi^(0), and takes its shots from those scores
  like any other round.
- The seed sectors stay: they are the sectors holding the reference, built before round 1 with the fixed-reference angles, as now.
  They cannot be admitted through D_res (their determinants are in the pool) and the psi_0-referenced builder refuses states that
  touch the pool.
- The rounds rule: round 1 can end a run. Its energy lowering is E^(0) - E^(1) (>= 0: the round-1 pool contains the reference's
  support, so the round-1 solve is at most E^(0)).

Under exact PT, a seed state all of whose determinants are in S^(0) scores 0 in round 1 (the [2Fe-2S] seed), so it gets no shots.

`--skip_admission_in_first_round` restores all three round-1 behaviors at once: no reference determinants in the pool before round
1's draws, no admission in round 1, round
1's shots by the current rule (fixed rounds: the even 1/R share as one uniform pool, or `--first_round_uniform_frac`; score-driven
rounds: `--shots_per_round_policy_fixed_shots` per seed state), and round 1 never ends a run.

Runs without sector admission (fixed sectors, uniform baselines) are unchanged; the flag is refused without
`--sector_admission_scorer`.

## 3. Code changes

### 3.1 `main.py`
- New flag `--skip_admission_in_first_round` (store_true), next to `--initial_sectors` (~line 1235). Help text: the behavior of
  the runs until 2026-11-23 (empty pool before round 1, the seed states alone in round 1, round 1's shots by the round-1 rule).
- Refusal (with the other sector-admission refusals, ~lines 746-765): the flag without `--sector_admission_scorer`.
- Without the flag, pass the reference to `adaptive_sample` (new keyword, 3.2): its determinant decimals, its coefficients (in the
  utilcsf / Helm_between_SDs interleaved convention it is built in) and its energy E_ref (the reference builder's info). The
  reference is the one the en-csf angles use (`en_csf_reference_state`, ~line 312: `--theta_ref_hf` or `--theta_ref_seniority`).
- File name: append `_admitinround1` to `_adaptive_sampling_infix` (~line 2239, after the `_admit<scorer><threshold>` token) when
  sector admission is on and the flag is off. With the flag, no token: the stored runs' file names are unchanged.
- `[ROUNDS]` line (~line 2198): add `reference_energy=` (E^(0), or `None` with the flag) and `reference_determinants=` (|S^(0)|, 0
  with the flag).

### 3.2 `utils_sample_reallocation_optimized.adaptive_sample`
- New keyword `reference: Optional[Tuple[Sequence[int], np.ndarray, float]] = None` (decimals, interleaved-convention
  coefficients, energy). None = the current behavior exactly. Refused without sector admission. Below, "with the reference" means
  `reference is not None`.
- At the start of round 1 (the owner's per-round step of section 2; only round 1 adds anything, so coding it as a round-1 step, or
  just before the loop at ~line 619, is the same), when given:
  - Refuse if any reference decimal is listed by no seed state ("the reference has determinants outside the seed sectors").
  - Put the reference determinants into `unique_sds` / `unique_decimal_repr_of_sampled_states`, taking each determinant's array
    from a seed state that lists it (same format as a drawn determinant, see the sampling loop ~lines 845-855). Mark them as never
    drawn the way spin partners are (`enrichment_only_decimals`), so a later draw clears the mark and the scorers skip them as
    candidates (`make_en_scorer`, ~line 1264, skips `enrichment_only`).
  - Spin-complete them with `enrich_list_fn` when it is set (as the post-sampling block, ~line 862).
  - No solve. Set `diag_cache['_E0']` = E_ref and `diag_cache['_vec']` = the reference's coefficients in the pool's order and in
    the convention `diagonalize_fn` returns (PyCI, in the same form `_call_diagonalize` returns): multiply each interleaved
    coefficient by `pyci_to_interleaved_phase` of its occupation (~line 109; the sign is +-1, its own inverse), and put 0 on the
    spin partners enrichment added. Check 2 catches a sign error.
- Admission branch (~line 641): `if r > 0 and '_vec' in diag_cache` becomes `if (r > 0 or reference is not None) and
  '_vec' in diag_cache`.
- Score-driven allocation (~line 767, `if r == 0:`): with the reference, round 1 scores and takes `shots_of_round_fn(sarr, ...)`
  like every later round.
- Fixed rounds (`schedule`): with the reference, round 1's share goes to the scorer instead of the uniform pool, i.e.
  `_round_schedule` gives round 1 `uniform = 0, scorer = <its even share>`; the `r == 0` test in the adaptation fallback (~line 767,
  `if r == 0 or adapt_budget == 0 ...`) must then let round 1 reach `score_active_states()`. `--first_round_uniform_frac` keeps its
  meaning (one uniform pool over round 1's active states, now seed plus admitted). The round-1 refusal of fewer shots than states
  in `_round_schedule` counts seed states only; under admission the existing `refuse_fewer_shots_than_states` already covers the
  admitted ones.
- `on_round_ground_state` and the exports: no round-0 row in `round_summary` / `round_history` / the round_psi0 export (sqdlab counts
  rounds from those). Check how `first_drawn_round` is written for never-drawn determinants and give reference determinants 0.
- Keep E^(0) for the rounds rule (3.3).

### 3.3 `adaptive_round_policies.py`
- `stop_reason_energy_lowering_below_threshold` (~line 86): takes the energy before round 1 (E^(0), or None with the flag); with
  it, round 1 ends the run when E^(0) - E^(1) < threshold. Update the docstring ("Round 1 never ends a run" holds only with the
  flag) and `stop_reason_function` (~line 156) accordingly.
- `shots_of_round_function` (~line 139): its "Round 1 has no score" path is used only with the flag.

### 3.4 `sector_states_at_admission.py`, `psi0_referenced_angles.py`
No change expected: `states_of_sectors(masks, bag, E0, psi0)` is called with S^(0) and psi^(0). Confirm the bag check (a candidate's
Phi or Phi^(ia) inside the bag raises) passes in round 1.

### 3.5 sqdlab and the sweep driver
- New knob `skip_admission_in_first_round` (bool) in `sqdlab/registry.py`, same pattern as the round-policy knobs: a record without
  the field reads True (every stored run), the file token `_admitinround1` maps to False. Pass it through
  `experiments/parameter_sweep_naive_grid_search.py` (`main_command`, `record_of_run`, the `[ROUNDS]` fields of 3.1).
- Add it to `defined_by` where the round-policy knobs are (the final studies list them).

### 3.6 Docs
- `docs/20_CODE__ARCHITECTURE.md`: the adaptive_sample / sector admission description (round 1).
- The `adaptive_sample` docstring (~lines 429-437: "The states handed in are the seed alone (round 1's active set)").

## 4. Tests

Add to `test_suite/test_sector_admission_without_a_pool.py` (or a new `test_sector_admission_in_round_one.py`), on the small systems
those tests already use:
- With `reference=None`: identical round_summary / round_history to HEAD (the existing tests).
- With the reference: the pool before round 1 equals the reference's determinants (spin-completed); round 1 admits; round 1's
  scores exist; a seed state whose determinants are all in S^(0) scores 0 under exact PT; the refusal when a reference determinant
  is outside the seed states; the flag refused without admission.
- `test_adaptive_round_policies.py`: round 1 ends a run on E^(0) - E^(1) < threshold; never with the flag.
- `test_rounds_policies_in_main.py`, `test_sqdlab_rounds_decided_during_the_run.py`: the new token and knob.

## 5. Pitfalls

- Per-state random streams are `default_rng([per_state_seed, r, rank])`: under the new default the [2Fe-2S] round 1 draws differ
  from the stored round 2 draws even though psi and the admitted sectors are the same. Compare scores, admitted sectors and angles,
  not draws.
- Determinant format and signs: take the reference determinants' arrays from the seed states' lists, never rebuilt from
  occupation strings. The reference's coefficients are in the Helm interleaved convention and the pool's vector in PyCI's; they
  differ by a per-determinant sign (`pyci_to_interleaved_phase`). With the wrong sign every D_res and angle of round 1 is wrong
  while nothing raises (bug ledger, phase conventions; 486 of 3,475 angles changed at 10o when the phase was missing).
- Do not run `uv run` (it rebuilds the environment); use `.venv/bin/python`.

## 6. Checks (each one recorded in the handoff reply with its output)

1. Test suite: `.venv/bin/python -m pytest -q test_suite` on HEAD first (record the failures that exist before the change), then
   after; no new failure.
2. Reference vector: <psi^(0)|H|psi^(0)> evaluated in the pool's convention (the PyCI Hamiltonian over the round-1 pool, before any
   draw) equals E_ref to 1e-10 Ha: [2Fe-2S] -116.4771865669 Ha with 252 reference determinants; N2 (10e,10o) HF at 1.10 and
   2.50 A, the `E_ref` of that run's `[THETA]` line, 1 determinant. Informational: a solve in the same span returns the same energy
   to 1e-8 for both (they are the ground states of their spans).
3. Replication with the flag: rerun one stored cell of
   `experiments/Fe2S2_sweep_final_improved_supercharged_end_to_end_2026-11-18` (admission arm, exact PT, R = 5, 1e4 shots, replicate
   1; its exact command is the `Running command:` line of its sample log) plus `--skip_admission_in_first_round`, into a scratch
   output directory. round_summary, round_history and the final energy must equal the stored ones exactly.
4. New default on the same cell, scratch output: round 1 admits the same sector uids as the stored run's round 2, with D_res equal to
   1e-6 relative, and the same angles (|delta theta| < 1e-5 rad, the eigensolver tolerance 1e-8 bounds the difference); the seed
   state's round-1 score is 0.
5. N2 (10e,10o) 2.50 A, one cell of `studies/n2_10o_final_improved_supercharged_end_to_end.toml`'s admission arm, new default,
   scratch output: round 1 admits sectors connected to HF; the seed state's round-1 score is positive; the run completes.

Stop and report to the owner if check 3 or 4 fails; do not loosen a tolerance.
