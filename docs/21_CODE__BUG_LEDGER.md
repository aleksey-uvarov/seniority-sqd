# Bug ledger

Snapshot: written 2026-09-29 against the working tree, updated 2026-09-30 for `main` after the repository cleanup
(fix commits below are `main` commits), and updated 2026-10-06 against the working tree of branch `sector-growth` (R-38 to R-43,
O-15 to O-19) 2026-10-07 (R-44 to R-47) and 2026-10-08 (R-48 to R-50, O-21), and on 2026-10-15 against branch `sector-admission` at `36785f52`
(R-51, O-22 to O-27), and on 2026-10-19 against branch `psi0-referenced-angles` (O-28 to O-31; committed `5a9e7f66`); both branches merged into `main` 2026-10-21 (`6492103e`); on 2026-10-21 main's O-22 (UCSF warm-up) became O-32 at the merge; on 2026-10-22 against `main` (O-33; status of O-2 and O-23); on 2026-10-26 against `main` at `934a5f11` (O-34); on 2026-10-28 against `main` at `66fec44c` with uncommitted report changes (O-35); on 2026-10-30 against `main` at `ba3a2037` with uncommitted analysis (O-36); on 2026-12-06 in the worktree of branch `seed-configuration-and-review-fixes`, uncommitted (O-56 to O-62; phase 5: O-63 to O-65, R-54's row); on 2026-12-10 against `main` at `fe4cf93f2`, uncommitted (O-67, O-68); on 2026-12-12 against `main` at `c31c9784f`, uncommitted (O-69); on 2026-12-17 against `main` at `6cdac2bd0`, uncommitted (O-70); fixes marked "branch `sector-growth`" were committed there (`78587940` onward) and merged into `main` on 2026-10-08). Sources: git history, commit bodies, code comments, `test_suite/`, `docs/`,
`sqdlab/legacy/history.py` (`CODE_CHANGES`). Paths marked † live on the tag `investigations-2026-09-30`
(`docs/solved/README.md`).

Rules used here:
- An item is listed as a bug only when there is evidence of wrong behaviour: a commit that says so, a measurement,
  a failing/regression test, or a reproduction. Design limitations and suspicious-looking code without such evidence
  go in §3 or §4, not in §1–2.
- "Data impact" says which stored results the bug can affect. Where the repo does not say, it is UNKNOWN.
- Status: FIXED (commit given), OPEN, DISPUTED.

---

## 1. Open or unresolved

### O-2 No spin targeting in any diagonalization — OPEN

- **Evidence.** `docs/solved/2026-09-24_n2_stretched_wrong_spin_and_mp2.md`: every 2.50 Å en-csf SQD energy is the wrong
  spin state (original Hamiltonian: 89 triplets, 9 quintets, 2 septets of 100; stabilized: 100 septets at
  11.75 mHa). The solver returns the lowest root of the sampled subspace (`main.py`; round loop in
  `utils_sample_reallocation_optimized.adaptive_sample`).
- **Mitigation present.** `[SPIN]` on stderr and `spin_info` in pp JSONL rows; `--enrich_between_rounds` makes each
  round's ψ0 spin-complete but "not a singlet" (commit `caf1c0ae`).
- **Recommended fix in the repo.** H + λ(Ŝ²−S(S+1)) or several roots and pick the target S (handoff, "Recommended
  next steps" 1). Not implemented.
- **Status 2026-10-06.** Postponed by the owner. Everything known (where it shows up in the re-runs, the structural zero of the
  exact-PT scorer on spin-pure S > 0 roots, why completion between rounds makes it worse, what was tried) is collected in
  `docs/unsolved/spin_targeting_and_spin_traps.md`.
- **Status 2026-10-15 (branch `sector-admission`, `36785f52`).** Singlet targeting exists behind the off-by-default
  `--enforce_spin_symmetry` (`main.TOTAL_SPIN = 0`): every diagonalization (adaptive rounds, final solve, `--rotate_orbitals`
  re-solves) returns the lowest root of H + λŜ² (λ = 1 Ha; 0.2 Ha since 2026-12-17, status below) on a set closed under Ŝ², through
  `utils_sample_reallocation_optimized.ground_state` / `singlet_ground_state`. It needs `--enrich_samples` (and
  `--enrich_between_rounds` for adaptive runs) and is refused with `--split_spins` and `en_bandit_block`; a failed singlet solve
  raises `SpinTargetingError` and stops the run. Without the flag (every run so far) the behaviour above is unchanged, so the item
  stays OPEN for reported data. New consequences: O-22 (EN denominators) and O-24 (warm-start trap).
- **Status 2026-10-22.** Runs with the flag: the allocation-scorer study (2026-10-16 to 18,
  `experiments/spin_targeted_allocation_scorers_2026-10-16/README.md`), the psi_0-referenced angle study (2026-10-20,
  `studies/old_adhoc_and_neg/n2_14o_window0-13_psi0_angles_spin_targeted.toml`; psi_0 angles require the flag, O-28) and every adaptive arm of the
  end-to-end studies (2026-10-21, `studies/{n2_14o_window0-13,fe2s2_10o}_end_to_end.toml`). The benchmark data of the important
  reruns (2026-10-01 to 03) are untargeted, so the item stays OPEN for them.
- **Status 2026-12-17 (λ 1 → 0.2 Ha, `SPIN_PENALTY_HA`).** The singlet-targeted solve and the baselines' soft singlet constraint
  (`standard_sqd.DEFAULT_SOFT_SINGLET_PENALTY` = 0.2) now share λ. They are different problems: a SQuAD bag is closed under Ŝ², where
  H and Ŝ² commute and λ only selects the lowest singlet (its energy does not depend on λ); a baseline's sampled strings are not closed,
  where λ is a physical knob (N2 2.50 Å, 1e7 shots: error 5.5 → 55.6 mHa at 0.2). Check on S²-closed [2Fe-2S] 10e10o truncations
  (31,752 and 63,252 determinants, λ = 0.05 to 1): the same energy to 10 digits; the any-spin root was S = 1 and S = 4 (80 mHa lower).
  λ = 0.2 solved a 63,252-determinant set in 12.7 s against 21 s at λ = 1. **Saved states re-solved at λ = 0.2**
  (`experiments/singlet_penalty_0.2_resolve_2026-12-16/`, `resolve_saved_states.py`; every `round_psi0_*.npz` and `final_state_*.npz` under the
  experiment folders the three reports read, as main.py solves them: each round's bag by the incremental operator with a warm start, the final
  bag before the rotation, and the final bag in the stored rotated orbitals; the control at λ = 1 reproduces the stored energies to 1e-13 Ha):

  | system | files | solves | errors | max \|ΔE\| (Ha) | min overlap with the stored state | max ⟨S²⟩ |
  |---|---|---|---|---|---|---|
  | N2 (10e,10o) | 27,528 | 150,403 | 0 | 2.8e-13 | 1.0000000000 | 3.8e-14 |
  | [2Fe-2S] (10e,10o) | 9,217 | 37,314 | 0 | 2.3e-13 | 1.0000000000 | 1.0e-13 |
  | N2 (10e,14o) | 764 | 6,103 | 0 | 1.1e-12 | 1.0000000000 | 2.4e-14 |

  So no stored energy, state or reported number changes; no run needs repeating. **The orbital optimization is not λ-independent
  step by step, though the singlet is.** On an S²-closed bag the lowest singlet is the same for any λ; ARPACK stops at its tolerance (1e-8),
  so a different λ returns the state with an error of ~5e-8 (‖Δψ‖ in two [2Fe-2S] bags; the energy, second order, agrees to 1e-13, and 1 − overlap
  is ~1e-15, which hides it). The rotation takes the vector's RDMs at first order and its macro-iterations (20, most runs unconverged)
  feed each re-diagonalization's vector into the next rotation, so that 5e-8 grows. The same would follow from another ARPACK start or
  tolerance at λ = 1: neither rotation is more right. Checked on the worst 14o file (27,966 determinants, 20 macro-iterations, unconverged,
  |ΔE| = 7.1e-6 Ha at λ = 0.2): λ = 1 with the tolerance tightened to 1e-9 and nothing else changed gives the same divergence (2e-10 Ha after
  iteration 2, 2.6e-6 after iteration 3, 7.1e-6 after iteration 20); the stored run is still lowering the energy by 46 µHa per macro-iteration at
  iteration 20. So an unconverged rotation's final energy has path noise of a few µHa from any 1e-10-level perturbation, independent of λ. The full `micro_casscf` loop replayed from the saved before-rotation vectors (`rerun_rotations_sample.py`, `rerun_rotations_all.py`;
  the λ = 1 control reproduces the stored U and energy exactly) gives, in 15 files per system, N2 10o max |ΔE| 5.1e-10 Ha, max |ΔU| 3.5e-7;
  [2Fe-2S] max |ΔE| 1.5e-6 Ha, max |ΔU| 3.5e-3, in the smallest bags (2,732 and 3,292 determinants) and only in runs that did not converge in
  20 macro-iterations (converged runs and bags above 15k determinants: ≤ 1e-11 Ha). Iteration counts and convergence flags never changed.
  **[2Fe-2S] full replay (all 4,621 rotated final states, `rotation_replay_fe2s2_10o_lambda_0.2.csv`, 29 CPU-h, 0 errors):** iteration counts and
  convergence flags identical in every file; 876 runs converged in the stored run (|ΔE| ≤ 4e-12 Ha, |ΔU| ≤ 5e-8); |ΔE| median 9e-12, 90 % 2.9e-9,
  99 % 5.1e-7, max 8.4e-6 Ha; 937 files above 1e-9, 31 above 1e-6, none above 1e-5; the replayed energy is higher than the stored one in 568 files and
  lower in 369 (worst +7.1e-6 and −8.4e-6), so the λ change is not a systematic shift. The differences sit in the two smallest bag quartiles (bags up to
  17,870 determinants: max 8.4e-6 and 6.1e-6, |ΔU| up to 1.4e-2); above 17,870 determinants |ΔE| ≤ 1.7e-10.
  **N2 (10e,14o) full replay (all 412 rotated final states, `rotation_replay_n2_14o_lambda_0.2_part*of3.csv`, merged in
  `rotation_replay_n2_14o_lambda_0.2_merged.csv`; 121 CPU-h, 0 errors):** iteration counts and convergence flags identical in every file; 47 runs
  converged in the stored run (all in bags above 300k determinants; |ΔE| ≤ 2.3e-11 Ha, |ΔU| ≤ 5e-7); |ΔE| median 5e-11, 90 % 5.9e-10, 99 % 4.7e-6, max
  8.2e-6 Ha; 38 files above 1e-9, 17 above 1e-8, 8 above 1e-6, none above 1e-5; the replayed energy is higher in 19 files and lower in 19 by more than
  1e-9 (worst +8.2e-6, −5.8e-6), so the λ change is not a systematic shift. By bag size: up to 150k determinants (164 files, none converged) max
  8.2e-6 Ha, |ΔU| up to 1.1e-2; 150-300k (119 files) max 2.8e-9; above 300k (129 files) max 2.6e-8. Both systems alike: the stored rotated energy of an
  unconverged run is a point on a slowly descending path, good to a few µHa.
  The first process stack of the re-solve overloaded the laptop (3-7 GB per 14o worker, swap 33 of 34 GB; `ps` RSS leaves out compressed memory): 14o
  workers need up to 7 GB each at 780k determinants.

### O-3 Fe2S2 MP2 (`broken` orbital energies) runs all land on one energy — DISPUTED cause

- **Evidence.** Every MP2-RHF pp record reports −116.501403315 Ha although the sampled sets differ tenfold
  (`docs/adaptive_scorer_gauge_and_floors.md` §6 Caveats, "MP2-RHF pp energies are unusable"; memory note calls it a
  "pp bug"). Later documents identify this as the exact S=5 eigenstate, E = −116.50140331526612
  (`docs/sqdlab_orchestrator_handoff.md`†, known problems; `docs/sqdlab_analysis_coverage.md`†: 15.777 mHa, zero
  replicate spread). The sqdlab plan says to "report that, don't hide it" (`sqdlab/PLAN.md`†).
- **Status.** The symptom is explained as convergence to a high-spin eigenstate (consistent with O-2), not as a
  post-processing code error, but no document records a root-cause test. That "MP2-RHF" and the `broken` condition
  are the same runs is inferred from the identical energy.
- **Re-runs (2026-10-01 to 03).** Every Fe2S2 MP2 run, all scorers and uniform sampling included, reports the same energy, 15.78 mHa
  above the singlet FCI with <S^2> = 30, so every Fe2S2 MP2 contrast is exactly 1 (`docs/solved/handoff_2026-10-03_rounds_check_and_next_sweeps.md`,
  Outcome). Still not investigated; listed in `docs/unsolved/spin_targeting_and_spin_traps.md`.

### O-4 Occupations assume M_S = 0 in `main.py` — OPEN (acknowledged limitation)

`occs = (NELEC//2, NELEC − NELEC//2)` with the comment "this is lo-key a bug, we shouldn't just assume spin zero"
(`main.py`). The rotation path guards MS2≠0 with `NotImplementedError` and notes the base diagonalization "is
itself not MS2-aware" (`main.py`). All shipped systems are MS2=0, so no known data impact.

### O-5 MP2 near-degeneracy clip threshold: conflicting records — DISPUTED

- `b5916a3a` changed `near_degenerate_thrsh` 1e-4 → 1e-5 (`git show b5916a3a -- utilcsf.py`).
- `sqdlab/legacy/history.py` `CODE_CHANGES["mp2_clip_threshold"]`: "regression … 1e-4 is the intended value
  (manuscript)", `until=None`. `docs/sqdlab_orchestrator_handoff.md`† repeats this.
- `sqdlab/PREFERENCES.md`† ("MP2 clip threshold (confirmed 2026-09-27). The MP2 near-degeneracy clip is 1e-5 Ha.")
  and `docs/mp2_orbital_energy_policy.md` say 1e-5 is intended.
- Code today: 1e-5 (`utilcsf.py`, `:1048`). The latest-dated record (09-27) says 1e-5; the legacy tagger still
  marks affected MP2 rows as stale. One of the two records should be updated.

### O-6 Oracle-free scorers: zero is an absorbing state — OPEN (partly mitigated)

- **Evidence.** A state with zero shots has no new determinants, its score is exactly 0 by early return
  (`utils_sample_reallocation_optimized.py` `return 0.0` sites at `:997`, `:1113-1136`, `:1221-1225`), so it gets no
  shots again (with β=0, exploration=0). Fraction of exactly-zero scores at round 9: loo 99.2%, block 99.6%
  (`docs/old_investigations/adaptive_scorer_investigation_handoff.md`†, E1(c)).
- **Mitigations added.** `--en_bandit_skip_unfunded` and the Good–Turing scorer (`447ad428`). Neither is shown to
  make the estimators beat uniform (see `31_RESULTS__NEGATIVE_RESULTS.md`).

### O-7 `en_bandit_block` leave-out signal is below float64 at realistic batch sizes — OPEN (design)

Removing 1–10 determinants changes the energy by ~1e-13 Ha or less at every tolerance 1e-4 … 1e-14
(`docs/old_investigations/adaptive_scorer_investigation_handoff.md`†, Result 2, table 1b). Proposed fix (aggregate over a wider window
or larger batch) not implemented.

### O-8 UCSF cache does not invalidate on angle-code changes — OPEN (gotcha)

The UCSF key encodes inputs, not the implementation of `per_csf_thetas.py`. `CACHE_VERSION` is bumped manually (now 2,
`970c2eaa`); an angle-code change adds a key field instead (`en_csf_selfrow_clip`, `d599f783`).

### O-9 Rotation variational assertion fails at loose eigensolver tolerance — OPEN (documented, avoided)

3 of 24 configs at tol 1e-4/1e-6 raised `AssertionError` in `run_rotation_and_report`'s variational check; 5 more
at 1e-4 in the re-run (`docs/old_investigations/adaptive_scorer_investigation_handoff.md`† Result 3; `…gauge_and_floors.md` §6).
"Do not loosen `eigensolver_tol` below 1e-8."

### O-10 Stale help text and docstrings — OPEN (documentation)

- ~~`--adaptive_sampling_scorer` help still lists `product_space_en` and `string_novelty` (`main.py`),
  removed in `8aa8a0a7`; passing them raises `ValueError`.~~ Fixed in `8b0a618b` (the help now lists the scorers that exist).
- `main.fcidump_to_utilcsf` docstring: "Unused" (`main.py`), but it is called for `--orbene_source broken`.
- `--en_bandit_window` and `--en_bandit_beta` help say they apply to `en_bandit_loo` and `en_bandit_block` only; `main.py` passes both
  to `en_bandit_loo_goodturing` too, and that scorer uses the window (checked 2026-10-06; the question was open in the 2026-10-03 handoff).

### O-11 `format_fci_as_dataframe` wrong for nα ≠ nβ — CLOSED, code deleted (2026-12-16)

`wfn.to_occ_array()` pads the shorter spin row with index 0; `notebooks/utils_comparing_prob_dist.py`† ORs
every entry into the bitstring, so bit 0 would be set spuriously (`docs/adaptive_scorer_gauge_and_floors.md` §1,
"Two related pyci traps"). All systems analysed are nα = nβ; no known data impact. The helper was deleted from
`main` on 2026-12-16 without a fix.

### O-12 sqdlab review items left open — OPEN (engineering)

Listed in `docs/sqdlab_adversarial_review.md`† ("Open (deferred by decision)"): `store.read` returns an empty frame
for a misspelt CSV name; `sweep.cache_key` duplicates `main.py`'s key logic; `report` deletes its output
directories without a marker check; FCI cache location ignores `--output-dir`; some round files unmatched.

### O-13 Round files without seeds — OPEN (data)

N2 EN-CSF round files carry no seed and some replicate folders hold two samples with different seeds, so their
round diagnostics are skipped (`docs/sqdlab_analysis_coverage.md`†, "Limits"; `results/n2/previous_data/csv/round_issues.csv`).

### O-15 `_distribute_uniform` gives every remainder to the same lowest-index states — OPEN (minor, not fixed)

When a uniform pool is smaller than the number of active states, or leaves a remainder, `utils_sample_reallocation_optimized._distribute_uniform`
hands the extra shots to the first states in fixed index order (ordered by seniority), the same states in every round. With the
retired spread exploration this meant, at 1e4 shots, N2 R = 9, e = 0.25: one shot to 278 of 466 states every round
(`docs/solved/2026-10-04_exploration_share.md`, "Defect found after the narrow run"). Left unfixed on purpose: changing it
changes round 1 against all existing data (rounds check, `docs/solved/handoff_2026-10-03_rounds_check_and_next_sweeps.md`).

### O-16 Paired statistics: ties — OPEN (analysis)

`sqdlab.stats.paired_effect`: (a) a contrast whose pairs are all tied gets p = 1.0 and stays in the Benjamini-Hochberg family (this
makes the q values of the other contrasts more conservative; every Fe2S2 MP2 contrast is such a case, O-3); (b) `win_rate` is
`(d < 0).mean()`, so ties count as losses. Listed in `docs/unsolved/handoff_2026-10-01_sqdlab_report_revisions.md` §6; checked
in the code 2026-10-06. Wrong-spin rows are included in every statistic (O-2).

### O-17 Sector growth: phantom sectors, never-funded opened sectors, round-file matching — FIXED (2026-10-07, branch `sector-growth`; R-44 to R-46)

From `docs/solved/plan_2026-10-06_unify_first_round_share.md` (approved, not implemented): (a) an `--initial_sectors` entry
that is not in `--seniorities` stays in the active set and opens its neighbours a round early; (b) under growth the approximate scorers
(MLE, Good-Turing, block) score a never-sampled state exactly 0 at β = 0, so a sector opened after round 1 is never sampled; (c) old
growth runs write `_step<k>` only when k ≠ 2, so a TOML that omitted `sector_expansions` or wrote `sector_step = 2` gives runs whose
round files `sqdlab.rounds.match_file` silently fails to match (the resume key has the same gap). The plan fixes all three (step S3).
Implemented 2026-10-07 (plan section 9); see R-44 to R-46.

### O-18 A test that depends on the cache state on disk — RESOLVED (2026-10-08)

`test_suite/test_sqdlab_report_revisions.py::test_cache_warm_up_samples_the_smallest_declared_budget` assumes "1.10 A has no cache
yet" for the 14o pilot. The 14o sector-growth study built that cache on 2026-10-06, so the planner now emits 2 warm-up calls, not 3,
and the test fails (2026-10-06 full run: 504 passed, 3 skipped, this 1 failed). The code under test is fine. Resolved by `7a8db146`
(the test warms up into an empty cache directory); 2026-10-08 full run: 585 passed, 3 skipped, none failed.

### O-19 `--nparal 15` deadlocks the pair selection at 14 orbitals — OPEN (gotcha)

The sweep's warm-up call with `--nparal 15` deadlocked the forkserver pool in the pair selection twice at N2 (10e,14o); the 14o study
sets `cores = 6` (`docs/solved/2026-10-06_n2_14o_window_floor_and_sector_growth.md`, Part 4). Cause not investigated.

### O-20 Tests that load real studies fail, not skip, without the sweep data — OPEN (tests)

In a checkout without the sweep data (a fresh git worktree, 2026-10-08), 11 tests in `test_sqdlab_report_revisions.py` and
`test_sqdlab_rotation_ablation.py` fail with `sqdlab.config.ConfigError: experiment[...].dir: path 'experiments/...' does not exist`
(also `notebooks/*_summary.csv`) instead of skipping through `test_suite/study_data.load_study_or_skip`. A clean checkout of `8d1be252`
fails the same 11, so it predates the CSF-span screen. With the data linked in, they pass. The code under test is fine.

### O-21 The notebook CSF-span screen keeps weights far below its Davidson accuracy — OPEN (2026-10-08)

`hamiltonians/N2_at_different_stretch_distances/14o/gs_seniority_14o.ipynb`, section "Ranking states by the CSF-span ground state":
the span ground state is solved with `lib.davidson(tol=1e-10)`, whose residual tolerance is sqrt(1e-10) = 1e-5, but CSFs are kept
down to |c_mu|^2 > 1e-12, i.e. amplitudes of 1e-6, below the eigenvector error. The 1e-10 and 1e-12 rows of `csf_span_screen.csv`
differ sharply (1.50 Å: 1,135 → 1,544 kept, missing weight 4.3e-4 → 9.5e-6, floor 1.50 → 0.047 mHa), so the 1e-12 row is decided by
components at the residual level (hostile review, 2026-10-08). The production screen (`csf_span_screen.py`, `main.py --csf_span_weight_threshold`) solves with ARPACK `eigsh(tol=1e-10)`, a
relative eigenvalue tolerance: tighter than the notebook's Davidson, but not measured against the 1e-12 cut, so the window 0-13
study at epsilon_1 = 1e-12 may depend on it. The owner is testing epsilon_1 and the eigensolver tolerance on the cluster (2026-10-08). Fix: pass `tol_residual` well below sqrt(epsilon_1) (or solve to 1e-14 and check), then recompute.
Since 2026-10-08 the production screen keeps its weights in the CSF cache entry (`csf_span_weights_tol1e-10.npy`, `screen_csfs(..., cache_entry_dir)`), so a tolerance change gets a new file instead of reading old weights; the 1e-11 floors of 2026-10-09 (`experiments/seniority_weights_by_frame_2026-10-09/n2_14o_cutoff_floors.csv`) carry the same caveat.

### O-32 R0's pair ordering makes the UCSF warm-up take hours — OPEN (fix implemented 2026-11-15; TODO: make it the default, owner 2026-11-16)

Numbered O-22 on `main` until the 2026-10-21 merge of `sector-admission`, whose O-22 (EN denominators under spin targeting) is cited
far more widely; this item was renumbered instead.

The default pair order (R0, `select_ia_pairs_parallel._process_one_csf`) solves, for every CSF and every pair, a pool-sized
eigenproblem whose new row comes from Python `utilcsf.Helm_between_CSFs` calls, only to order the pairs (`Ethrsh = 0` keeps every
pair). Measured warm-ups: 575-581 s (N2 10o) and 667 s (Fe2S2 10o) on one core; 11,697-20,267 s per screened N2 (10e,14o) geometry
on 5 cores; days without the screen; an estimated ~1,700 core-days at Fe2S2 (22e,16o). It also blocks changing the CSF-span screen
(2026-10-29: the 1e-12 screen drops 237 / 152 CSFs with real FCI weight at N2 14o 1.50 / 2.50 Å; a 1e-16 screen keeps them but needs
a new ordering). It probably also removes O-19 (same worker pool).

**Fix (2026-11-15, branch `cheap-pair-excitation-orders`):** `--ucsf_pair_excitation_order
global_energy_lowering_from_secular_equation` computes the same lowering from one `eigh` of the pool Hamiltonian and a
secular-equation root per pair, with PyCI matrix elements: R0's order up to near-ties inside R0's 1e-10 Ha band, identical energies in
all 170 (10e,10o) runs, 2-3 s / 35-51 s / 740 s of pair ordering (10o / screened 14o / unscreened 14o). What remains of the warm-up is
the pair-excitation spaces, angles and UCSF assembly (Python). The whole question (alternatives, caps, scaling, orders for on-demand
building): `docs/unsolved/2026-11-16_order_of_pair_excitations_in_ucsfs.md`.

Gotcha (2026-10-31): at N2 (10e,14o) the CSF-span solve before the ordering (PyCI operator over about 4M SDs) peaks at 15-21 GB per
geometry; never run these warm-ups all at once on the 24 GB laptop (three together took 49 GB and 47 GB of swap). Solve one at a time
(the weights stay in the CSF cache entry), then order in parallel (`experiments/n2_no_seniority_cap_reruns_2026-10-31/warm_up_n2_14o_in_parallel.py`).

**TODO (owner, 2026-11-16; not done in that session): make `global_energy_lowering_from_secular_equation` the default order** (pair-order page
§10), so every future run uses it. Points to handle when doing it:
- Cache keys. Today the order enters the UCSF cache key only when it is not the default (`csf_ucsf_cache.ucsf_cache_key`), so a plain
  swap of `DEFAULT_UCSF_PAIR_EXCITATION_ORDER` would let the new default load every stored R0 entry under R0's key. The two differ in
  near-tie CSFs (Fe2S2 10o 2/512, N2 14o screened 2-5 per geometry). Keep R0's key as it is (old entries stay R0's) and give the new
  default an explicit key field, or bump the cache version; `test_default_and_orders_cache_keys` pins the current behaviour.
- R0 stays available by name (`global_energy_lowering`) for bit-identical reruns of stored records; stored results stay R0's.
- `select_ia_pairs_parallel` still computes R0's per-pair bordered solves; with the new default the pair-excitation spaces and angles
  must still be built for every pair (`pairs_with_pair_excited_csfs`), but no bordered eigenproblem.
- Measured R0 cost for reference (2026-11-16): N2 10o 575-581 s and Fe2S2 10o 667 s per warm-up at 512 labels (1 worker); screened
  N2 14o 11,697 / 15,315 / 20,267 s (2026-10-31 builds, 5 workers each); R0-exact-fast 2-3 s / 35-51 s of pair ordering there.
- 2026-11-17 (owner): the pair-order experiments are wrapped up; the owner's top two orders are Fermi distance and the
  2D-subspace order (both local, within noise of the reference at 1e6-1e7). Whether the default switch targets one of them
  instead of R0-exact-fast is not decided; ask before doing this TODO.

- 2026-11-18 (final configuration, `afa5079b`): the owner fixed the Fermi distance as the only pair order of the final
  configuration, and a run with sector admission now builds a sector's state when the sector is admitted, so it has no warm-up
  at all (sqdlab plans none when a study declares `sector_admission_scorer`). The hours above remain for a run that builds
  every state before round 1 with the default order: fixed-sector arms that do not declare `pair_order`, and every stored
  study. The parser default is still `global_energy_lowering`; the switch is part of O-40.

### O-22 EN-family scorers assume E0 is the lowest root; `--enforce_spin_symmetry` breaks that — OPEN (owner decision)

- **Evidence.** Hostile review, 2026-10-15. With a singlet-targeted ψ0 that is not the bag's lowest root, E0 is an excited root of
  the bag, so h_dd ≥ E0 no longer holds for every bag determinant. An M_s = 0 open-shell determinant sits about an exchange
  integral below its singlet, so this is common in the spin-trap regime the flag is for. Measured on H8 at 1.9 Å (STO-3G),
  spin-complete bags whose lowest root had S = 3 or 4: 2-10 bag determinants per bag with h_dd < E0, and 54-154 of about 2,200
  coupled out-of-bag determinants with h_dd < E0.
- **Code.** `make_en_scorer` skips out-of-bag determinants with an EN denominator below `DIV_GUARD` (it drops them); the deflated-LOO
  and Good-Turing scorers clamp `max(h_dd − E0, 0)` on bag determinants (comment "variational: h_dd >= E0 for d in S").
- **Data impact.** The only runs with the flag so far are the singlet-targeted reference runs of branch `candidate-proposals` (`experiments/run_candidate_proposals_reference_states.sh`: exact PT without amplitude access, D_res > 1e-4, 1e6 shots); their allocation and their
  round references carry this bias, and so does any comparison against them (e.g. the spin-effect estimate in
  `docs/solved/2026-10-15_n2_14o_sector_admission.md`, Limitation 1). Any run with the flag and an EN-family allocation scorer
  steers on a biased signal in exactly the regime it targets. Without the flag E0 is the set's lowest root, so bag determinants
  are safe, but out-of-set determinants with h_dd < E0 are skipped the same way (not counted in any stored run). The denominator policy under targeting is undecided
  (`docs/unsolved/spin_targeting_and_spin_traps.md`, Proposed fixes 2).
- **Status 2026-10-18 (committed `8b0a618b` on `sector-admission`; `experiments/spin_targeted_allocation_scorers_2026-10-16/README.md`).**
  - New allocation scorers that cannot go negative:
    - `en_config`: two-state EN per unseen spatial configuration P, D_P = (sqrt(gap² + 4\|r_P\|²) − gap)/2, where gap uses the
      energy of the singlet direction ψ0 couples to. It is ≥ 0 by construction and needs `--enrich_between_rounds`.
    - `residual_norm`: Σ ⟨d\|H\|ψ0⟩² over unseen determinants.
  - `make_en_scorer` now counts what its guard drops (`scorer_diagnostics_<stem>.csv`); its scores are unchanged.
  - Measured with targeting, admission D_res > 1e-6 and R = 3 or 9: the guard dropped 0 candidates, and en_config found 0
    configurations below E0, in every Fe2S2 {10}, N2 10o (1.10, 1.50, 2.50 Å) and N2 14o (1.10, 1.50 Å) run.
  - Only the Fe2S2 {0} stress test had them: 2,524–3,742 candidates dropped per run.
  - Where nothing is dropped, en_config matches en within 1%.
  - The deflated-LOO and Good-Turing clamps are not changed (both scorers are refused under growth and admission).
  - Memory note (review 2026-10-21, deferred): `make_en_config_scorer` keeps the dense H_PP block of every configuration of
    every state it has scored (`blocks_by_uid`), bag configurations included, and never frees them. Measured on N2 10o:
    ~130 µs per block, 8,953 configurations in 1.16 s and 9.4 MB. Estimated if every state ends up active: ~6×10⁵
    configurations, ~80 s and ~7.5 GB at full N2 14o; ~9.4 GB at Fe2S2 22e16o up to seniority 10. Fix before such runs:
    store the blocks as CSR (~10–43 % of entries are nonzero) or build them only for configurations with unseen determinants.
  - Caveat found in review (2026-10-21): below E0 en_config's D_P tends to |gap| as the coupling vanishes, so a weakly coupled
    configuration whose residual direction lies below E0 scores about its depth, not its coupling, and the score jumps from 0
    to about |gap| at the fixed coupling floor (1e-16 Ha², not tied to `--eigensolver_tol`). On an N2 10o singlet spin-trap
    bag such configurations held 41% of the score at tol 1e-8 and 81% at 1e-6, where D_P exceeded the exact drop once (1 mHa).
    Only the Fe2S2 {0} stress test reaches gap < 0 in the runs above. Comment at `COUPLING2_FLOOR`.
  - The item stays OPEN until the owner picks the policy.

### O-23 en-csf direct angles from noise-level couplings — OPEN (pre-existing)

- **Evidence.** Hostile review, 2026-10-15, on the exported `csf_pair_selection.csv` files. θ = arctan2(c2·sign(c1), |c1|) uses only
  the ratio, and the direct tier needs only |c1|, |c2| > `THETA_COEF_THRSH` = 1e-12 (`per_csf_thetas.py`). N2 2.50 Å, HF reference:
  24 of 58 direct angles have |c1| or |c2| < 1e-6 (c1 = c2 = 5.7e-9 gives θ = π/4; c1 = 9.8e-9, c2 = 1.97e-8 gives 1.108 rad). These
  are seniority-2 single excitations from HF, whose couplings Brillouin's theorem sets to zero, so the angles are SCF-residual noise
  turned into O(1) rotations. Fe2S2: 294 of 885 direct angles involve |c| < 1e-6, 201 of them with |θ| > 0.3 (up to 1.569 rad); with
  no symmetry there, some may be real weak couplings.
- **Status 2026-10-22.** Since 2026-10-20 every en-csf angle is capped at π/4 (O-31), so such a row now rotates by at most π/4;
  the tier rule is unchanged. Since `04fc35c3` (2026-10-21) the angle is written arctan(c2/c1), the same angle as the form above to
  within one ulp.
- **Data impact.** Every en-csf run (the angle set is cached per UCSF entry). Energy impact not measured. No test asserts that a pair
  with couplings at the SCF-noise level gets no direct angle. Related to the reference choice (`docs/unsolved/pt_angles_reference_choice.md`).

### O-24 The warm-started round solve can stay in the previous ground state's spatial symmetry — OPEN (pre-existing for the plain path)

- **Mechanism.** Each round warm-starts the eigensolver from the previous ψ0, padded with zeros. With symmetry-adapted orbitals H is
  block-diagonal by Abelian irrep on any determinant set, so when the lowest root's irrep changes between rounds the start has exactly
  zero overlap with the new ground state and the Krylov solve stays in the old irrep.
- **Plain path (flag off; PyCI `op.solve(c0=...)`).** Hostile review, 2026-10-15: on H8, 15 of 50 checkpoint solves trapped (5 to
  120 mHa); synthetic N2 10o bag sequences up to 936 mHa (1.10 Å) and 475 mHa (2.50 Å). No existing round summary shows the signature
  (E0 rising between rounds; 11,409 files scanned, necessary but not sufficient), plausibly because every seed holds the closed-shell
  reference. The final solve is cold (random start), so its energy is not trapped; but the round psi_0 steers admission and the allocation, and with --en_csf_angle_reference previous_round_psi0* also the rebuilt angles, so a trapped round solve would change the sampled set and the final energy. Not changed.
- **Singlet path (flag on).** The start adds a fixed-seed random vector of equal weight (`SINGLET_SOLVE_START_PERTURBATION` = 1).
  At weight 1e-2 it still stopped 0.687 mHa high on near-degenerate singlets (N2 10o 1.10 Å, 1 of 40 solves); at 1, 0 of 40 there and
  0 of 120 across geometries. A trapped solve returns a pure singlet, so the ⟨S²⟩ check cannot catch it; the perturbation makes it
  unlikely, not impossible. Tests: `test_the_warm_started_singlet_chain_matches_cold_solves`,
  `test_the_warm_started_chain_finds_the_lowest_of_near_degenerate_singlets`, and (2026-10-19) a start wholly in another symmetry
  block of N2 10o, with and without spin-symmetric cross-block couplings of 1e-9 to 1e-7 Ha.
  A block-wise warm start (solve each connected component of H's couplings above a floor, keep the lowest) was tried on 2026-10-19
  and withdrawn (hostile review): ARPACK's tolerance is relative, so couplings between the floor and ~tol·|λ| (3e-8 and 1e-7 Ha at
  tol 1e-8, |λ| ~ 30 Ha) still trapped it 386 mHa high, and at 2.50 Å 4.7M physical couplings lie below 1e-8. Without symmetry
  labels no coupling floor makes a pure warm start safe; the time it saved was ~1.4 s per round solve against ~16 s to build H.

### O-25 Sector admission drops candidates H does not connect to ψ0 before D_2state scores them — OPEN (no data impact)

`connected_to_psi0` keeps only candidates whose open-shell pattern is within 4 flips of a ψ0 determinant with |c| ≥ `COEFF_CUTOFF`;
the rest are never scored. For them v = 0, so D_res = 0 but D_2state = max(E0 − ε, 0), positive when the UCSF lies below ψ0.
No pilot round had one (closest 0.85 Ha above E0). It is reachable: Fe2S2 seeded at seniority 0 has E0 = −115.843 Ha over the 252
closed-shell determinants, and 13 of 210 seniority-6, 41 of 45 seniority-8 and the seniority-10 UCSF lie below it, all more than 4
flips away. Fix when wanted: give the dropped candidates max(E0 − ε, 0) from the cached ε, with no residual work.
`docs/solved/2026-10-14_sector_admission_pilot.md` §1.

### O-26 The en-csf "intruder" count is sign-only — OPEN (definition; owner decision)

The `[THETA]` counts `intruders_direct` / `intruders_donor` and the `intruder` column of `csf_pair_selection.csv` (2026-10-15) flag a
coefficient whose state lies below E_ref (positive denominator E_ref − E_x), whatever the gap. In multireference PT an intruder is an
external state nearly degenerate with the reference (small |denominator| of either sign; Roos and Andersson, Chem. Phys. Lett. 245,
215 (1995)). With the default reference (Ω_max) the count saturates (H6 at 1.2 Å: 42 of 42 direct and 40 of 40 donor angles flagged),
and it misses near-degenerate states just above E_ref (N2 2.50 Å HF row (2,7): c2 = −0.95, 0.22 Ha above E_ref, not flagged).
UCSF cache entries written before the change print `unrecorded`. Options: rename (e.g. `below_reference`), and/or add a
small-|denominator| count.

### O-27 Sector admission review items left open (2026-10-15) — OPEN (engineering)

- `csf_span_screen.ucsf_diagonal_energies` checks the cached `ucsf_diagonal_energies.npy` by length only. A stale UCSF cache entry is
  rebuilt in memory but not rewritten (`save_entries` returns when the directory exists), so a rebuilt list with the same length but
  another order or coefficients reads another UCSF's ⟨U|H|U⟩, and D_2state is silently wrong (review reading of the code, not
  reproduced). Fix: key the file on the entry's fingerprint.
- An exception in admission scoring (e.g. `MemoryError` from the residual operator, or the support-overlap `ValueError`) ends the run,
  while a failed round diagonalization only degrades it.
- `connected_to_psi0` uses `np.bitwise_count` (NumPy ≥ 2); NumPy is not pinned.
- ~~With admission, more admitted states than shots in a later round is reachable, and the remainder goes to the lowest-index states
  (O-15).~~ FIXED 2026-11-17 (owner: such a run must fail): `_round_schedule` refuses any round with fewer shots than active
  states where the count is known at setup, and `adaptive_sample` stops at the round where admission first makes it so. None of
  the 2,176 stored rounds of the 2026-11-17 arms (544 runs, 10 orbitals) had fewer shots than active states.
- `sqdlab.figures.error_vs_funded_ucsf_states` and `sector_rounds` take each system's largest budget without `restrict(selection)`,
  so an arm not run at that budget is left out silently.
- Spin targeting: Ŝ² is rebuilt from the whole set at every singlet solve (2.9 s and about 3.7 GB peak for the 4.0M-determinant N2
  14o space); the ARPACK path runs in Python, about 2× slower than PyCI's `op.solve` on 63.5k determinants.

### O-28 psi_0-referenced angles do not check psi_0's spin — FIXED (2026-10-20, `5a9e7f66`; owner decision 2026-10-19)

- **Evidence.** Hostile review 2026-10-19, reproduced on stretched H6: a bag closed under S² whose lowest root is a triplet (26.8 mHa
  below its lowest singlet) gives psi_0 with no coupling to any singlet CSF, so every rebuilt angle falls to the discarded tier
  (51 of 51 rows, θ = 0). `--en_csf_angle_reference previous_round_psi0*` does not require `--enforce_spin_symmetry`.
- **Data impact.** None observed: in the N2 14o runs every round-3 rebuild had reference seniorities 0-2-4 and at most 47 discarded
  rows. Reachable with more rounds or systems with low-lying high-spin states (Fe2S2).
- **Options.** Require spin targeting with psi_0 angles, or fall back to the fixed angles when psi_0 is not a singlet.
- **Fix.** Spin targeting is required (owner): `main.py`, the sweep driver and sqdlab (at study load) refuse
  `--en_csf_angle_reference previous_round_psi0` without `--enforce_spin_symmetry` (`en_csf_angle_options.en_csf_angle_option_errors`,
  tested; the values `previous_round_psi0*` of 2026-10-19 are legacy since the refactor of O-31). Every earlier psi_0-angle run was unconstrained; the spin-targeted rerun is
  `studies/old_adhoc_and_neg/n2_14o_window0-13_psi0_angles_spin_targeted.toml`.

### O-29 The donor tier of psi_0-referenced angles leaves out psi_0's own seniorities — FIXED behind a flag (2026-10-20, `5a9e7f66`)

`donor_seniorities_for` is the union of `connected_donor_seniorities(s)` over the seniorities psi_0 holds, and that function leaves
out s itself (a rule for a single-CSF reference, the self-reference singularity). For a multi-determinant psi_0 a seniority-s CSF
outside the bag has a proper EN coefficient. Effect: donor coverage jumps between rounds ({2, 4} for a seniority-0 psi_0, {0, ..., 6}
once psi_0 holds seniority 2). Also raised by the same review: donor CSFs partly inside the bag would get an EN coefficient from
their out-of-bag part only. Settled 2026-10-20: psi_0 angles require spin targeting, hence a bag closed under S², so a CSF lies
wholly in or out of it; a donor row touching the bag has c1 or c2 exactly 0 and does not enter the donor table. Hostile review
2026-10-19.
- **Measured 2026-10-20 (N2 14o, round-2/3 rebuilds of the capped 1e7 runs, offline, on fixed captured round inputs).** Under the
  shipped donors, whole sectors cleaned of bag-touching rows plus psi_0's own seniorities, this round's candidates, or the
  admitted candidates, the tier split is identical (0 discarded) and no admitted state's angle moves by more than 0.027 rad.
  Bag-touching donor rows: 0 in round 2, 461-740 in round 3. The donor sectors are ~3/4 of the rebuild's coefficient work.
  End-to-end effect on final energies untested (other angles change the sampling, the next psi_0 and admission).
- **Decision (owner, 2026-10-20).** Donors from the direct rows of all the current round's candidates, before admission (works with
  D_res and D_2state; admission and angles stay separate); |c1|-weighted mean, π/4 cap and θ = 0 fallback kept; borrowed angles
  are not donor entries; no donor-sector enumeration. Assert that each donor row's Φ and Φ^(ia) lie outside the bag (the
  structural reason: one open-shell pattern per UCSF, the bag holds only admitted patterns). Admitted-only donors, or expanding
  only the admitted UCSFs under D_res, are later optimizations. `docs/solved/2026-10-18_psi0_referenced_angles.md`
  §§ 3, 7.1.
- **Implemented (2026-10-20).** `main.py --en_csf_angle_donor_source round_candidates` (`compute_per_csf_thetas(donors_from_these_csfs=
  True)`, `Psi0ReferencedUcsfBuilder(donors_from_rebuilt_candidates=True)`: no donor-sector coupling is computed). The default stays
  `connected_seniority_sectors` so the stored runs keep their meaning; the cheaper `round_admitted_candidates` (D_res only:
  `adaptive_sample(rebuild_admitted_only=True)`) is the owner's optional variant. Every rebuild now raises if a determinant of a
  candidate's Φ or Φ^(ia) lies in the bag. Tests in `test_suite/test_psi0_referenced_angles.py` (two passes, order independence,
  no donor-sector requests, the bag check, end to end on H4).

### O-31 en-csf direct angles are not capped at π/4 — FIXED (2026-10-20, `5a9e7f66`; owner decision 2026-10-20)

- **Evidence.** On every branch (main, sector-admission, sector-growth, candidate-proposals, the 2026-09-30 archive tag)
  `per_csf_thetas` caps only psi_ref's own pair rows and the donor entries seeded from them (`d599f783`, from
  `docs/solved/2026-09-29_psi_ref_self_row_rule_study.md`); every other direct angle is arctan2(c2·sign c1, |c1|), up to π/2, and
  donor means average those uncapped angles. Recomputed for the cached N2 14o UCSFs (2026-10-20): 7 / 67 / 122 angles above π/4 at
  1.10 / 1.50 / 2.50 Å, max 1.56 rad (`experiments/psi0_referenced_angles_analysis_2026-10-20/count_closed_shell_angles.py`).
- **Data impact.** Every en-csf run. Capping all of them (`--en_csf_angle_reference closed_shell_reference_capped`, branch
  `psi0-referenced-angles`) lowers the spin-targeted N2 14o error before the rotation ×0.54-0.72 at 1.10 / 1.50 Å and ×0.91 at 2.50
  Å, after the rotation ×0.79-1.00 at 1.10 / 1.50 Å and ×0.97-1.01 at 2.50 Å, with 0-5 % more determinants
  (`docs/solved/2026-10-18_psi0_referenced_angles.md` § 7.3, § 7.5).
- **Decision (owner, 2026-10-20).** The cap applies to every en-csf angle in every generation path, round 1 included, as the default,
  with no CLI option; after the donor mean (the donor table keeps the uncapped direct angles); runs under the new rule go to fresh
  sweep roots. Kept as they were (owner, after the 2026-10-20 hostile review): psi_ref's own rows use c2 (not arctan c2)
  before the cap, and the donor entries seeded from them are capped when formed (a raw, |c2|-weighted ratio would carry the
  mean past π/4). The cap is an empirical regularizer, not a first-order validity bound (the first-order wavefunction projected onto span{Φ, Φ^(ia)} gives tan θ = c2/c1 exactly).
- **Fix.** `per_csf_thetas.compute_per_csf_thetas` clips every returned angle (`theta_summary["capped"]`, `[THETA] capped=`). The
  UCSF cache key field `en_csf_selfrow_clip` became `en_csf_angle_cap`, so every older en-csf entry misses;
  `experiments/rebuild_en_csf_ucsf_cache_entries_capped_at_quarter_pi.py` rebuilds them from their `pair_selection.pkl` (tested on
  H4; dry run reconstructs the three N2 14o keys). The cap-all control (`closed_shell_reference_capped`) and
  `previous_round_psi0_capped` are legacy values: the sweep driver records the rule in each en-csf config (`en_csf_angle_cap`),
  keys runs of different rules apart and refuses a results directory of another rule; sqdlab reads the rule as the read-only knob
  `en_csf_angle_cap` (`psi_ref_own_rows` for records without it). Old studies are readable, not reproducible from the default.
  `docs/solved/2026-10-18_psi0_referenced_angles.md` § 4.1.
- **Consequence found 2026-10-30.** Exact zeros on Fe2S2: O-36. Since 2026-11-11 the cap's magnitude is an option
  (`--en_csf_angle_cap_magnitude`, default π/4; O-36); which angles are capped is still not.

### O-30 psi_0-referenced angles: review items left open (2026-10-19) — mostly FIXED (2026-10-20, `5a9e7f66`); two items OPEN

- The rebuild cache (`<cache_dir>/psi0_referenced_ucsfs/`) hits only on round-2 rebuilds of runs that share round 1 (the en and
  uniform_sectors runs of one seed: 68 hits); round 3 never hits (0 of 120), since psi_0 is not bitwise reproducible. It holds
  13 GB for the two 14o studies (2026-10-20). A failed write only warns. **Fixed 2026-10-20:** it stores the angles and ⟨U|H|U⟩
  (version 3), the states are rebuilt on a hit.
- With the default whole-sector donors a round-3 rebuild at 14o takes ~11.5 min: ~630 s computing c1/c2, three quarters of it
  for the donor sectors (0-8); the residual takes 18-20 s. With `round_candidates` donors it takes 157-194 s. `make_Uvec_full` allocates dense scratch matrices (~1.3 GB per round at 14o) of which only the states are kept.
- Run records (`theta_tiers`, `csf_pair_selection*.csv`) describe the cached closed-shell angles; the rebuilt angles' tier counts
  are only in the round summary (`rebuild_*`). **Fixed 2026-10-20:** main.py prints one `[THETA_REBUILD]` line per admission round,
  the driver records them as `theta_tiers_rebuilt`; `--export_pair_amplitudes` is refused with psi_0 angles.
- A kept pair selection is checked against the run's CSF list (fingerprint), not against the cached UCSF supports, before round
  1; a mismatch raises at the first admission round. **Open.**
- Memory, open (hostile review 2026-10-20): `make_Uvec_full` builds dense (pair-space × candidates) scratch on every rebuild,
  cache hits included (~2 GB per round at 14o); `InterleavedDeterminantVector` copies the bag's occupations on every EN-scored
  round (~0.9 GB at 4M determinants); the serial `_diagonal_energy` memo grows with every donor-sector CSF and is never freed;
  each admission round builds the bag's PyCI operator twice (rebuild residual, then admission scoring; three times with
  `round_admitted_candidates`) though a rebuild changes neither support nor psi_0, and materializes the bag several times
  (float64 array, two decimal sets); the last residual stays resident through sampling.
- The pair selection is computed inside the first psi_0 sample run of each UCSF key (at least 6 workers), not in the sweep's
  serialized warm-up. **Fixed 2026-10-20:** every en-csf UCSF build keeps it in its cache entry (the warm-up included, ~250 MB
  per 14o entry), written before the entry is published; a psi_0 run never computes it and refuses an entry without it
  (rebuild such an entry with `experiments/rebuild_en_csf_ucsf_cache_entries_capped_at_quarter_pi.py`).

### O-33 Scores without amplitude access count support determinants of zero amplitude — OPEN (definition; owner decision)

- **Evidence.** Found 2026-10-22 while checking the method note against the code. A UCSF's determinant list is its whole
  pair-excitation space: `utilcsf.make_Uvec_full` builds it with `LC_CSFs`, which keeps zero coefficients. With the CSF window and the
  pair window covering every orbital (the N2 (10e,14o) window 0-13 and Fe2S2 (10e,10o) studies), that list is every M_s = 0 determinant
  of the state's open-shell pattern. Without amplitude access, `make_en_scorer` gives every out-of-bag support determinant weight 1
  (`p_min` is applied to that weight only), and `make_residual_norm_scorer` sums r(d)² over all of them. So both score determinants
  the state can never return, and since those are never drawn they never leave the state's unseen set.
- **Measured.** The Fe2S2 (10e,10o) end-to-end UCSF cache (`experiments/Fe2S2_sweep_end_to_end_2026-10-21/ucsf_cache/ucsf__*e9960717`;
  every angle capped at π/4, no discarded row): 3,500 of the 25,200 seniority-6 support determinants (13.9 %, in 94 of the 210
  seniority-6 states) have |c| < 1e-14. All of them sit on singly pair-excited configurations, and the surviving configuration weights
  are powers of 2: rotations capped at exactly π/4 interfere destructively (in one such state the seed CSF keeps 1/16 of the weight).
  The fixed-reference N2 (10e,14o) angles leave zeros through discarded (θ = 0) rows as well: 93,790 of 867,542 cached coefficients at
  2.50 Å, in 692 of 1,620 UCSFs (`docs/solved/2026-10-18_psi0_referenced_angles.md` § 2, pre-cap angles).
- **Two readings.** (a) "Without amplitude access" means knowing the support from the circuit's structure (which configurations the
  pair rotations reach) but not exact cancellations: then the code is the definition, and the method text must define a state's
  support as its construction support, not {d : p(d) > 0}. Rows with θ = 0 are structurally known (no gate) and could still be
  excluded. (b) The intended support is {d : p(d) > 0}: then both scorers should drop p(d) = 0, as the amplitude-weighted variant
  already does through `P_MIN` (1e-16).
- **Not affected.** Admission's D_res (`support_residual_norm`) scores the whole sector on purpose.
- **Data impact.** Every run with `en` or `residual_norm` without amplitude access: the headline allocation of the important reruns
  and of the end-to-end studies. Size not measured.

### O-34 Report plotting review items left open (2026-10-26) — OPEN (engineering, stretch goal)

These are left over from the hostile review of the `sqdlab` plotting and reporting code; its fixes are in `934a5f11`. On 2026-10-26 the
owner deferred them as nice-to-haves, not a priority before the paper figures. None of them changes a number.

- **Legend entries are built as strings and then parsed back into parts.** `plots.curve_label`, `knobs_text` and `allocation_label` join
  each entry into one string. `plots.legend_below` then cuts it apart again to move the parts every curve shares to the box above the
  figure (`plots.shared_legend_parts`):
  - `label_parts` cuts the string at top-level ", " and "; ". Scorer names that hold a comma need an exception list (`COMMA_NAMES`).
  - `part_kind` guesses what a part states from its wording: a number and a noun is a count; a last word of angles / seed / frame /
    sectors is that kind.
  - The curve family is the entry's first word.
  - `figures.count_lines` reads the replicate numbers back out of the text with a regex. `figures.shared_lines` checks with another
    regex (`$R$: \d`) whether the box states R already.

  Two of the review's bugs came from this guessing. One split "Exact PT, no amplitude access" at its comma; the other split a proxy
  label. When the guess is wrong, nothing fails: a part that tells the curves apart moves to the box, and only someone reading the
  figure would notice. Every new label format needs a new exception.

  **Proposed redesign: entries carry their parts as data.**
  1. An entry has a name, a declared family (adaptive, uniform, UCJ or HCI) and ordered parts. Each part is keyed by the column it comes
     from (`angles`, `rounds`, `n`, `scorer`, `senset` or a knob). Counts stay numbers, with their budgets.
  2. The label builders return entries instead of strings.
  3. `plots.curve(..., entry=...)` sets the label to the rendered text and attaches the entry to the artist.
  4. `shared_legend_parts` reads the entries off the legend handles. A part moves to the box when every entry that has its key has the
     same value.
  5. An artist without an entry (proxy handles, diagnostic labels) is one part and is never split.
  6. `count_lines` formats from the numbers. `fixed_conditions_lines` returns keyed lines, so the R check becomes a key lookup.

  This removes `_top_level`, `label_parts`, `part_kind`, `COMMA_NAMES`, the family heuristic and both regexes: about 100 lines out and 40
  in. Width wrapping (`wrap_text`, `break_points`) stays as it is, because it only lays out the finished text. The change touches the
  roughly 11 legend-label call sites in `figures.py`, and about 12 parser assertions in `test_sqdlab_names_and_legends.py` and
  `test_sqdlab_plot_review.py`. Axis tick labels and panel titles stay strings.

  **Acceptance check:** dump every figure's legend texts, box text and caption for the 7 reports before and after, and diff them. The
  goal is zero differences; any difference is either a bug in the refactor or a parser mistake, and each one is reported.
- **Module state.** `figures._STUDY`, `_SPIN_TARGETED`, `_SECTOR_KINDS`, `_REPORT_PREFIX` and `plots.UNNAMED_ANGLES` are module
  globals. `figures.run` has set and reset them in `try`/`finally` since `934a5f11`. A context object passed down would remove them;
  this matters less than the legend redesign.
- **Replicate counts are formatted in three places, each with its own rules:** `plots.replicates_text`, `figures.count_lines` and
  `figures.seed_lines`.
- **One figure is too tall to read as a page.** The Fe2S2 important reruns' `error_vs_funded_ucsf_states` figure is 1944 × 22137 px
  (`results/fe2s2/important_reruns/figures/diagnostics/`). The N2 figures of the same kind are about 7,400 px tall.
- **A colour collision.** `uniform_sectors` ("Uniform, active sectors", `plots.SCORERS`) has the same colour, #CC79A7, as the
  HF-seeded HCI curves (`style.CB_PURPLE`). In a panel that drew both, only marker and line style would tell them apart. Since 2026-10-26
  the two headline figures have their own palette (`plots.HEADLINE_STYLES`, uniform red), so the clash remains only in the other figures;
  HCI is pink (HF seed) and grey (AF seed) everywhere again since 2026-10-27 (owner; `HEADLINE_HCI_COLOR`, dark grey, removed).
- **A log axis can show a single tick label.** `loglog` puts a `NullFormatter` on the minor ticks when an axis spans more than a decade,
  so an axis with one decade tick inside it is labelled once: the Fe2S2 dimension headline (about 1.8k-70k determinants since the
  2026-10-27 HCI grid) shows only "10^4". A fix would label some minor ticks (2, 5) when fewer than two decade ticks fall inside the
  axis; it would change every log axis of that kind, so it waits for the owner (offered 2026-10-27).

### O-35 Ablation "Result" sentences pool rows that differ only in a panel-row knob — OPEN (report text, 2026-10-28)

- **Evidence.** The N2 (10e,14o) `rounds` ablation got `sector_selection` as a panel row on 2026-10-27 (`blocks = ["system",
  "sector_selection", "angle_method"]`, `studies/n2_14o_window0-13_end_to_end.toml`), so fixed-reference angles now appear in two arms:
  every state from round 1 (1e5-1e7) and D_res > 1e-6 admission (1e5-1e8). The table splits them; the caption's sentence for
  fixed-reference angles does not. It reads "at each panel's largest budget the paired fold is 0.9 to 0.93, below 1 in 3 of 3 panels;
  over all budgets 0.92 (Wilcoxon p = 0.25, ...)". 0.90-0.93 are the admission rows at 1e8 alone: the fixed-sector rows' largest budget
  (1e7: ×0.95 / 0.98 / 0.97) is missing, and there are 3 panels, not 6. 0.92 mixes both arms: from the table's rounded ratios the 12
  admission rows give a geometric mean of 0.905 and the 21 rows of both arms 0.923.
- **Where.** `provenance.paired_result_text` writes one sentence per `curves_by` value. Its panels are `system` plus the non-effect
  columns of the effects table, and it takes the Wilcoxon row per `curves_by` value from the tests table. Why `sector_selection` does
  not separate the panels (absent from the effects table, or dropped earlier) was not traced.
- **Not affected.** The table rows and the figures. Other ablations whose `blocks` hold a knob besides `system` were not checked.
- **Data impact.** None (caption text). The owner was told on 2026-10-27 not to quote that sentence in the manuscript.
- **Fix.** Group the effects and the paired test by every panel-row knob as well as `curves_by`, one sentence per combination.

### O-14 Uncommitted fixes — RESOLVED (2026-09-30)

Everything the shared working tree held is committed: the fixes on `main` (`09266bee` .. `f270c921`), the
investigations on the tag `investigations-2026-09-30`. `sqdlab/legacy/history.py` records `970c2eaa` for
`ucsf_order_deterministic`, keeping 2026-09-25 as the time the fix took effect in the working tree.

### O-36 The π/4 cap makes whole configurations unreachable by exact cancellation — OPEN (option and reruns 2026-11-11; default cap: owner's decision)

- **Mechanism.** One rotation at π/4 keeps both branches at 1/√2. A state with two or more pairs is a sequence of rotations, and one pair configuration can be reached along several routes whose amplitudes add. The cap puts many angles on exactly one size, so a sum can vanish: with every angle ±φ, for example −sin φ (cos²φ − sin²φ) = −sin φ cos 2φ, zero at φ = π/4 up to roundoff (p near 1e-34). Which configuration dies depends on the rotation order and on the signs: `ucsf_263`'s own four angles give no zero in 8 of the 24 orders (2026-10-31). Every SD of the configuration goes, so spin completion cannot bring them back. Seniority 8 has one rotation and cannot do this. Worked example, `ucsf_263`: `docs/unsolved/2026-10-30_why_hci_is_smaller.md` § 5.5.
- **Evidence.** Fe2S2 (10e,10o), D_res > 1e-6, psi_0 angles, R = 3, 1e7, replicate 2: 220 of 713 candidate states (counted per round) have a zero-amplitude configuration, 197 of them with every angle at π/4; 67.6 % of angles sit at the cap, against 1.8 % and 5.9 % at N2 10o 1.50 and 2.50 Å. Scaling only the capped angles by 0.99 takes 399 unreachable configurations to 33; scaling the others leaves 399. Those 33 (of 399 cases per round and candidate, 323 distinct) stay at every common scaling tried, 0.3 to 0.99 of the cap, consistent with routes of equal size and opposite sign (shown on `ucsf_429`). No fixed cap at or below π/4 removes them, all stay up to 1.05 × π/4 and 20 at 1.4; per-angle randomness removes them; at frozen allocation all zeros together cost at most about 0.003 mHa (2026-10-31, `experiments/but_why_2026-10-29/interpretation_2026-10-30/fixed_cap_classes.py`). Path sums checked against the code's own U (`experiments/but_why_2026-10-29/followup_2026-10-30/followup_tables.py`).
- **Data impact.** Every Fe2S2 en-csf run since the cap (2026-10-20). 1,460 SDs, 1.04e-3 of the FCI weight, 0.245 of the 0.247 mHa between the solve space and all admitted sectors at R = 3; 1,864 SDs and 0.276 mHa at R = 5. N2 10o headline: 40 and 4 SDs, negligible. Shots do not help: R = 5 is 0.42 mHa at 1e4, 0.38 mHa at 1e7. The spin-targeted uniform baseline (fixed-reference states, the flat curve of the headline figures) has the same limit (2026-11-10): 3,500 SDs, 1.06e-3 of the FCI weight; 0.375-0.395 mHa at 1e4 to 0.280-0.282 mHa at 1e7 (after the rotation, 3 replicates) while its space grows from 34k to 58k of 63,504 SDs; adding the 3,500 to the 1e7 space takes it from 0.283 to 0.006-0.007 mHa (replicates 2 and 3, before the rotation), and the 1,849-1,891 reachable SDs still undrawn hold only 1.4-1.5e-5. With flat draws within each state (same states and allocation) the arm reaches FCI, the whole 63,504-SD space, from 1e6 (`experiments/but_why_2026-10-29/tables_2026-10-30/missing_determinant_split.csv`; `results/fe2s2/end_to_end_with_flat_draws/raw/`). Legacy runs capped only on psi_ref's rows reach all 8,953 configurations, at 0.014-0.029 mHa at 1e7 against 0.281 mHa capped (R = 9, no targeting; `docs/unsolved/2026-10-30_why_hci_is_smaller_than_qsense_report.md` § 6; quoted, not rechecked).
- **Screened with energies, 2026-10-30, not a run.** Replicate 2's own sectors, shots and psi_0, only the cap on rebuilt states changed, round 1 as run: every cap off exact π/4 takes Fe2S2 from 0.459-0.460 to 0.212-0.237 mHa at 1e7 (floor on all admitted sectors 0.212), and N2 10o without the seniority cap at 2.50 Å from a bimodal 0.269-0.436 to 0.202-0.304 mHa. Fixed 0.9 × π/4 matches random; no cap is worse (0.283-0.287 mHa, and 0.671-0.694 mHa at N2 1.50 Å). `docs/unsolved/extensions_and_future_plans/pending_experiments.md` entry 5, which also proposes the arms.
- **Not tested.** Any other cap in a real run; another rotation order; noise (exact cancellation needs exact rotations). States only: a random per-angle cap in 0.9-1 × π/4 leaves no exact zeros, a fixed 0.9 × π/4 leaves 40, and a 1 % jitter leaves them too small to draw (`followup_2026-10-30/cap_variants.py`).
- **Screened again, 2026-11-11 (the same frozen run, 4 draws per fixed rule).** Every fixed clip from π/8 to π/3 reaches the floor at 1e7 (0.212-0.218 mHa); at 1e5 π/6 gives 0.249-0.256, π/5 0.243-0.313 and π/3 0.254-0.287 mHa, against 0.483-0.513 at π/4. A random cap per angle leaves no exact zero but is worse at 1e5: U(π/6, π/3) 0.295-0.372, U(0.6, 1.0) × π/4 0.265-0.366 mHa (10 draws each). It turns the zeros into weak configurations: the median probability of the 399 cases is 0.006 and 0.011-0.015, against 0.047 at π/6. A tanh soft cap and a per-state rescale are worse too. The fixed clips keep 33 exact zeros, which cost nothing measurable. `experiments/angle_cap_magnitudes_2026-11-11/frozen_screen/README.md`.
- **Status.** Since 2026-11-11 (committed 2026-11-12), `main.py --en_csf_angle_cap_magnitude {quarter_pi, fifth_pi, sixth_pi, third_pi}` sets the cap of every en-csf angle: round 1 and rebuilt states, psi_ref's own rows and their seeded donor entries alike (`per_csf_thetas.compute_per_csf_thetas(angle_cap=...)`). The default stays π/4. A non-default value adds the UCSF cache key field `en_csf_angle_cap_magnitude` and the rebuild fingerprint field `angle_cap`, so π/4 entries, records and analysis levels are unchanged. main.py writes no file token for it, so it is one value per output directory, and the sweep driver refuses a second one. The owner chose π/5, π/6 and π/3 as arms, with no random cap and the headline curve only. Reruns of the Fe2S2 and N2 (10e,10o) headlines: exact PT, R = 3 and 5, 3 replicates (`experiments/angle_cap_magnitudes_2026-11-11/`, `studies/{fe2s2,n2}_10o_angle_cap_magnitudes.toml`). Not rerun: the other curves, the N2 14o studies and the no-cap reruns (inventory rows 43-46, exact π/4).
- **Real runs, 2026-11-11 (inventory row 50; after the rotation, mean of 3 replicates).** Fe2S2: R = 3 at 1e7 0.450 mHa at π/4 → 0.203 at π/5, π/6 and π/3 alike (every replicate 0.203); R = 5 0.375 → 0.094-0.095; from 1e4 up the three caps agree within 0.03 mHa, with 11-17 % more SDs. N2 2.50 Å: π/5 and π/6 lower (R = 3, 1e7: 0.296 → 0.230 / 0.249 mHa), π/3 higher (0.326) and one π/3 cell did not grow (R = 5, 1e4, replicate 3: 16.1 mHa at 2,829 SDs). N2 1.10 and 1.50 Å: no change beyond the replicate spread. The default is the owner's decision; until then every other run stays at π/4.

### O-37 An unconverged orbital rotation ends at a point that depends on the order of the determinants — OPEN (reproducibility caveat, 2026-11-02)

- **Mechanism.** `micro_casscf` (analytical gradient, `--rotation_max_macro 20`) stops at 20 macro-iterations without converging in most cells. Where it stops depends on the order of the same set of SDs.
- **Evidence.** The FCI-sampling study (`experiments/sampling_from_fci_and_sector_projected_fci_2026-10-30/README.md`, Checks):
  - 444 of 504 of its arm cells stopped at 20 macro-iterations.
  - Of 17 control cells (recorded runs pushed through the study's own pipeline code), 12 reproduce the recorded E_after within 6e-11 Ha. The other 5 differ by 4e-7 to 3e-6 Ha.
  - One of them, capped N2 1.50 Å, R = 3, 1e5 shots, replicate 2, was traced: in the record's own SD order the rotation lands 2.9e-8 Ha from the record, in sorted order 1.5e-6 Ha from it.
- **Data impact.** At most about 0.003 mHa on any after-rotation energy. That is far below every reported comparison. Energies before rotation are unaffected (9e-14 Ha).
- **Status.** Not fixed. A check that compares after-rotation energies across codes needs a tolerance of 1e-5 Ha, or the same SD order on both sides. Not tested: whether more macro-iterations remove the spread.

### O-38 The UCSF emulation builds a dense U from dense matrix exponentials — OPEN (engineering, stretch goal, 2026-11-16)

- **What the code does.** `utilcsf.make_and_apply_U_matrix` forms U = Π_k exp(θ_k G_k) as a dense M × M matrix over a label's M pair placements (the basis of the pair-excitation space: C(n−s, (N−s)/2) for s open shells, largest at seniority 0: 2,002 at the N2 (10e,14o) seed, 4,368 for a (22e,16o) seniority-0 sector; corrected 2026-12-06 from "determinants", review 2026-12-04 D8). Each factor is a dense `scipy.linalg.expm` of G_k, and each product is a dense matrix multiply, so the cost is O(P·M³) for P pairs. This is the emulation of the quantum state preparation, which the tractability rule allows to be exponential. It is still the laptop's cost: seniority-0 labels dominate the 14o warm-up (`experiments/cost_anatomy_2026-10-25/`).
- **Hypothesis (not checked).** A pair excitation moves a hard-core boson (a doubly occupied orbital), so G_k may pair up the determinants into 2×2 blocks. In that case exp(θ_k G_k) is a set of Givens rotations, or follows the Rodrigues form I + sin θ G + (1 − cos θ) G² when G³ = −G. Applying each factor to the state vector instead of building U would then cost O(P·M). The same function holds commented-out code that tested G³ = sG, and `utilcsf.py` near line 440 builds exp from a decomposition of G.
- **Test, if taken up.** Reproduce today's UCSF caches to round-off on the 10o pools, and on one 14o seniority-0 label. Bug ledger O-8 applies: a code change does not invalidate stored caches.
- **Status.** On 2026-11-16 the owner deferred it to a future branch. It is outside the final-orchestrator session (`docs/handoff_2026-11-16_final_orchestrator_proposal_and_construction_policies.md`).
- **Review 2026-12-04 (D6, table item 2).** G³ = −G held exactly on 6e/7o at seniority 0 and 2, and Π(1 + sin θ G + (1 − cos θ) G²) v matched the dense product to 0.0; 225 `expm` at M = 2,002 took 11.8 s at the N2 (10e,14o) seed, about 4 s per pair at M = 4,368. **Still OPEN** (2026-12-06): the closed form changes last bits, so the bit-identical work of O-60 left it out; only the unused determinant of the accumulated product was dropped there.

### O-39 sqdlab rebuilds the states of a run with a non-default pair order from R0's cache entry — FIXED (2026-11-17; numbered O-38 on branch `cheap-pair-excitation-orders` until its merge)

- **Mechanism.** `sqdlab/ucsf_states.py` rebuilds a run's sampled states from the UCSF cache (state export, round figures). Its `main.ucsf_cache_key(...)` call omits `ucsf_pair_excitation_order` and its seed. For a run with `--ucsf_pair_excitation_order` other than `global_energy_lowering` it therefore computes R0's key. Its `Psi0ReferencedUcsfBuilder` also gets neither reorder flag (`reorder_pairs_against_psi0`, `reorder_pairs_by_three_state_lowering_against_psi0`).
- **Consequence.** Where the cache directory also holds R0's entry (every clone in `experiments/cheap_pair_excitation_orders_2026-11-15/ucsf_cache_*`), the round-1 states come back as R0's UCSFs, with no error: same determinant lists, different amplitudes. The ψ₀-rebuilt states miss the rebuild cache (their fingerprint carries the run's key and flag) and raise `StateCacheMiss`. Without R0's entry, the whole rebuild raises.
- **Data impact.** None recorded. The pair-order analyses read the post-processing records, never sqdlab's rebuilt states. A state figure (infidelity, |c|² overlap, F_prep) of a pair-order run made through sqdlab would be wrong in round 1.
- **Fix (2026-11-17, `sqdlab/ucsf_states.py`).** The run's order and seed go into the key and the matching reorder flag into the builder. Test: `test_rebuilt_states_of_a_run_with_another_pair_order_are_that_orders_states` rebuilds every state of a stored Fermi-order run (N2 10o 2.50 Å, 1e5 shots, R = 3) and checks that the same run read as the default order is a cache miss. `sqdlab/sweep.py` has no pair-order knob yet, so a study cannot declare another order; that comes with the studies of the final configuration.

### O-40 Code and flags of the pool-based admission, and the old defaults — pool path REMOVED 2026-11-18; the defaults and the naive pair-order solver OPEN

- **Removed 2026-11-18 (the commit after `b4481f94`; prepared in a scratch clone, checked there and in main).** `_admit_candidates` and its helpers, the growth schedule, the D_2state admission score and the amplitude-reading admission diagnostics, the every-candidate rebuild; the options `--gradual_sector_growth`, `--sector_step`, `--en_csf_angle_donor_source` in `main.py`, the driver and sqdlab (read-only legacy knobs there: stored study files may still declare them, such an experiment loads and reports, `sqdlab.sweep.plan` refuses to sample it and can still post-process its samples; 91 of the 140 generated experiments of the stored studies). Kept on the owner's word: `--csf_span_weight_threshold` for runs over a fixed set of sectors (refused with admission), `--initial_sectors`, `--en_csf_angle_reference`. Checks in main: 11 sampled-determinant files of the two 10-orbital final studies byte for byte the same; both reports regenerate with 19 of 24 tables identical, the other 5 differing only in `sector_step` (empty now) and the curve label that carried it; 921 tests pass. A record made with the pool path reruns bit for bit only from the tag `pool-path-last-2026-11-18` (pushed main at `ba163aa7`). File names: a new admission run writes `…_sectors<seed>_admitDres<thr>_anglerefpsi0_donorsadm…`, the stored name without `_step<k>`; `sqdlab.rounds.match_file` matches both. Launchers that pass the removed flags no longer run and are kept as records (`run_cheap_pair_excitation_orders.py`, `run_iteration1_arms.py`, `run_phase_b_acceptance.py`, `run_looser_threshold.py`, two scripts of `psi0_referenced_angles_analysis_2026-10-20/`).
- **Not removed: the naive pair-order solver.** Measured on stored caches (default-order entry against the secular-equation entry with the same other key fields): N2 10o 0 of 512 states differ; [2Fe-2S] 10o at π/5 2 of 512 (smallest overlap 0.960); [2Fe-2S] 10o at π/4 226 of 512 not bit-identical (smallest overlap 0.917); N2 14o screened 3, 5, 2 per geometry (0.9977). Replacing it under the same name and cache key would give other states whenever an entry is rebuilt. Also: with a pair window wider than the CSF window the two keep different pairs. Owner's decision if the naive one should go anyway.
- **Open in the code paths that stay.** The builder's reorder-against-ψ₀ options (unreachable from `main.py` under admission); ⟨U|H|U⟩ of states built at admission, still computed and unread (O-42, finding 5); the driver still accepts admission with the default pair order, fixed-reference angles or a wider pair window, which `main.py` refuses (O-42, finding 2).
- **What follows is the entry as written before the removal (history).**
- **State.** Since `afa5079b` `main.py` reaches one admission path: seed sectors built before round 1, every other sector's state built when it is admitted (`sector_states_at_admission.py`). The pool path is no longer reached from `main.py` but is still in `utils_sample_reallocation_optimized.adaptive_sample`: `_admit_candidates`, `rebuild_candidates_fn`, `ucsf_diagonal_energy_by_uid`, `_h_coupling_to_bag`, `support_residuals_outside_bag`, the growth schedule. Flags that only that path used are still parsed: `--gradual_sector_growth`, `--sector_step`, `--csf_span_weight_threshold` (refused with admission), `--en_csf_angle_donor_source` (admission requires `round_admitted_candidates`). `main.validate_arguments` accepts the growth flags of an old command only if every sector opens at round 2.
- **Why it was not removed with the rewiring.** The driver (`experiments/parameter_sweep_naive_grid_search.py`) still requires growth for admission and passes those flags, sqdlab's study validation and knob registry declare them, the output file names take their seed token from the growth flags (without them a file name has no seed), and `studies/{n2,fe2s2}_10o_final_improved_supercharged_end_to_end.toml` therefore still declare `gradual_sector_growth`, `sector_step = 10` and the donor source. Removing a flag means moving each of these to a legacy entry so stored records still load, and a rerun that shows the final study's files unchanged.
- **Defaults.** The owner asked (2026-11-17) for the defaults to become the final configuration (π/5, Fermi distance, ψ₀-referenced angles, spin targeting). Not done: the driver passes a flag only when it differs from the default, `sqdlab/ucsf_states.run_arguments` fills a record's missing keys from the parser defaults, and UCSF cache keys and file-name tokens are written relative to the defaults. A flip without a frozen table of the old defaults would silently re-read every stored record under the new ones. Needed first: that frozen table for records, keys and tokens, and a snapshot test over stored records.
- **Also kept.** The naive pair-order solver (`global_energy_lowering`, the parser default) next to its secular-equation implementation; the owner wants only the fast one kept (2026-11-17). Stored caches are keyed to the naive one as the default (O-32).
- **Done of the owner's list.** The allocations fitted to the exact FCI state (`--clairvoyant` and the exponential and Boltzmann models) were removed in `ccb4dcf8`; 11 sampled-determinant files of the final study come out byte for byte the same.
- **Tests.** A test leaves with the code it tests. No test was pruned beyond that; the owner suspects the suite is bloated (959 passed, 3 skipped at `ccb4dcf8`).

### O-41 sqdlab cannot rebuild the states of a run whose states were built at admission — FIXED 2026-11-23 (uncommitted)

- **Mechanism.** `sqdlab/ucsf_states.RunStates` rebuilds a run's sampled states from the UCSF cache entry of the run's pool and the angle-rebuild cache. A run with sector admission since `afa5079b` has no pool entry: only the seed is cached, and the later states exist only inside `SectorStatesAtAdmission` during the run. The rebuild raises `StateCacheMiss` (loud, no wrong figure).
- **Consequence.** The state figures (infidelity, |c|² overlap, F_prep by round) cannot be made for the final study; they are switched off there. The energy figures and tables do not use rebuilt states.
- **Fix, if taken up.** Rebuild through `SectorStatesAtAdmission` from the run's exported round states (`round_psi0_*.npz`) and the recorded admissions, or export each admitted state's amplitudes at the run. Not started.
- **Fix (2026-11-23, error-bound session).** `RunStates` takes the seed-only UCSF entry (keyed by the seed seniorities) where it exists, tags the seed states by their sector uids, and builds a `SectorStatesAtAdmission` as main.py does; `round_preparations` grows its pair selection by each round's newly admitted sectors (`grow_pair_selection`, rank order) and reads the build's angles with `cached_states`, so nothing is recomputed and a miss is listed, never replaced. Where both the seed-only and the pool entry exist the seed-only one is taken; a wrong pick shows as a rebuild-cache miss (the fingerprint holds the UCSF key). **Checked** by drawing every run's draws again from the rebuilt states (per-state seeding, `default_rng([seed, round - 1, rank]).multinomial`): every state's recorded `seen_count` in every round comes out in all 12,096 runs of the two 10o grids and the N2 (10e,14o) runs (`sqdlab.error_bound_runs.redraw_mismatches`). The state figures stay off in the final studies' TOMLs until the owner turns them on.
- **Related leads from the 2026-11-18 review (not checked).** `n_candidates` in a round's record now counts the sectors that were scored, not the pool; the seed build's donor tables with a pair window narrower than the CSF window are refused, not handled (`main.validate_arguments`).

### O-42 Review of the admission rewiring: second pass done 2026-11-18, no defect that changes numbers; open items listed — OPEN (engineering)

- **First pass (2026-11-18 night, cut by the session's usage limit).** The residual on the generated determinants (Q H ψ₀, phase, completeness of `pyci.add_hci` at ε = 0, the sums per sector, one Hamiltonian for numerator and denominator) on H4 and H6; 201 of 204 acceptance cells read again from the raw files. One finding, confirmed and fixed (`b26c1d51`): the sector sum counted generated determinants outside the run's orbital window.
- **Second pass (2026-11-18 midday, one reviewer; notes `experiments/final_policy_convergence_2026-11-16/phase_b_review_notes/code_second_pass_2026-11-18.md`).** Scope: the rest of `adaptive_sample` under admission, `open_shell_sectors.py`, `sector_states_at_admission.py`, the driver and sqdlab against `main.py`'s rules. Checked and found correct, by running both sides: the pool path against the no-pool path on H6 for the `residual_norm`, `uniform_sectors`, `en_config` and amplitude-access scorers, spin targeting with spin completion, flat draws, adaptation < 1, several seed seniorities and 2-3 admission batches (scores equal to the last bit); rank, uid, CSF and determinant count of 3,469 sectors against `generate_CASCI_space` (windows not starting at 0 or ending early, seniority lists with gaps); the pair selection of a sector whether selected alone, in a batch or in the full list; on the stored final-study runs, the `residual_norm` first-round score against the admission D_res on 10,780 states (worst relative difference 5.0e-13) and the shared round 1 of the three admission arms.
- **Findings, none changes a number of a stored run:**
  1. *Fermi-distance frame guard depends on the cache (reproduced by the reviewer; fixed 2026-11-18, `fcfb8dc9`).* The check that the orbital energies ascend sat inside `main.compute_pair_selection`, which a cache hit skips, and `--fermi_level_distance_in_any_frame` is not in the cache key. A command without the flag on a non-HF frame was refused on an empty cache, ran on a warm one, and under admission crashed at round 2. Every [2Fe-2S] record of the final study carries the flag; N2's energies ascend. The refusal and the flag were removed on 2026-11-19 by the owner's word: the order runs in any frame.
  2. *The driver's validation is the old one* (`experiments/parameter_sweep_naive_grid_search.py:338-348` against `main.validate_arguments`): it still requires the growth flags for admission and accepts four configurations `main.py` refuses (sector step 2, the default pair order, a pair window wider than the CSF window, a CSF-span threshold). Each fails fast in `main.py`. Five older studies declare admission without a pair order and can no longer be regenerated on main without one (intended by `afa5079b`; nothing warns before launch). Part of O-40.
  3. *The round was refused for too few shots after the admitted states were built* (`adaptive_sample`): the count is known before the build. Cost only. Fixed 2026-11-18 (refused before the build, same message).
  4. *The `residual_norm` scorer does not read the round's residual*: it builds a second PyCI operator over the bag and every unseen determinant of every active state, so H ψ₀ is computed twice per round. Same numbers (5e-13). Two comments said admission and its scorer read the same result, true for exact PT only; corrected 2026-11-18, the second pass over H ψ₀ is still there.
  5. *⟨U|H|U⟩ of every state built at admission is computed and dropped*, and the per-CSF fields of every admitted sector stay in memory for the run (`sector_states_at_admission.py`). Cost only.
  6. *`sqdlab/preparation_states.py:189-191`*: the phase check takes its states from rows with a recorded capture fraction, which a run without a pool never records, so it covers 0 states without saying so. (With O-41: state diagnostics of no-pool runs.)
  7. *Only seed states are checked to list their sector's whole determinant set*; a state built at admission is not, although D_res sums over the whole set. It held in every case run.
- **Not reached.** `sqdlab/sweep.py` beyond planning and cache keys; the builder with `supplement_en_by_mp2`; `uniform_random` in a full run; anything at 14 orbitals (the costs in 3-5 are read from the code, not measured).

### O-43 H ψ₀ on the generated determinants held one operator over the whole bag: 9.7 GB at 14 orbitals and 1e5 shots — FIXED (2026-11-18, `3943c7d7`)

- **Measured.** One run of N2 (10e,14o) 1.50 Å at 1e5 shots, R = 5, sector admission without a pool (`experiments/final_policy_convergence_2026-11-16/cost_14_orbitals_2026-11-18/RESULT.md`): peak memory footprint 9.7 GB with about 64,000 sampled determinants. The stored 14-orbital jobs of the pool path peaked at 2.9-3.0 GB up to 1e8 shots. At 10 orbitals the whole space has 63,504 determinants and a job tree stays below 1.6 GB.
- **Likely holder (not profiled).** `utils_sample_reallocation_optimized.residual_outside_bag` builds `pyci.sparse_op(ham, wfn, nrow=n_bag, ncol=len(wfn))`: every sampled determinant against every single and double excitation of the bag, then copies it into a SciPy matrix and slices the columns outside the bag. Only the product with ψ₀ is used.
- **Consequence.** If the memory grows with the bag, 1e7-1e8 shots at 14 orbitals (150,000-235,000 sampled determinants in the stored runs) would not fit the 24 GB laptop. Not measured.
- **Fix (2026-11-18, `3943c7d7`).** The determinants are generated in one pass as before (PyCI appends them in the iteration order of a hash map, so only one pass keeps their order); the operator is built for `RESIDUAL_ROWS_PER_OPERATOR` = 4,096 bag determinants at a time against the generated determinants and accumulated into r by SciPy's own column loop (`scipy.sparse._sparsetools.csc_matvec`, which adds into the running result), one bag determinant after another: every r_D is bit-identical for any block size. The occupation matrix of the generated determinants is expanded 262,144 at a time. Test: blocks of 1, 3, n − 1, n and n + 5 rows against one operator on H6, compared as bytes. On stored data: bit-identical residuals and sector norms on two 10-orbital subspaces; the 14-orbital cost cell rerun byte-identical in sampled determinants and round history. Kernel peak on that 14-orbital bag: 5.9 GB with one operator, 2.3 GB now, 27 s either way. Not measured: bags above 64,000 determinants (the generated set is bounded by the space, 4.0 million determinants at 14 orbitals).
- **Left.** The round's other holders at 14 orbitals (the dictionary of 2.5 million residuals, the bag's own diagonalization) are unchanged; a whole cell at 1e5 shots peaked at 5.5 GB before the last two reductions.

### O-44 `random_cr_sqd.py`: the environment, `uv.lock` and the recovery iterations done 2026-11-25 (`b6109c4d`, `f73d5104`); the protocol's choices OPEN (2026-11-20)

- **What it is.** The owner's random-CR baseline, committed `4fada148`: uniform random bitstrings over the full Fock space, qiskit-addon-sqd's `recover_configurations`, the lowest root in the product of the distinct alpha and beta strings.
- **Environment.** `qiskit-addon-sqd` is not in `pyproject.toml` and not installed in `.venv`: the script fails at its import. Nothing was installed.
- **Checked.** Iteration 0 only, with the recovery call stubbed out: H4 with every configuration sampled and N2 (10e,10o) at 1e5 shots give the FCI energy (to 1e-10 Ha); a one-determinant space solves. Before the commit its solve was changed to `standard_sqd.py`'s settings (it asked for one root at pyscf's 100 iterations with no convergence check: R-38 and R-52 again).
- **Not checked.** Every iteration that recovers configurations, and with it the occupancy convention the script passes to the package (alpha and beta, orbital 0 first).
- **Left by the owner for later.** The alpha and beta strings are two sets, not pooled into one set for both spins as in the published recipe (the same deviation as the UCJ-SQD baseline, `docs/manuscript_numerics_2026-10-27/numerics_revision_notes.md`).
- **Reading its numbers.** On N2 (10e,10o) the product space is 52,650 of the 63,504 determinants at 1e4 shots and all of them at 1e5, before any recovery: at 10 orbitals the baseline says something only at equal dimension, not at equal shots.
- **Taken up 2026-11-25 (owner: install `qiskit-addon-sqd` into `.venv`; benchmarks against UCJ and random-CR).** Task and notes: `experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/` (`TASK.md`, `NOTES.md`, `verification/`).
  - **Environment, done.** `qiskit-addon-sqd` 0.14.1 installed into `.venv`; the package list changed by that one line (`environment_before.txt`, `environment_after.txt`); `pyproject.toml` lists it. Committed 2026-11-25 as `b6109c4d` (the pin, the script, `test_suite/test_random_cr_sqd.py`).
  - **`uv.lock`, done (`f73d5104`; owner, 2026-11-25: lock what is installed).** The lock had also never recorded `statsmodels` and `scienceplots`, and a plain `uv lock` would have taken statsmodels 0.15.0 where `.venv` holds 0.14.6. `pyproject.toml` now constrains `statsmodels==0.14.6`, `patsy==1.0.2` and `scienceplots==2.2.2` (`[tool.uv] constraint-dependencies`), and the lock gained exactly those three and `qiskit-addon-sqd` 0.14.1: no other package changed, every locked version equals the installed one, `.venv` was not touched.
  - **Recovery iterations, checked.** The convention (package rows beta | alpha, most significant bit first; occupancies (alpha, beta), orbital 0 first) on a pinned-occupancy case that tells the layouts apart; particle numbers after recovery; every iteration variational and FCI with the whole space (H4, H6 against dense diagonalization); N2 rows reproducible, every product-space solve within 5e-10 Ha of PyCI's. Tests: `test_suite/test_random_cr_sqd.py` (13). The script now raises if a recovered configuration has the wrong electron numbers.
  - **Runs.** 336 runs (4 systems, 7 seeds, 10 to 10,000 draws; 5 recovery iterations, carryover off, every argument explicit) and the same with `--pool_alpha_and_beta_strings` (O-47); table `baseline_runs.csv`.
  - **Still the owner's choices, not checked against a reference:** carryover off; five iterations with the last one reported (the package reports its best iteration and stops early); on [2Fe-2S] in the CASSCF frame the appended reference is the aufbau determinant, which is not an RHF determinant there.
  - **Closes when** the owner confirms those choices.

### O-45 One sqdlab test kills the test run outside the main folder — OPEN (engineering, 2026-11-20)

- **Observed.** The suite run in two scratch copies of the repository (`git archive` of `d7f04a80`, and that tree with the commits `23d98212` to `30ac05a0`; the run data linked in) ended with exit code 143 at 84 % and 89 %. With `test_sqdlab_sweep.py::test_a_sigterm_while_the_sweep_waits_after_an_error_still_stops_the_drivers` deselected both ran to the end. In the main folder the test passes.
- **Mechanism (read, not investigated).** The test sends SIGTERM to its own process 1.5 s into a sweep and relies on the sweep's handler still being installed.
- **Consequence.** A check of a commit in a scratch copy has to deselect it; 15 other tests fail there for the missing run data (`test_but_why_lib.py`, `test_sqdlab_report_revisions.py`, `test_sqdlab_sweep.py`, 5 each), the same before and after any change.

### O-46 sqdlab's support of the runs that end by a threshold is uncommitted; one test fails at the commit without it — OPEN (2026-11-22)

- **State.** `main` at `4fada148` holds the loop (`e762068d`) and the sweep driver (`30ac05a0`). Every change under `sqdlab/` for these runs (knobs, file tags, shots used and rounds used as outcomes, `sqdlab/rounds_decided_during_the_run.py`, the factor and decision analysis), its test file and the five study files are in the working tree only (owner, 2026-11-20: "no sqdlab stuff yet, as I think this will change substantially").
- **Consequence.** A clean checkout cannot load or report the 12,533 runs of the new loop, and `test_sector_admission.py::test_round_file_names_carry_the_admission_knobs` fails there: it asks sqdlab's map of file tokens for `rootDres`. In the working tree the suite passed (968 passed, 3 skipped, 2026-11-20 16:10).
- **Since then (2026-11-24, also uncommitted).** The figure keys `allocation_scorers_drawn` and `square_root_unit`, with their checks in
  `sqdlab/config.py`; the bar plots; the configurations figure without its front line. See `docs/solved/2026-11-23_figure_decisions_and_reports.md` §11.
  Tests: 999 passed, 3 skipped.
- **2026-11-25 (owner).** No sqdlab commit yet: a serious refactoring of sqdlab is planned first. Also in the uncommitted work since: `layout.ROUND_FILE`'s `_shotsbtop` (the policy `fixed_shots_to_highest_scored_state_only`, committed `478fb97d`), the UCJ `pool_alpha_and_beta_strings` setting and the random-CR benchmark curves (their scripts committed `b6109c4d`), the δ-stop knob and token `E2le` (the code parked, O-51), the error-bound modules and the setting diagnostics. The failure above is still there at `b6109c4d`, with five `test_sqdlab_sweep.py` tests that fail in a scratch copy (O-45).
- **2026-11-26, after the sqdlab refactor's merge (`b5901a68`): the follow-ups of the review's fixes, done** (uncommitted). `registry.METHOD_OF_SCORER_FILE_TOKEN`
  maps `res_norm` (main.py's new token of `residual_norm`; `layout.parse_round_file` raised `KeyError` on such files). UCJ-SQD rows carry
  `soft_singlet_penalty` (the λ the run used; 0, any spin, where a record predates the field) and the root's ⟨S²⟩ in `S2_before` for
  unrotated runs (`load.py`); `benchmark.UCJ_SOLVE_SETTINGS` lists the solve settings that keep UCJ-SQD runs on separate curves
  (pooled strings, the penalty; a new setting is one more entry), replacing the pooled-only `with_ucj_pooling` and `pooling_pinned`
  (now `with_ucj_solve_settings`, `solve_settings_pinned`); a curve name gains a setting's token only when it is set, so every stored
  name stays. `baseline_states.ucj_sqd_state` solves with `standard_sqd.lowest_root_in_product_of_strings` and the run's λ (its cache key
  carries λ only when it is not 0, so earlier rebuilds stay cached). random-CR reaches sqdlab only through `baseline_runs.csv`:
  `build_baseline_runs_table.py` refuses a random-CR or UCJ-SQD file solved under the penalty in an any-spin arm (the table it builds is
  byte for byte the stored one). Tests: `test_sqdlab_benchmark_curves.py`, `test_sqdlab_baseline_states.py` (λ 0.2, none, no split spins).
  Since 2026-11-27 the penalized runs of O-52 are `baseline_runs.csv`'s rows and every report that draws baselines was regenerated.
- **Closes when** the sqdlab changes are committed, after the verdict work of `docs/handoff_2026-11-22_organize_results_fix_figures_and_final_verdicts.md`.

### O-47 The SQD baselines diagonalize in A × B, not in the published U × U — OPEN (engineering, stretch goal; owner, 2026-11-25)

- **Owner.** "As a stretch goal, I would like to fix the Cartesian product diagonalization that we're currently doing so it actually fits properly IBM's methods."
- **What it is.** `standard_sqd.py --split_spins` (UCJ-SQD) and `random_cr_sqd.py` take the distinct alpha strings A and the distinct beta strings B of the samples and diagonalize in A × B. The published recipe for a closed-shell system (Robledo-Moreno et al. 2025; qiskit-addon-sqd) pools both into one set U and diagonalizes in U × U. A × B is contained in U × U, so the published recipe can only lower a baseline's energy and raises its dimension (`docs/manuscript_numerics_2026-10-27/numerics_revision_notes.md`, the UCJ-SQD paragraph; O-44).
- **Not yet listed.** The other differences from the package's workflow (the subsampling into batches, the spin penalty of its solver): the 2026-11-25 baseline task lists them from the installed source.
- **Plan.** The pooled set first in `random_cr_sqd.py` only, behind an explicit argument that is off unless given (same task, its last step). `standard_sqd.py` is not edited while sweeps run: `main.py` imports it. Its change, the UCJ reruns with it and the report's label for the two product spaces come after, on the owner's word.
- **Test, when taken up.** Old command lines give the same rows; with the argument, the space contains A × B and the energy is not higher on every stored sample set checked.
- **2026-11-25, random-CR side done.** `random_cr_sqd.py --pool_alpha_and_beta_strings` (off unless given; six production commands rerun with the final file reproduce their rows). At iteration 0, where both arms hold the same draws, the pooled energy is at or below the A × B one and the dimension at or above it in 336 of 336 cells. Later iterations are not paired (the occupancies, so the recovered sets, differ): at the last iteration the pooled arm is lower at every N2 shot level and higher on [2Fe-2S] at 30 to 300 draws (200 draws: 1.6e-2 Ha at 36,900 determinants against 4.4e-3 Ha at 14,300), not investigated.
- **The other differences from qiskit-addon-sqd 0.14.1's workflow** (file and function on both sides: the baseline folder's `NOTES.md`, 5a): the package subsamples into batches and keeps the lowest; applies a spin penalty only when asked; solves for one root at pyscf's defaults without a convergence check and takes the energy from the density matrices; returns its best iteration and stops early; has a carryover threshold of 1e-4 by default (ours off); adds reference configurations through its own argument; uses one random stream (ours two); has a cap on the dimension (ours none).
- **2026-11-25, UCJ-SQD side done** (owner: "did you also do the union+cartesian prod diag for UCJ samples? if not, you should, and rerun the figures"). `standard_sqd.py --pool_alpha_and_beta_strings` (off unless given; refused without `--split_spins`): one sorted list U = A | B for both spins, the solve otherwise unchanged (eight roots, 1,000 iterations, the convergence error); `main.py`'s own split-spin solve is not touched. The UCJ driver forwards `--pool-alpha-and-beta-strings true` and writes `pool_alpha_and_beta_strings` in every record; sqdlab declares it as a UCJ knob (true only; an experiment name gains `poolalphaandbetastrings`, no stored name or call changes) and loads it (a record without the field ran A × B), and `UCJ_VARIANT` keys it, so pooled and A × B rows never share a curve. Old command lines give their rows (4 recorded calls rerun: bit-identical, or within 5.2e-9 Ha where the stored rows predate R-52). Run: the 168 cells of the baseline table (four systems, seven seeds, 1e2 to 1e7 shots, three UCJ repetitions, split spins on), with each unpooled partner's samples: 164 solved; in all 164 the dimension is |A ∪ B|² and at least |A|·|B|, and the energy is at most the A × B one + 1e-9 Ha (down to −63.6 mHa); every one with |U|² ≤ 2,500 (112) is the dense lowest root to 2.8e-9 Ha. The 4 others fail the eight-root solve (O-49). Mean error at 1e7 shots, A × B → U × U: 13.18 → 13.15, 15.50 → 15.35, 5.53 → 5.48 mHa (N2 1.10, 1.50, 2.50 Å) and 140 → 113 mHa ([2Fe-2S]), at 1.1 to 1.2 times the dimension. Table: `experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/baseline_runs.csv`, baseline `ucj_sqd_pooled_alpha_and_beta_strings`.
- **2026-11-25, reports.** The two grid reports (`results/{n2,fe2s2}/rounds_and_shots_decided_during_the_run_grid` and their twins) draw the pooled arms of both baselines (`benchmark_curves_drawn`), the A × B arms stay in `benchmark_curves.csv` and the ratio tables; the UCJ-SQD curves start at 1e3 shots (`benchmark_curves_smallest_shots`; owner: the 1e2-shot point removed). The report code keeps pooled and A × B rows apart wherever UCJ rows become a curve (`benchmark.py`, `dimension_comparison.py`, `tables.py`, `figures.py`); a stored csv without the column reads as A × B and no stored curve id changes. At the same dimension, QSENSE's error over the baseline's (median over the exact-PT settings), A × B → pooled: UCJ-SQD 0.125 → 0.106, 0.202 → 0.168, 0.304 → 0.295, 0.0029 → 0.0029; random-CR 0.0134 → 0.0157, 0.0102 → 0.0117, 0.0069 → 0.0063, 0.043 → 0.008 (N2 1.10, 1.50, 2.50 Å, [2Fe-2S]; on [2Fe-2S] the pooled random-CR arm is about five times worse than A × B at the same dimension, not investigated).
- **Committed 2026-11-25** (`b6109c4d`): both scripts' `--pool_alpha_and_beta_strings`, the sweep driver's flag and their tests; sqdlab's reading of the pooled runs is uncommitted (O-46).
- **2026-11-25, the span of the sampled determinants, no product** (owner: "show for UCJ-SQD and random+CR with and without cartesian prod diagonalization"). UCJ-SQD: `standard_sqd.py` without `--split_spins` (its PyCI branch: one Lanczos root, tolerance 1e-8 relative, an error on non-convergence) on the same samples as the split-spin rows, three UCJ repetitions, 1e3 to 1e7 shots, 7 seeds, 4 systems (140 rows, no code change): in all 140 the dimension is the number of distinct sampled determinants and at most |A|·|B| (5 to 12 times smaller at 1e7 shots), the energy is at least the A × B one − 1e-9 Ha, and it is the dense lowest root of the span to 3.3e-13 Ha. Random-CR: `random_cr_sqd.py --diagonalize_in_the_span_of_the_configurations_only` (off unless given; refused with `--pool_alpha_and_beta_strings` and with a carryover; old command lines give their rows, 8 checked): each iteration is solved in the span of its configurations, as `standard_sqd.py`'s non-split branch solves, and the next recovery reads that ground state's occupancies; 100 to 100,000 draws, 7 seeds, 4 systems (280 runs); at iteration 0, on the same draws, the dimension is at most and the energy at least the A × B arm's in 196 of 196 cells. At 1e5 draws the span holds about 38,000 of the 63,504 determinants (error 2.9e-4, 5.0e-3, 1.8e-3, 1.4e-3 Ha at N2 1.10, 1.50, 2.50 Å and [2Fe-2S]). Table: the same `baseline_runs.csv`, baselines `ucj_sqd_sampled_determinants_only` and `random_cr_sampled_determinants_only`.
- **Open.** `baseline_states.ucj_sqd_state` does not rebuild a pooled UCJ-SQD state (such runs are listed as issues and skipped; it matters only for the state analyses, off in these studies); the benchmark-family UCJ captions name split spins but not the pooling; `inventory.py` and the other callers of the UCJ loader not reviewed for the column; `main.py`'s split-spin solve; and which of the other differences the owner wants removed.

### O-48 Stored UCJ-SQD rows at N2 (10e,10o) 2.50 Å sit above the lowest root of their own space — OPEN (2026-11-25)

- **Observed.** Rerunning the stored split-spin UCJ calls of `experiments/N2_sweep_important_reruns/n2_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none` on today's code gives the same sampled spaces in every row; the energies agree within 5e-9 Ha at 1.10 and 1.50 Å and bit for bit on [2Fe-2S], but at 2.50 Å the stored rows (2026-10-20, solved for one root, before R-52's eight) lie above the eight-root result by up to 3.7 mHa (two UCJ repetitions) and 13 µHa in the three-repetition curve (`experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/ucj_reproduction_check/`).
- **Consequence.** R-52's statement that a one-root solve that converged gives the same lowest root does not hold for these rows. The drawn UCJ-SQD curve (three repetitions) moves by 13 µHa against errors of 5.5 mHa and more; the two-repetition rows of `ucj_variants.csv` are up to 3.7 mHa too high.
- **Fix, if taken up.** Rerun the stored N2 2.50 Å UCJ rows with the current solve into a folder of their own and point the studies at it; R-52's sentence corrected.

### O-49 `standard_sqd.py`'s eight-root split-spin solve fails on a 4 × 4 space — FIXED (2026-11-26, uncommitted; R-57)

- **Observed.** N2 (10e,10o) 1.10 Å, 1e3 shots, one UCJ repetition, replicates 2, 3, 6 and 7: the product space has 16 determinants and the eight-root Davidson does not converge; the call exits 1 (4 of 36 calls of the 2026-11-25 baseline extension). No row of the declared A × B curve (three repetitions) is affected.
- **Also in the pooled curve (2026-11-25).** With `--pool_alpha_and_beta_strings`, N2 1.10 Å at 1e2 shots and three repetitions has a four-string U (16 determinants) in replicates 1, 2, 4 and 6, and the same failure: that point of the pooled UCJ-SQD curve has 3 seeds instead of 7. On that space the dense lowest root is −109.0155608651 Ha, and a solve for 1 or 4 roots converges to it; with 8 roots pyscf reports a spurious lowest value of −138.68 Ha, 29.7 Ha too low, which only the convergence error keeps out of the table.
- **Fix, if taken up.** A dense diagonalization below some dimension, or the number of roots capped well under the dimension; a test on a 4 × 4 space.
- **Fixed 2026-11-26 (R-57).** When the eight-root Davidson does not converge on at most `DENSE_SOLVE_MAX_DIMENSION` = 400 determinants,
  `lowest_root_in_product_of_strings` solves densely; a penalized solve that small is always dense. Test:
  `test_where_the_eight_root_davidson_fails_on_a_4_x_4_space_the_solve_is_the_dense_root` (N2 1.10 Å, U = {61, 91, 395, 539}).

### O-50 No report mode recomputes one analysis's tables without the whole report — OPEN (engineering, stretch goal; 2026-11-25)

- **Observed.** `python -m sqdlab.report --only figures_and_tables` redraws from a report's stored csv files (about 80 s for the N2 grid report) and refuses when an input is newer than those files (`report.why_not_redrawn`). A change that touches a table and not the runs (a new baseline table, a new study key that selects runs for a diagnostic, a new column) therefore needs the full report: about 10 minutes for the N2 grid report (17,920 runs), of which about 8 pass before the first figure, although the run tables it rebuilds are unchanged.
- **Owner, 2026-11-25:** "don't we have a fast rebuild reports from cache mode for this?"
- **If taken up.** A mode that reads the stored run and round tables, recomputes only the analyses whose inputs or keys changed (the benchmark curves and ratios, the setting diagnostics), rewrites their csv files and redraws; with the same refusal when a run record is newer than the stored run tables. Test: its output equals the full report's, file by file.

### O-51 Stop on the estimated error (δ): parked on its branch, not on `main` — OPEN (future direction, not current development; owner, 2026-11-25)

- **Owner, 2026-11-25.** "Let's mark 'Stop on the estimated error (δ)' as a promising future direction, but not for current development."
- **What it is.** `--rounds_policy_estimated_error_threshold` δ (Ha; with `until_energy_lowering_below_threshold`, the exact PT allocation scorer without amplitude access and sector admission): in every round r ≥ 2 the run computes the second-order energy of the last ψ0 over every determinant outside the bag, its own estimate of its error; at or below δ the round is not sampled and the run ends with the last round's state; the energy-lowering stop stays the second stop. Plan: `docs/unsolved/extensions_and_future_plans/plan_2026-11-24_stop_on_the_estimated_error_and_second_order_corrected_energy.md`.
- **Where it is.** Commit `e2a081ec` on branch `estimated-error-stop-and-second-order-energy` (worktree `../seniority-sqd-estimated-error-stop`, based on `4fada148`): the code in `main.py`, `adaptive_round_policies.py`, `utils_sample_reallocation_optimized.py` and the sweep driver, `test_suite/test_estimated_error_stop.py`, the plan, `studies/{n2,fe2s2}_10o_stop_on_the_estimated_error.toml`. Taken out of `main`'s working tree on 2026-11-25. sqdlab's reading of these runs (the knob, the token `E2le`, the δ labels, round-tables cache version 2) stays in `main`'s uncommitted sqdlab work (O-46). A merge meets `478fb97d` (`fixed_shots_to_highest_scored_state_only`) in `adaptive_round_policies.py` and the two help texts of `--shots_per_round_policy`.
- **Why promising (replicate 1 of arm B, one seed, no verdict;** `experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/estimated_error_stop_2026-11-24/arm_b_stop_on_the_estimated_error/README.md`**).** The estimate over the true error before rotation, at the end: N2 0.90-1.09, [2Fe-2S] 0.68-0.82 (the sectors left out hold the error); in the run it equals the full-space second-order energy to 6e-11 Ha. At δ = 1.6 mHa, 39 of 48 runs end with the error after rotation at most δ (every miss at b = 1e2). The smallest dimension at 1.6 mHa shows no consistent gain over the energy-lowering stop: N2 1.10 Å 753 against 1,028, 1.50 Å 1,975 against 1,851, 2.50 Å 2,039 against 2,077, [2Fe-2S] 2,732 both. Every arm B run replays arm A's run of the same seed (144 of 144).
- **Reopen with.** Replicates 2-7 of arm B (864 runs, about 44 min); the [2Fe-2S] underestimate (0.68-0.82) understood before δ is trusted as a stop there; the merge onto `main` and sqdlab's part with the sqdlab refactoring.

### O-52 The SQD baselines reported the lowest root of any spin; now solved under the published soft singlet constraint — OPEN (2026-11-26)

- **Found.** Review of `9d528466..b85dbbc7` (2026-11-25, chemistry reviewer, checked by the coordinator). `standard_sqd.py --split_spins`
  and `random_cr_sqd.py` take the lowest of eight roots whatever its spin, and the pooled option called itself "the published closed-shell
  recipe". The paper (Robledo-Moreno et al. 2025, p. 10, "Conservation of spin") says U × U "facilitates total spin conservation ... but
  does not enforce it" and adds a soft constraint, [H + λ(S² − s(s+1))²], λ = 0.2 (Eq. 12). A product of strings is not closed under S².
- **Numbers.** The pooled UCJ-SQD root of N2 (10e,10o) 2.50 Å, replicate 1 (stored energies reproduced to 1e-10 Ha): ⟨S²⟩ = 2.78 at 1e5 and
  1e7 shots, 1.63 at 1e2. With the penalty (λ = 0.2) in the same space the error at 1e7 shots is 50.9 mHa instead of 5.75 mHa (the reviewer's
  PySCF `fix_spin_`, linear form). Stored random-CR rows with ⟨S²⟩ > 0.1: 814 of 2,016 (A × B), 653 of 2,016 (pooled); [2Fe-2S] median 4.0.
  QSENSE runs are singlet-targeted, so the baselines' errors are not singlet errors; the comparison understates QSENSE's advantage.
- **Done 2026-11-26 (owner chose the paper's soft penalty for the baselines; main.py keeps its exact singlet).** One split-spin solve,
  `standard_sqd.lowest_root_in_product_of_strings` (main.py `--split_spins`, `standard_sqd.py`, `standard_skqd.py`, `random_cr_sqd.py`;
  old command lines give the same rows, checked old against new on H4 and N2), with `--soft_singlet_penalty λ` in `standard_sqd.py`
  (with `--split_spins` only), `random_cr_sqd.py` (refused with the span option) and the UCJ driver (`--soft-singlet-penalty`; every
  record writes the λ the run used and `S2`, ⟨S²⟩ of the root, from `standard_sqd.py`'s new `[SPIN]` line). On by default since
  2026-11-26 (owner, the same day): λ = 0.2 (`standard_sqd.DEFAULT_SOFT_SINGLET_PENALTY`) in both scripts' command lines and in
  `run_random_configuration_recovery`; `none` or 0 gives the any-spin root of every stored run, so a stored command line reproduces its
  rows only with `--soft_singlet_penalty none`; since the evening of 2026-11-26 the span of the sampled determinants takes it too
  (random-CR's span option, `standard_sqd.py` without `--split_spins`; owner: "soft penalty, record when result is spin contaminated"),
  S² restricted to the determinants (`lowest_root_in_the_span_of_determinants`). New random-CR rows have the `soft_singlet_penalty` column, so `append_rows` refuses to add them
  to a stored CSV. The penalty is the
  paper's equation, λ(S²)² for a singlet, with S² acting inside the product space, (P S² P)² as in PySCF's `fix_spin` above the lowest
  spin, not P S⁴ P: the paper does not say which, and on the pooled N2 2.50 Å strings of the tests P S⁴ P gives an ⟨H⟩ 0.85 mHa higher
  (recheck, 2026-11-26). Other spins are penalized, not excluded (a triplet costs 4λ): random 12 × 12 strings of N2 2.50 Å keep
  ⟨S²⟩ = 1.0 at λ = 0.2, random-CR runs stay at most 0.075; check `S2`. The energy reported is ⟨H⟩ of the root. qiskit-addon-sqd 0.14.1 calls PySCF's `fix_spin_`
  instead, which for ss = 0 adds shift·S² (linear) with shift 0.1. N2 2.50 Å, pooled 1e5 shots: ⟨S²⟩ 2.78 → 0.0016 (λ = 0.2), ⟨H⟩ 50 mHa
  higher. Tests: `test_ucj_string_order_and_split_spin.py` (dense H + λ(S²)² in the same space; in a space closed under S² the soft
  penalty gives main.py's exact singlet), `test_random_cr_sqd.py`.
- **Runs, 2026-11-26** (owner: "rerun all the UCJ-SQD benchmarks"; `experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/ucj_sqd_soft_singlet_penalty_2026-11-26/`):
  A × B and U × U, λ = 0.2, the 336 cells of the baseline table on the stored seeds; split spins off not rerun (no penalty there). All
  solved (the four O-49 cells too), same spaces as the stored rows, ⟨S²⟩ ≤ 0.043. Mean error at 1e7 shots, any spin → penalized:
  N2 1.10 Å 13.2 → 13.8, 1.50 Å 15.5 → 17.3, 2.50 Å 5.5 → 55.6 mHa, [2Fe-2S] 139.5 → 183.1 (A × B), 112.6 → 174.4 mHa (U × U).
  A penalty-aware Davidson preconditioner (`SelectedCIWithSoftSingletPenalty.make_hdiag`, λ k²/2) was needed: without it the largest
  [2Fe-2S] space did not converge in 1,000 iterations.
- **One penalized solve, 2026-11-26 evening.** The first penalized random-CR arm stalled: 8 of 232 runs failed ([2Fe-2S] at 500 draws in
  7 of 7 seeds, and a 16-determinant space), a 195 × 201 space not converged after 1,000 iterations even with the exact diagonal of
  (P S² P)² in the preconditioner (3,000 iterations: 258 s). `standard_sqd.lowest_root_with_soft_singlet_penalty` now solves both
  spaces: dense up to 400 determinants, else Davidson (eight roots) preconditioned exactly in S² inside each spatial configuration
  (P S² P is block-diagonal there; the block's mean H diagonal): that space in 4 s, ⟨H⟩ = −116.320662 Ha, ⟨S²⟩ = 0.110. The PySCF
  subclass and the span's ARPACK solve are gone. Checks: dense oracles past the cutoff (576 product determinants: ⟨H⟩ within 1e-7 Ha;
  900 span determinants: 1e-9 Ha); 17 stored penalized UCJ-SQD cells (U × U [2Fe-2S] to 1e7 shots, A × B N2 2.50 Å, the span on
  [2Fe-2S]) recomputed with the same dimension, ⟨H⟩ within 6e-8 Ha and ⟨S²⟩ within 1e-6, so those runs stand; any-spin command lines
  still give the rows of `b85dbbc7` (`standard_sqd.py` split, pooled, span: byte for byte; random-CR, three options: every column but
  the wall time). Tests: `test_the_penalized_davidson_above_the_dense_cutoff_matches_a_dense_solve`,
  `test_the_penalized_solve_converges_where_h_s_diagonal_alone_stalled` (that space, `test_suite/data/fe2s2_spin_mixed_product_space_195x201.json`).
- **UCJ-SQD replays, 2026-11-26** (`experiments/singlet_baselines_2026-11-26/replay_ucj_experiments_with_the_soft_singlet_penalty.py`):
  the stored UCJ experiments the current studies draw (N2 10o important reruns, split; [2Fe-2S] 10o end-to-end; N2 14o sector growth,
  split and not; the 10o span sweeps of N2 and [2Fe-2S]), token for token plus `--soft-singlet-penalty 0.2`, into
  `<stored name>_softsingletpenalty0.2/`: 78 of 78 calls exited 0, ⟨S²⟩ ≤ 0.034. The studies point at them. The N2 (10e,14o) 1e8 cells,
  stitched into the any-spin record outside its manifest (2026-10-26), were missing from the replay; replayed and stitched the same way
  on 2026-11-27 (45 of 45 cells: same samples as their any-spin partners, ⟨S²⟩ ≤ 0.0051).
- **Random-CR, three arms under the penalty** (2026-11-26, on the one penalized solve):
  `experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/soft_singlet_penalty_0.2/{random_cr,
  random_cr_pooled_alpha_and_beta_strings, random_cr_sampled_determinants_only}` (`launch_the_three_arms.sh`; the any-spin arms' seeds
  and shot levels; each manifest record hashes `standard_sqd.py`). The first, stalled arm (`random_cr_soft_singlet_penalty/`)
  was deleted on 2026-11-27 (owner). 952 of 952 runs exited 0 (4.3 h of compute). At the last iteration ⟨S²⟩ ≤ 0.1 in 299 of 336 (A × B),
  333 of 336 (U × U) and 251 of 280 (span) runs. The singlet costs most on [2Fe-2S], where a random subset of the determinants cannot
  hold a singlet of its open shells (A × B at 300 draws: 4.8 → 212 mHa; the span at 1e5: 1.4 → 176 mHa; at iteration 0, on the same
  draws, the singlet lies 395-480 mHa above FCI against 206-267 mHa for any spin); at N2 1.10 Å −1.6 to +3.4 mHa (after iteration 0
  the arms recover different sets, so a singlet mean can come out lower). That folder's README.
- **Baseline table, 2026-11-27.** `baseline_runs.csv` rebuilt from the penalized runs only (6,188 rows, λ = 0.2 in every row, every
  error ≥ 0; the pooled UCJ-SQD arm now has all 168 cells); its read-out lists the largest ⟨S²⟩ and the seeds above 0.1 per point.
  The any-spin table is kept in the session's scratchpad only.
- **Studies, 2026-11-27.** `fe2s2_important_reruns.toml` chose its UCJ-SQD curve by the any-spin experiment's name (`[benchmark.ucj]
  source`), so its first regenerated report had no UCJ-SQD curve; the source now names the replay. `fe2s2_10o_end_to_end.toml`
  declared its UCJ-SQD experiment by driver knobs (sqdlab has no penalty knob), so it still drew the any-spin runs; it now reads the
  replay as a `dir` entry, with `[benchmark.ucj] include_legacy = true` (sqdlab counts a `dir` experiment, `generate = false`, as legacy;
  without it the curve vanished and the report failed, O-54). Every current study draws penalized UCJ-SQD runs; the ad hoc generator
  studies of the baseline folder keep their any-spin declarations. `test_ucj_input_basis.py` checks a stored UCJ curve by the calls its
  sweep manifest records (N2's is now the replay).
- **Done 2026-11-27.** Every report that draws baselines regenerated (14 studies, with their caption twins and unrotated copies): every
  UCJ-SQD curve and baseline table at λ = 0.2, the box of fixed conditions names the penalty, the largest ⟨S²⟩ and the spin-contaminated
  seed-points. The any-spin baseline runs no archive reads deleted (owner): the baseline folder's README lists them. Kept: the any-spin
  UCJ-SQD that archived studies, the LUCJ study and O-48 read. HCI stays any spin (owner, 2026-11-26).
- **Open.** sqdlab has no UCJ knob for the penalty: a UCJ run `sqdlab.sweep` launches gets the driver's default (λ = 0.2) under an any-spin
  name, and `UCJ_SOLVE_SETTINGS` keys it apart only once loaded. Studies read penalized UCJ-SQD runs as `dir` entries
  (`include_legacy = true` where the curve has no `source`).

---

### O-53 Three tests read stored 14-orbital π/4 runs whose UCSF cache entries moved to quarantine — OPEN (2026-11-26)

- **Found.** After the cache cleanup of 2026-11-26 (owner: delete v1, pre-cap, π/6 and π/3 entries, move the π/4 ones; `experiments/ucsf_cache_cleanup_2026-11-26/`),
  `test_sqdlab_preparation_states.py::test_the_rebuilt_states_of_a_real_run_pass_the_phase_check`,
  `::test_without_the_export_only_the_states_admitted_after_round_1_are_lost` and
  `test_sqdlab_subspace_states.py::test_rebuilt_states_of_a_real_run_give_its_new_determinants` fail with `StateCacheMiss: no UCSF cache entry
  ucsf__n2_2_50_ccpvdz_14o10e_FCIDUMP__csf0-13__ucsf0-13__senmax8__...__csfspan1e-12__41a6e1c4 in experiments/N2_14o_sweep_psi0_referenced_angles/ucsf_cache`.
  They read a stored run of 2026-10 that used the default π/4 cap.
- **Options.** Restore that experiment's three entries (`restore.py` restores all 184; a copy of the three back to their old paths restores only these),
  or point the tests at a π/5 run and its cache. Not done: the owner decides. The tests are not weakened to pass.
- **Also failing, not from this:** `test_sqdlab_registry.py::test_registry_flags_and_methods_exist_in_the_driver_and_main`
  (`--rounds-policy-estimated-error-threshold` is in the registry, not in `main.py`: the other session's removal of the estimated-error stop, O-51).

### O-54 The by-round baseline figures fail when a study has baseline-state analyses and no UCJ-SQD curve — OPEN (2026-11-27)

- **Observed.** `figures_subspace_states_and_round_scores.draw_baselines` selects `ucj[ucj.shots == shots]`; when no UCJ-SQD state was
  rebuilt (`csv/baseline_state_fidelity.csv` holds HCI rows only), the frame has no `shots` column and the report stops with
  `AttributeError: 'DataFrame' object has no attribute 'shots'` after removing the earlier report's outputs.
- **Hit.** `studies/fe2s2_10o_end_to_end.toml`, 2026-11-27, while its UCJ-SQD curve was empty (`include_legacy = false` with a `dir` UCJ
  experiment; O-52). Not fixed here: sqdlab's figure modules were being edited by another session.
- **Fix, if taken up.** An empty selection when the column is missing; a test with HCI-only baseline states.

### O-55 Pathway 1's seed angles built two lists of every sector, one dense — FIXED (2026-12-03, uncommitted)

- **Found.** Under `--sector_admission_scorer`, `main.UCSFs_from_pair_amplitudes` computed the seed's angles through the fixed-reference path
  (`per_csf_thetas.compute_per_csf_thetas` with `psi_ref` from `en_csf_reference_state`), which sat on two lists of every sector:
  1. *The dense reference.* At Ω_max `build_seniority_reference_state` builds H densely over every CSF of that seniority and diagonalizes it:
     [2Fe-2S] (10e,10o) 1 pattern × 42 couplings; (22e,16o) 8,008 × 42 = 336,336 CSFs, about 900 GB.
  2. *The donor lists.* `build_donor_theta_table` generates the canonical CSF of every sector at the donor seniorities (for an Ω_max = 10 reference at
     (22e,16o): seniority 6, 8,008 sectors, and seniority 8, 12,870 sectors) and couples each to `psi_ref`.
- **Neither was read.** A seed at Ω_max has no doubly occupied active orbital (nelact ≤ nactorb) or no empty one (nelact > nactorb), so no selected pair:
  every stored admission [2Fe-2S] run logs `[THETA] direct=0 donor=0 pool=0 discarded=0 ref_sen=10 ref_ndets=252`. Where the seed does have pairs (N2, seed
  `"0"`: one CSF) every row is direct (`direct=25 donor=0` at 10o, `direct=45 donor=0` at 14o): the donor lists were built and never read. Donors do matter
  in pathway 2 (fixed sectors: `donor=13,149` to `16,240`), which is unchanged.
- **Fix** (plan `docs/solved/plan_2026-12-03_seed_angles_only_when_a_pair_exists_and_a_seed_given_as_a_reference_state.md`, §2).
  - `main.seed_selection_and_reference`: the seed's pair selection first (the pair orders admission accepts read the sector alone); `psi_ref` only when some
    seed CSF has a selected pair. `UCSFs_from_pair_amplitudes` with `psi_ref=None` and no pair anywhere returns the states with empty angle lists
    (`per_csf_thetas.theta_summary_without_a_reference`; `[THETA] … ref=not_built_no_seed_pair`).
  - `compute_per_csf_thetas(donors_from_these_csfs=True)` also takes a CSF `psi_ref` and no residual: the donors are the direct rows of the seed states
    themselves, `psi_ref`'s own rows seeded as before and never read through c1; `build_donor_theta_table` is not called (`donors=seed_states` in the line).
  - `main.refuse_a_cached_seed_built_with_donors`: an admission run that reads a UCSF cache entry whose summary holds donor angles refuses, naming it. The
    cache key is unchanged (O-8 applies: the entries are not invalidated, so the guard is the only protection).
  - The sweep driver's `[THETA]` parser reads the three line forms. `--theta_ref_seniority`'s help and `build_seniority_reference_state`'s docstring say it
    (the docstring said "exactly one ACTIVE occupation pattern" at Ω_max: true only for nelact = nactorb; 10e in 14o has C(14,10) = 1,001 patterns).
- **Cache scan before the change.** 460 UCSF cache entries with a theta summary under `experiments/` (one-CSF seed entries: 78, all `donor=0`; 382 entries of
  114 or more CSFs, all fixed-sector runs, `donor>0`). No seed-sized entry has `donor>0`, so the two donor rules give the same angles for every stored key.
- **Checks** (2026-12-03; the stored cells are the replicate-1 headline cells of the ε₁ = 1e-12 grid: exact PT, ε₂ = 1e-3 Ha, b = 1e3 [2Fe-2S], 1e4 N2):
  - *A1, [2Fe-2S] (10e,10o), replicate 1* (driver command of the stored record restricted to the headline cell, empty cache, scratch folders): seed UCSF
    entry bit-identical; the sampled-determinant file, round history, ψ₀ per round, shot allocation, state table and scorer diagnostics byte-identical; the
    final-state arrays (determinants, coefficients and energy before and after the orbital rotation, −116.51708528722125 Ha) identical. Only the `[THETA]`
    line, the cached summary, the timing columns of the round summary and its `rebuild_cache` flag (`miss` on an empty cache, `hit` in the stored run) differ.
  - *A2, N2 (10e,10o), 1.10, 1.50 and 2.50 Å, replicate 1 (b = 1e4)*: same as A1 for all three (final energies −109.04809209210006, −108.9229055629205,
    −108.75648739937486 Ha). *N2 (10e,14o) window 0-13*: the seed UCSF entry (45 direct rows, `donor=0`) bit-identical to the stored one at 1.10, 1.50 and
    2.50 Å (`experiments/seed_stage_checks_2026-12-03/`).
  - *A3, (22e,16o) CASSCF, `initial_sectors "10"`, `theta_ref "10"`*: the seed stage runs to its 8,008 UCSFs and 2,018,016 determinants in 1,491 s wall on one
    process at a peak of 2.55 GB, with no reference, no donor list and no angle code (0 selected pairs: 1,479 s are the per-CSF pair screen of
    `pairs_with_pair_excited_csfs`, which builds a pair-excitation space for each of the 8,008 CSFs and every pool pair and keeps none). Stopped before round 1.
  - *A4*: `test_suite/test_seed_angles_under_sector_admission.py` (7 tests; H6 without and with a seed pair, order independence, the cache guard, the three
    `[THETA]` forms, `main.py` on H4 with a seed of each kind and with an entry holding donor angles). One existing test changed: `test_psi0_referenced_angles.py::
    test_donors_from_the_candidates_are_their_direct_rows_in_two_passes` asserted that a CSF `psi_ref` with `donors_from_these_csfs` raises; that is now the
    seed's case, and it asserts that neither or both of a residual and a CSF `psi_ref` raise.
  - *A5*: the suite before the change: 14 failed, 1,113 passed; after: 14 failed (the same ones: 12 in `test_but_why_lib.py`, O-53; `test_sqdlab_registry.py::
    test_registry_flags_and_methods_exist_in_the_driver_and_main`, O-51; `test_sqdlab_rounds_decided_during_the_run.py::test_a_design_joins_the_run_folders_of_its_scorers_and_a_factor_may_have_one_level`),
    1,120 passed (the seven new). `test_sqdlab_sweep.py::test_a_sigterm_while_the_sweep_waits_after_an_error_still_stops_the_drivers` deselected (O-45).
- **Not changed.** Pathway 2 (dense reference and donor lists: the owner allows a CSF-basis diagonalization at the start there). A seed with pairs still builds
  its reference (N2 14o, theta_ref `"0"`: a one-CSF sector), and the seed stage at N2 (10e,14o) still takes about 11 minutes per geometry (661-697 s,
  pair selection and reference together; not timed on the code before the fix). The pair screen over every seed CSF (8,008 at (22e,16o), 25 minutes) is not removed.
  (2026-12-06: both are now bit-identical and fast, 18 s at N2 (10e,14o) 1.10 Å and 53 s at (22e,16o) seed "10"; O-60.)

### O-56 A seed given as a reference state instead of a sector — FIXED (2026-12-06, uncommitted; option (a), the explicit string)

- **Idea.** Today the seed is a whole sector (`--initial_sectors`): every determinant of one open-shell pattern's seniority class, 252 at [2Fe-2S] (10e,10o), about
  2.0M at (22e,16o) (8,008 patterns). B would let the run start from one reference state (a determinant or a few) with `--sector_admission_scorer`, and let
  spin completion (`--enrich_between_rounds`, `utilcsf.check_and_enrich_ucsf`) fill its spatial configuration. "One CSF sector" means one spatial configuration (D2,
  decided): open shells and doubly occupied orbitals fixed, any spin coupling.
- **Design to start from:** plan §3 (`docs/solved/plan_2026-12-03_seed_angles_only_when_a_pair_exists_and_a_seed_given_as_a_reference_state.md`).
  `--seed_reference_determinant STRING` (one character per spatial orbital: `2`, `a`, `b`, `0`; e.g. N2 HF `2222200000`, [2Fe-2S] AF `aaaaabbbbb`) or
  `--seed_reference_state_file PATH`; D1 (which one) open, the recommendation is the explicit string. Required with admission; refused with `--initial_sectors` and
  `--theta_ref_*`. The reference is the "CSF" given to `compute_pair_selection`; with a pair, angles use it as `psi_ref` and the seed's donors only (O-55's rule).
  Records: a cache key field, a file token, a `[SEED]` stderr line, driver and sqdlab knobs, `ucsf_states.RunStates` support. Checks: N2 10o `2222200000`
  reproduces the stored `initial_sectors "0"` cells byte for byte; [2Fe-2S] `aaaaabbbbb` reproduces the stored `"10"` energies and admitted sectors; (22e,16o) round 1 starts
  from 252 determinants instead of about 2.0M (the roughly 98 GB operator at chemical accuracy remains).
- **Fix (2026-12-06, review `docs/solved/review_2026-12-04_dense_diagonalizations_over_exponential_spaces.md` D2 and Appendix 8, which absorbed the overnight plan; owner's
  request a).** `--seed_reference_determinant STRING` (`seed_reference_determinant.py`; `main.py` `resolve_the_seed_reference_determinant`,
  `seed_sector_seniorities`, `seed_selection_and_reference(seed_determinant=…)`; docs/20 §3.3). The state file was not built (D1 of the
  12-03 plan decided for the string). Changes from the design above, by the owner (2026-12-06): **the configuration wins**:
  `--initial_sectors`, `--theta_ref_seniority` and `--theta_ref_hf` given with it are ignored with one stderr warning each, not refused;
  **it is the angle reference**: with a selected pair, psi_ref is the determinant, E_ref = ⟨ref|H|ref⟩, seed donors only, and no Ω_max
  reference is built (O-57). Records: CSF/UCSF key field `seed_reference` (and token `__seeddet<string>`, both only when given), export token
  `_seeddet<string>`, `[SEED]` stderr line (driver record `seed_info`), driver knob `--seed-reference-determinant`, sqdlab knob
  `seed_reference_determinant` (round-file group `seeddet`), `sqdlab.ucsf_states.RunStates`, and `setting_diagnostics` accepts a seed state
  smaller than its sector.
- **Checks (2026-12-06; outputs, commands and comparisons in
  `experiments/seed_configuration_and_review_fixes_2026-12-06/phase1_seed_configuration/`, notes in `../notes_overnight_2026-12-06.md`).**
  - *Old command line* (N2 (10e,10o) 2.50 Å headline cell, replicate 1, exact PT, ε₁ 1e-12, b 1e4, D_res 1e-6): every sample and
    post-processing file, the CSF and UCSF cache entries (same keys) and the ψ₀-referenced rebuilds byte-identical to the review's baseline
    run, timings aside; energy −108.75647749504711 Ha.
  - *N2, `2222200000` in place of `--initial_sectors 0`* (the stored `--theta_ref_seniority 0` ignored with its warning): the sampled
    determinants, round history, round ψ₀, scorer diagnostics, shot allocation, UCSF states (stored record and baseline), the round summary
    but its timings, the final state before and after the rotation, the UCSF arrays and the rebuilds byte-identical; energy
    −108.75647749504711 Ha. Only the key fields `seed_reference` and `theta_ref_seniority` (None) and the file token differ.
  - *[2Fe-2S] (10e,10o), b 1e3, `aaaaabbbbb` in place of `"10"`*: final energy −116.51708201899827 Ha (= stored, bit for bit), final state and
    rotated FCIDUMP byte-identical, shot allocation byte-identical; the same 14 rounds, 86,039 shots, 148 admitted sectors in the same rounds,
    the same active states and shots and the same bag (as a set) in every round. Round 1 draws 1 determinant + 251 spin partners (stored: 225 +
    27), so the bag order differs and the iterative round solves (tol 1e-8) give ψ₀ within 7.5e-8 (round 1) and 4e-9 (later) per coefficient,
    round energies within 1e-13 Ha, admission and allocation scores equal to 9-10 significant digits; no decision moved.
  - *(22e,16o) CASSCF, `aaaaa222222bbbbb`*: seed stage 0.01 s (no pair, no reference); round 1: 1,000 shots, 1 determinant + 251 spin
    partners = 252 determinants; 1.2 s wall and 0.24 GB to that point (stopped before round 1's solve). With seed "10": 8,008 states,
    2,018,016 determinants, 1,491-1,532 s (O-55, A3). The export names pass 255 bytes by one with the FCIDUMP's own name (R-54 refuses the
    run before any work); the check read a byte-for-byte copy under a shorter name.
  - *Tests*: `test_suite/test_seed_reference_determinant.py` (19 tests: parsing errors, the seed state and reference of the HF string
    against the sector seed bit for bit, the conflict warnings, the D1 warning, the stored cell's keys and export names unchanged, main.py on
    H4 byte for byte, the driver knob and record, sqdlab's token and seed-state check).
  - *On the final code* (phase 4, fresh caches; `../phase4_final_replication/`): N2 `2222200000` again ALL IDENTICAL to the stored record,
    to phase 1's run and to the old command line (`item7_n2_compare_with_{the_stored_record,phase1_check1_rerun,item1_old_command_line}.txt`);
    [2Fe-2S] `aaaaabbbbb` identical to phase 1's run, with the same decision-level comparison text (`item7_fe2s2_*.txt`); (22e,16o)
    `aaaaa222222bbbbb` 252 determinants in round 1, 1.2 s, 0.24 GB (`item6_fe2s2_22e16o_seed_determinant_round1/`).
- **The export token is the seed's name since phase 5** (owner, 2026-12-06): `_<name>` from `--seed_reference_name`, not
  `_seeddet<string>`; the cache keys keep the determinant. See O-63.

### O-57 The dense Ω_max angle reference is reachable under sector admission through an omitted reference — PARTLY FIXED (2026-12-06, uncommitted)

- **Found** (review `docs/solved/review_2026-12-04_dense_diagonalizations_over_exponential_spaces.md`, D1, Appendix E). With
  `--sector_admission_scorer` and no `--theta_ref_seniority` / `--theta_ref_hf`, `main.py` resolves the angle reference to Ω_max, and
  `seed_selection_and_reference` diagonalizes H over every CSF of seniority Ω_max as soon as a seed CSF has a selected pair: N2 (10e,14o)
  seed "0" would need 42,042 CSFs (14.1 GB dense), (22e,16o) any paired seed with reference 10 336,336 CSFs (905 GB); reproduced on H2O (8e,6o)
  (30 CSFs, all 8 seed angles then discarded). `validate_arguments` accepts the command line. No stored run took the path: the N2 studies pass
  `theta_ref "0"`, the [2Fe-2S] seed "10" has no pair.
- **What the seed determinant fixes (O-56).** With `--seed_reference_determinant` the angle reference is the determinant itself (E_ref =
  ⟨ref|H|ref⟩); no Ω_max reference is built on that path, whatever `--theta_ref_*` says (they are ignored with a warning).
- **What stays.** Without the option the behaviour is unchanged, so old command lines replicate: the reference still resolves to Ω_max when
  omitted, and an explicit Ω_max reference with a paired seed still builds it. `main.py` now prints one stderr warning on the omitted path
  (`seed_reference_determinant.omega_max_reference_warning`, test `test_main_warns_once_when_admission_resolves_the_angle_reference_to_the_maximum_seniority`);
  an explicit `--theta_ref_seniority` equal to Ω_max warns just before a paired seed builds the reference
  (`explicit_omega_max_reference_warning`, passed to `seed_selection_and_reference` as `dense_reference_warning`; test
  `test_an_explicit_maximum_seniority_reference_warns_once_when_a_paired_seed_builds_it`; a seed without a pair, as the [2Fe-2S] seed "10"
  under `theta_ref 10`, prints nothing). The review's fixes (a) refuse an omitted reference under admission or (b) refuse a
  multi-pattern Ω_max reference were not taken (owner, 2026-12-06: the configuration is the fix, the old path keeps working).
- **Evidence.** Tests in `test_suite/test_seed_reference_determinant.py` and `test_review_fixes_dense_arrays_spin_line_and_caches.py`
  (named above). No stored admission study omits the reference (N2 `theta_ref "0"`, [2Fe-2S] `"10"` without a pair), so their stderr
  gains no warning: the replayed 10o and 14o cells of `experiments/seed_configuration_and_review_fixes_2026-12-06/phase4_final_replication/`
  print none (the [2Fe-2S] cell prints only the `diag_h1` DeprecationWarning its baseline printed).

### O-58 The review's smaller findings: cache key, warm-up, cache misses, row blocks, dead code, amplitude access — FIXED (2026-12-06, uncommitted; review D9)

- **Found** (review `docs/solved/review_2026-12-04_dense_diagonalizations_over_exponential_spaces.md`, D9, Appendix E).
- **The UCSF key had no field for the seed-donor rule.** A fixed-sector en-csf run whose seniorities equal an admission seed's, in the
  same cache directory, would have read the seed's angles (donors: the seed states only, O-55); the reverse was guarded only for donor
  > 0 (`refuse_a_cached_seed_built_with_donors`). No stored pair of studies collided. **Fix:** under sector admission the en-csf UCSF key
  carries `en_csf_angle_donors = "seed_states"` (prefix token `__donors-seed_states`; `csf_ucsf_cache.ucsf_cache_key(...,
  en_csf_angle_donors)`, `main.seed_donor_rule`). **Keys:** no existing entry's key changes and no entry moves; the keys that change are
  those computed by an admission en-csf run (and `sqdlab.ucsf_states.RunStates` for one), which first look for the new key and, on a
  miss, read an entry made before the field under the key without it (`main.load_the_ucsf_cache_entry`), as before and with the old
  guard. So a stored admission cache is read where it is (no recomputation), new admission entries go under the new key, and a run with
  a fresh cache directory writes a key that differs from its baseline's by the field (content byte-identical). A fixed-sector en-csf run
  refuses an entry whose theta summary says `donors=seed_states` (`refuse_a_cached_entry_of_an_admission_seed`), the one way left to
  share. The remaining overlap is unchanged from before: an admission run that finds no entry under the new key reads an older entry
  of the same fields, which a fixed-sector run may have made; the guard refuses it only when its donor tier is not empty. The review
  found no pair of current studies that collides.
- **Pathway-1 sweeps planned no warm-up**, so concurrent calls each rebuilt the seed stage (up to 6 × 3.4 GB at (22e,16o); writes
  are atomic). **Fix:** `main.py --build_the_ucsf_cache_entry_only` (stops once the UCSF entry is built or found; needs `--cache_dir`),
  the driver's `--build-the-ucsf-cache-entry-only` (with `--sample-only`; a `config_to_key` field, falsy as None), and
  `sqdlab.sweep.seed_stage_warmups`: one warm-up per seed entry, the cell's own call with `--nparal 1`. The driver alone still has none.
  **Both limits closed 2026-12-06 (phase 5) by the cache entry lock, O-64:** the driver alone with `--n-jobs` > 1 builds a shared entry
  once, and a resumed sweep whose warm-up record is complete but whose entry was deleted builds it once.
- **sqdlab solved the CSF span on a cache miss** (`sqdlab/ucsf_states.py`, `main.screen_csfs` without a cached weights file). **Fix:**
  `StateCacheMiss` naming the entry and `csf_span_screen.span_weights_path`, which `screen_csfs` now uses too.
- **`pyci_coupling_to_bag` built one operator over every row.** **Fix:** 4,096 rows per operator (`rows_per_operator`, as
  `residual_outside_bag`, O-43), SciPy's own `csr_matvec`/`csc_matvec` in the one-operator order: bit-identical on 71 comparisons of the
  baseline cells' rounds (`experiments/seed_configuration_and_review_fixes_2026-12-06/phase2_review_fixes/d9_pyci_coupling_old_against_new.txt`).
- **Dead code:** `project_onto_max_seniority` removed from the sweep driver (no caller anywhere).
- **Amplitude access is on by default** (`--no_explicit_access_to_qsense_amplitudes` turns it off). **Kept** (owner, 2026-12-06):
  backward compatibility with every record that omits the flag; studies declare `amp_access` explicitly.
- **Not on this list but in the same request (D5): a study without a pair order** gets the dense energy-loop order through the
  driver's and sqdlab's fallback. **Kept** (old records replicate), with one stderr warning per study (driver) or experiment (sqdlab);
  every study declares its pair order (docs/20 §3.8).
- **Evidence** (in `experiments/seed_configuration_and_review_fixes_2026-12-06/phase2_review_fixes/`): the cache key with a fresh cache
  and with a cache made before the field (`check_n2_headline_fresh_cache_compare_with_the_baseline.txt`,
  `check_n2_headline_cache_made_before_the_donor_field_compare_with_phase1_check4_rerun.txt`), sqdlab under both keys
  (`check_sqdlab_run_states_under_both_keys.txt`), the warm-up (`check_n2_headline_after_a_warm_up_compare_with_the_fresh_cache_run.txt`,
  `check_sqdlab_warm_up_through_the_driver.txt`, `check_sqdlab_plans_of_stored_studies.txt`), the row blocks
  (`d9_pyci_coupling_old_against_new.txt`); tests in `test_suite/test_review_fixes_dense_arrays_spin_line_and_caches.py`. On the final
  code (`../phase4_final_replication/`): the three 10o baseline cells and the stored N2 (10e,14o) cell with fresh caches, the content
  identical and the key differing from the baseline's by the field only (`item{1,2,3,5}_*.txt`).

### O-59 Dense arrays nobody read and an FCI-length ⟨S²⟩ — FIXED (2026-12-06, uncommitted; review D3, D4)

- **D3.** `utilcsf.make_Uvec_full` built, per call, two (Σ excitation-space sizes) × (states) matrices and two full-length vectors per
  state that no caller read (2 × 8,008² doubles at the (22e,16o) seed). **Fix:** built only with `build_full_space_matrices=True` (the
  legacy `prepare_UCSF.py`, the one reader); otherwise `(None, None, reference CSFs, UCSFs)`. **Checks:** the N2 (10e,14o) 1.10 Å seed
  entry is byte-identical to the baseline's (states, manifest; the pair selection but its ordering time); at the (22e,16o) seed "10"
  the call's traced peak fell from 2.18 to 0.74 GiB with identical states, and the seed stage's max RSS from 3.41 to 2.48 GB
  (`/usr/bin/time -l`, one run each; later runs of the new code 2.85 and 3.14 GB; peak footprint 4.15 to 3.79 GB), the same entry key; the 10o headline cells reproduce bit for bit.
- **D4.** `[SPIN]` embedded the final state in a C(n,N_α)×C(n,N_β) vector for PySCF `spin_square` (31 s, 255 MB at (22e,16o); above
  2×10⁷ elements it printed `[SPIN] skipped`). **Fix:** `main.spin_expectation_of_pyci_state` (‖S₊ψ‖², `pyci_spin_square`) on the run's
  own wave function; same line format, printed for every size. **Check:** 1,122 stored 10o final states (the 1e-12 grid's N2 and
  [2Fe-2S] runs and the two baseline cells): max |Δ⟨S²⟩| = 2.8e-14, max |Δ(2S+1)| = 5.5e-14; the printed numbers differ only in 483
  states whose old value was a negative zero (`<S^2>=-0.000000` now `0.000000`: the new formula is a sum of squares); parsed values are
  equal (`d4_spin_old_against_new_stored_10o_final_states.txt`, `d4_printed_differences.txt`).
- **Evidence** (in `experiments/seed_configuration_and_review_fixes_2026-12-06/`): D3 `phase2_review_fixes/d3_n2_14o_1.10_seed_compare_entry_files.txt`,
  `phase2_review_fixes/d3_make_uvec_full_memory_22e16o_seed.txt`, `phase2_review_fixes/d3_fe2s2_22e16o_seed/`; D4 the two files above in
  `phase2_review_fixes/` and `d4_driver_parser_on_new_spin_lines.txt`. On the final code (phase 4): `phase4_final_replication/item4_*`,
  `item6_*` (seed entries byte-identical) and `item5_compare_with_the_stored_record.txt` (a stored N2 (10e,14o) cell whose old line
  printed `<S^2>=-0.000000`, now `0.000000`; everything else identical).

### O-60 Bit-identical speed-ups of the seed stage and the rounds — FIXED (2026-12-06, uncommitted; review 2026-12-04 table items 1, 4, 5, D6, D7)

- **Found** (review `docs/solved/review_2026-12-04_dense_diagonalizations_over_exponential_spaces.md`, "Asymptotic inefficiencies",
  D6, D7; the review's Appendices 2-3, which absorbed the overnight plan's §5 and map its item numbers). Owner (2026-12-06):
  only changes that keep every number bit-identical.
- **Fixes** (numbers are the plan's items; old against new with exact equality, `np.array_equal` or bytes):
  1. *Duplicate removal of pair placements* (`utilcsf.make_pair_ex_space_fast`): each product was compared with every earlier one;
     now `pair_combinations_without_repeated_orbital_sets` keys it by (size, set) of its holes and particles, keeps the first
     occurrence, same order. Identical on 300 random cases, every hole set of the N2 (10e,10o) and (10e,14o) seeds (99,999 products)
     and of four (22e,16o) seniorities (1,866,896 products). N2 (10e,14o) seed CSF 658 → 0.27 s; (22e,16o) seniority 0 678 → 3.5 s.
  3. *Exact-PT diagonals* (`make_en_scorer`): one vectorized call per state (`utilcsf.energies_of_slater_determinants` through
     `_make_hdiag_cache(...).fill_many`), `energy_SD`'s additions in its order: bit-identical on every M_s = 0 determinant of both 10o
     systems, the stored 225,980-determinant 14o subspace and 100,000 (22e,16o) determinants; 0.015 → 0.0009 ms per determinant at
     14o. The plan's reading (diagonal only for coupled candidates) would have changed the recorded `skipped_by_guard` counts.
  4. *The round residual's key* (`round_residual_outside_bag`): an O(1) hit for the same ψ₀ and bag objects before the
     `psi0.tobytes()` key (which stays for anything else); 0.54 ms → 0.1 µs per scored state at 2.0M determinants (4.3 s per round of
     8,008 states). It relies on the diagonalizer returning a new array per solve (`make_pyci_diagonalizer`; docstring).
  5. *Wasted work in the emulation (D6)*: (a) the sector-local workers of `select_ia_pairs_parallel` stop before the zero-angle rotation
     whose output they discarded (`utilcsf.pair_excitation_space_and_generators_of_one_CSF`); (b) `make_and_apply_U_matrix` no longer
     takes the determinant of the accumulated product, which nothing read.
  6. *Pair-screen prefilter (D7)*: `utilcsf.PairScreenOfOneCSF.group_can_excite`, `make_pair_ex_space_fast`'s own inclusion rule
     (`open_shells_of_the_reference`, `pair_enters_the_excitation_space`), skips a (CSF, pair) whose excitation space is the reference
     alone, which the screen never keeps. Same kept pairs, pair-excited CSFs and final builds on 13 cases (canonical and every
     configuration; windows 0-9, 0-13, 2-13, 1-11, 0-15, 3-14).
- **Effect.** Seed stage: N2 (10e,14o) 1.10 Å 652 → 18 s; (22e,16o) seed "10" 1,497 → 53 s wall (script totals 1,490 → 44 s; `seed_pair_selection` 1,478 → 32 s).
  The 10o headline samples stay within timing noise (N2 17-22 s, [2Fe-2S] 23-24 s over phases 1-4). A stored N2 (10e,14o) admission
  cell (arm B3, 1.10 Å) sampled in 143 s from a fresh cache, against 170 s recorded on a warm one.
- **Not done.** *Plan item 2* (`residual_outside_bag` builds its wave function once): PyCI 0.6.1's `sparse_op` takes its rows from the
  front of the wave function, with no offset, and a wave function cannot reorder its determinants, so each 4,096-row block needs its
  own. Measured on the stored N2 (10e,14o) subspace (225,980 determinants, 3.6M generated, 1 thread): 138 s = `add_hci` 30 s + 56
  blocks of [wave function 5.0 s, PyCI operator build 97.9 s (linear in rows), extraction 2.7 s, product 1.2 s]. The review's 120 s
  is PyCI's operator build, not the rebuild (review corrected). A gain needs an operator with a row offset or a coupling generator
  of our own. *Item 5(a) on the energy-loop path* and *item 5(c)*: O-61, O-62. *Table item 2* (closed-form emulation): O-38.
- **Evidence** (in `experiments/seed_configuration_and_review_fixes_2026-12-06/phase3_speedups/`): `check_item1_random_and_n2_10o.txt`,
  `check_item1_n2_14o.txt`, `check_item1_22e16o.txt`, `check_item3_diagonals_old_against_new.txt`,
  `check_items5_6_pair_screen_old_against_new_{n2_10o,part1,part2}.txt`, `time_item4_round_residual_key.txt`,
  `profile_residual_outside_bag_14o_before.txt`, `seed_stage_{n2_14o_1.10,fe2s2_22e16o}_compare_entry_files.txt`, and the three 10o cells
  (`check_*_compare_with_*.txt`); tests `test_suite/test_bit_identical_speedups.py` (7). On the final code
  (`../phase4_final_replication/`): the 10o cells byte-identical to the baseline and the stored records, the 14o and (22e,16o) seed
  entries byte-identical, and a stored N2 (10e,14o) admission cell end to end as stored (`item*_compare_*.txt`).

### O-61 The energy-loop pair order still runs its zero-angle rotations — OPEN (engineering, stretch goal; 2026-12-06)

- **What the code does.** `select_ia_pairs_parallel._process_one_csf` (the energy-loop order, `global_energy_lowering`, the fallback of a
  study without a pair order) builds a full UCSF at θ = 0 per (CSF, pair) through `prepare_UCSF_for_one_CSF`, whose rotation it does
  not need. O-60 removed these from the sector-local workers only (plan item 5(a)); the energy loop was left as it is.
- **If taken up.** Call `utilcsf.pair_excitation_space_and_generators_of_one_CSF` there too (and the prefilter, if its inputs allow), and
  check the energy-loop pair selection of a stored pathway-2 entry byte for byte (`--compare_cache`). Low value: no current study
  uses the order (docs/20 §3.8: every study declares its pair order).

### O-62 `ucsf_diagonal_energies` builds an operator per admitted state for energies nothing reads — OPEN (engineering, stretch goal; 2026-12-06)

- **What the code does.** The ψ₀-referenced rebuild computes ⟨U|H|U⟩ of every rebuilt state with one PyCI operator each
  (`csf_span_screen.ucsf_diagonal_energies`), stores it in the rebuild's cache file (field `energies`, `psi0_referenced_ucsfs/*`) and
  returns it on a cache hit; no decision has read it since the D_2state score left (O-42, finding 5). `test_psi0_referenced_angles.py`
  reads the field.
- **Why not dropped (plan item 5(c)).** Dropping it changes every new rebuild file, and the phase-4 rule compares those files byte for
  byte with the stored ones.
- **If taken up.** A rebuild-file field written as absent (or a flag), with the cache readers and the test changed together; check
  that every run output stays byte-identical and only the rebuild files lose the field.

### O-63 The seed determinant in the export file names passed 255 bytes at (22e,16o) — FIXED (2026-12-06, uncommitted; owner decision; R-54)

- **Found** (phase 1, O-56): `_seeddetaaaaa222222bbbbb` with the canonical FCIDUMP name `fe2s2_22e16o_casscf_FCIDUMP_20261009` made the
  scorer-diagnostics name 256 bytes, and R-54's guard refused the run; phases 1-4 read a byte-for-byte copy under a shorter name.
- **Fix (owner: "use a shorter seed name than _seeddetaaaaa222222bbbbb, like 'seed_full_open_shell' or 'AF_seed'").** `main.py
  --seed_reference_name NAME`, required with `--seed_reference_determinant` and refused without it (no default); the export token is
  `_<NAME>` (`seed_reference_name.py`). The name stays out of the cache keys (the digest and the `__seeddet<string>` prefix keep the
  determinant), so one determinant under two names shares one entry. The rule, the least that keeps `sqdlab.layout.ROUND_FILE` (the
  only parser of these names; the driver and the utilities parse none) unambiguous: words of letters and digits joined by single
  underscores (underscores allowed: no parser breaks); no word begins with a token `main.py` writes in the adaptive infix around the
  name; no word is `seed<digits>` (the random seed's token of the sample and rotation file names). `ROUND_FILE` reads the name as the
  last resort and shortest, and `parse_round_file` refuses a name that breaks the rule. `[SEED]` carries `name=` (driver `_SEED_RE`,
  record `seed_info.name`); driver `--seed-reference-name` (paired by position with the determinants; `config_to_key`; `validate_config`
  requires the pair); sqdlab knob `seed_reference_name` (stem `seedreferencename`, warm-up folders named by it), and the determinant
  knob no longer has a file stem; `sqdlab.config.seed_reference_pairing_errors_of_the_study` refuses one name for two determinants or
  two names for one determinant within a study (a single experiment cannot sweep two seeds: its groups cross the two lists).
- **Evidence** (`experiments/seed_configuration_and_review_fixes_2026-12-06/phase5_seed_name_and_no_repeated_builds/`): (22e,16o) to round 1 with the canonical FCIDUMP: the guard passes, longest export name 240 bytes
  (`AF_seed`) and 253 bytes (`seed_full_open_shell`), round 1 holds 252 determinants, entries identical to phase 4's item 6 and one key
  for both names (`check1_*`); phase 4's item-7 cells with `HF_seed` / `AF_seed`: ALL IDENTICAL to phase 4's runs apart from the token
  (`check2_item7_*_compare_with_phase4_item7.txt`; −108.75647749504711 and −116.51708201899827 Ha); the new regex against phase 4's on the
  24,163 distinct stored round-file names: the same parse on every name (`check_round_file_parser_old_against_new.txt`); tests in
  `test_suite/test_seed_reference_determinant.py` (48). Note: with the canonical (22e,16o) name a seed name may have at most 22
  characters before the guard refuses again.

### O-64 Concurrent processes built one cache entry several times — FIXED (2026-12-06, uncommitted; owner: "we must avoid useless repeated work always")

- **Found** (O-58's limits): the driver alone with `--n-jobs` > 1 has no warm-up, so concurrent configurations built a shared entry each
  (`save_entries` keeps the first writer: the rest was wasted work and memory, up to 6 × 3.4 GB at (22e,16o)); a resumed sqdlab sweep
  skips a warm-up whose record is complete even when its entry was deleted since, and the runs then built it each. The ψ₀ rebuilds and
  the CSF-span weights had the same race.
- **Fix, in the cache layer:** `csf_ucsf_cache.CacheEntryLock` (`fcntl.flock` on `<cache_dir>/.locks/<key>.lock`) and `lock_then_load`:
  every get-or-build site `main.py` reaches loads, and on a miss takes the entry's lock, loads again, and only then builds and saves,
  holding the lock until the entry is published: the CSF and UCSF entries (`main.py`), the CSF-span weights (`csf_span_screen.screen_csfs`)
  and the ψ₀ rebuilds (`Psi0ReferencedUcsfBuilder.__call__`). A waiting process loads the published entry and prints `[CACHE] waited <s> s
  for <key>, built by another process`. One entry lock per process at a time (no deadlock); released after the save, by `with` on an
  exception, by the kernel when a process ends; a lock file that cannot be made leaves the build unlocked, as before. A hit takes no lock
  and writes nothing. No driver-internal warm-up; sqdlab's warm-ups and `.warmup.lock` stay.
- **Evidence** (`experiments/seed_configuration_and_review_fixes_2026-12-06/phase5_seed_name_and_no_repeated_builds/`): two concurrent N2 (10e,10o) 2.50 Å headline sample stages (replicates 1 and 2) on one fresh cache:
  one build per entry (the second waited 0.0 s and 0.2 s and loaded), each run's files and the shared entries identical to the run alone,
  the 7 ψ₀ rebuilds the union of the two runs' (`check3_compare_concurrent_runs_with_runs_alone.txt`); two concurrent N2 (10e,14o) 1.10 Å
  seed-stage warm-ups: one built (18.8 s, 0.62 GB), the other waited 17.4 s and loaded (0.23 GB), the entry identical to phase 4's item 5
  (`check3b_*`); the driver alone with `--n-jobs 2` on two configurations of one seed entry: one build per entry, every round file
  identical to the stored grid's (`check4_driver_alone_two_jobs_main_folder_fcidump.txt`); the three 10o baseline cells identical to
  phase 4's (`check5_*`); tests in `test_suite/test_cache_entry_locks.py` (6, real processes).

### O-65 Admitted sectors' pair selections are computed again in every run — CLOSED, not worth doing (owner, 2026-12-12; opened 2026-12-06 as an engineering stretch goal)

- **What the code does.** `SectorStatesAtAdmission.states_of_sectors` computes the pair selection (`main.compute_pair_selection`) of each
  sector the run admits, the first time it is admitted, in every run; it is cached nowhere, also when the ψ₀ rebuild itself is a cache
  hit. Replicates and grid cells of one geometry admit largely the same sectors, so the same selections are computed many times. The
  selection depends on the sector and the run's pair settings only (the admission pair orders need nothing else), so it could be a cache
  entry per sector under the same lock (O-64). Not taken up: not a small change (a new entry kind and key), and its cost is unmeasured
  (`rebuild_seconds_*` start after it).
- Looked at and not repeated work: the driver's planning (reads FCIDUMP headers), sqdlab's warm-ups on resume (now covered by O-64), the
  post-processing calls (each run's own final solve and rotation), the ψ₀ rebuilds of different runs (their fingerprints hash ψ₀).
- **Closed 2026-12-12: not worth it (owner).** The cost is now measured and small:
  - 1–2.4 % of the N2 (10e,14o) sampling stage (2026-12-10, `experiments/pair_selection_cache_o65_2026-12-10/`).
  - At (22e,16o), 4 / 9 / 15 / 89 ms per sector at seniority 10 / 8 / 6 / 4: about 17 s for round 4's 2,807 sectors
    (`experiments/profiling_pyci_threads_and_subspace_solves_2026-12-12/`).
- `sector_pair_selection_cache.py` and its test were committed in `e7a79d305`, whose title lists O-65, but nothing calls the
  module. Runs compute every selection as before.

### O-66 The `[SPIN]` line's memory grows with the final subspace, and it comes before the printed final energy — OPEN (Low; 2026-12-07)

- **What the code does.** Since D4 (2026-12-06), `[SPIN]` is computed on the run's own state with `orbital_rotation_utils.pyci_spin_square`
  (`main.py`, after the final solve). Review 2026-12-07 (reviewer F3) measured about 640 B and 10-20 µs per determinant (297,664 random
  (22e,16o) determinants: 6.6 s, 190 MB traced). At a final subspace of a few million determinants that is a few GB, taken while the
  final operator is still alive. The final energy is printed only after `[SPIN]`, so a failure there loses the printed energy (an
  older ordering).
- **Why not fixed now.** Post-processing only, rerunnable from the sample file; the subspace operator is far larger. Moving the energy
  line before `[SPIN]` changes the stdout order the driver parses; not done without checking the parser.

### O-67 Every round evaluated every bag determinant's couplings to the outside again — FIXED (2026-12-10, `e7a79d305`; on by default up to `--residual_couplings_kept_across_rounds_gib 4`)

- **What the code did (and does at `--residual_couplings_kept_across_rounds_gib 0`).** `residual_outside_bag` computes r = H_ℰ𝒮 c, i.e. r_D = ⟨D|H|ψ₀⟩ for every D
  outside the bag 𝒮 that H reaches (the set ℰ), from scratch each round. `pyci.add_hci` finds ℰ. Then, for each block of 4,096 bag rows,
  a PyCI wave function "block ∪ ℰ" and its operator evaluate every H_DI again. The H_DI never change and the bag grows by appending (under
  1 % per round late in a run), so about 99 % of the evaluation repeats the last round's. The per-round cost is the order of the bound
  O(D N_e² M²), but with a large constant: about 280 ns per coupling (two evaluations and the hashing) against about 11 ns for the product.
  The block wave functions are the one super-linear term, O((D/4,096)·|ℰ|), since each rehashes all of ℰ.
- **Measured** on N2 (10e,14o) 1.10 Å (headline cell: exact PT, b 1e5, ε₂ 1e-3 Ha, replicate 1;
  `experiments/pair_selection_cache_o65_2026-12-10/`). `residual_outside_bag` took 79 % of the sampling stage. In round 17 (103,564 bag
  determinants, 3,366,457 outside, 2.59e8 couplings) it took 92.5 s: operator builds 60.5 s, `add_hci` 11.8 s, block wave functions 6.4 s,
  product 2.8 s.
- **Fix.** `residual_outside_bag_across_rounds.ResidualOutsideBagAcrossRounds`, set as `ReoptScorerArgs.residual_outside_bag_of_round`
  whenever `--residual_couplings_kept_across_rounds_gib` is above 0 (default 4).
  - Each entering bag determinant's couplings to the determinants then outside the bag are evaluated once (PyCI `add_hci` at
    coefficients 1, then PyCI's operator, 4,096 rows at a time). They are kept as an int32 determinant id and a float64 value, without
    exact zeros.
  - A round runs the unchanged `add_hci` for ℰ and its order, then SciPy's `csc_matvec` over the kept couplings in bag order.
  - A bag that does not extend the last one goes to `residual_outside_bag`.
  - The shared bookkeeping moved unchanged into `outside_bag_result`.
  - The kept couplings stay in memory for the run, 12 bytes per nonzero coupling (1.37 GiB at round 17 of the cell above; 41 % of the
    couplings PyCI evaluated were exact zeros), plus 16 bytes per determinant id.
  - Memory cap (since 2026-12-10, late; plan `docs/solved/plan_2026-12-10_keep_the_couplings_that_fit_past_the_memory_cap.md`):
    the block of 4,096 rows that would pass the setting (GiB) is undone, with its determinant ids, and a `[RESIDUAL]` line on stderr
    names the bag row where keeping stopped. The rows kept so far, a prefix of the bag, stay kept. Every later round multiplies them
    by ψ₀, then evaluates the remaining rows' couplings with `residual_outside_bag`'s own block loop (`add_bag_rows_to_residual`)
    into the same array, so each r_D still sums over the bag in bag order. Every call that extends the bag prints the kept rows and
    GiB on stderr. The first version (same day, one run) dropped everything at the cap and fell back to `residual_outside_bag`.
  - Owner, 2026-12-10: on by default. 4 GiB covers the N2 (10e,14o) 1.10 Å headline cell (1.37 GiB). It does not cover 2.50 Å:
    20.6 kB per bag determinant there against 14.2 kB at 1.10 Å, so about 4.8 GiB for the final 248,659. The 1.50 Å cell
    (212,546) would need 2.8 to 4.1 GiB, not measured. A (22e,16o) run passes the cap near 85k bag determinants (about 4,200 single
    and double excitations each, few symmetry zeros), then keeps those rows and evaluates the later ones every round.
  - The cap bounds the kept couplings of one process, not the machine: a run holds up to the cap (plus a block's transient, about
    0.5 GB at 2.50 Å) until it ends, so several processes at the default can pass the laptop's 24 GB (2.50 Å checks below).
  - The sweep driver forwards `--residual-couplings-kept-across-rounds-gib` when given. It is outside `key_params`, like `nparal`.
- **Checks** (`experiments/residual_couplings_across_rounds_o67_2026-12-10/`).
  - `test_suite/test_residual_outside_bag_across_rounds.py`.
  - Byte-identical decimals, sectors, residuals, `residual_of` and D_res on every stored round of the cell above, with zeros kept. With
    zeros dropped, the same at rounds 2, 3, 4 and 17. Rounds 4–17 took 12–25 s against 63–93 s for the plain path; all 17 rounds took
    299 s against 1,111 s.
  - The cell's sample stage, run end to end with the flag off and on at once (fresh caches). Every output file is equal between the arms
    and equal to the stored run: ψ₀ of all 17 rounds, scores, allocations, sampled determinants, states (only the `rebuild_seconds_*`
    columns left out). Wall time 1,227 s → 523 s; peak memory footprint 3.6 → 4.8 GB.
  - The 2.50 Å headline cell's sample stage at the default, alone, fresh caches: every output equal to the stored run. Kept 3.11 GiB
    at 162,309 bag determinants (third residual), passed 4 GiB at 211,461 of 219,204 (fourth) and fell back for the other 21 of 25
    rounds. Wall 4,321 s; no off arm on today's code (stored: 5,421 s alone on 11-27). Peak memory footprint 8.9 GB.
  - Keeping what fits (2026-12-11; four sample stages launched at once went swap-bound, so CPU times are the comparison, two runs
    were paused; every row in the study README):
    - Unit tests 19 passed (two new: past the limit the kept rows stay; a 1-byte limit keeps nothing and restores the ids);
      main-driven tests 119 passed, as before the change.
    - Stored 1.10 Å bags, all 17 rounds, limit 0.5 GiB (kept 34,200 of 79,370 from round 3): byte-identical every round; 836 s
      against 1,138 s for the plain path.
    - Sample stages against the stored runs, every output equal: 1.10 Å at 1 GiB (kept 71,064 from round 4), 1.50 Å at
      1.5 GiB (124,309 from round 3), 2.50 Å at the default (207,365 of 219,204 from round 4, 84 % of the final bag). 2.50 Å
      default against off, run together: user + sys 2,068 s against 4,448 s; peak footprint 10.5 GB against 4.1 GB.
    - [2Fe-2S] (10e,10o) headline cell (b 1e3): default (0.14 GiB, never at the cap), off and 0.05 GiB all equal; equal to the
      11-25 record except the `rebuild_cache` column (warm shared cache there, fresh caches here).
  - Scope of the byte identity: finite psi_0 whose products H_DI c_I do not underflow. Exact-zero couplings are not kept, so for
    c_I below about 1e-317 a zero r_D can come out -0 instead of +0, and NaN or inf in psi_0 spreads to fewer r_D than in the plain
    path (hostile review 2026-12-10, `experiments/residual_couplings_across_rounds_o67_2026-12-10/hostile_review_2026-12-10/`).
    Neither occurs for a ground state from the diagonalizer. Determinant ranks need an FCI space below 2^63 (about 35 half-filled
    orbitals); larger spaces are refused with a ValueError.
- **Open.** The process-parallel builds are O-68. Whether the default 4 GiB should stay for multi-process sweeps is the owner's
  call (cap bullet above).

### O-68 One run's coupling builds use one core — OPEN (engineering, stretch goal; 2026-12-10)

- **What the code does.** `residual_outside_bag`, and `ResidualOutsideBagAcrossRounds` for entering determinants, build PyCI's operators
  one block after another in one process. PyCI threads would split that work, but they change the order of the generated determinants,
  so D_res differs in the last bits: with 8 threads, 3.7e-15 relative on 6,495 of 7,828 sectors (N2 (10e,14o) 1.10 Å, round 17).
- **Proposed design.** Build the blocks' (destination, value) arrays in worker processes. The parent accumulates them in block order
  with the same SciPy loop, which is bit-identical. It is the same CPU work spread over cores.
- **Scope and value.** It shortens one run's wall time only. It gains nothing when 5–6 runs already fill the cores, the usual sweep.
  The owner put it down as future work on 2026-12-10, after O-67.
- **Acceptance.** Byte comparison on stored round bags at 1 and N workers, as in
  `experiments/residual_couplings_across_rounds_o67_2026-12-10/check_against_residual_outside_bag.py`. Report peak memory per worker.

### O-69 PyCI's operator builds held 3–4× the operator in memory — FIXED for the subspace solves (2026-12-12)

- **What the code did.** `pyci.sparse_op` and `op.update` append each stored element (a float64 value and an int64 column
  index, 16 B) to C++ vectors. When a vector is full, PyCI allocates a block 1.5× larger, copies, and frees the old one
  (`PYCI_SPARSEOP_RESIZE_FACTOR`, `sparseop.cpp` `append`). Old and new blocks coexist during each copy, and the freed blocks
  stayed in the process footprint.
  - Peak: 7.7 GB for the 2.49 GB operator of (22e,16o) round 3 (434,776 determinants), and 2.7 GB for the 0.65 GB operator
    of N2 (10e,14o) 2.50 Å round 25.
  - Data impact: none, memory only. Under memory pressure the copies go to swap, as in the (22e,16o) runs of 2026-12-07 and
    2026-12-11.
- **Fix** (owner, 2026-12-12; no PyCI change).
  - `utils_sample_reallocation_optimized.new_pyci_operator_without_growth_copies` and
    `extend_pyci_operator_without_growth_copies` start from an empty operator, `op.reserve` room for every new row at its
    longest, then call `op.update`.
  - A row's longest is `determinants_reached_by_single_and_double_excitations` + 1. One more element is reserved because PyCI
    grows when size + 1 reaches the capacity.
  - Room never written is not in the footprint (checked to 99 GB reserved).
  - Used by `make_pyci_diagonalizer` (first build, cold builds, every round's extension) and by `main.py`'s final solve.
- **Checks** (`experiments/profiling_pyci_threads_and_subspace_solves_2026-12-12/`, README last section).
  - `test_suite/test_pyci_operator_without_growth_copies.py`. Every row of the full H6 space has the count + 1 elements,
    at M_s 0 and 1. An operator built at once, or extended in four steps, is `pyci.sparse_op` bit for bit.
  - From-scratch builds: data, indices, indptr and a matvec are bit-identical. Peak 2.6 against 7.7 GB at (22e,16o)
    round 3, and 0.75 against 2.7 GB at 14o 2.50 Å round 25.
  - Stored runs replayed through the diagonalizer: ψ0 and energy are bit-identical in every round. Peak 3.85 against
    6.37 GB at (22e,16o) rounds 1–3, and 2.16 against 2.82 GB at 14o 2.50 Å rounds 1–25.
  - 243 tests over the 17 files that reach the diagonalizer or `main.py`'s solve pass, including the stored-round-file match
    in `test_sector_admission.py`. With the diagonalizer changed and `main.py` not yet changed, 164 of them passed.
- **Not changed.** The residual's and the configuration blocks' operators (`pyci_coupling_to_bag`, `add_bag_rows_to_residual`,
  `configuration_hamiltonian_blocks`, `ResidualOutsideBagAcrossRounds`) still build with growth copies, about 0.3 GB per
  4,096-row block at (22e,16o). Round 4 of (22e,16o) has not been replayed.

### O-70 The UCJ preparation's SCF and unconverged CCSD depend on the thread count — OPEN in `sqdlab.prepare_ucj`; pinned in the (22e,16o) preparation (2026-12-17)

- **What happens.** With several BLAS/OpenMP threads, floating-point sums change order from run to run. An iteration that converges
  tightly does not notice. An iteration that wanders for hundreds of cycles, or stops at its cycle cap without converging, ends at a
  point that depends on that rounding.
- **Evidence** (2026-12-17, login node, `venv`; recipe `hf` = PySCF RHF, then `make_fcidump_and_ccsd.run_ccsd`, 300 cycles):
  - [2Fe-2S] (22e,16o) CASSCF dump, RHF DIIS with `max_cycle = 500` (the owner's choice for the UCJ baseline,
    `experiments/fe2s2_22e16o_baselines_ucj_hci_2026-12-17/README.md`). At 8 threads, 8 of 11 runs end at -116.13005390 Ha and
    3 at -116.13080018 Ha, a different stationary point, after 215–399 cycles. At 1 thread, 6 of 6 runs give -116.1300539809 Ha
    after 308 cycles, bit for bit.
  - Same dump, Newton RHF, then CCSD: one run converged (-116.38831053 Ha, |T2| 1.965), a rerun did not converge within 300
    cycles (-116.38836171 Ha, |T2| 1.986).
  - [2Fe-2S] (10e,10o) CASSCF dump (`fe2s2_10e10o_casscf_FCIDUMP_20260805`), the (10e,10o) UCJ baseline's recipe. The RHF is
    reproducible (-116.154924707682 Ha, 32 cycles, every run). The CCSD, unconverged at 300 cycles as in the baseline, is not:
    three 8-thread runs give three different T2 (|T2| 1.06697, 1.07190, 1.07230; E spread 4.7e-5 Ha). Two 1-thread runs are bit-identical
    (|T2| 1.06852).
- **Data impact.** UNKNOWN but probably small. Each stored UCJ study used one cached bundle (`prepare` caches by FCIDUMP hash and
  reference), so its replicates share amplitudes. Rebuilding a bundle elsewhere gives different amplitudes, so it does not reproduce
  the stored draws. `standard_sqd.read_sample` refuses such a draw, because the sample identity holds the bundle's sha256. Converged
  against unconverged (10e,10o) CCSD gave the same SQD errors within seed noise
  (`docs/unsolved/2026-10-02_ucj_support_and_preparation_report.md` §7), which bounds the effect of this spread there. Not checked
  for N2.
- **Mitigation present.** `experiments/fe2s2_22e16o_baselines_ucj_hci_2026-12-17/prepare_ucj_rhf.py` sets every thread pool to 1
  before importing numpy. Two rebuilds gave byte-identical bundles.
- **Proposed fix.** Pin the SCF and CCSD in `sqdlab.prepare_ucj.prepare` (and `make_fcidump_and_ccsd`) to one thread; both take
  seconds at these sizes. Existing cached bundles stay valid, since they are files. Not done: it changes what a fresh preparation
  returns, so it is the owner's decision.

## 2. Fixed (most important first)

| id | bug | evidence | fix | data impact recorded in repo |
|---|---|---|---|---|
| R-1 | UCSF pair order was a random draw: ARPACK started from a random vector and near-tied `improve` values reordered non-commuting pair rotations | Fe2S2: 144–153 of 512 states differed between cold runs; N2 MP2: 342 of 466 UCSFs differed by up to 0.12 in \|c\| (`docs/n2_stretched_spin_and_mp2_handoff.md`† §7) | `select_ia_pairs_parallel.lowest_eigenpair`, `order_by_improvement`, `CACHE_VERSION=2` — **FIXED** (`970c2eaa`) | every earlier UCSF-based result is one random draw of the pair order (tag `ucsf_order_deterministic`) |
| R-2 | pyci/Helm determinant sign-convention mismatch in the `en` oracle and `en_bandit_loo` | max\|Hc−E0c\| = 0.159 Ha at any tol; 84% of oracle couplings² off by >10% (`docs/adaptive_scorer_gauge_and_floors.md` §1) | `802f1d7a` (`pyci_to_interleaved_phase`; closed-form LOO); test `test_scorer_gauge.py` | all pre-09-14 `en`/`en_bandit_loo` results; Fe2S2 re-run: `en` modestly better, no ranking change (§6) |
| R-3 | Earlier diagnosis of R-2 as a float64 "round-off floor" | superseded by R-2 (§1 "Why it passed for round-off") | analysis corrected in docs | conclusions in `docs/old_investigations/adaptive_scorer_investigation_handoff.md`† about `_sigma_d` round-off are wrong |
| R-4 | N2 1.50/2.50 Å FCIDUMPs built on an internally unstable RHF (saddle point) | 2.50 Å: −253 mHa lower RHF after following the instability; CCSD failed to converge (`docs/unsolved/pt_angles_reference_choice.md` §2.1) | `af853509` (`--stabilize`); new FCIDUMPs in `…/minimal_example_no_cheating_orbenes_ensure_local_HF_stability/` | old and new 1.50/2.50 Å files are different Hamiltonians (active-space FCI +3.1 / +30.3 mHa); never pool them |
| R-5 | `psi_ref` searched in a larger CSF space than the one sampled | 2.50 Å `psi_ref` `2202220000` not sampled, overlap 0.002 with FCI, argmin tie (`d5f0eabf` body) | `d5f0eabf`, `752b740b` | en-csf angles before 09-24 |
| R-6 | Donor table built with `l_pair_ex=True` (regression window 09-21 → 09-24) | `sqdlab/legacy/history.py` `en_csf_donor_table` | reverted by `d5f0eabf` | en-csf runs in that window; also made two tests stop exercising the pool tier (§4) |
| R-7 | `psi_ref`'s own angles never reached the donor pool | 3055 → 285 discarded rows after fix (`docs/old_investigations/en_csf_theta_selfref_investigation_handoff.md`† §2) | `_seed_donor_table_with_psi_ref` (`d5f0eabf`) | en-csf runs before |
| R-8 | Regression from R-7: seeded donor angles up to ~2.08 rad, violating the (−π/2, π/2) assumption | 201 donor rows on n2_2_50 (same doc §3) | clip to ±π/4 (`d5f0eabf`) | runs between the two changes (not re-run per the doc) |
| R-9 | `connected_donor_seniorities` one-directional | "silently starving every disconnected CSF down to the MP2 pool fallback" for low-seniority `psi_ref` (`447ad428`) | `447ad428` | en-csf with low-seniority reference |
| R-10 | en-csf pool pruned by MP2 amplitude magnitude | `1080cab1`: no-op at `--mp2_ampld_thrsh 0`, would corrupt otherwise | `1080cab1` + CLI rejects nonzero thresh (`main.validate_arguments`) | none known |
| R-11 | Seniority-2 spin enrichment dropped the sampled determinant (`recursive_flips` returned only the last flip generation) | 214 of 813 Ω=2 occupations spin-incomplete in an N2 2.50 Å pp set (`caf1c0ae`) | `caf1c0ae`, 19 tests | every pp result with `--enrich_samples` before 09-24 |
| R-12 | `--enrich_samples` silently skipped on the read-only and adaptive paths | `a8c58069` body (since `132a1fd` and `fe7cfd4`) | `a8c58069`; reworked in `1d0c236b` | runs between 2025-12-01 / 2026-03-10 and 2026-05-20 |
| R-13 | Clairvoyant allocation: key mismatch gave `n_shots=None` (→1 sample/state) and ignored `--clairvoyant_cutoff` | `2c88d515` body | `2c88d515` | "all cutoffs behaved identically" before 2026-02-19 |
| R-14 | Adaptive round-0 fallback used the prior instead of uniform | `e7fba64a` ("purely adaptive" runs silently used Boltzmann weights) | `e7fba64a` | adaptive runs before 2026-03-29 |
| R-15 | Failed round solve left a stale, wrong-length ground state for the next round; incremental chain not reset | `ac2d81ad` body | `ac2d81ad`; regression test in `test_scorer_gauge.py` | UNKNOWN |
| R-16 | `en_bandit_block` leave-out solve called without `tol=` (used pyci's default) | `docs/old_investigations/adaptive_scorer_investigation_handoff.md`† "What was built" | `ce8462eb` (`_call_diagonalize`, `eigensolver_tol`) | block runs before 09-14 (regime A) |
| R-17 | Read-path determinant key was `int(np.sum(sd))` (collides for every determinant with the same electron count) | comment `# BUG 1 FIX` at `main.py`, present since `a1e7818e` | `_sd_to_decimal`; introduced R-35 | pp results before the fix; date UNKNOWN (fix predates 2026-07-18) |
| R-18 | Orbital energies from a closed-shell HF reconstruction, wrong for open-shell/active-space FCIDUMPs (Fe2S2) | `879a9ade` body | sidecar-first `fcidump_orbene.py` (`879a9ade`), fail-loud missing sidecar (`1eef9732`, `bcfcd8bf`) | Fe2S2 MP2 before 06-04; old path kept as `--orbene_source broken` |
| R-19 | FCIDUMP-input branch of `make_fcidump_and_ccsd.py` re-ran `mf.kernel()` and wrote integrals in a new HF basis | `docs/ucj_original_basis.md`† ("Why reoptimization happened", `76611a59`) | `--freeze_orbitals` (`1d0c236b`); UCJ now rotated to the input basis (`sqdlab/prepare_ucj.py`, `d42d5eb8`) | UCJ Fe2S2 data used the reoptimized FCIDUMP (`experiments/FeS2/UCJ_SQD_CASSF_ROHF_orbenes/PROVENANCE.md`†) |
| R-20 | `--freeze_orbitals` raised `NameError` (lost `dm = make_rdm1(...)` line) | `docs/n2_stretched_spin_and_mp2_handoff.md`† "State of the tree" | `af853509` | none (crashed) |
| R-21 | Two different `Helm_between_CSFs` implementations used depending on call path | `79635540` body ("split-brain bug") | `79635540` | stated as behaviourally equivalent for `lrdm=False` |
| R-22 | `parse_csfs_from_stdout` read the last "Total # of CSF states" line (a donor sector's size) | `447ad428` body | read the first line | `num CSFs` field of en-csf JSONL rows before 09-19 |
| R-23 | Output filenames did not encode bandit window/β/tol/enrich/amp access, so runs overwrote each other's exports | `1d0c236b` body; comments at `main.py` | infixes added | `notebooks/n2_seniority_chemical_accuracy.ipynb`† labels ambiguous joins |
| R-24 | Sweep passed `--adaptive-sampling` as a bare flag → exit 2 for every adaptive method | `a8a00f3c` | `a8a00f3c` | failed cluster runs (no data) |
| R-25 | Sweep crashed when all configs of a geometry were complete; replicate dir nesting; resume timestamp window | `8bf00e53`, `64369688` | same commits | none |
| R-26 | Resume key drift re-ran MP2-RHF `block`/`uniform` cells by accident | `docs/adaptive_scorer_gauge_and_floors.md` §6 Caveats | old files archived in `experiments/Fe2S2_sweep_pre_phasefix/` | mixed regimes; documented |
| R-27 | Notebook compared the pre-enrichment round `E0` with uniform's final energy | memory note of 2026-09-14; `…gauge_and_floors.md` §6 ("It is the same quantity in every pipeline") | notebook fixed to use `calculated_ground_state_energy` | an early "`en` behind uniform" reading was wrong |
| R-28 | Fe2S2 FCI reference taken from a spin-contaminated `direct_spin1` root | 4.6 µHa too high (`…gauge_and_floors.md` §6) | `direct_spin0` reference −116.5171803042 | errors quoted earlier understated by 4.6 µHa |
| R-29 | DMRG reported energy was the Davidson value, not ⟨MPS\|H\|MPS⟩; SZ-mode DMRG converged to quintet/septet at 2.50 Å | `docs/unsolved/pt_angles_reference_choice.md` §2.3 | notebook uses ⟨H⟩ and SU2 mode | reference-state notebook only |
| R-30 | Nested multiprocessing deadlock in pair selection | `ba0f65c2`, `db4e0979`; design note in `select_ia_pairs_parallel.py` docstring | serial inner Hmat build | none recorded |
| R-31 | `construct_Hmat_CSFs_paral_triu` hung at seniority ≥ 6 | `f249ffd8` subject | `f249ffd8` | none recorded |
| R-32 | `env/` swallowed by a case-insensitive `ENV/` gitignore rule | `0c34529b` | same | none |
| R-33 | `generate_fcidump_sweep.py` launched a system `python3` without numpy | `af853509` | `sys.executable` | none |
| R-35 | Read-path determinant keys `(α_str << norb) \| β_str` differed from the interleaved keys of sampling and enrichment: on `--read_only --enrich_samples` the same determinant entered twice (inflated dimension counts, 13% on one N2 2.50 Å file) and two *different* determinants could share a key | 8109 keyed entries for 7173 determinants on one file; distinct-determinant collisions measured on N2: 316 of 20293 dropped (1.6%), energy up to +0.016 mHa (`study_amplitudes/dedup_key_collision_demo.py`†) | `6efe9a0d` (`_sd_to_decimal` returns the interleaved key; 5 tests) | pp runs with `--enrich_samples` from stored samples before 2026-09-29 |
| R-36 | psi_ref's own pair angles used the raw first-order ratio c2 (up to 1.37 rad at N2 2.50 Å, wrong sign against the FCI-derived angles) | SQD ground state a triplet at every budget up to 1e7 shots at N2 2.50 Å (`docs/solved/2026-09-29_oracle_fci_angles_saddle_vs_stable_frames.md`) | `clip_to_quarter_pi`, cache key field `en_csf_selfrow_clip` (`d599f783`) | en-csf runs before 2026-09-29 with a reference whose own angles exceed π/4 |
| R-37 | `--orbene_source auto` fell back silently to diag(H1) eigenvalues when no sidecar was found, which are not orbital energies | MP2 amplitudes from diag(H1) are unphysical (`docs/mp2_orbital_energy_policy.md`) | `auto` and `sidecar` stop without a mean-field sidecar; `diag_h1` only on request, deprecated (`22c2bbba`) | MP2/EN runs on FCIDUMPs without a sidecar |
| R-38 | Split-spin diagonalization stopped silently at pyscf's default of 100 Davidson iterations (`SelectedCI.max_cycle`), with no convergence check | Fe2S2 RHF-basis (`reopt`) split-spin UCJ energies 3.7 to 9.4 mHa too high at 1e5 to 1e7 shots; CASSCF-frame energies unaffected (`docs/unsolved/2026-10-02_ucj_support_and_preparation_report.md` §2); reproduced 2026-10-06 on the full 252 × 252 `reopt` space: 100 iterations stop unconverged 0.82 mHa above FCI, 1000 converge to FCI | `SPLIT_SPIN_DAVIDSON_MAX_CYCLE = 1000` and a `RuntimeError` when `myci.converged` is false, in `standard_sqd.py` and in `main.py` (`--split_spins`); test `test_ucj_string_order_and_split_spin.py` — **FIXED** (2026-10-06, branch `sector-growth`) | Fe2S2 `reopt` split-spin UCJ rows and any other RHF-basis split-spin data; not re-solved. The Fe2S2 headline UCJ (CASSCF basis, split spins on) has zero bias; N2 UCJ runs split spins off; QSENSE `--split_spins` is not used in reported results |
| R-39 | `standard_sqd.py` read ffsim's `BitstringType.STRING` as alpha then beta; it is the beta string followed by the alpha string. `revert_and_interleave` (`--sample_only` output) and `pretty_print_bitstring` had the same swap | ffsim prints `001011` for alpha in orbitals 0, 1 and beta in 0 (`2026-10-02_ucj_support_and_preparation_report.md` §2, checked again 2026-10-06) | `ffsim_string_to_alpha_beta` used for every split; `revert_and_interleave` emits a0 b0 a1 b1 …; tests against ffsim's own alpha/beta split — **FIXED** (2026-10-06, branch `sector-growth`) | none for (5,5) and a spin-free Hamiltonian (every shipped system: the swap maps the sampled set onto its spin-flipped partner with the same energy); wrong for any open-shell use. `--sample_only` files written before the fix hold the spin-flipped determinants |
| R-40 | `utilcsf.make_pair_ex_space_fast`: the sign flip of a reverse (vmo→dmo) pair move sat inside the per-determinant loop, so a CSF with n determinants was multiplied by (−1)^n instead of −1 | `docs/solved/PT_angle_investigation_review/CONSOLIDATED_REVIEW.md` B6; reproduced 2026-10-06: a 2-determinant seniority-2 CSF came out with no flip | flip once per pair after the loop; test `test_pair_ex_reverse_sign.py` — **FIXED** (2026-10-06, branch `sector-growth`) | latent: the review counted 0 reverse rows in the stored data. A reverse move needs a pool pair whose particle orbital is doubly occupied and hole orbital empty in the sampled CSF. The UCSF cache key does not encode this code (O-8), so a cache entry built through a reverse move would not be invalidated |
| R-41 | Cache warm-up sampled a fixed 1000 shots and failed with "Fewer shots than UCSFs" for windows with more states (N2 14o window 2-13: 1,486 states) | `docs/solved/handoff_2026-10-02_n2_14o_pilot.md`, Pilot results | the warm-up samples the experiment's smallest declared budget (`sqdlab/sweep.py`), tested — **FIXED** (`3de808b8`) | none (the cache was written before the failure) |
| R-42 | The report's PyCI FCI reference built an explicit sparse Hamiltonian and was killed at 4,008,004 determinants (109 GB after 22 min) | same handoff | `sqdlab/references.py` uses PySCF's matrix-free `direct_spin1` above `MATRIX_FREE_MIN_DETS = 1_000_000` (agrees with PyCI to 1e-9 Ha on 10o; cache tag v2 checks convergence) — **FIXED** (`3de808b8`) | none |
| R-43 | `--exploration` was split evenly over all rounds, not spent in round 1, so the 2026-10-04 narrow exploration grid never tested more initial exploration; slices smaller than the number of states went to the same states every round (O-15) | `docs/solved/2026-10-04_exploration_share.md`, "Defect found after the narrow run" | opt-in `--exploration_first_round` (since replaced by `--first_round_uniform_frac`); the spread data were deleted 2026-10-06; `--exploration` retired 2026-10-07 (accepts only 0; the round-1 share is `--first_round_uniform_frac`, plan rev 8) — **FIXED** for new runs | the narrow-grid exploration results (deleted) |
| R-47 | `main.py` passed `adaptation` to `adaptive_sample` twice (explicitly and inside the round-schedule options), so every adaptive run stopped with a `TypeError` before sampling; the unit tests called `adaptive_sample` and the schedule checks directly and missed it | the window 2-13 growth sweep's first launch (2026-10-07 03:07): 6 failed configurations | duplicate removed; end-to-end test `test_main_runs_an_adaptive_sample_end_to_end` runs `main.py` as a subprocess, with and without growth — **FIXED** (2026-10-07, branch `sector-growth`; introduced in `78587940`, fixed in the commit after it) | no data: the failed calls wrote failure records only, which the driver reruns |
| R-44 | Phantom sectors: an `--initial_sectors` entry not among the built sectors stayed in the active set and opened its neighbours a round early (O-17 a) | `docs/solved/plan_2026-10-06_unify_first_round_share.md` §3.1 | `_round_schedule` refuses an initial sector without states, in `main.py` before any CSF is built; growth is the explicit `--gradual_sector_growth`; tests in `test_first_round_uniform_frac.py` — **FIXED** (2026-10-07, branch `sector-growth`) | none found: every 14o growth block's initial sectors are in its senset (checked 2026-10-07) |
| R-45 | Under growth the approximate scorers (MLE, Good-Turing, block deflated PT) score a never-sampled state exactly 0 at β = 0, so a sector opened after round 1 was never sampled (O-17 b) | plan §3.2 | refused under `--gradual_sector_growth` whatever β is (`SCORERS_BLIND_TO_NEVER_SAMPLED_STATES`); tested for β = 0 and 0.5 — **FIXED** (2026-10-07, branch `sector-growth`) | none: the growth runs used exact PT and `uniform_sectors` only |
| R-46 | Old growth runs wrote `_step<k>` only when k ≠ 2, so a TOML that omitted `sector_expansions` or wrote `sector_step = 2` gave runs whose round files `sqdlab.rounds.match_file` dropped silently; the resume key had the same gap (O-17 c) | plan §3.3 | old growth rows read a missing expansions / step as 2 (registry), an old `_expand` file name without `_step` reads step 2 (`layout.parse_round_file`), and `config_to_key` fills the same; both TOML forms tested; new runs always write `_step` (and `--sector_expansions` is retired) — **FIXED** (2026-10-07, branch `sector-growth`) | round diagnostics of such runs were missing from earlier reports; they now match |
| R-48 | `seniority_truncated_ground_state` (`hamiltonians/N2_at_different_stretch_distances/14o/utils_gs_sector_seclection_cheating.py`) seeded Davidson at determinant 0; an `open_shell_patterns` mask that excluded it gave P H P x0 = 0, so it returned ECORE and an all-NaN vector, and the S² guard did not fire (`NaN > 1e-6` is False) | reproduced on a 6-orbital N2 FCIDUMP (hostile review, 2026-10-08) | seed at the allowed determinant with the lowest diagonal; `ValueError` on an empty mask (`75f73bfe`) | none found: N2 screens always keep the closed-shell pattern |
| R-49 | Same function: the preconditioner was diag(H) without the diagonal of the `spin_penalty * S^2` shift (M_S² + Ω/2 per determinant), as in `fci.addons.fix_spin_`; Davidson stalled on high-seniority states | Fe2S2 (10e,10o), Ω ≤ 10: not converged after 500 or 3000 iterations, ending 2.3 / 1.3 Ha above FCI; with the diagonal, exact FCI in 106 matvecs. Plausibly the "fix_spin_ stalls" of `hamiltonians/Fe2S2/FFP/fe2s2_22e16o_analysis.py` | diagonal added (`75f73bfe`); it still stalls when the lowest state is not a singlet (Fe2S2 (14e,12o), S = 3) | none: N2 truncated energies re-checked unchanged (2.50 Å Ω ≤ 4 and ≤ 6) |
| R-50 | Same module: neither `ground_state` nor `seniority_truncated_ground_state` checked Davidson convergence, and `ground_state` (direct_spin1) returned the lowest M_S = 0 state of any spin | hostile review, 2026-10-08 | `lib.davidson1` with a `RuntimeError` on non-convergence; `ground_state` uses direct_spin0 when n_α = n_β and raises unless ⟨S²⟩ < 1e-6; `max_space` / `max_cycle` / `max_memory` knobs (`75f73bfe`) | none found: N2 14o ground states are singlets (2.50 Å triplet 1.9 mHa above) |
| R-51 | `ucsf_support_residuals` (sector admission) built the PyCI operator with the candidate supports as rows and every determinant as columns, so it computed and stored the whole support × support block and kept only the bag columns | hostile review, 2026-10-15, real N2 14o 2.50 Å cache: 700 candidates, 193M stored entries of which 10.2M (5%) used, about 10 GB, 57 s; the 2.50 Å D_res 1e-8 run scored 1,341 candidates (660k rows) in round 2. Fits the swap and the first-launch reboot of the 14o study, not proven | the operator's rows are the smaller of the bag and the supports (`36785f52`); residuals identical to 0.0 on 300 candidates, 7× faster; tests against Helm sums for both layouts — **FIXED** (branch `sector-admission`) | none: cost only. The 14o sector-admission study was relaunched on the fix and finished 2026-10-16; a finished 1.10 Å cell rerun on the fix was byte-identical in all five output files, so the earlier cells were kept (`docs/solved/2026-10-15_n2_14o_sector_admission.md` §9) |
| R-52 | Split-spin solves (`standard_sqd.py`, `main.py --split_spins`) asked pyscf `SelectedCI` for one root: a sampled alpha × beta product space mixes spins, and when its lowest roots lie a fraction of a mHa apart the one-root Davidson does not converge in the 1000 iterations of R-38, which then raises | Fe2S2 RHF-basis (`reopt`) UCJ-SQD rerun of 2026-10-22 (option A of the UCJ report § 9): 16 of 60 split-spin configurations failed. 54 × 52 strings: two lowest roots 0.34 mHa apart (⟨S²⟩ 2.55, 1.98), one root stalls 0.22 mHa above the lowest; 150 × 150 strings: four roots within 1.8 mHa, four roots do not converge in 1000 iterations, eight do | the lowest of `SPLIT_SPIN_DAVIDSON_NROOTS = 8` roots, and only that root must converge (a higher one may not inside a cluster; the lowest agrees with a converged 3000-iteration solve to 1e-8 Ha); test `test_split_spin_roots_converge_where_one_root_does_not` — **FIXED** (2026-10-22, `05041e76`) | no reported number: the old Fe2S2 `reopt` split-spin rows were already marked biased by R-38; option A was regenerated (120 of 120 configurations); a solve that converged with one root gives the same lowest root. 2026-10-26: the N2 (10e,14o) split-spins-on UCJ-SQD record (2026-10-07, one root), rerun at 1e7 (replicate 1, reps 1-3) with 8 roots: same determinants, energies within 1e-8 Ha at 1.10 and 1.50 A, 1.1e-8 and 4.5e-8 Ha lower at 2.50 A (reps 1 and 3), so the record there sits marginally above the lowest root; against its 16 mHa error, not visible in any reported number. Its 1e8 rows (2026-10-26) use the 8-root solve (experiments/manuscript_datapoints_queue_2026-10-26) |
| R-53 | Score-driven rounds under b_min without a floor set a round's shots from scores below the run's resolution: from about 2^52 shots the float split of `_distribute_weighted` could miss the round's shots, past 2^63 the run failed with an `OverflowError` after hours of rounds | stored first run A7 (N2 14o 1.50 Å, b = 1): a round of 2.4e15 shots from a score of 1.1e-17; at about 1.1e17 shots the split was 6 shots off, at 8.1e15 one (recheck); scores [1e-2, 1e-3, 1e-20] at b = 1,000, or [1, 1e-310] at b = 10, crashed (review 2026-11-25) | `_shots_of_round` refuses a round past 2^63 − 1 shots (numpy's multinomial) or an infinite one and names the floor; `_split_score_driven_round` splits in exact integers (`_distribute_weighted_exactly`) above 2^40 shots (2^53 until 2026-12-01, see below) and wherever the float split misses the round's shots, and keeps the float split everywhere else (2026-11-26) | none: the grid runs all had floors. 2026-12-01 (review 2026-11-30, reproduced): the float split also misallocates between about 2^52 and 2^53 with the sum still right, so the fallback never fired: in 3,000 random rounds of 4.5e15 to 9e15 shots, 4 were off by more than one shot and 8 gave a shot to a zero-weight state (from 1e12 the float split differs from the exact one by one shot, in 7 of 3,000 cases, rising with the budget). Threshold lowered to 2^40, test `test_a_round_past_two_to_the_40_shots_is_split_exactly_and_gives_an_unfunded_state_nothing`. No stored record has a run total above 4.6e10 shots (text records of `experiments/`), so no stored draw changes |
| R-54 | Export file names of reachable configurations passed the 255-byte limit and main.py failed writing them after the last round | [2Fe-2S], b_min at b = 1e4 with a floor, `residual_norm_not_squared` without amplitude access, admission by √D_res: `scorer_diagnostics_...` 260 bytes; stored grid names already at 255 (review 2026-11-25) | `validate_arguments` refuses, before anything is built, a run whose export names pass 255 bytes (`export_file_stem`, `export_file_names_over_the_limit`; the stem has one definition, used by the writer too); `residual_norm` writes the token `res_norm` (owner, 2026-11-26); the (22e,16o) seed determinant (`_seeddet<string>`, 256 bytes) by the seed's name, `--seed_reference_name` (2026-12-06, O-63) | none stored; new `residual_norm` file names differ from stored ones by the token (sqdlab: O-46) |
| R-55 | The sweep driver gave main.py `--shots None` for the configurations without adaptive sampling of a call with the threshold rounds policy, and launched configurations main.py refuses under that policy (the bandit scorers, `uniform_sectors` without admission): failed records, relaunched on every resume | `--adaptive-sampling true,false` with `--rounds-policy until_energy_lowering_below_threshold`; `en_bandit_loo` under the threshold policy (review 2026-11-25) | the driver refuses the threshold policy unless `--adaptive-sampling` is `true` only; the two rules moved from `main.validate_arguments` into `adaptive_round_policies.round_policy_option_errors` (`allocation_scorer`, `sector_admission`), which both call (2026-11-26, uncommitted) | none |
| R-56 | `random_cr_sqd.py` appended rows of option-dependent columns under the file's first header (silently shifted columns), and a run without `--seed` recorded no seed | a pooled run then a default run into one `--output`: the default rows read with E = NaN (review 2026-11-25) | `append_rows` refuses a file whose header is not the rows' columns; the seed column records `SeedSequence(seed).entropy` (the given seed, or the entropy drawn), which repeats the run (2026-11-26, uncommitted) | none: the stored runs wrote one file per arm and passed seeds |
| R-57 | `lowest_root_in_product_of_strings` asked pyscf for eight roots of a product space of 16 determinants: the Davidson did not converge and the run failed (O-49); the first dense fallback (uncommitted) passed a column of `eigh`'s eigenvectors, a strided view, to PySCF's C contraction, which reads the buffer as contiguous | N2 1.10 Å, 4 × 4 strings: 4 of 36 UCJ calls exited 1 (2026-11-25); the fallback returned ⟨H⟩ = −84.52 Ha for U = {61, 91, 395, 539}, dense root −108.163535 Ha (2026-11-26) | dense solve up to 400 determinants when the eight roots do not converge, and for every penalized solve that small; contiguous vectors into PySCF (2026-11-26, uncommitted); test `test_where_the_eight_root_davidson_fails_on_a_4_x_4_space_the_solve_is_the_dense_root` | none: no stored run used the fallback (neither code state of the stored penalized runs has it); the random-CR runs launched before the contiguity fix are bit-identical after it |
| R-58 | `benchmark_after_every_round.round_values` merged the round tables' `E_ref` and `tol` into rows that already had them: the rows of an arm declared by experiment come from the run table, so the merge suffixed the columns and the next lookup raised `KeyError: ['E_ref', 'tol'] not in index`; arms by experiment (written 2026-11-26 for the ablations to come) had never been drawn | the first build of both grid reports with the ablation blocks crashed after 9 and 25 minutes (2026-11-26) | `round_values` drops the run table's `E_ref` and `tol` first (2026-11-26, uncommitted); test `test_an_experiment_arms_rows_may_carry_the_run_tables_reference_columns` | none: no stored report drew an arm by experiment
| R-59 | `benchmark_after_every_round.arm_runs` read a knob column of an experiment arm even when `data` held no row of that experiment, so a figure call without the ablation runs raised `KeyError: 'shots_per_round_policy_fixed_shots'`; it showed as a failing `test_the_policy_figure_draws_the_declared_arms_through_their_rounds` once the grid studies declared the ablation blocks (first reported here as a failure that exists without my edits: wrong, the stash had left the studies in place) | that test, 2026-11-26 | an experiment without runs gives an empty arm, skipped; the test draws the first block only; test `test_an_arm_of_an_experiment_without_runs_is_empty_and_not_an_error` (2026-11-26, uncommitted) | none
| R-60 | `error_bound.subspace_ground_energy` called `pyscf.lib.davidson`, which drops the converged flag, so an unconverged solve fed `E_adm_exact` and `E_samp_exact` of the error-bound analysis (`error_bound_runs.run_row`) without a sign | review 2026-11-30 (numerics reviewer, code path; checked by the coordinator: the solve with `max_cycle=1` returned an energy and no error) | `lib.davidson1` and a `RuntimeError` when the lowest root has not converged, as `standard_sqd.py` does; `max_cycle` is the module constant `SUBSPACE_SOLVER_MAX_CYCLE` (300, unchanged); test `test_subspace_solver_raises_when_davidson_does_not_converge` (2026-12-01) | none known: stored scalars were not recomputed; a solve that did not converge in 300 iterations now stops the analysis |
| R-61 | `main.refuse_a_cached_seed_built_with_donors` (O-55's guard) refused every cached seed entry with donor angles, also those of the current rule (`donors=seed_states`), which a multi-CSF seed with pairs makes. With the warm-ups and the cache lock (O-64) every run of such a cell reads the entry, so every one of them stopped | review 2026-12-07 (reviewer F1): N2 (10e,10o) 1.50 Å, `--initial_sectors 0-2 --theta_ref_seniority 0`, a first run `donor=709 donors=seed_states` exit 0, the same command on the warm cache exit 1 | the guard skips summaries with `donors=seed_states`; entries made before 2026-12-03 have no such field and stay refused. The guard test now fakes such an entry faithfully (donor angles, no field), and a unit test reads a current-rule entry with 683 donor angles. After the fix the warm run loads it (`source=cache`) and samples identical bytes (2026-12-07, uncommitted) | none: every stored `donors=seed_states` entry has donor = 0 (26 manifests) |
| R-62 | `sqdlab/setting_diagnostics.compute` took `bool()` of `states_ndets_match`'s per-state array (introduced by the 2026-12-06 seed-determinant change, which dropped the `.all()`), so the setting diagnostics of every run with more than one state raised `ValueError` | review 2026-12-07 (reviewer F2, reproduced with 3 states); `test_the_states_of_the_n2_runs_partition_the_space_and_their_weights_add_up` failed after the merge | `states_ndets_match` returns one bool for the run; its test covers several states (2026-12-07, uncommitted) | none: no report was regenerated between the merge and the fix |
| R-34 | Smaller historical fixes with little recorded detail: non-unique determinants with `--split_spins` (`162098bc`), line breaks when writing large determinants (`9e552d7f`), nuclear energy in the benchmarker (`a987fae2`), `select_ia_pairs` parallel bug (`53fcd366`, `ceacd85d`), UCSF/SD sampling mistakes (`05cee8fb`, `c543de2a`), `ModuleNotFoundError: utilcsf` (`92184144`) | commit subjects only | same commits | UNKNOWN |

Test-suite state on `main` (2026-10-22, `342a3195` plus the pending study and test changes, sweep data on disk): 710 passed,
3 skipped, none failed. `test_ucj_input_basis.py` was brought in line with the N2 split-spins UCJ experiment the owner declared on
2026-10-20 (it reads the FCIDUMPs' CCSD sidecars, no CCSD bundle).

Test-suite state, `sector-admission` at `36785f52` (2026-10-15, worktree): 569 passed, 56 skipped, 5 failed, all in
`test_sqdlab_report_revisions.py`, which needs data absent from the worktree (a clean checkout of the previous commit fails 10 there).

Test-suite state, `sector-growth` at `7e03684a` (2026-10-08, before the merge into `main`, sweep data on disk): 585 passed, 3 skipped, none failed.

Test-suite state, working tree of `sector-growth` (2026-10-07, after the round-1 refactor, with the sweep data on disk): 575 passed, 3 skipped, 1 failed (O-18).

Test-suite state, branch `csf-span-weight-threshold` (2026-10-08, worktree, sweep data linked in): 580 passed, 4 skipped, 1 failed (O-18);
without the data: 512 passed, 62 skipped, 11 failed (O-20).

Test-suite state on `main` (2026-09-30): 381 passed, 45 skipped in a fresh clone (sweep data and notebook summary
CSVs are not in git; three tests need an `FE2S2_FCIDUMP` env var); 423 passed, 3 skipped with the data on disk. Each commit of the
cleanup passed the full suite in a clean checkout. The earlier handoffs recorded 2, then 8, failures in
`test_per_csf_thetas.py` and 3 THETA-regex failures in `test_sweep_en_csf.py`; the 15-field schema update in
`09266bee` brought the tests in line with the code.

---

## 3. Known limitations (not bugs)

These are documented modelling choices or approximations; the repo shows no evidence that the code does something
other than intended.

- N2 (10e,10o) studies build seniorities 0-6 only (`senset = "0-2-4-6"`), which sets a floor of 0.340 and 0.163 mHa at 1.50 and 2.50 Å; N2 (10e,14o) builds seniorities 0-8, with a floor of at most 0.011 and 0.034 mHa (negative results D8).
- MP2 amplitude used directly as a rotation angle, degenerate pairs hard-coded to π/4 (`utilcsf.prepare_mp2_amplitudes_actmo`).
- Multi-pair over-rotation, ∏cos θ (`per_csf_thetas.py` docstring, "Known limitation").
- `en` oracle skips intruder candidates with Δ_i < `DIV_GUARD`; the 2×2 formula is documented and deliberately not
  implemented (`docs/adaptive_scorer_gauge_and_floors.md` §4).
- `diag_h1` indexes sorted H1 eigenvalues by unrotated orbital index; deprecated and harmless only when angles do not
  consume orbital energies (`docs/mp2_orbital_energy_policy.md`, `fcidump_orbene.py` docstring).
- `--rotate_orbitals` not implemented for `--split_spins` or MS2≠0 (explicit `NotImplementedError`).
- `--enforce_spin_symmetry` targets singlets only (`main.TOTAL_SPIN` other than 0 is refused) and needs spin-complete sets; λ = 0.2 Ha (1 Ha before 2026-12-17)
  is beaten by a spin-S root more than λS(S+1) below the set's lowest singlet, which raises (no automatic retry).
- Under `fixed_shots_to_highest_scored_state` (b_max) the top-scored state can get b + 1 shots in a round: the round's total is
  ⌈b Σ s_i/s_max⌉ (and 100 · 1.1 = 110.00000000000001 in floats), and the largest-remainder split can give the extra shot to the top
  state. 1,406 of 9,651 stored b_max runs have such a round, always b + 1 (review 2026-11-25); owner, 2026-11-26: left as it is.
  `fixed_shots_to_highest_scored_state_only` gives exactly b.
- UCJ has no spin completion, following the IBM paper (`sqdlab/PREFERENCES.md`†).
- `--from-samples` reprocessing needs a sidecar even for EN-CSF/uniform angles (requested `auto` behaviour,
  `docs/sqdlab_adversarial_review.md`†).

## 4. Suspicious but not established as bugs

- `main.py`: `theta_ref_seniority` silently defaults to Ω_max; the comment calls it a "code smell" and suggests
  failing instead. Behaviour matches the documented default.
  Under sector admission the default no longer builds a dense reference for a seed without a pair (O-55); with a paired seed it still
  does, now with a stderr warning, and `--seed_reference_determinant` avoids it (O-56, O-57).
- `main.py` `# didn't work` above the clairvoyant branch: no description of what failed (R-13 was fixed earlier).
- `pyci.sparse_op.get_element(i, j)` returns only the stored triangle; the repo only calls `(0, 0)`, which is safe
  (`docs/adaptive_scorer_gauge_and_floors.md` §1).
- The per-round `E0` in `round_summary_*.csv` is pre-enrichment and not comparable to the final energy; this is a
  definition, recorded to avoid repeating R-27.
- `notebooks/compare_fe2s2_en_per_csf.py`†: `groupby("csf_index")` → `groupby("occ_csf")` change marked "not
  independently re-run" (`docs/solved/2026-09-23_en_csf_reference_state_and_donor_coverage.md`).
- `utilcsf.make_pair_ex_space_fast`: when a pair combination is skipped ("MO … is not doubly occupied or empty"), the loop breaks
  but the partly modified determinants are still appended to the excitation space. Not traced to any result.
- `notebooks/on_picking_a_good_reference_state_v2.ipynb`†: early cells describe the pre-`d5f0eabf` `psi_ref`
  (stale numbers, print-only mismatch) (`docs/n2_stretched_spin_and_mp2_handoff.md`† §5).
