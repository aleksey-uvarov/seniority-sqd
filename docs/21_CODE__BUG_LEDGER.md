# Bug ledger

Snapshot: written 2026-09-29 against the working tree, updated 2026-09-30 for `main` after the repository cleanup
(fix commits below are `main` commits), and updated 2026-10-06 against the working tree of branch `sector-growth` (R-38 to R-43,
O-15 to O-19) 2026-10-07 (R-44 to R-47) and 2026-10-08 (R-48 to R-50, O-21); fixes marked "branch `sector-growth`" were committed there (`78587940` onward) and merged into `main` on 2026-10-08). Sources: git history, commit bodies, code comments, `test_suite/`, `docs/`,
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

- `--adaptive_sampling_scorer` help still lists `product_space_en` and `string_novelty` (`main.py`),
  removed in `8aa8a0a7`; passing them raises `ValueError`.
- `main.fcidump_to_utilcsf` docstring: "Unused" (`main.py`), but it is called for `--orbene_source broken`.
- `--en_bandit_window` and `--en_bandit_beta` help say they apply to `en_bandit_loo` and `en_bandit_block` only; `main.py` passes both
  to `en_bandit_loo_goodturing` too, and that scorer uses the window (checked 2026-10-06; the question was open in the 2026-10-03 handoff).

### O-11 `format_fci_as_dataframe` wrong for nα ≠ nβ — OPEN (latent)

`wfn.to_occ_array()` pads the shorter spin row with index 0; `notebooks/utils_comparing_prob_dist.py` ORs
every entry into the bitstring, so bit 0 would be set spuriously (`docs/adaptive_scorer_gauge_and_floors.md` §1,
"Two related pyci traps"). All systems analysed are nα = nβ; no known data impact.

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
(`docs/unsolved/2026-10-04_exploration_share.md`, "Defect found after the narrow run"). Left unfixed on purpose: changing it
changes round 1 against all existing data (rounds check, `docs/solved/handoff_2026-10-03_rounds_check_and_next_sweeps.md`).

### O-16 Paired statistics: ties — OPEN (analysis)

`sqdlab.stats.paired_effect`: (a) a contrast whose pairs are all tied gets p = 1.0 and stays in the Benjamini-Hochberg family (this
makes the q values of the other contrasts more conservative; every Fe2S2 MP2 contrast is such a case, O-3); (b) `win_rate` is
`(d < 0).mean()`, so ties count as losses. Listed in `docs/unsolved/handoff_2026-10-01_sqdlab_report_revisions.md` §6; checked
in the code 2026-10-06. Wrong-spin rows are included in every statistic (O-2).

### O-17 Sector growth: phantom sectors, never-funded opened sectors, round-file matching — FIXED (2026-10-07, branch `sector-growth`; R-44 to R-46)

From `docs/unsolved/plan_2026-10-06_unify_first_round_share.md` (approved, not implemented): (a) an `--initial_sectors` entry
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
sets `cores = 6` (`docs/unsolved/2026-10-06_n2_14o_window_floor_and_sector_growth.md`, Part 4). Cause not investigated.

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

### O-22 The UCSF warm-up spends hours on Python CSF matrix elements — OPEN (performance, 2026-10-09)

The UCSF generation of the window 0-13 study took 6,600-9,440 s per geometry (6 workers; everything else in the warm-up under 35 s). The
pair selection (`select_ia_pairs_parallel._process_one_csf`) builds, for every CSF and every candidate pair, the pair-excited CSF's
matrix elements with all nCSF CSFs through `utilcsf.Helm_between_CSFs` (a Python loop over both CSFs' determinants: 8.6 ms between two
seniority-8 CSFs, 0.09 ms against a seniority-0 one), then diagonalizes the enlarged matrix (0.03 s at 1,545), only to order the pairs
(`Ethrsh = 0` keeps every pair): about nCSF^2 x pairs calls, ~5e7 at N2 1.50 A. Fe2S2 (22e,16o) (30,827 states, up to 252 determinants
per CSF) would be far worse. Measured 2026-10-09 (single-call timings; a cProfile of the seniority <= 4 case was stopped after 35 min).
Proposed fix, same numbers: all CSF-CSF elements as C^T H C with the PyCI sparse determinant Hamiltonian (as `csf_span_screen.py`), and
the enlarged matrix's lowest eigenvalue from one base diagonalization plus a secular equation per added CSF; verify bit-for-bit pair
order against the three window 0-13 UCSF caches. It probably also removes O-19 (same worker pool). Until then the Trillium script
(`experiments/ref_scripts/run_n2_14o_window0-13_growth_trillium.sh`) warms the caches in a separate job, three at once at 9 workers.

### O-14 Uncommitted fixes — RESOLVED (2026-09-30)

Everything the shared working tree held is committed: the fixes on `main` (`09266bee` .. `f270c921`), the
investigations on the tag `investigations-2026-09-30`. `sqdlab/legacy/history.py` records `970c2eaa` for
`ucsf_order_deterministic`, keeping 2026-09-25 as the time the fix took effect in the working tree.

---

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
| R-23 | Output filenames did not encode bandit window/β/tol/enrich/amp access, so runs overwrote each other's exports | `1d0c236b` body; comments at `main.py` | infixes added | `notebooks/n2_seniority_chemical_accuracy.ipynb` labels ambiguous joins |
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
| R-41 | Cache warm-up sampled a fixed 1000 shots and failed with "Fewer shots than UCSFs" for windows with more states (N2 14o window 2-13: 1,486 states) | `docs/unsolved/handoff_2026-10-02_n2_14o_pilot.md`, Pilot results | the warm-up samples the experiment's smallest declared budget (`sqdlab/sweep.py`), tested — **FIXED** (`3de808b8`) | none (the cache was written before the failure) |
| R-42 | The report's PyCI FCI reference built an explicit sparse Hamiltonian and was killed at 4,008,004 determinants (109 GB after 22 min) | same handoff | `sqdlab/references.py` uses PySCF's matrix-free `direct_spin1` above `MATRIX_FREE_MIN_DETS = 1_000_000` (agrees with PyCI to 1e-9 Ha on 10o; cache tag v2 checks convergence) — **FIXED** (`3de808b8`) | none |
| R-43 | `--exploration` was split evenly over all rounds, not spent in round 1, so the 2026-10-04 narrow exploration grid never tested more initial exploration; slices smaller than the number of states went to the same states every round (O-15) | `docs/unsolved/2026-10-04_exploration_share.md`, "Defect found after the narrow run" | opt-in `--exploration_first_round` (since replaced by `--first_round_uniform_frac`); the spread data were deleted 2026-10-06; `--exploration` retired 2026-10-07 (accepts only 0; the round-1 share is `--first_round_uniform_frac`, plan rev 8) — **FIXED** for new runs | the narrow-grid exploration results (deleted) |
| R-47 | `main.py` passed `adaptation` to `adaptive_sample` twice (explicitly and inside the round-schedule options), so every adaptive run stopped with a `TypeError` before sampling; the unit tests called `adaptive_sample` and the schedule checks directly and missed it | the window 2-13 growth sweep's first launch (2026-10-07 03:07): 6 failed configurations | duplicate removed; end-to-end test `test_main_runs_an_adaptive_sample_end_to_end` runs `main.py` as a subprocess, with and without growth — **FIXED** (2026-10-07, branch `sector-growth`; introduced in `78587940`, fixed in the commit after it) | no data: the failed calls wrote failure records only, which the driver reruns |
| R-44 | Phantom sectors: an `--initial_sectors` entry not among the built sectors stayed in the active set and opened its neighbours a round early (O-17 a) | `docs/unsolved/plan_2026-10-06_unify_first_round_share.md` §3.1 | `_round_schedule` refuses an initial sector without states, in `main.py` before any CSF is built; growth is the explicit `--gradual_sector_growth`; tests in `test_first_round_uniform_frac.py` — **FIXED** (2026-10-07, branch `sector-growth`) | none found: every 14o growth block's initial sectors are in its senset (checked 2026-10-07) |
| R-45 | Under growth the approximate scorers (MLE, Good-Turing, block deflated PT) score a never-sampled state exactly 0 at β = 0, so a sector opened after round 1 was never sampled (O-17 b) | plan §3.2 | refused under `--gradual_sector_growth` whatever β is (`SCORERS_BLIND_TO_NEVER_SAMPLED_STATES`); tested for β = 0 and 0.5 — **FIXED** (2026-10-07, branch `sector-growth`) | none: the growth runs used exact PT and `uniform_sectors` only |
| R-46 | Old growth runs wrote `_step<k>` only when k ≠ 2, so a TOML that omitted `sector_expansions` or wrote `sector_step = 2` gave runs whose round files `sqdlab.rounds.match_file` dropped silently; the resume key had the same gap (O-17 c) | plan §3.3 | old growth rows read a missing expansions / step as 2 (registry), an old `_expand` file name without `_step` reads step 2 (`layout.parse_round_file`), and `config_to_key` fills the same; both TOML forms tested; new runs always write `_step` (and `--sector_expansions` is retired) — **FIXED** (2026-10-07, branch `sector-growth`) | round diagnostics of such runs were missing from earlier reports; they now match |
| R-48 | `seniority_truncated_ground_state` (`hamiltonians/N2_at_different_stretch_distances/14o/utils_gs_sector_seclection_cheating.py`) seeded Davidson at determinant 0; an `open_shell_patterns` mask that excluded it gave P H P x0 = 0, so it returned ECORE and an all-NaN vector, and the S² guard did not fire (`NaN > 1e-6` is False) | reproduced on a 6-orbital N2 FCIDUMP (hostile review, 2026-10-08) | seed at the allowed determinant with the lowest diagonal; `ValueError` on an empty mask (`75f73bfe`) | none found: N2 screens always keep the closed-shell pattern |
| R-49 | Same function: the preconditioner was diag(H) without the diagonal of the `spin_penalty * S^2` shift (M_S² + Ω/2 per determinant), as in `fci.addons.fix_spin_`; Davidson stalled on high-seniority states | Fe2S2 (10e,10o), Ω ≤ 10: not converged after 500 or 3000 iterations, ending 2.3 / 1.3 Ha above FCI; with the diagonal, exact FCI in 106 matvecs. Plausibly the "fix_spin_ stalls" of `hamiltonians/Fe2S2/FFP/fe2s2_22e16o_analysis.py` | diagonal added (`75f73bfe`); it still stalls when the lowest state is not a singlet (Fe2S2 (14e,12o), S = 3) | none: N2 truncated energies re-checked unchanged (2.50 Å Ω ≤ 4 and ≤ 6) |
| R-50 | Same module: neither `ground_state` nor `seniority_truncated_ground_state` checked Davidson convergence, and `ground_state` (direct_spin1) returned the lowest M_S = 0 state of any spin | hostile review, 2026-10-08 | `lib.davidson1` with a `RuntimeError` on non-convergence; `ground_state` uses direct_spin0 when n_α = n_β and raises unless ⟨S²⟩ < 1e-6; `max_space` / `max_cycle` / `max_memory` knobs (`75f73bfe`) | none found: N2 14o ground states are singlets (2.50 Å triplet 1.9 mHa above) |
| R-34 | Smaller historical fixes with little recorded detail: non-unique determinants with `--split_spins` (`162098bc`), line breaks when writing large determinants (`9e552d7f`), nuclear energy in the benchmarker (`a987fae2`), `select_ia_pairs` parallel bug (`53fcd366`, `ceacd85d`), UCSF/SD sampling mistakes (`05cee8fb`, `c543de2a`), `ModuleNotFoundError: utilcsf` (`92184144`) | commit subjects only | same commits | UNKNOWN |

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

- MP2 amplitude used directly as a rotation angle, degenerate pairs hard-coded to π/4 (`utilcsf.prepare_mp2_amplitudes_actmo`).
- Multi-pair over-rotation, ∏cos θ (`per_csf_thetas.py` docstring, "Known limitation").
- `en` oracle skips intruder candidates with Δ_i < `DIV_GUARD`; the 2×2 formula is documented and deliberately not
  implemented (`docs/adaptive_scorer_gauge_and_floors.md` §4).
- `diag_h1` indexes sorted H1 eigenvalues by unrotated orbital index; deprecated and harmless only when angles do not
  consume orbital energies (`docs/mp2_orbital_energy_policy.md`, `fcidump_orbene.py` docstring).
- `--rotate_orbitals` not implemented for `--split_spins` or MS2≠0 (explicit `NotImplementedError`).
- UCJ has no spin completion, following the IBM paper (`sqdlab/PREFERENCES.md`†).
- `--from-samples` reprocessing needs a sidecar even for EN-CSF/uniform angles (requested `auto` behaviour,
  `docs/sqdlab_adversarial_review.md`†).

## 4. Suspicious but not established as bugs

- `main.py`: `theta_ref_seniority` silently defaults to Ω_max; the comment calls it a "code smell" and suggests
  failing instead. Behaviour matches the documented default.
- `main.py` `# didn't work` above the clairvoyant branch: no description of what failed (R-13 was fixed earlier).
- `pyci.sparse_op.get_element(i, j)` returns only the stored triangle; the repo only calls `(0, 0)`, which is safe
  (`docs/adaptive_scorer_gauge_and_floors.md` §1).
- The per-round `E0` in `round_summary_*.csv` is pre-enrichment and not comparable to the final energy; this is a
  definition, recorded to avoid repeating R-27.
- `notebooks/compare_fe2s2_en_per_csf.py`: `groupby("csf_index")` → `groupby("occ_csf")` change marked "not
  independently re-run" (`docs/solved/2026-09-23_en_csf_reference_state_and_donor_coverage.md`).
- `utilcsf.make_pair_ex_space_fast`: when a pair combination is skipped ("MO … is not doubly occupied or empty"), the loop breaks
  but the partly modified determinants are still appended to the excitation space. Not traced to any result.
- `notebooks/on_picking_a_good_reference_state_v2.ipynb`†: early cells describe the pre-`d5f0eabf` `psi_ref`
  (stale numbers, print-only mismatch) (`docs/n2_stretched_spin_and_mp2_handoff.md`† §5).
