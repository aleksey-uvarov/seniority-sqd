# Bug ledger

Snapshot: 2026-09-29, HEAD `85592734`, dirty working tree (see `20_CODE__ARCHITECTURE.md`). Sources: git history
(230 commits), commit bodies, code comments, `test_suite/`, `docs/*.md`, `sqdlab/legacy/history.py`
(`CODE_CHANGES`), and one check run during this audit (O-1).

Rules used here:
- An item is listed as a bug only when there is evidence of wrong behaviour: a commit that says so, a measurement,
  a failing/regression test, or a reproduction. Design limitations and suspicious-looking code without such evidence
  go in §3 or §4, not in §1–2.
- "Data impact" says which stored results the bug can affect. Where the repo does not say, it is UNKNOWN.
- Status: FIXED (commit given), FIXED (uncommitted), OPEN, DISPUTED.

---

## 1. Open or unresolved

### O-1 Read-path determinant keys differ from enrichment keys; recorded dimension counts duplicates — OPEN (found in this audit)

- **What.** `main.read_sds_from_file` keys each determinant with `main._sd_to_decimal` = `(α_str << norb) | β_str`
  (`main.py:46`, used at `main.py:681`). `utilcsf.check_and_enrich_ucsf` keys the partners it creates with the
  big-endian integer of the interleaved vector (`int("".join(...), 2)`, `utilcsf.py:4452`), the same convention the
  sampling path uses (`utils_ferm.get_on_idx`). On the `--read_only --enrich_samples` path (`main.py:2028-2037`) the
  two conventions are mixed in one dedup dict, so a determinant that was both read from file and generated as a
  partner enters `unique_sds` twice. The `_sd_to_decimal` docstring claims the packing is "consistent with the rest of
  the codebase".
- **Evidence (reproduced 2026-09-29, current working tree).** On
  `experiments/N2_sweep/HF_orbitals_sample-only/n2_2_50/replicate_1/en_bandit_loo/Results_2.50A_stretch/sampled_sds_…_seed248489634_…_e3cc3dfa.txt`
  (1259 read determinants): 8109 keyed entries, 7173 distinct determinants, 936 duplicates; no determinant was lost.
  PyCI's `wfn.add_det` deduplicates (`len(wfn)` = 7173), so the **energy is unaffected**. The printed
  `===== unique SDs ====== … Total` (8109) is what the sweep driver stores as `Total SDs (pre-split-spins)`
  (`experiments/parameter_sweep_naive_grid_search.py:822`, `parse_sds_from_stdout`), and `sqdlab/load.py:102-103`
  uses that field as the subspace dimension.
- **Data impact.** Dimensions of post-processed (pp) runs with `--enrich_samples` produced with the current
  enrichment code would be inflated (13% on the file above). The stored record for this same file reports 7098
  (pp run of 2026-08-26, before the enrichment rewrite in `caf1c0ae`), so the size of the effect on historical data
  is UNKNOWN and needs a per-epoch check. Full-mode (sample + diagonalize in one call) runs use one convention and are
  not affected. Key collisions between two *different* determinants are possible in principle (both packings are
  bijections onto the same integer range) but did not occur on the tested file.
- **Why it happened (from history).** `_sd_to_decimal` was introduced as "BUG 1 FIX: was int(np.sum(sd_array))"
  (`main.py:681`), replacing a key that collided far more often (see R-17).

### O-2 No spin targeting in any diagonalization — OPEN

- **Evidence.** `docs/n2_stretched_spin_and_mp2_handoff.md` TL;DR 1: every 2.50 Å en-csf SQD energy is the wrong
  spin state (original Hamiltonian: 89 triplets, 9 quintets, 2 septets of 100; stabilized: 100 septets at
  11.75 mHa). The solver returns the lowest root of the sampled subspace (`main.py:2065`; round loop in
  `utils_sample_reallocation_optimized.adaptive_sample`).
- **Mitigation present.** `[SPIN]` on stderr and `spin_info` in pp JSONL rows; `--enrich_between_rounds` makes each
  round's ψ0 spin-complete but "not a singlet" (commit `caf1c0ae`).
- **Recommended fix in the repo.** H + λ(Ŝ²−S(S+1)) or several roots and pick the target S (handoff, "Recommended
  next steps" 1). Not implemented.

### O-3 Fe2S2 MP2 (`broken` orbital energies) runs all land on one energy — DISPUTED cause

- **Evidence.** Every MP2-RHF pp record reports −116.501403315 Ha although the sampled sets differ tenfold
  (`docs/adaptive_scorer_gauge_and_floors.md` §6 Caveats, "MP2-RHF pp energies are unusable"; memory note calls it a
  "pp bug"). Later documents identify this as the exact S=5 eigenstate, E = −116.50140331526612
  (`docs/sqdlab_orchestrator_handoff.md`, known problems; `docs/sqdlab_analysis_coverage.md`: 15.777 mHa, zero
  replicate spread). The sqdlab plan says to "report that, don't hide it" (`sqdlab/PLAN.md`).
- **Status.** The symptom is explained as convergence to a high-spin eigenstate (consistent with O-2), not as a
  post-processing code error, but no document records a root-cause test. That "MP2-RHF" and the `broken` condition
  are the same runs is inferred from the identical energy.

### O-4 Occupations assume M_S = 0 in `main.py` — OPEN (acknowledged limitation)

`occs = (NELEC//2, NELEC − NELEC//2)` with the comment "this is lo-key a bug, we shouldn't just assume spin zero"
(`main.py:2058`). The rotation path guards MS2≠0 with `NotImplementedError` and notes the base diagonalization "is
itself not MS2-aware" (`main.py:2083-2095`). All shipped systems are MS2=0, so no known data impact.

### O-5 MP2 near-degeneracy clip threshold: conflicting records — DISPUTED

- `b5916a3a` changed `near_degenerate_thrsh` 1e-4 → 1e-5 (`git show b5916a3a -- utilcsf.py`).
- `sqdlab/legacy/history.py` `CODE_CHANGES["mp2_clip_threshold"]`: "regression … 1e-4 is the intended value
  (manuscript)", `until=None`. `docs/sqdlab_orchestrator_handoff.md` repeats this.
- `sqdlab/PREFERENCES.md` ("MP2 clip threshold (confirmed 2026-09-27). The MP2 near-degeneracy clip is 1e-5 Ha.")
  and `docs/mp2_orbital_energy_policy.md` say 1e-5 is intended.
- Code today: 1e-5 (`utilcsf.py:897`, `:1048`). The latest-dated record (09-27) says 1e-5; the legacy tagger still
  marks affected MP2 rows as stale. One of the two records should be updated.

### O-6 Oracle-free scorers: zero is an absorbing state — OPEN (partly mitigated)

- **Evidence.** A state with zero shots has no new determinants, its score is exactly 0 by early return
  (`utils_sample_reallocation_optimized.py` `return 0.0` sites at `:997`, `:1113-1136`, `:1221-1225`), so it gets no
  shots again (with β=0, exploration=0). Fraction of exactly-zero scores at round 9: loo 99.2%, block 99.6%
  (`docs/old_investigations/adaptive_scorer_investigation_handoff.md`, E1(c)).
- **Mitigations added.** `--en_bandit_skip_unfunded` and the Good–Turing scorer (`447ad428`). Neither is shown to
  make the estimators beat uniform (see `31_RESULTS__NEGATIVE_RESULTS.md`).

### O-7 `en_bandit_block` leave-out signal is below float64 at realistic batch sizes — OPEN (design)

Removing 1–10 determinants changes the energy by ~1e-13 Ha or less at every tolerance 1e-4 … 1e-14
(`docs/old_investigations/adaptive_scorer_investigation_handoff.md`, Result 2, table 1b). Proposed fix (aggregate over a wider window
or larger batch) not implemented.

### O-8 UCSF cache does not invalidate on angle-code changes — OPEN (gotcha)

The UCSF key encodes inputs, not the implementation of `per_csf_thetas.py` (`docs/old_investigations/en_csf_theta_selfref_investigation_handoff.md`,
Gotchas). `CACHE_VERSION` is bumped manually (now 2, uncommitted).

### O-9 Rotation variational assertion fails at loose eigensolver tolerance — OPEN (documented, avoided)

3 of 24 configs at tol 1e-4/1e-6 raised `AssertionError` in `run_rotation_and_report`'s variational check; 5 more
at 1e-4 in the re-run (`docs/old_investigations/adaptive_scorer_investigation_handoff.md` Result 3; `…gauge_and_floors.md` §6).
"Do not loosen `eigensolver_tol` below 1e-8."

### O-10 Stale help text and docstrings — OPEN (documentation)

- `--adaptive_sampling_scorer` help still lists `product_space_en` and `string_novelty` (`main.py:1148-1149`),
  removed in `8aa8a0a7`; passing them raises `ValueError`.
- `main.fcidump_to_utilcsf` docstring: "Unused" (`main.py:88`), but it is called for `--orbene_source broken`.

### O-11 `format_fci_as_dataframe` wrong for nα ≠ nβ — OPEN (latent)

`wfn.to_occ_array()` pads the shorter spin row with index 0; `notebooks/utils_comparing_prob_dist.py:138-146` ORs
every entry into the bitstring, so bit 0 would be set spuriously (`docs/adaptive_scorer_gauge_and_floors.md` §1,
"Two related pyci traps"). All systems analysed are nα = nβ; no known data impact.

### O-12 sqdlab review items left open — OPEN (engineering)

Listed in `docs/sqdlab_adversarial_review.md` ("Open (deferred by decision)"): `store.read` returns an empty frame
for a misspelt CSV name; `sweep.cache_key` duplicates `main.py`'s key logic; `report` deletes its output
directories without a marker check; FCI cache location ignores `--output-dir`; some round files unmatched.

### O-13 Round files without seeds — OPEN (data)

N2 EN-CSF round files carry no seed and some replicate folders hold two samples with different seeds, so their
round diagnostics are skipped (`docs/sqdlab_analysis_coverage.md`, "Limits"; `results/n2/csv/round_issues.csv`).

### O-14 Uncommitted fixes — OPEN (process)

The UCSF-order determinism fix (R-1) and several other changes exist only in the working tree
(`git status`; `sqdlab/legacy/history.py` still has commit `"uncommitted"` for `ucsf_order_deterministic`).
Until committed, results cannot be tied to a commit.

---

## 2. Fixed (most important first)

| id | bug | evidence | fix | data impact recorded in repo |
|---|---|---|---|---|
| R-1 | UCSF pair order was a random draw: ARPACK started from a random vector and near-tied `improve` values reordered non-commuting pair rotations | Fe2S2: 144–153 of 512 states differed between cold runs; N2 MP2: 342 of 466 UCSFs differed by up to 0.12 in \|c\| (`docs/n2_stretched_spin_and_mp2_handoff.md` §7) | `select_ia_pairs_parallel.lowest_eigenpair`, `order_by_improvement`, `CACHE_VERSION=2` — **FIXED (uncommitted)** | every earlier UCSF-based result is one random draw of the pair order (tag `ucsf_order_deterministic`) |
| R-2 | pyci/Helm determinant sign-convention mismatch in the `en` oracle and `en_bandit_loo` | max\|Hc−E0c\| = 0.159 Ha at any tol; 84% of oracle couplings² off by >10% (`docs/adaptive_scorer_gauge_and_floors.md` §1) | `802f1d7a` (`pyci_to_interleaved_phase`; closed-form LOO); test `test_scorer_gauge.py` | all pre-09-14 `en`/`en_bandit_loo` results; Fe2S2 re-run: `en` modestly better, no ranking change (§6) |
| R-3 | Earlier diagnosis of R-2 as a float64 "round-off floor" | superseded by R-2 (§1 "Why it passed for round-off") | analysis corrected in docs | conclusions in `docs/old_investigations/adaptive_scorer_investigation_handoff.md` about `_sigma_d` round-off are wrong |
| R-4 | N2 1.50/2.50 Å FCIDUMPs built on an internally unstable RHF (saddle point) | 2.50 Å: −253 mHa lower RHF after following the instability; CCSD failed to converge (`docs/pt_angles_reference_choice.md` §2.1) | `af853509` (`--stabilize`); new FCIDUMPs in `…/minimal_example_no_cheating_orbenes_ensure_local_HF_stability/` | old and new 1.50/2.50 Å files are different Hamiltonians (active-space FCI +3.1 / +30.3 mHa); never pool them |
| R-5 | `psi_ref` searched in a larger CSF space than the one sampled | 2.50 Å `psi_ref` `2202220000` not sampled, overlap 0.002 with FCI, argmin tie (`d5f0eabf` body) | `d5f0eabf`, `752b740b` | en-csf angles before 09-24 |
| R-6 | Donor table built with `l_pair_ex=True` (regression window 09-21 → 09-24) | `sqdlab/legacy/history.py` `en_csf_donor_table` | reverted by `d5f0eabf` | en-csf runs in that window; also made two tests stop exercising the pool tier (§4) |
| R-7 | `psi_ref`'s own angles never reached the donor pool | 3055 → 285 discarded rows after fix (`docs/old_investigations/en_csf_theta_selfref_investigation_handoff.md` §2) | `_seed_donor_table_with_psi_ref` (`d5f0eabf`) | en-csf runs before |
| R-8 | Regression from R-7: seeded donor angles up to ~2.08 rad, violating the (−π/2, π/2) assumption | 201 donor rows on n2_2_50 (same doc §3) | clip to ±π/4 (`d5f0eabf`) | runs between the two changes (not re-run per the doc) |
| R-9 | `connected_donor_seniorities` one-directional | "silently starving every disconnected CSF down to the MP2 pool fallback" for low-seniority `psi_ref` (`447ad428`) | `447ad428` | en-csf with low-seniority reference |
| R-10 | en-csf pool pruned by MP2 amplitude magnitude | `1080cab1`: no-op at `--mp2_ampld_thrsh 0`, would corrupt otherwise | `1080cab1` + CLI rejects nonzero thresh (`main.validate_arguments`) | none known |
| R-11 | Seniority-2 spin enrichment dropped the sampled determinant (`recursive_flips` returned only the last flip generation) | 214 of 813 Ω=2 occupations spin-incomplete in an N2 2.50 Å pp set (`caf1c0ae`) | `caf1c0ae`, 19 tests | every pp result with `--enrich_samples` before 09-24 |
| R-12 | `--enrich_samples` silently skipped on the read-only and adaptive paths | `a8c58069` body (since `132a1fd` and `fe7cfd4`) | `a8c58069`; reworked in `1d0c236b` | runs between 2025-12-01 / 2026-03-10 and 2026-05-20 |
| R-13 | Clairvoyant allocation: key mismatch gave `n_shots=None` (→1 sample/state) and ignored `--clairvoyant_cutoff` | `2c88d515` body | `2c88d515` | "all cutoffs behaved identically" before 2026-02-19 |
| R-14 | Adaptive round-0 fallback used the prior instead of uniform | `e7fba64a` ("purely adaptive" runs silently used Boltzmann weights) | `e7fba64a` | adaptive runs before 2026-03-29 |
| R-15 | Failed round solve left a stale, wrong-length ground state for the next round; incremental chain not reset | `ac2d81ad` body | `ac2d81ad`; regression test in `test_scorer_gauge.py` | UNKNOWN |
| R-16 | `en_bandit_block` leave-out solve called without `tol=` (used pyci's default) | `docs/old_investigations/adaptive_scorer_investigation_handoff.md` "What was built" | `ce8462eb` (`_call_diagonalize`, `eigensolver_tol`) | block runs before 09-14 (regime A) |
| R-17 | Read-path determinant key was `int(np.sum(sd))` (collides for every determinant with the same electron count) | comment `# BUG 1 FIX` at `main.py:681`, present since `a1e7818e` | `_sd_to_decimal`; introduced O-1 | pp results before the fix; date UNKNOWN (fix predates 2026-07-18) |
| R-18 | Orbital energies from a closed-shell HF reconstruction, wrong for open-shell/active-space FCIDUMPs (Fe2S2) | `879a9ade` body | sidecar-first `fcidump_orbene.py` (`879a9ade`), fail-loud missing sidecar (`1eef9732`, `bcfcd8bf`) | Fe2S2 MP2 before 06-04; old path kept as `--orbene_source broken` |
| R-19 | FCIDUMP-input branch of `make_fcidump_and_ccsd.py` re-ran `mf.kernel()` and wrote integrals in a new HF basis | `docs/ucj_original_basis.md` ("Why reoptimization happened", `76611a59`) | `--freeze_orbitals` (`1d0c236b`); UCJ now rotated to the input basis (`sqdlab/prepare_ucj.py`, uncommitted) | UCJ Fe2S2 data used the reoptimized FCIDUMP (`experiments/FeS2/UCJ_SQD_CASSF_ROHF_orbenes/PROVENANCE.md`) |
| R-20 | `--freeze_orbitals` raised `NameError` (lost `dm = make_rdm1(...)` line) | `docs/n2_stretched_spin_and_mp2_handoff.md` "State of the tree" | `af853509` | none (crashed) |
| R-21 | Two different `Helm_between_CSFs` implementations used depending on call path | `79635540` body ("split-brain bug") | `79635540` | stated as behaviourally equivalent for `lrdm=False` |
| R-22 | `parse_csfs_from_stdout` read the last "Total # of CSF states" line (a donor sector's size) | `447ad428` body | read the first line | `num CSFs` field of en-csf JSONL rows before 09-19 |
| R-23 | Output filenames did not encode bandit window/β/tol/enrich/amp access, so runs overwrote each other's exports | `1d0c236b` body; comments at `main.py:1903-1938` | infixes added | `notebooks/n2_seniority_chemical_accuracy.ipynb` labels ambiguous joins |
| R-24 | Sweep passed `--adaptive-sampling` as a bare flag → exit 2 for every adaptive method | `a8a00f3c` | `a8a00f3c` | failed cluster runs (no data) |
| R-25 | Sweep crashed when all configs of a geometry were complete; replicate dir nesting; resume timestamp window | `8bf00e53`, `64369688` | same commits | none |
| R-26 | Resume key drift re-ran MP2-RHF `block`/`uniform` cells by accident | `docs/adaptive_scorer_gauge_and_floors.md` §6 Caveats | old files archived in `experiments/Fe2S2_sweep_pre_phasefix/` | mixed regimes; documented |
| R-27 | Notebook compared the pre-enrichment round `E0` with uniform's final energy | memory note of 2026-09-14; `…gauge_and_floors.md` §6 ("It is the same quantity in every pipeline") | notebook fixed to use `calculated_ground_state_energy` | an early "`en` behind uniform" reading was wrong |
| R-28 | Fe2S2 FCI reference taken from a spin-contaminated `direct_spin1` root | 4.6 µHa too high (`…gauge_and_floors.md` §6) | `direct_spin0` reference −116.5171803042 | errors quoted earlier understated by 4.6 µHa |
| R-29 | DMRG reported energy was the Davidson value, not ⟨MPS\|H\|MPS⟩; SZ-mode DMRG converged to quintet/septet at 2.50 Å | `docs/pt_angles_reference_choice.md` §2.3 | notebook uses ⟨H⟩ and SU2 mode | reference-state notebook only |
| R-30 | Nested multiprocessing deadlock in pair selection | `ba0f65c2`, `db4e0979`; design note in `select_ia_pairs_parallel.py` docstring | serial inner Hmat build | none recorded |
| R-31 | `construct_Hmat_CSFs_paral_triu` hung at seniority ≥ 6 | `f249ffd8` subject | `f249ffd8` | none recorded |
| R-32 | `env/` swallowed by a case-insensitive `ENV/` gitignore rule | `0c34529b` | same | none |
| R-33 | `generate_fcidump_sweep.py` launched a system `python3` without numpy | `af853509` | `sys.executable` | none |
| R-34 | Smaller historical fixes with little recorded detail: non-unique determinants with `--split_spins` (`162098bc`), line breaks when writing large determinants (`9e552d7f`), nuclear energy in the benchmarker (`a987fae2`), `select_ia_pairs` parallel bug (`53fcd366`, `ceacd85d`), UCSF/SD sampling mistakes (`05cee8fb`, `c543de2a`), `ModuleNotFoundError: utilcsf` (`92184144`) | commit subjects only | same commits | UNKNOWN |

Test-suite state: the handoffs record 2, then 8, pre-existing failures in `test_per_csf_thetas.py` plus 3 THETA-regex
failures in `test_sweep_en_csf.py` (`docs/old_investigations/en_csf_theta_selfref_investigation_handoff.md`;
`docs/n2_stretched_spin_and_mp2_handoff.md` "Tests"). On today's working tree all 405 collected tests pass
(3 skipped for a missing Fe2S2 FCIDUMP env var). Whether the fixture problem from `259d027c` was fixed or the tests
were adapted is visible only in the uncommitted diff of `test_suite/test_per_csf_thetas.py`.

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
- UCJ has no spin completion, following the IBM paper (`sqdlab/PREFERENCES.md`).
- `--from-samples` reprocessing needs a sidecar even for EN-CSF/uniform angles (requested `auto` behaviour,
  `docs/sqdlab_adversarial_review.md`).

## 4. Suspicious but not established as bugs

- `main.py:1599`: `theta_ref_seniority` silently defaults to Ω_max; the comment calls it a "code smell" and suggests
  failing instead. Behaviour matches the documented default.
- `main.py:1551` `# didn't work` above the clairvoyant branch: no description of what failed (R-13 was fixed earlier).
- `pyci.sparse_op.get_element(i, j)` returns only the stored triangle; the repo only calls `(0, 0)`, which is safe
  (`docs/adaptive_scorer_gauge_and_floors.md` §1).
- The per-round `E0` in `round_summary_*.csv` is pre-enrichment and not comparable to the final energy; this is a
  definition, recorded to avoid repeating R-27.
- `notebooks/compare_fe2s2_en_per_csf.py`: `groupby("csf_index")` → `groupby("occ_csf")` change marked "not
  independently re-run" (`docs/old_investigations/en_csf_theta_selfref_investigation_handoff.md` §1).
- `notebooks/on_picking_a_good_reference_state_v2.ipynb`: early cells describe the pre-`d5f0eabf` `psi_ref`
  (stale numbers, print-only mismatch) (`docs/n2_stretched_spin_and_mp2_handoff.md` §5).
