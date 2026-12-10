# Dense diagonalizations over exponentially large spaces: the review of 2026-12-04 and its fixes of 2026-12-06

**Status (2026-12-06; updated 2026-12-10).** Fixed and checked in the worktree `seniority-sqd-seed-configuration-and-review-fixes`;
applied to main's working tree on 2026-12-07 and committed on 2026-12-10 (ae205a2b, with R-61 and R-62). Ledger entries: O-38, O-55 to O-65 and R-54 in the [bug ledger](../21_CODE__BUG_LEDGER.md).
This page starts with the short version; the appendices hold the details and the evidence. Terms are defined in
[Appendix 0](#appendix-0-terms-evidence-folders-and-sources).

## Short version

### What the review found and what was done

| | Finding | What changed | Status |
|---|---|---|---|
| D1 | An admission run that omits its angle reference resolves it to Ω_max. A seed with a pair then diagonalizes H densely over every Ω_max CSF: 42,042 CSFs (14 GB) at N2 (10e,14o), 336,336 (905 GB) at (22e,16o). No stored run took this path | A seed determinant is its own angle reference, so that path never builds the dense reference. Without one, the old path stays and now warns | partly fixed (O-57) |
| D2 | At (22e,16o), seed "10" put 2,018,016 determinants (10.6 % of FCI) in round 1, whatever the shot budget | `--seed_reference_determinant` with `--seed_reference_name`: one determinant seeds admission. `aaaaa222222bbbbb` starts round 1 from 252 determinants | fixed (O-56, O-63) |
| D3 | `make_Uvec_full` built ≈ 1.5 GB of dense arrays nobody read at the (22e,16o) seed | built only on request (one legacy script) | fixed (O-59) |
| D4 | `[SPIN]` embedded the final state in an FCI-length vector: 31 s and 255 MB at (22e,16o) | ⟨S²⟩ on the subspace (`pyci_spin_square`); the printed value moves by at most 2.8e-14 | fixed (O-59) |
| D5 | A study that declares no pair order falls back to the dense energy-loop order | a stderr warning; every study declares its order | warned (O-58) |
| D6 | The state-preparation emulation: a dense `expm` per pair, zero-angle rotations, an unused determinant | zero-angle rotations skipped in the sector-local workers; the determinant dropped | partly fixed (O-60); O-38, O-61, O-62 open |
| D7 | Two seed-stage enumerations: a duplicate removal quadratic in the pair-placement products (≈ 660 s at 14o), and a pair screen that builds a full UCSF per (CSF, pair) (≈ 1,500 s at (22e,16o)) | a hash-based duplicate removal; a prefilter by the excitation space's own inclusion rule | fixed (O-60) |
| D8 | Four documents misstated sizes or costs | docs/20, the `per_csf_thetas.py` docstring and O-38 corrected | fixed, except the 12-03 handoff (corrected in Appendix 1, file not edited) |
| D9 | Six smaller gaps: no cache-key field for the seed-donor rule, no warm-up in pathway 1, a silent cache miss in sqdlab, `pyci_coupling_to_bag` without row blocks, a dead function, amplitude access on by default | the key field; warm-ups and a per-entry cache lock; a loud miss; 4,096-row blocks; the function removed. Amplitude access stays on (owner) | fixed (O-58, O-64) |

Two corrections to the review itself. H\|ψ_ref⟩ does dominate a round: the round loop extends the subspace operator
incrementally, so the operator build is not O(D N_e² n²) per round (Appendix 4). And `residual_outside_bag` spends its time in
PyCI's own operator build (98 of 138 s at N2 (10e,14o)), not in the per-block rebuild the review blamed (5 s).

### Speed-ups

Every output stays bit-identical. Wall time on the laptop, one process, unless stated.

| Change | System | Before → after |
|---|---|---|
| Seed stage, all changes together | N2 (10e,14o) 1.10 Å, seed "0" | 652 s → 18 s (× 36) |
| | (22e,16o), seed "10" | 1,497 s → 53 s (× 28) |
| Duplicate removal of pair placements | (22e,16o), one seniority-0 CSF | 678 s → 3.5 s |
| Pair selection with the prefilter | (22e,16o), seed "10" | 1,478 s → 32 s |
| Exact-PT diagonal energies, vectorized | N2 (10e,14o), 225,980 determinants | 3.33 s → 0.20 s |
| Round-residual cache hit | (22e,16o), a round of 8,008 scored states | 4.3 s → 0.00 s |
| Peak memory of the state build (D3) | (22e,16o) seed | 2.18 → 0.74 GiB |
| Cache lock: two runs that need one entry | N2 (10e,14o) seed stage | two builds → one; the second run waits 17.4 s and loads (≈ 0.4 GB saved) |
| Round 1 size (D2; a different seed, not the same computation) | (22e,16o) | 2,018,016 → 252 determinants |

The 10o headline cells gain nothing beyond timing noise (17-23 s per sample stage). Both "before" baselines, every row and its
evidence: [Appendix 3](#appendix-3-measured-speed-ups-and-memory-reductions).

### Nothing moved

Every stored result re-run on the final code replicates exactly:
- N2 (10e,10o) 2.50 Å headline: −108.75647749504711 Ha;
- [2Fe-2S] (10e,10o) headline: −116.51708201899827 Ha;
- a stored N2 (10e,14o) 1.10 Å admission cell: −109.11129818413892 Ha;
- the pathway-2 cell, the 14o and (22e,16o) seed cache entries, and the seed-determinant cells.

Floats are bit-identical and files byte-identical. The allowed differences are timing fields, ψ0-rebuild file names (matched
by content), the seed-name token, and `[SPIN]` printing `0.000000` where it printed `-0.000000`. The test suite fails the same
32 tests as before any edit; they read stored sweep data that the worktree lacks. 78 new tests pass.
[Appendix 6](#appendix-6-how-we-know-nothing-changed).

### What changes when you run the code

- **Seed determinant.** `--seed_reference_determinant STRING` (one character per spatial orbital: `2`, `a`, `b`, `0`) needs
  `--sector_admission_scorer` and `--seed_reference_name NAME`. It wins over `--initial_sectors` and `--theta_ref_*`, with a
  warning per ignored option.
- **Seed name.** Required, no default. File names carry `_<NAME>`, e.g. `_AF_seed`. At most 22 characters with the canonical
  (22e,16o) FCIDUMP name. Cache keys carry the determinant, never the name.
- **No repeated builds.** A run that needs a cache entry another process is building waits and loads it
  (`[CACHE] waited <s> s for <key>`). Lock files live in `<cache_dir>/.locks/`.
- **Warm-ups.** `main.py --build_the_ucsf_cache_entry_only`; sqdlab plans one warm-up per seed entry.
- **Warnings** for a study without a pair order and for D1's dense Ω_max reference.
- **Unchanged defaults.** Amplitude access stays on. Stored caches are found under their old keys.

Every option, rule and line format: [Appendix 7](#appendix-7-what-changes-for-a-user-of-the-code).

### Decisions (owner, 2026-12-06)

- The seed configuration wins over `--initial_sectors` and `--theta_ref_*` with a warning, never a refusal. The seed is a
  determinant string; there is no state file.
- Only speed-ups that keep every number bit-identical. D4's last-digit change is accepted.
- A short, explicit seed name replaces `_seeddet<determinant>` in file names.
- "We must avoid useless repeated work always": answered by the per-entry cache lock.
- The replaced warm-up test (`test_sector_admission_has_no_warmup`) was explained at the owner's request.

The request verbatim and the readings taken: [Appendix 8](#appendix-8-decisions).

### Open

- **O-65.** Every run recomputes the pair selection of each sector it admits, although it depends only on the sector and the
  pair settings. Cost unmeasured.
- **O-38.** The closed-form state preparation; it would remove most of the 14o seed stage (14 of 18 s), but changes last bits.
- **O-61, O-62.** Two small leftovers of D6.
- **`residual_outside_bag`.** Bounded by PyCI 0.6.1's operator build.
- **The ≈ 98 GB subspace operator** at (22e,16o) chemical accuracy (deferred by the owner).
- **One experiment cannot sweep two seed determinants**; that takes two experiments.

Why each is open: [Appendix 9](#appendix-9-open-items).

### Moving the work to main

Apply
[`phase6_consolidated_document/worktree_changes_tonight.patch`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase6_consolidated_document/worktree_changes_tonight.patch)
in main with `git apply`, copy the six new files listed beside it, and run the suite. `git apply --check` passes on main's
current tree. [Appendix 11](#appendix-11-moving-the-work-to-main).

### Where the details are

| Appendix | Content |
|---|---|
| [0](#appendix-0-terms-evidence-folders-and-sources) | terms, evidence folders, the documents this page replaces |
| [1](#appendix-1-findings-and-what-was-done) | each finding D1-D9 in full: problem, change, status, evidence |
| [2](#appendix-2-asymptotic-inefficiencies) | the seven asymptotic inefficiencies, before and needed cost |
| [3](#appendix-3-measured-speed-ups-and-memory-reductions) | every measured speed-up and memory reduction |
| [4](#appendix-4-cost-of-one-round) | what one round costs, measured |
| [5](#appendix-5-check-of-the-classical-cost-paragraph) | the check of the manuscript's classical-cost paragraph, with the LaTeX |
| [6](#appendix-6-how-we-know-nothing-changed) | the replication checks and the test suite |
| [7](#appendix-7-what-changes-for-a-user-of-the-code) | every new option, line and rule |
| [8](#appendix-8-decisions) | the owner's request verbatim, the readings, the answers |
| [9](#appendix-9-open-items) | open items and remaining caveats |
| [10](#appendix-10-where-the-sources-disagree) | where code, ledger, notes and the review disagreed, and how each stands |
| [11](#appendix-11-moving-the-work-to-main) | the patch, the files to copy, the steps |
| [12](#appendix-12-finding-the-seed-determinant-without-the-fci-state) | how the (22e,16o) seed determinant follows from high-spin ROHF; what was tried and what each gave (2026-12-07) |
| [A-I](#appendices-a-i-the-reviews-working-material) | the review's working material: how it ran, sizes, dynamic runs, call sites, evidence per finding, checks that hold, coverage gaps, the handoff, replication |

Inside the appendices, Appendix n is cited as §n.

---

# Appendices

## Appendix 0. Terms, evidence folders and sources

This document replaces two earlier ones: the review (written 2026-12-04, revised 12-05 and 12-06) and the overnight plan of
2026-12-06. It keeps the review's path, finding numbers D1-D9 and table items 1-7, because the ledger, docs/20 and the code
comments cite them. The run log of the fixes is
[`notes_overnight_2026-12-06.md`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/notes_overnight_2026-12-06.md).

**Terms.**

| Term | Meaning |
|---|---|
| sector | one open-shell pattern: every determinant whose singly occupied spatial orbitals are a given set. Its seniority s is the number of open shells. The sectors partition the FCI space. |
| pathway 1 (sector admission) | `--sector_admission_scorer`: states are built only for the seed and for the sectors admitted round by round. A diagonalization over an exponentially large space is not allowed here. |
| pathway 2 (fixed sectors) | the states of every sector of chosen seniorities are built before round 1. One CSF-basis diagonalization at the start is allowed. |
| pair placement | a CSF made from a sector's CSF by moving its electron pairs (doubly occupied orbitals) among the orbitals that are not open shells. A sector has C(n−s,(N−s)/2) of them, most at s = 0: 252 at (10e,10o), 2,002 at (10e,14o), 4,368 at (22e,16o). They span the sector's pair-excitation space. |
| UCSF | the state one emulated circuit prepares: a product of pair rotations exp(θ_ia G_ia) applied to a sector's CSF. Building it classically is "the emulation" of the state preparation. |
| seed; seed stage | the sector or determinant a pathway-1 run starts from; the work before round 1 (the seed's CSFs, its pair selection, its angle reference ψ_ref when a pair exists, its UCSFs). The seed stage is cached as one UCSF cache entry. |
| Ω_max reference | ψ_ref taken as the lowest eigenvector of H over every spin coupling of every open-shell pattern of the maximum seniority Ω_max: a dense CI in the CSF basis. |
| subspace (bag) | the determinants sampled so far, after spin completion. D is their number. |
| exact PT | the Epstein-Nesbet second-order score of a state, Σ_i ⟨i\|H\|ψ0⟩²/(E0 − H_ii) over the determinants i it lists outside the subspace, with exact couplings (method `en`). |
| D_res | a sector's squared residual norm, Σ_i ⟨i\|H\|ψ0⟩² over its determinants outside the subspace. Admission thresholds are stated on √D_res, in Ha. |
| warm-up | a call that only builds a cache entry, so the runs after it load the entry. |

**Evidence.** Evidence paths are in the study folder
[`experiments/seed_configuration_and_review_fixes_2026-12-06/`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/).
Its folders:

| Folder | What it holds |
|---|---|
| `baseline_runs_of_the_review_2026-12-05/` | the review's runs on the code before the fixes, under its dense-call logger: commands, stdout and stderr, logger output, samples, caches |
| `scripts_of_the_review/` | the review's logger and scripts (Appendix I) |
| `phase1_seed_configuration/` | the seed determinant: checks and comparisons, `fcidump_copy/`, the test-suite run before any edit |
| `phase2_review_fixes/` | D3, D4, D9, D1's explicit-reference warning, D5's warning |
| `phase3_speedups/` | the speed-ups: old-against-new checks, timings, the residual profile, the code before them (`before_phase3_code/`) |
| `phase4_final_replication/` | the replication set |
| `phase5_seed_name_and_no_repeated_builds/` | the seed name, the cache lock, the re-checks on the final code |
| `phase6_consolidated_document/` | the patch for main, regenerated with this document (§11) |

## Appendix 1. Findings and what was done

### D1. The dense Ω_max reference is reachable through flags (Medium; latent) — partly fixed (O-57)

- **Problem.** Under sector admission, omitting `--theta_ref_seniority` and `--theta_ref_hf` makes `main.py` resolve the angle
  reference to Ω_max. When a seed CSF has a selected pair, `seed_selection_and_reference` builds that reference. It is a dense CI in the CSF
  basis (`construct_Hmat_CSFs_paral_triu`, then `numpy.linalg.eigh`), over n_CSF = C(n,Ω_max) × 42 singlet couplings for Ω_max
  = 10. Its cost is O(n_CSF³) time and O(n_CSF²) memory: 42,042 CSFs (14.1 GB) at N2 (10e,14o) and 336,336 CSFs (905 GB) at
  (22e,16o). The angles are wasted. Pair excitations keep a seniority-0 seed at seniority 0, and H changes seniority by at most 4.
  So a seniority-10 reference has no matrix element with the seed. An explicit `--theta_ref_seniority` equal to Ω_max with a
  paired seed builds the same reference. `validate_arguments` accepted both. On H2O (8e,6o), 30 CSFs were diagonalized and all 8
  seed angles were then discarded. No stored run took the path: the N2 studies pass `theta_ref "0"`, and the [2Fe-2S] seed "10" has
  no pair.
- **The review proposed** (a) requiring `--theta_ref_*` under admission, or (b) refusing a multi-pattern Ω_max reference.
- **What changed.**
  - With `--seed_reference_determinant` (D2), the angle reference is the determinant itself: ψ_ref = \|ref⟩ and
    E_ref = ⟨ref\|H\|ref⟩. The donors are the seed states' own rows (O-55's rule). Nothing is diagonalized, and any
    `--theta_ref_*` is ignored with a warning.
  - Without the option, behaviour is unchanged, so old command lines replicate. Two stderr warnings were added. The first is
    printed once when admission resolves an omitted reference to Ω_max (`seed_reference_determinant.omega_max_reference_warning`).
    The second is printed just before a paired seed builds an explicit Ω_max reference (`explicit_omega_max_reference_warning`,
    passed to `seed_selection_and_reference` as `dense_reference_warning`).
- **Status: partly fixed.** The old path still builds the dense reference when asked to, now with a warning. The refusals were
  not taken: the owner's reading is that the seed configuration is the fix and old command lines keep working (§8).
- **Evidence.**
  - Tests `test_main_warns_once_when_admission_resolves_the_angle_reference_to_the_maximum_seniority` and
    `test_an_explicit_maximum_seniority_reference_warns_once_when_a_paired_seed_builds_it`.
  - The H2O run: `baseline_runs_of_the_review_2026-12-05/f1_h2o_default_theta_ref/`.
  - The explicit warning, printed through sqdlab and the driver:
    [`phase2_review_fixes/check_sqdlab_warm_up_through_the_driver.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase2_review_fixes/check_sqdlab_warm_up_through_the_driver.txt).
  - No stored admission study omits the reference, so the replayed cells print no new warning (§6).
  - docs/20 §3.3 still says the explicit case is not warned about; that sentence is stale (§10).

### D2. At (22e,16o) the seed set the size of round 1 (High for the (22e,16o) decision) — fixed by the seed determinant (O-56, O-63)

- **Problem.** Seed "10" is every seniority-10 pattern, C(16,10) = 8,008 sectors. Round 1 gives each seed state its fixed shots,
  and spin completion turns one shot into all 252 determinants of its spatial configuration. So round 1 holds 2,018,016
  determinants (10.6 % of the 19,079,424 of FCI) for any budget b ≥ 1. The round-1 sparse solve, the round-2 residual and the
  exact-PT pass scale with the molecule, not with the budget. The seed stage alone took 1,532 s on the base code.
- **What changed.** The option `--seed_reference_determinant STRING` takes one character per spatial orbital (`2`, `a`, `b`,
  `0`), over the CSF window or over every orbital of the FCIDUMP. The determinant's open shells are the seed sector. The seed
  state, before its pair rotations, is the determinant itself, and spin completion fills its spatial configuration. The option
  requires `--sector_admission_scorer` and a name, `--seed_reference_name` (§7). The determinants were chosen from the orbitals:
  - N2: `2222200000` (HF).
  - [2Fe-2S] (10e,10o): `aaaaabbbbb` (antiferromagnetic). Orbitals 0-4 are one iron's 3d. The exchange integrals (pq\|qp) are
    0.45-0.81 eV within {0..4} and within {5..9}, and at most 0.07 eV across. The studies' `af_blocks` say the same.
  - (22e,16o) CASSCF: `aaaaa222222bbbbb`. In the natural occupations, orbitals 5-10 hold 1.69-1.73 electrons, and orbitals 0-4
    and 11-15 hold 1.11-1.24. The exchange integrals are 0.55-0.89 eV within {0..4}, 0.51-0.89 eV within {11..15}, and at most
    0.025 eV between the blocks. The FCI orbital spin correlations confirm the blocks, and high-spin ROHF finds the same
    determinant without any correlated state (§12).
- **Result.**
  - (22e,16o): round 1 holds 252 determinants (1 drawn and 251 spin partners). Getting there took 1.2 s and 0.24 GB, up to
    round 1's spin completion. No round was solved, because the night's budget allowed none at (22e,16o).
  - N2 `2222200000` reproduces the stored `initial_sectors "0"` cell byte for byte.
  - [2Fe-2S] `aaaaabbbbb` gives the stored final energy bit for bit. It has the same 14 rounds and 86,039 shots, and the same
    148 sectors admitted in the same rounds. Round 1 draws 1 + 251 determinants, where the stored run drew 225 + 27. So the bag
    order differs, and the iterative round solves (tol 1e-8) give ψ0 within 7.5e-8 per coefficient in round 1 and 4e-9 later.
    Round energies agree within 1e-13 Ha, and admission and allocation scores to 9-10 significant digits. No decision moved.
- **Status: fixed for runs that pass the determinant.** Seed "10" behaves as before. The memory of the subspace operator at
  (22e,16o) chemical accuracy (≈ 98 GB) is untouched.
- **Evidence.**
  - [`phase4_final_replication/item6_fe2s2_22e16o_seed_determinant_round1/`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase4_final_replication/item6_fe2s2_22e16o_seed_determinant_round1/).
  - `phase4_final_replication/item7_*.txt`.
  - `phase1_seed_configuration/check2_seed_determinant_against_seed_sector.txt`.
  - `phase5_seed_name_and_no_repeated_builds/check1_*`, `check2_*`.

### D3. `make_Uvec_full` built dense arrays that nobody read (Medium) — fixed (O-59)

- **Problem.** `make_Uvec_full` built two (Σ pair placements) × (states) matrices and full-length per-state vectors. That is
  about 3·K·Σd·8 B for K states: 2 × 8,008² doubles at the (22e,16o) seed (≈ 1.5 GB), and tens of GB if an admission round
  built thousands of states. The review said every caller keeps only the UCSFs. It missed one reader: the legacy
  `experiments/legacy/prepare_UCSF.py` projects the full-space H with both matrices.
- **What changed.** The arrays are built only with `build_full_space_matrices=True`, which the legacy script now passes. Every
  other caller gets `(None, None, reference CSFs, UCSFs)`. The `len` asserts in `main.py` read element [2], which is still
  returned, so they did not need to change.
- **Status: fixed.** At the (22e,16o) seed, the call's traced peak fell from 2.175 to 0.741 GiB, with identical states (§3).
- **Evidence.**
  [`phase2_review_fixes/d3_make_uvec_full_memory_22e16o_seed.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase2_review_fixes/d3_make_uvec_full_memory_22e16o_seed.txt);
  `phase2_review_fixes/d3_n2_14o_1.10_seed_compare_entry_files.txt`.

### D4. The `[SPIN]` line embedded the final state in an FCI-length vector (Low-Medium) — fixed (O-59)

- **Problem.** `compute_spin_expectation` built a C(n,N_α)×C(n,N_β) vector and called PySCF `spin_square`. That builds RDMs over
  the full space: O(FCI) work on every run, 31 s and 255 MB at (22e,16o). Its 2×10⁷-element guard let (22e,16o) through.
  Above the guard, the line printed "skipped" without a warning.
- **What changed.** `main.spin_expectation_of_pyci_state` computes ⟨S²⟩ = ‖S₊ψ‖² on the run's own wave function
  (`orbital_rotation_utils.pyci_spin_square`), with PySCF's formula for 2S+1. It is linear in the subspace. The line format is
  unchanged, and it is printed for every active space.
- **Status: fixed.** The values agree with the old ones to rounding error (§6). One thing is visible: the old RDM formula gave a
  negative zero of order −1e-15, and the new one is a sum of squares. So 483 of 1,122 stored states print `<S^2>=0.000000` where they
  printed `-0.000000`. Parsed values are equal (−0.0 == 0.0), but a JSON record now holds `0.0` where it held `-0.0`.
- **Evidence.** [`phase2_review_fixes/d4_spin_old_against_new_stored_10o_final_states.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase2_review_fixes/d4_spin_old_against_new_stored_10o_final_states.txt),
  `d4_printed_differences.txt`, `d4_driver_parser_on_new_spin_lines.txt`.

### D5. Pathway 2 fell back to the dense energy-loop order (Low-Medium; an allowed class) — warned (O-58)

- **Problem.** When a study declares no pair order, the sweep driver and sqdlab pass `global_energy_lowering`. That order builds
  a dense H over every pool CSF, then solves a dense (n_pool + k)² matrix per (CSF, pair). At (22e,16o) the pool is 30,827 CSFs
  (7.6 GB). The two dense CSF-Hamiltonian builders (`construct_Hmat_CSFs`, `construct_Hmat_CSFs_paral_triu`) have no size check.
  These studies get the order because they declare none: `n2_10o_end_to_end`, `fe2s2_10o_end_to_end`, the fixed arms of
  `n2_14o_window0-13_end_to_end` and the `*_important_reruns` studies. Admission refuses this order, so pathway 1 is unaffected.
- **The review proposed** refusing such a study and adding a size check to the parallel builder.
- **What changed.** The fallback stays, so old records replicate. The driver prints one stderr warning per study
  (`warn_once_about_an_undeclared_pair_order`), and sqdlab one per experiment (`sqdlab.sweep.undeclared_pair_order_warning`).
  docs/20 §3.8 states the rule: every study declares its pair order.
- **Status: warned, not refused.** No size check was added, because the owner's request asked for the warning only (§8). The
  zero-angle rotations of this order remain open (O-61).
- **Evidence.** [`phase2_review_fixes/check_sqdlab_plans_of_stored_studies.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase2_review_fixes/check_sqdlab_plans_of_stored_studies.txt):
  `n2_10o_end_to_end`'s fixed-sector experiments print the warning. Tests are in
  `test_review_fixes_dense_arrays_spin_line_and_caches.py`.

### D6. The state-preparation emulation did dense work it does not need (Low; emulation only) — partly fixed (O-60; O-38, O-61, O-62 open)

- **Problem.**
  - Each pair rotation is a dense d×d `expm` plus a dense matmul, where d is the number of pair placements (up to 4,368 at
    (22e,16o)). That is O(d³) time and O(d²) memory per pair.
  - The code also took a determinant of the accumulated product that nothing read.
  - Pair selection built the identity rotation (θ = 0) and threw it away: 6,543 times in the N2 headline, and 960,960 times at
    the (22e,16o) seed.
  - `ucsf_diagonal_energies` builds one PyCI operator per admitted state, for energies no decision reads.
  - A closed form exists. The generator satisfies G³ = −G, so exp(θG)v = v + sin θ Gv + (1 − cos θ)G²v, at O(d) per pair.
- **What changed.** These keep outputs bit-identical:
  - The sector-local workers of `select_ia_pairs_parallel` (`_pairs_and_pair_excited_csfs`, `_pair_excitation_space_in_order`)
    now stop before the zero-angle rotation (`utilcsf.pair_excitation_space_and_generators_of_one_CSF`).
  - `make_and_apply_U_matrix` no longer takes the unused determinant. The per-angle determinant check stays.
- **Status: partly fixed.**
  - The energy-loop path (`_process_one_csf`) still rotates at zero angle (O-61).
  - `ucsf_diagonal_energies` stays (O-62). Its energies are written into every ψ0-rebuild cache file and returned on a hit,
    so dropping it would change those files.
  - The closed form (table item 2) stays open (O-38), because it changes last bits.
- **Evidence.** [`phase3_speedups/check_items5_6_pair_screen_old_against_new_part1.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase3_speedups/check_items5_6_pair_screen_old_against_new_part1.txt),
  `_part2.txt`, `_n2_10o.txt`. The final builds are identical in every case that ran them (the canonical CSFs; for every
  spatial configuration, the final builds took more than 20 min and were not run).

### D7. Two pathway-1 enumerations were slow, though neither is a diagonalization (Lower severity) — fixed (O-60)

- **Problem.**
  - *Duplicate removal of pair placements.* `make_pair_ex_space_fast` compared each product tuple of pair groups with every
    earlier one: Σ_k C(O,k)·V^{2k} for O doubly occupied and V empty orbitals. The output is only Σ_k C(O,k)·C(V,k) = d. This took
    668 s in the review's logged 14o seed stage of 694 s. It repeats for every admitted sector with few open shells.
  - *The pair screen.* `pairs_with_pair_excited_csfs` built a full UCSF per (seed CSF, pool pair) only to learn whether the pair
    applies. At about 1.5 ms per test, the (22e,16o) seed made 960,960 tests (1,506 s) and kept no pair.
- **What changed.**
  - *Duplicate removal:* `utilcsf.pair_combinations_without_repeated_orbital_sets` keys each combination by the (size, set) of
    its holes and of its particles. It keeps the first occurrence, in the same order.
  - *Pair screen:* `utilcsf.PairScreenOfOneCSF.group_can_excite` applies `make_pair_ex_space_fast`'s own inclusion rule first,
    now factored into `open_shells_of_the_reference` and `pair_enters_the_excitation_space`. It skips a (CSF, pair) whose
    excitation space is the reference alone. The skip is exact: with no pair included there is no hole and no particle orbital,
    so `max_nex = 0`, the space is the reference alone, and the screen never keeps such a pair.
- **Status: fixed, bit-identical.** The review had not checked windows that do not start at orbital 0. They are checked now:
  windows 2-13, 1-11 and 3-14.
- **Evidence.**
  - `phase3_speedups/check_item1_*.txt`.
  - `phase3_speedups/check_items5_6_pair_screen_old_against_new_*.txt`.
  - Test `test_prefilter_says_no_only_when_the_space_is_the_reference_alone`: 200 random 6-orbital determinants × every ordered
    pair.

### D8. Four documents misstated sizes or costs (Medium, because they shaped the handoff) — fixed, except the handoff

- **Problem.**
  - docs/20 §3.8 called the emulation "exponential in a sector's seniority only". Its dimension, C(n−s,(N−s)/2), peaks at s = 0.
    The same table said exact PT does "a lookup per listed determinant", leaving out the Slater-Condon diagonal it also computes.
  - The `per_csf_thetas.py` docstring called the Ω_max diagonalization "pure upside" and never stated its cost.
  - Ledger O-38 said "M determinants" where the basis is pair placements.
  - The handoff `docs/handoff_2026-12-03_seed_angles_without_dense_reference_and_review_of_dense_diagonalizations.md` (main's
    `docs/`) put a 1,001-CSF enumeration at `theta_ref "0"`. It is 1 CSF; 1,001 is the number of Ω_max = 10 patterns in 14 orbitals.
- **What changed.** docs/20 §3.8 now gives the dimension C(n−s,(N−s)/2) and "a lookup and a Slater-Condon diagonal per listed
  determinant". The docstring states the cost: 42 CSFs for one pattern, 42,042 (14 GB) at N2 (10e,14o), 336,336 (905 GB) at
  (22e,16o). Ledger O-38 now says pair placements.
- **Status.** Fixed, except the handoff, which was not edited. This section records its correction.

### D9. Smaller findings outside the dense question (Low) — fixed (O-58, O-64), amplitude access kept

| Finding | What changed | Status |
|---|---|---|
| Amplitude access is on by default (`--no_explicit_access_to_qsense_amplitudes` turns it off): a run that omits the flag gives the emulated UCSF probabilities to shot allocation | nothing in the code; docs/20 §3.8 and ledger O-58 record that the default stays and that every study declares `amp_access` | **kept** for backward compatibility (owner) |
| The UCSF cache key had no field for the seed-donor rule. A fixed-sector en-csf run with the seed's seniorities, in the same cache directory, would read the seed's angles (donors: the seed states only). The reverse was guarded only for donor > 0. No stored pair of studies collided | under admission, the en-csf UCSF key carries `en_csf_angle_donors = "seed_states"` (prefix token `__donors-seed_states`; `csf_ucsf_cache.ucsf_cache_key`, `main.seed_donor_rule`). No existing entry changes its key: `main.load_the_ucsf_cache_entry` (and `sqdlab.ucsf_states`) tries the new key first, then on a miss the key without the field. A fixed-sector run refuses an entry whose summary says `donors=seed_states` (`refuse_a_cached_entry_of_an_admission_seed`) | **fixed**. A changed key can only miss. New admission entries go under the new key, and the ψ0-rebuild file names of such a run follow it, since they hash the UCSF key. One overlap remains, as before: an admission run that finds no entry under the new key reads an older entry with the same fields. A fixed-sector run may have made that entry, and the old guard refuses it only when its donor tier is not empty |
| Pathway-1 sweeps planned no warm-up, so concurrent calls each rebuilt the seed stage (up to 6 × 3.4 GB at (22e,16o)) | `main.py --build_the_ucsf_cache_entry_only`, the driver's `--build-the-ucsf-cache-entry-only`, and `sqdlab.sweep.seed_stage_warmups` (one warm-up per seed entry). Two gaps were left: the driver alone with `--n-jobs` > 1, and a resumed sweep whose warm-up record is complete but whose entry was deleted. The per-entry lock closes both (O-64, §7) | **fixed** |
| sqdlab solved the CSF span on a cache miss, though its docstring says nothing uncached is computed | `sqdlab/ucsf_states.py` raises `StateCacheMiss` naming the entry, before `screen_csfs`. `csf_span_screen.span_weights_path` gives the file name | **fixed** |
| `pyci_coupling_to_bag` built one PyCI operator over every requested row, so its memory grew with rows × excitations. `residual_outside_bag` already works in blocks of 4,096 rows for this reason (O-43) | 4,096 rows per operator (`rows_per_operator`). SciPy's own `csr_matvec`/`csc_matvec` accumulate in the one-operator order, so the result is bit-identical | **fixed**. Memory not measured, neither before nor after |
| `project_onto_max_seniority` in the sweep driver had no caller | removed after a search of WT and the main folder (`.py`, `.ipynb`, `.md`) | **fixed** |

Evidence:
[`phase2_review_fixes/check_n2_headline_cache_made_before_the_donor_field_compare_with_phase1_check4_rerun.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase2_review_fixes/check_n2_headline_cache_made_before_the_donor_field_compare_with_phase1_check4_rerun.txt),
`check_sqdlab_run_states_under_both_keys.txt`, `check_n2_headline_after_a_warm_up_compare_with_the_fresh_cache_run.txt`,
`check_sqdlab_warm_up_through_the_driver.txt`, `check_sqdlab_plans_of_stored_studies.txt` and `d9_pyci_coupling_old_against_new.txt`,
all in `phase2_review_fixes/`; tests in `test_review_fixes_dense_arrays_spin_line_and_caches.py`.

## Appendix 2. Asymptotic inefficiencies

The review found seven places that cost asymptotically more than the right algorithm. Symbols: n active orbitals, N_e
electrons, D determinants in the subspace, G determinants outside the subspace that H couples to ψ0, d a sector's pair
placements, K active states, O and V the doubly occupied and empty orbitals available to pairs. The file:line references are to
the code at review time.

| # | Where | Cost before | Cost needed | Measured by the review | Status (2026-12-06) |
|---|---|---|---|---|---|
| 1 | Pair-placement duplicate removal, `make_pair_ex_space_fast` (`utilcsf.py:722-770`, the scan at `:740`) | each product tuple compared with all earlier ones: Σ_k C(O,k)·V^{2k} | Σ_k C(O,k)·V^k, with a hash set keeping the first occurrence; the output is Σ_k C(O,k)·C(V,k) = d | 668 s for 2,002 placements at the N2 14o seed (logged run); ≈ 14 min per closed-shell sector at (22e,16o) (from a fit) | **fixed**, bit-identical (D7): 658.3 → 0.265 s and 677.7 → 3.5 s (§3) |
| 2 | State-preparation emulation, `make_and_apply_U_matrix` (`utilcsf.py:463-556`) | dense `expm` and matmul per pair: O(d³) time, O(d²) memory | closed form, O(d) per pair | 225 `expm` at d = 2,002: 11.8 s at the N2 14o seed; ≈ 4 s per pair at d = 4,368 | **open** (O-38): equal only to round-off, so outside the bit-identical rule. The unused determinant was dropped (D6) |
| 3 | Per-block rebuild in `residual_outside_bag` (`utils_sample_reallocation_optimized.py:1139`) | each 4,096-row block rebuilds a wave function over all G generated determinants: O(D·G/4096), quadratic in D. Then PyCI builds the block's operator, linear in rows | O(G) once, plus the O(D N_e² n²) couplings | N2 (10e,14o), D = 225,980, G = 3.6M, 56 blocks: 120 s, against 25 s for one pass over the excitations. One rebuild: 0.20 s at G = 4.0M and 1.25 s at G = 19.1M; ≈ 9 min of rebuilds per round at (22e,16o) round 2 (493 blocks, estimated) | **not possible** with PyCI 0.6.1, and not the cost: the 56 rebuilds take 5.0 s, PyCI's operator build 97.9 s (§4) |
| 4 | Exact PT, `make_en_scorer` (`:1234-1340`; the diagonal at `:1306` comes before the coupling at `:1313`) | a loop step and a Python Slater-Condon diagonal for every listed determinant of every active state, coupled or not: O(Σ of active supports) | only the G coupled determinants: look the coupling up first and skip zeros | 0.060 ms per diagonal at (22e,16o), 0.015 ms at 14o; ≈ 2 min for round 1's 2.0M determinants, cached after that | **done another way.** Skipping uncoupled diagonals would change the recorded `skipped_by_guard` counts. Instead the same diagonals are computed vectorized, bit for bit (`utilcsf.energies_of_slater_determinants`, `fill_many`): 0.0147 → 0.0009 ms at 14o. The scaling is unchanged |
| 5 | Residual cache key, `round_residual_outside_bag` (`:1184`) | `psi0.tobytes()` copied and compared for every scored state: O(K·D) per round | O(1), keyed by round | ≈ 130 GB copied per round at (22e,16o) round 2: 8,008 states × 16 MB (estimated) | **fixed**. An O(1) hit for the same ψ0 and bag objects comes first, and the content key stays for anything else. Measured, the copies cost 4.3 s per round at D = 2,018,016 (§3) |
| 6 | `[SPIN]` FCI embedding (`main.py:650-685`) | O(FCI) | O(D·N_e²) on the subspace (`pyci_spin_square`) | 31 s and 255 MB at (22e,16o), once per run | **fixed** (D4) |
| 7 | `make_Uvec_full` arrays (`utilcsf.py:3456-3532`) | O(K·Σd) memory | nothing: never read | ≈ 1.5 GB at the (22e,16o) seed | **fixed** (D3) |

**The remaining items of the review:**
- *Large constants.* The pair screen's full UCSF per test is fixed (D7). `residual_outside_bag` still generates every
  excitation twice, once in `add_hci` and again in PyCI's operator.
- *Memory.* Each round's sparse operator stores O(D N_e² n²) couplings, about 98 GB at (22e,16o) chemical accuracy, where a
  matrix-free solve needs O(D). The owner deferred this, and it is unchanged.
- *Reachable only through flags.* D1's dense reference costs O((42·C(n,Ω_max))³), for angles that are discarded. It is warned
  about, not refused.

**Numbering.** The overnight plan numbered the speed-ups differently, and ledger O-60's list follows the plan, while its title
cites this table. The mapping:

| Plan item | This document |
|---|---|
| 1 | table item 1 |
| 2 | table item 3 |
| 3 | table item 4 |
| 4 | table item 5 |
| 5 | D6: 5(a) the zero-angle rotations, 5(b) the unused determinant, 5(c) `ucsf_diagonal_energies` |
| 6 | D7's pair-screen prefilter |

## Appendix 3. Measured speed-ups and memory reductions

Before → after, with exact equality of every output (§6). Times are wall-clock times on the laptop, one process, unless
stated. "Base code" means main's code before the fixes, as the review ran it.

The seed-stage rows give two "before" values, because two runs measured them:
- 693.8 s (14o) and 1,540.4 s ((22e,16o)): the review's runs of 2026-12-05 on the base code, under its dense-call logger.
- 652.2 s and 1,497.4 s: runs of 2026-12-06 with D3 in and no logger, just before the speed-ups. D3 does not touch the 14o seed,
  which has one CSF. The like-for-like comparison is the second, so the speed-up factors below use it.

**Time:**

| Change | System and quantity | Before | After | Evidence |
|---|---|---|---|---|
| Duplicate removal of pair placements (table item 1, D7) | N2 (10e,14o) 1.10 Å seed CSF (45 pairs, 2,002 placements): one `make_pair_ex_space_fast` call | 658.3 s (the scan alone 645.1 s). The review's logged seed stage spent 668 s in this function | 0.265 s (the hash alone 0.23 s) | [`phase3_speedups/check_item1_n2_14o.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase3_speedups/check_item1_n2_14o.txt) |
| | (22e,16o) seniority-0 CSF (55 pairs, 4,368 placements) | 677.7 s. The review's fit had predicted ≈ 14 min | 3.5 s | [`phase3_speedups/check_item1_22e16o.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase3_speedups/check_item1_22e16o.txt) |
| | (22e,16o) seniority-2 CSFs (40 pairs, 1,001 placements; 3 CSFs) | 2.5-2.6 s each | 0.046-0.057 s each | same file |
| | N2 (10e,10o) seed CSF (25 pairs, 252 placements) | 1.79 s | 0.008 s | `phase3_speedups/check_item1_random_and_n2_10o.txt` |
| Pair-screen prefilter (D7) | (22e,16o), 400 canonical seniority-10 CSFs × 120 pool pairs (0 kept of 48,000) | 74.31 s | 1.02 s | [`phase3_speedups/check_items5_6_pair_screen_old_against_new_part2.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase3_speedups/check_items5_6_pair_screen_old_against_new_part2.txt) |
| | N2 (10e,14o), 572 canonical CSFs × 91 pairs (7,517 kept of 52,052) | 29.43 s | 2.24 s | `..._part1.txt` |
| | N2 (10e,10o), 512 CSFs × 45 pairs (3,520 kept of 23,040) | 3.98 s | 0.83 s | `..._n2_10o.txt` |
| No zero-angle rotation in the sector-local workers (D6) | final pair-excitation build: N2 (10e,14o), 572 canonical CSFs | 47.01 s | 40.00 s | `..._part1.txt` |
| | N2 (10e,14o) window 2-13, 101 canonical CSFs | 15.31 s | 10.86 s | `..._part2.txt` |
| | (22e,16o): 60 CSFs in window 0-15, 60 in window 3-14, 400 seniority-10 CSFs | 2.24, 2.13, 0.59 s | 2.08, 2.02, 0.59 s | `..._part2.txt` |
| | N2 (10e,10o), 512 CSFs | 2.30 s | 2.43 s (no gain at this size) | `..._n2_10o.txt` |
| Seed stage, the items above together | N2 (10e,14o) 1.10 Å, seed "0", wall (`/usr/bin/time` real) | 693.8 s (base code, logger); 652.2 s (D3 in, no logger) | 18.0 s; 18.6 s in the final replication. A factor of 36 against 652.2 s | [`phase3_speedups/seed_stage_n2_14o_1.10/stderr`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase3_speedups/seed_stage_n2_14o_1.10/stderr); `baseline_runs_of_the_review_2026-12-05/n2_14o_1.10_seed/stderr`, `phase2_review_fixes/d3_n2_14o_1.10_seed/stderr`, `phase4_final_replication/item4_n2_14o_1.10_seed_stage/stderr` |
| | the same, pair selection with ψ_ref (the seed-stage script's `seed_pair_selection` line) | 675.6 s; 636.1 s | 3.0 s; 3.1 s | same files |
| | the same, UCSF build (the dense emulation, O-38) | 16.1 s; 14.7 s | 13.6 s; 14.1 s (unchanged) | same files |
| | (22e,16o), seed "10", wall | 1,540.4 s (base code, logger); 1,497.4 s (D3 in) | 52.6 s; 55.1 s in the final replication. A factor of 28 against 1,497.4 s | [`phase3_speedups/seed_stage_fe2s2_22e16o/stderr`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase3_speedups/seed_stage_fe2s2_22e16o/stderr); `baseline_runs_of_the_review_2026-12-05/fe2s2_22e16o_seed/stderr`, `phase2_review_fixes/d3_fe2s2_22e16o_seed/stderr`, `phase4_final_replication/item6_fe2s2_22e16o_seed_stage_seed_sector_10/stderr` |
| | the same, the script's own total (`[SEED] done`; it leaves out the imports, the cache save and the `--compare_cache` load) | 1,532.5 s; 1,490.1 s | 43.7 s; 45.3 s | same files |
| | the same, pair selection: all 960,960 (CSF, pair) tests now rejected by the prefilter | 1,518.1 s; 1,478.2 s | 31.7 s; 33.4 s | same files |
| Exact-PT diagonals, vectorized (table item 4) | N2 (10e,14o), the stored 225,980-determinant subspace | 3.33 s (0.0147 ms each) | 0.20 s (0.0009 ms each) | [`phase3_speedups/check_item3_diagonals_old_against_new.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase3_speedups/check_item3_diagonals_old_against_new.txt) |
| | (22e,16o), 100,000 random M_s = 0 determinants | 6.33 s (0.0633 ms each) | 0.67 s (0.0067 ms each) | same file |
| | N2 and [2Fe-2S] (10e,10o), all 63,504 M_s = 0 determinants each | 0.93 s; 0.93 s | 0.06 s; 0.05 s | same file |
| Round residual, an O(1) hit (table item 5) | one hit per scored state, D = 225,980 / 2,018,016, timed with the residual itself stubbed out | 0.0613 / 0.540 ms per hit: 0.49 / 4.32 s per round of 8,008 scored states | 0.0001 ms per hit: 0.00 s per round (two decimals) | [`phase3_speedups/time_item4_round_residual_key.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase3_speedups/time_item4_round_residual_key.txt) |
| A whole cell (not a controlled comparison) | stored N2 (10e,14o) 1.10 Å admission cell (arm B3, replicate 1), sample + post-processing | 170 s + 100 s (stored, the driver's `execution_time`, 2026-11-20, with a warm cache that held the seed entry) | 144.0 s + 89.8 s wall on a fresh cache, including the 17.4 s seed stage (ψ_ref 3.0 s, UCSFs 14.4 s). main.py's own `[TIMING] total` for the sample is 142.6 s, which ledger O-60 gives as 143 s | [`phase4_final_replication/run_item5_the_cheapest_stored_14o_admission_cell.log`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase4_final_replication/run_item5_the_cheapest_stored_14o_admission_cell.log), `scan_14o_admission_cells.txt`, `item5_n2_14o_1.10_admission_cell_B3_replicate1/sample.stderr` |
| The 10o cells (one run each) | sample stage: N2 (10e,10o) 2.50 Å headline, [2Fe-2S] (10e,10o) headline, N2 pathway-2 cell | 21 s, 24 s, 10 s | 17 s, 23 s, 6 s. Over the later runs: 17-21 s, 23-24 s, 6-7 s. The headline cells show no gain beyond timing noise | `phase3_speedups/run_the_three_10o_baseline_cells.log`; the runs in §6 |

**Memory and repeated work:**

| Change | System and quantity | Before | After | Evidence |
|---|---|---|---|---|
| D3 | (22e,16o) seed "10", the `make_Uvec_full` call, traced peak (tracemalloc) | 2.175 GiB, 4.9 s | 0.741 GiB, 4.5 s (−1.43 GiB, the ≈ 1.5 GB the three arrays held) | [`phase2_review_fixes/d3_make_uvec_full_memory_22e16o_seed.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase2_review_fixes/d3_make_uvec_full_memory_22e16o_seed.txt) |
| | the same, whole seed stage, max RSS / peak footprint (`/usr/bin/time -l`) | 3.41 / 4.15 GB (base code, logger) | 2.48 / 3.79 GB. Later runs of the same code gave 2.85 / 3.81 GB and 3.14 / 3.81 GB | `phase2_review_fixes/d3_fe2s2_22e16o_seed/stderr`; the seed-stage files above |
| | the same, the script's RSS after the UCSF stage | 2.34 GB | 1.52 GB | same |
| D4 | the `[SPIN]` line | 31 s and 255 MB at (22e,16o) (the review's measurement) | not measured at (22e,16o); 0.087 s (`[TIMING] spin_expectation`) for a 26,632-determinant N2 (10e,14o) final state | `phase4_final_replication/item5_n2_14o_1.10_admission_cell_B3_replicate1/pp.stderr` |
| Row blocks in `pyci_coupling_to_bag` (D9) | the coupling operator | one PyCI operator over every requested row | at most 4,096 rows per operator | not measured; bit-identical in 71 comparisons (`phase2_review_fixes/d9_pyci_coupling_old_against_new.txt`) |
| D2: a different seed, not the same computation | (22e,16o), round 1 | seed "10": 2,018,016 determinants, after a seed stage of 52.6-55.1 s at a max RSS of 2.85-3.14 GB | `aaaaa222222bbbbb`: 252 determinants; 1.2 s and 0.24 GB up to round 1's spin completion | [`phase4_final_replication/item6_fe2s2_22e16o_seed_determinant_round1/`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase4_final_replication/item6_fe2s2_22e16o_seed_determinant_round1/) |
| Cache lock (O-64) | two N2 (10e,14o) 1.10 Å seed-stage warm-ups started at once on one fresh cache | each process builds the entry (not measured; before the lock, `save_entries` kept the first writer) | one builds (18.8 s, 0.62 GB max RSS). The other waits 17.4 s, loads the entry (0.23 GB) and ends at 18.8 s as well. One build and ≈ 0.4 GB are saved; the wall time is not | [`phase5_seed_name_and_no_repeated_builds/run_two_concurrent_n2_14o_seed_stage_warm_ups.log`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase5_seed_name_and_no_repeated_builds/run_two_concurrent_n2_14o_seed_stage_warm_ups.log) |
| | two N2 (10e,10o) 2.50 Å headline sample stages started at once | both build (this seed stage costs 0.13 s for the reference and 0.06 s for the UCSFs) | one builds; the other waits 0.0 s (CSF entry) and 0.2 s (UCSF entry) | `phase5_seed_name_and_no_repeated_builds/check3_compare_concurrent_runs_with_runs_alone.txt` |
| | the driver alone, `--n-jobs 2`, two configurations sharing a seed entry | both build | one build per entry; the second waited 0.0 s and 0.2 s | `phase5_seed_name_and_no_repeated_builds/check4_driver_alone_two_jobs_main_folder_fcidump.txt` |

What the seed stage costs now: at N2 (10e,14o), 14 of the 18 s are the UCSF build. The review measured 11.8 s of it in 225
dense `expm` calls at d = 2,002. O-38's closed form would remove most of this, but it changes last bits. At (22e,16o) seed "10", the
remaining time is the CSF generation (10.7-10.9 s) and the prefiltered screen (31.7-33.4 s). Outside the script's total come
the imports, the cache save of 2,018,016 determinants and the `--compare_cache` load.

## Appendix 4. Cost of one round

The question is what dominates a pathway-1 round: H\|ψ_ref⟩ (the selection pass) or the subspace diagonalization. It was measured
on a stored N2 (10e,14o) 2.50 Å sample, spin-completed to D = 225,980 determinants, with PyCI and BLAS on 1 thread. The script
is `scripts_of_the_review/round_cost_split.py`. The input is
`experiments/N2_14o_sweep_window0-13_growth/…_growth_sectors0-2-4_even/2.50/replicate_1/en/…_56a2e195.txt`.

| Step | What it does | Time | Size |
|---|---|---|---|
| Cold build of the subspace operator | PyCI `sparse_op` looks up every single and double excitation of each of the D rows in a hash table | 25.4 s | 37,951,870 nonzeros (lower triangle and diagonal) |
| Extension by the last 10 % of the rows | `op.update` adds the new rows only | 2.29 s, 0.09 of the cold build | 22,598 rows |
| One H product | | 34.6 ms | |
| Singlet solve | ARPACK Lanczos (`eigsh`, k = 1, ncv = 20, tol 1e-8) on H + 1.0·S² | 3.84 s cold (122 products); 2.60 s warm (82 products) | E0 = −108.81479563 Ha |
| PyCI's own `op.solve` | | 3.40 s | the same E0 |
| S² matrix | rebuilt | 0.14 s | 2,693,452 nonzeros |
| The excitations of H\|ψ_ref⟩ | `pyci.add_hci` at ε = 0 | 25.45 s | G = 3,586,965 generated determinants |
| The code's H\|ψ_ref⟩ | `residual_outside_bag` | 120.41 s | |

**What follows.**
- **H\|ψ_ref⟩ dominates the round, as the manuscript says.** The extension and the warm solve take 4.9 s together, against
  25 s for one pass over the excitations.
  - The round loop never rebuilds. `make_pyci_diagonalizer` keeps the operator and calls `op.update`, which adds only the rows
    of the new determinants: O(ΔD N_e² M²) per round. This works because PyCI stores the lower triangle, so the old rows never
    change. Over all rounds, the builds add up to one build of the final subspace.
  - Only a small fraction of the excitations land inside the subspace: 335 of 2,835 per row here. A lookup costs about 40 ns
    and a multiply-add about 0.5 ns.
  - This is an empirical statement, not a bound. nnz is also O(D N_e² M²) in the worst case, and the number of products
    multiplies it.
- **Correction (2026-12-06, table item 3): the code's H\|ψ_ref⟩ is slow because of PyCI's operator build, not the per-block
  rebuild.**
  - A profile of the same subspace with a fixed random ψ0, with timers around each step (1 thread), gives 138.2 s in total:
    - `add_hci` with `to_det_array`: 29.8 s;
    - 56 blocks of 4,096 rows, made of the wave-function rebuild (5.0 s), `concatenate` (0.2 s), the PyCI operator build
      (97.9 s), extraction (2.7 s) and `csc_matvec` (1.2 s).
    - The blocks hold 571,363,940 nonzeros.
  - The 120.41 s above and the 138.2 s are separate measurements of the same call.
  - The operator build is linear in rows: 0.027 s per 64 rows, 0.215 s per 512, 1.78 s per 4,096 and 7.55 s per 16,384. That
    scaling was measured by `sparse_op_rows_scaling.py`, which is kept only in the review's scratch folder (Appendix I).
  - So the quadratic term is the 5.0 s of rebuilds, 3.6 % here. It grows with G/4,096 per block: about 1.25 s per block at
    (22e,16o), and about 9 min per round over 493 blocks of a 2.0M-determinant subspace (estimated).
- **The rebuild cannot be removed with PyCI 0.6.1.**
  - `pyci.sparse_op(ham, wfn, nrow, ncol)` takes its rows from the first `nrow` determinants of the wave function, with no
    offset.
  - A wave function cannot reorder its determinants.
  - `sparse_op.update` refuses rectangular operators, and it would keep every earlier row (the 9.7 GB of O-43).
  - A gain needs an operator with a row offset, or a coupling generator of our own.
- **Profile evidence.**
  [`phase3_speedups/profile_residual_outside_bag_14o_before.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase3_speedups/profile_residual_outside_bag_14o_before.txt),
  made by `profile_residual_outside_bag_14o.py`.

## Appendix 5. Check of the classical-cost paragraph

This is the review's check of the owner's manuscript paragraph, as corrected on 2026-12-06. A note on what changed since
follows it.

The bound is right: H|ψ_ref⟩ has at most O(D N_e² M²) nonzero entries, and no more than the FCI dimension. The comparison
with an exhaustive CIPSI step is also right: the code does exactly that step (`pyci.add_hci` at ε = 0). Heat-bath
screening would make the squared residual norms and the PT scores approximate. So the HCI sentence describes HCI, not an
option SQuAD uses now. Four points need changes.

1. **Keep the claim that H|ψ_ref⟩ dominates the round, and say why.**
   - A from-scratch build of the subspace Hamiltonian costs O(D N_e² M²) too: PyCI's `sparse_op` looks up every single and
     double excitation of each of the D rows in a hash table. So the claim needs its reason.
   - The reason is that the round loop never rebuilds. `make_pyci_diagonalizer` keeps the operator and calls `op.update`, which
     adds only the rows of the new determinants: O(ΔD N_e² M²) per round. That works because PyCI stores the lower triangle, so
     the old rows never change. Over all rounds, the builds add up to one build of the final subspace.
   - The solve is ARPACK Lanczos (`eigsh`, k = 1, ncv = 20, tol 1e-8) on H + 1.0·S², at O(n_mv · nnz) per round. Only a small
     fraction of the excitations land inside the subspace: 335 of 2,835 per row at N2 (10e,14o).
   - Measured on a stored N2 (10e,14o) 2.50 Å subspace of 225,980 determinants: adding the last 10 % of the rows took 2.3 s,
     the warm-started solve took 2.6 s (82 products of 35 ms) and the S² matrix took 0.14 s, against 25 s for one pass over
     the excitations. A lookup costs about 40 ns, a multiply-add about 0.5 ns.
   - This is an empirical statement, not a bound: nnz is also O(D N_e² M²) in the worst case, and n_mv multiplies it.
2. **The diagonal H_ii must be updated from the parent.**
   - A direct Slater-Condon diagonal costs O(N_e²) per determinant, which makes the pass O(D N_e⁴ M²).
   - First, store the parent's orbital sums F_j(x) = h_xx + Σ_{k∈j} V_xk, with V_xy = ⟨xy|xy⟩ − ⟨xy|yx⟩. That costs O(N_e M) per
     parent.
   - Then every child costs O(1): for i = a†b†qp|j⟩, H_ii = H_jj − F_j(p) − F_j(q) + V_pq + F_j(a) + F_j(b) − V_ap − V_aq −
     V_bp − V_bq + V_ab.
   - With that update the bound holds.
3. **Sum the squares by sector.** G^add_α is the sum of ⟨i|H|ψ_ref⟩² over the sector's determinants, the squared residual norm
   the code calls D_res. A plain sum of the entries is a different quantity, and its terms cancel.
4. **Say "outside the current subspace", not "not sampled".** Spin completion puts determinants that were never sampled into
   the subspace. The code excludes them, as it should.

A wording point as well: the product's work counts (parent, excitation) pairs, not the distinct nonzero entries of the result.
Many parents reach the same determinant, so the result can have far fewer nonzeros. The bound is the same.

**The implementation exceeds the bound in two places:**
- Item 3 of the table, whose rebuilds are quadratic in D (5 s of 138 s at 14o; PyCI's operator build, linear, is the rest).
- Item 4, whose work grows with the size of the active sectors rather than with the coupled determinants.

Item 5 adds an O(K·D) term per round. It is wasteful, but it stays below the bound at the current sizes.

**A rewrite that keeps your structure:**

```latex
\textbf{Classical cost}: Since SQuAD relies more on classical processing than other SQD methods, we need to make sure those
costs stay competitive. The cost of a round is dominated by computing $\hat H\ket{\psi_{\text{ref}}^{(r)}}$, which visits
every single and double excitation of the $D$ determinants of $\ket{\psi_{\text{ref}}^{(r)}}$ at a cost of
$\mathcal O(DN_e^2M^2)$; the resulting vector has at most that many nonzero entries, and never more than the dimension of the
FCI space. The round's own diagonalization costs less: the subspace Hamiltonian is extended by the rows of the newly added
determinants only, and the Lanczos solve needs about a hundred sparse products over the couplings inside the subspace, a
small fraction of all excitations. One pass through $\hat H\ket{\psi_{\text{ref}}^{(r)}}$ computes every score of the round. Each entry $i$ outside the current subspace holds $\bra i\hat H\ket{\psi_{\rm ref}^{(r)}}$,
so the pass can 1) sum the squared entries by sector, which gives $G^{\rm add}_\alpha$, and 2) sum
$\bra i\hat H\ket{\psi_{\rm ref}^{(r)}}^2/(\hat H_{ii}-E_{\rm ref}^{(r)})$ by sector, where $\hat H_{ii}$ is updated from the
diagonal element of the parent determinant in $\mathcal O(1)$ operations after storing $\mathcal O(N_eM)$ orbital sums per
parent. The selection step therefore has the worst-case cost of an exhaustive CIPSI step, although heat-bath screening makes
HCI cheaper in practice~\cite{holmesHeatBath2016}. This bound does not include the final diagonalization, which may or may
not be the bottleneck.
```

**What has changed since the check.**
- Item 5 is fixed: one O(1) lookup per scored state, and one copy of ψ0 per round.
- Item 4's diagonals are vectorized and 16 times faster per determinant at 14o. They are still computed for every listed
  determinant, so item 4 still exceeds the bound.
- Item 3's rebuilds stay (§4).
- The code does not yet update H_ii from the parent (point 2). It computes each diagonal directly, now vectorized. Point 2
  describes what the rewrite's bound assumes.

## Appendix 6. How we know nothing changed

**The rule.** Every change except D4 keeps the following byte-identical, or array-equal by exact equality: sampled determinants,
round histories, round ψ0, scorer diagnostics, shot allocations, state tables, admitted sectors, final states, rotated FCIDUMPs,
final energies (compared by `repr`) and UCSF cache contents. Old functions were loaded from copies of the code before each change
and compared with the new ones, never against a tolerance.

**Allowed differences, and why each is harmless:**
- *Timing fields*: the timing columns of the round summary (`rebuild_seconds_*`, and `rebuild_cache` hit or miss), and the
  ordering time in `pair_selection.pkl` (`/pair_order_record/timings_s/ordering`).
- *ψ0-rebuild file names.* They hash the UCSF key, and the copied baseline folder lost their write order, so they are paired by
  content (`match_psi0_rebuilds_by_content.py`: every field equal but `seconds_*`).
- *The UCSF key's donor field* `en_csf_angle_donors: seed_states` for admission runs on fresh caches (D9). The content is
  identical.
- *The seed-name token* in file names (`_sectors0_` becomes `_HF_seed_`, and `_sectors10_` becomes `_AF_seed_`), and the key
  fields `seed_reference` and `theta_ref_seniority: None` of seed-determinant runs.
- *D4's printed `<S^2>=-0.000000`*, which becomes `0.000000`.
- *`[THETA_REBUILD] … cache=miss`* where a stored run on a warm cache printed `hit`.

**Code state.** "Final" is the worktree at the end of the night, equal to the patch of §11. "Before the lock" is the same code
without the cache lock and the seed name. Those two only touch the cache get-or-build path and the file names. In the table,
`phase5…` stands for `phase5_seed_name_and_no_repeated_builds`.

| Cell | Energy (Ha) | Compared with | Result | Code | Evidence |
|---|---|---|---|---|---|
| N2 (10e,10o) 2.50 Å headline, replicate 1 (exact PT, ε1 1e-12 Ha, admission at √D_res > 1e-3 Ha, b = 1e4 shots), sample + post-processing, fresh cache | −108.75647749504711 | the stored record; the review's baseline run; every earlier code state | all identical: `[ROUNDS] rounds=27 shots=1096794`, the `[SPIN]` line identical, 4/4 ψ0 rebuilds matched by content | final | [`phase5…/check5_n2_headline_compare_with_phase4_item1.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase5_seed_name_and_no_repeated_builds/check5_n2_headline_compare_with_phase4_item1.txt); `phase4_final_replication/item1_compare_with_the_stored_record.txt`, `item1_compare_with_the_baseline.txt`, `item1_psi0_rebuilds_matched_by_content_with_the_baseline.txt` |
| [2Fe-2S] (10e,10o) headline, replicate 1, b = 1e3 shots | −116.51708201899827 | the same | all identical, 5/5 rebuilds matched | final | `phase5…/check5_fe2s2_headline_compare_with_phase4_item2.txt`; `phase4_final_replication/item2_*.txt` |
| N2 (10e,10o) 2.50 Å pathway-2 cell (fixed sectors 0-2-4-6, CSF-span screen 1e-12, 1e4 shots), sample | — | the baseline | all identical, with the same keys (no admission, so no donor field) | final | `phase5…/check5_n2_pathway2_compare_with_*.txt`; `phase4_final_replication/item3_*.txt` |
| N2 (10e,14o) 1.10 Å seed stage, seed "0" | — | the baseline entry | the same key `…__fef28eba`; `dets.npy`, `coeffs.npy` and `manifest.json` byte-identical; `pair_selection.pkl` differs in its ordering time only | before the lock. The same entry was rebuilt on the final code by the lock check, and is identical | [`phase4_final_replication/item4_compare_entry_files_with_the_baseline.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase4_final_replication/item4_compare_entry_files_with_the_baseline.txt); `item5_seed_entry_against_item4.txt`; `phase5…/check3b_shared_seed_entry_against_phase4_item5.txt` |
| Stored N2 (10e,14o) 1.10 Å admission cell, end to end, fresh cache. Study `n2_14o_window0-13_rounds_and_shots_decided_during_the_run`, arm B3: b_min = 10 shots, score floor 1e-6 Ha, ε1 1e-4 Ha, √D_res > 1e-3 Ha, exact PT, spin targeting, π/5 cap, Fermi-level pair order; replicate 1, seed 2213607565. Chosen as the cheapest replayable admission cell of the 14o studies | −109.11129818413892 | the stored record | all identical: every round file, the 26,632 sampled determinants, the final state, the rotated FCIDUMP, `[ROUNDS] rounds=4 shots=2196950`. The `[SPIN]` line reads `-0.000000` → `0.000000` (D4) | before the lock | [`phase4_final_replication/item5_compare_with_the_stored_record.txt`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase4_final_replication/item5_compare_with_the_stored_record.txt); `scan_14o_admission_cells.txt` |
| (22e,16o) seed stage, seed "10" | — | the baseline entry | the same key `…__3ab69703`; 8,008 UCSFs, 2,018,016 determinants, 0 pairs; entry files byte-identical but the ordering time | before the lock | `phase4_final_replication/item6_compare_entry_files_with_the_baseline.txt` |
| (22e,16o), `aaaaa222222bbbbb` named `AF_seed`, the canonical FCIDUMP, up to round 1's spin completion | — | the same run under a shorter FCIDUMP name | CSF and UCSF arrays and manifests identical; one key for two names; 252 determinants | final | `phase5…/check1_cache_entries_against_phase4_item6.txt` |
| N2 headline with `--seed_reference_determinant 2222200000 --seed_reference_name HF_seed` in place of `--initial_sectors 0` | −108.75647749504711 | the stored `initial_sectors "0"` record; the old command line | all identical, with names mapped | final | `phase5…/check2_item7_n2_compare_with_phase4_item7.txt`; `phase4_final_replication/item7_n2_compare_with_the_stored_record.txt` |
| [2Fe-2S] headline with `aaaaabbbbb` (`AF_seed`) in place of seed "10" | −116.51708201899827 | the stored record | the final state, the rotated FCIDUMP, the shot allocation, `[ROUNDS]` and `[SPIN]` identical. Every decision is identical; round files differ by design (D2) | final | `phase5…/check2_item7_fe2s2_compare_with_phase4_item7.txt`; `phase4_final_replication/item7_fe2s2_*.txt` |
| Two N2 headline sample stages at once on one fresh cache (replicates 1 and 2, seeds 2036838584 and 3923714957) | — | each run alone on its own cache | every sample file and the shared entries identical; the shared cache's 7 ψ0 rebuilds are exactly the union of the two runs' rebuilds | final | `phase5…/check3_compare_concurrent_runs_with_runs_alone.txt`. The run log's first comparison stopped on a `ValueError` in the comparison script, and the script was fixed and rerun a minute later. The check file is the rerun's output |
| The driver alone, `--n-jobs 2`: the stored N2 1e-12 grid, 2.50 Å, replicate 1, b = 1e3 and 1e4 shots, √D_res > 1e-3 Ha | — | the stored grid's files | one build per entry; 12 files identical | final | `phase5…/check4_driver_alone_two_jobs_main_folder_fcidump.txt`. A first attempt differed in the `fcidump` path string of two `round_psi0` files, because sqdlab planned it with the worktree's FCIDUMP copy (same bytes). It was rerun with the main folder's path |
| N2 headline on a cache made before the donor field; and after a warm-up | −108.75647749504711 | a fresh-cache run | loaded under the old key, with no new entry written; all identical, the same rebuild files by name | before the speed-ups | `phase2_review_fixes/check_n2_headline_cache_made_before_the_donor_field_*.txt`, `check_n2_headline_after_a_warm_up_*.txt` |
| sqdlab `RunStates` on the N2 runs, under the new key and the earlier key | — | the runs' own states | all 27 rounds identical, state for state | before the speed-ups | `phase2_review_fixes/check_sqdlab_run_states_under_both_keys.txt` |
| D4 on 1,122 stored final states (the 1e-12 grid's N2 and [2Fe-2S] runs, and two baseline cells) | — | the old ⟨S²⟩ and 2S+1 | max \|Δ⟨S²⟩\| = 2.763e-14 and max \|Δ(2S+1)\| = 5.529e-14 (budget 1e-12); 483 printed values change from −0.000000 to 0.000000 | — | `phase2_review_fixes/d4_*.txt` |
| Function level, old copy against new | — | — | pair placements: every hole set, 1,866,896 products at (22e,16o), 99,999 at 14o, 300 random cases; diagonals: float64 bit patterns; pair screen: 13 cases, kept pairs and every pair-excited CSF bit for bit; `pyci_coupling_to_bag`: 71 comparisons; round-file regex: 24,163 distinct stored names parse as before | — | `phase3_speedups/check_*.txt`; `phase2_review_fixes/d9_*.txt`; `phase5…/check_round_file_parser_old_against_new.txt` |

Two things fell outside the checks:
- The 14o admission cell and the (22e,16o) seed "10" stage were last run before the lock and the seed name went in.
- Two code edits came after their checks. Each changed no statement: the `per_csf_thetas.py` docstring (its AST without docstrings
  equals the earlier one; `phase4_final_replication/per_csf_thetas_docstring_only_change.txt`) and one comment in `sqdlab/sweep.py`
  (`phase5…/sweep_comment_only_change_after_the_test_suite.txt`).

**Test suite** (`.venv/bin/python -m pytest -q test_suite -p no:cacheprovider -rf`, the command docs/20 gives):

| When | Failed | Passed | Skipped |
|---|---|---|---|
| before any edit | 32 | 958 | 148 |
| on the final code | 32 | 1,036 | 148 |

- The failing set is the same, by `diff` of the sorted FAILED lines. All 32 are `test_sqdlab_*` tests that read stored studies,
  which the worktree lacks (only three `experiments/` folders are linked in; ledger O-20).
- Two of the 32 fail in the main folder too, for their own reasons: the registry test (O-51) and the design-join test of
  `test_sqdlab_rounds_decided_during_the_run.py` (O-55, A5).
- The 78 new tests:
  - `test_seed_reference_determinant.py` (48);
  - `test_review_fixes_dense_arrays_spin_line_and_caches.py` (17);
  - `test_bit_identical_speedups.py` (7);
  - `test_cache_entry_locks.py` (6, with real processes).
- `test_sqdlab_sweep.py::test_sector_admission_has_no_warmup` was replaced by
  `test_sector_admission_warms_up_its_seed_stage_once_per_seed_entry`, which skips in the worktree (§8).
- Evidence: `phase1_seed_configuration/test_suite_baseline_failures.txt` and
  `phase5_seed_name_and_no_repeated_builds/test_suite_after_phase5_failures.txt`.

## Appendix 7. What changes for a user of the code

- **The seed as one determinant.**
  - `--seed_reference_determinant STRING` takes one character per spatial orbital: `2`, `a`, `b` or `0`. It covers the CSF
    window, or every orbital of the FCIDUMP with core `2` and orbitals above the window `0`.
  - It needs `--sector_admission_scorer` and `--seed_reference_name`.
  - It wins over `--initial_sectors`, `--theta_ref_seniority` and `--theta_ref_hf`. Each one given with it is ignored, with one
    stderr warning; nothing is refused.
  - The cache keys carry the determinant: the field `seed_reference` and the prefix token `__seeddet<string>`, both only when the
    option is given.
  - The driver's knob is `--seed-reference-determinant`, and sqdlab's is `seed_reference_determinant`.
- **The seed's name.**
  - `--seed_reference_name NAME` is required with the determinant and refused without it. It has no default.
  - Export files carry `_<NAME>` where `--initial_sectors` writes `_sectors<s>`.
  - The rule (`seed_reference_name.name_errors`):
    - words of letters and digits, joined by single underscores;
    - no word begins with a token main.py writes around the name in the adaptive infix: `tol`, `enrichrounds`, `spinS`,
      `explfirstround`, `sectors`, `expand`, `step`, `firstshare`, `firstrounduniformfrac`, `admit`, `angleref`, `donors`,
      `window`, `beta`, `skipunfunded`, `noqsenseamp`;
    - no word is `seed<digits>`, the random seed's token.
  - The name is in no cache key, so one determinant under two names shares one entry.
  - With the canonical (22e,16o) FCIDUMP name `fe2s2_22e16o_casscf_FCIDUMP_20261009`, the longest export name is 240 bytes with
    `AF_seed` and 253 bytes with `seed_full_open_shell`. A name may have at most 22 characters before R-54's 255-byte guard
    refuses the run.
  - The driver's `--seed-reference-name` is a comma list, paired by position with `--seed-reference-determinant`. sqdlab's knob
    is `seed_reference_name`.
  - A study may not give one name to two determinants, or two names to one determinant
    (`sqdlab.config.seed_reference_pairing_errors_of_the_study`).
- **The `[SEED]` line.** For example:
  `[SEED] reference_determinant=2222200000 name=HF_seed seniority=0 sector=ucsf_0|ndets=252|lead_sen=0 seed_state_ndets=252 selected_pairs=25`.
  The driver keeps it as the record field `seed_info`.
- **Warm-ups.**
  - `main.py --build_the_ucsf_cache_entry_only` stops once the UCSF entry is built or found. It prints
    `[CACHE] UCSF cache entry <key> built; stopping` (or `found`) and exits 0. It needs `--cache_dir`, and is refused with
    `--no_pairs` or `--read_only`.
  - The driver's `--build-the-ucsf-cache-entry-only` needs `--sample-only` and `--cache-dir`.
  - Under admission, sqdlab plans one warm-up per seed entry, in `_cache_warmup/<molecule>_seed_<tokens>`.
- **The cache lock.**
  - Every get-or-build site main.py reaches (the CSF and UCSF entries, the CSF-span weights, the ψ0 rebuilds) loads first. On a
    miss it takes an exclusive `fcntl.flock` on `<cache_dir>/.locks/<key>.lock`, loads again, and only then builds.
  - A process that waited prints `[CACHE] waited <s> s for <key>, built by another process` and loads the entry.
  - A hit takes no lock and writes nothing.
  - If a lock file cannot be made (a read-only cache), the process prints `[CACHE] no lock for <key> …` and builds without the
    lock, as before.
  - The zero-byte lock files stay in `.locks/`, one per entry built. Nothing removes them, because deleting one while a process
    waits on it would break the exclusion.
- **The pair order.** A study without `pair_order` (sqdlab) or `--ucsf-pair-excitation-order` (driver) now prints a stderr
  warning. It still gets the dense energy-loop order. Every study declares its order (docs/20 §3.8).
- **Warnings for D1.** One stderr warning appears when admission resolves an omitted reference to Ω_max. Another appears when an
  explicit Ω_max reference is about to be built for a paired seed.
- **`[SPIN]`** is printed for every active space; there is no `[SPIN] skipped` any more. A value that printed as `-0.000000`
  now prints as `0.000000`.
- **Keys.** The UCSF key of an admission en-csf run gains `__donors-seed_states`. Stored caches are still found under their old
  keys.
- **sqdlab.** A missing CSF-span weights file raises `StateCacheMiss`, naming the entry.
- **Amplitude access** stays on by default for backward compatibility. Studies declare `amp_access`.

## Appendix 8. Decisions

**The owner's request (2026-12-06, verbatim):**

> a) fix D2 by seed O-56. This should trickle down to D1, as we can just use that as the theta reference. When in conflict,
> take the the configuration wins.
> b) fix D3 and D4, but make sure nothing breaks
> c) throw a warning when a study declares no par order. Add to the architecture and memory notes that we should never do that
> d) fix all D9: amplitude access should stay on by default, for backwards compatibility reasons; add key for the seed-donor
> rule; add warmup for Pathwasy. Cache misses should fail loudly, "`pyci_coupling_to_bag` builds an operator without row
> blocks." idk what this isv
> e) solve all ineficiencies that would not change the final numbers at all. Makrew sure we can exactly replicate all the
> latest results.
> Do this in a new worktree.

**The readings taken by the planning session:**
- **a)** O-56's option (a), `--seed_reference_determinant STRING`, as the ledger recommended. The state-file option was not
  built. "The configuration wins" means this: when `--initial_sectors`, `--theta_ref_seniority` or `--theta_ref_hf` is also
  given, the seed configuration is used and a warning names the ignored option. This replaces O-56's design, which refused them.
- **a) → D1.** With the seed configuration, the angle reference is the configuration itself, so the dense Ω_max reference is
  never built. Runs without the configuration keep today's behaviour exactly, and only gain a warning on D1's path.
- **c)** A warning only. The fallback order stays, so old studies replicate. The memory note is
  `feedback_every_study_declares_its_pair_order.md`, and the architecture note is docs/20 §3.8.
- **d)** Amplitude access: no code change, and the default stays on. The rest of D9 is fixed, including the dead function.

The row-block item of d), explained: `pyci_coupling_to_bag` computes ⟨d\|H\|ψ0⟩ for a list of determinants d outside the
subspace, from their couplings to the subspace. It is used by the ψ0-referenced angles and by two allocation scorers. It built
one PyCI operator over every row at once, so its memory grew with rows × excitations. It now builds blocks of at most 4,096 rows,
as `residual_outside_bag` does (D9).
- **e)** Only changes that keep every number bit-identical. Table item 2 (the closed-form state preparation) is out, because it
  changes last bits. D4 is the one allowed numeric change, because the owner asked for it: the printed ⟨S²⟩ may move by up to
  1e-12.

**The owner's answers (2026-12-06, afternoon):**
1. **A short, explicit seed name** replaces `_seeddet<determinant>` in file names: "use a shorter seed name than
   _seeddetaaaaa222222bbbbb, like 'seed_full_open_shell' or 'AF_seed'". The token `_seeddetaaaaa222222bbbbb` with the canonical
   (22e,16o) FCIDUMP name made the scorer-diagnostics name 256 bytes, and R-54's guard refused the run. Before the answer, the
   checks read a byte-for-byte copy of the FCIDUMP under a shorter name (`phase1_seed_configuration/fcidump_copy/`). Done as
   `--seed_reference_name` (O-63, §7).
2. **The replaced warm-up test, explained at the owner's request.** `test_sector_admission_has_no_warmup` encoded the old design, and the seed-stage
   warm-up now exists. Its replacement, `test_sector_admission_warms_up_its_seed_stage_once_per_seed_entry`, skips in the
   worktree for lack of stored data. Two tests in `test_review_fixes_dense_arrays_spin_line_and_caches.py` cover the warm-up
   on a study that needs no stored data.
3. **"we must avoid useless repeated work always."** This is answered by the per-entry cache lock (O-64). It closes both
   warm-up gaps of D9 and covers every entry point: the driver alone, sqdlab, hand-launched runs and resumes. Other repeated
   work was looked for. Only O-65 was found (§9).
4. **The readings above are accepted:**
   - the seed is a determinant string, with no state file;
   - "the configuration wins" means a warning, never a refusal;
   - D4 may move the printed ⟨S²⟩ in the last bits. The measured maximum is \|Δ\| = 2.8e-14 over 1,122 stored states, and the visible
     change is `-0.000000` → `0.000000` in 483 of them.

## Appendix 9. Open items

| Item | Why it is open |
|---|---|
| O-38: closed-form state preparation (table item 2) | It agrees with the dense product only to round-off, so it is outside the bit-identical rule. It is now most of the 14o seed stage: 14 of 18 s, of which the review measured 11.8 s in 225 dense `expm` calls. The test, if taken up: reproduce the UCSF caches to round-off on the 10o pools and on one 14o seniority-0 sector (O-8: a code change does not invalidate stored caches) |
| `residual_outside_bag` builds a wave function per row block (table item 3, plan item 2) | Not possible with PyCI 0.6.1, which takes an operator's rows from the front of its wave function (§4). It is also not the main cost: PyCI's operator build is 98 of 138 s at 14o. A gain needs an operator with a row offset, or a coupling generator of our own |
| O-61: the energy-loop pair order still runs its zero-angle rotations | The bit-identical change covered the sector-local workers only. Low value: only studies that declare no order use it, and they now warn (D5) |
| O-62: `ucsf_diagonal_energies` builds an operator per admitted state for energies no decision reads | Its energies are written into every ψ0-rebuild cache file and returned on a hit, and `test_psi0_referenced_angles.py` reads them. Dropping it would change those files |
| O-65: every run recomputes the pair selection of each sector it admits | `SectorStatesAtAdmission.states_of_sectors` calls `main.compute_pair_selection` the first time a sector is admitted. It does so in every run, even when the ψ0 rebuild is a cache hit, and replicates and grid cells admit largely the same sectors. The fix would be a new cache entry kind per sector, under the same lock: not a small change. Its cost is unmeasured, because the round summary's `rebuild_seconds_*` start after it |
| One experiment cannot sweep two seed determinants | sqdlab crosses the two listed knobs (determinant × name) into groups, and the study check refuses the crossed pairs. Two seeds need two experiments, or two studies |

**Smaller caveats that stay:**
- D1's old path still builds the dense reference when asked to (with a warning).
- No size check on the dense CSF builders (D5).
- The cache-key overlap described in D9.
- The ≈ 98 GB operator at (22e,16o) chemical accuracy, which the owner deferred.
- Item 5's O(1) hit relies on the diagonalizer never writing into a vector it has returned. That holds today:
  `make_pyci_diagonalizer` returns a new array per solve and a padded copy as the warm start. A diagonalizer that reused one
  buffer would need the fast path revisited, and the docstring says so.
- A seed name has at most 22 characters with the canonical (22e,16o) FCIDUMP name.
- In the stored round-file names, 20 names with scorer `en_config` raise `KeyError` in `sqdlab.layout.parse_round_file`. They
  did so before the new regex too, and were not touched.

## Appendix 10. Where the sources disagree

| Disagreement | How it stands |
|---|---|
| docs/20 §3.3 says "An explicit `--theta_ref_seniority` equal to Ω_max is not warned about" | Stale. The code warns (`main.py` passes `explicit_omega_max_reference_warning`), and ledger O-57 and the tests agree with the code. The sentence predated that warning; docs/20 now says what the code does |
| The review said every caller of `make_Uvec_full` keeps only the UCSFs (D3) | `experiments/legacy/prepare_UCSF.py` reads both matrices. It now passes `build_full_space_matrices=True` |
| The review blamed the 120 s of `residual_outside_bag` on the per-block rebuild (table item 3) | The profile gives 5 s for the rebuilds and 97.9 s for PyCI's operator build, of 138 s (§4) |
| 668 s (the review) against 658.3 s (the check) for the 14o duplicate removal | Different measurements. 668 s is the time inside `make_pair_ex_space_fast` in the review's logged seed stage. 658.3 s is the old function called alone, without the logger |
| ≈ 14 min (D7, from a fit) and ≈ 825 s (call-site row 22) predicted for the (22e,16o) seniority-0 duplicate removal | Measured: 677.7 s |
| 694 s against 652 s for the 14o seed stage before the speed-ups | Both are `/usr/bin/time` real. 693.8 s is the review's run of 2026-12-05 on the base code, under its logger. 652.2 s is the run of 2026-12-06 with D3 in and no logger. D3 does not affect a one-CSF seed, so the logger and run-to-run variation explain the gap |
| The notes' summary and ledger O-60 give "(22e,16o) 1,490 → 53 s" | This pairs the script's own total (1,490.1 s) with a wall time (52.6 s). Like for like: 1,497.4 → 52.6 s wall, or 1,490.1 → 43.7 s script total (§3). Ledger O-60 and docs/20 now give both; the notes keep the original line |
| The 14o admission cell's sample stage: 144 s (notes) against 143 s (ledger O-60) | 144.0 s is the wall time around the process; 142.6 s is main.py's `[TIMING] total`. The stored 170 s was on a warm cache, without the seed stage, so the comparison is not controlled |
| Ledger O-60 and the notes count 12 pair-screen cases | The check files hold 13. The notes' table merges the two window 3-14 rows of (22e,16o). Ledger O-60 now says 13 |
| Ledger O-59 and docs/20 give the (22e,16o) seed stage's max RSS as 3.41 → 2.48 GB | That is one run each. Later runs of the same code gave 2.85 and 3.14 GB. macOS RSS varies with memory compression and pressure, and the baseline ran under the logger. The traced peak of the call, 2.175 → 0.741 GiB, is the reliable number. O-59 and docs/20 now say one run each and give the later runs |
| docs/20 §3.5 gave the lock check's builder as "18 s" | The log gives 18.8 s; docs/20 corrected |
| The notes' summary calls the 32 failing tests "the ones that need sweep data the worktree lacks" | They are all `test_sqdlab_*` tests that read stored studies. Two of them also fail in the main folder, for their own reasons (§6) |
| Ledger O-56 and O-60 cited the plan `docs/unsolved/plan_2026-12-06_seed_configuration_review_fixes_and_bit_identical_speedups.md` (§3, §5) | The plan stays in the worktree and is not among the files to copy to main, so those two references would not have resolved there. Both now cite this document. Its content is §8 (request and readings), D1-D2 (its §3) and §2-§3 (its §5) of this document |

## Appendix 11. Moving the work to main

Nothing is applied or committed.
- **The patch.** `git diff` in the worktree:
  [`phase6_consolidated_document/worktree_changes_tonight.patch`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase6_consolidated_document/worktree_changes_tonight.patch),
  with its diffstat in `worktree_changes_tonight_diffstat.txt`.
  - It was regenerated after this document was written. It supersedes phase 5's patch (2,613 lines, 20 files, +1,220 −254,
    sha256 `7de1855c…`) and phase 4's; both are kept.
  - Its code hunks equal phase 5's. Besides this page, only docs/20 and the ledger changed since phase 5: the stale
    statements of Appendix 10 were corrected there.
  - The worktree's index holds main's uncommitted tree as it was when the worktree was made, so the patch's preimages are that
    tree (`patch_preimages_against_main_working_tree.txt`).
- **`git apply --check` in main.** It passed for phase 5's patch (19:14,
  `phase5_seed_name_and_no_repeated_builds/git_apply_check_in_main.txt`). It also passed for this patch
  (`phase6_consolidated_document/git_apply_check_in_main.txt`).
- **Untracked new files** to copy to the same paths, listed with sha256 in
  `phase6_consolidated_document/worktree_untracked_new_files_to_copy.txt`:
  - `seed_reference_determinant.py`;
  - `seed_reference_name.py`;
  - `test_suite/test_seed_reference_determinant.py`;
  - `test_suite/test_review_fixes_dense_arrays_spin_line_and_caches.py`;
  - `test_suite/test_bit_identical_speedups.py`;
  - `test_suite/test_cache_entry_locks.py`.

  The plan file is not on the list, because it is folded in here.
- **Steps, after review.**
  1. In main, run `git apply <patch>`.
  2. Copy the six files to the same paths.
  3. Run the suite.
  4. If main's tree has changed since, rerun the preimage check first.
- **Done 2026-12-07.** Main had moved to 5902721e. `git apply --check` passed again, the worktree's `git diff` still hashed to
  the patch's sha256 (`2ab094d7…`), and the patch was applied to main's working tree. The six files were copied, and their
  sha256 match the list. Nothing is committed. Main's uncommitted diff from just before, its `git status` and the suite log are in
[`merge_into_main_2026-12-07/`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/merge_into_main_2026-12-07/). The suite in main:
  1,199 passed, 15 failed, 3 skipped. Fourteen also fail on a pre-merge copy of the tree, for the same reasons: 12
  `test_but_why_lib` tests (the stored UCSF entries of `N2_sweep_end_to_end_2026-10-22` and `Fe2S2_sweep_end_to_end_2026-10-21`
  are gone, so `StateCacheMiss`), `test_sqdlab_registry` (`--rounds-policy-estimated-error-threshold`, a registry entry of the
  parked estimated-error branch), and `test_a_design_joins_the_run_folders_of_its_scorers_and_a_factor_may_have_one_level`
  (its expectation predates the 14o replicates 4-5 folder). The fifteenth,
  `test_the_states_of_the_n2_runs_partition_the_space_and_their_weights_add_up`, failed before the merge for another reason
  (two sample records named one sample file), after it on R-62, and passes after R-62's fix.
- **Review of the merged tree (2026-12-07).** One independent reviewer (read-only, targeted at the (22e,16o) run's path), with its
  own old-against-new checks and an end-to-end [2Fe-2S] (10e,10o) `aaaaabbbbb` run (two concurrent runs on one cache, a warm rerun):
  outputs byte-identical, no O(FCI) or quadratic per-round work found on the run's path, nothing blocking. Three findings: R-61
  (the seed-donor guard refused current-rule entries; fixed, end-to-end reproduction now loads the entry), R-62 (setting
  diagnostics crashed on runs with several states; fixed), O-66 (`[SPIN]` memory at a large final subspace; open, Low). The
  affected test files pass (93 tests). The (22e,16o) run was launched after these fixes:
  [`fe2s2_22e16o_first_run_af_seed_2026-12-07/`](../../experiments/fe2s2_22e16o_first_run_af_seed_2026-12-07/).

## Appendix 12. Finding the seed determinant without the FCI state

**Question (owner, 2026-12-07).** `aaaaa222222bbbbb` was chosen from the CASSCF natural occupations, which come from a
correlated state. Can the seed be found from the FCIDUMP alone, with Hartree-Fock?

**Answer.** Yes, with high-spin ROHF. The recipe, about one second on the laptop:
1. ROHF at the most open shells the electron count allows (M_S = 5 at (22e,16o)), from random starting densities. All 41 starts
   reach the same solution, −116.502371 Ha. Rounding its occupation of each FCIDUMP orbital gives `ooooo222222ooooo` (o = open):
   Fe 3d open, bridging S doubly occupied. Its occupations, 1.08-1.25 and 1.75-1.86, are close to the FCI ones.
2. Split the open shells into sites with the exchange integrals K_pq = (pq\|qp): the second eigenvector of the graph Laplacian of
   K separates {0..4} from {11..15}. Same-iron pairs have K = 0.51-0.89 eV, cross-iron pairs at most 0.025 eV.
3. One site α, the other β: `aaaaa222222bbbbb`.
4. Optional check: UHF started from that determinant relaxes to −116.508447 Ha and reads back as the same string.

ROHF gives open versus closed, not the α/β split, because a single determinant is an S² eigenfunction only when every open shell
has the same spin. An M_S = 0 determinant with α on one iron and β on the other needs broken spin symmetry: step 3, then UHF
(⟨S²⟩ = 4.88). The run itself needs only the spatial pattern: spin completion turns every M_S = 0 labelling of
`ooooo222222ooooo` into the same 252 determinants, in another order.

**Ground truth.** Singlet FCI on `fe2s2_22e16o_casscf_FCIDUMP_20261009` (−116.5956638 Ha, ⟨S²⟩ = 1.5e-5, 400 s, 1.0 GB):
- The orbital spin correlations, ⟨S_i·S_j⟩ = −½(Γ_ij,ji + ½Γ_ii,jj) (Dobrautz et al., JCTC 17, 5684 (2021), eq. 48): +0.14 to
  +0.17 between orbital 0 and the other Fe_A 3d; −0.19 to −0.27 to Fe_B; −0.05 to +0.02 to the S 3p. Per iron, ⟨S_A²⟩ = 6.15
  and ⟨S_A·S_B⟩ = −5.69 (pure S = 5/2 sites: 8.75 and −8.75). The sum over all pairs equals ⟨S²⟩.
- The heaviest spatial pattern is `ooooo222222ooooo`, with 5.5 % of the FCI weight; the next three, sulfur → iron charge
  transfer, hold 1.8 % each.

**Everything tried.** "—" = not run. ✓ = the seed in use (or its mirror, `bbbbbaaaaa`, which is equivalent).

| Method | Needs | N2 1.10 Å | N2 2.50 Å | [2Fe-2S] (10e,10o) | [2Fe-2S] (22e,16o) |
|---|---|---|---|---|---|
| lowest ⟨D\|H\|D⟩ over every M_S = 0 determinant | FCIDUMP | `2222200000` ✓ | `22ab20ba00`, 4-fold tie ✗ | `aaaaabbbbb` ✓, 159 mHa margin | `aa2aa22ab22bb2bb` ✗ |
| UHF, 100 random starts, rounded | FCIDUMP | `2222200000` ✓ | no spin density per orbital ✗ | `bbaababbaa` ✗, a local minimum above the Néel determinant's ⟨D\|H\|D⟩ | `bb2bb22aa22aaa?b` ✗, 6 of 100 converged |
| lowest high-spin ⟨D\|H\|D⟩, exchange split, flip | FCIDUMP | — | — | `bbbbbaaaaa` ✓ | `bb2bb22aa22aa2aa` ✗ (CASCI orbitals: `aa2aa22ab22b2bbb` ✗) |
| **high-spin ROHF, exchange split, flip** | FCIDUMP | — | — | trivially ✓ (every orbital open) | `aaaaa222222bbbbb` ✓ |
| UHF from a candidate determinant, lowest kept | candidates | — | — | `aaaaabbbbb` ✓ (−116.512319) | `aaaaa222222bbbbb` ✓ (−116.508447), against −116.475328 for `aa2aa22ab22bb2bb` |
| natural occupations + exchange integrals (D2) | CASSCF | — | — | ✓ | ✓ |
| FCI orbital spin correlations | FCI | — | — | — | ✓ |
| heaviest FCI pattern | FCI | — | — | — | `ooooo222222ooooo` ✓, 5.5 %; `aa2aa22ab22bb2bb`'s pattern ranks 2,232 |
| heaviest DMRG pattern, bond dimension 10 / 50 | DMRG | — | — | — | `ooooo222222ooooo` ✓, 10.4 % / 6.7 %; energy +86 / +11 mHa; spin correlations of the same signs |

**What fails and why.** Every method without orbital relaxation fails at (22e,16o): in these orbitals, unrelaxed sulfur → iron
charge transfer looks cheap. The Néel determinant's ⟨D\|H\|D⟩ is −116.072117 Ha, 246 mHa above the lowest diagonal, yet after UHF
relaxation it ends 33 mHa below it. The same holds in the CASCI-carve orbitals. Random-start UHF converges poorly in these
localized orbitals. At N2 2.50 Å no Hartree-Fock-level method gives a seed; the stored closed-shell seed is a convention.

**Limits.** One (22e,16o) Hamiltonian (the CASSCF carve); ROHF was not run on the CASCI carve. "Most open shells" equals the
chemistry here (two high-spin Fe(III) d⁵); for Fe4S4 or a mixed-valence cluster the number of open shells is a choice.

**Evidence.** Scripts and logs:
[`phase7_seed_determinant_without_the_fci_state_2026-12-07/`](../../experiments/seed_configuration_and_review_fixes_2026-12-06/phase7_seed_determinant_without_the_fci_state_2026-12-07/)
(README there).

---

## Appendices A-I: the review's working material

### A. How the review and the fixes ran

**The review** (2026-12-04/05):
- **Target:** the whole repository at HEAD `aad36ab0`, plus the uncommitted working tree, which included session 1's changes
  (handoff `docs/handoff_2026-12-03_seed_angles_without_dense_reference_and_review_of_dense_diagonalizations.md`, session 2). It
  ran as `/hostile-review review-only chemistry`.
- **Reviewers:** five independent read-only reviewers, each in its own context, all working from the same scope packet:
  1. software correctness and interfaces;
  2. design and simplification;
  3. numerical validity;
  4. execution and performance;
  5. the quantum-chemistry specialist.
- **Interruption.** All five hit the 5-hour usage limit partway through and were resumed one at a time. On resuming, each got the
  coordinator's dynamic logger facts, but not the other reviewers' findings. Their second halves are therefore not independent
  of those facts, but they are independent of each other.
- **Coordinator:** ran the dynamic runs and checked every finding kept here against the code or a run.
- **Budget:** about 55 CPU-min of the 3 CPU-h allowed, at most 2 processes at a time. Long runs used mains power and
  `caffeinate`. Nothing at 14o went beyond the seed stage.
- **The scratch folder** was session-temporary:
  `/private/tmp/claude-501/-Users-rodrigo-Desktop-my-repos-seniority-sqd/cbdf4e73-8643-471b-86cd-8a51f8dcb4fc/scratchpad/`. Its
  logger, scripts and baseline runs were copied into the study folder (Appendix I).

**The fixes** (2026-12-06, 02:22-19:20 EST):
- **Where.** A worktree from main `aad36ab0`, with main's uncommitted tree applied and staged
  (`main_uncommitted_working_tree_at_worktree_creation.patch` in the study folder). So `git diff` in the worktree shows only the
  fixes.
- **Limits.** At most 2 processes at a time; fresh output and cache folders inside the study folder; nothing at (22e,16o) beyond
  the seed stage and round 1's draw and spin completion.
- **Usage limit.** The work stopped twice at the usage limit. The first stop (03:37-13:55) came before any speed-up edit had
  landed. At the second (15:50-18:55), the edits had landed and nothing was running (notes).

### B. Sizes

| | N2 (10e,10o) | N2 (10e,14o) window 0-13 | [2Fe-2S] (22e,16o) |
|---|---|---|---|
| FCI determinants (M_s = 0), C(n,N/2)² | 63,504 | 4,008,004 | 19,079,424 |
| sectors (open-shell patterns, every seniority) | 512 | 8,100 | 30,827 |
| Ω_max; patterns C(n,Ω_max); × 42 singlet couplings | 10; 1; 42 | 10; 1,001; 42,042 | 10; 8,008; 336,336 |
| pair placements of the closed-shell sector, C(n,N/2) | 252 | 2,002 | 4,368 |
| seed of the current studies | "0": 1 CSF | "0": 1 CSF, 45 pairs | "10": 8,008 CSFs, no pair |

- A sector's pair-excitation space has C(n−s,(N−s)/2) CSFs (pair placements).
- Its determinant set has C(s,s/2)·C(n−s,(N−s)/2) determinants.
- The sector sets partition the FCI space.
- Three reviewers checked these counts independently, against `math.comb` and against
  `open_shell_sectors.sector_determinant_count`.

### C. Dynamic runs of the review

**The logger:**
- A `sitecustomize` on `PYTHONPATH`, so every process was instrumented.
- It wraps eigensolvers, `expm`, sparse-to-dense conversions, PySCF FCI kernels, PyCI `sparse_op` and 2-D allocations of 10⁴
  elements or more.
- The headline commands are the sweep driver's own `main_command`, built from the stored records, with cache and output folders
  redirected to scratch.

| Run | Wall | Check | Largest dense or full-space object |
|---|---|---|---|
| N2 (10e,10o) 2.50 Å headline, replicate 1 (exact PT, ε1 1e-12, √D_res > 1e-3 Ha, b 1e4): sampling, then post-processing with the rotation | 21 s + 10 s | final energy −108.75647749504711 Ha, equal to the stored record | `expm` 252×252 (pair selection, θ = 0, 3,469 calls); dense spin solve 56×56; FCI vector 252×252 (`[SPIN]`); `residual_outside_bag` operator over 60,774 determinants (96 % of FCI, sparse) |
| [2Fe-2S] (10e,10o) headline, replicate 1 (b 1e3) | 26 s + 28 s | −116.51708201899827 Ha, equal to the stored record | `expm` 20×20; no dense spin solve (the subspace is ≥ 252 from round 1); FCI vector 252×252 |
| Pathway 2: N2 (10e,10o) 2.50 Å, fixed sectors 0-2-4-6, `--csf_span_weight_threshold 1e-12`, 1e4 shots (sampling only; no stored post-processing record) | 10 s | CSF-span screen kept 118 of 466 CSFs | span `eigsh` 466×466 over 5,551 determinants; donor tables; neither appears in any pathway-1 log |
| (22e,16o) seed stage (`experiments/seed_stage_checks_2026-12-03/seed_stage.py`, seed "10", theta_ref 10) | 1,540 s | 8,008 UCSFs, 2,018,016 determinants, 0 pairs, ψ_ref not built; max RSS 3.41 GB (`/usr/bin/time -l`), the script's own peak 2.34 GB | `make_Uvec_full` 8,008×8,008 twice (D3); 960,960 calls of `make_and_apply_U_matrix` at 1×1; 1,506 s inside `pairs_with_pair_excited_csfs`; no eigensolver |
| D1 check: H2O (8e,6o) 1.92 Å, admission seed "0", no `--theta_ref_seniority` (seed stage); `validate_arguments` accepts the full admission command line | 0.1 s | ψ_ref: seniority 4, 30 spin couplings diagonalized; all 8 seed angles discarded | `construct_Hmat_CSFs_paral_triu` 30 CSFs + `numpy.linalg.eigh` 30×30, under `main.seed_selection_and_reference` |
| N2 (10e,14o) 1.10 Å seed stage (seed "0", theta_ref 0, π/5 cap, Fermi-level pair order) | 694 s | 1 UCSF, 2,002 determinants, 45 pairs (none discarded or capped); ψ_ref: 1 CSF, 1 determinant, no solve; max RSS 0.57 GB, the script's own peak 0.39 GB | `make_and_apply_U_matrix` 2,002×2,002 (`toarray`, `expm`: 225 calls, 11.8 s in all; the U·Uᵀ − I check); 668 s inside `make_pair_ex_space_fast`; no `construct_Hmat`, no eigensolver |

**Micro-timings for the asymptotic table** (2026-12-05, `complexity_timings.py`):
- A PyCI `fullci_wfn` rebuilt from G determinants, as one block of `residual_outside_bag` does: 0.20 s at G = 4,008,004 and
  1.25 s at G = 19,079,424. Each time includes the `concatenate`.
- The `Helm_between_SDs` diagonal, as exact PT computes it per listed determinant: 0.015 ms at N2 (10e,14o) and 0.060 ms at
  (22e,16o). Each is the mean over 200 random determinants.

The round cost split (2026-12-06) is in §4.

### D. Call sites

The line numbers are those of the code at review time. The columns:
- dense or sparse;
- the dimension formula;
- sizes at N2 10o / N2 14o / (22e,16o);
- pathway and flags;
- class: 1, 2 and 3 are the allowed classes; "out" = outside the method; "viol" = a violation;
- evidence: "dyn" = the logger.

| # | file:line · what | dense / sparse | dimension | 10o / 14o / 22e16o | pathway, flags | class | evidence |
|---|---|---|---|---|---|---|---|
| 1 | `utils_sample_reallocation_optimized.py:2133-2135` · H + λS² built column by column, `eigh` | dense | \|subspace\| after spin completion, only when n < 200 | ≤ 199 at all three | both; round solves, final solve (`main.py:2471`), rotation re-solves (`orbital_rotation_utils.py:396`); `--enforce_spin_symmetry` | 1, bound holds | static: n = `len(wfn)` is the solved n; dyn max 56×56 |
| 2 | same file `:2136-2147` · ARPACK on a LinearOperator, S² sparse over the subspace | sparse | \|subspace\| | 6,804 / set by the budget / ≥ 2,018,016 from round 1 | as row 1 | 1; bound fails at 22e16o round 1 (D2) | dyn 6,804 (N2), 18,700 ([2Fe-2S]) |
| 3 | same file `:2171` · PyCI `op.solve` (no spin targeting) | sparse | \|subspace\| | as row 2 | no current study | 1 | static |
| 4 | `main.py:2462-2471` · final PyCI operator and solve | sparse | \|subspace\| | 6,804 / budget / ≥ 2.0M | both; `--read_only` | 1 | dyn |
| 5 | `orbital_rotation_utils.py:395-396` · re-solve in the rotated frame, up to 20 times | sparse | \|subspace\| | 6,804 / budget / – | `pp_rot analytical_max20` | 1 | dyn 20 calls |
| 6 | `orbital_rotation_utils.py:81`, `:131-161`, `:277` · `expm(κ)`, dense RDMs | dense | n×n; (2n)⁴ | 10² / 14² / 16²; 0.16M / 0.61M / 1.05M elements | `pp_rot` | polynomial | dyn 10×10, (20,20,20,20) |
| 7 | `utils_sample_reallocation_optimized.py:1092-1167` `residual_outside_bag` · rows in 4,096-row blocks × (subspace ∪ its singles and doubles) | sparse | ≤ min(FCI, O(\|subspace\|N²n²)) | 60,774 / budget-dependent / approaching FCI after round 1 | both; admission (D_res) and exact PT | 1; feeds admission and shots | dyn 60,774 (N2), 58,816 ([2Fe-2S]) |
| 8 | same file `:1030-1054` `pyci_coupling_to_bag` | sparse | rows ≤ \|subspace\| × requested | 7,607 / – / – | pathway 1, admission rebuild (`psi0_referenced_angles.py:61`) | 1 | dyn |
| 9 | same file `:1389-1390` · H block per spatial configuration | dense | C(s,s/2) ≤ 252 | ≤ 252 at all three | `en_config` scorer only; no current study | 1, bounded | static |
| 10 | `utilcsf.py:463-556` `make_and_apply_U_matrix` · per pair: `toarray`, `expm`, `det` ×2, matmul; U·Uᵀ − I check | dense | C(n−s,(N−s)/2); s = 0 largest | 252 / 2,002 / 4,368 (153 MB per matrix) | both: pair selection with θ = 0 (`prepare_UCSF_generic:2448`, result discarded) and the states (`make_Uvec_full:3490`) | 3 | dyn 252×252, 3,469 `expm`; 2,002×2,002 at the 14o seed (225 `expm`, 11.8 s); 960,960×(1×1) at the 22e16o seed |
| 11 | `utilcsf.py:3456-3532` `make_Uvec_full` · `Umat_total`, `Vmat_total` and full-length per-state vectors | dense allocation, not a solve | Σ_k d_k × K states | seed: 1×1 / 1×1 / 8,008×8,008; pathway 2 over every 14o sector: 270,270 × 8,100 | both: the seed (`main.py:451`), every admission batch (`psi0_referenced_angles.py:310`), pathway 2 over every CSF | viol (D3) | dyn [8008, 8008] twice; tracemalloc ≈ 3K²·8 B (reviewers 1, 3, 5) |
| 12 | `csf_span_screen.py:56-71, 105` `ucsf_diagonal_energies` · one operator per admitted state | sparse | ≤ the sector's determinants | 252 / 2,002 / 4,368 | pathway 1, each admission round; result discarded (`sector_states_at_admission.py:50`) | 3 | dyn 122 calls of ≤ 252 |
| 13 | `per_csf_thetas.py:483-485` · Ω_max reference: `construct_Hmat_CSFs_paral_triu` + `numpy.linalg.eigh` | dense | C(n,Ω_max)·Cat(Ω_max/2) | 42 / 42,042 (14.1 GB) / 336,336 (905 GB) | pathway 2 when theta_ref resolves to Ω_max ([2Fe-2S] 10o: 42); **pathway 1 when a seed CSF has a pair and theta_ref resolves to Ω_max (the default)** | 2 in pathway 2; **viol reachable in pathway 1 (D1)** | dyn H2O: 30×30 under `seed_selection_and_reference`; `validate_arguments` accepts |
| 14 | `per_csf_thetas.py:489-493` · below Ω_max: canonical CSFs of the reference seniority, diagonal elements only | enumeration | C(n,s_ref) | theta_ref 0: 1 / 1 / 1 | pathway 1 (seed with a pair), pathway 2 | lower severity, fine | dyn max [1] |
| 15 | `per_csf_thetas.py:810` `donor_csf_items` / `build_donor_theta_table` | enumeration | C(n,s) per donor seniority | 45 + 210 / 91 + 1,001 / – | pathway 2 only (`donors_from_these_csfs=admits_sectors`, `main.py:2050`) | 2 | dyn: pathway-2 cell only |
| 16 | `csf_span_screen.py:86-131` · CᵀHC plus two `eigsh` (unit and random starts) | sparse | n_CSF over the union of their determinants | 466 over 5,551 (0-6) / 4,096 over 66,249 (0-6, unscreened) / 30,827 over 3,090,237 (all) | pathway 2 only: refused at `main.py:899-901`; not in `--read_only` | 2 | dyn pathway-2 cell only |
| 17 | `select_ia_pairs_parallel.py:476-480`, `:352-361`, `:404-413` · energy-loop order: dense H over every pool CSF, then a dense (n_pool + k)² matrix and `lowest_eigenpair` (`eigh` below 64, else `eigsh` on the dense array) per (CSF, pair) | dense | n_pool = Σ_s C(n,s) | 466-512 / 4,096 (0-6) / 30,827 (7.6 GB) | pathway 2 only: refused at `main.py:890-897`; **the order the sweep driver sends when a study declares none** (`parameter_sweep_naive_grid_search.py:908`, sqdlab `DEFAULT_PAIR_ORDER`) | 2, no bound (D5) | static; not in the dyn cells |
| 18 | `ucsf_pair_excitation_orders.py:406` (+ `:363`, `:413`) · `eigh(pool_hamiltonian.toarray())` | dense | n_pool | as row 17 | pathway 2 only (refused); no current study | 2 | static |
| 19 | `main.py:650-685` `compute_spin_expectation` · dense FCI vector + PySCF `spin_square` (`make_rdm12s` over the whole space) | dense, FCI-sized | C(n,N_α)·C(n,N_β) | 63,504 / 4,008,004 / 19,079,424; the 2×10⁷ guard admits all three | every non-split final solve, both pathways, `--read_only` | out (diagnostic), FCI-space object (D4) | dyn 252×252 + `make_rdm12s`; reviewer 4 measured 31 s and 255 MB at (22e,16o) |
| 20 | `main.py:2555-2558` → `standard_sqd.py:160-170` · split-spin α × β product, dense fallback ≤ 400 | sparse (Davidson) | \|A\|·\|B\| ≤ FCI | – | `--split_spins` only (refused with spin targeting); no current study | out | static |
| 21 | `select_ia_pairs_parallel.py:157-170` `pairs_with_pair_excited_csfs` · a full UCSF build per (CSF, pool pair) | enumeration | seed CSFs × pool pairs | 1×25 / 1×91 / 8,008×120 = 960,960 | pathway 1 seed and every admission batch | lower severity (D7) | dyn 1,506 s at 22e16o |
| 22 | `utilcsf.py:722-770` `make_pair_ex_space_fast` · duplicate removal over the ordered product of pair groups | enumeration, quadratic in the product | output C(n−s,(N−s)/2) | 1.9 s / 668 s / ≈ 825 s if the s = 0 sector is admitted | pathway 1 seed and admission | lower severity (D7) | dyn 668 s at the 14o seed; reviewer 4's fit (V = 5, 6, 7, within ±7 %) predicted ≈ 660 s |
| 23 | `main.py:144-205` `CSFs` → `generate_CASCI_space` · the seed sectors' CSFs | enumeration | C(n,s) per seed seniority | 1 / 1 / 8,008 (12.9 s) | pathway 1 | lower severity | dyn |
| 24 | `utils_sample_reallocation_optimized.py:1234-1340` `make_en_scorer` · Slater-Condon diagonal of every listed determinant of every active state | enumeration | Σ over active states of the sector's determinants | ≥ 2,018,016 per round at 22e16o | both; exact PT | lower severity (asymptotic item 4) | static; 0.060 ms per diagonal measured |
| 25 | `utilcsf.py:4066`, `:4100` · the two dense CSF-Hamiltonian builders (rows 13 and 17) | dense | n_CSF² | as rows 13, 17 | – | no size guard (D5) | static |
| 26 | sqdlab `references.py:92-119` (PySCF FCI; PyCI `add_all_dets` + solve), `subspace_states.py:88-123`, `error_bound.py:167`, `dmrg.py:57`, `seniority.py:71`, `setting_diagnostics.py:57-66`, `error_bound_runs.py:124-126`, `ucsf_states.py:84-86`; baselines `standard_sqd.py:58/91/114`, `standard_skqd.py:78-80`, `random_cr_sqd.py:93` | dense or FCI-sized | FCI | FCI | report time or baselines | out; feeds no decision | static: main.py imports no sqdlab module and no reference; the only baseline import is the split-spin solver |
| 27 | `fcidump_orbene.py:137` `eigvalsh(h1)`; `framesqd.py:167, 338` `expm` | dense | n×n | 10 / 14 / 16 | load / frames | polynomial | dyn (orbene) |
| 28 | `experiments/parameter_sweep_naive_grid_search.py:117` `project_onto_max_seniority` | O(n_α n_β) loop | FCI | – | none: no caller | dead code | static |

**Rows changed since the review:**
- 8: row blocks (D9).
- 10: the θ = 0 builds are skipped in the sector-local workers, and the accumulated determinant is dropped (D6). The energy-loop
  path still builds them (O-61).
- 11: no longer built by default (D3).
- 12: kept (O-62).
- 13: never built with the seed determinant, and warned about otherwise (D1).
- 17: warned when it comes from the fallback (D5).
- 19: on the subspace (D4).
- 21: prefiltered (D7).
- 22: hashed (D7); 677.7 s measured where the row predicts ≈ 825 s.
- 24: vectorized diagonals.
- 28: removed.

### E. Evidence and tests per finding, as found

**D1.**
- **Path:**
  - `main.py:1946-1950` resolves an omitted `--theta_ref_seniority` to Ω_max. The code there is marked "code smell".
  - sqdlab's `theta_ref` default `"max"` emits no flag (`registry.py:381-387, 559-560`), and the sweep driver omits it.
  - Under `--sector_admission_scorer`, `main.py:2019` calls `seed_selection_and_reference` (`main.py:320-338`), which builds
    ψ_ref once any seed CSF has a selected pair.
  - ψ_ref comes from `per_csf_thetas.py:483-485`: every spin coupling of every Ω_max pattern, a dense H, `eigh`.
  - Nothing in `validate_arguments` ties `theta_ref` to the seed.
- **Failure scenarios:**
  - N2 (10e,14o), seed "0" (45 pairs), theta_ref omitted: H over 42,042 CSFs. That is 14.1 GB dense and about 8.8 × 10⁸
    `Helm_between_CSFs` elements on 252-determinant CSFs. `construct_Hmat_CSFs_paral_triu` first builds an index list of that
    length in Python. The run never finishes.
  - (22e,16o), any seed with a pair (for example "0" or "8-10"), with `theta_ref 10`: 336,336 CSFs, 905 GB.
- **Science.** Pair excitations keep the seed at seniority 0, and H changes seniority by at most 4. So at 14o and (22e,16o) a
  seniority-10 ψ_ref has no matrix element with the seed or its pair excitations, and every seed angle is discarded. In the H2O
  check (Ω_max = 4), all 8 angles were discarded as well (`[THETA] direct=0 … discarded=8`).
- **Docstring.** `per_csf_thetas.py:400-430` called the Ω_max diagonalization "pure upside … with no downside" (corrected, D8).
- **Test proposed for the fix:** H2O (8e,6o), admission seed "0", no `theta_ref`; after the fix, `validate_arguments` raises.
  The refusal was not taken (§8). The tests check the warnings instead. `test_seed_angles_under_sector_admission.py` always
  passes `theta_ref` and uses H6, where N = n, so it does not cover this path.

**D2.**
- **Why the subspace is molecule-sized:**
  - Seed "10" builds all C(16,10) = 8,008 Ω_max sectors.
  - `adaptive_round_policies.py:10` gives every seed state its fixed shots in round 1.
  - Spin completion runs before each round's solve (`utils_sample_reallocation_optimized.py:883-891`).
- **Contrast.** N2's seed "0" is one closed-shell sector, and its subspace stays ≤ b.
- **Test proposed:** run the seed stage, then round 1's draw and spin completion at b = 1, without the solve, and predict
  |subspace| = 2,018,016. This was run for the seed determinant (252 determinants), but not for seed "10". There, the seed
  stage's 8,008 states hold 2,018,016 determinants, and round 1's bag is derived from that.

**D3.**
- **What was built:** per state, `Uvec_full` and `vec_full` of length Σ_k d_k; also `Umat_total` and `Vmat_total`, each
  (Σ_k d_k) × K.
- **Who read them.** In main.py and the admission code, no one: `main.py:451`, `main.py:529` and
  `psi0_referenced_angles.py:310` keep only elements [2] and [3], and [2] appears only in `len` asserts. The legacy
  `prepare_UCSF.py` reads [0] and [1] (§10).
- **Memory:** about 3·K·Σd·8 B. Three independent tracemalloc measurements agree with this at the (22e,16o) seed.
- **Failure scenarios:**
  - An admission round at (22e,16o) that admits thousands of seniority-6 or seniority-8 sectors at once: 4.8 GB at 5,000
    seniority-8 sectors (reviewer 1); 23-92 GB if one seniority is admitted whole (reviewer 3).
  - Pathway 2 over every 14o sector: 16 GiB per array.
- **Tests proposed:** peak memory stays O(K), and UCSF cache entries stay byte-identical (the seed stage's `--compare_cache` at
  14o, plus one 10o cell end to end). Both were run (§3, §6).

**D4.**
- **Callers:** called at `main.py:2476` in every non-split final solve, including post-processing runs.
- **Why the FCI embedding is not needed:** for ψ supported on the subspace P, ⟨ψ|S²|ψ⟩ = ψᵀ(P S² P)ψ.
- **Records:** the line's format is parsed at `parameter_sweep_naive_grid_search.py:639` and by sqdlab. The parsers read the new
  lines as before (`phase2_review_fixes/d4_driver_parser_on_new_spin_lines.txt`).
- **Trillium:** it may be the slow ⟨S²⟩ seen there (not confirmed).
- **Test proposed:** the two values agree on stored 10o final states. This was run on 1,122 states (§6).

**D5.**
- **Where the fallback comes from:** `parameter_sweep_naive_grid_search.py:906-908` always passes an order, falling back to
  `global_energy_lowering`. sqdlab's `DEFAULT_PAIR_ORDER` is the same.
- **main.py's own default** is `fermi_level_distance`.
- **Studies that get the energy loop because they declare no order:** `n2_10o_end_to_end` and `fe2s2_10o_end_to_end`; the fixed
  arms of `n2_14o_window0-13_end_to_end`; the `*_important_reruns` studies.
- **The builders:** `construct_Hmat_CSFs` and `construct_Hmat_CSFs_paral_triu` (`utilcsf.py:4066`, `:4100`) have no size check.
  The serial one checks orthonormality, and the parallel one does not.
- **Resolved in several places:**
  - The omitted order: the main.py parser, the signature default of `compute_pair_selection`, sqdlab and the driver.
  - The `theta_ref` default: `main.py:1945-1956`, `sqdlab/ucsf_states.py:87-95` and `sqdlab/sweep.py:73-75`.

**D6.**
- **The θ = 0 builds:** `select_ia_pairs_parallel.py:166, 177` → `prepare_UCSF_generic:2448`. That is 6,543 calls in the N2
  headline and 960,960 at the (22e,16o) seed.
- **The unused determinant:** `utilcsf.py:536` computes `det(expmat)` and never reads it. Its check is commented out at
  `:545-547`.
- **A discarded operator:** `ucsf_diagonal_energies` builds one PyCI operator per admitted state each round, and its result is
  discarded (row 12).
- **The closed form:** reviewer 5 verified G³ = −G exactly (6e/7o, s = 0 and 2). Π(1 + sin θ G + (1 − cos θ)G²)v matched the
  dense result to 0.0.
- **Size at (22e,16o):** the 4,368 case arises only if the closed-shell sector is admitted: 55 pairs at about 4 s each.

**D7.**
- **Seed CSFs:** 8,008 at (22e,16o), 12.9 s (row 23).
- **The prefilter as proposed:** check the CSF's spatial occupation with `make_pair_ex_space_fast`'s own rule
  (`utilcsf.py:651-667`). It gave 0 mismatches on N2 (10e,10o), 512 CSFs × 45 pairs (reviewer 2). Windows that do not start at
  orbital 0 were not checked; they are now (D7).
- **Duplicate removal:** it repeats for every admitted sector with few open shells. That is about 3 s per 14o seniority-2 sector
  and about 14 min per (22e,16o) seniority-0 sector (measured since: 677.7 s).
- **`residual_outside_bag`:** its columns grow toward FCI: 96 % of FCI at N2 10o, and most of the 19M at (22e,16o) after round
  1.

**D8.**
- **docs/20:** `docs/20_CODE__ARCHITECTURE.md` §3.8, line 268 at review time, about the emulation's cost. Line 269, "a lookup
  per listed determinant", left out the Slater-Condon diagonal computed for each listed determinant.
- **The handoff:** at `theta_ref "0"`, `build_seniority_reference_state` lists 1 CSF, and the dynamic log shows 1. The 1,001 is
  the pattern count at Ω_max = 10.

**D9.**
- **Amplitude access default:** `main.py:2225`; the flag is `--no_explicit_access_to_qsense_amplitudes`. Every current study
  declares it off.
- **The cache key** (`csf_ucsf_cache.py`):
  - A pathway-2 run whose `--seniorities` equal a pathway-1 seed set, sharing a cache directory, would load the seed-only donor
    angles.
  - The opposite direction was guarded only for donor > 0 (`main.py:341-347`).
  - No current pair of studies collides. Reviewer 1 found this; it was not reproduced.
- **No warm-up** (`sqdlab/sweep.py:132`): concurrent calls each recompute the seed stage, up to 6 × 3.4 GB at (22e,16o). Writes
  are atomic, so only work and memory are duplicated (reviewer 4).
- **sqdlab span solve:** `sqdlab/ucsf_states.py:84-86` solves the CSF span on a cache miss, though its docstring says nothing
  uncached is computed (reviewer 2).
- **`pyci_coupling_to_bag`:** O-43 blocked the same structure in `residual_outside_bag`, but this one had no row blocks. Its
  memory was not measured (reviewer 1).
- **Dead code:** `project_onto_max_seniority` in the sweep driver had no caller.

### F. Checks that hold

- **`DENSE_SPIN_SOLVE_MAX_DETS = 200`:**
  - It is a strict `n < 200` on `len(wfn)`, the spin-completed subspace that is solved.
  - Every subspace solve goes through `ground_state`: the rounds, the final solve and the rotation.
  - The largest dense case seen is 56.
  - `DENSE_BELOW = 64` and `DENSE_SOLVE_MAX_DIMENSION = 400` also compare the dimension actually solved.
- **Pathway-2-only sites are refused under admission:**
  - the CSF-span screen at `main.py:899-901`;
  - the energy-loop, secular and pool-ground-state orders at `main.py:890-897`;
  - donor lists through `donors_from_these_csfs=admits_sectors`;
  - `--read_only` builds no CSFs;
  - the only exception is D1.
- **Feeds-a-decision is clean:**
  - main.py and its modules import no reference, benchmark or sqdlab code. The only baseline function main.py imports is the
    split-spin solver, which no study uses.
  - `ReoptScorerArgs` carries no reference.
  - The rounds and stopping rules read only round summaries.
  - The rotation uses the subspace's RDMs.
  - `[SPIN]` is printed and parsed into records only.
- **Reproduction:** both 10o headline cells reproduce their stored final energies bit for bit under the logger.
- **Since the fixes:** none of the above changed. Pathway 1 still runs no dense diagonalization over an exponentially large
  space unless D1's old path is asked for.

### G. Coverage gaps

- **N2 14o:** only the seed stage ran under the logger, so the 14o round sizes come from formulas. Since then, one stored 14o
  admission cell ran end to end without the logger (§6).
- **(22e,16o):** no round was solved. Round sizes are derived. The 9-minute rebuild is an estimate built from measured unit
  costs. The feared 130 GB of copies were measured as 4.3 s of memcpy per round, and there is now one copy per round (table
  item 5). Round 1 with the seed determinant was run up to its spin completion (252 determinants).
- **D1 at 14o and (22e,16o):** not run, since it would exhaust memory. The H2O run shows the mechanism, and the sizes follow
  from the counts.
- **Static only or not audited:**
  - sqdlab's diagnostic internals: only the feeds-a-decision boundary was checked;
  - the AVO path, the `en_config` and bandit scorers, and the pool orders;
  - PyCI's `op.solve` (a possible dense fallback at small n);
  - how PyCI's `sparse_op` builds its operator. The claim that it visits every excitation of each row comes from its documented
    algorithm, not from its source. The linear-in-rows timing of §4 is consistent with it;
  - thread settings of the pathway-2 worker pools.

### H. The review's handoff, and what became of it

| The review asked | Outcome |
|---|---|
| D1: (a) require an explicit `theta_ref` under admission, or (b) refuse a multi-pattern Ω_max reference | neither. The seed determinant is the reference, and the old path warns (O-57) |
| D2: take up O-56, or accept a molecule-sized round 1 | O-56 taken: `--seed_reference_determinant` with `--seed_reference_name` (O-56, O-63) |
| D5: refuse studies with no declared pair order, and add a size check to the dense CSF builder | a warning and the docs/20 rule; no refusal and no size check (O-58) |
| Which items of the asymptotic table to schedule | every bit-identical one: items 1, 4 (another way), 5, 6, 7, and D6-D7's wasted work. Item 2 is out (last bits; O-38). Item 3 is not possible (§4) |
| Whether to adopt the rewrite of the classical-cost paragraph | the owner's call. The rewrite stands as written (§5) |
| Proposed ledger entries | D1 → O-57; D2 → O-56 (and O-63 for the name); D3 and D4 → O-59; D5's warning and D9 → O-58; items 1, 4 and 5 with D6-D7 → O-60; item 2 → O-38 (corrected); D8 → done with the fixes. New: O-61, O-62, O-64, O-65, and R-54's row |

### I. Replication

Run everything with `.venv/bin/python` from the repository root, never `uv run`.

**The review's runs:**
- **The logger, its scripts and its runs** are in the study folder:
  - `scripts_of_the_review/`: `sitecustomize.py` (the logger), `run_cell.py`, `run_seed.sh`, `summarize.py`,
    `complexity_timings.py`, `round_cost_split.py`.
  - `baseline_runs_of_the_review_2026-12-05/<run>/`: each run's exact commands (`sample.cmd`, `pp.cmd`), stdout and stderr,
    logger output (`log*`), samples and caches.
  - The reviewers' own check scripts (`reviewers/`) and `sparse_op_rows_scaling.py` remain only in the session scratch folder
    (Appendix A), which is temporary.
- **Enabling the logger:** `PYTHONPATH=<folder of sitecustomize.py> DENSE_LOG_DIR=<log dir>`. It writes one `dense_<pid>.json`
  per process.
- **The headline and pathway-2 cells.** Run `run_cell.py <stored results folder> <b> <admission threshold> <out>`, or
  `run_cell.py <stored results folder> '<json of config values>' <out>`. It rebuilds the commands with the sweep driver's
  `main_command` from the stored records.
- **The seed stages.** Run `run_seed.sh <tag> <seed_stage.py arguments>`. It runs
  `experiments/seed_stage_checks_2026-12-03/seed_stage.py` under `/usr/bin/time -l` and `caffeinate`. The N2 14o command, from
  the repository root:

  ```
  run_seed.sh n2_14o_1.10_seed \
    hamiltonians/N2_at_different_stretch_distances/14o/minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_14o10e_FCIDUMP \
    0 13 0 13 --max_seniority 10 --nparal 1 --orbene_source sidecar --pair_amplitude_source en-csf \
    --theta_ref_seniority 0 --en_csf_angle_cap_magnitude fifth_pi \
    --ucsf_pair_excitation_order fermi_level_distance --initial_sectors 0
  ```

  The (22e,16o) command is the same, with these arguments: FCIDUMP `hamiltonians/Fe2S2/FFP/fe2s2_22e16o_casscf_FCIDUMP_20261009`,
  window `0 15 0 15`, and `--orbene_source diag_h1 --theta_ref_seniority 10 --initial_sectors 10`.
- **Summaries.** `summarize.py <log dir> [--ops=a,b] [--min-size=N]` prints one line per (operation, call site), with the largest
  dimensions, the count, the seconds and the caller.
- **Micro-timings.** `complexity_timings.py`: set `CASES` for the rebuild timing; the diagonal timing needs
  `orbene_source="diag_h1"` at (22e,16o). `round_cost_split.py <sample file>` prints the round cost split.

**The checks of the fixes** (every script is in the folder named, and its outputs are next to it):

| Check | Script |
|---|---|
| a stored cell from its record, through the worktree's driver | `phase1_seed_configuration/run_cell.py`; comparisons with `compare_runs.py` and `phase4_final_replication/compare_with_the_stored_record.py` |
| a baseline command replayed on the worktree's code | `phase2_review_fixes/replay_baseline_command.sh`; ψ0 rebuilds paired with `match_psi0_rebuilds_by_content.py`; pair selections with `compare_pair_selection_pickles.py` |
| a seed stage without the logger, with `--compare_cache` | `phase2_review_fixes/run_seed_stage.sh` |
| main.py up to round 1's spin completion, no solve | `phase1_seed_configuration/run_main_until_the_first_solve.py` |
| D3 memory, D4 on stored states, `pyci_coupling_to_bag` | `phase2_review_fixes/check_d3_make_uvec_full_memory.py`, `check_d4_spin_old_against_new.py`, `check_pyci_coupling_old_against_new.py` |
| the speed-ups, old against new | `phase3_speedups/check_item1_pair_placements_old_against_new.py`, `check_item3_diagonals_old_against_new.py`, `check_items5_6_pair_screen_old_against_new.py`, `time_item4_round_residual_key.py`, `profile_residual_outside_bag_14o.py` (the old code in `before_phase3_code/`) |
| the replication set | `phase4_final_replication/run_the_replication_set_except_item5.sh`, `run_item5_the_cheapest_stored_14o_admission_cell.sh`, `scan_14o_admission_cells.py` |
| the seed name, the lock, the parser | `phase5_seed_name_and_no_repeated_builds/run_the_seed_name_checks.sh`, `run_two_concurrent_n2_headline_sample_stages.sh`, `run_two_concurrent_n2_14o_seed_stage_warm_ups.sh`, `run_the_driver_alone_with_two_jobs.py`, `check_round_file_parser_old_against_new.py`, `run_the_three_10o_baseline_cells.sh` |
| the patch for main | `phase6_consolidated_document/write_the_patch_and_check_it_against_main.sh` |
