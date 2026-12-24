# Code architecture

Read this before a change that crosses modules. Every claim names a file and, where it helps, a function. Check a claim against the
code before you rely on it for a numerical result.

Revised 2026-12-16 from the file on disk (sha256 `bc39a74b01632b2ce021a9dea799dd247eaf4f9b6ac5e51fa502592d559a9fd1`, 177,539 bytes),
checked against `main` at `437cf4b8d` plus the uncommitted `sqdlab/` figure edits. Dated changelog paragraphs, branch names and test counts
of the old file were cut. History is in `git log`, bug ledger entries and `docs/investigations/README.md`.

| label | meaning |
|---|---|
| ACTIVE | on the production path of `main.py` or of the studies of the paper |
| EXPERIMENTAL | investigation only |
| DEPRECATED / LEGACY | kept to reproduce old results or read old files; do not build on it |

Terms (full list: top of `docs/21_CODE__BUG_LEDGER.md`). *Seniority* of a determinant: its number of singly occupied orbitals. *Sector*: the
determinants with one set of singly occupied orbitals (one open-shell pattern). *CSF*: spin-adapted configuration state function. *UCSF*: a
CSF after a product of pair-excitation rotations exp(theta G), a classical emulation of the state a circuit would prepare. *Bag*: the
determinants sampled so far. *psi_0*: the lowest eigenvector of H in the bag. *Exact PT*: the Epstein-Nesbet second-order score of the
determinants a state has not yet contributed to the bag.

---

## 1. What the code is for

A toolbox for sample-based quantum diagonalization. Standard SQD samples determinants from one UCJ state and diagonalizes H in their
span. Here the single state is replaced by one UCSF per sector. The shots of each round are split over the states by a score computed
against the previous round's ground state, sectors are admitted when H connects them to psi_0 strongly enough, and the run decides when to
stop. UCJ-SQD, random bitstrings with configuration recovery (random-CR) and HCI are the baselines.

The paper's studies are three TOML files in `studies/`:

| study | system |
|---|---|
| `n2_10o_rounds_and_shots_decided_during_the_run_grid.toml` | N2 cc-pVDZ (10e,10o) at 1.10, 1.50, 2.50 A |
| `n2_14o_window0-13_rounds_and_shots_decided_during_the_run.toml` | N2 (10e,14o), CSF window 0-13 |
| `fe2s2_10o_rounds_and_shots_decided_during_the_run_grid.toml` | [2Fe-2S] (10e,10o) CASSCF active space |

Earlier studies are in `studies/old_adhoc_and_neg/`. The stored runs behind the dashed reference curve are described in `studies/legacy_reference_runs/`
(they cannot be rerun: `main.py` lost three flags). Which blocks regenerate their runs: [reference/studies_layout_and_regeneration.md](reference/studies_layout_and_regeneration.md).

Hamiltonians are in `hamiltonians/` (N2 10o and 14o at three bond lengths, [2Fe-2S] (10e,10o) and the (22e,16o) CASSCF carve, H2O 6o/8e, H2).
The exact-state seniority notebooks (`hamiltonians/N2_at_different_stretch_distances/14o/gs_seniority_14o.ipynb`,
`hamiltonians/Fe2S2/FFP/gs_seniority_fe2s2.ipynb`, helpers in `exact_state_seniority_analysis.py`) read the exact ground state. They are
diagnostics, not part of the method.

---

## 2. Data flow of one `main.py` run

```
 FCIDUMP (+ <name>_mo_energy.npy sidecar)                 hamiltonians/make_fcidump_and_ccsd.py makes both
   |  main.load_molecular_data -> fcidump_orbene.fcidump_to_utilcsf
   v
 seed: --initial_sectors, or one determinant (--seed_reference_determinant)       fixed sectors: every sector of the run
   |  main.CSFs -> utilcsf.generate_CASCI_space                 [cache: csf_ucsf_cache]
   v
 pair pool + angles                utilcsf.prepare_grouped_ia_pair_amplitudes; en-csf: per_csf_thetas.compute_per_csf_thetas
   v
 pair selection + UCSFs            select_ia_pairs_parallel -> utilcsf.make_Uvec_full            [cache: csf_ucsf_cache]
   v
 rounds                            utils_sample_reallocation_optimized.adaptive_sample
   |   round r: score admission and allocation against psi_0 of round r-1 -> admit sectors (their states are built now,
   |            sector_states_at_admission) -> split shots -> multinomial draws (main.sample_from_csf) -> spin completion
   |            -> PyCI solve (singlet-targeted with --enforce_spin_symmetry) -> psi_0, E0
   |   stop: --rounds_policy (fixed number, or the first round that lowers E0 by less than epsilon_1)
   v
 final solve over the bag (spin completion with --enrich_samples)
   v
 optional orbital rotation         orbital_rotation_utils.run_rotation_and_report (micro-CASSCF in the sampled space)
   v
 stdout: last line = energy before rotation; stderr: [TIMING] [SPIN] [THETA] [ROUNDS] [SEED] [ROTATION] [CACHE]
   |  experiments/parameter_sweep_naive_grid_search.py parses these into param_sweep_results_*.jsonl
   v
 sqdlab.report                     figures, tables, CSVs of a study
```

Without `--sector_admission_scorer` every sector of the run's seniorities is built before round 1 and stays active ("fixed sectors").
Sector admission is the method of the paper; fixed sectors are the ablation arm.

---

## 3. Subsystems

### 3.1 Hamiltonian and CCSD preparation - ACTIVE

`hamiltonians/make_fcidump_and_ccsd.py`: RHF (with `--stabilize`, which follows an internal instability until the RHF is stable), CASCI,
FCIDUMP, `<name>_mo_energy.npy` sidecar and CCSD T1/T2 for the UCJ baseline. `--fcidump_file` with `--freeze_orbitals` runs CCSD in the
FCIDUMP's own basis instead of re-running `mf.kernel()`, which would undo a deliberate rotation. `hamiltonians/generate_fcidump_sweep.py` loops over
geometries. Frames of the same system differ only by an orbital rotation (`sqdlab/references.py`).

Orbital energies for MP2 angles: `fcidump_orbene.py`. `--orbene_source auto|sidecar` need a mean-field `.npy` sidecar and stop without
one; `diag_h1` is deprecated; `broken` reaches the closed-shell Fock-diagonal reconstruction in `main.fcidump_to_utilcsf` and is wrong for open-shell
and active-space FCIDUMPs ([2Fe-2S]). Correlated CASSCF energies must not be used as MP2 denominators (`docs/reference/mp2_orbital_energy_policy.md`;
`validate_sidecar_source` rejects the known ones).

### 3.2 CSF generation - ACTIVE

`utilcsf.generate_CASCI_space` enumerates singlet CSFs per seniority through genealogical spin coupling. `main.CSFs` calls it with
`l_pair_ex=False, l_single_spin_coupling=True`. Invariant (docstring of `per_csf_thetas.py`): the sampled CSFs, `psi_ref` and the donor
table are generated with the same flags, except `psi_ref` at the highest seniority.

`csf_span_screen.py`: the optional CSF-span screen (`--csf_span_weight_threshold`, fixed sectors only; refused with admission). It
diagonalizes H in the span of the generated CSFs (PyCI sparse H, interleaved-to-PyCI phase, deterministic Lanczos start checked against a
random-start solve) and keeps the CSFs with |c|^2 above the threshold. A threshold just above zero drops the states of wrong point-group
symmetry (about 75 % of the 7,099 states of N2 (10e,14o) window 0-13). Per-state seeding indexes streams by position, so a screened and an
unscreened run draw differently.

### 3.3 Pair pool and rotation angles - ACTIVE

`--pair_amplitude_source`:

| source | angle |
|---|---|
| `mp2` (code default) | `<aa|ii>/(e_i - e_a)` used directly as the angle; exactly degenerate pairs get pi/4; `0 < |de| < 1e-5` is clipped to +-pi/4 (`utilcsf.prepare_mp2_amplitudes_actmo`) |
| `en` | Epstein-Nesbet ratio against the closed-shell determinant (`prepare_en_amplitudes_actmo`) |
| `uniform` | every pair pi/4 |
| `en-csf` (all studies) | `per_csf_thetas.compute_per_csf_thetas`: per (CSF, i, a) `arctan(c2/c1)` from Epstein-Nesbet coefficients against a reference `psi_ref`; every angle capped |

The cap is `--en_csf_angle_cap_magnitude` (`quarter_pi` default, `fifth_pi` in every study, `sixth_pi`, `third_pi`; `THETA_CAP` in
`per_csf_thetas.py`). At exactly pi/4, cos = sin and some configurations become unreachable by exact cancellation (ledger O-36).
`per_csf_thetas.py` tiers: `direct` (the row has a usable coupling), `donor` (|c1|-weighted mean angle of rows connected to `psi_ref`),
`pool` (only with `--supplement_en_by_mp2`, kept to reproduce old runs), `discarded` (theta = 0). `psi_ref`'s own rows are clipped to +-pi/4 and
seeded into the donor table. The stderr line `[THETA] direct=... donor=... pool=... discarded=... intruders_direct=... capped=...` is
stored in the UCSF cache manifest. Known limitation: with several pairs per CSF each theta is derived as if alone, so the reference weight is
the product of cosines (over-rotation).

Reference of the angles (`--en_csf_angle_reference`): `fixed_reference` (code default) or `previous_round_psi0`. With the second, a sector admitted
in a round is built from that round's psi_0 (`psi0_referenced_angles.Psi0ReferencedUcsfBuilder`, donors among the sectors admitted in the
same round, cache of angles under `<cache_dir>/psi0_referenced_ucsfs/`). The option values, file tokens and the validation rule set are in
`en_csf_angle_options.py` (standard library only; `main.validate_arguments`, the sweep driver and sqdlab study loading all call it).
`--en_csf_angle_donor_source` no longer exists.

`psi_ref` of fixed sectors: `--theta_ref_seniority` (default the highest seniority; the lowest-diagonal-energy CSF of that sector after a full
diagonalization, dense and costly at (22e,16o)), `--theta_ref_determinant` (one determinant, for example `aaaaabbbbb`; E_ref is its diagonal
energy; no diagonalization), `--theta_ref_hf` (deprecated).

**The seed under sector admission** (`main.seed_selection_and_reference`, `seed_reference_determinant.py`). The seed is either the sectors of
`--initial_sectors` or one determinant, `--seed_reference_determinant STRING` with `--seed_reference_name NAME`. The string has one character
per spatial orbital: `2` doubly occupied, `a` alpha, `b` beta, `0` empty (core `2`, orbitals above the window `0`); examples: N2 HF
`2222200000`, [2Fe-2S] (10e,10o) antiferromagnetic `aaaaabbbbb`, (22e,16o) `aaaaa222222bbbbb`. The determinant's open shells are the seed
sector; the seed state before its pair rotations is the determinant itself, so round 1 at (22e,16o) holds 252 determinants, not 2,018,016. With
a selected pair it is also the angle reference (E_ref = <ref|H|ref>); without a pair no reference is built, so no dense Omega_max reference
exists on this path (bug ledger O-55, O-56). The string wins over `--initial_sectors`, `--theta_ref_seniority` and `--theta_ref_hf`, each ignored
with a warning. The name appears in file names (`_<NAME>`) instead of the determinant to keep export names under 255 bytes; it is in no cache
key. Its rule (`seed_reference_name.name_errors`): words of letters and digits joined by single underscores, no word that is a token
`main.py` writes in the adaptive file-name infix. `sqdlab.layout.ROUND_FILE` is the one parser of these names. A seed with pairs borrows
donors from the seed states' own rows only (`donors_from_these_csfs=True`; key field `en_csf_angle_donors = "seed_states"`).

### 3.4 Pair selection and UCSF construction - ACTIVE

| file / function | responsibility |
|---|---|
| `select_ia_pairs_parallel.select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel` | per CSF, screens pool pairs by the energy lowering of the augmented CSF space; parallel over CSFs. Deterministic start vector and tie break (`lowest_eigenpair`, `order_by_improvement`, `IMPROVE_TIE_HA = 1e-10`; ledger R-1) |
| `ucsf_pair_excitation_orders.ordered_pairs` | the order in which a UCSF's non-commuting pair rotations are applied: `--ucsf_pair_excitation_order`. **Default and every study: `fermi_level_distance`** (orbital-index distance from the CSF's Fermi level, a function of the sector alone). `global_energy_lowering` was the default until 2026-11-19 and is what a record without an order means |
| `utilcsf.make_pair_ex_space_fast`, `make_iapair_genmat_fast`, `make_Uvec_full` | excitation space, generators, U = product of exp(theta T_ia) applied to each CSF. `make_Uvec_full` builds the full-space matrices only with `build_full_space_matrices=True` |
| `main.UCSFs_from_pair_amplitudes`, `main.compute_pair_selection` | pool -> selection -> angles -> UCSFs |

Under sector admission only orders that depend on the sector alone are allowed (`ORDERS_FROM_THE_SECTOR_ALONE` in
`ucsf_pair_excitation_orders.py`: `diagonal_energy_gap`, `two_state_lowering_vs_own_csf`, `fermi_level_distance`, `uniform_random`). The
other orders are kept for fixed sectors and old records. **Every study must declare its pair order** (`pair_order` in a study,
`--ucsf-pair-excitation-order` for the driver): a study without one falls back to the dense energy-loop order and prints a warning
(`sqdlab.sweep.undeclared_pair_order_warning`).

AVO (`--avo`): `main.ucsfs_from_avo` -> `select_ia_pairs_avo_parallel` -> `avo_utils.py`; BFGS-optimized angles. Untested since 2026-12-20 (`test_avo_*.py` at `3f90238c6`), in no
study. EXPERIMENTAL.

### 3.5 CSF/UCSF cache - ACTIVE

`csf_ucsf_cache.py`: content-addressed (FCIDUMP and sidecar bytes hashed), `.npy` plus a JSON manifest, never pickle. `CACHE_VERSION = 2`
(v1 entries hold the old random pair order). **The key does not cover the angle code**: a change in `per_csf_thetas.py` does not invalidate
entries, so such a change must add a key field (as `en_csf_angle_cap`, `en_csf_angle_cap_magnitude` and `en_csf_angle_donors` did; ledger O-8).
Key fields appear only when set, so older entries keep their keys: `csf_span_weight_threshold`, a non-default pair order (`__pairorder-<order>`),
`seed_reference` (`__seeddet<string>`), `en_csf_angle_donors`. `--build_the_ucsf_cache_entry_only` stops `main.py` once the UCSF entry is
built or found (the warm-up of 3.11).

**No entry is built twice at once.** `CacheEntryLock` is an exclusive `fcntl.flock` on `<cache_dir>/.locks/<key>.lock`. Every get-or-build site
loads first and, on a miss, takes the lock, loads again, then builds and saves (`lock_then_load`). A process holds one lock at a time. It
covers the CSF and UCSF entries, the CSF-span weights and the psi_0 rebuilds. A waiting process prints `[CACHE] waited <s> s for <key>`.

`sector_pair_selection_cache.py` (a per-sector cache of pair selections) is committed and tested but no code calls it: the idea was closed as not worth doing (ledger O-65). A
psi_0-referenced run keeps its pair selection in the UCSF entry (`pair_selection.pkl`) and refuses to start without it.

### 3.6 Sampling - ACTIVE

`main.sample_from_csf(method="honest")`: multinomial draws from |c|^2 of a UCSF; determinants are deduplicated on the fly by their integer key. The
`pick_top` method (`sqd.expected_unique`) is used only by `standard_sqd.py --pick_top_sds`. `--per_state_seeding` gives each state its own random
stream (keyed by the state's rank), so runs that share a seed share draws (common random numbers; `docs/reference/per_state_seeding.tex`); every
study uses it. `--flat_sampling_within_each_state` draws 1/n per determinant of a state instead of |c|^2 (an ablation arm). Uniform allocation
without adaptation is `shots // n_states`; it is also the prior of round 1. The clairvoyant allocations were removed on 2026-11-18.

### 3.7 The adaptive loop - ACTIVE

`utils_sample_reallocation_optimized.adaptive_sample` owns the bag, the spin completion and the reference solve. A round scores admission and
allocation against the preceding round's bag and eigenpair, then samples, completes spin partners (`--enrich_between_rounds`) and solves.
`--enrich_samples` alone affects only the final solve.

**Sector admission** (`--sector_admission_scorer`, `--sector_admission_threshold`, `--initial_sectors`). Each round after the first:

| step | where |
|---|---|
| H psi_0 on the determinants outside the bag | `residual_outside_bag`: `pyci.add_hci` at epsilon 0 lists the single and double excitations of the bag; blocks of 4,096 bag rows (`RESIDUAL_ROWS_PER_OPERATOR`) build one sparse operator each, r_D = sum_I H_DI c_I. The operator build is most of the cost. Operators are built into reserved room (`new_pyci_operator_without_growth_copies`; peak about the operator, not 3-4x) |
| score of each sector H reaches | `sector_residual_norms`: sum of r_D^2 per open-shell pattern over the determinants of the CSF window (D_res) |
| admission | every sector not yet admitted with score above the threshold: `support_residual_norm_not_squared` scores sqrt(D_res) in Ha (all studies), `support_residual_norm` scores D_res in Ha^2 |
| states of the admitted sectors | `sector_states_at_admission.SectorStatesAtAdmission`: CSF, pairs, pair-excitation space from the open-shell pattern alone (`open_shell_sectors.py`), angles referenced to psi_0 |
| shot allocation | the allocation scorer reads <d|H|psi_0> from the same residual |

A sector's uid and rank are computed, never listed (`open_shell_sectors.sector_uid`, `sector_rank`); the rank indexes the state's random stream.
Required under admission (`main.validate_arguments`): `--pair_amplitude_source en-csf`, `--en_csf_angle_reference previous_round_psi0`, a pair order
from the sector alone, the pair window equal to the CSF window. Admission is independent of `--adaptive_sampling_scorer`, which allocates the shots
of the admitted states. A newly admitted sector gets no extra batch: its state competes in the allocation scorer like every other (scorers that score a
never-sampled state 0 are refused under admission). Removed on 2026-11-18: admission from a pool of pre-built states, gradual sector growth
(`--gradual_sector_growth`, `--sector_step`), the D_2state admission score. Stored runs still load; sqdlab keeps them as read-only legacy knobs.

**Allocation scorers** (`--adaptive_sampling_scorer`):

| value | what it is |
|---|---|
| `en` | exact PT: Epstein-Nesbet score over the unseen determinants of each state (`make_en_scorer`). With `--no_explicit_access_to_qsense_amplitudes` (every study) every out-of-bag determinant of a state's list counts, zero-amplitude ones included (ledger O-33). Amplitude access is on by default for backward compatibility: state it explicitly |
| `en_config` | spin-adapted EN per unseen spatial configuration; needs `--enrich_between_rounds` |
| `residual_norm`, `residual_norm_not_squared` | the energy gradient: sum <d|H|psi_0>^2 in Ha^2, and its square root in Ha |
| `uniform_sectors` | every active state scores the same (the uniform arm under admission) |
| `en_bandit_loo`, `en_bandit_block`, `en_bandit_loo_goodturing` | sample-based estimators with a sliding window (`--en_bandit_window`, `--en_bandit_beta`); they lost to uniform (negative results A1-A8); refused under admission and under the threshold rounds policy |

Numerical guards: `P_MIN = 1e-16`, `COEFF_CUTOFF = 1e-13`, `DIV_GUARD = 1e-13` (details: `docs/reference/adaptive_scorer_gauge_and_floors.md`). The scorers
`product_space_en`, `string_novelty`, `diagonal` and the single `en_bandit` are gone but still appear in the help text of `--adaptive_sampling_scorer`;
passing them raises `ValueError`.

**Rounds and shots per round decided during the run** (`adaptive_round_policies.py`; specification `docs/solved/plan_2026-11-19_rounds_and_shots_per_round_decided_during_the_run.md`):

| option | values |
|---|---|
| `--rounds_policy` | `fixed_number_of_rounds` (code default; `--adaptive_n_rounds`), `until_energy_lowering_below_threshold` (ends after the first round r >= 2 with E0(r-1) - E0(r) below `--rounds_policy_energy_lowering_threshold` epsilon_1, Ha) |
| `--shots_per_round_policy` | `even_split_of_total_shots` (code default; `--shots` over the rounds), `fixed_shots_to_highest_scored_state` (the highest-scored state gets b = `--shots_per_round_policy_fixed_shots`, the others in proportion to their scores, round total ceil(b sum s_i / s_max)), `fixed_shots_to_lowest_scored_state` (with `--shots_per_round_policy_score_floor`), `fixed_shots_to_highest_scored_state_only` (only the top state gets b, round total b) |

The two non-default values go together and refuse `--shots` and `--adaptive_n_rounds`. Round 1 gives b shots to each seed state. A round that funds
no state is recorded with 0 shots and ends the run (`stop_reason = no_score_left`); a failed solve raises, so the run fails and is rerun (ledger O-75). Under `b_max` the top state can get
b + 1 shots (a limitation, section 3 of the ledger). The reason of the last round is in `[ROUNDS] rounds=... shots=... stop=...` on stderr. Past 2^40 shots a round is
split in exact integers (ledger R-53). The scorers the threshold policy refuses and the option rules are `round_policy_option_errors`, called by `main.py` and the driver
(`SCORERS_WITH_AMPLITUDE_ACCESS`, `SCORERS_BLIND_TO_NEVER_SAMPLED_STATES` are in the same module). File tokens: `_shotsbmax<b>`, `_shotsbtop<b>`, `_shotsbmin<b>[f<floor>]`,
`_roundsdE<epsilon_1>`, `_admitDres<threshold>`, `rootDres` and `rootresnorm` for the not-squared scorers. `main.export_file_stem` builds the export name and
`validate_arguments` refuses a run whose names would pass 255 bytes (ledger R-54).

**Round 1.** `--first_round_uniform_frac u` (fixed-round runs only): round 1 is one uniform pool of ceil(uN) shots over the round-1 states. `--exploration` is retired and
accepts only 0. `_round_schedule` validates the round budgets before any CSF is built. Round 1 is logged as `shots_explore`.

**Stopping and resuming.** `--file_that_stops_the_rounds FILE` (`stop_reason_or_a_stop_file`): after each round, a file holding a round number the run has reached (or
no number) ends the rounds with every output written. The run's own outputs are written only when the rounds end.
**Round files after every round (2026-12-18).** A threshold-rounds run that exports round history and subspace ground states (`main.writes_the_rounds_so_far`) also writes, after every
round (`adaptive_sample(on_round_end=...)`), the four files a resume reads (`round_history`, `round_summary`, `scorer_diagnostics`, `round_psi0`) into `<output_dir>/rounds_so_far/<export stem>/`,
one folder per cell because the parallel cells of a grid call share `output_dir` (O-74).
The final export uses the same writer (`write_round_files`). The files go into `<export stem>.writing/` and are swapped in, so a kill during the write leaves the previous
round's set (in the cell's folder, or in `<export stem>.old/` between the two renames). The cell's folder is removed once the run's own outputs are written; the empty `rounds_so_far/`
stays, since removing it can race another cell's first write. A run killed by a signal or a wall-time limit keeps its folder and resumes from its `round_psi0` file. In that folder the
last summary row's `stop_reason` is empty unless the run ended there.
Written because job 3144429 (three [2Fe-2S] (22e,16o) runs, 15 h limit each) was cut in round 10-11 and saved nothing.
`--resume_after_the_rounds_in_round_psi0_file F`
(`rounds_of_a_saved_run.py`; needs `--per_state_seeding` and the threshold rounds policy) replays each saved round (admission, shots drawn again from the per-state seeds,
E0 and psi_0 read, not solved), checks that the replayed bag equals the saved one, then continues from the saved eigenpair. Resumed N2 (10e,10o) runs write every output of the
uninterrupted run bit for bit, and so does a run killed (SIGKILL) after round 2 or later and resumed from its `rounds_so_far/` folder; the round files after round k equal those of a run
stopped at round k, except for that last `stop_reason` (`test_main_end_to_end.py`, a long test; the 12 tests of `test_resume_after_the_rounds_of_a_saved_run.py` are at `3f90238c6`). `--residual_couplings_kept_across_rounds_gib` (default 4, per process) keeps each bag
determinant's couplings to the outside between rounds, with identical results (`residual_outside_bag_across_rounds.py`; ledger O-67).

**Parked, not on `main`:** a stop on the run's own estimate of its error (`--rounds_policy_estimated_error_threshold`, commit `e2a081ec` on branch
`estimated-error-stop-and-second-order-energy`; `docs/unsolved/extensions_and_future_plans/plan_2026-11-24_stop_on_the_estimated_error_and_second_order_corrected_energy.md`; ledger O-51).
`adaptive_sample` classes and helpers: `InterleavedDeterminantVector` (built only by `from_pyci`, which applies `pyci_to_interleaved_phase`), `ReoptScorerArgs`,
`StateSnapshot`, `GlobalContext`, `make_pyci_diagonalizer` (incremental warm-started PyCI solver; `start_from(...)` begins from a saved eigenpair).

### 3.8 Spin completion, diagonalization, spin targeting - ACTIVE

Spin completion: `utilcsf.check_and_enrich_ucsf` adds all same-M_s arrangements of a determinant's open shells; `spin_complete_determinant_list` does it for a list. It makes the
space invariant under S^2. It does not select a singlet. UCJ baselines get no spin completion (as in the published recipe).

Diagonalization in `main.py`: PyCI `fullci_wfn` + `sparse_op`, `op.solve(n=1, tol=--eigensolver_tol or 1e-9)`; occupations are assumed `(N//2, N - N//2)` (M_S = 0 only, ledger O-4).
`[SPIN]` prints <S^2> of the final state on its own determinants (`main.spin_expectation_of_pyci_state`). Without a flag, the lowest root is returned whatever its spin.

**Singlet targeting** (`--enforce_spin_symmetry`, `main.TOTAL_SPIN = 0`; every study uses it; never run an arm without it): every solve (rounds, final, rotation re-solves) returns the lowest root of
H + lambda S^2 (`SPIN_PENALTY_HA = 0.2` Ha since 2026-12-17, 1 Ha before; the same lambda as the baselines' soft penalty `DEFAULT_SOFT_SINGLET_PENALTY`; dense below `DENSE_SPIN_SOLVE_MAX_DETS = 200` determinants, else ARPACK from the warm start plus a fixed-seed random vector), reporting <H>
(`singlet_ground_state`, `spin_squared_matrix`). On a set closed under S^2 the lowest singlet and its energy do not depend on lambda (ledger O-2, 2026-12-17); lambda only has to keep spin-S roots above it. The baselines' sets are not closed, so there lambda is a physical knob. The set must be closed under S^2 or the run stops with `SpinTargetingError`. Needs `--enrich_samples` and, for adaptive runs, `--enrich_between_rounds`; refused with
`--split_spins` and `en_bandit_block`. Open: O-22 (EN scores assume E0 is the lowest root), O-24 (a warm start can stay in the previous spatial symmetry).

`--split_spins` (not in the paper's QSENSE runs): PySCF `selected_ci.kernel_fixed_space` over the alpha x beta product of sampled strings.

### 3.9 Post-sampling orbital rotation - ACTIVE

`orbital_rotation_utils.py`: `run_rotation_and_report` (shared by `main.py` and `standard_sqd.py`), `micro_casscf`, `optimize_orbitals_for_sqd`, `get_generalized_fock`,
`rediag_in_rotated_frame`, `write_rotated_fcidump`. Flags `--rotate_orbitals`, `--rotation_gradient_method {fd,analytical}`, `--rotation_max_macro` (studies: analytical, 20). Asserts
the rotated energy does not exceed the unrotated one. With `--enforce_spin_symmetry` the re-solves return the lowest singlet. Not implemented for `--split_spins` or M_S != 0. The
`[ROTATION]` stderr line is formatted and parsed by `rotation_stderr_format.py` (standard library only). An unconverged rotation ends at a point that depends on the order of the
determinants (ledger O-37).

Checkpoint/resume (2026-12-20, `main.py` only): `--rotation_checkpoint PATH` writes an .npz atomically after every
macro cycle (cumulative U relative to the input FCIDUMP, the whole energy history, determinant fingerprint, FCIDUMP
sha256, gradient method, converged); `--rotation_resume_from PATH` rotates the integrals once by the stored U, re-solves
over the same determinants (must reproduce the last stored energy within 2·eigensolver_tol·|E−Ecore|; fingerprints, when
stored, must match) and continues up to `--rotation_max_macro` cycles in total. A resumed run's record adds a third
`[ROTATION] resumed_from=...` line and `rotation_*resume*` keys in its final state. Sweep driver: `--rotation-checkpoint`,
`--rotation-resume-from`, one rotated run per call. Without the flags the results are bit-identical to before.
Engine (2026-12-24): `--rotation_engine threaded` (default in `main.py` and `standard_sqd.py`; `rotation_threaded_ci.py`, numba)
replaces PyCI in the macro cycles: couplings of the fixed set found once, values recomputed per cycle, threaded matvec and
RDMs; the penalized singlet ARPACK solve, or H alone without a spin target. `pyci` is the serial path of every earlier run;
energies agree within the eigensolver tolerance, not bitwise. Above 31 orbitals PyCI is used. Memory: the lower
triangle at 12 B per element, as PyCI's operator, plus 64 vectors, plus at most 2 GiB of RDM scratch (0.5 GB at 16 orbitals); results do not depend on the
thread count. Threads: `NUMBA_NUM_THREADS`, else `PYCI_NUM_THREADS`, else `OMP_NUM_THREADS` (`numba_threads.py`; the sweep
drivers pass them on before joblib starts, sqdlab sets 1). Sampling rounds and the unrotated solve are PyCI's. Library calls
of `micro_casscf` use PyCI unless given `threaded_ci`.

### 3.10 Baselines - ACTIVE

**UCJ-SQD** (`standard_sqd.py`). ffsim `UCJOpSpinBalanced` from CCSD T1/T2 (`--reps`, `--ccsd_preparation`, `--allow_nonconverged_ccsd`), sampling, PyCI.
ffsim `BitstringType.STRING` is the beta string followed by the alpha string; `ffsim_string_to_alpha_beta` splits it (ledger R-39).
- `--split_spins`: solve in the alpha x beta product of the sampled strings with `lowest_root_in_product_of_strings` (`SPLIT_SPIN_DAVIDSON_MAX_CYCLE = 1000`, error if not converged; ledger R-38, R-52); without it, `lowest_root_in_the_span_of_determinants` (PyCI).
- `--pool_alpha_and_beta_strings` (with `--split_spins` only): one sorted set U of strings for both spins, solve in U x U, as in the published recipe (ledger O-47).
- `--soft_singlet_penalty lambda`: lowest root of H + lambda (P S^2 P)^2 (Robledo-Moreno et al. 2025, Eq. 12); other spins are penalized, not excluded, so check `S2`. **Default 0.2 since 2026-11-26** (`DEFAULT_SOFT_SINGLET_PENALTY`; since 2026-12-17 also the lambda of the singlet-targeted solve in 3.8); `none` or 0 gives the lowest root of any spin, which every earlier row used (their commands need it to reproduce). One solver for both spaces: `lowest_root_with_soft_singlet_penalty` (dense up to `DENSE_SOLVE_MAX_DIMENSION = 400`, else Davidson for the lowest eight roots).
- Stored draws: `--sample_output F` stores the distinct sampled determinants with `F.identity.json` (hashes, reps, shots, seed); `--sample_input F` reads them and refuses a file with a different identity. Prefer reading when an earlier run with the same seed stored its draws; the circuit is the costly step. 315 stored draws (5 seeds) for N2 10o, 14o and [2Fe-2S]: `experiments/ucj_sqd_with_stored_samples_2026-12-10/` (local; its README has the format).
- [2Fe-2S] preparation: `sqdlab/prepare_ucj.py` builds a CCSD bundle with the reference-to-input basis matrix and rotates the state back into the input basis before sampling. The RHF-CCSD UCJ state is nearly orthogonal (about 1e-7) to the antiferromagnetic ground state; the choice made for the studies and the open guard are in `docs/solved/2026-10-02_ucj_support_and_preparation_report.md` and ledger O-71. The SCF and an unconverged CCSD in this preparation depend on the thread count (ledger O-70): pin one thread when you rebuild a bundle.
- Sweeps: `experiments/parameter_sweep_standard_sqd.py` (`--samples-dir D` writes then reads draws; `--pool-alpha-and-beta-strings`).

**Random-CR** (`random_cr_sqd.py`). Uniform random bitstrings, optionally plus one reference (`--reference_determinant aaaaabbbbb`, or `--ref_orbitals`), then qiskit-addon-sqd's
`recover_configurations` (pinned `qiskit-addon-sqd==0.14.1`). One CSV row per recovery iteration; the loop is `run_random_configuration_recovery`. Options as UCJ-SQD:
`--pool_alpha_and_beta_strings`, `--diagonalize_in_the_span_of_the_configurations_only`, `--soft_singlet_penalty` (default 0.2). Appending to a CSV with another header is refused. Protocol
choices not checked against a reference: ledger O-44. Runs: `experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/`.

**HCI** (`sqdlab/baselines.py`, grown by `experiments/fe2s2_hci_seed_comparison.py`; `notebooks/but_why/cipsi.py` `hci_from_seed_determinants` for the seeded loop). `pyci.add_hci` until nothing
is added, lowest root of any spin. `[benchmark.hci] eps` is one threshold list or one per seed (`baselines.seed_thresholds`); seeds are `hf` (orbitals 0-4 doubly occupied) or `af`, the one antiferromagnetic
determinant `aaaaabbbbb` (alpha on the first `af_blocks` block, beta on the second; the reference of Random-CR and of the fixed-sector angles). Until 2026-12-23 `af` added its spin-flipped partner too; that
seed remains in the HCI module as `af_pair`, outside sqdlab. Spin variants, each its own cache identity and CSV:
`any` (`csv/hci.csv`, what every comparison reads), `singlet` (`singlet = true`: spin completion and H + S^2 at every iteration, `csv/hci_singlet.csv`), `completed` (`spin_completion_every_iteration = true`,
`csv/hci_completed.csv`). `CACHE_VERSION = 4`; the keys name the seed, not its determinants, so a change of a seed raises it, and the HCI state caches of `baseline_states.py` and `setting_diagnostics.py`
carry it too. Neither of the last two variants is on by default.

**Why HCI and CIPSI need fewer determinants than SQuAD** (determinant sets of HCI, UCJ-SQD and SQuAD in one convention, exclusive determinants, spin completion, sector graphs, selection scores, direct selection, CIPSI, the exchange test): `notebooks/but_why.ipynb`, library `notebooks/but_why/` (one module per section, cache `experiments/but_why_2026-12-18/cache_af_seed_one_determinant/`, empty until the next run; `cache/` holds the results of the two-determinant AF seed and the λ = 1.0 runs), tests `test_but_why_*.py`.

### 3.11 Sweep orchestration and sqdlab - ACTIVE

A study TOML in `studies/` declares systems (frames), experiments (stored data or a knob grid to run) and analyses. A generated experiment may also carry `dir` (with `generate = true`): its folder and name are then that folder's, so a study regenerates runs an earlier study stored. `python -m sqdlab.sweep studies/<s>.toml <experiment substring> [--dry-run --stage {warmup,sample,pp,full,ucj}
--replicates --only]` runs the experiments through `experiments/parameter_sweep_naive_grid_search.py` (subprocess `main.py`; a rerun runs only the cells without a `success` row in the results directory, keyed by `config_to_key` with the seed, and post-processes only successful sample records (ledger O-73); every row records `code_fingerprint` (`code_fingerprint.py`: the syntax trees of `main.py`, the driver and the repository modules they import, without comments, spacing or docstrings), and the driver refuses a results directory holding rows of another fingerprint, so replicates added later go to a block of their own (`replicates = [6, 7]`, own `dir`) that the analyses join: a design's `joined_experiments`, an arm's `experiment` list, and the benchmark's uniform curve, which pools experiments of one setting with disjoint seeds (`benchmark.replicates_of_one_setting`); parsers of the stdout/stderr lines) and
`experiments/parameter_sweep_standard_sqd.py`. Seeds follow from `seed_salt`, the system and the replicate. Directory layout (`sqdlab/layout.py`): `<experiment>/<group>/replicate_<N>/<method>/Results_<tag>_stretch/[pp_<label>/]`.
Sweep roots live under `experiments/` and are local only. `sqdlab.sweep --all` and `sqdlab.scheduler queue` skip the experiments with
`extended_cut = true` (not in the manuscript); those run when named, or with `--regenerate-extended-cut`.

`python -m sqdlab.scheduler queue <folder> <study> --priority P --gb-per-process G [--split-groups]` writes one unit (`sqdlab.sweep <study> <experiment> --replicates r [--only <group>]`)
per replicate (and group) to `<folder>/queue.jsonl`, refused unless the units make each experiment's whole plan. `run <folder> --reserved-gb R --attempts A` starts units, highest priority first,
one per experiment at a time (sweep lock): a unit's expected peak (queued, or the largest seen in a unit of the same experiment and group) must fit the budget (memory less R less the running
units' expected peaks) and the memory available now (vm_stat, less the running units' remaining growth); nothing starts while swap grew by more than 1 GB in 10 min or a `main.py` is paused.
A unit runs while its sweep or a driver writing its folder lives, and is done only on exit code 0, which a shell wrapper writes to `units/<unit>.attempt<n>.exit` so a restarted scheduler reads it;
a failed or interrupted unit starts again, up to A attempts in all. The gauges are a `Machine` (macOS only; a Linux one for cluster nodes is not written).

Warm-up: the first stage builds the UCSF cache entry before the runs (`sqdlab.sweep.seed_stage_warmups`; `main.py --build_the_ucsf_cache_entry_only`), one warm-up at a time. The driver itself needs none because of the
cache locks (3.5). A threshold-policy call refuses `--adaptive-sampling` values other than `true` (it gave `main.py` `--shots None`; ledger R-55). Under the threshold policy a config has no `shots` or
`adaptive_n_rounds`, and its result files carry the shots tag (`shotsbmax1000-bmax100000`).

sqdlab modules (first docstring line of each; `python -m sqdlab.report <study> [--only power|figures_and_tables] [--families f1,f2] [--energy before] [--output-dir D]`; the report removes the outputs of an earlier
report first, the FCI and HCI caches aside; `--only figures_and_tables` redraws from the CSVs of the last complete report and refuses when they are missing or older than a run record):

| group | modules |
|---|---|
| study and data | `config` (study TOML, every key checked), `registry` (knobs and methods, with legacy read-only knobs for removed options), `layout` (file names and the round-file parser), `load` (runs table), `rounds`, `raw`, `store`, `columns`, `references` (FCI per frame, cached by FCIDUMP hash; matrix-free PySCF above `MATRIX_FREE_MIN_DETS = 1_000_000`), `sweep`, `report`, `provenance` (caption `.tex` per figure) |
| analysis | `analysis`, `stats`, `ablate` (paired Wilcoxon and log-error OLS), `ablation_sampling`, `power`, `diagnose`, `parity`, `seniority`, `dmrg` (block2 low-bond-dimension seniority weights), `dimension_comparison`, `error_bound`, `error_bound_runs` (bound on a run's error at probability 1 - gamma), `rounds_decided_during_the_run` (factors, designs, paired effects, picks), `setting_diagnostics`, `spin_tags` |
| states and fidelity | `ucsf_states` (rebuilds the UCSFs of a run from the caches), `subspace_states`, `round_states`, `preparation_states`, `baseline_states`, `prepare_ucj` |
| baselines and benchmark tables | `baselines` (HCI), `benchmark`, `benchmark_curves`, `benchmark_against_the_baselines`, `benchmark_after_every_round`, `tables`, `latex` |
| figures | `figures` (runs every family registered with `@figure_family`), `figures_shared`, `plots`, `figure_legends`, `figures_label_placement`, `figures_benchmark*`, `figures_ablation_of_the_method`, `figures_ablations_and_comparisons`, `figures_configurations`, `figures_diagnostics`, `figures_hyperparameter_tuning`, `figures_policies_after_every_round`, `figures_rounds_decided_during_the_run`, `figures_setting_diagnostics`, `figures_subspace_states_and_round_scores` |
| growth points | `extension_points` (register an analysis step, figure family or table family without editing the core) |
| legacy | `legacy/` ("temporary: delete this package": triage of data written before the sweep manifest) |

The report folders of the paper are `results/<system>/<study name>_fixed_conditions_in_caption/` (tracked; `fixed_conditions_in_caption = true` puts a figure's conditions in its caption instead of a text box): `csv/`, `raw/`, `tables/`,
`figures/{benchmark,ablations,hyperparameter_tuning,diagnostics,rounds_decided_during_the_run}/` with the manuscript figures at the top level and the others in `didnt_make_the_final_cut/`, and the report's own `README.md`.
`sqdlab.inventory` (data audit) was retired on 2026-11-26. File names of a report start with the system and the sector kind (`n2_10o10e_expandingsectors_...`; `plots.report_prefix`). Figure style rules (legend sizes, markers,
the label "PT", reference-name placement) are owner decisions kept in `sqdlab/figure_legends.py` and `figures_shared.py` (untested since 2026-12-20; the tests are at `3f90238c6`); do not change them without the owner's request, and redraw only the
families a change reaches (`--families`).
Names in the caption figures follow the supervisor's draft of 2026-12-15, in both report variants. Ablation arms (`figure_legends.ABLATION_ARM_NAMES`, with `caption_legends.ablation_of_the_method_arm_names = true`):
SQuAD, Equal shots per sector, Uniform within sector, Fixed sector list. Baselines (`figure_legends.BASELINE_NAMES`): "UCJ-SQD, Cartesian product", "UCJ-SQD, sampled determinants",
"Random-CR, Cartesian product", "Random-CR, recovered determinants". HCI in the versus-dimension caption legend is named by its seed's shell, without thresholds
(`caption_legends.dimension_hci_seed_named_by_its_shell`, which replaced `dimension_hci_threshold_interval` on 2026-12-16; `figure_legends.hci_seed_named_by_its_shell`: "HCI, closed shell",
"HCI, open shell", "HCI, open shell + spin completion", "HCI" for one seed); the caption keeps the thresholds. A dimension axis reads "CI dimension" (`figures_shared.DIMENSION`), the
chemical-accuracy line "Target" (`plots.CHEMICAL_ACCURACY`), the stars "After orbital optimization" (`figures_benchmark_after_every_round.AFTER_ROTATION_LABEL`). A shots axis after every round
(`shots_axis_title`) reads "Shots or classical draws" when a curve counts classical draws (Random-CR, uniform draws within each sector), then "(requested budget for fixed list)" when a fixed list is
drawn at its budgets, with a line break before the parenthesis when there are several panels.

### 3.12 Physics primitives - ACTIVE

`utilcsf.py`: `Helm_between_SDs` (Slater-Condon in interleaved spin-orbital order), `Helm_between_CSFs`, `energy_SD` and `energies_of_slater_determinants`, `construct_Hmat_CSFs_paral_triu`,
`overlap_CSFs`, spin-orbital integral conversions, generator and U-matrix helpers. `utils_ferm.py`: occupation vectors and fermion-operator helpers. `open_shell_sectors.py`: sector uids, ranks and
open-shell patterns (computed, never listed). `sqd.py`: `expected_unique`.

### 3.13 Auxiliary, experimental and legacy

| item | status |
|---|---|
| `experiments/standard_skqd.py` | EXPERIMENTAL: classically emulated Krylov baseline; shares the split-spin solve of `standard_sqd.py` |
| `study_amplitudes/three_state_theta_probe.py` | EXPERIMENTAL: probe of a three-state angle formula, set aside (negative results B6). Its document was removed in the 2026-12-16 cleanup (`git show 437cf4b8d:docs/three_state_theta_alternative.tex`) |
| `benchmark_parallelizations/` | ACTIVE (auxiliary): timing scripts for CSF generation and pair selection; `bench_reallocation.py` checks the incremental diagonalizer against `sparse_op.matvec`; `legacy_serial_implementations.py`, `utils_sample_reallocation_unoptimized.py` are LEGACY serial versions |
| `experiments/legacy/prepare_UCSF.py` | LEGACY |
| `main.fcidump_to_utilcsf` / `--orbene_source broken` | DEPRECATED: closed-shell HF reconstruction, wrong for open-shell active spaces; kept for old A/B runs |
| `--orbene_source diag_h1`, `--theta_ref_hf`, `--supplement_en_by_mp2` | DEPRECATED: reproduce old runs only |
| `sqdlab/legacy/` | LEGACY, temporary |
| clairvoyant allocation, gradual sector growth, admission from a pool, `--exploration`, `--en_csf_angle_donor_source` | REMOVED (2026-11-18, `ccb4dcf8`, `afa5079b`); stored records still parse |

---

## 4. Entry points

| command | purpose |
|---|---|
| `.venv/bin/python main.py FCIDUMP lowest_mo_csf highest_mo_csf lowest_mo_ucsf highest_mo_ucsf [flags]` | QSENSE-SQD run (`main.make_parser`) |
| `standard_sqd.py FCIDUMP T1 T2 [flags]` | UCJ-SQD baseline |
| `random_cr_sqd.py FCIDUMP --output file.csv [flags]` | random bitstrings with configuration recovery |
| `hamiltonians/make_fcidump_and_ccsd.py --outname P --mol ... \| --fcidump_file ...` | Hamiltonian and CCSD generation |
| `experiments/parameter_sweep_naive_grid_search.py`, `experiments/parameter_sweep_standard_sqd.py` | grid sweeps; `--from-samples` reprocesses stored samples |
| `-m sqdlab.sweep`, `-m sqdlab.report`, `-m sqdlab.prepare_ucj`, `-m sqdlab.scheduler` | studies, reports, UCJ preparation, a queue of sweep units |

`main.py` contract: the last stdout line is the energy float; `===== unique SDs ======` blocks carry the determinant counts the sweep parses; stderr carries `[TIMING]`, `[SPIN]`, `[THETA]`, `[ROUNDS]`, `[SEED]`,
`[ROTATION]`, `[CACHE]`. With `--build_the_ucsf_cache_entry_only` the run stops after its cache entry (exit 0, no energy). `--sample_only` writes `sampled_sds_*.txt`; `--read_only` and sweep `--from-samples` solve stored samples.
`--export_round_history` and `--export_subspace_ground_states` write the per-round files that sqdlab reads (`round_history`, `round_summary`, `round_psi0`, `scorer_diagnostics`); a threshold-rounds run writes them after every round into `rounds_so_far/<export stem>/` too (3.7).

## 5. Conventions that cross files

- **Determinant sign gauge.** `utilcsf` uses interleaved spin orbitals (alpha0 beta0 alpha1 beta1 ...); PyCI and PySCF use the alpha string then the beta string. Any code that mixes a PyCI vector with `Helm_between_SDs` must apply
  `pyci_to_interleaved_phase` (`docs/reference/adaptive_scorer_gauge_and_floors.md`; ledger R-2). Per-determinant +-1 phase mismatches look like a noise floor.
- **ffsim bitstrings.** String = beta string then alpha string, orbital 0 rightmost (ledger R-39).
- **Determinant keys.** Sampling, enrichment and the read path key a determinant by the big-endian integer of the interleaved occupation vector (`utils_ferm.get_on_idx`, `main._sd_to_decimal`; ledger R-17, R-35).
- **Frames.** A frame is a distinct set of integrals, not a file (`sqdlab/references.py`).
- **Thresholds in Hartree.** Admission is stated as sqrt(D_res) in Ha; the Ha^2 scorer exists for old records.
- **Reference energies.** [2Fe-2S] (10e,10o) singlet FCI -116.5171803042 Ha from PySCF `direct_spin0`; a single-root `direct_spin1` solve returns a spin-contaminated root 4.6 uHa higher.
- **Environment.** Python 3.12 (`.python-version`), `pyproject.toml` and `uv.lock` (`uv sync`); PyCI has no macOS wheel (`env/install_pyci_macos.sh`, re-run after each `uv sync`). Run with `.venv/bin/python`.
- **Per-state seeding and file names.** One output directory holds one angle-cap value (the cap has no file token; the driver enforces it). Adding a knob that changes results needs a cache key field or a file token, or runs overwrite each other (ledger R-23).

## 6. Tests

`.venv/bin/python -m pytest -q test_suite`: 197 tests, about 45 s; `--include-long-tests` adds 10 tests that read stored runs or take
more than 5 s (about 110 s). `test_suite/README.md` gives every test's reason and time. Rewritten on 2026-12-20 (ledger O-72); the
earlier suite is at `3f90238c6`. Map of tests to subsystems:

| subsystem | file |
|---|---|
| CSFs, EN-CSF angles, pair selection, UCSFs (3.2-3.4) | `test_csfs_and_ucsfs.py` |
| CSF/UCSF cache (3.5) | `test_caches.py` (workers in `cache_lock_workers.py`) |
| sign gauge, determinant keys, ffsim order, PyCI operator, orbital energies (5) | `test_determinant_conventions.py` |
| residual, sector admission, seed determinant, CSF-span screen (3.7) | `test_sector_admission.py` |
| shot policies, stopping rules, seeding, flat draws, golden run of the loop (3.6-3.7) | `test_sampling_and_rounds.py` |
| spin completion, S^2, spin targeting, spin-adapted scores (3.8) | `test_spin.py` |
| orbital rotation (3.9) | `test_orbital_rotation.py` |
| UCJ-SQD, random-CR, Krylov (3.10) | `test_baselines.py` |
| sqdlab statistics, error bound, loading (3.11) | `test_sqdlab.py` |
| `main.py` end to end (4) | `test_main_end_to_end.py` |
| library of `notebooks/but_why.ipynb` (dense checks only) | `test_but_why_*.py` (7 files) |

## 7. Unknowns

- What the comment `# didn't work` in `main.py` referred to (the clairvoyant branch it sat above was removed).
- Why the scorers `product_space_en`, `string_novelty` and `diagonal` were removed (commit `8aa8a0a7`, "removed useless scoreres"; no measurements recorded).
