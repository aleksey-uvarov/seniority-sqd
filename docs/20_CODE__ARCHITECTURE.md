# Code architecture

Snapshot: 2026-09-30, `main` after the repository cleanup (written 2026-09-29 against the working tree, updated for
`main`). Test suite (`.venv/bin/python -m pytest -q test_suite`): 381 passed, 45 skipped in a fresh clone; 423 passed,
3 skipped with the sweep data on disk. The skips are tests that read sweep data or notebook summary CSVs that are not in git
(`test_suite/study_data.py`), plus three that need an `FE2S2_FCIDUMP` env var (`test_suite/test_orbene.py`).

Update 2026-10-06/08, from branch `sector-growth` (merged into `main` on 2026-10-08; marked "branch `sector-growth`" below): the
round-1 and sector-growth options of the adaptive sampler (§3.8), the split-spin and ffsim-bitstring fixes (§3.10, §3.12, bug ledger
R-38, R-39), the reverse pair-move sign fix (§3.4, R-40), the 14-orbital N2 system and its studies (§1, §3.13), the matrix-free FCI
reference (§3.14). Test suite with the sweep data on disk (2026-10-08): 585 passed, 3 skipped, none failed (bug ledger O-18 resolved). Open problems that are not investigations have pages in `docs/unsolved/`.

Update 2026-10-15, from branch `sector-admission` (`36785f52`, merged into `main` 2026-10-21 (`6492103e`); marked "branch `sector-admission`" below): sector
admission in the adaptive sampler (§3.8), singlet targeting `--enforce_spin_symmetry` (§3.10, §3.11), intruder counts in the en-csf
angle summary (§3.3). Bug ledger R-51, O-22 to O-27.

Update 2026-10-21/22, `main`: branch `psi0-referenced-angles` merged (`5a9e7f66`; `e9220254` into `sector-admission`, `6492103e`
into `main`; not pushed): psi_0-referenced EN-CSF angles and every EN-CSF angle capped at π/4 (§3.3, bug ledger O-28 to O-31), the
spin-safe allocation scorers `en_config` and `residual_norm` (§3.8, `8b0a618b`), θ = arctan(c2/c1) (`04fc35c3`), the end-to-end
studies (§3.13), bug ledger O-33. Both worktrees of the merged branches were removed on 2026-10-21; their run data are in the main
folder. Test suite on `main` (2026-10-22, sweep data on disk): 710 passed, 3 skipped, none failed.

Paths marked † are not on `main`: they live on the tag `investigations-2026-09-30` (branch
`archive/investigations-2026-09-30`; see `docs/solved/README.md`).

Every implementation claim below names a file and, where possible, a function. Status labels:

| label | meaning |
|---|---|
| ACTIVE | committed, on the production path of `main.py` / the sweep driver |
| EXPERIMENTAL | used only for investigations; not part of a declared production recipe |
| DEPRECATED | kept for reproducing old results; the code or its docs say so |
| LEGACY | moved aside or superseded; not called by the production path |
| UNKNOWN | the repository gives no evidence of purpose or status |

Scientific intent is stated only where the repository states it (README, docstrings, `docs/`, commit messages).

---

## 1. What the code is for

From `README.md`: a research toolbox for sample-based quantum diagonalization (SQD/QSCI) in which the single
UCJ state of standard SQD is replaced by a family of states built from spin-adapted CSFs, grouped by seniority,
and "dressed" with pair-excitation rotations (UCSFs). Shots can be reallocated across these states over several
adaptive rounds using a scorer. The standard UCJ-SQD pipeline and HCI serve as baselines.

Systems with Hamiltonians in the repo: N2 cc-pVDZ 10o/10e at several bond lengths, N2 cc-pVDZ (10e,14o) at 1.10, 1.50 and
2.50 Å (`hamiltonians/N2_at_different_stretch_distances/14o/minimal_examples_no_cheating_orbenes/`, generated 2026-10-02; active
orbitals 2 to 15), [2Fe-2S] 10e/10o CASSCF active space, H2O cc-pVDZ 6o/8e at three geometries, H2/STO-3G at 0.7414 Å
(`hamiltonians/h2_sto3g_0.7414_*`). For the 14o system, `hamiltonians/N2_at_different_stretch_distances/14o/utils_gs_sector_seclection_cheating.py`
(`seniority_truncated_ground_state`, sector weights, low-bond-dimension DMRG comparison) and `gs_seniority_14o.ipynb` analyse the exact
state; `hamiltonians/Fe2S2/FFP/gs_seniority_fe2s2.ipynb` does the same for Fe2S2 ((22e,16o) Li & Chan carve and two (10e,10o) frames), with
its caching, carve and CSF-window helpers in `14o/exact_state_seniority_analysis.py` (kept out of the first module because cached results
are keyed by that module's source). They read the exact ground state and are diagnostics, not part of the method.

---

## 2. End-to-end data flow

```
 molecule spec / existing FCIDUMP
   │  hamiltonians/make_fcidump_and_ccsd.py            (RHF [+stability repair] → CASCI/CCSD → FCIDUMP, T1/T2, mo_energy sidecar)
   ▼
 FCIDUMP (+ <name>_mo_energy.npy sidecar)
   │  main.load_molecular_data → fcidump_orbene.fcidump_to_utilcsf   (integrals in spin-orbital form, orbene)
   ▼
 CSFs per seniority sector               main.CSFs → utilcsf.generate_CASCI_space          [cache: csf_ucsf_cache]
   │                                     (under sector admission: the seed sectors' only, --initial_sectors,
   │                                      or the one seed determinant, --seed_reference_determinant)
   ▼
 (i,a) pair pool + angles                utilcsf.prepare_grouped_ia_pair_amplitudes
   │                                     mp2 | en | uniform  → one angle per (i,a)
   │                                     en-csf              → per_csf_thetas.compute_per_csf_thetas (per (CSF,i,a); every
   │                                                           angle capped at pi/4 after the donor mean, bug ledger O-31;
   │                                                           --en_csf_angle_cap_magnitude: pi/5, pi/6 or pi/3, O-36)
   │                                     (--en_csf_angle_reference previous_round_psi0: the state of a sector admitted in a
   │                                      round is built from that round's psi_0, sector_states_at_admission.SectorStatesAtAdmission
   │                                      on psi0_referenced_angles.Psi0ReferencedUcsfBuilder, donors among the sectors admitted in
   │                                      the round; the option values, file tokens, legacy values and rules:
   │                                      en_csf_angle_options.py)
   ▼
 pair selection + UCSFs                  select_ia_pairs_parallel.select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel
   │                                     utilcsf.make_Uvec_full                       [cache: csf_ucsf_cache]
   │                                     (AVO alternative: main.ucsfs_from_avo)
   ▼
 shot allocation                         uniform (main.py)
   │                                     | adaptive rounds (utils_sample_reallocation_optimized.adaptive_sample)
   ▼
 sampling + dedup                        main.sample_from_csf ("honest" multinomial draws)
   │  --sample_only → sampled_sds_*.txt  (later re-read with --read_only / sweep --from-samples)
   ▼
 spin completion (--enrich_samples)      utilcsf.spin_complete_determinant_list (vectorized; per determinant: check_and_enrich_ucsf)
   ▼
 diagonalization                         pyci sparse_op.solve (default) | pyscf selected_ci product space (--split_spins)
   │  [SPIN] <S^2> on stderr
   ▼
 optional orbital rotation               orbital_rotation_utils.run_rotation_and_report (micro-CASSCF in the sampled space)
   ▼
 stdout: last line = energy; stderr: [TIMING] [SPIN] [THETA] [ROTATION]
   │  experiments/parameter_sweep_naive_grid_search.py parses these into param_sweep_results_*.jsonl
   ▼
 analysis                                sqdlab.report | notebooks/*.ipynb (legacy)
```

---

## 3. Subsystems

### 3.1 Hamiltonian and CCSD preparation — ACTIVE

| file / function | responsibility |
|---|---|
| `hamiltonians/make_fcidump_and_ccsd.py` `parse_arguments`, `build_molecule` | CLI: `--mol`, `--basis`, `--ncas/--nelecas`, `--run_casci`, `--fcidump_file`, `--freeze_orbitals`, `--stabilize`, `--no_stability_probe`, `--dm0_from`, `--allow_uhf`, `--no_cheating` |
| `check_stability`, `repair_internal_instability`, `resolve_reference` | RHF internal/external stability analysis; `--stabilize` follows the internal-instability eigenvector until stable (commit `af853509`) |
| `save_scf_provenance` | writes `<name>_scf_provenance.json` and `<name>_dm0.npy` |
| `freeze_reference_from_fcidump` | `--freeze_orbitals`: CCSD in the FCIDUMP's own orbital basis instead of re-running `mf.kernel()` (commit `1d0c236b`) |
| `run_ccsd`, `_save_ccsd_amplitudes`, `save_ccsd_amplitudes_only` | CCSD T1/T2 for the UCJ baseline; warns (does not retry) on non-convergence |
| `setup_casci`, `get_active_orbital_energies`, `save_results` | CASCI, FCIDUMP and the active-window `mo_energy` sidecar |
| `hamiltonians/generate_fcidump_sweep.py` | runs the above over a list of geometries; forwards `--stabilize`, `--chain-dm0`, etc. |
| `hamiltonians/Fe2S2/FFP/10e10o_active_space_rrf.py` | generation script of the Fe2S2 FFP CASSCF FCIDUMP (per commit `879a9ade`) |
| `experiments/scf_basin_map_2026-09-23/scf_basin_map.py` | diagnostic: maps SCF solutions reached from different starts/algorithms (`run_one`, `stabilize`, `make_plot`); output `scf_basin_map.{csv,png}` beside the diagnostic by default |

Orbital-energy input for MP2 angles:

| file / function | responsibility |
|---|---|
| `fcidump_orbene.py` `get_orbital_energies`, `fcidump_to_utilcsf`, `_load_sidecar`, `_diag_h1`, `validate_sidecar_source` | resolves `orbene`; `auto`/`sidecar` require a mean-field `.npy` sidecar; `diag_h1` is DEPRECATED (warns); `validate_sidecar_source` rejects the known correlated CASSCF sidecars |
| `main.load_molecular_data` (`main.py`) | dispatches `--orbene_source {auto,sidecar,diag_h1,broken}` |
| `main.fcidump_to_utilcsf` (`main.py`) | the original closed-shell Fock-diagonal reconstruction; reached only via `--orbene_source broken`. Its docstring says "Unused", which is stale: `load_molecular_data` calls it for `broken` (`main.py`). Declared as the Fe2S2 MP2 denominator for the re-runs (`sqdlab/PLAN.md`†, "User decisions") |

Policy (not code): `docs/mp2_orbital_energy_policy.md` — correlated FFP/CASSCF orbital energies are forbidden for
new MP2 runs; ROHF(S=5) energies are deprioritized; near-degeneracy clip 1e-5 Ha.

### 3.2 CSF generation — ACTIVE

| file / function | responsibility |
|---|---|
| `utilcsf.generate_CASCI_space` (`utilcsf.py`) | enumerates singlet CSFs per requested seniority; flags `l_pair_ex` (all doubly-occupied placements vs the first) and `l_single_spin_coupling` (first genealogical coupling only) |
| `utilcsf.geneological_SD_CSF`, `SD_CSF_CoupCoef`, `check_spin_adapted_CSF` | genealogical spin coupling and its check |
| `main.CSFs` (`main.py`) | wrapper; the sampled CSFs use `l_pair_ex=False, l_single_spin_coupling=True` (`main.py`) |
| `csf_span_screen.csf_span_ground_state`, `screen_csfs` (`csf_span_screen.py`) | Q-SENSE's ε₁ screen, off unless `--csf_span_weight_threshold` (2026-10-08): ground state of H in the span of the generated CSFs (PyCI sparse H on the union of their determinants, Cᵀ H C, interleaved-to-PyCI phase, deterministic Lanczos start at the lowest-energy CSF, checked by a random-start solve that must not be more than 1e-6 Ha lower: `span_ground_state_in_start_sector`); keeps the CSFs with \|c_μ\|² above the threshold, after the CSF cache and before the round-1 schedule and the UCSFs. A threshold just above zero drops the states of the wrong point-group symmetry (FCIDUMPs carry `ORBSYM=1`, so nothing else sees it): about 75 % of the 7,099 states of N2 (10e,14o) window 0-13 (`gs_seniority_14o.ipynb`, "Ranking states by the CSF-span ground state"). Per-state seeding indexes streams by position, so runs with different thresholds do not share streams |

Invariant documented in the `per_csf_thetas.py` module docstring ("generate_CASCI_space flag policy"): the sampled
CSFs, `psi_ref` and the donor table must be generated with the same flags (except `psi_ref` at Ω_max). Violating it
was a real bug (see `21_CODE__BUG_LEDGER.md`).

### 3.3 Pair pool and rotation angles — ACTIVE

`--pair_amplitude_source` (`main.py`):

| source | implementation | angle |
|---|---|---|
| `mp2` (default) | `utilcsf.prepare_mp2_amplitudes_actmo` (`utilcsf.py`) | `<aa|ii>/(ε_i−ε_a)` used **directly** as the angle; exactly degenerate pairs get π/4; `0<|Δε|<1e-5` clipped to ±π/4 by `_clip_near_degenerate_amplitude` (`utilcsf.py`) |
| `en` | `utilcsf.prepare_en_amplitudes_actmo` (`utilcsf.py`) | Epstein–Nesbet ratio against the closed-shell Aufbau determinant (`build_closed_shell_onvec`); only pairs occupied→empty in that determinant |
| `uniform` | `utilcsf.prepare_grouped_ia_pair_amplitudes` (`utilcsf.py`, branch `"uniform"`) | every pair π/4, pool taken from the MP2 pair list (commit `85592734`) |
| `en-csf` | pool from MP2 (unpruned, `utilcsf.py`); angles from `per_csf_thetas.compute_per_csf_thetas` | per (CSF,i,a): `arctan(c2/c1)` from EN coefficients relative to a reference `psi_ref`, every angle capped at π/4 (since 2026-10-20, bug ledger O-31), or at π/5, π/6 or π/3 with `--en_csf_angle_cap_magnitude` (2026-11-11, O-36) |

`per_csf_thetas.py` (ACTIVE):

| function | responsibility |
|---|---|
| `build_seniority_reference_state` | `psi_ref` = lowest-diagonal-energy CSF of the chosen sector (full diagonalization at Ω_max); `--theta_ref_seniority`, default Ω_max. Under sector admission `main.seed_selection_and_reference` builds it only when a seed CSF has a selected pair (never at Ω_max: no doubly occupied or no empty active orbital), bug ledger O-55 |
| `build_hf_reference_state` | DEPRECATED (`--theta_ref_hf`; emits a deprecation warning, `per_csf_thetas.py`) |
| `build_donor_theta_table`, `_seed_donor_table_with_psi_ref`, `donor_theta`, `connected_donor_seniorities` | "donor" tier: borrow the |c1|-weighted mean angle from CSFs connected to `psi_ref`; `psi_ref`'s own angles seeded and clipped to ±π/4. The fixed sectors build the table from the canonical CSFs of every connected seniority; the seed under sector admission and the ψ₀-referenced states (`compute_per_csf_thetas(donors_from_these_csfs=True)`) build it from the direct rows of the states being built, `psi_ref`'s own rows seeded as before (O-55) |
| `_eval_one_csf`, `_zero_reason`, `theta_from_coefs` | per-row c1/c2, reason strings for exported CSVs |
| `clip_to_quarter_pi`, `clip_angle` | sign(x)·min(\|x\|, π/4): forms psi_ref's own row and the donor entries seeded from it (`d599f783`), and since 2026-10-20 caps every returned angle after the donor mean (`theta_summary["capped"]`, bug ledger O-31; its exact zeros on Fe2S2: O-36). Since 2026-11-11 `compute_per_csf_thetas` clips with `clip_angle(x, cap)` at its `angle_cap` (default `THETA_CAP` = π/4), the same cap in all three places |
| `format_theta_summary`, `print_theta_summary` | the `[THETA] direct=… donor=… pool=… discarded=…` stderr line, cached in the UCSF manifest; since 2026-10-15 (branch `sector-admission`) it ends with `intruders_direct=… intruders_donor=…`, since 2026-10-20 with `capped=…` (`unrecorded` for older cache entries); since 2026-12-03 a seed under sector admission has `ref=not_built_no_seed_pair` in place of `ref_sen=… ref_ndets=… E_ref=…` when no seed CSF has a pair, and ends with `donors=seed_states` when it has (the sweep driver's `_THETA_RE` reads all three forms) |
| `intruder_coefficients` | which of a row's c1/c2 has a state below E_ref (positive denominator; sign-only, bug ledger O-26); the `intruder` column of `csf_pair_selection.csv` |

Tiers: `direct`, `donor`, `pool` (only with `--supplement_en_by_mp2`, kept "only for reproducing pre-existing runs",
`main.py`), `discarded` (θ=0).

`en_csf_angle_options.py` (ACTIVE, standard library): the values of `--en_csf_angle_reference {fixed_reference,
previous_round_psi0}` and `--en_csf_angle_cap_magnitude {quarter_pi, fifth_pi, sixth_pi, third_pi}`, and the donor sources that
records and file names carry (`--en_csf_angle_donor_source` was an option until 2026-11-18; a run with psi_0-referenced angles
now always borrows among the sectors admitted in the round, `EN_CSF_ANGLE_DONOR_SOURCE_OF_STATES_BUILT_AT_ADMISSION` =
`round_admitted_candidates`, which the sweep driver records in its config and `main.py` keeps as the `_donorsadm` file token)
(2026-11-11; `EN_CSF_ANGLE_CAP_MAGNITUDES`, no file token, so one value per output directory, which the sweep driver enforces; sqdlab
knob `en_csf_angle_cap_magnitude`, a UCSF-key knob; a non-default value is part of the `angle_method` level), one table row per value
(`EnCsfAngleReference`, `EnCsfAngleDonorSource`: what it does, its file token), the legacy values and tokens of runs before 2026-10-20 and the cap rules they ran under
(`EN_CSF_ANGLE_CAP_RULES`, `recorded_en_csf_angle_cap`), and `en_csf_angle_option_errors`, the one rule set that
`main.validate_arguments`, the sweep driver's `validate_config` and sqdlab's study loading call. main.py's adaptive file-name
infix (`en_csf_angle_file_infix`), the sqdlab knobs, the round-file regex and the plot labels derive from it.
`psi0_referenced_angles.py` (ACTIVE, behind `--en_csf_angle_reference previous_round_psi0`): `Psi0ReferencedUcsfBuilder` builds
the states of the sectors a round admits from psi_0 (cache of angles and ⟨U|H|U⟩ under `<cache_dir>/psi0_referenced_ucsfs/`;
`cached_states` reads back the rebuilds of the runs until 2026-11-17, whatever their donor source, for `sqdlab.ucsf_states`;
computing with the donor seniority sectors' canonical CSFs, the default donor source of those runs, was removed);
`stamped_pair_selection` / `write_pair_selection` / `read_pair_selection` keep `main.compute_pair_selection`'s result in the UCSF
cache entry (`pair_selection.pkl`, written into the entry before `csf_ucsf_cache.save_entries` publishes it, `write_extra_files`);
a psi_0-referenced run whose entry lacks it refuses to start.

**The seed's angles under sector admission (since 2026-12-03, bug ledger O-55).** `main.seed_selection_and_reference` selects the pairs of the
seed CSFs first (the pair orders admission accepts depend on the sector alone), and builds `psi_ref` only when some seed CSF has a selected pair.
A seed at Ω_max never has one, so no dense reference (336,336 CSFs at (22e,16o)) and no angle code run: `UCSFs_from_pair_amplitudes` with
`psi_ref=None` and no pair returns the states with empty angle lists. A seed with pairs borrows donors from the seed states' own direct rows only
(`donors_from_these_csfs=True`), so no list of other sectors is built; a UCSF cache entry read under admission whose summary holds donor angles is
refused (`main.refuse_a_cached_seed_built_with_donors`). The cache key is unchanged. The fixed sectors (no `--sector_admission_scorer`) keep the
dense reference and the donor lists.

**The seed as one determinant (since 2026-12-06, bug ledger O-56; `seed_reference_determinant.py`).** `--seed_reference_determinant STRING`
(with `--sector_admission_scorer`, in place of `--initial_sectors`): one character per spatial orbital, `2` doubly occupied, `a` alpha, `b`
beta, `0` empty, over the CSF window or over every orbital of the FCIDUMP (core `2`, orbitals above the window `0`). Examples: N2 (10e,10o) HF
`2222200000`; [2Fe-2S] (10e,10o) antiferromagnetic `aaaaabbbbb` (orbitals 0-4 are one iron's 3d: exchange integrals 0.45-0.81 eV within
{0..4} and {5..9}, ≤ 0.07 eV across; the studies' `af_blocks`); (22e,16o) CASSCF `aaaaa222222bbbbb` (orbitals 5-10 hold 1.69-1.73
electrons, 0-4 and 11-15 1.11-1.24). What it does:
- **Seed.** The open shells are the seed sector (uid, rank and random stream of `open_shell_sectors`, as for `--initial_sectors`); the seed state
  before its pair rotations is the determinant itself (`SeedReferenceDeterminant.csf`), not the sector's CSF. Round 1 draws it, and spin
  completion (`--enrich_between_rounds`) fills its spatial configuration: at (22e,16o) round 1 holds 252 determinants instead of 2,018,016.
  `main.py` checks that the seed state lies in the seed sector (`seed_state_errors`) in place of the "whole sector" check of `--initial_sectors`.
- **Angle reference (D1 of the review of 2026-12-04).** With a selected pair, `psi_ref` is the determinant, `E_ref = ⟨ref|H|ref⟩`
  (`reference_state`), and the donors are the seed states' own rows (O-55's rule); without a pair no reference is built. No Ω_max reference is
  ever built on this path. For the HF string the seed CSF, `psi_ref` and its info are the arrays of `--initial_sectors 0` with
  `--theta_ref_seniority 0`, bit for bit (test `test_seed_reference_determinant.py`), so that run reproduces the stored N2 cells byte for byte.
- **The configuration wins.** `main.resolve_the_seed_reference_determinant` (first in `validate_arguments`) prints one stderr warning per given
  `--initial_sectors`, `--theta_ref_seniority`, `--theta_ref_hf` and clears it; nothing is refused. The string is checked twice: alone (characters,
  M_S = 0, sector admission) in `validate_arguments`, and against the FCIDUMP (length, core and above-window orbitals, electrons, a seniority of
  the run) before anything is built.
- **Records.** CSF and UCSF cache key field `seed_reference` (the string over every orbital) and key token `__seeddet<string>`, present only when
  given; `theta_ref_seniority` is `None` in the UCSF key.
- **The seed's name (owner, 2026-12-06; R-54).** `--seed_reference_name NAME` is required with the determinant and refused without it (no
  default). The export files carry `_<NAME>` where `--initial_sectors` writes `_sectors<s>` (`_AF_seed`, `_seed_full_open_shell`), not the
  determinant, so the canonical (22e,16o) FCIDUMP name passes the 255-byte guard (longest name 240 bytes with `AF_seed`, 253 with
  `seed_full_open_shell`; `_seeddet<string>` gave 256). The name is in no cache key, so one determinant under two names shares one entry.
  The rule (`seed_reference_name.name_errors`), the least that keeps `sqdlab.layout.ROUND_FILE` (the one parser of these names)
  unambiguous: words of letters and digits joined by single underscores; no word begins with a token `main.py` writes in the adaptive infix
  around the name (`tol`, `enrichrounds`, `spinS`, `explfirstround`, `sectors`, `expand`, `step`, `firstshare`, `firstrounduniformfrac`,
  `admit`, `angleref`, `donors`, `window`, `beta`, `skipunfunded`, `noqsenseamp`); no word is `seed<digits>`, the random seed's token of the
  driver's sample files and the rotation outputs. `ROUND_FILE` reads the name last and shortest (`(?:_(?P<seedreferencename>…)*?)??`), and
  `parse_round_file` refuses a name that breaks the rule: every one of the 24,163 distinct stored round-file names parses as before
  (`experiments/seed_configuration_and_review_fixes_2026-12-06/phase5_seed_name_and_no_repeated_builds/check_round_file_parser_old_against_new.txt`).
  Stderr line `[SEED] reference_determinant=… name=… seniority=… sector=<uid> seed_state_ndets=… selected_pairs=…`, which the sweep driver
  keeps as `seed_info`. Driver knobs `--seed-reference-determinant` and `--seed-reference-name` (comma lists paired by position; one name per
  determinant), both in `config_to_key`; sqdlab knobs `seed_reference_determinant` and `seed_reference_name` (round-file group
  `seedreferencename`); `sqdlab.config.seed_reference_pairing_errors_of_the_study` refuses a study in which one name names two
  determinants or one determinant has two names. `sqdlab.ucsf_states.RunStates` rebuilds the states of such a run, and
  `setting_diagnostics` accepts a seed state smaller than its sector.
- **Without the option nothing changes**, except one stderr warning (`seed_reference_determinant.omega_max_reference_warning`) when sector
  admission resolves the angle reference to Ω_max because `--theta_ref_seniority` and `--theta_ref_hf` are omitted (D1's path: a seed CSF with a
  pair would then diagonalize every CSF of seniority Ω_max). An explicit `--theta_ref_seniority` equal to Ω_max warns just before a seed CSF with a selected pair builds the dense reference
  (`explicit_omega_max_reference_warning`); a seed without a pair prints nothing.

Investigated and kept off `main`: angles read off the exact FCI vector ("oracle" angles), alternative rules for
psi_ref's own angles, and a psi_ref orthogonal to the sampled spin coupling (`docs/solved/`).

### 3.4 Pair selection and UCSF construction — ACTIVE

| file / function | responsibility |
|---|---|
| `select_ia_pairs_parallel.select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel` | for each CSF, screens pool pairs by the energy improvement of the augmented CSF-space ground state; parallel over CSFs. Aliased as `utilcsf.select_ia_pairs_for_CSF_E0_with_sym_CSF` (`utilcsf.py`) |
| `select_ia_pairs_parallel.lowest_eigenpair`, `order_by_improvement` (`IMPROVE_TIE_HA=1e-10`) | deterministic start vector and tie-break for the pair order (`970c2eaa`; bug ledger R-1) |
| `utilcsf.make_pair_ex_space_fast`, `make_iapair_genmat_fast`, `make_Uvec_full` | excitation space, antisymmetric generators, and U = ∏ exp(θ T_ia) applied to each CSF. `make_Uvec_full` returns `(None, None, reference CSFs, UCSFs)`: the two (Σ excitation-space sizes) × (states) matrices and the per-state full-length vectors no caller read are built only with `build_full_space_matrices=True` (the legacy `experiments/legacy/prepare_UCSF.py`); review 2026-12-04 D3: at the (22e,16o) seed the call's traced peak went from 2.18 to 0.74 GiB, the seed stage's max RSS from 3.41 to 2.48 GB in one run each (later runs of the new code: 2.85, 3.14 GB) |
| `utilcsf.pair_combinations_without_repeated_orbital_sets`, `PairScreenOfOneCSF`, `pair_excitation_space_and_generators_of_one_CSF` | speed-ups that keep every output bit for bit (review 2026-12-04 table item 1, D6, D7; bug ledger O-60). `make_pair_ex_space_fast` drops a repeated pair placement by a hash of its hole and particle sets (first occurrence, same order), where it compared each product with every earlier one. The sector-local workers of `select_ia_pairs_parallel` (`_pairs_and_pair_excited_csfs`, `_pair_excitation_space_in_order`, every order but the energy loop) skip a pair whose excitation space is the reference alone (`PairScreenOfOneCSF.group_can_excite`, `make_pair_ex_space_fast`'s own inclusion rule, `pair_enters_the_excitation_space`) and stop before the zero-angle rotation whose output they discarded. `make_and_apply_U_matrix` no longer takes the determinant of the accumulated product, which nothing read. Seed stage: N2 (10e,14o) 1.10 Å 652 → 18 s, (22e,16o) seed "10" 1,497 → 53 s wall, cache entries byte-identical. The energy-loop order (`_process_one_csf`) still runs its zero-angle rotations (O-61) |
| `ucsf_pair_excitation_orders.ordered_pairs` (branch `cheap-pair-excitation-orders`, not merged) | every pair order but the default R0 (`--ucsf_pair_excitation_order`, `--ucsf_pair_excitation_order_seed` for `uniform_random`; `fermi_level_distance` runs in any frame, by orbital index, since `--fermi_level_distance_in_any_frame` was removed on 2026-11-19): R0-exact-fast (secular equation), the diagonal gap, the 2D-subspace eigenvalue, Fermi distance, random, the 3D-subspace eigenvalue (`three_state_lowering_vs_own_csf_and_angle_reference`: against ψ_ref in round 1 and, through `Psi0ReferencedUcsfBuilder(reorder_pairs_by_three_state_lowering_against_psi0=True)`, against ψ₀ for rebuilt states; ties by the 2D-subspace order; not pursued), and the dropped R3b / R3b-ψ₀. Study page: `docs/unsolved/2026-11-16_order_of_pair_excitations_in_ucsfs.md` |
| `main.UCSFs_from_pair_amplitudes` (`main.py`) | orchestrates pool → selection → angles → UCSFs; optional diagnostics (`--export_pair_amplitudes`) |

Known modelling limitation, stated in the `per_csf_thetas.py` docstring ("Known limitation"): with several
pairs per CSF, each θ is derived as if alone, so the reference weight is ∏cos θ (over-rotation).

`make_pair_ex_space_fast` applies a reverse move (pair in the particle orbital, hole orbital empty) with one sign flip per pair; until
2026-10-06 the flip sat inside the per-determinant loop (bug ledger R-40, fixed on branch `sector-growth`; latent, no reverse rows in stored data).

AVO (`--avo`): `main.ucsfs_from_avo` (`main.py`) → `select_ia_pairs_avo_parallel.select_ia_pairs_AVO_1by1_parallel`
→ `avo_utils.py` (`opt_E_UCSF_manual`, `E_UCSF_manual`, …; extracted from the deleted `util_CSF_and_UCSF_2.py` in
`79635540`). Angles optimized variationally with BFGS. Status: code is live and tested (`test_avo_*.py`), but the
manuscript draft says preliminary tests found no noticeable difference and it is not used in any reported sweep
(`docs/current_rough_draft.tex:1537`; `'avo': [False]` in the recorded grid). Treat as EXPERIMENTAL.

### 3.5 CSF/UCSF cache — ACTIVE

`csf_ucsf_cache.py`: `csf_cache_key`, `ucsf_cache_key`, `save_entries`, `load_entries`, `load_theta_summary`, `CacheEntryLock`, `lock_then_load`,
`file_fingerprint`. Content-addressed (FCIDUMP and sidecar bytes hashed), `.npy` + JSON manifest, never pickle.
`CACHE_VERSION = 2` (`970c2eaa`; v1 entries hold the old random pair order). The key does **not** include the
implementation of the angle code, so a code change in `per_csf_thetas.py` does not invalidate entries; such changes
add a key field instead (`en_csf_selfrow_clip`, bug ledger O-8; since 2026-10-20 `en_csf_angle_cap`, O-31, with
`experiments/rebuild_en_csf_ucsf_cache_entries_capped_at_quarter_pi.py` to rebuild older entries from their kept pair selection;
since 2026-11-11 `en_csf_angle_cap_magnitude`, only when not π/4, and the psi_0 rebuild fingerprint's `angle_cap` likewise, O-36). `csf_span_weight_threshold` is a UCSF key field only when set
(the CSF entry always holds every CSF), so unscreened entries keep their keys; `main.py` sets it for runs over a fixed set
of sectors only (it is refused with sector admission, which has no list of every sector's CSF). A non-default `ucsf_pair_excitation_order` (and
`uniform_random`'s seed) is a UCSF key field only when set, with a `__pairorder-<order>` suffix (branch `cheap-pair-excitation-orders`).
**The seed-donor rule (review 2026-12-04 D9, ledger O-58).** Under sector admission the seed's en-csf angles borrow from the seed
states' own rows only (O-55), not from every sector of the connected seniorities as runs over fixed sectors do. The UCSF key of an
admission run carries `en_csf_angle_donors = "seed_states"` (`csf_ucsf_cache.SEED_STATES_AS_DONORS`, prefix token
`__donors-seed_states`; en-csf only, `main.seed_donor_rule`), so a fixed-sector run with the same seniorities can never read a seed's
entry or the reverse. No existing entry changes its key: `main.load_the_ucsf_cache_entry` (also `sqdlab.ucsf_states`) reads an
admission entry made before the field under the key without it, where it is, with the old guard
(`refuse_a_cached_seed_built_with_donors`); new admission entries are written under the new key (and the psi_0-rebuild fingerprints, which hash the UCSF key, follow whichever key
was used). A fixed-sector en-csf run refuses an
entry whose theta summary says `donors=seed_states` (`refuse_a_cached_entry_of_an_admission_seed`): such an entry shares its key only if
made before the field. `--build_the_ucsf_cache_entry_only` (needs `--cache_dir`) stops `main.py` once the UCSF entry is built or found:
the warm-up of §3.13.
**No entry is built twice at once (owner 2026-12-06: "we must avoid useless repeated work always").** `csf_ucsf_cache.CacheEntryLock`:
an exclusive `fcntl.flock` on `<cache_dir>/.locks/<key>.lock` (a dot folder, so the globs of entries skip it). Every get-or-build site
`main.py` reaches loads first and, on a miss, takes the entry's lock, loads again and only then builds and saves (`lock_then_load`):
the CSF entry and the UCSF entry (`main.py`), the CSF-span weights (`csf_span_screen.screen_csfs`, key `<CSF key>__csf_span_weights_tol…`)
and the psi_0 rebuilds (`Psi0ReferencedUcsfBuilder.__call__`, key `psi0_referenced_ucsfs__<fingerprint>`). A process that finds the lock
held blocks, then loads the entry the holder published, and prints `[CACHE] waited <s> s for <key>, built by another process`. The lock
is taken only on a miss, so a hit writes nothing (stored caches read by replays stay untouched). A process holds one entry lock at a time
(`RuntimeError` otherwise), so no two processes can wait for each other; `main.py` releases a lock right after the save, a `with` block
on an exception, and the kernel when the process ends. A lock file that cannot be made (a read-only cache) leaves the build unlocked, as
before. It covers every entry point: the driver alone with `--n-jobs` > 1, sqdlab, hand-launched runs and resumes. Checks
(`experiments/seed_configuration_and_review_fixes_2026-12-06/phase5_seed_name_and_no_repeated_builds/`): two concurrent N2 (10e,10o) 2.50 Å headline sample stages (replicates 1 and 2) on one fresh cache built each entry once
and wrote exactly what each wrote alone; two concurrent N2 (10e,14o) 1.10 Å seed-stage warm-ups: one built (18.8 s, 0.62 GB), the other
waited 17.4 s and loaded (0.23 GB); the driver alone with `--n-jobs 2`: one build per entry, files equal to the stored ones.
Cleanup 2026-11-26 (owner): the v1 entries, the en-csf entries built before the 2026-10-20 cap and the π/6 and π/3 entries were deleted
(204 entries, 3.3 GB), and the 184 π/4 en-csf entries (25.9 GB, no current study uses them) were moved to
`experiments/_ucsf_cache_quarantine_2026-11-26/` under their old relative paths. `experiments/ucsf_cache_cleanup_2026-11-26/` holds the
script, the manifest (every path, class and size) and `restore.py`, which puts the moved entries back; the deleted ones are gone. A stored
run that reads a π/4 entry (the 14-orbital psi0 runs of 2026-10) needs it restored (bug ledger O-53).

### 3.6 Shot allocation without adaptation — ACTIVE (uniform only)

In `main.py`: uniform, `shots // n_states` for every state; it is also the prior of the adaptive rounds. The three allocations
fitted to the exact FCI state (`--clairvoyant`, `--approx_clairvoyance_exp`, `--approx_clairvoyance_boltzmann` with their
cutoff, gamma and beta) were removed on 2026-11-18 at the owner's request: no study used them, and the clairvoyant branch
carried the comment `# didn't work`. Records keep their three keys (always false in new ones); file names written before
carry `clairvoyant_cut*`, `exp_g*` or `boltz_b*` where new ones say `uniform`, and sqdlab still reads those.

### 3.7 Sampling — ACTIVE

`main.sample_from_csf` (`main.py`), `method="honest"`: multinomial draws from |c|² of a CSF/UCSF; determinants
are deduplicated on the fly by their integer key `sd[1][0]` (`main.py`).

### 3.8 Adaptive sampling — ACTIVE

**Sector admission (since 2026-11-18, `f15a2c67`, `afa5079b`, `b26c1d51`; the only admission path, and the only way the set
of funded sectors changes over a run).**
With `--sector_admission_scorer`, `main.py` builds the states of the seed sectors only (`--initial_sectors`), or of the one seed determinant
(`--seed_reference_determinant`, §3.3, bug ledger O-56): the seed's reference is built only when
a seed state has a selected pair, and its donors are the seed states' own rows (§3.3, bug ledger O-55). No list of
every sector and no state of a sector that is not admitted exists. Each round after the first:

| step | where | cost |
|---|---|---|
| H ψ₀ on the determinants outside the sampled ones ("the bag") | `residual_outside_bag`: `pyci.add_hci` at ε = 0 lists the single and double excitations of the bag, one sparse operator bag × generated gives r_D = Σ_I H_DI c_I (signed), built in blocks of 4,096 bag rows (O-43): per block a PyCI wave function over the block and every generated determinant (PyCI 0.6.1 takes an operator's rows from the front of its wave function, so it cannot be built once; O-60), then PyCI's operator build, which is most of the cost (N2 (10e,14o), 225,980 bag determinants, 3.6M generated: 98 s of 138 s, the 56 wave functions 5 s, `add_hci` 30 s); computed once per round (`round_residual_outside_bag`: the same ψ₀ and bag objects hit before the content key is built, O-60); with `--residual_couplings_kept_across_rounds_gib` above 0 (default 4 GiB, a memory cap), `residual_outside_bag_across_rounds` evaluates each bag determinant's couplings once, when it enters, and a round runs only `add_hci` and the product, byte-identical (O-67); past the cap, the rows that fit stay kept and the later rows' couplings are evaluated every round (`add_bag_rows_to_residual`, the same loop) | polynomial: at most O(D N² n²) determinants for a bag of D |
| score of every sector H reaches | `sector_residual_norms`: Σ r_D² per open-shell pattern, over the determinants of the CSF window only (`ReoptScorerArgs.orbital_window`) | linear in the generated determinants |
| admission | `adaptive_sample(sector_states_fn=…)`: every sector not yet admitted with score above the threshold; `sector_tag_fn` gives a sector's uid and rank or refuses it (outside the run's seniorities or window) | — |
| the admitted sectors' states | `sector_states_at_admission.SectorStatesAtAdmission` (the ψ₀-referenced builder with a pair selection that grows): CSF, pairs and pair-excitation space from the open-shell pattern alone (`open_shell_sectors.py`, `main.compute_pair_selection` on the admitted batch), angles referenced to ψ₀, donors among the sectors built in the same call | emulation of the preparation: a dense `expm` per pair over the sector's pair placements, C(n−s, (N−s)/2) for s open shells, largest at seniority 0 (2,002 at N2 (10e,14o), 4,368 at (22e,16o); O-38) |
| shot allocation | `make_en_scorer` reads ⟨d\|H\|ψ₀⟩ of each listed determinant from the same residual | a lookup and a Slater-Condon diagonal per listed determinant (the diagonals vectorized once per state and cached, O-60) |

A sector's uid and rank are those it has in the list of every sector of the run's seniorities
(`open_shell_sectors.sector_uid`, `sector_rank`: computed, never listed), and the rank indexes the state's random stream, so
a run draws what the same run over a pre-built pool drew (checked on 204 stored cells, ledger
`docs/solved/2026-11-16_final_policy_convergence.md` §5.7 and §5.9). Required under admission (`main.validate_arguments`):
`--pair_amplitude_source en-csf`, `--en_csf_angle_reference previous_round_psi0`, a pair order of
`ORDERS_FROM_THE_SECTOR_ALONE`, the pair window equal to the CSF window. Without `--sector_admission_scorer` every state of
the run's seniorities is built before round 1 and stays active in every round ("fixed sectors").
**Every study declares its pair order** (owner, 2026-12-06): `pair_order` in a study (sqdlab), `--ucsf-pair-excitation-order` for the
driver. Never rely on the fallback: a study without one gets `global_energy_lowering`, the dense energy-loop order (a dense H over every
pool CSF and a dense solve per (CSF, pair); review 2026-12-04 D5), because the driver and sqdlab pass it when none is declared, to keep
old records replicable. Both print a stderr warning naming the study (`warn_once_about_an_undeclared_pair_order`,
`sqdlab.sweep.undeclared_pair_order_warning`). **Amplitude access stays on by default** (`main.py --no_explicit_access_to_qsense_amplitudes`
turns it off; review D9): a run that omits the flag gives the emulated UCSF probabilities to shot allocation, as every record without it
ran. It is kept for backward compatibility; every study declares `amp_access` explicitly.
The Fermi-distance order (`main.py`'s default pair order since 2026-11-19; `SELECT_IA_PAIRS_ENERGY_LOOP_ORDER`,
`global_energy_lowering`, names the energy loop's order, which a record or cache key without an order means) runs in any
frame, as a distance in orbital index: its refusal where the orbital energies do not ascend and
`--fermi_level_distance_in_any_frame` were removed on 2026-11-19 by the owner's word. A round with
fewer shots than admitted states is refused before that round's states are built. Measured cost at 14 orbitals and its
memory: bug ledger O-43.
**Rounds and shots per round decided during the run (2026-11-19; plan
`docs/solved/plan_2026-11-19_rounds_and_shots_per_round_decided_during_the_run.md`).** `adaptive_round_policies.py` holds
the values of `--rounds_policy` (`fixed_number_of_rounds`, default: `--adaptive_n_rounds`; `until_energy_lowering_below_threshold`:
the run ends after the first round r ≥ 2 with E0_{r−1} − E0_r below `--rounds_policy_energy_lowering_threshold` ε1, Ha) and
`--shots_per_round_policy` (`even_split_of_total_shots`, default: `--shots` over the rounds; `fixed_shots_to_lowest_scored_state`
/ `fixed_shots_to_highest_scored_state`: the lowest-scored funded / highest-scored state gets `--shots_per_round_policy_fixed_shots`
b, the others in proportion to their allocation scores, B_r = ⌈b Σ s_i / s_ref⌉; `fixed_shots_to_highest_scored_state_only`
(2026-11-25): the highest-scored state gets b and no other state any, B_r = b (b per state tied at the top);
`--shots_per_round_policy_score_floor` for the lowest-scored rule), the rule functions, the file tags (`_shotsbmax<b>`,
`_shotsbtop<b>`, `_shotsbmin<b>[f<floor>]`, `_roundsdE<ε1>`) and the
one validation rule set (`round_policy_option_errors`). The two non-default values go together and refuse `--shots` and
`--adaptive_n_rounds`: no caps (owner). `adaptive_sample(shots_of_round_fn=…, stop_reason_fn=…)` is the score-driven mode:
round 1 b shots per seed state, later rounds scored first and then sized; a state's draws are the counts of one multinomial
(the fixed mode keeps `choice`, so stored runs rerun draw for draw); a round that funds no state is recorded with 0 shots and
ends the run (`no_score_left`); a failed solve ends it (`no_ground_state`, decided in the loop since 2026-11-26, so no rounds rule has
to check for a missing E0); no round is refused for having fewer shots than admitted states. A round past 2^63 − 1 shots (numpy's
multinomial), which only b_min without a floor reaches, is refused with the floor named (`_shots_of_round`), and a round past 2^40 shots, or one whose
float split misses its shots, is split in exact integers (`_split_score_driven_round`,
`_distribute_weighted_exactly`; every other round the float split, unchanged; bug ledger R-53). The scorers the threshold
policy refuses (the bandit scorers; `uniform_sectors` without admission) are rules of `round_policy_option_errors` since 2026-11-26
(`allocation_scorer`, `sector_admission`; not checked for a `--read_only` run), which main.py and the driver both call (R-55); the
scorer lists `SCORERS_WITH_AMPLITUDE_ACCESS` and `SCORERS_BLIND_TO_NEVER_SAMPLED_STATES` live in the same module. The reason is the last row's `stop_reason` and `main.py` writes `[ROUNDS] rounds=… shots=… stop=…` to
stderr. New scorer values: `--sector_admission_scorer support_residual_norm_not_squared` (√D_res, Ha; file token
`rootDres`; `SECTOR_ADMISSION_SCORERS`) and `--adaptive_sampling_scorer residual_norm_not_squared` (√ of the residual norm, Ha;
file token `rootresnorm`, since its name pushed the export names past 255 characters; `residual_norm` writes `res_norm` since
2026-11-26, owner). `main.export_file_stem` builds the stem of the export names from the arguments, and `validate_arguments` refuses a
run whose export names would pass 255 bytes before anything is built (bug ledger R-54). Round summary columns, written only
when the rows have them: `summed_dres_newly_admitted`, `summed_dres_left_outside` (Ha², every run with admission; empty in
round 1) and `shots_round`, `stop_reason` (score-driven runs). The sweep driver and sqdlab (plan 3.5, owner 2026-11-19: "extend
sqdlab and the driver"): §3.13 and §3.14.
**Stopping and resuming a long run (2026-12-11, 2026-12-13, 2026-12-18).** `--file_that_stops_the_rounds <file>`
(`adaptive_round_policies.stop_reason_or_a_stop_file`): after each round, a file holding a round number the run has reached, or no
number, ends the rounds there (`stop_reason` `stop_file`) with every output written; the run's own outputs are written only when the
rounds end. **Round files after every round (2026-12-18):** a threshold-rounds sampling run that exports round history and subspace
ground states (`main.writes_the_rounds_so_far`) also writes, after every round (`adaptive_sample(on_round_end=…)`), the four files a
resume reads (round_history, round_summary, scorer_diagnostics, round_psi0; the same writer as the final export,
`write_round_files`) into `<output_dir>/rounds_so_far/`. They are written into `rounds_so_far.writing/` and swapped in, so a kill
during the write leaves the previous round's set (in `rounds_so_far/`, or `rounds_so_far.old/` between the two renames). The folder
is removed once the run's own outputs are written; a run killed by a signal or a wall-time limit keeps it and resumes from its
round_psi0 file. Written because job 3144429 (three [2Fe-2S] (22e,16o) runs, 15 h each) was cut by its time limit and saved
nothing. Within rounds_so_far the last summary row's `stop_reason` is empty unless the run ended there. `--resume_after_the_rounds_in_round_psi0_file <round_psi0 file>` (`rounds_of_a_saved_run.py`,
`adaptive_sample(saved_rounds=…)`; needs `--per_state_seeding` and the threshold rounds policy): each saved round is replayed, its
admitted sectors (their states from the rebuild cache, or rebuilt) and shots drawn again from the per-state seeds, its E0 and ψ0 read,
not solved; the replayed bag must equal the saved one after every round, so a setting of the draws that differs raises at the first
round it changes. The saved history, summary and scorer-diagnostics rows are kept (an admission score recomputed only under another
admission scorer); only the last replayed round can end the run, so a stop file naming it rewrites the saved run without a solve.
The next solve builds its operator once and starts from the saved eigenpair (`make_pyci_diagonalizer(...).start_from`), as the
uninterrupted run's extension does. The admission threshold, scorers, shots and rounds policies may differ from the saved run's.
Checks: on N2 (10e,10o) a run resumed after round 1, 3 or 5 writes every output of the uninterrupted run bit for bit, and so does
a run killed (SIGKILL) after at least round 2 or 4 and resumed from its `rounds_so_far/`; the round files after round k equal
those of a run stopped at round k but for that `stop_reason` (`test_suite/test_resume_after_the_rounds_of_a_saved_run.py`); the six rounds of the [2Fe-2S] (22e,16o) run of 2026-12-12 replay
in 3 min at a 9.6 GB peak, against about 10 h, and rewrite every one of its output files identical
(`experiments/fe2s2_22e16o_overnight_past_round_4_af_seed_2026-12-12/README.md`).
**Stop on the estimated error (2026-11-24; plan `docs/unsolved/extensions_and_future_plans/plan_2026-11-24_stop_on_the_estimated_error_and_second_order_corrected_energy.md`).
PARKED, not on `main` (owner, 2026-11-25: a promising future direction, not current development; bug ledger O-51).** The code is commit
`e2a081ec` on branch `estimated-error-stop-and-second-order-energy` (worktree `../seniority-sqd-estimated-error-stop`, based on `4fada148`),
with the plan, its test file and two studies; `main.py` on `main` has none of what follows. The description is that branch's:
`--rounds_policy_estimated_error_threshold` δ (Ha; only with `until_energy_lowering_below_threshold`, the exact PT
allocation scorer `en` without amplitude access and sector admission: `round_policy_option_errors`). In the score-driven mode, once a
round's admitted states are scored against the last ψ0, `second_order_energy_outside_the_bag` sums ⟨D|H|ψ0⟩²/(H_DD − E0) over the
determinants outside the bag that H connects to ψ0 (`round_residual_outside_bag`; H_DD from `diagonal_energies`; terms with
H_DD − E0 < `DIV_GUARD` skipped and counted; passes of 2^18 determinants), split into admitted and other sectors, and writes it to the
summary row of the round whose ψ0 it describes (`SECOND_ORDER_COLUMNS`, only in runs given δ; the admitted part is the sum of the exact PT
scores). At or below δ the round is recorded like one that funds no state (0 shots, the last ψ0) and the run ends
(`estimated_error_below_threshold`); the energy-lowering stop stays the second stop. Without δ a run is unchanged (checked on stored grid
runs). File tag `_roundsdE<ε1>E2le<δ>`; driver `--rounds-policy-estimated-error-threshold`. sqdlab's reading of these runs (the knob
`rounds_policy_estimated_error_threshold`, token `E2le`, label δ, `layout.ROUND_FILE`; the stop labelled δ in the figures; round-tables
cache version 2) is in `main`'s uncommitted sqdlab work, not on the branch.
**Removed on 2026-11-18 (bug ledger O-40, deletion tier B): admission from a pool of pre-built states and gradual sector
growth.** Until `afa5079b` a run with admission built every state of its seniorities before round 1 (hours of warm-up at 14
orbitals) and admitted from that pool, inside the envelope of a growth schedule (`--gradual_sector_growth`, `--sector_step`:
round 1 over the initial sectors, then every sector within the step of an active one, until all were active); growth also
ran without admission. Gone with it: `adaptive_sample`'s `sector_of`, growth and `rebuild_candidates_fn` arguments,
`_admit_candidates`, `connected_to_psi0`, the D_2state admission score (`two_state_energy_lowering`) and the capture
fraction, `_h_coupling_to_bag` and `--en_csf_angle_donor_source`. `--csf_span_weight_threshold` (the ε₁ screen of the
list of every sector's CSF) stays for runs over a fixed set of sectors (owner, 2026-11-18). What stays for the stored runs: their records and round files load into the same tables
(sqdlab keeps the three knobs as read-only legacy knobs that stored study files may still declare,
`Knob.declared_by_stored_studies`; `sqdlab.sweep.plan` refuses to sample an experiment that declares one), their samples
post-process (`python -m sqdlab.sweep <study> <experiment> --stage pp`, i.e. `plan(processing_only=True)`; `main.py
--read_only`; the driver forwards `--initial_sectors` and the admission scorer of the sample, not the removed options),
and their states are rebuilt from the caches (`sqdlab.ucsf_states`). The CSV schemas are unchanged:
`round_summary`'s `active_sectors` and `round_history`'s `admission_two_state_energy_lowering` and
`admission_capture_fraction` stay as columns and are empty in new runs. A run of sector admission made before and after
reads into one cell: `sector_step` reads as none where the stored schedule opened every sector at round 2
(`registry.growth_step_beyond_sector_admission`; the driver's resume key applies the same rule,
`growth_schedule_beyond_sector_admission`), and a new round-file name is the stored one without `_step<k>`
(`_sectors<seed>_admitDres<threshold>_anglerefpsi0_donorsadm`). The reference of the removal:
`test_suite/data/sector_admission_without_a_pool_fixtures.json`, recorded at `219b9ba5`, where a run over a pool and the
run without one drew the same.

`utils_sample_reallocation_optimized.py`:

| object | responsibility |
|---|---|
| `adaptive_sample` | R rounds on the schedule of `_round_schedule`; round-by-round diagonalization; `round_history` and `round_summary`; optional spin completion between rounds (`enrich_list_fn`, `--enrich_between_rounds`); sector admission (`sector_states_fn`, `sector_tag_fn`: the admitted sectors' states are built in the round, `rebuild_*` round-summary columns) |
| `InterleavedDeterminantVector` | a determinant expansion in the interleaved phase convention (Helm_between_SDs, CSF/UCSF coefficients); built only by `from_pyci`, which applies `pyci_to_interleaved_phase`; `per_csf_thetas`' `reference_residual` (`contract_with_csf`) takes nothing else |
| `_round_schedule` | every round's budget (round 1's uniform pool, the prior share, the scorer-driven rest); the one place that validates the round-1 knob and that every round funds its states (`ValueError`) |
| `parse_first_round_uniform_frac`, `SCORERS_BLIND_TO_NEVER_SAMPLED_STATES` | the round-1 share as an exact fraction; the scorers `main.py` refuses under sector admission |
| `ReoptScorerArgs`, `StateSnapshot`, `GlobalContext` | data passed to scorers |
| `make_en_scorer` | exact PT: EN score over the full unseen-determinant distribution of each state; `explicit_access_to_qsense_amplitudes` toggles probability weighting (`--no_explicit_access_to_qsense_amplitudes`). It also records, per state and round, how many candidates its `DIV_GUARD` skip drops (`scorer.diagnostics`; `main.write_scorer_diagnostics` writes `scorer_diagnostics_<stem>.csv`). Without amplitude access every out-of-bag determinant of a state's list counts, zero-amplitude ones included (bug ledger O-33). The Slater-Condon diagonals of a state's listed determinants come from one call before its loop (`_make_hdiag_cache(...).fill_many`, `utilcsf.energies_of_slater_determinants`: `energy_SD`'s additions in its order, vectorized over rows, float64 integrals only), bit for bit the per-determinant values, so `skipped_by_guard` keeps its counts (O-60; 0.015 → 0.0009 ms per determinant at 14o) |
| `make_en_config_scorer` | `--adaptive_sampling_scorer en_config` (2026-10-16): spin-adapted EN per unseen spatial configuration P. D_P = (sqrt(gap² + 4\|r_P\|²) − gap)/2, with r_P = ⟨d\|H\|ψ0⟩ on P and gap = r_P·H_PP·r_P/\|r_P\|² − E0; ≥ 0. Needs `--enrich_between_rounds` (`main.py` refuses it otherwise; a configuration partly in the bag raises). Weight per configuration: its summed sampling probability, or 1 without amplitude access |
| `make_residual_norm_scorer` | `residual_norm` (2026-10-16), the energy gradient: Σ ⟨d\|H\|ψ0⟩² over each state's unseen determinants (Ha²), i.e. EN without its denominator; without amplitude access zero-amplitude determinants count too (O-33) |
| `two_state_lowering`, `spatial_configuration_groups`, `configuration_hamiltonian_blocks`, `_make_unseen_residuals` | helpers of the two: the 2×2 lowering; determinants grouped by spatial occupation; per-configuration H blocks (PyCI, phase-converted to the interleaved convention, plus the core energy); one residual-operator call per round over every active state's unseen determinants (`ctx.extra['active_states']`, which `adaptive_sample` passes) |
| `_make_en_bandit_core` | sliding-window (W) average + SW-UCB bonus (β); shared by the oracle-free scorers |
| `make_en_bandit_loo_scorer` | oracle-free "deflated PT"/MLE: closed form q_d = c_d²(h_dd−E0)/(1−c_d²) |
| `make_en_bandit_block_scorer` | oracle-free leave-out re-diagonalization of each state's latest batch |
| `make_en_bandit_loo_goodturing_scorer` | oracle-free, scores off Good–Turing singletons across cumulative draws |
| `make_pyci_diagonalizer` | incremental, warm-started PyCI ground-state solver kept in a closure; its operators are built and extended into reserved room (below); `start_from(bag_keys, energy, psi0)` starts its first build from a saved round's eigenpair (a resumed run) |
| `new_pyci_operator_without_growth_copies`, `extend_pyci_operator_without_growth_copies`, `determinants_reached_by_single_and_double_excitations` | `pyci.sparse_op` / `op.update` bit for bit, after `op.reserve` of every new row at its longest (the single and double excitations plus the diagonal): no 1.5× growth copies, peak about the operator instead of 3–4× (bug ledger O-69) |
| `pyci_to_interleaved_phase` | converts pyci (α-string then β-string) eigenvector signs to the interleaved convention of `utilcsf.Helm_between_SDs` |
| `P_MIN`, `COEFF_CUTOFF`, `DIV_GUARD` | numerical guards (`docs/adaptive_scorer_gauge_and_floors.md` §3) |

`adaptive_sample` owns the bag, completion, and reference solve. A round scores admission and allocation against
the preceding round's bag and eigenpair, then samples, appends missing spin partners if `enrich_list_fn` is supplied,
and diagonalizes. Every allocation scorer in that round sees the same bag. Completion partners belong to the bag
but do not enter per-state draw histories until actually sampled. `main.py` supplies `spin_complete_determinant_list`
only with `--enrich_between_rounds`; `--enrich_samples` alone affects the final post-sampling space.

`make_uniform_scorer` (`--adaptive_sampling_scorer uniform_sectors`, branch `sector-growth`) scores every active state the same; it is the
uniform-allocation arm under sector admission.

Round 1 (2026-10-07, branch `sector-growth`; `docs/solved/plan_2026-10-06_unify_first_round_share.md`, revision 7;
`adaptive_sample` arguments, `main.py` options, driver options with dashes, sqdlab knobs of the same names):

| option | effect |
|---|---|
| `--first_round_uniform_frac` u | round 1 is one uniform pool of `ceil(u*N)` shots over the round-1 active states (no score exists yet); rounds 2..R split the rest evenly (`_split_budget(N - ceil(u*N), R - 1)`), all scorer-driven. A decimal as typed (`0.25`) or a fraction (`1/3`), converted through its text, so 0.1 is exactly 1/10 (`Fraction(0.1)` from the float would give 1001 shots at 1e4). Needs `--adaptation 1` and R ≥ 2. Unset: round 1 is `_split_budget(N, R)[0]` = ceil(N/R), still one uniform pool, which is exactly the former e = 0 schedule. File token `_firstrounduniformfrac<value>` (`/` written `-`) |
| `--exploration` | **retired**: accepts only 0 (`main.py`, the driver and the sqdlab knob refuse anything else; `--read_only` post-processing of old samples still accepts their value). It was a uniform slice of every round (bug ledger R-43). Kept as an option, a driver dimension and a knob so TOMLs and resume keys stay valid; `_expl0.0` stays in file names |
| `--initial_sectors` | the seed of sector admission (above): the seniority sectors whose states are built before round 1. File token `_sectors<s>`. With `--gradual_sector_growth` and `--sector_step` it was the first set of the growth schedule (removed 2026-11-18; `--sector_expansions` was retired on 2026-10-07) |
| `--seed_reference_determinant` | the seed of sector admission as one determinant, which is also the seed's angle reference (§3.3, bug ledger O-56); wins over `--initial_sectors` and `--theta_ref_*` with a warning each. Needs `--seed_reference_name` |
| `--seed_reference_name` | the seed determinant's name, required with it, refused without it (§3.3, R-54): file token `_<name>`; words of letters and digits joined by single underscores (`seed_reference_name.name_errors`); in no cache key |

- **Schedule and checks** live in `_round_schedule(N, R, u, number of states of round 1)`. It raises `ValueError` when
  round 1 has fewer shots than round-1 active states (the message gives the smallest N, and the smallest u when u is set) and when a
  later round has fewer shots than states (not under sector admission, whose later rounds are checked as they come).
  `adaptive_sample` calls it before round 1; `main.round_schedule_options` calls it before any CSF is built (one stand-in state per
  sector built before round 1), and `main.py` again once the CSFs are counted (one UCSF per CSF), before the UCSFs are built.
- **Who funds a newly admitted sector:** rounds never reset; a sector admitted after round 1 gets no extra batch and its state competes
  in the scorer like every other active state. Exact PT scores a never-sampled state from its full unseen distribution (a fresh sector
  may take most of a round: the scorer doing its job); `uniform_sectors` scores every active state the same. MLE, Good-Turing and block
  deflated PT score a never-sampled state exactly 0 at β = 0 (and at the wrong scale for β > 0, negative result A6), so `main.py`
  refuses them with sector admission whatever β is; the Good-UCB scorer (`docs/unsolved/extensions_and_future_plans/2026-10-06_en_bandit_goodturing_ucb.md`) is
  meant to be allowed there.
- **Old settings** map exactly (golden fixtures `test_suite/data/round_one_fixtures.json`, recorded from the code before the change and
  replayed draw for draw by `test_first_round_uniform_frac.py`): `--exploration_first_round` with e = 0.1 / 0.25 is u = 0.4 / 0.5 at R = 3
  and 0.2 / `1/3` at R = 9 (u = e + (1 - e)/R); `--first_round_share` f is u = f. (The fixtures of the old growth runs, which mapped onto
  `--gradual_sector_growth` with `--sector_step 2`, left the file with the growth schedule.)
- **Legacy knobs:** `exploration_first_round`, `first_round_share` and `sector_expansions` are gone from `main.py` and the driver and stay
  in the registry as read-only knobs (`Knob.legacy`), so old rows fill their columns and old tokens (`_explfirstround`, `_firstshare`,
  `_expand`) parse; a generated
  block that sets them is refused ("legacy knob, read-only"); the driver's resume key keeps them, so old flagged rows stay distinct.
  `gradual_sector_growth`, `sector_step` and `en_csf_angle_donor_source` (2026-11-18) are legacy knobs
  too, with one difference: about 100 stored experiment entries declare them, so a declaration still loads
  (`Knob.declared_by_stored_studies`) and it is `sqdlab.sweep.plan` that refuses the experiment. The
  `exploration` column keeps its recorded meaning on old flag rows (the parameter of their enlarged round 1).
- **Old growth records and round files:** a growth row written before the explicit mode (it has `initial_sectors` but no
  `gradual_sector_growth` key) reads `gradual_sector_growth = true` and a missing `sector_expansions` / `sector_step` as 2 (main.py's
  defaults then); an old round-file name (recognised by `_expand`) without `_step` reads step 2 (`layout.parse_round_file`). Old round files
  therefore match their runs (`sqdlab.rounds.match_file`; both TOML forms checked). The driver's `config_to_key` fills the same, so the two
  TOML forms of an old row key alike.
- **Round-1 label:** round 1 is logged as `shots_explore` (`shots_adapt` = 0) for every new run; old `--first_round_share` round files
  have it in `shots_adapt`. No analysis reads the split (`sqdlab/rounds.py` only requires the column and uses `shots_round_total`).
- **Derived columns** (`sqdlab.analysis.prepare`): `round1_budget_share` reads u first, then the legacy share, e + (1 - e)/R for flag rows,
  else 1/R; `uniform_budget_share` equals it except on rows that spread a retired exploration slice (e + (1 - e)/R), is 1 for uniform
  sampling and undefined for `uniform_sectors` (no scorer to split the budget against; owner, 2026-10-07) (on old `first_round_share` rows
  it went from 1/R to f, a fix); `round1_share` labels growth runs by u (or the legacy share, or
  "even"); `sector_growth` was renamed `gradual_sector_growth` (the knob, False for uniform sampling; True where the funded
  sectors expand over the rounds: a growth schedule in the runs until 2026-11-17, or sector admission, whose records made since
  hold `initial_sectors` and no such key).
- **Curve ids** (`plots.identity_name`, the `curve_id` column only, not experiment or directory names): the new knob adds
  `nogradualsectorgrowth` to every adaptive curve, and spin completion is named only when off (`noenrich`; owner, 2026-10-07).

Sector admission's other pieces (2026-10-13 to 15, branch `sector-admission`;
`docs/solved/2026-10-14_sector_admission_pilot.md`; the pool-based ones are listed as removed above):

| piece | responsibility |
|---|---|
| `--sector_admission_scorer support_residual_norm`, `--sector_admission_threshold`, `--initial_sectors` | from round 2 on, a sector not yet admitted joins the active set if its D_res against the previous round's ψ0 exceeds the threshold; admitted states stay; only admitted states get shots, which the allocation scorer still splits. File tokens `_sectors<seed>` and `_admitDres<threshold>`. A `--read_only` run accepts the scorer its sample was drawn with (also `two_state_energy_lowering`, file token `D2state`) |
| `ucsf_support_residuals` | r(d) = ⟨d\|H\|ψ0⟩ on the determinants it is given, from PyCI operators whose rows are the smaller of bag and determinants (bug ledger R-51), 4,096 rows per operator (`RESIDUAL_ROWS_PER_OPERATOR`, as `residual_outside_bag`, O-43; the same bits whatever the blocks: SciPy's own `csr_matvec`/`csc_matvec` accumulate in the one-operator order; review D9); the `residual_norm` and `en_config` allocation scorers use it (`psi0_referenced_angles` uses the same operator, `pyci_coupling_to_bag`) |
| `csf_span_screen.ucsf_diagonal_energies` | ⟨U\|H\|U⟩ per UCSF (`ucsf_diagonal_energies.npy` when given a cache entry; length-checked only, bug ledger O-27); computed for the states built at admission and kept in the rebuild cache, read by nothing since the D_2state score left (bug ledger O-42, finding 5; dropping it changes the rebuild files, so it stays: O-62) |

`--en_bandit_skip_unfunded` (`remember_only_the_good_times`) stops a zero-shot round from writing a 0 score into the
window. The scorers `product_space_en`, `string_novelty`, `diagonal` and the single `en_bandit` scorer are gone
(`8aa8a0a7`, `ce8462eb`, `0e80a8aa`) but still appear in `--adaptive_sampling_scorer`'s help text (`main.py`); passing them raises `ValueError`
(`main.py`).

`benchmark_parallelizations/utils_sample_reallocation_unoptimized.py` is the LEGACY pre-optimization version.

### 3.9 Spin completion — ACTIVE

`utilcsf.check_and_enrich_ucsf` (`utilcsf.py`): all C(k, n_up) same-M_s arrangements of a determinant's k open
shells, input first. `spin_complete_determinant_list` applies the same completion to a list with deduplication.
With `--enrich_between_rounds`, `adaptive_sample` appends missing partners of newly sampled determinants before
each round's solve. With `--enrich_samples`, `main.py` completes the final sampled or reloaded list. Spin completion
makes the space invariant under S²; selecting a singlet additionally requires spin targeting. UCJ receives no spin
completion by design (`sqdlab/PREFERENCES.md`†, "UCJ spin completion").

### 3.10 Diagonalization and spin diagnostics — ACTIVE

`main.py`: PyCI `fullci_wfn` + `sparse_op` (built into reserved room, `new_pyci_operator_without_growth_copies`, bug ledger O-69), `op.solve(n=1, tol=--eigensolver_tol or 1e-9)`;
occupations assumed `(NELEC//2, NELEC−NELEC//2)` (comment: "this is lo-key a bug", `main.py`).
`[SPIN]` is ⟨S²⟩ of the final state on its own determinants: `main.spin_expectation_of_pyci_state` (‖S₊ψ‖² over the determinants
one spin flip reaches, `orbital_rotation_utils.pyci_spin_square`; 2S+1 by PySCF's formula), linear in the subspace and printed for every
active space (review 2026-12-04 D4: the FCI-length embedding into PySCF `spin_square` it replaced took 31 s and 255 MB at (22e,16o) and
printed `[SPIN] skipped` above 2×10⁷ elements; the two agree to 1e-12, `test_review_fixes_dense_arrays_spin_line_and_caches.py`).
`main.compute_spin_expectation(sds, coeffs, ...)` is the same for occupation vectors. `--split_spins`: PySCF `selected_ci.kernel_fixed_space` over the
α×β product of sampled strings (`main.py`), with `SPLIT_SPIN_DAVIDSON_MAX_CYCLE = 1000` Davidson iterations and a `RuntimeError` if it
does not converge (PySCF's default of 100 stopped silently; bug ledger R-38, fixed on branch `sector-growth`); not used in reported results
(`docs/current_rough_draft.tex:1125-1132`). By default there is **no spin targeting**: the lowest root of the subspace is
returned whatever its spin (`docs/solved/2026-09-24_n2_stretched_wrong_spin_and_mp2.md`).

Singlet targeting (2026-10-15, branch `sector-admission`): `--enforce_spin_symmetry` with `main.TOTAL_SPIN = 0` makes every solve
(the adaptive rounds' through `make_pyci_diagonalizer(total_spin=0)`, the final one, the rotation re-solves) go through
`utils_sample_reallocation_optimized.ground_state(..., total_spin=0)` → `singlet_ground_state`: the lowest root of H + λŜ²
(`SPIN_PENALTY_HA` = 0.2 Ha since 2026-12-17, 1 Ha before, the same λ as the baselines' soft penalty `DEFAULT_SOFT_SINGLET_PENALTY`: on a set closed under Ŝ² the lowest singlet and its energy do not depend on λ, bug ledger O-2; dense below `DENSE_SPIN_SOLVE_MAX_DETS` = 200 determinants, else scipy ARPACK from the warm start plus a
fixed-seed random vector), reporting ⟨H⟩. `spin_squared_matrix` builds Ŝ² from the α/β bitstrings and refuses a set not closed
under Ŝ². Any failure raises `SpinTargetingError`, which stops the run. Needs `--enrich_samples` (final solve) and, for adaptive
runs, `--enrich_between_rounds`; refused with `--split_spins` and `en_bandit_block`. File token `_spinS0` (adaptive file names);
sweep knob `--enforce-spin-symmetry`, sqdlab knob `enforce_spin_symmetry`. Open: bug ledger O-22, O-24.

### 3.11 Post-sampling orbital rotation — ACTIVE

`orbital_rotation_utils.py`: `run_rotation_and_report` (shared by `main.py` and `standard_sqd.py`), `micro_casscf`,
`optimize_orbitals_for_sqd`, `get_generalized_fock`, `fixed_rdm_orbital_objective`, `extract_rdms_from_pyci`,
`rediag_in_rotated_frame`, `write_rotated_fcidump`, `pyci_spin_square`. Asserts the rotated energy does not exceed
the unrotated one. Flags `--rotate_orbitals`, `--rotation_gradient_method {fd,analytical}`, `--rotation_max_macro`.
With `--enforce_spin_symmetry` the re-solves return the lowest singlet (`total_spin`, branch `sector-admission`).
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
`rotation_stderr_format.py`: stdlib-only formatter/parser of the `[ROTATION]` stderr line. Not implemented for
`--split_spins` or MS2≠0 (`main.py`, `main.py`).

### 3.12 Baselines — ACTIVE

- UCJ-SQD: `standard_sqd.py` (ffsim `UCJOpSpinBalanced` from T1/T2, sampling, PyCI; `--reps`, `--ccsd_preparation`,
  `--allow_nonconverged_ccsd`, rotation flags). Sampled ffsim `STRING` bitstrings are the beta string followed by the alpha string;
  `ffsim_string_to_alpha_beta` splits them and `revert_and_interleave` writes the interleaved `--sample_only` files (until 2026-10-06 both
  read them as alpha then beta, bug ledger R-39, fixed on branch `sector-growth`). `--split_spins` solves with `lowest_root_in_product_of_strings`
  (R-38, R-52), the one split-spin solve of `main.py --split_spins`, `experiments/standard_skqd.py`, `random_cr_sqd.py` and
  `sqdlab/baseline_states.py` since 2026-11-26; without `--split_spins`, `lowest_root_in_the_span_of_determinants` (PyCI, the span of the
  sampled determinants). Both print `[SPIN] <S^2>=… soft_singlet_penalty=…` (the root's ⟨S²⟩ and the λ used) to stderr, which the UCJ
  driver records as `S2` and `soft_singlet_penalty`. `--soft_singlet_penalty λ` (bug ledger O-52) solves for the lowest root of
  H + λ(P S² P)², the published recipe's soft singlet constraint (Robledo-Moreno et al. 2025, Eq. 12), S² restricted to the solved space
  (the product of strings, or the sampled determinants), and reports its ⟨H⟩; other spins are penalized, not excluded (check `S2`). On by
  default since 2026-11-26 (owner): λ = `DEFAULT_SOFT_SINGLET_PENALTY` = 0.2; `none` or 0 gives the lowest root of any spin, the solve of
  every run before that day (their command lines need it to reproduce their rows). Both spaces share one penalized solve,
  `lowest_root_with_soft_singlet_penalty`: dense up to `DENSE_SOLVE_MAX_DIMENSION` = 400 determinants, else Davidson for the lowest eight
  roots, preconditioned exactly in S² inside each spatial configuration (P S² P is block-diagonal there) with the block's mean H
  diagonal, and an error when the lowest root does not converge. The any-spin product solve stays pyscf's eight-root
  `kernel_fixed_space`, with a dense solve when it does not converge on at most 400 determinants (O-49). The UCJ driver forwards
  `--soft-singlet-penalty` to every call when given. sqdlab has no knob for it: a UCJ run `sqdlab.sweep` launches takes the default
  λ under a name without the penalty, so studies read penalized UCJ-SQD runs as `dir` entries (`*_softsingletpenalty0.2`, the replays of
  `experiments/singlet_baselines_2026-11-26/`), with `[benchmark.ucj] include_legacy = true` unless a `source` names them (sqdlab counts
  a `dir` experiment as legacy). `--pool_alpha_and_beta_strings` (with `--split_spins` only, off unless given; 2026-11-25, `b6109c4d`, bug ledger
  O-47): one sorted set U of the sampled alpha and beta strings for both spins, the solve in U × U (the space of the published closed-shell recipe,
  whose soft singlet constraint is `--soft_singlet_penalty`) instead of A × B; `experiments/parameter_sweep_standard_sqd.py --pool-alpha-and-beta-strings true` forwards it and records the setting.
  Which recipe is the Fe2S2 UCJ baseline of the manuscript is open
  (`docs/unsolved/2026-10-02_ucj_support_and_preparation_report.md` §9: RHF-CCSD UCJ is orthogonal, ~1e-7, to the
  antiferromagnetic ground state; the current `input` + CASSCF curve should not be shown). `sqdlab/prepare_ucj.py` builds a CCSD bundle with the
  reference→input basis matrix C and the state is rotated back into the input basis before sampling
  (`docs/ucj_original_basis.md`†). Sweeps: `experiments/parameter_sweep_standard_sqd.py`. N2: the benchmark curve is UCJ-SQD with
  split spins on since 2026-10-20 (owner), from the experiment `studies/n2_important_reruns.toml` declares (run 2026-10-20, reps 1-3,
  5 replicates, the CCSD sidecars next to each FCIDUMP, no CCSD bundle); the legacy split-spins-off data stays as a variant.
  **Stored draws (owner, 2026-12-10).** `--sample_output F` stores the distinct sampled determinants (also in a full run, which then goes
  on to solve) with `F.identity.json` (FCIDUMP and CCSD hashes, reps, connectivity, shots, seed); `--sample_input F` reads them instead of
  building the circuit, and refuses a file whose identity differs or is missing. Always prefer reading: when an ancestor run with the same
  seed and settings up to the draw (it may differ in `--split_spins`, pooling, penalty, tolerance, rotation) stored its samples, read them,
  the circuit being the costly step. `experiments/parameter_sweep_standard_sqd.py --samples-dir D` does it per (molecule, shots, reps, seed):
  the first call writes, later calls read, and each record notes `sample_file` and `sample_source`. Rerun of the 14o, 10o and [2Fe-2S]
  baselines with stored samples: `experiments/ucj_sqd_with_stored_samples_2026-12-10/` (dimensions equal the stored runs'; the energies
  differ by at most the solver's changes since those runs, see its `verify_against_stored.py`). `standard_sqd.sample_determinants` reads a
  stored draw without the identity guard (bit p = orbital p, PyCI's convention). Tests: `test_suite/test_standard_sqd_sample_input.py`.
  **The stored UCJ-SQD draws exist:** 315 draws (5 seeds each) in `experiments/ucj_sqd_with_stored_samples_2026-12-10/run_1/samples/` for N2
  10o and 14o at 1.10, 1.50, 2.50 A and [2Fe-2S] (10e,10o); inventory, file format and readers in that folder's `README.md`. Read them before
  rerunning a circuit.
  **Determinant sets of the three methods (owner, 2026-12-10).** `experiments/determinant_set_comparison_2026-12-10/`: HCI (rebuilt), UCJ-SQD
  (stored draws: raw, A x B, U x U) and the SQuAD headline's `round_psi0` bags in one convention (`determinant_sets.py`), overlaps and the weight of
  the exact state each set represents (`compare_determinant_sets.py`, `summarize.py`; `sanity_checks.txt`). Test: `test_suite/test_determinant_set_comparison.py`.
- Random bitstrings with configuration recovery: `random_cr_sqd.py` (owner, 2026-11-18; `4fada148`). Uniform draws over the full Fock
  space, optionally plus the reference determinant; qiskit-addon-sqd's `recover_configurations` with the occupancies of the iteration
  before; the lowest root in the product of the distinct alpha and beta strings, solved with `standard_sqd.py`'s split-spin settings;
  one CSV row per iteration. Since 2026-11-25 (`b6109c4d`) the loop is `run_random_configuration_recovery` (main() parses the
  arguments and calls it), `pyproject.toml` pins `qiskit-addon-sqd==0.14.1` (`uv.lock` not updated), the recovery iterations are tested
  (`test_suite/test_random_cr_sqd.py`), and two options are off unless given: `--pool_alpha_and_beta_strings` (U × U, as UCJ-SQD's) and
  `--diagonalize_in_the_span_of_the_configurations_only` (each iteration solved in the span of its configurations by PyCI, no product of
  their strings). Since 2026-11-26 (bug ledger O-52, R-56): `--soft_singlet_penalty λ` in every solve, the product of strings and
  the span option alike (the shared solves above), on by default (λ = 0.2; `none` or 0 for any spin, as the runs of 2026-11-25; the
  recovery reads the occupancies of that root; `run_random_configuration_recovery` has the same default; a row has the
  `soft_singlet_penalty` column only when λ > 0), the seed column records the seed drawn when none is given, and appending to a CSV
  whose header is not the run's columns is refused (`append_rows`). The protocol's open choices: bug ledger O-44. The runs:
  `experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/` (any spin, 2026-11-25; the three arms under the
  penalty, 2026-11-26, in `soft_singlet_penalty_0.2/`), drawn through its `baseline_runs.csv`.
- HCI: `experiments/fe2s2_hci_seed_comparison.py` (HF vs antiferromagnetic Néel seeds, PyCI and PySCF);
  `sqdlab/baselines.py` caches HCI curves. `[benchmark.hci] eps` is one threshold list for every seed or a table of one list per seed
  (`baselines.seed_thresholds`; a single list keeps its cache identity; owner, 2026-10-27: the Fe2S2 grid of about ten points per seed
  around the headline dimension); `labelled_eps` names the labelled thresholds of the headline dimension figures, and `lines = false` draws
  HCI as markers only (seed: marker; no study uses it: the owner kept the line across the jumps of the converged dimension).
  `singlet = true` (2026-11-23; off by default and in every study, owner) also runs the grid with the singlet enforced
  (`experiments/fe2s2_hci_seed_comparison.grow_pyci_hci_singlet`: spin completion and the lowest root of H + S² at every iteration,
  as main.py's `--enforce_spin_symmetry`; its own cache identity) into `csv/hci_singlet.csv`, which only the figures read
  (`figures.figure_hci`: drawn dashed beside the any-spin curve); every comparison with HCI reads `csv/hci.csv`.
  `spin_completion_every_iteration = true` (2026-12-11, owner; off by default; the [2Fe-2S] grid study sets it, for the AF seed only through
  `spin_completion_every_iteration_seeds = ["af"]`, every seed of `seeds` by default) runs the grid with the determinant set
  spin completed after every `add_hci` and PyCI's lowest root of any spin (`grow_pyci_hci_spin_completed`: the selection sees the completed
  set; not the singlet solve) into `csv/hci_completed.csv`, drawn dash-dotted and purple (`figures_shared.COMPLETED_HCI_COLOR`) beside the others (`baselines.SPIN_KINDS`: `any`, `singlet`,
  `completed`, one cache identity each, the first two unchanged). On [2Fe-2S] its sets are 20-25 % smaller than completing the finished plain
  set at equal eps and 1.2-1.6x worse at equal dimension; on N2 10o the same (`experiments/determinant_set_comparison_2026-12-10/`).
  `[benchmark.figures] dimension_hci_legend_lower_left_others_upper_right = true` (2026-12-11, owner; [2Fe-2S]): the benchmark figures versus
  dimension, both variants, carry two legends, HCI nearest the lower left corner and every other curve nearest the upper right, at one size
  (`plots.legend_into_a_panel(corner_groups=...)`, each legend's centre in its corner's quarter); it replaces `caption_legends.dimension_columns`.

### 3.13 Sweep orchestration — ACTIVE

| file | responsibility |
|---|---|
| `experiments/parameter_sweep_naive_grid_search.py` | grid expansion (`generate_parameter_grid*`, `build_param_ranges_from_args`), subprocess execution of `main.py` (`run_single_experiment`), stdout/stderr parsers (`parse_energy_from_stdout`, `parse_sds_from_stdout`, `parse_spin_info_from_stderr`, `parse_theta_tiers_from_stderr`), resume/dedup (`config_to_key`, `load_completed_configs`, `filter_pending_configs`), `--from-samples` post-processing (`matchmaker`, `generate_param_grid_from_samples`) |
| `experiments/ref_scripts/` | the Trillium launcher of the [2Fe-2S] (22e,16o) sweep and its guard (`run_fe2s2_22e16o_b_eps2_sweep_trillium.sh`, `guard_rounds_against_wall_time_and_node_memory.py`); the launchers of the sweeps before 2026-10-06 (`warmup_*`, `*_sample_only_local.sh`, `*_pp.sh`)† were deleted on 2026-12-16 |
| `experiments/run_step3_postprocess.py`† | parallel `--from-samples` over replicate folders (deleted on 2026-12-16) |
| `sqdlab/sweep.py` + `studies/*_important_reruns.toml` | orchestrator: one `[[experiment]]` per results directory, deterministic seeds shared by every method of a replicate, `sweep_manifest.jsonl`. The N2 and Fe2S2 re-run recipes (2026-09-30): en-csf and MP2 angles × exact PT with and without amplitude access, MLE and Good-Turing deflated PT, per-state seeding on. Run 2026-10-03: R = 3, 9, 12 everywhere; Fe2S2 EN-CSF experiments 10 replicates (MP2 5); window W = 3 for the bandit scorers in separate EN-CSF experiments (the window is part of the experiment name); uniform sampling in the Fe2S2 main experiments; exact PT with amplitude access only in replicates 1-5 at R = 3 and 9 (`amp_access = [false]` since). Resume is per configuration (the driver reads every JSONL in a results directory), so a longer `rounds` list runs only the new rounds and the pp stage skips processed samples. Directory names (2026-10-04): `[study] name_knobs` (opt-in; both studies use senset, angles, window, enrich_between_rounds, enrich, split_spins, pp_rot) names an experiment by those knobs only and drops the systems list, e.g. `fe2s2_CASSCF_sen6-8-10+8-10_angles-en-csf_window1_noenrichrounds_enrich_nosplitspins`; the existing directories were moved, old to new in `<sweep_root>/RENAMED_2026-10-04.json`. Runs link by file basename, so moving a directory keeps resume and loading intact |

Other studies (2026-10-02 to 06): `studies/old_adhoc_and_neg/n2_14o_pilot.toml` (N2 14o, three CSF windows `0-9`, `2-11`, `2-13`, pair window `0-13`,
exact PT without amplitude access, `pp_rot = analytical_max20`; tracked), `studies/old_adhoc_and_neg/n2_14o_sector_growth.toml` (window 0-9, growth arms
against the no-growth baseline, one replicate, `cores = 6` because `--nparal 15` deadlocked the pair selection, bug ledger O-19;
completed, `dir` entries since 2026-10-07) and
`studies/old_adhoc_and_neg/{n2,fe2s2}_exploration_first_round.toml` (round-1 share at R = 3, 9, 12; completed, so their generated blocks became `dir`
entries on 2026-10-07, the recipes kept as comments) moved to `studies/old_adhoc_and_neg/` (`8da98096`, 2026-10-08). The 10-orbital sector-growth study
(`results/n2/sector_growth`) was deleted by the owner on 2026-10-06. Cache warm-up samples the experiment's smallest declared budget
(`sqdlab/sweep.py`, `3de808b8`; a fixed 1000 shots failed for windows with more states than that, bug ledger R-41).
Under sector admission (review 2026-12-04 D9) the warm-up is the seed stage: `sqdlab.sweep.seed_stage_warmups` plans, per combination of
the UCSF-key knobs and `initial_sectors` / `seed_reference_name` (the folder carries the seed's name, not its determinant, which rides
along; one name per determinant within a study), the cell's own sampling call (first value of every other knob,
`--nparal 1` as the runs) with the driver's `--build-the-ucsf-cache-entry-only` (`main.py --build_the_ucsf_cache_entry_only`), in
`_cache_warmup/<molecule>_seed_<tokens>`; warm-ups run one at a time under the cache lock, so concurrent runs no longer each rebuild the
seed (up to 6 × 3.4 GB at (22e,16o)). The key is `main.py`'s to compute, so a warm-up of a cached entry runs and stops within seconds.
The driver itself has no warm-up and needs none: the cache entry lock (§3.5) makes the first configuration build a shared entry and the
others wait for it and load it, whatever launched them; a resumed sweep whose warm-up record is complete but whose entry was deleted
since builds it once the same way (both gaps closed 2026-12-06). sqdlab's warm-ups stay: they order the work.

Studies since 2026-10-08 (tracked): `studies/old_adhoc_and_neg/n2_14o_window0-13_growth.toml` (window 0-13 with the CSF-span screen,
growth against no growth; the Trillium extension), `studies/old_adhoc_and_neg/fe2s2_22e16o_growth.toml` (sketch, on hold),
`studies/old_adhoc_and_neg/{n2_10o,fe2s2_10o}_sector_admission.toml` and `studies/old_adhoc_and_neg/n2_14o_window0-13_sector_admission.toml`
(sector admission, 2026-10-14 to 16), `studies/old_adhoc_and_neg/n2_14o_window0-13_psi0_referenced_angles.toml` and
`studies/old_adhoc_and_neg/n2_14o_window0-13_psi0_angles_spin_targeted.toml` (psi_0 angles, 2026-10-18 to 20), and
`studies/{n2_14o_window0-13,fe2s2_10o,n2_10o}_end_to_end.toml` (2026-10-21/22: sector selection × shot allocation × angle reference
under the current default, fresh sweep roots). The growth, admission and psi_0-angle studies moved to `studies/old_adhoc_and_neg/` on
2026-10-23 (owner: superseded by the end-to-end studies); their sweep roots and data did not move. Their pages are listed in
`docs/unsolved/README.md`.

Directory layout: `<experiment>/<group>/replicate_<N>/<method>/Results_<tag>_stretch/[pp_<label>/]` (`sqdlab/layout.py`
docstring). Sweep outputs under `experiments/N2_sweep/`, `experiments/Fe2S2_sweep/` are gitignored except for
force-added analysis scripts (`372902de`).

Rounds and shots per round decided during the run in the driver (2026-11-19; plan 3.5): `--rounds-policy` (one value per
call), `--rounds-policy-energy-lowering-threshold`, `--shots-per-round-policy`, `--shots-per-round-policy-fixed-shots` and
`--shots-per-round-policy-score-floor` are grid dimensions (`round_policy_ranges`, `ROUND_POLICY_PARAMS`); under the threshold policy a
config has `shots` and `adaptive_n_rounds` None and `main_command` passes neither (`ends_by_a_threshold`). `validate_config` applies
main.py's rules (`adaptive_round_policies.round_policy_option_errors`: a floor with the highest-scored rule is skipped as invalid; since
2026-11-26 also the scorers main.py refuses under the threshold policy). A call with the threshold policy refuses `--adaptive-sampling`
values other than `true` (it gave main.py `--shots None`; bug ledger R-55). `build_param_ranges_from_args` builds one grid for both
modes since 2026-11-26: a `--sample-only` call drops `enrich_samples`, `split_spins` and the rotation and adds `sample_only`, every key
in the order of before (checked against the committed builder on six calls).
`run_single_experiment` is now `main_command` (the main.py command of a config) plus `record_of_run` (the record from a call's return
code, stdout and stderr), which also parses main.py's `[ROUNDS]` line into `rounds_info` (rounds, shots, stop reason). Results files of
such a call are named by the shots tag (`shotsbmax1000-bmax100000`). `config_to_key` keys the five options, the default policies and absent
alike. The first runs, made by main.py directly, got their records from
`experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/first_runs_of_the_new_loop/records_for_sqdlab.py` (`record_of_run`
on the saved output, the command checked against `main_command`, links to the run files); one cell run through `sqdlab.sweep` reproduced the
direct runs byte for byte (`driver_check_2026-11-19/`).

### 3.14 Analysis and reporting

- `sqdlab/` (ACTIVE): `registry.py` (single source of truth for knobs/methods), `config.py`, `load.py`,
  `references.py` (FCI per FCIDUMP, frame identity by integrals; PyCI below `MATRIX_FREE_MIN_DETS = 1_000_000` determinants, PySCF
  matrix-free `direct_spin1` above, convergence checked, bug ledger R-42), `analysis.py`, `stats.py`, `benchmark.py`,
  `ablate.py`, `diagnose.py`, `rounds.py`, `power.py`, `figures.py`, `tables.py`, `parity.py`, `report.py`
  (`python -m sqdlab.report studies/<s>.toml`), `inventory.py`. Output (not tracked): `results/<s>/important_reruns/` (the re-runs, `studies/<s>_important_reruns.toml`), whose `unrotated/` subfolder is the `--energy before` view. A copy with the figure boxes in the captions (`fixed_conditions_in_caption`) is `results/<s>/important_reruns_fixed_conditions_in_caption/` (2026-10-27; made by `experiments/manuscript_datapoints_queue_2026-10-26/report_fixed_conditions_in_caption.py studies/<s>_important_reruns.toml` after the report, from its cache; `unrotated/` has none; with `--only figures_and_tables` it copies the main report's CSVs, `raw/`, README, notes and manifest, not its cache, and draws only the figures and tables).
  Speed (2026-11-24, owner: a figure change should not wait 7-14 minutes): `--only figures_and_tables` (`report.redraw`) draws the
  figures and tables and writes the README again from the CSVs of the last complete report, recomputing nothing (N2 grid: 40 s against
  437 s); it refuses when that report is incomplete (its README, written last, lists the CSVs: `report.CSV_LINE`), a listed CSV is
  missing, or one is older than a run record (the JSONL files of the runs and samples; `report.why_not_redrawn`). The analysis code and
  settings are that report's: a change to what a CSV holds needs the full report. The round diagnostics keep each history file's tables
  in `cache/round_tables/` under the content hashes of the file and its round_summary (`rounds.load`, `TABLES_CACHE_VERSION`), and match
  the files to runs by a lookup built once per folder (`rounds.Candidates`), not a scan (N2 grid: the rounds stage 217 s to 38 s; the
  full report 437 s to 249 s once the cache is warm). The rest is mostly the exact sign-flip tests of the decisions (`stats.sign_flip_p`,
  about 110 s on the N2 grid), left exact. `--families <family,...>` (2026-12-10, with `--only figures_and_tables`; also in the caption
  twin script) redraws only those figure families, in place (`report.redraw_families`; the names are the `@figure_family` functions,
  `figures.chosen_families` lists them on an unknown one): no folder is removed, the tables, README and `all_figures.tex` stay, and a
  figure whose file sits elsewhere under `figures/` (moved into `didnt_make_the_final_cut/`) is written there (`report.moved_where_they_sat`).
  24-63 s against 4-15 min for a full redraw, PNGs pixel-identical (`experiments/redraw_speed_and_figure_placement_2026-12-10/`); a renamed
  figure leaves its old file.

  **Manuscript figures and `didnt_make_the_final_cut/` (owner, 2026-12-09/10; restated 2026-12-15).** In every `_fixed_conditions_in_caption`
  folder, three family folders keep only the manuscript figures at their top level; every other figure of those families sits in the family's
  own `didnt_make_the_final_cut/` (png, pdf and tex together). These are the variants without text boxes, which the manuscript uses; the
  variants with text boxes are not sorted.

  | Folder | Top level (manuscript) | Inside `didnt_make_the_final_cut/` |
  |---|---|---|
  | `benchmark/` | `..._highest_scored_state_gets_b_exact_pt_admission_above_1e_3_ha_vs_dimension_no_inset_en_csf`, `..._vs_shots_en_csf` | every other benchmark figure (e.g. the with-inset one) |
  | `ablations/` | `..._expandingsectors_ablation_of_the_method_admission_above_1e_3_ha_vs_{dimension,shots}_en_csf` | `sampled_and_admitted`, `policies`, `with_baselines`, the N2 10o per-geometry views (`_1_10_`, `_1_50_`, `_2_50_`) |
  | `hyperparameter_tuning/` | `stopping_points_*` (eight per system), `scorers_*` | `error_against_shots_and_dimension_by_*`, `lowest_scored_policy_score_floor`, `one_hyperparameter_at_a_time_*` |

  A full report and a whole-variant redraw (`--only figures_and_tables` without `--families`) remove `figures/`, and with it these
  subfolders: that is how all three caption folders lost them on 2026-12-12 (about 23:36, the caption legend revision). After either,
  move the figures back by this table; `--families` keeps the placement on its own.

  `plots.fit_colliding_texts` draws only after a font change (every pass ends on the figure drawn as it stands;
  before 2026-12-10 it drew before every axis). Since 2026-11-22 each `results/<system>/` holds only the `output_dir` of every study in `studies/*.toml` and its `_fixed_conditions_in_caption` twin; every superseded, ad hoc or negative report is in `results/<system>/old_adhoc_and_neg/`, whose `README.md` lists each folder, where it came from and what supersedes it (the original runs' report `previous_data/` is there, with its study `studies/old_adhoc_and_neg/<s>.toml`).
  `sqdlab/legacy/` (`history.py` `CODE_CHANGES`, `windows.py`, `probes.py`) tags legacy data by code epoch and is
  declared temporary.
  Report conventions (`studies/*_important_reruns.toml`): the energy of a rotated run is `err_after`, and every rotated run also
  records `err_before` (the unrotated energy). QSENSE is reported after its rotation by default; `python -m sqdlab.report … --energy
  before` reports it before (`references.attach_errors(energy=…)`). UCJ-SQD is reported before rotation by default (`[benchmark.ucj]
  rotated = false`, `analysis.unrotated_rows`); `rotated = true` with a pinned `pp_rot` reports it after. The `pp_rot` ablation compares
  each rotated run's `err_before` with its `err_after` (`analysis.rotation_before_after`), so no separate unrotated pass is needed.
  `[benchmark.figures]` (`by_angles`, default true; `by_scorer`, default false; optional `filter`) splits the all-scorers benchmark
  figures per angle source and/or scorer family. `scorer` (method, `_noamp` for exact PT without amplitude access) is a legal column in
  analysis declarations, and every `filter.condition` must name a declared experiment.
  `[benchmark] exact_pt_amplitude_access` (`false` default: exact PT without amplitude access; `true`: with; `"both"`) selects the exact-PT
  variant of the headline, the all-scorers figures and the tables (`analysis.exact_pt_filter`, applied in `benchmark.headline_rows` and
  `analysis.main_subset`); the `amplitude_access` ablation and the `adaptive_scorers` comparison still compare both. An `[[ablation]]` or
  `[[comparison]]` with `by_angles = true` expands into one declaration per angle source the experiments declare (`config.contrast_specs`),
  named `<name>_<angle source>` and filtered by knobs, so no experiment name can go stale; `dimension = true` adds the error-against-dimension
  and dimension-against-shots views (not for `bars`). There is one runtime figure, the headline scorers' wall time against shots; the other
  runtime cuts are CSVs and tables only. The effects-by-shots figure was dropped (its CSV and table remain). A declaration with nothing to compare prints
  `no data for <name>`. `csf_completion_between_rounds` compares the main experiments (completion off) with the EN-CSF recipe
  experiment (completion on, EN-CSF angles only, so the `_mp2` ablation has no ON level by design; a separate experiment, since the knob is part of an experiment name). It is pinned to `window = [1]`; `csf_completion_between_rounds_window3` is the W = 3 counterpart, and `bandit_window` (Fe2S2 also `bandit_window_restricted_sets`, R = 9) compares W = 1 with W = 3. Panel rows of a declaration are ordered numerically for numeric knobs (`analysis.ablation_grid`). Since 2026-10-04: figure and table names carry the angle sources and bandit windows of their rows (`plots.tagged`, e.g. `ablation_x_en_csf_W1_vs_shots`), contrast figures end in `_vs_shots` or `_vs_dimension`, the headline figure is `error_vs_shots_headline`; uniform sampling is drawn in grey in the exact-PT and per-scorer dimension figures and as a reference curve in contrast panels with one angle source, set and rotation; R and W have per-scorer ablations (`rounds_<scorer>`, `window_<scorer>`) instead of comparisons; the rotation ablation is exact PT without amplitude access only. Line styles: R ascending is solid, dashed,
  dash-dot everywhere (bars: plain, `//`, `xx`), UCJ-SQD solid black, HCI dotted. UCJ legends annotate the reps that won at each budget; since 2026-10-07 they
  no longer state the CCSD angles or convergence status, which the figure `.tex` caption carries (`provenance`, from `load.ccsd_status`: the
  preparation-metadata flag, else the `<FCIDUMP>_run.log` beside the FCIDUMP, else "not recorded"). Axis labels, panel titles and legends are
  15% above the matplotlib defaults (`plots.FONT_SCALE`).
  Since 2026-10-25 (owner) every file a report writes starts with the study's system, `<molecule>_<orbitals>o<electrons>e` (`plots.file_prefix`:
  the first word of the study name, NORB and NELEC from the FCIDUMP headers, `seniority.active_space`; e.g. `n2_10o10e`, `n2_14o10e`,
  `fe2s2_10o10e`, `fe2s2_16o22e`), then the sector kind (`plots.name_prefix`, `analysis.sector_kinds`): `fixedsectors` (every sector of the
  set from round 1), `expandingsectors` (sector growth or admission) or `fixed_and_expandingsectors`; a figure by the adaptive curves it draws
  (uniform sampling alone: fixed; no QSENSE curve, e.g. UCJ reps or the seniority weights: no kind), every other file by the declared headline
  (`plots.report_prefix`). Panel titles carry the same kind after the system name (`plots.mark_sector_kinds`). Figures and tables are named when
  written (`figures.emit`, `tables.write`, `<prefix>_all_figures.tex`, `<prefix>_all_tables.tex`), `csv/*.csv` and the `.md` reports renamed by
  `report.prefix_files` once the analysis modules have read them back (so the modules and their tests keep the bare names); `README.md`, the
  fairness manifest and `raw/<experiment>.csv` keep theirs. Legends: the
  study's headline angle source (`plots.UNNAMED_ANGLES`, EN-CSF) is never named, the box states it (or "unless a legend entry names another
  source" in a figure that mixes sources); a curve names the states it could fund first (its admission experiment's label, or its seniority
  sectors when the headline spans several sets) and then `shot allocation scorer: ...`, the headline figures writing exact PT as `PT` with the
  box defining it (`plots.SHORT_SCORERS`); uniform shot allocation always names its sectors (`plots.uniform_label`; owner, 2026-11-10: "Uniform shot allocation over the states of Ω ∈ {…}
  (non-adaptive)", named for the allocation across states, not the draws within one; `method = "uniform"`, `uniform_sectors`, suffixes and keys
  keep their names). `[benchmark.qsense] senset` may
  list several seniority sets (one configuration each; the Fe2S2 important reruns: every sector and 6-8-10), told apart by colour
  (`plots.split_colors`; contrast panels whose factor is the set colour by set too) and by an $\Omega$-set column in the headline table. An
  admission headline at several round counts (N2 (10e,14o): R = 3 and 5, owner 2026-10-26) colours the round counts apart the same way, since
  its line style is the admission score.
  Since 2026-10-25 (owner: a one-panel figure looked tiny in the paper) the legend below a figure is no wider than the figure
  (`plots.legend_below`): when it would be, the reference curves (gid `plots.REFERENCE`: HCI; reference lines have no legend entry, see below)
  move to a small legend inside the first panel if it hides no data there (`plots.covers_data`), then the
  legend drops columns and breaks long entries at `;`/`,` (never inside `$...$`); the box at the top wraps to the figure width too. Under a
  one-panel figure the legend text is 20 % smaller (`plots.ONE_PANEL_LEGEND_FACTOR`, owner 2026-10-27; two-line entries are fine). A log x
  axis spanning less than a decade keeps matplotlib's minor-tick labels (`plots.loglog`).
  Since 2026-10-26 (owner: less cluttered legends and figures) a reference line (`plots.reference_line`: chemical accuracy, the dimension
  lines, the admission threshold, the number of UCSF states) has no legend entry: `figures.emit` names it on the line itself
  (`plots.name_reference_lines`, once the figure is drawn: at the end or side where the name covers the fewest data points, no other name and no
  other reference line; dimension lines are named `Hilbert space` and `$\Omega \in \{...\}$ sectors`). The HCI threshold labels go the same
  way, before the legends (`plots.place_point_labels`, 2026-10-27: a corner or side of the point covering the fewest markers, no other text,
  inside the panel). HCI is data and keeps its entry. A
  legend names only what tells its curves apart (`plots.shared_legend_parts`, at legend time): a part of an entry (cut at top-level `, `/`; `)
  goes to the box when every entry stating its kind states the same and no entry of the same family lacks it; the first part never moves,
  and nothing moves when two entries would read the same (`figures.shared_lines` formats them, e.g. `UCJ-SQD: reps = 3`). Since 2026-10-26
  (owner): the shot allocation scorer never moves (`plots.LEGEND_KEEPS`); replicate and seed counts always leave the legend
  (`plots.REPLICATE_KINDS`, kept only when they alone tell two entries apart) and are stated exactly, never as a range, in both the box and
  the caption (`figures.count_lines`, e.g. `Replicates: 3; 5 for “UCJ-SQD”`, curve names quoted; a count that changes with the budget as `3 (5 at 1e8)`,
  `plots.replicates_text`). The round-state and round-score figures state their seeds per budget and panel (`figures.seed_lines`, e.g.
  `Seeds: 10^8: 1 (N2 1.10 Å), 3 (N2 2.50 Å)`), passed to `emit(..., replicates=...)`; `Made.replicates` carries the lines to the `.tex`.
  `[study] fixed_conditions_in_caption = true` (off by default) puts the box's lines in each figure's `.tex` caption ("Held fixed: ...", math
  kept: `latex.escape_outside_math`) instead of on the figure; the counts are then in the caption once. Captions and table labels go through
  `latex.escape_outside_math` (2026-10-26): labels are written for matplotlib, so their `$...$` stays math (before, 262 figure captions printed
  `D$_\mathrm{res}$` literally); `latex.escape` stays strict, turns `>`/`<` into comparison signs (angle brackets only for `<S^2>`), and
  replaces curly quotes and en/em dashes, which the caption fonts lack.
  Text size (owner, 2026-10-26): `[benchmark.figures] font_scale` (default 1.15, today's look; the five report studies use 1.4) scales every
  text element at once: `plots.set_font_scale` (called by `figures.run`, reset after it) recomputes TITLE_SIZE, LEGEND_SIZE and
  REFERENCE_SIZE; `plots.grid` multiplies the sizes `notebooks/plot_style.apply_style` sets on every figure (axis and tick labels, legends
  without a size) by `font_scale / 1.15`; fixed sizes (the box's 7 pt, small annotations) go through `plots.text_size`. Legends and the box
  fit the figure width by measuring the rendered text, so larger text wraps.
  Means and spread (owner, 2026-11-23): no figure draws a replicate (no replicate points, shaded bands or per-seed lines). Each point is a
  mean over the replicates with one-SD error bars (`plots.error_bars`; `plots.curve` takes `ylow`/`yhigh`/`xerr`/`yerr`, which
  `plots.uncertainty` reads from a summary). An error is averaged by `stats.figure_error_mean`, which follows the one switch
  `stats.FIGURE_ERROR_MEAN`: `'geometric'` (the owner's choice: the bars a factor exp(SD of the logs)) or `'arithmetic'` (bars +/- SD).
  `analysis.summarize` adds its `error_mean`/`error_low`/`error_high` beside the geometric columns the tables keep. Shots and dimensions
  are arithmetic means. The `[benchmark.figures] drop_replicate_points` key is gone.
  Figures with too many panels (owner, 2026-10-26) are split along a natural factor: `figures.sector_rounds` draws one figure per
  experiment (a column per system, a row per allocation scorer and separating knob); the three state figures one per EN-CSF angle reference when the panels hold
  several (`figures.angle_reference_parts`, via `round_runs.csv`; Fe2S2 (10e,10o): R = 5 6 + 6 panels, R = 3 9 + 8); ablations and
  comparisons one per system when systems x blocks exceed `figures.MAX_PANELS` (6); each split figure's file name carries the factor
  (`_angleref_<reference>`, `_<system>`, or the experiment's `figures.experiment_tokens`: its name without the start every experiment of the
  report shares, since full names exceed the 255-character file name limit). The 3 x 3 round-score grids stay. Geometric means over seeds
  (`figures.geometric`) never drop a value: a point with a seed at or below zero has no mean (a gap in the line), those seeds are triangles
  on the bottom axis (`figures.nonpositive_marks`), and the caption counts such points per panel (`figures.gap_text`).
  Since 2026-10-26 (owner: no CSV that another one holds, nothing nobody reads) a report writes about 22 CSVs (N2 (10e,14o): 58 MB to 5 MB).
  Gone: `figures_index` (the README lists the figures), `load_issues` (now in `diagnostics.md`), `round_issues` and `round_state_issues` (now in
  `round_diagnostics.md`, when there are any), `lognormality` (its result is in `diagnostics.md`), `spin` (per run in `raw/`), `state_allocation`,
  `ablation_pairs`, `hci_best` (the manifest keeps it), `hci_matched_dimension` (now the table `tables/<prefix>_hci_matched_dimension.tex`, headline
  curves; `dimension_comparison.compare` gives every curve), `sector_shots_summary` (computed by its figure, `rounds.sector_share_summary`).
  Merged: the benchmark curves are rows of `cells.csv` marked `headline`/`uniform`/`variant`/`fixed_sectors`/`flat_draws_within_each_state` (`benchmark.role_curves`; `benchmark.mark` refuses a
  curve point that pools cells), the UCJ-SQD rows one `ucj_variants.csv` over every frame marked `declared_frame`/`headline_best`/`best_by_source`
  (`benchmark.ucj_role`), and the replicate points one `replicates.csv` (no figure draws them since 2026-11-23; column `curves`: uniform, variant, fixed_sectors, flat_draws_within_each_state, ucj;
  `benchmark.role_points`).
  `[benchmark.fixed_sectors]` (owner, 2026-10-26; off unless declared; the keys of `[benchmark.qsense]`) names an experiment that funds every
  sector of its seniority set from round 1 with adaptive shot allocation (the end-to-end studies: `spin_all_states_from_round1`, exact PT,
  R = 3); `benchmark.fixed_sector_rows` checks it like the headline and refuses an experiment that grows or admits sectors, and the two headline
  figures draw it as one more scorer curve (its experiment's label, solid: no admission). Those two figures then hold a fixed and an expanding
  set of sectors, so their files are named `<system>_fixed_and_expandingsectors_error_vs_{shots,dimension}_headline`.
  `[benchmark.flat_draws_within_each_state]` (owner, 2026-11-10; off unless declared; the keys of `[benchmark.qsense]`) names the headline's
  experiment run with flat draws within each state (`main.py --flat_sampling_within_each_state`: each state's shots drawn with probability 1/n
  over the determinants it lists instead of |c|^2; the end-to-end studies: `spin_admission_Dres_1e-6_psi0_angles_flat_draws_within_each_state` at the
  headline's rounds); `benchmark.flat_draw_rows` checks it like the headline and refuses runs that drew |c|^2, and the two headline figures draw it
  beside the headline (its experiment's label, which names the draws; the box defines both draw laws, `plots.DRAW_LAW_NOTE`). The uniform curve keeps the
  headline's |c|^2 draws (`benchmark.uniform_rows` holds the knob at the headline's value).
  `[benchmark] headline_caption_note` (2026-11-10; a string, off unless declared) ends both headline captions, for what the curves cannot show
  (Fe2S2: why the uniform curve is flat, bug ledger O-36).
  The two headline figures give every curve its own colour and marker (owner, 2026-10-26; `plots.HEADLINE_STYLES`,
  `figures.headline_curve_styles`): the headline electric blue (a further round count navy), the fixed-sector curve purple, the flat-draw
  headline green (a further round count dark green), uniform shot allocation red, UCJ-SQD black, HCI pink (HF seed) and grey (AF seed); a headline coloured by seniority set keeps those colours. Every other figure keeps the scorer colours.
  The round tables (`round_metrics`, `sector_shots`, `round_run_links`, `round_score_statistics`, `round_score_histogram`) carry a run id only;
  `round_runs.csv` holds each run's history file and settings, and `store.read_rounds` joins them; `round_score_histogram` keeps only the
  headline experiment's runs, the ones its figure draws.
  The wrong-spin heatmap reads `csv/spin_fractions.csv` (`diagnose.spin_fractions`); the theta-tier and state-allocation figures are gone
  (the state-allocation CSV went too on 2026-10-26). The tables `top_configurations`, `theta_tiers` and `runtime_by_rotation` and their CSVs were removed
  2026-10-03 (the theta-tier counts stay in the raw run CSVs). The seniority-weight caption is built from `dmrg.describe`.
  Since 2026-10-24 (owner: more figures, not more panels) every diagnostics family writes one figure per system, named
  `diagnostics/<family>_<system slug>` (`spin_1_10`, `sector_shots_round_rounds3_2_50`). `rounds.py` also writes
  `round_score_statistics.csv` (per run and round: count, exact zeros, mean, standard deviation, quartiles of the allocation score, D_res and
  D_2state) and `round_score_histogram.csv` (quarter-decade bins of log10 of the same three), drawn for the headline experiment at every R
  as `diagnostics/round_scores_rounds<R>` (mean solid, median dashed; the standard deviation is CSV only) and
  `diagnostics/round_score_distribution_rounds<R>`: one figure per R, a row per system and a column per score.
  The error against funded states draws the number of UCSF states of the system as a vertical dotted line.
  `[diagnostics] subspace_state_analyses = true` (off by default) runs `round_states.py` on the exported subspace ground states:
  fidelity with the FCI ground state of psi_0 of every round and of the final state before and after the rotation
  (`round_state_fidelity.csv`, with the captured FCI weight), and the first-order expected subspace energy of every round from round 2
  (`expected_subspace_energy.csv`; kernel `subspace_states.py`; the sampled UCSF states are rebuilt from the run's CSF/UCSF and
  psi_0-rebuild caches by `ucsf_states.py`, which refuses any cache miss), drawn as `diagnostics/infidelity_by_round_rounds<R>`,
  `expected_energy_by_round_rounds<R>` and `infidelity_vs_expected_energy_rounds<R>` (owner, 2026-10-24: one figure per R, a panel per
  system on one scale; the final state after the rotation as stars). PyCI determinants go into PySCF's CI layout
  without a sign change (checked by energy on every state; the exported rotation U maps rotated-orbital vectors back with
  `ffsim.apply_orbital_rotation(v, U)`). Results are cached per state file in `<report output>/cache/subspace_states`.
  `subspace_state_roots` names sweep roots of reruns with the export; a rerun's states stand for a record's run only when its
  `round_history` file is byte-identical.
  `[diagnostics] baseline_state_analyses = true` (off by default, owner 2026-10-27) runs `baseline_states.py`, which puts the baselines into
  `infidelity_by_round` and `expected_energy_by_round`: the UCJ circuit state (a line), the UCJ-SQD final state of every replicate of the UCJ
  curves the benchmark figures draw (squares around R + 0.5) and, per shot budget, the converged HCI state of the `[benchmark.hci]` grid
  nearest in size to the round-R subspace (diamonds around R + 0.8) (`baseline_state_fidelity.csv`, with <S^2>). No baseline run saved a
  state, so each is rebuilt: the UCJ state and the UCJ-SQD draws, subspace and solve as `standard_sqd.py` does them from the run's seed and
  CCSD amplitudes (it must give the recorded drawn and subspace dimensions), the HCI state by rerunning
  `experiments/fe2s2_hci_seed_comparison.grow_pyci_hci` at the threshold (it must give `hci.csv`'s dimension and energy). Cached in the
  same folder. The split-spin UCJ-SQD solve takes the lowest root of any spin, so a UCJ-SQD state can be of another spin (F = 0).
  `[diagnostics] preparation_state_analyses = true` (off by default, owner 2026-10-27) runs `preparation_states.py`: for every round of
  every matched run, from the round's shots and from every shot through it, the preparation fidelity F_prep = sum_j w_j |<Psi_FCI|phi_j>|^2
  and the distribution fidelity F_dist of the raw preparation distribution q (before spin completion), over the UCSF states the round
  funded (`preparation_state_fidelity.csv`, with the psi_0 fidelity before and after the round from `round_state_fidelity.csv`; kernel
  `subspace_states.ucsf_vector` / `preparation_quality`); `infidelity_by_round` draws 1 - F_prep of each round's shots as a dashed
  line per budget and of the whole run's shots as open pentagons at R + 0.25, for the runs it draws psi_0 of (owner, 2026-10-27: one
  figure, no separate families). The three per-round state families (`infidelity_by_round`, `expected_energy_by_round`,
  `infidelity_vs_expected_energy`) draw only the headline's shot allocation scorer and angle reference (`figures.headline_arms`) and
  are one figure per R and sector admission scorer and threshold (`figures.state_figure_parts`; owner, 2026-10-27: too many panels,
  uniform allocation gives nearly the same states, no fixed-reference angles), with no box and no title above the panels (2026-10-28):
  `emit(box=False)` puts the box's lines and the experiment (`figures.one_experiment_notes`) in the caption. `tables.final_state_table`
  (`final_state_fidelity.tex`) gives the final 1 - F of each state of that figure at R for the headline experiment. Shots come from `round_history`; the states
  from `ucsf_states.RunStates.round_preparations`, which keeps each state as the round sampled it and lists a state it cannot rebuild
  (a psi_0-referenced state of a run without an export, a cache miss) with the reason, so its shots are counted missing and no F is
  reported for that scope; runs without an export are covered where no psi_0 is needed (fixed-reference angles, round 1). A recorded path
  of a removed worktree is read at its place in this checkout (`ucsf_states.run_arguments`; the caches are keyed by contents). The UCSF
  amplitudes are interleaved-phase and get the per-determinant sign in `ucsf_vector`; every exported run checks it against the capture
  fractions it recorded. Coverage and cost are appended to `round_diagnostics.md`; cached in `<report output>/cache/preparation_states`.
  Runs whose states were built at admission (main.py since afa5079b) are rebuilt too (2026-11-23, bug ledger O-41): the seed states from
  the UCSF cache entry keyed by the seed seniorities, every admitted state through a `SectorStatesAtAdmission` that grows its pair
  selection from the sectors' open-shell patterns (`RunStates.grow_pair_selection`) and reads the build's angles from the rebuild cache.
- `sqdlab/error_bound.py` (kernel, no I/O) and `sqdlab/error_bound_runs.py` (per run, read-out; 2026-11-23, plan
  `docs/solved/plan_2026-11-23_error_bound_delta_gamma.md`): the bound on a run's error at probability 1 - gamma. Per run: the states
  rebuilt and checked by drawing the run's draws again (per-state seeding: every state's recorded `seen_count` must come out), the
  miss probability of every configuration of the admitted sectors, second-order costs from the FCI vector (arm A) and from the run's final
  psi_0 (arm B), E_adm exactly (two matrix-free Davidson solves, a spin penalty for S = 0) and by the certificate, and the union and
  Bernstein quantile bounds. A command line of its own (`python -m sqdlab.error_bound_runs`, output to a folder given) for the plan's
  read-out. In a report with `[rounds_decided_during_the_run] error_bound_lines = true` (off by default; on in the five new-loop studies),
  `rounds_decided_during_the_run.run` writes `csv/error_bound_runs.csv` (`error_bound_runs.report_bounds`: each run's own estimate only,
  no exact admission, cached per run in `cache/error_bound/runs/<key>.json`), and the epsilon_2 figures draw the bound's lines from it.
- Notebooks: `notebooks/but_why.ipynb` (with `but_why_appendix.ipynb`, `but_why_lib.py`, `but_why_views.py`),
  `notebooks/on_picking_a_good_reference_state_v2.ipynb` (the procedure of `sqdlab/dmrg.py`), `notebooks/plot_style.py`
  (imported by `sqdlab/plots.py`) and four early notebooks by Alexey Uvarov. The older notebooks, their helpers
  (`plot_fe2s2.py`, `plot_n2.py`, `plot_adaptive.py`, `sweep_loading.py`, `fitting_models.py`, `adaptive_sampling_lib.py`,
  `latex_formating_utils.py`, `utils_comparing_prob_dist.py`, `fe2s2_generate_tables_manuscript.py`)† and
  `experiments/analyze_param_sweep_results.py`† were deleted on 2026-12-16.

- Rounds and shots per round decided during the run (2026-11-19, uncommitted; plan 3.5). Knobs `rounds_policy`,
  `rounds_policy_energy_lowering_threshold`, `shots_per_round_policy`, `shots_per_round_policy_fixed_shots`,
  `shots_per_round_policy_score_floor` (registry; the default policies read as None and cannot be declared); `shots` and `rounds` do not
  apply to a run that ends by a threshold (`registry.ends_by_a_threshold`). Method `residual_norm_not_squared` (file token `rootresnorm`,
  `METHOD_OF_SCORER_FILE_TOKEN`); `layout.ROUND_FILE` reads `_shots<bmin|bmax|btop><b>[f<floor>]`, `_roundsdE<eps1>` and `_admitrootDres`.
  Outcome columns `shots_used`, `rounds_used`, `stop_reason` (`load._rounds_outcomes`: the record's `rounds_info`, else N and R). Such a
  run has no N: `analysis.place_runs_that_end_by_a_threshold` (called once by the report after loading, and by `prepare`) puts its cell at
  the mean `shots_used` of its replicates, so every table and figure finds it on the shot axis, and it counts as adaptive where a row
  with R does. The round diagnostics that compare by R (`store.read_rounds`) leave such runs out; `rounds.match_file` skips knobs that do
  not apply to a file's run. `[rounds_decided_during_the_run]` (`[[...figure]]` with `name`, `title`, `experiments`;
  `sqdlab/rounds_decided_during_the_run.py`, `figures.rounds_decided_during_the_run`, `tables.rounds_decided_during_the_run_tables`): per
  figure group, error after the rotation against the shots used and against the dimension (a curve per experiment and scorer through its
  levels of b or epsilon_1, labelled; replicates at their own shots; the declared headline at fixed N as the reference curve; HCI), the
  lowering of E0 per round (epsilon_1 lines), the shots per round, and each round's error against the shots so far; one table of
  replicates, rounds and shots used, sectors admitted, determinants, errors (mHa) and stop reasons. Studies:
  `studies/{n2_10o,fe2s2_10o,n2_14o_window0-13}_rounds_and_shots_decided_during_the_run.toml` (reports in
  `results/{n2,fe2s2,n2_14o}/rounds_and_shots_decided_during_the_run/`).
- The decisions of the factorial grid (2026-11-20/21, uncommitted; plan
  `docs/solved/plan_2026-11-20_analysis_of_the_factorial_grid_of_the_new_loop.md`). Declared in
  `studies/{n2,fe2s2}_10o_rounds_and_shots_decided_during_the_run_grid.toml`: `[[rounds_decided_during_the_run.factor]]` (run column,
  levels, reference, `rank_by_least_work`; the score floor by level with its `values` per scorer), `.design` (an experiment and the factors
  it varies), decisions of kind `factor` (`split_by`) and `policy` (two designs that share no b, `each_level_of`); a paired arm decision of
  the first runs may ask `same_samples`. `sqdlab/rounds_decided_during_the_run.py`, called by the report after the benchmark (`run`):
  `factorial_runs` / `with_criteria` (the criteria, CRITERIA: error over the stored headline's at the same shots or dimension, over HCI's
  from each seed the study has, and the raw outcomes), `factor_effects` / `policy_effects` / `arm_effects` (paired by seed: per seed the
  mean log ratio over the matched combinations, Student t over the seeds, exact sign-flip p with its floor, BH within a decision),
  `verdict`, `picks` / `policy_picks` (the owner's rule), `same_sampled_determinants` (D2, from the files), `configurations` /
  `target_configurations` / `serving_every_system` (D8), `fronts` / `front_verdicts` (D9), `variance_shares`, `two_settings`,
  `rounds_and_endings`. CSVs: `factorial_runs`, `factorial_decision_effects`, `arm_decision_effects`, `arm_decision_same_samples`; the
  rest is computed from `factorial_runs` by the figure and table functions `rounds_decided_during_the_run_{factor_decisions,
  policy_decisions, configurations, supporting_measures}` (figures) and `..._{factor,policy,arm,configuration,supporting}_tables`.
  Joined run folders (2026-11-28): a design's `joined_experiments` are further experiments whose runs belong to the design (same factors; N2 14o
  has one run folder per scorer); `designs()` adds `joined_conditions`, which `factorial_runs` and the configurations figures read. A factor may
  declare one level (run at one level so far). The 14o study (`studies/n2_14o_window0-13_rounds_and_shots_decided_during_the_run.toml`) holds both
  its old-format `arms` and a grid-format design, so its report has the `benchmark/`, `ablations/` and `hyperparameter_tuning/` folders.
  Extension levels (2026-11-24): a factor's `extension_levels` and a design's `extension_experiments` (levels only some runs have: exact PT
  under the highest-scored policy at epsilon_1 = 1e-1..1e-3 Ha and sqrt(D_res) > 1e-2, 3.2e-3 Ha, seed 1) stay out of `factorial_runs`;
  `factorial_runs(extension=True)` writes `factorial_extension_runs`, `factor_effects(extension=...)` writes
  `factorial_extension_decision_effects` (the pairs that hold an extension run, for a factor with extension levels;
  `tables.rounds_decided_during_the_run_factor_extension_tables`), and only the configurations figures draw them: hollow while the
  extension's (system, seed) pairs differ from the grid's, drawn like the grid once they match (owner, 2026-11-25); every point with
  several seeds carries one-SD bars on both axes (`figures.configuration_spreads`, grid and extension pooled per configuration). Since
  2026-11-25 the extension holds seven seeds, both drawn scorers, and epsilon_1 = 1e-12 Ha as a fourth extension level (runs that go
  on until a round adds no determinant; a run may end with `no_score_left`). Benchmark curves (2026-11-25, `sqdlab/benchmark_curves.py`):
  `[rounds_decided_during_the_run.benchmark_curves]` maps a baseline (`ucj_sqd`, `random_cr`,
  `random_cr_pooled_alpha_and_beta_strings`) to its source, either `"ucj_variants"` (the report's own UCJ-SQD curve) or a table of
  baseline runs (`experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/baseline_runs.csv`, columns
  `BASELINE_RUNS_COLUMNS`; random-CR is read at its last recovery iteration); `benchmark_curves_drawn` lists the ones the configurations
  figures draw (the rest stay in the CSVs). CSVs: `benchmark_curves` (the curves' points), `factorial_benchmark_ratios` (per run, the
  error over each baseline's at the same dimension and at the same shots, log-log interpolation) and, with `every_setting_table = true`,
  `factorial_every_setting` (one row per system, scorer, epsilon_2, b, epsilon_1, grid and extension together: seeds at chemical
  accuracy, errors after and before rotation, dimension, shots, rounds, ratios to every reference;
  `tables.rounds_decided_during_the_run_every_setting_table`). `configurations_figures = "one_figure_per_system"` writes one
  configurations figure per system (N2: one per geometry). On the shots axis the frame keeps the range of the QSENSE, stored-headline
  and UCJ-SQD points, and random-CR is labelled where it leaves it (`figures.keep_the_frame`, `label_where_it_leaves`).
  `benchmark_curves_smallest_shots` (baseline → shots) cuts a curve's low end in the figures and the ratios (the UCJ-SQD curves start
  at 1e3 shots; owner, 2026-11-25). Baselines ending `_pooled_alpha_and_beta_strings` are diagonalized in U × U (the pooled alpha and
  beta strings, bug ledger O-47); a UCJ row carries `pool_alpha_and_beta_strings` (`columns.UCJ_COLUMNS`, absent = off), and pooled
  and A × B rows never share a curve (`benchmark.UCJ_VARIANT`, `benchmark.ucj_curve_name`). Since 2026-11-26 every baseline run of the
  table is solved under the soft singlet penalty (λ = 0.2, columns `soft_singlet_penalty` and `S2`; `build_baseline_runs_table.py`
  refuses another λ), a UCJ row keys its λ like the pooling (`benchmark.UCJ_SOLVE_SETTINGS`), and a curve point carries
  `soft_singlet_penalty`, `S2_max` and `spin_contaminated_seeds` (seeds with ⟨S²⟩ > `SPIN_CONTAMINATION_THRESHOLD` = 0.1;
  `benchmark_curves.spin_of_the_point`). The box of fixed conditions gains one line per λ of the drawn baselines: the penalty, the
  largest ⟨S²⟩ and the spin-contaminated seed-points (`figures_configurations.baseline_spin_lines`; the benchmark figures' UCJ-SQD
  line, `figures_benchmark.ucj_spin_lines`). HCI stays any spin (owner, 2026-11-26). Setting diagnostics (2026-11-25,
  `sqdlab/setting_diagnostics.py`): `[[rounds_decided_during_the_run.setting_diagnostics]]` (`name`, `title`, `design`, `held`: one
  level per factor of the design, `remaining_exact_weight`, `remaining_exact_weight_per_round = "points" | "heat_map"`,
  `figures_ranked_by_exact_weight`: false leaves out the per-state figures ranked by exact weight, the CSVs unchanged; the N2 and
  [2Fe-2S] grids set it false, owner 2026-12-10: "never used them") selects the
  runs of one setting and writes `setting_diagnostics_{states, states_by_round, runs, score_histogram}` (per run and UCSF state, and
  per round: shots, determinants seen, the FCI ground state's weight on the state's determinants and the part of it outside the
  diagonalized space; the per-run checks) and the figures of `figures/diagnostics/`
  (the error against the UCSF states funded also draws HCI, one point per threshold, against the UCSF states of its variational space,
  rebuilt once and cached in `cache/baseline_ucsf_states/`, owner 2026-12-10; UCJ-SQD was tried and dropped as "misleading")
  (`figures.rounds_decided_during_the_run_setting_diagnostics`: shots per state, remaining exact weight per state at the end and
  after every round, round scores and their distribution, error against funded states, sector shots and new determinants per
  round), means over the setting's seeds. A study without these keys gives the report it gave before. Seed
  averages (`means_over_seeds`, `figure_point`, owner 2026-11-23): errors by the figure mean (`stats.FIGURE_ERROR_MEAN`), shots and
  dimensions arithmetic, each with its one-SD error bar. `[[rounds_decided_during_the_run.surface]]`
  (`name`, `title`, `design`, `held`: one level for each factor of the design other than b, epsilon_1 and epsilon_2) → `surface_cells` (the
  error after rotation, the figure mean over the seeds, at each b, epsilon_1, epsilon_2) → `figures.rounds_decided_during_the_run_surfaces`
  (heat maps of b × epsilon_2 per epsilon_1; owner, 2026-11-23: heat maps, no 3-D). A decision between epsilon_1 levels draws
  sqrt(epsilon_1), the error that epsilon = delta² promises (`figures.promised_errors`, dashed; a heuristic, owner 2026-11-23). A decision
  between epsilon_2 levels draws the bound's lines instead (`figures.bound_lines`, `admission_line`, `bound_text`): the admission
  term per level (the geometric mean of the runs' certificates, `error_bound_runs.figure_admission_term`) and each curve's bound
  E_adm + Q_{1-gamma} at gamma = `error_bound_runs.FIGURE_GAMMA` (0.35), dashed with open markers. A study
  with a `[rounds_decided_during_the_run]` section draws no benchmark or diagnostics figure (`is_a_study_of_these_runs`): they hold only
  the stored references, which its own figures draw. `allocation_scorers_drawn` (2026-11-23, owner: the square of the residual norm
  goes, exact PT allocates; on in the five new-loop studies, `["en_noamp", "residual_norm_not_squared_noamp"]`): every figure keeps only
  the runs of these scorers (`drawn`, `figure_factors`; a first-run decision drops the levels whose arms are all left out) and says so in
  its caption (`scorers_not_drawn_text`); the tables and CSVs keep every scorer. A factor's `square_root_unit` writes the level's
  square root beside it (epsilon_2: `10^{-7}` Ha² (`3.2 × 10^{-4}` Ha)). The configurations figure
  (`configurations_vs_{shots,dimension}`, until 2026-11-23 `configurations_and_front_vs_...`) draws no front line (owner, 2026-11-23);
  D9's front stays in its table. Since 2026-11-24 (owner) it has a row per system and a column per epsilon_2 level, labels the epsilon_1
  levels along one line per panel (the one whose points lie farthest apart), draws its points above the reference curves and leaves out
  the runs with a score floor (in the grids, every run of the lowest-scored policy). The first-run studies (10 and 14 orbitals) draw
  the same figure from their arms of the highest-scored policy (`figures.rounds_decided_during_the_run_arm_configurations`; one-SD bars on
  both axes where a point has several seeds, the seeds per arm in the box; not D1, which admits by the square root of D_res at the same threshold), both
  through `figures.configuration_figures`. The two shot allocation scorers the figures draw are also compared seed by seed
  (owner, 2026-11-24: the scorer bars' error bars are each scorer's spread over seeds the two share): `scorer_ratio_bars_<design>`
  (`figures.rounds_decided_during_the_run_scorer_ratios`), bars from 1 of the paired ratio A / B (residual norm not squared / exact PT;
  `paired_effect_of_levels` over the seeds of each configuration, 95 % Student t interval), a row per quantity (`figures.RATIO_QUANTITIES`:
  error, error over the headline's at the same shots and dimension, shots, dimension); the grid a group per b in a block per sqrt(epsilon_2)
  and a bar per epsilon_1 (the design without a score floor); the first runs a bar per system and pooled, from `arm_decision_effects.csv`
  (`scorer_ratios_of_the_arms`; at 14 orbitals the residual-norm scorer ran at one setting). Every figure of a ratio carries a subtitle
  naming its numerator and denominator (`plots.subtitle`; owner, 2026-11-24): the scorer ratio figures and the two-settings heat maps
  (`figures.RATIO_DENOMINATORS`). The per-round trajectories (`[[rounds_decided_during_the_run.trajectory]]`) are drawn against the shots drawn so
  far and, since 2026-11-24 (owner), against the diagonalized dimension after each round (`error_by_round_vs_dimension_mean_over_seeds_<group>`:
  round_metrics' `cumulative_unique_dets`, the determinants the round's solve diagonalized, spin partners included; at the last round it
  equals the run's `dim` in all 9,072 N2 grid runs), with HCI and the Hilbert-space line on that axis. `error_by_round_smallest_and_largest_b_<group>`
  (`figures.rounds_decided_during_the_run_smallest_and_largest_b`, owner 2026-11-24): the same per-round points at the group's smallest
  and largest b only, a row against the shots and a row against the dimension, colour the allocation scorer, line style b, with horizontal
  lines at the runs' epsilon_1 and sqrt(epsilon_2) in Ha (`figures.threshold_lines`; thresholds for scale, not errors). At 14 orbitals the
  residual-norm scorer ran at b = 10^4 only, so that figure holds exact PT alone. Beside each curve's final marker, how its seeds stopped and how many
  (`figures.stop_text`, owner 2026-11-24): epsilon_1 (`energy_lowering_below_threshold`), epsilon_2 (`no_score_left` in a run without a
  score floor: every admitted state's determinants drawn and no sector above sqrt(epsilon_2)), floor (`no_score_left` with a floor). The
  per-round figures of every b (`error_by_round_vs_*_mean_over_seeds_<group>`) carry the same labels (`figures.stop_label`), but only on the
  curves that did not all stop the way most curves did (`figures.common_stop`); the legend names that way. Their eight ends bunch on the
  dimension axis, where eight labels overlapped. A paired arm decision whose levels are different runs is drawn as bars (2026-11-24, owner), one bar per
  series at each level, on the log scale of every panel (owner, 2026-11-24: "why not keep log scale"; a linear axis had pushed the
  chemical-accuracy line off the panel and the admission term onto zero): each bar starts at the panel's bottom, a decade at least a
  quarter decade below everything the panel draws (`figures.bars_from_the_bottom`), so its top is the value; the Hilbert-space line is
  back on the dimension panel and the admission term's dashes sit inside the ε2 bars, named on a white ground. One run stopped at
  different rounds (epsilon_1) keeps its line. The grids' factor decisions of different runs (the shot allocation scorer, epsilon_2, the
  score floor) are also drawn as bars (owner, 2026-11-24: "I need to compare two options ... bar plots are the way to go"):
  `factor_bars_<decision>_<design>` (`figures.rounds_decided_during_the_run_factor_bars`), a column per system and a row per quantity (error,
  dimension, shots), a bar per level at every (epsilon_2, b) combination (for the epsilon_2 decision: (scorer, b)), the other factors at
  their reference levels (one configuration, 7 seeds), and last every setting at once; the curves through b stay. Legend entries keep a
  scorer name of three comma pieces whole (`plots.continues_a_comma_name`; until 2026-11-24 the not-squared residual norm's curve read
  "Residual norm", its "not squared" in the box). Naming convention (owner, 2026-12-03, official and latest): the residual norm, not squared,
  is just "Residual norm" in every legend, box, axis and caption of the ablation, benchmark and hyperparameter figures; "not squared" is
  written only where it is compared against the squared residual norm (labelled "Squared residual norm"). Reports rendered before
  2026-12-03 (the grid reports, tables and csv of the 10o reports) may still say "Residual norm, not squared". epsilon_2 is written by its square root alone, in Ha (owner, 2026-11-24: "just put it
  in Hartrees"; `level_label`/`tick_label`/`axis_label` of a factor with `square_root_unit`: `$\sqrt{\epsilon_2} = 10^{-3}$ Ha`), and the
  first-run labels say `$\sqrt{D_\mathrm{res}}$ > 1e-3 Ha` (the D_res-or-its-root decision keeps `D_res > 1e-6 Ha^2`, its point).
  The box of a new-loop figure leaves out exploration and adaptation (`NOT_USED_BY_RUNS_DECIDED_DURING_THE_RUN`: main.py requires 0 and
  1 of these runs) and, from the five studies' `fixed_conditions`, the UCJ-SQD line (no new-loop figure draws UCJ-SQD). A one-row heat map (the [2Fe-2S] grid) wraps its colour-bar label to the short bar
  (`figures.colour_bar_label`; it ran off the figure). The results page is built from the reports by
  `experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/grid_2026-11-20/readout_decisions.py`.

  Two figure sets, one per algorithm (owner, 2026-11-26; new families register through `extension_points`, the core unchanged):
  fixed rounds and shots get `figures_benchmark_against_the_baselines` (the headline alone against HCI and the baseline curves declared under
  `[benchmark] benchmark_curves`, written by the analysis step `benchmark_against_the_baselines`; the 14o study declares the report's own
  UCJ-SQD curve) and `figures_ablation_of_the_method` (the four arms adaptive/fixed sectors x adaptive/uniform shots, plus flat draws, from
  the roles of cells.csv, under `figures/ablations/`); variable rounds and shots get `figures_benchmark_after_every_round` (the headline b
  alone, under `figures/benchmark/`) and `figures_policies_after_every_round` (`[[rounds_decided_during_the_run.policies_after_every_round]]`,
  an arm a grid design at a level of each factor or any experiment at run-column values, under `figures/ablations/`), both drawing a
  `Curve` list through `after_every_round_figure`; the heat maps span the grid's and the extension's levels, one figure per system. Rules of
  these figures: every curve inside the frame; against the dimension an inset at the ends of the runs (the headline's largest runs for fixed
  rounds), in the corner covering the fewest drawn points, 44 % then 34 % of the panel, none where every corner hides a curve, and a
  `_no_inset` twin of every inset figure (`[benchmark.figures] inset_variants = false`: the `_no_inset` twin alone; the three
  studies of these runs set it, with `one_hyperparameter_at_a_time = false` and `lowest_scored_policy_score_floor = false`, owner
  2026-12-10: "I don't really use them anymore"; `config.FIGURES_A_STUDY_MAY_LEAVE_OUT`, `figures_shared.drawn`, each drawn unless false); the method's curve "SQuAD" (spelled out once in the box) in electric blue with its b, epsilon_1 and
  epsilon_2 in the legend (`plots.part_kind` keys a math part by its symbol, `plots.LEGEND_KEEPS`); the after-rotation star 10 % larger than
  the largest marker; HCI points labelled by their threshold and HCI's legend entry inside the first panel (`plots.legend_below(inside=)`);
  panel titles the system name alone (`emit(plain_titles=True)`), no subtitle; the vertical dimension line "FCI dimension"; HCI only in the
  benchmark folder, never in `ablations/` or `hyperparameter_tuning/` (owner, 2026-11-26 and 2026-12-02; `after_every_round_figure(folder=)`
  defaults to `BENCHMARK` and draws HCI only there); a curve with fewer seeds than SQuAD gets its own box line ("Seeds, winner takes it all: 5
  per system"), a fixed-N arm lists the budgets with fewer seeds than its others; the exact-PT scorer is named "PT" in every legend, title
  and study label, never "Exact PT" (owner, 2026-12-06: `plots.SCORERS`, `figures_hyperparameter_tuning.NAMES`, the labels of the studies
  reported in December), and `figures_shared.emit` adds the box line `plots.SHORT_SCORER_NOTE` ("PT: exact PT shot allocation ...") to every
  figure whose text names PT; `plots.SCORER_FAMILIES` keeps "Exact PT" because it is a file-name slug. epsilon_2 is
  written in Ha on the residual norm everywhere (`rounds_decided_during_the_run.admission_named_by_its_symbol`, default true;
  `symbol_names_the_square_root = false` restores the root); the box defines it only where it appears (`figures_shared.mentions`).

  Markers and legends of the benchmark and ablation figures (owner, 2026-11-27). No two curves of a figure share a marker shape and the star
  (`plots.AFTER_ROTATION_MARKER`) is the energy after the rotation's alone: baselines s D ^ v (`benchmark_curves.STYLES`), HCI P X then 4 3
  (`plots.HCI_MARKERS`, by curve in drawing order), the headline o >, the other ablation arms p 4 < 3 P X x 2 H (`plots.HEADLINE_STYLES`; 2 is matplotlib's tri_up, three spokes, H the gold hexagon of winner takes it all), the
  policy arms o p P d > < by arm index (`figures_policies_after_every_round.POLICY_MARKERS`); all at `plots.MARKER_SIZE` (6 pt), the star 1.1x
  (a test keeps the sets apart). The older variants figures draw more curves than there are shapes. `emit` calls `plots.legend_into_a_panel`
  for the folders in `figures_shared.LEGEND_INSIDE_FOLDERS`: one legend with every entry inside the first panel (or another) at a place that
  covers no point, text, inset, patch or reference line (30 display units kept beside a vertical one), the font from 1.33 down to .72 of the reference
  size (the largest that fits wins) and one or two columns tried; else the legend stays below. `plots.move_legend_to_a_free_place` does the same for the small HCI legend
  that stays inside next to an inset (`keep_the_legend_off`).

  **Publication figure policy (owner's final decisions, 2026-12-08--09).** This is the current policy for the latest
  `*_fixed_conditions_in_caption` benchmark, ablation and hyperparameter reports and their subsequent generation. It supersedes the
  historical legend/font descriptions above where they conflict. The owner corrected "big captions" to **big legends and axis titles**;
  caption prose must remain complete and readable, but is not covered by the plot-text enlargement multipliers.

  - **Prioritize readability at publication size.** Use large axis labels, grouped legends, molecule/geometry subtitles and reference
    labels (Chemical accuracy and FCI dimension). Legends should approach the axis-label size where clear space permits; a somewhat
    smaller legend is acceptable. The measured settings below are approved current fits, not universal minimum font sizes or a reason
    to make a later figure's text smaller. Inspect the figure at its intended final publication width.
  - **Preserve geometry and science.** Keep both original canvas dimensions: do not make figures wider or taller to accommodate legends.
    Do not shrink established axis/title/tick fonts to make room. Preserve curves, error bars, markers, units, log scales, numerical limits
    and inset positions. Adjust wrapping, row/key spacing and column allocation first; choose the largest clear legend font that fits.
    Keep legends inside a data panel as a coherent group, clear of curves, error bars, insets and reference labels. Scattered labels
    next to individual curves were tried and rejected. Report a genuinely unresolvable fit rather than dropping keys or silently resizing.
  - **Short names, complete evidence.** Benchmark/ablation legends use `SQuAD` alone (no b or epsilon values: the final correction overrides
    the earlier request to retain them), `UCJ-SQD`, `SDs`, `sampled SDs` without "only", `Cartesian product`, `Adaptive sectors`, and
    `Adaptive allocation`; the two longest ablation entries read `Adaptive sectors and allocation` and `Adaptive sectors and allocation +
    uniform sampling` (owner, 2026-12-09). Remove spin annotations and seed-point counts from legends. Retain the full parameters, spin qualifications,
    seed information, units and protocol in the scientific caption; distinct curves must remain separately keyed after shortening.
  - **Sampling/scorer comparison exception.** Use `PT`, `Residual norm`, `Uniform`, `Winner takes it all`, and the star key `After rotations`.
    Uniform here means uniform shot allocation over admitted states, not flat determinant sampling; the caption spells this out and
    specifies orbital rotations. Remove the "highest-scored state only" parenthesis from the winner's legend, keeping its protocol in
    the caption. Only this comparison splits N2 geometries: one figure per geometry, with error versus dimension left and error versus
    shots right, including Fe2S2. Other N2 figures retain their combined-geometry layout. Splitting must retain the original shared ranges.
  - **Hyperparameter labels.** Keep epsilon and E symbols and their scientific meaning. Remove "before rotation" from the dense
    stopping-point error-axis label only; its caption still identifies pre-rotation energies. Keep epsilon_2 in Ha (the square-root
    admission threshold), not Ha squared. Enlarge b (shots) and epsilon_2 (Ha) colorbar labels by 20%, then apply the general hyperparameter
    30% text increase. Wrap long axis labels and reposition enlarged point annotations rather than undoing the requested enlargement.

  Current approved typography at the three studies' `font_scale = 1.4` (point sizes measured from rendered figures):

  | View | Axis labels | Legend | Reference labels / molecule subtitle |
  |---|---|---|---|
  | Sampling/scorer comparison | about 22.50 pt (1.32x native) | 18.17--18.25 pt; largest clear fit, about 10% above the prior 16.59 pt | 13.61 pt references (1.44x native); 16.80 pt subtitle (1.20x) |
  | Other hyperparameter figures | about 22.16 pt (1.30x native) | 16.34 pt inside, or 14.74 pt for the established external twin-cost legend | 12.29 pt references; other plot text 1.30x; stopping-point colorbar labels 19.66 pt |
  | N2 10o / 14o benchmark, shots | about 19.6 pt (x 1.15, owner 2026-12-10) | 11.71 / 12.13 pt | reference names and panel titles x 1.15 |
  | N2 10o / 14o benchmark, dimension with inset | original about 17.04 pt | 6.82 / 10.01 pt; constrained by the retained insets | original reference/title sizes |
  | N2 10o / 14o benchmark, dimension without inset | about 19.6 pt (x 1.15, owner 2026-12-10) | 14.60 / 12.23 pt | reference names and panel titles x 1.15 |
  | Fe2S2 benchmark, dimension | about 19.6 pt (x 1.15, owner 2026-12-10) | 10.54 pt (the largest clear fit under the .9 cap; 10.65 before the larger text, 10.23 before that), **five visible keys left and three right** | reference labels about 13.0 pt (x 1.2 x 1.15, owner 2026-12-10); title x 1.15 |
  | Fe2S2 benchmark, shots | **preserve the approved figure** | original 16.19 pt | unchanged; this session explicitly protected its PNG/PDF/TEX bytes |

  Percentages are cumulative settings for these families, not instructions to multiply already-rendered files on every redraw. Other
  benchmark/ablation views preserve their approved typography. Current benchmark canvases remain N2 15 x 4.8 inches and Fe2S2 7 x 5 inches;
  other families keep their own original sizes. The paired comparison adds two original-sized panels, as explicitly requested.

  **Ablation of the method (owner, 2026-12-09).** The arm "fixed sectors + adaptive allocation" is drawn in the box variants only (its round 1 funds every fixed sector with b shots and finds more than 99.5 % of its SDs, so its x position is set by b): in the three studies' `ablation_of_the_method[_with_baselines]` blocks it carries `left_out_when_fixed_conditions_in_caption = true`, and `benchmark_after_every_round.policy_blocks` drops such an arm when `fixed_conditions_in_caption` is on, so the caption variants' ablation files are named `..._expandingsectors_ablation_of_the_method_...` and the box variants' `..._fixed_and_expandingsectors_...`; an arm's own `note` (the 14o one on this arm) joins the block's notes only when the arm is kept; an arm's line style now tells the sector rule apart: solid for arms that admit sectors during the run, dashed for fixed sectors + adaptive allocation, dash-dot for fixed sectors + uniform allocation (`figures_policies_after_every_round.ROLE_LINESTYLES`). `[benchmark.figures.caption_legends] ablation_of_the_method_larger_text = true` (caption variants only) fits those figures' legends with the `enlarge` search (up to the legend cap below) and enlarges the x-axis label by 5 % (`figures_shared.ABLATION_X_LABEL_SCALE`) and the reference-line names by 10 % (`ABLATION_REFERENCE_SCALE`); since 2026-12-10 both axis titles, the reference-line names and the panel titles are 15 % larger again (`ABLATION_TEXT_SCALE`), so the legends reach about 20 % larger under the .9 cap where the panel has room (one-panel figures 14.4 to 17.6 pt; the three-panel N2 and 14o legends stay near their size, the panel is the limit). In every figure `emit` finishes with `plots.legends_no_larger_than_the_axis_labels`: no legend text, in-panel legends added as artists included, exceeds `plots.LEGEND_SHARE_OF_THE_SMALLEST_AXIS_LABEL` (.85, then .9 from 2026-12-10: "it should be like 0.9") of the smallest axis label, and `figure_legends.grouped` fits the caption legends under the same cap (a legend at the label's size looked larger on the page, [2Fe-2S], owner 2026-12-09). One-SD bars of benchmark and ablation figures are translucent (`plots.ERROR_BAR` and `figures_benchmark_after_every_round.AFTER_EVERY_ROUND_BARS` alpha .55; `CLUTTERED_CURVE_BARS` alpha .35 for a curve of more than 12 rounds; .35 and .15 were too faint); hyperparameter figures keep their shaded bands. A baseline point below the error axis is not marked; the curve leaves the frame at the bottom and `plots.arrows_where_curves_leave` draws a downward arrow in its colour at the crossing. In the caption variants the manuscript figures of `benchmark/` and `ablations/` stay in the folder; every other figure of the two moves into `didnt_make_the_final_cut/` (owner, 2026-12-09).

  **One shared implementation.** `report.run` -> `figures.run` dispatches plot-family modules shared across molecules. These benchmarks
  use `figures_benchmark_after_every_round`; the paired comparison uses `figures_policies_after_every_round.paired_cost_figures`;
  `figures_shared.emit`, `figure_legends` and `plots` apply common presentation. Study TOMLs select data and scoped layout settings, not
  separate N2/Fe2S2 plotting forks. A policies block's `line_width` sets its arms' curves (points; `figures_benchmark_after_every_round.QSENSE_LINE_WIDTH`
  .8 by default; the ablation blocks of the three studies 0.88, owner 2026-12-10: "10 % thicker"), and `one_figure_per_system = true`
  adds a one-panel figure per system, named `<block>_<system>_vs_<axis>`, beside the all-systems one (N2 10o ablation of the method).
  `caption_legends.dimension_hci_seed_named_by_its_shell` (the three studies; replaced `dimension_hci_threshold_interval` on 2026-12-16)
  names HCI in the versus-dimension caption legend by its seed's shell without its thresholds (`figure_legends.hci_seed_named_by_its_shell`:
  "HCI, closed shell", "HCI, open shell", "HCI, open shell + spin completion"; one seed: "HCI"); the caption keeps the thresholds.
  `caption_legends.ablation_of_the_method_arm_names = true` (the three studies) names the caption ablation arms as the manuscript does
  (`figure_legends.ABLATION_ARM_NAMES`: SQuAD, Equal shots per sector, Uniform within sector, Fixed sector list; supervisor's draft of
  2026-12-15, before it Fully adaptive, Shot-allocation ablation, Q-SENSE state ablation, No adaptation),
  the full entries in the caption; with them no ablation legend is smaller than before the +15 % text. Every caption legend names the
  baselines `figure_legends.BASELINE_NAMES` ("UCJ-SQD, Cartesian product", "UCJ-SQD, sampled determinants", "Random-CR, Cartesian
  product", "Random-CR, recovered determinants"). In every figure and both variants (supervisor's draft, 2026-12-15): a dimension axis
  is "CI dimension" (`figures_shared.DIMENSION`), the chemical-accuracy line is named "Target" (`plots.CHEMICAL_ACCURACY`), the stars are
  "After orbital optimization" (`figures_benchmark_after_every_round.AFTER_ROTATION_LABEL`), and a shots axis after every round is
  `shots_axis_title`: "Shots or classical draws" when a curve counts classical draws (Random-CR, uniform draws within each sector), then
  "(requested budget for fixed list)" when a fixed list is drawn at its budgets, broken before the parenthesis when there are several panels. `ablation_of_the_method_text_scale`
  multiplies every text of those figures, tick labels included ([2Fe-2S] 1.2: "even bigger everything"); the canvases stay as they are
  (owner: the figures are rescaled to the manuscript's width anyway).
  `caption_legends.benchmark_text_scale = { dimension = 1.15, shots = 1.15 }` (per view; [2Fe-2S] dimension only, its shots figure
  stays as approved) grows the caption benchmark figures' axis titles, panel titles and reference names; their legend search then runs in steps ten times finer (`figure_legends.grouped(finer_sizes=)`, the old sizes among them).
  Measured 2026-12-10: N2 10o 14.49 -> 14.60 and 11.72 -> 11.71 pt, 14o 12.36 -> 12.23 and 12.14 -> 12.13 pt, [2Fe-2S] 10.65 ->
  10.54 pt; the 1 % losses are the plotting area's 1.6 % (owner accepted). `[benchmark.figures].caption_legends.enlarge = true` enables the larger N2 benchmark fit;
  `.dimension_columns = [5, 3]` applies Fe2S2's unequal columns only versus dimension; `.dimension_enlarge = true` and
  `.dimension_reference_label_scale = 1.2` (Fe2S2, owner 2026-12-10) give that figure alone the enlarge search and larger reference names.
  A single column of eight would reach 11.29 pt but drops the approved split; the shots figure stays as approved ("shots is good"). `paired_costs_by_system = true` enables the
  scorer comparison exception. Fe2S2 shots and unrelated ablation/hyperparameter figures do not inherit the N2 benchmark changes.

  **Verification before calling a figure publication-ready.** Render and inspect PNG/PDF outputs, check each key remains identifiable,
  and compare numerical arrays/error bars, scales, limits, canvas and axis/inset geometry against the retained original. Protect source
  raw/CSV hashes; do not run simulations or reference solves for typography edits. Focused tests are
  `test_caption_figure_legends.py`, `test_paired_hyperparameter_figures.py`, `test_sqdlab_names_and_legends.py` and
  `test_sqdlab_figures_of_the_two_algorithms.py`. Retained local audit manifests under `experiments/figure_legends_2026-12-08/`,
  `experiments/hyperparameter_fonts_2026-12-08/`, `experiments/sampling_comparison_legends_2026-12-09/` and
  `experiments/benchmark_legends_2026-12-09/` record the actual fits and protected files. The full combined reports have pre-existing
  long-caption/oversized-float overflow on some pages: figure-only review PDFs are clean, but final manuscript caption pagination still
  needs a separate check. Do not describe those complete reports as publication-ready until that issue is resolved.

  Hyperparameter figures (owner, 2026-11-27; `figures_hyperparameter_tuning`, position 190, `figures/hyperparameter_tuning/`, read from
  `csv/factorial_runs.csv` + `factorial_extension_runs.csv`, nothing recomputed): per system `one_hyperparameter_at_a_time` (error after the
  rotation, dimension, shots against b, epsilon_1, epsilon_2, a curve per scorer, the other two at the first benchmark block's headline),
  `stopping_points_<scorer>_vs_dimension|shots` (one figure per scorer, colour by b or epsilon_2 level; the headline's curve labels the exponent of epsilon_1 at every stop in the left panels, the two ends in the right; `stopping_points` can draw several scorers, markers and line styles told apart, but the family calls it per scorer, owner 2026-11-30) and `stopping_points_dense_<scorer>_vs_...` (the same with every stop cut retroactively from the epsilon_1 = 1e-12 runs' rounds, epsilon_1 four per decade, 1e-1 to 1e-12; the error before the rotation; the cut reproduces every stored stop; bars capped, `BAR_STYLE`, in the dense figures a shaded one-SD band, `BAND_ALPHA`; the epsilon_2 panels draw the decades `EPSILON_2_DRAWN` only); `error_against_shots_and_dimension_by_<b|epsilon_2>_<scorer>` (owner's layout 2026-11-29): one panel per system, shots on the left axis (filled markers, solid lines) and dimension on a right axis (open markers, dashed lines) against one error axis falling to the right, a colour and a marker per level of b or epsilon_2 (the other at the headline, named in the legend); the two y scales are independent, so a crossing of a shots and a dimension curve means nothing; stacked and two-column variants were tried and dropped
  and `lowest_scored_policy_score_floor` (the floor's low/middle/high at b = 10, the smallest epsilon_1 it ran, epsilon_2 = 1e-3 Ha).
  **Hyperparameter figures in the caption variants (owner, 2026-12-10).** In `hyperparameter_tuning/` the manuscript figures are `stopping_points_*` (all eight: exact PT and residual norm, stored and dense stops, against dimension and shots) and the scorer comparison (`..._scorers_..._vs_dimension_and_shots`); `error_against_shots_and_dimension_by_*`, `lowest_scored_policy_score_floor` and `one_hyperparameter_at_a_time_*` sit in `didnt_make_the_final_cut/` for [2Fe-2S], N2 and 14o. A figure sets `fig.caption_text_revision` (caption variant only): the stopping-point figures then say "Energy error (Ha)" (`CAPTION_ERROR`), draw no panel title and no epsilon_1 labels; the scorer comparison draws no panel title; `emit` makes the tick numbers 1.3 times as large (`figures_shared.larger_ticks`, before the legend and the reference names are placed, since larger ticks move the axes) and the "Chemical accuracy" name 1.2 times as large, which `plots.name_reference_lines(larger=...)` may put at the very top of the panel when every place beside its line covers a curve, a marker or a shaded band (`plots.MARKER_CLEARANCE`). 2026-12-11: the "Chemical accuracy" name is no longer a fixed 1.2 times: `plots.largest_clean_reference_names` writes it, and the "FCI dimension" name at the same factor, as large as the chemical-accuracy name stands clear of every curve, marker, band and text (in every caption figure, owner 2026-12-12: at most `figures_shared.CAPTION_REFERENCE_NAME_SHARE` = .8 of the smallest legend text, or of the colour bars' titles when there is no legend, whose final sizes it reads, and never above the axis titles; by steps of .93 down to 1.14, or to that cap when it is lower), per figure; the FCI name takes a clear place when there is one, and may cross a horizontal line. A study may ask for the name below its line (`[benchmark.figures].caption_legends.stopping_points_dimension_chemical_accuracy_below`, [2Fe-2S]; `plots.BELOW_THE_LINE_BONUS`); the very top of the panel costs `plots.TOP_OF_THE_PANEL_PENALTY` covered points. A study may lower the legend's share of the smallest axis title for its caption benchmark figures versus shots (`caption_legends.shots_legend_share_of_the_axis_labels`, .9 by default; [2Fe-2S] .75, owner 2026-12-12: "way bigger than the axis titles"; `fig.legend_share`). Every dimension axis title lost its "(SDs)". In every caption variant `emit` calls `plots.drop_system_names`: no [2Fe-2S] panel subtitle, and an N$_2$ panel title is its bond distance alone ("1.10 Å"; owner, 2026-12-11). The box variants and every other family keep their files byte-identical.

  The ablation of the variable-rounds algorithm (owner, 2026-11-26: "Plot as ablations+"). Runs: `experiments/ablation_of_the_variable_rounds_loop_2026-11-26/`
  (README; generator studies `studies/{n2,fe2s2}_10o_rounds_and_shots_decided_during_the_run_ablation.toml`, which only generate runs, their
  `output_dir` is never built). Three experiments next to the headline: adaptive admission + uniform shots (`uniform_sectors`, b per state),
  fixed sectors + exact PT (N2 seniority 0-2-4-6, [2Fe-2S] every seniority, every state funded from round 1), and adaptive admission +
  exact PT with `flat_sampling_within_each_state` (a classical control, a determinant drawn with probability 1/n; its runs end on
  `no_score_left`, every listed determinant sampled); epsilon_1 = 1e-12 Ha, epsilon_2 = 1e-3 Ha, b = 1e4 at N2 and 1e3 at [2Fe-2S], the
  grid's seeds. The grid studies read them as `[[experiment]] dir = ... generate = false`, plus the stored final study's uniform
  fixed-sector runs (N fixed, no rounds, 5 seeds, already π/5), and declare two `policies_after_every_round` blocks,
  `ablation_of_the_method[_with_baselines]_admission_above_1e_3_ha`, so `python -m sqdlab.report studies/<grid>.toml` (and the box-free twin
  script) draws them every time, under `figures/ablations/` with the system and sector kind in the file name. Options of a block: `inset`
  (false: the one figure, no inset, no `_no_inset` in its name), `marker_size` (points), `legend_columns` (a single panel is 10 inches wide
  then), `notes` (box lines for what a legend cannot say). Options of an arm: `role` (a key of `plots.HEADLINE_STYLES`: its colour and
  marker in a solid line, so the arms differ from HCI and the baselines), `fixed_total_shots` (an experiment with no rounds: one point per
  shot budget through `benchmark_after_every_round.fixed_budget_means`, energies after the rotation, its own seed count in the box),
  `left_out_when_fixed_conditions_in_caption` (true: drawn in the box variant only) and `note` (a box line kept only with the arm). This
  block draws a fixed-N arm in the variable-rounds figure set, which the standing rule keeps apart: the owner asked for it ("it has different
  shot budgets and dimensions; plot that"). Tests: `test_sqdlab_benchmark_after_every_round.py` (the reference columns of an experiment arm,
  `fixed_budget_means`, an arm without runs), `test_sqdlab_figures_of_the_two_algorithms.py` (roles, block options, a bad role). Drawn from
  a scratch report first (`scratch_report.py`), then copied add-only onto `results/`; the list of copied files is in the experiment folder.

  Additions of 2026-12-03 (owner). (1) A fourth experiment, "winner takes it all" (`shots_per_round_policy = fixed_shots_to_highest_scored_state_only`,
  exact PT, adaptive admission; b = 1e4 N2, 1e3 [2Fe-2S]), runs 1-5 (`run_winner_takes_it_all.sh [replicates]`), role `winner_takes_it_all`
  (gold hexagon), an arm of the scorer comparison block below. (2) The scorer comparison: a `policies_after_every_round` block with
  `folder = "hyperparameter_tuning"` (default `ablations`) in each grid study: exact PT, residual norm, uniform allocation over the admitted
  states, winner takes it all, one curve each, no HCI. (3) An arm's `experiment` may be a list: its runs are joined, so the N2 14o fixed-sector
  uniform arm reads its N = 1e4 to 1e7 folder and the N = 1e8 folder (a generator block of its own, suffix `..._n_fixed_1e8`, replicates 1-5, so
  the finished budgets are not rerun; `experiments/n2_14o_ablation_and_tuning_2026-11-29/run_arm1_n_1e8.sh`). Reports were redrawn in place
  with the full `sqdlab.report` (the run records were newer than the CSVs, which `--only figures_and_tables` refuses) and the twin script.

  Sampling diagnostics (owner, 2026-12-07; `sqdlab.ablation_sampling`): each method-ablation block also draws admitted dimension versus
  actual cumulative shots and distinct sampled SDs versus shots, keeping all its arms and adding the pooled-string UCJ-SQD baseline
  only to these new figures. The baseline-expanded twin is not duplicated. Adaptive curves keep stopped seeds at their last round,
  as the energy figures do. Raw distinct counts U sum cumulative `seen_count` over the disjoint UCSF supports, checked against
  `first_drawn_round > 0` when the round-state export exists; neither `new_this_round` nor the completed bag dimension is a raw draw count.
  Fixed uniform runs use their actual shot-allocation TOTAL (integer truncation can make it smaller than requested N); UCJ uses
  `SDs_pre_split` of the matching retained source row. The definition table distinguishes U/N (distinct-sample fraction), 1-U/N
  (repetition), and D (admitted solve dimension, including spin completion or UCJ string-product expansion). A numerical endpoint table
  averages ratios per seed before averaging over seeds. Missing raw evidence remains missing, with an issue in the per-run CSV.
  Paired views overlay the two counts for every arm (same colour/marker, solid filled D and dotted open U). UCJ's expansion is a string
  product, not SQuAD spin completion. The fully linear and zoomed views were superseded and removed at the owner's request on
  2026-12-08, including their generation path; the removal inventory is in the experiment folder. The separate sampled-only and
  admitted-only logarithmic views were also removed after the owner's clarification: exactly one combined log-log plot per system.
  Full-budget alternatives: `_log_shots_linear_sds` (log x, linear y) and `_loglog` (both log), retaining the paired U/D styles.
  Both combined views show dashed grey U=N, one new raw sampled SD per shot. The reference is clipped to
  the existing data frame without expanding either axis; it bounds U, not D. `generate.py --saved-means` redraws the two views per
  system without rereading raw histories or changing counts and tables.
  All sampling views label the y axis `Number of SDs`; legends identify both U and D in the same plot.
  Isolated generated artifacts and their input hashes: `experiments/ablation_sampling_2026-12-07/`; no simulations or cache rebuilds.

### 3.15 Physics primitives — ACTIVE

`utilcsf.py` (4610 lines): `Helm_between_SDs` (Slater–Condon, interleaved spin-orbital order, `:1706`),
`Helm_between_CSFs`, `energy_SD` (and `energies_of_slater_determinants`, the same for many rows at once, bit for bit), `construct_Hmat_CSFs_paral_triu`, `overlap_CSFs`, `obt_phys_spatial_to_spin`,
`tbt_phys_spatial_to_spin`, generator/U-matrix helpers. `utils_ferm.py`: occupation-vector and fermion-operator
helpers (`get_on_idx`, `get_S_squared`, …).

### 3.16 Prototypes and investigations — EXPERIMENTAL

| file | what it is | status |
|---|---|---|
| `experiments/standard_skqd.py` | classically emulated Krylov baseline | used by `experiments/lucj_krylov_sample_quality_grid.py`; shares `standard_sqd.py`'s split-spin solve |
| `sqd.py` | `expected_unique(p, n)` | used by `main.sample_from_csf`'s non-default `method="pick_top"` branch and `standard_sqd.py --pick_top_sds`; production sampling uses `"honest"` |
| `study_amplitudes/three_state_theta_probe.py` | numbers for `docs/three_state_theta_alternative.tex` | set aside (see negative results) |
| `experiments/N2_sweep/n2_pair_amplitude_investigation/{generate,compare}_angle_conditions.py`† | computes every angle scheme on identical rows (`docs/unsolved/pt_angles_reference_choice.md` §7) | investigation |
| `notebooks/on_picking_a_good_reference_state{,_v2}.ipynb`† | FCI/DMRG references for judging `psi_ref` | investigation; some cells stale |

### 3.17 Benchmarks — ACTIVE (auxiliary)

`benchmark_parallelizations/`: `benchmark_csf_generation.py`, `benchmark_select_ia_pairs*.py`,
`effect_of_parallelism_benchmark.py`, `bench_reallocation.py` (checks the incremental diagonalizer against
`sparse_op.matvec`), `legacy_serial_implementations.py` (serial baselines).

### 3.18 Legacy and deprecated code

The unused frame prototype (`framesqd.py`) and the three legacy state exporters
(`study_amplitudes/generate_qsense_states.py`, `generate_qsense_states_sweep.py`,
`get_ucj_distribution.py`) were deleted on 2026-12-15. The identical
`sqd.expected_unique` helper remains in use by both run entry points. Generated
experiment tables, figures and readouts stay local; tracked notebooks preserve
their saved outputs. Reference Hamiltonians and regression fixtures remain
tracked. See `docs/README.md` for the documentation policy.

| item | evidence |
|---|---|
| `experiments/legacy/prepare_UCSF.py` (`run_qsense.py`, `run_fe2s2_sweep.sh`, `warmup_fe2s2_cache.sh`† were deleted on 2026-12-16) | moved in `60defde6`, `44a115c7`, `4adebeed` |
| `main.fcidump_to_utilcsf` / `--orbene_source broken` | "deprecated HF reconstruction" warning (`main.py`), yet declared for Fe2S2 MP2 re-runs |
| `--orbene_source diag_h1` | DeprecationWarning in `fcidump_orbene.py` |
| `--theta_ref_hf`, `build_hf_reference_state` | deprecated in `d5f0eabf` |
| `--supplement_en_by_mp2` | kept only to reproduce pre-existing runs (`main.py`) |
| `sqdlab/legacy/` | "Temporary. Delete this package …" (`sqdlab/legacy/__init__.py`) |
| `fcidump_test.dat`, `rotated_FCIDUMP_*` | written by `test_avo_simple.py` into pytest's temporary directory, and by `--rotate_orbitals` next to sweep results; both ignored |

---

## 4. Public entry points

| command | purpose |
|---|---|
| `python main.py FCIDUMP lowest_mo_csf highest_mo_csf lowest_mo_ucsf highest_mo_ucsf [flags]` | QSENSE-SQD run (`make_parser`, `main.py`) |
| `python standard_sqd.py FCIDUMP T1 T2 [--reps --shots --ccsd_preparation …]` | UCJ-SQD baseline |
| `python random_cr_sqd.py FCIDUMP --output file.csv [--shots --seed --cr_iterations …]` | random bitstrings with configuration recovery (qiskit-addon-sqd 0.14.1) |
| `python hamiltonians/make_fcidump_and_ccsd.py --outname <prefix> --mol … | --fcidump_file …` | Hamiltonian + CCSD generation |
| `python hamiltonians/generate_fcidump_sweep.py …` | Hamiltonians over geometries |
| `python experiments/parameter_sweep_naive_grid_search.py …` | grid sweeps of `main.py`, resume, `--from-samples` |
| `python experiments/parameter_sweep_standard_sqd.py …` | grid sweeps of `standard_sqd.py` |
| `python -m sqdlab.sweep studies/<s>_important_reruns.toml <exp> [--dry-run]` | orchestrator; `--dry-run` prints the plan |
| `python -m sqdlab.report studies/<s>.toml [--compile-tex] [--only power\|figures_and_tables]` | regenerate figures/tables (`figures_and_tables`: from the last complete report's CSVs) |
| `python -m sqdlab.inventory studies/<s>.toml` | data audit |
| `python -m sqdlab.prepare_ucj FCIDUMP --reference {hf,input}` | CCSD bundle for UCJ |

`main.py` I/O contract: last stdout line is the energy float; `===== unique SDs ======` blocks carry the
determinant counts the sweep parses; stderr carries `[TIMING]`, `[SPIN]`, `[THETA]`, `[ROTATION]`. With
`--build_the_ucsf_cache_entry_only` the run stops after its UCSF cache entry, exit 0, with a `[CACHE]` stderr line and no energy (§3.5). A run
that waited for another process's cache entry lock prints `[CACHE] waited <s> s for <key>, built by another process` (§3.5). Exported files:
`sampled_sds_*.txt`, `shot_allocation_*.txt`, `round_history_*.csv`, `round_summary_*.csv`,
`pair_amplitude_pool_*.csv`, `csf_pair_selection_*.csv` (15 fields, `main.write_csf_pair_selection`).

Subspace ground states (`--export_subspace_ground_states`, off by default, 2026-10-24; sqdlab: `export_subspace_ground_states = true`
in `[study]` or an `[[experiment]]`, which needs a `post` section; not in the driver's resume key). The sample call writes
`round_psi0_<round-file stem>.npz`: the last diagonalized round's bag once (`alpha_strings`, `beta_strings`, uint64, bit p = orbital p;
`first_drawn_round`, 0 for a determinant only spin completion added), per round `round`, `energy` (E0), `eigensolver_tol`, `bag_size`
(round r's bag is the first `bag_size` determinants: the bag only grows, in order), and `coefficients_round<r>` (psi_0, PyCI phase
convention), `active_uids_round<r>`, `active_shots_round<r>`. A cell without a per-round diagonalization (non-adaptive) has none. The
read_only call writes `final_state_<sample file stem without sampled_sds_>_<enrich|noenrich>_<rotated_<method>_mm<n>|unrotated>.npz`:
the final bag in the solve's order, `energy_before_rotation`, `coefficients_before_rotation` and, with a rotation, `orbital_rotation` U
(rotated orbital j = sum_p U[p, j] phi_p; integrals U.T h U), `energy_after_rotation`, `coefficients_after_rotation` (in the rotated
orbitals, put in the unrotated determinant order: PyCI's `add_dets_from_wfn` reorders), `rotation_macro_iterations`, `rotation_converged`.
Every file carries its `phase_convention` text. Not for `--split_spins` or a call that both samples and diagonalizes (no sample file to
name the final state after). Footprint: Fe2S2 (10e,10o) 1e7 R = 5, 0.41 + 0.26 MB.

---

## 5. Conventions that cross files

- **Determinant sign gauge.** `utilcsf` uses interleaved spin orbitals (α0 β0 α1 β1 …); PyCI and PySCF use α-string
  then β-string. Any code mixing a PyCI vector with `Helm_between_SDs` must apply `pyci_to_interleaved_phase`
  (`docs/adaptive_scorer_gauge_and_floors.md` §1).
- **ffsim bitstrings.** `BitstringType.STRING` is the beta string followed by the alpha string, each with orbital 0 as its rightmost
  character (`standard_sqd.ffsim_string_to_alpha_beta`; bug ledger R-39).
- **Determinant integer keys.** Sampling, enrichment and the read path all key determinants by the big-endian
  integer of the interleaved vector (`utils_ferm.get_on_idx`; `int("".join(...), 2)` in `check_and_enrich_ucsf`;
  `main._sd_to_decimal` since `6efe9a0d`, bug ledger R-35).
- **Frames.** A frame is a distinct set of integrals, not a file (`sqdlab/references.py`); one input FCIDUMP per
  system for new runs (`docs/ucj_original_basis.md`†).
- **Environment.** Python 3.12 (`.python-version`); dependencies in `pyproject.toml` / `uv.lock` (`uv sync`); PyCI has
  no macOS wheel and is installed by `env/install_pyci_macos.sh`.
- **Line endings.** `main.py` and `experiments/parameter_sweep_naive_grid_search.py` are CRLF; text-mode rewrites
  convert them silently and explode the diff.
- **Reference energies.** Fe2S2 10e10o singlet FCI −116.5171803042 Ha via `direct_spin0`; a single-root
  `direct_spin1` solve gives a spin-contaminated root 4.6 µHa higher (`docs/solved/2026-09-15_adaptive_scorer_gauge_and_approximate_scorers.md`).

---

## 6. Tests and reference checks

| test file (count) | covers |
|---|---|
| `test_CSF_generation.py` (31) | seniority targeting, `l_single_spin_coupling`, `--seniorities` equivalence |
| `test_select_ia_pairs_parallel.py` (63) | parallel pair selection vs serial |
| `test_avo_simple.py` (1), `test_avo_less_simple.py` (2) | AVO pipeline end to end (`test_avo_general_cases.py` contains no tests) |
| `test_en_amplitudes.py` (8) | EN pair amplitudes |
| `test_per_csf_thetas.py` (30) | tiers, donor seeding, supplement flag, the π/4 cap |
| `test_seed_angles_under_sector_admission.py` (7) | the seed's angles under admission: no reference, donor lists or angle code without a seed pair; seed donors only; the cache guard; the three `[THETA]` forms; `main.py` on H4 |
| `test_review_fixes_dense_arrays_spin_line_and_caches.py` (17) | review 2026-12-04: `make_Uvec_full` without full-space matrices, same states (D3); subspace ⟨S²⟩ against the dense PySCF embedding at 1e-12 (D4); D1's warning for an explicit Ω_max reference; the seed-donor key field, the earlier entry read where it is, the fixed-sector refusal, `--build_the_ucsf_cache_entry_only` on H4 (D9); `pyci_coupling_to_bag` bit-identical over row blocks; sqdlab's loud CSF-span miss; the driver's and sqdlab's pair-order warnings (D5) |
| `test_bit_identical_speedups.py` (7) | review 2026-12-04's speed-ups (O-60): the hash removal of repeated pair placements keeps what the scan kept, in order; a closed shell's placements are every choice of occupied orbitals; the vectorized diagonal and the filled diagonal cache equal `Helm_between_SDs` bit for bit; the round residual is reused for the same objects and recomputed otherwise; the space and generators without the rotation equal `prepare_UCSF_generic`'s at zero angles; the pair-screen prefilter says no only when the space is the reference alone |
| `test_seed_reference_determinant.py` (48) | `--seed_reference_determinant` (O-56): parsing errors; the HF string's seed state and reference equal the sector seed's bit for bit; the conflict warnings; the D1 warning (O-57); the stored N2 headline cell's cache keys and export names unchanged; `main.py` on H4 byte for byte against `--initial_sectors 0`, and an open-shell determinant filled by spin completion; the driver knob and `[SEED]` record; sqdlab's round-file token and seed-state check. `--seed_reference_name` (R-54): the rule (the owner's names pass; names a parser could misread fail), every accepted name parsed back with the other knobs unchanged, required with the determinant and refused without it, the canonical (22e,16o) name under 255 bytes, one determinant under two names sharing one cache entry with the same file bytes (H4), the driver's positional pairing, sqdlab's study-level check and warm-up name |
| `test_cache_entry_locks.py` (6) | `csf_ucsf_cache.CacheEntryLock` with real processes: two processes on one key build once (the second waits, loads and says so), also when started together; the CSF-span weights and a psi_0 rebuild solved once by two processes; `with` releases on an exception; one lock at a time; a read-only cache builds unlocked |
| `test_scorer_gauge.py` (5) | Helm = D·H_pyci·D, oracle and LOO against pyci-only references, failed mid-run solve |
| `test_spin_enrichment.py` (19) | spin completion, between-round enrichment |
| `test_orbital_rotation.py` (23), `test_rotation_spin.py` (5) | rotation energy invariants, gradients, FCIDUMP round trip, spin |
| `test_orbene.py` (12) | sidecar resolution; pool independent of orbene for en-csf/uniform |
| `test_csf_ucsf_cache.py` (9) | cache keys and round trip |
| `test_csf_span_screen.py` (10) | ε₁ screen on H2O: PyCI span ground state against a dense `Helm_between_CSFs` diagonalization (1e-9), zero span weight = zero FCI pattern weight (23 of 31), screen order, `main.py` end to end, cache key, driver and sqdlab plumbing, the report's angle-window key lookup; the start-sector check on a synthetic two-sector matrix (refused / passes) |
| `test_ucsf_pair_order.py` (3) | deterministic UCSF pair order |
| `test_per_state_seeding.py` (7) | per-state RNG streams: independence from other states' shots, nesting across budgets, plumbing |
| `test_adaptive_sampling_defaults.py` (1) | `main.py` and the sweep driver share the adaptive defaults |
| `test_read_path_dedup.py` (5) | read-path determinant keys (`6efe9a0d`) |
| `test_ucj_input_basis.py` (11) | UCJ state rotated to the input basis (H4 energy to 1e-11) |
| `test_sweep_en_csf.py` (29) | sweep-driver parsing and config keys |
| `test_sqdlab_*.py` (162 total on 2026-09-30) | registry, layout, loading, stats, power, tables, sweep planning, review regressions |
| `test_sqdlab_pairing.py` (11) | pairing of runs across arms |
| `test_first_round_uniform_frac.py` (33), `test_sector_growth.py` (16), `test_exploration_first_round.py` (4) | round-1 schedules: golden fixtures of the old options replayed draw for draw through the new ones (`test_suite/data/round_one_fixtures.json`; its cases of the growth runs left with the growth schedule, 2026-11-18), the R = 9 at `1/3` against R = 3 pairing, the round-1 guard, the seed-sector check in `main.py`, the legacy knobs; the records and round files of the growth runs still key and parse |
| `test_sector_admission_without_a_pool.py` (8), `test_sector_admission.py` (27), `test_sector_states_at_admission.py` | sector admission: the run replayed against `test_suite/data/sector_admission_without_a_pool_fixtures.json` (recorded at `219b9ba5`, where it drew what the same run over a pool of pre-built states drew); H ψ₀ on the generated determinants against explicit sums; a record made with the growth schedule and the same run without it share a resume key, a sqdlab cell and their round files; the states built at admission against the builder over a full pair selection |
| `test_resume_after_the_rounds_of_a_saved_run.py` (12) | a stopped and resumed N2 (10e,10o) run writes the uninterrupted run's outputs bit for bit; so does a killed run resumed from its per-round files (`rounds_so_far/`, removed at a run's end); the squared admission scorer on resume; other draws refused |
| `test_pair_ex_reverse_sign.py` (3) | one sign flip per reverse pair move (R-40) |
| `test_ucj_string_order_and_split_spin.py` (3) | ffsim STRING order against ffsim's own alpha/beta split; the split-spin Davidson cap reaches FCI on the full Fe2S2 RHF-basis space (R-38, R-39) |


---

## 7. Unknowns

- What "didn't work" refers to at `main.py`.
- Why `product_space_en`, `string_novelty` and `diagonal` scorers were removed ("removed useless scoreres",
  `8aa8a0a7`; no measurements recorded).
