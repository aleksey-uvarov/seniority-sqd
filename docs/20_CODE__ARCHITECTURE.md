# Code architecture

Snapshot: 2026-09-30, `main` after the repository cleanup (written 2026-09-29 against the working tree, updated for
`main`). Test suite (`.venv/bin/python -m pytest -q test_suite`): 381 passed, 45 skipped in a fresh clone; 423 passed,
3 skipped with the sweep data on disk. The skips are tests that read sweep data or notebook summary CSVs that are not in git
(`test_suite/study_data.py`), plus three that need an `FE2S2_FCIDUMP` env var (`test_suite/test_orbene.py`).

Paths marked † are not on `main`: they live on the tag `investigations-2026-09-30` (branch
`archive/investigations-2026-09-30`; see `docs/investigations/README.md`).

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

Systems with Hamiltonians in the repo: N2 cc-pVDZ 10o/10e at several bond lengths, [2Fe-2S] 10e/10o CASSCF
active space, H2O cc-pVDZ 6o/8e at three geometries, H2/STO-3G at 0.7414 Å (`hamiltonians/h2_sto3g_0.7414_*`).

---

## 2. End-to-end data flow

```
 molecule spec / existing FCIDUMP
   │  make_fcidump_and_ccsd.py            (RHF [+stability repair] → CASCI/CCSD → FCIDUMP, T1/T2, mo_energy sidecar)
   ▼
 FCIDUMP (+ <name>_mo_energy.npy sidecar)
   │  main.load_molecular_data → fcidump_orbene.fcidump_to_utilcsf   (integrals in spin-orbital form, orbene)
   ▼
 CSFs per seniority sector               main.CSFs → utilcsf.generate_CASCI_space          [cache: csf_ucsf_cache]
   │
   ▼
 (i,a) pair pool + angles                utilcsf.prepare_grouped_ia_pair_amplitudes
   │                                     mp2 | en | uniform  → one angle per (i,a)
   │                                     en-csf              → per_csf_thetas.compute_per_csf_thetas (per (CSF,i,a))
   ▼
 pair selection + UCSFs                  select_ia_pairs_parallel.select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel
   │                                     utilcsf.make_Uvec_full                       [cache: csf_ucsf_cache]
   │                                     (AVO alternative: main.ucsfs_from_avo)
   ▼
 shot allocation                         uniform | clairvoyant | exp/Boltzmann prior (main.py)
   │                                     | adaptive rounds (utils_sample_reallocation_optimized.adaptive_sample)
   ▼
 sampling + dedup                        main.sample_from_csf ("honest" multinomial draws)
   │  --sample_only → sampled_sds_*.txt  (later re-read with --read_only / sweep --from-samples)
   ▼
 spin completion (--enrich_samples)      utilcsf.check_and_enrich_ucsf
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
| `make_fcidump_and_ccsd.py` `parse_arguments`, `build_molecule` | CLI: `--mol`, `--basis`, `--ncas/--nelecas`, `--run_casci`, `--fcidump_file`, `--freeze_orbitals`, `--stabilize`, `--no_stability_probe`, `--dm0_from`, `--allow_uhf`, `--no_cheating` |
| `check_stability`, `repair_internal_instability`, `resolve_reference` | RHF internal/external stability analysis; `--stabilize` follows the internal-instability eigenvector until stable (commit `af853509`) |
| `save_scf_provenance` | writes `<name>_scf_provenance.json` and `<name>_dm0.npy` |
| `freeze_reference_from_fcidump` | `--freeze_orbitals`: CCSD in the FCIDUMP's own orbital basis instead of re-running `mf.kernel()` (commit `1d0c236b`) |
| `run_ccsd`, `_save_ccsd_amplitudes`, `save_ccsd_amplitudes_only` | CCSD T1/T2 for the UCJ baseline; warns (does not retry) on non-convergence |
| `setup_casci`, `get_active_orbital_energies`, `save_results` | CASCI, FCIDUMP and the active-window `mo_energy` sidecar |
| `hamiltonians/generate_fcidump_sweep.py` | runs the above over a list of geometries; forwards `--stabilize`, `--chain-dm0`, etc. |
| `hamiltonians/Fe2S2/FFP/10e10o_active_space_rrf.py` | generation script of the Fe2S2 FFP CASSCF FCIDUMP (per commit `879a9ade`) |
| `scf_basin_map.py` | diagnostic: maps SCF solutions reached from different starts/algorithms (`run_one`, `stabilize`, `make_plot`); output `scf_basin_map.{csv,png}` at the repo root |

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
| `en-csf` | pool from MP2 (unpruned, `utilcsf.py`); angles from `per_csf_thetas.compute_per_csf_thetas` | per (CSF,i,a): `atan2(c2·sign(c1), |c1|)` from EN coefficients relative to a reference `psi_ref` |

`per_csf_thetas.py` (ACTIVE):

| function | responsibility |
|---|---|
| `build_seniority_reference_state` | `psi_ref` = lowest-diagonal-energy CSF of the chosen sector (full diagonalization at Ω_max); `--theta_ref_seniority`, default Ω_max |
| `build_hf_reference_state` | DEPRECATED (`--theta_ref_hf`; emits a deprecation warning, `per_csf_thetas.py`) |
| `build_donor_theta_table`, `_seed_donor_table_with_psi_ref`, `donor_theta`, `connected_donor_seniorities` | "donor" tier: borrow the |c1|-weighted mean angle from CSFs connected to `psi_ref`; `psi_ref`'s own angles seeded and clipped to ±π/4 |
| `_eval_one_csf`, `_zero_reason`, `theta_from_coefs` | per-row c1/c2, reason strings for exported CSVs |
| `clip_to_quarter_pi` | psi_ref's own row (and the donor entries seeded from it): θ = sign(c2)·min(\|c2\|, π/4) (`d599f783`) |
| `format_theta_summary`, `print_theta_summary` | the `[THETA] direct=… donor=… pool=… discarded=…` stderr line, cached in the UCSF manifest |

Tiers: `direct`, `donor`, `pool` (only with `--supplement_en_by_mp2`, kept "only for reproducing pre-existing runs",
`main.py`), `discarded` (θ=0).

Investigated and kept off `main`: angles read off the exact FCI vector ("oracle" angles), alternative rules for
psi_ref's own angles, and a psi_ref orthogonal to the sampled spin coupling (`docs/investigations/`).

### 3.4 Pair selection and UCSF construction — ACTIVE

| file / function | responsibility |
|---|---|
| `select_ia_pairs_parallel.select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel` | for each CSF, screens pool pairs by the energy improvement of the augmented CSF-space ground state; parallel over CSFs. Aliased as `utilcsf.select_ia_pairs_for_CSF_E0_with_sym_CSF` (`utilcsf.py`) |
| `select_ia_pairs_parallel.lowest_eigenpair`, `order_by_improvement` (`IMPROVE_TIE_HA=1e-10`) | deterministic start vector and tie-break for the pair order (`970c2eaa`; bug ledger R-1) |
| `utilcsf.make_pair_ex_space_fast`, `make_iapair_genmat_fast`, `make_Uvec_full` | excitation space, antisymmetric generators, and U = ∏ exp(θ T_ia) applied to each CSF |
| `main.UCSFs_from_pair_amplitudes` (`main.py`) | orchestrates pool → selection → angles → UCSFs; optional diagnostics (`--export_pair_amplitudes`) |

Known modelling limitation, stated in the `per_csf_thetas.py` docstring ("Known limitation"): with several
pairs per CSF, each θ is derived as if alone, so the reference weight is ∏cos θ (over-rotation).

AVO (`--avo`): `main.ucsfs_from_avo` (`main.py`) → `select_ia_pairs_avo_parallel.select_ia_pairs_AVO_1by1_parallel`
→ `avo_utils.py` (`opt_E_UCSF_manual`, `E_UCSF_manual`, …; extracted from the deleted `util_CSF_and_UCSF_2.py` in
`79635540`). Angles optimized variationally with BFGS. Status: code is live and tested (`test_avo_*.py`), but the
manuscript draft says preliminary tests found no noticeable difference and it is not used in any reported sweep
(`docs/current_rough_draft.tex:1537`; `'avo': [False]` in the recorded grid). Treat as EXPERIMENTAL.

### 3.5 CSF/UCSF cache — ACTIVE

`csf_ucsf_cache.py`: `csf_cache_key`, `ucsf_cache_key`, `save_entries`, `load_entries`, `load_theta_summary`,
`file_fingerprint`. Content-addressed (FCIDUMP and sidecar bytes hashed), `.npy` + JSON manifest, never pickle.
`CACHE_VERSION = 2` (`970c2eaa`; v1 entries hold the old random pair order). The key does **not** include the
implementation of the angle code, so a code change in `per_csf_thetas.py` does not invalidate entries; such changes
add a key field instead (`en_csf_selfrow_clip`, bug ledger O-8).

### 3.6 Shot allocation without adaptation — ACTIVE (uniform) / LEGACY (priors)

In `main.py`: uniform `shots // n_states` (`main.py`); `calculate_optimal_sample_allocation` (`--clairvoyant`,
uses exact FCI; `main.py`); `estimate_optimal_sample_allocation_exp` (`--approx_clairvoyance_exp`, `--exp_gamma`)
and `estimate_optimal_sample_allocation_boltzmann` (`--approx_clairvoyance_boltzmann`, `--boltzmann_beta`), whose
defaults come from fits in `notebooks/gamma_universality_N2_stretch_v3.ipynb` / `notebooks/fitting_models.py`.
The clairvoyant branch carries the bare comment `# didn't work` (`main.py`, added in `447ad428`); what did not
work is not stated (UNKNOWN). The priors are not used in the current study TOMLs.

### 3.7 Sampling — ACTIVE

`main.sample_from_csf` (`main.py`), `method="honest"`: multinomial draws from |c|² of a CSF/UCSF; determinants
are deduplicated on the fly by their integer key `sd[1][0]` (`main.py`).

### 3.8 Adaptive sampling — ACTIVE

`utils_sample_reallocation_optimized.py`:

| object | responsibility |
|---|---|
| `adaptive_sample` | R rounds; exploration/adaptation/wisdom budget split; round-by-round diagonalization; `round_history` and `round_summary`; optional `enrich_fn` (`--enrich_between_rounds`) |
| `ReoptScorerArgs`, `StateSnapshot`, `GlobalContext` | data passed to scorers |
| `make_en_scorer` | **oracle** EN score over the full unseen-determinant distribution of each state; `explicit_access_to_qsense_amplitudes` toggles probability weighting (`--no_explicit_access_to_qsense_amplitudes`) |
| `_make_en_bandit_core` | sliding-window (W) average + SW-UCB bonus (β); shared by the oracle-free scorers |
| `make_en_bandit_loo_scorer` | oracle-free "deflated PT"/MLE: closed form q_d = c_d²(h_dd−E0)/(1−c_d²) |
| `make_en_bandit_block_scorer` | oracle-free leave-out re-diagonalization of each state's latest batch |
| `make_en_bandit_loo_goodturing_scorer` | oracle-free, scores off Good–Turing singletons across cumulative draws |
| `make_pyci_diagonalizer` | incremental, warm-started PyCI ground-state solver kept in a closure |
| `pyci_to_interleaved_phase` | converts pyci (α-string then β-string) eigenvector signs to the interleaved convention of `utilcsf.Helm_between_SDs` |
| `P_MIN`, `COEFF_CUTOFF`, `DIV_GUARD` | numerical guards (`docs/adaptive_scorer_gauge_and_floors.md` §3) |

`--en_bandit_skip_unfunded` (`remember_only_the_good_times`) stops a zero-shot round from writing a 0 score into the
window. The scorers `product_space_en`, `string_novelty`, `diagonal` and the single `en_bandit` scorer are gone
(`8aa8a0a7`, `ce8462eb`, `0e80a8aa`) but still appear in `--adaptive_sampling_scorer`'s help text (`main.py`)
and in plot palettes (`notebooks/plot_n2.py`, `notebooks/plot_fe2s2.py`); passing them raises `ValueError`
(`main.py`).

`benchmark_parallelizations/utils_sample_reallocation_unoptimized.py` is the LEGACY pre-optimization version.

### 3.9 Spin completion — ACTIVE

`utilcsf.check_and_enrich_ucsf` (`utilcsf.py`): all C(k, n_up) same-M_s arrangements of a determinant's k open
shells, input first (rewritten in `caf1c0ae`). Applied once after sampling+dedup (`main.py`) or on the read path
(`main.py`). UCJ receives no spin completion by design (`sqdlab/PREFERENCES.md`†, "UCJ spin completion").

### 3.10 Diagonalization and spin diagnostics — ACTIVE

`main.py`: PyCI `fullci_wfn` + `sparse_op`, `op.solve(n=1, tol=--eigensolver_tol or 1e-9)`;
occupations assumed `(NELEC//2, NELEC−NELEC//2)` (comment: "this is lo-key a bug", `main.py`).
`main.compute_spin_expectation` prints `[SPIN]`. `--split_spins`: PySCF `selected_ci.kernel_fixed_space` over the
α×β product of sampled strings (`main.py`); not used in reported results
(`docs/current_rough_draft.tex:1125-1132`). There is **no spin targeting**: the lowest root of the subspace is
returned whatever its spin (`docs/investigations/2026-09-24_n2_stretched_wrong_spin_and_mp2.md`).

### 3.11 Post-sampling orbital rotation — ACTIVE

`orbital_rotation_utils.py`: `run_rotation_and_report` (shared by `main.py` and `standard_sqd.py`), `micro_casscf`,
`optimize_orbitals_for_sqd`, `get_generalized_fock`, `fixed_rdm_orbital_objective`, `extract_rdms_from_pyci`,
`rediag_in_rotated_frame`, `write_rotated_fcidump`, `pyci_spin_square`. Asserts the rotated energy does not exceed
the unrotated one. Flags `--rotate_orbitals`, `--rotation_gradient_method {fd,analytical}`, `--rotation_max_macro`.
`rotation_stderr_format.py`: stdlib-only formatter/parser of the `[ROTATION]` stderr line. Not implemented for
`--split_spins` or MS2≠0 (`main.py`, `main.py`).

### 3.12 Baselines — ACTIVE

- UCJ-SQD: `standard_sqd.py` (ffsim `UCJOpSpinBalanced` from T1/T2, sampling, PyCI; `--reps`, `--ccsd_preparation`,
  `--allow_nonconverged_ccsd`, rotation flags). `sqdlab/prepare_ucj.py` builds a CCSD bundle with the
  reference→input basis matrix C and the state is rotated back into the input basis before sampling
  (`docs/ucj_original_basis.md`†). Sweeps: `experiments/parameter_sweep_standard_sqd.py`.
- HCI: `experiments/fe2s2_hci_seed_comparison.py` (HF vs antiferromagnetic Néel seeds, PyCI and PySCF);
  `sqdlab/baselines.py` caches HCI curves.

### 3.13 Sweep orchestration — ACTIVE

| file | responsibility |
|---|---|
| `experiments/parameter_sweep_naive_grid_search.py` | grid expansion (`generate_parameter_grid*`, `build_param_ranges_from_args`), subprocess execution of `main.py` (`run_single_experiment`), stdout/stderr parsers (`parse_energy_from_stdout`, `parse_sds_from_stdout`, `parse_spin_info_from_stderr`, `parse_theta_tiers_from_stderr`), resume/dedup (`config_to_key`, `load_completed_configs`, `filter_pending_configs`), `--from-samples` post-processing (`matchmaker`, `generate_param_grid_from_samples`) |
| `experiments/ref_scripts/*.sh` | the launchers behind every existing sweep: `warmup_*` (fill UCSF cache), `*_sample_only_local.sh`, `*_pp.sh` |
| `experiments/run_step3_postprocess.py` | parallel `--from-samples` over replicate folders |
| `sqdlab/sweep.py` + `studies/*_important_reruns.toml` | orchestrator: one `[[experiment]]` per results directory, deterministic seeds shared by every method of a replicate, `sweep_manifest.jsonl`. The N2 and Fe2S2 re-run recipes (2026-09-30): en-csf and MP2 angles × exact PT with and without amplitude access, MLE and Good-Turing deflated PT, per-state seeding on. Run 2026-10-03: R = 3, 9, 12 everywhere; Fe2S2 EN-CSF experiments 10 replicates (MP2 5); window W = 3 for the bandit scorers in separate EN-CSF experiments (the window is part of the experiment name); uniform sampling in the Fe2S2 main experiments; exact PT with amplitude access only in replicates 1-5 at R = 3 and 9 (`amp_access = [false]` since). Resume is per configuration (the driver reads every JSONL in a results directory), so a longer `rounds` list runs only the new rounds and the pp stage skips processed samples. Directory names (2026-10-04): `[study] name_knobs` (opt-in; both studies use senset, angles, window, enrich_between_rounds, enrich, split_spins, pp_rot) names an experiment by those knobs only and drops the systems list, e.g. `fe2s2_CASSCF_sen6-8-10+8-10_angles-en-csf_window1_noenrichrounds_enrich_nosplitspins`; the existing directories were moved, old to new in `<sweep_root>/RENAMED_2026-10-04.json`. Runs link by file basename, so moving a directory keeps resume and loading intact |

Directory layout: `<experiment>/<group>/replicate_<N>/<method>/Results_<tag>_stretch/[pp_<label>/]` (`sqdlab/layout.py`
docstring). Sweep outputs under `experiments/N2_sweep/`, `experiments/Fe2S2_sweep/` are gitignored except for
force-added analysis scripts (`372902de`).

### 3.14 Analysis and reporting

- `sqdlab/` (ACTIVE): `registry.py` (single source of truth for knobs/methods), `config.py`, `load.py`,
  `references.py` (FCI per FCIDUMP, frame identity by integrals), `analysis.py`, `stats.py`, `benchmark.py`,
  `ablate.py`, `diagnose.py`, `rounds.py`, `power.py`, `figures.py`, `tables.py`, `parity.py`, `report.py`
  (`python -m sqdlab.report studies/<s>.toml`), `inventory.py`. Output (not tracked): `results/<s>/previous_data/` (the original runs, `studies/<s>.toml`) and `results/<s>/important_reruns/` (the re-runs, `studies/<s>_important_reruns.toml`), whose `unrotated/` subfolder is the `--energy before` view.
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
  dash-dot everywhere (bars: plain, `//`, `xx`), UCJ-SQD solid black, HCI dotted. UCJ legends annotate the reps that won at each budget and state the CCSD convergence
  status (`load.ccsd_status`: the preparation-metadata flag, else the `<FCIDUMP>_run.log` beside the FCIDUMP, else "not recorded").
  The wrong-spin heatmap reads `csv/spin_fractions.csv` (`diagnose.spin_fractions`); the theta-tier and state-allocation figures are gone
  (the state-allocation CSV remains). The tables `top_configurations`, `theta_tiers` and `runtime_by_rotation` and their CSVs were removed
  2026-10-03 (the theta-tier counts stay in the raw run CSVs). The seniority-weight caption is built from `dmrg.describe`.
- Notebooks (LEGACY for figures, per `docs/sqdlab_analysis_coverage.md`†): `notebooks/*.ipynb` with helpers
  `plot_fe2s2.py`, `plot_n2.py`, `plot_adaptive.py`, `plot_style.py`, `sweep_loading.py`, `fitting_models.py`,
  `adaptive_sampling_lib.py`, `latex_formating_utils.py`, `utils_comparing_prob_dist.py` (`FCIAnalyzer`, imported
  by `main.py` for `--clairvoyant`), `fe2s2_generate_tables_manuscript.py`.
- `experiments/analyze_param_sweep_results.py`: LEGACY analysis of the earlier sweep generation.

### 3.15 Physics primitives — ACTIVE

`utilcsf.py` (4458 lines): `Helm_between_SDs` (Slater–Condon, interleaved spin-orbital order, `:1694`),
`Helm_between_CSFs`, `energy_SD`, `construct_Hmat_CSFs_paral_triu`, `overlap_CSFs`, `obt_phys_spatial_to_spin`,
`tbt_phys_spatial_to_spin`, generator/U-matrix helpers. `utils_ferm.py`: occupation-vector and fermion-operator
helpers (`get_on_idx`, `get_S_squared`, …).

### 3.16 Prototypes and investigations — EXPERIMENTAL

| file | what it is | status |
|---|---|---|
| `framesqd.py` | generalized eigenproblem over several rotated frames (`sqd_eigenvalue_problem`, `find_noci_rotations`, `find_complex_orbital_rotations`) | imported by nothing on the production path; last touched `83911cf9`; purpose beyond the docstrings UNKNOWN |
| `sqd.py` | `expected_unique(p, n)` | used only by `main.sample_from_csf`'s non-default `method="pick_top"` branch (`main.py`); production runs use `"honest"` |
| `study_amplitudes/three_state_theta_probe.py` | numbers for `docs/three_state_theta_alternative.tex` | set aside (see negative results) |
| `study_amplitudes/generate_qsense_states*.py`, `get_ucj_distribution.py` | save states/amplitudes instead of regenerating | LEGACY per `60defde6` |
| `experiments/N2_sweep/n2_pair_amplitude_investigation/{generate,compare}_angle_conditions.py`† | computes every angle scheme on identical rows (`docs/pt_angles_reference_choice.md` §7) | investigation |
| `notebooks/on_picking_a_good_reference_state{,_v2}.ipynb`† | FCI/DMRG references for judging `psi_ref` | investigation; some cells stale |

### 3.17 Benchmarks — ACTIVE (auxiliary)

`benchmark_parallelizations/`: `benchmark_csf_generation.py`, `benchmark_select_ia_pairs*.py`,
`effect_of_parallelism_benchmark.py`, `bench_reallocation.py` (checks the incremental diagonalizer against
`sparse_op.matvec`), `legacy_serial_implementations.py` (serial baselines).

### 3.18 Legacy and deprecated code

| item | evidence |
|---|---|
| `experiments/legacy/{prepare_UCSF.py,run_qsense.py,run_fe2s2_sweep.sh,warmup_fe2s2_cache.sh}` | moved in `60defde6`, `44a115c7`, `4adebeed` |
| `main.fcidump_to_utilcsf` / `--orbene_source broken` | "deprecated HF reconstruction" warning (`main.py`), yet declared for Fe2S2 MP2 re-runs |
| `--orbene_source diag_h1` | DeprecationWarning in `fcidump_orbene.py` |
| `--theta_ref_hf`, `build_hf_reference_state` | deprecated in `d5f0eabf` |
| `--supplement_en_by_mp2` | kept only to reproduce pre-existing runs (`main.py`) |
| `sqdlab/legacy/` | "Temporary. Delete this package …" (`sqdlab/legacy/__init__.py`) |
| `fcidump_test.dat`, `rotated_FCIDUMP_*` | written by `test_avo_simple.py` into the working directory, and by `--rotate_orbitals` next to sweep results; both ignored |

---

## 4. Public entry points

| command | purpose |
|---|---|
| `python main.py FCIDUMP lowest_mo_csf highest_mo_csf lowest_mo_ucsf highest_mo_ucsf [flags]` | QSENSE-SQD run (`make_parser`, `main.py`) |
| `python standard_sqd.py FCIDUMP T1 T2 [--reps --shots --ccsd_preparation …]` | UCJ-SQD baseline |
| `python make_fcidump_and_ccsd.py <prefix> --mol … | --fcidump_file …` | Hamiltonian + CCSD generation |
| `python hamiltonians/generate_fcidump_sweep.py …` | Hamiltonians over geometries |
| `python experiments/parameter_sweep_naive_grid_search.py …` | grid sweeps of `main.py`, resume, `--from-samples` |
| `python experiments/parameter_sweep_standard_sqd.py …` | grid sweeps of `standard_sqd.py` |
| `python -m sqdlab.sweep studies/<s>_important_reruns.toml <exp> [--dry-run]` | orchestrator; `--dry-run` prints the plan |
| `python -m sqdlab.report studies/<s>.toml [--compile-tex] [--only power]` | regenerate figures/tables |
| `python -m sqdlab.inventory studies/<s>.toml` | data audit |
| `python -m sqdlab.prepare_ucj FCIDUMP --reference {hf,input}` | CCSD bundle for UCJ |

`main.py` I/O contract: last stdout line is the energy float; `===== unique SDs ======` blocks carry the
determinant counts the sweep parses; stderr carries `[TIMING]`, `[SPIN]`, `[THETA]`, `[ROTATION]`. Exported files:
`sampled_sds_*.txt`, `shot_allocation_*.txt`, `round_history_*.csv`, `round_summary_*.csv`,
`pair_amplitude_pool_*.csv`, `csf_pair_selection_*.csv` (15 fields, `main.write_csf_pair_selection`).

---

## 5. Conventions that cross files

- **Determinant sign gauge.** `utilcsf` uses interleaved spin orbitals (α0 β0 α1 β1 …); PyCI and PySCF use α-string
  then β-string. Any code mixing a PyCI vector with `Helm_between_SDs` must apply `pyci_to_interleaved_phase`
  (`docs/adaptive_scorer_gauge_and_floors.md` §1).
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
  `direct_spin1` solve gives a spin-contaminated root 4.6 µHa higher (`docs/investigations/2026-09-15_adaptive_scorer_gauge_and_approximate_scorers.md`).

---

## 6. Tests and reference checks

| test file (count) | covers |
|---|---|
| `test_CSF_generation.py` (31) | seniority targeting, `l_single_spin_coupling`, `--seniorities` equivalence |
| `test_select_ia_pairs_parallel.py` (63) | parallel pair selection vs serial |
| `test_avo_simple.py` (1), `test_avo_less_simple.py` (2) | AVO pipeline end to end (`test_avo_general_cases.py` contains no tests) |
| `test_en_amplitudes.py` (8) | EN pair amplitudes |
| `test_per_csf_thetas.py` (30) | tiers, donor seeding, supplement flag, the psi_ref self-row cap |
| `test_scorer_gauge.py` (5) | Helm = D·H_pyci·D, oracle and LOO against pyci-only references, failed mid-run solve |
| `test_spin_enrichment.py` (19) | spin completion, between-round enrichment |
| `test_orbital_rotation.py` (23), `test_rotation_spin.py` (5) | rotation energy invariants, gradients, FCIDUMP round trip, spin |
| `test_orbene.py` (12) | sidecar resolution; pool independent of orbene for en-csf/uniform |
| `test_csf_ucsf_cache.py` (9) | cache keys and round trip |
| `test_ucsf_pair_order.py` (3) | deterministic UCSF pair order |
| `test_per_state_seeding.py` (7) | per-state RNG streams: independence from other states' shots, nesting across budgets, plumbing |
| `test_adaptive_sampling_defaults.py` (1) | `main.py` and the sweep driver share the adaptive defaults |
| `test_read_path_dedup.py` (5) | read-path determinant keys (`6efe9a0d`) |
| `test_ucj_input_basis.py` (11) | UCJ state rotated to the input basis (H4 energy to 1e-11) |
| `test_sweep_en_csf.py` (29) | sweep-driver parsing and config keys |
| `test_sqdlab_*.py` (162 total) | registry, layout, loading, stats, power, tables, sweep planning, review regressions |


---

## 7. Unknowns

- Purpose and status of `framesqd.py`.
- What "didn't work" refers to at `main.py`.
- Why `product_space_en`, `string_novelty` and `diagonal` scorers were removed ("removed useless scoreres",
  `8aa8a0a7`; no measurements recorded).
