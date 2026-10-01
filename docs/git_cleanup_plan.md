# Git cleanup plan (Phase B), 2026-09-30

## Outcome (2026-09-30)

Executed. `main` = 16 commits on top of `6efe9a0d`, each green in a clean checkout; parity runs (en-csf 2.50 and
1.10 A, MP2 2.50 A, uniform 1.10 A, adaptive en-csf 1.10 A) identical to this branch: same UCSF cache keys, byte-identical
cached UCSFs, same energies and determinants.

| commit | topic |
|---|---|
| `09266bee` | en-csf psi_ref from the sampled space; `discarded` tier; 15-field rows |
| `23771828` | en-csf pool not pruned by MP2 magnitude |
| `9dc0bb0d` | seniority-2 spin enrichment fix; optional completion between rounds |
| `12796cb0` | uniform pi/4 angles |
| `d599f783` | psi_ref self-row cap |
| `970c2eaa` | deterministic UCSF pair order; CACHE_VERSION 2 |
| `22c2bbba` | orbital-energy policy |
| `518d7fd1` | <S^2> before/after rotation |
| `fe28270f` | utilcsf documentation (AST-identical) |
| `d387c418` | adaptive defaults: exploration 0, adaptation 1, W 1, beta 0 |
| `f270c921` | `--per_state_seeding`, wired through the driver; `docs/per_state_seeding.tex` |
| `cceb33d7` | raw run output, `.cube` files and ad hoc notebooks untracked |
| `4f876aa6` | RHF stability repair, SCF basin map, stabilized N2 and reopt Fe2S2 inputs |
| `d42d5eb8` | sqdlab (Python), studies (TOML), UCJ in the input basis, driver resume matching |
| `86fc37f4` | launchers sanitized; amplitude-ablation plot scripts |
| `eca96944` | investigation pages; architecture, ledger, negative results for main |

Departures from the plan above, all by decision on 2026-09-30:
- `--per_state_seeding` went to `main`, wired into the driver and sqdlab; the re-run recipes switch it on.
- The N2 and Fe2S2 re-run recipes were restricted by the user to en-csf and MP2 angles x {exact PT with and without
  amplitude access, MLE, Good-Turing}; uniform angles, UCJ, block leave-out, the uniform scorer and the robustness
  experiments were dropped from them.
- Tests that read the real studies skip when the sweep data is not checked out (`test_suite/study_data.py`); sqdlab's
  path checks stay strict.
- The repurposed launcher's "MP2 + broken" form only relabeled an en-csf `--from-samples` run (that mode takes the
  angle and orbital-energy sources from the sample records), so `main` has the restored en-csf launcher only; the
  as-run file is in snapshot A3 of this branch. `run_N2_HF_orbitals_mp2_energies_all_scorers.sh` (half-edited, runs
  uniform angles) is on this branch only.
- `docs/adaptive_scorer_gauge_and_floors.md` stays on `main` (code and tests cite it); the other two adaptive-scorer
  docs are on this branch under `docs/old_investigations/`.
- `results/`, the sqdlab `.md` files and the sqdlab/UCJ usage docs are on this branch only.
- Data under `experiments/` added on this branch in `0cea4b16` was untracked here (A4); it stays in history.

Plan only: nothing below has been executed. It implements `docs/git_cleanup_handoff.md` (Plan 2: archive + clean-main)
with the decisions the user gave after Phase A. Phase C runs one step at a time, re-checks `git status` before each step,
and keeps the full suite green in a clean worktree after each commit.

## 0. Answer: is the self-reference rule study still open?

No. It is closed with a negative result. The pre-registered rule (`study_amplitudes/selfref_rule_decision.py`,
output `experiments/N2_sweep/oracle_fci_angles/selfref_decision.md`, 2026-09-29 16:21) says **no rule passes**.
`mp2` fails all three criteria. `e0` (E_HF + MP2) and the diagnostic `e0` = E_FCI fail criteria (1) and (2):
there is no singlet in every seed from 1e5 shots, and neither beats the cap beyond the seed spread. The pi/4 cap (arm F)
stays. The handoff called it "open" for three reasons, all of which are paperwork:
1. The variants (`--theta_selfref_rule raw|mp2|e0`, `--theta_selfref_e0`, `--theta_selfref_rule_seed_only_old`) are still
   in `main.py`. They stay on the archive only.
2. The negative result is not yet in `docs/31_RESULTS__NEGATIVE_RESULTS.md`.
3. The follow-on paired comparison (`allocation_comparison.md`, 2026-09-30 00:37, `--per_state_seeding`) has results but no
   written conclusion. Its verdict table: the cap (F) beats MP2 (M) in most cells, and M wins at 2.50 A for 1e6-1e7 shots.

Items 2 and 3 are written up in the investigation pages (section 8) by quoting the stored tables. No new analysis.

## 1. Decisions already made by the user (2026-09-30)

| # | Decision |
|---|---|
| D1 | Infrastructure on clean-main is **Python and TOML only**: `sqdlab/*.py`, `studies/*.toml`, their tests, `pyproject.toml` (plus the already-tracked `uv.lock`, kept in sync). **Nothing from `results/`** goes on clean-main; all of `results/` is ignored there. The archive keeps the `results/` subset and sqdlab's `.md` files. (Revised 2026-09-30.) |
| D2 | Track the `qsense_amp_ablation_plots*.py` scripts on main. They live in `experiments/N2_sweep/` (2) and `experiments/Fe2S2_sweep/` (1), both gitignored, so they need `git add -f`. The other scripts there go on the archive only. |
| D3 | Markdown under `results/` (READMEs, diagnostics, parity/power reports) and in the experiment folders does not go on the clean branch. |
| D4 | Untrack all data files under `experiments/`: remove them from main's tip, unstage the 7,478 staged files, and add no new data to the archive. What the archive already committed stays in its history. Investigation pages pin data by path + sha256. |
| D5 | Docs: most go on the archive only, some go on both. Stale handoffs of closed investigations are updated with results, locations and regeneration commands before they are committed (section 8). |
| D6 | Infrastructure is committed and pushed last. |
| D7 | Notebooks stay on both branches, except clearly ad hoc ones, which go on the archive only (section 7). |
| D8 | The CSV/JSON files on main were inspected (section 6). All of them under `experiments/` are raw run output, so they get untracked. |
| D9 | Launchers are sanitized and committed to both branches (section 9). |
| D10 | `fcidump_test.dat` gets ignored. It is written by `test_avo_simple.py`. |
| D11 | Not raw data: notebooks with outputs; FCIDUMPs and their `.npy`/`.json`/`.txt` companions. |
| D12 | Alexey's files are left alone: 12 on origin/main, all notebooks or `t2.npy`. None are under `experiments/` data. |
| D13 | The oracle-angle, self-ref-rule and orthogonal-complement flags stay on the archive branch (already committed there in 0cea4b16/91b67583) and never go to main. |
| D14 | Adaptive-sampling defaults become `adaptation = 1`, `en_bandit_window = 1`, `en_bandit_beta = 0` in both `main.py` and the sweep driver (clean-main commit 10). |
| D15 | Push routes: clean-main goes straight to `origin/main` (fast-forward, never force). The archive branch and its tag are created and pushed to origin. |
| D16 | Both versions of the repurposed launcher are kept, committed and pushed: the en-csf original restored, and the MP2 + `broken` variant under its own name. |
| D17 | Untrack `hamiltonians/n2_sto3g_2.0_rhf_{2..9}.cube` (8 files, 54 MB of orbital-visualization grids written by `hamiltonians/utils_vis.py`); keep `utils_vis.py`. |
| D18 | `exploration` default = 0 (with D14). |
| D19 | Other agents are frozen (user, 2026-09-30). |
| D20 | `--per_state_seeding` goes to main, wired through the sweep driver (`--per-state-seeding true\|false`, forwarded, in the resume key) and the sqdlab registry (`per_state_seeding`, default off); the re-run TOMLs switch it on. Documented in `docs/per_state_seeding.tex` (both branches). Clean-main commit 10b, plus the registry and TOML part in commit 13. |

## 2. Questions that still need the user (my default in bold)

| # | Question | Default |
|---|---|---|

Also, unless you object: core commits follow the **history order**, not the handoff's order, because each intermediate
state then corresponds to one that really existed and cherry-picks conflict less. `current_rough_draft.tex` and
`manuscript_outdated_items.md` go on main. Phase C runs **tiny parity runs** (seconds, in the scratchpad) to prove the
clean branch reproduces the default code path (section 11).

## 3. Step 1: safety (before any commit)

1. The user asks every other agent to freeze. Then I re-check `git status` and compare it against fingerprint
   `7d71d9ac238bbc915460b52a71b9ac6aefcf9abb` (the `git status --porcelain --untracked-files=all | shasum` value from Phase A).
2. `git bundle create ../seniority-sqd-backup-2026-09-30.bundle --all`, then `git bundle verify`.
3. Tags: `backup/en-csf-psi-ref-space-consistency-2501ca2e`, `backup/main-259d027c`.
4. Save the index before touching it. `git write-tree` plus `git commit-tree` go to `refs/backup/staged-index-2026-09-30`,
   which keeps the 7,478 staged files, including the stale staged copies of the 720 re-modified ones. Then
   `git restore --staged -- experiments/N2_sweep`. That is index-only: working files are untouched, and they become
   untracked-and-ignored again. After this, a stray bare `git commit` can no longer sweep data in.

## 4. Step 2: the archive branch `archive/investigations-2026-09-30`

It is created at `2501ca2e` and never checked out in the shared tree. Commits are built with a temporary `GIT_INDEX_FILE`
(`read-tree` of the tip, `update-index`, `write-tree`, `commit-tree`, `update-ref`), and tests run in a detached worktree.

| Commit | Contents |
|---|---|
| A1 Snapshot uncommitted core and driver changes | `fcidump_orbene.py`, `select_ia_pairs_parallel.py`, `utilcsf.py`, `standard_sqd.py`, `orbital_rotation_utils.py`, `rotation_stderr_format.py`, `pyproject.toml`, `uv.lock`, both sweep drivers, `notebooks/compare_fe2s2_en_per_csf.py`, the 8 modified tests, `test_rotation_spin.py`. **Gate: the full suite passes in a clean worktree.** This repairs the broken tip. |
| A2 Snapshot sqdlab, studies and inputs | `sqdlab/` (all 38), `studies/` (6), `test_sqdlab_*` (12), `test_ucj_input_basis.py`, `scf_basin_map.py`, the Fe2S2 reopt inputs (3) and the N2 `..._ensure_local_HF_stability/` inputs (12), and the `results/` subset plus its `.md` files. |
| A3 Snapshot launchers as run | All modified and untracked `experiments/ref_scripts/*.sh`, exactly as they are (this is the replay record). |
| A4 Snapshot investigation code, figures and notebooks | `study_amplitudes/{allocation_comparison_report,selfref_rule_decision,validate_selfref_reproduction}.py`, the modified `oracle_fci_experiment.py`, the ignored N2_sweep scripts and notes (`-f`: 6 `.py`, 3 `.md`), the modified tracked N2_sweep files (4 `.py`, 4 `.md`, 22 figures), the 64 ignored figures, `on_picking_a_good_reference_state{,_v2}.ipynb`. Per D4, the 5 data files 0cea4b16 committed under `experiments/` (2 `results.jsonl`, 2 `ceilings.json`, `angle_condition_summary.csv`) are `git rm --cached` here. They stay in history; investigation page 4 pins them by sha256. |
| A5 Snapshot docs as they were | Every untracked doc, `docs/old_investigations/`, the 3 deletions, this plan and the handoff. |
| A6 Investigation pages; closed handoffs updated | Same page text as main commit 15. |
| A7 Launchers sanitized | Same as main commit 14, plus the archive-only launchers (section 9). |

Then: tag `investigations-2026-09-30` on A7, write `git bundle` again, and push the branch and the tag to origin (D15).
The branch is new on origin, so the push can't overwrite anything. Finally, point the shared working tree at the
archive **without touching files**: `git symbolic-ref HEAD refs/heads/archive/investigations-2026-09-30 && git read-tree HEAD`.
`git status` then shows only deliberately ignored or untracked data. Never `git switch` this tree to main: that would delete
the investigation files from disk.

## 5. Step 3: `clean-main` (a worktree at `../clean-main` cut from `origin/main` 6efe9a0d)

Every commit must pass the **full** suite in that worktree. `main.py` and `experiments/parameter_sweep_naive_grid_search.py`
are CRLF: edit them with byte-level tools and check `git diff --stat` for any whole-file rewrite.

### Stage 1: core (push 1)

| # | Commit | Built from | Tests |
|---|---|---|---|
| 1 | en-csf: draw psi_ref from the sampled CSF space; split `discarded` out of `pool`; seed the donor table with psi_ref; 15-field rows | squash of 259d027c + d5f0eabf + 752b740b + 9f6cb0d4 | the working tree's 15-field updates (`test_per_csf_thetas.py` except the self-ref-rule and oracle hunks, `test_avo_less_simple.py`), plus the `compare_fe2s2_en_per_csf.py` column note |
| 2 | en-csf: stop pruning the (i,a) pool by MP2 amplitude magnitude | 1080cab1 | existing |
| 3 | Fix seniority-2 spin enrichment; optional spin completion between adaptive rounds | caf1c0ae, whole. `--enrich_between_rounds` is a declared ablation knob, so it doesn't need splitting | its 19 tests |
| 4 | Add uniform pi/4 pair angles | 85592734. It is the third angle source of the re-run grid, so it's core, not a scaffold | existing |
| 5 | en-csf: cap psi_ref's own pair angles at pi/4 (`clip_to_quarter_pi`); cache key field `en_csf_selfrow_clip` | the cap hunks of 0cea4b16 only (`per_csf_thetas.py`, `csf_ucsf_cache.py`, the THETA_COEF_THRSH doc) | its 4 cap tests and 1 key test |
| 6 | Deterministic UCSF pair order (`lowest_eigenpair`, `order_by_improvement`); `CACHE_VERSION = 2` | working-tree `select_ia_pairs_parallel.py` + the version hunk of 2501ca2e | `test_csf_ucsf_cache.py` version hunk |
| 7 | Orbital-energy policy: `auto` needs a sidecar, `diag_h1` deprecated | working-tree `fcidump_orbene.py` + the orbene hunks of 2501ca2e in `main.py` | `test_orbene.py`, the `source="diag_h1"` edits in 3 tests, `docs/mp2_orbital_energy_policy.md` |
| 8 | Report ⟨S²⟩ before and after the post-sampling orbital rotation | `orbital_rotation_utils.py`, `rotation_stderr_format.py` | `test_rotation_spin.py` |
| 9 | Document the utilcsf pair-excitation helpers (no behavior change; AST-identical, verified) | working-tree `utilcsf.py`, with the "`# why -1?`" note replaced by the answer or dropped | none |
| 10 | Adaptive-sampling defaults: adaptation 1, en_bandit_window 1, en_bandit_beta 0 (and exploration 0, D18), in `main.py` and the sweep driver (D14) | new edit. 5 launchers on origin/main omit at least one of these settings and so used the old driver defaults (adaptation 0.30, window 3, beta 1.0). In this same commit, each gets the old value written in for every setting its scorers actually use, so they still run exactly what they ran. The 3 untracked launchers in the same situation get the same treatment in commit 14. | one small test that the driver's and `main.py`'s defaults agree |

What never lands on main: `oracle_fci_angles.py` and `--oracle_fci_angles`, the `--theta_selfref_*` variants,
`--theta_ref_excludes_sampled_spin_coupling`, `--per_state_seeding` (unless Q1 says otherwise), `study_amplitudes/*`
and `test_oracle_fci_angles.py`. `6efe9a0d` (the dedup fix and its 5 tests) is already there.

### Stage 2: hygiene (also in push 1)

| # | Commit |
|---|---|
| 11 | Stop tracking raw run output under `experiments/`; drop ad hoc notebooks; ignore test litter and all of `results/` (section 6 and section 7 lists; `.gitignore` additions; the 3 adaptive-scorer docs leave main and return as investigation page 1). |

### Stage 3: infrastructure, last (push 2). Python and TOML only (D1)

| # | Commit | Contents |
|---|---|---|
| 12 | Hamiltonian generation: RHF stability repair, SCF basin map, stabilized N2 and re-optimized Fe2S2 inputs | af853509, `scf_basin_map.py`, the 15 Hamiltonian input files (these must land before `studies/`, because `load_study` checks that each FCIDUMP exists) |
| 13 | sqdlab: sweep orchestrator and report pipeline; studies; UCJ in the original input basis | `sqdlab/**/*.py` (no `.md`), `studies/*.toml` (6), `test_sqdlab_*` (12), `test_ucj_input_basis.py`; driver resume matching (`--match-seed`, orbene and sample file in the resume key, non-zero exit) plus its test; `standard_sqd.py` and `parameter_sweep_standard_sqd.py` (these import `sqdlab.prepare_ucj`); `pyproject.toml` (statsmodels, scienceplots, block2) with `uv.lock` kept in sync. **One test change is required:** `test_h2o_legacy_layout_loads_and_every_experiment_gets_one_raw_table` reads `experiments/H2O_compare_all` from disk and has no skip guard, so it gets the same `pytest.skip("no sweep data checked out")` guard `test_sqdlab_layout.py:105` already uses. Any other test that needs on-disk data or `results/` gets the same guard, found by running the suite in the clean worktree. |
| 14 | Experiment launchers (sanitized, both versions of the repurposed one) and the QSENSE amplitude-ablation plot scripts | section 9; the 3 `qsense_amp_ablation_plots*.py` via `-f` |
| 15 | Docs and investigation index | the "both" docs (section 8) plus `docs/investigations/*.md` (7 pages) pointing at tag `investigations-2026-09-30` |

## 6. Data already on origin/main: what gets untracked in commit 11 (`git rm --cached`; files stay on disk)

All 271 CSV/JSONL files under `experiments/` are raw sweep output: one row per run or seed. None of them is config or
input. Code does not read them, except that `studies/h2o.toml` and one sqdlab test load `H2O_compare_all`, and the
driver's default cache path names a folder. Notebooks read them, and those notebooks keep their saved outputs.

| Path | Files | Size |
|---|---|---|
| `experiments/claivoyance_and_its_approximations/*.zip` | 1 | 47.7 MB |
| `experiments/H2O_compare_all/` | 87 | 8.5 MB |
| `experiments/N2_compare_all/` | 69 | 4.4 MB |
| `experiments/N2_compare_all_new_orbenes_and_rotated/` (CSV/JSONL only) | 27 | 3.9 MB |
| `experiments/Fe2S2_compare_all_new_orbital_rotations_run/` | 9 | 1.3 MB |
| `experiments/Fe2S2_{sen_up_to_6,sen8,sen10_v3,post_process_restricted_sen,20260711_sen8-10_adaptive_sweep}/` | 25 | 1.0 MB |
| `experiments/Fe2S2_pair_amplitude_investigation/*.csv` | 1 | 0.4 MB |
| `experiments/{standard_sqd_results,standard_sqd_results_rotated,FeS2}/` | 53 | 0.2 MB |
| `hamiltonians/n2_sto3g_2.0_rhf_*.cube` (D17) | 8 | 54.0 MB |

These stay: `hamiltonians/**` FCIDUMP/npy/json/txt/out (D11), `test_suite/*.dat` fixtures, `.devcontainer`/`.vscode` JSON,
and `experiments/Figures/*.png` (figures, not data). The old history keeps every removed file, because we never
force-push, so `.git` does not shrink.

`.gitignore` additions: `fcidump_test.dat`; `experiments/**/*.jsonl`, `experiments/**/*.csv`, `experiments/**/*.zip`;
`/results/` (all of it, D1); `hamiltonians/*.cube` (D17).

## 7. Notebooks

**Removed from main's tip (archive only)**, all clearly ad hoc and none referenced by the manuscript draft:
- `experiments/N2_new_new/afhic.ipynb` and `experiments/N2_new_new_old/afhic.ipynb` (untitled duplicates).
- `experiments/ad_hoc_notebooks/{csf_sampling_tests,custom_hamiltonians,h2_example,py_ci_tests}.ipynb`.
- `notebooks/{fe2s2,n2_1_10}_adaptive_scorer_investigation.ipynb` (go to investigation page 1).
- `notebooks/adaptive_no_oracle_smome_tests.ipynb`, `notebooks/test_self_contained_fcidump_reader_no_orbenes.ipynb`,
  `notebooks/h2o.ipynb` (3-cell stub).
- `hamiltonians/what_is_going_on_n2_s0_sto.ipynb`, `hamiltonians/Fe2S2/FFP/whats_going_on_improved_improved.ipynb`,
  `hamiltonians/Fe2S2/FFP/RHF_vs_ROHF.ipynb` (orbene/SCF diagnostics behind the orbene policy).
- Never added to main: `notebooks/on_picking_a_good_reference_state{,_v2}.ipynb` (go to investigation page 2).

**Kept, but your call:** `experiments/ad_hoc_notebooks/negative_control.ipynb`, because
`31_RESULTS__NEGATIVE_RESULTS.md` cites it and the draft mentions a negative control. Also kept are several superseded
versions you may want to drop:
- `adaptive_sampling_final` vs `adaptive_sampling_latest`
- `gamma_universality_N2_stretch` vs `_v3`
- `benchmarks_2-8` vs `benchmarks_0-9`
- `fe2s2_2-8` vs `fe2s2_0-9`
- `fci_state_analysis` vs `_fixed`

**Untouched:** Alexey's 9 notebooks (D12) and every other paper or figure notebook.

## 8. Docs

| Doc | Branch | Before committing |
|---|---|---|
| `20_CODE__ARCHITECTURE.md`, `21_CODE__BUG_LEDGER.md`, `31_RESULTS__NEGATIVE_RESULTS.md` | both | They still link `docs/old_investigations/en_csf_theta_selfref_investigation_handoff.md`, which has moved, so repoint them to the investigation pages. The main copy describes main's code only (no oracle or self-ref flags). The ledger gets clean-main hashes. Negative results gets the self-ref rule study and the saddle vs stable frame findings. |
| `mp2_orbital_energy_policy.md` | both | lands with commit 7 |
| `ucj_original_basis.md`, `sqdlab_usage.md`, `sqdlab_analysis_coverage.md` | archive | infrastructure docs; clean-main gets only Python/TOML infrastructure (D1) |
| `pt_angles_reference_choice.md`, `fe2s2_frame_comparison.md`, `three_state_theta_alternative.tex` | both | check against the final code (the cap) |
| `current_rough_draft.tex`, `manuscript_outdated_items.md` | both | none |
| `sqdlab/PLAN.md`, `sqdlab/PREFERENCES.md` | archive (D1) | PLAN.md status line: orchestrator and figure revision done, with pointers |
| `sqdlab_orchestrator_handoff.md`, `sqdlab_handoff_2026-09-29.md` | archive | closed; add a status header ("done; lives in `sqdlab/`; regenerate with `python -m sqdlab.report studies/<s>.toml`") |
| `sqdlab_adversarial_review.md`, `full_rant_on_PT_angles.tex`, `sqdlab/PLAN_2026-09-26_original.md`, `git_cleanup_*.md` | archive | none |
| `n2_stretched_spin_and_mp2_handoff.md`, `old_investigations/*` (4) | archive; rewritten as pages below | |

**Investigation pages**, `docs/investigations/<date>_<name>.md`, on both branches. Each has:
- the question, protocol, headline numbers (copied from the stored reports, not recomputed), decision and small figures;
- the exact reproduce commands and `git checkout investigations-2026-09-30`;
- a data manifest (path, sha256, generating commit).

The pages:
1. `2026-09-15_adaptive_scorer_gauge_and_approximate_scorers` (the 3 old adaptive-scorer docs, the 2 scorer notebooks)
2. `2026-09-23_en_csf_reference_state_and_donor_coverage` (old self-ref handoff, the reference-state notebooks)
3. `2026-09-24_n2_stretched_wrong_spin_and_mp2` (stable-HF Hamiltonians, the 2.50 A triplet failure, why MP2 worked)
4. `2026-09-29_oracle_fci_angles_saddle_vs_stable_frames` (includes the angle-condition comparison and the
   orthogonal-complement reference `--theta_ref_excludes_sampled_spin_coupling`)
5. `2026-09-29_psi_ref_self_row_rule_study` (none pass; the cap stays)
6. `2026-09-30_paired_allocation_mp2_vs_en_csf_vs_uniform` (per-state seeding; the verdict table)
7. `2026-09-27_n2_en_bandit_goodturing_and_qsense_amp_ablations` (the N2_sweep ablation sweeps and their archive-only scripts)

## 9. Launchers: sanitization rules

1. **D16:** restore the repurposed launcher and give the MP2 variant its own name; both are committed and pushed. The only real syntax defect
   (`METHODS=(en_bandit_loo en_bandit_loo_goodturing, en)`) is fixed in the variant.
2. **Explicit method knobs.** Every launcher passes every method knob it relies on, with the value it was run with.
   Then the default reconciliation (section 10) can never change what a launcher runs.
3. **Typo renames** (`git mv`; nothing references them):
   - `run_ne_HF_orbitals_uniform_angles_{pp,sample-only}.sh` → `run_n2_HF_orbitals_uniform_angles_{pp,sample_only}.sh`
   - `run_n2_HF_orbitals_sweep_local_samole_only.sh` → `run_n2_HF_orbitals_sweep_sample_only_local.sh`
4. **Comments match behavior.** Keep the psi_ref wording already corrected in the working tree, and check it everywhere.
5. **Deprecated values stay where the data was produced with them.** For example, `--orbene-source diag_h1` in 31
   launchers: it only warns, and changing it changes UCSF cache keys. Each gets a one-line comment saying why.
6. **A static check** (run in Phase C, not committed): `bash -n`, and every `--flag` a launcher emits exists in that
   branch's driver.
7. **Archive only:** any launcher that needs a flag main does not have. With today's defaults, that is none. If
   `--theta_ref_hf` or `--supplement_en_by_mp2` are later removed (section 10), it becomes the 4 `*_hf_ref_*` and 3
   supplement launchers.

## 10. CLI: pruning `main.py`, and mismatches with the sweep driver

**Not brought to main**, so no code change is needed: `--oracle_fci_angles`, `--theta_selfref_rule`,
`--theta_selfref_e0`, `--theta_selfref_rule_seed_only_old`, `--theta_ref_excludes_sampled_spin_coupling`, and
`--per_state_seeding` (Q1). After that, main.py and the driver expose the same flag set. Today, main.py has these 5
flags the driver never emits.

**Suggested follow-up, not part of this cleanup.** These flags are already on origin/main, so removing them changes
behavior on shared main and belongs in its own PR:
- `--theta_ref_hf`: deprecated. It gives the same psi_ref as `--theta_ref_seniority 0` in canonical-HF frames, and its path
  lacks a real determinant index.
- `--supplement_en_by_mp2`: only restores the pre-2026-09-22 MP2 pool fallback.

Both matter only for replaying old data, which the archive covers. The sqdlab registry keeps parsing them from legacy
records. **Keep:** the clairvoyance family (6 flags, paper), `--avo`, `--no_pairs`, `--sen_greater_than`, `--export_*`,
the rotation flags, `--eigensolver_tol` and `--cache_dir`.

**Default mismatches** (main.py / sweep driver / sqdlab encoder):

| Knob | main.py | driver | sqdlab |
|---|---|---|---|
| exploration | 0.05 | 0.05 | 0.0 |
| adaptation | 0.95 | 0.30 | 1.0 |
| en_bandit_window | 1 | 3 | set per study |
| en_bandit_beta | 0 | 1.0 | 0.0 |
| max_seniority | 4 | 2 | per study |
| adaptive scorer | none | `diagonal` | per study |
| split_spins | off | grid `true,false` | false |
| enrich_samples | off | grid `false,true` | true |

The driver always forwards explicit values, so its defaults (not main.py's) decide what legacy launchers ran. The
recorded JSONL configs carry the actual values, so old data stays interpretable.

**Reconciliation in this cleanup (clean-main commit 10, D14):**
- adaptation 1, en_bandit_window 1, en_bandit_beta 0, and exploration 0 (D18), in both `main.py` and the driver;
- the launchers that relied on the old driver defaults get those values written in explicitly;
- one test asserts that `main.py` and the driver agree.

The remaining rows (max_seniority, adaptive scorer, and the two-value `split_spins`/`enrich_samples` grids that silently
double a sweep) are left as they are unless you want them in the same commit.

**Naming differences:**

| Driver | main.py |
|---|---|
| `--explicit-access-to-qsense-amplitudes true/false` | `--no_explicit_access_to_qsense_amplitudes` |
| `--orbene-input` | `--mo_energy_file` |

Leave these names as they are, because renaming breaks recorded commands and legacy parsing. Instead, document the
mapping in the driver's `--help`.

## 11. Verification

- **Per commit:** full suite in the clean worktree, green, and `git status` of the shared tree re-checked.
- **Parity check before push 1** (tiny runs in the scratchpad, fixed seed, a few thousand shots on the N2 1.10 A 10o10e
  minimal example):
  - `main.py` with en-csf (sen-0 ref), mp2 (sidecar) and uniform, on the clean-main tip and on the archive tip.
  - Compare the UCSF cache keys (string equality), the cached UCSF arrays (byte equality) and the final energies (exact).
  - This proves that leaving out the investigation code did not change the default path or orphan existing caches.
- **Replay check before push 2:** for every investigation page, from an archive worktree, re-run the table generators
  against the on-disk data and diff the output against the stored reports:
  - `selfref_rule_decision.py` → `selfref_decision.md`
  - `allocation_comparison_report.py` → `allocation_comparison.md`
  - `compare_angle_conditions.py`, and the oracle stage-2 report
  - Commands that run SQD itself are only dry-run.

## 12. Push protocol

- **Push 1:** stage 1 and stage 2 (commits 1–11), straight to `origin/main` (D15).
- **Push 2:** stage 3 (commits 12–15), straight to `origin/main`.
- Both pushes are fast-forward only, never force. Before each one I stop once, show the commit list and the test results, and wait for your OK. The archive branch and tag are pushed when they're done, without a stop (D15).
- After each push: fast-forward local `main`.
- After push 2 and your confirmation:
  - delete local branch `en-csf-psi-ref-space-consistency` (the backup tag stays);
  - delete `refs/recovery/*` (Phase A showed no unique source in them; the bundle keeps them anyway);
  - delete `refs/codex/*`.
