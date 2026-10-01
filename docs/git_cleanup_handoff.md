# Handoff v2: build a clean `main` from a messy multi-agent repo (Plan 2: archive + clean-main)

> **Status (2026-09-30): executed.** Plan, decisions and outcome: `docs/git_cleanup_plan.md`.

You take over `seniority-sqd` (scientific code: SQD with Q-SENSE seniority states; see
`docs/20_CODE__ARCHITECTURE.md`, `docs/21_CODE__BUG_LEDGER.md`, `docs/31_RESULTS__NEGATIVE_RESULTS.md`,
`docs/current_rough_draft.tex`, `sqdlab/PLAN.md`). Several agents (Claude and Codex) edited ONE shared working
tree for weeks. Your job is **git only**: no new science, no production sweeps (the user runs those), no
pushes without asking. Read `MEMORY.md` first. The user's priorities: **simplicity, rigor, replicability**; they
do NOT want "a million small ad hoc investigation scripts" on main, but must not lose the ability to replicate
any result; no over-engineering; long self-describing names, no short aliases.
don't commit any raw data to the main branch, uncommit any raw data that is already committed, and do not push any commits to the shared repo without explicit user approval. 

Do the phases in order and STOP for the user after A and after B.

## The chosen strategy (Plan 2)
Two branches plus a tag, not many branches:
1. `archive/investigations-<date>`: EVERYTHING preserved exactly as it is now (current tip + snapshot commits of
   all remaining uncommitted source). Never merged, tagged, optionally pushed. It is the replicability
   insurance.
2. `clean-main`: cut from `origin/main`, built in a SEPARATE worktree (`git worktree add ../clean-main -b
   clean-main origin/main`) so the dirty working tree is never disturbed and each commit can be tested in
   isolation. It receives only core + infrastructure, as a few single-topic commits, each green. Push it as a
   fast-forward to `origin/main` only after the user approves.
Investigations stay off main: each gets one page `docs/investigations/<date>_<name>.md` (question, protocol,
headline numbers, decision, small figures, exact reproduce commands, `git checkout archive/...`, data manifest
with path + sha256 + generating commit) and a graduation rule: a script moves onto main only if a number or
figure in the paper depends on it, and then as a `studies/*.toml` + tests, not a loose script.

## Phase A: re-verify everything below, then explain it back to the user in plain words
State written 2026-09-30 15:43; other agents may still be editing. Re-run the commands, flag discrepancies,
explain (a) branches, (b) committed vs uncommitted, (c) workstreams, then wait for confirmation.

### Verified state
- `origin = git@github.com:aleksey-uvarov/seniority-sqd.git`: a **collaborator's shared repo**; user is
  `Rodri-rf`. Never force-push.
- `origin/main` = `6efe9a0d` (dedup-key fix + 5 tests, pushed 2026-09-29). Local `main` = `259d027c`: 1 ahead /
  1 behind (diverged); its extra commit is superseded.
- `en-csf-psi-ref-space-consistency` (checked out) = `2501ca2e`, never pushed: `0529ddf4` + 11 commits + 2 merges,
  lacks `6efe9a0d` (identical change already inside `0cea4b16`). It contains two side branches that were merged
  and deleted: `claude/en-csf-pool-generation-bug-222e3f` (`1080cab1`, `af853509`) and `enrich-spin-completion`
  (`9f6cb0d4`, `caf1c0ae`).
- Commits and what they are (confirm with `git show --stat`):
  `1080cab1` CORE pool not pruned by MP2 magnitude | `259d027c` CORE-churn (superseded) | `d5f0eabf` CORE psi_ref
  from sampled space + `discarded` tier + donor seeding + 15-field CSV | `752b740b` docs of it (squash) |
  `af853509` INFRA RHF stability repair (Hamiltonian generation) | `9f6cb0d4` INFRA glue for d5f0eabf (squash) |
  `caf1c0ae` MIXED: enrichment fix (CORE) + opt-in `--enrich_between_rounds` (INFRA) + 19 tests | `85592734`
  EXPERIMENT SCAFFOLD `uniform` pi/4 source | `0cea4b16` MIXED, 69 files: oracle-FCI angles, `clip_to_quarter_pi`
  self-row cap (CORE, ~60 lines), dedup fix, `--theta_ref_excludes_sampled_spin_coupling`, 38 figures, drivers |
  `91b67583` `--theta_selfref_rule {raw,cap,mp2,e0}` + `--per_state_seeding` (main, per_csf_thetas,
  utils_sample_reallocation_optimized, csf_ucsf_cache) | `2501ca2e` orbital-energy-policy hunks in main.py +
  `CACHE_VERSION = 2`.
- **HEAD (`2501ca2e`) is BROKEN** (verified in a clean worktree): 5 failed + 28 errors (207 passed). Cause:
  committed `main.py` passes `source=orbene_source` to `fcidump_to_utilcsf`, but `fcidump_orbene.py` at HEAD
  does not accept it; `CACHE_VERSION = 2` refers to the pair-order change in `select_ia_pairs_parallel.py`,
  also uncommitted. The working tree passes 432 (3 skipped). Never push this tip.
- Working tree (applies to the checked-out branch): staged 7,478 (all pre-staged N2_sweep data, none source);
  modified 784 (21 outside `experiments/`); deleted 3 docs; untracked 2,274.
  Modified core/source, not yet committed (other workstreams): `fcidump_orbene.py`, `select_ia_pairs_parallel.py`
  (deterministic UCSF pair order: a core bugfix all UCSF data depends on), `utilcsf.py`, `standard_sqd.py`,
  `orbital_rotation_utils.py`, `rotation_stderr_format.py`, `pyproject.toml`, `uv.lock`, both sweep drivers,
  `notebooks/compare_fe2s2_en_per_csf.py`, 7 `ref_scripts/*.sh`, 9 test files (incl. 15-field schema updates,
  `test_csf_ucsf_cache.py` mixing the CACHE_VERSION test with oracle tests). Deleted docs:
  `HouseMD_approximate_scorers.md`, `adaptive_scorer_gauge_and_floors.md`,
  `adaptive_scorer_investigation_handoff.md` (they live on untracked under `docs/old_investigations/`).
  Untracked infrastructure: `sqdlab/` (38 files), `studies/` (6 TOMLs), `test_suite/test_sqdlab_*` (12) +
  `test_rotation_spin.py`, `test_ucj_input_basis.py`, ~20 `docs/*`, 10 `ref_scripts/*.sh`, `scf_basin_map.py`,
  2 notebooks, `results/` (290 files, 282 MB of sqdlab output; not source).
  Untracked inputs: `hamiltonians/Fe2S2/CASSF_ROHF_orbenes/*reopt*` (FCIDUMP + 2 npy) and the N2 stable-HF
  Hamiltonians. **`studies/fe2s2.toml` declares the reopt frame (lines 29, 118, 143): they must land in the
  same commit series as `studies/`.**
  Untracked junk to decide on: `fcidump_test.dat`, `n2_output_*`, `n2_10o10e_check_*`, `.python-version`, h2 files.
  Investigation leftovers: `study_amplitudes/{allocation_comparison_report,selfref_rule_decision,
  validate_selfref_reproduction}.py` untracked; `oracle_fci_experiment.py` modified.
- **Git cannot see some source**: `/experiments/N2_sweep/` is gitignored (.gitignore:266). Ignored project source
  and small tables that need `git add -f` on the archive branch: `selfref_rule_angle_checks.py`,
  `selfref_rules/`, `angle_conditions/*/en_csf_selfrow_rule_*`, ~78 figures (`paired_*`, `selfref_rule_sqd_*`,
  `theta_selfref_rules_*`), `allocation_comparison*.md/.csv`, `selfref_decision.md`, `paired_*/results.jsonl`,
  `qsense_amp_ablation_plots*.py`, `en_bandit_goodturing_ablation_*.py`, `visualize_pair_amplitudes_n2_legacy.py`.
  Large data stays OUT of git: `samples/` 559 MB, `ucsf_cache/` 395 MB, paired runs 402+247 MB,
  `stable_HF/` 359 MB. Repo is 16 GB (`.git` 1.7 GB, `experiments/` 11 GB).
- Odd refs: `refs/recovery/merge-failure-{index,worktree}` (`41ebcf81`, `ae9a8fa1`) are 2026-09-24 snapshots of
  a ~6,700-file working tree; do not prune until the user confirms nothing unique is in them. `refs/codex/*`
  are harmless tool refs.

### Workstreams
A core bugfixes (pool prune, enrichment, dedup, UCSF determinism, orbene policy) | B en-csf algorithm (psi_ref
space consistency, self-row cap; rule study still open) | C infrastructure (`sqdlab/`, `studies/`, launchers,
Hamiltonian tooling) | D investigations (oracle FCI angles, stable vs saddle frame, self-ref rules, pair-amplitude
comparison, orthogonal-complement reference) | E docs.
Key D result for the investigation pages: saddle 2.50 A, HF psi_ref's own pi->pi* pairs had raw c2 = 1.37 (wrong
sign vs FCI), SQD ground state was a triplet for every shot count to 1e7; capping at pi/4 finds the singlet from
1e5; oracle angles reach ~0.8-0.9 mHa at 1e7. Stable frame is a DIFFERENT 10o/10e problem (FCI -108.72671532 vs
-108.75703369); only oracle-cap reached the singlet at 1e7.

## Phase B: write the plan (no execution) for approval
1. **Safety first.** `git bundle create ../seniority-sqd-backup-<date>.bundle --all`; tag old tips
   (`backup/en-csf-psi-ref-space-consistency-2501ca2e`, `backup/main-259d027c`); ask ALL other agents to freeze.
2. **Archive branch.** From the current tip, commit every remaining source/doc/test/launcher/TOML/small-table
   (incl. force-added ignored ones) in sequential snapshot commits using explicit paths
   (`git commit -m ... -- <paths>`; NEVER `git add -A` or a bare commit: 7,478 staged data files would be
   swept in). Decide with the user whether to unstage those (index-only, reversible). Tag it.
3. **Mapping table** (you fill in, user approves): every file or hunk -> {core, infra, investigation, drop}.
   Suggested start: core = orbene policy + `fcidump_orbene.py`, `select_ia_pairs_parallel.py` + CACHE_VERSION,
   enrichment fix, pool prune, psi_ref space consistency (squash d5f0eabf+752b740b+259d027c+9f6cb0d4), self-row
   cap + cache key; infra = `sqdlab/`, `studies/`, tests, docs, launchers, Hamiltonian tooling, the Fe2S2 reopt
   inputs, `--enrich_between_rounds`, `uniform` source; investigation = everything `oracle*`,
   `--theta_ref_excludes_sampled_spin_coupling`, `--theta_selfref_rule` variants beyond the default,
   `--per_state_seeding` (ask the user: is this finished science?), `study_amplitudes/*`, N2_sweep scripts/figures.
   Mixed files (`main.py`, `per_csf_thetas.py`, `csf_ucsf_cache.py`, `test_csf_ucsf_cache.py`,
   `test_per_csf_thetas.py`, `utilcsf.py`) need an explicit decision: take whole, or split by hunk.
4. **Commit order on clean-main**, each commit passing the FULL suite in the clean worktree, dependencies kept
   together (e.g. `fcidump_orbene.py` + its `main.py` hunks + tests in ONE commit; pair-order fix with the
   CACHE_VERSION bump): dedup (already on origin/main) -> pool prune -> enrichment fix -> pair-order determinism
   + cache v2 -> orbene policy -> psi_ref space consistency -> self-row cap -> infra (Hamiltonian tooling,
   sqdlab + studies + Fe2S2 inputs + tests + docs) -> investigation pages + the archive tag reference.
5. **Replay check** before anything leaves main: each investigation page's reproduce command dry-runs from the
   archive tag (proves replicability rather than assuming it).
6. **Push protocol:** fast-forward only, after explicit user approval; then fast-forward local `main` to it.
   Delete merged/old branches and the recovery/codex refs only after confirmation.
Ask the user: push to shared `main` or via a PR branch; fate of the 7,478 staged files and of `results/`;
which workstreams are finished (self-ref rule study, sqdlab figure revision are recent); whether the 3 deleted
docs are intentional moves; OK to squash unpushed commits.
7. Suggest optional pruning of CLI options from the main.py file, to remove options that clearnly only served adhoc investigations. Also, identify mismatches between the CLI options in mapin and the ones available by the parameter seep driver, and suggest a plan to reconcile them.

## Phase C: execute only after approval, one step at a time, tests green, `git status` re-checked before each.

## Hazards learned the hard way
- Shared working tree + concurrent agents: freeze them, re-check `git status` constantly.
- Partial hunks: `git diff HEAD -U0 -- f`, select hunks, `git apply --cached --unidiff-zero`; RECOMPUTE each
  selected hunk's `+start` (git positions zero-context hunks by post-image line number, skipped hunks shift
  it); verify the unstaged remainder. Commit without touching the real index via a temporary
  `GIT_INDEX_FILE` (`read-tree HEAD`, `update-index --index-info`, `write-tree`, `commit-tree`), test in a
  worktree, then `update-ref <branch> <new> <old>`.
- CRLF: `main.py` and `experiments/parameter_sweep_naive_grid_search.py` are CRLF in git; Python text-mode
  edits silently convert them and explode the diff (it already happened once; fixed).
- Ignored paths need `git add -f`; one ignored path aborts the whole `git add`.
- macOS/zsh: `sed -i ''`, `$VAR` is not word-split, no `timeout`; use `.venv/bin/python`.
- End commit messages with the attribution line from your system reminder.

## Definition of done
`origin/main` is a linear, green history of core + infrastructure; `archive/*` holds everything else, tagged;
every investigation has a page and a manifest; the dirty working tree is fully accounted for (committed to the
archive, or deliberately ignored data); the user approved each push.
