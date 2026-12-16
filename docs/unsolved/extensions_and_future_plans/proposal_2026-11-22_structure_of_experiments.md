# Proposal: structure of experiments/

Status 2026-12-13: pass 1 applied (2026-11-23); passes 2 and 3 not planned, the owner's to start.

Status: proposal only; nothing moved (2026-11-22). Owner, 2026-11-23: layout B, after the 14-orbital runs. Pass 1 is
`experiments/experiments_reorganization_2026-11-23/move_experiment_folders_that_nothing_names.py`: 22 folders, not 32. Its test is stricter
than the count above: untracked code, `.gitignore` rules and symlinks also count as naming a folder. It is looser in one way: a folder's own
scripts naming it do not count, since they move with it. Pass 1 applied on 2026-11-23 at 04:00, after the last process of the 14-orbital
launch ended: 22 folders in `experiments/old_adhoc_and_neg/` (README there, log `moves_applied_2026-11-23.log` beside the script), untracked
and ignored counts unchanged in every moved folder, no tracked file touched. Passes 2 and 3 are not planned yet; they go to the owner first.

The owner picks a layout; nothing moves until then. This page builds on `docs/unsolved/2026-10-21_experiment_inventory.md`
(its KEEP / ASK / DELETE labels and its delete list stay the owner's decision; no layout below acts on them) and on the
`results/` convention of 2026-11-22 (`results/<system>/old_adhoc_and_neg/README.md`, made by
`experiments/results_reorganization_2026-11-22/move_superseded_results.py`).

## Facts verified (2026-11-22, read-only)

| fact | count | command |
|---|---|---|
| top-level entries (non-hidden) | 144: 109 folders, 35 files | `ls experiments \| wc -l`; `find experiments -mindepth 1 -maxdepth 1 -type d` (and `-type f`) |
| top-level names holding tracked files | 60: 26 folders + 34 single files | `git ls-files experiments \| cut -d/ -f2 \| sort -u \| wc -l`; `awk -F/ 'NF==2'` for the files |
| untracked paths that are not ignored (show in `git status`) | 79 | `git status --porcelain --untracked-files=normal experiments \| wc -l` |
| folders by kind (from names) | 27 sqdlab sweep roots (`*_sweep*`), 41 dated analysis folders, 20 figure folders (`Figures*`), 21 other (10 notebook-era data folders, 3 UCJ baseline folders, 3 tooling folders `ref_scripts/ legacy/ ad_hoc_notebooks/`, 2 undated analyses, 3 junk `H2/ __pycache__/ old/`) | `ls -d *_sweep*`, date pattern `20YY-MM-DD` |
| study TOMLs naming `experiments/` paths | all 34 (14 in `studies/`, 20 in `studies/old_adhoc_and_neg/`); 281 non-comment lines under keys `sweep_root`, `cache_dir`, `dir`; 32 distinct top-level folders, 2 of them missing on disk (`H2O_sweep`, `Fe2S2_22e16o_sweep_growth`) | `grep -v '^\s*#' <toml> \| grep -c experiments/` per file |
| top-level folders a current TOML names | 11: `N2_sweep_important_reruns`, `Fe2S2_sweep_important_reruns`, `Fe2S2_sweep_end_to_end_2026-10-21`, `N2_sweep_end_to_end_no_seniority_cap_2026-10-31`, `N2_14o_sweep_end_to_end_no_seniority_cap_2026-10-31`, the three `*_final_improved_supercharged_end_to_end_2026-11-18`, `N2_14o_sweep_sector_growth` (UCJ only), `standard_sqd_results`, `number_of_rounds_from_the_energy_lowering_per_round_2026-11-19` | same grep on `studies/*.toml` |
| folders movable with no TOML, no tracked file and no tracked code naming them | 32 (e.g. `Fe2S2_sweep_pre_phasefix`, `ucsf_pair_order_rules_2026-10-26`, `uniform_sectors_headline_curve_2026-11-12`, 9 `Figures_*`) | `comm` of the folder list against TOML names, `git ls-files`, and code citations |
| tracked code files (py/sh/ipynb/toml outside `studies/`) containing `experiments/<name>` | 212 files, 490 file-folder pairs; 76 tracked documents, 488 citations in `.md` | `git ls-files \| xargs grep -o 'experiments/[A-Za-z0-9_.+-]*'` |
| live runs | 4 `main.py` processes | `ps -ax \| grep main.py` |

**Paths baked in, and how sqdlab reads them back.**
- **TOMLs** name each sweep root, its UCSF cache (`cache_dir`, usually one per root, shared by every experiment of the study) and
  borrowed UCJ baselines (`dir =`, e.g. 5 current TOMLs read `N2_sweep_important_reruns/n2_1.10+1.50+2.50_HF_ucj_...`,
  3 read `N2_14o_sweep_sector_growth/..._ucj_...`). Caches shared across studies: `N2_14o_sweep_psi0_referenced_angles/ucsf_cache`
  (3 old TOMLs), `N2_14o_sweep_window0-13_growth/ucsf_cache` (2 old TOMLs), `number_of_rounds_.../first_runs_of_the_new_loop/ucsf_cache`
  (3 current TOMLs, 9 lines each).
- **Run records** (3 sampled: the grid's `sweep_root_n2`, `N2_sweep_end_to_end_no_seniority_cap_2026-10-31`,
  `Fe2S2_sweep_important_reruns`) hold absolute paths `/Users/rodrigo/Desktop/my_repos/seniority-sqd/...` in `config.input_molecule`,
  `config.cache_dir`, `config.read_from`, `rotation_info.rotated_fcidump` and `associated SDs file`. There is no record field
  `sds_file`, `history_file` or `jsonl`: those are sqdlab's derived columns.
- **sqdlab:** pairs post-processing to sampling records by the *basename* of `read_from` / `associated SDs file`
  (`sqdlab/load.py:248,259`), so those survive a move. The `jsonl` column is built from the TOML's `sweep_root` and is written into
  `csv/*_round_run_links.csv` and `raw/*.csv`. The `cache_dir` column is the record's path through `layout.repo_relative`, which
  follows symlinks, and is written into `raw/*.csv`. State rebuilds (`sqdlab/ucsf_states.run_arguments`, the round-state
  figures) open the *recorded* `cache_dir` and fall back only to the same repo-relative path, so a moved cache gives `StateCacheMiss`.
- **Code imports `experiments/` as a package:** `sqdlab/layout.py:33-34` (`DRIVER`, `UCJ_DRIVER` = the two `parameter_sweep_*.py`),
  `sqdlab/baselines.py` (`experiments.fe2s2_hci_seed_comparison`), 6 test files, `notebooks/sweep_loading.py`. 16 of the 34 top-level
  files are named by other tracked code; 18 are not.
- **Other couplings:** the worktree `../seniority-sqd-cheap-pair-excitation-orders` links `experiments/cheap_pair_excitation_orders_2026-11-15`
  by a relative symlink. `.gitignore` anchors 5 roots by path (`/experiments/Fe2S2_sweep/`, `.../N2_sweep/`, `.../N2_14o_sweep/`,
  and the two `*_important_reruns/`); a moved root loses that rule and its FCIDUMP/.npy/.log files show up as untracked.
  Move with `mv` on the same volume only: `sqdlab/legacy/windows.py` dates cache entries by birth time, which `cp` resets
  (inventory § 4). Sizes (`du -sh`): `N2_14o_sweep_end_to_end_no_seniority_cap_2026-10-31` 16G, `final_policy_convergence_2026-11-16` 6.5G,
  the three final roots 0.4-1.8G.

**Frozen in every layout.** The live 14-orbital study (`studies/n2_14o_window0-13_rounds_and_shots_decided_during_the_run.toml`)
names three top-level folders, not one: `number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/` (sweep root and cache),
`N2_14o_sweep_final_improved_supercharged_end_to_end_2026-11-18/` and `N2_14o_sweep_sector_growth/` (`dir =` baselines). A move
while `main.py` writes would split a run between two paths (open files follow the move, new opens by absolute path do not).
Every layout lists these three in an `UNTOUCHABLE` set, as the results move script did, and refuses to plan them until the runs end.

**The check, common to all layouts.** Never overwrite retained results; regenerate into scratch.
1. Before the move, for each affected study: `PYTHONPATH=. .venv/bin/python -m sqdlab.report studies/<s>.toml --output-dir <scratch>/before/<s>`
   (the FCI cache is still read from the TOML's own `output_dir`, `sqdlab/references.py:265`, so FCI is not recomputed). After the
   move, the same into `<scratch>/after/<s>`.
   Before-vs-after with the same code isolates the move from code drift since the retained reports were made.
2. `diff -r <scratch>/before/<s>/csv <scratch>/after/<s>/csv` after replacing each moved prefix `experiments/<name>/` by its new place
   in the before files (only the `jsonl`, `sample_jsonl`, `cache_dir` columns may differ; also check that `round_state_fidelity.csv`
   keeps every row and that the integer `run` ids are unchanged: re-processings started in the same hour are ordered by file path,
   `sqdlab/load.py:317`, so a study drawing from a moved and an unmoved root could keep a different one).
3. Cheap first pass for all 34 TOMLs: `python -m sqdlab.inventory <copy of toml with output_dir in scratch> --no-fci --no-legacy`,
   then the same diff on `runs.csv`, `samples.csv`, `round_files.csv`, `issues.csv`.
4. `git ls-files | wc -l` unchanged except `git mv` renames; `git ls-files -o --exclude-standard | wc -l` (untracked) and
   `git ls-files -oi --exclude-standard experiments | wc -l` (ignored) unchanged; `.venv/bin/python -m pytest -q test_suite`.

## Layout A: by system, then study type

```
experiments/
  parameter_sweep_naive_grid_search.py ... (34 top-level files stay: code imports them)
  ref_scripts/  legacy/  ad_hoc_notebooks/  Figures/
  n2/                          (names as in results/: n2, n2_14o, fe2s2, h2o)
    sweep_roots/               N2_sweep_important_reruns/  N2_sweep_end_to_end_no_seniority_cap_2026-10-31/  N2_sweep/
    analyses/                  n2_10o_end_to_end_2026-10-22/  n2_no_seniority_cap_reruns_2026-10-31/
  n2_14o/
    sweep_roots/               N2_14o_sweep_window0-13_growth/  N2_14o_sweep_end_to_end_no_seniority_cap_2026-10-31/
    analyses/                  n2_14o_floor_2026-10-05/  n2_14o_every_state_rounds5_2026-10-27/
  fe2s2/
    sweep_roots/               Fe2S2_sweep_important_reruns/  Fe2S2_sweep_end_to_end_2026-10-21/
    analyses/                  fe2s2_hci_threshold_gap_2026-10-22/  fe2s2_22e16o_windows_2026-10-09/
  several_systems/             but_why_2026-10-29/  final_policy_convergence_2026-11-16/  cheap_pair_excitation_orders_2026-11-15/
  notebook_era_data_and_figures/  Fe2S2_sen8/  N2_compare_all/  Figures_N2_three_bases/
```

**Migration.** (1) Wait for the live runs to end (all three frozen folders move under A). (2) A move script in the style of
`move_superseded_results.py`: an owner-reviewed map from every top-level folder to its target, plan by default, `--apply` runs `mv`,
refuses existing targets, writes a log. (3) Rewrite all 281 TOML path lines (34 TOMLs, current ones included) from the log.
(4) Teach `ucsf_states.run_arguments` to map a recorded `experiments/<old>` path through the move log, or leave a symlink per
moved root; records are run data and are not rewritten. (5) Replace the 5 anchored `.gitignore` rules. (6) `git mv` the 22 folders with
tracked files that are not tooling, one commit; fix the cheap-pair worktree link. (7) Rewrite or annotate the 488 doc citations.

**Check.** All four steps above, for all 34 studies, current ones included (their folders move).

**Cost / risk.** Highest. It moves every folder a current report reads, and current state rebuilds depend on step 4. The system key
is weak for this folder: sweep-root names already start with `N2_`, `N2_14o_` or `Fe2S2_`, so `ls` sorts them by system today, and at
least 16 of the 41 dated analysis folders hold both N2 and Fe2S2 files (filename check), so `several_systems/` becomes the largest
bucket. Can be combined with B inside each system, at the sum of both costs.

**Does not fix.** Old and current still sit side by side inside each system; the 34 top-level files; the 79 untracked-not-ignored
paths; doc citations unless step 7 is done.

## Layout B: current at the top, the rest in experiments/old_adhoc_and_neg/ (the results/ convention)

Rule (mechanical, as for `results/`): the top level keeps (1) every folder a `studies/*.toml` (not `old_adhoc_and_neg/`) names, read
with `sqdlab.config.load_study` (11 today); (2) the top-level files and tooling folders; (3) open-work folders the owner lists
(candidates: `final_policy_convergence_2026-11-16/`, `cheap_pair_excitation_orders_2026-11-15/` (worktree link),
`manuscript_datapoints_queue_2026-10-26/` (its `report_fixed_conditions_in_caption.py` makes the `results/` twins),
`results_reorganization_2026-11-22/` (today's, uncommitted)). Everything else moves under its own name, with a README table
(folder | moved from | what it is | which old TOML reads it | inventory label).

```
experiments/
  parameter_sweep_naive_grid_search.py ... (34 files)   ref_scripts/  legacy/  ad_hoc_notebooks/  Figures/
  N2_sweep_important_reruns/  Fe2S2_sweep_important_reruns/  Fe2S2_sweep_end_to_end_2026-10-21/  standard_sqd_results/
  N2_sweep_end_to_end_no_seniority_cap_2026-10-31/  N2_14o_sweep_end_to_end_no_seniority_cap_2026-10-31/  N2_14o_sweep_sector_growth/
  N2_sweep_final_improved_supercharged_end_to_end_2026-11-18/  (+ the Fe2S2_ and N2_14o_ twins)
  number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/     (frozen)
  final_policy_convergence_2026-11-16/  cheap_pair_excitation_orders_2026-11-15/  ... (owner's open-work list)
  old_adhoc_and_neg/
    README.md
    N2_sweep/  Fe2S2_sweep/  N2_14o_sweep_window0-13_growth/  Fe2S2_sweep_pre_phasefix/  ... (18 sweep roots)
    but_why_2026-10-29/  candidate_proposals/  ucsf_pair_order_rules_2026-10-26/  ... (about 38 analysis folders)
    Fe2S2_sen8/  N2_compare_all/  Figures_N2_three_bases/  H2/  ... (notebook era, figures, junk)
```

The top level drops from 144 to about 55 entries (about 20 folders, 35 files).

**Migration, in passes** (each pass: plan, owner reads it, `--apply`, check):
1. The 32 folders no TOML, tracked file or tracked code names, less `__pycache__/` (Python recreates it) and any on the owner's
   open-work list (e.g. `results_reorganization_2026-11-22/`). No rewrite, no commit; only doc citations go stale.
2. Folders only old TOMLs name (e.g. `N2_sweep/`, `N2_14o_sweep_psi0_referenced_angles/`): rewrite the path lines of the
   `studies/old_adhoc_and_neg/*.toml` concerned from the log; add the fallback `experiments/<name>/...` to
   `experiments/old_adhoc_and_neg/<name>/...` in `ucsf_states.run_arguments` (two lines plus a test), needed by old reports with state
   rebuilds (e.g. `n2_14o_window0-13_end_to_end_seniority_capped_2026-10-21.toml`, which also names `subspace_state_roots`);
   give the `.gitignore` rules for `Fe2S2_sweep/`, `N2_sweep/`, `N2_14o_sweep/` their new path. Commit (owner).
3. Folders with tracked files (e.g. `but_why_2026-10-29/`, 115 files): `git mv`, one commit; the README maps old to new paths
   instead of rewriting the 488 citations (the `results/` precedent).
4. After the live runs end: nothing moves while a current TOML names a folder; re-run the plan when the study list changes.

**Check.** Steps 1-4 of the common check. Pass 1: no TOML changes, so only step 4 applies plus step 3 for any old TOML. Pass 2:
steps 1-3 for the rewritten old studies (the state-rebuild one must keep every `round_state_fidelity.csv` row). Current studies: their
folders do not move, so one or two (`n2_important_reruns`, `fe2s2_10o_end_to_end`) confirm byte-identical `csv/`.

**Cost / risk.** Low for current reports by construction: no folder they read moves. Medium for old reports (path rewrite plus one
fallback). Each `mv` is a rename on one volume (seconds); the checks cost the report time of the studies checked.

**Does not fix.** The 34 top-level files (18 are named by no other code and could follow in a later `git mv` pass); the 79
untracked-not-ignored paths; "open work" stays an owner list, not a rule; `old_adhoc_and_neg/` is itself flat (about 90 entries).

## Layout C: no moves; a generated index and an ignore rule

- `experiments/README.md`, written by a small script from the TOMLs and git: one row per top-level entry with kind, system(s),
  status (named by a current study / by an old study only / by none), tracked files, docs citing it, inventory label.
- `.gitignore`: ignore the run data that shows in `git status` today, checked so that no `.py`, `.sh`, `.ipynb` or `.md` becomes ignored.
- A naming rule for new folders (system, topic, date: `<system>_<topic>_<YYYY-MM-DD>`).

**Migration.** Write and run the script; edit `.gitignore`; commit two files. **Check.** `git ls-files -oi --exclude-standard
experiments | grep -E '\.(py|sh|ipynb|md)$'` is empty after the edit; no path changes, so no report needs regenerating.
**Cost / risk.** Nearly none. **Does not fix.** The 144 entries stay mixed in `ls`; the index is only as current as its last run.

## Recommendation

Layout B, in the passes above, starting with pass 1 (the 32 folders nothing names), with C's `.gitignore` check folded in. The fact
behind it: only 11 of the 109 folders are read by a current study, and B leaves exactly those in place, so no current report can
change, while the rest of the clutter is age, not system (the sweep-root names already sort by system, and at least 16 analysis
folders span both). A buys little for the highest cost; C is the fallback if no move is wanted before the 14-orbital runs end.
