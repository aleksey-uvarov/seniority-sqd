# Studies: layout, what regenerates, and the report check

Written 2026-12-18 from the working tree after the studies refactor (uncommitted when written). Evidence files are local-only under
`experiments/manuscript_revision_and_release_2026-12-15/` (`notes_studies_refactor.md`, `block_checks_2026-12-18.txt`).

## Layout

- `studies/` holds the three studies of the paper and nothing else: `n2_10o_..._grid`, `n2_14o_window0-13_...`, `fe2s2_10o_..._grid`.
- `studies/legacy_reference_runs/` holds the three "final improved supercharged end to end" studies. Their headline runs are the dashed
  reference curve in the `rounds_decided_during_the_run/` figures. The three main studies read those folders through `generate = false`
  pointers. Each file starts with the commits that made the runs (GitHub links) and the three flags `main.py` has lost since
  (`--gradual-sector-growth`, `--sector-step`, `--en-csf-angle-donor-source`, removed in `36eededbb`, 2026-11-18). The last commit that still has them is `b4481f948`.
- `studies/old_adhoc_and_neg/` holds every other earlier study (20 files moved on 2026-12-18, among them the end-to-end, first-run, UCJ-SQD baseline and `important_reruns` studies).
- Eight generator studies were deleted because their blocks now live in the main studies: `*_grid_larger_thresholds`, `*_grid_energy_lowering_threshold_1e-12`
  and `*_ablation` for N2 10o and [2Fe-2S]; `n2_14o_..._b1e5_b1e6_eps1_1e-5`; `n2_14o_..._ablation_and_hyperparameter_tuning`. Read them with `git show cf8677c80:studies/<file>`.

## A block pins its folder

An `[[experiment]]` with `dir = "<folder>"` and `generate = true` is a generated block whose folder and name are the given folder's. A study can
therefore regenerate runs an earlier study stored, and every name the figures select by stays the same. `generate = false` with `dir` still only reads
(`sqdlab/config.py`, test `test_a_generated_experiment_can_pin_the_folder_of_runs_an_earlier_study_stored`). Each block was copied from the
study that made its runs, with its `seed_salt` written out; knobs, methods, frames and resources are unchanged, and about 20 labels were reworded
(review 2026-12-20). Where a block declared more replicates than were stored, it declares the stored ones.

**Before any rerun:** a pinned block writes into the stored folder, and the driver appends its rows to the stored ones without a warning
(ledger O-73). Copy the folder, or point `dir` at an empty folder, first.

## Which blocks regenerate

`check_block_reproduces_stored_runs.py <study> <experiment>` compares the calls a block plans with the `sweep_manifest.jsonl` of its folder: seed and
every argument, apart from `--n-jobs` and the path of a byte-identical FCIDUMP copy.

| study | generated blocks | exact | cause of the rest |
|---|---|---|---|
| N2 10o | 13 | 13 | |
| [2Fe-2S] | 13 | 13 | |
| N2 14o | 19 | 9 | six first-run arms (A1-D5) were started by a launcher script with `main.py` and have no manifest; of the other three, arm A plans its three b in one call where one call per b was stored, and the second and the residual-norm arms plan 6 and 42 cells that were never run; `flat_draws_b_1e5_1e6` (not drawn) was run for one replicate |

Their run tables (`load_runs`) are row for row those the pointers gave (N2 10o 13,794 rows, N2 14o 412, [2Fe-2S] 4,621).

## What does not regenerate from the studies

- The dashed reference (three pointers): `main.py` no longer has the flags its sample calls carry. Whether today's `main.py` gives the same numbers is untested.
- UCJ-SQD and random-CR: scripts and `experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/baseline_runs.csv` (14o: `baselines_14o_2026-11-30/`;
  [2Fe-2S] random-CR with the AF reference determinant: `fe2s2_af_reference_controls_2026-12-15/`). Owner, 2026-12-18: no study blocks and no `baselines/` folder for them.
- HCI and FCI: report code (`[benchmark.hci]`).
- `experiments/fe2s2_af_reference_controls_2026-12-15/fixed_sector*.toml` (untracked) are now duplicates of two [2Fe-2S] blocks; nothing reads them.

## Full report against the public folders

Each migrated study's full report was written into an empty folder (the public `cache/` copied in, `fixed_conditions_in_caption = true`) and compared with `results/<system>/*_fixed_conditions_in_caption/`.

| | migrated against pre-migration study (same code) | manuscript figures against public | other figures against public |
|---|---|---|---|
| [2Fe-2S] | 40 of 40 CSV, 15 of 15 raw, 58 of 58 PNG identical; captions and tables identical | 15 of 15 pixel-identical | 22 of 58 differ by 0.1-0.8 % of pixels (19 `rounds_decided_during_the_run/`, 2 sampling figures, 1 diagnostic) |
| N2 14o | not run (run tables identical) | 12 of 12 pixel-identical | 27 of 36 `rounds_decided_during_the_run/` and 2 sampling figures differ |
| N2 10o | not run (run tables identical) | 15 of 15 pixel-identical | 23 of 35 `rounds_decided_during_the_run/`, 1 diagnostic and 2 sampling figures differ |

The public folders were not made by exactly today's code: [2Fe-2S] CSVs differ by about 1e-10, its `ablation_..._sampling_by_run.csv` has 668 rows in public and 247 from today's code
(the pre-migration study gives 247 too), and the public N2 14o and N2 10o `raw/` files (and four CSVs) lack the columns `seed_reference_determinant`, `seed_reference_name` and `theta_ref_determinant`.
PDFs differ in bytes between any two runs (metadata); compare the PNG. A full report moves nothing into `didnt_make_the_final_cut/`; compare figures by file name.

### Public figures that today's code draws differently

Compared by file name, pixel by pixel. No public figure is missing from today's report, so every one can be redrawn. 77 of 184 differ (N2 10o 26, N2 14o 29, [2Fe-2S] 22),
and none is a numbered manuscript figure. They are the factorial-analysis figures of `rounds_decided_during_the_run/` (decision, factor bars, scorer ratio bars, policy decision,
error by round, configurations, and at N2 14o error against dimension and shots), the funded-states diagnostic (N2 10o, [2Fe-2S]), and the two sampled-and-admitted
figures of each system in `ablations/didnt_make_the_final_cut/`.

Cause for the first two groups: the labels. Since `2cc0490a7` the code names the lines and axes as the supervisor's draft does ("Target" for "Chemical accuracy", "CI dimension" for "Subspace dimension"),
and these figures were drawn before. The families redrawn since (benchmark, ablations, hyperparameter tuning) match. For the sampled-and-admitted pair the sampling CSV also differs from today's, so their data may differ too (not checked).

Were they called useless? Not by the owner. `experiments/manuscript_revision_and_release_2026-12-15/figure_sources_and_redundancy.md` (table 2 and the note after it) has no owner statement against the decision, factor-bar,
ratio-bar, policy-decision, by-round, configurations or error-against-dimension figures; the closest is "three clear figures, not 35" (2026-11-25), which did not say which survive. For the funded-states diagnostic the owner said HCI only
(2026-12-10, already in the code) and that "many" diagnostics are unused without naming them. The sampled-and-admitted pair is effectively set aside: the owner asked for one combined log-log plot per system (2026-12-08) and moved the two
that remain into `didnt_make_the_final_cut/`. Redraw the rest with `--only figures_and_tables --families <list>`; not done.

To repeat: copy a study with `fixed_conditions_in_caption = true` under `[study]`, copy the public `cache/` into an empty folder, run
`.venv/bin/python -m sqdlab.report <copy> --output-dir <folder>` (about 8 min [2Fe-2S], 22 min N2 14o, 57 min N2 10o), then `compare_report_folders.py <public> <folder>`.
