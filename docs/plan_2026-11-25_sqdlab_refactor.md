# Plan 2026-11-25: the sqdlab refactor (branch `sqdlab-before-refactor-2026-11-25`)

Written by the lead session of `docs/handoff_2026-11-25_sqdlab_refactor.md` (section 7), before the workers start. Section 8 is the
log: what is done, with commits and check results, updated as the night goes.

## 0. Where it ended (2026-11-26)

- **Merged into `main` on 2026-11-26 on the owner's word**; the branch `sqdlab-before-refactor-2026-11-25` and its worktree were then
  removed, with the nine worker branches. This file is the record.
- **Not on `main` yet:** the refactor's changes to the architecture notes (section 3.14) and to the bug ledger (entries O-53: what is
  left; O-54: suspected defects, unverified; R-57: `file_hash`). Another session had uncommitted edits in both files at the merge, so
  they wait as a patch in `experiments/sqdlab_refactor_2026-11-25/pending_docs/` (its README says how to apply it).
- **Checked:** the full report check of `e0557c14` (the refactor's last code commit): 35 studies, 7,800 files identical to the
  reference, the same eight failures with the same message; the two grids' figures and tables, 470 files identical. Tests: 1,073
  passed, and the 3 failures of section 2. The 140 names that scripts outside sqdlab read are all there, and the 109 functions among
  them have the parameters and defaults of the snapshot.
- **After that check:** `sqdlab.inventory` retired on the owner's word (2026-11-26; 294 lines and four tests; no report ran it), with
  the tests (1,069 passed, the same 3 failed) and a report check of four studies run again. sqdlab: 18,744 lines.
- **What changed:** section 7d (the table), sections 7b and 7c (what each part did and found), section 6b (the extension points).
- **Still the owner's:** the other retirement candidates (section 7: `power.py`, the five figures of
  `statistical_and_sampling_figures`); the suspected defects (O-54 of the pending patch); the captions that carry "(owner, date)".
- **Not done:** the fourth extension point (each family validating its own section of a study, in `config.py`); the two imports inside
  functions that still hide a cycle (`registry -> layout`, `seniority -> dmrg`); the repetitions listed in section 7c.
- **The tools, briefs, worker notes and verdicts** are in `experiments/sqdlab_refactor_2026-11-25/` of main's folder (untracked).

## 1. What this plan decides

- **What the owner asked for at 23:05, while wave 1 was running** (his words: "very agent friendly, but also very readable",
  "typing hints", "comments but very short, like 20 words or less, I don't want slop in my comments", "open for extension",
  "dependency inversion", "I should be able to change this a lot while not having to change the core code at all"). It sets the
  order of goals: **1. every report identical; 2. readable, typed, short comments; 3. open for extension; 4. fewer lines.** Section 6
  holds the rules that follow from it, and section 6b the extension points of the core. The workers were told at 23:06.
- **Target modules** (section 3): `figures.py` becomes ten modules, one per figure family plus what they share; no module imports
  another in a cycle; every other module keeps its name.
- **Order** (section 4): the lead splits `figures.py` and breaks the cycles, alone and first; then workers simplify inside disjoint
  sets of files; the lead merges one branch at a time.
- **What never changes in a restructuring commit:** the files a report writes and their contents; the names other code reads from a
  module (section 6); a default; a file-name token; a column name.
- **How each step is checked** (section 5): the tests, then every study's report drawn again and compared file by file with the
  recorded one.
- **Halving the lines is not reachable by restructuring alone.** The code is dense already: 18,671 lines hold 12,217 statements,
  1.5 lines per statement, docstrings included, and `sweep.py` joins statements with `;` (1.06 lines per statement), so its line count
  understates it. A scan found 59 lines in names that nothing references. Moving code changes no count; simplifying inside the
  modules is expected to give 10 to 20 %. The rest would be features retired on the owner's decision: section 7 lists the functions
  that no stored report runs, with their sizes: about 900 lines are candidates, 5 % of the package. Nothing of that kind is deleted
  without his word.

## 2. Measured before any change (commit `50b67baa`)

- **Tests** (`.venv/bin/python -m pytest -q test_suite`, the SIGTERM test of O-45 deselected): 1,067 passed, 3 failed, 4 skipped, in
  267 s. The three failures predate the refactor:
  - `test_sqdlab_registry.py::test_registry_flags_and_methods_exist_in_the_driver_and_main`: the estimated-error stop (O-51), as the
    handoff says.
  - `test_sqdlab_error_bound.py::test_states_built_at_admission_give_the_recorded_draws` and
    `test_sqdlab_setting_diagnostics.py::test_the_states_of_the_n2_runs_partition_the_space_and_their_weights_add_up`: "2 sample
    records name sampled_sds_...", the duplicate sample records of the larger-thresholds extension, the cause that stops the two
    grids' full reports (handoff, section 3). They read main's run data through the links.
- **A report is deterministic.** The snapshot code drew all 35 studies a second time, from a frozen copy of `50b67baa`: 7,800 files
  identical to `golden/snapshot/` and none different (PDF dates, the caption's date and commit, and the code tree's path aside); the
  same eight studies fail with the same last log line; the two grids' figures and tables, 470 files identical. So a file that differs
  after a commit differs because of the commit.
- **Hidden import cycles:** six, not four. `benchmark_curves → rounds_decided_during_the_run` and `config → benchmark_curves` are in
  the handoff's list; `setting_diagnostics → rounds_decided_during_the_run`, `rounds → round_states`, `registry → layout` and
  `seniority → dmrg` are four more. The handoff's other two (`rounds_decided_during_the_run → error_bound_runs`,
  `tables → figures`) close no cycle: those imports were inside functions without a need.
- **Code outside sqdlab that reads it:** 134 scripts (tracked, or untracked in main's folder) read 148 names of 25 modules. The list
  is `outside_surface.txt` (section 9).

## 3. Target modules

| module | lines | holds |
|---|---|---|
| `figures.py` | 123 | `run` (draws every family), the `diagnostics` dispatcher, `all_figures_name` |
| `figures_shared.py` | 592 | `Made`, `emit`, axis labels, curve, legend and dimension-line helpers, means over replicates, the module state `run` sets |
| `figures_benchmark.py` | 215 | the benchmark figures of the fixed-round reports |
| `figures_ablations_and_comparisons.py` | 198 | one figure per `[[ablation]]` and `[[comparison]]`, the residual Q-Q plots |
| `figures_diagnostics.py` | 342 | round shares, error against funded states, sector shots, runtime, spin, log-normality, seniority weights |
| `figures_subspace_states_and_round_scores.py` | 621 | infidelity and expected energy by round, round score statistics and distribution |
| `figures_rounds_decided_during_the_run.py` | 1,169 | error curves, trajectories, decisions (paired, factor, policy), factor bars, scorer ratios |
| `figures_configurations.py` | 662 | configurations figures, the text of the benchmark curves, supporting measures, surfaces |
| `figures_label_placement.py` | 281 | labels of curves that leave a panel, labels with leaders, the kept frame |
| `figures_setting_diagnostics.py` | 473 | the diagnostics of one setting of a grid |
| `figures_benchmark_after_every_round.py` | 214 | the benchmark figures after every round |

Which module imports which, among these: every family imports `figures_shared`; `figures_configurations` imports
`figures_rounds_decided_during_the_run` (the reference curves, `rows_at`) and `figures_label_placement`;
`figures_setting_diagnostics` imports `figures_diagnostics` (the seniority weights), `figures_subspace_states_and_round_scores`
(the round-score texts) and `figures_configurations` (one note); `figures_benchmark_after_every_round` imports
`figures_configurations` and `figures_label_placement`; `figures` imports them all.

Flat modules with a common prefix, not a `figures/` package: a package would have put a `benchmark.py` and a
`rounds_decided_during_the_run.py` under `figures/` beside the modules of the same names in `sqdlab/`.

Every other module keeps its name and its place. Names that moved to break cycles: `log_log_interpolation` to `stats`, `is_level` to
`analysis`, `_cached` and `file_hash` to `store`, `DEFAULT_SOLVER_TOL_HA` to `registry`; each old module still gives the name.

## 4. Order of steps

1. **Lead, serial (done, section 8):** split `figures.py` by moving statements, text unchanged; break the cycles; point the tests at
   the new modules. Two commits, then the full check.
2. **Workers, wave 1, in parallel**, each on its own branch and worktree, on files no other worker touches:

   | part | branch `sqdlab-refactor-<part>` | files | lines |
   |---|---|---|---|
   | A | `figures-of-runs-decided-during-the-run` | `figures_rounds_decided_during_the_run.py` | 1,169 |
   | B | `figures-configurations-labels-settings` | `figures_configurations.py`, `figures_label_placement.py`, `figures_setting_diagnostics.py`, `figures_benchmark_after_every_round.py` | 1,630 |
   | C | `figures-of-fixed-round-reports` | `figures_benchmark.py`, `figures_ablations_and_comparisons.py`, `figures_diagnostics.py`, `figures_subspace_states_and_round_scores.py` | 1,376 |
   | D | `tables` | `tables.py`, `latex.py` | 1,063 |

3. **Lead:** merge A, B, C, D one at a time; after each merge the tests and the full report check.
   Then, alone, **the extension points of the core** (section 6b): the families register themselves and `figures.run`,
   `tables.run` and `report` draw what is registered.
4. **Wave 2, started 2026-11-26 00:25 from `8a1406d7`** (wave 1 merged, the three extension points in): the 13,000 lines wave 1
   held fixed, under the same rules and one more (section 6, "where the report check cannot see"). Four workers at a time; part I
   starts when one of them is done.

   | part | branch `sqdlab-refactor-<part>` | files | lines |
   |---|---|---|---|
   | E | `analysis-of-runs-decided-during-the-run` | `rounds_decided_during_the_run.py`, `error_bound_runs.py`, `error_bound.py`, `setting_diagnostics.py`, `benchmark_curves.py`, `benchmark_after_every_round.py` | 2,827 |
   | F | `study-declaration-and-registry` | `config.py`, `registry.py`, `layout.py`, `columns.py` | 2,139 |
   | G | `plot-primitives-and-shared-figure-code` | `plots.py`, `figures_shared.py`, `provenance.py`, `figures.py`; then the repetitions that cross the figure modules (section 7b) | 1,960 and the repetitions |
   | H | `loading-and-fixed-round-analysis` | `load.py`, `analysis.py`, `benchmark.py`, `references.py`, `ablate.py`, `diagnose.py`, `stats.py`, `parity.py`, `dimension_comparison.py`, `store.py`, `raw.py`, `logs.py`, `report.py`, `seniority.py`, `dmrg.py`, `baselines.py` | 3,153 |
   | I | `states-rounds-and-run-side` | `rounds.py`, `round_states.py`, `preparation_states.py`, `baseline_states.py`, `ucsf_states.py`, `subspace_states.py`, `power.py`, `inventory.py`, `sweep.py`, `prepare_ucj.py`, `legacy/` | 3,579 |

5. **Last:** `docs/20_CODE__ARCHITECTURE.md` section 3.14 names `figures.py` functions; one pass to the new module names once the
   code has settled. Merging into `main` waits for the owner (handoff, section 5).

## 5. How a step is checked

- **Tests:** the whole suite; the same three failures as section 2 and no other.
- **Reports:** `tools/full_check.sh <commit> <name>` draws all 35 studies' reports (and the two grids' figures and tables from their
  stored reports) with that commit's sqdlab and compares them with `golden/snapshot/` (handoff, section 3).
  - **From a frozen copy of the commit, not from the worktree.** A check takes 40 minutes and reads the code as each study starts:
    an edit in the worktree during a check would be drawn. `make_check_tree.sh` exports the commit with `git archive` and links main's
    untracked data into it, as the worktrees are linked. A check therefore sees committed code only.
  - **What the comparison removes before it hashes a file:** the dates in a PDF; in a text file, the date and the git commit of the
    caption line, and the absolute path of the code tree (two CSV files record it: `round_runs.csv` and the raw UCJ table).
  - A study that fails must fail in both with the same last log line (the eight of the handoff).
  - `--only <substring> ...` draws and compares only the studies named: a worker's own check.
- **The machine:** every report process and every pytest run starts through `tools/with_slot.py`: two slots for reports, one for
  pytest, shared by the lead and all workers.

## 6. Rules for a worker

**Goal:** inside your files, code that reads at once, says its types, comments in a clause, takes a new case without an edit of
its functions, and is no longer than it needs to be; every report unchanged. The four kinds of step:
1. Remove what nothing uses: imports, locals, branches that cannot run, functions and constants that no module, no test and no
   script outside sqdlab reads (`definitions.txt` and `outside_surface.txt`, section 9; grep the repository and main's folder before
   deleting).
2. One function where the same lines are written two or more times; an existing helper where a function writes out what the helper
   does (`systems_of`, `stacked`, `figure_means`, `panels`, ...).
3. Simpler code for the same result: a clearer expression, less nesting, one pass in place of two.
4. An import inside a function moved to the top, when it hides no cycle and loads nothing heavy (pyscf, ffsim, block2 and pyci stay
   inside functions).

**Comments, types, extension, readability** (the owner, 23:05; the full text the workers got is `briefs/addendum_owner_requirements_2026-11-25_2305.md`):
- **A comment or a docstring has about 20 words at most.** A docstring: one sentence, what the function returns or draws; one short
  line for an argument whose name and type do not say what it is; the unit of a number. Out: who asked and when, quotations,
  references to plans, history, what the caption string below already says, a restatement of the code. The removed text stays in git
  at `50b67baa`. A string that reaches a report (a description, a note, a label, a caption, a header) is not a comment and does not
  change.
- **Type hints** on every parameter and return of every function, and on a constant whose type its value does not show; the precise
  type, `Any` only for what can be anything.
- **Cases in a table, not in branches:** where a function picks its behaviour by a name (a factor's column, a kind of decision, a
  quantity) and the cases follow one pattern, the cases are a module-level table of small records; a new case is a new entry.
- **Arguments, not module state:** a function gets what it needs as arguments.
- **One job per function:** a function of more than about 80 lines with clear stages calls named private helpers; no expression that
  needs a comment to be followed.
- A worker builds no registry, base class or plug-in loading: the extension points of the core are section 6b, the lead's.

**Where the report check cannot see** (wave 2): 160 functions are run by no stored report (section 7): they launch runs
(`sweep.py`, the driver arguments of `registry.py`) or compute what the reports read from caches. A wrong statement there shows in
no report, and in the first case it launches the wrong run. In those functions only comments, docstrings, type hints and line
breaks change: the syntax tree, docstrings and annotations removed, stays the same, and the worker checks that. Each part's list:
`analysis/parts2/<part>_functions_the_report_check_cannot_see.txt`.

**Fixed:**
- **Every report comes out the same**, file for file. A change to a caption, a label, a number's format or a file name is not
  restructuring. If the code looks wrong, write it in your notes; do not fix it.
- **Your files only.** Other modules, including `figures_shared.py` and `plots.py`, are someone else's or held for wave 2. A helper
  only your files need goes in your files. A repetition you see across your files and another part's: a note.
- **The names other code reads from your files keep their name, arguments and behaviour:** those another sqdlab module imports, and
  those in `outside_surface.txt`. A name only your files and the tests use is yours to change; then change the tests that name it,
  and only those lines.
- **Tests are the specification:** no test is deleted or weakened; a test edit follows a rename or a removed private helper.
- **No feature is retired.** A function or branch that no stored report runs (`lines_never_run.txt`) but that a study could still
  declare stays; list it in your notes with its size. Only code that cannot be reached by any declaration is dead.
- **The owner's code style** (`AGENTS.md`, handoff section 1): direct functions; long descriptive names, no abbreviations; explicit
  arguments; no default changed.
- **Lines are not saved by packing:** one statement per line, no `;`, no line longer than 150 characters.
- No new dependency, nothing installed. Never `uv run`: `/Users/rodrigo/Desktop/my_repos/seniority-sqd/.venv/bin/python`.

**Working:**
- Every command from your own worktree (`cd <your worktree> && ...`); never edit the lead's worktree or main's folder.
- Small commits on your branch, each restructuring only, each message saying what moved or went and why it cannot change a report.
  Stage by path (`git add <file>`): the worktree is full of links to main's data, so never `git add -A` or `git add .`. No merge, no
  push, no branch, no subagent.
- After each commit: `check_names.py` on your files; the tests that use your modules, through the pytest slot.
- After every few commits, and at the end: `tools/full_check.sh <your branch> <part>_<n> --only <your studies>`; `verdict.txt` must
  end with `0 different` and `exit 0`. It draws committed code, so commit first.
- Write `notes_<part>.md` in the notes folder (section 9) within your first few commands and add to it as you go: each commit and
  its check; what you looked at and left, and why; features no stored report runs; anything that looks wrong.
- Stop when another hour would save little. Report: the commits, the lines before and after per file, the last check's verdict
  lines, and the open items.

## 6b. The extension points of the core (the lead, after the wave-1 merges)

**What "open for extension" means here:** a new figure family, table family or analysis step is a new module, or a new function in
its family's module, and no line of `figures.run`, `tables.run` or `report` changes. Today each of the three names every function it
calls: `figures.run` lists 17 family functions, `tables.run` 20 table functions, `report._run` 11 analysis modules.

**The mechanism, the same three times, kept small (a list, a decorator, a `Protocol`; no class hierarchy):**

| core | calls | a part registers with | what the core knows of a part |
|---|---|---|---|
| `figures.run` | every registered figure family, in the order of their positions | `@figure_family(position=...)` | `(study, data, output) -> list[Made]` |
| `tables.run` | every registered table family | `@table_family(name, position=...)` | `(study, data, output, out) -> list[str]` |
| `report._run` | every registered analysis step | `@analysis_step(position=...)` | `(inputs: ReportInputs) -> None`, `ReportInputs` a frozen dataclass of the study, the run tables, the references and the output folder |

- **The core depends on the signature, the parts on the core** (dependency inversion): `figures.py` no longer imports a family by
  name. It imports every module `sqdlab/figures_*.py` it finds and draws what they registered. A new family is a new file.
- **A family decides whether it applies.** Today `figures.run` knows that a study of runs decided during the run draws no benchmark
  and no diagnostics; that test moves into those two families.
- **The order of the figures in a report stays what it is**, so the positions are explicit numbers with gaps (10, 20, ...): the
  README index and `all_figures.tex` list the figures in the order drawn.
- **Not in this step:** the validation of a study's sections in `config.py` (940 lines; each family should own the keys of its
  section). It is planned with wave 2, part F.
- Each of the three is one restructuring commit, checked like every other.

## 7. Candidates only the owner can retire

From a line trace of every stored study's report (38 processes: the 35 studies and the two grids' figures and tables) and of the test
suite, both on `50b67baa` (`analysis/lines_never_run.txt`, `analysis/functions_run.tsv`):

- Of sqdlab's 13,334 executable lines the reports run 10,321 (77 %), the tests 9,201 (69 %), one or the other 11,863 (89 %).
- 160 functions are entered by no stored report: 2,313 lines of source. Most cannot be retired:

  | what | lines | why no report runs it |
  |---|---|---|
  | `error_bound_runs`, `ucsf_states`, `preparation_states`, `subspace_states`, `references`, `error_bound`, `baseline_states`, `dmrg`, `round_states` | about 1,070 | the computing side of a cached result: the check clones each report's `cache/`, so only the reading side runs. Needed when the cache is cold; several are also read by scripts under `experiments/` |
  | `sweep.py`, the driver arguments of `registry.py`, `prepare_ucj.py`, the directory names of `layout.py`, `benchmark.regenerate_ucj` | about 460 | they launch runs; a report never does |
  | the `main` of `ablate`, `diagnose`, `report`, `benchmark`, `error_bound_runs` | about 85 | command-line entry points |

- **The candidates** (a decision each; none is taken here):

  | candidate | lines | what would go |
  |---|---|---|
  | `power.py` | 481 (the module) | the pilot power analysis, `python -m sqdlab.report <study> --only power`; no stored report runs 305 of its lines, its tests do |
  | `inventory.py` | 291 (the module) | the inventory of legacy data, a command-line tool; no report runs it, its tests run most of it |
  | `residual_qq`, `round_shares`, `seniority_shares`, `runtime`, `lognormality` (figures) and `rounds.sector_share_summary` | 126 | the figures of `[diagnostics] statistical_and_sampling_figures = true`, which no stored study sets; no test runs them |
  | `benchmark.role_points`, `references.duplicate_frames`, `load.ccsd_source_kind`, `rounds_decided_during_the_run.verdicts_over_systems` | 24 | named by tests only, or by nothing |

  `sqdlab/legacy/` (562 lines, "declared temporary" in the architecture notes) is not in this list: the reports run 91 to 99 % of
  it. It writes the code-regime and stale tags of the captions; retiring it changes every caption of the legacy data.

## 7b. What wave 1 did, found and left (the four workers' reports; their notes are `notes/notes_<part>.md`)

| part | commits | lines before -> after | docstring lines | what changed most |
|---|---|---|---|---|
| A, figures of the runs decided during the run | 12 | 1,169 -> 1,149 | 102 -> 56 | `round_curve`, `point_label`, `_reference_curves` used where the lines were written out; x axes as tables; the decisions figure in two |
| B, configurations, labels, settings, after every round | 10 | 1,630 -> 1,703 | 151 -> 105 | five long functions split into named helpers; axes and score views as tables of records |
| C, figures of the fixed-round reports | 10 | 1,376 -> 1,412 | 123 -> 80 | `benchmark` from 124 lines to 25 plus helpers; the round-score figures share setup and caption code |
| D, tables | 12 | 1,063 -> 1,090 | 90 -> 62 | braced system label, factor effect table, design labels, criterion order written once; 26 long lines wrapped |

Together 5,238 -> 5,354 lines (+2 %): under the order of goals of 23:05 the shorter comments (about -150 lines) were outweighed by
the typed helpers and tables that the split functions needed. Every function of the four parts is typed. No test changed.

**Repetitions that cross parts** (wave 1 could not merge them; wave 2, part G):
- The ramp colour `ramp(0.45 + 0.5 * i / max(n - 1, 1))`: twice in `figures_rounds_decided_during_the_run`, twice in `figures_configurations`.
- The point label (`point_label` of part A): also written out in `figures_configurations` and in `figures_shared.hci_curves`.
- The Hilbert-space dimension `int(sector_dimension_lines(study, system, [])[0][1])`: in three figure modules.
- The design -> label dictionary: `tables.design_labels`, `figures_configurations`, `figures_rounds_decided_during_the_run`; its home is `rounds_decided_during_the_run`.
- Which declared level a stored value is: `tables.factor_level_label` and `figures_configurations`.
- The geometric mean `np.exp(np.log(x).mean())`: three times in `rounds_decided_during_the_run`, once in `error_bound_runs` (the copy in `tables` clips at 1e-12 Ha first).
- Three pairs of figures drawn twice: `round_score_distribution` / `setting_score_distribution` (the re-binning), `sector_rounds` / `setting_sector_rounds`, `error_vs_funded_ucsf_states` / `setting_error_vs_funded`.
- `ROUND_SCORE_TEXT` and `SCORE_SHORT`: two tables with the same keys. Private names read across modules: `_reference_curves`, `plots._data_points`.

**Looks wrong, read but not verified, not fixed** (a fix would change a report or a behaviour; candidates for the bug ledger):
- Captions that reach the reports carry who asked and when: "Benchmark curves (owner, 2026-11-25)", "(main session, ...)", the scorer-ratio caption's "(owner, 2026-11-24)".
- `figures_rounds_decided_during_the_run`: the trajectory figures read b from each curve's keys, which hold b only when it varies within a group (a KeyError otherwise); the paired decision compares `system` without `astype(str)`; the policy caption counts combinations with `figure_factors` and names them with `factors`.
- `figures_setting_diagnostics`: the heat map writes 10^{-12} by hand, not `EXACT_WEIGHT_FLOOR`. `figures_label_placement`: a placed leader is sampled at 20 points, a new one at 30.
- `figures_subspace_states_and_round_scores.finals_of` compares with `==`: a panel whose key holds a missing value gets no final-state stars. `figures_diagnostics.error_vs_funded_ucsf_states` fails on a curve with a missing round count; `seniority_shares` hatches by the round counts of the whole study, `round_shares` per system.
- `tables.write` with an empty frame removes the untagged file only (a stale tagged one stays); the decision tables write an undeclared system name unescaped (`_` would break LaTeX); `scorer_comparison` reads `study.experiments[condition]` unguarded; `final_state_table` fails when a cell has no `round_psi0` row at round R; `headline` with several seniority sets raises on a missing `senset`.

**Changed on invalid input only** (part B): an x axis that is not in the axis table raises `KeyError` where the old code took its last branch.

**Left unsplit** (part A): `rounds_decided_during_the_run` (122 lines), `..._trajectories` (103), `..._smallest_and_largest_b` (74): their stages share 10 to 20 local values.

## 7c. What wave 2 did, found and left (notes: `notes/notes_<part>.md`)

| part | commits | lines before -> after | docstring lines | what changed most |
|---|---|---|---|---|
| E, analysis of the runs decided during the run | 8 | 2,827 -> 2,652 | 486 -> 221 | `run` calls one helper per stage; one reader of the study section for twelve copies; ratio axes as a table |
| F, study declaration, registry, layout | 4 | 2,139 -> 2,152 | 181 -> 160 | `config._check_analysis` (330 lines) in named checks, same order and messages; 193,837 old-against-new loads of every study file and its mutations, none different |
| G, plot primitives, shared figure code, provenance | 8 | 6,275 -> 6,388 (13 modules) | 302 -> 210 (its four files) | `legend_below`, `result_text`, `fixed_conditions_lines` in named steps; the repetitions across the figure modules written once in `figures_shared` |
| H, loading and fixed-round analysis | 7 | 3,153 -> 3,081 | 411 -> 255 | `benchmark.run`, `analysis.prepare`, `diagnose.run` in named stages; the benchmark's companion curves as a table |
| I, states, rounds, run side | 6 | 3,579 -> 3,501 | 499 -> 349 | `sweep.py` one statement per line (353 -> 440 lines, the same syntax tree); the round-score loop written once |

**The functions no stored report runs** (160 at the snapshot; they launch runs or compute what the reports read from caches) **kept their
statements in every part**: checked by each worker and again by the lead at each merge (`tools/same_statements.py`: E 29 of 29, F 15 of
15, G 6 of 6, H 16 of 16, I 94 of 94). In `registry.py` only `_read_prior` changed; `layout.py`, `columns.py`, `stats.py`, `dmrg.py`,
`baselines.py`, `references.py`, `store.py`, `seniority.py` and `subspace_states.py` have no statement changed.

**A slip of the lead's own, found by worker I and put right** (`e0557c14`): `c82ea071` moved `file_hash` to `store.py` without its
`@lru_cache`, which stayed in `round_states.py` on the next function. No report changed; files were hashed again on every call. Every
decorator of the package is now as at the snapshot (checked).

**Repetitions still there** (each needs a decision on its home, or sits where the report check cannot see):
- The design -> label dictionary and the level-of-a-stored-value lookup: `tables`, `figures_configurations`, `figures_rounds_decided_during_the_run`; their home is `rounds_decided_during_the_run`.
- The geometric mean `np.exp(np.log(x).mean())`: `error_bound_runs.geometric_mean`, `serving_every_system`, and a clipped copy in `tables`.
- Three write-then-rename helpers (`references._atomic_savez`, `store._cached`, `baselines.cached_curve`); two FCIDUMP header readers (`references._integrals`, `seniority.active_space`); the same argparse `main` in `ablate`, `benchmark`, `diagnose`.
- `[*CURVE, 'shots']` written out in several modules (`benchmark.CURVE_POINT` exists); `layout._PRIORS` and `registry._PRIOR_OF_CONFIG_FLAG` map the same four priors from different inputs.
- The rest of the three figure pairs (`round_score_distribution` / `setting_score_distribution`, `sector_rounds` / `setting_sector_rounds`, `error_vs_funded_ucsf_states` / `setting_error_vs_funded`): they differ in colours, marker sizes and layout, so they are not one figure.
- The module state of `figures_shared` (`_STUDY`, `_SPIN_TARGETED`, `_SECTOR_KINDS`, `_REPORT_PREFIX`) and `plots.UNNAMED_ANGLES`: `emit` reads it and tests patch it. To pass it as an argument, `figures.run` would hand each family one frozen context as a fourth parameter.

**Looks wrong, read but not verified, not fixed** (more candidates for the bug ledger, beside those of section 7b):
- `config`: `benchmark.hci.labelled_eps` accepts `true` (a bool is an int) while `eps` refuses booleans; a trajectory's `held` accepts declared levels only, where `setting_diagnostics` and `benchmark_after_every_round` also accept extension levels; the `rank_by_least_work` error message says "plan 3.5" (tested text).
- `rounds_decided_during_the_run`: `arm_rows` indexes the section directly (a KeyError if it is not declared); `shots_factor`, `epsilon_1_factor` and `surface_factors` raise a bare `StopIteration` when a design lacks the factor; the caption of `scorers_not_drawn_text` carries "(owner, 2026-11-23)".
- Annotations that were wrong and are corrected (no behaviour): `benchmark.run` returns the cells table, not `None`; `subspace_ground_energy` and `recorded_d_res_difference` return arrays.

**Left unsplit because the report check cannot see them:** `error_bound_runs.run_row` (123 lines), `ucsf_states.RunStates.__init__` (116), `sweep.execute` (113), `sweep.plan` (90), `preparation_states.run_rows` (88). Left unsplit because their stages share 10 to 20 local values: `figures_rounds_decided_during_the_run.rounds_decided_during_the_run` (122) and `..._trajectories` (103).

## 7d. The package at the snapshot and now

| | `50b67baa` | now |
|---|---|---|
| modules | 46 | 57 |
| lines | 18,671 | 19,037 |
| largest module | 4,694 (`figures.py`) | 1,298 (`rounds_decided_during_the_run.py`) |
| functions | 944 | 1,133 |
| functions over 80 lines | 19 | 7 |
| functions without full type hints | 61 | 0 |
| docstring lines / comment lines | 2,303 / 506 | 1,542 / 320 |
| docstrings over 30 words | 386 | 137 |
| lines over 150 characters | 364 | 192 |
| hidden import cycles | 6 | 2 (`registry -> layout`, `seniority -> dmrg`) |
| places that name every part they run | `report._run` (11), `figures.run` (17), `tables.run` (20) | none: parts register themselves |

## 8. Log

- 2026-11-25 22:05: tests of `50b67baa`: section 2.
- 11:00: `sqdlab.inventory` retired on the owner's word ("let's retire inventory"); README, the architecture notes and the bug
  ledger updated on the branch; merged into `main` without the changes to those two documents (a patch, section 0), the branches removed.
- 10:25: `2e4837b6`, the architecture notes (section 3.14). The names scripts outside sqdlab read: 140 of 140 present, 109 functions
  with the snapshot's parameters.
- 10:23: **the full report check of the final state `e0557c14` passes**: 35 studies, 7,800 files identical, the same eight
  failures; the grids' figures and tables, 470 identical (`checks/final_e0557c14/verdict.txt`). Tests 1,073 passed, the same 3 failed.
- 09:58: all of wave 2 merged (`dcffff9a` H, `9d70a320` G, `e5b9f9bd` F, `b8177b76` E, `f5498106` I), the tests at the baseline after
  each (1,073 passed, the same 3 failed); `e0557c14` puts `file_hash`'s `lru_cache` back. The final tests and the full report check of
  `e0557c14` are running; it replaces the separate check of H, G and F, which was stopped to free the machine.
- 2026-11-26 09:37: resumed on the owner's word. Tests on the G merge rerun, then F merged and one full check of H, G and F together;
  workers E and I resumed from where they stopped.
- 01:01: **paused on the owner's request** (his usage limit): workers E (8 commits, tip `9b55ebc1`) and I (2 commits, tip `1c8a3043`)
  stopped with nothing uncommitted; the tests on the G merge and the full check of the H merge stopped unfinished; lead at
  `9d70a320` (H and G merged, F not yet).
- 00:57: workers G (8 commits) and F (4 commits) done, each with a clean partial report check; the lead checked by syntax tree that
  the functions no report runs kept their statements (G: 6 of 6; F: 15 of 15, and in `registry.py` only `_read_prior` changed).
  G merged as `9d70a320`; F next. Tests on the H merge: 1,073 passed, the same 3 failed.
- 00:55: worker H done (7 commits, 3,153 -> 3,081 lines, docstring lines 411 -> 255); its 16 functions the report check cannot
  see have the same statements (checked again by the lead, `tools/same_statements.py`); merged as `dcffff9a`; worker I started.
- 00:44: **the full report check of `8a1406d7` passes** (wave 1 merged, the three extension points): 35 studies, 7,800 files
  identical, the same eight failures; the grids' figures and tables, 470 identical (`checks/wave1_merged_and_registries_8a1406d7/`).
  The B merge alone (`098363cf`) passed the same at 00:19.
- 00:25: wave 2 launched: E, F, G, H (section 4).
- 00:17: `8a1406d7`, figures.run and tables.run draw the registered families (section 6b, the second and third). Tests 1,073
  passed, the same 3 failed. All four worker branches are merged (`098363cf` B, `7eb59d5e` C, `d489b0a4` A, `37f12433` D), the tests
  as the baseline after each. **Report checks:** the B merge on its own (running); C, A, D and the registries together in one
  check of `8a1406d7` (queued), not one check per merge: each branch passed its own partial check, the files are disjoint, and one
  full check takes 40 minutes. If it differs, the merges are checked one by one.
- 23:56: all four workers done; B merged (`098363cf`), tests as the baseline. Section 7b.
- 23:54: `5494c86b`, the analysis steps register themselves (section 6b, the first of three): tests 1,070 passed and the same 3
  failed; **full report check passes**, 7,800 + 470 files identical (`checks/analysis_steps_5494c86b/verdict.txt`).
- 23:16: **the full report check of `c82ea071` passes**: 35 studies, 7,800 files identical to the reference, none different, the
  same eight failures; the grids' figures and tables, 470 files identical (`checks/step2_c82ea071/verdict.txt`).
- 23:06: the owner's requirements of 23:05 sent to the four workers (section 1, section 6).
- 22:51: the snapshot code's second drawing of every report: section 2. Line trace: section 7.
- 22:38: `09ecc7f6`, `figures.py` split (the same 248 top-level statements before and after, compared by their syntax trees);
  `c82ea071`, four cycles broken. Tests: 1,067 passed, the same 3 failed. sqdlab: 18,865 lines (194 more: the new modules' imports
  and docstrings).

## 9. Where things are

Scratchpad of the lead session (`/private/tmp/...`, lost at a reboot; the tools and notes are copied to
`experiments/sqdlab_refactor_2026-11-25/` of this worktree at the end):

`S = /private/tmp/claude-501/-Users-rodrigo-Desktop-my-repos-seniority-sqd-sqdlab-refactor/4c8253c6-f6ba-464e-aaef-c9b6579d1763/scratchpad`

- `S/tools/full_check.sh`, `S/tools/with_slot.py`, `S/tools/report_every_study.py`, `S/make_check_tree.sh`, `S/compare_check.py`,
  `S/check_names.py`.
- `S/analysis/after_step2/definitions.txt` (every top-level name of every module: its lines and which modules, tests and outside
  scripts name it), `outside_surface.txt`, `S/analysis/lines_never_run.txt`.
- `S/checks/<name>/verdict.txt`: every check run. `S/notes/`: the workers' notes.
- `S/split/`: the script and the plan that split `figures.py`.
- A copy of the tools, the analysis files and the briefs is in `experiments/sqdlab_refactor_2026-11-25/` of this worktree (untracked).
