# Plan: the number of rounds and the shots of each round decided during the run (2026-11-19)

Status (2026-11-20): steps 2-5 COMMITTED with this page, the sweep driver's support in the commit after it; sqdlab's support
stays uncommitted (owner: its analysis will change, `docs/unsolved/plan_2026-11-20_analysis_of_the_factorial_grid_of_the_new_loop.md`).
Status (2026-11-19, evening): steps 1-5 IMPLEMENTED (step 1 committed `d7f04a80`, after the default pair order switch
`eab826b9`; steps 2-5 uncommitted, checks passed: suite = baseline + new tests, 11 of 11); step 6 DONE (inventory row 58). Section 3.5
(the sweep driver and sqdlab) implemented on the owner's word the same evening, uncommitted (architecture §3.13, §3.14); the first runs at
N2 (10e,14o) added (owner: all 19 arms, replicate 1; run folder README).
Was: DECIDED by the owner on 2026-11-19, NOT implemented. Another session implements it and makes the first runs
(`docs/handoff_2026-11-19_implement_the_rounds_and_shots_per_round_policies.md`). The method is the owner's sketch "New
Adaptive Sampling with Expanding Sector Set" (revised 2026-11-19: `docs/handoff_2026-11-18_number_of_rounds_from_the_energy_lowering_per_round.md`
holds the first version). The numbers behind the choices:
`experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/rough_numerics_from_stored_runs/rough_numerics_report.md`.

## 0. What the owner decided (2026-11-19)

1. Both budget rules stay as options. One argument for the shots-per-round policy, usable only together with the argument
   that makes the run end by a threshold; the thresholds are arguments. Clean and open for extension.
2. A run that ends by a threshold has NO caps: no total number of shots and no number of rounds ("I want no caps for now").
3. Round 1 gets b shots per seed state.
4. No rule ties ε2 to ε1. The round summary gets columns with the summed D_res of the round's candidates.
5. The residual norm, not squared, becomes a value of both `--adaptive_sampling_scorer` and `--sector_admission_scorer`;
   both forms are tested.
6. `--fermi_level_distance_in_any_frame` and the refusal it lifts are removed, in a commit of their own, first.
7. The work goes on `main`. This session writes the plan and the handoff only; it implements nothing and runs nothing.
8. The first runs: with the orbital rotation, no time limit on a run, 4 or 5 processes at the same time.

## 1. Command line

| argument | values | meaning |
|---|---|---|
| `--rounds_policy` | `fixed_number_of_rounds` (default: today) / `until_energy_lowering_below_threshold` | when the rounds end |
| `--rounds_policy_energy_lowering_threshold` | float > 0, Ha (ε1) | the run ends after the first round r ≥ 2 with E0_{r−1} − E0_r below it |
| `--shots_per_round_policy` | `even_split_of_total_shots` (default: today) / `fixed_shots_to_lowest_scored_state` / `fixed_shots_to_highest_scored_state` | how a round's shots are set |
| `--shots_per_round_policy_fixed_shots` | integer ≥ 1 (b_min or b_max) | the shots of the lowest-scored (highest-scored) funded state in a round; the others in proportion to their scores |
| `--shots_per_round_policy_score_floor` | float > 0, the allocation score's unit; optional; lowest-scored rule only | a state scoring below it gets no shots in that round |
| `--sector_admission_scorer` | `support_residual_norm` (D_res, Ha²: today) / `support_residual_norm_not_squared` (sqrt(D_res), Ha: new) | the admission score |
| `--adaptive_sampling_scorer` | … / `residual_norm` (Ha²: today) / `residual_norm_not_squared` (Ha: new) | the allocation score |
| `--sector_admission_threshold` | exists (ε2), in the admission score's unit | unchanged |
| `--shots`, `--adaptive_n_rounds` | exist | refused under the new policies: such a run has neither |

- `until_energy_lowering_below_threshold` and a score-driven shots policy go together, both ways (an even split needs N and
  R; the owner wants the score-driven budgets only in runs that end by themselves).
- With the defaults a run is today's run, argument for argument and draw for draw.

## 2. What a run does under the new policies

Round 1: `fixed_shots` shots on each seed state, split equally (no score exists before round 1; with one seed sector this
is the sketch's B_1). Rounds r ≥ 2:
1. admission as today: H ψ₀ on the determinants generated from the sampled ones, summed per sector (D_res); a sector is
   admitted when its admission score is above ε2;
2. the allocation score s_i of every admitted state, as today (the sketch's dictionary);
3. the funded states: s_i > 0, and s_i ≥ the floor if one is given. The round's shots:
   lowest-scored rule B_r = ceil(Σ_funded b · s_i / min_funded s), highest-scored rule B_r = ceil(Σ_funded b · s_i / max s);
4. if no state is funded the run ends (`no_score_left`); the round is recorded with 0 shots (its scores and its candidates'
   admission scores stay in the round history) and is not sampled or solved;
5. B_r split over the funded states in proportion to s_i with today's rounding (`_distribute_weighted`); sampling; spin
   completion; the solve at the target spin;
6. the run ends after this round if E0_{r−1} − E0_r < ε1 (`energy_lowering_below_threshold`), or if the solve failed
   (`no_ground_state`). Round 1 never ends a run (the sketch's E^(0) = 0).

## 3. Code, file by file

### 3.1 `adaptive_round_policies.py` (new; a DRAFT is in the repository, never imported, never run)

In the idiom of `en_csf_angle_options.py`: the values of the two arguments with their labels and file tokens, the rule
functions, the builders of the two functions `adaptive_sample` takes, the file tags, and the one validation function
`round_policy_option_errors`. Review the draft line by line against sections 1 and 2, write its tests, remove its DRAFT
paragraph. A shots rule is `scores -> (shots of the round, funded states)`; a rounds rule is `round summaries so far ->
reason or None` (it reads the summaries, not only the energies, so a rule such as "two quiet rounds in a row" needs no new
plumbing). The exponent γ of the sketch is the keyword `exponent` of the rule functions, 1 everywhere, no argument.

### 3.2 `utils_sample_reallocation_optimized.py`

**a. `adaptive_sample`: two optional arguments, `shots_of_round_fn` and `stop_reason_fn`.**
- Both None: today's loop over `_round_schedule`'s list. Nothing in it may change what is drawn.
- Both given ("score-driven"): `total_shots` and `n_rounds` must be None (make both `Optional`; ValueError otherwise),
  `adaptation` must be 1, `first_round_uniform_frac` None, `scorer_args.diagonalize_fn` not None. One without the other:
  ValueError.
- The `for r, budgets in enumerate(schedule)` becomes a loop that both modes share and that ends on a reason (the fixed
  mode: after its last scheduled round). In the score-driven mode, per round: admission as today but WITHOUT the refusal
  "fewer shots than admitted states" (under the highest-scored rule low states get less than one shot by design); round 1:
  `shots_of_round_fn(None, S)` split by `_distribute_uniform` and recorded as `shots_explore`, as today's round 1; rounds
  ≥ 2: the scores first (move today's scoring block into one local function used by both modes; same calls in the same
  order), then `shots, funded = shots_of_round_fn(scores, S)`, then `_distribute_weighted` with the weights
  `where(funded, scores, 0)` normalized.
- `shots == 0`: section 2, item 4. The round's row of the round summary repeats the last E0 and has `new_this_round` 0.
- After the round's solve and summary row: `stop_reason_fn(round_summary)`.
- `adaptive_sample` keeps its return signature; the reason is in the last row of `round_summary` (`stop_reason`).
- `GlobalContext.total_rounds` is None in the score-driven mode: the scorers refused under sector admission
  (`SCORERS_BLIND_TO_NEVER_SAMPLED_STATES`) are refused in this mode too; check that no other scorer reads it.

**b. Draws of a score-driven round: counts from `state_rng.multinomial(shots_i, probs)`** (then the drawn indices are
`np.flatnonzero(counts)` and their counts `counts[those]`), not `state_rng.choice(..., size=shots_i)`. Reason: with no caps
the lowest-scored rule can ask for 1e8 to 1e10 shots in one round (stored scores, rough numerics section 2), and `choice`
allocates one integer per shot (80 GB at 1e10); the multinomial needs memory in the number of listed determinants only. The
law is the same. The fixed mode keeps `choice`, so every stored run still reruns draw for draw.

**c. Admission scorers: a table instead of the one constant.**
`SECTOR_ADMISSION_SCORERS = {"support_residual_norm": D_res itself (Ha²), "support_residual_norm_not_squared": sqrt(D_res)
(Ha)}`; `SECTOR_ADMISSION_FILE_TOKENS` gets `"support_residual_norm_not_squared": "rootDres"`; `SECTOR_ADMISSION_SCORER`
stays as the name of the first (imports use it). A sector is admitted when the scorer's value is above the threshold.
`round_history`: `admission_score` = the value the run used; `admission_support_residual_norm` = D_res in Ha² in every
run (so the analyses keep one column). The two error messages "the only scorer is …" / "the only one is …" change, and
with them `test_sector_admission.py:116` and `test_sector_admission_without_a_pool.py:190`;
`test_sector_admission.py:315-316` compares the tokens with `sqdlab/registry.py`'s `SECTOR_ADMISSION_SCORER_OF_FILE_TOKEN`:
add `"rootDres"` there and the new value to that knob's `choices` (the only sqdlab lines of this plan).

**d. Allocation scorer `residual_norm_not_squared`:** `make_residual_norm_scorer(args, squared=True)`; with
`squared=False` the returned score is the square root of today's value (also in the branch with amplitude access). In
`main.py`, find every place that names `residual_norm` (scorer construction, the help text, the amplitude-access option,
the `_noqsenseamp` token, the options it needs) and treat the new name alike.

**e. Round summary columns** (`main.write_round_summary`, written only when the rows have them, like the `rebuild_*`
columns, so the files of other runs keep their header): for every run with sector admission `summed_dres_newly_admitted`
and `summed_dres_left_outside` (Ha²: D_res summed over the round's candidates that the round admitted / left outside;
empty in round 1); for score-driven runs also `shots_round` and `stop_reason` (empty until the last row).

### 3.3 `main.py`

- The five arguments (`choices` from the two tables). `--shots` and `--adaptive_n_rounds` get the argparse default None;
  a function called at the top of `validate_arguments` fills 10000 and 4 under the default policies and passes
  "given or not" to `round_policy_option_errors` under the new ones (tests build their arguments with
  `make_parser().parse_args(...)` and then call `validate_arguments`, so the filling must live there).
- `validate_arguments`: the messages of `round_policy_option_errors` as one ValueError; plus, under the new policies, a
  scorer outside `SCORERS_BLIND_TO_NEVER_SAMPLED_STATES` and a run that solves every round.
- `round_schedule_options`: no `_round_schedule` under the new policies; it returns the two functions
  (`shots_of_round_function`, `stop_reason_function`). The second `_round_schedule` call (about line 1691) and the
  shots-per-CSF warnings (about lines 1711, 1891) are for the fixed schedule only.
- File names: every `_shots{args.shots}` (about lines 1867, 2194, 2359) becomes `_shots{shots_file_tag(...)}` and
  `_rounds{args.adaptive_n_rounds}` (about line 2136) becomes `_rounds{rounds_file_tag(...)}`: `_shotsbmax100000`,
  `_shotsbmin100f1e-06`, `_roundsdE1e-05`. The tags are short because the export names are close to the 255-character
  limit: add a test that the longest name main.py can write for the first runs of section 5 (prefix `scorer_diagnostics_`,
  the [2Fe-2S] file stem, scorer `residual_norm_not_squared`, a floor) stays at or below 255 characters.
- The admission file token of the new admission scorer; `total_shots=None, n_rounds=None` and the two functions passed to
  `adaptive_sample`.
- After `adaptive_sample`, for a score-driven run, one line to stderr: `[ROUNDS] rounds=<r> shots=<total> stop=<reason>`
  (as `[THETA_REBUILD]` is written; the driver will parse it later).
- `--read_only` post-processing of a sample drawn under the new policies (spin completion, the final solve, the orbital
  rotation): the call carries the same policy arguments as the sampling call; nothing is sampled; the file names it writes
  use the same tags. The first runs need it (section 5): test it on a small system.

### 3.4 Removal of `--fermi_level_distance_in_any_frame` (the first commit, alone)

The flag changes nothing a run computes: `fermi_level_distance` ranks pair excitations by distance in orbital index from
the Fermi level, and the flag only lifts the refusal of that order where the orbital energies do not ascend over the
window. Remove the flag and the refusal; the order then runs in any frame.

| file | what |
|---|---|
| `main.py` | `refuse_fermi_level_distance_outside_the_hf_frame` and its two calls (in `compute_pair_selection` and in `main()` before the cache read); the parameter `fermi_level_distance_in_any_frame` of `compute_pair_selection` and `UCSFs_from_pair_amplitudes` and the two places `main()` passes it; the check in `validate_arguments`; the argument |
| `ucsf_pair_excitation_orders.py` | the module docstring's lines on the order and its entry in `UCSF_PAIR_EXCITATION_ORDERS`: "distance in orbital index; an energy order only where the orbital energies ascend over the window (the HF frame)". The file has an uncommitted edit of the owner (section 6): stage only your own lines |
| `experiments/parameter_sweep_naive_grid_search.py` | the driver option, the line that appends the flag to main.py's command, the two `param_ranges` lines |
| `sqdlab/registry.py` | the knob `fermi_level_distance_in_any_frame`, whole. Stored records carry the key; `normalize_config` reads only the knobs, so they load as before and land in the same cells as new records |
| `studies/fe2s2_10o_final_improved_supercharged_end_to_end.toml` | the three `fermi_level_distance_in_any_frame = true` lines |
| `test_suite/test_sector_admission.py` | the flag in the command near line 146; `test_fermi_distance_frame_check_does_not_depend_on_the_cache` (it tests the refusal) is replaced by a short test that the order runs with orbital energies that do not ascend, on a cold and on a warm cache |
| `test_suite/test_sqdlab_sweep.py` | the lines on the flag in `test_a_declared_pair_order_keys_the_warmup_…` |
| `docs/20_CODE__ARCHITECTURE.md` §3.8, `docs/21_CODE__BUG_LEDGER.md` (O-42, finding 1) | one sentence each: removed on this date, by the owner's word |

Not touched: the launch scripts of past experiments under `experiments/` that pass the flag (they are the record of what
ran) and the stored records.
Checks before the commit: the test suite against the baseline of section 6; `rerun_final_study_cells_and_compare.py`
(section 4) prints "11 of 11"; the [2Fe-2S] final study still loads with the same number of runs per experiment as
`results/fe2s2/final_improved_supercharged_end_to_end/csv/fe2s2_10o10e_expandingsectors_round_runs.csv` has.

### 3.5 Not in this pass

The sweep driver (the five options as dimensions, no `--shots` in such a run, the `[ROUNDS]` line parsed into the record)
and sqdlab (the knobs, the parsing of the new file tags, shots used and rounds used as outcome columns, which axis the
figures use). The first runs call `main.py` directly, a sampling call and a post-processing call per run (section 5). The
owner sets up the parameter sweep afterwards.

## 4. Steps, commits and checks

| step | content | check | commit |
|---|---|---|---|
| 0 | the working tree as found: section 6 | — | — |
| 1 | section 3.4 | suite = baseline; "11 of 11"; the study loads | yes, alone (the owner asked for it) |
| 2 | section 3.1 with tests: the two rules on hand-made scores (zeros, a floor, every score 0, one state, ties), the stop rule (one row, lowering above and below, a missing E0), every validation message, the file tags | new tests | no |
| 3 | section 3.2 a, b, e with tests: a small run that ends for each reason (`energy_lowering_below_threshold`, `no_score_left`); the fixed mode draws what it drew (the golden fixtures of the suite) | new tests; suite = baseline | no |
| 4 | section 3.2 c, d with tests: with the same allocation scorer, a run with (`support_residual_norm`, t) and one with (`support_residual_norm_not_squared`, sqrt(t)) sample the same determinants; `residual_norm_not_squared` scores are the square roots of `residual_norm`'s on the same states | new tests | no |
| 5 | section 3.3 | suite = baseline + the new tests; "11 of 11"; `--help` shows the arguments; the file-name length test; a sampling call and its `--read_only` post-processing call with the rotation run on a small system under the new policies | no |
| 6 | the first runs, section 5 | — | no |

- Test suite: `PYTHONPATH=. .venv/bin/python -m pytest -q test_suite` (about 3 minutes). Never `uv run`.
- Number neutrality: `PYTHONPATH=. .venv/bin/python experiments/final_policy_convergence_2026-11-16/rerun_final_study_cells_and_compare.py <a scratch folder>`
  must print "11 of 11 sampled-determinant files identical".
- Commit only step 1. Nothing else is committed and nothing is pushed without the owner's word in that session.
- Documentation at the end (uncommitted): `docs/20_CODE__ARCHITECTURE.md` §3.8 (the two policies, the scorers, the
  columns), one inventory row for the first runs, and this page's status line.

## 5. The first runs of the new loop (declared 2026-11-19, before any run of it)

Questions: does the loop end, and for which reason; what do the two rules spend and reach; do the squared and the
not-squared scores give the same run where they should (admission) and how do they differ where they should not
(allocation). These are also the things the stored runs could not say (score-driven trajectories, more than 5 rounds, a
small round 1). Not a parameter sweep: that is the owner's, later.

- Systems: N2 (10e,10o) at 1.10, 1.50, 2.50 Å and [2Fe-2S] (10e,10o); replicates 1-3 with the final studies' seeds
  (N2 1.10 Å: 629624156, 1076780865, 2539639446; 1.50 Å: 2795045191, 889008655, 1713646775; 2.50 Å: 2036838584,
  3923714957, 2344553581; [2Fe-2S]: 2689948329, 645016387, 3034352549).
- Everything else is the final configuration, the orbital rotation after sampling included (owner, 2026-11-19: "do keep
  orbital rotation"). `main.py` is called directly, twice per run as in the final studies: the sampling call
  (`--sample_only`), then the post-processing call on its sample (spin completion, the solve at the target spin, the
  analytical rotation with 20 macro-iterations). Both are the stored commands of the headline cells, with the removed
  options dropped (`--gradual_sector_growth`, `--sector_step`, `--en_csf_angle_donor_source`,
  `--fermi_level_distance_in_any_frame`), `--shots` and `--adaptive_n_rounds` dropped, the new arguments added, and the
  seed, cache and output folders replaced. The sampling call:
  - [2Fe-2S]: `main.py hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805 0 9 0 9 --mp2_ampld_thrsh 0.0
    --max_seniority 10 --nparal 1 --orbene_source diag_h1 --pair_amplitude_source en-csf --theta_ref_seniority 10
    --eigensolver_tol 1e-08 --cache_dir <cache> --seed <seed> --export_allocation --export_round_history
    --export_subspace_ground_states --adaptive_sampling --per_state_seeding --enforce_spin_symmetry
    --en_csf_angle_cap_magnitude fifth_pi --ucsf_pair_excitation_order fermi_level_distance --adaptive_sampling_scorer en
    --exploration 0.0 --adaptation 1.0 --no_explicit_access_to_qsense_amplitudes --enrich_between_rounds
    --initial_sectors 10 --sector_admission_scorer support_residual_norm --sector_admission_threshold 1e-06
    --en_csf_angle_reference previous_round_psi0 --output_dir <out> --sample_only --sample_output <out>/sampled_sds.txt`
  - N2: the same with `hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_10o10e_FCIDUMP`
    (`1_50`, `2_50`), `--orbene_source sidecar`, `--theta_ref_seniority 0`, `--initial_sectors 0`.
  - The post-processing call: the sampling call with `--sample_only --sample_output <file>` replaced by
    `--enrich_samples --rotate_orbitals --rotation_gradient_method analytical --rotation_max_macro 20
    --rotation_output_dir <out> --read_only --read_from <file>` (the stored one keeps the sampling arguments; here it keeps
    the new policy arguments in place of `--shots` and `--adaptive_n_rounds`).
  - Check both against stored logs before using them (`grep "Running command"` in a `sample_*.log` and a `pp_*.log` of
    `experiments/{N2,Fe2S2}_sweep_final_improved_supercharged_end_to_end_2026-11-18/*states_built_at_admission/`).
  - Keep the stdout and the stderr of every call in files of their own, and read the energies with the driver's own
    functions (`parse_energy_from_stdout`, `parse_rotation_info_from_stderr`, `parse_spin_info_from_stderr` in
    `experiments/parameter_sweep_naive_grid_search.py`); try them first on one stored cell and compare with that cell's
    record (`rotation_info` in its `param_sweep_results_*full*.jsonl`).
- Arms (12 cells each: 4 systems × 3 replicates), allocation by exact PT (`en`) and admission by `support_residual_norm`
  at ε2 = 1e-6 Ha² unless stated:

| arm | rule and b (shots) | ε1 (Ha) | other | runs |
|---|---|---|---|---|
| A1-A3 | highest-scored, 1e3 / 1e4 / 1e5 | 1e-5 | | 36 |
| A4-A6 | lowest-scored with floor 1e-6 Ha, 1 / 10 / 100 | 1e-5 | | 36 |
| A7-A8 | lowest-scored without a floor, 1 / 10 (the sketch as written) | 1e-5 | | 24 |
| B1-B2 | highest-scored 1e4 | 1e-4 / 1e-6 | | 24 |
| B3-B4 | lowest-scored with floor 1e-6 Ha, 10 | 1e-4 / 1e-6 | | 24 |
| C1-C2 | highest-scored, 1e4 / 1e5 | 1e-6 | ε2 = 1e-7 Ha² | 24 |
| D1 | highest-scored 1e4 | 1e-5 | admission `support_residual_norm_not_squared` at 1e-3 Ha: must sample the determinants of A2 | 12 |
| D2-D3 | highest-scored 1e4 | 1e-5 | allocation `residual_norm` / `residual_norm_not_squared` | 24 |
| D4-D5 | lowest-scored 10 | 1e-5 | allocation `residual_norm` with floor 1e-6 Ha² / `residual_norm_not_squared` with floor 1e-3 Ha | 24 |

  19 arms, 228 runs. Order: first replicate 1 of every arm on [2Fe-2S] (19 runs) and a look at their stop reasons, shots
  and wall times; then the rest.
- Compute: the laptop, 5 runs at a time (owner, 2026-11-19: 4 or 5 processes at the same time, the machine can take it),
  each with `--nparal 1`, under `caffeinate`. No time limit on a run (owner). After the first 19 runs, report their stop
  reasons, shots and wall times to the owner before the rest. A run that is still going long after the others: leave it
  running and report it with what its log shows so far.
- Where: `experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/first_runs_of_the_new_loop/`
  (launcher, a README with this design copied in before the first run, the commands as run, logs, outputs, its own UCSF
  cache folder; no stored cache or result is written to).
- Read-out, one table per system and geometry, a row per arm: rounds run, total shots, stop reason, sectors admitted,
  determinants at the end, and the error against FCI (mHa) after the orbital rotation (the quantity of the reports) and
  before it (E0 of the last solved round − E_ref): the three replicates and their median. Beside them the stored headline
  cells at N = 1e5, 1e6, 1e7: shots, error after rotation (`err` in
  `results/{n2,fe2s2}/final_improved_supercharged_end_to_end/csv/*_replicates.csv`) and before
  (`rough_numerics_from_stored_runs/01_energy_lowering_per_round/headline_err_and_lowering_per_round.csv`). For D1:
  identical to A2 or not, per cell. For the lowest-scored rule: the shots of each round. No test statistic: 3 replicates,
  descriptive.
- Failed and inconclusive runs stay in the table as such.

## 6. The working tree as found on 2026-11-19 (step 0)

- `main` = `ed5ea72b`, not pushed since `9d528466`.
- Uncommitted, the owner's, not to be committed, reverted or staged by the implementing session: the notebook
  `notebooks/on_picking_a_good_reference_state_v2.ipynb`; three study files moved to `studies/old_adhoc_and_neg/`
  (2 tests fail on the missing `studies/fe2s2_22e16o_growth.toml`); and one line of `ucsf_pair_excitation_orders.py`:
  `DEFAULT_UCSF_PAIR_EXCITATION_ORDER = "fermi_level_distance"` (it was `"global_energy_lowering"`).
- That line is not a change of default only. The constant also names the code path of the old order: `main.py`
  (`compute_pair_selection`) runs `select_ia_pairs_parallel`'s energy loop when the order EQUALS the constant, and
  `ordered_pairs` refuses the order that equals it. With the line as it is, a run asked for `fermi_level_distance` (or
  for nothing) computes the old pool-based energy-lowering order under the name `fermi_level_distance`, and
  `global_energy_lowering` is refused. The driver also reads "no order recorded" as this constant; sqdlab keeps its own
  copy (`DEFAULT_PAIR_ORDER = "global_energy_lowering"`) and a test asserts the two are equal.
- Test suite on the tree as found (2026-11-19): 883 passed, 23 failed, 17 errors, 3 skipped
  (`experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/implementation_notes/test_suite_on_the_working_tree_as_found_2026-11-19.log`);
  at `ed5ea72b` without that line: 921 passed, 2 failed (the handoff of 2026-11-18). The neutrality check cannot pass
  with the line in place.
- So step 1 starts only after the owner has taken that line back (or said otherwise). If it is still there, stop and ask.

## 7. A default pair order of `fermi_level_distance` (the owner's request of 2026-11-17; not part of this plan)

What a real change of the default takes, for when the owner asks for it: (1) two names for the two meanings: the order
whose code is `select_ia_pairs_parallel`'s loop (`"global_energy_lowering"`, fixed) and the default value of the
argument; `compute_pair_selection` and `ordered_pairs` test against the first; (2) the driver passes the order whenever
it is not the first, and keeps reading a record without the key as the first (those runs were made with it); the resume
key is normalized against the first; (3) sqdlab's `DEFAULT_PAIR_ORDER` keeps meaning "what a record without the key ran",
and `test_sqdlab_sweep.py:258` stops equating it with the argument's default; (4) the UCSF cache keys stay relative to the
first, so every stored cache entry keeps its key. Then the neutrality check and the suite.
