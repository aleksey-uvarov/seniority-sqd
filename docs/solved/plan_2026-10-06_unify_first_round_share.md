# Plan: one knob for the size of round 1, an explicit gradual-sector-growth mode (2026-10-06, revision 8)

Status: **implemented 2026-10-07** on branch `sector-growth` (S1-S6; merged into `main` 2026-10-08). Revision 8 and what the implementation
decided are in section 9; sections 1-8 are the plan as approved (revision 7).

Revision history:
- Revisions 1-5 covered the round-1 knob, the critique by the sector-growth session (section 6), decimal input, and the explicit growth mode.
- Revision 6 dropped the warm-up for newly opened sectors (rounds never reset).
- Revision 7 (owner, 2026-10-06):
  - **`--exploration` is retired:** it accepts only 0, and there is no uniform slice in rounds 2..R. `first_round_uniform_frac` is the only uniform budget.
  - **The existing approximate scorers are refused under growth:** they would never fund a newly opened sector, and β > 0 no longer counts as a fix, because its scale is wrong.
  - **Staleness gets a scorer-level fix,** the Good-UCB scorer, as a separate investigation: `2026-10-06_en_bandit_goodturing_ucb.md`.
- Revision 8 (owner, 2026-10-07, during the implementation; section 9): `--sector_expansions` is retired (growth runs every round until
  every built sector is active, an error when R rounds cannot get there); what is built is `--seniorities` or `--max_seniority` as always;
  `uniform_budget_share` is undefined for `uniform_sectors`; `curve_id` names spin completion only when off.

## 1. The problem

Two knobs of `utils_sample_reallocation_optimized.adaptive_sample` set the same thing, the size of a uniform round 1:

| knob | round 1 | rounds 2..R |
|---|---|---|
| `exploration_first_round` (with exploration e) | `int(e*N) + _split_budget(N - int(e*N), R)[0]` | `_split_budget(N - int(e*N), R)[1:]`, scorer only |
| `first_round_share` f (requires e = 0) | `round(f*N)` | `_split_budget(N - round(f*N), R - 1)`, scorer only |

With f = e + (1 - e)/R the two give the same schedule, but they differ in four ways:
- **Rounding:** 3334 against 3333 round-1 shots at R = 9, N = 1e4.
- **Round-1 label:** `shots_explore` against `shots_adapt`.
- **Validation:** the share forbids e > 0.
- **Names:** different names, tokens and options.

`--exploration` is a third uniform budget, spread over every round. It interacts with both knobs and taxes every round equally. The owner
retires it (section 2).

## 2. The round-1 knob, and `--exploration` retired

**Name:** `first_round_uniform_frac`, written u below.
- Sampler argument and `main.py` option: `--first_round_uniform_frac`.
- Driver option: `--first-round-uniform-frac`.
- sqdlab knob: `first_round_uniform_frac`.
- File token: `_firstrounduniformfrac<value>`.

**Value:** a decimal as typed (`0.25`), converted through its text (`Fraction(str(v))`), so 0.1 is exactly 1/10.
- The conversion matters: `Fraction(0.1)` from the binary float gives 1001 round-1 shots at 1e4 instead of 1000 (checked).
- A fraction string (`"1/3"`) is accepted for the one share with no exact decimal that must reproduce old runs: the confirmed setting.
- File token: the decimal as given, or the fraction with `/` replaced by `-`.

**Schedule** (budget N, rounds R ≥ 2):
- **Round 1:** `ceil(u*N)` shots when u is set, otherwise `_split_budget(N, R)[0]` = ceil(N/R). It is one `_distribute_uniform` pool over the round-1 active states, logged as `shots_explore`, with `shots_adapt = 0`.
- **Rounds 2..R:** `_split_budget(N - round-1 shots, R - 1)`, all scorer-driven over the active states.
- With u unset this is exactly today's e = 0 schedule (verified).

**`--exploration` retired:**
- The sampler loses its `exploration` argument and the per-round exploration slice.
- The option `--exploration`, the driver dimension and the sqdlab knob stay, but accept only 0. Every live TOML sets 0, so TOMLs and resume keys stay valid.
- Any other value raises: "`--exploration` is retired; use `--first_round_uniform_frac`".
- `--adaptation` and the prior share are unchanged.

**Validation:** in one place, in the schedule function of 3.2, all `ValueError`.

**Removed:** the sampler arguments `exploration_first_round`, `first_round_share` and `exploration`, the first two options from `main.py` and the driver, and their file-name infixes.

**How old settings map** (verified 2026-10-06 for N ∈ {1e4..1e7}, R ∈ {3, 9, 12}: per-round budgets identical, 0 mismatches):

| old run | new settings |
|---|---|
| flag, e = 0.1, R = 3 | u = `0.4` |
| flag, e = 0.25, R = 3 | u = `0.5` |
| flag, e = 0.1, R = 9 | u = `0.2` |
| flag, e = 0.25, R = 9 (the confirmed setting) | u = `"1/3"` |
| `first_round_share` 0.1 / 0.25 | u = `0.1` / `0.25` |
| growth with `initial_sectors`, default expansions and step | `--gradual_sector_growth`, same initial sectors, `--sector_expansions 2`, `--sector_step 2` (or the step in the file token) |
| default, e = 0 | unset |
| spread exploration, e > 0 | no equivalent (those runs were deleted 2026-10-06; none remain) |

Old command lines no longer run. Every existing run is reproduced through this table, which the S1 golden fixtures check draw for draw.

## 3. Gradual sector growth

### 3.1 The explicit mode, and the sectors it generates

(Superseded in part by revision 8, section 9: no `--sector_expansions`, no generated reached set, no unreached-sector warning.)

**Today:**
- Growth is switched on implicitly by `--initial_sectors`.
- `--sector_expansions` and `--sector_step` default to 2 and are silently ignored without it.
- The states of every sector in `--seniorities` are built (and cached) before round 1; growth only decides which receive shots.
- **The gap:** an initial sector that is not in `--seniorities` (a "phantom sector") stays in the active set and opens its neighbours a round early.

**New:**
- `--gradual_sector_growth` (sqdlab knob `gradual_sector_growth`, driver `--gradual-sector-growth`) switches the mode on. With it, `--initial_sectors`, `--sector_expansions` and `--sector_step` are all mandatory, with no defaults. Without it, any of the three is an error.
- **The sector universe U** is `--seniorities` if given, else every seniority the CSF window allows (even, 0 to `min(nelec, 2*norb - nelec)`).
- **The reached set:** start from the initial sectors and, `sector_expansions` times, add every sector of U within `sector_step` of an active one.
- **Checks in `main.py`, before any CSF is built:**
  - every initial sector must be in U, otherwise `ValueError` (no phantom sectors);
  - if `--seniorities` is omitted, exactly the reached set is generated;
  - if it is given and contains sectors growth never reaches, a loud warning names them, and the run is not refused.
- **Why unreached sectors are only a warning:** the N2 10o blocks from {0} (step 2, two expansions, senset 0-2-4-6) reach only {0, 2, 4}. The sector-growth investigation reports that cap at Ω = 4 as a finding, and their senset pairs them with the non-growth baseline.
- **Overlap with the growth-stalling investigation:** whether growth should bridge gaps in `--seniorities` is that investigation's question.
- **File names and records:** new runs always write `_sectors<s>_expand<n>_step<k>` and record all three values.
- **The column:** the derived column `sector_growth` is renamed `gradual_sector_growth`. It is the knob for new rows; for old rows, `initial_sectors` is set.

### 3.2 Rounds never reset: who funds a newly opened sector

**The principle (owner, 2026-10-06):** a sector opening after round 1 gets no extra batch, and its states compete in the scorer like every other active state.

**Per scorer:**
- **Exact PT** scores a state from its full unseen distribution, needs no previous samples, and funds a fresh sector in proportion to its unseen PT2 energy. A fresh sector taking most of a round (Ω = 4: 32,796 of 33,333 shots) is that scorer doing its job.
- **`uniform_sectors`** scores every active state the same.
- **The approximate scorers** MLE, Good-Turing and block deflated PT score a never-sampled state exactly 0 at β = 0, so under growth a sector opened after round 1 would never be sampled.
  - β > 0 funds it, but at the wrong scale (about 1e-2 against about 1e-6 Ha; negative result A6): the fresh sector takes nearly the whole pool.
  - These three scorers are therefore refused under `--gradual_sector_growth`, whatever β is.
  - The Good-UCB scorer (`en_bandit_goodturing_ucb`, separate investigation) is designed for never-sampled states and is allowed once it exists.

**Checks:** one pure function, `_round_schedule(N, R, u, states per sector, growth settings, scorer)`, returns every round's budget and active set, and raises `ValueError` when:
- round 1 has fewer shots than round-1 active states. The message gives the smallest N (or u) that works. Of the existing runs, only one N2 14o run (1.50 A, 1e4 shots, R = 9) would trip this;
- an approximate scorer is used under growth;
- the growth settings are inconsistent (3.1).

`adaptive_sample` calls it before round 1. `main.py` calls it right after the CSFs are counted (one UCSF per CSF) and before the UCSF
construction, so a bad configuration fails in seconds.

**Still open:** the absorbing zero of sampled states that find nothing new (bug ledger O-6). The Good-UCB investigation addresses it.

### 3.3 Round files of old runs (`_step` / `_expand`)

**What it is.**
- `sqdlab.rounds.match_file` matches a round file to its run by comparing the knob tokens in its name with the run record.
- Old growth runs always have `_expand<n>`, but `_step<k>` only when k is not 2. Their records hold what the TOML gave.
- So a TOML that omitted `sector_expansions`, or wrote `sector_step = 2`, gives runs whose round diagnostics are silently dropped. The resume key has the same gap.

**Fix: for old rows only.** New runs carry all three values (3.1).
- When reading, `sqdlab` fills a missing `sector_expansions` and `sector_step` with 2 for rows with `initial_sectors`, both when parsing a file name and when preparing a record.
- The driver's `config_to_key` does the same.
- A test covers both TOML forms.

## 4. Existing data and studies

- **Raw data** (run folders, JSONL rows, round files) is not edited.
- **Legacy knobs.** `exploration_first_round` and `first_round_share` stay in the registry as read-only knobs, so old rows still fill their columns and old file tokens still parse.
  - `sqdlab.config` rejects them in a generated block ("legacy knob, read-only").
  - `driver_args` never forwards them.
- **Completed generated blocks become `dir` entries** (`{ dir = "<existing directory>", generate = false, label = ... }`), because `generate = false` exists only in the `dir` form (`sqdlab/config.py:365`).
  - The directory name, and so the experiment name, is unchanged, and declarations filter by knobs.
  - This applies to `studies/old_adhoc_and_neg/{n2,fe2s2}_exploration_first_round.toml` now, and to the sector-growth studies after their runs finish (that session does it).
- **The `exploration` column is not remapped.** On old flag rows it keeps its recorded meaning (the parameter of the enlarged round 1). Everywhere else it is 0. The two frozen ablations that use it are untouched, and the architecture doc states this.
- **Derived columns** (`sqdlab.analysis.prepare`):
  - `round1_budget_share` gains the new knob as its first source, for every adaptive method.
  - `uniform_budget_share` becomes `round1_budget_share` for every new row. For old rows it keeps today's value: e + (1 - e)/R for flag and default rows. It goes from 1/R to f on `first_round_share` rows, a bug fix.
    - Its four filters are unaffected.
    - For `uniform_sectors` rows, whether it should be 1 is the sector-growth session's call.
  - `round1_share` reads the new knob.
  - `sector_growth` is renamed `gradual_sector_growth`.
- **Round-1 label.** New runs log round 1 as `shots_explore`; old `first_round_share` files have it in `shots_adapt`. No analysis reads the split (`sqdlab/rounds.py` uses `shots_round_total`; re-checked by grep in S3).
- **Frozen analysis scripts.** `confirm_R9_e025.py` and `exploration_share_analysis.py` read raw columns that do not change; S4 checks that their output does not change.

## 5. Steps

**S0. Before starting.**
- CRLF in `main.py` and the sweep driver is restored. Edit them with `newline=''` or in binary.
- Wait for: the sector-growth session's runs and tests, and the style-reviewer session; the owner says when.

**S1. Golden fixtures from the current code, before any change.** Add `test_suite/test_first_round_uniform_frac.py` and `test_suite/data/round_one_fixtures.json`.
- Use multi-determinant H4 states, per-state seeding and N ∈ {1e3, 1e4}.
- Record the per-round, per-state `shots_round_total` and `draw_counts` for:
  - the flag at (e, R) ∈ {0.1, 0.25} × {3, 9};
  - the share at (f, R) ∈ {0.1, 0.25} × {3, 9}, with and without growth (exact PT and `uniform_sectors`);
  - growth with the even split;
  - the e = 0 default at R ∈ {3, 9}.
- Check every growth block of the sector-growth TOMLs against the 3.1 rules.

**S2. Snapshot.** Copy every CSV of these reports to the scratchpad:
- `results/{n2,fe2s2}/exploration_first_round/`;
- `results/{n2,fe2s2}/important_reruns/` (both energies);
- the outputs of the two frozen analysis scripts.

**S3. One change set:**
- **Sampler:** the knob, `_round_schedule`, removal of the exploration slice, and the growth mode.
- **`main.py`:** the options, `--exploration` retired, the 3.1 sector computation and checks, the early schedule check, and the file tokens.
- **Driver:**
  - the new knobs in the resume key and in `_ADAPTIVE_ONLY_PARAMS`, together with the sector knobs;
  - a growth setting without `gradual_sector_growth` is dropped as invalid;
  - `exploration` other than 0 is rejected;
  - the 3.3 normalisation.
- **Registry**, `layout.py`, `rounds.py` (3.3), `analysis.prepare`, the `config.py` legacy guard, and the `dir` conversion of the two exploration-first-round studies.

Tests:
- the S1 fixtures replayed through the mapping table, with exact equality;
- the pairing test: R = 9 at `"1/3"` has the same round-1 `draw_counts` as R = 3 unset (this replaces the vacuous test deleted 2026-10-06);
- the round-1 guard for u set and unset;
- an approximate scorer under growth raises for any β; exact PT and `uniform_sectors` pass;
- `--exploration` other than 0 raises;
- the growth-mode validation: missing or orphan settings, a phantom initial sector, the unreached-sector warning, and the generated sectors when `--seniorities` is omitted;
- the 3.3 matching for both old TOML forms;
- removal of the old options' tests from `test_exploration_first_round.py`;
- rewriting `test_sector_growth.py` for the explicit mode.

Checks:
- the full suite passes;
- `python -m sqdlab.sweep <toml> <exp> --dry-run` plans the same calls as before for the important re-runs, and nothing for the `dir` entries;
- `grep shots_explore\|shots_adapt sqdlab` finds no consumer of the split.

**S4. Regenerate and diff.**
- Regenerate the exploration-first-round and important re-run reports (both energies), and rerun the two frozen scripts.
- Every CSV must be identical to S2 apart from added or renamed columns. Any other difference stops the work.

**S5. Docs.**
- `docs/20_CODE__ARCHITECTURE.md` §3.8: the knob, the schedule and mapping, `--exploration` retired, the growth mode, who funds newly opened sectors, the checks, the legacy knobs, and the round-1 label.
- `docs/21_CODE__BUG_LEDGER.md`: phantom sectors, never-funded opened sectors under approximate scorers, and the round-file matching, as FIXED with the commit.
- The mapping in `2026-10-04_exploration_share.md`.
- `docs/manuscript_outdated_items.md`: "R = 9, one third of the budget uniform in round 1".

**S6.** Run the full test suite. Commit only on the owner's word: code, tests, studies and docs, no raw data.

**Out of scope:**
- Whether growth should bridge gaps (the growth-stalling investigation).
- The style findings (the reviewer session, before S1).
- The Good-UCB scorer and the absorbing zero (O-6): `2026-10-06_en_bandit_goodturing_ucb.md`.
- Rescaling β.

## 6. The critique of revision 1 and what changed

| # | critique | now |
|---|---|---|
| 1 | `uniform_sectors` was mapped to u = 1 | `round1_budget_share` treats it as any adaptive method |
| 2 | `generate = false` cannot be set on a generated block | completed blocks become `dir` entries |
| 3 | dropping `uniform_budget_share` loses the total uniform share; four filters use it | kept; with `--exploration` retired it equals the round-1 share for new rows; the filters are unchanged |
| 4 | the steps left the registry forwarding removed options | one change set (S3) |
| 5 | too heavy; keep `first_round_share` with an alias | rejected by the owner |
| 6 | remapping `exploration` changes old data's meaning | not remapped |
| 7 | the round-1 label differs between paths | `shots_explore` for new runs; no consumer reads the split |
| 8 | CRLF | done |
| 9 | reuse `round1_budget_share` | reused |

## 7. Decisions (all settled by the owner, 2026-10-06)

- A new session implements it (the planning session closed 2026-10-06).
- Decimal input, under the name `first_round_uniform_frac`.
- An explicit mode, `--gradual_sector_growth`, with all three growth settings mandatory.
- Rounds never reset; there is no warm-up.
- `--exploration` is retired.
- The existing approximate scorers are refused under growth; the fix is the Good-UCB scorer, investigated separately.

## 8. Prompt for the sector-growth session (paste when the owner says go, and again when S3 has landed)

(Revision 8 overtakes parts of this prompt: `--sector_expansions` is retired (section 9); step 2 was done on 2026-10-07 by the
implementing session at the owner's request; step 5 was decided by the owner: `uniform_budget_share` is undefined for `uniform_sectors`.
Still open for that session: steps 3 and 6.)

> The owner chose to merge `first_round_share` and `exploration_first_round` into one new knob, `first_round_uniform_frac`, to retire
> `--exploration`, and to make sector growth an explicit mode, `--gradual_sector_growth`. The plan, revision 7, is in
> `docs/solved/plan_2026-10-06_unify_first_round_share.md`; it takes your critique into account (section 6). Another session
> implements it.
>
> What changes for you:
> - **The round-1 knob:** `first_round_uniform_frac` takes a decimal (0.1, 0.25). Round 1 is `ceil(u*N)` shots, uniform over the active
>   states, and rounds 2..R split the rest evenly, all scorer-driven.
> - **`--exploration` is retired:** it accepts only 0.
> - **Old options:** `first_round_share` and `exploration_first_round` are removed from `main.py` and the driver, and kept in the registry as
>   read-only legacy knobs, so your rows and file tokens still load.
> - **Columns:** your `round1_budget_share` is the canonical round-1 column. `uniform_budget_share` goes from 1/R to f on your
>   `first_round_share` rows (a bug fix). Your derived `sector_growth` column is renamed `gradual_sector_growth`.
> - **The explicit mode:** `--gradual_sector_growth` (sqdlab knob `gradual_sector_growth = true`) makes `--initial_sectors`,
>   `--sector_expansions` and `--sector_step` mandatory.
>   - Every initial sector must be in `--seniorities`, or the run stops before any CSF is built.
>   - If `--seniorities` is omitted, exactly the reached sectors are generated.
>   - Sectors that growth never reaches (your 10o {0} blocks: sector 6) get a loud warning, not an error.
> - **Rounds never reset:** a newly opened sector competes in the scorer from the round it opens; there is no extra batch.
>   - Exact PT and `uniform_sectors` handle that; a fresh sector taking most of a round under exact PT is the scorer doing its job.
>   - MLE, Good-Turing and block deflated PT score never-sampled states 0, so they are refused under growth, whatever β is.
>   - The Good-UCB scorer (`docs/unsolved/extensions_and_future_plans/2026-10-06_en_bandit_goodturing_ucb.md`) is designed for this and will be allowed once it
>     exists.
> - **Round 1 must fund every round-1 active state;** the check runs before any UCSF is built.
> - **Your existing growth runs** (exact PT and `uniform_sectors`) map exactly to the new options and stay reproducible.
> - **Old round files:** missing `sector_expansions` and `sector_step` in old rows are read as 2, so old `_step`/`_expand` round files match
>   their runs.
> - **Wording:** don't call the exact PT scorer "oracle"; say "exact PT".
>
> **Until the owner says S3 has landed:** do not edit `utils_sample_reallocation_optimized.py`, `main.py`,
> `experiments/parameter_sweep_naive_grid_search.py`, or `sqdlab/analysis.py`, `registry.py`, `layout.py` or `rounds.py`. Finish your
> running sweeps and tests first, and tell the owner when they are done.
>
> **After S3 lands:**
> 1. Copy the CSVs of your reports and the outputs of `experiments/sector_growth_analysis_2026-10-06/sector_growth_analysis.py` to a scratch
>    folder.
> 2. In `studies/n2_sector_growth.toml` and `studies/old_adhoc_and_neg/n2_14o_sector_growth.toml`, replace every completed generated block by a `dir` entry for
>    its existing directory (`{ dir = "...", generate = false, label = ... }`; the directory name is unchanged). Re-point every filter,
>    label and description that names `first_round_share` (prefer `round1_budget_share`) or `sector_growth` (now `gradual_sector_growth`).
> 3. In your analysis script, read `round1_budget_share` and `gradual_sector_growth`.
> 4. Regenerate your reports ("rerun = reports only"), rerun the script, and `diff` against the copies.
>    - Allowed changes: `uniform_budget_share` on `first_round_share` rows (1/R becomes f), the column rename, and round diagnostics that
>      were dropped before and now match.
>    - Report any other difference to the owner instead of explaining it.
> 5. Decide whether `uniform_budget_share` should be 1 for `uniform_sectors` runs, and tell the owner.
> 6. Update `docs/solved/2026-10-06_sector_growth.md`, figure and table labels, your handoff notes and your memory notes:
>    - no note names `first_round_share` as a live knob;
>    - the mode is `--gradual_sector_growth`;
>    - `--exploration` is retired;
>    - new runs log round 1 as `shots_explore`.
>
> Never delete anything; do not commit raw data; leave other sessions' uncommitted files alone. When done, list every file you changed and
> the diffs you ran.

## 9. Implementation (2026-10-07) and revision 8

**Revision 8, owner's decisions during the implementation:**
- **`--sector_expansions` retired.** It could only stop growth short of the declared sectors, leaving them built but never sampled. Growth
  now adds, at the start of every round after the first, every sector within `--sector_step` of an active one, until all built sectors are
  active. `_round_schedule` refuses a run that cannot get there in R rounds (the message gives the rounds needed) or that has a gap in the
  sector set wider than the step. The mode needs `--initial_sectors` and `--sector_step`; the file token is `_sectors<s>_step<k>`.
  `sector_expansions` stays a read-only legacy knob (old rows and `_expand` tokens load). Every completed 14o growth arm (step 4, two
  expansions, senset 0-2-4-6) has the same active sectors in every round under the new rule (checked).
- **What is built** is what `main.py` always built: `--seniorities`, else 0..`--max_seniority` (default 4), within the CSF window. The
  3.1 rules "generate only the reached set when `--seniorities` is omitted" and "warn about unreached sectors" are gone with the
  expansions: nothing built can stay unreached.
- **`uniform_budget_share` is undefined (NaN) for `uniform_sectors` runs**: it is a property of adaptive allocation against a scorer.
- **`curve_id`** (an id string concatenated from every knob of a curve): the new `gradual_sector_growth` knob adds `nogradualsectorgrowth`,
  accepted as a renaming; spin completion is named only when off (`noenrich`), since every run has it on.

**What else the implementation decided:**
- `exploration` other than 0 is refused when sampling; `--read_only` post-processing still accepts the value an old sample carries.
- The legacy knobs stay in the driver's resume key, so old flagged rows stay distinct from new ones.
- The §3.3 fill for old rows sits in the registry's record reading and in `layout.parse_round_file` (which `rounds.match_file` uses):
  a growth row without a `gradual_sector_growth` key reads the mode on and missing expansions / step as 2; an `_expand` file name without
  `_step` reads step 2.
- Completed generated blocks became `dir` entries with their recipes kept as comments: `studies/old_adhoc_and_neg/{n2,fe2s2}_exploration_first_round.toml`
  and, at the owner's request (section 8, step 2), `studies/old_adhoc_and_neg/n2_14o_sector_growth.toml`, where `sector_growth` was renamed
  `gradual_sector_growth` in the ablations (`first_round_share` stays in `defined_by`: it is the column that varies on those runs).

**Checks (S1-S4):**
- 44 golden-fixture runs of the old options (`test_suite/data/round_one_fixtures.json`, recorded before any code change) replay draw for
  draw through the new options; the R = 9 at `1/3` against R = 3 unset pairing holds draw for draw on multi-determinant states.
- The important re-runs: today's planned driver calls carry the same non-path flags as their `sweep_manifest.jsonl` (950 calls), and all
  5,400 sample configurations rebuilt from today's argv are found among the completed records (nothing would rerun).
- Reports (both exploration-first-round, both important re-runs with both energies, the 14o growth study) against reports generated from
  the code before the change: every result value is identical; differences are the added columns `first_round_uniform_frac` and
  `gradual_sector_growth`, the `curve_id` tokens (+ `nogradualsectorgrowth` / `gradualsectorgrowth`, − the spin-completion `enrich`;
  7,571 ids checked), and the 14o curve labels and captions that now name gradual sector growth (`uniform_budget_share` is in no report
  CSV). The reports in `results/` were regenerated with this code on 2026-10-07. (An N2 headline difference seen on the way came from a concurrent edit of the
  headline declaration in `studies/n2_important_reruns.toml`, not from this change; the new rows are the old ones at exact PT, R = 3.)
- The frozen scripts: `confirm_R9_e025.py`, `exploration_share_analysis.py ... 3` and `sector_growth_14o_table.py` give identical
  outputs. `exploration_share_analysis.py` without a replicate cap stops at its finiteness assertion before and after the change: since
  10-04, Fe2S2 e = 0.1 has replicates 1-3 at 1e5 and 1e6 while the other cells have 1-10.

