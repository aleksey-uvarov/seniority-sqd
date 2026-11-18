# Small fixes list (handoff 7a), bug-ledger status, and state of the MAIN checkout

Agent notes, read-only fan-out, 2026-11-16. Labels: CODE (read the code, checkout + path:line),
DOC (a document says so), RAW (read from a stored record or from git output).

Checkouts:
- MAIN  = /Users/rodrigo/Desktop/my_repos/seniority-sqd (branch main, HEAD cf74fbd3) [RAW: git rev-parse]
- CHEAP = /Users/rodrigo/Desktop/my_repos/seniority-sqd-cheap-pair-excitation-orders (HEAD 76f8c1a5) [RAW: git rev-parse]

## 0. MAIN uncommitted state: first look (RAW: `git -C MAIN status --short`, `git -C MAIN diff --stat`)

Tracked modifications (14 files, 208 insertions, 4013 deletions):

```
 docs/21_CODE__BUG_LEDGER.md                        |    7 +
 docs/current_rough_draft.tex                       | 3965 -------------------- (deleted)
 docs/handoff_2026-11-15_cheap_pair_excitation_orders.md |   10 +-
 docs/unsolved/2026-10-21_experiment_inventory.md   |    1 +
 notebooks/on_picking_a_good_reference_state_v2.ipynb |    2 +-
 sqdlab/benchmark.py                                |   28 +-
 sqdlab/config.py                                   |   11 +-
 sqdlab/figures.py                                  |   52 +-
 sqdlab/plots.py                                    |   10 +-
 studies/fe2s2_10o_end_to_end.toml                  |   18 +-
 studies/n2_10o_end_to_end.toml                     |   23 +-
 studies/n2_14o_window0-13_end_to_end.toml          |   23 +-
 test_suite/test_sqdlab_figures.py                  |   38 +-
 test_suite/test_sqdlab_reporting.py                |   33 +
```

Untracked outside experiments/ (RAW: git status --short):

```
?? docs/investigations/
?? docs/manuscript_numerics_2026-10-27/
?? docs/newest_manuscrip.tex
?? docs/previous_rough_draft.tex
?? hamiltonians/Fe2S2/FFP/fe2s2_22e16o_casci_FCIDUMP_20261009
?? hamiltonians/Fe2S2/FFP/hamiltonians/fe2s2_22e16o_casci_FCIDUMP
?? hamiltonians/Fe2S2/FFP/local_seniority_search_logs/round1_rerun/
?? hamiltonians/Fe2S2/FFP/local_seniority_search_logs/round2_rerun/
?? hamiltonians/Fe2S2/FFP/local_seniority_search_logs/snapshot_before_ucsf_rename/
?? hamiltonians/Fe2S2/FFP/local_seniority_search_logs/snapshot_round1_tolerance_1e-8/
?? hamiltonians/Fe2S2/FFP/local_seniority_search_logs/snapshot_round2_tolerance_1e-4/
?? hamiltonians/Fe2S2/independent_construction/
?? notebooks/but_why.html
?? studies/old_adhoc_and_neg/n2_10o_end_to_end_seniority_capped_2026-10-22.toml
?? studies/old_adhoc_and_neg/n2_14o_window0-13_end_to_end_seniority_capped_2026-10-21.toml
?? test_suite/test_flat_sampling_within_each_state.py
```

(details per file are filled in below, section 3)


## 1. Where the task comes from (DOC)

`MAIN/docs/handoff_2026-11-16_final_orchestrator_proposal_and_construction_policies.md` (git-ignored by `.gitignore:304 docs/handoff_*.md`; exists only in MAIN, not in CHEAP) section 7a, lines 291-305:

> "The owner keeps a list of small fixes and features noticed along the way, which could be incorporated on the fly. Its location
> was not recorded on 2026-11-16, so ask for it at G0. Go through it together with the OPEN engineering entries of
> `docs/21_CODE__BUG_LEDGER.md` §1: O-10, O-12, O-27, O-30 (its two open items), O-34 and O-35. Check every entry's current status first.
> O-38 (the cheaper emulation) is excluded unless the owner says otherwise."

Classification rule (same section): trivial and number-neutral -> fold into the refactor with a test; changes a number or a cache key -> list for the owner at G3; larger than "on the fly" -> ledger O-entry "OPEN (engineering, stretch goal)".

Note: section 7a does NOT list O-32; the task asks for it too. O-32 is cited in §5 "read first" of the same handoff and is the home of the pair-order default TODO.

## 2. Ledger entries checked against CHEAP (76f8c1a5, clean tracked tree: `git status --short` shows no tracked modification outside experiments/)

Ledger text = MAIN working tree `docs/21_CODE__BUG_LEDGER.md` (uncommitted: only O-38 added, +7 lines; RAW git diff).

### O-10 Stale help text and docstrings (ledger lines 103-109) — three bullets

| bullet | ledger says | CODE status in CHEAP | class |
|---|---|---|---|
| 1. `--adaptive_sampling_scorer` help lists removed scorers | struck through, "Fixed in 8b0a618b" | CONFIRMED fixed: `main.py:1255-1269` lists the existing scorers and says the retired names are accepted only by `--read_only` | done |
| 2. `main.fcidump_to_utilcsf` docstring says "Unused" | OPEN | ALREADY FIXED IN CODE, LEDGER STALE: `main.py:121-124` docstring now reads "DEPRECATED HF reconstruction, used only by --orbene_source broken (an A/B comparison)..."; git blame gives lines 122-123 to `f688d8f5e` (2026-10-14). Call site `main.py:842` | none needed in code; ledger text to update (doc-only) |
| 3. `--en_bandit_window` / `--en_bandit_beta` help says "Only used when ... en_bandit_loo or en_bandit_block" | OPEN | STILL STALE: `main.py:1283-1296` (both help strings end with "Only used when --adaptive_sampling_scorer=en_bandit_loo or en_bandit_block"), while `main.py:2210-2214` passes `window=args.en_bandit_window, beta=args.en_bandit_beta` to `make_en_bandit_loo_goodturing_scorer` | trivial and number-neutral (help text only) |

CONFLICT (doc vs code): the ledger still lists bullet 2 as open; the code was fixed on 2026-10-14.

### O-12 sqdlab review items left open (ledger lines 117-121) — five items, source doc `docs/sqdlab_adversarial_review.md` lives only on tag `investigations-2026-09-30` (not read)

| item | CODE status in CHEAP | class |
|---|---|---|
| `store.read` returns an empty frame for a misspelt CSV name | STILL SO: `sqdlab/store.py:15-28`; `except (FileNotFoundError, pd.errors.EmptyDataError): return pd.DataFrame()`; the docstring states "empty if it was not written" (now a documented contract, with an error only for two prefixed files of one name) | number-neutral, but NOT trivial: callers rely on the empty frame for optional CSVs, so a strict mode needs a per-call "required" list; small-to-medium |
| `sweep.cache_key` duplicates `main.py`'s key logic | PARTLY ADDRESSED: `sqdlab/sweep.py:52-74` now calls the shared builders `csf_ucsf_cache.csf_cache_key` / `ucsf_cache_key` ("Use exactly main.py's cache inputs and the cache module's key builders"), but still re-derives the INPUTS by hand (theta_ref 'max' formula line 66, senset contiguity line 61, sidecar resolution lines 68-72). NEW GAP ON CHEAP: it does not pass `ucsf_pair_excitation_order` / `_seed` (grep: zero hits of `ucsf_pair_excitation_order` in `sqdlab/*.py`), while `main.py:1927-1943` does. So sqdlab cannot sweep the pair order today, and after a switch of main.py's default order the sqdlab warm-up key would no longer equal main.py's key | CHANGES A CACHE KEY (the moment the pair order becomes a study knob or the default switches) |
| `report` deletes its output directories without a marker check | STILL SO: `sqdlab/report.py:62-65` `shutil.rmtree(output / name, ignore_errors=True)` for every GENERATED name and unlinks GENERATED_FILES and notes, no marker file check; a `report_lock` exists (`report.py:44`) | trivial and number-neutral (a guard), touches no result |
| FCI cache location ignores `--output-dir` | STILL SO: `sqdlab/layout.py:199-200` `fci_cache_dir(output_dir) = output_dir/cache/fci`, called with `study.output_dir` in `sqdlab/references.py:265` and `sqdlab/round_states.py:77`, not with the report's `--output-dir`. | number-neutral; arguably intended (one FCI cache per study); owner call whether it is a defect |
| some round files unmatched | data item, not code (see O-13); not re-counted here | not a code fix |

Pair-order key detail relevant to the open "which order is the code default" decision (CODE, CHEAP):
- `csf_ucsf_cache.py:169` `pair_order_is_default = ucsf_pair_excitation_order == "global_energy_lowering"` compares with the LITERAL, not with `ucsf_pair_excitation_orders.DEFAULT_UCSF_PAIR_EXCITATION_ORDER` (`ucsf_pair_excitation_orders.py:41`). Consequence: changing the code default leaves every stored key readable (an entry without the field always means global_energy_lowering), and the new default's entries get the `__pairorder-<name>` suffix (`csf_ucsf_cache.py:190`).
- But `csf_ucsf_cache.ucsf_cache_key(..., ucsf_pair_excitation_order="global_energy_lowering")` (signature default, `csf_ucsf_cache.py:114`) is what `sqdlab/sweep.cache_key` silently uses. Falsifier: a sqdlab study with a non-default order whose warm-up key equals main.py's.

### O-27 Sector admission review items left open (ledger lines 299-313) — six bullets, all still as described (CODE, CHEAP)

| bullet | CODE status in CHEAP | class |
|---|---|---|
| 1. `csf_span_screen.ucsf_diagonal_energies` checks the cached `ucsf_diagonal_energies.npy` by length only | STILL SO: `csf_span_screen.py:62-65` (`if energies is not None and len(energies) != len(list_UCSF): raise`); `csf_ucsf_cache.save_entries` still returns when the directory exists (`csf_ucsf_cache.py:236-238`). Ledger: "review reading of the code, not reproduced" | CHANGES A CACHE FILE NAME (fix = key the file on the entry fingerprint): number-neutral unless a stale file exists; ⟨U|H|U⟩ feeds D_2state and the admission diagnostics |
| 2. An exception in admission scoring ends the run; a failed round diagonalization only degrades | STILL SO: `utils_sample_reallocation_optimized.py:676-679` calls `_admit_candidates` with no try/except; the round solve is inside `try ... except Exception: diag_cache.clear(); print("diag hiccup")` at `:880-893`. A code comment after it says an error of the callback "must stop the run, not pass for a diag hiccup" | behaviour choice (fail fast vs degrade), not a defect by itself; number-neutral for successful runs; owner call |
| 3. `connected_to_psi0` uses `np.bitwise_count` (NumPy >= 2); NumPy not pinned | STILL SO and wider: `np.bitwise_count` at `utils_sample_reallocation_optimized.py:214, 215, 227` (the S^2 matrix of spin targeting) and `:1105`; `pyproject.toml:7` lists bare `"numpy"`; `uv.lock` resolves numpy 2.4.6 / 2.5.2; installed 2.5.2 (RAW: `.venv/bin/python -c "import numpy"`) | trivial and number-neutral (`numpy>=2` in pyproject; the lock already satisfies it) |
| 4. With admission, more admitted states than shots in a later round is reachable; remainder goes to the lowest-index states (O-15) | STILL SO: `_distribute_uniform` `utils_sample_reallocation_optimized.py:275-283` (`base + (1 if i < rem else 0)`); only round 1 is refused (`:421` "round 1 has ... shots for ... active states, so some get none; it needs --shots >= ...") | CHANGES A NUMBER (any other remainder rule changes the shot allocation of uniform arms and of round 1) |
| 5. `sqdlab.figures.error_vs_funded_ucsf_states` and `sector_rounds` take each system's largest budget without `restrict(selection)` | STILL SO: `sqdlab/figures.py:1003` `metrics = largest_budget(read_rounds(output, 'round_metrics'))` and `:1063` `sectors = largest_budget(read_rounds(output, 'sector_shots'))`; the sibling `round_shares` restricts first (`:968`). `largest_budget` = `sqdlab/figures.py:961-963` | figure content only (which arms appear); number-neutral for run data; small |
| 6. Spin targeting: S^2 rebuilt from the whole set at every singlet solve; ARPACK path in Python | STILL SO: `utils_sample_reallocation_optimized.py:2085-2110` (`spin_squared_matrix(...)` built inside `_singlet_ground_state`, `eigsh` on a Python `LinearOperator` above `DENSE_SPIN_SOLVE_MAX_DETS`). Ledger numbers (DOC, not re-measured): 2.9 s and about 3.7 GB peak at 4.0M determinants (N2 14o), ARPACK about 2x slower than PyCI `op.solve` on 63.5k determinants | LARGER THAN ON THE FLY (performance; a solver change can move energies at the convergence-tolerance level) |

Tractability side note (CODE): `spin_squared_matrix` loops over the n(n-1) ordered orbital pairs with vectorised work over the D determinants (`:216-230`): polynomial, O(n^2 D) time; `connected_to_psi0` is O(|distinct open-shell patterns in psi_0| x L) (`:1102-1106`).

### O-30 psi_0-referenced angles: the two OPEN items (ledger lines 393-400)

| item | CODE status in CHEAP | class |
|---|---|---|
| (a) A kept pair selection is checked against the run's CSF list (fingerprint), not against the cached UCSF supports, before round 1; mismatch raises at the first admission round | STILL SO: `psi0_referenced_angles.py:91-96` `read_pair_selection` compares only `csf_fingerprint` (`_csf_fingerprint`, `:67-74`, CSF decimals + coefficients); call site `main.py:2051`; the support check is `_replace_state` `utils_sample_reallocation_optimized.py:261-264` ("the rebuilt state ... does not have the support of the state it replaces"), reached only at the first rebuild | trivial and number-neutral (an earlier check of the same condition; a run that passes today is unchanged) |
| (b) Memory (hostile review 2026-10-20): dense scratch in `make_Uvec_full` on every rebuild (~2 GB per round at 14o, DOC), `InterleavedDeterminantVector` copies (~0.9 GB at 4M determinants, DOC), `_diagonal_energy` memo never freed, the bag's PyCI operator built twice per admission round, last residual resident through sampling | STILL PRESENT as code structure: `psi0_referenced_angles.py:298-300` calls `utilcsf.make_Uvec_full` (`utilcsf.py:3439`) on every `_states` call, also on a cache hit (`cached_states` → `_states`, `:273-282`); `InterleavedDeterminantVector` docstring "Read-only (copies of the given arrays)" `utils_sample_reallocation_optimized.py:143-152`; memo `per_csf_thetas.py:609-611, 627-634` reset only when `obt` changes. GB figures are DOC (ledger), not re-measured (no runs allowed) | LARGER THAN ON THE FLY (memory engineering across four modules); number-neutral if done right. Overlaps O-38 (the dense scratch is the same dense-U emulation) |

Related, not in the "two open items" but without a FIXED mark in the ledger: the second bullet (a round-3 rebuild at 14o takes ~11.5 min with whole-sector donors, 157-194 s with `round_candidates` donors; DOC). Not re-measured.

### O-38 Dense U from dense matrix exponentials (ledger lines 524-529, UNCOMMITTED entry in MAIN; absent from CHEAP's ledger)

CODE (CHEAP `utilcsf.py`): `make_and_apply_U_matrix` at `:464`; `expmat = np.eye(ndim)` `:475`; `expmat_one_theta = scipy.linalg.expm(ampld*genmat)` `:496` after `genmat = list_genmat[ii].toarray()` `:477`; the commented-out test of G^3 = sG at `:499-519`; `make_analytical_U_decomp_genmat` (exp from an eigen-decomposition of G) at `:438-461`, which matches the ledger's "near line 440". The ledger's description of the code is confirmed. Its hypothesis (each G_k pairs determinants into 2x2 blocks, so the factor is a set of Givens rotations) is marked "not checked" in the ledger and was not checked here.
Status: OPEN; DOC: "On 2026-11-16 the owner deferred it to a future branch"; handoff §7a excludes it. Class: LARGER THAN ON THE FLY; would change stored UCSF coefficients at round-off level only if it reproduces to round-off (ledger's own acceptance test); O-8 applies (code change does not invalidate caches). Tractability: this is Q1 (allowed exponential), so it is a laptop-cost item, not a contract item.

## 3. MAIN's uncommitted state, file by file (RAW: git diff, git hash-object vs `cheap-pair-excitation-orders:<path>`)

Summary: the tracked CODE edits are one coherent piece of work, the 2026-11-12 "uniform shots over the active states" headline curve (inventory row 51). CHEAP 76f8c1a5 contains NONE of the code/study/test edits (for those nine files `git diff --stat main cheap-pair-excitation-orders -- <files>` is empty, i.e. CHEAP = main HEAD there) and ALL of the doc edits except the bug-ledger hunk.

| file (MAIN working tree) | +/- vs main HEAD | what the edit does | same content in CHEAP 76f8c1a5? |
|---|---|---|---|
| `sqdlab/benchmark.py` | +25 / -3 | new curve role `uniform_shots_over_active_states` in `CURVE_ROLES`; `uniform_over_active_state_rows()` selects the headline experiment's `uniform_sectors` runs and refuses any other method; marks cells and replicate points | NO (CHEAP = main HEAD; diff vs CHEAP 25+/3-) |
| `sqdlab/config.py` | +7 / -4 | accepts and validates the `[benchmark.uniform_shots_over_active_states]` table (needs a declared `experiment`) | NO |
| `sqdlab/figures.py` | +33 / -19 | draws that curve in the two headline figures; `headline_curve_styles` key becomes (experiment, scorer, rounds) instead of (experiment, rounds); caption and box note | NO |
| `sqdlab/plots.py` | +7 / -3 | `HEADLINE_STYLES['uniform_shots_over_active_states']` (orange `#FF8C00` '>' and brown `#8B4513` 'h'), `UNIFORM_OVER_ACTIVE_STATES_NOTE` | NO |
| `studies/fe2s2_10o_end_to_end.toml` | +16 / -2 | header note (extended 2026-11-12), `output_dir` renamed to `..._with_uniform_over_active_states`, `max_concurrent` 2 → 3, new `[benchmark.uniform_shots_over_active_states]` (R = 5) | NO |
| `studies/n2_10o_end_to_end.toml` | +20 / -3 | same, plus `[experiment.method_knobs.uniform_sectors] shots = [1e4..1e7]` | NO |
| `studies/n2_14o_window0-13_end_to_end.toml` | +20 / -3 | same, plus `[experiment.method_knobs.uniform_sectors] rounds = [3, 5]`, `max_concurrent` 2 → 4 | NO |
| `test_suite/test_sqdlab_figures.py` | +33 / -5 | new test that the headline figures draw the declared curve; `headline_curve_styles` assertions updated to the 3-part key, 6 styles / 8 distinct colours and markers | NO |
| `test_suite/test_sqdlab_reporting.py` | +33 / -0 | two new tests: role marked only when declared and only for `uniform_sectors`; declaration needs a declared experiment | NO |
| `docs/unsolved/2026-10-21_experiment_inventory.md` | +1 | row 51 (uniform shot allocation over the active states, 11-12 00:44-06:05) | YES, identical (diff vs CHEAP empty) |
| `docs/handoff_2026-11-15_cheap_pair_excitation_orders.md` | +5 / -5 | status table: branch created, phases 1-3 done/partly | YES, identical |
| `docs/21_CODE__BUG_LEDGER.md` | +7 | adds O-38 (dense-U emulation, stretch goal) | NO, and the two ledgers have DIVERGED: MAIN has O-38 and lacks CHEAP's O-32 update (title "fix implemented 2026-11-15; TODO: make it the default, owner 2026-11-16" + 20 lines); CHEAP has that and lacks O-38 (diff vs CHEAP: 8+/21-) |
| `notebooks/on_picking_a_good_reference_state_v2.ipynb` | +1 / -1 | only the kernelspec `display_name`: "Python 3" → "seniority-sqd (3.12.x)" (an editor artefact, no cell change) | NO (CHEAP = main HEAD) |
| `docs/current_rough_draft.tex` | deleted (-3965) | renamed: the untracked `docs/previous_rough_draft.tex` (246,367 B) | YES: CHEAP 76f8c1a5 records the same rename (`current_rough_draft.tex => previous_rough_draft.tex`, 0 changes) and its blob equals MAIN's untracked file |

Untracked, non-data, outside experiments/ (RAW; "in CHEAP" = blob hash equal to the branch's):

| path | size | in CHEAP 76f8c1a5? | what it is |
|---|---|---|---|
| `docs/newest_manuscrip.tex` | 35,348 B | identical | the manuscript draft the handoff §5 tells the orchestrator to read |
| `docs/previous_rough_draft.tex` | 246,367 B | identical | the renamed old draft |
| `docs/investigations/handoff_2026-10-04_exploration_share.md` | 16,416 B | identical | an old handoff |
| `docs/manuscript_numerics_2026-10-27/` 10 source files (`numbers_from_csv.py`, `numerics_revised.tex`, `numerics_revision_notes.md`, `numerics_bib_entries.bib`, `prompt_ucj_pooled_strings.md`, `si_fe2s2_legacy.tex`, `support_floor_*.py/.sh`) | 0.9-26 kB each | identical (all 10) | manuscript numerics sources |
| same folder: `numbers_from_csv_output.txt`, `numerics_preview.pdf`, `support_floor_general_output.txt`, `support_floor_test_output.txt` | 2-482 kB | not in CHEAP (git-ignored outputs) | generated outputs |
| `test_suite/test_flat_sampling_within_each_state.py` | 8,016 B, 9 tests | NOT in CHEAP; `git log --all -- <path>` is empty: never committed on any branch | the dedicated tests of `--flat_sampling_within_each_state` (law, rebuild, plumbing, end to end on H4). The feature itself is committed (`ee3f0f52`; `main.py:1335`) |
| `studies/old_adhoc_and_neg/n2_10o_end_to_end_seniority_capped_2026-10-22.toml` | 26,962 B | NOT in CHEAP | capped study copy (memory: the but_why notebook reads the capped study copy) |
| `studies/old_adhoc_and_neg/n2_14o_window0-13_end_to_end_seniority_capped_2026-10-21.toml` | 33,661 B | NOT in CHEAP | capped study copy |
| `notebooks/but_why.html` | 419,483 B | NOT in CHEAP | HTML export of the but_why notebook |
| `hamiltonians/Fe2S2/FFP/...` (2 FCIDUMP files, 5 log/snapshot folders), `hamiltonians/Fe2S2/independent_construction/` | not sized | not checked | data; memory rule "independent_construction/ never commit" |

Consequences for a merge of CHEAP into main (RAW facts; no recommendation):
- git refuses a merge that would overwrite locally modified or untracked files. Affected even though the content is identical: the handoff 11-15, the inventory, `docs/newest_manuscrip.tex`, `docs/previous_rough_draft.tex`, `docs/investigations/...`, the 10 numerics sources, the deletion of `current_rough_draft.tex`. Memory `project_cheap_pair_excitation_orders.md` (2026-11-16 02:40) says the same: "The main checkout still holds the same files uncommitted: clean them there before merging the branch into main (git would refuse the merge)."
- The bug ledger is the one doc that needs a real merge (O-38 from MAIN + the O-32 update from CHEAP; different hunks, lines 182 and 524).
- The nine code/study/test files do not collide with CHEAP (CHEAP did not touch them), but they are not on any branch: the code that produced the row-51 reports exists only in MAIN's working tree. Whether the cheap-pair π/5 runs (launched from CHEAP) can be reported with the row-51 curve depends on these edits being carried over.
- Handoff §7 table says of main: "another session's uncommitted edits (sqdlab/, three studies, two tests, the inventory, a notebook; `docs/current_rough_draft.tex` deleted). Ask the owner before touching them". Confirmed, with two additions the handoff does not list: the bug-ledger O-38 hunk and the never-committed `test_flat_sampling_within_each_state.py`.
- Handoff §7 lists cheap-pair's head as `3d363b66`, "6 / 1" ahead/behind; it is now `76f8c1a5`, 9 ahead / 0 behind (RAW: `git log --oneline main..HEAD` gives 9 commits including the merge of cf74fbd3). The handoff table is stale by three commits.

### O-32 The UCSF warm-up spends hours on Python CSF matrix elements — TWO LEDGER VERSIONS

- MAIN working tree (lines 182-206): title "OPEN (performance, 2026-10-09)"; proposed fix "all CSF-CSF elements as C^T H C with the PyCI sparse determinant Hamiltonian ... and the enlarged matrix's lowest eigenvalue from one base diagonalization plus a secular equation per added CSF; verify bit-for-bit pair order against the three window 0-13 UCSF caches"; last note 2026-10-29 (R3b as an alternative).
- CHEAP committed ledger (`git diff cheap-pair-excitation-orders -- docs/21_CODE__BUG_LEDGER.md`): title "OPEN (performance, 2026-10-09; fix implemented 2026-11-15; TODO: make it the default, owner 2026-11-16)" plus 20 lines: the fix is `--ucsf_pair_excitation_order global_energy_lowering_from_secular_equation`; DOC numbers: R0's order in every CSF except near-ties inside R0's 1e-10 Ha tie band (Fe2S2 10o 2 of 512 CSFs, N2 14o screened 2-5 CSFs per geometry); identical end-to-end energies on Fe2S2 10o (15 cells x 2 caps); pair ordering 2-3 s per 10o pool, 35-51 s per screened 14o pool, 740 s for the unscreened 14o pool at 2.50 A (8,100 CSFs, 75,029 pairs); what remains: pair-excitation spaces, angles, UCSF assembly in Python, 1,300-1,700 s per screened 14o pool, 2,100-3,250 s unscreened ("on a loaded machine"); R0 cost 575-581 s (N2 10o) and 667 s (Fe2S2 10o) per warm-up at 512 labels, 1 worker; screened N2 14o 11,697 / 15,315 / 20,267 s (2026-10-31 builds, 5 workers).

CODE status in CHEAP:
- The fix exists behind a flag: `ucsf_pair_excitation_orders.py:42-51` lists 8 orders, among them `global_energy_lowering_from_secular_equation` and the 2026-11-16 label-local `two_state_lowering_vs_own_csf` ("two-state lowering of Phi_b^ia against the label's own CSF Phi_b (coupling (ia|ia))").
- The default is unchanged: `ucsf_pair_excitation_orders.py:41` `DEFAULT_UCSF_PAIR_EXCITATION_ORDER = "global_energy_lowering"`; `main.py:257-266` still sends the default through `select_ia_pairs_for_CSF_E0_with_sym_CSF` (the Python bordered solves); every other order goes through `pairs_with_pair_excited_csfs` → `ordered_pairs` → `pair_excitation_spaces_in_order` (`main.py:267-281`).
- `ucsf_pair_excitation_orders.py:53` `ORDERS_NEEDING_POOL_HAMILTONIAN = ("global_energy_lowering_from_secular_equation", "two_state_lowering_vs_pool_ground_state")`: both need H_P over every pool CSF, i.e. they are NOT label-local.

RAW spot-checks (whole warm-up `execution_time`, `--nparal 1`, logs under `MAIN/experiments/cheap_pair_excitation_orders_2026-11-15/logs/`):
- R0 (`global_energy_lowering`), π/4, re-timed 2026-11-16, `r0_warmup_timing_2026-11-16/*.log` line 91: Fe2S2 10o 668.3 s; N2 10o 576.1 s (1.10 A), 577.1 s (1.50 A), 582.5 s (2.50 A). The ledger's "575-581 s" and "667 s" agree within 2 s (probably another timer in the same log; not traced).
- Secular order, π/5, `warmups/fe2s2_10o__fifth_pi__global_energy_lowering_from_secular_equation__fe2s2.log:93`: 127.6 s whole warm-up (Fe2S2 10o); `warmups/n2_10o__fifth_pi__global_energy_lowering_from_secular_equation__1.50.log:93`: 26.5 s (N2 10o 1.50 A).
- Own-CSF order, π/5, `warmups/fe2s2_10o__fifth_pi__two_state_lowering_vs_own_csf__fe2s2.log:93`: 97.9 s whole warm-up (Fe2S2 10o).
- Ratios (R0 whole warm-up / other order's whole warm-up, Fe2S2 10o, different caps and possibly different machine load, one timing each): 668.3 / 127.6 = 5.2 (secular); 668.3 / 97.9 = 6.8 (own CSF). N2 10o 1.50 A: 577.1 / 26.5 = 21.8 (secular).
- The pair-ordering-only times (2-3 s, 35-51 s, 740 s) are DOC; their record is each cache entry's `pair_selection.pkl` (`pair_order_record`), not opened.

CONFLICTS around O-32:
1. DOC vs DOC (ledger MAIN vs ledger CHEAP): MAIN's O-32 does not know the fix exists.
2. DOC vs CODE (CHEAP ledger TODO vs `csf_ucsf_cache.py:169`): the TODO says "a plain swap of `DEFAULT_UCSF_PAIR_EXCITATION_ORDER` would let the new default load every stored R0 entry under R0's key". In the code the key builder compares with the LITERAL `"global_energy_lowering"` and `main.py:1941` always passes the order explicitly, so through main.py a swapped default would get its own key field. The hazard the TODO describes is real at two OTHER call sites that omit the argument and therefore always compute R0's key: `sqdlab/sweep.py:73-74` (warm-up key of a sweep) and `sqdlab/ucsf_states.py:96-101` (rebuild of a run's sampled states for the state diagnostics). `test_suite/test_ucsf_pair_excitation_order.py:84` (`ucsf_cache_key(**common, ucsf_pair_excitation_order=DEFAULT) == default`) would fail after a swap. Not run; read only.
3. DOC vs owner decision of the same day: the CHEAP ledger TODO names `global_energy_lowering_from_secular_equation` (pool-wide, `ORDERS_NEEDING_POOL_HAMILTONIAN`) as the future default; the task's fixed input says only label-local orders are candidates for the final method, with up-front building as an off-by-default ablation option, and "which order becomes the code default" still open. Memory `project_cheap_pair_excitation_orders.md` records both in one session (02:10-02:30: on-demand + π/5; "Owner: switch default to R0-exact-fast LATER"). The two are compatible only if "default" in the TODO means the default of the up-front (ablation) path.

Class: switching the default CHANGES A CACHE KEY (new entries; old stay readable) and CHANGES A NUMBER in the near-tie CSFs (DOC: Fe2S2 10o 2/512; N2 14o screened 2-5 per geometry); the sqdlab key call sites must change with it. Not "on the fly" without an owner decision (G2/G3).
Tractability: R0 and the secular order are polynomial in the pool size L (nCSF^2 x pairs Python calls, DOC ~5e7 at N2 1.50 A; or one `eigh` of H_P, O(L^3)), but they need every pool label, which for the baseline proposal rule (the whole global-seniority envelope) is the full label list. A label-local order needs only the label's own CSF and its pair-excited CSFs.

### O-34 Report plotting review items (ledger lines 429-479) — all present in CHEAP, ledger says "None of them changes a number"

| item | CODE in CHEAP | class |
|---|---|---|
| Legend entries built as strings and parsed back | `sqdlab/plots.py:617` `_top_level`, `:632` `COMMA_NAMES`, `:635` `label_parts`, `:652` `part_kind`, `:675` `shared_legend_parts`, `:721` `legend_below`; `sqdlab/figures.py:191-200` `count_lines` (regex `^(\S+) (?:replicates?|seeds?)\b`), `:178-182` `shared_lines` (regex `\$R\$: \d`) | LARGER THAN ON THE FLY (ledger's own estimate: ~100 lines out, ~40 in, ~11 call sites, ~12 test assertions, acceptance = zero text diffs over 7 reports); number-neutral |
| Module state | `sqdlab/figures.py:92-95` (`_STUDY`, `_SPIN_TARGETED`, `_SECTOR_KINDS`, `_REPORT_PREFIX`), `sqdlab/plots.py:39` (`UNNAMED_ANGLES`) | medium refactor, number-neutral |
| Replicate counts formatted in three places | `sqdlab/plots.py:283` `replicates_text`, `sqdlab/figures.py:191` `count_lines`, `:214` `seed_lines` | small-to-medium, number-neutral; naturally part of the legend redesign |
| One figure too tall (Fe2S2 `error_vs_funded_ucsf_states`, 1944 x 22137 px, DOC) | layout of `sqdlab/figures.py:1001` | small, number-neutral; figure not re-measured |
| Colour collision `uniform_sectors` vs HF-seeded HCI (#CC79A7) | `sqdlab/plots.py:49` `'uniform_sectors': ('Uniform over the active states', '#CC79A7', 'X')` still; ledger's label "Uniform, active sectors" is stale (renamed). MAIN's UNCOMMITTED `plots.py` gives the curve its own orange/brown in the two headline figures (`HEADLINE_STYLES['uniform_shots_over_active_states']`), so with that edit the clash stays only in non-headline figures | trivial, number-neutral (a colour); partly overtaken by MAIN's uncommitted edit |
| A log axis can show a single tick label | `sqdlab/plots.py:552-558` (`if high > 10 * low: ax.xaxis.set_minor_formatter(NullFormatter())`) | trivial code, number-neutral, but "would change every log axis of that kind, so it waits for the owner" (ledger) |

Interaction with MAIN's uncommitted edits: they add an eleventh-or-so label path (`uniform_shots_over_active_states`) and a new box note through the same string-and-parse legend code, and change the `headline_curve_styles` key to three parts. A legend redesign done on CHEAP's `figures.py` would conflict textually with MAIN's uncommitted `figures.py` (+33/-19).

### O-35 Ablation "Result" sentences pool rows that differ only in a panel-row knob (ledger lines 481-495)

CODE in CHEAP, unchanged: `sqdlab/provenance.py:345-375` `paired_result_text` loops over `curves_by` values only (`:354-356`); panels = `['system', *non-effect columns of the effects table]` (`:365`); the Wilcoxon row is `pooled.iloc[0]` per `curves_by` value and level (`:371-373`), i.e. the first matching row of the tests table.
Ledger numbers (DOC, not recomputed; they are from "the table's rounded ratios"): N2 (10e,14o) rounds ablation, fixed-reference angles: sentence says paired fold 0.90 to 0.93 "below 1 in 3 of 3 panels" and "over all budgets 0.92 (Wilcoxon p = 0.25)"; the 12 admission rows give a geometric mean of 0.905 and the 21 rows of both arms 0.923; the fixed-sector rows' largest budget (1e7) is x0.95 / 0.98 / 0.97 (R = 5 error / R = 3 error presumably; the ledger does not spell out numerator / denominator).
Raw record: the report's `csv/*effects*.csv` and `*tests*.csv` under `results/n2_14o/...` (not opened: caption text only, and the report folders were renamed several times since 2026-10-28).
Class: no run data changes; it CHANGES NUMBERS PRINTED IN CAPTIONS (correctly splitting 3 panels into 6 and 0.92 into two folds), so it falls under "list for the owner", small code change (group by every panel-row knob) but the tests table must carry the knob. Ledger: "Why `sector_selection` does not separate the panels ... was not traced."
Statistics note for C7 (arithmetic, not from the repo): an exact two-sided Wilcoxon signed-rank test on n = 3 pairs cannot return p below 2/2^3 = 0.25, so "p = 0.25" in that sentence is the floor of the test at 3 replicates, not evidence of no effect. If the pooled test there is over 3 pairs, every such caption p-value is uninformative by construction; if it pools budgets x geometries the n is larger (the sentence prints "{n} replicates"; not checked which).
