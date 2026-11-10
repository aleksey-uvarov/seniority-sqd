# Hostile review of the but_why investigation (2026-10-31)

Requested by the owner: "This notebook is way too cluttered. Run adversarial code review on this whole investigation."

**Scope.** `notebooks/but_why.ipynb`, `but_why_lib.py`, `test_suite/test_but_why_lib.py`, every script under `followup_2026-10-30/` and `interpretation_2026-10-30/`, the README, both reports and the handoff. HEAD `ba3a2037`; all of it untracked. Five independent reviewers: correctness, design and simplification, numerical and statistical validity, execution and reproducibility, chemistry. Then two fresh reviewers rechecked the changed code and tried to break the corrected science; they overturned parts of the first corrections. A third read the rewritten text against the tables: no conclusion reversed, wording tightened. This page is after all of that, and that was the last of the three repair cycles the procedure allows. Terms: S, the final solve's SDs; A, all SDs of the admitted sectors; R, rounds; "grown closed", HCI whose selection adds each determinant's α↔β partner, in §10 of the report. The coordinator reran the claims it acted on with its own code. Nothing committed. No sampling and no `main.py`. In memory and stored nowhere: six FCI roots per system and small Fe2S2 HCI growths.

The state before the review: `snapshot_before_review_2026-10-31/`.

## The result in short

- **The numbers replay.** All 15 notebook tables came back byte-identical, before and after every change. No wrong number was found in the tables themselves.
- **The inferences did not all hold.** Five conclusions change: the Fe2S2 rival below the jump, "pruned S beats HCI", the N2 2.50 Å ranges, the cap's share of the size gap, and energy near chemical accuracy. See "Science" below.
- **The notebook is now 20 cells, about 18k characters of source, of which 2k is code (was 35 and 90k), 4 figures (was 9), 10 tables (was 22), about 8 s from the tables.** Nothing was lost: the sections it dropped are in `notebooks/but_why_appendix.ipynb`, single columns in the CSVs, and the old displays in the snapshot.
- **The library grew,** 1,301 to about 1,560 lines, because every table builder had to move inside the code hash. It is not the short module the owner asked for; below about 1,000 lines a section of the analysis has to go.

## Science: what changed, all corrected in the documents

Numbers: `followup_2026-10-30/review_checks_2026-10-31.py`, tables `followup_2026-10-30/tables/review_*.csv`, and `interpretation_2026-10-30/fixed_cap_classes.py`. Text: §10 of `docs/unsolved/2026-10-30_why_hci_is_smaller.md`.

| Severity | Claim as it stood | What the checks show | Status |
|---|---|---|---|
| High | Fe2S2: S beats converged AF HCI in 15 of 24 cells below a "threshold jump" | Those plain states are half even, half odd under spin flip, so at least 0.491 mHa whichever determinants they hold. Against HCI grown with spin-flip-closed selection S wins 12 of 24, all of R = 3 and below that run's jump (at 1e7, 13,134 SDs at 0.459 mHa, against 13,706 at 0.323). Against the smallest grown state at or below S's error, 0.96× at R = 3, 1.20× at R = 5. Against post hoc closures, 0 or 1. S keeps exact spin and lower infidelity than these, not than spin-closed HCI | Corrected. Which rival the paper quotes: owner's decision |
| High | "Pruned N2 is below HCI" (0.55-0.76×), Fe2S2 0.66× | S was pruned, HCI was not. Same rule on both sides: 1.0-2.0× at targets from E(S) + 0.1 mHa up, about parity at 0.8 and 1.6 mHa at 1.50 Å. Pruned S is below HCI there by at most about 2 %, apart from 0.78× against a 1,596-SD parent itself at 0.794 mHa | Corrected |
| Medium | N2 2.50 Å replicate ranges | One configuration of 2 SDs (FCI weight 1.12e-4) is worth 0.132 mHa, drawn with known probability (cumulative 0.27-0.28 at R = 3; about 0.7 through round 4 at R = 5, and one replicate drew it early at p = 0.088). Without it runs still differ by 0.05-0.09 mHa, from many small configurations | Corrected. Reporting it by name: owner's decision |
| Medium | "The cap set the energy floor, not the size gap" | The floor holds, before rotation. The gap is not measured at equal error: capped and uncapped errors do not overlap at 1.50 Å, and the fall in the ratio there is mostly HCI growing at the lower error. Extrapolated, the cap's share of the ratio is about 5-10 %, sensitive to the fit; at 2.50 Å, none. "3.6-3.9× before" does not reproduce | Corrected. A run at 1e5-1e6 shots would measure it |
| Medium | Energies near chemical accuracy compare like with like | FCI's first triplet is 0.98 mHa above the singlet in Fe2S2 and 1.56 mHa at N2 2.50 Å, both below the 1.6 mHa target. In practice the warning is Fe2S2 | Corrected. Which target to use: owner's decision |
| Medium | "76 % and 54 %" of the uniform arm is zero in FCI | At 2.50 Å there is no gap at 1e-12: 54 % there, 74-75 % at 1e-9. The geometries do not differ | Corrected. Threshold left at 1e-12: changing it changes tables |
| Medium | "0 of 46", "0 of 70" | Direction stands. 28 of 34 capped N2 cells are decided by the cap's floor alone; Fe2S2's 24 cells are 8 conditions | Corrected |
| Medium | "N2 signs" lose F_s, invisible to sampling | Two causes. Spin coupling at seniority ≥ 4 is invisible. The 2.50 Å seed has wrong pair signs from exactly the 8 positive-denominator rows, which change probabilities (F_s 0.041 to 0.756, ⟨H⟩ 838 to 306 mHa above FCI when reversed) | Corrected. The sign rule: owner's decision |
| Medium | Mass per determinant is what sampling sees | Spin completion collects whole configurations: 0.75, 0.82, 0.82 per determinant are 0.88, 0.93, 0.89 per configuration, higher still under another definition | Noted. The 90 % split at configuration level was not redone |
| Medium | "The 33 configurations are not explained" | They stay at every common scaling tried, 0.3 to 0.99, consistent with routes of equal size and opposite sign (shown on `ucsf_429`). No fixed cap at or below π/4 removes them (all stay to 1.05 × π/4, 20 at 1.4); all zeros together cost at most about 0.003 mHa at frozen allocation. Rotation order and signs are further variables | Corrected. Input to the π/4 decision |
| Low | Sign of the worked example; "roundoff" below 1e-20; "threshold does not matter"; "plain HCI at d" (those were pruned states); "HF seed" on Fe2S2 (aufbau, 11.2 Ha above FCI); "no FCI"; "rigorous bound" read as a run's cost; \|z\| counts; stripes with no definition; 30-32 distinct probabilities (36, 37.5 with the definition stated); "little left" after weight in Fe2S2; "about even" | See §10 | Corrected |

Corrections of my own first pass that the recheck overturned, for the record: "the jump is the mirror image coming in" (a grown closed run jumps too, with both images present throughout); "HCI looks larger only against plain states" and "S wins 1 of 24" as the verdict (that was one post hoc procedure); "about a third of the size gap" (compared different errors); "pruning does not close it" and "never smaller" (one replicate, one parent); "two modes, not spread"; "no fixed cap removes them" (only up to about π/4).

Checked and sound: combinatorics of sectors and SDs; the seniority rule (\|Δ\| ≤ 4); the α↔β swap as an exact symmetry of H; the FCI roots, by random start, 12 roots and each M_S sector; the worked example by independent Fock-space simulation, including PySCF's own operators on 295 stored states; root conventions (any-spin energy on S equals the S = 0 record to 1e-13 Ha); address maps; the EN estimator's signs; `1 - (1 - p)^n` at p = 1e-34; the removal bound.

Reach: the two rules in the code (sum over a configuration, or its largest member) agree on N2 2.50 Å, replicate 2, the case where they could differ. Both stay, stated in `capped_angle_rows`.

## Code: defects fixed

Severities are for impact and reachability. None changed a current table. "Test" is a regression test that fails on the old module, where one is named.

| Severity | Defect | Fix | Test |
|---|---|---|---|
| Medium | `saved_table` could return a stale table: 7 of 15 builders lived in notebook cells outside the hash, and inputs omitted what tables read | Every builder in the module; the hash covers it and the kernels its tables call; inputs name runs and their records, FCIDUMPs, all-sector files | `..._code_hash_covers...`, `..._inputs_name_the_records...` |
| Medium | HCI cache names print 6 digits and the Fe2S2 jump lies within one interval: 8.069722e-05 returned another threshold's 15,023-SD state with no error, which would look like an empty interval in a bisection | A stored entry is refused unless its JSON or `%g` gives the same threshold | `..._shares_a_cache_name...` |
| Medium | `run_states` built `RunStates` on every call (`setdefault`) | A real memo; parsing messages captured. Full recompute was 118 s in the reviewer's measurement, about 50 s now, and the stdout noise is gone | `..._built_once...` |
| Medium | 3 scripts ran `exec(src.split(marker)[0])`: reformatting one line would rerun the screen and overwrite retained CSVs. 13 more `exec`-ed one absolute path, so a worktree silently ran and wrote in the main folder | Plain imports, a `__main__` guard, the run passed as an argument, paths from `__file__`. Two rows of `random_cap_seeds.csv` reproduce | Replay; undefined names checked statically over 33 scripts |
| Medium | The handoff's HCI grid was the one the reports call too coarse, under "not grid-limited" | Dense list. Also gate A6.4 could not be executed as written | None |
| Low | `capped_angle_rows` dropped a round silently on a cache miss | Raises | `..._rebuild_cache_miss...` |
| Low | `saved_table` gave different types on first run and rerun; floats not exact on read-back; CSV write not atomic | Always reads back, `round_trip`, temporary file | `..._same_types...` |
| Low | `conditional_next_batch_rows` raised KeyError on an unfunded lost state | "Preparation unavailable" row | `..._unfunded_admitted...` |
| Low | Non-atomic cache writes | Temporary file and `os.replace`, in both caches | `test_cached_leaves_no_entry...` |
| Low | `round_export_path` read two exports as none; unknown ranking read as weight; NaN in a record passed the energy check | Raise | All three |
| Low | Launcher's `exit $?` always printed 0; no `mkdir`; a resume overwrote the first launch's diff, which listed 7 of about 16 paths | Status kept, stamped diff of all Python and studies, environment frozen beside it. Not launched | `zsh -n` and a direct check of the exit line |
| Low | `same_sampled_determinants` sorted columns independently | Rows compared as rows; output unchanged | Replay |
| Low | Catch-all in `pinpoint.py`; a dead branch in `hci_chem.py` | Removed | Not replayed; the recheck found its 18 loop cases do not raise |
| Low | Notebook claimed a containment check its assert could not fail; identity checks and a trigonometry test that tested nothing | Real check `S ⊂ A` in `composition_table`; the worked example and both cancellation classes tested in the pair basis and on the real state | `..._solve_space_outside...`, new tests |
| Low | Text promised columns the view dropped; coverage caption and column disagreed in sign; a sentence on zero SDs true only of the uniform arm; dead code in the appendix | Fixed | None |

**Also found at the end of the review.** Another session turned `studies/n2_10o_end_to_end.toml` into the uncapped study, with the same experiment names. This investigation would have read uncapped rows as capped. `N2_10O`, `cap_bound.py` and `write_followup_studies.py` now read the verbatim capped copy under `studies/old_adhoc_and_neg/`; all 15 tables are byte-identical from it. `experiments/sampling_from_fci_and_sector_projected_fci_2026-10-30/` still reads the old path; it is not part of this review and was left alone.

## Simplifications done

- The notebook: answer first, setup in one cell, display code in `notebooks/but_why_views.py`, which is outside the hash, so editing a view recomputes nothing. Tables of 16 and 14 columns cut to about 10. Displayed tables use replicate 2, or say otherwise, and ranges name their replicate count. Sections moved to the appendix: thresholded curves, best N sectors, every sector's UCSF state, fixed-reference preparations, fixed batches, repetition.
- A rerun writes no figures unless `views.SAVE_FIGURES` is on. The comment had always said so; the code had not.
- Removed from the module, with their test lines: `weights_outside_baseline`, `Sectors`, `ucsf_sectors`, `ucsf_support`, `RunSpaces.export`, and the unused options `funded_only`, `hci_match(weight=)`, `removal_rows(reoptimize=)`.

## Deferred, with reasons

| Item | Why not now |
|---|---|
| Merge the documents (README, two reports overlap 40-87 % in numbers; every correction here had to be made in several places, and twice) | Which report survives is the owner's call. Proposal: notebook computes, README holds reproducibility only, one report holds results |
| Merge the 6 copies of the pruning rule and 6 of the HCI-at-error lookup; `prune_path.py`, `hci_scan.py` | Worth doing just before the π/4 rerun, when those scripts run again. Until then they are frozen. The review's own pruning copy makes 7 |
| Move the all-sector builder out of the module; drop `hci_cache_provenance` | Cannot be tested without its expensive path; the second would change `hci_states.csv` |
| A `Run` dataclass for `(system, arm, rounds, shots, replicate)` | About 60 script call sites, for no present failure |
| `plotly` and `kaleido` in `pyproject.toml`, how PyCI is built | Infrastructure shared with other sessions: `uv sync` would also remove PyCI and change statsmodels. Owner's rule is infra last |
| One `reproduce_all.sh`; a clean-cache rebuild | The order is now written out in the README. A rebuild from empty caches was not run |
| Many numbers printed only, in no CSV | Listed under Verification. `*.log` and `*.txt` stay gitignored |
| The π/4 rule | Owner, 2026-11-10: pending decision (bug ledger O-36, pending experiments entry 5) |

Committed 2026-11-10 in `7c809f0b` (owner): the scripts, the two generated study files, the notebooks with their library, views and tests, the docs, and every CSV under 150 KB, force-added past the `*.csv` ignore rule. Left on disk: the eight per-SD and per-sector tables of 0.4-3.2 MB (`capped_angle_control`, `composition`, `conditional_next_batch`, `fixed_batch`, `fixed_reference_preparations`, `sector_composition`, `sector_projection`, `sector_projection_by_round`), every sidecar and cache, the run folders, figures, logs, the HTML exports and both snapshots. A clone without the sidecars recomputes the notebook tables.

Not done on purpose: `fewest_sds_for_error(strict=)` stays, because a recorded earlier correction made that boundary explicit.

## Verification

- `.venv/bin/python -m pytest -q test_suite/test_but_why_lib.py`: 51 passed. On the old module the first set of new regression tests failed as intended (8 at that stage); the cache test was then tightened to catch a mid-write death as well.
- All 15 notebook tables byte-identical to the retained ones, from the capped study copy: in an isolated copy, in place, and by an independent forced recompute.
- Replayed byte for byte: the 10 outputs of `followup_tables.py`, `raw_angle_histogram.csv`, both generated TOMLs, `chem_prune.csv` apart from its timing column, all `review_*.csv`, `fixed_cap_classes.csv`, and two rows of `random_cap_seeds.csv`. `cap_bound.py` and `fixed_ref_floor.py` print the numbers the reports quote.
- Recheck of the code: no Critical or High finding; its one Medium (three tables' inputs without their records) and Lows are fixed above. Recheck of the science: its findings are in the table above, and the numbers reproduce under the retained script. Last recheck, of the rewritten text against the tables: no conclusion reversed; its wording findings are applied, and that final wording has not itself been rechecked. It listed numbers that are in a script's printed output or a reviewer's run and in no CSV: 94 %, 4,791, 0.335, 323, 176, 11.2 Ha, 106 of 114, 256, 128, 8 of 24 are printed by the retained scripts; the commutator 4e-15, the 12-root and M_S checks, and the per-row sign comparison come from the recheck and are in no retained script.

## Not covered

Figures were not judged by eye. Not replayed: `matched_dimension_*`, `sector_projection_*`, `uncapped_*`, `pinpoint`, `hci_chem`, `hci_fine`, `random_cap_modes`. N2 14o and noise were out of scope. The grown closed runs are in memory, on one threshold grid, and not stored; why selection jumps at one threshold is not established; the cap's share of the gap is an extrapolation. No claim here validates the method scientifically.
