# Handoff 2026-10-21: inventory of the sector-admission and psi_0-angle experiments

Status: done 2026-10-21: the deliverable is `2026-10-21_experiment_inventory.md` (awaiting the owner's decisions there). Since
then the KEEP/ASK data of both worktrees was moved into the main folder and the two worktrees were removed, so the worktree paths
below describe the state when the handoff was written.

Paste this into a fresh Claude Code session opened on `/Users/rodrigo/Desktop/my_repos/seniority-sqd` (branch `main`).

---

You are auditing the experiments of two merged branches of the seniority-sqd repository: `sector-admission` (work from
2026-10-14) and `psi0-referenced-angles` (from 2026-10-18). Both are on `main` since 2026-10-21 (`6492103e`, not pushed). The owner
suspects a habit of running experiments that do not change anything, and wants to see it plainly so the habit can change. This is
a read-and-write-up job: **run nothing, delete nothing, commit nothing without asking.**

## Deliverable

1. **One table, one row per experiment**, in chronological order. Columns:
   - date and branch;
   - name and where its data lives;
   - question (one sentence, in standard quantum-chemistry terms);
   - was a decision waiting on the answer? (yes or no, and which decision);
   - cost (wall time, machine, number of runs);
   - result (one or two sentences, with the key number);
   - what it changed:
     - code (commit),
     - a default or headline choice,
     - a report statement only,
     - nothing;
   - verdict:
     - **decisive**: it changed code or a decision;
     - **informative**: it changed a stated belief, with no action;
     - **redundant**: it re-measured something already known;
     - **unused**: nobody acted on it, or it was superseded before it was read.
2. **Patterns:**
   - which kinds of experiment end up redundant or unused (e.g. extra replicates after the answer was clear, threshold sweeps
     nobody chose from, smoke or diagnosis runs kept as studies);
   - how many hours each verdict took.
   - Be direct; the owner asked for it.
3. **Three to five concrete rules** for future experiments, drawn from the patterns (e.g. "write the decision the result will
   change before launching"). Check them against the owner's existing rules in the memory folder; do not duplicate them.
4. **A data inventory across all four folders, not only these two branches.** Cover every folder under `experiments/` in the
   main folder and in the three worktrees (`../seniority-sqd-sector-admission`, `../seniority-sqd-psi0-angles`,
   `../seniority-sqd-candidate-proposals`), plus the cache folders inside them. For each, give:
   - folder, size, and which branch or study it came from;
   - **KEEP** or **DELETE**, and one line on why.

   Labels:
   - **KEEP:** the data behind a big decision (a default, a headline, a code change, a "solved" verdict), or behind a number
     a committed report, README or figure still quotes. Also anything another kept item reads: sqdlab legacy provenance
     (`sqdlab/legacy/windows.py` scans every `ucsf*` cache folder beside a study's cache) or an analysis script on `main`.
   - **DELETE (100% safe):** all of the following must hold:
     - no committed document, study TOML or script refers to it (`git grep` its folder name);
     - nothing kept reads it;
     - it is not the only copy of a result someone acted on.
     Typical cases: smoke tests, one-off diagnosis runs, runs superseded by a rerun of the same question, rerun-only caches (the
     13.9 GB `psi0_referenced_ucsfs`), and the empty or link-only duplicate folders (`N2_14o_sweep_sector_growth`,
     `N2_14o_sweep_window0-13_growth` in the sector-admission worktree are 0 B).
   - **ASK:** anything in between. Say what the owner would lose.

   The owner expects a lot of ad hoc data can go. Do not soften that, but do not mark anything DELETE that fails the test. This
   is a proposal: the owner approves the list, and a later step deletes and moves the rest into the main folder.

Put the write-up in `docs/unsolved/2026-10-21_experiment_inventory.md`, add it to the index in `docs/unsolved/README.md`, and
show the owner the table before committing.

## Sources (read in this order)

- **Memory folder** `/Users/rodrigo/.claude/projects/-Users-rodrigo-Desktop-my-repos-seniority-sqd/memory/` (it may not load
  automatically): `MEMORY.md`, then
  - `project_admission_vs_allocation_scorers.md`,
  - `project_spin_targeting_flag.md`,
  - `project_candidate_sector_proposals.md`,
  - `project_blockers_audit_2026-10-16.md`,
  - `project_psi0_referenced_angles.md`,
  - `project_quarter_pi_cap_everywhere.md`,
  - `project_end_to_end_overnight_2026-10-21.md`,
  - `project_merge_and_data_consolidation_2026-10-21.md`,
  - the `feedback_*` files (the owner's rules).
- **Reports on `main`:**
  - `docs/unsolved/2026-10-14_sector_admission_pilot.md` (N2 and Fe2S2 10o pilot, negative controls, replicates);
  - `docs/unsolved/2026-10-15_n2_14o_sector_admission.md` (N2 14o, three replicates, 1e8 runs, blockers audit);
  - `experiments/spin_targeted_allocation_scorers_2026-10-16/README.md`:
    - spin targeting and the `en_config` / `residual_norm` scorers;
    - the R = 9 test;
    - the round-1 share test;
  - `docs/unsolved/2026-10-18_psi0_referenced_angles.md` (psi_0-referenced angles, π/4 cap);
  - `experiments/psi0_referenced_angles_analysis_2026-10-20/README.md` (offline analyses: O-22, unreachable determinants, p = 0
    cause, donor variants);
  - `docs/21_CODE__BUG_LEDGER.md` items O-22 to O-31 (what each experiment fixed or left open).
- **Code changes:** `git log --oneline --no-merges 8bb652e1..e9220254` (about 40 commits; most are study declarations or write-ups,
  so separate code commits from documentation commits).
- **Study declarations:**
  - `studies/n2_10o_sector_admission.toml`, `studies/fe2s2_10o_sector_admission.toml`,
    `studies/n2_14o_window0-13_sector_admission.toml`;
  - `studies/n2_14o_window0-13_psi0_referenced_angles.toml`, `studies/n2_14o_window0-13_psi0_angles_spin_targeted.toml`;
  - `studies/{n2_14o_window0-13,fe2s2_10o}_end_to_end.toml` and `experiments/end_to_end_analysis_2026-10-21/` (launcher,
    bit-identity script), copied to `main` from the psi0 worktree on 2026-10-21.
- **Related, decide whether to include:** branch `candidate-proposals` (worktree `../seniority-sqd-candidate-proposals`, branched
  from `sector-admission` at `36785f52`, not merged). It is the same line of work. Ask the owner whether it belongs in the inventory.

## Data and caches (where the runs are)

Run data is not committed and is spread over the worktrees. Read it in place; do not move it yet (moving it into the main folder is
a later step, after this inventory says what to keep).

| worktree | experiment folders (under `experiments/`) |
|---|---|
| `../seniority-sqd-sector-admission` | `N2_sweep_sector_admission`, `Fe2S2_sweep_sector_admission`, `N2_14o_sweep_sector_admission` (1.6 GB), `smoke_sector_admission`, `spin_targeted_allocation_scorers_2026-10-16` (CSVs, scripts, `raw_runs_2026-10-18.tar.xz`) |
| `../seniority-sqd-psi0-angles` | `N2_14o_sweep_psi0_referenced_angles` (16 GB; of which 13.9 GB `ucsf_cache/psi0_referenced_ucsfs` rerun-only rebuild cache), `N2_14o_sweep_psi0_angles_spin_targeted` (0.8 GB), `N2_14o_sweep_end_to_end_2026-10-21`, `Fe2S2_sweep_end_to_end_2026-10-21`, `end_to_end_analysis_2026-10-21`; the symlink `N2_14o_sweep_sector_admission` points into the sector-admission worktree |
| `../seniority-sqd-candidate-proposals` | `candidate_proposals/` (reference runs, offline comparison, end to end) |
| main folder | `psi0_referenced_angles_analysis_2026-10-20/`, `spin_targeted_allocation_scorers_2026-10-16/` (copies of the committed READMEs and scripts) |

**Still running (2026-10-21):** the N2 (10e,14o) end-to-end sweep in the psi0 worktree (every state from round 1, exact PT,
sweep root `experiments/N2_14o_sweep_end_to_end_2026-10-21/`). It was expected to end around 15:30–16:00. Check with `ps` before
reading its results; do not touch that worktree while it runs.
- Its study files and launcher are on `main` (copied; the running launcher still runs from the psi0 worktree's copy).
- The question it answers is in `project_end_to_end_overnight_2026-10-21.md`.
- Include it in the table. If it has not finished, mark its result "pending".

**Caches (checked 2026-10-21, nothing deleted).**
- About 5 GB of CSF/UCSF cache entries can no longer be loaded by current `main.py`:
  - 76 entries in the old `cache_version 1` format;
  - 84 en-csf entries built before the π/4-everywhere cap (key field `en_csf_angle_cap`).
- They are not dead:
  - `sqdlab/legacy/windows.py` scans every `ucsf*` cache folder beside a study's cache, `_STALE_` ones included. It uses the
    entries' creation times to date legacy runs' angles (report provenance).
  - The psi0 analysis scripts read the pre-cap N2 14o entries (the UCSFs those runs sampled from).
  - The scorer study rebuilds its `ucsf_states` files from the caches.
- Deleting is safe only for an experiment whose data the inventory marks "delete", and only after checking that no legacy report or
  script reads that cache folder.
- The 13.9 GB rebuild cache is read only when an identical run repeats.

## Rules

- `psi0-referenced-angles` and `sector-admission` are fully merged and are being retired: add nothing to them, and
  do not open sessions in their worktrees. Everything new goes on `main`, in the main folder.

- Never create a branch or worktree without asking. Never delete without being asked. Commit, merge and push only when asked.
- No raw data on `main`; only conclusions (READMEs, reports) are committed.
- Future worktrees write their run data into the main folder from the first run and reach it through a symlink (memory
  `feedback_worktree_per_investigation.md`).
- Say "exact PT", never "oracle". Define coined terms in standard quantum-chemistry language. Keep tables and plots lean.
- Test suite from the main folder: `.venv/bin/python -m pytest -q -p no:warnings test_suite`. As of 2026-10-21, 709 passed and 1
  failed. The failure is `test_ucj_input_basis`, which reads the owner's uncommitted edit of `studies/n2_important_reruns.toml`.
  Leave that file alone.
