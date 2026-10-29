# Experiment inventory: sector admission and psi_0-referenced angles (2026-10-14 to 2026-10-22)

Status: proposal, awaiting the owner (2026-10-21). Read-only audit: nothing was run, moved or deleted for it. **Update
2026-10-21 evening (owner):** every folder § 4.1-4.2 marks KEEP or ASK was moved into the main folder under the same path, and
the `sector-admission` and `psi0-referenced-angles` worktrees were removed (branches kept). § 4.1-4.2 describe the state before the
move. **Stale caches deleted 2026-10-21 (owner):** 323 cache entries current `main.py` cannot load (pre-π/4-cap en-csf
entries, the unreadable psi_0 rebuild cache, the oracle-angle caches) plus the smoke runs, 14 GiB freed. Kept on purpose: the
version-1 caches of `Fe2S2_sweep` and `N2_sweep` (incl. its two `_STALE_` siblings), which sqdlab's legacy provenance reads, and the
pre-cap entries of the two `*_important_reruns` caches. No pre-cap N2 (10e,14o) UCSF entry is left anywhere in the main folder, so
the psi_0 analysis scripts can no longer recompute the blockers-audit and § 7.5 numbers for the old runs. The capped entries and
their pair selections stay. **2026-10-22:** en-csf angles are now `arctan(c2/c1)` (`04fc35c3`, was the sign-folded `arctan2`).
Cache keys are unchanged, so every kept entry still loads, but a rebuilt entry differs from the kept one in the last bit of ~12% of
its angles: not byte-identical. **2026-10-22 extension:** rows 31-34 (§ 1) are the overnight extension of the two end-to-end
studies (`docs/handoff_2026-10-22_end_to_end_extension.md`), run on `main`; row 35 is the new N2 (10e,10o) end-to-end study run the
same afternoon; row 36 (2026-10-23) is `pending_experiments.md` entry 2, N2 14o at R = 5; row 37 (same day) adds seeds 2 and 3 to its psi_0 comparison; § 4.4 has the sweep roots' sizes. The summary
and § 2-3 still count rows 1-30 only. Scope: the experiments
of branches `sector-admission` (from 2026-10-14) and `psi0-referenced-angles` (from 2026-10-18), both merged into `main`
(`6492103e`), plus a separate block for `candidate-proposals` (same line of work, not merged; the owner decides whether it belongs
here). Task: `docs/unsolved/handoff_2026-10-21_experiment_inventory.md`.

## Summary

- **33 experiments in eight days** (30 on the two merged branches, 3 on `candidate-proposals`). About 137 compute hours on the
  merged branches; the last sweep ended 2026-10-21 17:02.
- **Verdicts on the merged branches (§ 2.2):** 8 decisive (about 31 h, 12 of them the one-off pair selections), 11 informative
  (57 h), 9 redundant (49 h), 2 unused (0.8 h).
- **The decisions came from cheap work.** Of the eight decisive experiments:
  - three were offline analyses of runs already on disk;
  - one was a shot-free gate;
  - one was a 36-second single-cell check;
  - three were first replicates.

  Every redundant hour was a sweep.
- **Where the redundant hours went:**
  - replicates 2-3 of contrasts that were already ×1.4-16 against a 1-15 % replicate spread (11 h);
  - a full 3-replicate pipeline launched 42 minutes after its own shot-free gate had failed at 2 of 3 geometries (15 h);
  - arms whose result was known before launch: bit-identical reruns, a known-poor admission score, a known baseline, the
    fixed-set control (20 h of the 2026-10-21 end-to-end sweep, plus 2.5 h on 2026-10-20).
- **A standing control.** The `uniform_sectors` allocation control has run in every study since 2026-10-14: 37 call-hours after
  the pilot, 32-46 % of the three 14o studies before the end-to-end grid (16 % in it). Its answer has not changed since 2026-10-14
  (selection carries the gain at 1.10 and 1.50 Å, exact PT still helps at 2.50 Å), and no decision has used it.
- **Decisions pile up.** Five reports end with "awaiting the owner" and no decision taken: the pilot, the 14o admission study, the
  allocation scorers, candidate proposals, and the psi_0-angle extensions. The next sweep launched each time. The 2026-10-21
  end-to-end reports were compiled at 16:54 and 17:08 that day; no decision on them is recorded yet.
- **Data (§ 4):**
  - The strict delete test frees about 13.4G, nearly all of it the psi_0 rebuild cache. Current code can read only 6.9M of that
    cache, not "on an identical rerun" as the handoff says.
  - About 6G more is ASK, each with what would be lost.
  - Several only-copies sit outside the main folder:
    - the allocation scorers' CSVs, scripts and tar (the main folder has only the README);
    - every sweep of the eight days;
    - four handoffs;
    - the Phase 0 and donor-count outputs, in a `/private/tmp` session scratchpad.

**Terms.**
- **UCSF (state):** one spin-adapted CSF dressed with EN-CSF pair rotations. The sampler draws determinants from it.
- **Admission:** choosing each round's UCSFs from the previous round's SQD ground state psi_0, by one of two scores:
  - D_res, the residual norm Σ_d ⟨d|H|psi_0⟩² on the UCSF's determinants (Ha²);
  - D_2state, the two-state energy lowering (Ha).
- **Growth:** opening seniority sectors on a fixed timetable.
- **Shot allocation:**
  - exact PT: method `en`, without amplitude access;
  - `uniform_sectors`: the same states, shots spread evenly;
  - non-adaptive `uniform`: every state, no rounds.
- **R:** the number of sampling rounds.
- **psi_0 angles:** EN-CSF angles referenced to the previous round's psi_0 instead of the closed-shell determinant.
- **The cap:** every angle clipped at π/4.
- **p = 0 weight:** FCI weight on determinants the sampler can never draw (sampling probability exactly 0).
- **Call-hours:** the summed duration of sqdlab sweep calls, from each experiment's `sweep_manifest.jsonl`. One call is one sampling
  or post-processing driver running 1-2 `main.py`. For the scripted studies (allocation scorers, candidate proposals) the hours
  are the summed per-run seconds of their CSVs. "Wall" is clock time from first start to last end.

## 1. The experiments

Data paths are under `experiments/` of the worktree named in the cell (`../seniority-sqd-<name>`).

Verdicts:
- **decisive:** changed code or a decision;
- **informative:** changed a stated belief, with no action;
- **redundant:** re-measured something already known;
- **unused:** nobody acted on it, or it was superseded before it was read.

| # | date, branch | experiment and data | question | decision waiting? | cost | result | what it changed | verdict |
|---|---|---|---|---|---|---|---|---|
| 1 | 10-14 01:49, sector-admission | smoke runs (sector-admission: `smoke_sector_admission/`) | Does the admission code run end to end? | no (code check) | 5 calls, < 0.1 h | ran, exit 0 | nothing (the review fixes came from the tests) | unused |
| 2 | 10-14 12:38-15:02, sector-admission | pilot replicate 1, N2 and Fe2S2 (10e,10o): all states, growth, D_res {1e-4, 1e-6, 1e-8}, D_2state {1e-4, 1e-5, 1e-6}, R = 3 and 9, 1e5-1e7 (sector-admission: `N2_sweep_sector_admission/`, `Fe2S2_sweep_sector_admission/`) | Does admitting UCSFs from psi_0 by D_res or D_2state beat timetable growth, and which score? | yes: pursue admission, and with which score | 2.2 call-h, 2.4 h wall, laptop | D_res ≤ 1e-6 equals growth exactly. Stricter thresholds lie on the growth error-vs-dimension curve (×1.6-3.3 the error at 2-3× smaller spaces). D_2state undercounts (median capture 0.01 at 2.50 Å). Fe2S2 admission never leaves the S = 5 seed (15.78 mHa). The "all states" arm reran the important reruns' replicate 1 exactly (ΔE = 0 in 18 cells). R = 9 against R = 3: ×0.97-1.02. | decision: D_res is the gate. The spin trap led to singlet targeting (`36785f52`). | decisive |
| 3 | 10-14 15:34-16:11, sector-admission | N2 2.50 Å reseeded {0, 2, 4}; the {0} runs archived (`_superseded_2p50_seed0_first_run_2026-10-14/`) | Does the seed set change what admission finds at 2.50 Å? | no (the 14o studies already seeded {0, 2, 4}) | 0.7 call-h | From {0}, D_2state > 1e-4 stalls at 58.3 mHa. Growth is slightly worse from {0, 2, 4} (0.487 against 0.397 mHa). | report statement (pilot § 3). The psi_0 study went back to {0} everywhere on 10-18. | informative |
| 4 | 10-14 16:27-16:58, sector-admission | negative controls: `uniform_sectors` in every selection arm, non-adaptive `uniform` (same folders) | How much of the gain is the choice of states, and how much the per-state shot allocation? | no ("whether that is worth a design change is open", pilot § 7.2) | 0.6 call-h | Under D_res admission at 1.10 and 1.50 Å, uniform shots equal exact PT (×0.98-1.06). At 2.50 Å exact PT wins ×1.3-1.6. Non-adaptive uniform reran the important reruns' replicate 1 exactly. | report statement | informative |
| 5 | 10-14 17:23-21:06, sector-admission | pilot replicates 2-3, every arm, both systems (same folders) | Do the replicate-1 conclusions hold? | no | 7.4 call-h, 3.7 h wall | "Every replicate-1 conclusion held." Replicate scatter ×1.02-1.15 against contrasts of ×1.4-16. n = 3 is too few for a test (smallest two-sided p = 0.25). | report statement | redundant |
| 6 | 10-15 00:56-04:47, sector-admission | 14o "timing call": 2.50 Å, D_res > 1e-8, exact PT, R = 3 and 9, 1e5-1e7 (sector-admission: `N2_14o_sweep_sector_admission/`, `..._1e-8_sectors0-2-4`) | How long does one 14o sweep call take? | yes: the run plan | 3.8 call-h, one core | 3 h 51 min. At R = 3 it reproduced growth's energies exactly. R = 9: ×0.96-0.98. The timing predates the residual fix, so the cost of R = 9 on the fixed code is unmeasured. | run plan: R = 3 only at 14o. The energies were removed from the report (owner, 10-16). | informative |
| 7 | 10-15 ~19:00, sector-admission | one cell rerun on the residual fix (`36785f52`): 1.10 Å, D_res > 1e-6, 1e5, R = 3 | Does the memory fix of the admission residual change any result? | yes: keep or rerun the runs made before the fix | 36 s | byte-identical in all 5 output files | decision: the old data was kept, no rerun | decisive |
| 8 | 10-15 11:22-23:50, sector-admission | 14o replicate 1, R = 3: D_res {1e-4, 1e-6, 1e-8 (1.10, 1.50 Å only)}, D_2state {1e-5, 1e-6}, each with exact PT and `uniform_sectors`, 1e5-1e7 (`N2_14o_sweep_sector_admission/`) | At (10e,14o), which score and threshold keeps growth's error with fewer determinants? | yes: the headline threshold | 8.8 call-h, ~5.5 h wall at 4 processes, after a 24-process launch at 10:52 rebooted the laptop at 10:57 | D_res > 1e-6 gives ×1.01-1.05 growth's error at ×0.73-0.87 its dimension. D_res > 1e-8 equals growth. D_res > 1e-4 and D_2state are ×1.7-8 worse. 2.50 Å misses chemical accuracy (3.69 mHa at 1e7). | decision: the D_res > 1e-6 headline, at 14o and then at 10o too (`15987ebc`) | decisive |
| 9 | 10-16 ~02:00, sector-admission | spin contamination, offline: 14o replicate 1 against the singlet-targeted reference runs of `candidate-proposals` | How much does a spin-contaminated psi_0 move the scores and the admitted sets? | yes: enforce spin in the headline or not | minutes | D_res moves ×1.04-1.06 at the median. Admitted sets differ by ≤ 1.5 %. Final energies agree within 0.25 mHa. | report statement (14o Limitation 1: "small") | informative |
| 10 | 10-16 02:36-03:52, sector-admission | 14o replicates 2-3, D_res > 1e-6 and D_2state > 1e-6, 1e5-1e7 (same folder) | Are the replicate-1 contrasts stable? | no | 3.7 call-h | spread 1-15 %, conclusions unchanged | report statement | redundant |
| 11 | 10-16 02:30-09:00, sector-admission | 14o 1e8 for D_res > 1e-6, 3 replicates, exact PT and `uniform_sectors` (same folder) | Does 2.50 Å reach chemical accuracy with 10× the shots? | no (extends the headline curve) | 11.0 call-h, 6.5 h wall at 2 processes (72 min and 9.6 GB per 2.50 Å cell) | 0.44 / 1.02 / 2.69 mHa. 2.50 Å flattens (×0.72 per decade). | report statement. The flattening started the blockers audit. | informative |
| 12 | 10-16, sector-admission (another session) | blockers audit, offline: O-22 on 15 final bags; p = 0 weight on the 14o runs (scripts in a session scratchpad; the p = 0 scripts were later ported to `main` `experiments/psi0_referenced_angles_analysis_2026-10-20/`) | Is the negative-EN-denominator problem (O-22) or the fixed-reference angles what limits 2.50 Å? | yes: which blocker to fix first | offline, not recorded | O-22 nearly empty (0 determinants below E_0 in 15 bags). 77 % of the missing weight at 2.50 Å has p = 0. Adding those determinants takes 5.75 to 2.47 mHa. | decision: "solve the angles first" (owner, 10-18), hence the psi_0 branch. The 14o report § 6 was corrected (`8e2c3446`). | decisive |
| 13 | 10-16 to 10-18, sector-admission | allocation scorers under singlet targeting, R = 3: en, en_config, residual_norm, uniform. Fe2S2 {10} and the {0} stress test, N2 10o (3 replicates), N2 14o 1.10 and 1.50 Å (1 replicate). Cloud container and Mac. (sector-admission: `spin_targeted_allocation_scorers_2026-10-16/`) | Under targeting, how often do EN denominators go negative, and does a scorer that cannot go negative change the results? | yes: the O-22 denominator policy | 184 runs, 2.7 h | 0 dropped in every realistic setup (only the {0} stress test). en_config equals en within 1 %. Gradient ×0.88-0.95 at N2 10o 2.50 Å. Targeting frees Fe2S2 from the trap (15.78 to 0.22 mHa). | code committed (`8b0a618b`, `5896f7e8`), but no default changed and O-22 is still OPEN. The O-22 half repeated the blockers audit. | informative |
| 14 | 10-18, sector-admission | the same scorers at R = 9: cloud (stopped at 120 of 144 jobs) and 16 N2 14o runs on the Mac (same folder, `runs/n2_14o_R9/`) | Do more adaptive rounds help under admission and targeting? | README #1 (R = 3 or 9) waits on the owner, but the test was labelled exploratory | 129 runs, 3.3 h (cloud); 16 runs, 2.9 h wall at 3 at a time (Mac; exact PT 0.6-1.9 h per run) | N2 10o ×0.87-1.00 at 1e5-1e6 with the same admitted set. Fe2S2 ×0.34-0.49, confounded with admission reach. 14o ×0.89-1.03. 7 runs missing. | README #1 note only | informative |
| 15 | 10-18, sector-admission | round-1 uniform share at R = 9, u ∈ {1/9, 1/3, 1/2}, en_config and gradient, N2 10o and Fe2S2, 3 replicates; readout declared before the runs (same folder, `u_test_runs.csv`) | Does a larger uniform round 1 help scorers that learn only from psi_0? | README #1 (round-1 share) | 152 runs, 1.9 h (cloud) | No gain anywhere. u = 1/2 hurts Fe2S2 (×1.085-1.105, 0 of 18 pairs better). The design note expected little: these scorers can gain from round 1 only through psi_0. | "keep the even round 1" (confirms the default; README #1 note) | informative |
| 16 | 10-18 16:42 to 10-19 03:33, psi0-referenced-angles (run from the sector-admission worktree) | Phase 0, shot-free gate: psi_0 angles against the cached ones on the same states and shots. N2 10o 2.50 Å; 14o three geometries; two Monte Carlo draws. Pair selections kept (psi0-angles: `N2_14o_sweep_psi0_referenced_angles/ucsf_cache/`; outputs in a session scratchpad). | On the same states and shots, do psi_0 angles remove the p = 0 floor and lower the error? | yes: go or no-go for the pipeline | pair selection 3.4 / 4.0 / 4.5 h at 1.10 / 1.50 / 2.50 Å, in parallel (16:48-22:11), reused by every later psi_0 run; the gate itself ~1 h | p = 0 weight 1.8e-3 to 4.8e-5 at 2.50 Å. **Uncapped (22:43): worse at 1.50 Å (3.15, 3.36 against 2.31, 2.49 mHa) and 2.50 Å (7.20, 7.08 against 6.70, 6.40).** Capped (03:31): ×0.56 / ×0.68. | decision: the cap on every rebuilt angle; Phase 1 capped | decisive |
| 17 | 10-18 23:25 to 10-19 03:33, psi0-referenced-angles | Phase 1 uncapped: D_res > 1e-6, seed {0}, exact PT and `uniform_sectors`, 3 replicates, 1e5-1e7; two 1e8 calls killed (psi0-angles: `N2_14o_sweep_psi0_referenced_angles/..._angleref_previous_round_psi0`) | In the full pipeline, do uncapped psi_0 angles beat fixed ones? | no: the gate had answered it 42 min before launch, and the owner's 10-15 decision already said "keep the π/4 cap" | 15.2 call-h, 3.4 h wall | ×1.04-1.31 the fixed-angle error (×1.69 at 2.50 Å, 1e7) | the same conclusion as row 16; reported as an ablation | redundant |
| 18 | 10-19 02:47-03:29 and 12:00-13:14, psi0-referenced-angles | fixed-angle control with seed {0} at 2.50 Å, 3 replicates, 1e5-1e8 (`..._sectors0`) | the paired baseline for the psi_0 runs' seed | no (needed for the ratio) | 4.5 call-h | Seed {0} against {0, 2, 4}: better at 1e6-1e7, worse at 1e8 (2.885 against 2.690 mHa) | the ratio's denominator | informative |
| 19 | 10-19 03:35-12:00, psi0-referenced-angles | Phase 1 capped, 3 replicates, 1e5-1e8, exact PT and `uniform_sectors`, not spin-targeted (`..._previous_round_psi0_capped`) | In the pipeline, do capped psi_0 angles beat fixed ones, up to 1e8? | yes: whether psi_0 angles become the method | 25.3 call-h, 8.4 h wall | ×0.51 / 0.43 / 0.65 at 1e8 (0.224 / 0.439 / 1.868 mHa). It changes two things at once: the cap on every angle, and the reference. | Quoted in two reports, but superseded within a day as the method's evidence (row 21: O-28 requires targeting). The cap-all control later gave the cap most of the pre-rotation gain at 1.10 and 1.50 Å, and about half of the post-rotation gain. | informative |
| 20 | 10-20, before 03:08, psi0-referenced-angles | O-29 donor variants, offline: replay of the capped 1e7 replicate-1 runs, four donor tables (`capture_rounds.py`, `count_donor_variants.py`) | Does the donor-table rule change the angle tiers or the angles? | yes: O-29 (owner) | offline, not recorded (~34 MB of cache per geometry and round) | identical tiers, max \|Δθ\| 0.027 rad; whole-sector donors were 3/4 of the rebuild cost | decision O-29: donors from the round's candidates; the rebuild went from 690 s to 157-194 s | decisive |
| 21 | 10-20 03:08-05:39, psi0-referenced-angles | spin-targeted rerun, 3 arms (baseline; cap-all control; psi_0 method) × exact PT and `uniform_sectors`, 1e5-1e7, replicate 1 (psi0-angles: `N2_14o_sweep_psi0_angles_spin_targeted/`) | With targeting and candidate donors, how much of the gain is the cap and how much the new reference? | yes: the cap rule, and psi_0 angles as the method | 7.8 call-h, 2.5 h wall | Before the rotation, the cap alone gives most of the gain at 1.10 and 1.50 Å (×0.56 / ×0.54); the reference gives most at 2.50 Å (×0.79). After the rotation psi_0 gives ×0.79 / 0.63 / 1.03. | decision: cap every angle in every path (O-31), code `5a9e7f66`; psi_0 angles stay an option | decisive |
| 22 | 10-20 05:39-06:29, psi0-referenced-angles | the fourth arm: admitted-candidate donors (same folder) | Do donors from the admitted candidates only give the same results more cheaply? | no (an optional variant) | 2.5 call-h | Equal to the method to 1 µHa in 16 of 18 cells. Predicted: row 20 had found the angles within 0.027 rad, and per-state seeding shares the random streams. | nothing (no default chosen; § 8.5 of the psi_0 page) | redundant |
| 23 | 10-20, psi0-referenced-angles | final state against FCI, offline (`compare_fci_final.py`) | Why does the 2.50 Å gain vanish after the rotation? | no | minutes | Most of the remaining error is weight in admitted, unsampled determinants: adding it takes every arm to ~0.7 mHa. The rotation is unconverged in every run. | report statement (§ 7.5) | informative |
| 24 | 10-20 evening, psi0-referenced-angles | closed-shell angles above π/4, offline (`count_closed_shell_angles.py`) | Does the committed code cap every angle? | yes: the owner believed it did | minutes | no: 7 / 67 / 122 angles above π/4 (max 1.56 rad) | decision and code: cap everywhere (O-31, `5a9e7f66`) | decisive |
| 25 | 10-21 01:41-02:33, psi0-referenced-angles | Fe2S2 (10e,10o) end to end, the owner's 6 arms, 1 replicate, 1e5-1e7 (psi0-angles: `Fe2S2_sweep_end_to_end_2026-10-21/`) | Under the cap and targeting, how do selection, allocation and angles compare on Fe2S2? | no named decision ("first end-to-end comparison") | 0.8 call-h, 52 min wall | Every arm is 0.28-0.54 mHa from 1e5 shots on, nearly flat in shots: all states and uniform 0.28, admission 0.43-0.54 mHa at 1e7. The system cannot separate the arms. Report compiled 10-21 16:54 (psi0-angles: `results/fe2s2/end_to_end/`). | nothing yet (no decision recorded) | unused |
| 26 | 10-21 02:33-03:33, psi0-referenced-angles | N2 14o end to end: non-adaptive uniform baseline (psi0-angles: `N2_14o_sweep_end_to_end_2026-10-21/`) | the baseline under the new cap | no | 1.6 call-h | 2.53 / 3.23 / 7.25 mHa at 1e7, against 2.63 / 3.51 / 7.37 without the cap (14o admission report § 3) | nothing | redundant |
| 27 | 10-21 03:33-06:14, psi0-referenced-angles | N2 14o end to end: D_res > 1e-6 with fixed and with psi_0 angles, exact PT and `uniform_sectors` (same folder) | Do the new-rule runs reproduce the 2026-10-20 runs? | no: the study file and the owner's handoff predicted "bit for bit" | 4.6 call-h, 2.7 h wall | 36 of 36 cells bit-identical to row 21 | nothing (a check that needed one cell) | redundant |
| 28 | 10-21 06:14-07:17, psi0-referenced-angles | N2 14o end to end: D_2state > 1e-6 with fixed and with psi_0 angles (same folder) | D_2state under the new angles | no | 2.0 call-h | 2.0 / 4.8 / 15.7 mHa (fixed) and 1.7 / 4.4 / 12.0 mHa (psi_0) at 1e7: ×3.3-4.9 the D_res error at the same budget, as the 14o study had found (×1.4-3.5) | nothing | redundant |
| 29 | 10-21 07:17-17:02, psi0-referenced-angles | N2 14o end to end: every state from round 1, exact PT (same folder) | the fixed-set control under the new rule | no | 9.9 call-h, 9.75 h wall (the grid's most expensive arm; 2.50 Å post-processing started by hand at 16:27) | 0.470 / 1.025 / 3.570 mHa at 1e7. D_res admission (fixed angles) is ×1.17 / 1.11 / 0.97 of it per shot. The 14o study had found the same: admission "never beats the fixed set per shot" (row 8). | nothing | redundant |
| 30 | 10-21 09:33-10:57, psi0-referenced-angles | extra arm on both systems: the uniform baseline with a spin-targeted final solve (added by the agent; not in the owner's grid) | Does targeting the final solve change the baseline? | no | 2.1 call-h | Identical to row 26 (and to the Fe2S2 baseline) in 11 of 12 cells. The exception is 2.50 Å at 1e5, where the untargeted final was a quintet. | nothing | redundant |
| 31 | 10-22 01:25-02:48, main | Fe2S2 (10e,10o) end to end, extended (60 cells, 1 replicate, 1e5-1e7): residual norm without amplitude access in both D_res > 1e-6 arms at R = 3 and 5; exact PT and `uniform_sectors` there at R = 5; D_res > 1e-7, 1e-8, 1e-10 with fixed and psi_0 angles, exact PT, R = 3 and 5 (main folder: `Fe2S2_sweep_end_to_end_2026-10-21/`; report `results/fe2s2/end_to_end/`; tables printed by `experiments/end_to_end_extension_2026-10-22/headline_comparisons.py`) | Does the residual norm allocate as well as exact PT, and at what cost? Does a looser D_res reach the every-state error (0.28-0.30 mHa) at under half its dimension? | yes: the headline allocation scorer (owner chooses after these results) and the headline threshold (owner's rule: a looser threshold replaces 1e-6 if it passes that test) | 2.9 call-h, 1.4 h wall at up to 6 processes (one smoke cell first, 19 s; lowest free memory 36 %, largest process 1.5 GB) | Residual norm ×0.95-1.06 of exact PT (×1.12 once: psi_0, R = 3, 1e5) and ×0.91-1.02 of `uniform_sectors`: unresolved. Its sampling stage is ×9-14 cheaper with fixed angles, ×2.5-3.8 with psi_0 angles (the rebuild dominates); end to end ×1.4-3.0. Admission at 1e7, R = 3, fixed / psi_0: D_res > 1e-7 0.298 / 0.295 mHa, ×1.06 / ×1.05 the every-state error (0.281), at 0.50 of its dimension (28.4k of 57.1k determinants); 1e-8 and 1e-10 0.287-0.290 at 0.64-0.74; 1e-6 0.430 / 0.448 at 0.22-0.23. At the same dimension HCI is ×6-55 lower than the looser thresholds at R = 3 (×10-113 at R = 5); only 1e-6 is level with it (×0.94-1.03). R = 5 against R = 3: ×0.84 at 1e-6 (dimension ×1.28), ×0.98-0.99 at the looser thresholds. | waiting on the owner: D_res > 1e-7 sits on the threshold rule's boundary (0.50 of the dimension, ×1.05-1.06 the error) | open |
| 32 | 10-22 02:48-04:05, main | N2 14o end to end, 1e5-1e7 (36 cells, 1 replicate): residual norm without amplitude access in both D_res > 1e-6 arms; D_res > 1e-7 with fixed and psi_0 angles, exact PT, R = 3 (main folder: `N2_14o_sweep_end_to_end_2026-10-21/`; report `results/n2_14o/window0-13_end_to_end/`; tables printed by `experiments/end_to_end_extension_2026-10-22/headline_comparisons.py`) | the same two questions at N2 (10e,14o) | yes, the same two | 5.1 call-h, 1.3 h wall at 6 processes (lowest free memory 38 %, largest process 3.2 GB, no pause) | Residual norm ×0.98-1.05 of exact PT, except 2.50 Å at 1e7 (×1.10 fixed, ×1.08 psi_0), and ×0.40-0.97 of `uniform_sectors`. Its sampling stage is ×6.5-19 cheaper with fixed angles, ×1.2-2.7 with psi_0 angles; end to end ×1.1-1.8. D_res > 1e-7: ×0.95-1.00 the 1e-6 error at ×1.0-1.3 its dimension (unresolved). At 1e7 it is ×0.85-1.11 the every-state error at 0.59-0.68 of its dimension (1e-6: ×0.89-1.17 at 0.48-0.57). | waiting on the owner (the same two decisions) | open |
| 33 | 10-22 04:05-07:05, main | N2 14o, 1e8 (18 cells): residual norm, exact PT and `uniform_sectors` in both D_res > 1e-6 arms (same folders) | Does the headline (D_res > 1e-6, psi_0 angles, exact PT) reach chemical accuracy at 2.50 Å with 1e8 shots? How do psi_0 and fixed angles compare there? | no (open question, no expected outcome) | 5.1 call-h, 3.0 h wall at 2 processes (lowest free memory 43 %, largest process 5.1 GB, no pause) | Headline 0.233 / 0.446 / 1.90 mHa at 1.10 / 1.50 / 2.50 Å: 2.50 Å misses chemical accuracy (×1.19 of 1.6 mHa). Fixed angles 0.370 / 0.871 / 2.81: psi_0 ×0.63 / 0.51 / 0.68 of fixed (row 19, before singlet targeting: ×0.51 / 0.43 / 0.65). Residual norm ×0.99 / 0.99 / 1.01 (fixed) and ×0.97 / 1.04 / 1.22 (psi_0) of exact PT, sampling ×15-22 (fixed) and ×2.5-3.7 (psi_0) cheaper. `uniform_sectors` ×0.98-1.08 (fixed) and ×1.07-1.45 (psi_0) of exact PT. | report statement | open |
| 34 | 10-22 07:06-08:46, main | N2 14o spin-targeted uniform baseline at 1e8 (3 cells, alone; the chain's own launch of it exited at once on a wrong experiment name, no cell ran; rerun by `run_uniform_baseline_1e8_after_name_fix.sh`) | the non-adaptive reference at 1e8 | no (the reference for row 33) | 1.7 call-h, 1.7 h wall (28-36 min and up to 6.1 GB per cell) | 0.815 / 1.445 / 4.37 mHa, bags of 0.40 / 0.44 / 0.49M determinants (the handoff expected 0.5-0.6M). The headline is ×0.29 / 0.31 / 0.43 of it at 0.44 / 0.52 / 0.50 of its dimension; fixed angles ×0.45 / 0.60 / 0.64. | the ratio's denominator | open |
| 35 | 10-22 13:48-15:04, main | N2 (10e,10o) end to end, new study `studies/n2_10o_end_to_end.toml` (owner: "every arm, and also 3 and 5 rounds"): both uniform baselines; D_res > 1e-6 with fixed and psi_0 angles (exact PT, residual norm, `uniform_sectors`); D_res > 1e-7 (exact PT); D_2state > 1e-6 (exact PT, `uniform_sectors`); every state from round 1; every adaptive arm at R = 3 and 5; 1e5-1e7, 1 replicate, seed {0}, seniority set 0-2-4-6 (252 cells; main folder: `N2_sweep_end_to_end_2026-10-22/`; report `results/n2/end_to_end/`; tables printed by `experiments/end_to_end_extension_2026-10-22/headline_comparisons.py`) | the end-to-end questions on the smaller N2, and does R = 5 beat R = 3? | yes: the same two decisions as rows 31-32, and the R = 5 hypothesis (`pending_experiments.md` § 2) | 3.6 call-h, 1.3 h wall at 6 processes (largest process 0.8 GB) | Every D_res arm is below chemical accuracy from 1e5 on; the headline (D_res > 1e-6, psi_0, exact PT, R = 3) reaches 0.092 / 0.366 / 0.434 mHa at 1e7, ×0.06-0.62 the uniform baseline. R = 5 against R = 3 (exact PT): ×0.80-1.03 (fixed) and ×0.69-1.09 (psi_0), gains mostly at 1e5, unresolved at 1e7 (all arms ×0.86-1.10); `uniform_sectors` gets worse at R = 5 (median ×1.06-1.08). Residual norm ×1.00 of exact PT at the median (×0.88-1.36; above 1.1 in 3 of 36 cells), ×0.36-1.07 of `uniform_sectors`; sampling stage ×1.3-12.6 cheaper, end to end ×1.1-3.6. D_res > 1e-7 admits nearly what 1e-6 does (error ×0.99-1.01, dimension ×1.00-1.07). D_res admission is ×0.73-1.10 the every-state error at 0.23-0.38 of its dimension; HCI at the same dimension is ×8-53 lower. psi_0 against fixed angles (exact PT, R = 3): ×0.72-1.11. D_2state is ×1.8-3.6 the D_res error at 2.50 Å, 1e7. | waiting on the owner | open |
| 36 | 10-23 03:40-13:41, main | N2 14o end to end at R = 5 (24 cells, 1 replicate, 1e5-1e8): D_res > 1e-6 with fixed and psi_0 angles, exact PT without amplitude access (`rounds = [3, 5]` under `method_knobs.en` of both arms in `studies/n2_14o_window0-13_end_to_end.toml`, new ablation `rounds`; same folders as rows 32-33; report `results/n2_14o/window0-13_end_to_end/` (the snapshot of the earlier report was moved to the Trash on 2026-10-23, owner)) | Owner's hypothesis (`pending_experiments.md` § 2, 2026-10-22): five rounds bring the headline (D_res > 1e-6, psi_0 angles, exact PT) to chemical accuracy at 2.50 Å | yes: R = 3 or 5 in the headline (owner) | 27.8 call-h, 10.0 h wall: 1e5-1e7 at 6 processes (3.3 h fixed, 4.0 h psi_0), then 1e8 at 2 (5.1 / 6.0 h); lowest free memory 34 %, largest process 6.3 GB, no pause. An R = 5 sampling call costs ×6-10 an R = 3 one (1e8: 57-125 min against 6-14 min), not the ×1.5-2 the pending entry assumed (~8-9 call-h); post-processing 9-36 min at 1e8. | Headline at 1e8: 0.155 / 0.349 / 1.235 mHa at 1.10 / 1.50 / 2.50 Å, ×0.66 / 0.78 / 0.65 the R = 3 error (0.233 / 0.446 / 1.895): 2.50 Å is below chemical accuracy (1.6 mHa), as hypothesized. Fixed angles at 1e8: 0.341 / 0.810 / 2.518 mHa, ×0.92 / 0.93 / 0.90. At 1e7: ×0.82 / 0.79 / 0.78 (psi_0), ×0.86 / 0.88 / 0.94 (fixed). Every R = 5 cell diagonalizes more determinants than its R = 3 twin (headline at 1e8: ×1.08 / 1.22 / 1.26). Against dimension the R = 5 curves continue the R = 3 curves (figure `ablation_rounds_en_csf_vs_dimension`): the R = 3 1e7-1e8 segment, extended log-log to the R = 5 dimension at 1e8, gives ×0.97 / 1.02 / 0.96 (fixed) and ×0.74 / 1.08 / 0.90 (psi_0), so the per-shot gain comes mostly with the larger admitted space. That space is a better one than the looser threshold's, though:
| 37 | 10-23 14:00-23:02, main | N2 14o end to end, replicates 2 and 3, psi_0 angles, exact PT: D_res > 1e-6 at R = 3 and 5 and D_res > 1e-7 at R = 3, at 1e7 (18 cells); D_res > 1e-6 at R = 3 and 5 at 1e8 for 2.50 Å (4 cells) (`replicates = 3` in both psi_0 arms of the study, new ablation `admission_threshold_exact_pt_psi0_angles`; same folders, `replicate_2`/`replicate_3`; launcher `experiments/n2_14o_end_to_end_replicates_2026-10-23/`; final report `results/n2_14o/window0-13_end_to_end/` at 23:02 (an interim one at 20:10; the snapshot of the earlier report was moved to the Trash on 2026-10-23, owner)) | Is R = 5 better than R = 3, and than D_res > 1e-7, beyond seed noise (row 36: one seed)? Does 2.50 Å stay below chemical accuracy at 1e8? | yes: headline R and threshold (owner) | 1e7: 16.5 call-h. Phase 1 (D_res > 1e-6, 3 processes) 14:00-20:08; the 1e-7 cells started beside it at 19:21 (owner: done by 21:00), 45 min at 3 processes. Seeds 2-3 cost ×1.2 the seed-1 time at R = 3 and ×0.96 / 1.61 / 1.69 at R = 5 (1.10 / 1.50 / 2.50 Å). 1e8: 20:08-23:01 at 2 processes, about 5.8 call-h. | At 1e7, R = 5 against R = 3 per seed (1 / 2 / 3): ×0.82 / 0.81 / 0.82 at 1.10 Å, ×0.79 / 0.76 / 0.71 at 1.50 Å, ×0.78 / 0.72 / 0.73 at 2.50 Å: below 1 in 9 of 9 pairs (report paired Wilcoxon p = 0.004, the smallest 9 pairs allow; fold 0.78). R = 5 against D_res > 1e-7 at R = 3: ×0.85 / 0.87 / 0.86, ×0.82 / 0.78 / 0.74, ×0.81 / 0.73 / 0.74, at dimension ×0.87, ×1.04-1.05 and ×1.07-1.08: R = 5 builds a better space, not only a bigger one. D_res > 1e-7 against 1e-6 at R = 3, geometric mean over seeds ×0.95 / 0.96 / 0.98 (9 of 9 below 1, p = 0.004, fold 0.97). The R = 5 error barely moves with the seed (0.393-0.399 / 0.716-0.719 / 2.828-2.862 mHa); R = 3 spreads more (0.479-0.495 / 0.908-1.009 / 3.662-3.948). At 1e8, 2.50 Å, seeds 1 / 2 / 3: R = 5 1.235 / 1.297 / 1.200 mHa, all below chemical accuracy (1.6 mHa); R = 3 1.895 / 1.860 / 1.942, all above; R5/R3 ×0.65 / 0.70 / 0.62 at dimension ×1.25-1.26. | waiting on the owner (headline R and threshold) | open |
at 1e7, R = 5 against D_res > 1e-7 at R = 3 (row 32), which admits a space of similar size, gives ×0.85 / 0.82 / 0.81 (psi_0;
dimension ×0.87 / 1.05 / 1.07) and ×0.90 / 0.90 / 0.96 (fixed; dimension ×0.89 / 1.05 / 1.04). An R = 5 cell costs nearly as much at
1e7 as at 1e8 (49-107 min against 8-21 min at R = 3): the cost is per round, not per shot. ⟨S²⟩ ≤ 3e-15; the final rotation stops at the 20-macro-iteration cap in every cell, R = 3 and 5 alike. Not run: R = 5 with the residual norm or `uniform_sectors` (optional in the entry). | waiting on the owner (headline R) | open |
| 38 | 10-25 00:33-09:46, main | Replicate queue with the subspace-state export (`experiments/replicate_queue_2026-10-25/`; cell list `logs/cells_to_run.md`, uncommitted code in `logs/code_diff_at_launch.patch`, run path = commit 39be7b9e): (A) the N2 14o headline (psi_0 angles, D_res > 1e-6, exact PT) rerun where its saved states had no replicate, seeds 1-3 at 1e8 for 2.50 Å and seeds 2-3 at 1e7 (3 geometries), R = 3 and 5, into `experiments/N2_14o_sweep_end_to_end_psi0_export_reruns_2026-10-24` (18 calls); (C + E) Fe2S2 (10e,10o) seeds 2-3 of every single-seed spin-targeted arm at 1e5-1e7 and seeds 1-3 of every spin-targeted arm at 1e4 (240 runs, the study's own sweep root; `studies/fe2s2_10o_end_to_end.toml` now declares `replicates = 3` and 1e4) | states for the per-round state figures where there was no replicate (the 2.50 Å 1e8 cells that reach chemical accuracy at R = 5 had none); replicates for the single-seed Fe2S2 arms; Fe2S2 at 1e4 | no | about 33 call-h (N2 23, Fe2S2 10), 9.2 h wall | every step exit 0, no memory-guard pause. The 24 N2 reruns reproduce the record in every recorded digit and their round histories are byte-identical, so the report uses their states. 2.50 Å at 1e8, R = 5 (3 seeds): round-5 E_0 - E_FCI 1.29-1.36 mHa, expected subspace energy 1.25-1.36 mHa, after the rotation 1.20-1.30 mHa; R = 3: 1.86-1.94 mHa after the rotation. The Fe2S2 cells are in its end-to-end report, not analysed yet | the state figures reach chemical accuracy at 2.50 Å (`expected_energy_by_round_rounds5`); state cells now have 3 seeds at 1e7 and at 2.50 Å 1e8, 2 elsewhere | informative |
| 39 | 10-26 17:57-18:40, main | Manuscript datapoints (`experiments/manuscript_datapoints_queue_2026-10-26/`; cell list `cells_to_run.md`, uncommitted code in `logs/code_diff_at_launch.patch`, run path = commit 5978c8c0): N2 (10e,10o) at R = 3, 1e4 and replicates 2-3 (1e4-1e7) for the headline (psi_0 angles, D_res > 1e-6, exact PT), the spin-targeted uniform baseline and every state from round 1 (exact PT), with the subspace-state export (81 cells; `studies/n2_10o_end_to_end.toml`); N2 (10e,14o) UCJ-SQD (split spins on, unrotated) at 1e8, reps 1-3, replicates 1-5, rerun from the record's commands in a scratch folder and appended to the record's CSVs (`stitch_ucj_1e8.py`, provenance `stitched_1e8_2026-10-26.json` in the record's folder); Fe2S2 (10e,10o) checked complete (nothing run) | manuscript curves at 3 replicates and 1e4 for N2 (10e,10o); UCJ-SQD at 1e8 for N2 (10e,14o) | no | about 3 call-h, 43 min wall | every step exit 0; every N2 (10e,10o) cell one successful record, <S^2> = 0 (rotation at its 20-iteration cap in 106 of 108 cells, the analytical_max20 setting). UCJ reproduction at 1e7: the record's determinants everywhere; energies within 1e-8 Ha at 1.10 and 1.50 Å, 1.1e-8 and 4.5e-8 Ha lower at 2.50 Å (the R-52 solver; owner: stitch). N2 (10e,10o) headline, 3 replicates, mHa: 1.10 Å 1.91 / 0.599 / 0.214 / 0.0968, 1.50 Å 3.85 / 1.31 / 0.547 / 0.365, 2.50 Å 1.75 / 1.17 / 0.713 / 0.450 (1e4 / 1e5 / 1e6 / 1e7); uniform over headline ×14.0 / 15.4 / 16.8 / 7.3, ×8.4 / 14.4 / 7.6 / 2.6, ×3.4 / 1.6 / 1.8 / 1.9; every state from round 1 over headline ×1.07 / 1.02 / 1.07 / 1.30, ×0.98 / 1.08 / 1.12 / 1.37, ×1.07 / 0.94 / 1.10 / 0.99. N2 (10e,14o) UCJ-SQD at 1e8 (reps 3, 5 replicates): 19.3 / 24.9 / 8.24 mHa at 1.10 / 1.50 / 2.50 Å, ×83 / 55 / 4.3 the headline at R = 3 | the headline figures of the three end-to-end reports (with the fixed-sector curve, `[benchmark.fixed_sectors]`, and a second version with the figure boxes in the captions, `<report>_fixed_conditions_in_caption`); N2 (10e,10o) ratios at 1e7 against replicate 1 alone: uniform over headline at 1.10 Å ×11.4 → ×7.3, 2.50 Å at 1e6 ×2.2 → ×1.8 | informative |
| 40 | 10-27 02:12-12:57, main | N2 14o end to end, every state from round 1 (fixed sectors Ω ∈ {0, 2, 4, 6, 8}, no growth, no admission), exact PT without amplitude access, spin-targeted, fixed-reference angles, at R = 5, 1e5-1e7, replicate 1 (9 cells; `rounds = [3, 5]` and `max_concurrent = 3` in that experiment of `studies/n2_14o_window0-13_end_to_end.toml`; same folder as the R = 3 cells; launcher `experiments/n2_14o_every_state_rounds5_2026-10-27/`, run path = commit 66fec44c, uncommitted code in `logs/code_diff_at_launch_2026-10-27_every_state_rounds5.patch`; pending_experiments entry 4) | Does R = 5 help the fixed-sector curve as it helps the headline (row 36)? | no | about 26 call-h, 10 h 45 min wall (3 at once; sampling 6.3 / 8.4 / 9.9 h at 1.10 / 1.50 / 2.50 Å, ×1.8 / 1.7 the R = 3 sampling at 1.10 / 1.50 Å (2.50 Å has no R = 3 time), post-processing 0.3-0.8 h); peak 2.7 GB per process, 4.9 GB together, lowest free 34 %, no guard pause | every step exit 0, one successful record per cell, <S^2> = 0. Error after rotation R = 5 / R = 3 (mHa): 1.10 Å 2.115 / 2.250, 0.979 / 1.085, 0.447 / 0.470; 1.50 Å 4.033 / 4.475, 1.681 / 1.783, 1.006 / 1.025; 2.50 Å 9.679 / 9.354, 5.897 / 6.290, 3.459 / 3.570 (1e5, 1e6, 1e7); ratio ×0.94 / 0.90 / 0.95, ×0.90 / 0.94 / 0.98, ×1.03 / 0.94 / 0.97; dimension ×0.92-0.95 in all 9. At 1e7 against the headline at R = 5 (psi_0 angles, D_res > 1e-6, geometric mean of 3 seeds: 0.396 / 0.717 / 2.841 mHa, 115k / 181k / 201k determinants): fixed sectors ×1.13 / 1.40 / 1.22 the error with ×1.59 / 1.34 / 1.33 the dimension (one replicate) | the N2 (10e,14o) headline figures draw the fixed-sector curve at R = 3 and 5 (`[benchmark.fixed_sectors] rounds = [3, 5]`; `plots.HEADLINE_STYLES` got a second fixed-sector colour and marker, `#3C096C`, P); the `rounds` ablation table also covers it (`sector_selection` all_states as a panel row, 14:05); report and its `_fixed_conditions_in_caption` copy regenerated; the table caption's "Result" sentence for fixed-reference angles pools the fixed-sector and admission rows (bug ledger O-35) | informative |

**Provenance of rows 31-34.** Run from `main` `089967b9` with code committed afterwards (`0ca59d5f`, `57a2110d`, `070adc7b`): the sqdlab `residual_norm` entry, the driver's
resume-key fix (`config_to_key` matches `input_molecule` by file name; the 2026-10-21 records hold the retired psi0 worktree's
absolute paths, so without it every 2026-10-21 cell would have rerun: 33 Fe2S2 and 99 N2 cells), and the two study files. The diff
is in each sweep root's `logs/code_diff_at_launch_2026-10-22.patch`; the launchers and the comparison script are in
`experiments/end_to_end_extension_2026-10-22/`. Angles computed that night are `arctan(c2/c1)` (`04fc35c3`). The round-2 psi_0
rebuild, however, hit cache entries written on 2026-10-21 before `04fc35c3` in all 30 new Fe2S2 psi_0 cells and in 18 N2 cells (residual norm and
D_res > 1e-7 at 1e5-1e7). Their round-2 angles are the old form (last-bit differences in ~12 % of the angles), so their round 2
pairs exactly with the 2026-10-21 cells. Round 2 at 1e8 and every rebuild from round 3 on used the new form. Bug ledger O-33
(scores without amplitude access count support determinants of zero amplitude) applies to exact PT and residual norm alike. The
Fe2S2 UCJ-SQD curve in the benchmark figures is the CASSCF-basis `ccsd_reference = "input"` recipe, whose reference is not a
reference (`docs/unsolved/2026-10-02_ucj_support_and_preparation_report.md` item 6): 0.68-3.6 Ha. Row 35 ran from the same commit
with the same uncommitted code (diff in its sweep root's `logs/code_diff_at_launch.patch`), in a fresh sweep root with its own UCSF
cache, so every angle there, rebuilt ones included, is `arctan(c2/c1)`. Row 36 ran from `main` `6360ae82` with only the study edit
uncommitted (diff in the N2 sweep root's `logs/code_diff_at_launch_2026-10-23.patch`); launcher
`experiments/n2_14o_end_to_end_rounds5_2026-10-23/run_n2_14o_rounds5_exact_pt_chain.sh`. Before launch the driver's own resume filter
was run on every call: exactly the 24 R = 5 cells were pending, no R = 3 cell reran.

**`candidate-proposals`** (not merged; owner: keep in the inventory or not). Worktree `../seniority-sqd-candidate-proposals`, data
`experiments/candidate_proposals/`, report `docs/unsolved/2026-10-15_candidate_proposals_offline.md` on that branch.

| # | date | experiment | question | decision waiting? | cost | result | what it changed | verdict |
|---|---|---|---|---|---|---|---|---|
| C1 | 10-15 | 6 singlet-targeted reference runs (D_res > 1e-4, 1e6, R = 3), round-2 psi_0 exported (`reference_runs/`) | inputs for the offline comparison | no | ~0.2 h | references checked (norm, ⟨H⟩, ⟨S²⟩ ≤ 1.3e-15) | inputs; also used by row 9 | informative |
| C2 | 10-15 | offline comparison of four proposal policies (`offline_comparison/`) | Which labels must admission score to keep every admitted label? | yes: the default proposal policy | ~0.1 h | Heat-bath ε = 1e-4 and noise-screened term masks keep every admitted label. Exact-zero connectivity is noise-dominated. The saving is seconds. | report statement; no default chosen | informative |
| C3 | 10-15 23:14 to 10-16 02:05 | end to end, 81 runs (54 reported) (`end_to_end/`) | Do the two finalists change any admission or energy end to end? | yes, the same | 2.2 h, 2.9 h wall | bit-identical to the baseline in every cell, as offline recall 1 implied | nothing: no default chosen, branch not merged | redundant |

## 2. Patterns

### 2.1 Which kinds of experiment end up redundant or unused

1. **Replicates of contrasts already far outside the noise.** Pilot replicates 2-3 (row 5) and 14o replicates 2-3 (row 10) both
   end with "every replicate-1 conclusion held". The contrasts were ×1.4-16 and the replicate spread 1-15 %, so the outcome was
   known before launch. Phase 1 (rows 17, 19) ran three replicates from the start: two thirds of its 45 call-hours. The only small
   contrasts that replicates could have settled were the allocation folds (×0.97-1.25), and those never fed a decision.
2. **Ignoring a gate.** Phase 0 was a shot-free gate that took about an hour. It said no for uncapped angles at 1.50 and 2.50 Å at
   22:43; the uncapped pipeline launched at 23:25 anyway (row 17, 15 call-hours). The capped gate ran only at 03:31, after the
   pipeline had confirmed the gate.
3. **Rerunning answers known by construction.**
   - Row 27: 36 bit-identical cells that the study file and the owner's handoff predicted. The handoff asked to "compare the
     final energies of the first finished cells", which is one cell.
   - Row 22: a donor variant that the offline count (row 20) had already shown to give the same angles.
   - Row 2: the pilot's "all states" arm reran 18 cells of the important reruns exactly, as a pairing check.
   - Row C3: 54 runs that the offline recall implied.
   - Against these, row 7 settled the same kind of question in 36 seconds on one cell.
4. **Arms that cannot change the reading.**
   - D_2state has been the poor gate since the pilot, yet 14o (row 8) and the end-to-end grid (row 28) ran it again.
   - D_res > 1e-8 had equalled growth exactly at 10o, yet ran at 14o (rows 6 and 8).
   - The uniform baseline was rerun under every rule change (row 26).
   - The fixed-set control (row 29, 9.9 call-hours, the grid's most expensive arm) re-measured the 14o finding that admission
     never beats the fixed set per shot.
   - Fe2S2 (10e,10o) puts every arm below chemical accuracy from 1e5 shots on (row 25), so it cannot rank anything.
5. **A standing control nobody reads.** `uniform_sectors` doubled the per-arm cost of every study after the pilot: 8.7 / 20.8 /
   4.6 / 2.9 call-hours in the 14o admission, psi_0 Phase 1, spin-targeted and end-to-end studies, 32-46 % of the 14o studies. Its
   reading has moved only with the budget since 2026-10-14 (exact PT ×1.1-1.25 at 1e5-1e6 at 14o), and the pilot's § 7.2
   question ("is that worth a design change?") is still open.
6. **Two changes in one comparison.** Phase 1 capped (row 19) changed the cap and the reference together and was quoted as
   ×0.51 / 0.43 / 0.65. The control that separated them (row 21, cap-all) came a day later. It gave the cap most of the
   pre-rotation gain at 1.10 and 1.50 Å, and about half of the post-rotation gain.
7. **Diagnosis runs kept as study experiments.** These are the timing call (row 6: a full 3-budget, R = 3 and 9 sweep, kept as a
   study entry, then dropped from the report), the smoke runs (row 1), and the Fe2S2 smoke cell of the end-to-end grid. One cell
   at 1e6 would have given the timing.
8. **Results nobody reads before the next launch.**
   - The end-to-end runs (rows 25-30) got their reports only after the sweep ended; nothing is decided from them yet.
   - Five reports end "awaiting the owner".
   - The R = 9 question (README #1) has been measured four times (rows 2, 6, 14, 15) without a decision.
   - The allocation scorers (row 13) were committed but never made a default.

### 2.2 Hours by verdict (merged branches)

| verdict | rows | compute | share |
|---|---|---|---|
| decisive | 2, 7, 8, 12, 16, 20, 21, 24 | 18.8 call-h of sweeps + ~12 h of pair selection (row 16, one-off, reused) + offline analyses | 22 % |
| informative | 3, 4, 6, 9, 11, 13, 14, 15, 18, 19, 23 | 56.7 h (rows 11 and 19: 36 h, the 1e8 runs and the superseded capped Phase 1) | 41 % |
| redundant | 5, 10, 17, 22, 26, 27, 28, 29, 30 | 49.0 h | 36 % |
| unused | 1, 25 | 0.8 h | < 1 % |
| total | 30 rows | ~137 h | |

Of the 56.7 informative hours, 25 are the capped Phase 1 (row 19), superseded within a day. Counting it with the redundant and
unused rows, more than half of the eight days' compute (75 of 137 h) either re-measured a known answer or was superseded within a
day. The decisive work was 22 % of the hours, and 12 of those were the one-off pair selections.

## 3. Rules for future experiments

These complement the owner's existing rules (memory folder: concurrency and memory probes, the ~2 h exploratory budget, fresh
sweep roots, worktrees). None of those says what a run must be for.

1. **Write the decision first.** The study header names the decision the result can change and the outcome that would change it
   (e.g. "if D_res > 1e-6 is within ×1.1 of growth at ≤ ×0.8 the dimension, it becomes the headline"). A study with no decision
   gets one cell or an offline analysis. The next study waits until that decision is taken, or deferred in writing.
2. **A gate is binding.** When a shot-free or one-cell check says no, the sweep does not launch. Change the method, rerun the gate,
   and launch only when it passes (row 17).
3. **Known answers are not rerun.** A pairing or bit-identity check is one cell (row 7 took 36 s). An arm that must reproduce
   earlier runs is read from those runs, not rerun (rows 2, 22, 27, C3).
4. **Replicates only for a decision inside the noise.** Run replicate 1. Add replicates 2-3 only when a contrast that decides
   something lies within ×1.2 of 1; contrasts of ×1.4 and more are settled at replicate 1 (rows 5, 10, two thirds of rows 17 and 19).
5. **One change per comparison, controls only where needed.** Each comparison changes one thing, with its control in the same
   launch (row 19's cap-all control came a day late). A standing control such as `uniform_sectors` runs only in studies that change
   the shot allocation itself.

## 4. Data inventory

Every data folder in the main folder and the three worktrees, with its cache folders. Sizes are `du -sh`. APFS clones are counted
in full, so a delete of a clone frees less than shown. This is a proposal: nothing has been moved or deleted.

Labels:
- **KEEP:** the data behind a decision, a headline, a code change or a number a committed document quotes; or anything a kept
  item reads.
- **DELETE:** passes all three tests:
  - `git grep` on `main` finds no committed document, study or script that needs it;
  - nothing kept reads it;
  - it is not the only copy of a result someone acted on.
- **ASK:** anything in between; the cell says what would be lost.

**Before anything is deleted or moved:**
- Nothing is running. The last sweep (row 29) ended 2026-10-21 17:02, and its two reports were compiled by 17:08.
- The worktree `.venv` links chain: `../seniority-sqd-candidate-proposals/.venv` links through `../seniority-sqd-sector-admission/.venv`
  (which links to the main folder's), and the psi0-angles launchers hard-code the sector-admission path. Removing the
  sector-admission worktree breaks both.
- The study TOMLs on `main` name sweep roots and caches (e.g. `experiments/N2_14o_sweep_sector_admission`) that exist only in the
  worktrees. sqdlab on `main` finds none of that data until it is moved.
- Move with `mv` on the same volume: `sqdlab/legacy/windows.py` dates cache entries by their birth time, which `cp` resets.
- Remove a link-only folder with `rm -r <folder>`. Never `rm -rf <link>/` with a trailing slash: that deletes the target's
  contents in the main folder.

### 4.1 Worktree `../seniority-sqd-sector-admission` (branch merged)

| folder | size | from | label | why |
|---|---|---|---|---|
| `experiments/N2_sweep_sector_admission/` (incl. `_superseded_2p50_seed0_first_run_2026-10-14/` 27M and `ucsf_cache/` 32M) | 844M | 10o pilot, rows 2-5 | KEEP | only copy of the pilot (pilot report § 8; study `sweep_root`); the archived {0} runs are quoted in § 3 |
| `experiments/Fe2S2_sweep_sector_admission/` (`ucsf_cache/` 12M) | 310M | 10o pilot, rows 2-5 | KEEP | only copy; pilot report § 5 |
| `experiments/N2_14o_sweep_sector_admission/` without its cache | 0.8G | 14o admission, rows 6, 8, 10, 11 | KEEP | only copy of the 14o report's data. Includes D_res > 1e-8 (107M): out of the figures, but "its data stays on disk" (owner, 2026-10-16). Read by the psi0 study as baselines. |
| `experiments/N2_14o_sweep_sector_admission/ucsf_cache/` | 768M | APFS clone of the main folder's `N2_14o_sweep_window0-13_growth/ucsf_cache` | ASK | byte-identical to the main folder's copy, plus ~0.2 MB of sidecars (`ucsf_diagonal_energies.npy`, `csf_span_weights`). Deleting loses only the sidecars and probably frees ~0 (clone). |
| `experiments/spin_targeted_allocation_scorers_2026-10-16/` (CSVs, scripts, `raw_runs_2026-10-18.tar.xz` 26M, `runs/n2_14o_R9/` 28M) | 53M | allocation scorers, rows 13-15 | KEEP | the committed README cites every file. The main folder has only the README, and `runs/n2_14o_R9/` is not in the tar. |
| `results/n2/sector_admission/`, `results/fe2s2/sector_admission/` | 67M, 31M | pilot reports | KEEP | the pilot report points to them; regenerable, but only copies |
| `results/n2_14o/window0-13_sector_admission/` | 112M | 14o report | KEEP; `cache/fci` (92M): ASK | the report folder is cited. Its FCI cache is byte-identical to the main folder's `results/n2_14o/window0-13_growth/cache/fci`; deleting it forces a recompute on regeneration. |
| `experiments/smoke_sector_admission/`, `results/smoke_sector_admission/` | 13M, 3M | row 1 | DELETE | smoke test; no study declares it (its TOML exists nowhere); nothing reads it; only the inventory handoff names it, as a delete case |
| `experiments/N2_14o_sweep_sector_growth/`, `N2_14o_sweep_window0-13_growth/`, `Fe2S2_sweep_important_reruns/`, `standard_sqd_results/` | 0 B | links to main-folder baselines | DELETE | link-only; the targets in the main folder stay (`rm -r`, see above) |
| 16 `rotated_FCIDUMP_*` (+ `_mo_energy.npy`) at the worktree root | 1.8M | row 14 (Mac R = 9) | DELETE | rotation dumps; the scorer README already calls them safe to delete |
| `fcidump_test.dat`, `__pycache__/`, `.pytest_cache/`, untracked `AGENTS.md` / `CLAUDE.md` | < 5M | tests, copies | DELETE | test artifact, bytecode, byte-identical copies of `main` files |
| `docs/handoff_2026-10-15_n2_14o_sector_admission.md` | 20K | 14o session | KEEP (move) | only copy; `studies/old_adhoc_and_neg/n2_14o_window0-13_sector_admission.toml` cites it. Ignored by policy, so it moves to the main folder's `docs/` untracked. |
| `docs/unsolved/spin_en_scorer_note.pdf` | 270K | 2026-10-18, 7-page LaTeX note | ASK | only copy; not cited by name anywhere. Probably a write-up of the spin-adapted EN scorer (not verified). |

### 4.2 Worktree `../seniority-sqd-psi0-angles` (branch merged)

| folder | size | from | label | why |
|---|---|---|---|---|
| `experiments/N2_14o_sweep_psi0_referenced_angles/..._angleref_previous_round_psi0_capped/` | 584M | row 19 | KEEP | only copy of the psi_0 page § 6 1e8 numbers |
| `.../..._admission_support_residual_norm_1e-6_sectors0/` | 202M | row 18 | KEEP | § 6 seed control; read by `phase1_compare.py` |
| `.../..._angleref_previous_round_psi0/` | 252M | row 17 (uncapped) | ASK | redundant ablation (Phase 0 had shown it), but the study declares it, § 6 quotes it (×0.90-1.69) and `phase1_compare.py` globs only this arm. Losing it loses that bullet's data and the script's default input. |
| `.../logs/` | 92K | Phase 1 launchers, pass-1 TOML | KEEP | provenance, tiny |
| `.../ucsf_cache/csf__*` (3) | 193M | CSF lists | KEEP | the cache of three committed studies (psi_0, spin-targeted, N2 end to end) |
| `.../ucsf_cache/` capped `ucsf__*` (3) + their `pair_selection.pkl` | 575M + 722M | rebuilt 10-21 | KEEP | the only N2 14o en-csf entries current `main.py` can load; the pair selections exist nowhere else (12 h to recompute) |
| `.../ucsf_cache/` pre-cap `ucsf__*` (3) | 575M by `du` | the UCSFs rows 17-23 sampled | ASK | `main.py` and `windows.py` cannot load them; the analysis scripts take the entry path as an argument; byte-identical to the main folder's growth cache, probably a clone (~0 freed). The analysis README names this path. |
| `.../ucsf_cache/psi0_referenced_ucsfs/`: 191 old-format directories and 60 version-2 pickles | 13.26 GiB | rebuild cache of rows 17-22 | DELETE | no current code can read them: the version is in the key and the format changed. Only the folder is named in docs, as the cache location. Their summaries are in the run records (`theta_tiers_rebuilt`, round summaries). The O-29/O-30 decisions rest on the offline replay (row 20), not on these. |
| `.../ucsf_cache/psi0_referenced_ucsfs/`: 45 version-3 pickles | 6.9M | row 27 | KEEP | current format, tiny |
| `experiments/N2_14o_sweep_psi0_angles_spin_targeted/` (4 arms, `logs/`) | 782M | rows 21-22 | KEEP | the psi_0 page § 7 quotes all four arms; the bit-identity reference of row 27; its `logs/memory_footprint.log` also holds the end-to-end memory guard's log |
| `experiments/N2_14o_sweep_end_to_end_2026-10-21/` (without the row-27 arms) | 472M | rows 26, 28-30 | KEEP | only copy; behind the end-to-end report |
| `.../..._residual_norm_1e-6_angleref_{fixed_reference,previous_round_psi0_donors_round_candidates}` | 392M | row 27 | ASK | bit-identical copies of the 10-20 arms (36 of 36 cells); the committed end-to-end study declares them. Losing them loses nothing if the study's report reads the 10-20 arms instead. **Changed 2026-10-22:** they now also hold the only copies of rows 32-33 (residual norm, 1e8), so this ASK no longer holds; see § 4.4. |
| `experiments/Fe2S2_sweep_end_to_end_2026-10-21/` (own `ucsf_cache/` 29M) | 95M | row 25 | KEEP | only copy; behind its report |
| `results/n2_14o/window0-13_psi0_referenced_angles/`, `.../window0-13_psi0_angles_spin_targeted/` | 18M + 15M | psi_0 page reports | KEEP | the psi_0 page cites both |
| `results/n2_14o/window0-13_end_to_end/`, `results/fe2s2/end_to_end/` | 20M + 10M | end-to-end reports, compiled 10-21 16:54-17:08 | KEEP | only copies; no doc cites them yet |
| the three N2 reports' `cache/fci/` | 3 × 92M | FCI vectors | ASK | byte-identical to the main folder's report FCI caches; deleting forces a recompute on regeneration |
| `experiments/end_to_end_analysis_2026-10-21/`, untracked `studies/*_end_to_end.toml`, `AGENTS.md`, `CLAUDE.md` | < 0.1M | copies | DELETE (with the worktree) | byte-identical to the committed `main` files |
| `experiments/N2_14o_sweep_sector_admission` (symlink into the sector-admission worktree) | 0 B | psi0 study baselines | DELETE (with the worktree) | a link; the target is listed in § 4.1 |
| `docs/handoff_2026-10-20_cleanup_refactor_merge.md`, `docs/handoff_2026-10-21_end_to_end_overnight.md` | 20K | sessions of 10-20, 10-21 | KEEP (move) | only copies; the psi_0 page (§ 8.0) cites the first |
| `__pycache__/`, `.pytest_cache/`, `fcidump_test.dat` | ~4M | bytecode, tests | DELETE | regenerable |

### 4.3 Worktree `../seniority-sqd-candidate-proposals` (branch not merged)

| folder | size | from | label | why |
|---|---|---|---|---|
| `experiments/candidate_proposals/reference_runs/` | 4.9M | row C1 | KEEP | the 14o admission report (Limitation 1) and bug ledger O-22 quote numbers from these runs |
| `experiments/candidate_proposals/offline_comparison/`, `end_to_end/` (incl. 16 unreported R = 9 per-round runs, 5.6M), `logs/` | 9.8M, 26M, 12K | rows C2-C3 | ASK | behind the branch's own report, committed on that branch only. KEEP if the branch is kept or merged; otherwise nothing on `main` needs them. |
| `experiments/candidate_proposals/ucsf_cache_n2_10o/`, `ucsf_cache_n2_14o_window0-13/` | 32M, 768M | APFS clones of the sector-admission caches | ASK | byte-identical to the § 4.1 caches; the branch's scripts name these paths. Delete with the branch if it is retired. |
| two modified tracked scripts (`candidate_proposals_figures.py`, `run_candidate_proposals_end_to_end.py`) | small | uncommitted R = 9 extension | ASK | uncommitted code; lost if the worktree is removed |
| `docs/handoff_2026-10-15_candidate_proposals.md` | 18K | the branch's specification | KEEP (move) | only copy; the branch's report cites it |
| `fcidump_test.dat`, `.DS_Store`, `__pycache__/`, untracked `AGENTS.md` / `CLAUDE.md` | small | | DELETE | junk and byte-identical copies |

### 4.4 Main folder `experiments/` (24G; 95,751 ignored files, 85 untracked, 120 tracked; no symlinks)

| folder | size | from | label | why |
|---|---|---|---|---|
| `N2_sweep/` (without the two sub-items below) | 5.0G | legacy N2 10o study, oracle-FCI-angle study | KEEP | `studies/n2.toml` loads it; eight docs, including solved verdicts, cite it; `windows.py` scans its `ucsf_cache`, `ucsf_cache_STALE_pre_selfref_fix` and `ucsf_STALE_pre_too_much_coupling_fix` (46 unloadable v1 entries, still read for provenance) |
| `N2_sweep/HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample-only_STALE_pre_too_much_coupling/` | 355M | runs from before a coupling fix | DELETE | no reference on `main`, no study loads it, superseded by the later ablation runs |
| `N2_sweep/oracle_fci_angles/*ucsf_cache*` (3 caches) | 541M | 2026-09-29 exact-PT FCI-angle study | ASK | 50 of 62 entries are unloadable, and nothing on `main` reads them: the only reader script is in the archive tag. The study's runs and the solved verdict stay; a rerun of that study would rebuild these caches. |
| `Fe2S2_sweep/`, `Fe2S2_sweep_important_reruns/`, `N2_sweep_important_reruns/` | 4.7G, 5.8G, 3.5G | legacy and 10-01 rerun studies | KEEP | current study TOMLs load them; the sector-admission worktree links into two of them; `windows.py` scans their caches |
| `N2_14o_sweep_window0-13_growth/` | 989M | 14o growth study | KEEP | two current studies and a tracked table script read it; the 14o admission and psi_0 caches are clones of its cache |
| `N2_14o_sweep_sector_growth/` UCJ folders (2) | 0.3M | 14o UCJ baselines | KEEP | two current studies read them (the sector-admission worktree links to them) |
| `N2_14o_sweep_sector_growth/` en-csf arms (7) | 322M | 2026-10-06 window 0-9 growth study | ASK | only an `old_adhoc_and_neg` study loads them; behind the 2026-10-06 page's results (also kept in `results/n2_14o/sector_growth`) |
| `N2_14o_sweep/` | 581M | 14o pilot (2026-10-02) | ASK | only `old_adhoc_and_neg` studies load it; its UCSF cache (503M) is unloadable; the pilot handoff is still open |
| `N2_14o_sweep_window2-13_growth/` | 749M | 2026-10-07 window 2-13 growth | ASK | only an `old_adhoc_and_neg` study loads it. The 2026-10-06 page's Part 5 numbers also survive in `results/n2_14o/window2-13_growth/` and the table CSV. It shares two cache entries (~370M) with `N2_14o_sweep/`. |
| `Fe2S2_sweep_pre_phasefix/` | 701M | runs before the scorer phase fix (bug ledger R-26) | ASK | three docs cite it as the regime A/B archive behind a solved verdict; nothing reads it. Deleting it means those A/B numbers can no longer be re-checked. |
| `N2_sweep_exploration_first_round/`, `Fe2S2_sweep_exploration_first_round/` | 214M, 346M | 2026-10-04 round-1 exploration share | KEEP | the data behind the open main-text default (README #1) |
| `FeS2/`, `standard_sqd_results/` | 2.0M, 13M | UCJ-SQD baselines | KEEP | current studies load them (its `PROVENANCE.md`, cited by `studies/fe2s2.toml`, is only in the archive tag) |
| analysis folders of open reports: `exploration_share_analysis_2026-10-04/`, `main_text_default_configuration_2026-10-04/`, `n2_14o_floor_2026-10-05/`, `sector_growth_analysis_2026-10-06/`, `window0-13_growth_analysis_2026-10-08/`, `window2-13_growth_analysis_2026-10-07/`, `orbital_rotation_objective_2026-10-08/`, `fe2s2_22e16o_windows_2026-10-09/`, `n2_14o_natural_orbital_sectors_2026-10-09/`, `seniority_weights_by_frame_2026-10-09/`, `ucj_support_investigation_2026-10-02/` | < 20M together | 2026-10-02 to 10-13 | KEEP | each is cited by an open report, the ledger or the `docs/unsolved` index (several hold their only script copies) |
| small legacy notebook inputs: `Fe2S2_20260711_sen8-10_adaptive_sweep/`, `Fe2S2_compare_all_new_orbital_rotations_run/`, `Fe2S2_post_process_restricted_sen/`, `Fe2S2_sen10_v3/`, `Fe2S2_sen8/`, `Fe2S2_sen_up_to_6/`, `N2_compare_all/`, `N2_compare_all_new_orbenes_and_rotated/`, `standard_sqd_results_rotated/`, `Fe2S2_pair_amplitude_investigation/`, `claivoyance_and_its_approximations/` (zip) | ~60M together | August-September | KEEP | tracked notebooks or scripts read them; most are byte-identical in the archive tag `investigations-2026-09-30` |
| `H2O_compare_all/` | 8.3M | legacy H2O runs | ASK | only an `old_adhoc_and_neg` study and a notebook read it; byte-identical in the archive tag; depends on the open "H2O in or out" (#7) |
| 15 notebook figure folders (`Figures_Fe2S2*`, `Figures_N2_*` except the four below) | ~45M | notebook and plot-script outputs | ASK | regenerable outputs of tracked notebooks or scripts. `Figures_Fe2S2_adaptive_scorer_investigation` holds the only copy of a CSV that an archived handoff, cited by the ledger, relies on. |
| `Figures_Fe2S2_CASSCF_ROHF_orbenes_pp_rot/`, `Figures_N2_1_10_adaptive_scorer_investigation/`, `Figures_N2_qsense_amp_ablation_fixed/`, `Figures_N2_qsense_amp_ablation_fixed_2/` | 7.3M | orphaned or superseded figure outputs | DELETE | no reference, no reader; the notebooks and scripts now write elsewhere (`_fixed_3`, `EN-CSF`) |
| `H2/`, `__pycache__/` | 0.5M | an H2 smoke run's CSV dumps; bytecode | DELETE | no reference, no reader |
| `energy_vs_funded_ucsf_states_by_frame_2026-10-13/` | 0.4M | the owner's 2026-10-13 plot request | ASK | passes the delete test, but it is the plot the owner asked for and its only script copy |
| `old/` | 0 B | empty | ASK (trivial) | `.gitignore` and a tracked notebook name it |
| tracked folders: `Figures/`, `ad_hoc_notebooks/`, `legacy/`, `ref_scripts/`, `psi0_referenced_angles_analysis_2026-10-20/`, `end_to_end_analysis_2026-10-21/`, `spin_targeted_allocation_scorers_2026-10-16/` (README only) | 5M | code and docs | not data | in git |
| `Fe2S2_sweep_end_to_end_2026-10-21/` (moved from the psi0 worktree, § 4.2; 95M on 2026-10-21) | 239M (2026-10-22) | rows 25, 30-31 | KEEP | the current Fe2S2 end-to-end study loads it; only copy of rows 25 and 31 |
| `N2_14o_sweep_end_to_end_2026-10-21/` (moved from the psi0 worktree, § 4.2; 864M on 2026-10-21) | 1.7G (2026-10-22) | rows 26-30, 32-34 | KEEP | the current N2 end-to-end study loads it; only copy of rows 32-34. The row-27 arms (ASK in § 4.2) now also hold rows 32-33's residual norm and 1e8 cells, so they are no longer duplicates. |
| `end_to_end_extension_2026-10-22/` | < 0.1M | launchers, study copies and the comparison script of rows 31-35 | not data (committed `070adc7b`) | code |
| `N2_sweep_end_to_end_2026-10-22/` (own `ucsf_cache/`) | 315M | row 35 | KEEP | the N2 (10e,10o) end-to-end study loads it; only copy (report `results/n2/end_to_end/`, 43M); launcher in `n2_10o_end_to_end_2026-10-22/` |

Report snapshots taken before the 2026-10-22 reports overwrote them, `results/fe2s2/end_to_end_snapshot_2026-10-21/` (10M) and
`results/n2_14o/window0-13_end_to_end_snapshot_2026-10-21/` (112M): moved to the Trash on 2026-10-23 (owner), with the N2 snapshots of
2026-10-22 and 2026-10-23. Every cell they showed is in the current reports.

Cache entries current `main.py` cannot load in the main folder: 143 (about 2.7 GB):
- 76 entries are `cache_version` 1, in `Fe2S2_sweep` and `N2_sweep` with its two `_STALE_` caches;
- 67 are en-csf entries from before the π/4 cap.

None has a `pair_selection.pkl`, so the rebuild script cannot convert them; a rerun would recompute them. Every one except the
oracle-angle caches sits beside a study cache that `windows.py` scans for provenance, so they stay with their folders. The other 17
pre-cap entries of the handoff's 84 are in the worktrees (§ 4.1-4.3).

### 4.5 Totals by label (`du`; clones counted in full)

| checkout | KEEP | ASK | DELETE |
|---|---|---|---|
| main folder | 20.7G | 2.9G (incl. 0.86G of sub-folders) | 0.36G |
| sector-admission | 2.1G | 0.9G (mostly the 768M cache clone) | 0.02G |
| psi0-angles | 3.6G | 1.5G | 13.0G (the rebuild cache) |
| candidate-proposals | 0.01G | 0.84G (mostly two cache clones) | < 0.01G |
| total | ~26.4G | ~6.1G | ~13.4G |

The strict test frees about 13.4G, nearly all of it the unreadable psi_0 rebuild cache. About 6G more is ASK. That is mostly old
14o studies that only `old_adhoc_and_neg` TOMLs read, the pre-phase-fix archive, the oracle-angle caches, the end-to-end
duplicates and the cache clones. Cache clones free less than `du` shows. The rest of KEEP is the current studies, the legacy studies
that sqdlab still loads, and the only copies of the eight days' reports.

### 4.6 Outside the four folders

The session scratchpad `/private/tmp/claude-501/-Users-rodrigo-Desktop-my-repos-seniority-sqd-sector-admission/73a03edd-647c-4cbe-8ec4-0e460ec107d1/scratchpad/`
(943M) holds the only output files of four decisive or informative rows:
- Phase 0 (row 16): `phase0/psi0_*.json` and `.log`, about 1.5 KB each, with the times that date the gate before the row-17 launch;
- the donor count (row 20): `donor_count/` (16M, the captured round inputs), `r3_replay/`;
- the angle count (row 24): `cap_check/*.log`;
- the final-state comparison (row 23): `fci_vs_final/*.json`.

The blockers audit's output folders there (`o22_out/`, `mw/`) are empty, so row 12 has no stored outputs; only its scripts and
the numbers in the reports remain. The scripts are on `main` (`experiments/psi0_referenced_angles_analysis_2026-10-20/`); these
outputs are not, and macOS clears `/private/tmp` over time. **ASK:** copy the small result files (about 17M with `donor_count/`)
into the main folder, e.g. `experiments/psi0_referenced_angles_analysis_2026-10-20/outputs/` (untracked). The ~760M of
`phase0/pairsel_*.pkl` are earlier copies of the cached pair selections and need not be kept.
