# Unsolved

Everything the project has not solved: open investigations, open handoffs and plans, analyses that are finished but wait on the
owner's decision, and known problems that are postponed. When an item is solved, its page moves to `docs/solved/` with the reason
(see `docs/solved/README.md`). Engineering items without their own page (bug ledger O-4 to O-19) are in
`docs/21_CODE__BUG_LEDGER.md` §1 and are not ranked here.

## Ranked by importance for the manuscript (2026-10-06)

The rank is how much of the paper depends on the item, and whether it blocks other work.

| # | item | why this rank | pages | next step |
|---|---|---|---|---|
| 1 | **Headline configuration: R = 3, or R = 9 with 1/3 of the budget uniform in round 1** | Every main-text figure and table is drawn at this setting. If R = 9 is chosen, no benchmark runs exist at that setting yet, so a rerun is needed, and the round-1 refactor should land first so that the rerun uses the new knob. W = 3, completion between rounds, the MLE scorer and 1e7 shots are untested at R = 9. The R = 9 gain is Fe2S2-only (pooled fold 0.903, p 0.020), and the confirmation reused the replicates that selected it. | [main_text_default_configuration](2026-10-04_main_text_default_configuration.md), [exploration_share](2026-10-04_exploration_share.md) §0, [plan_unify_first_round_share](plan_2026-10-06_unify_first_round_share.md) | owner decides; then implement the plan (status: approved, not implemented); then rerun the benchmark if R = 9 |
| 2 | **Fe2S2 UCJ baseline** | It is the only circuit baseline on Fe2S2, and the current curve (`input` on the CASSCF dump, 3.6 → 0.7 Ha) should not be shown. The four options (§9) tell different stories: the RHF-CCSD UCJ is orthogonal (~1e-7) to the antiferromagnetic ground state. Option C needs new preparation code. Option A needs the RHF-basis split-spin rows re-solved after the Davidson fix (bug ledger R-38). Best-reps selection is 10-20 % optimistic, and the caption must say so. | [ucj_support_and_preparation_report](2026-10-02_ucj_support_and_preparation_report.md) §8-9, [ucj_ansatz_preparation_input_vs_hf](2026-10-01_ucj_ansatz_preparation_input_vs_hf.md) | owner picks A-D |
| 3 | **Statistics behind every p and q value** | All-tied contrasts get p = 1 and stay in the BH family; `win_rate` counts ties as losses; wrong-spin rows enter every statistic (bug ledger O-16). These touch every reported test, though the fixes are small. The report-revisions handoff is implemented but was never closed. | [handoff_2026-10-01_sqdlab_report_revisions](handoff_2026-10-01_sqdlab_report_revisions.md) §6 | decide the tie and wrong-spin policy, fix, regenerate the reports, close the handoff |
| 4 | **Spin (postponed by the owner)** | Not worked on by decision. The manuscript still has to disclose that there is no spin targeting, and how many N2 2.50 Å low-budget runs are wrong-spin (10 of 30 at R = 3, completion off; more at higher R or with completion). The Fe2S2 MP2 S = 5 landing is part of this page (root cause untested; it matters only if Fe2S2 angle sources are compared). | [spin_targeting_and_spin_traps](spin_targeting_and_spin_traps.md) | disclosure text now; fix later |
| 5 | **How `psi_ref` is chosen** | The angle rule is settled (π/4 cap), but the Methods section has to state how the reference is chosen, and today it is set per system by hand (N2 `thetaref0` = HF determinant, Fe2S2 `thetaref10`). §4 lists the options (the strongest lead: a D = 16 DMRG state ranked the CSFs almost like FCI at 2.50 Å); §5 has a shot-free way to compare them, never built. Related caveat: en-csf's discarded rows set the N2 2.50 Å ceiling, and the control was never run (31_RESULTS B14). | [pt_angles_reference_choice](pt_angles_reference_choice.md) §4, §5, §8 | owner revisits; either adopt a rule or state the by-hand choice |
| 6 | **H2O in or out** | The H2O re-runs were declared and never launched, so `tab:h2o-sen4` has no replacement (`docs/manuscript_outdated_items.md`). This is a scope decision; launching is cheap if wanted. | (no page) | owner decides |
| 7 | **An approximate scorer that beats uniform (Good-UCB)** | It would strengthen the adaptive story on Fe2S2, where MLE and Good-Turing lose to uniform. It does not block the paper: hardware feasibility is covered by exact PT without amplitude access (owner, 2026-10-06). | [en_bandit_goodturing_ucb](2026-10-06_en_bandit_goodturing_ucb.md) | starts after the round-1 plan; pre-registered |
| 8 | **Everything at 14 orbitals** | Matters only if 14o goes into the paper; nothing there is final. The 35-40 mHa plateau is the CSF window's confinement (one replicate, one geometry for the sampled rows). Sector growth is inconclusive (scorer confound; floor-dominated testbed; the 10o study was deleted by the owner). Larger windows run into the shots-per-state problem (Part 3, nothing implemented). The 1.10 and 2.50 Å pilots, UCJ at 14o and the 2-13 seniority-4 gap were never done. Window 2-13 growth (Part 5, run 2026-10-07: R = 3, no growth against growth, one replicate): the same energy (c / a 0.96 to 1.00 in 8 of 9 cells; the ninth is a rotation outlier) in a 2 to 7 times smaller diagonalized space, but still floor-dominated (0.7 to 3 mHa above the 35-47 mHa window floor at 1e7), so no energy gain can show. **Pending, not run:** the four-arm R = 9 design (even split 1/9 against 0.3333 in round 1, with and without growth), kept as comments in `studies/n2_14o_window2-13_growth.toml`. | [n2_14o_window_floor_and_sector_growth](2026-10-06_n2_14o_window_floor_and_sector_growth.md), [handoff_n2_14o_pilot](handoff_2026-10-02_n2_14o_pilot.md); stubs [2026-10-05_n2_14o_floor](2026-10-05_n2_14o_floor.md), [2026-10-06_sector_growth](2026-10-06_sector_growth.md) | owner decides whether 14o is in scope |

## All pages here, by type

| page | type | status |
|---|---|---|
| [2026-10-04_main_text_default_configuration](2026-10-04_main_text_default_configuration.md) | investigation | awaiting decision (#1) |
| [2026-10-04_exploration_share](2026-10-04_exploration_share.md) | investigation (handoff merged in) | awaiting decision (#1) |
| [plan_2026-10-06_unify_first_round_share](plan_2026-10-06_unify_first_round_share.md) | plan | implemented 2026-10-07 (revision 8), branch `sector-growth` (#1) |
| [2026-10-02_ucj_support_and_preparation_report](2026-10-02_ucj_support_and_preparation_report.md) | investigation | awaiting decision (#2); its code defects are fixed (R-38, R-39) |
| [2026-10-01_ucj_ansatz_preparation_input_vs_hf](2026-10-01_ucj_ansatz_preparation_input_vs_hf.md) | investigation | awaiting decision (#2) |
| [handoff_2026-10-01_sqdlab_report_revisions](handoff_2026-10-01_sqdlab_report_revisions.md) | handoff | open (#3) |
| [spin_targeting_and_spin_traps](spin_targeting_and_spin_traps.md) | problem note | postponed (#4) |
| [pt_angles_reference_choice](pt_angles_reference_choice.md) | investigation / note | open (#5) |
| [2026-10-06_en_bandit_goodturing_ucb](2026-10-06_en_bandit_goodturing_ucb.md) | investigation | pre-registered, not started (#7) |
| [2026-10-06_n2_14o_window_floor_and_sector_growth](2026-10-06_n2_14o_window_floor_and_sector_growth.md) | investigation | open (#8) |
| [handoff_2026-10-02_n2_14o_pilot](handoff_2026-10-02_n2_14o_pilot.md) | handoff | open (#8) |
| [2026-10-05_n2_14o_floor](2026-10-05_n2_14o_floor.md), [2026-10-06_sector_growth](2026-10-06_sector_growth.md) | stubs | point to the 14o page |
