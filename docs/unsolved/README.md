# Unsolved

Everything the project has not solved: open investigations, open handoffs and plans, analyses that are finished but wait on the
owner's decision, and known problems that are postponed. When an item is solved, its page moves to `docs/solved/` with the reason
(see `docs/solved/README.md`). Engineering items without their own page (bug ledger O-4 to O-19) are in
`docs/21_CODE__BUG_LEDGER.md` §1 and are not ranked here.

## Ranked by importance for the manuscript (2026-10-06; #6 added 2026-10-08; #10 added 2026-10-10)

The rank is how much of the paper depends on the item, and whether it blocks other work.

| # | item | why this rank | pages | next step |
|---|---|---|---|---|
| 1 | **Headline configuration: R = 3, or R = 9 with 1/3 of the budget uniform in round 1** | Every main-text figure and table is drawn at this setting. If R = 9 is chosen, no benchmark runs exist at that setting yet, so a rerun is needed, and the round-1 refactor should land first so that the rerun uses the new knob. W = 3, completion between rounds, the MLE scorer and 1e7 shots are untested at R = 9. The R = 9 gain is Fe2S2-only (pooled fold 0.903, p 0.020), and the confirmation reused the replicates that selected it. | [main_text_default_configuration](2026-10-04_main_text_default_configuration.md), [exploration_share](2026-10-04_exploration_share.md) §0, [plan_unify_first_round_share](plan_2026-10-06_unify_first_round_share.md) | owner decides; then implement the plan (status: approved, not implemented); then rerun the benchmark if R = 9 |
| 2 | **Fe2S2 UCJ baseline** | It is the only circuit baseline on Fe2S2, and the current curve (`input` on the CASSCF dump, 3.6 → 0.7 Ha) should not be shown. The four options (§9) tell different stories: the RHF-CCSD UCJ is orthogonal (~1e-7) to the antiferromagnetic ground state. Option C needs new preparation code. Option A needs the RHF-basis split-spin rows re-solved after the Davidson fix (bug ledger R-38). Best-reps selection is 10-20 % optimistic, and the caption must say so. | [ucj_support_and_preparation_report](2026-10-02_ucj_support_and_preparation_report.md) §8-9, [ucj_ansatz_preparation_input_vs_hf](2026-10-01_ucj_ansatz_preparation_input_vs_hf.md) | owner picks A-D |
| 3 | **Statistics behind every p and q value** | All-tied contrasts get p = 1 and stay in the BH family; `win_rate` counts ties as losses; wrong-spin rows enter every statistic (bug ledger O-16). These touch every reported test, though the fixes are small. The report-revisions handoff is implemented but was never closed. | [handoff_2026-10-01_sqdlab_report_revisions](handoff_2026-10-01_sqdlab_report_revisions.md) §6 | decide the tie and wrong-spin policy, fix, regenerate the reports, close the handoff |
| 4 | **Spin (postponed by the owner)** | Not worked on by decision. The manuscript still has to disclose that there is no spin targeting, and how many N2 2.50 Å low-budget runs are wrong-spin (10 of 30 at R = 3, completion off; more at higher R or with completion). The Fe2S2 MP2 S = 5 landing is part of this page (root cause untested; it matters only if Fe2S2 angle sources are compared). | [spin_targeting_and_spin_traps](spin_targeting_and_spin_traps.md) | disclosure text now; fix later |
| 5 | **How `psi_ref` is chosen** | The angle rule is settled (π/4 cap), but the Methods section has to state how the reference is chosen, and today it is set per system by hand (N2 `thetaref0` = HF determinant, Fe2S2 `thetaref10`). §4 lists the options (the strongest lead: a D = 16 DMRG state ranked the CSFs almost like FCI at 2.50 Å); §5 has a shot-free way to compare them, never built. Related caveat: en-csf's discarded rows set the N2 2.50 Å ceiling, and the control was never run (31_RESULTS B14). | [pt_angles_reference_choice](pt_angles_reference_choice.md) §4, §5, §8 | owner revisits; either adopt a rule or state the by-hand choice |
| 6 | **Pre-sampling orbital rotations: the commutator cost does not concentrate seniority** | ... | [orbital_rotation_objective](2026-10-08_orbital_rotation_objective.md) | owner decides keep or drop; if kept, use the 10o exact-FCI testbed to compare four orbital choices: (i) current commutator optimization, (ii) orbital-optimized pCCD, (iii) retained-space leakage `J_leak(U) = ||Q(U) H P(U) |phi_U>||^2`, and (iv) projected variational energy `E_P(U) = lambda_min[P(U) H P(U)]` as the gold-standard objective. Evaluate all resulting frames using the same seniority weights, projected-space floor, and fixed-budget SQD calculation. Data point (2026-10-09), FCI natural orbitals as a frame: Fe2S2 (22e,16o) moves from 87 % at seniority 10 (localized) to 53 % at 4 and 22 % at 0; N2 14o barely changes (seniority-cap floors 2.43 → 1.64, 8.37 → 4.74, 20.6 → 16.1 mHa at cap 4; cap 6 worse at 2.50 Å, 4.25 → 5.78), so natural orbitals are not a seniority objective; implementation plan (2026-10-10: commutator frames stay in `../quasisymmetry`, objectives (ii)-(iv) are written here, rotated FCIDUMPs are the interface): the page's §"Plan for the objective comparison" (`experiments/n2_14o_natural_orbital_sectors_2026-10-09/sectors.csv`, figure `experiments/seniority_weights_by_frame_2026-10-09/seniority_weights_by_frame.png`). |
| 7 | **H2O in or out** | The H2O re-runs were declared and never launched, so `tab:h2o-sen4` has no replacement (`docs/manuscript_outdated_items.md`). This is a scope decision; launching is cheap if wanted. | (no page) | owner decides |
| 8 | **An approximate scorer that beats uniform (Good-UCB)** | It would strengthen the adaptive story on Fe2S2, where MLE and Good-Turing lose to uniform. It does not block the paper: hardware feasibility is covered by exact PT without amplitude access (owner, 2026-10-06). | [en_bandit_goodturing_ucb](2026-10-06_en_bandit_goodturing_ucb.md) | starts after the round-1 plan; pre-registered |
| 9 | **Everything at 14 orbitals** | Matters only if 14o goes into the paper; nothing there is final. The 35-40 mHa plateau is the CSF window's confinement (one replicate, one geometry for the sampled rows). Sector growth is inconclusive (scorer confound; floor-dominated testbed; the 10o study was deleted by the owner). Larger windows run into the shots-per-state problem (Part 3, nothing implemented). The 1.10 and 2.50 Å pilots, UCJ at 14o and the 2-13 seniority-4 gap were never done. Window 2-13 growth (Part 5, run 2026-10-07: R = 3, no growth against growth, one replicate): the same energy (c / a 0.96 to 1.00 in 8 of 9 cells; the ninth is a rotation outlier) in a 2 to 7 times smaller diagonalized space, but still floor-dominated (0.7 to 3 mHa above the 35-47 mHa window floor at 1e7), so no energy gain can show. **Pending, not run:** the four-arm R = 9 design (even split 1/9 against 0.3333 in round 1, with and without growth), kept as comments in `studies/old_adhoc_and_neg/n2_14o_window2-13_growth.toml`. **Window 0-13 with the CSF-span screen (Part 6, run 2026-10-08: epsilon_1 = 1e-12, 1,432-1,620 states, R = 3, one replicate, no growth / growth / non-adaptive uniform):** the window floor is gone (screened floor 0.05-0.23 mHa); exact PT reaches 0.54 / 1.09 / 3.58 mHa at 1e7 (1.10 / 1.50 / 2.50 A), below chemical accuracy at 1.10 and 1.50 A, 9-60 times below windows 0-9 and 2-13. Growth: the same energy at 1e5-1e6 (c / a 0.89-1.00), mixed at 1e7 (1.06 / 1.29 / 1.02), 0.36-0.79 times the dimension, lower error at equal dimension. Exact PT beats uniform 3-10 times at 1.10 and 1.50 A, 1.4-2 times at 2.50 A. Warm-ups take 2-2.6 h each (seniority 8). Benchmark: the growth headline is 4.4-34 times below UCJ-SQD at the same budget, but HCI is 8-19 times better at the same dimension. Committed (`cfc93f0a` onward, merged into `main` 2026-10-08); whether the 1e-12 cut is resolved by the eigensolver is bug ledger O-21 (owner testing epsilon_1 and solver tolerances on the cluster). **Extension (2026-10-08/09, submitted to Trillium 2026-10-09, results pending):** three replicates, Good-Turing in the no-growth arm, R = 9 next to R = 3, CSF-span cutoff fixed at 1e-12 (a 1e-10 arm was declared and dropped; 1e-11 would keep 1,237 / 1,364 / 1,465 states with floors 0.09 / 0.54 / 0.81 mHa against 0.045 / 0.047 / 0.23 at 1e-12; capping seniority at 6 instead costs 0.38 / 1.80 / 4.50 mHa at about 950 states, worse than any cutoff at equal size; figure `experiments/seniority_weights_by_frame_2026-10-09/n2_14o_cutoff_floors.png`). Script `experiments/ref_scripts/run_n2_14o_window0-13_growth_trillium.sh` (warm-up job, then no-growth and growth nodes); the slow warm-up is bug ledger O-22. | [n2_14o_window_floor_and_sector_growth](2026-10-06_n2_14o_window_floor_and_sector_growth.md), [handoff_n2_14o_pilot](handoff_2026-10-02_n2_14o_pilot.md); stubs [2026-10-05_n2_14o_floor](2026-10-05_n2_14o_floor.md), [2026-10-06_sector_growth](2026-10-06_sector_growth.md) | owner decides whether 14o is in scope |
| 10 | **Fe2S2 (22e,16o): only the full window works, and only the CASSCF carve is worth running** | A larger-system benchmark needs a space whose floor is below chemical accuracy. Window floors (2026-10-09, against each carve's own FCI): the 10 / 12 / 14 least-occupied natural orbitals miss by 95-113 / 71-82 / 22-23 mHa, all 16 at seniority <= 8 by 7-9 mHa, the localized Fe 3d window by 470 mHa; only all 16 orbitals and all seniorities (30,827 states) are exact. The singlet CASSCF(22,16) carve (converged, `hamiltonians/Fe2S2/FFP/fe2s2_22e16o_casscf_FCIDUMP_20261009`, not committed) is 9.9 mHa above the (30e,20o) DMRG, against 141.5 for the CASCI carve and 88.4 for the (10e,10o) CASSCF used so far. Running it needs the UCSF warm-up fixed first (bug ledger O-22). | `experiments/fe2s2_22e16o_windows_2026-10-09/` (`window_floors.csv`), figure `experiments/seniority_weights_by_frame_2026-10-09/fe2s2_window_floors.png`; sketch `studies/fe2s2_22e16o_growth.toml` (on hold, CASCI carve) | owner decides whether Fe2S2 (22e,16o) is in scope; if so: fix O-22, switch the sketch to the CASSCF carve and the full window, then size the shot budget for 30,827 states |

### Implications of the local-seniority-sector study (2026-10-13, merged `8bb652e1`)

Exact-state analysis in the two seniority notebooks (`hamiltonians/Fe2S2/FFP/gs_seniority_fe2s2.ipynb`,
`hamiltonians/N2_at_different_stretch_distances/14o/gs_seniority_14o.ipynb`, section "Local seniority sectors"; numbers in the
`local_seniority_sectors_summary.csv` next to each). A UCSF sector is a joint eigenspace of all ω_p: the determinants with one set of
singly occupied orbitals, pairs anywhere, any spins; the sampler builds one UCSF state per sector. The fewest sectors to chemical
accuracy is the smallest k for which the lowest singlet of H projected onto the k sectors heaviest in FCI weight is within 1 kcal/mol
(1.5936 mHa) of FCI; it uses the exact state, so it is a target, not a method.
- **#9 (14o):** 196 / 425 / 553 of 8,100 sectors (1.10 / 1.50 / 2.50 Å; 3.5-8.5 % of the determinants), and no set of fewer than
  47 / 65 / 152 sectors can reach it (gap bound). The 1e-12 CSF-span screen keeps 1,432-1,620 states, 3-7 times more than needed in
  this limit. At 2.50 Å the remaining error is within sectors, not their number: 553 full sectors give 1.59 mHa, while the sectors'
  representative configurations (pairs in the lowest free orbitals) hold only 41 % of Ψ, against 96 / 86 % at 1.10 / 1.50 Å.
- **#10 (Fe2S2 22e,16o):** 12,859 of 30,827 sectors (6.2M of 19.1M determinants; at least 2,635 for any set; gap 40.4 mHa), against
  9.2M determinants for the global sectors {10, 8} at 3.3 mHa and 16.4M for {10, 8, 6}. The representative configurations hold 88 %
  of Ψ (the bare representative CSFs 63 %), so pair rotations are essential. All on the CASCI carve: redo on the CASSCF carve before it
  sizes the budget; a weight-ordered selection would need about 13k of the 30,827 states.
- **#6 (orbital rotations):** the fewest sectors is a cheap 10o metric for any frame. HF → DMRG-rotated: N2 22 → 26, 42 → 88,
  41 → 18 (1.10 / 1.50 / 2.50 Å), Fe2S2 (10e,10o) 30 → 25. In the HF frame the count depends on the arbitrary orientation of
  degenerate π orbitals (up to about 30 %), and the N2 rotations start from another frame (`HF_other_pi_mixing`), so only the 1.50 Å
  doubling is clearly the rotation. Why F allows it: F = 4 Σ_i p_i σ_i² (rotation page, items 7-8).
- **#4 (spin):** all of it is for singlet-constrained solves; the lowest triplet is within chemical accuracy at Fe2S2 (10e,10o)
  (0.98 mHa) and N2 (10e,10o) 2.50 Å (1.56 mHa), so without spin targeting the counts are not sampling requirements.
- **#5 (psi_ref, DMRG prior):** a BD 20 DMRG state has no weight (below 1e-12, often exactly zero) on sectors holding 0.1-3 % of the
  FCI weight at N2 14o and 1 % at (22e,16o); an order by DMRG weight reaches chemical accuracy only in some systems. A DMRG-based
  prior must not drop the sectors it does not support.
- **#8 (Good-UCB):** chemical accuracy needs 30 / 25 of the 512 Fe2S2 (10e,10o) UCSF states (CASSCF / DMRG-rotated): the number of
  arms a scorer has to find.

## All pages here, by type

| page | type | status |
|---|---|---|
| [2026-10-04_main_text_default_configuration](2026-10-04_main_text_default_configuration.md) | investigation | awaiting decision (#1) |
| [2026-10-04_exploration_share](2026-10-04_exploration_share.md) | investigation (handoff merged in) | awaiting decision (#1) |
| [plan_2026-10-06_unify_first_round_share](plan_2026-10-06_unify_first_round_share.md) | plan | implemented 2026-10-07 (revision 8), branch `sector-growth`, merged into `main` 2026-10-08 (#1) |
| [2026-10-02_ucj_support_and_preparation_report](2026-10-02_ucj_support_and_preparation_report.md) | investigation | awaiting decision (#2); its code defects are fixed (R-38, R-39) |
| [2026-10-01_ucj_ansatz_preparation_input_vs_hf](2026-10-01_ucj_ansatz_preparation_input_vs_hf.md) | investigation | awaiting decision (#2) |
| [handoff_2026-10-01_sqdlab_report_revisions](handoff_2026-10-01_sqdlab_report_revisions.md) | handoff | open (#3) |
| [spin_targeting_and_spin_traps](spin_targeting_and_spin_traps.md) | problem note | postponed (#4) |
| [pt_angles_reference_choice](pt_angles_reference_choice.md) | investigation / note | open (#5) |
| [2026-10-06_en_bandit_goodturing_ucb](2026-10-06_en_bandit_goodturing_ucb.md) | investigation | pre-registered, not started (#8) |
| [2026-10-06_n2_14o_window_floor_and_sector_growth](2026-10-06_n2_14o_window_floor_and_sector_growth.md) | investigation | open (#9) |
| [handoff_2026-10-02_n2_14o_pilot](handoff_2026-10-02_n2_14o_pilot.md) | handoff | open (#9) |
| [2026-10-05_n2_14o_floor](2026-10-05_n2_14o_floor.md), [2026-10-06_sector_growth](2026-10-06_sector_growth.md) | stubs | point to the 14o page |
| [2026-10-08_orbital_rotation_objective](2026-10-08_orbital_rotation_objective.md) | investigation | open (#6) |

### Proposed next experiment: compare orbital objectives on the 10e,10o exact-FCI testbed

Generate orbital frames using:

1. **Current commutator objective**
   `F(U) = sum_i ||[H,S_i(U)] |psi_ref>||^2`.

2. **Orbital-optimized pCCD**
   Optimize both the pCCD amplitudes and orbital rotation, minimizing the pCCD energy.
   This is an independent, established seniority-oriented orbital optimization rather than
   a modification of the commutator objective.

3. **Retained-space leakage**
   `J_leak(U) = ||Q(U) H P(U) |phi_U>||^2`,
   where `|phi_U>` is the lowest Ritz state of `P H P`.

4. **Projected variational energy**
   `E_P(U) = lambda_min[P(U) H P(U)]`.
   Treat this as the directly aligned gold-standard objective if affordable.

Include the original HF/current orbital frame as a control.

For every resulting frame, evaluate using the same physical diagnostics:
- FCI seniority distribution and weight above the retained cap;
- projected-space energy floor;
- `J_leak`;
- commutator cost;
- fewest UCSF sectors to chemical accuracy (`local_seniority_sectors` in `hamiltonians/N2_at_different_stretch_distances/14o/exact_state_seniority_analysis.py`);
- fixed-budget QSENSE/SQD error under identical sampling settings.

Do not judge an orbital method by the objective it optimized alone.
