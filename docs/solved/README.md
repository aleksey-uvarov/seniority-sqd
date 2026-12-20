# Solved and superseded

Pages whose question is answered and that leave nothing pending (strict rule, 2026-10-06: a result that is mixed, or waits on a decision or on more work, is not solved and
lives in `docs/unsolved/`). Each entry says why it counts as solved and where the evidence is. Anything a page raised that is still open sits in its own place, named in the entry.
One line per investigation, including the removed pages, is in `docs/investigations/README.md`.

Trimmed 2026-12-16: journals, handoffs, reviews of reviews, superseded fixed-round studies and implemented plans were removed from the tree. They are in Git at commit `437cf4b8d`
(`git show 437cf4b8d:<old path>`); work removed earlier is on the tag `investigations-2026-09-30` (branch `archive/investigations-2026-09-30`). Raw run output (sweep roots, sampled
determinants, UCSF caches) is in neither. Each kept page names the files its numbers come from.

## Investigations

| page | question | why it counts as solved | split off (still open elsewhere) |
|---|---|---|---|
| [2026-09-15_adaptive_scorer_gauge_and_approximate_scorers](2026-09-15_adaptive_scorer_gauge_and_approximate_scorers.md) | why the scorers without amplitudes lose to uniform sampling | Cause found and fixed: a +-1 sign per determinant between PyCI and Helm conventions, `802f1d7a`, test `test_scorer_gauge.py`; the remaining loss has a measured mechanism (ledger R-2, O-6, O-7) | whether any approximate scorer can beat uniform: `unsolved/extensions_and_future_plans/2026-10-06_en_bandit_goodturing_ucb.md` |
| [2026-09-23_en_csf_reference_state_and_donor_coverage](2026-09-23_en_csf_reference_state_and_donor_coverage.md) | why EN-CSF left zero angles; how good `psi_ref` is | Zeros: the reference's own angles never reached the donor pool (3,055 to 285 discarded rows, `09266bee`); reference overlaps 0.9677 / 0.8921 / 0.0017 at 1.10 / 1.50 / 2.50 A | choosing `psi_ref`: `unsolved/pt_angles_reference_choice.md` |
| [2026-09-24_n2_stretched_wrong_spin_and_mp2](2026-09-24_n2_stretched_wrong_spin_and_mp2.md) | why every 2.50 A EN-CSF energy was the wrong spin | Measured mechanism; fixed by the self-row pi/4 cap (`d599f783`, R-36), singlet in 5 of 5 seeds from 1e5 shots | spin targeting: `unsolved/spin_targeting_and_spin_traps.md` |
| [2026-09-29_oracle_fci_angles_saddle_vs_stable_frames](2026-09-29_oracle_fci_angles_saddle_vs_stable_frames.md) | do exact-FCI angles beat perturbative ones | Arms A-F, 5 seeds: no at 1.10 A; the cap decides at 2.50 A. The cap went to `main` | none |
| [2026-09-29_psi_ref_self_row_rule_study](2026-09-29_psi_ref_self_row_rule_study.md) | a better rule than the pi/4 cap for `psi_ref`'s own angles | The pre-registered decision rule was applied; no rule passes | none |
| [2026-09-30_paired_allocation_mp2_vs_en_csf_vs_uniform](2026-09-30_paired_allocation_mp2_vs_en_csf_vs_uniform.md) | EN-CSF against MP2 against uniform angles | Paired measurement complete (5 seeds); both angle sources kept for the re-runs | none |
| [PT_angle_investigation_review/CONSOLIDATED_REVIEW](PT_angle_investigation_review/CONSOLIDATED_REVIEW.md) | review of the PT-angle report | Its findings act where they belong: the discarded-rows ceiling (negative results B14), the reverse-move sign bug (R-40). The report itself was removed because it still made claims the review overturned | none |
| [2026-10-02_ucj_support_and_preparation_report](2026-10-02_ucj_support_and_preparation_report.md) | is the UCJ-SQD code right; which basis for [2Fe-2S] | Code right; R-38 and R-39 fixed; owner chose option A on 2026-10-22, applied in every [2Fe-2S] study | `prepare_ucj` guard (ledger O-71, unsolved #4); option C (broken-symmetry reference) not started |
| [2026-10-18_psi0_referenced_angles](2026-10-18_psi0_referenced_angles.md) | angles referenced to the previous round's psi_0 under admission | Implemented, tested, merged (`5a9e7f66`, `6492103e`); every study sets `en_csf_angle_reference = previous_round_psi0` with every angle capped | its section 8 extensions: `unsolved/extensions_and_future_plans/README.md` |
| [2026-10-25_lucj_skqd_and_qsense_sample_quality](2026-10-25_lucj_skqd_and_qsense_sample_quality.md) with [figures](figures_2026-10-25_lucj_skqd/FIGURES.md) | UCJ against LUCJ against SKQD as samplers | UCJ is the better sampler; LUCJ and SKQD are not baselines of the three studies | none |
| [2026-10-30_why_hci_is_smaller](2026-10-30_why_hci_is_smaller.md), [..._than_qsense_report](2026-10-30_why_hci_is_smaller_than_qsense_report.md) | why HCI reaches the energy with fewer determinants | Closed 2026-11-10. N2 10o: the global seniority cap set the floor (removing it lowers the error 3.2-6.0x at 1.50 A); the size gap is determinants below the cutoff. [2Fe-2S]: determinants unreachable at the pi/4 cap and sectors not admitted. The second page is the same investigation from a parallel session; the first holds the corrections of 2026-10-31 | none |
| [2026-11-16_order_of_pair_excitations_in_ucsfs](2026-11-16_order_of_pair_excitations_in_ucsfs.md) | the order of a UCSF's pair rotations | Answered: within noise at 1e6-1e7 shots; `fermi_level_distance` is the default (`eab826b9d`). Its section 10 follow-ups (a pCCD order, the CSF-span screen at 14o) were never started and are not problems of the paper | `unsolved/extensions_and_future_plans/README.md` |
| [2026-11-20_decisions_from_the_factorial_grid_of_the_new_loop](2026-11-20_decisions_from_the_factorial_grid_of_the_new_loop.md), [2026-11-22_final_verdicts_of_the_new_loop](2026-11-22_final_verdicts_of_the_new_loop.md), [plan_2026-11-22_rules_for_b_epsilon_1_and_epsilon_2](plan_2026-11-22_rules_for_b_epsilon_1_and_epsilon_2.md) | settings of the loop: shot policy, scorer, b, epsilon_1, epsilon_2 | Decisions taken 2026-11-23 (highest-scored policy, exact PT, sqrt(D_res) admission); the extended grid of 2026-11-25 moved none. The verdict page's header ("reviewed, findings not yet applied") predates the owner's section 0 and the later grids | none; the loop's later settings are those of the three studies |
| [2026-11-23_error_bound_delta_gamma](2026-11-23_error_bound_delta_gamma.md) with [plan](plan_2026-11-23_error_bound_delta_gamma.md), [figures](figures_2026-11-23_error_bound/) | a rule (delta, gamma) to (epsilon_2, b) | Plan declared before the numbers; computed on 12,096 runs; code `sqdlab/error_bound*.py`, test `test_sqdlab_error_bound.py` | none |
| [review_2026-12-04_dense_diagonalizations_over_exponential_spaces](review_2026-12-04_dense_diagonalizations_over_exponential_spaces.md) | dense work over exponential spaces | Fixes made and committed (`ae205a2b5`, 2026-12-10); the appendix line "nothing is applied" predates that commit | O-38, O-61, O-62 (stretch goals), O-57 |

## Specifications that code and studies cite

| page | what it fixes | cited by |
|---|---|---|
| [plan_2026-11-19_rounds_and_shots_per_round_decided_during_the_run](plan_2026-11-19_rounds_and_shots_per_round_decided_during_the_run.md) | the loop: epsilon_1, b, epsilon_2, scorers, file tags | the three studies, `adaptive_round_policies.py`. Implemented (`d7f04a80`, `e762068d`, `30ac05a0`) |
| [plan_2026-11-20_analysis_of_the_factorial_grid_of_the_new_loop](plan_2026-11-20_analysis_of_the_factorial_grid_of_the_new_loop.md) | the declared analysis of the grid | the two grid studies, `test_sqdlab_rounds_decided_during_the_run.py` |

## Removed pages (superseded or implemented)

Kept only as entries of `docs/investigations/README.md`: the fixed-round headline pages (2026-10-04 main-text configuration and exploration share), the 14-orbital floor and sector-growth pages
(2026-10-05, 10-06), sector admission pilot and N2 14o report (2026-10-14/15), candidate proposals (2026-10-15), UCSF pair-order rules for on-demand sectors (2026-10-26), the final-policy
ledger (2026-11-16), the figure decisions (2026-11-23), the UCJ preparation page (2026-10-01), the first n-bandit ablations (2026-09-27), the fseventsd page, four handoffs of 2026-10-01 to 21,
and three implemented plans (2026-10-06, 12-03, 12-10).
