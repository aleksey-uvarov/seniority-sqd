# Solved and superseded

Investigations and handoffs whose question is answered and that leave nothing pending (strict rule of 2026-10-06: results that are
mixed, or wait on a decision or on more work, are not solved; those pages are in `docs/unsolved/`). Each entry says why it counts as
solved and where the evidence is. Anything a page raised that is still open has moved to its own place, named in the entry.

Code, notes and figures of the investigations closed by 2026-09-30 are not on `main`; they live on the branch
`archive/investigations-2026-09-30` (tag `investigations-2026-09-30`):

    git fetch origin archive/investigations-2026-09-30 --tags
    git worktree add ../seniority-sqd-archive investigations-2026-09-30

Raw run output (sweep JSONL/CSV, sampled determinants, UCSF caches) is in neither branch. Each page lists the files its numbers come
from, with their sha256 where available. A script graduates to `main` only when a number or figure in the paper depends on it, and
then as a `studies/*.toml` recipe plus tests.

## Solved investigations

| page | question | why it counts as solved | split off (still open elsewhere) |
|---|---|---|---|
| [2026-09-15_adaptive_scorer_gauge_and_approximate_scorers](2026-09-15_adaptive_scorer_gauge_and_approximate_scorers.md) | why the oracle-free scorers lose to uniform sampling, when a noisy estimator should only degrade toward it | The cause was found and fixed: a ±1 sign per determinant between the pyci and Helm conventions (max\|Hc − E0c\| = 0.159 Ha at any tolerance), fixed in `802f1d7a` with a regression test (`test_suite/test_scorer_gauge.py`); bug ledger R-2. The remaining loss after the fix has a measured mechanism (zero is absorbing; block leave-out signal ~1e-13 Ha), page "Findings" 2-4. | Whether any approximate scorer can beat uniform: `docs/unsolved/2026-10-06_en_bandit_goodturing_ucb.md` |
| [2026-09-23_en_csf_reference_state_and_donor_coverage](2026-09-23_en_csf_reference_state_and_donor_coverage.md) | why en-csf left so many zero angles; how good `psi_ref` is | Both parts answered. Zeros: psi_ref's own angles never reached the donor pool, 3055 → 285 discarded rows after the fix (`09266bee`; ledger R-5 to R-8). Reference: overlaps 0.9677 / 0.8921 / 0.0017 at 1.10 / 1.50 / 2.50 Å, so the reference is the problem at 2.50 Å (page "Findings"). | A general rule for choosing `psi_ref`: `docs/unsolved/pt_angles_reference_choice.md` |
| [2026-09-24_n2_stretched_wrong_spin_and_mp2](2026-09-24_n2_stretched_wrong_spin_and_mp2.md) | why every 2.50 Å en-csf energy is the wrong spin; why MP2 worked | The mechanism was measured (psi_ref's own π→π* angles ~1.37 rad drain the RHF determinant to p ~ 2e-10; page "Findings" 2) and fixed by the π/4 self-row cap (`d599f783`; ledger R-36), which reaches the singlet in 5 of 5 seeds from 1e5 shots (`2026-09-29_oracle_fci_angles…`, arm F). MP2 working "by luck of the orbitals" is shown on the stable frame (Findings 3). | Spin targeting in the solver: `docs/unsolved/spin_targeting_and_spin_traps.md` |
| [2026-09-29_oracle_fci_angles_saddle_vs_stable_frames](2026-09-29_oracle_fci_angles_saddle_vs_stable_frames.md) | do exact-FCI angles beat perturbative ones | Answered by the declared arms A-F, 5 seeds, 1e4-1e7 shots: not at 1.10 Å (A 0.80 ± 0.21 vs oracle B 1.56 ± 0.39 mHa); at 2.50 Å the self-row cap, not the angle source, decides (page "Result"). Decision taken and applied: the cap went to `main`. | none |
| [2026-09-29_psi_ref_self_row_rule_study](2026-09-29_psi_ref_self_row_rule_study.md) | is there a better rule than the π/4 cap for psi_ref's own angles | A pre-registered decision rule (`study_amplitudes/selfref_rule_decision.py`) was applied; no rule passes it (page "Result" table). The owner confirmed on 2026-10-06 that the angle question is settled on the cap ("we settled on using angle truncation"). | none |
| [2026-09-30_paired_allocation_mp2_vs_en_csf_vs_uniform](2026-09-30_paired_allocation_mp2_vs_en_csf_vs_uniform.md) | en-csf (capped) vs MP2 vs uniform angles, seed-paired | The paired measurement is complete (5 seeds, both allocations, page "Result"), and its consequence was carried out: both angle sources were kept in the re-runs with per-state seeding, which ran 2026-10-01 to 03. Caveat recorded: the 2.50 Å verdict reflects en-csf's discarded rows (31_RESULTS B14). | none |
| [2026-10-01_fseventsd_memory_and_sweep_pressure](2026-10-01_fseventsd_memory_and_sweep_pressure.md) | why the machine ran out of memory during the re-runs | The owner resolved it on the machine (stated 2026-10-06). The page showed the sweep was not the cause (no sweep process jettisoned, every call exit 0; page "Result"). The cause of the `fseventsd` growth was not identified, and it is not a repository problem. | none |
| [PT_angle_investigation.tex](PT_angle_investigation.tex) with [its review](PT_angle_investigation_review/CONSOLIDATED_REVIEW.md) | can better PT coefficients improve the QSENSE angles | Solved as far as the angle rule goes: its substance is the four angle pages above, and the owner settled on the π/4 cap (2026-10-06). The review's findings are recorded where they act: the discarded-rows ceiling (31_RESULTS B14), the reverse-move sign bug (bug ledger R-40, fixed 2026-10-06), the structural spin zero (spin page). **The report text is unrevised and still makes claims the review overturned (TL;DR, Remark 1, "discarded = selection rule"); do not quote it as is.** | reference choice (as above) |

## Superseded

| page | question | why it counts as superseded |
|---|---|---|
| [2026-09-27_n2_en_bandit_goodturing_and_qsense_amp_ablations](2026-09-27_n2_en_bandit_goodturing_and_qsense_amp_ablations.md) | Good-Turing scorer, unfunded-round skipping, amplitude access (N2 sweeps) | Its runs predate the UCSF-order fix and the self-row cap. The 2026-10-01 re-runs redo exactly these comparisons with every fix (`studies/{n2,fe2s2}_important_reruns.toml`); the amplitude-access result reproduces there (31_RESULTS A10). Skip-unfunded was never concluded and was not carried into the re-runs. |
| [2026-10-15_candidate_proposals_offline](2026-10-15_candidate_proposals_offline.md) | which labels admission should score: four generators (all determinant-connected, heat-bath screened, Hamiltonian-term masks, bounded draws) against scoring every connected label of the pool | On 2026-11-17 the owner chose the enumeration of the single and double excitations of the sampled determinants (H ψ₀ grouped by label; `docs/unsolved/2026-11-16_final_policy_convergence.md`, section P1). The generators only filter a pool built beforehand, which that rule does not need, and no default was chosen from the page. The two finalists changed no result; the bounded draws lose admitted labels (31_RESULTS D11). Branch deleted at the owner's request; code as patch files next to the run data (`experiments/candidate_proposals/`, main folder, not in git). |
| [2026-10-26_ucsf_pair_order_rules_for_on_demand_sectors](2026-10-26_ucsf_pair_order_rules_for_on_demand_sectors.md) | can an order of the pair rotations computed from the label alone replace the pool-wide one (first round: three local rules fail, a pool-based one reproduces the order) | Its results are carried, with the two later rounds, by `docs/unsolved/2026-11-16_order_of_pair_excitations_in_ucsfs.md`; the question itself stays there until the code default is switched (bug ledger O-32). |

## Solved handoffs

| page | task | why it counts as solved | side findings (open elsewhere) |
|---|---|---|---|
| [handoff_2026-10-01_five_replicates_and_csf_completion](handoff_2026-10-01_five_replicates_and_csf_completion.md) | replicates 4-5 for every QSENSE experiment; the CSF-completion experiments | Every listed task is done and checked: all sweeps ran with every call exit 0, every curve and cell has n = 5, the completion ablation has data (section "Outcome (2026-10-02)"). | its "Open items" (Fe2S2 UCJ baseline, H2O re-runs) are in `docs/unsolved/README.md` |
| [handoff_2026-10-03_rounds_check_and_next_sweeps](handoff_2026-10-03_rounds_check_and_next_sweeps.md) | is "more rounds worse" a bug; remove three tables; HCI legend; R = 12, W = 3, Fe2S2 n = 10 sweeps | All four parts done (section "Outcome (2026-10-03/04)"): A, not a bug (shots add up, seeds shared as intended, uniform flat in R, R = 9 on the R = 3 error-against-dimension curve); B and C done; D ran 1000 calls, all exit 0. | `_distribute_uniform` remainder (bug ledger O-15); Fe2S2 MP2 S = 5 (O-3, spin page); which R goes in the headline (`docs/unsolved/README.md`) |
