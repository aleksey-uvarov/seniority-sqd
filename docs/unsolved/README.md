# Unsolved

What the project has not solved: open problems, and known problems that are postponed. A page is solved only when nothing is pending; then it moves to `docs/solved/`
with the reason (`docs/solved/README.md`). Proposed or parked work is in `extensions_and_future_plans/`. Engineering items without a page are in the ledger
(`docs/21_CODE__BUG_LEDGER.md`, entries marked "stretch goal" or "engineering") and are not ranked here. Past investigations, with their verdicts: `docs/investigations/README.md`.

Rewritten 2026-12-16. The ranking of 2026-10-06 (twelve items led by "R = 3 or R = 9") described the fixed-round design; the loop that decides its own rounds replaced
it, and the items that loop settled moved to `docs/solved/` (the table at the end says where each went).

## Ranked by what the paper still depends on

| # | item | status and evidence | page | next step (owner) |
|---|---|---|---|---|
| 1 | **How `psi_ref` is chosen** | Set by hand per system. Single-determinant references now exist (`--seed_reference_determinant`, `--theta_ref_determinant`; the (10e,10o) [2Fe-2S] fixed-sector and random-CR controls were redone with `aaaaabbbbb` on 2026-12-15: effect modest and mixed). No rule yet; the strongest lead is a D = 16 DMRG state | [pt_angles_reference_choice](pt_angles_reference_choice.md) | adopt a rule or state the by-hand choice; decide whether noise-level couplings may set an angle (O-23) |
| 2 | **Spin under targeting** | Singlet targeting is on in every study. Open: O-22 (exact PT assumes E0 is the bag's lowest root; drops candidates in 99 of 756 b_min runs per threshold of the N2 10o grid, none in b_max, which the reports use) and O-24 (a warm start can stay in the previous spatial symmetry; 0 of 120 targeted solves trapped) | [spin_targeting_and_spin_traps](spin_targeting_and_spin_traps.md) | owner chooses the denominator policy under targeting (O-22) |
| 3 | **Statistics of paired comparisons** | All-tied contrasts get p = 1 and stay in the Benjamini-Hochberg family; `win_rate` counts ties as losses; wrong-spin rows enter every statistic (ledger O-16). The figures of the three reports show the mean with one standard deviation, so the effect on them is limited to the tables that quote p and q values | ledger O-16 (the handoff page was removed; `git show 437cf4b8d:docs/unsolved/handoff_2026-10-01_sqdlab_report_revisions.md` section 6) | decide the tie and wrong-spin policy, fix, regenerate the reports |
| 4 | **UCJ preparation guard** | `sqdlab/prepare_ucj.py` accepts a frozen reference with an inverted occupied-virtual gap or a positive CCSD correlation energy (ledger O-71). Option A (UCJ in the re-optimized RHF basis) is what the studies run. Related, also open: the preparation's SCF and unconverged CCSD depend on the thread count (ledger O-70, 2026-12-17; pinned to one thread in the (22e,16o) preparation) | [UCJ report](../solved/2026-10-02_ucj_support_and_preparation_report.md) section 9 | add the refusal, or drop it (O-71); decide whether to pin the preparation to one thread (O-70) |
| 5 | **H2O in or out** | The H2O re-runs were declared and never launched. The three public reports do not include H2O (`results/h2o/` is old, ignored by Git) | none | owner: out of scope, or launch (cheap) |

Settled on 2026-12-16: the release of `results/`. The three manuscript reports (the `_fixed_conditions_in_caption` folders, without their caches) are public since commit `437cf4b8d`; no Zenodo record (owner: noiseless simulations, so tables and figures suffice).

## Proposed or parked work

[extensions_and_future_plans/README.md](extensions_and_future_plans/README.md): [2Fe-2S] (22e,16o) (future work, owner 2026-12-16), Good-UCB scorer, orbital-rotation objective, admission in round 1, stop on the estimated error.

## Where the items of the 2026-10-06 ranking went

| old # | item | now |
|---|---|---|
| 1 | headline R = 3 or R = 9 | superseded by the loop; plan `docs/solved/plan_2026-11-19_*`, decisions and verdicts in `docs/solved/2026-11-20_*`, `2026-11-22_*` |
| 2 | Fe2S2 UCJ baseline | decided (option A, 2026-10-22); guard pending (#4 above) |
| 3 | statistics | #3 above |
| 4 | spin | #2 above |
| 5 | `psi_ref` | #1 above |
| 6 | orbital rotation before sampling | parked: `extensions_and_future_plans/2026-10-08_orbital_rotation_objective.md` |
| 7 | H2O | #5 above |
| 8 | Good-UCB | parked: `extensions_and_future_plans/2026-10-06_en_bandit_goodturing_ucb.md` |
| 9 | everything at 14 orbitals | N2 (10e,14o) is one of the three studies; the floor is explained (negative results D5); the 2-13 gap and the 1.10/2.50 A pilots were never done and are moot |
| 10 | (22e,16o) | future work: `extensions_and_future_plans/README.md` |
| 11 | HCI comparison, the seniority cap, the pi/4 rule | closed 2026-11-10: `docs/solved/2026-10-30_why_hci_is_smaller*.md`; the cap rule is pi/5 passed explicitly (ledger O-36) |
| 12 | the loop that decides its own rounds and shots | solved; its pages are in `docs/solved/` |
