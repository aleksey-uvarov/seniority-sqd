# Extensions and future plans

Work that is proposed, parked, or decided but never implemented: none of it is an open problem of the method as it stands. A page
here goes back to `docs/unsolved/` when its work starts, and to `docs/solved/` when it is done. Opened 2026-12-13 (owner).

Not here:
- **Engineering nice-to-haves** stay in the bug ledger as "OPEN (engineering, stretch goal)" entries (owner, 2026-10-26): O-34
  (plotting review items), O-38 (dense U in the UCSF emulation), O-47 (SQD baselines in A × B, not U × U), O-50 (one analysis's tables
  without the whole report), O-61 (zero-angle rotations of the energy-loop order), O-62 (unread diagonal energies), O-68 (one core
  per coupling build).
- **Open problems** (results that wait on a decision or on more work) stay in `docs/unsolved/`.

## Pages

| page | kind | status 2026-12-13 |
|---|---|---|
| [2026-10-06_en_bandit_goodturing_ucb](2026-10-06_en_bandit_goodturing_ucb.md) | pre-registered design | not started; the new loop refuses scorers that score a never-sampled state 0 (R-55), so it needs restating for that loop first |
| [2026-10-08_orbital_rotation_objective](2026-10-08_orbital_rotation_objective.md) | finding + proposed comparison | keep-or-drop is the owner's; the four-objective comparison never started; the rotation stays unconverged (O-37) |
| [pending_experiments](pending_experiments.md) | list | entry 2 done, 1 superseded, 3 answered, 5 and 7 in part, the cut-off request open (table at the top of the page) |
| [plan_2026-11-24_stop_on_the_estimated_error_and_second_order_corrected_energy](plan_2026-11-24_stop_on_the_estimated_error_and_second_order_corrected_energy.md) | plan | parked (owner, 2026-11-25): code `e2a081ec` on its branch, arm B replicate 1 run (O-51) |
| [plan_2026-11-23_admission_in_round_one_against_the_reference](plan_2026-11-23_admission_in_round_one_against_the_reference.md) | plan | decided 2026-11-23, never implemented |
| [proposal_2026-11-22_structure_of_experiments](proposal_2026-11-22_structure_of_experiments.md) | proposal | pass 1 applied 2026-11-23; passes 2 and 3 not planned |

## Extensions listed inside other pages

Each page keeps its list; the status below is the latest, with the evidence on the page named.

| page and item | extension | status 2026-12-13 |
|---|---|---|
| [ψ0-referenced angles](../../solved/2026-10-18_psi0_referenced_angles.md) §8.1 | saturated UCSFs at 2.50 Å: a softer cap, no shots on saturated states | in part: π/5 in every study since 2026-11-11 (O-36); a state whose listed determinants are all drawn scores 0 under exact PT and gets no more shots |
| same, §8.2 | converge the rotation at 2.50 Å | open (O-37) |
| same, §8.3 | donor rows at θ = 0: what the borrowed angles carry | open, not run |
| same, §8.4 | more data: 1e8, replicates 2-3, matched dimension | superseded: seeds 2-3 ran 2026-10-24; the later loop's studies are replicated |
| same, §8.5 | default donor source | **done**: admitted-candidate donors, the only option since 2026-11-18 (O-40), kept by the owner for the final runs |
| same, §8.6 | O-30's review items | two items open (O-30) |
| [pair-excitation orders](../2026-11-16_order_of_pair_excitations_in_ucsfs.md) §10.2 | build UCSFs on admission with a cheap order | **done**: `afa5079b` (2026-11-18), Fermi order the default (`eab826b9d`) |
| same, §10.3 | a pCCD order, if a stretched cell has to be closed | open, not started |
| [UCJ support report](../2026-10-02_ucj_support_and_preparation_report.md) §9, option C | UCJ from a broken-symmetry reference (BS-UHF, BS-UCCSD amplitudes) | open, not started (needs a `bs-uhf` CCSD reference and a spin-unbalanced UCJ in `standard_sqd.py`, §9 item 4) |
| [pending_experiments](pending_experiments.md) 5 | a cap off exact π/4 | in part: fixed π/5 chosen 2026-11-11, no random cap; the code default stays π/4 (O-36) |
| same, 7 | sector-selected CI with no sampling | in part: SQuAD's admitted sectors enumerated on [2Fe-2S] and a sector-restricted direct arm (2026-12-03..05); the fully classical loop not run |
