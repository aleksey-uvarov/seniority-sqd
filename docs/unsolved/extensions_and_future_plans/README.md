# Extensions and future plans

Work that is proposed, parked, or decided but never implemented. None of it is an open problem of the method as it stands. A page here goes back to
`docs/unsolved/` when its work starts and to `docs/solved/` when it is done.

Not here: engineering nice-to-haves (ledger entries marked "stretch goal": O-34, O-38, O-47, O-50, O-61, O-62, O-68) and open problems (`docs/unsolved/README.md`).

| page | kind | status 2026-12-16 |
|---|---|---|
| [2Fe-2S] (22e,16o): no page yet; first looks in `docs/investigations/README.md` section 5 | future work (owner, 2026-12-16): a larger cluster where SQuAD should reach chemical accuracy; not in the paper | One replicate, AF seed `aaaaa222222bbbbb`, exact PT, b = 1e5, epsilon_1 = 1e-5, epsilon_2 = 1e-3 Ha: six rounds, 3.78 mHa at 3,142,114 determinants (2026-12-13). HCI reaches 4.41 mHa at 164,339 determinants (spin-contaminated, <S^2> 3.9-5.0). Chemical accuracy needs about 5.8 M determinants at this rate; the admission threshold likely binds. A Trillium sweep of b x epsilon_2 was launched on 2026-12-13 (`903ab2503`, `42fe2cae1`); its outputs are not read into any page. Job 3144429 (three runs, epsilon_2 = 5e-4, 15 h limit) was cut in round 10-11 and saved nothing; since 2026-12-18 a run writes its round files after every round (`rounds_so_far/`, ledger and architecture 3.7). The UCJ preparation for the (22e,16o) baseline pins every thread pool to one thread (ledger O-70, 2026-12-17). Window floors (2026-10-09): only the full window and all seniorities are exact. Evidence in local `experiments/fe2s2_22e16o_*` folders |
| [2026-10-06_en_bandit_goodturing_ucb](2026-10-06_en_bandit_goodturing_ucb.md) | pre-registered design: an approximate scorer that does not go stale | not started. The loop refuses scorers that score a never-sampled state 0 (`SCORERS_BLIND_TO_NEVER_SAMPLED_STATES`), and exact PT without amplitude access allocates the shots, so the design must be restated for the current loop first |
| [2026-10-08_orbital_rotation_objective](2026-10-08_orbital_rotation_objective.md) | finding plus a proposed four-objective comparison on the (10e,10o) testbed | the keep-or-drop decision is the owner's; the comparison never started; the rotation after sampling still stops unconverged after 20 macro iterations (O-37) |
| [plan_2026-11-23_admission_in_round_one_against_the_reference](plan_2026-11-23_admission_in_round_one_against_the_reference.md) | plan | decided 2026-11-23, never implemented: neither `--skip_admission_in_first_round` nor the file token exists; every admission run samples the seed alone in round 1 |
| [plan_2026-11-24_stop_on_the_estimated_error_and_second_order_corrected_energy](plan_2026-11-24_stop_on_the_estimated_error_and_second_order_corrected_energy.md) | plan | parked (owner, 2026-11-25): code `e2a081ec` on branch `estimated-error-stop-and-second-order-energy`, arm B replicate 1 only (O-51) |

Removed on 2026-12-16 (every entry done, superseded or answered; in git at `437cf4b8d`): `pending_experiments.md`, `proposal_2026-11-22_structure_of_experiments.md`.

## Extensions listed inside other pages

| page and item | extension | status |
|---|---|---|
| [psi_0-referenced angles](../../solved/2026-10-18_psi0_referenced_angles.md) section 8.1 | saturated UCSFs at N2 2.50 A: a softer cap, no shots on saturated states | in part: pi/5 in every study (O-36) |
| same, 8.2 | converge the rotation at 2.50 A | open (O-37) |
| same, 8.3 | donor rows at theta = 0: what the borrowed angles carry | open, not run |
| same, 8.6 | review items of O-30 | two items open (O-30) |
| [pair-excitation orders](../../solved/2026-11-16_order_of_pair_excitations_in_ucsfs.md) section 10.3 | a pCCD order, if a stretched cell must be closed | not started; the Fermi order is the default |
| [UCJ report](../../solved/2026-10-02_ucj_support_and_preparation_report.md) section 9, option C | UCJ from a broken-symmetry reference | not started; needs a BS-UHF CCSD reference and a spin-unbalanced UCJ in `standard_sqd.py` |
