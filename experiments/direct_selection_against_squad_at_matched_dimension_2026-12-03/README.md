# Direct classical selection against SQuAD at matched dimension (2026-12-03, first look)

Asked by the reviewer (SQuAD_Scientific_Assessment, item 2): from identical CI references, compare direct selection
(keep the determinants with the largest individual EN-PT2 term, as in CIPSI) with SQuAD at matched final determinant
counts after the same spin completion; record the classical work; split SQuAD's drawn determinants by the initial
residual r_a = <a|H|psi_0> (nonzero; zero because H has no connection to the set, because every connected parent has
c_i = 0, or because nonzero terms cancel); energy change of each group alone and together.

## Answer (replicate 1 only, 10 orbitals, SQuAD before orbital rotation)

- **Direct selection reaches lower energies at the same or smaller dimension on all three systems.** Trajectory from
  SQuAD's round-1 set, never larger than SQuAD after any round: N2 1.10 Å 0.0047 vs 0.140 mHa (6,162 vs 6,165 dets),
  N2 2.50 Å 0.011 vs 0.556 mHa (6,789 vs 6,804), [2Fe-2S] 0.046 vs 0.098 mHa (18,688 vs 18,700).
- **One step from SQuAD's own psi_0:** N2 rounds 2-3 direct is 16-33x lower; round 1 2.9x (1.10 Å) and 1.1x (2.50 Å).
  [2Fe-2S] 1.0 / 1.2 / 1.9x in rounds 1-3. The direct step at <= SQuAD's count ends lower in every N2 round (54/54,
  25/25) and in 6 of 12 [2Fe-2S] rounds; the other 6 are rounds 6-10 and 12, where SQuAD adds 6-18 dets and the smallest
  whole configuration in EN-PT2 order has 20, so the <= arm adds nothing.
- **Zero-residual draws are rare and lower the energy only through the nonzero ones.** [2Fe-2S]: none (7,024 of 7,024 drawn
  new dets have r_a != 0). N2: 58 of 1,895 (1.10 Å) and 52 of 3,294 (2.50 Å). Almost all have no H connection to the set
  (54, 52); 4 are cancellations (1.10 Å, round 1); none have only zero-coefficient parents. Alone, after completion, they
  lower the energy by < 1e-9 mHa (first-order zero, as expected). Together with the nonzero group they add 0.011 mHa
  (1.10 Å, round 1) and 0.020 mHa (2.50 Å, round 1), against -39.6 and -150.2 mHa from the nonzero group. Threshold gap: largest |r_a| called zero
  2.3e-17 Ha, smallest nonzero 1.2e-9 Ha, so the split does not depend on the 1e-12 Ha cut.
- **Classical work: SQuAD already computes everything direct selection needs.** SQuAD's admission (Eq. 9) and
  exact-PT allocation (Eq. 12) use r_D on every determinant connected to psi_0
  (`utils_sample_reallocation_optimized.residual_outside_bag`). Direct selection adds a sort of those candidates
  (10k-55k per round here) and needs no angle computation and no sampling. Both arms solve the same singlet problem at
  matched size. Seconds in the tables time this script's full-FCI-matrix implementation, not SQuAD's code.

Verdict rule (written after the first N2 numbers, so not pre-registered): SQuAD's sampling adds value over its own scores if SQuAD's step
ends at or below the direct step at matched count from the same psi_0. It does not in these runs: it ties direct
selection only in [2Fe-2S] round 1 (3.660 vs 3.531 mHa). **Refuting test:** if the
gap came from sampling noise, the other 6 replicates would show SQuAD at or below direct selection in some rounds.
That needs 6 runs per system, about 20 min of wall time.

Caveats: one replicate. 10 orbitals: the manuscript's N2 is (14o,10e), about 4 M dets, too large for this script's
full FCI matrix. No hardware noise or configuration recovery. Direct selection completes whole spatial configurations,
like SQuAD, and uses the same singlet solve (H + 1 Ha S^2). It uses EN-PT2 with the denominator guard H_aa - E_0 > 1e-12 Ha.

## Tables

`logs/tables_rep1.md` (printed by `tables_direct_selection_against_squad.py 1`).

## Design

- References: SQuAD headline replicate k (exact PT, eps1 1e-12 Ha, eps2 1e-3 Ha (D_res 1e-6 Ha^2), b 1e4 N2 / 1e3
  [2Fe-2S]): stored `round_psi0_*.npz` (psi_0 per round on the bag, `first_drawn_round` per determinant).
- For every round r with a next round that adds determinants: SQuAD's addition A = bag[n_r : n_{r+1}]. "Drawn new" =
  members of A with `first_drawn_round == r + 1`; the rest of A came from spin completion.
- Direct step: the candidates outside the set with r_a != 0 and a positive denominator, ranked by r_a^2 / (H_aa - E_0).
  Whole spatial configurations are added in the order of their best-ranked member. Two counts bracket |A|: the largest
  <= |A| and the smallest >= |A|.
- Groups: drawn new with r_a != 0, and with r_a = 0. Each is completed to whole configurations (outside the set), and
  the lowest singlet is solved. Completed groups can overlap in configurations; `after_completion_nonzero_residual`
  in the JSON counts this.
- Trajectory: from SQuAD's round-1 set, direct steps keep the total <= SQuAD's total after the same round.
- Checks: SQuAD's stored round energies are recomputed from the stored vectors (to 1e-7 Ha, assert). My singlet solve of
  SQuAD's next set reproduces its stored next energy to 1.6e-13 Ha (`squad_next_energy` vs `squad_next_energy_stored` in the JSON).

## Files

`run_direct_selection_against_squad.py <system> <replicate>` writes `results/<system>_rep<k>.json` (provenance inside).
It reuses `experiments/hci_selection_score_against_exact_lowering_2026-11-30/selection_scores.py`.
`tables_direct_selection_against_squad.py [k ...]` prints the tables.
Wall time for replicate 1: 79 s (N2 1.10 Å), 89 s (N2 2.50 Å), 219 s ([2Fe-2S]).

## More arms (owner, 2026-12-03 evening): `run_sector_restricted_and_cipsi.py`, `figures_trajectories.py`

- Arm 3, direct EN-PT2 inside SQuAD's active sectors only (uid `ucsf_<rank>` -> open-shell mask via
  `open_shell_sectors.sector_at_rank`; checked that every SQuAD addition lies in its round's active sectors). Final points:
  N2 1.10 Å 0.0050 mHa (6,143 dets), N2 2.50 Å 0.0108 (6,800), [2Fe-2S] 0.0965 (18,700). N2: the same as the unrestricted
  direct arm, so SQuAD's loss is the sampling inside admitted sectors. [2Fe-2S]: the same as SQuAD (0.098), so there
  the admitted sector set is the limit, and the unrestricted direct arm wins by going outside it.
- Arm 4, CIPSI from HF (N2) / AF pair ([2Fe-2S], completed = the 252-det seniority-10 configuration), singlet, x2 per iteration.
- Arm 5, HCI: the grid report's HCI points (`results/<m>/rounds_and_shots_decided_during_the_run_grid/csv/*_hci.csv`;
  plain HCI as in the report, any spin).
- Figure: `figures/trajectories_error_against_dimension_rep1.png`. Wall: 56 s / ~60 s / ~90 s.

## Not-connected share of SQuAD's new determinants (owner, 2026-12-04)

"Not connected" = no H matrix element to any determinant of the previous set (r_a = 0 for that reason). Before
completion = the drawn new determinants; after = SQuAD's whole addition (drawn + completion partners), both against
the previous round's psi_0. 14o N2 1.10 Å rep 1: round 1 7.9 % -> 8.9 %, round 2 5.8 % -> 6.9 %, round 3 0 -> 0.
10o N2 1.10 Å: round 1 14.2 % -> 20.6 %, round 2 0 -> 0.5 %; N2 2.50 Å: 3.1 % -> 4.7 %, 1.1 % -> 3.5 %; [2Fe-2S] 0 in
every round. Cancellations (connected, r_a = 0): 4 drawn at 10o 1.10 Å round 1, 2 completion partners at 14o round 2.
"Same count" in the one-step tables: direct adds whole configurations in EN-PT2 order while its addition stays <=
SQuAD's addition after completion (14o: 11,190 / 146,420 / 17,489 vs 11,194 / 146,433 / 17,546).

## Where SQuAD's connected picks rank (owner, 2026-12-04): `rank_squad_picks_14o.py`, results/n2_14o_1.10_rep1_ranks.json

14o N2 1.10 Å rep 1, from SQuAD's psi_0, rounds 1/2/3. Share of the round's total EN-PT2 captured: SQuAD 99.9 / 89.5 /
22 %, direct at the same count 99.99 / 99.95 / 89 %. Median EN-PT2 rank of SQuAD's drawn connected dets: 4,033 / 85,718 /
79,804; beyond direct's cutoff: 21 / 35 / 80 %. EN-PT2 that SQuAD misses in direct's top set, inside SQuAD's active
sectors: 0.09 / 9.5 / 66 % of the total (of 0.10 / 10.5 / 73 %). Direct with only SQuAD's connected count: 2.75 / 0.021 /
0.046 mHa vs SQuAD 3.00 / 0.365 / 0.285. Ranks are per determinant (cutoff = direct's count, not configuration-completed).

## Reviewer item 3, [2Fe-2S] sector enumeration control (owner, 2026-12-05): `fe2s2_sector_enumeration_control.py`

[2Fe-2S] (10e,10o) rep 1, before rotation. Enumeration = every determinant of every sector SQuAD had active in that
round (all pair arrangements x all spin assignments), lowest singlet. Round 1: SQuAD's set = the whole seniority-10
sector (252), independent of the sample. Round 2 (53 sectors: 28 sen-8, 24 sen-6): SQuAD holds 75 % of the sen-8 and 8 %
of the sen-6 determinants; 3,432 dets 3.66 mHa vs enumeration 7,052 dets 1.33 mHa. Round 3: 11,562 / 0.395 vs 12,472 /
0.322. Sen-8 sectors full by round 4, sen-6 by round 6. Final: SQuAD 18,700 / 0.0983 vs enumeration 18,772 / 0.0965 mHa
(admitted seniorities 10, 8, 6, 4 only). At ~18.7k dets: HCI AF seed (grid report) 0.222 (16,840) / 0.129 (21,273);
CIPSI AF seed 0.125 (13,918) / 0.0127 (27,818); direct EN-PT2 any sector 0.049 (18,386); UCJ-SQD 183 mHa (22,709);
Random-CR 212 mHa (21,151). Results: results/fe2s2_rep1_sector_enumeration.json.

## Resume from each round + not connected before/after sampling (owner, 2026-12-05..07)

`resume_direct_from_each_round_14o.py` (results/n2_14o_1.10_rep1_resume_{any,sectors}.json), 14o N2 1.10 Å rep 1, final
at ~185.9k dets (SQuAD 0.170 mHa). Start = SQuAD's set after round k (dets, error, not-connected dets in it): k=1 162,
100.4 mHa, 0 -> any 0.0087 / sectors 0.0364; k=2 11,356, 3.00, 992 -> 0.0091 / 0.0366; k=3 157,789, 0.365, 11,032 ->
0.0304 / 0.0412; k=4 175,335, 0.285, 11,032 -> 0.0487 / 0.0482; k=5 178,604, 0.246, 11,032 -> 0.0536 / 0.0518.
Ranks, all rounds (`rank_squad_picks_14o.py 1.10 1 99`, results/..._ranks_all_rounds.json): SQuAD's share of the round's
EN-PT2 99.9/89.5/22/14/13/11/6/4 % vs direct 100/99.9/89/75/70/63/60/62 % (additions into rounds 2-9). From round 4 on
SQuAD's drawn connected picks have median |r| 10-20x below direct's, denominators 0.5-1 Ha higher, ~1 more excitation from HF.
`not_connected_before_and_after_sampling_14o.py` (results/..._not_connected.json): of the 992 / 10,040 determinants with
no H element to the set before rounds 2 / 3, none is isolated in the set after the round (all couple to other new dets;
30 / 2 only through other not-connected ones). Their weight in the new psi_0: 1.7e-7 / 1.3e-8.

## [2Fe-2S] seniority profile against HCI (owner, 2026-12-08): `fe2s2_seniority_four_against_hci.py 7e-5 6e-5`

SQuAD rep 1 (18,700 dets, 0.098 mHa): sen 4/6/8 = 3,048 dets in 26 sectors (98 % fill) / 9,240 in 77 (100 %) / 6,160 in
44 (100 %). HCI AF seed, PyCI criterion, eps 6e-5 plain (18,911, 0.177 mHa): 1,959 in 104 (16 %) / 10,605 in 209 (42 %) /
6,095 in 45 (97 %); 948 of its sen-4 dets lie in SQuAD's sectors. HCI with configuration completion + singlet: eps 7e-5
24,668 dets 0.057 mHa; eps 6e-5 27,644 dets 0.040 mHa.
