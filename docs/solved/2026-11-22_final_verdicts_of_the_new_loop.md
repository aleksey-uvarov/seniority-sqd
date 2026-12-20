# Final verdicts of the new loop (2026-11-22)

Status: **reviewed, findings not yet applied.** Both reviews landed on 2026-11-23: reviewer 1 (Opus,
[review_2026-11-23_final_verdicts_opus.md](review_2026-11-23_final_verdicts_opus.md), 17 findings, 3 High: R1-1, R1-2, R1-10) and reviewer 2 (Fable, independent
recomputation, [review_2026-11-23_final_verdicts_fable.md](review_2026-11-23_final_verdicts_fable.md)). Neither is applied or answered on this page yet; where a
section is contested it says so. The 10-orbital verdicts were read once on all seeds; the N2 (10e,14o) parts on six seeds (section 5) on
2026-11-23, after the run session's "Outcome" (`experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/n2_14o_more_seeds_2026-11-22/README.md`).
Nothing is set in the code; nothing is committed. **The owner's decision of 2026-11-23 (shot policy and b) is in section 0.**

## 0. The owner's decision (2026-11-23)

**The highest-scored policy: a maximum number of shots per state per round (the highest-scored state gets b, every other state b times its
score ratio), for both systems, with b = 1e3.** The owner's reasons:
- A minimum (the lowest-scored state gets b) needs a score floor, which is arbitrary. Without one, the top states get b · s_max / s_min
  shots and most of them are wasted: on the 10-orbital first runs (A7-A8) the lowest-scored policy without a floor stalls within a few
  rounds while its shots grow by orders of magnitude, and at 14 orbitals its shots reach 1e10 to 1e15 at 3 to 110 mHa
  (`both_policies_energy_by_round_and_states_left_without_shots.png` and `..._14o.png`, same folder as the read-out).
- A maximum leaves low-scored states without shots instead (30 to 48 % of the scored states per round at b = 1e3 on 10-orbital N2, under
  7 % at 1e5; same figure), which a large enough b repairs.

What the evidence adds to the decision:
- **Both reviewers reach the same policy independently**, for both systems: the page's [2Fe-2S] exception (lowest-scored cheaper at 1.6 and
  0.5 mHa, section 6.1) sits on the grid's edge (smallest b, largest ε1); one level past it, run by both reviewers on 7 seeds, the
  highest-scored policy wins at 1.6 mHa and ties or wins at 0.5 mHa (R1-1; review 2, test F). Section 6.1's [2Fe-2S] rows are superseded
  by this.
- **b = 1e3 is enough at 10 orbitals for 1.6 mHa at N2 1.10 and 1.50 Å** (section 6.1; both reviews); a smaller δ needs a larger b (1e4
  for 0.5, 1e5 for 0.16 mHa there), and reaching 1.6 mHa in all 7 seeds at every system needs b ≥ 1e4 (review 2). **At 14 orbitals b = 1e3
  is not enough:** 1.87, 2.49 and 4.49 mHa at 1.10, 1.50 and 2.50 Å (one seed); b = 1e4 reaches 1.6 mHa at 1.10 and 1.50 Å in 6 of 6
  seeds, never at 2.50 Å (sections 5.1, 5.4). b grows with the active space.
- **On dimension the policies are not alike:** the configurations that beat the headline at the same dimension are nearly all
  lowest-scored (section 1); by seed, review 2 finds the lowest-scored policy better at 1.10 and 2.50 Å and the highest-scored at 1.50 Å.
**The square of the residual norm goes (owner, 2026-11-23): exact PT allocates, and admission is stated on √D_res in Ha.**
(`dropping_the_square_of_the_residual_norm.py`, same folder as the read-out.)
- **Admission: the same runs.** A threshold on a monotone function admits the same sectors: √D_res > 1e-3 Ha (first-run arm D1) and
  D_res > 1e-6 Ha² (A2) give identical runs in 23 of 23 seed pairs (10-orbital N2 15, [2Fe-2S] 5, 14-orbital 3: error before and after
  rotation, shots, dimension). The grid's ε2 = 1e-6, 1e-7, 1e-8 Ha² read as √ε2 = 1e-3, 3.2e-4, 1e-4 Ha.
- **Allocation: exact PT, never worse.** Over 252 pairs per system (10-orbital grid, highest-scored policy, same seed and knobs), the
  squared residual norm over exact PT is 1.00 to 1.01 in final error, shots and seeds at chemical accuracy, but 1.05 to 1.11 at matched
  dimension and 1.01 to 1.03 at matched shots on N2 (intervals above 1), and 1.00 on [2Fe-2S]; at b = 1e3, 1.10 and 1.22 at matched
  dimension at 1.50 and 1.10 Å. Here the square is not cosmetic: shots follow the scores' values, not their order, so dropping the square
  of the residual norm itself flattens the split (the not-squared norm, D3, spends 3.7 to 4.9 times the shots at 14 orbitals, section 5.2).
  Exact PT is in Ha, so nothing squared remains.
- **The report figures follow (2026-11-24):**
  - The five new-loop reports no longer draw the squared residual norm's runs. Their tables keep them.
  - The configurations figure has no front line.
  - ε2 reads in Ha² with its square root in Ha.
  - The first-run decisions of different runs are bars.
  - Details: `2026-11-23_figure_decisions_and_reports.md` §11.
  - The two figures of this page's folder that pooled all three scorers, `where_configurations_beat_the_headline` and `policy_figure_both_ways`,
    draw exact PT and the residual norm not squared only (owner, 2026-11-24: "filter both, update counts"). The counts section 1 quotes from
    the first are updated there; the tables of section 1 still count every scorer, like the report tables.

- Where the policy's misses come from is contested: R1-3 separates cause 3 (shots) from cause 4 (determinants the states cannot reach)
  and finds the lowest-scored policy's N2 1.50 and 2.50 Å misses are not a shots problem, against section 3.

The owner's question (2026-11-22): "a very coarse metric … after all is said and done". For every configuration of the new loop, per system
and geometry, after rotation:

1. Does it beat HCI at the same dimension? (owner's pick, 2026-11-22: lower error at the same diagonalized dimension; on a monotone HCI curve
   this is the same test as a smaller dimension at the same error.) HF-seeded HCI everywhere; for [2Fe-2S] also AF-seeded HCI.
2. Does it beat the current headline (the stored fixed-N runs, R = 5) at the same shots? At the same dimension? Both?
3. In how many seeds does it reach chemical accuracy (1.6 mHa)? Which never does, and why (read from the records)?

## How a cell reads

- **Ratio.** Each comparison is the run's error after rotation over the reference's error at the run's own dimension (HCI, headline) or own
  total shots (headline), the reference curve interpolated in log-log between its stored points (`with_criteria` in
  `sqdlab/rounds_decided_during_the_run.py`). Below 1: the configuration is better. A run outside the reference's stored range is **not
  scored**: missing, never a win.
- **Per configuration:** the geometric mean over the scored seeds, and k of n = the seeds below 1 of the n seeds run. **Beats** = k = n
  (every seed run is scored and below 1). One-sided: better than the reference is never a miss; the exact sign-test p of k = n is 1 / 2^n.
- **Why geometric means** (owner's question, 2026-11-23). Over the seeds, errors and ratios are closer to log-normal than to normal: each
  grid configuration's 7 seeds standardized and pooled, the N2 error after rotation has skewness 0.47 on x against 0.21 on log x
  (Shapiro-Wilk W 0.962 against 0.984); on [2Fe-2S] the seeds barely differ and the two means agree to 0.1 %. And only the geometric mean of
  a ratio inverts with it (A / B = 1 / (B / A)). Shots and dimension are not skewed that way: this page quotes their medians, the reports
  since 2026-11-23 arithmetic means (owner: a cost adds up). No verdict depends on the choice; every verdict is a count (k of n seeds,
  pairs, values above T). `seed_spread_shape_of_the_grid_quantities.py` (same folder as the read-out).
- **Seeds and smallest p:** grid 7 seeds per configuration (p = 0.0078); 10-orbital first runs 5 seeds (p = 0.031); 14-orbital first runs 1
  seed (a direction, no test) and 6 seeds for the four arms of 2026-11-22 (p = 0.016). Over 432 configurations a k = n count has a floor of
  false positives: if every configuration were exactly as good as the reference, 432 / 128 = 3.4 would beat it by chance.
- **Per system first, pooled after** (pooled = the configurations that beat a reference at every system).

Tables, every arm and every count: `experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/final_verdicts_2026-11-22/readout_final_verdicts.md`,
generated by `readout_final_verdicts.py` beside it from the regenerated reports (2026-11-22); with the 14-orbital arms,
`readout_final_verdicts_with_14o.md` (2026-11-23). The verdict session's other scripts are in the same folder.

## 1. The answer per system

**Factorial grid, 10 orbitals: 432 configurations × 7 seeds per system** (smallest one-sided p 0.0078). A cell "a / b": a = configurations that
beat the reference in all 7 seeds, b = configurations whose geometric mean is below 1; "not scored" = configurations that lie outside the
reference's stored range in every seed.

| system | beat HCI, HF seed, same dimension | beat HCI, AF seed, same dimension | beat the headline, same shots | beat the headline, same dimension | beat the headline in both (k = n) | chemical accuracy in every / some / no seed |
|---|---|---|---|---|---|---|
| N2 1.10 Å | 0 / 0 (6 not scored) | no AF curve | 3 / 42 (97 not scored) | 46 / 94 (103 not scored) | 1 | 265 / 65 / 102 |
| N2 1.50 Å | 0 / 0 | no AF curve | 13 / 46 (102 not scored) | 26 / 75 (92 not scored) | 5 | 150 / 162 / 120 |
| N2 2.50 Å | 0 / 0 | no AF curve | 0 / 0 (75 not scored) | 15 / 45 (169 not scored) | 0 | 261 / 81 / 90 |
| [2Fe-2S] | 276 / 276 (156 not scored) | 255 / 262 (158 not scored) | 157 / 170 (58 not scored) | 18 / 48 (241 not scored) | 0 | 423 / 9 / 0 |

**First runs, 10 orbitals: 19 arms × 5 seeds** (smallest one-sided p 0.031).

| system | beat HCI, HF seed | beat HCI, AF seed | beat the headline, same shots | beat the headline, same dimension | both | chemical accuracy in every / some / no seed |
|---|---|---|---|---|---|---|
| N2 1.10 Å | 0 / 0 | no AF curve | 1 / 9 (2 not scored) | 4 / 10 | 0 | 16 / 1 / 2 |
| N2 1.50 Å | 0 / 0 | no AF curve | 1 / 8 (3 not scored) | 1 / 8 | 1 | 10 / 7 / 2 |
| N2 2.50 Å | 0 / 0 | no AF curve | 0 / 1 (2 not scored) | 0 / 0 (2 not scored) | 0 | 16 / 1 / 2 |
| [2Fe-2S] | 17 / 17 (2 not scored) | 17 / 17 (2 not scored) | 6 / 11 | 1 / 5 (2 not scored) | 0 | 19 / 0 / 0 |

**Verdicts.**
- **Against HCI at the same dimension: never on N2, almost always on [2Fe-2S].** No N2 configuration has a geometric mean below 1: the
  smallest is 5.4 (1.10 Å), 7.3 (1.50 Å) and 7.1 (2.50 Å), the median 75 to 102. On [2Fe-2S] every configuration that HF-seeded HCI scores
  beats it in all 7 seeds (geometric means 0.19 to 0.54). The 156 it does not score are runs at ε2 = 1e-7 and 1e-8 Ha² whose dimension
  passes the HF-seeded curve's largest stored point; at ε2 = 1e-6 all 144 are scored and all beat it. Against AF-seeded HCI, 255 of the 274
  scored beat it in all 7 seeds.
- **Against the headline at the same shots: only at N2 1.10 and 1.50 Å, narrowly, and on [2Fe-2S], widely.** N2: 3 configurations at 1.10 Å
  and 13 at 1.50 Å beat it in all 7 seeds, all under the highest-scored policy at b = 1e3 or 1e5 (geometric means 0.77 to 0.86); none at
  2.50 Å (smallest geometric mean 1.02). [2Fe-2S]: 157 (geometric means down to 0.011, mostly at ε2 = 1e-7 and 1e-8 Ha²; the headline's
  plateau at 0.095 mHa is set by its own ε2 = 1e-6, results of 2026-11-18).
- **Against the headline at the same dimension: often.** 15 to 46 configurations per system beat it in every seed, nearly all under the
  lowest-scored policy, which reaches a given error with fewer determinants and many more shots.
- **Both at once: almost never.** One configuration at N2 1.10 Å and five at 1.50 Å (highest-scored, exact PT, b = 1e3 or 1e5), none at
  2.50 Å or [2Fe-2S]. A configuration that saves shots spends determinants, and the other way round.
- **Where they beat it: a regime or a threshold?** (owner's question, 2026-11-23; `where_configurations_beat_the_headline.py` and its
  figure, same folder as the read-out; since 2026-11-24 exact PT and the residual norm not squared only, the counts of all three scorers in
  brackets). At the same shots on N2, neither: the highest-scored configurations run along the headline over its whole range and dip below
  it at scattered points (1.10 Å: 3 of 186 scored [3 of 282], all near 3.5e6 shots; 1.50 Å: 7 of 201 [13 of 280], near 7e4 and at 3e6 to
  8e6). On [2Fe-2S] 31 to 67 % [31 to 63 %] of the scored configurations per half decade of shots beat it, 117 of 253 [157 of 373], and
  past 3.2e6 shots every one does (15 of 15), because the headline flattens at its own ε2 floor. At the same dimension the beaters sit at
  the small-dimension end of the headline's range (2.8e3 to 1e4 determinants on N2: 27, 17 and 12 [46, 26 and 15]; on [2Fe-2S] only at its
  first point, 18, and 0 of 79 [0 of 124] above 1e4). The first runs' arms are drawn the same way since 2026-11-24
  (`where_first_run_arms_beat_the_headline.png` and `..._14o.png`; tables in the same .md).
- **Chemical accuracy.** Every [2Fe-2S] configuration reaches it in at least one seed (423 in all seven). On N2, 102, 120 and 90
  configurations never reach it in any seed (section 3); 63 configurations never reach it at any of the three geometries.

## 2. Pooled over the systems

| question (grid, 7 seeds each) | configurations |
|---|---|
| beat HCI (HF seed) at every system | 0 (none on N2) |
| beat the headline at the same shots at every system | 0 (none at N2 2.50 Å) |
| beat the headline at the same dimension at every system | 9: one setting, lowest-scored policy, exact PT, b = 1e3, high score floor, at all nine (ε1, ε2) pairs (headline ratio at the same dimension 0.26 to 0.77; at the same shots 2.9 to 5.4, worse) |
| reach chemical accuracy in all 7 seeds at every system | 141 |
| reach chemical accuracy in no seed at all three N2 geometries | 63 |

## 3. Why a configuration misses chemical accuracy

Read from each missing run's records (`why_configurations_miss_chemical_accuracy.py`; grid runs whose error after rotation exceeds
1.6 mHa). The records used: the grid's other runs of the same seed with one setting changed (cause 1: a smaller ε1; cause 2: a smaller ε2;
cause 3: the next larger b); `final_state` (its determinants, spin completion and enrichment included) against the exact ground state, the
weight it misses split by `ucsf_states` into sectors never admitted (cause 2), admitted but never given a shot, and funded (cause 3 or 4);
`round_metrics` (the last round's shots and new determinants); `rotation_info` of the processing record (cause 5).

| system | policy, b | missing runs | error after rotation, gm (mHa) | exact weight missing: never admitted / admitted, never funded / funded (median) | last round: shots / new determinants (median) | a smaller ε1 reaches 1.6 mHa / a smaller ε2 / the next b | cause |
|---|---|---|---|---|---|---|---|
| N2 1.10 Å | highest-scored, b = 100 | 189 | 5.5 | 0 / 0.0001 / 0.0028 | 130 / 4 | 0 % / 0 % / 51 % | 3, shots |
| N2 1.10 Å | highest-scored, b = 1e3 | 93 | 2.1 | 0 / 0 / 0.0008 | 1,338 / 17 | 90 % / 0 % / 100 % | 1, the stop (at ε1 = 1e-4 or 1e-5 Ha), and 3 |
| N2 1.10 Å | lowest-scored, b = 1 | 440 | 3.7 | 0 / 0 / 0.0015 | 876 / 4 | 3 % / 0.5 % / 63 % | 3, the allocation |
| N2 1.10 Å | lowest-scored, b = 10 | 165 | 2.8 | 0 / 0 / 0.0011 | 3,111 / 5 | 9 % / 2 % / 95 % | 3, the allocation |
| N2 1.50 Å | highest-scored, b = 100 | 189 | 5.5 | 0 / 0.0001 / 0.0032 | 225 / 4 | 0 % / 0 % / 76 % | 3, shots |
| N2 1.50 Å | highest-scored, b = 1e3 | 45 | 2.0 | 0 / 0 / 0.0010 | 2,550 / 17 | 100 % / 0 % / 100 % | 1, the stop, and 3 |
| N2 1.50 Å | lowest-scored, b = 1 | 567 | 18.9 | 0 / 0 / 0.0113 | 3,750 / 4 | 0 % / 0 % / 12 % | 3, the allocation |
| N2 1.50 Å | lowest-scored, b = 10 | 498 | 3.9 | 0 / 0 / 0.0015 | 14,004 / 5 | 1 % / 0 % / 67 % | 3, the allocation |
| N2 1.50 Å | lowest-scored, b = 100 | 162 | 2.5 | 0 / 0 / 0.0012 | 111,716 / 7 | 0 % / 0 % / 100 % | 3, the allocation |
| N2 2.50 Å | highest-scored, b = 100 | 45 | 1.7 | 0 / 0 / 0.0009 | 363 / 16 | 100 % / 0 % / 100 % | 1, the stop, and 3 |
| N2 2.50 Å | lowest-scored, b = 1 | 567 | 40.5 | 0 / 0 / 0.247 | 4,985 / 4 | 0 % / 0 % / 71 % | 3, the allocation (a quarter of the exact weight never drawn) |
| N2 2.50 Å | lowest-scored, b = 10 | 162 | 6.3 | 0 / 0 / 0.026 | 7,017 / 6 | 6 % / 0 % / 100 % | 3, the allocation |
| [2Fe-2S] | lowest-scored, b = 1 | 9 | 1.65 | 0.0001 / 0.0042 / 0.0053 | | 0 % / 0 % / 100 % | 3 (half of it in admitted sectors that never got a shot) |

Classes with fewer than 40 missing runs (N2 1.10 Å, lowest-scored b = 100: 9 runs) are in the read-out file.

- **Cause 2, the admission threshold, never.** No class leaves weight in sectors never admitted (median 0; [2Fe-2S] 1e-4), and a smaller ε2
  rescues at most 2 % of the missing seeds. Every sector that carries weight is admitted at ε2 ≤ 1e-6 Ha² on both systems. Not in the
  tail either (`exact_weight_never_admitted_and_stop_reasons.py`, added 2026-11-23): in the worst missing run the weight never admitted is
  2.8e-6 on N2 and 5.5e-4 on [2Fe-2S], against a median of 1.5e-3 to 0.21 missing in funded sectors; no run leaves more than 1e-3 outside.
  And ε2 is not a stop: every N2 run ends on ΔE < ε1, and 509 [2Fe-2S] runs on a round that would fund no state (496 of them
  lowest-scored at the middle or high floor; none misses). An ε1 stop with weight still outside the admitted sectors would be ambiguous (a
  later round re-scores admission against a new ψ0, so more rounds could admit it); with this little weight outside, it does not arise.
- **Cause 3, the shots, everywhere.** The weight that is missing sits in sectors that were funded. The runs end by ΔE < ε1 in a round that
  adds 4 to 17 new determinants, although that round drew from hundreds to a hundred thousand shots: the shots land on determinants already
  drawn. Under the lowest-scored policy a round's shots follow the score ratios (the funded state with the lowest score gets b, the others
  in proportion), so most of them go to states already exhausted; the next larger b rescues 12 to 100 % of the missing seeds. Per state,
  from `round_history` (`shots_of_the_last_round_by_state.py`, added 2026-11-23; classes of 40 or more missing runs, medians): in the last
  round 91 to 99 % of the lowest-scored policy's shots go to states that add no new determinant; the tenth of the states with the most
  shots (65 to 1,400 times the fewest) takes 43 to 69 % of them and adds none, the other states add 0.2 to 14 per 1000 shots.
- **Cause 1, the stop, at the larger b of the highest-scored policy** (b = 1e3 at 1.10 and 1.50 Å, b = 100 at 2.50 Å): these runs end within
  0.5 mHa of the line, and the same run continued to ε1 = 1e-6 Ha reaches it in 90 to 100 % of the seeds.
- **Cause 4, determinants the states cannot reach, cannot be separated from cause 3 with these records**: the states' own amplitudes are
  not stored (only their angles, in the rebuild cache). The coverage test of section 4 (a funded state shows as many distinct determinants as
  the exact ground state restricted to its sector predicts, 0.98 to 1.19 on average) gives no sign of a large set the states cannot reach.
- **Cause 5, the rotation, is unconverged everywhere, not in the misses only.** It stops at its 20 macro-iterations in 97 % of the N2 grid
  runs and 78 % of the [2Fe-2S] runs (`rotation_info.converged`; 275 of 9,072 and 656 of 3,024 converge). In the missing runs it lowers the
  error by 0.03 to 2 mHa (median), except N2 2.50 Å at b = 1 (66 mHa, leaving 40). Whether a converged rotation would lift some misses below
  the line cannot be read from the records.
- **Never reached in any seed** (k = 0 of 7): 102, 120 and 90 N2 configurations (1.10, 1.50, 2.50 Å), no [2Fe-2S] one. By policy and b
  (1.10 / 1.50 / 2.50 Å): lowest-scored b = 1: 54 / 81 / 81; lowest-scored b = 10: 18 / 12 / 3; highest-scored b = 100: 27 / 27 / 6;
  highest-scored b = 1e3: 3 / 0 / 0 (of 81, 81, 27 and 27 configurations per cell). The causes are those of their classes above.

## 4. Rules for b, ε1 and ε2: the fit on the 10-orbital grid (in sample)

Declared before any new 14-orbital seed was read (`docs/unsolved/plan_2026-11-22_rules_for_b_epsilon_1_and_epsilon_2.md`); tested at 14
orbitals in section 5.3. Every table: `rules_for_b_epsilon_1_and_epsilon_2.md` (same folder as the read-out). Shortened 2026-11-23 (owner).

**ε1 (Ha).** L = the lowering of E0 still to come when a run stops (against the same run at ε1 = 1e-6 Ha, before rotation). Rule:
L ≈ κ ε1, so ε1 = δ1 / κ; κ = geometric mean of L / ε1 over both levels, T = 90th percentile of the ratio to κ, at the 14-orbital runs'
setting (highest-scored, b = 1e4, exact PT, ε2 = 1e-6 Ha², 7 seeds).

| system | L / ε1 at ε1 = 1e-4 / 1e-5 Ha (geometric mean) | κ | T |
|---|---|---|---|
| N2 1.10 / 1.50 / 2.50 Å | 2.7 / 8.5; 4.5 / 11.6; 1.9 / 15.6 | 4.8; 7.3; 4.6 | 3.4; 2.4; 4.9 |
| [2Fe-2S] | 0.008 / 0.076 | 0.024 | 6.1 |

- **L is not proportional to ε1** (N2: roughly L ∝ ε1^0.5), so one κ for both levels was expected to fit poorly; replicate 1 at 14
  orbitals (read before the declaration, outside the test) already exceeded T at 1e-5 Ha at all three geometries. N2 with δ1 = 0.16 mHa:
  ε1 = 1e-5 to 3e-5 Ha. [2Fe-2S] stops late enough (L at most 0.08 ε1).
- **κ depends on the setting more than on the system** (over every configuration L / ε1 spans four decades), and a run cannot estimate
  its own L (the estimate from its last three lowerings is 0.008 to 0.05 times the measured L on N2).

**ε2 (Ha²).** E_out = the error before rotation at ε2 minus that at 1e-8 Ha² (each policy's largest b, ε1 = 1e-6 Ha). Rule: E_out ≈ c ε2.
- **N2: no floor in 1e-8 to 1e-6 Ha²** (E_out zero within the seed scatter; the shots set the error); c not identified. Δ = S_out / E_out
  from the few settings with E_out > 0 (5.5, 0.58, 0.25 Ha) is what the 14-orbital test uses.
- **[2Fe-2S]: c ≈ 90 Ha⁻¹** (the headline plateau gives 95): δ2 = 0.16 mHa gives ε2 ≈ 2e-6 Ha²; Δ = 0.6 to 1.8 Ha, about one hartree.

**b (shots).** Coverage model: after S shots a funded state shows k(S) = Σ_i [1 − (1 − p_i)^S] distinct determinants, p_i the exact
ground state restricted to its sector.
- **It describes the sampled states:** seen / k(S) is 0.98 to 1.19 on average, within 1.7× per state. The participation ratio sets the
  shots, not the sector's size (N2's closed-shell sector: 252 determinants, participation ratio 1.1 to 6.3).
- **It does not give b.** A sector needs about 1e3 shots to leave 1 % of its weight unseen on both systems, yet the best b is 100 on N2
  and 1e5 on [2Fe-2S]: the other states get b in proportion to their scores, so b depends on the score spread. Open.

## 5. N2 (10e,14o): out of sample (read 2026-11-23, after the run session's Outcome)

Replicates 2-6 of four arms, all highest-scored, b = 1e4, ε2 = 1e-6 Ha²: A2 (exact PT, ε1 = 1e-5 Ha), D3 (residual norm not squared,
ε1 = 1e-5 Ha), B1 (exact PT, ε1 = 1e-4 Ha), B2 (exact PT, ε1 = 1e-6 Ha); with replicate 1, 6 seeds per arm and geometry, except B2 at
2.50 Å (5: the run session stopped replicate 6 at 02:48, Outcome in `…/n2_14o_more_seeds_2026-11-22/README.md`). The other 15 arms have
replicate 1 only (a direction each, no test). Read once, from the regenerated report, by the criteria declared before: read-outs
`readout_final_verdicts_with_14o.md` and `rules_for_b_epsilon_1_and_epsilon_2_test_14o.md` (same folder as the 10-orbital read-out), the
report's `arm_decision_effects.csv`. Reviewer 1 started before this section was written; reviewer 2 read it.

### 5.1 The four arms on 6 seeds, against the references of section 1

A cell "k of n (gm)": seeds below 1 of the seeds run, geometric mean of the ratio after rotation; beats = k = n (one-sided p 1/2⁶ = 0.016,
1/2⁵ = 0.031 for B2 at 2.50 Å).

| arm | geometry | headline, same shots | headline, same dimension | chemical accuracy (seeds) | error after rotation, gm (mHa) | median shots | median dimension |
|---|---|---|---|---|---|---|---|
| A2 | 1.10 Å | 2 of 6 (1.01) | **6 of 6 (0.86)** | 6 of 6 | 0.95 | 7.5e5 | 5.8e4 |
| A2 | 1.50 Å | 3 of 6 (0.99) | **6 of 6 (0.80)** | 6 of 6 | 1.14 | 2.6e6 | 1.25e5 |
| A2 | 2.50 Å | 4 of 6 (0.97) | **6 of 6 (0.91)** | 0 of 6 | 3.41 | 1.7e6 | 1.68e5 |
| B1 | 1.10 Å | 2 of 6 (1.04) | 2 of 6 (1.04) | 3 of 6 | 1.58 | 2.1e5 | 4.5e4 |
| B1 | 1.50 Å | 0 of 6 (1.05) | 3 of 6 (1.02) | 0 of 6 | 2.16 | 5.1e5 | 9.6e4 |
| B1 | 2.50 Å | 3 of 6 (0.99) | 3 of 6 (1.00) | 0 of 6 | 4.21 | 7.0e5 | 1.53e5 |
| B2 | 1.10 Å | 0 of 6 (1.04) | **6 of 6 (0.76)** | 6 of 6 | 0.68 | 1.9e6 | 6.7e4 |
| B2 | 1.50 Å | 4 of 6 (0.96) | **6 of 6 (0.70)** | 6 of 6 | 0.75 | 6.7e6 | 1.51e5 |
| B2 | 2.50 Å | **5 of 5 (0.92)** | **5 of 5 (0.81)** | 0 of 5 | 2.64 | 4.3e6 | 1.87e5 |
| D3 | 1.10 Å | 0 of 6 (1.36) | 0 of 6 (1.79) | 6 of 6 | 0.68 | 3.5e6 | 1.16e5 |
| D3 | 1.50 Å | 0 of 6, 5 scored (1.26) | not scored | 6 of 6 | 0.86 | 9.2e6 | 2.26e5 |
| D3 | 2.50 Å | 0 of 6, 4 scored (1.23) | not scored | 0 of 6 | 2.91 | 7.4e6 | 2.64e5 |

- **HCI: no verdict.** HF-seeded HCI's stored 14-orbital curve ends at 31,682, 51,378 and 94,983 determinants (1.10, 1.50, 2.50 Å); every
  run of these arms is larger, so none is scored (missing, never a win). The only 14-orbital arms it scores are four lowest-scored ones on
  one seed (A4, A5, B3, B4), 11 to 107 times worse.
- **The headline: beaten at the same dimension, not at the same shots**, as at 10 orbitals (section 1): A2 and B2 beat it at the same
  dimension in every seed at every geometry, D3 never. At the same shots only B2 at 2.50 Å beats it (5 of 5), so B2 at 2.50 Å is the one
  arm that beats it in both at once.
- **Chemical accuracy at 1.10 and 1.50 Å, never at 2.50 Å** on these arms (2.6 to 4.2 mHa). On one seed, C2 (b = 1e5, ε2 = 1e-7 Ha²)
  reaches it at 2.50 Å (1.38 mHa); A3 (b = 1e5, ε2 = 1e-6 Ha²) does not (1.77 mHa). Why: the shots, cause 3 of section 3, as a direction
  (one seed): ten times b lowers the 2.50 Å error 1.9 times (A2 against A3). The test of section 3 (the missing exact weight split by
  never admitted / never funded / funded) needs the 14-orbital exact ground state per sector; not run here (the script reads the grid only;
  adapting it is the work, the compute is minutes).

### 5.2 The allocation scorer: exact PT (A2) against the residual norm not squared (D3), 6 seeds

Paired over the seeds, D3 / A2 (geometric mean, 95 % t-interval, pairs with D3 higher of the pairs scored); the report's
`arm_decision_effects.csv`, decision `allocation_scorer`.

| criterion (D3 / A2) | 1.10 Å | 1.50 Å | 2.50 Å |
|---|---|---|---|
| energy for the shots (ratio to the headline at the same shots) | 1.34 (1.28 to 1.40), 6 of 6 | 1.28 (1.26 to 1.30), 5 of 5 | 1.21 (1.14 to 1.29), 4 of 4 |
| energy for the dimension (ratio to the headline at the same dimension) | 2.07 (1.94 to 2.20), 6 of 6 | no pair scored | no pair scored |
| error after rotation | 0.72 (0.64 to 0.80), 0 of 6 | 0.76 (0.68 to 0.85), 0 of 6 | 0.85 (0.79 to 0.92), 0 of 6 |
| shots used | 4.9 | 3.7 | 4.6 |
| dimension | 2.04 | 1.79 | 1.56 |
| wall time, every state rebuild charged | 1.67 | 1.77 | 1.95 |

- **Verdict by the owner's rule: exact PT at every geometry**, the grid's N2 pick. At 1.10 Å at step 1 (both energy criteria favour it). At
  1.50 and 2.50 Å the same-dimension criterion scores no pair (D3's runs lie outside the headline's stored dimensions), so step 1 has one
  criterion only; it favours exact PT in every scored pair, and were step 1 read as a tie, step 2 would give exact PT too (0.21 to 0.27 of
  the shots, 0.51 to 0.60 of the wall time). D3's lower error is bought with 3.7 to 4.9 times the shots.
- **Why, the shots (shown by a record).** Under the highest-scored policy each funded state gets b · s_i / s_max, so a round's shots are
  b · Σ_i s_i / s_max; the records follow it exactly (median shots per round / (b Σ s_i / s_max) = 1.00). The not-squared norm's scores are
  flatter: Σ_i s_i / s_max per round is 20 to 35 for D3 against 3.4 to 7.0 for A2 (geometric means over rounds, medians over seeds), 4.7 to
  5.9 times as large, which is all of D3's extra shots per round (D3 runs 0.86 of A2's rounds).
- **Why, the energy per shot (a test run).** The extra shots go to the low-scored states, whose determinants are worth less each. Test,
  from the records (`round_metrics`, same seed): D3's error before rotation at A2's final number of determinants, read along D3's own
  rounds; the explanation predicts D3 / A2 above 1, and at or below 1 would refute it. **Supports:** 2.29 (1.94 to 2.55), 2.48 (2.28 to
  2.86), 1.46 (1.31 to 1.82) at 1.10, 1.50, 2.50 Å, D3 higher in 6 of 6 seeds at each. Script and read-out:
  `score_ratio_spread_of_exact_pt_and_the_residual_norm_not_squared.py` (same folder).

### 5.3 The declared tests of the rules (`--test-14o`, criteria unchanged)

| rule | declared failure | result | |
|---|---|---|---|
| ε1: L ≤ T · κ ε1, κ and T from N2 10o at the same setting | more than 6 of 30 values above T | 18 of 30 above T (4 of 15 at ε1 = 1e-4 Ha, all at 1.50 Å; 14 of 15 at 1e-5 Ha) | **fails** |
| ε2: predicted floor S_out / Δ (Δ from N2 10o) at most the error before rotation | in more than 1 of the 15 B2 runs | 0 of 14 (the 15th, 2.50 Å replicate 6, was stopped) | **passes** |
| b: distinct determinants seen / k(S) per funded state (geometric mean) | outside [0.5, 2] at a geometry | 1.07, 1.08, 1.11 (10th-90th pct 0.57 to 1.86); no funded state unseen | **passes** |

- **ε1 fails, as section 4 predicted from replicate 1.** L / (κ ε1) has geometric mean 2.3, 2.7, 3.5 at ε1 = 1e-4 Ha and 5.3, 6.4, 14 at
  1e-5 Ha (1.10, 1.50, 2.50 Å; T = 3.4, 2.4, 4.9). At the same setting a 14-orbital stop leaves 3 to 8 times the lowering per unit ε1 of
  a 10-orbital one (L / ε1, geometric mean: 11, 20, 16 against 2.7, 4.5, 1.9 at 1e-4 Ha; 25, 47, 65 against 8.5, 12, 16 at 1e-5 Ha).
  For the wanted error: at 14 orbitals ε1 = 1e-5 Ha leaves 0.25 to 0.65 mHa still to come before rotation (against the run at 1e-6 Ha),
  ε1 = 1e-4 Ha 1.1 to 2.0 mHa; a κ fitted on 10 orbitals under-states it by those factors.
  - *Why (a record, then a test run).* A 14-orbital run stops with 3 to 5 times as many rounds still to come (median 28 to 67 rounds
    between the stop and the stop at 1e-6 Ha, against 6 to 19 at 10 orbitals), and those rounds lower the energy by about the same
    fraction of ε1 at both sizes. Test (records; `epsilon_1_lowering_per_round_after_the_stop.py`, same folder): the lowering per
    remaining round, L / (ε1 · rounds left);
    the explanation predicts the same value at both sizes, and a value 3 to 8 times larger at 14 orbitals would refute it. At 1.10 and 1.50 Å
    **supports**: 0.25 against 0.26 and 0.29 against 0.26 at 1e-4 Ha; 0.97 against 1.26 and 1.05 against 1.25 at 1e-5 Ha (14 / 10 orbitals).
    At 2.50 Å **partly refutes**: the lowering per remaining round is also about twice as large there (0.39 against 0.18, 2.64 against 1.37),
    so the rounds account for about half the gap. At 1e-5 Ha the rounds after the stop still lower the energy by about ε1 each: the stop
    fires on one small lowering among many of the same size, not at the end of a decaying tail.
  - A rule for ε1 needs the rounds still to come, which a run does not know when it stops (section 4: its run-time estimate is 0.008 to
    0.05 times the lowering still to come on N2 at 10 orbitals).
- **ε2 passes, weakly.** The predicted floors are 4 to 35 % of the error before rotation (3.2e-5 to 6.1e-4 Ha, against 6.1e-4 to 3.2e-3 Ha):
  the N2 error at b = 1e4 is set by the shots, and Δ comes from N2 10o, where the floor was not identified (section 4). The test could
  fail only through a floor above the error; it cannot show that the floor is right. A test that could: add the sectors left out at
  ε2 = 1e-6 Ha² to a B2 run's stored final determinants and re-diagonalize; the error before rotation should fall by about the predicted
  floor (0.03 to 0.6 mHa). Not run: a 14-orbital diagonalization of about 2e5 determinants plus the added sectors, per run; proposed.
- **b: the coverage model carries over to 14 orbitals** (seen / k(S) 1.07 to 1.11, against 0.98 to 1.01 at 10 orbitals). As in section 4,
  it gives the shots each state needs, not b.

### 5.4 The shot policy and b at 14 orbitals (one seed: directions)

Every 6-seed arm is highest-scored; the lowest-scored arms (A4-A8, B3, B4, D4, D5) have one seed each.
- **The policy: the N2 direction of section 6.1.** The cheapest lowest-scored arm at chemical accuracy is A6 (b = 100, score floor
  1e-6 Ha): 1.4e7 shots at 1.10 Å and 2.0e7 at 1.50 Å, against A2's 7.5e5 and 2.6e6 (every seed), 18 and 7.6 times as many. At 2.50 Å no
  lowest-scored arm reaches it. Without a score floor (A7, A8) the shots run to 3e9 to 4e15.
- **b against the wanted error (highest-scored, b = 1e3 / 1e4 / 1e5 = A1 / A2 / A3, ε1 = 1e-5 Ha; A1 and A3 on one seed).** Error after
  rotation 1.87 / 0.95 / 0.38 mHa at 1.10 Å, 2.49 / 1.14 / 0.43 at 1.50 Å, 4.49 / 3.41 / 1.77 at 2.50 Å. Ten times b lowers the error 2.0
  to 2.6 times at 1.10 and 1.50 Å (1.3 to 1.9 at 2.50 Å), less than the 3.2 of 1/√shots. At 1.10 and 1.50 Å each wanted error then needs
  about ten times the 10-orbital b of section 6.1: 1e4 for 1.6 mHa (10 orbitals: 1e3), 1e5 for 0.5 mHa (10 orbitals: 1e4). Found after the fact, one seed at
  b = 1e3 and 1e5; not declared, not tested.

## 6. What the evidence gives each knob, by the owner's rule (energy, then cost, then formalism, then work)

No default is set here; the owner chooses. The grid's picks (page of 2026-11-21, section 2) are read beside this page's verdicts.

| knob | the grid's pick (2026-11-21) | what this page adds |
|---|---|---|
| allocation scorer | exact PT on N2, the residual norm not squared on [2Fe-2S] (highest-scored policy) | **14 orbitals, 6 seeds: exact PT at every geometry** (section 5.2): the residual norm not squared is 1.21 to 1.34 times worse at the same shots and spends 3.7 to 4.9 times the shots (its flatter score ratios fund every state more); out of sample, the grid's N2 pick holds |
| shot policy | highest-scored, except against the high score floor at N2 1.10 Å and [2Fe-2S] (lowest-scored, by cost) | against the references the policies trade shots for determinants: the highest-scored wins at the same shots (all 16 N2 configurations that beat the headline at the same shots), the lowest-scored at the same dimension (all 9 that beat it at every system). **At a wanted error (section 6.1): the highest-scored policy on N2 at every geometry, error and floor (3 to 69 times fewer shots); the lowest-scored on [2Fe-2S] at 1.6 and 0.5 mHa (0.22 to 0.62 of the shots).** Per system; not one policy for both. **Superseded 2026-11-23: the [2Fe-2S] exception is the grid's edge (R1-1, review 2 test F); owner's decision: highest-scored for both (section 0)** |
| b (highest-scored) | 100 on N2, 1e5 on [2Fe-2S] | **b = 100 never reaches chemical accuracy in any seed in 27 of 27 configurations at N2 1.10 and 1.50 Å (6 of 27 at 2.50 Å)**: the pick wins on the ratio to HCI at the same dimension, not on the error itself. Its misses are cause 3 (shots). The coverage model gives shots per state, not b (section 4); it holds at 14 orbitals too (section 5.3). At 14 orbitals a wanted error needs about ten times the 10-orbital b (one seed at b = 1e3 and 1e5, section 5.4). **Owner's decision 2026-11-23: b = 1e3 (section 0; enough at 10 orbitals for 1.6 mHa at 1.10 and 1.50 Å, not at 14 orbitals)** |
| ε1 (Ha) | 1e-6 / 1e-5 / 1e-4 (N2 1.10 / 1.50 / 2.50 Å), 1e-6 [2Fe-2S] | ε1 = δ1 / κ: for a stop costing at most a tenth of chemical accuracy, 1e-5 to 3e-5 Ha on N2 at the 14o setting; [2Fe-2S] leaves at most 0.08 ε1 behind. **The declared rule fails at 14 orbitals** (18 of 30 above T, section 5.3): a stop there leaves 3 to 8 times the lowering per unit ε1, because 3 to 5 times as many rounds follow it; a 10-orbital κ does not carry over |
| ε2 (Ha²) | 1e-6 everywhere | N2: no floor from ε2 in 1e-8 to 1e-6 (never a cause of a miss); [2Fe-2S]: floor ≈ 90 Ha⁻¹ × ε2, so 1e-6 leaves about 0.09 mHa. The 14-orbital test passes, weakly: the predicted floor is below an error the shots set (section 5.3) |

### 6.1 The shot policy at a wanted error (added 2026-11-23)

The owner's aim (2026-11-23, review handoff): choose the shot policy, then relate the knobs to a wanted error δ. The ratios of section 1
compare a configuration with a reference curve; they do not say what a wanted error costs. Here, per system and δ (the error after rotation
at most δ in all 7 seeds), each policy's cheapest grid configuration (`shot_policy_at_a_wanted_error.py` and its read-out, same folder;
medians over the 7 seeds). At a wanted error the energy is equal by construction, so the owner's rule starts at step 2: fewer shots and no
more wall time (every state rebuild charged), a ratio within 0.9 to 1.11 counting as equal; shots and time pointing different ways is a tie,
and step 3 gives a tie to the highest-scored policy, which has no score floor. A cell: pick (step): shots / wall time, lowest-scored over
highest-scored, each policy's cheapest configuration by that measure.

| system | δ (mHa) | against the low floor | against the middle floor | against the high floor |
|---|---|---|---|---|
| N2 1.10 Å | 1.6 | highest-scored (2): 5.3 / 1 | highest-scored (3, tie at 2): 8.2 / 0.86 | highest-scored (3, tie at 2): 3 / 0.71 |
| N2 1.10 Å | 0.5 | highest-scored (2): 4.3 / 1.2 | highest-scored (2): 13 / 0.93 | highest-scored (3, tie at 2): 4.2 / 0.77 |
| N2 1.10 Å | 0.16 | highest-scored (2): 51 / 1.4 | highest-scored (2): 25 / 1.2 | highest-scored, the only one to reach δ |
| N2 1.50 Å | 1.6 | highest-scored (2): 69 / 1.1 | highest-scored (2): 44 / 1.1 | highest-scored (3, tie at 2): 16 / 0.71 |
| N2 1.50 Å | 0.5 | highest-scored (2): 7.9 / 1.1 | highest-scored (2): 5 / 1.1 | highest-scored (3, tie at 2): 25 / 0.71 |
| N2 1.50 Å | 0.16 | highest-scored, the only one to reach δ | highest-scored, the only one to reach δ | highest-scored, the only one to reach δ |
| N2 2.50 Å | 1.6 | highest-scored (2): 69 / 1.3 | highest-scored (2): 33 / 1.2 | highest-scored (3, tie at 2): 13 / 0.88 |
| N2 2.50 Å | 0.5 | highest-scored (2): 41 / 1.2 | highest-scored (2): 13 / 1 | highest-scored, the only one to reach δ |
| N2 2.50 Å | 0.16 | neither reaches δ | neither reaches δ | neither reaches δ |
| [2Fe-2S] | 1.6 | lowest-scored (2): 0.32 / 1 | lowest-scored (2): 0.22 / 0.89 | lowest-scored (2): 0.34 / 0.45 |
| [2Fe-2S] | 0.5 | lowest-scored (2): 0.32 / 1 | lowest-scored (2): 0.22 / 0.89 | lowest-scored (2): 0.62 / 0.67 |
| [2Fe-2S] | 0.16 | lowest-scored (2): 0.82 / 1 | highest-scored (2): 12 / 1.1 | highest-scored, the only one to reach δ |

- **N2: the highest-scored policy, at every geometry, wanted error and floor.** It reaches δ with 3 to 69 times fewer shots. Against the
  high floor the lowest-scored policy is faster (0.71 to 0.88 of the wall time), a tie at step 2. It is the only one to reach 0.16 mHa in
  all 7 seeds at 1.50 Å (and at 1.10 Å against the high floor), and 0.5 mHa at 2.50 Å against the high floor; at 2.50 Å neither reaches
  0.16 mHa.
- **[2Fe-2S]: the lowest-scored policy at 1.6 and 0.5 mHa**, at every floor (0.22 to 0.62 of the shots, 0.45 to 1.0 of the wall time). At
  0.16 mHa it depends on the floor: the low floor needs 0.82 of the shots, the middle floor 12 times more, the high floor never reaches it.
- **One policy for both systems: the rule does not give one** (its picks are per system). The cost of the wrong one is lopsided: the
  highest-scored policy on [2Fe-2S] needs 1.6 to 4.5 times the shots of the lowest-scored one at 1.6 and 0.5 mHa (5.5e3 shots against 1.2e3
  to 3.4e3); the lowest-scored policy on N2 needs 3 to 69 times the shots of the highest-scored one (1.50 Å at 1.6 mHa: 7.9e5 against
  4.9e4) and does not reach 0.16 mHa at 1.50 Å.
- **b against the wanted error (highest-scored policy; a pattern found after the fact, not declared, not tested).** The cheapest b that
  reaches δ in every seed is 1e3, 1e4 and 1e5 at δ = 1.6, 0.5 and 0.16 mHa at N2 1.10 and 1.50 Å: ten times the shots per round for each
  threefold smaller error, the 1/√shots of sampling noise. At 2.50 Å b = 100 suffices for 1.6 mHa and b = 1e5 is needed for 0.5 mHa; on
  [2Fe-2S] b = 100 reaches 0.16 mHa. The ε of these cheapest configurations: ε1 = 1e-6 or 1e-5 Ha at 1.10 and 1.50 Å, 1e-4 Ha at 2.50 Å
  and on [2Fe-2S]; ε2 = 1e-6 Ha² except 1e-8 Ha² for 0.5 mHa at 2.50 Å and 0.16 mHa on [2Fe-2S].
- **Why (argued from sections 3 and 4, not shown by a record).** N2's ground-state weight is concentrated (closed-shell participation
  ratio 1.1 to 6.3 of 252 determinants), so the lowest-scored policy's shots, which follow the score ratios, land on states already
  exhausted (section 3: under that policy last rounds of 876 to 1.1e5 shots add 4 to 7 new determinants); [2Fe-2S]'s weight is spread (participation ratio
  44), so funding the low-scored states covers it cheaply. A test that could refute it: per round, the new determinants per shot of each
  policy at the same b, from `round_metrics`. The explanation predicts that the lowest-scored policy gets fewer per shot than the
  highest-scored one on N2 only; equal ratios on both systems, or the same direction on both, refute it.
- **Limits.** The cheapest of 108 configurations per policy and floor is an optimistic pick, the same for both sides; the medians are not
  paired by seed. The wall times differ by at most a factor 2.2 either way, the shots by up to 69. Against the grid page's D3 (ratios at
  each policy's best b): the same picks at N2 1.50 and 2.50 Å. They differ at N2 1.10 Å against the high floor (D3: lowest-scored at step
  2; here highest-scored at step 3, since the lowest-scored needs 3 to 4.2 times the shots but 0.71 to 0.77 of the time) and at [2Fe-2S]
  against the low and middle floors (D3: highest-scored; here lowest-scored at 1.6 and 0.5 mHa). D3 compares at the b that is best by the
  ratios; this section compares at the cheapest setting that reaches a given error.

## 7. Checks

- The per-configuration counts come from the regenerated reports (2026-11-22; the figure code changed, not the analysis) and agree with
  the page of 2026-11-21 where they overlap: no N2 configuration beats HCI (its D9: 0 of 63 to 69 front configurations), every scored
  [2Fe-2S] one does (its D9: 145 of 145 on the front).
- The suite: 984 passed, 3 skipped, after the figure changes and again after the `results/` reorganization.
- The rule fits read only the 10-orbital grid; the 14-orbital test code was run on replicate 1 alone (a wrapper drops the other replicates
  before anything is computed) until the Outcome, then once on every replicate (2026-11-23); the 10-orbital fit file it rewrites came out
  byte-identical.
- `readout_final_verdicts.py --with-14o` first pooled the 14-orbital arms with the 10-orbital ones in the first runs' summary (both carry
  the labels 1.10 / 1.50 / 2.50 Å: 38 arms per geometry). Caught on its first run (2026-11-23), before any of it went on this page: the 14-orbital arms get a
  table of their own; the 10-orbital read-out regenerates byte-identical.
- The suite after the `experiments/` pass 1 (2026-11-23, 22 folders moved): 984 passed, 3 skipped.
- Not done here: an independent recomputation (reviewer 2's task).
