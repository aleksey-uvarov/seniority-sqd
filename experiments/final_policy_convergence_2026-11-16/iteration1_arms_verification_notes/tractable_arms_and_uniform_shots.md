# Independent verification: tractable arms and uniform-shots arm (iteration 1, 2026-11-17)

Verifier notes, appended as results arrive. All numbers recomputed from raw
`param_sweep_results*.jsonl` records with my own scripts (in the folder
`tractable_arms_and_uniform_shots/` next to this file). `ARMS/analysis.md` is used only for a
cross-check at the end.

Conventions: error = E_after - E_FCI (mHa); ratio = error(arm) / error(reference) at the same
seed (replicate), after the orbital rotation; cell = (family, group, shots, R); cell value =
median of the three replicate ratios.

## Log

- (start) notes file created.

## 1. Inventory of raw records (script `s1_inventory.py`, `s1b_config_diff.py`)

- Post-processing records (config.read_only true, status "success") found: every arm 3 replicates x (12 N2 cells + 5 Fe2S2
  cells) x R in {3, 5} = 102 records per arm; reference replicates 1-3 at R = 3 and 5 (102 records), replicates 4-5 at R = 3
  only (34 records); reference_rerun replicate 1 only (34 records). No duplicated (arm, family, group, replicate, shots, R)
  key, no missing E_after / E_before / determinant count.
- Seeds: one seed per (family, group, replicate), identical across every arm, shots value and R (e.g. Fe2S2 replicate 1 =
  2689948329; N2 1.10 A replicate 1 = 629624156). The pairing "same seed" is real at the level of the config.
- Config differences against the stored reference (every record of the arm, keys other than paths/seed/shots/R):
  - tractable__two_state_lowering_vs_own_csf: `en_csf_angle_donor_source` round_candidates -> round_admitted_candidates;
    `ucsf_pair_excitation_order` absent -> two_state_lowering_vs_own_csf (102 of 102 records).
  - tractable__fermi_level_distance: same donor source change; `ucsf_pair_excitation_order` absent -> fermi_level_distance
    (102 of 102); `fermi_level_distance_in_any_frame` absent -> True on the 30 Fe2S2 records only (absent on N2).
  - uniform_shots_over_active_states: `adaptive_sampling_scorer` en -> uniform_sectors (102 of 102). Side differences:
    `explicit_access_to_qsense_amplitudes` False -> None and the three `en_bandit_*` keys absent (they are options of the
    scorer en; not a second treatment as far as the config shows). `enforce_spin_symmetry` True in the arm as in the
    reference (no diff reported).
  - Reference replicates 2-5: no config difference from replicate 1. Reference `ucsf_pair_excitation_order` key is ABSENT
    in the stored records (written before the flag existed), so "default order" is by absence, not by a recorded value.
- Control: reference_rerun (replicate 1, 34 cells) equals the stored reference exactly: max |dE_after| = 0.0 Ha,
  max |dE_before| = 0.0 Ha, determinant counts equal in 34 of 34 cells. So today's code reproduces the stored reference
  bit for bit at replicate 1 (replicates 2, 3 were not rerun).

## 2. Recomputed cell medians and rules (script `s2_ratios.py`; full per-cell tables in `s2_ratios.out`)

All 34 cells x 3 arms checked (N2 1.10/1.50/2.50 A x 1e4-1e7 shots x R 3, 5 = 24; Fe2S2 x 1e3-1e7 shots x R 3, 5 = 10).
No reference error <= 0 mHa in any cell, so every ratio is well defined. Rule (ii) bound = max over ordered pairs of
error(ref rep a) / error(ref rep b) = max/min of the reference errors (5 replicates at R = 3, 3 at R = 5).

### B1 tractable__two_state_lowering_vs_own_csf / reference  -> REPRODUCED

- Rule (i) (median > 1.05): 7 of 34 cells, exactly the claimed list and values:
  | cell | median | three replicate ratios (rep 1, 2, 3) | all three > 1 | bound (ii), all refs | bound, reps 1-3 |
  |---|---|---|---|---|---|
  | Fe2S2 R=3 1e5 shots | 1.067 | 0.976 1.067 1.133 | no | 1.165 | 1.125 |
  | N2 1.10 A R=3 1e4 | 1.057 | 1.057 1.077 1.006 | yes | 1.590 | 1.378 |
  | N2 1.10 A R=3 1e6 | 1.061 | 0.891 1.061 1.200 | no | 1.176 | 1.174 |
  | N2 2.50 A R=3 1e7 | 1.089 | 1.089 1.086 1.118 | yes | 1.121 | 1.092 |
  | N2 1.50 A R=5 1e4 | 1.054 | 1.009 1.054 1.095 | yes | 1.898 | 1.898 |
  | N2 1.50 A R=5 1e5 | 1.090 | 1.036 1.090 1.182 | yes | 1.098 | 1.098 |
  | N2 2.50 A R=5 1e7 | 1.056 | 0.890 1.193 1.056 | no | 1.358 | 1.358 |
- Rule (ii): worse in 0 of 34. With replicates 1-3 only at R = 3: still 0 of 34 (closest: N2 2.50 A R=3 1e7, 1.089 vs
  1.092; N2 1.50 A R=5 1e5, 1.090 vs 1.098).
- Better than seed spread (median < 1/bound): 3 cells: Fe2S2 R=5 1e4 0.865 (ratios 0.865 0.916 0.798; 1/bound 0.901);
  Fe2S2 R=5 1e6 0.974 (0.974 0.969 1.003; 0.980); N2 2.50 A R=5 1e6 0.928 (1.074 0.853 0.928; 0.934). With the
  reps-1-3 bound at R = 3 the count becomes 5 (adds Fe2S2 R=3 1e4 0.936 and N2 2.50 A R=3 1e5 0.953).
- Geometric mean of cell medians: Fe2S2 0.990 (R=3), 0.926 (R=5); N2 1.003 (R=3), 0.995 (R=5).
- Mean determinants(arm)/determinants(reference): Fe2S2 1.018 (R=3), 1.013 (R=5); N2 1.009 (R=3), 1.006 (R=5)
  (per-cell range 0.962 to 1.045).

### B2 tractable__fermi_level_distance / reference  -> REPRODUCED

- Rule (i): 8 of 34 cells, exactly the claimed list and values:
  | cell | median | three replicate ratios | all three > 1 | bound (ii), all refs | bound, reps 1-3 |
  |---|---|---|---|---|---|
  | Fe2S2 R=3 1e5 | 1.129 | 1.011 1.142 1.129 | yes | 1.165 | 1.125 |
  | N2 1.10 A R=3 1e5 | 1.087 | 1.186 1.087 0.754 | no | 1.627 | 1.523 |
  | N2 1.50 A R=3 1e4 | 1.055 | 1.055 1.379 0.795 | no | 1.816 | 1.816 |
  | N2 1.50 A R=3 1e5 | 1.065 | 1.065 1.113 0.768 | no | 1.276 | 1.184 |
  | N2 2.50 A R=3 1e6 | 1.091 | 1.117 1.091 1.006 | yes | 1.309 | 1.253 |
  | N2 2.50 A R=3 1e7 | 1.054 | 1.072 1.003 1.054 | yes | 1.121 | 1.092 |
  | N2 1.10 A R=5 1e5 | 1.057 | 1.004 1.057 1.162 | yes | 1.360 | 1.360 |
  | N2 1.50 A R=5 1e5 | 1.187 | 1.187 1.356 1.040 | yes | 1.098 | 1.098 |
- Rule (ii): worse in 1 of 34 (N2 1.50 A R=5 1e5: 1.187 > 1.098). With replicates 1-3 only at R = 3: 2 of 34
  (adds Fe2S2 R=3 1e5: 1.129 > 1.125; under the 5-replicate bound 1.165 it passes).
- Better than seed spread: 6 cells: Fe2S2 R=3 1e4 0.903 (1/bound 0.906), Fe2S2 R=5 1e4 0.857 (0.901), Fe2S2 R=3 1e6
  0.957 (0.972), Fe2S2 R=5 1e6 0.979 (0.980), N2 2.50 A R=5 1e5 0.934 (0.945), N2 2.50 A R=5 1e6 0.914 (0.934).
  With the reps-1-3 bound at R = 3: 7 (adds N2 2.50 A R=3 1e5 0.950).
- Geometric mean of cell medians: Fe2S2 0.993 (R=3), 0.944 (R=5); N2 1.009 (R=3), 0.979 (R=5).
- Mean determinants(arm)/determinants(reference): Fe2S2 1.018, 1.013; N2 1.005, 1.003.

### B3 uniform_shots_over_active_states / reference  -> REPRODUCED (numbers)

- N2: rule (i) 10 of 12 at R = 3, 12 of 12 at R = 5; rule (ii) 6 and 11 (with reps 1-3 only at R = 3: 8 and 11).
  Geometric mean of cell medians 1.361 (R=3), 1.744 (R=5). Largest median 2.859 (1.50 A, R=5, 1e5 shots; ratios
  3.355 2.859 1.717). Cells not above 1.05: 2.50 A R=3 1e4 = 1.004 and 1e5 = 0.989.
- Fe2S2 R=3 medians 0.898, 0.839, 0.954, 0.985, 1.000 (1e3..1e7): none > 1.05. R=5: 1.255, 1.653, 1.115, 1.015, 1.000:
  three > 1.05 (and the same three fail rule (ii): bounds 1.237, 1.110, 1.043).
- Mean determinants(arm)/determinants(reference): N2 1.270 (R=3), 1.251 (R=5); Fe2S2 1.181 (R=3), 1.031 (R=5).
- Things the medians hide:
  - N2 2.50 A R=3 1e4: replicate ratios 0.920, 7.239, 1.004. The "not above 1.05" verdict (1.004) sits on top of one
    replicate where the uniform arm is 7.2 times worse. (Checked below.)
  - Fe2S2 R=3 1e3: ratios 0.898, 0.721, 1.462 (one replicate 46 % worse); the only Fe2S2 R=3 cell that is better than
    the seed spread is 1e4 (0.800 0.839 0.850, 1/bound 0.906).
  - Fe2S2 R=5 1e3: 0.903 1.255 1.368 (not all three above 1; median 1.255 vs bound 1.237: a rule (ii) failure by 1.5 %).

## 3. Attack: were the flags in effect? (scripts `s3_pair_orders.py`, `s4_flags_in_effect.py`; logs)

- Commands (first line of all 64 `__sample.log` files, counted by script): two-state arm 12 of 12 logs carry
  `--ucsf-pair-excitation-order two_state_lowering_vs_own_csf` and `--en-csf-angle-donor-source round_admitted_candidates`;
  Fermi arm 12 of 12 carry `--ucsf-pair-excitation-order fermi_level_distance` + admitted donors, and
  `--fermi-level-distance-in-any-frame` on the 3 Fe2S2 logs only (0 of 9 N2 logs); uniform arm 12 of 12 carry
  `--adaptive-sampling-scorer uniform_sectors`, `--en-csf-angle-donor-source round_candidates`, `--enforce-spin-symmetry true`.
  All arms: `--en-csf-angle-cap-magnitude fifth_pi`, `--per-state-seeding true`, `--flat-sampling-within-each-state false`,
  `--sector-admission-threshold 1e-06`. The inner `main.py` command (log line 57 of the Fe2S2 Fermi replicate 1 log) carries
  `--ucsf_pair_excitation_order fermi_level_distance --fermi_level_distance_in_any_frame --enforce_spin_symmetry
  --en_csf_angle_donor_source round_admitted_candidates`. The uniform arm's command drops
  `--explicit-access-to-qsense-amplitudes false` (config value None instead of False): an option of scorer en only.
- What `--fermi-level-distance-in-any-frame` does (CHEAP/main.py lines 270-275): it only switches off a guard that raises
  when the window's orbital energies do not ascend. It does not change the order. On Fe2S2 (`--orbene-source diag_h1`) the
  "Fermi distance" is therefore an orbital-index distance in the FCIDUMP's orbital order, as the declared design says.
- Round-1 UCSF cache entries (key fields in `manifest.json`, `pair_selection.pkl` loaded, Fe2S2, pi/5):
  default entry `...__d967ecdc` (no `ucsf_pair_excitation_order` key, no `pair_order_record`); Fermi entry
  `...pairorder-fermi_level_distance__5c1cc9f0` (`pair_order_record.order = fermi_level_distance`); two-state entry
  `...pairorder-two_state_lowering_vs_own_csf__a77311c0` (`order = two_state_lowering_vs_own_csf`). Stored order of pair
  rotations, 512 labels: same SET of pairs as the default in 512 of 512 labels for both; same ORDER as the default in only
  50 (Fermi) and 51 (two-state) of 512 labels (46 labels have fewer than 2 pairs). Example, label index 0: default
  (0,5),(0,6),(0,7),(0,8),(0,9),(1,5)...; Fermi (4,5),(3,5),(4,6),(2,5),(3,6),(4,7)...; two-state (0,9),(1,9),(0,8),(1,8),
  (4,9),(4,8)... The psi_0-referenced rebuilds of rounds >= 2 take their pairs from this pair selection
  (CHEAP/psi0_referenced_angles.py `_states`, `_coupling_requests`) and their cache fingerprint includes the UCSF cache
  key, so a default-order rebuild cannot be served to an arm.
  Caveat: the Fe2S2 Fermi entry is dated 2026-11-16 17:50 (cloned from the 11-15 study, not rebuilt today); its key fields
  do not contain the any-frame flag, which is consistent with the flag being a guard only.
- Outcome-level evidence that the order flag did something: E_after of the tractable arms is bit-identical to the
  `admitted_only_rebuild` arm (same donor source, default order) in 0 of 102 (cell, replicate) records for either arm, and
  the two tractable arms agree with each other in 0 of 102. So the two orders are distinct treatments in every record,
  N2 and Fe2S2.
- Admitted-only donor source in effect (round_summary CSVs, all runs, rounds >= 2): reference rebuilds every candidate
  (rebuilt = n_candidates in 216 of 216 N2 rounds and 90 of 90 Fe2S2 rounds; 79,222 and 32,813 labels rebuilt); the
  tractable arms rebuild only the newly admitted labels (rebuilt = n_newly_admitted in 184 of 184 / 86 of 86 rounds
  (two-state) and 186 of 186 / 84 of 84 (Fermi); 8,618 / 3,700 and 8,617 / 3,692 labels rebuilt). Donor-tier angles drop
  from 407,457 to about 7,000 (N2) and from 5,252 to 0 (Fe2S2).
- FINDING (confound structure): the arm `admitted_only_rebuild` (donor source alone) is bit-identical to the reference in
  91 of 102 records (Fe2S2 30 of 30; N2 61 of 72), same determinant count in 94 of 102. So the donor-source change is
  nearly inert at this cap and the differences of the tractable arms from the reference come almost entirely from the pair
  order. B1/B2 are, in effect, tests of the pair order.
- Uniform arm really uniform (round_history CSVs, 72 N2 + 30 Fe2S2 files, every round incl. round 1): shots over the
  active states of a round differ by at most 1 shot in 288 of 288 (N2) and 120 of 120 (Fe2S2) (round, run) pairs; no shot on
  a non-active state; every active state funded. Example N2 1.10 A, replicate 1, 1e7 shots, R = 3, round 2: 55 active
  states, 60,606-60,607 shots each, 3,333,333 shots in the round. The reference in the same round: 43 to 1,806,015 shots
  (Fe2S2: 0 to 1,476,264; on average 71 % of Fe2S2 and 93 % of N2 active states get any shot under scorer en).
- Spin targeting on in the uniform arm: `enforce_spin_symmetry` true in all 102 post-processing configs and in the 12
  commands.
- Control: `reference_rerun` (replicate 1) is bit-identical to the stored reference in 34 of 34 cells; code hash equal at
  launch (09:13:49) and end (12:45:51) (`logs/code_hashes.log`, 2 lines: the declared "every minute" log has only the
  launch and end lines).

## 4. Attack: pooled test (script `s5_pooled.py`)

Geometric mean (GM) of ALL (cell, replicate) ratios error(arm)/error(reference) per family and R. A seed is one
(group, replicate) and carries every shots value and both R, so the resampling unit is the seed: 3 seeds on Fe2S2, 9 on
N2 (3 per bond length, stratified). With 3 seeds the bootstrap has only 10 distinct resamples, so the Fe2S2 bootstrap
interval is too narrow by construction; the t-interval on the 3 seed means is the honest one. The sign-test p treats the
ratios as independent (they are not: 5 or 4 shots values share a seed), so read it as a description only.

| arm | family | R | n ratios | GM | bootstrap 95 % (seeds) | t 95 % on seed means | ratios > 1 | seeds with GM > 1 |
|---|---|---|---|---|---|---|---|---|
| two-state | Fe2S2 | 3 | 15 | 0.990 | 0.981-0.995 | 0.970-1.010 | 5 of 15 | 0 of 3 |
| two-state | Fe2S2 | 5 | 15 | 0.935 | 0.918-0.969 | 0.868-1.008 | 3 of 15 | 0 of 3 |
| two-state | N2 | 3 | 36 | 1.001 | 0.985-1.015 | 0.979-1.023 | 20 of 36 | 5 of 9 |
| two-state | N2 | 5 | 36 | 1.010 | 0.990-1.032 | 0.981-1.041 | 17 of 36 | 5 of 9 |
| Fermi | Fe2S2 | 3 | 15 | 0.993 | 0.983-1.011 | 0.955-1.032 | 5 of 15 | 1 of 3 |
| Fermi | Fe2S2 | 5 | 15 | 0.950 | 0.940-0.968 | 0.913-0.988 | 1 of 15 | 0 of 3 |
| Fermi | N2 | 3 | 36 | 0.985 | 0.945-1.024 | 0.933-1.039 | 17 of 36 | 4 of 9 |
| Fermi | N2 | 5 | 36 | 0.991 | 0.966-1.017 | 0.947-1.038 | 15 of 36 | 4 of 9 |
| uniform | Fe2S2 | 3 | 15 | 0.945 | 0.895-1.031 | 0.782-1.141 | 2 of 15 | 1 of 3 |
| uniform | Fe2S2 | 5 | 15 | 1.168 | 1.109-1.206 | 1.043-1.309 | 12 of 15 | 3 of 3 |
| uniform | N2 | 3 | 36 | 1.407 | 1.277-1.563 | 1.227-1.613 | 30 of 36 | 9 of 9 |
| uniform | N2 | 5 | 36 | 1.713 | 1.620-1.813 | 1.447-2.027 | 36 of 36 | 9 of 9 |

- N2: neither tractable arm is distinguishable from the reference overall (both intervals contain 1 at both R; seeds
  split 5/4 and 4/5). The 6 (two-state) and 7 (Fermi) N2 cells above 1.05 are what 24 cells of noise around a GM of 1.00
  look like: the within-cell SD of the paired log ratio is 0.089 (two-state) and 0.118 (Fermi), i.e. a single replicate
  ratio moves by 9-12 %, a median of three by roughly 6-8 %, so a 1.05 threshold is inside one SD of the cell median.
- Fe2S2: both tractable arms are BETTER than the reference at R = 5 (GM 0.935 and 0.950; 3 of 3 seeds below 1; only
  3 and 1 of 15 ratios above 1), about 1 % better at R = 3. Only 3 seeds, so the two-state t-interval still touches 1.
- The pooled GM over replicate ratios differs slightly from the claimed "GM of cell medians" (e.g. two-state N2 R=5:
  1.010 pooled vs 0.995 of medians; Fermi N2 R=3: 0.985 vs 1.009). Neither is wrong; the sign of the N2 deviation from 1
  depends on which is used, which is itself a sign that there is no detectable N2 effect.
- Is "same seed" a pairing? Within-cell correlation across seeds of log error(arm) with log error(reference): tractable
  arms rho = 0.63-0.78 (pairing does reduce the spread: paired log-ratio SD 0.089 vs 0.190 expected unpaired on N2), so
  for the tractable arms the pairing is real. For the uniform arm rho = 0.05 (N2) and -0.39 (Fe2S2): the pairing gives
  nothing there; each uniform ratio is a ratio of two independent noisy runs (declared design section 2 says this may happen).

## 5. Attack: B3 at equal determinants (script `s6_equal_dets.py`)

Per replicate: log-log linear interpolation of the reference's error (mHa) against its determinant count along shots at
the same R and seed, evaluated at the uniform arm's determinant count; ratio = error(uniform) / interpolated
error(reference). No extrapolation: a replicate whose determinant count lies outside the reference's range is "n/a".
The reference's determinant count is monotone in shots in 102 of 102 curves.

| cell | equal-shots median | dets(uniform)/dets(ref) | equal-determinant ratios (rep 1, 2, 3) | equal-determinant median |
|---|---|---|---|---|
| Fe2S2 R=3 1e3 | 0.898 | 1.558 | 1.287 1.207 1.990 | 1.287 |
| Fe2S2 R=3 1e4 | 0.839 | 1.253 | 1.269 1.409 1.350 | 1.350 |
| Fe2S2 R=3 1e5 | 0.954 | 1.076 | 1.022 1.005 1.003 | 1.005 |
| Fe2S2 R=3 1e6 | 0.985 | 1.016 | 1.004 1.003 0.999 | 1.003 |
| Fe2S2 R=3 1e7 | 1.000 | 1.001 | 1.006 n/a n/a | n/a (arm above the reference's largest count in 2 of 3) |
| Fe2S2 R=5 1e3 | 1.255 | 1.176 | 1.255 1.698 1.975 | 1.698 |
| Fe2S2 R=5 1e4 | 1.653 | 0.994 | 1.641 1.638 1.564 | 1.638 |
| Fe2S2 R=5 1e5 | 1.115 | 0.988 | 1.078 1.060 1.095 | 1.078 |
| Fe2S2 R=5 1e6 | 1.015 | 0.997 | 1.001 1.024 1.004 | 1.004 |
| Fe2S2 R=5 1e7 | 1.000 | 0.999 | 1.006 n/a 0.995 | n/a (1 replicate out of range) |
| N2 2.50 A R=3 1e4 | 1.004 | 1.507 | 1.414 10.563 1.420 | 1.420 |
| N2 2.50 A R=3 1e5 | 0.989 | 1.245 | 1.789 1.496 1.443 | 1.496 |
| N2 2.50 A R=3 1e6 | 1.308 | 1.151 | 2.055 2.316 1.763 | 2.055 |
| N2 2.50 A R=3 1e7 | 1.387 | 1.123 | n/a n/a n/a | n/a (arm holds more determinants than any reference point) |
| N2 2.50 A R=5 1e4 | 1.107 | 1.235 | 1.639 1.453 1.532 | 1.532 |
| N2 2.50 A R=5 1e5 | 1.066 | 1.221 | 1.837 1.701 1.795 | 1.795 |
| N2 2.50 A R=5 1e6 | 1.501 | 1.174 | 2.170 3.305 2.828 | 2.828 |
| N2 2.50 A R=5 1e7 | 1.748 | 1.110 | n/a n/a n/a | n/a |

- The Fe2S2 R = 3 advantage of uniform shots at equal shots (0.898, 0.839, 0.954, 0.985) does NOT survive at equal
  determinants: 1.287, 1.350, 1.005, 1.003 (no cell below 1; 11 of 12 replicate ratios at or above 1.003, lowest 0.999). The
  equal-shots advantage is bought with 56 %, 25 %, 8 %, 2 % more determinants.
- The two N2 cells "not above 1.05" (2.50 A R = 3, 1e4 and 1e5) become 1.420 and 1.496 at equal determinants.
- All N2 geometries (in-range cells, 3 of 4 per geometry and R): GM of equal-determinant medians 2.385 / 3.788 (1.10 A,
  R = 3 / 5), 3.562 / 5.144 (1.50 A), 1.634 / 1.981 (2.50 A): the uniform arm is worse by more at equal determinants
  than at equal shots everywhere.
- Limits: the top-shots cells cannot be compared (no reference point with as many determinants); the interpolation uses
  3 to 5 reference points per curve; near saturation (Fe2S2 >= 1e6 shots) both curves are flat and the ratio is 1.00
  either way.

## 6. Attack: do the admitted labels differ? (script `s7_admitted_labels.py`, round_history CSVs, same seed)

- Uniform arm vs reference. Rounds 1 and 2: identical active label sets in 15 of 15 Fe2S2 runs and 36 of 36 N2 runs at
  each R (round 1 is one state with all the round's shots in both arms). From round 3 on they differ: identical in
  4 of 15 (Fe2S2 R = 3, final round), 8 of 15 (Fe2S2 R = 5), 13 of 36 (N2 R = 3), 10 of 36 (N2 R = 5).
- Fe2S2 R = 3, final round, median labels uniform vs reference: 1e3 shots 109 vs 93 (17 labels only in the uniform arm,
  1 only in the reference; Jaccard 0.838); 1e4 116 vs 99 (17 / 0; 0.853); 1e5 117 vs 109 (8 / 0; 0.932); 1e6 117 vs 116;
  1e7 117 vs 117. So the cells where uniform shots look better on Fe2S2 at R = 3 are exactly the cells where the uniform
  arm ADMITTED more labels (and holds 56 %, 25 %, 8 % more determinants). The comparison there is not "same sectors,
  different allocation": the allocation changed psi_0 of round 2 and through it the admission of round 3.
- Fe2S2 R = 5: 131 vs 126 labels at 1e3, 147 vs 145 at 1e4, equal from 1e5. N2 (all geometries): label counts within
  +-2 of the reference (mean labels(arm)/labels(ref) 1.001 at R = 3, 0.998 at R = 5; Jaccard median 0.992), so on N2 the
  27 % / 25 % more determinants of the uniform arm come from more determinants per label, not more labels.
- Tractable arms vs reference: round 2 sets identical in 15 of 15 (Fe2S2) and 36 of 36 / 34 of 36 (N2 two-state / Fermi
  at R = 3); final-round label counts within 0.5 % on average (Jaccard median 0.99-1.00, minimum 0.92).

## 7. One replicate the B3 median hides (raw records + round_summary)

N2 2.50 A, R = 3, 1e4 shots, replicate 2 (seed 3923714957): uniform arm error 10.874 mHa after rotation (10.935 before)
with 4,587 determinants, singlet (S2 = 0); reference 1.502 mHa with 3,145 determinants. Ratio 7.239. Not a solver
artefact: E0 after round 2 is already -108.74222 Ha in the uniform arm against -108.75042 Ha in the reference (same
round-1 E0 -108.60131 Ha, same 58 admitted labels), i.e. 3,333 shots spread evenly over 58 states miss determinants that
the PT-allocated shots find. In the same seed's R = 5 run the uniform arm recovers only in round 4 (-108.75486 Ha).
The cell median (1.004) is the middle of 0.920, 7.239, 1.004; the geometric mean of the three is 1.89. So one of the two
N2 cells "not above 1.05" contains a 7-fold failure in one of three seeds.

## 8. Cross-check with ARMS/analysis.md (script `s8_crosscheck.py`, parsed as text only) and robustness

- Per-cell agreement for the three arms, 34 of 34 cells each: max |difference| of the median ratio 0.0005, of the
  determinant ratio 0.0005, of the before-rotation median 0.0005, of the rule (ii) bound 0.0005 (all rounding of the
  3-decimal table); 0 disagreements on rule (i), rule (ii) and "better than seed spread" flags. Summary rows agree.
- One method difference: `ratio_at_equal_determinants` in analysis.md is not the median of per-replicate interpolations
  (it gives 1.458 for Fe2S2 R = 3 1e3 and 2.774 for N2 2.50 A R = 3 1e4, where I get 1.287 and 1.420; the 2.774 looks
  like it is pulled by the 10.9 mHa replicate). Same direction in every cell (uniform not better at equal determinants);
  the other cells agree within 0.01-0.08.
- Before the orbital rotation (claims are stated after it): rule (i) counts barely move but the LIST of flagged cells does.
  Two-state: 3 of 34 cells change verdict (Fe2S2 R=3: 2; N2 R=5: 1). Fermi: 7 of 34 change verdict (N2 R=3: 5 cells
  above 1.05 after rotation, 2 before; N2 R=5: 2 after, 3 before; Fe2S2 R=5: 0 after, 1 before). Uniform: 0 of 34 change.
  GM of medians before rotation: two-state Fe2S2 1.007 / 0.948, N2 1.006 / 0.993; Fermi Fe2S2 1.021 / 0.973, N2 0.978 /
  1.009 (R = 3 / 5).
- The orbital rotation stops at the 20 macro-iteration cap without converging in 97-98 of 102 records per arm (reference
  97 of 102; two-state 98; Fermi 98; uniform 96). "After rotation" errors are therefore errors of a truncated optimizer in
  arm and reference alike; median lowering 0.006 mHa (0.012 mHa uniform), up to 3.3 mHa (reference) and 4.1 mHa (uniform).
- Equal determinants for the tractable arms (same method as section 5): the Fe2S2 R = 5 1e4 cell that both arms win by
  more than the seed spread (0.865 two-state, 0.857 Fermi; 4.5 % and 5.7 % more determinants) becomes 1.030 and 1.039 at
  equal determinants; Fe2S2 R = 5 1e5 becomes 0.995 and 1.011; Fe2S2 R = 3 1e5 stays above 1.05 (1.064 and 1.053). The
  one rule (ii) failure of the Fermi arm (N2 1.50 A R = 5 1e5, 1.187) is 1.201 at equal determinants (replicates 1.201
  1.314 1.105); the two-state arm in that cell goes from 1.090 to 1.222 (0.976 1.222 1.231).
- Rule (ii) is loose where it matters: the bound exceeds 1.30 in 10 of 34 cells (largest 1.898, N2 1.50 A R = 5 1e4;
  1.816 at R = 3), so in those cells an arm 30 % worse than the reference would still pass rule (ii). At >= 1e6 shots on
  Fe2S2 the bound is 1.003-1.029 and rule (ii) is stricter than rule (i).

## 9. Verdicts

- B1: reproduced. Every number matches (7 of 34; 0 of 34; 3 better; GMs 0.990 / 0.926 / 1.003 / 0.995; determinant
  ratios 1.006-1.018). Strongest attack: the 7 cells are noise-level (3 of 7 do not have all three replicates above 1;
  pooled GM on N2 1.001 and 1.010 with intervals containing 1; 3 cells change verdict before rotation), and the "better"
  Fe2S2 R = 5 cells shrink to 1.00-1.03 at equal determinants.
- B2: reproduced. Every number matches (8 of 34; 1 of 34; 6 better; GMs 0.993 / 0.944 / 1.009 / 0.979). Strongest
  attack: rule (ii) count is 2 of 34, not 1, if R = 3 uses replicates 1-3 like R = 5 (Fe2S2 R = 3 1e5: 1.129 > 1.125); 3
  of the 8 rule (i) cells do not have all three replicates above 1; 7 cells change verdict before rotation; the one
  robust cell is N2 1.50 A R = 5 1e5 (all three replicates above 1, 1.201 at equal determinants, the two-state arm is
  1.090 in the same cell).
- B3: reproduced as numbers. Strongest attack: the Fe2S2 R = 3 "no cell above 1.05 / medians below 1" does not survive
  equal determinants (1.287, 1.350, 1.005, 1.003) and coincides with more admitted labels (109 vs 93, 116 vs 99); the
  N2 2.50 A R = 3 1e4 "1.004" hides a 7.2-fold replicate; the same-seed pairing is not a pairing for this arm (rho 0.05
  on N2, -0.39 on Fe2S2).

Scripts (all in `tractable_arms_and_uniform_shots/`): `load.py`, `s1_inventory.py`, `s1b_config_diff.py`,
`s2_ratios.py` (+ `s2_ratios.out` with all per-cell tables), `s3_pair_orders.py`, `s4_flags_in_effect.py`,
`s5_pooled.py`, `s6_equal_dets.py`, `s7_admitted_labels.py`, `s8_crosscheck.py`.
