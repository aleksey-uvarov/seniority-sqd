# Why HCI is smaller than QSENSE: report of the 2026-10-30 discussion

> 2026-12-19: the notebook code (`notebooks/but_why_lib.py`, `but_why_views.py`, `but_why_appendix.ipynb`, `test_but_why_lib.py`) and `experiments/but_why_2026-10-29/` cited below left Git; read them with `git show cf8677c80:<path>` (local copies kept). `notebooks/but_why.ipynb` is now the merged notebook; its section 1 shows this investigation's tables, frozen in `notebooks/but_why/first_pass_tables_2026-10-30/`.

Status: analysis finished, decisions open (§7). Several claims below were corrected on 2026-10-31 by the hostile review, marked where they stand; the full list is §10 of `2026-10-30_why_hci_is_smaller.md`. Status:  Nothing here is committed. No production sweep was run for this report; the new numbers are projected-space solves, small HCI scans, one Hamiltonian application per case and one screen that draws from frozen allocations (§5.9). The two no-cap and capped-export studies it quotes ran the same morning (`experiments/but_why_2026-10-29/followup_2026-10-30/`).

Sources: `notebooks/but_why.ipynb`, `notebooks/but_why_lib.py`, `experiments/but_why_2026-10-29/README_2026-10-30.md` and its tables, `docs/manuscript_numerics_2026-10-27/`, and the files in `experiments/but_why_2026-10-29/interpretation_2026-10-30/` (§9), including the six figures shown below, in its `figures/` folder as PNG and HTML. The rows marked "parallel session" were run by another session the same day and are quoted from the README; I did not recheck each number.

The parallel session wrote its own report of the same day, `docs/unsolved/2026-10-30_why_hci_is_smaller.md`. It goes deeper on the seniority cap, the cancellation mechanism and the matched-dimension test. This page adds the probability sums, the remove-one test, the size ladder, oracle distances, the chemical-accuracy cutoff and the cap bound. Where they differ on N2 ratios (its 2.1-2.9× against §5.2), its values are limited by the coarse HCI grid.

## 1. Summary

| System | Worst for energy | Worst for size | Coverage |
|---|---|---|---|
| N2 (10e,10o), 1.50 Å, capped | Coverage, through the seniority cap: 0.34 of 0.451 mHa | Compositional | Cap only; admission loses nothing |
| N2 (10e,10o), 2.50 Å, capped | Probabilistic, reachable but not collected: 0.39-0.40 of 0.555 mHa | Compositional | Cap only |
| N2 (10e,10o), no cap | Probabilistic: all of the remaining error is inside A | Compositional: S is 2.3-3.7× HCI | Discarded at 1e7: E(A) is at most 1.1 % of the error |
| Fe2S2 (10e,10o) | Probabilistic, zero probability from exact π/4 cancellation: 0.25-0.27 of 0.459 mHa at R = 3 | Near parity at R = 3, 1.20× at R = 5: 1.04× and 1.20× on AF growth paths, 0.96× and 1.20× against the smallest state at or below S's error of HCI grown with spin-flip-closed selection (2026-10-31) | Choice discarded; budget not: 0.19-0.21 mHa remains at k = 114 |

Three findings change the rerun plan:
1. At 14o the seniority cap can cost at most 0.002, 0.011 and 0.034 mHa (1.10, 1.50, 2.50 Å), a rigorous bound on the floor of the capped space, not on what a run gains, since sectors and shots respond too. At 10o the same bound gives 0.053, 0.358 and 0.171 mHa. The 14o limit is the CSF-span screen, with a 0.05-0.23 mHa floor.
2. After uncapping, the fixed-sector and uniform N2 arms still have a floor of 0.229 and 0.549 mHa at 1.50 and 2.50 Å, from configurations no fixed-reference state can reach. The headline does not have this floor.
3. The π/4 rule should be decided before the N2 reruns, because it applies to every EN-CSF angle. In a frozen-allocation screen (§5.9), any cap off exact π/4 takes Fe2S2 from 0.46 to 0.21-0.24 mHa at 1e7 and also changes N2 at 2.50 Å. No real run has tested this.

## 2. Setup and terms

N2 (10e,10o) at 1.50 and 2.50 Å, HF orbitals; Fe2S2 (10e,10o) in the CASSCF frame. 1e7 shots unless stated. Energies are mHa above FCI in FCIDUMP orbitals, before the final rotation. QSENSE targets S = 0; HCI and projected-space solves take the lowest root of any spin; no PT2. Ranges are replicate ranges, not error bars.

- **A:** every SD of the admitted sectors. **S:** the final solve space. **S_draw:** the SDs drawn directly.
- **FCI weight:** Σ|c_d|² over a set. **Important:** |c_FCI| > ε, with ε = 1e-3 unless stated, the largest cutoff whose important SDs reach chemical accuracy.
- **Out of reach:** a spatial configuration whose largest per-shot probability, over every funded preparation of the run, is below 1e-20.
- **Oracle sectors:** the k sectors with the largest full FCI weight. Exact for weight, not for energy.
- **Coverage:** the sectors exclude ground-state material. **Compositional dilution:** the sectors hold many below-cutoff SDs whatever the preparation. **Probabilistic dilution:** the preparations give important SDs too little probability.

## 3. First results

The notebook's readout and my first interpretation, on capped N2 and Fe2S2.

### 3.1 What favors HCI

Dimension at matched energy, |S| / HCI. "Grid" is the smallest converged state on the notebook's grid. "AF paths" adds the unconverged iterates of `fe2s2_hci_threshold_gap_2026-10-22`, same FCIDUMP.

| Shots | N2 1.50 Å, R=3 | N2 2.50 Å, R=3 | Fe2S2 R=3, grid / AF paths | Fe2S2 R=5, grid / AF paths |
|---|---|---|---|---|
| 1e4 | 4.0-7.3 | 2.0-2.1 | 0.66-0.68 / 0.87-0.96 | 0.96 / 1.06-1.07 |
| 1e5 | 2.8-7.7 | 1.9-2.0 | 0.81-0.82 / 0.96-0.97 | 1.04-1.05 / 1.15-1.16 |
| 1e6 | 3.2-3.3 | 2.8-2.9 | 0.86 / 1.03 | 1.07-1.08 / 1.19-1.20 |
| 1e7 | 3.18-3.20 | 3.52-3.61 | 0.87 / 1.04 | 1.09-1.10 / 1.20-1.21 |

HF-seeded paths favor QSENSE on Fe2S2 at every budget (0.57-0.70 at R = 3, 0.76-0.87 at R = 5). This is not like for like, since QSENSE seeds seniority 10.

Coverage at matched dimension (1e7, replicate 2):

| Case | S: SDs, FCI weight outside, mHa | Nearest HCI | HCI advantage |
|---|---|---|---|
| N2 1.50 Å, R=3 | 8,782; 1.43e-4; 0.451 | 9,001; 1.06e-6; 0.0046 | 135× weight, 98× energy |
| N2 2.50 Å, R=3 | 7,763; 2.68e-4; 0.555 | 7,676; 2.23e-6; 0.0078 | 120×, 71× |
| Fe2S2 R=3 | 13,134; 1.55e-3; 0.459 | 15,023; 1.08e-3; 0.278 | Unresolved: no converged state nearby |
| Fe2S2 R=5 | 16,492; 1.33e-3; 0.379 | 16,840; 8.38e-4; 0.222 | 1.6×, 1.7× |

Runtime: not comparable. The records I read keep `execution_time` for post-processing only; HCI wall time exists only for Fe2S2 in the gap study (about 4.4 s at 15k SDs). Nothing here says HCI is faster.

### 3.2 Weight unavailable at k sectors (capped)

| Case | k | 1−W(A) | Best k, all sectors | Preprocessing (cap) | Never a candidate | Rejected candidate | Admitted outside best k | E(A) |
|---|---|---|---|---|---|---|---|---|
| N2 1.50 Å, round 2 | 59 | 9.64e-4 | 2.14e-4 | 7.45e-5 | 6.29e-4 | 1.02e-4 | 5.43e-5 | – |
| N2 1.50 Å, final | 113 | 1.12e-4 | 4.45e-6 | 1.07e-4 | 0 | 0 | 0 | 0.341 |
| N2 2.50 Å, round 2 | 58 | 2.77e-3 | 2.49e-4 | 3.59e-6 | 1.60e-3 | 9.95e-4 | 8.12e-5 | – |
| N2 2.50 Å, final R=3 | 112-114 | 6.2e-5 | 1.1-1.6e-6 | 6.0e-5 | 0 | ≤ 9.7e-8 | ≤ 9.2e-8 | 0.164 |
| Fe2S2, round 2 | 53 | 5.38e-3 | 2.53e-3 | 0 | 0 | 3.44e-3 | 5.83e-4 | – |
| Fe2S2, final R=3 | 114 | 5.06e-4 | 3.86e-4 | 0 | 0 | 1.79e-4 | 5.87e-5 | 0.212 |
| Fe2S2, final R=5 | 144-145 | 2.6e-4 | 1.96-2.00e-4 | 0 | 0 | 1.15e-4 | 5.2-5.4e-5 | 0.101-0.102 |

The columns add up to 1−W(A), with the last weight column subtracted. Discovery matters only at N2 round 2, because H changes seniority by at most 4. "Preprocessing" here means the seniority cap only; active space and orbital frame were not tested.

### 3.3 Does composition reach the sampled spaces?

Below-cutoff SDs per above-cutoff SD, ε = 1e-3, replicate 2, R = 3:

| System | All of A | S_draw | S_solve | HCI at headline energy | \|S\|/D_min, HCI |
|---|---|---|---|---|---|
| N2 1.50 Å | 16.9 | 7.9 | 10.4 | 2.5 | 5.7, 1.6 |
| N2 2.50 Å | 14.9 | 5.8 | 8.0 | 1.5 | 6.0, 1.6 |
| Fe2S2 | 2.23 | 1.98 | 2.05 | 2.35 | 2.4, 2.3 |

In N2 it does, partly. Spin completion adds 2,084 and 1,973 SDs, of which 21 and 12 are above the cutoff, yet they carry 1.2e-4 of FCI weight, so "below cutoff" does not mean useless. S's 8,010 below-cutoff SDs hold 4.09e-4; HCI's 1,972 hold 3.98e-4 (1.50 Å). The below-cutoff share of the size gap depends on the cutoff: 100 % at 1e-3, 86 and 77 % at 1e-4, 36 and 31 % at 1e-5. Fe2S2 shows no excess against HCI at any cutoff. Without admission, composition is large everywhere (uniform arm 12-48).

Equal-energy prefixes, target E_full(A) + 0.1 mHa:

| Case | Target | E(S) | \|A\| | k_A | k_all | d_HCI (grid gap) |
|---|---|---|---|---|---|---|
| N2 1.50 Å | 0.441 | 0.451-0.465 | 13,852 | 2,738 | 1,606 | 2,756 (×1.33) |
| N2 2.50 Å, R=3 | 0.264 | 0.555-0.609 | 13,872 | 2,529 | 1,948 | 2,836 (×1.32) |
| Fe2S2 R=3 | 0.312 | 0.459-0.460 | 14,652 | 9,032 | 8,540 | 15,023 (×1.83) |
| Fe2S2 R=5 | 0.202 | 0.379-0.380 | 18,292 | 10,439 | 10,168 | 21,273 (×1.26) |

This establishes that A holds much smaller FCI-ranked subsets at that target, and that in N2 sector membership does not forbid an HCI-sized space (k_A ≈ d_HCI). It leaves open: the target is not S's energy except near 1.50 Å; it ranks A rather than S; prefixes are not minima; their spin was not measured; the factors are not causal.

### 3.4 Zero probability or merely unlikely

Split of the FCI weight in A but not in S:

| Case | A∖S: SDs, weight | Out of reach | Reachable, <1 expected shot | Reachable, ≥1 expected shot | E(S), E(S + out of reach), E(A) |
|---|---|---|---|---|---|
| N2 1.50 Å, R=3 | 5,070; 3.13e-5 | 3.4 % (40) | 80 % (4,914) | 17 % (116) | 0.451, 0.446, 0.341 |
| N2 2.50 Å, R=3 | 6,229; 2.06e-4 | ~0 (4) | 98.5 % (6,049) | 1.5 % (176) | 0.555, 0.555, 0.164 |
| Fe2S2 R=3 | 1,518; 1.04e-3 | 99.6 % (1,460) | 0.3 % (52) | 0.1 % (6) | 0.459, 0.213, 0.212 |
| Fe2S2 R=5 | 1,920; 1.08e-3 | 99.6 % (1,864) | 0.1 % (30) | 0.3 % (26) | 0.379, 0.103, 0.101 |

Fraction of available weight expected in the round (replicate 2):

| Case | Actual | Even shot split | Uniform over reachable | Uniform over full sector |
|---|---|---|---|---|
| Fe2S2 R=3, round 3 | 0.810 | 0.811 | 0.811 | 1 |
| Fe2S2 R=5, round 4 | 0.163 | 0.165 | 0.169 | 1 |
| N2 1.50 Å R=3, round 3 | 0.961 | 0.970 | 0.999 | 1 |
| N2 1.50 Å R=5, round 4 | 0.517 | 0.248 | 0.980 | 1 |
| N2 2.50 Å R=3, round 3 | 0.935 | 0.932 | 1.000 | 1 |
| N2 2.50 Å R=5, round 4 | 0.426 | 0.052 | 1.000 | 1 |

Fe2S2 is zero support; N2 at R = 3 is concentration; N2 at R = 5 is concentration plus allocation. These controls are one round ahead and in weight, not energy. Fixed-reference expectations also show a mixed result: at 1e4 and 1e5 shots in N2 the actual law beats uniform by far (0.026 vs 0.87 missing at 1e4, 1.50 Å), so concentration limits only at high budgets.

### 3.5 Fixed-reference or adapted, and depth of evidence

| Conclusion | States | Depth |
|---|---|---|
| Whole-family out-of-reach counts, 1e4-1e8 curves, amplitude bands | Fixed-reference only | Exact for those states; uniform arm agrees (18 rows, \|z\| ≤ 2.2) |
| No-admission floors and add-back | Fixed-reference, actually drawn | Replicates 2-3 |
| Headline out-of-reach sets, add-back energies, S_draw | Adapted | Replicates 2-3 |
| Reach split, probability bands | Adapted | Replicate 2 only |
| π/4 cancellation | Adapted candidates | Replicates 2-3, states only |
| N2 allocation at rounds 4-5 | Adapted | 3 replicates, one round ahead, no energy |
| Uncapped N2 | Adapted | 3 paired replicates, N2 10o, 1e7 only |
| Removal test (§3.6) | Final spaces | Replicate 1 only |
| N2 sector-selection control | Adapted | One trajectory |

Replicates differ by seed but share the FCIDUMP, fixed reference and round-1 sectors, so they measure shot noise, not sensitivity to those choices. Arms and R values within a replicate share a seed.

### 3.6 Removability

FCI-ranked below-cutoff removal, replicate 1, R = 3, at the δ = 0.1 mHa of the equal-energy section. Each cell gives the SDs removed, trial upper bound and re-optimized increase.

| Case | \|S\|, E(S) | Last cutoff passing | First cutoff failing |
|---|---|---|---|
| N2 1.50 Å headline | 8,765; 0.459 | ε=1e-4: 61.8 %, 0.026, 0.026 | ε=3e-4: 79.0 %, 0.187, 0.184 |
| N2 2.50 Å headline | 7,569; 0.557 | ε=1e-4: 57.1 %, 0.022, 0.021 | ε=3e-4: 73.6 %, 0.144, 0.139 |
| Fe2S2 headline | 13,094; 0.460 | ε=3e-4: 37.3 %, 0.077, 0.074 | ε=1e-3: 67.1 %, 0.608, 0.549 |
| N2 1.50 Å uniform | 34,852; 1.433 | ε=1e-4: 90.8 %, 0.029, 0.028 | ε=3e-4: 95.0 %, 0.179, 0.176 |
| N2 2.50 Å uniform | 35,908; 1.313 | ε=1e-4: 91.6 %, 0.028, 0.027 | ε=3e-4: 94.9 %, 0.139, 0.135 |
| Fe2S2 uniform | 58,165; 0.284 | ε=1e-4: 73.2 %, 0.032, 0.031 | ε=3e-4: 84.3 %, 0.167, 0.157 |

No global-optimality claim: the ranking uses FCI, no other sets were tested, and retained-state spin was not measured in this table.

## 4. Your pushback and what it changed

| You asked or objected | What it showed | What changed |
|---|---|---|
| How is the error known to be the seniority cap, and did we try without it? | Floors on every SD of seniority ≤ 6: 0.340 and 0.163 mHa. No N2 10o run had gone without the cap. Run that day: 0.451-0.465 to 0.118-0.142 (1.50 Å), 0.555-0.609 to 0.401-0.454 (2.50 Å), with 8-18 % more SDs | The cap sets the floor; its share of the size gap is not measured at equal error (2026-10-31) |
| How much FCI weight is outside HCI's determinants? | N2: HCI misses the same weight or less with far fewer SDs; its seniority-8 SDs hold nearly all of what the cap excludes. Fe2S2: 1.08e-3, across 323 sectors | HCI's sectors are not ours |
| Why was round 5 missing? | "Allocation has no effect" holds through round 3 only; at N2 round 4 it is 0.517 vs 0.248 and 0.426 vs 0.052 | Readout's allocation row superseded |
| What does "reachable" mean? | A rule per spatial configuration, p < 1e-20. Fe2S2 has a clean gap (4.5e-33 to 1.6e-5); N2 has none, and 97 % of missing SDs have under one expected shot | "Reachable" says little in N2 |
| One rotation at π/4 cannot cancel | Correct: both branches keep 0.707. The zeros come from several routes through several rotations, in amplitudes (ucsf_263). "cos² − sin²" was bad shorthand | Mechanism restated |
| Are HCI's SDs inside A? (parallel session) | Capped N2: no, all outside SDs are seniority 8. Fe2S2: 36 % outside. Uncapped N2: nearly all inside | Uncapped N2's gap is which SDs of A get drawn |
| Similar dimensions but different SDs in Fe2S2? (parallel session) | They share 9,263 SDs holding 0.9979 of the weight; union 18,894 SDs at 0.170 mHa. S has 573 complete configurations, HCI 1,690 with 393 complete; closed under spin HCI is 30,636 SDs at 0.017 mHa | Plain HCI and S are not like for like in spin |
| Better determinants than HCI at matched dimension? (parallel session) | Fails. S beats spin-closed HCI in 0 of 70 cells and N2 HCI in 0 of 46. It survives only in Fe2S2, against HCI that is not pruned, spin-closed or post hoc closed (grown with spin-flip-closed selection: 12 of 24, all of R = 3; 2026-10-31): converged AF 15 of 24 (all below the jump, spin-broken), iterates 6 of 24 | The manuscript's "window" (§7) is fragile |
| Could the π/4 cap be randomized? (parallel session) | State level, configurations with p < 1e-20 / p < 1e-4 of 9,850: as run 399 / 994; fixed 0.99π/4 33 / 939; fixed 0.9π/4 40 / 460; random 0.99-1 π/4 0 / 969; random 0.9-1 π/4 0 / 553 | Random removes exact zeros; the spread must be about 10 % |
| Which hypothesis hurts most, per system, with citations? | §1 and §5.1, with the ranking checked in both add-back orders | Single answer per system |
| A probabilistic cap: cancellation comes from many angles capped at exactly π/4, so cap each at a random value | Your diagnosis holds: 67.6 % of Fe2S2's raw angles exceed π/4, against 1.8 % and 6.0 % in N2. Moving off exact π/4 does the work, and a fixed 0.9 × π/4 does as well as random. Taken literally, a cap of 3π/5 to 7π/5 never binds, since rebuilt angles stay below π/2 | §5.9 and pending experiments entry 5; not run |
| Set the removal cutoff at chemical accuracy | §5.7: pruned N2 is below unpruned HCI; with HCI pruned too, about parity at loose targets at 1.50 Å and larger otherwise (corrected 2026-10-31); Fe2S2 depends on spin | Own-coefficient ranking found to match FCI ranking |
| Assume the cap is fixed: what is left? | §5.2-5.3: a small under-sampled set for energy, tail depth for size, Fe2S2 unchanged | Measured on uncapped runs, not inferred |
| Add HCI outside A and probability sums; pinpoint the dilution; can coverage go; distance to the oracle | §5.4-5.6 | Verdicts in §1 |

## 5. New results

### 5.1 Most hurtful for energy, both add-back orders

| Case | E(S) | Coverage | Probabilistic | Of which zero probability | Compositional |
|---|---|---|---|---|---|
| N2 1.50 Å, R=3 | 0.451 | 0.34 | 0.11 | 0.005 | 0 |
| N2 2.50 Å, R=3 | 0.555 | 0.16 | 0.39-0.40 | 0 | 0 |
| Fe2S2 R=3 | 0.459 | 0.19-0.21 | 0.25-0.27 | 0.245 | 0 |
| Fe2S2 R=5 | 0.379 | 0.09-0.10 | 0.28-0.29 | 0.276 | 0 |

Ranges are the two orders: sectors filled last (E(S) − E(A), then E(A)) and first (E(S ∪ all SDs outside A)). Compositional is 0 because extra SDs cannot raise a variational energy. This holds at 1e7; at 1e6 N2 1.50 Å is already 0.68-0.69 mHa, so probabilistic ties the cap, and below that it leads.

Figures: `experiments/but_why_2026-10-29/figures_2026-10-30/coverage_full_weight.png` (N2's admitted points sit on the built-family plateau, Fe2S2's on its one curve), `composition_below_per_above.png` (N2 above HCI at every cutoff, Fe2S2 overlapping), `coverage_efficiency.png` (N2 far right of HCI, Fe2S2 on it).

![Error of S by cause, in both add-back orders](../../experiments/but_why_2026-10-29/interpretation_2026-10-30/figures/energy_error_by_cause.png)

The uncapped rows use the sectors-last order only; adding every SD outside A was not computed for them.

### 5.2 What the uncapped N2 runs leave

| | 1.50 Å, R=3 | 1.50 Å, R=5 | 2.50 Å, R=3 | 2.50 Å, R=5 | Fe2S2 R=3 | Fe2S2 R=5 |
|---|---|---|---|---|---|---|
| Error of S | 0.118-0.142 | 0.070-0.080 | 0.401-0.454 | 0.156-0.374 | 0.459-0.460 | 0.379-0.380 |
| Sector floor E(A) | 0.0004-0.0013 | 0.0001-0.0004 | 0.003-0.004 | 0.0002-0.0009 | 0.212 | 0.101-0.102 |
| \|S\| | 10,004-10,265 | 10,591-10,888 | 8,203-8,353 | 8,710-9,252 | 13,070-13,134 | 16,358-16,492 |
| HCI at equal or lower energy (fine scan) | 3,644-3,890 | 4,500-4,691 | 2,224-2,316 | 2,392-3,384 | 15,023 | 15,023 |
| \|S\| / HCI | 2.64-2.75 | 2.26-2.42 | 3.54-3.69 | 2.73-3.64 | 0.87 | 1.09-1.10 |
| HCI's SDs not in A (FCI weight) | 4-20 (≤ 9.8e-8) | 0-8 (≤ 3.7e-9) | 0-24 (~0) | 0-24 (~0) | 5,465 (2.8e-4) | 4,331-4,345 (1.1e-4) |
| HCI's SDs not in S | 397-417 | 387-423 | 183-232 | 174-209 | 5,760-5,764 | 4,778-4,789 |
| Error of S plus those SDs | 0.028-0.035 | 0.015-0.017 | 0.034-0.035 | 0.018-0.026 | 0.170-0.171 | 0.148-0.149 |

Fe2S2's ratios use the converged 15,023-SD state, at lower energy than S; on AF paths they are 1.04 and 1.20. Zero probability is gone from uncapped N2: at most 20 SDs, weight ≤ 2.8e-9. Removing the cap barely narrows the gap at 2.50 Å (3.56-3.65× before, 3.55-3.69× after on one scan; "3.6-3.9" does not reproduce). At 1.50 Å the ratio goes from 3.89-4.13× to 2.64-2.75×, each at its own error: mostly HCI growing at the lower error, with the cap's share at equal error about 5-10 % by extrapolation (corrected 2026-10-31).

![Error against size: HCI, S, S pruned, S plus HCI](../../experiments/but_why_2026-10-29/interpretation_2026-10-30/figures/error_against_determinants_hci_and_pruning.png)

Each pruned line starts at its S and ends at 1.6 mHa, with every point solved. No converged HCI state exists across a threshold jump, so the converged lines break there. Fe2S2's black crosses add the 15,023-SD state, which is below S in energy. The green stars are the screen of §5.9, not a run. §5.7 gives the values.

### 5.3 The remaining N2 energy error is a small set

S already holds about 90 % of HCI's SDs. The missing 174-423 SDs are 2-4 % of S, and adding them removes 76-93 % of the error. They are reachable but rarely drawn: median 0.07-0.26 expected shots, against 3.7-6.8 under an exact FCI law at the same sector shots (×16-60). They were identified using HCI, so a run cannot simply add them. Why they get so little probability is open.

### 5.4 Compositional or probabilistic

Sum of probabilities per shot, weighted by shots over all rounds:

| | N2 1.50 Å, R=3 | N2 1.50 Å, R=5 | N2 2.50 Å, R=3 | N2 2.50 Å, R=5 | Fe2S2 R=3 | Fe2S2 R=5 |
|---|---|---|---|---|---|---|
| Important, actual | 0.75 | 0.78-0.79 | 0.82 | 0.81-0.85 | 0.82 | 0.67 |
| Unimportant, actual | 0.25 | 0.21-0.22 | 0.18 | 0.15-0.19 | 0.18 | 0.33 |
| Unimportant, uniform law, same sectors and shots | 0.81 | 0.83 | 0.83 | 0.84-0.85 | 0.24 | 0.41 |
| Unimportant, exact FCI law, same sectors and shots | 0.08 | 0.07 | 0.04 | 0.03-0.04 | 0.08 | 0.15 |
| Median expected shots, SDs S has and HCI lacks: actual / exact | 72-94 / 44-55 | 43-54 / 38-42 | 50-72 / 39-48 | 53-89 / 34-61 | 1,495 / 202-226 | 1,544 / 146-156 |

Fe2S2 probabilities use replicates 2-3. The sums alone point the wrong way: on mass the preparations look like the larger fault, but 0.04 of 1e7 shots is still 400,000 shots, enough to collect the tail under either law. Removing one at a time separates them (replicate 2, R = 3):

| | N2 1.50 Å | N2 2.50 Å | Fe2S2 |
|---|---|---|---|
| Baseline: error, \|S\|, ratio to HCI | 0.142, 10,004, 2.75× | 0.401, 8,353, 3.61× | 0.459, 13,134, 1.04× (AF path) |
| Exact law, same sectors: error at the same shots | 0.031 | 0.024 | 0.213 |
| Exact law: SDs at S's energy, ratio to HCI | ~9,700 (×1.03), 2.7× | ~6,900 (×1.21), 3.0× | ~11,300 (×1.16), 0.90× |
| Prune S by own coefficients to E(S) + 0.01 mHa: SDs, ratio to HCI | 4,546 (×2.2), 1.3× | 3,991 (×2.1), 1.7× | 10,330 (×1.27), 0.82× |

So in N2, probabilistic sets the energy and compositional sets the size. Fe2S2's sectors are not diluted as N2's are: uniform sampling already puts 0.76 of the mass on important SDs.

![Shot probability on unimportant SDs](../../experiments/but_why_2026-10-29/interpretation_2026-10-30/figures/shot_probability_on_unimportant_determinants.png)

### 5.5 Size ladder at S's energy, uncapped N2 and Fe2S2

Each row changes one thing. SDs at S's error, interpolated log-log per seed, mean of two seeds, rounded to the nearest 100. FCI-based diagnostics, and order-dependent, so not causal shares.

| Row | N2 1.50 Å (0.142) | N2 2.50 Å (0.401) | Fe2S2 R=3 (0.459) |
|---|---|---|---|
| HCI, any spin | 3,644 | 2,316 | 12,606 (AF path, ⟨S²⟩ unsaved) |
| Exact FCI draws, no spin completion | ~3,200 | ~2,000 | ~8,400 |
| + spin completion | ~5,100 | ~3,100 | ~10,300 |
| + restricted to A, shots ∝ sector weight | ~4,900 | ~3,100 | ~9,600 |
| + the run's per-sector shots | ~9,700 | ~6,900 | ~11,300 |
| + the run's actual preparations | 10,004 | 8,353 | 13,134 |

The largest step in N2 (×2.0, ×2.2) is the run's per-sector shots: exact PT funds low-weight sectors far deeper than their weight, which fills their tails. This buys energy per shot, not per SD. It is shown only under the exact law, not with real preparations. Better preparations save shots more than SDs: the exact law reaches those capped-run energies at about 3e6, 6e5 and 4e4 shots rather than 1e7.

![Size at S's error, one change per row](../../experiments/but_why_2026-10-29/interpretation_2026-10-30/figures/determinants_at_equal_error_ladder.png)

### 5.6 Coverage verdict and oracle distance

- **Wrong sector choice: discard everywhere.**
- **Too few sectors, uncapped N2: discard at 1e7.** E(A) is at most 1.1 % of the error; HCI's SDs outside A number at most 24, weight ≤ 9.8e-8. Uncapped N2 exists only at 1e7.
- **Too few sectors, Fe2S2: keep.** The floor is 0.212 of 0.459 mHa at R = 3. Adding HCI's outside SDs to A takes 0.212 to 0.091 mHa at 20,117 SDs.

| Case | k | Sectors differing from oracle | 1−W(A) | 1−W(oracle) | E(A) | E(oracle) | Oracle sectors for the same E(A) |
|---|---|---|---|---|---|---|---|
| N2 1.50 Å, R=3 | 125-126 | 0-1 | 1.0-3.4e-7 | 1.0-1.8e-7 | 0.0004-0.0013 | 0.0004-0.0006 | 124-126 |
| N2 1.50 Å, R=5 | 126-127 | 0 | 3.2-9.5e-8 | same | 0.0001-0.0004 | same | 126-127 |
| N2 2.50 Å, R=3 | 118-120 | 1-2 | 0.9-1.1e-6 | 3.4-5.8e-7 | 0.003-0.004 | 0.001-0.002 | 114-115 |
| N2 2.50 Å, R=5 | 121-123 | 0 | 0.6-2.4e-7 | same | 0.0002-0.0009 | same | 121-123 |
| Fe2S2 R=3 | 114 | 11 | 5.06e-4 | 3.86e-4 | 0.212 | 0.193 | 109 |
| Fe2S2 R=5 | 144-145 | 16 | 2.6e-4 | 2.0e-4 | 0.101-0.102 | 0.109-0.111 | 148-149 |

At Fe2S2 R = 5 our sectors beat the weight oracle by 0.007-0.009 mHa, so ranking by FCI weight is not energy-optimal. The true energy-best set is unknown. Fe2S2's gap at lower budgets is at most about 0.035 mHa, at 1e4.

### 5.7 Removal with the cutoff at chemical accuracy

Largest cutoff whose re-optimized energy stays below 1.6 mHa, R = 3, replicates 1-3. Ranking by S's own coefficients, which needs no FCI; FCI ranking agrees within 3 %.

| System | Full S | Pruned per SD: SDs (removed), ⟨S²⟩ | Pruned by whole configurations: SDs (removed), ⟨S²⟩ | Smallest HCI below 1.6 mHa | Pruned vs HCI |
|---|---|---|---|---|---|
| N2 1.50 Å | 8,765-8,828 | 774-779 (91 %), 3e-4 | 1,000-1,006 (89 %), 0 | 1,023, ⟨S²⟩ 6e-4, F 0.999 | Lower: 0.76×; 0.98× is parity |
| N2 2.50 Å | 7,569-7,763 | 818-821 (89 %), 0.004 | 1,057-1,065 (86 %), 0 | 1,502, ⟨S²⟩ 0.020, F 0.996 | Lower: 0.55×, 0.71× |
| Fe2S2 | 13,070-13,134 | 2,891-2,892 (78 %), 0.40, F 0.93 | 3,652 (72 %), 0, F 0.994 | AF 1,640, ⟨S²⟩ 2.57, F 0.29; HF 4,825, ⟨S²⟩ 2.54, F 0.29 | Higher than AF (1.8×, 2.2×); lower than HF (0.60×, 0.76×) |

*Corrected 2026-10-31: the last column prunes S and not HCI. With the same rule on both sides the ratio is 1.0-2.0× (1.01-1.16 at 1.50 Å, 1.08-1.63 at 2.50 Å, 1.08-1.34 in Fe2S2, replicate 2; replicates and parents in `followup_2026-10-30/tables/review_both_sides_pruned_parents.csv`): that closes most of the gap, and is about parity at loose targets at 1.50 Å, but "Lower" here means lower than an unpruned rival, not an advantage. Fe2S2's AF and HF rivals at 1.6 mHa are spin-broken, and its triplet lies at 0.98 mHa.* Without pruning, no run beats HCI: the smallest unpruned S below 1.6 mHa is 6,669-6,847 (N2 1.50 Å, 1e6), 4,138-4,384 (N2 2.50 Å, 1e5) and 9,944-10,212 (Fe2S2, 1e4). Limits: the run must still solve the full S to get the ranking; the cutoff used E_FCI; and 1.6 mHa is a loose target. Tighter, at E(S) + 0.1 mHa on uncapped runs, own-coefficient pruning removes 75 % and 71-72 % per SD (ratio to HCI 0.84-0.85 and 1.06-1.10) or 64-65 % and 62-63 % by whole configurations (1.19-1.21 and 1.40-1.46). At E(S) + 0.01 mHa the ratios rise to 1.26-2.18.

The whole path, R = 3, replicates 1-3, N2 without the seniority cap and Fe2S2 (the table above is capped N2, so its sizes differ):

| System | Error reached (mHa) | Pruned per SD (SDs) | Pruned by whole configurations (SDs) | Smallest HCI at or below that error (SDs) | Pruned size / HCI size, per SD; whole configurations |
|---|---|---|---|---|---|
| N2 1.50 Å | 0.22-0.24 (S + 0.1) | 2,524-2,567 | 3,578-3,661 | 2,957-3,015 | 0.84-0.85; 1.19-1.21 |
| N2 1.50 Å | 0.50 | 1,532-1,566 | 2,100-2,142 | 2,075 | 0.74-0.76; 1.01-1.03 |
| N2 1.50 Å | 0.80 | 1,119-1,132 | 1,528-1,548 | 1,596-1,619 | 0.70-0.71; 0.95-0.97 |
| N2 1.50 Å | 1.60 | 720-726 | 945-950 | 1,023-1,038 | 0.70-0.71; 0.91-0.92 |
| N2 2.50 Å | 0.50-0.55 (S + 0.1) | 2,348-2,374 | 3,102-3,128 | 2,128-2,224 | 1.06-1.10; 1.40-1.46 |
| N2 2.50 Å | 0.80 | 1,420-1,484 | 2,190-2,238 | 1,980 | 0.72-0.75; 1.11-1.13 |
| N2 2.50 Å | 1.20 | 1,009-1,029 | 1,605-1,622 | 1,772 | 0.57-0.58; 0.91-0.92 |
| N2 2.50 Å | 1.60 | 811-814 | 1,192-1,193 | 1,502 | 0.54; 0.79 |
| Fe2S2 | 0.56 (S + 0.1) | 7,682-7,706 | 9,072-9,112 | 11,607 (AF iterate) | 0.66; 0.78-0.79 |
| Fe2S2 | 0.80 | 5,321-5,324 | 7,462 | 9,350 (AF iterate) | 0.57; 0.80 |
| Fe2S2 | 1.20 | 3,624 | 5,182 | 4,098 (AF iterate) | 0.88; 1.27 |
| Fe2S2 | 1.60 | 2,891-2,892 | 3,652 | 1,909 (AF iterate) | 1.51; 1.91 |

So the claim depends on the target, and on pruning one side only (see the correction above). Per SD, pruned S is smaller than unpruned HCI above somewhere between 0.17 and 0.22 mHa at 1.50 Å (at S + 0.03 mHa the ratio is still 1.04-1.07), and above somewhere between 0.55 and 0.8 mHa at 2.50 Å. Spin-closed pruning catches HCI only at looser targets, between 0.5 and 0.8 mHa at 1.50 Å and between 0.8 and 1.2 mHa at 2.50 Å. Neither reaches below S's own error, where HCI keeps going. Fe2S2's HCI column is growth iterates with spin unsaved; converged AF states at these errors have ⟨S²⟩ 1.5-2.6. ⟨S²⟩ of the per-SD midpoints was not measured.

### 5.8 Seniority cap at 14o, and fixed-reference floors after uncapping

Rigorous upper bound on a cap's floor, before the final rotation (after it, capped R = 5 at 1.50 Å is 0.330-0.342 mHa, below the 0.340 floor): delete the left-out seniorities from the FCI vector, renormalize, and take the energy (`cap_bound.py`). Validated at 10o against the solved floors (0.358 vs 0.340, 0.171 vs 0.163).

| Case | Left out | FCI weight | Floor upper bound (mHa) | Headline error for scale (before rotation at 10o 1.50 and 2.50 Å, after it otherwise) |
|---|---|---|---|---|
| 10o, 1.10 Å | Seniority 8, 10 | 1.4e-5 | 0.053 | 0.097 at 1e7 |
| 10o, 1.50 Å | Seniority 8, 10 | 1.1e-4 | 0.358 | 0.451 at 1e7 |
| 10o, 2.50 Å | Seniority 8, 10 | 6.1e-5 | 0.171 | 0.555 at 1e7 |
| 14o, 1.10 Å | Seniority 10 | 3.1e-7 | 0.002 | 0.233 at 1e8 |
| 14o, 1.50 Å | Seniority 10 | 1.9e-6 | 0.011 | 0.446 at 1e8 |
| 14o, 2.50 Å | Seniority 10 | 6.6e-6 | 0.034 | 1.90 at 1e8 |

At 14o the larger limit is the CSF-span screen: it leaves out 7.6e-6 and 5.3e-5 at 1.50 and 2.50 Å, with a 0.05-0.23 mHa floor (negative results D5).

Fixed-reference states cannot reach 5,720 and 5,726 SDs of the uncapped N2 10o space (1.50, 2.50 Å; FCI weight 9.6e-5, 4.5e-4). The lowest root on everything else is 0.229 and 0.549 mHa. So uncapped every-state and uniform arms cannot go below those floors before the rotation, while the headline already sits at 0.118-0.142 and 0.401-0.454. This is the discarded θ = 0 rows (B14, O-33), not the π/4 cap.

### 5.9 Screen of other angle caps (your probabilistic cap)

A screen, not a run: replicate 2 of the D_res > 1e-6 ψ0 arm, R = 3, with its own sectors, per-state shots and ψ0. Only the cap on rebuilt states changes, and round 1 stays as run. Raw angles come from the run's own rebuild path with the cap lifted, and clipping them at π/4 reproduces the stored angles exactly. The as-run rule reproduces the real runs at 1e7. Proposed arms: `docs/unsolved/extensions_and_future_plans/pending_experiments.md`, entry 5. I read your 3π/5 to 7π/5 as π/4 × (3/5 to 7/5), because a cap above π/2 never binds.

Ten draws per rule, two for no cap:

| Rule | Fe2S2 error, 1e7 shots (mHa) | Fe2S2 solve space, 1e7 shots (SDs, mean) | Fe2S2 error, 1e5 shots, allocation scaled (mHa) | N2 1.50 Å error, 1e7 shots (mHa) | N2 2.50 Å error, 1e7 shots (mHa) | Fe2S2 configurations of 9,850 with p = 0 / p < 1e-4 |
|---|---|---|---|---|---|---|
| π/4, as run | 0.459-0.460 | 13,101 | 0.483-0.521 | 0.122-0.173 | 0.269-0.436 | 399 / 994 |
| Random 0.6-1.4 × π/4 | 0.218-0.234 | 14,512 | 0.305-0.421 | 0.103-0.178, one earlier draw 0.688 | 0.239-0.283 | 0 / 764 |
| Random 0.6-1.0 × π/4 | 0.212-0.228 | 14,576 | 0.247-0.371 | 0.108-0.155 | 0.244-0.286 | 0 / 406 |
| Random 0.9-1.0 × π/4 | 0.213-0.237 | 14,507 | 0.356-0.449 | 0.121-0.194, one draw 2.76 | 0.202-0.298 | 0 / 559 |
| Fixed 0.9 × π/4 | 0.214-0.215 | 14,539 | 0.267-0.335 | 0.114-0.155 | 0.246-0.304 | 40 / 460 |
| No cap | 0.283-0.287 | 13,840 | 0.483-0.510 | 0.671-0.694 | 0.333-0.352 | 565 / 4,602 |

![Raw rebuilt angles](../../experiments/but_why_2026-10-29/interpretation_2026-10-30/figures/raw_angle_cumulative_distribution.png)

![Screen of other angle caps](../../experiments/but_why_2026-10-29/interpretation_2026-10-30/figures/angle_cap_screen_error_by_rule.png)

The screen figure also draws the two draws of the first pass, so 12 per rule. They fall inside the table's ranges, except 0.445 and 0.448 mHa for π/4 at N2 2.50 Å, the 0.688 mHa above, and five others that extend a range by at most 0.005 mHa.

- **Fe2S2 reaches about its floor.** Every cap off exact π/4 comes close to the 0.212 mHa on all of A at 1e7, with about 14.5k of A's 14,652 SDs. To go lower it needs more sectors.
- **No information comes back.** 55.4 % of Fe2S2's raw angles exceed even 1.4 × π/4 (median 70°), and the share of shot probability on important SDs stays about 0.82. The gain is reach, not better preparations. At that size S beats plain HCI (15,023 SDs, 0.278 mHa), not spin-closed HCI (0.116 mHa).
- **Randomness itself adds little.** Fixed 0.9 × π/4 matches random, and its 40 exact zeros cost at most about 0.003 mHa here. Random draws can land near a cancellation on a heavy configuration: in the 2.76 mHa draw at N2 1.50 Å, one seniority-2 configuration (2 SDs, |c| = 0.027, FCI weight 1.5e-3) falls from 17 to 0.12 expected shots, and adding it back gives 0.125 mHa.
- **Above π/4 adds nothing here and risks the reference.** Five rotations at 1.4 × π/4 leave amplitude 0.019 on it, against 0.177 at π/4. The screen does not test this, because round 1 stays as run.
- **It partly answers §7 item 10 at 2.50 Å.** One seniority-2 configuration (2 SDs, |c| = 0.0075, FCI weight 1.1e-4, 0.32 expected shots) decides 0.39 against 0.26 mHa under the as-run rule, which makes that row bimodal. Every rule off π/4 removes the upper mode.

Limits: ψ0, admission and allocation are frozen although they would respond to the states; one replicate's angles; 1e5 uses the 1e7 allocation scaled down, and the scaled 1e4 did not reproduce the real runs, so it is left out.

## 6. Corrections to earlier statements

| Statement | Correction |
|---|---|
| Fe2S2 headline is 0.87× HCI (readout) | A grid artefact: 1.04× on AF growth paths, iterates with spin unmeasured. Below the jump plain AF HCI is half even, half odd under spin flip; against HCI grown with spin-flip-closed selection 0.96× (2026-10-31) |
| N2 ratio 3.2-3.6× at 1e7 (readout, my first answer) | Grid lower bounds; a finer scan gives 3.89-4.13× and 3.56-3.65× (corrected 2026-10-31) |
| Uncapped 2.1-2.9× (README), 2.1-3.2× (my answers) | Grid-limited; 2.64-2.75 and 3.54-3.69 at R = 3 |
| N2 ratio stays 2.0-4.3 from 1e4 to 1e7 (readout) | Replicate 1 only; replicate 3 at 1.50 Å is 7.3 and 7.7 at 1e4 and 1e5 |
| Rebuild removes out-of-reach, 4,880 vs 40 SDs (readout) | Family against A. Inside A: 1,000 vs 40 and 1,266 vs 4, overlap 0. It does not cure Fe2S2: 1,700 vs 1,460, overlap 1,300 SDs with 9.35e-4 |
| Allocation has no effect (readout) | Through round 3 only |
| My S + 0.1 mHa pruning ratios at N2 2.50 Å, 1.06-1.07 and 1.40-1.41 | The scan stopped short of that error at replicate 3. On the full HCI grid they are 1.06-1.10 and 1.40-1.46 |
| My hand-read size ladder (§5.5) | Re-interpolated by script: within 3 %, and now rounded the same way everywhere |
| Only the capped study has exports (README) | The uncapped study has them too |
| Follow-up launched with uncommitted changes (README) | `code_diff_at_launch.patch` is empty, so tracked code matched `ba3a2037` |
| My Experiment 1, a 0.99·π/4 cap | Poor choice: it leaves 33 exact zeros and 939 of 9,850 configurations with p < 1e-4, with a typical round-3 state at ~22k shots. Compare random 0.9-1 π/4 with fixed 0.9 π/4 |
| My recommendation implied the cap was untested in real runs | I missed the legacy runs: same Hamiltonian, family and allocation, cap only on ψ_ref's rows, reaching all 8,953 configurations, uniform 0.029 and PT 0.014 mHa at 1e7 against the capped 0.281. Real-run evidence for the fixed family; R = 9, no targeting; the expanding arm stays untested |

## 7. Points not yet addressed

1. **The π/4 rule should be decided before the N2 reruns (screen in §5.9).** It applies to every EN-CSF angle, so changing it later repeats them. It is the largest open Fe2S2 issue, and O-31 was decided on N2 14o evidence only. Proposed test: pending experiments entry 5, about 2 h, not started, and it needs a flag. The legacy runs also show the trade-off: the cap helps at 1e4 (uniform 0.386 vs 0.737 mHa). Status 2026-11-10: the N2 10o and 14o no-cap reruns ran 2026-10-31 to 11-03 with exact π/4 (inventory rows 43-46), and the owner left the rule a pending decision.
2. **The 14o rerun may not be worth its cost.** The cap bound is 0.002-0.034 mHa, and the rerun costs about 2-3 days on the laptop. If the aim is a lower 14o floor, the screen is the lever. If the aim is one consistent method statement, say so in the manuscript. Status 2026-11-10: it ran (inventory rows 45-46).
3. **Fixed-against-expanding will change meaning after uncapping.** Fixed and uniform arms keep a θ = 0 floor that the headline does not have, so the ratio will partly measure the angle reference, not sector choice. The D_res fixed-reference arm isolates this, so it should stay in the 10o rerun.
4. **Manuscript text to revisit** (`docs/manuscript_numerics_2026-10-27/numerics_revised.tex`):
   - "allowed global seniorities are {0,2,4,6}", and every N2 10o number.
   - "fixed-to-expanding ratio 0.95-1.37".
   - Fe2S2 "holds a window of its own": literally true for converged HCI, but those states are spin-broken, and growth iterates, pruned and closed rivals are better (§4).
5. **Frames.** Manuscript QSENSE numbers are after the rotation and HCI is unrotated; everything in this report is before it. Ratios here do not transfer directly. The rotation hits its 20-step limit in every run read here.
6. **Chemical accuracy on Fe2S2 is a weak target.** HCI gets below 1.6 mHa at ⟨S²⟩ ≈ 2.6 and F ≈ 0.29. Any such claim needs ⟨S²⟩ or fidelity beside it.
7. **Runtime was never compared.** Neither was the cost of pruning, which still needs the full S solve. If the paper implies a saving, it needs its own measurement.
8. **10o may be over-budget.** At 1e7 about 99.9 % of shots are repeats, and S is 13-26 % of the space, so the tail and allocation findings may be small-space effects. At 14o the bag is 19-24 % of the admitted states, and none of §5.3-5.5 was computed there.
9. **Allocation depth is untested with real preparations.** A run cannot use sector weights from FCI, but could use the previous round's ψ0 sector weights. That is a candidate rule, not a result.
10. **Why a few hundred N2 SDs are under-sampled** is the main N2 energy question. The only answer so far is partial and from the screen: at 2.50 Å one configuration near a cancellation decides 0.39 against 0.26 mHa (§5.9). 1.50 Å is unexplained.
11. **Single-trajectory items** that support claims: the reach split (replicate 2), the removal table (replicate 1), the N2 sector-selection control (one run).
12. **Same-seed capped and uncapped runs are paired, not nested.** They share round 1 and diverge from round 2 (1.50 Å, replicate 1: 2,893 vs 2,889 SDs), because the CSF list enters the rebuild. Differences are not pure cap effects at the draw level.
13. **The report's HCI grid is coarse** (5 thresholds at N2 10o), which is why ratios moved in §6. A finer grid costs seconds.
14. **Stale files:** `export/`, and the snapshot folders, which keep older versions on purpose. The notebook readout was replaced on 2026-10-31, and `notebooks/but_why.html` regenerated. Everything here, including this report, is uncommitted.
15. **What is sampling adding at this size?** (Raised in the parallel report, §7.1.) S lies inside A, and admission scores whole sectors classically. Uncapped N2 gets a 91-326× lower error on all of A from 1.5-1.8× the SDs; Fe2S2's S is essentially A minus what cannot be reached. A referee could ask this directly. A sector-selected CI baseline with no sampling would answer it, in minutes at 10o, though sampling can only earn its place where A is too large to diagonalize, which 10o cannot show.
16. **Everything is noiseless.** (Parallel report, §7.4.) Exact cancellation needs exact rotations, so on hardware the out-of-reach set may partly refill, along with noise-added determinants.
17. **The fair HCI competitor has not been run.** (Parallel report, §7.5.) Spin-closed HCI here is built after the fact. Growth closed under spin, E + PT2 and optimized orbitals are all untested. The paper also needs a dimension unit: S is 13,134 SDs or 3,067 singlet CSFs.
18. **Fe2S2's angles are saturated.** (Parallel report, §7.3.) 67.6 % sit at the cap, against 1.8 % and 5.9 % in N2. Raw angles are now in §5.9: 55.4 % exceed 1.4 × π/4, so any cap discards their size. The open question is whether a real run confirms the screen.
19. **The headline setting may change without the cap.** (Parallel report, §7.7.) R = 5 against R = 3 gains ×1.7 and ×1.6 uncapped, against ×1.09 and ×1.37 capped. This touches unsolved README #1.
20. **Your request of 2026-10-30 was cut off** at "add the uncapped N2 (14o,10e) to the pending experiments doc, together with". The entry was added alone.

## 8. Next runs

Recommended order: the angle-cap test first (pending experiments entry 5), then the reruns, because every rule off π/4 changes N2 at 2.50 Å. Your decision; nothing has been launched.

Handoff: `docs/handoff_2026-10-30_n2_no_seniority_cap_reruns.md`. N2 10o first with every arm, then 14o, which stops after a measured warm-up on one geometry. It keeps exact π/4 and now asks you to confirm that before launching. UCJ-SQD, HCI and Fe2S2 need no rerun for the seniority cap.

## 9. Data and reproducibility

`experiments/but_why_2026-10-29/interpretation_2026-10-30/`, run from the repo root with `.venv/bin/python`. Solves read the study's cache and write only to `cache/` in that folder.

| Script | Tables | Section |
|---|---|---|
| `xcheck.py`, `derived.py` | printed | 3.1, 6 |
| `order_and_law.py` | `order_check.csv`, `ideal_law.csv` | 5.1, 5.4 |
| `global_law.py` | `global_law.csv` | 5.5 |
| `hci_chem.py`, `hci_fine.py`, `chem_prune.py` | `hci_chem_scan.csv`, `hci_chem_fine.csv`, `chem_prune.csv` | 5.7 |
| `uncapped_left.py`, `uncapped_left2.py` | `uncapped_*.csv`, `hci_uncapped_scan_*.csv` | 5.2, 5.3, 5.5, 5.7 |
| `pinpoint.py`, `fe_last.py` | `pinpoint_*.csv` | 5.2, 5.4, 5.6 |
| `cap_bound.py`, `fixed_ref_floor.py` | printed | 5.8 |
| `fe2s2_prune_path.py`, `prune_path_midpoints.py` | `fe2s2_prune_path.csv`, `prune_path_midpoints.csv` | 5.7 |
| `random_cap_screen.py`, `random_cap_seeds.py`, `random_cap_modes.py`, `raw_angle_histogram.py` | `random_cap_screen.csv`, `random_cap_seeds.csv`, `raw_angle_distribution.csv`, `raw_angle_histogram.csv` | 5.9 |
| `make_figures.py` | `figures/*.png`, `figures/*.html`, from the tables alone | 5.1, 5.2, 5.4, 5.5, 5.9 |

The `.py` files use the session's folder layout: `chem_common.py` holds the read-through cache every solve script loads. §5.5's values are interpolated in `make_figures.py` (`ladder_values`). §5.4's were read by hand from `ideal_law.csv`, `global_law.csv` and `uncapped_law.csv`, and agree with that interpolation.
