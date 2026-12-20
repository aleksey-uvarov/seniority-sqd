# Why HCI reaches comparable energies with fewer determinants than QSENSE (2026-10-30)

> 2026-12-19: the notebook code (`notebooks/but_why_lib.py`, `but_why_views.py`, `but_why_appendix.ipynb`, `test_but_why_lib.py`) and `experiments/but_why_2026-10-29/` cited below left Git; read them with `git show cf8677c80:<path>` (local copies kept). `notebooks/but_why.ipynb` is now the merged notebook; its section 1 shows this investigation's tables, frozen in `notebooks/but_why/first_pass_tables_2026-10-30/`.

A record of one working session: the first results, the owner's pushback, what testing that pushback found, what was corrected, and what is still unaddressed. Nothing here is committed. The manuscript's Discussion has an empty heading, "Why are we not better than HCI?" (`docs/newest_manuscrip.tex:498`); this page holds the material for it.

**Where things are.** Analysis interface: [`notebooks/but_why.ipynb`](../../notebooks/but_why.ipynb), [`notebooks/but_why_lib.py`](../../notebooks/but_why_lib.py), tests in [`test_suite/test_but_why_lib.py`](../../test_suite/test_but_why_lib.py). Data: [`experiments/but_why_2026-10-29/`](../../experiments/but_why_2026-10-29/) (`tables_2026-10-30/`, `followup_2026-10-30/`). Detailed tables, change list and provenance: [`README_2026-10-30.md`](../../experiments/but_why_2026-10-29/README_2026-10-30.md).

**Related pages, same day.** A parallel session wrote [`2026-10-30_why_hci_is_smaller_than_qsense_report.md`](2026-10-30_why_hci_is_smaller_than_qsense_report.md): probability sums, remove-one tests, a size ladder, a finer HCI scan and a bound on the cap at 14o, with its scripts in `experiments/but_why_2026-10-29/interpretation_2026-10-30/`. Where the two pages differ on ratios to HCI, its finer scan is the better value; §6 lists the differences. The reruns are specified in [`handoff_2026-10-30_n2_no_seniority_cap_reruns.md`](../handoff_2026-10-30_n2_no_seniority_cap_reruns.md), not started.

## 1. Summary

1. **N2: HCI is smaller in every comparison, and the reasons are now separated.** The size gap is below-cutoff determinants in what gets sampled. The energy floor was a global seniority cap that N2 10o had carried in every run, never tested without it.
2. **Removing that cap removes the floor.** The error falls in all 12 paired runs: ×3.2-6.0 at 1.50 Å and ×1.3-2.1 at 2.50 Å, for 8-18 % more determinants. It does not close the size gap: at R = 3 HCI stays 2.6-2.7× smaller at 1.50 Å and 3.6-3.7× at 2.50 Å, on the finer HCI scan. *Corrected 2026-10-31 (§10): each ratio is at its run's own error. On one scan the capped ratios are 3.9-4.1× at 1.50 Å and 3.6× at 2.50 Å; the fall at 1.50 Å is mostly HCI growing at the lower error. At 2.50 Å one 2-SD configuration is worth 0.132 mHa.*
3. **Fe2S2: HCI is not clearly smaller, but its determinants are different.** QSENSE's error is about half determinants its preparations cannot reach, and about half sectors not admitted. The unreachable ones come from exact amplitude cancellation at the π/4 angle cap.
4. **"Similar dimensions" in Fe2S2 is misleading.** QSENSE holds 573 whole spatial configurations. HCI at about the same determinant count spreads over 1,690, of which 393 are complete. Closed under spin, HCI's set is 30,636 determinants at 0.017 mHa.
5. **"We find better determinants than HCI at matched dimension" is false as a general claim.** QSENSE beats spin-closed HCI in 0 of 70 cells, and anything in N2 in 0 of 46. It survives only in Fe2S2, against HCI that is not pruned, spin-closed or post hoc closed, mainly below a threshold jump in HCI's growth. *Corrected 2026-10-31 (§10): below that jump the plain states are half even, half odd under spin flip. Against HCI grown with spin-flip-closed selection S wins 12 of 24, all of R = 3 and below that run's jump; against post hoc closures, 0 or 1.*
6. **The largest unaddressed question** (§7.1): if the admitted sectors can be enumerated, what is sampling adding at this size? S lies inside A, so diagonalizing all of A is always lower. What matters is by how much: in uncapped N2 about 100× lower in error, for 1.5-1.8× the determinants.

**How firm these are.** Measured: every number in the tables, as variational energies on stated determinant sets. Exact: the coverage identities, fixed-batch inclusion, and the one-round-ahead conditional expectation. Inferred, not shown: that the 1.50 Å rotation gain is the rotation compensating for the cap (§5.1), that Fe2S2's lower infidelity against plain HCI comes from HCI's spin contamination (§5.9), and the hardware remarks in §7.4.

## 2. Setup and terms

**Systems.** Both have (10e,10o) and 63,504 determinants in the full space.

| System | Orbitals | Seniorities in the headline | Seed sector |
|---|---|---|---|
| N2, cc-pVDZ, 1.50 and 2.50 Å | HF | 0, 2, 4, 6 (the "seniority cap") | Seniority 0 |
| Fe2S2 | CASSCF | 0 to 10 (no seniority cap) | Seniority 10 |

**Runs.** 1e7 shots unless stated, before the final orbital rotation unless stated, replicate 2 unless stated (replicate 1 had no state export). QSENSE solves target S = 0. HCI and every projected-space solve take the lowest root of any spin. No PT2 anywhere.

| Term | Meaning |
|---|---|
| Fully adaptive (headline) | Sector admission at D_res > 1e-6 Ha², ψ0-referenced angles, exact PT allocation, spin targeting |
| Sector selection only | The same admission, shots split evenly over admitted states |
| Adaptive sampling only | Every state from round 1, exact PT allocation |
| Uniform | Every state, even shots, no rounds |
| R | Number of rounds |
| SD | A determinant; "SDs" is a count |
| A | Every SD of a run's final admitted sectors |
| S | The SDs of a run's final solve: what was drawn, closed under spin |
| FCI weight | Σ\|c_d\|² over a set, in the FCI ground state; 1 = the whole state |
| Above or below cutoff | \|c_d\| above or below 1e-3 in the FCI ground state |
| Error | E − E_FCI, in mHa |
| Out of reach | See §5.4 |
| Plain HCI | A converged HCI run as it comes, not closed under spin |
| Pruned HCI | An HCI state's d largest \|c\|, re-diagonalized |
| Spin-closed HCI | Whole configurations of an HCI state, largest weight first, up to d SDs, re-diagonalized |

**Two different caps.** The *seniority cap* is the N2 restriction to seniority ≤ 6. The *angle cap* is the rule that every EN-CSF rotation angle is at most π/4 (bug ledger O-31, owner's decision). Fe2S2 has the angle cap but no seniority cap.

## 3. First results

Nine analyses of existing runs, with 106 projected-space solves and no new sampling. Later changes are marked.

### 3.1 Size at equal energy

| Case | Run | S size (SDs) | S error (mHa) | Smallest HCI at ≤ that error (SDs) | HCI error (mHa) | S size / HCI size |
|---|---|---|---|---|---|---|
| N2 1.50 Å | Fully adaptive | 8,782 | 0.451 | 2,756 | 0.301 | 3.2 |
| N2 1.50 Å | Uniform | 35,063 | 1.589 | 1,596 | 0.794 | 22 |
| N2 2.50 Å | Fully adaptive | 7,763 | 0.555 | 2,152 | 0.520 | 3.6 |
| N2 2.50 Å | Uniform | 35,627 | 1.440 | 2,152 | 0.520 | 17 |
| Fe2S2 | Fully adaptive | 13,134 | 0.459 | 15,023 | 0.278 | 0.87 |
| Fe2S2 | Uniform | 58,155 | 0.283 | 15,023 | 0.278 | 3.9 |

Conclusion: HCI is smaller in all of N2, and in Fe2S2 only without admission. The Fe2S2 headline was left unresolved, because HCI has nothing between 8,206 SDs (0.888 mHa, ⟨S²⟩ 1.53) and 15,023 SDs. *Later: this compares plain HCI with a spin-closed S (§5.8), and shows only the size direction (§5.9). The ratios are also grid-limited: the parallel report's on one finer scan, 3.89-4.13× and 3.56-3.65× for N2 (not recomputed here), and 1.04× for Fe2S2 against unconverged AF growth iterates.*

### 3.2 Coverage: is the FCI weight in the admitted sectors?

| Case | Admitted sectors | Size of A (SDs) | FCI weight outside A | Outside the best same-count choice, built sectors | Outside the best same-count choice, all sectors | Error on all of A (mHa) | Share of S's error (%) |
|---|---|---|---|---|---|---|---|
| N2 1.50 Å | 113 | 13,852 | 1.12e-4 | 1.12e-4 | 4.5e-6 | 0.341 | 76 |
| N2 2.50 Å | 114 | 13,992 | 6.16e-5 | 6.15e-5 | 1.1e-6 | 0.164 | 30 |
| Fe2S2 | 114 | 14,652 | 5.06e-4 | 3.86e-4 | 3.86e-4 | 0.212 | 46 |

Conclusion: in N2 admission does as well as the built sectors allow, and the missing weight is in seniority 8 and 10. In Fe2S2 even the best 114 sectors miss 3.86e-4, and selection adds 1.2e-4. *Later: the N2 claim was confirmed in energy and acted on (§5.1).*

### 3.3 Composition of the solved space

| Case | Set | Size (SDs) | Above cutoff (SDs) | Below cutoff (SDs) | Below-cutoff SDs per above-cutoff SD | Size / smallest FCI-ranked set of equal FCI weight |
|---|---|---|---|---|---|---|
| N2 1.50 Å | S | 8,782 | 772 | 8,010 | 10.4 | 5.7 |
| N2 1.50 Å | HCI | 2,756 | 784 | 1,972 | 2.5 | 1.6 |
| N2 2.50 Å | S | 7,763 | 858 | 6,905 | 8.0 | 6.0 |
| N2 2.50 Å | HCI | 2,152 | 866 | 1,286 | 1.5 | 1.6 |
| Fe2S2 | S | 13,134 | 4,308 | 8,826 | 2.05 | 2.4 |
| Fe2S2 | HCI | 15,023 | 4,489 | 10,534 | 2.35 | 2.3 |

Conclusion: in N2 this is the size gap, with about the same above-cutoff SDs and 4-5× as many below. Fe2S2 shows no excess. In the uniform arm, 76 % (1.50 Å) and 54 % (2.50 Å) of the N2 solve space is at or below |c_FCI| = 1e-12, against 1.6 % and 2.5 % in the headline. *Corrected 2026-10-31 (§10): the geometries do not differ; at 1e-9 it is 75 % at both.*

### 3.4 What fixed-reference states can reach, at 1e7 shots split evenly

| Case | Out of reach (SDs) | Their FCI weight | Expected SDs above / below cutoff, actual states | Expected SDs above / below cutoff, uniform in each sector | Shots above cutoff, actual / uniform (%) |
|---|---|---|---|---|---|
| N2 1.50 Å | 4,880 | 9.6e-5 | 721 / 34,270 | 772 / 56,180 | 7.5 / 1.3 |
| N2 2.50 Å | 4,886 | 4.45e-4 | 806 / 34,950 | 882 / 56,070 | 7.5 / 1.5 |
| Fe2S2 | 3,500 | 1.06e-3 | 4,367 / 53,780 | 4,590 / 58,910 | 9.9 / 6.6 |

Conclusion: the formula reproduces the real uniform runs (18 rows, |z| ≤ 2.2). N2 preparations concentrate; Fe2S2's barely do (§7.3).

### 3.5 Round 3, predicted from each run's history (R = 3)

| Case | FCI weight still available | Fraction expected collected, actual | Same states, even shot split | Uniform over reachable SDs | New below-cutoff SDs: actual | Even split | Uniform over reachable |
|---|---|---|---|---|---|---|---|
| N2 1.50 Å | 8.9e-4 | 0.961 | 0.970 | 0.999 | 5,691 | 6,524 | 10,860 |
| N2 2.50 Å | 2.9e-3 | 0.935 | 0.932 | 1.000 | 4,696 | 5,711 | 10,700 |
| Fe2S2 | 5.5e-3 | 0.810 | 0.811 | 0.811 | 5,985 | 6,043 | 6,056 |

Conclusion: Fe2S2 is limited by reach, not concentration. Realized rounds match the prediction (102 comparisons, |z| ≤ 2.9). Allocation changed no weight, only the below-cutoff count. *Later: that holds through round 3 only (§5.3).*

### 3.6 Adding missing determinants back and re-diagonalizing

| Case | Error of S (mHa) | Out-of-reach SDs added | Their FCI weight | Error after (mHa) | Other SDs of A added | Their FCI weight | Error on all of A (mHa) |
|---|---|---|---|---|---|---|---|
| N2 1.50 Å | 0.451 | 40 | 1.1e-6 | 0.446 | 5,030 | 3.0e-5 | 0.341 |
| N2 2.50 Å | 0.555 | 4 | 1e-34 | 0.555 | 6,225 | 2.1e-4 | 0.164 |
| Fe2S2, R = 3 | 0.459 | 1,460 | 1.04e-3 | 0.213 | 58 | 4.6e-6 | 0.212 |
| Fe2S2, R = 5 | 0.379 | 1,864 | 1.07e-3 | 0.103 | 56 | 4.5e-6 | 0.101 |

Conclusion: in Fe2S2 almost all of the gap between S and A is out of reach. In N2 2.50 Å it is reachable SDs not drawn.

### 3.7 Scaling angles by 0.99, on rebuilt states

| Case | Rebuilt states, per round | Angles | Angles at exactly π/4 | Unreachable configurations | After scaling capped angles | After scaling the others |
|---|---|---|---|---|---|---|
| N2 1.50 Å | 662 | 5,482 | 99 | 2 | 1 | 2 |
| N2 2.50 Å | 663 | 5,484 | 326 | 7 | 4 | 7 |
| Fe2S2 | 713 | 4,256 | 2,877 | 399 | 33 | 399 |

Conclusion: the Fe2S2 unreachable configurations are caused at the state level by angles at exactly π/4. *Later: the explanation of the mechanism was loose (§5.5).*

### 3.8 Removing low-amplitude determinants from S (replicate 1, FCI-ranked, \|c_d\| > 1e-4 kept)

| Case | Run | Size before (SDs) | Size after (SDs) | Removed (%) | FCI weight removed | Energy increase (mHa) |
|---|---|---|---|---|---|---|
| N2 1.50 Å | Fully adaptive | 8,765 | 3,351 | 62 | 7.2e-6 | +0.026 |
| N2 2.50 Å | Fully adaptive | 7,569 | 3,246 | 57 | 7.6e-6 | +0.021 |
| Fe2S2 | Fully adaptive | 13,094 | 10,522 | 20 | 6.9e-6 | +0.009 |
| N2 1.50 Å | Uniform | 34,852 | 3,223 | 91 | 8.2e-6 | +0.028 |
| N2 2.50 Å | Uniform | 35,908 | 3,023 | 92 | 1.1e-5 | +0.027 |
| Fe2S2 | Uniform | 58,165 | 15,562 | 73 | 4.0e-5 | +0.031 |

### 3.9 Repetition (replicate 1)

Shots per distinct drawn SD: N2 1.50 Å 1,500 (fully adaptive) and 381 (uniform); N2 2.50 Å 1,741 and 363; Fe2S2 783 and 178. No energy conclusion was drawn.

## 4. The owner's pushback, and what it changed

| # | Owner's point | Finding | Outcome |
|---|---|---|---|
| 1 | The tables have no units | True of the chat and of the notebook | Units in headers; a legend in the notebook and README |
| 2 | How do you know the error is the seniority cap? | The first report had weight evidence and a floor, but no energy test | Confirmed in energy (§5.1) |
| 3 | Did we try without it? Adaptive admission should make it unnecessary, and the states are easy to build | Never tried on N2 10o. The owner was right | Floor gone; error ×1.3-6.0 lower (§5.1) |
| 4 | Give the FCI weight outside HCI's determinants too | Missing from the coverage analysis | Added (§5.2) |
| 5 | Why no round 5 companion? | Fe2S2 existed but was not shown; N2 had no export | Done, and it **corrected a conclusion** on allocation (§5.3) |
| 6 | You never defined "reachable"; there must be a threshold | The rule existed, but neither its reason nor its sensitivity was given | Defined; clean gap in Fe2S2, none in N2 (§5.4) |
| 7 | Isn't π/4 the guarantee not to kill determinants? And why would squares matter, when interference is in amplitudes? | The owner was right on both counts. π/4 protects one rotation, and the first report's "cos² − sin²" read like probabilities | Corrected, with real paths from a real state (§5.5) |
| 8 | Re-run everything without the seniority cap, later; maybe randomize the angle cap | Rerun not started. Randomizing works at the state level, and only with about 10 % spread | §5.6, §7.7 |
| 9 | Are HCI's determinants a strict subset of A? | No when capped and in Fe2S2; yes or nearly in uncapped N2 | §5.7 |
| 10 | Similar dimensions but different SDs in Fe2S2 | True, and the dimensions turn out not to be like for like | §5.8 |
| 11 | How to improve the comparison, and how to falsify "better determinants at matched dimension"? Then: deepen the test | The claim fails | §5.9 |

## 5. New results

### 5.1 The seniority cap

**In energy.** The solves are variational, so the lowest root on every SD of seniority ≤ 6 is a floor no capped run can go below before the final rotation (R = 3; after it, capped R = 5 at 1.50 Å is 0.330-0.342 mHa):

| Case | Space | Size (SDs) | FCI weight outside | Error (mHa) |
|---|---|---|---|---|
| N2 1.50 Å | A | 13,852 | 1.12e-4 | 0.341 |
| N2 1.50 Å | Every SD of seniority ≤ 6 (floor) | 56,952 | 1.12e-4 | 0.340 |
| N2 1.50 Å | A + every SD of seniority 8, 10 | 20,404 | 9.5e-8 | 0.0004 |
| N2 1.50 Å | Largest-weight 113 sectors, any seniority (8 of them seniority 8, 10) | 14,012 | 4.5e-6 | 0.016 |
| N2 2.50 Å | A | 13,992 | 6.16e-5 | 0.164 |
| N2 2.50 Å | Every SD of seniority ≤ 6 (floor) | 56,952 | 6.14e-5 | 0.163 |
| N2 2.50 Å | A + every SD of seniority 8, 10 | 20,544 | 1.4e-7 | 0.0005 |
| N2 2.50 Å | Largest-weight 114 sectors, any seniority (6 of them seniority 8, 10) | 14,112 | 1.1e-6 | 0.004 |

**The run.** A new study, identical to the headline except for `senset` and `sector_step`, 3 replicates, in its own sweep root. A companion capped study reproduced all 8 recorded runs exactly: same sampled SDs, byte-identical round history, energy difference 0.

| Case | R | Seniorities | Size of S (SDs) | Error before rotation (mHa) | Error after rotation (mHa) | Seniority 8, 10 sectors admitted, of 46 | Error on all of A (mHa) | S size / HCI size at ≤ that error |
|---|---|---|---|---|---|---|---|---|
| N2 1.50 Å | 3 | ≤ 6 | 8,765-8,828 | 0.451-0.465 | 0.357-0.372 | 0 | 0.341 | 3.18-3.20 |
| N2 1.50 Å | 3 | all | 10,004-10,265 | 0.118-0.142 | 0.117-0.137 | 12-13 | 0.0004-0.0013 | 2.15-2.69 |
| N2 1.50 Å | 5 | ≤ 6 | 9,119-9,196 | 0.414-0.425 | 0.330-0.342 | 0 | 0.340-0.341 | 3.31-3.34 |
| N2 1.50 Å | 5 | all | 10,591-10,888 | 0.070-0.080 | 0.069-0.080 | 13 | 0.0001-0.0004 | 2.21-2.28 |
| N2 2.50 Å | 3 | ≤ 6 | 7,569-7,763 | 0.555-0.609 | 0.433-0.486 | 0 | 0.164 | 3.52-3.61 |
| N2 2.50 Å | 3 | all | 8,203-8,353 | 0.401-0.454 | 0.278-0.330 | 5-6 | 0.003-0.004 | 2.89-2.95 |
| N2 2.50 Å | 5 | ≤ 6 | 7,680-8,118 | 0.323-0.532 | 0.313-0.411 | 0 | 0.164 | 2.81-3.57 |
| N2 2.50 Å | 5 | all | 8,710-9,252 | 0.156-0.374 | 0.146-0.252 | 8 | 0.0002-0.0009 | 2.55-3.15 |

- Admission does the filtering: at most 13 of the 46 extra sectors, with 1.2-4.6 % of the shots at R = 3.
- They first enter in round 3 in all 12 runs, as expected: H changes seniority by at most 4, so a seniority 0 seed gives seniority 8 no residual before then.
- The cap set the energy floor. Its share of the size gap at equal error is unmeasured: about 5-10 % at 1.50 Å by extrapolation, none at 2.50 Å (§10). S still has 11.7-12.0 (1.50 Å) and 8.4-8.6 (2.50 Å) below-cutoff SDs per above-cutoff SD. At 2.50 Å most of the error is still inside A.
- **The last column is limited by the coarse HCI grid.** On the finer scan (`interpretation_2026-10-30/uncapped_hci_gap.csv`, recomputed here) uncapped R = 3 is 2.64-2.75 (1.50 Å) and 3.54-3.69 (2.50 Å), and R = 5 is 2.26-2.42 and 2.73-3.64. So at 2.50 Å removing the cap barely narrows the gap. *Corrected 2026-10-31 (§10): on one scan, each at its own error, 3.89-4.13 to 2.64-2.75 at 1.50 Å, R = 3, mostly HCI growing at the lower error; 3.56-3.65 to 3.55-3.69 at 2.50 Å. Within the ×1.3-2.1 at 2.50 Å, one configuration is worth 0.132 mHa.*
- At 1.50 Å the final rotation's gain nearly disappears without the cap (about 0.09 to under 0.01 mHa at R = 3), which suggests the rotation was partly compensating for the cap. At 2.50 Å it stays about 0.12 mHa.

### 5.2 FCI weight outside HCI's determinants

HCI is the grid state matched to the headline's energy. For QSENSE, the sector columns describe A.

| Case | Set | Size (SDs) | Error (mHa) | FCI weight outside the set | Sectors it has SDs in | SDs of those whole sectors | FCI weight outside those sectors |
|---|---|---|---|---|---|---|---|
| N2 1.50 Å | HCI | 2,756 | 0.301 | 1.20e-4 | 116 | 14,372 | 3.8e-6 |
| N2 1.50 Å | QSENSE S | 8,782 | 0.451 | 1.43e-4 | 113 | 13,852 | 1.12e-4 |
| N2 2.50 Å | HCI | 2,152 | 0.520 | 2.61e-4 | 86 | 10,712 | 5.2e-5 |
| N2 2.50 Å | QSENSE S | 7,763 | 0.555 | 2.68e-4 | 114 | 13,992 | 6.2e-5 |
| Fe2S2 | HCI | 15,023 | 0.278 | 1.08e-3 | 323 | 39,792 | 1.5e-5 |
| Fe2S2 | QSENSE S | 13,134 | 0.459 | 1.55e-3 | 114 | 14,652 | 5.1e-4 |

In N2, HCI misses the same weight or less with 3.2-3.6× fewer SDs, and it reaches seniority 8 by itself (at 1.50 Å, 156 SDs carrying 1.05e-4). In Fe2S2 it spreads about 47 SDs per sector over 323 sectors, where QSENSE takes 114 nearly whole.

### 5.3 Round 5

Replicate 2 at R = 5, 2e6 shots per round. "Available" is FCI weight in the round's admitted sectors not yet collected. N2 required the new runs with the export.

| Case | Round | FCI weight available | Of it out of reach (%) | Fraction expected collected, actual | Same, even shot split | New above-cutoff SDs expected | New below-cutoff SDs expected |
|---|---|---|---|---|---|---|---|
| N2 1.50 Å | 3 | 9.1e-4 | 0.1 | 0.947 | 0.955 | 124 | 5,625 |
| N2 1.50 Å | 4 | 5.3e-5 | 2 | **0.517** | **0.248** | 6 | 627 |
| N2 1.50 Å | 5 | 2.4e-5 | 4.5 | 0.148 | 0.090 | 0 | 219 |
| N2 2.50 Å | 3 | 2.9e-3 | 0 | 0.931 | 0.930 | 213 | 4,314 |
| N2 2.50 Å | 4 | 2.1e-4 | 0 | **0.426** | **0.052** | 8 | 502 |
| N2 2.50 Å | 5 | 6.5e-5 | 0 | 0.107 | 0.031 | 1 | 196 |
| Fe2S2 | 3 | 5.5e-3 | 19 | 0.809 | 0.810 | 884 | 5,966 |
| Fe2S2 | 4 | 1.3e-3 | 83 | 0.163 | 0.165 | 32 | 3,103 |
| Fe2S2 | 5 | 1.1e-3 | 99 | 0.006 | 0.009 | 0 | 257 |

Allocation matters in N2's late rounds. Rounds 4 and 5 bring almost no above-cutoff SDs anywhere. By round 5, 99 % of what is left in Fe2S2 is out of reach. Prediction against realized rounds, N2 R = 5, 3 replicates: 48 comparisons, |z| ≤ 2.33.

### 5.4 What "reachable" means

The rule is per spatial configuration, because spin completion brings a whole configuration from any one drawn member. Take the largest per-shot probability of any SD of the configuration, in any preparation the run funded, in any round. **Out of reach: that value is below 1e-20.** Reachable: every other SD of A. The 1e-20 is a numerical floor separating roundoff (p near 1e-34) from real probability, not a budget threshold. "Expected shots" below sums shots × p over the funded preparations and over the configuration.

| Case | SDs of A not in S | Their FCI weight | Out of reach (SDs) | Largest p out of reach (per shot) | Smallest p reachable (per shot) | Reachable, < 1 expected shot (SDs) | Their FCI weight | Reachable, ≥ 1 expected shot (SDs) | Their FCI weight |
|---|---|---|---|---|---|---|---|---|---|
| N2 1.50 Å, R = 3 | 5,070 | 3.13e-5 | 40 | 3.1e-33 | 1.9e-17 | 4,914 | 2.50e-5 | 116 | 5.2e-6 |
| N2 2.50 Å, R = 3 | 6,229 | 2.06e-4 | 4 | 4.0e-21 | 4.9e-19 | 6,049 | 2.03e-4 | 176 | 3.1e-6 |
| Fe2S2, R = 3 | 1,518 | 1.04e-3 | 1,460 | 4.5e-33 | 1.6e-5 | 52 | 3.6e-6 | 6 | 1.1e-6 |
| Fe2S2, R = 5 | 1,920 | 1.08e-3 | 1,864 | 4.5e-33 | 5.5e-8 | 30 | 1.2e-6 | 26 | 3.3e-6 |

Fe2S2 has a clean gap, so the threshold does not matter anywhere below 5.5e-8 (the gap's upper edge over all runs; at 1e-4 the counts differ, 1,512 against 1,460 SDs). N2 has none, and 97 % of its missing SDs get less than one expected shot, so there "reachable" means "not exactly zero, but mostly not at 1e7 shots".

### 5.5 The π/4 cancellation

One rotation at π/4 kills nothing: cos = sin = 1/√2 ≈ 0.707, and both branches survive. Seniority 8 sectors have one rotation, and none of their 62 candidate states has a zero. With two or more pairs, a state comes from a sequence of rotations, so several routes reach the same pair configuration. Their amplitudes add, and only the sum is squared.

Example: Fe2S2 `ucsf_263`, seniority 6, round 2. Pairs start on orbitals 4 and 6, with 7 and 9 empty. Rotations in order: 6→9 (+π/4), 6→7 (−π/4), 4→7 (+π/4), 4→9 (−π/4). Two routes end with pairs on 4 and 7:

| Route | Steps | Factors | Amplitude |
|---|---|---|---|
| A | The pair on 6 stays, moves to 7; the pair on 4 stays | cos · sin · cos = 0.707 × (−0.707) × 0.707 | −0.3536 |
| B | 6→9, then 4→7, then 9→4 | Three moves, each of size 0.707 | +0.3536 |
| Sum | | | 0, so p = 0 for all 20 SDs of this configuration |

With every angle of size φ the sum is −sin φ (cos²φ − sin²φ) = −sin φ cos 2φ, zero at exactly π/4. Those squares are products of amplitudes from two different rotations along one route, not probabilities. At 0.99 × π/4 the amplitude is −0.011, so p = 1.2e-4. The same two routes add for pairs on 7 and 9, giving p = 0.50.

| Rotations | Angles | Candidate states with a zero | Without |
|---|---|---|---|
| 1 | Any | 0 | 62 |
| 4 | All at π/4 | 153 | 34 |
| 4 | Some not | 0 | 209 |
| 9 | All at π/4 | 43 | 13 |
| 9 | Some not | 16 | 138 |
| 16 | All at π/4 | 1 | 0 |
| 16 | Some not | 7 | 37 |

So the cap protects each single rotation, and also puts many angles on exactly the same size (2,877 of 4,256 in Fe2S2), which is what lets routes cancel exactly. Signs and rotation order decide whether a given state cancels. *Corrected 2026-10-31 (§10):* 33 of the 399 cases (per round, candidate and configuration; 323 distinct) stay unreachable at every common scaling tried, 0.3 to 0.99, consistent with routes of equal size and opposite sign (shown on `ucsf_429`). No fixed cap at or below π/4 removes them, and all 33 stay up to 1.05 × π/4; at frozen allocation all zeros together cost at most about 0.003 mHa. The other 366 vanish only at exactly π/4.

### 5.6 A random angle cap, states only

Fe2S2 rebuilt candidates, replicate 2, with each angle clipped to the new cap. No sampling and no energies. 9,850 configurations, counted per round.

| Cap | Configurations with p < 1e-20 per shot | With p < 1e-4 per shot |
|---|---|---|
| π/4, as run | 399 | 994 |
| Fixed 0.99 × π/4 | 33 | 939 |
| Fixed 0.9 × π/4 | 40 | 460 |
| Random per angle, 0.99-1 × π/4 | 0 | 969 |
| Random per angle, 0.9-1 × π/4 | 0 | 553 |

A random per-angle cap removes every exact zero; a fixed lower cap does not. A typical round-3 state gets about 22,000 shots, so p < 1e-4 means about 2 expected shots or fewer: a 1 % jitter removes the zeros only in name.

### 5.7 Is HCI's set inside A?

| Case | Run | R | Size of A (SDs) | HCI size (SDs) | HCI SDs outside A | Their FCI weight | HCI error (mHa) | HCI error on its SDs inside A (mHa) |
|---|---|---|---|---|---|---|---|---|
| N2 1.50 Å | Capped | 3 | 13,852 | 2,756 | 156 | 1.05e-4 | 0.301 | 0.610 |
| N2 2.50 Å | Capped | 3 | 13,992 | 2,152 | 96 | 5.5e-5 | 0.520 | 0.655 |
| N2 1.50 Å | No cap | 3 | 15,532 | 3,784 | 20 | 9.8e-8 | 0.120 | 0.120 |
| N2 1.50 Å | No cap | 5 | 15,792 | 4,785 | 0 | 0 | 0.063 | 0.063 |
| N2 2.50 Å | No cap | 3 | 14,832 | 2,836 | 0 | 0 | 0.225 | 0.225 |
| N2 2.50 Å | No cap | 5 | 15,344 | 3,626 | 0 | 0 | 0.124 | 0.124 |
| Fe2S2 | As run | 3 | 14,652 | 15,023 | 5,465 | 2.8e-4 | 0.278 | 0.398 |
| Fe2S2 | As run | 5 | 18,412 | 15,023 | 4,331 | 1.1e-4 | 0.278 | 0.321 |

Every outside SD in capped N2 has seniority 8. Without the cap, across all replicates, at most 40 are outside (FCI weight ≤ 1.7e-7), so in uncapped N2 sector admission is not what separates QSENSE from HCI: the gap is which SDs of A get drawn. Fe2S2 is a real difference in sector choice.

### 5.8 Fe2S2: same size, different determinants

| Set | Size (SDs) | FCI weight | Above-cutoff SDs | Error (mHa) |
|---|---|---|---|---|
| QSENSE S | 13,134 | 0.9985 | 4,308 | 0.459 |
| HCI | 15,023 | 0.9989 | 4,489 | 0.278 |
| In both | 9,263 | 0.9979 | 4,249 | 0.567 |
| Only QSENSE | 3,871 | 5.2e-4 | 59 | |
| Only HCI | 5,760 | 9.9e-4 | 240 | |
| Union | 18,894 | | | 0.170 |

They agree where the weight is and differ at low seniority:

| Seniority | FCI weight | QSENSE (SDs) | HCI (SDs) | In both (SDs) |
|---|---|---|---|---|
| 10 | 0.907 | 252 | 252 | 252 |
| 8 | 0.079 | 5,880 | 5,919 | 5,713 |
| 6 | 0.014 | 5,820 | 7,694 | 2,943 |
| 4 | 2.4e-4 | 1,182 | 1,158 | 355 |

Of the SDs only HCI has, 286 are out of reach for QSENSE. They hold 7.1e-4 of the 9.9e-4 FCI weight and 193 of the 240 above-cutoff SDs. Adding just those to S gives 13,420 SDs at 0.292 mHa, close to HCI's 0.278 (not spin-closed, and it uses HCI's knowledge of which to add).

**The dimensions are not like for like.**

| | QSENSE S | HCI |
|---|---|---|
| Size (SDs) | 13,134 | 15,023 |
| Spatial configurations | 573 | 1,690 |
| Complete configurations | 573 | 393 |
| Singlet CSFs | 3,067 | Not closed, so none |
| ⟨S²⟩ | ≈ 0 | 0.03 |

Closed under spin, HCI's set becomes 30,636 SDs at 0.017 mHa. The N2 gap survives the same closure, so it is real: S stays 1.9-3.0× larger than closed HCI at equal energy (on the coarse grid, so a lower bound).

### 5.9 Falsifying "better determinants at matched dimension"

**Across all 70 headline cells** (1e4-1e7 shots, R = 3 and 5, every replicate). Cells in which S has lower energy than the rival at S's own dimension. Crediting S with its after-rotation energy changes no count.

| Rival at our dimension | N2 capped (34 cells) | N2 no cap (12 cells) | Fe2S2 (24 cells) |
|---|---|---|---|
| Converged HCI run, AF seed | Not run | Not run | 15 |
| Growth iterate, AF seed | Not run | Not run | 6 |
| Converged HCI run, HF seed | 0 | 0 | 24 |
| Growth iterate, HF seed | No data | No data | 24 |
| Pruned HCI, AF seed | Not run | Not run | 0 |
| Pruned HCI, HF seed | 0 | 0 | 1 (grid effect) |
| Spin-closed HCI, either seed | 0 | 0 | 0 |

In N2 the error is 3.8-92× plain HCI's when capped, and 15-58× without the cap. That is the same gap as §3.1, measured in error instead of size. The 15 Fe2S2 wins over converged AF runs all sit below HCI's threshold jump to 15,023 SDs, where those runs are spin-broken (⟨S²⟩ ≈ 1.5). The 24 HF wins are not like for like: QSENSE's Fe2S2 runs start in seniority 10. *Corrected 2026-10-31 (§10): below the jump the AF runs' amplitudes sit on one Néel image, and the Fe2S2 "HF" seed is the aufbau determinant in FCIDUMP order, 11.2 Ha above FCI, not Hartree-Fock.*

**Fe2S2 by condition, AF seed** (errors in mHa; ranges are the 3 replicates):

| Shots | R | Our size (SDs) | QSENSE | Converged HCI | HCI iterate | HCI pruned | HCI spin-closed |
|---|---|---|---|---|---|---|---|
| 1e4 | 3 | 9,944-10,212 | 0.602-0.618 | 0.888 | 0.690 | 0.252 | 0.349 |
| 1e4 | 5 | 14,350-14,486 | 0.418-0.426 | 0.888 | 0.316 | 0.136 | 0.119 |
| 1e5 | 3 | 12,100-12,262 | 0.479-0.491 | 0.888 | 0.531 | 0.154 | 0.207 |
| 1e5 | 5 | 15,624-15,706 | 0.393-0.395 | 0.273 | 0.273 | 0.073 | 0.091 |
| 1e6 | 3 | 12,930-12,946 | 0.463-0.465 | 0.888 | 0.439 | 0.147 | 0.177 |
| 1e6 | 5 | 16,114-16,278 | 0.384-0.387 | 0.273 | 0.253 | 0.069 | 0.079 |
| 1e7 | 3 | 13,070-13,134 | 0.459-0.460 | 0.888 | 0.439 | 0.145 | 0.170 |
| 1e7 | 5 | 16,358-16,492 | 0.379-0.380 | 0.273 | 0.251 | 0.067 | 0.076 |

**The determinants themselves**, in the ground state on S + rival, no FCI involved. P is the chance that an SD only S has carries a larger coefficient than one only the rival has (0.5 = even). Swaps exchange 1,000 SDs at fixed size (spin-closed rows: whole configurations, about 1,000 SDs).

| Case | Rival | P | S's error, then with 1,000 of the rival's (mHa) | Rival's error, then with 1,000 of S's (mHa) |
|---|---|---|---|---|
| Fe2S2, R = 3 | AF, pruned | 0.45 | 0.459, then 0.199 | 0.278, then 0.196 |
| Fe2S2, R = 5 | AF, pruned | 0.55 | 0.379, then 0.137 | 0.222, then 0.150 |
| Fe2S2, R = 3 | AF, spin-closed | 0.07 | 0.459, then 0.215 | 0.170, then 0.168 |
| Fe2S2, R = 5 | AF, spin-closed | 0.07 | 0.379, then 0.128 | 0.078, then 0.073 |
| N2 1.50 Å, no cap | HF, pruned | 0.04 | 0.142, then 0.006 | 0.0015, then 0.0021 |
| N2 2.50 Å, no cap | HF, pruned | 0.04 | 0.401, then 0.005 | 0.0019, then 0.0030 |

Against plain HCI in Fe2S2 the sets are different rather than worse in rank (P 0.45-0.55, dominated by near-zero SDs; above |c_d| = 1e-3 the rival has 4-7× more exclusive SDs): each improves the other, and 300 of HCI's SDs already bring S to 0.273 mHa, below that HCI's 0.278. Against spin-closed HCI, and in N2, S is close to dominated.

**What can still be said** (rewritten 2026-10-31, §10). Fe2S2 only. In energy: below every converged HCI run no larger than S that was tested at R = 3, plain or grown with spin-flip-closed selection (12 of 24 cells), all below the grown run's jump (4-6 % below it at 1e6-1e7, 11-27 % at 1e4-1e5; at 1e7, 13,134 SDs at 0.459 mHa against 13,706 at 0.323), and not at R = 5. In fidelity: lower infidelity than plain AF-seeded HCI no larger than S (1.7e-3 against 0.57 at R = 3; 1.5e-3 against 6.6e-3 at R = 5) and than the spin-flip closure (at 1e7, 3-7× lower), with exact spin. In energy S loses to post hoc closures, iterates, pruned and spin-closed HCI. In infidelity it beats HCI pruned to S's size (6.6e-3, 4.3e-3) and loses only to spin-closed HCI (3.3e-4, 1.3e-4).

**Pass or fail for future runs.** A run supports the claim only if it beats all rival rows in every replicate. QSENSE's best case in Fe2S2 sets the bar: S plus every out-of-reach SD is 14,594 SDs at 0.213 mHa, against HCI at that size of 0.278 mHa (pruned) and 0.116 mHa (spin-closed). So a cap fix could beat plain HCI, but even this best case does not beat spin-closed HCI. That 0.213 mHa is the energy of a space, not a prediction for a run.

**Limits.** Pruned and spin-closed rivals come from HCI runs up to 2× larger, so this compares final sets, not the cost of finding them. Iterates are unconverged. N2 1.10 Å and 14o are not tested, and uncapped N2 exists only at 1e7.

### 5.10 Per sector: is missing mass the whole story?

The owner asked for each kept sector's squared overlap between the QSENSE state and the FCI state projected onto that sector, paired with the probability on important SDs, plus the expected energy change of the sector. The owner expected the same answer as before, too little mass on important SDs. That holds for Fe2S2 and only partly for N2.

F_s is that overlap with signs counted. Classical F compares probabilities only, so F_s ≤ classical F, and sampling sees only the classical one. Missing energy is the first-order sum over a kept sector's SDs outside the final space, using the final ψ0.

R = 3, 1e7 shots, replicate 2, N2 without the seniority cap:

| Case | Kept sectors | F_s, weighted by FCI weight | Classical F, weighted by FCI weight | Important mass, shot-weighted: actual / exact law / uniform | Missing energy (mHa) | Of which out of reach (mHa) | Of which in sectors with ≥ 90 % of the exact-law mass (mHa) |
|---|---|---|---|---|---|---|---|
| N2 1.50 Å | 125 | 0.857 | 0.887 | 0.75 / 0.92 / 0.19 | 0.142 | 0 | 0.081 |
| N2 2.50 Å | 120 | 0.372 | 0.744 | 0.82 / 0.96 / 0.17 | 0.403 | 0 | 0.286 |
| Fe2S2 | 114 | 0.988 | 0.989 | 0.82 / 0.92 / 0.76 | 0.201 | 0.200 | 0.001 |

- **Fe2S2 is a mass problem, from zero probability.** Its top sectors have mass 0.39-0.75 against 0.82-0.999 for the exact law, and the 10 sectors with the most missing energy lose nothing to signs (at most 1e-16). Signs do cost something elsewhere: 35 of 100 sectors with an important SD lose more than 0.01, but they hold only 0.0043 of the FCI weight.
- **In N2 a sum of mass is too coarse.** Mass is short mainly in sectors with little FCI weight. Most of the missing energy sits in sectors whose mass is fine, carried by a few hundred SDs just below 1e-3, plus 4 and 24 above it. *Corrected 2026-10-31: at 2.50 Å, R = 3, those 24 hold 0.237 of the 0.403 mHa, so not "mostly" below. The 57 % and 71 % are one replicate at one cut: 0.75, 0.57, 0.79 and 0.71, 0.71, 0.79 over replicates, and 0.84 to 0.60 at 2.50 Å for cuts 0.8 to 0.99 (`tables/review_mass_cut_sensitivity.csv`). Mass per determinant also penalizes spin coupling: per spatial configuration, the unit spin completion collects, it is 0.88, 0.93 and 0.89 instead of 0.75, 0.82 and 0.82 (0.92, 0.97 and 0.94 counting configurations of FCI weight above 1e-6, so the value depends on the definition).*
- **In N2, F_s mostly measures signs.** At 2.50 Å, seniority 0 has mass 0.997, classical F 0.69 and F_s 0.041. *Corrected 2026-10-31 (§10):* two causes. Seniority ≥ 4: one fixed spin coupling per pattern, which sampling does not see through spin completion. The seed at 2.50 Å: wrong pair signs from the 8 rows with a positive EN denominator; reversing those rows alone takes F_s from 0.041 to 0.756, classical F from 0.690 to 0.758 and the state's ⟨H⟩ from 838 to 306 mHa above FCI, so these do change probabilities.
- **Fe2S2 masses fall on stripes.** 49 of the 100 sectors have a mass that is an exact fraction of denominator at most 12, other than 1, against none in N2 or in the exact law (58 at denominator 32: `tables/review_mass_stripes.csv`). Fe2S2 states have a median of 5 distinct nonzero probabilities (to 12 decimals, p > 1e-20), against 36 and 37.5 in N2. Replicates 2 and 3 are near copies here, 106 of 114 sectors with the same mass to 1e-12, so this is about one realization. This fits many angles at the magnitude of the π/4 cap, but no run without the cap tests it.
- **Expected lowering follows FCI weight.** Spearman 0.92, 0.83 and 0.65. After removing weight little is left for mass or F_s in N2 (partial ≤ 0.17); in Fe2S2 something is (mass 0.28, F_s 0.32, classical F 0.53; sectors with an important SD only, `tables/review_expected_lowering_correlations.csv`).
- **The estimator, as a ratio to the actual lowering.** The first-order term is off in round 2 (1.24, 0.49, 0.82) and in Fe2S2's round 3 (0.82), and close in N2's round 3 (1.02-1.07). In rounds 4-5 first order on the SDs actually drawn is close (0.89-1.02), but at 2.50 Å the expected value misses a single run by 0.57-2.23× in round 4 and 0.78-4.25× in round 5, because a few SDs are drawn or not. Per-sector totals are dominated by round 2, so trust the per-round values over them.

Figures and tables are in `experiments/but_why_2026-10-29/followup_2026-10-30/` (`figures/`, `tables/sector_projection*.csv`), listed in its README. The tables use run exports and caches only, with no sampling and no solves. Limits: Fe2S2 replicates 2-3 only, N2 uncapped and capped at 1e7 only, 1.10 Å and 14o not covered, and "important" is the 1e-3 cutoff throughout.

## 6. Corrections to what was said earlier in the session

| What was said | Correct |
|---|---|
| "33 Fe2S2 admitted states never got a shot" | Those were state-rounds with zero shots; all 114 states were funded at least once |
| "Allocation does not change the collected weight" | True through round 3 only; in N2 round 4 it does, 0.517 vs 0.248 and 0.426 vs 0.052 |
| "cos² − sin² = 0" as the mechanism | Right factor, misleading wording: amplitude products along routes, summed before squaring |
| "Fe2S2 has similar dimension to HCI" | Only in SDs; not in configurations, and plain HCI is not spin-closed |
| "We beat every HCI run at or below our size" (earlier note, from the 2026-10-22 scan) | Converged runs at Fe2S2 R = 3 only |
| N2's gap described as 3-4× | In size at equal energy; in error at equal size it is 4-92× |
| "No HCI growth" in the first pass | True then; the deepened test grew 10 small Fe2S2 states, each matching the dense scan |
| "HCI stays 2.1-2.9× smaller without the cap" | Grid-limited; 2.64-2.75 and 3.54-3.69 at R = 3 on the finer scan |
| "The Fe2S2 headline is 0.87× HCI" | Against a converged state of lower energy, because of the grid gap; 1.04× against unconverged AF growth iterates |
| "The ψ0 rebuild removes nearly all of N2's out-of-reach set (4,880 to 40 and 4)" | That compared the whole family with A. Inside A: 1,000 and 1,266 SDs for fixed-reference states against 40 and 4 rebuilt, none in common. No cure in Fe2S2: 1,700 against 1,460, with 1,300 in common (9.35e-4 FCI weight). Found by the parallel session, rechecked here |
| "The follow-up studies launched with uncommitted changes" (README) | `code_diff_at_launch.patch` is empty, so tracked code equalled `ba3a2037` |
| "The capped study has the state export" (README), implying only that one | Both studies have it |
| "First order is close from round 3 on" (per-sector message, README) | Only in N2's round 3. Fe2S2 is 0.82 through round 3. In rounds 4-5 first order on drawn SDs is close, but the expected value misses one run by up to 4.25× at 2.50 Å (§5.10) |
| "Fe2S2 signs are almost always right" (per-sector message) | True of the sectors holding the missing energy. 35 of 100 sectors lose more than 0.01, holding 0.0043 of the FCI weight |
| "The empty N2 expected-energy table is unexplained" (per-sector message, README) | No N2 10o run exported its states, and `sqdlab/round_states.py` then writes the table empty. No defect. That report has no such figures |

## 7. Important points not yet addressed

Ordered by how much they could change the conclusions. None of these was raised in the conversation. Each ends with the smallest next step. The parallel report's §7 has more: the frames of the manuscript's numbers, its wording, chemical accuracy as a weak Fe2S2 target, and runtime.

### 7.1 If the admitted sectors can be enumerated, what is sampling adding here?

| Case | R | Size of S (SDs) | Error of S (mHa) | Size of A (SDs) | Error on all of A (mHa) |
|---|---|---|---|---|---|
| Fe2S2 | 3 | 13,134 | 0.459 | 14,652 | 0.212 |
| N2 1.50 Å, capped | 3 | 8,782 | 0.451 | 13,852 | 0.341 |
| N2 2.50 Å, capped | 3 | 7,763 | 0.555 | 13,992 | 0.164 |
| N2 1.50 Å, no cap (mean) | 3 | 10,148 | 0.129 | 15,579 | 0.001 |
| N2 2.50 Å, no cap (mean) | 3 | 8,253 | 0.420 | 14,665 | 0.004 |

S lies inside A, so the last column is lower by construction; the question is how large the gap is for the extra SDs. Admission scores whole sectors classically, and A is 22-25 % of the full space here. In Fe2S2, S is essentially A minus what the preparations cannot reach (58 reachable SDs missing), so the shots are mostly enumerating a known list, and 1e4 shots already gets most of it (R = 5: 0.42 mHa at 1e4, 0.38 at 1e7). Uncapped N2 at R = 3 gets a 91-326× lower error from 1.5-1.8× the SDs. A referee could ask this directly.

This is not yet a verdict. Admission here uses a ψ0 that came from samples, so a fully classical loop is untested, and sampling can only earn its place where A is too large to diagonalize, which 10o cannot show. HCI still beats all of A in uncapped N2 (at 1.50 Å, 13,643 SDs at 0.00013 mHa, against 15,579 at 0.001). In Fe2S2, A beats plain HCI (0.212 against 0.278 mHa) and loses to spin-closed HCI (0.116).

*Next step: a sector-selected CI baseline with no sampling (solve on A, score, admit, repeat). It takes minutes on 10o, and it tells the paper what sampling contributes.*

### 7.2 These systems may be too small to settle the question

S is 12-26 % of the full space, and at 1e7 shots every error here is below 1 mHa. Fe2S2 is below chemical accuracy (1.6 mHa) in every cell, even at 1e4 shots. Selection matters when the selected set is a tiny fraction of the space. The recorded 14o result (HCI 8-19× better at the same dimension, `docs/31_RESULTS__NEGATIVE_RESULTS.md`) predates this work, and Fe2S2 (22e,16o) is blocked by warm-up (unsolved README #10).

*Next step: decide whether the paper's HCI comparison rests on 10o at all, or waits for a larger system.*

### 7.3 Fe2S2's angles are saturated, and a random cap would not fix that

67.6 % of Fe2S2's angles sit at the cap, against 1.8 % and 5.9 % in N2. Fe2S2's preparations are also barely better than uniform: with fixed-reference states, 9.9 % of shots above cutoff against 6.6 % and 9 % fewer below-cutoff SDs (§3.4); with rebuilt states in round 3, 5,985 new below-cutoff SDs against 6,056 (§3.5). A plausible link, not shown: when most angles are clipped to one value, the state keeps little more than their signs. A random cap fills the zeros but would not restore that information. So the zeros may be a symptom, and the angle formula may be the problem for strongly correlated open-shell references. Ledger O-31's measured gains from the cap are at N2 14o. The parallel report (§6) also found real-run evidence: legacy Fe2S2 runs with the same Hamiltonian, family and allocation, capped only on ψ_ref's rows, reach all 8,953 configurations and give 0.029 mHa (uniform) and 0.014 mHa (exact PT) at 1e7, against 0.281 mHa capped. Those are R = 9 without spin targeting, and there the cap helps at 1e4 (uniform 0.386 against 0.737 mHa). Quoted, not rechecked here.

*Next step: the distribution of raw uncapped Fe2S2 angles, before any cap is changed.*

### 7.4 Everything is noiseless

Exact cancellation needs exact rotations. A 1 % error in all four angles already gives p = 1.2e-4 in the worked example, so on hardware the out-of-reach set might partly refill, along with junk determinants that noise adds everywhere. The manuscript's "What about circuit depth?" is also open, and bears on the cap decision: pair rotations per state are 16, 9, 4 and 1 for seniority 2, 4, 6 and 8 (read from the states), and by the same pattern 25 and 0 for seniority 0 and 10. Uncapped sectors are therefore the shallowest in pair rotations, though their open-shell CSF preparation is the deepest. Neither has been measured here.

*Next step: rerun the reach analysis with angle noise on the rotations (states only, no sampling).*

### 7.5 The real competitor has not been run

Spin-closed HCI here is built after the fact from a plain run. The fair competitor grows closed under spin at every iteration, or selects in CSFs. Also not compared: HCI's usual E + PT2, or HCI in optimized orbitals. All could widen the gap. Reporting dimension also needs an owner's choice between SDs (solver cost) and singlet CSFs (spin-pure parameters); S is 13,134 of the first and 3,067 of the second.

*Next step: spin-closed HCI growth, a small change to the existing PyCI loop.*

### 7.6 Pruning S was tested without being flagged

The first report's second next test, pruning S by its own ground state with no FCI, was run inside the matched-dimension test and never called out.

| Case | S size (SDs) | S error (mHa) | Pruned size (SDs) | Pruned error (mHa) | Pruned, whole configurations (mHa) |
|---|---|---|---|---|---|
| N2 1.50 Å, capped | 8,782 | 0.451 | 3,784 | 0.464 | 0.505 |
| N2 2.50 Å, capped | 7,763 | 0.555 | 4,550 | 0.558 | 0.565 |
| N2 1.50 Å, no cap | 10,004 | 0.142 | 4,785 | 0.150 | 0.190 |
| N2 2.50 Å, no cap | 8,353 | 0.401 | 4,550 | 0.406 | 0.420 |
| Fe2S2 | 13,134 | 0.459 | 8,206 | 0.529 | 0.669 |

So about half of N2's S can be removed classically for a few µHa to about 0.01 mHa. Pruning makes the size look better but fixes nothing about the error: at 3,784 SDs plain HCI has 0.120 mHa against 0.464.

*Decision: whether a reported dimension is the solve space or a pruned one.*

### 7.7 Defaults, and the order of the reruns

- **Settings chosen under the cap may change.** Going from R = 3 to R = 5 gains ×1.7 (1.50 Å) and ×1.6 (2.50 Å) without the cap, against ×1.09 and ×1.37 with it, since seniority 8 only enters at round 3. This touches unsolved README #1 (the headline configuration). The rotation also behaves differently (§5.1).
- **Settle the angle cap before rerunning everything.** Both change the same sweeps, so otherwise the rerun happens twice. One Fe2S2 R = 3 run takes minutes. The handoff keeps exact π/4 and records that changing it later repeats the reruns.
- **"Everything" has very different costs.** N2 10o is a settings change across all arms, including 1.10 Å, which has not been run uncapped. N2 14o has its own cap at seniority 8, a CSF-span screen and warm-ups of 2-3 h per geometry. The owner has since scoped this to N2 10o, then N2 14o ([handoff](../handoff_2026-10-30_n2_no_seniority_cap_reruns.md), which stops 14o after one measured warm-up). A rigorous bound limits what the cap can cost at 14o to 0.002, 0.011 and 0.034 mHa (1.10, 1.50, 2.50 Å), so the screen is the larger limit there (parallel report §5.8). Uncapped fixed-sector and uniform arms keep a fixed-reference floor of 0.229 and 0.549 mHa at 1.50 and 2.50 Å, which the headline does not have.
- **A targeted alternative to randomizing everything.** Zero amplitudes can be found classically from the angles, so only the affected states could be changed. Not tested.

### 7.8 Fe2S2 needs more than a cap fix

Even with every out-of-reach SD added, S is at 0.213 mHa, with 0.212 mHa remaining on all of A. That remainder is mostly how many sectors fit: the largest-weight 114 sectors still give 0.193 mHa, missing 3.86e-4 of FCI weight. Spin-closed HCI gets 0.170 mHa from fewer configurations than S (465 against 573), so QSENSE's configuration choice is also weaker. HCI holds 1,035 seniority 6 configurations in part (median 3 of 20 SDs) where QSENSE holds 291 whole, so whole sectors may be the wrong unit.

### 7.9 Verification gaps

- The follow-up scripts are not in `test_suite/`. Their checks are inline: path sums against the code's own U, new HCI states against the dense scan, recorded runs reproduced exactly. `top_configurations` and `auc` have no unit test.
- `test_suite/test_but_why_lib.py` and the full suite last ran before the follow-up (837 passed, 3 skipped). The module has not changed since.
- Random-cap numbers clip existing angles after the fact. A real run would change ψ0 and everything downstream.
- 20 of the N2 HCI grid states are energy-checked only (see the README). N2 uncapped data exist only at 1e7 for 1.50 and 2.50 Å.
- `experiments/but_why_2026-10-29/export/` is stale; `notebooks/but_why.html` was regenerated on 2026-10-30 from the notebook as it stands and, like the version before it, shows no Plotly figures. `but_why_lib.py` is 1,301 lines, against the owner's preference for short.
- Nothing is committed, including about 155 MB of follow-up runs. (2026-11-10: the scripts, notebooks, docs and every CSV under 150 KB are committed in `7c809f0b`; runs, caches and sidecars stay on disk.)

## 8. Decisions for the owner

1. **Angle cap (O-31).** Whether to test random 0.9-1 × π/4 against fixed 0.9 × π/4. It needs a code change, since the cap has no option today. Recommendation: look at raw angles first (§7.3), then test both on Fe2S2, then rerun. **Status 2026-11-10 (owner): pending decision**; nothing launched.
2. **Order of the no-cap rerun against the angle cap** (§7.7). The scope is set (N2 10o, then 14o), and whether the 14o rerun is worth its cost is decided at the handoff's checkpoint. Overtaken: the N2 10o and 14o no-cap reruns ran 2026-10-31 to 11-03 with exact π/4 (inventory rows 43-46), so a change of rule repeats them.
3. **What the paper claims against HCI.** Recommendation: do not state "better determinants at matched dimension". The supported statements are in §5.9, and §7.1 suggests adding a no-sampling baseline.
4. **Dimension unit:** SDs, configurations, CSFs or all three; solve space or pruned (§7.5, §7.6).

## 9. Reproduction

The ordered list, with what each step needs, is in `experiments/but_why_2026-10-29/README_2026-10-30.md`. Run from the repo root, with `.venv/bin/python` and never `uv run`: plotly and kaleido are only in `.venv`, and `uv sync` would also remove the locally built PyCI.

```bash
.venv/bin/python -m pytest -q test_suite/test_but_why_lib.py
experiments/but_why_2026-10-29/followup_2026-10-30/run_followup_studies.sh     # about 21 min; sweeps resume per cell
F=experiments/but_why_2026-10-29/followup_2026-10-30
.venv/bin/python $F/followup_tables.py             # about 30 s with caches
.venv/bin/python $F/matched_dimension_test.py
.venv/bin/python $F/matched_dimension_deep.py      # the 70-cell test; grows the 10 HCI states on a clean cache
.venv/bin/python $F/hci_in_A.py
.venv/bin/python $F/fe2s2_overlap.py
.venv/bin/python $F/hci_spin_completed.py
.venv/bin/python $F/cap_variants.py
```

The notebook runs in about 7 s from saved tables and recomputes them (about 45 s, with its appendix 20 s more) if `but_why_lib.py` or the two kernels change. The parallel report's scripts are listed in its §9.

## 10. Corrections from the hostile review (2026-10-31)

Numbers: `experiments/but_why_2026-10-29/followup_2026-10-30/review_checks_2026-10-31.py`, tables `tables/review_*.csv` there, and `interpretation_2026-10-30/fixed_cap_classes.py`. The review's other findings and what was done with each: `experiments/but_why_2026-10-29/hostile_review_2026-10-31.md`. An independent recheck overturned parts of the first version of this section; what stands here is after it. No sampling. In memory and stored nowhere: six FCI roots per system and small Fe2S2 HCI growths.

**Fe2S2: the result depends on the rival.** Terms: the "mirror" of file names is the α↔β swap, a spin flip. It commutes with H in any orbitals (checked to 4e-15); even states include the singlet, odd states lie at or above the triplet. No spatial map between the Fe centres is involved, and none is exact.

Plain AF-seeded HCI below 15,023 SDs is half even, half odd: from 5,907 to 8,206 SDs it holds amplitudes of about 0.002 and 0.78 on the two Néel determinants, and below that under 1e-9 and 0.86-0.88. At 8,206 SDs the even part is 0.62 mHa above FCI and the odd part 1.15. So its error cannot go below half the singlet-triplet gap, 0.491 mHa, whichever determinants it holds. S at R = 3 above 1e4 shots is at 0.459-0.491 mHa: much of those wins is spin sector, not better determinants.

The jump is not simply the image arriving. Plain HCI has two: near 1.235e-4 on one image (3,452 to 5,907 SDs, ⟨S²⟩ 2.33 to 1.56), and near 8.07e-5, where the amplitude reaches the second image (⟨S_z⟩ on one Fe 2.05 to 0.11). Both Néel determinants are in the set from the seed, and 94 % of the weight at 8,206 SDs already sits on SDs whose image is in the set; of the 6,817 SDs the jump adds, 4,791 are images. A run grown with spin-flip-closed selection, with both images present throughout, still jumps, once, near 8.66e-5, from 6,244 SDs (1.354 mHa, ⟨S²⟩ 2.31) to 13,706 (0.323 mHa, ⟨S²⟩ 0.040): Néel weight 0.74 to 0.37 (FCI 0.30), weight at |S_z| = 1/2 on one Fe 0.003 to 0.26. That is a shift away from the Néel pattern toward what FCI holds, the two Fe spins coupled to a singlet; only S_z weights and total ⟨S²⟩ were measured, not local spin magnitudes. Why selection does it at one threshold is not established.

| Rival no larger than S (24 cells) | S wins, before rotation | After rotation | At R = 3 / R = 5 |
|---|---|---|---|
| Plain AF, converged | 15 | 15 | 12 / 3 |
| Grown with spin-flip-closed selection, converged, even or any root | 12 | 12 | 12 / 0 |
| Same, unconverged iterates | 0 | 3 | 0 / 0 |
| Post hoc spin-flip closure: lowest root on a plain state's determinants plus their images | 1 | 3 | 1 / 0 |
| Same, with a parent at eps 1.23e-4 added (9,902 SDs, 0.522 mHa) | 0 | 2 | 0 / 0 |
| Pruned or spin-closed, from larger runs (§5.9) | 0 or 1 | | |

- At 1e7, S against the grown run: R = 3, 13,134 SDs at 0.459 mHa, against 13,706 at 0.323. R = 5, 16,492 at 0.379, against 13,706 at 0.323. Against the smallest grown state at or below S's error (none lies between 1.354 and 0.323 mHa): 0.96× and 1.20×, in place of 0.87 and 1.09-1.10, and close to the 1.04 and 1.20 on AF growth paths. All R = 3 cells lie below that jump: 4-6 % below it at 1e6-1e7, 11-27 % at 1e4-1e5.
- S keeps exact spin and lower infidelity than plain and spin-flip-closed HCI (at 1e7, 1.7e-3 and 1.5e-3, against 1.1e-2 and 5.0e-3 for the post hoc closure within its size, and 0.37 and 4.4e-3 for the grown run). Spin-closed HCI, completed to whole spatial configurations, is lower than S.
- A closed set's lowest root can be odd above about 1e-4 (infidelity 1), so a rival must say which root it selects on. One grid, in memory; a grown closed curve is not a stored run.

**Fe2S2: energy alone does not select the singlet near chemical accuracy.** FCI's next roots (`review_fci_low_roots.csv`; a random start, 12 roots and each M_S sector, in the recheck, missed none):

| System | Second root (mHa above the ground state) | ⟨S²⟩ | Third | ⟨S²⟩ |
|---|---|---|---|---|
| N2 1.50 Å | 88.7 | 2 | 143.6 | 2 |
| N2 2.50 Å | 1.56 | 2 | 4.98 | 6 |
| Fe2S2 | 0.98 | 2 | 3.01 | 6 |

Both low triplets lie below the 1.6 mHa target. In practice the warning is Fe2S2, where states near 1 mHa are spin-broken: N2 2.50 Å HCI near 1.6 mHa has F ≥ 0.995 and ⟨S²⟩ ≤ 0.021.

**Pruning was one-sided.** "Pruned S is below HCI" (the parallel report's §5.4 and §5.7) prunes S and not its rival. With the same rule on both sides (own |c| ranking, shortest prefix below the target, re-diagonalized; §2's "pruned HCI" instead prunes to a size), at the same error, R = 3, N2 without the cap (`review_both_sides_pruned.csv`, replicate 2, one parent):

| System (HCI parent, SDs) | S / HCI at E(S) + 0.1 mHa | at 0.8 mHa | at 1.6 mHa |
|---|---|---|---|
| N2 1.50 Å (3,784) | 1.16 | 1.02 | 1.01 |
| N2 2.50 Å (2,836) | 1.63 | 1.21 | 1.08 |
| Fe2S2 (15,023) | 1.34 | 1.18 | 1.08 |

- So pruning both sides takes the ratio from 2.6-3.7× to 1.0-2.0× at targets from E(S) + 0.1 mHa up, about parity at 0.8 and 1.6 mHa at 1.50 Å. At E(S) itself pruning removes nothing. Over replicates 1-3 and cached parents (`review_both_sides_pruned_parents.csv`): N2 1.50 Å 1.05-1.17 at E(S) + 0.1, and 0.78-1.02 at 0.8 and 0.98-1.01 at 1.6 mHa, the values below 0.99 only from parents of 2,075 SDs or fewer, and 0.78 from a 1,596-SD parent itself at 0.794 mHa; N2 2.50 Å 1.06-1.98; Fe2S2 1.07-1.34 from parents of 15,023 SDs or more, 2.2-2.4 from the spin-broken smaller ones.
- In Fe2S2 pruned S is larger but cleaner: ⟨S²⟩ 0.0034, 0.033, 0.40 against 0.074, 0.13, 0.73, and infidelity 2.4e-3, 7.7e-3, 7.0e-2 against 1.4e-2, 2.5e-2, 1.3e-1. In N2 ⟨S²⟩ is at most 0.0064 on both sides.
- The matched-dimension test has the opposite asymmetry: rivals are pruned, S is not. Say so wherever one of them is quoted.

**N2 2.50 Å: one draw worth 0.132 mHa, plus many small ones.** Among configurations of FCI weight ≥ 2e-5, one differs across the 12 runs: 2 SDs, seniority 2, weight 1.12e-4. That cutoff is on the edge: the next two have 1.94e-5 and are seniority 8, and 5, 7, 15 and 40 differ at 1e-5, 5e-6, 2e-6 and 1e-6 (`review_n2_250_configurations_that_differ.csv`). It is in replicates 1 and 2 at R = 5, capped and not, and in no other run; adding it lowers the error by 0.132 mHa in every run (`review_n2_250_one_configuration.csv`).

- It is a draw with a known probability (`review_n2_250_configuration_draw.csv`): cumulative 0.27-0.28 at R = 3. At R = 5, replicate 1 drew it at round 2 at p = 0.088, which is luck; replicates 2 and 3 reach about 0.7 through round 4, with p of 0.61-0.64 in that round, and replicate 3 reaches 0.89 through round 5 and misses it. Allocation raises the chance; two draws cannot say more. Capped and uncapped runs of a replicate share it, so the 12 runs are about 6 draws.
- Within one state of this configuration runs still differ, by 0.053 mHa at R = 3 and 0.08-0.085 at R = 5, from many small configurations. So ranges at 2.50 Å are this draw plus real spread.
- At R = 3 the "×1.34-1.38" for removing the cap is without it; "×1.48-1.57" with it is a counterfactual, no R = 3 run having it. Real values with it at R = 5: ×1.67 and ×2.06.
- It is 55 % of the 2.06e-4 FCI weight of the missing reachable SDs, and 28-34 % of the 0.39 mHa called concentration in §3.6, by the order of removal.
- "0.426 vs 0.052" for allocation at round 4 (§5.3) holds in direction in all replicates (also 0.243 vs 0.071, 0.406 vs 0.046), not in size: this configuration supplies 0.335 of the 0.426.
- Share of the R = 3 to R = 5 gain it accounts for, by replicate: 81 %, 54 %, 0 % without the cap, 86 %, 57 %, 0 % with it (replicate 3 at R = 5 does not hold it).

**"The cap set the energy floor, not the size gap": neither half is measured at equal error.** The floor holds, before the final rotation only. For the gap, capped and uncapped runs end at different errors, 0.41-0.51 and 0.07-0.17 mHa at 1.50 Å over all rounds from 3, with no overlap (`review_size_gap_by_round.csv`). At 1.50 Å, R = 3, the ratio goes from 3.89-4.13 to 2.64-2.75, and that is HCI growing at the lower error, ×1.61-1.78, against S ×1.14-1.17. Within the uncapped family alone the ratio falls with error, ln-ln slope 0.26; extrapolated to 0.45 mHa it is 3.7, so the cap's share of the ratio at equal error is about 5-10 %. That extends the fit 2.6× beyond its data and is sensitive to it: an uncapped run at 1e5-1e6 shots would measure it. At 2.50 Å errors overlap, and the same extrapolation gives 3.64 against 3.26-3.65 capped: no share. "3.6-3.9× before" at 2.50 Å does not reproduce on any scan (3.56-3.65). The earlier "the cap set the floor, not the gap" and the first version here, "about a third of the gap", both go too far.

**The counts of the matched-dimension test say less than they look.** 28 of the 34 capped N2 cells have a plain rival already below the cap's floor, so S loses them whichever determinants it picks: the informative N2 cells are the 6 at 1e4 shots and the 12 uncapped ones, those all at 1e7. Fe2S2's 24 cells are 8 conditions with spread at most 0.016 mHa within each. The HF pruned row is 1 of 24 with the better of two parents and 12 of 24 with the nearest one. "False as a general claim" stands under these.

**π/4: two classes, and order.** Fe2S2's 399 unreachable cases (replicate 2) count per round, candidate and configuration; they are 323 distinct, in 176 states. 366 vanish only at exactly π/4. 33 stay at every common scaling of the capped angles tried, 0.3 to 0.99, consistent with routes of equal size and opposite sign (shown on `ucsf_429`). Clipping the raw angles at a fixed cap (`fixed_cap_classes.csv`): all 33 stay up to 1.05 × π/4, 30 at 1.1, 20 at 1.4 and 1.6, 14 at 1.8; toward π/2 a different effect takes over, 304 at 1.95 and 565 uncapped, probably depletion from small cos θ. At a cap of 0.9 the total is 40, so these 33 explain most, not all. Their cost is small, at most about 0.003 mHa: fixed 0.9 × π/4 reaches 0.214-0.215 mHa at frozen allocation, against the floor of 0.212, which also includes undrawn reachable SDs. Rotation order matters independently: over the 24 orders and 16 sign patterns of a 2 × 2 block, 256 of 384 have a zero at π/4 and 128 at 0.5 rad as well; `ucsf_263`'s own four angles give no zero in 8 of the 24 orders. At fixed order the configuration that dies moves with the sign pattern, and signs come from H, so both matter. An order test on the states needs no sampling.

**N2 signs: an open sign rule.** For the lowest root of [[E1, V], [V, E2]], c2/c1 has the sign of −V always; the EN amplitude V/(E1 − E2) has the sign of +V once E2 < E1, as on the 8 rows flagged `intruder=c2` at 2.50 Å (R-36 fixed their magnitude with the clip, not their sign; O-26 treats the flag as a naming matter). Exactly those 8 rows, of 25, disagree in sign with FCI's ratio (the recheck's per-row comparison; not in a retained table). The fixed-reference seed at 2.50 Å: F_s 0.041 as stored, 0.756 with those rows reversed, 0.033 with every row reversed; classical F 0.690, 0.758, 0.690; ⟨H⟩ 838, 306, 719 mHa above FCI. At 1.50 Å there are no such rows and F_s is 0.914. The effect on a run is unmeasured; at 1e7 the seed is nearly fully drawn, so it should matter most at low shots and in fixed-reference arms. Owner's decision.

**Smaller.**
- "Numerically zero": at 2.50 Å there is no gap at 1e-12, 35,761 SDs at or below it and 47,820 at or below 1e-9, the 1.50 Å count. The uniform-arm share is 54 % or 74-75 % by that choice, 75-76 % at 1.50 Å at either (`review_fci_zero_thresholds.csv`). The contrast between geometries was the threshold. Those are tiny amplitudes, not solver noise.
- "|z| ≤ 2.9 over 102" and "≤ 2.33 over 48" are the weight z only; determinant counts reach 2.47 and 2.60 (`review_conditional_z_scores.csv`). Under independence chance alone gives them about two times in three and one in three. The better evidence is expected against observed counts by predicted probability, uncapped N2 and Fe2S2, R = 3, replicate 2 (`review_conditional_calibration.csv`): N2 1.50 Å 354 and 332 at 0.2-0.5, 586 and 524 at 0.5-0.8; N2 2.50 Å 468 and 480 at 0.5-0.8, 329 and 272 at 0.2-0.5, 114 and 58 at 0.05-0.2; Fe2S2 12,674 and 12,674 at ≥ 0.999. SDs enter by whole configurations, so a bin moves in large steps; the prediction is good, not exact, in the middle bins.
- "Reach" is not roundoff everywhere: N2 2.50 Å has p = 4.0e-21 from an amplitude of 6.3e-11, and uncapped angles near π/2 give p far below the floor.
- "Follow-up: no FCI" was false: each new study root solved its 2 FCI vectors, bit-identical to the study's. "Tracked code equalled that commit" went beyond the saved patch, which listed 7 paths; the 9 other modules `main.py` imports were checked afterwards by date and against HEAD, and are unchanged.
- The Fe2S2 "HF seed" of HCI is the aufbau determinant in FCIDUMP order (all 10 electrons on one Fe), 11.2 Ha above FCI with |c_FCI| = 2.8e-9, not Hartree-Fock. The label stays in column names; read it this way.

**Pending on the owner, all new.** Which Fe2S2 rival the paper quotes, and which root; an uncapped N2 run at 1e5-1e6 shots to measure the cap's share of the gap at equal error; the sign on positive-denominator rows; rotation order as a variable beside the cap; reporting N2 2.50 Å with the draw of this configuration named.
