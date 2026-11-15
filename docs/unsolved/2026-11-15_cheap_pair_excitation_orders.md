# Cheap orders for a UCSF's pair excitations, and dropping the CSF-span screen (2026-11-15)

**Status (08:30; 11:50: Fermi and diagonal gap end to end at 10o added, §4):** 10o done (offline and end to end); 14o done at π/4, 1e5-1e7 for R3b (screened) and R0-exact-fast (unscreened);
the 14o random null still running; 1e8 and π/5 at 14o not run (§8); decisions in §9. Branch
`cheap-pair-excitation-orders` (worktree `../seniority-sqd-cheap-pair-excitation-orders`), code `01c68f49` (not pushed). Data,
logs and the design declared before any comparison: main folder `experiments/cheap_pair_excitation_orders_2026-11-15/`
(`DECLARED_DESIGN.md`). Handoff: `docs/handoff_2026-11-15_cheap_pair_excitation_orders.md` (main folder, git-ignored).

## 1. Answer first

- **Today's order (R0) does not need its hours-long loop.** `global_energy_lowering_from_secular_equation` computes the same
  lowering from one `eigh` of the pool Hamiltonian and a secular-equation root per pair, with PyCI elements. It gives R0's order
  in every CSF except near-ties that R0's own eigensolver decides (lowerings within 1e-10 Ha of each other), and the same final
  energies bit for bit end to end where tested (Fe2S2 10o, 15 cells × 2 caps). Pair ordering: 2-3 s per 10o pool (R0: 313-604 s
  on one core), 35-51 s per screened 14o pool (R0: 6,600-9,440 s on 6 workers), 740 s for the unscreened 14o pool at 2.50 Å
  (8,100 CSFs, 75,029 pairs; R0 there: days by the handoff's estimate). This removes bug ledger O-32's pair-ordering cost, and
  with it the reason to keep the CSF-span screen; the rest of the warm-up (pair-excitation spaces, angles, UCSF assembly) is
  Python and now dominates (§6).
- **R3b (two-state lowering against the pool ground state) passes the declared rule at N2 14o and on Fe2S2 10o, and fails it
  on N2 10o** (rule (a): every cell's median paired ratio in [0.95, 1.05], no systematic sign, Jaccard ≥ 0.9). At 14o (screened,
  π/4, 1e5-1e7, 9 cells) every replicate is within 0.997-1.014 of R0. On Fe2S2 10o its energies are identical to R0's. On N2 10o
  9/12 cells pass at π/4 and 11/12 at π/5; every miss has R3b *below* R0 (0.916-0.942), within the spread of R0 against itself
  at other seeds (§4). Since R0-exact-fast is exact and cheap enough at 14o, R3b is only needed where one eigendecomposition of
  the pool Hamiltonian is not affordable (Fe2S2 22e16o, 30,827 states).
- **The CSF-span screen can go (declared rule: unscreened matches or beats screened at equal shots).** With R0-exact-fast and
  no screen, N2 14o (π/4, R = 3, 1e5-1e7, 3 replicates) gives unscreened / screened error-ratio medians of 0.907-1.023 per cell,
  6 of 9 at or below 1 (1.10 Å: 1.006 / 0.982 / 0.908; 1.50 Å: 0.939 / 1.023 / 0.983; 2.50 Å: 0.968 / 1.009 / 0.994 at 1e5 /
  1e6 / 1e7), with 1-5 % more determinants and 17-26 admitted labels (about 2 %) that the screen drops. The unscreened runs
  rebuild only the admitted candidates (owner's choice), so the comparison mixes the screen and the donor source (measured
  2026-10-20 at µHa level, `2026-10-18_psi0_referenced_angles` § 7.4).
- **The other cheap orders fail offline**: diagonal energy gap, Fermi distance and R3b-ψ₀ give UCSFs as different from R0's as a
  random order does (§3). The random null itself fails end to end. On Fe2S2 at π/4 the order matters at every budget: three of
  five random seeds are worse than R0 in every cell (median ratios ×1.37-3.02, still ×1.51-1.70 at 1e7), one is better in three
  cells (×0.88-0.94). That fits bug ledger O-36 (which configurations the π/4 cap cancels depends on the rotation order).
- **Run end to end anyway (owner, 11:15), Fermi distance (N2 10o) and diagonal energy gap (N2 10o, Fe2S2) fail rule (a) as
  well.** On N2 10o they land inside the random seeds' spread. **On Fe2S2 at π/4 the diagonal-gap order halves R0's error**
  (0.24 against 0.45 mHa at 1e6 and 1e7, all 3 replicates, below every random seed) and reaches 11 % more determinants (14,596
  against 13,094 at 1e7). At π/5 it equals R0 (0.203 mHa). So R0's energy-greedy order is not the best order under the π/4 cap
  on Fe2S2 (§4).

## 2. What was run

| piece | where |
|---|---|
| knob `main.py --ucsf_pair_excitation_order` (+ `_seed`), rules in `ucsf_pair_excitation_orders.py`, sweep-driver forwarding | `01c68f49` |
| R0 bit-identity: worktree code through the sweep driver against the stored headline records | every N2 and Fe2S2 10o cell at π/4 and π/5 (102 cells: 3 replicates × 4-5 budgets × 4 pools × 2 caps), all identical |
| offline (Phase 2): every rule's UCSF cache built by a warm-up and compared with R0's | 10o: 4 pools × 2 caps × 10 orders; 14o screened π/4: R0-exact-fast, R3b; 14o unscreened π/4 2.50 Å: R0-exact-fast |
| R3b-ψ₀ on the rebuilt (sampled) states: stored runs' exported ψ₀, candidates rebuilt in both orders | 96 exported runs (N2 10o and Fe2S2, both caps) |
| end to end (Phase 3), R = 3, |c|² draws, headline settings, 3 replicates with the stored seeds | 10o: R3b, random ×5, R0-exact-fast (Fe2S2), R0 reruns, both caps; 14o: §5 |

Settings: psi_0-referenced EN-CSF angles (donors `round_candidates`), D_res > 1e-6 admission, exact PT without amplitude access,
`--enforce_spin_symmetry`, per-state seeding, enrichment between rounds, orbital rotation in post-processing; caps π/4 and π/5
(owner). Errors after the rotation against the FCI energies of sqdlab's reference caches.

## 3. Offline: UCSFs against R0 (10o)

Per pool: CSFs with R0's identical order (of 512) / smallest |⟨U_rule|U_R0⟩|² / labels with |⟨U_rule|U_R0⟩|² < 0.99. Every
determinant list is identical under every order (78 of 78 comparisons).

| pool | cap | R0-exact-fast | R3b | diag gap | Fermi | random (5 seeds, min-max) | R3b-ψ₀ round 1 |
|---|---|---|---|---|---|---|---|
| N2 1.10 Å | π/4 | 512 / 1.0000 / 0 | 511 / 1.0000 / 0 | 56 / 0.9223 / 1 | 53 / 0.9224 / 1 | 55-59 / 0.900-0.979 / 1-2 | 399 / 0.9950 / 0 |
| N2 1.50 Å | π/4 | 512 / 1.0000 / 0 | 510 / 1.0000 / 0 | 55 / 0.5888 / 80 | 57 / 0.5889 / 81 | 51-59 / 0.602-0.650 / 80-90 | 399 / 0.7713 / 24 |
| N2 2.50 Å | π/4 | 512 / 1.0000 / 0 | 509 / 0.9996 / 0 | 62 / 0.2497 / 144 | 61 / 0.5558 / 140 | 50-57 / 0.254-0.558 / 139-152 | 383 / 0.5628 / 51 |
| Fe2S2 | π/4 | 510 / 0.8407 / 1 | 510 / 0.8407 / 1 | 51 / 0.1446 / 418 | — | 48-59 / 0.000-0.002 / 392-407 | 236 / 0.2500 / 190 |
| N2 1.10 Å | π/5 | 512 / 1.0000 / 0 | 511 / 1.0000 / 0 | 56 / 0.9519 / 1 | 53 / 0.9520 / 1 | 55-59 / 0.940-0.989 / 1-2 | 399 / 0.9950 / 0 |
| N2 1.50 Å | π/5 | 512 / 1.0000 / 0 | 510 / 1.0000 / 0 | 55 / 0.8165 / 79 | 57 / 0.8165 / 80 | 51-59 / 0.826-0.851 / 78-89 | 399 / 0.9088 / 22 |
| N2 2.50 Å | π/5 | 512 / 1.0000 / 0 | 509 / 0.9997 / 0 | 62 / 0.6138 / 108 | 61 / 0.8110 / 90 | 50-57 / 0.615-0.806 / 112-129 | 383 / 0.8117 / 42 |
| Fe2S2 | π/5 | 510 / 0.9224 / 1 | 510 / 0.9224 / 1 | 51 / 0.3061 / 416 | — | 48-59 / 0.004-0.055 / 387-401 | 236 / 0.5028 / 189 |

- **The two Fe2S2 CSFs where R0-exact-fast differs are R0's own near-ties** (exact lowerings of the two pairs at the first
  difference: 2.18e-10 vs 1.75e-10 Ha, and 2.2e-12 vs 2.1e-13 Ha; R0's 1e-10 Ha tie band and its ARPACK noise decide them). One
  of them is the label below 0.99 (overlap 0.84 at π/4, 0.92 at π/5; the old branch found 0.82 for the same near-tie). End to end
  they change nothing (§4).
- **R3b's differences are real but small in state terms**: it swaps pairs with exact lowerings 1.37e-3 vs 1.40e-3 Ha in the
  seniority-0 CSF at 1.50 Å, or 0.0383 vs 0.0390 Ha at 2.50 Å (`offline/near_ties.csv`).
- **R3b-ψ₀ fails on the states it actually changes.** Against R0's rebuilds of the same exported ψ₀ (rounds 2-3), the admitted
  (sampled) states reach smallest overlaps of 0.23-0.67 (N2) and 0.23-0.48 (Fe2S2), with 136-418 admitted states below 0.99 per pool
  (`offline_two_state_lowering_vs_angle_reference/summary.csv`). It was not run end to end (declared rule).
- **Near equilibrium the order hardly matters**: at N2 1.10 Å even a random order keeps every label but 1-2 above 0.99.

## 4. End to end, 10o: paired error ratios (rule / R0)

Reference: R0 rerun through the same driver, bit-identical to the stored records in all 102 cells. Ratios are error_rule /
error_R0 after the rotation; k/3 is the number of replicates where the rule's error is below R0's.

| arm | pool | cap | cells in [0.95, 1.05] (median of 3) | worst median | systematic sign | smallest admitted-label Jaccard | rule (a) |
|---|---|---|---|---|---|---|---|
| R0-exact-fast | Fe2S2 | π/4, π/5 | 5/5, 5/5 (identical energies) | 1.000 | no | 1.000 | pass |
| R3b | Fe2S2 | π/4, π/5 | 5/5, 5/5 (identical energies) | 1.000 | no | 1.000 | pass |
| R3b | N2 10o | π/4 | 9/12 | 0.916 | no | 0.983 | **fail** |
| R3b | N2 10o | π/5 | 11/12 | 0.940 | no | 0.983 | **fail** |
| random, seeds 1-5 | N2 10o | π/4 | 4-6/12 | 0.65-2.65 | no | 0.960-0.975 | fail |
| random, seeds 1-5 | N2 10o | π/5 | 4-8/12 | 1.08-1.49 | no | 0.967-0.983 | fail |
| random, seeds 1-5 | Fe2S2 | π/4 | 0-3/5 | 0.88-3.02 | 3 of 5 seeds | 0.876-0.946 | fail |
| random, seeds 1-5 | Fe2S2 | π/5 | 2-4/5 | 1.16-1.37 | no | 0.911-0.938 | fail |
| Fermi distance | N2 10o | π/4 | 8/12 | 0.846 | no | 0.975 | fail |
| Fermi distance | N2 10o | π/5 | 6/12 | 1.091 | no | 0.975 | fail |
| diagonal energy gap | N2 10o | π/4 | 6/12 | 1.823 | no | 0.950 | fail |
| diagonal energy gap | N2 10o | π/5 | 6/12 | 1.123 | no | 0.983 | fail |
| diagonal energy gap | Fe2S2 | π/4 | 0/5 | 0.531 | yes (all below R0) | 0.929 | fail (better) |
| diagonal energy gap | Fe2S2 | π/5 | 3/5 | 0.936 | no | 0.938 | fail |

The Fermi and diagonal-gap rows were run after the night (11:15-11:50) on owner request, although both failed offline (the
declared design ran end to end only rules that passed offline). Median errors after the rotation at the largest budget (1e7):

| pool | cap | R0 error (mHa) | Fermi error (mHa) | diagonal-gap error (mHa) | random seeds 1-5, range of medians (mHa) |
|---|---|---|---|---|---|
| N2 1.10 Å | π/4 | 0.049 | 0.048 | 0.052 | 0.046-0.052 |
| N2 1.50 Å | π/4 | 0.125 | 0.127 | 0.121 | 0.119-0.125 |
| N2 2.50 Å | π/4 | 0.280 | 0.279 | 0.268 | 0.210-0.268 |
| N2 1.10 Å | π/5 | 0.046 | 0.045 | 0.051 | 0.045-0.049 |
| N2 1.50 Å | π/5 | 0.116 | 0.113 | 0.119 | 0.110-0.156 |
| N2 2.50 Å | π/5 | 0.227 | 0.233 | 0.271 | 0.208-0.238 |
| Fe2S2 | π/4 | 0.448 | — | 0.239 | 0.422-0.769 |
| Fe2S2 | π/5 | 0.203 | — | 0.203 | 0.203-0.206 |

**Fe2S2 at π/4 under the diagonal-gap order** (diagonal-gap error / R0 error per replicate): 0.72-0.77 at 1e4, 0.64-0.73 at
1e5, 0.53-0.54 at 1e6 and 1e7. The determinant count has saturated at 1e6-1e7 (14,522-14,616 against R0's 12,930-13,134; π/5
gives 14,956-14,994 under both orders), so the difference is in the states, not in sampling. Every order lists the same
determinants per state (§3), so the ~1,500 extra determinants come either from amplitudes R0's order cancels exactly under the
π/4 cap (O-36) or from the admitted labels that differ (Jaccard 0.966 at 1e7); §9 item 4 (a) separates the two. It does not
reach the π/5 result (0.239 against 0.203 mHa). Every run has ⟨S²⟩ = 0.

Per cell (`end_to_end_analysis/table_10o_r3b_vs_r0.md`): R3b is identical to R0 at N2 1.10 Å (its one differing CSF changes no
energy). R3b misses the band in four cells, all below R0: N2 1.50 Å 1e4 (π/4 0.942, π/5 0.940), 1.50 Å 1e7 (π/4: 0.916 /
0.778 / 0.938, 3/3 below), 2.50 Å 1e7 (π/4: 0.916 / 1.108 / 0.780).

**How to read the band.** R0 against itself at another seed (`r0_seed_noise.csv`: ratios replicate 1 / 2, 2 / 3, 3 / 1 per cell)
spans 0.66-1.82, with cell medians 0.79-1.14 at N2 10o. Where R3b's order differs in a heavily drawn state, that state's
determinant list comes out in another order, so the same seed draws other determinants (N2 10o 2.50 Å: label 0's 252
determinants are reordered; at 1.10 Å and at 14o 2.50 Å they are not). Those runs are independent samples, and their ratios scatter
like R0's own seed-to-seed ratios. The declared band (±5 % on a median of three) is narrower than that scatter, so it rejects R3b
on noise as much as on states. Not run: a control with R0's states and a permuted determinant order (it would isolate this
effect); more replicates.

## 5. 14o

Offline, screened pools, π/4 (the random null: 59-141 identical orders, smallest overlaps 0.24-0.88, 24-303 labels below 0.99,
5 seeds × 3 geometries):

| geometry | CSFs | R0-exact-fast: identical order / smallest overlap / largest lowering gap at a difference (Ha) | R3b: identical / smallest overlap / below 0.99 | pair ordering, R0-exact-fast / R3b (s) | R0's warm-up (s, 6 workers) |
|---|---|---|---|---|---|
| 1.10 Å | 1,492 | 1,489 / 1.000000 / 1.0e-10 | 1,480 / 0.999998 / 0 | 35 / 43 | 6,599 |
| 1.50 Å | 1,627 | 1,622 / 0.995425 / 1.0e-10 | 1,615 / 0.998833 / 0 | 42 / 60 | 7,681 |
| 2.50 Å | 1,753 | 1,751 / 1.000000 / 2.1e-11 | 1,728 / 0.996393 / 0 | 51 / 72 | 9,442 |

Without the screen (8,100 CSFs, 75,029 pairs, 2.50 Å, π/4): R0-exact-fast's pair ordering took 740 s (H_P 156 s, couplings 475
s, `eigh` 58 s, secular roots 50 s) inside a 3,244 s warm-up, peak 8.2 GB resident (main.py, `time -l`), under a heavily loaded
machine.

End to end at 14o, π/4, 1e5-1e7, R = 3, 3 replicates, against the stored screened R0 records (an R0 rerun of 1.10 Å replicate 1
through the same driver is bit-identical to them, rotation included). Ratios are error_arm / error_R0 after the rotation.

| arm / reference | geometry | shots | ratios, replicates 1 / 2 / 3 | median | k/3 (arm below R0) | dimension / R0's (median) | smallest admitted-label Jaccard |
|---|---|---|---|---|---|---|---|
| R3b / R0 | 1.10 Å | 1e5 | 1.000 / 1.000 / 1.000 | 1.000 | 1/3 | 1.000 | 1.000 |
| R3b / R0 | 1.10 Å | 1e6 | 1.000 / 1.000 / 1.000 | 1.000 | 3/3 | 1.001 | 1.000 |
| R3b / R0 | 1.10 Å | 1e7 | 1.000 / 1.000 / 1.000 | 1.000 | 1/3 | 1.000 | 1.000 |
| R3b / R0 | 1.50 Å | 1e5 | 1.000 / 1.000 / 1.001 | 1.000 | 1/3 | 1.000 | 1.000 |
| R3b / R0 | 1.50 Å | 1e6 | 0.999 / 1.000 / 0.999 | 0.999 | 2/3 | 1.000 | 1.000 |
| R3b / R0 | 1.50 Å | 1e7 | 0.997 / 1.007 / 1.000 | 1.000 | 2/3 | 0.999 | 0.999 |
| R3b / R0 | 2.50 Å | 1e5 | 1.001 / 1.000 / 1.000 | 1.000 | 0/3 | 1.000 | 1.000 |
| R3b / R0 | 2.50 Å | 1e6 | 1.002 / 1.014 / 1.007 | 1.007 | 0/3 | 1.000 | 1.000 |
| R3b / R0 | 2.50 Å | 1e7 | 1.008 / 1.000 / 1.002 | 1.002 | 0/3 | 1.001 | 1.000 |
| unscreened R0-exact-fast / screened R0 | 1.10 Å | 1e5 | 1.006 / 0.966 / 1.021 | 1.006 | 1/3 | 1.012 | 0.962 |
| unscreened R0-exact-fast / screened R0 | 1.10 Å | 1e6 | 0.999 / 0.949 / 0.982 | 0.982 | 3/3 | 1.040 | 0.967 |
| unscreened R0-exact-fast / screened R0 | 1.10 Å | 1e7 | 0.908 / 0.932 / 0.872 | 0.908 | 3/3 | 1.047 | 0.967 |
| unscreened R0-exact-fast / screened R0 | 1.50 Å | 1e5 | 0.878 / 1.005 / 0.939 | 0.939 | 2/3 | 1.022 | 0.965 |
| unscreened R0-exact-fast / screened R0 | 1.50 Å | 1e6 | 1.077 / 1.023 / 0.984 | 1.023 | 1/3 | 1.018 | 0.964 |
| unscreened R0-exact-fast / screened R0 | 1.50 Å | 1e7 | 1.052 / 0.980 / 0.983 | 0.983 | 2/3 | 1.025 | 0.963 |
| unscreened R0-exact-fast / screened R0 | 2.50 Å | 1e5 | 0.871 / 1.020 / 0.968 | 0.968 | 2/3 | 1.011 | 0.953 |
| unscreened R0-exact-fast / screened R0 | 2.50 Å | 1e6 | 1.034 / 1.009 / 0.953 | 1.009 | 1/3 | 1.035 | 0.961 |
| unscreened R0-exact-fast / screened R0 | 2.50 Å | 1e7 | 0.994 / 0.961 / 1.002 | 0.994 | 2/3 | 1.050 | 0.963 |
| random seed 1 / R0 | 1.10 Å | 1e5 | 1.064 / 0.961 / 0.962 | 0.962 | 2/3 | | |
| random seed 1 / R0 | 1.10 Å | 1e6 | 1.037 / 1.037 / 1.056 | 1.037 | 0/3 | | |
| random seed 1 / R0 | 1.10 Å | 1e7 | 0.974 / 0.983 / 0.993 | 0.983 | 3/3 | | |
| random seed 1 / R0 | 1.50 Å | 1e5 | 0.897 / 0.997 / 0.884 | 0.897 | 3/3 | | |
| random seed 1 / R0 | 1.50 Å | 1e6 | 1.064 / 1.122 / 1.010 | 1.064 | 0/3 | | |
| random seed 1 / R0 | 1.50 Å | 1e7 | 1.040 / 0.996 / 0.944 | 0.996 | 2/3 | | |

Random null at 14o so far (09:00): seed 1 complete at 1.10 and 1.50 Å, seed 2 at one replicate of 1.50 and 2.50 Å (0.89-1.10).
Its per-replicate ratios span 0.88-1.12, against 0.997-1.014 for R3b: at 14o the order moves results by up to about 10 %, and R3b
keeps R0's results.

- **R3b passes rule (a) at 14o**: 9/9 cells in band (worst median 1.007), no pool-wide systematic sign, Jaccard ≥ 0.999. At 2.50 Å
  it is 0-1.4 % above R0 in every replicate (k = 0/3 in all three cells), a small but one-signed difference at that geometry.
  Here the seniority-0 state's determinant order is the same under both orders, so the runs share most random numbers.
- **The screen question.** The unscreened runs admit 832-1,165 labels, 17-26 of them outside the screened pool (the screen keeps
  1,492-1,753 of 8,100), and diagonalize 1-5 % more determinants. Per-call cost is about the same as screened: sampling 680-1,550
  s, post-processing 650-770 s per (geometry, replicate), against 900-960 s and 580-950 s screened, both on a loaded machine.

## 6. Costs

| pool | warm-up, new rules (s) | of it, pair ordering (s) | R0's pair ordering (s) |
|---|---|---|---|
| N2 10o | 24-29 | 2-3 | 313-319 (1 worker) |
| Fe2S2 10o | 118-129 (psi_ref build ~56) | 2-3 | 604 (1 worker) |
| N2 14o screened | 1,310-1,690 (3 workers, loaded machine) | 35-72 | 6,600-9,440 (6 workers) |
| N2 14o unscreened, 2.50 Å | 3,249 (2 workers, loaded) | 740 | days (estimate) |

Wall times were measured while 15-20 other processes shared the 15 cores (load average 10-60), so they are upper bounds.

## 7. Caveats

- Pairing by seed is not common random numbers once an order changes a state's determinant order (§4).
- A pair-excited CSF below the reference energy gets a lowering even without coupling, in R3b exactly as in R0's bordered
  definition; none occurs in the 10o round-1 pools (checked by the review).
- The fermi rule is meaningful only in energy-ordered frames; main.py refuses it otherwise (Fe2S2 not run; the diagonal energy
  gap is its frame-independent counterpart and gives nearly the same states on N2, §3).
- A literal bit-string distance between Φ_b^{ia} and Φ_b cannot order pairs: it is 4 spin orbitals for every pair.
- One replicate set (3 seeds) per cell; R = 3 only; 1e8 and π/5 at 14o not run (§8).

## 8. What ran, what did not, what is still running (2026-11-15 08:30)

- **Done:** every 10o arm (§4); 14o screened π/4 R3b (9 cells) and unscreened π/4 R0-exact-fast (9 cells) at 1e5-1e7; one 14o R0
  rerun cell (bit-identical); offline: 10o all rules, 14o screened R0-exact-fast / R3b / random ×5, 14o unscreened R0-exact-fast
  (three geometries, built as warm-ups). Added 11:15-11:50 on owner request: Fermi distance (N2 10o) and diagonal energy gap
  (N2 10o, Fe2S2) end to end, both caps, 3 replicates (`logs/runner_end_to_end_10o_fermi_and_diagonal_gap.log`, 84 jobs, 0 failed).
- **Still running (11:50, 4 jobs at a time):** the 14o random null, seeds 1-2 done, seed 3 partway
  (`logs/runner_end_to_end_14o_screened_6.log`).
  Rerun `experiments/analyze_cheap_pair_excitation_orders_end_to_end.py` to fold in whatever finishes.
- **Not run (trimmed, in the declared order: the night ended first):** 14o at 1e8; 14o at π/5 (screened and unscreened); 14o
  diagonal gap and Fermi offline (both failed decisively at 10o); unscreened R3b and random offline; the random null beyond
  what finishes.
- **Commands to continue** (each resumes per cell): 1e8 for an arm is the same runner call without `--shots` (the family's list
  ends at 1e8; jobs and logs get no shots tag, so it is a new job, and the sweep driver runs only the missing budget); π/5 at 14o is
  `--caps fifth_pi` (warm-ups first; the reference there is R0-exact-fast, since no R0 exists at π/5).

## 9. Decisions for the owner

1. **Make R0-exact-fast the default order?** It is R0 up to near-ties R0's own solver decides; switching the default changes those
   few UCSFs (end to end: no change seen on Fe2S2) and every non-default cache key stays separate. Options: (a) switch the default
   (new cache entries for every pool; stored results stay R0's); (b) keep R0 as default and use R0-exact-fast only where R0 is too
   slow (unscreened 14o, new pools); (c) make R0's own tie handling exact first (compute R0's Δ with the secular equation inside
   `select_ia_pairs_parallel`, so both are one code path).
2. **The CSF-span screen at 14o:** the declared rule says it can go (§1). Whether the unscreened 14o runs become the 14o headline is
   yours; they used admitted-only donors.
3. **R3b:** passes at 14o and Fe2S2, misses on N2 10o within seed noise. Needed only where H_P cannot be diagonalized (Fe2S2
   22e16o).
4. **Fe2S2 at π/4: the diagonal-gap order halves R0's error (§4).** Options, each a testable arm: (a) offline, per order, count
   the determinants with zero amplitude in every UCSF and compare the admitted labels (R0 against diagonal gap, both caps), to
   separate cancellation from admission; (b) the diagonal-gap order on Fe2S2 22e16o at π/4; (c) take it as one more reason for
   π/5, where the order does not matter on Fe2S2 (0.203 mHa for every order).
5. **Inventory:** this study is not yet a row in `docs/unsolved/2026-10-21_experiment_inventory.md` (the main checkout has
   uncommitted edits to it); suggested row: "2026-11-15, branch `cheap-pair-excitation-orders`: pair orders and the CSF-span screen;
   R0-exact-fast = R0, R3b passes at 14o and Fe2S2 / misses N2 10o in noise, screen can go".
