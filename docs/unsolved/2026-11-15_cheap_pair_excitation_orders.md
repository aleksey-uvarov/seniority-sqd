# Cheap orders for a UCSF's pair excitations, and dropping the CSF-span screen (2026-11-15)

**Status (2026-11-15 23:30, final):** 10o complete: every order end to end at 5 replicates against an R0 rerun (owner, 13:30;
random orders 3 replicates per seed). 14o, screened, π/4, 1e5-1e7, 3 replicates: complete for R0-exact-fast, R3b, Fermi distance
and the random null. The diagonal gap at 14o ran at 1.10 Å (3 replicates) and 1.50 Å (1) before the owner cancelled the rest at
23:25; R3b-ψ₀ at 14o never started; 1e8 and π/5 at 14o were not run (§8). Decisions in §9. Branch `cheap-pair-excitation-orders`
(worktree `../seniority-sqd-cheap-pair-excitation-orders`), code `01c68f49` (not pushed). Data, logs and the design declared
before any comparison (with the owner's later amendments, its §8): main folder `experiments/cheap_pair_excitation_orders_2026-11-15/`
(`DECLARED_DESIGN.md`). Handoff: `docs/handoff_2026-11-15_cheap_pair_excitation_orders.md` (main folder, git-ignored). Every
table below: `end_to_end_analysis/table_all_orders.md` (`experiments/tabulate_cheap_pair_excitation_orders_all_orders.py`).
**2026-11-16 (§10):** owner's follow-ups: a one-sided rule (better than R0 is never a miss), error against wall time for every order,
the on-demand setting (only label-local orders qualify), a new local order (two-state lowering against the label's own CSF) and the
diagonal gap at 14o, both at the π/5 cap, now the cap for every further test; those runs started 02:09-02:16 and are not in §1-§9.

## 1. Answer first

- **R0's order costs seconds instead of hours with `global_energy_lowering_from_secular_equation` (R0-exact-fast).** It computes
  the same lowering from one `eigh` of the pool Hamiltonian and a secular-equation root per pair, with PyCI elements, and gives
  R0's order except near-ties that R0's own eigensolver decides (lowerings within 1e-10 Ha). End to end it gives R0's energies
  bit for bit in every 10o cell (N2 and Fe2S2, both caps, 5 replicates: 170 runs) and per-replicate ratios 0.991-1.001 at 14o
  (9 cells, 3 replicates). Pair ordering: 2-3 s per 10o pool (R0's whole warm-up: 575-581 s for N2, 667 s for Fe2S2, one core),
  35-51 s per screened 14o pool (R0's warm-up of these pools: 11,697 / 15,315 / 20,267 s on 5 workers each; corrected
  2026-11-16, §6), 740 s for the unscreened 14o pool at 2.50 Å (R0 there: days by the handoff's estimate). This
  removes bug ledger O-32's pair-ordering cost, and with it the reason to keep the CSF-span screen; the rest of the warm-up is
  Python and now dominates (§6).
- **R3b (two-state lowering against the pool ground state) passes the declared rule at N2 14o and on Fe2S2 10o, and fails it on
  N2 10o** (rule (a): every cell's median paired ratio in [0.95, 1.05], no systematic sign, Jaccard ≥ 0.9). 14o: 9/9 cells,
  per-replicate ratios 0.997-1.014. Fe2S2: identical energies (both caps, 5 replicates). N2 10o: 9/12 cells in band at π/4 and
  11/12 at π/5, every miss with R3b *below* R0 (medians 0.916-0.942). R0 against itself at another seed lands in the band in only
  8/12 of those cells at each cap (§4), so N2 10o cannot resolve ±5 % even with 5 replicates. R3b is needed only where the pool
  Hamiltonian cannot be diagonalized (Fe2S2 22e16o, 30,827 states).
- **The CSF-span screen can go (declared rule: unscreened matches or beats screened at equal shots).** With R0-exact-fast and
  no screen, N2 14o (π/4, R = 3, 1e5-1e7, 3 replicates) gives unscreened / screened error-ratio medians of 0.907-1.023 per cell,
  6 of 9 at or below 1 (1.10 Å: 1.006 / 0.982 / 0.908; 1.50 Å: 0.939 / 1.023 / 0.983; 2.50 Å: 0.968 / 1.009 / 0.994 at 1e5 /
  1e6 / 1e7), with 1-5 % more determinants and 17-26 admitted labels (about 2 %) that the screen drops. The unscreened runs
  rebuild only the admitted candidates (owner's choice), so the comparison mixes the screen and the donor source (measured
  2026-10-20 at µHa level, `2026-10-18_psi0_referenced_angles` § 7.4).
- **Every other order fails rule (a) end to end wherever it ran, except the diagonal gap on Fe2S2 at π/5**: R3b-ψ₀ (10o),
  Fermi distance (N2 10o and 14o), diagonal energy gap (N2 10o, Fe2S2 at π/4), random seeds 1-5 (everywhere). R3b-ψ₀ is worse than R0 where it differs (Fe2S2 π/4: ×1.38-1.59
  at 1e4-1e7, 0 of 5 replicates below R0). Fermi at 14o is better near equilibrium and worse stretched (1.10 Å, 1e7: 0.923, 3/3
  below R0; 2.50 Å, 1e6 / 1e7: 1.083 / 1.098, 0/3 below).
- **Under the π/4 cap, R0's order is not the best order.** On Fe2S2 10o the diagonal-gap order is below R0 in all 5 replicates
  at every budget and halves its error from 1e6 on (0.239 against 0.448 mHa at 1e7), with 11 % more determinants (14,596
  against 13,094). At π/5 every order gives 0.203-0.206 mHa on Fe2S2. On N2 14o at 2.50 Å all five random seeds are below R0 at
  1e6 and 1e7 (seed medians 0.910-0.971 and 0.909-0.982), with 6-8 % more determinants. Both fit bug ledger O-36 (which
  configurations the π/4 cap cancels exactly depends on the order); 14o at π/5 was not run, so that is untested there (§9 item 4).

## 2. What was run

| piece | where |
|---|---|
| knob `main.py --ucsf_pair_excitation_order` (+ `_seed`), rules in `ucsf_pair_excitation_orders.py`, sweep-driver forwarding | `01c68f49` |
| R0 bit-identity: worktree code through the sweep driver against the stored headline records | every N2 and Fe2S2 10o cell at π/4 and π/5 (102 cells: 3 replicates × 4-5 budgets × 4 pools × 2 caps), all identical |
| offline (Phase 2): every rule's UCSF cache built by a warm-up and compared with R0's | 10o: 4 pools × 2 caps × 10 orders; 14o screened π/4: R0-exact-fast, R3b; 14o unscreened π/4 2.50 Å: R0-exact-fast |
| R3b-ψ₀ on the rebuilt (sampled) states: stored runs' exported ψ₀, candidates rebuilt in both orders | 96 exported runs (N2 10o and Fe2S2, both caps) |
| end to end (Phase 3), R = 3, \|c\|² draws, headline settings | 10o: R0 rerun, R0-exact-fast, R3b, R3b-ψ₀, Fermi distance (N2), diagonal gap at 5 replicates; random seeds 1-5 at 3 replicates; both caps, all budgets. 14o: §5 |

Replicates 1-3 use the stored records' seeds; replicates 4-5 use sqdlab's `seed_for(salt, system, replicate)` with each study's
salt, which the runner checks against every stored seed before use. Settings: psi_0-referenced EN-CSF angles (donors
`round_candidates`), D_res > 1e-6 admission, exact PT without amplitude access, `--enforce_spin_symmetry`, per-state seeding,
enrichment between rounds, orbital rotation in post-processing; caps π/4 and π/5 (owner). Errors after the rotation against the
FCI energies of sqdlab's reference caches.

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
  (`offline_two_state_lowering_vs_angle_reference/summary.csv`). The declared design did not run it end to end; the owner's
  amendment did (§4), and it fails there too.
- **Near equilibrium the order hardly matters**: at N2 1.10 Å even a random order keeps every label but 1-2 above 0.99.

## 4. End to end, 10o: paired error ratios (order / R0), 5 replicates

Reference: R0 rerun through the same driver (bit-identical to the stored records in all 102 cells of replicates 1-3), 5
replicates per cell; the random orders have 3 replicates per seed, paired with R0's replicates 1-3. Ratios are error_order /
error_R0 after the rotation; k/n counts the replicates where the order's error is below R0's. The declared design had 3
replicates; the owner raised it to 5 at 10o (13:30). Against the 3-replicate tables (`c5b73807`) one verdict changes: the
diagonal gap on Fe2S2 at π/5 now passes (3/5 → 5/5 cells in band).

| order | pool | cap | cells with median in [0.95, 1.05] / cells | worst median ratio (order / R0) | systematic sign | smallest admitted-label Jaccard | rule (a) |
|---|---|---|---|---|---|---|---|
| R0-exact-fast | N2 10o | π/4, π/5 | 12/12, 12/12 (identical energies) | 1.000 | no | 1.000 | pass |
| R0-exact-fast | Fe2S2 | π/4, π/5 | 5/5, 5/5 (identical energies) | 1.000 | no | 1.000 | pass |
| R3b | Fe2S2 | π/4, π/5 | 5/5, 5/5 (identical energies) | 1.000 | no | 1.000 | pass |
| R3b | N2 10o | π/4 | 9/12 | 0.916 | no | 0.976 | **fail** |
| R3b | N2 10o | π/5 | 11/12 | 0.940 | no | 0.983 | **fail** |
| R3b-ψ₀ | N2 10o | π/4 | 6/12 | 2.448 | no | 0.966 | fail |
| R3b-ψ₀ | N2 10o | π/5 | 9/12 | 1.095 | no | 0.975 | fail |
| R3b-ψ₀ | Fe2S2 | π/4 | 0/5 | 1.589 | no | 0.948 | fail |
| R3b-ψ₀ | Fe2S2 | π/5 | 3/5 | 1.108 | no | 0.955 | fail |
| Fermi distance | N2 10o | π/4 | 8/12 | 0.802 | no | 0.975 | fail |
| Fermi distance | N2 10o | π/5 | 9/12 | 0.795 | no | 0.975 | fail |
| diagonal energy gap | N2 10o | π/4 | 5/12 | 1.823 | no | 0.950 | fail |
| diagonal energy gap | N2 10o | π/5 | 8/12 | 1.123 | no | 0.976 | fail |
| diagonal energy gap | Fe2S2 | π/4 | 0/5 | 0.534 | yes, all below R0 | 0.929 | fail (better) |
| diagonal energy gap | Fe2S2 | π/5 | 5/5 | 0.954 | no | 0.938 | pass |
| random, seeds 1 / 2 / 3 / 4 / 5 | N2 10o | π/4 | 6 / 5 / 5 / 5 / 4 of 12 | 0.773 / 0.649 / 0.804 / 0.867 / 2.652 | no | 0.975 / 0.966 / 0.968 / 0.975 / 0.960 | fail |
| random, seeds 1 / 2 / 3 / 4 / 5 | N2 10o | π/5 | 6 / 4 / 4 / 7 / 8 of 12 | 1.106 / 1.304 / 1.489 / 1.082 / 1.380 | no | 0.967 / 0.983 / 0.968 / 0.975 / 0.975 | fail |
| random, seeds 1 / 2 / 3 / 4 / 5 | Fe2S2 | π/4 | 0 / 2 / 3 / 0 / 0 of 5 | 3.020 / 0.884 / 1.187 / 2.356 / 1.706 | seeds 1, 4, 5 all above R0 | 0.876 / 0.946 / 0.945 / 0.915 / 0.902 | fail |
| random, seeds 1 / 2 / 3 / 4 / 5 | Fe2S2 | π/5 | 2 / 4 / 2 / 2 / 2 of 5 | 1.374 / 1.166 / 1.162 / 1.262 / 1.228 | no | 0.911 / 0.929 / 0.929 / 0.938 / 0.936 | fail |

Median errors after the rotation at the largest budget (1e7):

| pool | cap | R0 (mHa) | R0-exact-fast (mHa) | R3b (mHa) | R3b-ψ₀ (mHa) | Fermi (mHa) | diagonal gap (mHa) | random seeds 1 / 2 / 3 / 4 / 5 (mHa) |
|---|---|---|---|---|---|---|---|---|
| N2 1.10 Å | π/4 | 0.049 | 0.049 | 0.049 | 0.048 | 0.051 | 0.049 | 0.046 / 0.047 / 0.052 / 0.048 / 0.048 |
| N2 1.50 Å | π/4 | 0.121 | 0.121 | 0.117 | 0.145 | 0.126 | 0.126 | 0.119 / 0.124 / 0.119 / 0.121 / 0.125 |
| N2 2.50 Å | π/4 | 0.280 | 0.280 | 0.257 | 0.295 | 0.279 | 0.268 | 0.245 / 0.268 / 0.246 / 0.255 / 0.210 |
| N2 1.10 Å | π/5 | 0.046 | 0.046 | 0.046 | 0.049 | 0.048 | 0.050 | 0.045 / 0.046 / 0.049 / 0.048 / 0.046 |
| N2 1.50 Å | π/5 | 0.119 | 0.119 | 0.119 | 0.122 | 0.117 | 0.123 | 0.110 / 0.156 / 0.133 / 0.114 / 0.123 |
| N2 2.50 Å | π/5 | 0.242 | 0.242 | 0.233 | 0.264 | 0.236 | 0.271 | 0.217 / 0.238 / 0.208 / 0.216 / 0.238 |
| Fe2S2 | π/4 | 0.448 | 0.448 | 0.448 | 0.699 | — | 0.239 | 0.769 / 0.422 / 0.464 / 0.741 / 0.677 |
| Fe2S2 | π/5 | 0.203 | 0.203 | 0.203 | 0.203 | — | 0.203 | 0.204 / 0.204 / 0.204 / 0.203 / 0.206 |

**Fe2S2 at π/4.** Diagonal gap / R0, median of 5 replicates (5/5 below R0 at every budget): 0.944 at 1e3, 0.729 at 1e4, 0.639
at 1e5, 0.535 at 1e6, 0.534 at 1e7 (replicates at 1e7: 0.528-0.534). The determinant count has saturated by 1e6. Median
determinants at 1e7 by order, with the 1e7 error from the table above: R3b-ψ₀ 12,426 (0.699 mHa); random seeds 13,068 / 13,898 /
13,316 / 12,988 / 13,214 (0.769 / 0.422 / 0.464 / 0.741 / 0.677); R0 13,094 (0.448); diagonal gap 14,596 (0.239). The order
with the most determinants has the lowest error and the one with the fewest the highest, but the relation is not monotone
in between (R0 beats random seeds with more determinants). At π/5 every order and seed reaches 14,908-14,994 determinants
(medians) and 0.203-0.206 mHa. Every order lists the same determinants per state (§3), so the determinants missing at π/4 are
either amplitudes the order's π/4 cap cancels exactly (O-36) or come from admitted labels that differ (smallest Jaccard per cell
0.929-0.966 for the diagonal gap at 1e5-1e7); §9 item 4 (a) separates the two. Every run has ⟨S²⟩ < 1e-14.

**R3b's misses on N2 10o** (median of 5, k/5): π/4 1.50 Å 1e4 0.942 (3/5), 1.50 Å 1e7 0.938 (4/5), 2.50 Å 1e7 0.916 (3/5);
π/5 1.50 Å 1e4 0.940 (3/5). It is identical to R0 at 1.10 Å (its one differing CSF changes no energy).

**How to read the band.** R0 against itself at the next replicate's seed (`r0_seed_noise.csv`: 5 cyclic ratios per cell)
spans 0.63-1.71 per ratio at N2 10o, with cell medians 0.87-1.12. Only 8 of 12 of those medians fall in [0.95, 1.05] at each
cap; on Fe2S2 5/5 at π/4 and 4/5 at π/5. Where an order differs in a heavily drawn state, that state's determinant list
comes out in another order, so the same seed draws other determinants (N2 10o 2.50 Å: label 0's 252 determinants are
reordered; at 1.10 Å and at 14o 2.50 Å they are not). Those runs are independent samples and scatter like R0's own seed-to-seed
ratios, so on N2 10o the band rejects orders on noise as much as on states. Not run: a control with R0's states and a permuted
determinant order (it would isolate this effect).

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
through the same driver is bit-identical to them, rotation included). Median ratio error_order / error_R0 after the rotation per
cell, with k/n (replicates below R0); "=" marks identical energies in every replicate. Per-replicate ratios:
`end_to_end_analysis/table_14o.md`. The diagonal gap is incomplete (cancelled, §8).

| geometry | shots | R0 error, median (mHa) | R0-exact-fast | R3b | Fermi distance | diagonal gap | random seeds 1 / 2 / 3 / 4 / 5 | unscreened R0-exact-fast / screened R0 |
|---|---|---|---|---|---|---|---|---|
| 1.10 Å | 1e5 | 2.311 | 1.000 (1/3) | 1.000 (1/3) | 0.983 (2/3) | 0.913 (2/3) | 0.962 / 0.984 / 1.022 / 0.963 / 0.963 | 1.006 (1/3) |
| 1.10 Å | 1e6 | 1.007 | 1.000 (3/3) | 1.000 (3/3) | 0.959 (2/3) | 0.988 (3/3) | 1.037 / 1.007 / 0.995 / 1.024 / 1.018 | 0.982 (3/3) |
| 1.10 Å | 1e7 | 0.484 | 1.000 (1/3) | 1.000 (1/3) | 0.923 (3/3) | 0.962 (3/3) | 0.983 / 0.978 / 0.971 / 0.976 / 0.961 | 0.908 (3/3) |
| 1.50 Å | 1e5 | 4.883 | 1.000 (0/3) | 1.000 (1/3) | 0.860 (3/3) | 0.886 (1/1) | 0.897 / 0.905 / 0.913 / 0.963 / 0.931 | 0.939 (2/3) |
| 1.50 Å | 1e6 | 1.908 | 1.000 (2/3) | 0.999 (2/3) | 1.039 (1/3) | 1.017 (0/1) | 1.064 / 1.075 / 1.056 / 1.042 / 1.094 | 1.023 (1/3) |
| 1.50 Å | 1e7 | 0.950 | 0.999 (2/3) | 1.000 (2/3) | 0.961 (2/3) | 1.016 (0/1) | 0.996 / 0.981 / 1.074 / 0.994 / 1.251 | 0.983 (2/3) |
| 2.50 Å | 1e5 | 8.330 | 1.000 (0/3) = | 1.000 (0/3) | 0.998 (2/3) | not run | 1.141 / 0.933 / 1.029 / 0.928 / 1.043 | 0.968 (2/3) |
| 2.50 Å | 1e6 | 5.399 | 1.000 (0/3) = | 1.007 (0/3) | 1.083 (0/3) | not run | 0.918 / 0.947 / 0.971 / 0.910 / 0.953 | 1.009 (1/3) |
| 2.50 Å | 1e7 | 3.840 | 1.000 (1/3) | 1.002 (0/3) | 1.098 (0/3) | not run | 0.910 / 0.928 / 0.982 / 0.943 / 0.909 | 0.994 (2/3) |

At 1e7, median error after the rotation (mHa) / median determinant count:

| geometry | R0 | R0-exact-fast | R3b | Fermi distance | diagonal gap | random seeds 1 / 2 / 3 / 4 / 5 | unscreened R0-exact-fast |
|---|---|---|---|---|---|---|---|
| 1.10 Å | 0.484 / 105,556 | 0.485 / 105,556 | 0.485 / 105,556 | 0.457 / 105,781 | 0.474 / 106,975 | 0.481 / 0.474 / 0.466 / 0.483 / 0.465; 111,137 / 111,822 / 111,894 / 110,426 / 111,574 | 0.435 / 111,362 |
| 1.50 Å | 0.950 / 147,459 | 0.941 / 147,275 | 0.957 / 147,215 | 0.914 / 146,633 | 0.923 / 145,917 (1 replicate) | 0.946 / 0.932 / 1.010 / 0.946 / 1.189; 156,295 / 156,733 / 156,234 / 156,285 / 153,818 | 0.956 / 151,417 |
| 2.50 Å | 3.840 / 155,695 | 3.840 / 155,695 | 3.849 / 155,824 | 4.173 / 152,505 | not run | 3.566 / 3.632 / 3.898 / 3.620 / 3.491; 168,388 / 165,307 / 168,131 / 165,382 / 167,865 | 3.817 / 163,372 |

- **R0-exact-fast passes rule (a)**: 9/9 cells, per-replicate ratios 0.991-1.001, identical energies at 2.50 Å for 1e5 and 1e6.
- **R3b passes rule (a)**: 9/9 cells in band (worst median 1.007), no pool-wide systematic sign, Jaccard ≥ 0.999. At 2.50 Å it is
  0-1.4 % above R0 in every replicate (k = 0/3 in all three cells), a small but one-signed difference at that geometry. Here the
  seniority-0 state's determinant order is the same under both orders, so the runs share most random numbers.
- **Fermi distance fails**: 5/9 cells in band, worst median 0.860. It is below R0 at 1.10 Å (1e7: 0.917-0.973, 3/3) and above
  it at 2.50 Å (1e6, 1e7: 1.041-1.116 per replicate, 0/3 in both), where it reaches 2-3 % fewer determinants per replicate.
- **Diagonal gap: no verdict** (1.10 Å complete, 0.913 / 0.988 / 0.962 at 1e5 / 1e6 / 1e7; 1.50 Å one replicate; 2.50 Å not run).
- **The random null fails for every seed** (4 / 4 / 6 / 6 / 5 of 9 cells in band; worst seed medians 1.141 / 0.905 / 0.913 /
  0.910 / 1.251). Every seed reaches 4-8 % more determinants than R0 at 1e7 (1.10 Å: 110,426-111,894 against 105,556; 2.50 Å:
  165,307-168,388 against 155,695), and at 2.50 Å every seed is below R0 at 1e6 and 1e7. The deterministic orders (R0-exact-fast,
  R3b, Fermi, diagonal gap) stay within 3 % of R0's count per replicate (0.970-1.018).
- **The screen question.** The unscreened runs admit 832-1,165 labels, 17-26 of them outside the screened pool (the screen keeps
  1,492-1,753 of 8,100), and diagonalize 1-5 % more determinants. Per-call cost is about the same as screened: sampling 680-1,550
  s, post-processing 650-770 s per (geometry, replicate), against 900-960 s and 580-950 s screened, both on a loaded machine.

## 6. Costs

| pool | warm-up, new rules (s) | of it, pair ordering (s) | R0's pair ordering (s) |
|---|---|---|---|
| N2 10o | 24-29 | 2-3 | 313-319 (1 worker) |
| Fe2S2 10o | 118-129 (psi_ref build ~56) | 2-3 | 604 (1 worker) |
| N2 14o screened, R0-exact-fast / R3b | 1,310-1,690 (3 workers, loaded machine) | 35-72 | 6,600-9,440 (6 workers) |
| N2 14o screened, Fermi / diagonal gap | 805-838 | not timed separately | |
| N2 14o unscreened, 2.50 Å | 3,249 (2 workers, loaded) | 740 | days (estimate) |

Wall times were measured while other processes shared the 15 cores (load average 10-60 overnight), so they are upper bounds.

**Correction (2026-11-16): R0's costs above are understated.** The 10o values (313-319 s) are the 2026-10-26 branch's builds of
466-label pools (seniority ≤ 6); at this study's 512 labels R0's warm-up takes 575 / 576 / 581 s (N2 1.10 / 1.50 / 2.50 Å) and 667 s
(Fe2S2), timed 2026-11-16 into an empty scratch cache on an idle machine, one worker (logs: data directory
`logs/r0_warmup_timing_2026-11-16/`; the N2 caches equal the stored ones bit for bit, Fe2S2 to the last bit). The 14o values
(6,599-9,442 s, also in §5's table) are the 2026-10-08 builds of the seniority ≤ 8 pools (1,432-1,620 CSFs); the R0 entries this
study cloned were built 2026-10-31 in 11,697 / 15,315 / 20,267 s (main.py's total; 5 workers each, three geometries at once under
memory pressure; main folder `experiments/n2_no_seniority_cap_reruns_2026-10-31/logs/warmup_*.log`, tied to the cache keys by its
`chain.log`).

## 7. Caveats

- Pairing by seed is not common random numbers once an order changes a state's determinant order (§4).
- A pair-excited CSF below the reference energy gets a lowering even without coupling, in R3b exactly as in R0's bordered
  definition; none occurs in the 10o round-1 pools (checked by the review).
- The fermi rule is meaningful only in energy-ordered frames; main.py refuses it otherwise (Fe2S2 not run; the diagonal energy
  gap is its frame-independent counterpart and gives nearly the same states on N2, §3).
- A literal bit-string distance between Φ_b^{ia} and Φ_b cannot order pairs: it is 4 spin orbitals for every pair.
- Replicates: 5 per cell at 10o (random orders 3 per seed), 3 at 14o; R = 3 only. The Fe2S2 cross-order relation between
  determinant count and error (§4) is across orders, one pool, two caps.

## 8. What ran and what did not (final, 2026-11-15 23:30)

- **Done:** 10o every order end to end at 5 replicates, both caps, all budgets
  (`logs/runner_end_to_end_10o_five_replicates.log`: 506 jobs, 231 already done, 0 failed); 14o screened π/4 1e5-1e7 for
  R0-exact-fast, R3b, Fermi distance and random seeds 1-5, 3 replicates (`runner_end_to_end_14o_screened_6.log`,
  `runner_end_to_end_14o_screened_missing_orders.log`: 0 failed); 14o unscreened π/4 R0-exact-fast (9 cells); one 14o R0 rerun
  cell (bit-identical); offline: 10o all rules, 14o screened R0-exact-fast / R3b / random ×5, 14o unscreened R0-exact-fast.
- **Cancelled by the owner at 23:25** (to free the machine): the diagonal gap at 14o for 1.50 Å replicates 2-3 (replicate 2's
  post-processing was killed 1 min in; its sampling outputs are on disk, without energies) and 2.50 Å (warm-up not started);
  R3b-ψ₀ at 14o (not started). The analysis counts only finished runs.
- **Not run:** 14o at 1e8; 14o at π/5 (screened and unscreened); 14o offline for the diagonal gap and Fermi; unscreened R3b and
  random.
- **Commands to continue** (each resumes per cell; a job whose log has no exit line reruns once that log is 2 h old): the
  cancelled rows are the runner call with `--families n2_14o_screened --caps quarter_pi --rules diagonal_energy_gap
  two_state_lowering_vs_angle_reference --shots 100000 1000000 10000000`; 1e8 is the same call without `--shots`; π/5 at 14o is
  `--caps fifth_pi` (warm-ups first; the reference there is R0-exact-fast, since no R0 exists at π/5). Then rerun
  `experiments/analyze_cheap_pair_excitation_orders_end_to_end.py` and the `tabulate_*` scripts.

## 9. Decisions for the owner

1. **Make R0-exact-fast the default order?** It is R0 up to near-ties R0's own solver decides; end to end it changed no energy at
   10o (170 runs) and moved 14o by at most 0.9 % per replicate. Switching the default changes those few UCSFs, and every
   non-default cache key stays separate. Options: (a) switch the default (new cache entries for every pool; stored results stay
   R0's); (b) keep R0 as default and use R0-exact-fast only where R0 is too slow (unscreened 14o, new pools); (c) make R0's own
   tie handling exact first (compute R0's Δ with the secular equation inside `select_ia_pairs_parallel`, so both are one code
   path). **Owner, 2026-11-16: (a), in a later session** (TODO with the cache-key caveat in bug ledger O-32).
2. **The CSF-span screen at 14o:** the declared rule says it can go (§1). Whether the unscreened 14o runs become the 14o headline is
   yours; they used admitted-only donors.
3. **R3b:** passes at 14o and Fe2S2, misses on N2 10o in 4 cells, all below R0, where R0 against itself misses in 4 of 12 cells
   per cap. Needed only where H_P cannot be diagonalized (Fe2S2 22e16o).
4. **Under π/4, R0's order is not the best (Fe2S2 10o: the diagonal gap ×0.53 with 11 % more determinants; N2 14o 2.50 Å:
   random orders ×0.91-0.98 at 1e6-1e7 with 6-8 % more).** Options, each a testable arm: (a) offline, per order, count the
   determinants with exactly zero amplitude in every UCSF and compare the admitted labels (Fe2S2 10o and N2 14o 2.50 Å; R0,
   diagonal gap, random), to separate cancellation from admission; (b) the diagonal-gap order on Fe2S2 22e16o at π/4; (c) R0 and
   two random seeds at 14o under π/5, to test whether the 14o effect is the cap's; (d) take it as one more reason for π/5, where
   the order does not matter on Fe2S2 (0.203-0.206 mHa for every order).
5. **Inventory:** this study is not yet a row in `docs/unsolved/2026-10-21_experiment_inventory.md` (the main checkout has
   uncommitted edits to it); suggested row: "2026-11-15, branch `cheap-pair-excitation-orders`: pair orders and the CSF-span screen;
   R0-exact-fast = R0 (seconds), R3b passes at 14o and Fe2S2 / misses N2 10o in noise, screen can go, under π/4 R0's order is not
   the best (Fe2S2 diagonal gap ×0.53)".

## 10. Follow-ups (owner, 2026-11-16)

**One-sided rule.** Owner: an order that is better than R0 must not count as a miss. Re-scored from `pairs.csv` (a cell is worse if
its median ratio exceeds 1.05; a pool fails if any cell is worse or every replicate of every cell is above R0; not part of §4's
declared rule):

| order | N2 10o, cells worse (π/4, π/5) | Fe2S2 10o (π/4, π/5) | N2 14o screened π/4 | one-sided |
|---|---|---|---|---|
| R0-exact-fast | 0, 0 | 0, 0 | 0 | pass |
| R3b | 0, 0 (its §4 misses are all below R0) | 0, 0 | 0 | pass |
| diagonal energy gap | 1 (×1.82), 2 (×1.05, ×1.12) | 0, 0 (×0.53-0.94 at π/4) | 0 (1.10 Å; 1.50 Å one replicate) | fails N2 10o |
| Fermi distance | 1, 2 | not run | 2 (×1.10 at 2.50 Å) | fail |
| R3b-ψ₀ | 6, 2 | 5, 2 | not run | fail |
| random, seeds 1-5 | 1-6, 1-5 per seed | 0-5, 1-3 per seed | 0-2 per seed | fail (seed 4 passes at 14o) |

R0 against itself (next replicate's seed) is worse than 1.05 in 4 / 3 of 12 N2 10o cells (π/4 / π/5), so one-sided ±5 % still
reads noise as misses there. The diagonal gap's ×1.82 is not noise: N2 10o 2.50 Å, π/4, 1e4, all five replicates ×1.76-2.06
(3.0 against 1.6 mHa, 13-28 % fewer determinants per replicate); at π/5 the same geometry is ×1.04-1.24 at 1e7, again five of five. The gap
ranks a pair by its diagonal energy alone; in stretched N2 the near-degenerate π → π* pair moves matter through their coupling.

**On-demand building.** If labels are built on demand and each UCSF is prepared on hardware, the order must come from polynomial
classical work local to the label. R0, R0-exact-fast and R3b need the pool Hamiltonian (all K labels; K ≈ 2^(n-1) at half filling
without a seniority cap), so they do not qualify. Of the local orders tested, only the diagonal gap comes close (above).

**New local order (b): `two_state_lowering_vs_own_csf`.** The two-state lowering of Φ_b^{ia} against the label's own CSF Φ_b: the
diagonal gap plus the coupling ⟨Φ_b|H|Φ_b^{ia}⟩, which for a closed pair moved i → a is the exchange integral (ia|ia) up to a sign
(`ucsf_pair_excitation_orders.pair_transfer_couplings`; test `test_own_csf_coupling_is_the_pair_transfer_exchange_integral` checks it
against the determinant Hamiltonian for every pair of an H6 pool, every seniority). Cost per pair: the gap's diagonal energies plus
one integral; 20 s warm-up at N2 10o.

**Runs started 02:09-02:16 (π/5, the owner's cap for every further test; DECLARED_DESIGN.md §9, written before any result):**
(b) at 10o (N2 ×3, Fe2S2), 5 replicates, against the π/5 R0 reruns; (a) the diagonal gap and (b) at screened 14o, 1e5-1e7, 3
replicates, against R0-exact-fast at π/5 (no R0 exists at 14o π/5; its warm-up is 3-5.6 h per geometry). Table:
`experiments/tabulate_cheap_pair_excitation_orders_fifth_pi_one_sided.py` → `end_to_end_analysis/table_fifth_pi_one_sided.md`.
Results: not yet.

**Error against wall time.** `experiments/plot_cheap_pair_excitation_orders_error_against_wall_time.py` → data directory
`end_to_end_analysis/figures/{n2_10o10e,fe2s2_10o10e,n2_14o10e}_error_against_wall_time_by_pair_order.{png,pdf}`. Wall time of one
result = the order's UCSF warm-up (main.py's total, less the CSF-span screen solve, which only R0's 14o build ran) + that budget's
sampling + post-processing; only the warm-up's pair ordering depends on the order, the rest on the machine's load when each batch
ran. At the largest budget R0 takes ×8-13 the other orders' time at N2 10o, ×4 at Fe2S2 10o and ×5-12 at N2 14o.

**Why R0-exact-fast is fast.** Every bordered matrix of R0 shares the pool block H_P. One `eigh` of H_P turns each into an
arrowhead matrix whose lowest eigenvalue is the root of the scalar secular equation λ − ε = Σ_m g_m² / (λ − E_m), found by
bisection; and every matrix element comes from one PyCI sparse operator instead of a Python Slater-Condon loop. Same number, exact:
O(K³ + K²·P̄) instead of O(K³·P̄).
