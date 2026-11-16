# The order of pair excitations in a UCSF

**Status (2026-11-16):** open. One page for the whole question. It replaces the 2026-11-15 report and folds in the 2026-10-26
study (both kept in git, Appendix B). Owner decisions so far: R0-exact-fast becomes the default order (later session; bug ledger
O-32); every further test uses the π/5 cap; orders are judged one-sided. **Running:** N2 (10e,14o) at π/5 for the diagonal gap and
the two-state lowering against the label's own CSF (§8); their results will be added here.

## Summary

- **What the order is.** A UCSF applies one pair rotation per pair excitation i → a. The rotations do not commute, so the order
  changes the amplitudes, never the determinant list. It matters only for |c|² draws, and most under the π/4 cap (§1).
- **R0, the original order**, ranks pairs by how much each lowers the ground energy of the whole CSF pool (§2). It costs one
  pool-sized eigenproblem per pair: 10 min per N2 (10e,10o) pool, 3-6 h per screened N2 (10e,14o) pool on 5 cores.
- **R0-exact-fast** computes the same number exactly in seconds, from one diagonalization and a scalar equation per pair (§3). It
  reproduces R0 except where two pairs tie to 1e-10 Ha, and gives identical energies in all 170 (10e,10o) runs. To become the default.
- **12 alternatives were proposed, 10 scored offline, 9 end to end** (§4).
- **Judged one-sided** (owner): an order fails only if it is worse than R0, by more than 5 % in some budget's median (§5).
- **Who won (§6).** π/4: R0-exact-fast and R3b reproduce R0; the lowest errors come from other orders (diagonal gap on Fe2S2,
  ×0.53; random orders on stretched N2 14o). π/5: the order hardly matters (Fe2S2: every order 0.203-0.206 mHa). Uncapped: untested.
- **Scaling (§7).** Every order is polynomial in the pool size K, but K grows like 2^(n-1); and the UCSF state itself is exponential
  in n whatever the order. What separates orders is whether they need the whole pool (global) or only the label (local).
- **On demand, with UCSFs on hardware (§8),** only local orders qualify. The diagonal gap is the best tested one but fails at
  stretched N2 under π/4 (×1.8). A new local order adds the coupling (ia|ia); at (10e,10o) π/5 it is within seed noise. 14o pending.

## 1. When does the order matter?

A UCSF for open-shell label b (the set of singly occupied orbitals) is U_b = Π_k exp(θ_k G_k) Φ_b: Φ_b is one CSF on b, G_k moves
the doubly occupied pair i_k to the empty orbital a_k, and θ_k are the EN-CSF angles. Every pair is kept; only the order of the
product is chosen.
- **Same determinants in every order** (checked in every pool): each UCSF lists its label's complete M_S = 0 determinant set.
- **Different amplitudes.** Rotations that share an orbital do not commute. With large angles the order decides where a label's
  weight goes; one sector-local order (R1) moved a heavy closed-shell determinant from probability 0.054 to 3.5e-5 (§6).
- **|c|² draws only.** Admission by D_res and exact PT without amplitude access read only the determinant lists. With flat draws
  within each state (1/n per listed determinant) nothing reads an amplitude, so the order is irrelevant and a label built on demand
  is just its determinant list.
- **The π/4 cap** makes some configurations cancel exactly (bug ledger O-36), and which ones cancel depends on the order. This is why
  orders differ more at π/4 than at π/5.

## 2. How was the order computed originally? (R0)

The pool has one CSF per label, P = Σ_c |Φ_c⟩⟨Φ_c|, and pool Hamiltonian PHP = Σ_m E_m |χ_m⟩⟨χ_m| with ground state E_0, χ_0.
For label b and pair i → a, the pair-excited CSF x = Φ_b^{ia} has the same label but lies outside the pool (Px = 0); ε = ⟨x|H|x⟩.
R0 adds x to the pool and measures the drop of the lowest eigenvalue:

  Δ_b(ia) = λ_min(P_x H P_x) − λ_min(PHP) ≤ 0,  P_x = P + |x⟩⟨x|.

Pairs are applied largest lowering first; lowerings within 1e-10 Ha count as ties, ordered by pair index. Equivalently (Löwdin
partitioning), λ is the lowest root of λ − ε = Σ_m |⟨χ_m|H|x⟩|² / (λ − E_m), which involves every eigenpair of the pool: the
order of one label depends on all K labels.

## 3. Why is R0-exact-fast so much faster than R0?

They compute the same Δ.
- **R0, per pair:** copy PHP into a new dense (K+1) × (K+1) matrix, fill its new row with K matrix elements computed one by one in
  Python (Slater-Condon between CSFs), and find its lowest eigenvalue iteratively. N2 (10e,10o): 3,520 pairs × (512 elements + one
  eigensolve of size 513). Unscreened N2 (10e,14o): 75,029 pairs × (8,100 elements + size 8,101), estimated at days.
- **R0-exact-fast:** every one of those matrices shares the block PHP. Diagonalize it once; in its eigenbasis each bordered matrix is
  an arrowhead (diagonal E_m plus one row g_m = ⟨χ_m|H|x⟩), whose lowest eigenvalue is exactly the lowest root of the secular
  equation above, found by bisection. All matrix elements come from one compiled sparse PyCI operator (CᵀH_det C).
- **Exact, not approximate:** the orders agree except at near-ties inside R0's own 1e-10 Ha band, which R0's iterative solver
  decides (Fe2S2 2 of 512 labels, screened 14o 2-5 per geometry). Cost: O(K³ + K²P̄) instead of O(K³P̄) (P̄ = pairs per label).

| pool | R0, whole warm-up | R0-exact-fast, pair ordering |
|---|---|---|
| N2 (10e,10o), 512 labels | 575-581 s (1 core) | 2-3 s |
| Fe2S2 (10e,10o), 512 labels | 667 s (1 core) | 2-3 s |
| N2 (10e,14o) screened, 1,492-1,753 labels | 11,697 / 15,315 / 20,267 s (5 cores each; 1.10 / 1.50 / 2.50 Å) | 35-51 s |
| N2 (10e,14o) unscreened, 8,100 labels | days (estimate) | 740 s (of it `eigh` 58 s) |

## 4. How many alternatives were proposed, scored offline, and scored end to end?

Three rounds: 2026-10-26 (before the π/4 cap applied to every angle; one replicate in most cells), 2026-11-15 (π/4 and π/5, 5
replicates at (10e,10o), 3 at (10e,14o)), 2026-11-16 (π/5). "Local" = needs only the label itself.

| order | idea | local? | offline | end to end |
|---|---|---|---|---|
| R1 | the pair pool's amplitude order, same for every label | yes | 10-26 | 10-26 |
| R2 | the label's own EN-CSF angles, largest first | yes | 10-26 | 10-26 |
| R3a | two-state lowering of x against ψ_ref | yes | 10-26 | no (failed offline) |
| R3b | two-state lowering of x against the pool ground state χ_0 (R0's m = 0 term) | no | 10-26, 11-15 | 11-15 |
| R0-exact-fast | R0's lowering from the secular equation | no | 11-15 | 11-15 |
| diagonal energy gap | ascending ε − ⟨Φ_b\|H\|Φ_b⟩ (no coupling) | yes | 11-15, 11-16 | 11-15, 11-16 |
| Fermi distance | ascending (i_F − i) + (a − a_F) in orbital index; energy-ordered frames only | yes | 11-15 | 11-15 |
| random, 5 seeds | the null | yes | 11-15 | 11-15 |
| R3b-ψ₀ | two-state lowering against ψ_ref (round 1) or the round's ψ₀ | yes | 11-15 | 11-15 (owner added) |
| two-state lowering vs own CSF | the gap plus the coupling ⟨Φ_b\|H\|x⟩ = ±(ia\|ia) | yes | 11-16 | 11-16 |
| orbital-energy gap ε_a − ε_i | needs canonical orbitals | yes | dropped (owner) | — |
| pCCD pair amplitudes | rank i → a by \|t_i^a\| of one pCCD solve | yes | proposed 11-16, not built | — |

12 proposed, 10 scored offline, 9 end to end. The owner added Fermi, the diagonal gap and R3b-ψ₀ end to end although they failed
offline.

## 5. How is an order judged? ("what is a miss")

Per cell (system, geometry, cap, shot budget): the paired ratio error_order / error_R0 per replicate (same seed), after the orbital
rotation, against FCI; then the median over replicates.
- **Declared rule (11-15), two-sided:** every cell's median in [0.95, 1.05], no systematic sign, admitted-label Jaccard ≥ 0.9. It
  counted being better than R0 as a miss.
- **Owner, 2026-11-16, one-sided:** a cell fails only if its median exceeds 1.05; a system fails if any cell fails or every
  replicate of every cell is above R0. Cells below 0.95 are reported as better.
- **Noise floor.** R0 against itself at the next replicate's seed is worse than 1.05 in 4 / 3 of 12 N2 (10e,10o) cells (π/4 / π/5);
  single ratios span 0.63-1.71. Seeds are not common random numbers once an order reorders a state's determinants, so on N2
  (10e,10o) ±5 % partly measures noise. A cell where every replicate is worse is the stronger signal.

## 6. Who won under each cap?

"Reproduces R0" = passes the one-sided rule; "lowest error" = below R0 in every replicate.

**π/4** (11-15; (10e,10o) 5 replicates, (10e,14o) 3):
- Reproduce R0: R0-exact-fast (identical energies at (10e,10o); ratios 0.991-1.001 at (10e,14o)) and R3b (its (10e,10o) misses of
  the two-sided rule are all below R0; identical on Fe2S2).
- Lowest error: **Fe2S2, the diagonal gap**: 0.239 against 0.448 mHa at 1e7, below R0 in 5/5 replicates at every budget, 11 % more
  determinants. **N2 (10e,14o) 2.50 Å, random orders**: all five seeds ×0.91-0.98 at 1e6-1e7, 6-8 % more determinants. N2
  (10e,14o) 1.10 Å, Fermi ×0.92 at 1e7, but ×1.08-1.10 at 2.50 Å. N2 (10e,10o): nothing beyond noise.
- Fail: the diagonal gap on N2 (10e,10o) 2.50 Å at 1e4 (×1.76-2.06 in 5/5 replicates, 3.0 against 1.6 mHa, 13-28 % fewer
  determinants); R3b-ψ₀ (Fe2S2 ×1.11-1.59); random seeds (up to ×3.0 on Fe2S2).
- Under π/4, R0's order is therefore not the best order; the cause is not separated from the exact cancellations of O-36.

**π/5** (11-15 and 11-16):
- Fe2S2: every order and seed 0.203-0.206 mHa at 1e7; R0-exact-fast, R3b, the diagonal gap and the own-CSF order pass.
- N2 (10e,10o): R0-exact-fast and R3b pass. The other deterministic orders have 2-5 cells above 1.05 but at most ×1.12, the
  range of R0's own noise, except the diagonal gap at 2.50 Å, 1e6-1e7: worse in 5/5 replicates (×1.02-1.24). Random seeds reach
  ×1.49.
- N2 (10e,14o): running (§8).

**Uncapped (angles up to π/2):** not tested. The 10-26 round capped only ψ_ref's own angle (other angles were raw first-order
ratios, unbounded); there R1 and R2 failed (H2 in all 7 pools; energy misses at 1.50 and 2.50 Å), R3a failed offline, R3b
reproduced R0 offline (overlap ≥ 0.9964 except one Fe2S2 near-tie), and Fe2S2 energies could not tell orders apart (57 of 63 runs
ended on the same 2,732 determinants).

## 7. Error against wall time, and how the orders scale

**Error against wall time** (figures, Appendix B). Wall time of one result = the order's UCSF warm-up + sampling + post-processing
for that budget. Only the warm-up's pair-ordering step depends on the order; the rest moves with machine load. At the largest
budget R0 takes ×7-13 the other orders' time at N2 (10e,10o), ×4-5 at Fe2S2 (10e,10o), ×5-12 at N2 (10e,14o).

**Scaling.** K = Σ_s C(n, s) labels (s ≡ N mod 2, within the electron limits): 512 at (10e,10o), 8,100 at N2 (10e,14o), 30,827 at
(22e,16o), 524,288 at (20e,20o); about 2^(n−1) at half filling with no seniority cap, polynomial with one.

| order | needs | time | global? |
|---|---|---|---|
| R0 | a (K+1) eigenproblem per pair | O(K³P̄) | yes |
| R0-exact-fast | the full spectrum of PHP (dense) | O(K³ + K²P̄), memory O(K²) | yes |
| R3b | the lowest eigenvector of PHP (sparse) | about O(K · poly(n)) | yes |
| R3b-ψ₀, diagonal gap, own CSF, Fermi, random | the label (and ψ₀, which the run has anyway) | poly(n) per label built | no |

Two exponentials remain that no order removes: building every label (K), and the UCSF itself, whose support is C(n−s, (N−s)/2) ·
C(s, s/2) determinants (seniority 0: 2,002 at N2 (10e,14o), 1.8e5 at (20e,20o)). Building UCSFs classically (today a dense `expm`
per pair) is already the larger part of the (10e,14o) warm-up (~800 s, 90 % of it the seniority-0 label). With a cheap order the
bottleneck is the state, not the order.

## 8. Building labels on demand, with UCSFs on hardware: which orders work?

If labels are proposed, admitted and only then built, and each UCSF is a circuit (P_s pair rotations), the order must come from
polynomial classical work on the label alone. R0, R0-exact-fast and R3b need every label of the pool, so they do not qualify. Of
the local orders:
- **Diagonal gap:** the best tested; never worse than R0 on Fe2S2 or at N2 (10e,14o) 1.10-1.50 Å, but worse at stretched N2
  (above). It ranks pairs by diagonal energy alone; near-degenerate π → π* pair moves matter through their coupling.
- **Fermi distance:** needs an energy-ordered frame (not Fe2S2, not rotated frames) and fails stretched. **Random:** a lottery.
  **R3b-ψ₀:** worse everywhere it differs.
- **New (2026-11-16): two-state lowering against the label's own CSF**, the gap plus the coupling ⟨Φ_b|H|Φ_b^{ia}⟩, which equals
  ±(ia|ia) for a closed pair moved i → a (checked against the full Hamiltonian for every pair of a test pool). Cost: one integral
  per pair on top of the gap.

Results at π/5 (one-sided against R0 at (10e,10o), against R0-exact-fast at (10e,14o), where no R0 exists at π/5):

| system | diagonal gap | own-CSF order |
|---|---|---|
| N2 (10e,10o), 5 replicates | 2/12 cells worse; 2.50 Å 1e6-1e7 worse in 5/5 replicates (×1.02-1.24) | 5/12 cells worse, at most ×1.09, none worse in every replicate (R0 itself: 3/12, ×1.11); 2.50 Å 1e6-1e7 worse in 4/5 |
| Fe2S2 (10e,10o), 5 replicates | pass | pass |
| offline, smallest UCSF overlap with R0 (N2 1.10 / 1.50 / 2.50 Å; Fe2S2) | 0.952 / 0.816 / 0.614; 0.306 | 0.975 / 0.839 / 0.719; 0.306 |
| N2 (10e,14o), 3 replicates | 1.10 Å ×0.92-0.98; 1.50 Å ×1.01-1.05; 2.50 Å running | running |

So far the coupling helps a little on N2 and changes nothing on Fe2S2. The stretched N2 (10e,14o) cells decide it.

## 9. The CSF-span screen at N2 (10e,14o)

The screen keeps 1,492-1,753 of 8,100 labels; without it R0 would take days. With R0-exact-fast and no screen (π/4, 3
replicates), unscreened / screened error medians are 0.907-1.023 (6 of 9 cells at or below 1), with 1-5 % more determinants and
17-26 admitted labels the screen drops. By the declared rule the screen can go. Caveat: the unscreened runs rebuilt angles for
admitted candidates only, a second change.

## 10. Decisions and open items

Decided (owner, 2026-11-16): R0-exact-fast becomes the default order, in a later session (bug ledger O-32 lists what to handle, the
cache key first); the π/5 cap for every further test; the one-sided rule.

Open:
1. N2 (10e,14o) π/5 results for the diagonal gap and the own-CSF order (running).
2. Whether the screen goes at N2 (10e,14o), and with which angle donors (§9).
3. If on-demand building with |c|² draws is the target: pick a local order (§8), then build UCSFs on admission and replace the dense
   seniority-0 assembly.
4. The pCCD order (§4), if the stretched cells still fail.
5. The cap itself (O-36): π/5 is used for tests; whether it becomes the default is open.
6. An inventory row for these studies (`2026-10-21_experiment_inventory.md`).

## Appendix A. Names and notation

- **Label / sector:** a set of singly occupied orbitals; one CSF Φ_b and one UCSF per label. **Pool:** every label the run may
  use (K of them); at N2 (10e,14o) optionally cut by the CSF-span screen (1e-12).
- **n, N:** orbitals and electrons in the window; s: a label's seniority; p_s = (N − s)/2 pairs; P_s = p_s(n − s − p_s) pair moves
  (P̄ its average); d_s = C(s, s/2) determinants per CSF.
- **Caps:** every EN-CSF angle is capped at π/4 or π/5 in magnitude (`--en_csf_angle_cap_magnitude`).
- **R0** = `global_energy_lowering` (today's default); **R0-exact-fast** = `global_energy_lowering_from_secular_equation`; **R3b**
  = `two_state_lowering_vs_pool_ground_state`; **R3b-ψ₀** = `two_state_lowering_vs_angle_reference`; **diagonal gap** =
  `diagonal_energy_gap`; **own-CSF order** = `two_state_lowering_vs_own_csf`; **Fermi** = `fermi_level_distance`; **random** =
  `uniform_random` (with `--ucsf_pair_excitation_order_seed`); R1 = `pair_pool_amplitude`, R2 = `sector_angle_magnitude` (branch
  `candidate-proposals` only).

## Appendix B. Where everything is

**Branches** (not pushed): `candidate-proposals` (worktree `../seniority-sqd-candidate-proposals`; round 1, commits `df21872f`,
`52455181`, `64c7c5ad`), `cheap-pair-excitation-orders` (worktree `../seniority-sqd-cheap-pair-excitation-orders`; rounds 2-3, from
`01c68f49`; `c23b6ab1` the own-CSF order).

**Superseded pages (in git):** round 1 report `docs/unsolved/2026-10-26_ucsf_pair_order_rules_for_on_demand_sectors.md` on branch
`candidate-proposals` (replace with a pointer to this page when that branch merges); the 2026-11-15 report, full text at
`git show c23b6ab1:docs/unsolved/2026-11-15_cheap_pair_excitation_orders.md` (per-cell tables, offline tables, the 14o random null).

**Plans:** `docs/handoff_2026-11-15_cheap_pair_excitation_orders.md` (round 2); the pair-order sections of
`docs/handoff_2026-10-26_proposals_bottleneck_lucj_krylov.md` (§4) and `docs/handoff_2026-10-26_adaptive_sector_generation_22e16o.md`
(§4, §6). Pre-registration (rounds 2-3, with amendments §8-§9): data folder `DECLARED_DESIGN.md`. Bug ledger: O-32 (R0's cost and
the default-switch TODO), O-36 (π/4 cancellations), R-1 (the order was random before `970c2eaa`).

**Code:** `ucsf_pair_excitation_orders.py` (every order but R0), `select_ia_pairs_parallel.py` (R0), `main.py
--ucsf_pair_excitation_order` / `--ucsf_pair_excitation_order_seed`, cache key in `csf_ucsf_cache.py`; tests
`test_suite/test_ucsf_pair_excitation_order.py`, `test_suite/test_ucsf_pair_order.py`.

**Scripts** (`experiments/`): `run_cheap_pair_excitation_orders.py` (warm-ups and runs, resumable),
`compare_cheap_pair_excitation_orders_offline.py`, `compare_two_state_lowering_vs_angle_reference_on_exported_rounds.py`,
`analyze_cheap_pair_excitation_orders_end_to_end.py`, `tabulate_cheap_pair_excitation_orders_{all_orders,14o_against_screened_r0,10o_r3b_against_r0,fifth_pi_one_sided}.py`,
`plot_cheap_pair_excitation_orders_error_against_wall_time.py`.

**Data** (main folder `experiments/`): round 1 `ucsf_pair_order_rules_2026-10-26/` (`analysis/RESULTS.md`, `table_*.md`, cost
table); rounds 2-3 `cheap_pair_excitation_orders_2026-11-15/`: `offline/`, `offline_two_state_lowering_vs_angle_reference/`,
`offline_two_state_lowering_vs_own_csf_2026-11-16/`, `end_to_end/`, `end_to_end_analysis/` (CSVs; `table_all_orders.md`,
`table_14o.md`, `table_10o_r3b_vs_r0.md`, `table_fifth_pi_one_sided.md`; `figures/*_error_against_wall_time_by_pair_order.{png,pdf}`),
`logs/` (`jobs.jsonl`, runner logs, `warmups/`, `r0_warmup_timing_2026-11-16/`), `ucsf_cache_*` (APFS clones of the stored caches).
R0's (10e,14o) build logs: `n2_no_seniority_cap_reruns_2026-10-31/logs/warmup_*.log`, tied to the cache keys by its `chain.log`.

## Appendix C. Provenance and caveats

- Settings of rounds 2-3: the headline arm (psi_0-referenced EN-CSF angles, donors from the round's candidates, D_res > 1e-6
  admission, exact PT without amplitude access, spin targeting, per-state seeding, enrichment, rotation in post-processing), R = 3.
  Round 1: older angle conventions, D_res > 1e-4, one replicate in most cells.
- Seeds: replicates 1-3 reuse the stored records' seeds; 4-5 come from sqdlab's `seed_for(salt, system, replicate)`, checked
  against every stored seed. R0 reruns reproduce the stored records bit for bit (102 cells).
- R0's warm-up times: (10e,10o) re-timed 2026-11-16 into an empty scratch cache (N2 caches equal the stored ones bit for bit,
  Fe2S2 to the last bit); (10e,14o) from the 2026-10-31 builds, three geometries at once under memory pressure. Earlier pages quoted
  smaller numbers measured on smaller pools (313-319 s at 466 labels; 6,599-9,442 s at seniority ≤ 8).
- Wall times were measured on a shared, often loaded laptop: upper bounds.
- N2 (10e,14o) π/5 (2026-11-16): one job at a time overnight (memory), then 2 and 3 at once after two runner restarts; jobs adopted
  across a restart have no line in `jobs.jsonl` (their logs and outputs are complete).
