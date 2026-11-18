# Building sectors on demand: can a sector-local pair order replace the pool-wide one? (plan, 2026-10-26)

**Superseded on 2026-11-16** by `docs/unsolved/2026-11-16_order_of_pair_excitations_in_ucsfs.md`, which carries this round's
results with the two later rounds. The branch `candidate-proposals` was deleted on 2026-11-17 at the owner's request (head
`64c7c5ad`); its code is kept as patch files in the main folder, `experiments/candidate_proposals/code_of_the_deleted_branch/`
(not in git). The run data of this page is in `experiments/ucsf_pair_order_rules_2026-10-26/` (main folder, not in git). The
text below is the page as written.

**Status:** plan, declared 2026-10-26 01:40 before any run. Results will be added below this plan, and the plan will not be
edited. Branch `candidate-proposals`, worktree `/Users/rodrigo/Desktop/my_repos/seniority-sqd-candidate-proposals` (3 commits
ahead of main, 41 behind). Run data: main folder `experiments/ucsf_pair_order_rules_2026-10-26/`, symlinked into this worktree.

## 1. Why

The owner wants sectors built only when they are needed: propose a label, score it, admit it, and only then build its CSF and
UCSF. Today every UCSF of the pool is built in the warm-up. The candidate-sector proposals on this branch only filter the
prebuilt pool (`utils_sample_reallocation_optimized.py:577-582`).

What ties a UCSF to the whole pool is the order of its pair excitations (`select_ia_pairs_parallel.py`):
- **Step 1, once:** the Hamiltonian over every pool CSF, `Hmat_CSF`, and its lowest root E0_CSF.
- **Step 3, per CSF and per candidate pair i→a:**
  1. build the pair-excited CSFs;
  2. couple each of them to every pool CSF with Python `Helm_between_CSFs` calls;
  3. take the lowest root of the enlarged matrix, E0_extra;
  4. rank the pairs by E0_extra − E0_CSF, largest lowering first (`order_by_improvement`).

`Ethrsh = 0` keeps every pair, so this calculation only sets the order in which the pair rotations are applied. It is nearly all
of the warm-up time: 6,600-9,440 s per N2 (10e,14o) geometry (bug ledger O-32), and infeasible at Fe2S2 (22e,16o).

**If a rule that needs only the sector itself gives the same results, the pool-wide step can go and sectors can be built on
demand.** Admission by D_res already needs only the label's determinants and psi_0 (`support_residual_norm` never reads the UCSF).

## 2. Hypotheses

- **H1.** A UCSF's determinant support does not depend on the pair order. Every pair is kept, but rotations applied in sequence
  might reach different configurations when pairs share an orbital.
- **H2.** UCSFs built with a sector-local order overlap today's: |⟨U_rule|U_R0⟩|² ≥ 0.99 for every label, median ≥ 0.999.
- **H3.** End to end, under every proposal policy, a local order changes the final energy by less than replicate noise. The
  admitted label sets stay nearly the same.

## 3. Pair-order rules

| rule | name (knob value) | order | needs |
|---|---|---|---|
| R0 | `global_energy_lowering` | today's: energy lowering in the space of all pool CSFs plus the pair's excited CSFs | every pool CSF and `Hmat_CSF` (reference; existing caches) |
| R1 | `pair_pool_amplitude` | the pair pool's own order: `prepare_grouped_ia_pair_amplitudes` sorts by increasing \|amplitude\|; used reversed, largest first | nothing beyond the pool; identical for every sector |
| R2 | `sector_angle_magnitude` | the sector's own EN-CSF angles, largest \|θ\| first | that sector's pair-excited CSFs and angles only |
| R3 | `two_state_lowering_vs_reference` (conditional) | the two-state lowering of each pair's excited CSFs against the angle reference state | sector-local; built only if R1 and R2 fail H2 or H3 |

Under R1 and R2 the Step 1 Hamiltonian and the per-pair energy loop are skipped. The pair-excited CSFs, generators and angles are
still built, since the UCSF needs them. Knob: `--ucsf_pair_excitation_order`, default `global_energy_lowering`, which must stay
bit-identical to today. The rule enters the UCSF cache key whenever it is not the default, so existing caches stay valid and no
rule can load another's states.

## 4. Proposal policies

This branch's generators (report `docs/unsolved/2026-10-15_candidate_proposals_offline.md`):
- **current envelope** `existing_envelope_connected_to_psi0`: the owner's current method;
- **Pauli-word term masks** `hamiltonian_term_masks`, catalog tolerance 1e-10;
- **heat-bath (HCI-type)** `heat_bath_screened`, ε = 1e-4 Ha;
- **all determinant-connected** `all_determinant_connected`;
- **bounded term masks** `bounded_hamiltonian_term_masks`, B = 300 unique labels, T = 3,000 attempts, (η_s, η_f) = (0.1, 0.1),
  proposal seed = run seed.

All five run at 10 orbitals (cheap). The three the owner named (current envelope, Pauli-word, heat-bath) also run at 14 orbitals.

## 5. Settings

These are identical to this branch's 2026-10-16 end-to-end runs (`experiments/run_candidate_proposals_end_to_end.py`):
- R = 3; admission D_res > 1e-4 Ha²; allocation by exact PT without amplitude access;
- `--enforce_spin_symmetry`, with enrichment between rounds and before the final solve;
- EN-CSF angles from the fixed reference (`theta_ref_seniority` 0 for N2);
- replicate-1 seeds, budgets 1e5, 1e6 and 1e7 shots, no orbital rotation.

**Cells:**
- N2 (10e,10o), window 0-9, at 1.10 / 1.50 / 2.50 Å;
- N2 (10e,14o), window 0-13 with CSF-span screen 1e-12, at the same three geometries;
- Fe2S2 (10e,10o), CASSCF frame (`hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805`), seed sectors {10},
  `theta_ref_seniority` 10, with the replicate-1 seed of `studies/fe2s2_10o_sector_admission.toml` (seed salt `fe2s2`). Otherwise
  the same settings.

The R0 rows for N2 exist (`experiments/candidate_proposals/end_to_end/runs.jsonl`). One of them is rerun first and must
reproduce bit for bit; Fe2S2 R0 is run new.

**Caveat:** this branch predates main's π/4 cap on every EN-CSF angle and its psi_0-referenced angles, so its angles can be
larger. Larger angles make the pair order matter more, so this is a worst case for H2/H3. A port to main must recheck.

## 6. Measurements

**Offline**, per pool (N2 10o ×3, N2 14o ×3, Fe2S2 10o):
- for every label: whether the R1/R2 support equals R0's (Jaccard), the overlap |⟨U_rule|U_R0⟩|², and the total-variation
  distance between the |U|² distributions;
- warm-up wall time and peak memory for each rule's cache build. At 14o, R0's time comes from the O-32 records; R0 is not rebuilt.

**End to end**, paired by seed, per (cell, policy, budget, rule):
- final error vs FCI (mHa), ΔE against R0, ⟨S²⟩;
- Jaccard of the admitted label set against R0, and dimension;
- wall times.

**On-demand projection:** labels admitted per run (the UCSFs an on-demand build would construct) against the pool size, per
policy, and the per-label build time under R1/R2.

## 7. Decision rule

Adopt the cheaper of R1/R2 for on-demand building if all of these hold for it:
- every overlap ≥ 0.99 with median ≥ 0.999;
- in every cell, policy and budget, |ΔE| ≤ max(5 % of R0's error, 0.05 mHa);
- the admitted-label Jaccard ≥ 0.9.

These are single-replicate tolerances. The documented replicate spread of these runs is 1-15 %. If a rule misses only on
energy, the failing cells get two more replicates before it is judged. If both R1 and R2 fail, build and test R3 the same way.
Implementing on-demand building itself is the next step, with its own plan; it is not part of this test.

## 8. Budget and safety

- **N2 10o and Fe2S2 10o:** 5 policies × 2-3 rules × 3 budgets × 4 cells, at seconds to minutes per run.
- **N2 14o:** 3 policies × 2 new rules × 3 geometries × 3 budgets = 54 runs, ~5 min median and up to ~15 min at 2.50 Å 1e7.
  At most 3 run at once (peak 3.8 GB each).
- **14o R1/R2 caches:** measured as part of the test, expected to be minutes because the energy loop is skipped.
- Under `caffeinate`, with the memory footprint logged.
- Main checkout files and other worktrees are not touched. Code and this report are committed on `candidate-proposals` (not
  pushed). The two uncommitted runner/figure scripts here are left as they are, and new scripts get new names.

---

## Results (added 2026-10-26 05:00-06:00; the plan above is unchanged)

Data and scripts: main folder `experiments/ucsf_pair_order_rules_2026-10-26/`.
- `comparison/`: offline UCSF comparison.
- `identity_check/`: the new path with R0's own order reproduces every R0 UCSF bit for bit.
- `posthoc_angle_cap/`, `posthoc_r3/`: post-hoc, labelled as such.
- `end_to_end/`: runs.
- `analysis/`: tables and `RESULTS.md`.

In total, 333 end-to-end runs, all exit 0, with ⟨S²⟩ = 0 in every run. This test's R0 reproduces the 2026-10-16 runs bit for bit in all 33 shared conditions. Code commits: `df21872f`, `c70d3ecc`.

### Verdict

- **R1 (pool amplitude order) and R2 (sector angle order) fail the declared rule. Neither is adopted.**
  - H2 fails offline in all 7 pools.
  - H3 misses the energy tolerance in N2 10o 1.50 and 2.50 Å and N2 14o 1.50 and 2.50 Å, including replicates 2-3 at 10o.
  - The admitted labels never fail (Jaccard ≥ 0.932 in all 222 conditions).
- **The declared R3 (R3a, two-state lowering against the angle reference psi_ref) fails offline.**
- **Post-hoc R3b reproduces today's order.** It ranks each pair by the two-state lowering of its pair-excited CSF against the pool's CSF-space ground state psi_GS_CSF, the vector R0's Step 1 computes.
  - It gives the same order in 99.6-100 % of CSFs.
  - Its UCSF overlaps with today's are ≥ 0.9964 everywhere except one Fe2S2 label (0.82). There, R0's own order is decided by a 4e-11 Ha near-tie of two large angles on a shared orbital.
  - It needs 2-3 s per 10o pool and 117 s at 14o 2.50 Å, against today's 313-604 s and 6,600-9,440 s.
  - It has not been run end to end.
- **The proposal policy does not change results** under any order rule: bit-identical energies and admissions in 6 of 7 cells. At N2 10o 1.50 Å, bounded term masks miss one label (+0.02-0.03 mHa; also in the 2026-10-16 runs).

### Offline: UCSF overlap with R0 (min / labels below 0.99)

| pool | R1 | R2 | R3a (declared R3) | R3b (post-hoc) |
|---|---|---|---|---|
| N2 10o 1.10 | 0.949 / 1 | 0.949 / 1 | 0.995 / 0 | 1.000 / 0 |
| N2 10o 1.50 | 0.030 / 81 | 0.038 / 90 | 0.063 / 25 | 1.000 / 0 |
| N2 10o 2.50 | 0.42 / 118 | 0.51 / 118 | 0.563 / 52 | 1.000 / 0 |
| N2 14o 2.50 | 0.25 / 198 | 0.30 / 291 | 0.443 / 208 | 0.9964 / 0 |
| Fe2S2 10o | 8e-10 / 379 | 3e-6 / 353 | 0.000 / 187 | 0.824 / 1 |

- The N2 14o 1.10 and 1.50 Å pools: R1 and R2 min 0.51-0.89 with 15-31 labels below 0.99. R3a and R3b were not run there.
- Medians are ≈ 1 for N2 under every rule; for Fe2S2 they are 0.56-0.67 for R1 and R2.
- The determinant lists are identical under every order. Only the amplitudes change.
- **Main's π/4 cap does not remove the effect** (post-hoc, `posthoc_angle_cap/`). It lifts the worst overlaps (N2 10o 1.50 Å: 0.03 → 0.59) but leaves the number of labels below 0.99 unchanged. The cap alone also changes R0's own UCSFs: 151 labels below 0.99 at N2 10o 1.50 Å and 295 at Fe2S2.

### End to end: conditions passing the §7 rule

Each cell gives replicate 1 (policies × budgets) · replicates 2-3 (baseline policy × budgets).

| cell | R1 | R2 |
|---|---|---|
| N2 10o 1.10 Å | 10/15 · 6/6 | 15/15 · 6/6 |
| N2 10o 1.50 Å | 5/15 · 6/6 | 5/15 · 4/6 |
| N2 10o 2.50 Å | 10/15 · 3/6 | 5/15 · 3/6 |
| Fe2S2 10o | 15/15 · 6/6 | 15/15 · 6/6 |
| N2 14o 1.10 / 1.50 / 2.50 Å | 9/9 · 6/9 · 3/9 | 9/9 · 6/9 · 6/9 |

- **Most misses are at the size of seed noise, with mixed signs.** R0's own seed spread exceeds the 5 % tolerance: N2 10o 1.50 Å at 1e5 gives 3.84 / 4.67 / 4.37 mHa across seeds.
- **The direction depends on the rule** (N2 10o 2.50 Å, replicates 1-3): R2 is below R0's error in 8 of 9 replicate cells, R1 in 3 of 9.
- **Fe2S2 cannot tell the orders apart.** In 57 of 63 runs the final subspace is the complete determinant list of the 19 admitted labels (2,732 determinants), whatever the order. Its large offline differences therefore never reach the energy.
- **The outlier is systematic, not noise.** R1 at N2 10o 2.50 Å, 1e5, replicate 3 has 9.66 vs 2.12 mHa.
  - It misses one closed-shell determinant: orbitals 0-1-2-3-6 doubly occupied, FCI weight 0.024.
  - R1's pair order cuts that determinant's probability in the seniority-0 UCSF from 0.054 (R0) to 3.5e-5.
  - Adding that determinant alone gives 2.14 mHa.
  - The worst N2 14o 2.50 Å miss (R1, 1e5: 24.3 vs 17.7 mHa) is the same determinant.
- **Interpretation:** a sector-local order can move weight off a heavy configuration. That is a risk at low budgets, not seed noise.

### On demand: what would be built, and costs

**Labels admitted across all runs** (an on-demand build constructs only these UCSFs; scoring needs only each label's determinant list):

| pool | admitted / pool |
|---|---|
| N2 10o 1.10 Å | 35 / 466 |
| N2 10o 1.50 Å | 60 / 466 |
| N2 10o 2.50 Å | 269 / 466 (256 of them seed sectors {0, 2, 4}) |
| Fe2S2 10o | 19 / 512 |
| N2 14o 1.10 / 1.50 / 2.50 Å | 136 / 1,432; 227 / 1,544; 511 / 1,620 |

These counts are at this branch's D_res > 1e-4. Main's headline threshold, 1e-6, admits 57-71 % of the 14o pool by R = 3.

**Cache build time:**

| pool | R0 (today) | R1 / R2 | R3b ordering (post-hoc) |
|---|---|---|---|
| N2 10o | 313-319 s (1 worker) | ~14 s | 2-3 s |
| Fe2S2 10o | 604 s | 46-48 s | 2-3 s |
| N2 14o | 6,599 / 7,681 / 9,442 s (6 workers) | 899-953 s (1 worker, 3.8-4.8 GB) | 117 s (2.50 Å) |

- **UCSF assembly** does not depend on the rule: ~5 s per 10o pool, 759-859 s per 14o pool.
- **About 90 % of that 14o assembly is one seniority-0 sector** (2,002-state pair space, 45 pairs, a dense `expm` and `det` per pair, done twice). It is always admitted, since it is a seed.

### What this means for building sectors on demand

1. **Sector-local information is not enough to reproduce today's UCSFs.** R1, R2 and R3a all fail. Today's order is a real part of the UCSF definition: it decides where a sector's weight goes when angles on a shared orbital are large.
2. **One global vector is enough.** The pool's CSF-space ground state psi_GS_CSF (all CSFs, which are cheap, plus one CSF-space solve) reproduces today's order (R3b). With it fixed, everything per sector can run only when the sector is admitted: the pair couplings to psi_GS_CSF, the angles and the UCSF assembly. That is the owner's point that the cost is in the UCSFs, not the CSFs.
3. **psi_GS_CSF must be computed without the Python matrix-element loop:** a sparse CSF-space solve through PyCI, or a determinant-space sigma. Today's Step 1 builds it with nCSF²/2 Python calls.

### Proposed next steps (not started; for the owner)

1. **Implement R3b** as `--ucsf_pair_excitation_order two_state_lowering_vs_pool_ground_state` with PyCI couplings. Confirm end to end against R0 at 10o and 14o. Expected: identical admissions, and energies equal to R0's except where near-tied labels change.
2. **Build UCSFs on admission:** score D_res on label determinant lists, build only admitted labels, and keep this branch's proposers.
3. **Replace the dense seniority-0 assembly** with a sparse `expm_multiply`.
4. **Port to main** (41 commits ahead, π/4 cap, psi_0-referenced angles) and recheck R3b's order agreement under main's angle convention. The cap changes R0's own UCSFs, so main's caches are not this branch's.

### Limits

- This branch predates main's angle conventions.
- Only the 10o baseline has three replicates; every other condition has one.
- Admission D_res > 1e-4 here, not main's 1e-6.
- R3a and R3b were tested offline only, and R3b at 14o only at 2.50 Å.
- One PySCF FCI value differs from sqdlab's reference by 0.39 µHa (N2 10o 2.50 Å). The reference was used for every error.

---

## Review 2026-11-13: does on-demand sector building fix the classical pre-processing bottleneck?

Re-examined against main `ee3f0f52`, the flat-draw studies (2026-11-04 to 11-12; inventory rows 47-51) and the 2026-10-25 cost
anatomy (`experiments/cost_anatomy_2026-10-25/`). Nothing was rerun. One read-only check was added (below).

### Today's UCSF preparation (main; unchanged since 10-26; O-32 still open)

**Warm-up, once per pool, cached:**
1. One CSF per label (cheap).
2. CSF-span screen (14o only; 27-268 s).
3. psi_ref for fixed-reference angles.
4. **Pair selection and order** (`select_ia_pairs_parallel.py`): the CSF Hamiltonian over the whole pool, then per (CSF, pair) a
   coupling of the pair-excited CSFs to every pool CSF and a dense solve (O-32). Cost: 313-604 s at 10o on one core; 6,600-9,440 s
   per N2 14o geometry with 6 workers.
5. EN-CSF angles and UCSF assembly: 5 s at 10o; 759-859 s at 14o, about 90 % of it one seniority-0 sector (dense `expm`).

**Per run:** with psi_0-referenced angles, the candidates' angles and UCSFs are rebuilt every round (165-260 s per 14o run). Then
come sampling, exact-PT allocation, solves and the rotation.

At 10o/14o the warm-up is paid once per pool and cached, so per-run time is dominated by the exact-PT loop and the rotation
(2026-10-25 cost anatomy). The warm-up is the blocker only for new or larger pools: at Fe2S2 (22e,16o), pair selection alone is
estimated at ~1,700 core-days.

### What the proposal changes

- **Candidate proposals** (this branch): only which labels get scored. They change nothing in the warm-up.
- **Sector-local pair orders (R1, R2, R3a):** they remove step 4, but give different UCSFs. They were rejected (above).
- **R3b (post-hoc, offline only):** order each sector's pairs by its coupling to the pool's CSF ground state. It reproduces today's
  order in 99.6-100 % of CSFs and cuts step 4 to 2-3 s (10o) and 117 s (14o 2.50 Å). Step 5 is unchanged.
- **Building on admission:** saves steps 4-5 only for sectors never admitted. At main's D_res > 1e-6 that is 29-43 % of the 14o
  pool by R = 3, and never the seniority-0 seed that dominates step 5.

### What the flat-draw work adds

In the headline arm, no step reads a UCSF amplitude except the |c|² draws:
- admission by D_res uses only each state's determinant list (`support_residual_norm`);
- exact PT without amplitude access weights every unseen determinant by 1 (`utils_sample_reallocation_optimized.py:1260`);
- a psi_0 rebuild keeps the same support in the same order (`:258`).

With `--flat_sampling_within_each_state` (1/n per listed determinant, `:633-634`), nothing reads one at all. **Check
(2026-11-13, read-only):** in all 13 headline UCSF cache entries (Fe2S2 10o; N2 10o at seniority ≤ 6 and ≤ 10; N2 14o with the
CSF-span screen, three geometries), every UCSF lists exactly one open-shell label's complete M_S = 0 determinant set,
C(s, s/2) · C(n−s, (N−s)/2) determinants. Script:
`experiments/ucsf_pair_order_rules_2026-10-26/review_2026-11-13/listed_vs_label.py` (main folder).

So for flat draws:
- a sector is defined by its label alone;
- steps 3-5 and the per-round psi_0 rebuild produce nothing the run uses;
- building a sector on demand means enumerating its determinants, at no cost.

Measured flat-draw results (rows 47-51): flat draws beat |c|² per shot everywhere HF is drawn (10o headline 1e7: 0.0016-0.0046 vs
0.047-0.295 mHa). At matched determinant counts |c|² wins on N2 (flat/|c|² error 1.4-3.3 at 10o, 4.2-7.6 at 14o) and flat wins on
Fe2S2 (0.57-0.77). Flat draws need about 10 times bigger bags at 14o.

### Verdict

- **|c|² sampling (the quantum-circuit method):** the bottleneck is step 4. R3b removes it while keeping today's UCSFs; then
  replace the dense seniority-0 assembly. Building on demand adds a second-order saving. Not implemented in `main.py` yet; the end
  to end confirmation is pending.
- **Flat draws (a classical control today):** there is no pre-processing bottleneck. Sectors can be proposed and built on demand
  for free; what remains is scoring, solves and the rotation on about 10 times bigger bags.
- **The choice between the two is the owner's** (method versus control). It decides whether R3b is worth implementing.
