# UCJ, LUCJ and SKQD as SQD samplers at 10 orbitals, and where QSENSE stands (2026-10-25)

Branch `lucj-and-krylov-sample-quality` (from main `39be7b9e`; commits `d7decc27`, `c337fd93`, `2cf708ef`, `abafc3b5`), merged
into `main` on 2026-11-17 (`974ed2fe`) and deleted. Owner's question: is UCJ (a superset of LUCJ) the better sampler, how does sample-based Krylov (SKQD) do, and how does
our method compare. Data, design and every analysis live in the main folder (untracked):
`experiments/lucj_krylov_sample_quality_2026-10-25/` — `DECLARED_DESIGN.md` (arms declared before any run; amendments and
post-verification corrections dated in it), `runs_{lucj,skqd,uniform}.jsonl` (1,030 runs, all exit 0), `reference/`,
`analysis/` (tables, figures, `RESULTS.md`), `diagnostics/` (state properties), `verification/` (independent checks),
`spin_resolved/` (post-hoc spin analysis).

**Terms.** *Error* = E − E_FCI (mHa), E_FCI the lowest M_S = 0 root, a singlet in all five Hamiltonians. *Dimension* = number of
determinants diagonalized. *Split spins on* = the subspace is the product of the unique sampled α and β strings (the original SQD
recipe; our baselines use it). *Equal dimension* = nearest measured point, no interpolation. *QSENSE* = our method's declared
headline arm (sector admission D_res > 1e-6, psi_0-referenced EN-CSF angles, exact PT allocation, R = 3, singlet-targeted, split
spins off), taken from the end-to-end studies, not rerun; its errors are quoted **before** the final orbital rotation so that they
compare with the unrotated baselines (the rotation lowers them by a further 0.01-0.36 mHa).

## 1. Answers

1. **UCJ is the better sampler than LUCJ here, but not because it is a superset.** With the same CCSD amplitudes and depth, UCJ has
   the lower median error in 44 of 48 (system, budget, depth) cells and in 224 of 240 seed-paired replicates (LUCJ/UCJ error
   ratio mostly 1.0-3.4). The inclusion LUCJ ⊂ UCJ only bounds the *optimized* ansatz; these parameters come from CCSD and are
   not optimized, and the UCJ state is not variationally better (at N2 2.50 Å and Fe2S2 it has the worst variational energy of the
   truncated arms). It wins because it keeps more of t2 (rebuilt-t2 error 0.25-0.69 vs 0.80-0.90 for LUCJ), which spreads the
   distribution; the split-spin product then holds more FCI weight. Across the seven UCJ-family arms the SQD error follows that
   captured weight (Spearman −0.94 to −1.0) and the participation ratio, not the variational energy or the fidelity (no significant
   correlation except fidelity in Fe2S2).
2. **The published hardware recipe (heavy-hex LUCJ, one layer, CCSD, no optimization) is the weakest UCJ-family baseline** in
   most cells (N2 1.50 Å: 62.6 vs 18.4 mHa for one-layer UCJ at 1e5 shots). Our UCJ (three layers) curve is therefore the
   stronger, more conservative baseline. At equal dimension LUCJ is still worse at N2 1.10 and 1.50 Å, about equal at 2.50 Å, and
   undecided in Fe2S2.
3. **SKQD needs a good psi_0 and large subspaces.** From the RHF determinant on N2 it reaches 1-2 mHa at 1e4 shots (UCJ: 17-20),
   but in 13-43 times larger subspaces that approach the full 63,504-determinant space as shots grow. From the antiferromagnetic
   (Néel) determinant in the Fe2S2 CASSCF frame it is compact (3.3 mHa at 432 determinants, below HCI from the HF determinant at
   that size) but stays at 0.9-3.3 mHa up to 1e7 shots, and its low energies are not singlets: its subspaces hold no singlet within 96 mHa of FCI (§4). From a determinant without ground-state overlap
   it fails, as the Krylov theory says (Fe2S2 CASSCF-frame aufbau: overlap 8e-18, 0.67-4.1 Ha).
4. **QSENSE beats every circuit baseline at equal dimension, and UCJ/LUCJ also at equal shots** (§3), even though the
   baselines are not spin-targeted: on Fe2S2 none of their subspaces holds a low-energy singlet, so their numbers are lower bounds
   (§4). HCI remains better at equal
   dimension on N2; on Fe2S2 QSENSE beats HCI started from the HF determinant at ~13k determinants, while HCI started from the
   antiferromagnetic determinant reaches 0.28 mHa at 15k.
5. **Split-spin baselines at 10 orbitals are exhaustion-prone.** Uniform random determinants fill most of the product space with
   1,000 shots (60.5-61.3k of 63,504) and all of it with 1e4. Any flat enough sampler "reaches FCI" at large budgets, so equal-shot
   errors near the full space say little; read the equal-dimension comparisons.

## 2. UCJ and LUCJ (median of 5 seed-paired replicates, error in mHa)

| system | shots | UCJ L=1 | LUCJ heavy-hex L=1 (published) | UCJ L=3 | LUCJ heavy-hex L=3 | LUCJ square L=3 |
|---|---|---|---|---|---|---|
| N2 1.10 Å | 1e4 / 1e7 | 28.4 / 16.0 | 55.9 / 21.0 | 20.2 / 13.2 | 29.2 / 17.2 | 29.7 / 15.6 |
| N2 1.50 Å | 1e4 / 1e7 | 23.2 / 15.6 | 76.1 / 34.1 | 19.6 / 15.5 | 65.6 / 22.4 | 45.7 / 15.8 |
| N2 2.50 Å | 1e4 / 1e7 | 190.8 / 10.3 | 193.9 / 144.9 | 17.2 / 5.8 | 17.8 / 5.4 | 16.5 / 5.4 |
| Fe2S2, RHF frame (option A) | 1e4 / 1e7 | 244.1 / 168.2 | 252.2 / 208.9 | 226.8 / 142.0 | 244.2 / 183.3 | 242.3 / 176.8 |

All budgets, dimensions, paired ratios and per-replicate values: `analysis/table_lucj*.md`. No truncated arm reaches chemical
accuracy (best median 5.43 mHa); their subspaces stay at or below 22,940 determinants.

**Compressed refit** (ffsim `optimize=True`, default settings, no regularization): the Jastrow norms grow to 8-51 (truncated
arms 0.1-3), the states sit 0.9-2.5 Ha above FCI, and the distributions flatten (HF weight 0.002-0.39). The subspaces reach
8.5k-62k determinants at 1e4 shots and the full space from 1e5-1e6 on. They are not only flat: at similar dimension 17 of 22 points
beat a random subspace of at least that size (none lose), but every point with an HCI point of smaller dimension loses to HCI (N2
1.10 Å: 2.33 mHa at 8,460 determinants vs HCI 0.012 at 4,174). Not a useful baseline at this size.

## 3. Where QSENSE stands

Error (mHa) @ dimension at equal shots. QSENSE: N2 replicate 1 at 1e5-1e7 (1e4 not run), Fe2S2 median of 3 replicates (CASSCF
frame). Baselines: median of 5. UCJ and LUCJ exist for Fe2S2 only in the RHF frame (option A).

| system | shots | QSENSE (before rotation) | UCJ, L=3 | LUCJ, published recipe | best SKQD arm | HCI at ≤ QSENSE's dimension |
|---|---|---|---|---|---|---|
| N2 1.10 Å | 1e5 | 0.62 @ 3,389 | 15.3 @ 812 | 25.2 @ 120 | 0.19 @ 19,182 | 0.068 @ 2,215 |
| | 1e6 | 0.21 @ 5,674 | 13.6 @ 2,068 | 21.5 @ 240 | 0.02 @ 42,218 | 0.012 @ 4,174 |
| | 1e7 | 0.09 @ 7,400 | 13.2 @ 4,288 | 21.0 @ 320 | 0.00 @ 60,258 | 0.012 @ 4,174 |
| N2 1.50 Å | 1e5 | 1.63 @ 4,430 | 16.6 @ 1,804 | 62.6 @ 378 | 0.03 @ 46,225 | 0.120 @ 3,784 |
| | 1e6 | 0.68 @ 6,804 | 15.9 @ 3,248 | 55.4 @ 899 | 0.00 @ 62,750 | 0.120 @ 3,784 |
| | 1e7 | 0.46 @ 8,765 | 15.5 @ 5,475 | 34.1 @ 1,932 | full space | 0.018 @ 6,807 |
| N2 2.50 Å | 1e5 | 1.39 @ 4,384 | 9.8 @ 992 | 187.7 @ 272 | 0.17 @ 39,800 | 0.225 @ 2,836 |
| | 1e6 | 0.84 @ 6,014 | 5.8 @ 1,681 | 167.9 @ 484 | 0.00 @ 57,358 | 0.053 @ 4,550 |
| | 1e7 | 0.56 @ 7,569 | 5.8 @ 2,024 | 144.9 @ 812 | full space | 0.053 @ 4,550 |
| Fe2S2, CASSCF frame | 1e4 | 0.60 @ 10,136 | 226.8 @ 1,920 (RHF) | 252.2 @ 374 (RHF) | 2.23 @ 2,115 * | 1.555 @ 8,493 (HF start) |
| | 1e5 | 0.49 @ 12,136 | 189.5 @ 5,550 (RHF) | 246.9 @ 1,190 (RHF) | 1.78 @ 9,600 * | 1.014 @ 11,138 (HF start) |
| | 1e6 | 0.46 @ 12,936 | 174.5 @ 11,554 (RHF) | 232.6 @ 3,074 (RHF) | 1.20 @ 22,185 * | 0.969 @ 12,365 (HF start) |
| | 1e7 | 0.46 @ 13,094 | 142.0 @ 22,500 (RHF) | 208.9 @ 6,723 (RHF) | 0.91 @ 39,770 * | 0.969 @ 12,365 (HF start) |

\* SKQD from the Néel determinant, dt = 1.0 a.u.; these energies are not singlet energies (§4).
"Best SKQD arm" is the lowest median of the four SKQD arms per cell (chosen after the fact, in the baseline's favour).

- **vs UCJ / LUCJ:** QSENSE is 7-380 times lower than UCJ and 38-450 times lower than the published LUCJ recipe at every budget, and no UCJ/LUCJ subspace of any size up to 22.9k determinants
  gets below 5.4 mHa.
- **vs SKQD at equal shots:** SKQD is lower on N2, but only through 6-10 times larger subspaces that approach the full space.
  **At equal dimension QSENSE wins everywhere:** N2 1.10 Å 0.62 @ 3,389 vs SKQD 1.94 @ 3,363; 1.50 Å 0.46 @ 8,765 vs 1.75 @
  12,099; 2.50 Å 0.56 @ 7,569 vs 2.60 @ 14,632; Fe2S2 0.60 @ 10,136 vs 1.78 @ 9,600.
- **vs HCI:** HCI is better at equal dimension on N2 (1.10 Å: 0.012 @ 4,174 vs 0.21 @ 5,674). On Fe2S2 QSENSE (0.46 @ 13,094)
  beats HCI from the HF determinant (0.93 @ 13,473) and lies between the HCI-from-AF points (0.89 @ 8,206; 0.28 @ 15,023), as in
  the 2026-10-22 dense-grid study.
- **Not like for like** (each item favours one side): QSENSE is singlet-targeted and uses split spins off; the baselines take the
  lowest root with split spins on. QSENSE uses classical information the circuit baselines do not (EN-CSF angles, exact-PT
  allocation, admission scores), so its classical preprocessing is larger. N2 QSENSE is one replicate. Fe2S2 UCJ/LUCJ are in
  another frame.

Figure: `analysis/fig_error_vs_dimension.png` (copied to `figures_2026-10-25_lucj_skqd/`): error against dimension for every arm,
the uniform control, HCI and QSENSE.

## 4. Spin of the baseline energies

Every baseline arm reports the lowest of up to 8 roots of the product space without spin targeting. Fe2S2 has its triplet 0.98
mHa and quintet 3.0 mHa above the singlet, so a low error does not show a singlet: 83 of 85 Fe2S2 records with errors between 1e-4
and 6 mHa have ⟨S²⟩ > 0.5, including every CASSCF-frame SKQD record below 1.6 mHa (⟨S²⟩ 1.5-2.7). At N2 2.50 Å every record below
1.6 mHa is a singlet; 26 of 42 between 1.6 and 6 mHa are not. The arms remain comparable with each other (same convention).

**Post-hoc spin-resolved re-solve** (`spin_resolved/`; 260 records re-solved for 32 roots, every lowest energy reproduced to
5e-9 Ha, ⟨S²⟩ cross-checked by two codes):

- **Fe2S2: no baseline subspace holds a low-energy singlet.** In all 91 Fe2S2 records with errors below 20 mHa (every arm,
  both frames) no root with ⟨S²⟩ < 0.1 appears among the 32 lowest; they reach at least 96-100 mHa above FCI. 18 of the CASSCF
  SKQD subspaces cannot hold any vector with ⟨S²⟩ below 1 or 2. The lowest roots have ⟨S²⟩ 1.5-6. An S² penalty on the SKQD
  subspaces from the Néel determinant costs 250-700 mHa to push ⟨S²⟩ below about 1 (penalty 1.0 Ha: 253-686 mHa above FCI).
  **The Fe2S2 baseline numbers in this report (including SKQD's 0.9-3.3 mHa) are spin-contaminated lower bounds, not singlet
  ground-state estimates; no singlet-targeted baseline value exists in these subspaces.**
- **N2 2.50 Å: the UCJ/LUCJ lowest roots are mostly high-spin** (⟨S²⟩ 2.5-4 in 61 records); the singlet-like roots of the same
  subspaces lie 190-200 mHa above FCI (excited singlets), e.g. UCJ L=3 5.8 mHa any-spin vs 190 mHa singlet-like at 1e6-1e7.
  N2 SKQD from the RHF determinant: most records from 1e5 shots on are singlets as recorded; at 1e4 no singlet-like root.
- **N2 1.10 and 1.50 Å were not re-solved.** Their lowest triplets lie 298 and 89 mHa above the singlet, so the truncated-arm roots
  (replicate errors at most 71 and 82 mHa) cannot be pure triplets; they are reported as recorded.
- Only 3 of 260 product spaces have identical α and β string sets, so the sampled spaces are not closed under spin flip. A
  like-for-like singlet baseline would need spin completion of the sampled determinants (as QSENSE's solver requires), which
  changes the subspace size; not done.

**Consequence for §3:** QSENSE's Fe2S2 errors (0.60-0.46 mHa, exact singlets) are compared with baseline values that are lower
bounds on any singlet energy in those subspaces, so the comparison as tabulated is conservative for QSENSE.

## 5. Found along the way

- **Stored N2 2.50 Å UCJ rows are biased high by up to 0.21 mHa.** They predate bug ledger R-52 (one Davidson root): in 9 of 40
  cells the stored value is the second root of the product space, in 11 the lowest root under-converged by 1e-8-1.1e-7 Ha.
  R-52's note that a converged one-root solve gives the same lowest root is false for these rows. Small against their 5-190 mHa
  errors, but the reported UCJ curve at 2.50 Å should be rerun (cheap). This study pairs against reruns at HEAD.
- **Fe2S2 option A was described as "Robledo-Moreno: RHF-CCSD LUCJ"** in `studies/fe2s2_10o_end_to_end.toml` and the UCJ report §9,
  but it runs full UCJ at L = 3. Fixed 2026-10-25 in the main checkout (uncommitted): both now say RHF-CCSD UCJ and note that
  Robledo-Moreno et al. used LUCJ. The LUCJ recipe now exists (`--ucj_interaction_pairs_connectivity heavy_hex`, L = 1).
- **LUCJ pairs index each layer's rotated modes** (ffsim orders them by the factorization's eigenvalues, in ± pairs), not the
  FCIDUMP orbitals; for N2 the middle mode carries J ≈ 0, so heavy-hex keeps effectively two α-β pairs.
- **ffsim's compressed fit** fits one matrix on the union of the α-α and α-β pairs and then masks each channel, so the operator
  used is not the one fitted (its α-β channel alone reproduces t2 only to 0.78-2.23).

## 6. Limits

10 orbitals only, where split-spin subspaces saturate. One CCSD initialization per system, never optimized. SKQD emulated with
exact propagation (no Trotter error, no noise), d = 15, two time steps. No spin targeting in any baseline. QSENSE is context, not
paired (different seeds, split spins off, one replicate on N2). Interpretations above (why UCJ wins) rest on state diagnostics of
the 7 UCJ-family arms per system (`diagnostics/`), not on a controlled intervention.

## 7. Regenerate

From the worktree `/Users/rodrigo/Desktop/my_repos/seniority-sqd-lucj-krylov-sample-quality`:

```sh
.venv/bin/python experiments/lucj_krylov_sample_quality_grid.py lucj --workers 5      # 560 runs, ~12 min
.venv/bin/python experiments/lucj_krylov_sample_quality_grid.py skqd --workers 5      # 320 runs, ~11 min (Krylov states cached)
.venv/bin/python experiments/lucj_krylov_sample_quality_grid.py uniform --workers 1   # 150 runs, ~13 min
.venv/bin/python -m pytest test_suite/test_standard_sqd_lucj.py test_suite/test_standard_skqd.py   # 7 + 13 tests
```

Analysis scripts are next to their outputs in the data directory (`reference/`, `analysis/`, `diagnostics/`, `verification/`,
`spin_resolved/`).
