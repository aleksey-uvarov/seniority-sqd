# Sector admission: pilot on N2 (10e,10o) and Fe2S2 (10e,10o), 2026-10-14

Status: pilot done, **three replicates** (§6; §2–§5 quote replicate 1 unless stated); awaiting the owner. Branch `sector-admission` (worktree `../seniority-sqd-sector-admission`, removed 2026-10-21), merged into `main` 2026-10-21 (`6492103e`).
Headline (owner, 2026-10-16; replaces 1e-4 Ha² of 2026-10-15): N2 and Fe2S2 use residual-norm admission above 1e-6 Ha², the
threshold of the 14o study (`2026-10-15_n2_14o_sector_admission.md`). At 10o it gives exactly the growth runs, as 1e-8 does; 1e-4,
the most selective threshold tested that reached chemical accuracy at every geometry, stays in the variants figures, which show
every residual-norm threshold tested next to growth and all states. Two-state lowering is kept out of the headline: it scores the
fixed UCSF state and undercounts poorly fitting sectors (§2). Fe2S2 carries no information on scorers or thresholds (§5).
Reports: `results/n2/sector_admission/`, `results/fe2s2/sector_admission/` (README index, `figures/all_figures.pdf`,
`tables/all_tables.pdf`, `csv/`).

## 1. What was tested

**The idea.** Sector growth opens seniority sectors on a fixed timetable. Sector admission instead chooses each round's active UCSFs
from the previous round's SQD ground state psi_0, using a scorer separate from the shot allocation. It follows Izmaylov's note
"Adaptive subspace expansion" (2026-10-10).

Each round:
- Round 1 samples only the seed sectors.
- From round 2 on, a UCSF not yet admitted is scored only if H connects its open-shell pattern to psi_0. It is admitted if its score
  passes the threshold.
- Admitted UCSFs stay admitted.

**The scores.** Both are built from the residual psi_0 leaves in the candidate's determinants, r(d) = <d|H|psi_0>.

- `support_residual_norm`, D_res = Σ_d r(d)², in Ha² (note Eq. 11). ||r|| is half the steepest first-order energy slope that any
  state on the UCSF's determinants could give. It does not depend on the UCSF's own coefficients.
- `two_state_energy_lowering`, D_2state, in Ha (note Eq. 19). It is the exact energy drop from diagonalizing H in span{psi_0, U}:
  [[E0, v], [v, ε]] with v = <U|H|psi_0> and ε = <U|H|U>, giving (√(gap² + 4v²) − gap)/2 with gap = ε − E0.
  - For weak coupling this is v²/gap: Epstein–Nesbet PT2 with the whole UCSF as one configuration.
  - v² ≤ ||r||². The capture fraction f = v²/||r||² (Eq. 15) is the share of the squared steepest first-order slope that the fixed
    UCSF gets. It is not a share of an energy gain: the second-order gain also depends on the sector's spectrum relative to E0.

If H does not couple a sector to psi_0, r = 0 and v = 0, so D_res = 0 and D_2state = max(E0 − ε, 0). D_2state is zero only when
the UCSF lies above psi_0 (ε ≥ E0). That held in every pilot round (the closest dropped candidate was 0.85 Ha above E0), but not in
general: with Fe2S2 seeded at seniority 0, E0 of all 252 closed-shell determinants is −115.843 Ha, and 13 of the 210 seniority-6,
41 of the 45 seniority-8 and the seniority-10 UCSF (ε = −116.477 Ha) lie below it, more than 4 flips from every source. The code
scores only candidates `connected_to_psi0` keeps, so it drops these before D_2state sees them (review 2026-10-15; not changed).

**Shot allocation.** It is the same in every arm:
- round 1 is one uniform pool over the seed states, because no scores exist yet;
- from round 2 on, exact PT without amplitude access allocates among the active (growth) or admitted (admission) states.

Newly opened or admitted states get no extra uniform batch: they compete for the round's shots through the score.

Two negative controls (added the same day, §4):
- `uniform_sectors`: the same selection, with each round's shots uniform over the active states;
- `uniform`: non-adaptive uniform over all 466 (N2) or 512 (Fe2S2) states. It reproduces the important reruns' replicate 1 exactly.

**Arms.** EN-CSF angles, R = 3 and 9, 1e5 / 1e6 / 1e7 shots, one replicate:
- all states from round 1;
- sector growth, step 4;
- admission by D_2state above 1e-4, 1e-5 and 1e-6 Ha;
- admission by D_res above 1e-4, 1e-6 and 1e-8 Ha².

Every sector is open from round 2 in the admission arms, so admission alone decides.

**Seeds.**

| system | seed | what it is |
|---|---|---|
| N2 1.10 and 1.50 Å | {0} | one CSF, the closed shell. Its UCSF holds all 252 seniority-0 determinants. |
| N2 2.50 Å | the whole sectors {0, 2, 4} | 256 UCSFs, as in the 14o growth studies. A first run seeded {0} is kept for comparison (§3). |
| Fe2S2 | {10} | one CSF. Fe_A's orbitals (0–4) are coupled to S = 5/2, Fe_B's (5–9) to S = 5/2, and the two to a singlet: the first genealogical coupling. |

**Pairing.** `seed_salt` pairs replicate 1 with the important reruns. The "all states" arm reproduces their replicate 1 exactly
(ΔE = 0 and the same dimension in all 18 N2 cells), so the branch with admission off changes nothing.

**Baselines.** Your existing UCJ-SQD baselines (read only) and HCI.

## 2. N2: which scores worked

Error in mHa / diagonalized dimension / UCSFs funded, at 1e7 shots, R = 3, after the analytical rotation (466 UCSFs in all):

| arm | 1.10 Å | 1.50 Å | 2.50 Å (seed {0, 2, 4}) |
|---|---|---|---|
| all states | 0.124 / 25,353 / 466 | 0.536 / 30,620 / 466 | 0.456 / 32,360 / 466 |
| growth, step 4 | 0.126 / 7,212 / 115 | 0.607 / 8,023 / 115 | 0.487 / 21,118 / 310 |
| D_res > 1e-8 | = growth | = growth | = growth |
| D_res > 1e-6 | 0.127 / 6,914 / 108 | 0.607 / 7,963 / 113 | 0.487 / 21,058 / 309 |
| D_res > 1e-4 | 0.412 / 2,198 / 34 | 0.955 / 4,043 / 57 | 0.698 / 17,758 / 268 |
| D_2state > 1e-6 | 0.265 / 3,838 / 57 | 0.857 / 4,557 / 62 | 0.839 / 17,955 / 271 |
| D_2state > 1e-5 | 1.338 / 2,284 / 35 | 3.188 / 2,603 / 37 | 1.083 / 17,303 / 263 |
| D_2state > 1e-4 | 2.098 / 1,482 / 20 | 6.069 / 1,789 / 24 | 1.527 / 16,674 / 256 |
| UCJ-SQD (reps 3) | 14.1 / 355 | 17.7 / 771 | 7.15 / 495 |

**Chemical accuracy (1.6 mHa).**
- Every D_res threshold reaches it at every geometry: from 1e5 shots at 1.10 and 2.50 Å, from 1e6 at 1.50 Å. That is the same budget as growth and all states.
- D_2state > 1e-6 reaches it everywhere, at the same budgets.
- D_2state > 1e-5 misses at 1.50 Å.
- D_2state > 1e-4 misses at 1.10 and 1.50 Å; at 2.50 Å it reaches it only at 1e7 (1.53 mHa).

**What the numbers say.**
- **At low thresholds, admission does nothing beyond growth.** At D_res ≤ 1e-6 Ha², admission picks the same ~115 states that exact PT already funds under growth, and at 1e-8 the runs are identical. Exact PT already gives zero shots to the other ~350 states.
- **At higher thresholds it shrinks the space at a cost in error.**
  - At 1.10 and 1.50 Å, D_res > 1e-4 cuts the dimension 2–3× (7,212 → 2,198 at 1.10 Å) and raises the error 1.6–3.3× (0.126 → 0.412 mHa), still within chemical accuracy.
  - At 2.50 Å the seed already holds 256 of the 466 UCSFs, so the dimension falls by only about 15 % (21,118 → 17,758).
  - In the error-vs-dimension figures the admission points lie on the growth / all-states trend, not below it.
  - HCI is 1–2 orders of magnitude lower at equal dimension.
- **Against UCJ-SQD**, every admission arm is 5–100× lower in error at 1e7, at a 5–40× larger dimension.
- **The two scores rank candidates almost identically.** Spearman 0.91–0.99 over the same candidates in every round, so in practice they differ in threshold units.
- **D_2state undercounts when stretched.**
  - The median capture fraction f is 0.29 / 0.22 / 0.01 at 1.10 / 1.50 / 2.50 Å in round 2.
  - So one spin coupling with EN-CSF angles captures little of a sector's residual, and D_2state scores important sectors low.
  - This is why D_2state needs a lower threshold than D_res to reach the same accuracy.
  - D_res does not depend on how well the UCSF fits, which makes it the more robust gate.
- **Most connected candidates carry no residual.** Of the 255 candidates connected to the seniority-0 psi_0 in round 2, only about 57 have D_res > 1e-8; the rest are symmetry-forbidden.
- **Rounds hardly matter.** Admission happens almost entirely in rounds 2 and 3. For example, admitted counts per round at 2.50 Å, D_res > 1e-6, R = 9 are 1, 58, 113, 114, 114, … (first run).

## 3. N2 2.50 Å: the seed matters for admission

The first run seeded 2.50 Å with {0} only. Those runs are archived in
`experiments/N2_sweep_sector_admission/_superseded_2p50_seed0_first_run_2026-10-14/`.

Error in mHa at 1e7, R = 3, seed {0} → seed {0, 2, 4}:

| arm | seed {0} | seed {0, 2, 4} |
|---|---|---|
| growth | 0.397 | 0.487 |
| D_res > 1e-4 | 0.743 | 0.698 |
| D_2state > 1e-6 | 1.43 | 0.84 |
| D_2state > 1e-5 | 1.84 | 1.08 |
| D_2state > 1e-4 | 58.3 | 1.53 |

From {0}, a strict D_2state threshold admits only about 15 states and stalls at 58 mHa: the low capture fraction (median f 0.01) hides
the sectors that matter. The wider seed puts them in round 1. Growth is slightly worse from the wider seed (0.487 against 0.397, with the
dimension 8,421 → 21,118). Round 1 spreads its uniform pool over 256 states instead of 1.

## 4. Negative controls: what the selection does and what the allocation does

Error in mHa / dimension, R = 3, after the analytical rotation; exact PT → `uniform_sectors`. For "all states", the second column is
non-adaptive uniform.

| N2, 1e7 shots | 1.10 Å | 1.50 Å | 2.50 Å |
|---|---|---|---|
| all states | 0.124 → 1.05 | 0.536 → 1.22 | 0.456 → 0.834 |
| growth | 0.126 / 7,212 → 0.155 / 27,126 | 0.607 / 8,023 → 0.639 / 31,729 | 0.487 / 21,118 → 0.806 / 35,592 |
| D_res > 1e-6 | 0.127 / 6,914 → 0.121 / 7,723 | 0.607 / 7,963 → 0.590 / 9,045 | 0.487 / 21,058 → 0.776 / 22,939 |
| D_res > 1e-4 | 0.412 / 2,198 → 0.408 / 2,485 | 0.955 / 4,043 → 0.942 / 4,534 | 0.698 / 17,758 → 0.982 / 19,731 |
| D_2state > 1e-6 | 0.265 / 3,838 → 0.262 / 4,181 | 0.857 / 4,557 → 0.862 / 5,195 | 0.839 / 17,955 → 1.11 / 20,007 |

At 1e6 the same pattern holds. Exact PT against non-adaptive uniform over all states gives ×12 / ×5 / ×1.8 at 1.10 / 1.50 / 2.50 Å.

- **Adaptivity over all states is worth ×2–12 on N2 and ×1.75 on Fe2S2** at 1e7 (0.0147 against 0.0258 mHa), more at lower budgets.
- **Under admission at 1.10 and 1.50 Å, uniform allocation matches exact PT.** Once the residual norm has picked the states, the
  allocation scorer adds nothing within replicate noise.
  - D_res > 1e-6 with uniform shots (0.121 mHa / 7,723 at 1.10 Å) does as well as growth with exact PT (0.126 / 7,212), with no
    per-state scorer.
  - Under growth, uniform allocation spreads shots over every opened state (dimension ×3.8–4.0) and is slightly worse.
- **At 2.50 Å exact PT still helps inside every selection (×1.3–1.6).** The {0, 2, 4} seed puts 256 states in round 1, so the
  selection is broad and the allocation has work to do.
- **Fe2S2 growth:** exact PT beats `uniform_sectors` ×1.6–3.3 at 1e5–1e6 and ×1.2–1.3 at 1e7 (R = 4 and 9). Under admission the two are
  identical: the trap leaves a single state.

Three replicates confirm this (§6). Exact PT / `uniform_sectors` under admission at 1.10 and 1.50 Å is 0.98–1.06, with every 95 %
interval within 0.97–1.12. At 2.50 Å it is 0.63–0.84 for every selection.

## 5. Fe2S2: the spin trap, so admission never leaves the seed

**Result.**
- Every admission arm, at every threshold and budget, stays on the seed UCSF: 252 determinants, 15.78 mHa.
- All states and growth reach 0.02 mHa at 1e7; UCJ-SQD is at 683 mHa.
- In rounds 2 and 3, all 255 connected candidates score D_res ≤ 2e-23 Ha² and D_2state ≤ 6e-25 Ha.

**Why: the sampler's spin and the diagonalization's spin differ.**
- The seed CSF is a singlet. Sampling it draws all 252 Ms = 0 seniority-10 determinants.
- SQD keeps only the determinants and diagonalizes H in their span, with no spin constraint.
- 252 Ms = 0 determinants span the Ms = 0 member of every spin multiplet, S = 0 to 5. The solver returns the lowest state of the whole
  span, whatever its S.

Spectrum of H in those 252 determinants:

| E (Ha) | <S²> | S |
|---|---|---|
| −116.501403 | 30 | 5 |
| −116.493355 | 20 | 4 |
| −116.486900 | 12 | 3 |
| −116.482048 | 6 | 2 |
| −116.478808 | 2 | 1 |
| −116.477187 | 0 | 0 |

This is a ferromagnetic ladder: with every orbital singly occupied, only Hund-type exchange acts. The seed CSF's own energy is
−116.477139 Ha, essentially that lowest singlet. psi_0 is the S = 5 state, 24 mHa below it.

**Why S = 5 is a trap.**
- A determinant with a doubly occupied orbital has that pair in a singlet, so its total spin is at most S = 4.
- H conserves S, so H cannot connect the S = 5 state to any configuration with a pair.
- Each single excitation <D_pair|H|d> is nonzero, but summed over the S = 5 amplitudes they cancel exactly.
- Check on the full FCI space (PyCI, 63,504 determinants): ||(H − E) psi||² ≤ 3e-27 in every seniority sector, and E equals the
  all-alpha determinant's energy. The S = 5 state is an exact eigenstate of the full H, 15.8 mHa above the singlet ground state
  (−116.517180 Ha).
- So every residual is zero, and D_res cannot admit anything. D_2state reduces to max(E0 − ε, 0), which could still admit a UCSF
  below the S = 5 energy; none exists here (the lowest ε is the seed's own, −116.477139 Ha, above E0 = −116.501403 Ha; the next is
  −116.264 Ha), so D_2state cannot admit anything either.
- The true ground state is the antiferromagnetic singlet, which needs superexchange through seniority 8.

**Why growth and all states escape.** They sample seniority 8 on a timetable. Once paired determinants are in the bag, the lowest state
is the singlet.

**Ways out:**
- seed {8, 10};
- make psi_0 the lowest singlet, by a spin penalty or by selecting on <S²> (the postponed spin targeting, `spin_targeting_and_spin_traps.md`).

Spin enrichment does not help, because the 252 determinants are already spin-complete.

## 6. Three replicates: what held

Replicates 2 and 3 ran the same day, with seeds paired across every arm and with the important reruns' replicates 2 and 3.

**Paired folds, level / reference, at 1e7 shots, R = 3:** geometric mean over the 3 replicates [95 % interval]. Below 1, the level has
the lower error.

| contrast | 1.10 Å | 1.50 Å | 2.50 Å |
|---|---|---|---|
| exact PT / non-adaptive uniform (all states) | 0.18 [0.07, 0.49] | 0.53 [0.35, 0.78] | 0.54 [0.52, 0.56] |
| growth / all states | 1.02 [1.00, 1.05] | 1.05 [0.88, 1.25] | 1.08 [1.05, 1.10] |
| D_res > 1e-8 / growth | 1.00 (identical) | 1.00 | 1.00 |
| D_res > 1e-6 / growth | 1.00 (identical) | 1.00 | 1.00 |
| D_res > 1e-4 / growth | 3.22 [3.12, 3.32] | 1.56 [1.49, 1.63] | 1.44 [1.36, 1.52] |
| D_2state > 1e-6 / growth | 2.07 [2.02, 2.13] | 1.41 [1.35, 1.48] | 1.71 [1.64, 1.79] |
| D_2state > 1e-5 / growth | 10.4 [10.0, 10.8] | 5.2 [4.9, 5.5] | 2.2 [2.1, 2.3] |
| D_2state > 1e-4 / growth | 16.3 [15.5, 17.1] | 10.0 [9.5, 10.5] | 3.1 [3.0, 3.3] |
| exact PT / uniform_sectors, under growth | 0.88 [0.74, 1.05] | 0.82 [0.59, 1.13] | 0.60 [0.56, 0.65] |
| exact PT / uniform_sectors, under D_res > 1e-6 | 1.04 [1.01, 1.07] | 1.06 [0.99, 1.12] | 0.63 [0.59, 0.67] |
| exact PT / uniform_sectors, under D_res > 1e-4 | 1.01 [1.01, 1.01] | 1.03 [0.98, 1.08] | 0.72 [0.70, 0.74] |
| R = 9 / R = 3 (all arms) | 0.99 [0.98, 1.01] | 1.02 [1.00, 1.05] | 0.97 [0.92, 1.02] |

Fe2S2 at 1e7:
- exact PT / non-adaptive uniform: 0.53 [0.43, 0.66];
- growth / all states (R = 9): 1.18 [0.79, 1.77];
- R = 9 / R = 3: 1.00 [0.95, 1.05];
- exact PT / uniform_sectors under growth (R = 9): 0.63 [0.30, 1.30];
- every admission arm / growth: ×76 at 1e5 to ×870 at 1e7 (the trap, identical in all three replicates).

**What held:**
- **Every replicate-1 conclusion.**
  - Residual-norm admission at ≤ 1e-6 Ha² gives exactly the growth runs.
  - Strict thresholds cost ×1.4–16.
  - Rounds do not matter.
  - Adaptivity over all states is worth ×1.8–5.6 on N2 and ×1.9 on Fe2S2.
- **The §4 finding.** Once residual-norm admission has picked the states at 1.10 and 1.50 Å, uniform shots do as well as exact PT;
  uniform is even slightly better at 1.10 Å, by 4 % [1, 7]. At 2.50 Å exact PT still wins inside every selection (×1.4–1.6).
- **The chemical-accuracy calls, in the worst replicate too** (N2, R = 3, 1e7, worst of three):
  - D_2state > 1e-4 at 2.50 Å: 1.534 mHa;
  - D_2state > 1e-5: 1.344 mHa at 1.10 Å, 3.188 mHa at 1.50 Å;
  - every D_res arm: at most 0.958 mHa.

**Interval caveat.** With n = 3 the intervals are t-based and wide when one replicate deviates (exact PT / uniform at 1.10 Å). The
paired Wilcoxon tests in the report cannot reach p < 0.25 at n = 3 (the smallest two-sided p is 2/2ⁿ); a significance test needs about 6.

## 7. Open decisions (owner)

1. **Done 2026-10-14:** the allocation contrast (§4) and replicates 2–3 (§6). Six replicates would allow significance tests.
2. **What §4 and §6 suggest:** at 1.10 and 1.50 Å, residual-norm admission plus uniform shots is as good as growth plus exact PT. So the
   selection, not the per-state allocation, carries the gain there. At 2.50 Å (broad seed) the allocation still matters. Whether that
   is worth a design change is open.
3. **Fe2S2:** seed {8, 10}, or spin targeting first. **Spin targeting tried 2026-10-16 (exploratory; `experiments/spin_targeted_allocation_scorers_2026-10-16/README.md`):**
   with `--enforce_spin_symmetry`, admission from {10} leaves the seed and reaches 0.22 mHa at 1e7 (R = 3, all four
   allocation arms; 0.11 mHa at R = 9).
4. **Whether admission is worth pursuing.** On N2 its only lever is a smaller space at a higher error, and growth plus exact PT is
   already near that trade-off. If kept, D_res is the gate to keep (robust to a poor UCSF; f flags poor ones).
5. **Review of 2026-10-15 (`36785f52`; bug ledger R-51, O-25, O-27).**
   - The residual operator built the support × support block (about 10 GB for 700 candidates at 14o); fixed, residuals unchanged.
     The pilot's numbers do not change. The 14o study was relaunched on the fix and finished 2026-10-16
     (`2026-10-15_n2_14o_sector_admission.md`).
   - The candidates are the UCSFs built in advance (a fixed pool). Generating candidates instead is open (owner: a new session).
   - D_2state never sees candidates H does not connect to ψ0 (O-25; no pilot round had one below E0).
   - ψ0 was not spin-targeted in any pilot run. D_res uses each UCSF's whole M_s = 0 support, which holds every total S, so with a
     wrong-spin ψ0 it ranks that spin's opportunity. `--enforce_spin_symmetry` now exists; with an EN allocation scorer it has an
     open denominator problem (O-22). It was measured empty with seed {10} (2026-10-18, same report).
   - Wording to fix with the next revision of §7.2: "the selection, not the allocation, carries the gain" is stronger than §6
     shows: the exact PT / uniform contrasts under growth there have intervals containing 1 (0.88 [0.74, 1.05], 0.82 [0.59, 1.13]),
     and D_res and exact PT both use ⟨d\|H\|ψ0⟩, so the runs do not separate the two as independent causes.

## 8. Data and regeneration

Data is on disk in the main folder (moved from the worktree on 2026-10-21), not committed:
- `experiments/N2_sweep_sector_admission/` (with the archived 2.50 Å {0} runs)
- `experiments/Fe2S2_sweep_sector_admission/`

The UCJ data is linked read-only from the main folder (`experiments/standard_sqd_results/10O_minimal_examples_no_cheating_orbenes`, and
the important reruns' Fe2S2 CASSCF UCJ).

Regenerate:
```
python -m sqdlab.sweep studies/old_adhoc_and_neg/n2_10o_sector_admission.toml --all       # about 70 min + 45 min (2.50 Å seed) on 15 cores
python -m sqdlab.sweep studies/old_adhoc_and_neg/fe2s2_10o_sector_admission.toml --all    # about 1 h (all states and growth; admission arms are fast)
python -m sqdlab.report studies/<study>.toml --compile-tex              # tectonic
```

Figures:
- `benchmark/error_vs_{shots,dimension}_{headline,variants}`
- `ablations/` (growth vs all states, each scorer vs growth, rounds, allocation_within_selection, exact_pt_vs_uniform)
- `diagnostics/error_vs_funded_ucsf_states`
- `diagnostics/sector_{new_dets,shots}_round_rounds{3,4,9}`

Notes:
- **Known display issue:** the benchmark variants figure cycles a short palette, so some experiments share a colour.
- **Renamed files:** the N2 round files were renamed in place from the first file-name scheme to `_admit<D2state|Dres><threshold>`
  after that scheme overflowed the 255-character limit on Fe2S2.
