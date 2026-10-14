# Sector admission: pilot on N2 (10e,10o) and Fe2S2 (10e,10o), 2026-10-14

Status: pilot done, one replicate; awaiting the owner. Branch `sector-admission` (worktree `../seniority-sqd-sector-admission`), not merged.

## What was tested

Sector admission (`main.py --sector_admission_scorer`, `--sector_admission_threshold`) chooses each round's active UCSFs from the
previous round's SQD ground state psi_0, with a scorer separate from the shot allocation, following Izmaylov's note "Adaptive subspace
expansion" (2026-10-10). Round 1 samples the seed sectors. From round 2 on, a UCSF not yet admitted is scored only if H connects its
open-shell pattern to psi_0, and it is admitted if its score passes the threshold. Admitted UCSFs stay. Exact PT without amplitude
access then allocates the shots among the admitted UCSFs.

The two scores:
- `support_residual_norm`: D_res = ||<d|H|psi_0>||^2 over the UCSF's determinants, in Ha^2 (note Eq. 11, restricted to the UCSF support).
- `two_state_energy_lowering`: D_2state from the 2x2 problem [[E0, v], [v, <U|H|U>]], with v = <U|H|psi_0>, in Ha (note Eq. 19).

Every scored candidate also records both scores and the capture fraction f = v^2/||r||^2 (Eq. 15) in `round_history`.

Studies: `studies/n2_10o_sector_admission.toml` and `studies/fe2s2_10o_sector_admission.toml`.
- Settings: EN-CSF angles, R = 3 and 9 (Fe2S2 growth: 4 and 9), 1e5 / 1e6 / 1e7 shots, one replicate.
- Seeds: N2 from {0}, Fe2S2 from {10}.
- `seed_salt` pairs replicate 1 with the important reruns. The "all states" arm reproduces their replicate 1 exactly (ΔE = 0 and the same
  dimension in all 18 N2 cells), so the branch with admission off changes nothing.

Arms:
- all states from round 1;
- sector growth from the seed, step 4;
- admission by D_2state above 1e-4, 1e-5 and 1e-6 Ha;
- admission by D_res above 1e-4, 1e-6 and 1e-8 Ha^2.

Every sector is open from round 2 in the admission arms, so admission alone decides.

## N2: admission trades accuracy for dimension along the existing curve

Error (mHa), diagonalized dimension and UCSF states funded, at 1e7 shots, R = 3, after the analytical rotation (466 states in all):

| arm | 1.10 Å | 1.50 Å | 2.50 Å |
|---|---|---|---|
| all states | 0.124 / 25,353 / 466 | 0.536 / 30,620 / 466 | 0.456 / 32,360 / 466 |
| growth {0}, step 4 | 0.126 / 7,212 / 115 | 0.607 / 8,023 / 115 | 0.397 / 8,421 / 118 |
| D_res > 1e-8 | identical to growth | identical to growth | identical to growth |
| D_res > 1e-6 | 0.127 / 6,914 / 108 | 0.607 / 7,963 / 113 | 0.398 / 8,167 / 114 |
| D_res > 1e-4 | 0.412 / 2,198 / 34 | 0.955 / 4,043 / 57 | 0.743 / 4,543 / 59 |
| D_2state > 1e-6 | 0.265 / 3,838 / 57 | 0.857 / 4,557 / 62 | 1.426 / 4,275 / 57 |
| D_2state > 1e-5 | 1.338 / 2,284 / 35 | 3.188 / 2,603 / 37 | 1.844 / 2,963 / 35 |
| D_2state > 1e-4 | 2.098 / 1,482 / 20 | 6.069 / 1,789 / 24 | 58.32 / 1,223 / 13 |

R = 9 gives the same picture (within 0.05 mHa, except all states at 1.50 Å).

What this shows:
- **At low thresholds (D_res ≤ 1e-6 Ha^2) admission changes nothing.** Exact PT already funds only about 115 of the 466 states under growth, and admission at 1e-8 admits exactly the states it funds, giving identical runs.
- **Higher thresholds cut the dimension 2–5× and raise the error 2–20×.**
  - In the error-vs-dimension figures, the admission points lie on the growth / all-states trend, not below it.
  - HCI stays 1–2 orders of magnitude lower at equal dimension.
- **The two scores rank candidates almost identically.** Spearman 0.91–0.99 between D_2state and D_res over the same candidates in every round, so they differ in threshold units, not in order.
- **D_2state undercounts when stretched.**
  - The median capture fraction f is 0.29 / 0.22 / 0.01 at 1.10 / 1.50 / 2.50 Å in round 2, and smaller in round 3.
  - So one spin coupling with EN-CSF angles captures little of a sector's residual at 2.50 Å.
  - That is why D_2state > 1e-4 Ha admits only 7 states there in round 2 and ends at 58 mHa.
- **Most connected candidates have no residual.** Of the 255 candidates connected to the seniority-0 psi_0 in round 2, only about 57 have D_res above 1e-8; the rest are symmetry-forbidden.

## Fe2S2: psi_0 from the seniority-10 seed is an exact eigenstate, so admission never leaves it

Every admission arm, at every threshold and budget, stays on the single seniority-10 UCSF:
- 252 determinants, error 15.78 mHa, against 0.02 mHa for all states and growth at 1e7.
- In rounds 2 and 3, all 255 connected candidates score D_res ≤ 2e-23 Ha^2 and D_2state ≤ 6e-25 Ha.

This is physics, not a bug. Checked independently on the full FCI space (PyCI, 63,504 determinants):
- The lowest state of the seniority-10 block (E = −116.501403 Ha) has ||(H − E)psi||^2 ≤ 3e-27 in every seniority sector.
- Its energy equals that of the all-alpha determinant: it is the ferromagnetic S = 5 state.
- H cannot connect an S = 5 state to a determinant with a doubly occupied orbital (at most S = 4), so it is an exact eigenstate of the full H, 15.8 mHa above FCI (−116.517180 Ha).
- The antiferromagnetic ground state needs the seniority-8 excursions (superexchange). A seed of {10} alone leaves psi_0 in this spin trap, where every residual-based score is zero.

The all-states and growth arms escape only because they sample seniority 8 regardless of psi_0.

This is the structural spin trap of `spin_targeting_and_spin_traps.md`. Any psi_0-driven admission needs a seed whose psi_0 is not an
eigenstate in the wrong spin sector. Options:
- seed {8, 10};
- enrichment does not help here (the trap is already spin-complete);
- target the singlet (spin projection of psi_0, or S^2 penalty), which is the postponed spin item.

## Open decisions (owner)

1. Whether admission is worth pursuing on N2. It does not beat growth at equal dimension at these settings. Its only lever is a smaller
   space at a higher error, which the threshold of growth plus exact PT already reaches.
2. The Fe2S2 seed. Rerun the admission arms from {8, 10}, or combine with spin targeting.
3. Which score. They rank alike; D_res has the more interpretable failure mode (it does not depend on the fixed UCSF state; f shows how
   poorly the UCSF fits).
4. Not done: replicates, 14o, and the offline note §8.1 comparison against the exact sector energy gains.

## Data and regeneration

Data is on disk, not committed:
- `experiments/N2_sweep_sector_admission/`
- `experiments/Fe2S2_sweep_sector_admission/`
- reports in `results/n2/sector_admission/` and `results/fe2s2/sector_admission/`

Regenerate:
```
python -m sqdlab.sweep studies/n2_10o_sector_admission.toml --all       # about 68 min on 15 cores
python -m sqdlab.sweep studies/fe2s2_10o_sector_admission.toml --all    # about 1 h (all states and growth; admission arms are fast)
python -m sqdlab.report studies/<study>.toml
```

Figures:
- `figures/benchmark/error_vs_{shots,dimension}_{headline,variants}_en_csf`
- `figures/diagnostics/error_vs_funded_ucsf_states_en_csf`
- `figures/diagnostics/sector_{new_dets,shots}_round_rounds{3,4,9}_en_csf`

Known display issue: the benchmark variants figure cycles a short palette, so some of the 8 experiments share a colour.

The N2 round files were renamed in place from the first file-name scheme (`_sectoradmissionscorer…_sectoradmissionthreshold…`) to
`_admit<D2state|Dres><threshold>` after that scheme overflowed the 255-character limit on Fe2S2. Nothing else references those names.
