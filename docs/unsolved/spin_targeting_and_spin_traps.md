# Spin: no spin targeting, and the states the runs fall into (unsolved; postponed by the owner 2026-10-06)

Status: **open, deliberately postponed.** The owner decided on 2026-10-06 not to work on spin recovery for now. This page collects
everything the repository knows about spin, so that nothing has to be rediscovered when the work resumes. Nothing here was re-run;
every number is quoted from the file named next to it.

## The problem

No diagonalization in the pipeline targets a spin state. The solver returns the lowest root of the sampled subspace, whatever its
spin (bug ledger O-2; `main.py`, and the round loop in `utils_sample_reallocation_optimized.adaptive_sample`). When the sampled
subspace has a high-spin state below the lowest singlet, that is what a run reports. `[SPIN]` on stderr and `spin_info` in the pp
JSONL rows record <S^2>, so wrong-spin runs can be detected, but they are not excluded: **wrong-spin rows enter every statistic of
the reports** (`docs/unsolved/handoff_2026-10-01_sqdlab_report_revisions.md` §6).

## Where it shows up

| system, condition | what happens | source |
|---|---|---|
| N2 2.50 Å, en-csf angles, raw psi_ref self-row (before the π/4 cap), saddle-point RHF frame | 89 triplets, 9 quintets, 2 septets of 100 runs, no singlet; \|<SQD\|FCI>\| = 0; the "~2 mHa" error is the triplet 1.56 mHa above the singlet | `docs/solved/2026-09-24_n2_stretched_wrong_spin_and_mp2.md` |
| same, stabilized RHF frame | all 100 runs septets, 11.75 mHa | same |
| N2 2.50 Å, stable frame, MP2 angles | the drawable space has a triplet ground state (2.89 mHa; lowest singlet 63.9 mHa) | same |
| N2 2.50 Å, stable frame, oracle-FCI angles study | only the capped oracle reaches the singlet (1e7 shots); en-csf with or without the cap stays at 11.87 mHa, non-singlet | `docs/solved/2026-09-29_oracle_fci_angles_saddle_vs_stable_frames.md` |
| N2 2.50 Å, re-runs (cap in place), 1e4 to 1e5 shots | runs fall into wrong-spin states below about 16k diagonalized determinants; completion between rounds does not prevent it | `docs/solved/handoff_2026-10-03_rounds_check_and_next_sweeps.md`, Outcome |
| same, by configuration (wrong-spin runs out of 30, 1e4 and 1e5) | R = 3 completion off: 10; R = 3 on: 21; R = 9 off: 26; R = 9 on: 27; R = 12 off: 25-26; R = 12 on: 30 | `docs/unsolved/2026-10-04_main_text_default_configuration.md`, Step 4 |
| same, with a larger uniform round 1 (out of 20 = 10 units × 2 scorers, not independent) | R = 3: about 7 at every round-1 share; R = 9: 17, 13 (or 18), 9 (or 12) at e = 0, 0.1, 0.25 (two runs of the analysis) | `docs/unsolved/2026-10-04_exploration_share.md` §0 and Results |
| Fe2S2, MP2 angles with `broken` orbital energies | every run (all scorers, uniform sampling included, all budgets) reports −116.501403315 Ha, the exact S = 5 eigenstate, <S^2> = 30, 15.78 mHa above the singlet FCI; zero replicate spread | bug ledger O-3; `docs/solved/handoff_2026-10-03_rounds_check_and_next_sweeps.md` |
| Fe2S2, en-csf, MLE deflated PT, R = 9, 1e4 | one wrong-spin row | `docs/unsolved/handoff_2026-10-01_sqdlab_report_revisions.md` §3.5 |

The report draws the wrong-spin fraction per scorer, R and budget: `figures/diagnostics/spin_*` (from `csv/spin_fractions.csv`,
`sqdlab.diagnose.spin_fractions`).

## What is understood about the mechanism

- **Small spin gaps.** At N2 2.50 Å the states S = 0..3 span only about 11 mHa (2026-09-24 page), so any subspace that misses part
  of the singlet's support can have a high-spin root below its best singlet.
- **The exact-PT scorer cannot repair a triplet round, structurally.** Its numerator is ⟨d|H|ψ0⟩. When ψ0 is a spin eigenstate with
  S > 0, that numerator is exactly zero for every closed-shell (seniority-0) determinant, because a closed-shell determinant is a pure
  singlet and H commutes with S². A triplet round therefore sends no shots to seniority 0, the sector the singlet needs. With spin
  completion between rounds the round roots are exact spin eigenstates, so the zero is exact; without completion it is "nearly zero".
  This predicts that completion between rounds makes the trap worse, which is what the re-runs show (10 → 21 wrong-spin runs at
  R = 3). Source: `docs/solved/PT_angle_investigation_review/CONSOLIDATED_REVIEW.md` A5.
- **More rounds make it worse** because, at exploration 0, round 1 shrinks to N/R and the diagonalized dimension at equal shots is
  smaller (rounds check, 2026-10-03), which pushes runs below the ~16k-determinant threshold.
- **Fe2S2 MP2 (`broken`).** The S = 5 landing is consistent with no spin targeting, but no root-cause test exists (ledger O-3). In
  particular it is not known why uniform sampling lands there too, nor whether the sampled subspace simply lacks the singlet's support.

## What was tried, and what failed

| attempt | result | source |
|---|---|---|
| capping psi_ref's own angles at π/4 | fixes the 2.50 Å saddle-frame triplet under uniform allocation; does not fix the stable frame or the adaptive 1e4-1e5 trap | `2026-09-29_oracle_fci_angles…`, review B4 |
| spin completion of the final sample set (`--enrich_samples`) | makes the set spin-complete, not the root a singlet | ledger O-2 |
| spin completion between rounds (`--enrich_between_rounds`) | each round's ψ0 spin-pure, not a singlet; worsens the N2 2.50 Å trap (see the mechanism above) | `caf1c0ae`; main-text default Step 4 |
| `fix_spin_` penalties for an S > 0 ladder | "unphysical results" | `docs/31_RESULTS__NEGATIVE_RESULTS.md` E |
| SZ-mode DMRG for 2.50 Å reference states | quintet/septet for every seed up to D = 256; SU2 mode is used instead | ledger R-29; 31 E |

## Proposed fixes (none implemented)

1. **Singlet targeting in the diagonalization:** H + λ(Ŝ² − S(S+1)), or several roots and keep the one with the target S, on a
   spin-complete determinant set (2026-09-24 handoff, "Recommended next steps" 1; the review recommends going straight to this
   instead of relying on completion between rounds).
2. **Apply it in every round of the adaptive loop, not only at the end,** so that the exact-PT scorer steers by a singlet ψ0 (the
   structural zero above).
3. **Decide how reports treat wrong-spin rows** (keep, drop, or report separately); today they are kept.
4. **Fe2S2 MP2:** a root-cause test of the S = 5 landing (does the sampled set contain the singlet's support?).

## What the manuscript must say until this is solved

The method has no spin targeting; reported energies are the lowest root of the sampled subspace; the N2 2.50 Å low-budget cells
include wrong-spin runs (state how many, from `figures/diagnostics/spin_*`); the Fe2S2 MP2 condition lands on S = 5 and is not
used for angle-source conclusions.
