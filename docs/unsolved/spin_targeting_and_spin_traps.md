# Spin: spin targeting, and the states the runs fall into (unsolved; singlet targeting added 2026-10-15)

**Status 2026-12-16: partly solved; two ledger items stay open.** Singlet targeting (`--enforce_spin_symmetry`, lowest root of H + lambda S^2) is on in every
adaptive arm of the three studies; never run an arm without it. It frees [2Fe-2S] admission from the S = 5 trap (negative results D7). Open: O-22, the exact-PT
denominator when psi_0 is not the lowest root of the bag (measured 2026-12-16: it drops candidates in 99 of 756 b_min runs per threshold of the N2 10o grid, all in round
2, and in none of the b_max runs; the three reports use b_max, so they are unaffected); and O-24, a warm-started solve staying in the previous spatial symmetry (0 of 120
singlet-targeted solves trapped, so unlikely, not impossible). The UCJ-SQD and random-CR baselines use the soft penalty lambda = 0.2 instead (ledger O-52), a different
objective; since 2026-12-17 the targeted solve uses the same lambda (0.2 Ha, 1 Ha before). On a set closed under S^2 the lowest singlet and its energy do not depend on lambda; saved states re-diagonalized in their stored bags at 0.2 agree to 1e-12 Ha, but the runs were not re-run at 0.2 (ledger O-2 follow-up). The Fe2S2 MP2 S = 5 landing (ledger O-3) is not part of the paper's runs. Numbers below are as of 2026-10-15 to 10-18. Handoffs and pages this page cites that are no longer in `docs/` were removed in the 2026-12-16 cleanup: `git show 437cf4b8d:<path>`.


Status: **open, partly addressed.** The owner postponed spin recovery on 2026-10-06. On 2026-10-15 singlet targeting was added
behind an off-by-default flag, `--enforce_spin_symmetry` (fixes 1 and 2 below). Runs with it: the singlet-targeted reference runs
of branch `candidate-proposals` (`experiments/run_candidate_proposals_reference_states.sh`: exact PT without amplitude access, D_res
> 1e-4, 1e6 shots), which carry the EN denominator problem below (O-22); an exploratory study, 2026-10-16 to 18
(`experiments/spin_targeted_allocation_scorers_2026-10-16/README.md`), which found that targeting frees Fe2S2 admission from the
S = 5 trap and that the EN denominator problem is empty in the setups in use (Proposed fixes 2); the psi_0-referenced angle study,
2026-10-20 (`studies/old_adhoc_and_neg/n2_14o_window0-13_psi0_angles_spin_targeted.toml`, `docs/solved/2026-10-18_psi0_referenced_angles.md` § 7),
whose psi_0 angles require the flag (O-28); and every adaptive arm of the end-to-end studies, 2026-10-21
(`studies/old_adhoc_and_neg/n2_14o_window0-13_end_to_end.toml`, `studies/old_adhoc_and_neg/fe2s2_10o_end_to_end.toml`). The benchmark numbers of the important
reruns (2026-10-01 to 03) predate the flag and are untargeted. This page collects
everything the repository knows about spin, so that nothing has to be rediscovered. Nothing here was re-run; every number is quoted
from the file named next to it.

## The problem

Without `--enforce_spin_symmetry`, no diagonalization in the pipeline targets a spin state. The solver returns the lowest root of
the sampled subspace, whatever its spin (bug ledger O-2; `main.py`, and the round loop in `utils_sample_reallocation_optimized.adaptive_sample`). When the sampled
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
| same, by configuration (wrong-spin runs out of 30, 1e4 and 1e5) | R = 3 completion off: 10; R = 3 on: 21; R = 9 off: 26; R = 9 on: 27; R = 12 off: 25-26; R = 12 on: 30 | `docs/solved/2026-10-04_main_text_default_configuration.md`, Step 4 |
| same, with a larger uniform round 1 (out of 20 = 10 units × 2 scorers, not independent) | R = 3: about 7 at every round-1 share; R = 9: 17, 13 (or 18), 9 (or 12) at e = 0, 0.1, 0.25 (two runs of the analysis) | `docs/solved/2026-10-04_exploration_share.md` §0 and Results |
| Fe2S2, MP2 angles with `broken` orbital energies | every run (all scorers, uniform sampling included, all budgets) reports −116.501403315 Ha, the exact S = 5 eigenstate, <S^2> = 30, 15.78 mHa above the singlet FCI; zero replicate spread | bug ledger O-3; `docs/solved/handoff_2026-10-03_rounds_check_and_next_sweeps.md` |
| Fe2S2, en-csf, sector admission from {10} (D_res > 1e-6) | without targeting, every admission arm stays on the seed's S = 5 state (15.78 mHa); with `--enforce_spin_symmetry`: 0.22 mHa at 1e7 (R = 3), 0.11 mHa (R = 9), ⟨S²⟩ = 0 | `2026-10-14_sector_admission_pilot.md` §5; `experiments/spin_targeted_allocation_scorers_2026-10-16/README.md` |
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

## Proposed fixes

1. **Singlet targeting in the diagonalization (implemented 2026-10-15).** `--enforce_spin_symmetry` makes every diagonalization
   return the lowest root of H + λŜ² (λ = `SPIN_PENALTY_HA` = 0.2 Ha since 2026-12-17, 1 Ha before; `utils_sample_reallocation_optimized.singlet_ground_state`) on a
   spin-complete set, and report its ⟨H⟩.
   - Only singlets: `main.TOTAL_SPIN = 0` sets the target, and any other value is refused (every determinant space is M_s = 0).
   - The set must be closed under Ŝ² (`spin_squared_matrix` refuses one that is not), so the final solve needs `--enrich_samples`
     and the adaptive rounds need `--enrich_between_rounds`. The `--enrich_samples` ablation therefore runs only with the flag off.
   - A spin-S root more than λS(S+1) below the set's lowest singlet beats the penalty; the solve then returns |⟨S²⟩| > 1e-6 and
     raises `SpinTargetingError`, as do a set that is not closed under Ŝ² and an ARPACK solve that does not converge. The error
     aborts the run in the rounds too (it is not a "diag hiccup"). λ is not a universal guarantee; nothing recovers from it.
   - The `--rotate_orbitals` re-solves also return the lowest singlet (the rotation is spin-free and keeps the set closed).
   - Not detected: an ARPACK solve that stops on an excited singlet (it is a pure singlet, so the ⟨S²⟩ check passes). The round
     chain warm-starts from the previous ψ0, which has no overlap with a new ground state of another spatial symmetry; the start
     therefore adds a fixed-seed random vector of equal weight (`SINGLET_SOLVE_START_PERTURBATION` = 1). At weight 1e-2 the chain
     still stopped 0.687 mHa high on near-degenerate singlets (N2 10o, 1.10 Å); at 1 no case found does (tests in
     `test_suite/test_spin_targeting.py`, including starts wholly in another symmetry block; a block-wise alternative was tried
     and withdrawn on 2026-10-19, bug ledger O-24).
   - The plain warm-started round chain (flag off) has the same symmetry trap and no perturbation (pre-existing; review
     2026-10-15: up to 936 mHa on synthetic N2 10o bag sequences). No existing round summary shows its signature (E0 rising
     between rounds, 11,409 files scanned), plausibly because every seed holds the closed-shell reference; not changed (bug
     ledger O-24).
   - Refused with `--split_spins` and with `en_bandit_block`, whose leave-out sets drop sampled determinants but keep their spin
     partners. The UCJ-SQD baselines (`parameter_sweep_standard_sqd.py`) do not use it.
   - Several roots and keeping the one with the target S was the alternative; it also needs a spin-complete set for spin-pure roots.
2. **Apply it in every round of the adaptive loop, not only at the end (implemented 2026-10-15, same flag),** so that the exact-PT
   scorer steers by a singlet ψ0 (the structural zero above). Sector admission (`--sector_admission_scorer`) also scores against
   the round's ψ0. Each UCSF's support is its pattern's whole M_s = 0 determinant set, which holds every total S, so with a
   wrong-spin ψ0, D_res ranks that spin's opportunity.
   - **Open (review 2026-10-15, not changed):** with a singlet-targeted ψ0 that is not the set's lowest root, E0 is an excited
     root, so h_dd ≥ E0 no longer holds for every bag determinant. `make_en_scorer` skips out-of-bag determinants with
     h_dd < E0, and the deflated-LOO and Good-Turing scorers clamp max(h_dd − E0, 0) on bag determinants, so those terms drop
     out. An M_s = 0 open-shell determinant sits about an exchange integral below its singlet, so this is common in exactly
     the spin-trap regime the flag is for (H8 at 1.9 Å: 54–154 of about 2,200 coupled candidates per bag). The denominator
     policy under targeting is undecided (bug ledger O-22).
   - **Measured 2026-10-16 to 18 (exploratory; `experiments/spin_targeted_allocation_scorers_2026-10-16/README.md`):**
     - With the seeds in use, nothing goes negative. Exact PT's guard dropped 0 candidates in every Fe2S2 {10}, N2 10o and
       N2 14o (1.10, 1.50 Å) run with targeting.
     - In Fe2S2 {10} no out-of-bag determinant lies below the seed singlet (the closest is 180 mHa above).
     - Only the Fe2S2 {0} stress test has them (genuine intruders), and no scorer makes that seed usable (about 200 mHa).
     - Two scorers that cannot go negative exist: `en_config` (two-state EN per spatial configuration, with the singlet
       direction's energy) and `residual_norm` (the gradient, Σ ⟨d\|H\|ψ0⟩²). Both match exact PT within a few percent and are
       2–30× cheaper. The gradient is lower in error at N2 2.50 Å (×0.88–0.95 at R = 3).
3. **Decide how reports treat wrong-spin rows** (keep, drop, or report separately); today they are kept.
4. **Fe2S2 MP2:** a root-cause test of the S = 5 landing (does the sampled set contain the singlet's support?).
5. **psi_0-referenced angles (2026-10-19, bug ledger O-28):** with `--en_csf_angle_reference previous_round_psi0` the round's
   psi_0 also sets the angles of newly admitted states. A non-singlet psi_0 couples to no singlet CSF, so every rebuilt angle falls
   to the discarded tier; not observed in the N2 14o runs. Since 2026-10-20 those angles require `--enforce_spin_symmetry` (O-28
   fixed; `docs/solved/2026-10-18_psi0_referenced_angles.md`).

## What the manuscript must say until this is solved

For runs without `--enforce_spin_symmetry` (every run so far): the method has no spin targeting; reported energies are the lowest root of the sampled subspace; the N2 2.50 Å low-budget cells
include wrong-spin runs (state how many, from `figures/diagnostics/spin_*`); the Fe2S2 MP2 condition lands on S = 5 and is not
used for angle-source conclusions.
