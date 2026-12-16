# EN-CSF angles referenced to the previous round's psi_0 (2026-10-18 to 2026-10-20)

Status: **implemented and tested; spin-targeted rerun done 2026-10-20 (one replicate, 1e5-1e7); refactored 2026-10-20 (§ 4.1):
every EN-CSF angle is now capped at π/4 by default, no cap option.** Branch `psi0-referenced-angles` (worktree
`../seniority-sqd-psi0-angles`, removed 2026-10-21) from `sector-admission` at `8e2c3446`; committed `5a9e7f66`, merged into `main` 2026-10-21 (`6492103e`). Open questions are extensions
(§ 8), not blockers. The runs reported here were made before the refactor, under the option names of § 4 (legacy names, read by
sqdlab and the driver as § 4.1 says).

## 1. Summary

Under sector admission the UCSFs of newly admitted states can be built with EN-CSF angles referenced to the latest SQD ground state
psi_0 instead of the fixed closed-shell reference. Each admission round rebuilds the round's candidates from psi_0, every angle
capped at π/4, rows without direct coefficients borrowing from the round's other candidates; admitted states keep those angles.

- **It removes the unreachable-determinant floor.** With fixed angles, 1.8e-3 of the FCI weight at N2 (10e,14o) 2.50 Å sits on
  determinants sampled with probability exactly 0. With psi_0 angles almost no row is left at θ = 0.
- **Two changes, two effects** (spin-targeted, one replicate, § 7.3 and § 7.5). Capping every angle at π/4 is one change, the new
  reference the other. Before the final orbital rotation, at 1e7 with exact PT:
  - at 1.10 / 1.50 Å the cap alone, with the closed-shell reference, gives most of the gain (×0.56 / ×0.54): it recovers the
    seniority-2 FCI weight the uncapped closed-shell angles leave unsampled; the new reference adds ×0.90 / ×0.84;
  - at 2.50 Å, where the floor is large, the cap gives ×0.91 and the new reference ×0.79.
  With uniform allocation the new reference is worse than the cap alone at 1.50 Å (×1.07-1.23), mixed at 1.10 Å (×0.82-1.10)
  and better at 2.50 Å. The two effects are not additive: the new reference partly undoes the cap's seniority-2 recovery (§ 7.5).
- **After the rotation** (20 macro iterations, unconverged in every run, as the `analytical_max20` protocol allows) psi_0 angles
  with exact PT give ×0.79 / ×0.63 / ×1.03 against the closed-shell baseline at 1e7, ×0.87 / ×0.80 / ×1.05 against the cap alone.
  Whether the rotation erases the 2.50 Å gain is open: the unconverged remainders (~0.15 / ~0.17 / ~0.31 mHa for baseline /
  cap-all / psi_0) are the size of the gap; extrapolated, the three end at 3.42 / 3.31 / 3.35 mHa, so psi_0 does not beat the
  cap alone there even converged. Without spin targeting and with three replicates (§ 6, with its caveats), the gain after the rotation reached ×0.51 /
  0.43 / 0.65 at 1e8.
- **Until 2026-10-20 the en-csf code capped only psi_ref's own rows** (`d599f783`, the 2026-09-29 self-row study), on every branch: the
  cached N2 14o closed-shell angles had 7 / 67 / 122 above π/4 (1.10 / 1.50 / 2.50 Å, up to 1.56 rad). Capping all of them (the
  cap-all control) improves the error after the rotation at 1.10 / 1.50 Å (×0.79-1.00), leaves 2.50 Å unchanged, and adds only
  0-5 % determinants. The owner made the cap on every angle of every path the default (2026-10-20, after the donor mean;
  implemented, § 4.1).
- **The π/4 cap is part of the method** (uncapped psi_0 angles are worse than fixed ones). The psi_0 sets are 4-32 % larger at
  equal shots, and the split above is a single-replicate reading.
- **Donors from the round's candidates** give the same tiers and angles within 0.027 rad as the old whole-sector donors, are
  consistent (every donor lies outside the bag, checked at run time), and cut the round-3 rebuild from ~690 s to 157-194 s.
  Donors from the admitted candidates only give the same final energies (to 1 µHa in 16 of 18 cells) in 63-103 s.

## 2. Background

The blockers audit (`docs/solved/2026-10-15_n2_14o_sector_admission.md` §6, corrected 2026-10-18) found that at 2.50 Å most of
the FCI weight the final determinant set misses sits on determinants whose sampling probability in their admitted UCSF is exactly 0
(93,790 of the 867,542 cached coefficients at 2.50 Å, in 692 of 1,620 UCSFs, smallest nonzero 1.5e-10). They are reached only
through a pair rotation of the `discarded` tier: neither c1 nor c2 couples to the closed-shell reference, no donor exists, so θ = 0
and exp(0·G) = I. That is 1.8e-3 of FCI weight at 2.50 Å, 77 % of the weight missing at 1e8, mostly seniority-4 single pair moves;
adding those determinants to the 1e7 set lowers the unrotated error 5.75 → 2.47 mHa. A reference that couples to more CSFs, the
round's psi_0, gives those rows angles.

## 3. Method

`main.py --en_csf_angle_reference previous_round_psi0 --en_csf_angle_donor_source round_candidates` (before the refactor of
§ 4.1: `previous_round_psi0_capped`), with `--enforce_spin_symmetry` (required) and sector admission:

1. Round 1 samples the seed sectors with the cached closed-shell-reference UCSFs. Seed {0} at every geometry (owner): seniority 0
   carries the largest FCI weight even at 2.50 Å (0.398; seniority 2: 0.271, 4: 0.320; DMRG BD = 20: 0.417 / 0.269 / 0.312).
2. At each later round the previous round's singlet ground state (psi_0, E_0) is the reference. The candidates are the UCSFs not
   yet admitted whose open-shell pattern is within 4 orbitals of a psi_0 determinant with |c| ≥ 1e-13 (`connected_to_psi0`; a
   double excitation changes the open/closed status of at most 4 orbitals, so the test is necessary for a coupling, not
   sufficient).
3. Each candidate keeps its pair selection (reference-independent, cached as `pair_selection.pkl`) and gets new angles:
   θ = arctan(c2/c1), c = <psi_0|H|X>/(E_0 − <X|H|X>), X the lead CSF Φ (c1) or its pair excitation Φ^(ia) (c2). The runs
   reported here wrote it arctan2(c2·sign(c1), |c1|), the same angle to within one ulp (changed in `04fc35c3`, 2026-10-21).
4. Two passes over the candidates. First c1, c2 for every row; the rows with both above `THETA_COEF_THRSH` (1e-12) are direct and
   form the donor table, per pair (i, a), weighted by |c1|. Then every other row borrows the weighted mean for its pair, or gets
   θ = 0 when no candidate resolves that pair. Borrowed angles never become donors; nothing depends on the candidates' order.
5. Every rebuilt angle is capped at π/4 (`clip_to_quarter_pi`), after the donor averaging. The round-1 states keep the cached
   fixed-reference angles; in the runs reported here only psi_ref's own rows of those were capped (in the N2 14o study the seed {0}
   state has no other rows, so round 1 is identical across arms). Since § 4.1 every round-1 angle is capped too.
6. The candidates are scored by D_res = Σ_d r(d)² over their support (independent of the angles) and admitted above 1e-6; admitted
   states keep their angles, the others are rebuilt at the next round. Shots go to the admitted states by exact PT (or uniformly).

Design points:
- **Couplings.** <psi_0|H|X> = Σ_d c^X_d r(d), with r(d) = <d|H|psi_0> from one PyCI operator over the bag (as for D_res). r = 0 on
  bag determinants: EN gives no first-order coefficient inside the subspace.
- **Candidate rows have proper EN coefficients.** A UCSF's support is one open-shell pattern (pair moves and spin completion keep
  it), the bag holds only admitted patterns, so a candidate's Φ and Φ^(ia) lie outside the bag; every rebuild checks this and
  raises otherwise. With candidate donors every borrowed angle comes from such rows. The default whole-sector donors do not: from
  round 3 on, 461-740 of their rows touch the bag. Those cannot enter the donor table: with r = 0 on the spin-complete bag their
  c1 (Φ in the bag) or c2 (Φ^(ia) in the bag) is exactly 0, below `THETA_COEF_THRSH`, so they cost donor coverage, not wrong
  coefficients (hostile review 2026-10-20).
- **The donor tier overrides first order.** PT gives a coefficient per external CSF; carrying an angle from one CSF to another is
  a heuristic PT does not prescribe. Every donor row of an admitted state measured here has c1 ≠ 0 and c2 = 0, where first order
  gives θ = 0 exactly; the borrowed angle deliberately samples beyond that prediction. In the admitted (sampled) states these rows
  are 35-53 % of the rows at 1e5, 14-22 % at 1e6 and 5-8 % at 1e7 (spin-targeted, exact PT; of all rebuilt rows, including
  non-admitted candidates: 42-61 / 23-35 / 11-21 %). The donor table holds the direct angles uncapped
  and the cap applies after averaging; pairs whose donors disagree in sign average partly away (2.50 Å round 2: 31 of 67 pairs
  with ≥ 2 entries carry > 10 % of their weight on each sign). How much of the gain comes from direct rows and how much from
  borrowed ones is not measured (no run sets donor rows to θ = 0). Donors from all candidates keep admission and angle
  construction separate, work with both admission scores (D_res and D_2state), and keep the information of rejected candidates.
- **Phase conventions.** r enters only through `utils_sample_reallocation_optimized.InterleavedDeterminantVector` (before § 4.1 a
  second class, `per_csf_thetas.InterleavedReferenceResidual`), whose one constructor takes PyCI values and applies
  `pyci_to_interleaved_phase`; `compute_per_csf_thetas` refuses any other coupling source. Without the phase,
  486 of 3,475 angles change (up to 1.19 rad) at 10o; with it, the closed-shell reference served through the residual reproduces
  the original path bit for bit.
- **Spin targeting is required** (bug ledger O-28): a non-singlet psi_0 couples to no singlet CSF, so every rebuilt angle would be
  0 (reproduced on H6: 51 of 51 rows).
- **Noise.** |δθ| ≤ √2 δ/ρ with ρ = √(c1² + c2²); psi_0 at tol 1e-8 against 1e-12 moves no angle by more than 3.1e-6 rad (10o).
  Demoting couplings below 1e-8 Ha to the donor tier (468 rows) changes nothing measurable; `THETA_COEF_THRSH` stays 1e-12.
- **Cutoffs.** One truncation, `COEFF_CUTOFF` (1e-13), and one eigensolver tolerance (1e-8), as elsewhere; no new knob.

## 4. Implementation

| piece | where |
|---|---|
| rebuild of the candidates from psi_0, cache keyed by its inputs | `psi0_referenced_angles.Psi0ReferencedUcsfBuilder` |
| psi_0 couplings, two-pass candidate donors | `per_csf_thetas.compute_per_csf_thetas(reference_residual=..., donors_from_these_csfs=True)` |
| rebuild before scoring, or after admission (`rebuild_admitted_only`) | `utils_sample_reallocation_optimized.adaptive_sample` |
| pair selection computed once, kept in the UCSF cache entry | `main.compute_pair_selection`, `psi0_referenced_angles.stamped_pair_selection` / `write_pair_selection` (written before the entry is published, `csf_ucsf_cache.save_entries(write_extra_files=...)`) / `read_pair_selection` (§ 4.1; before it `load_or_compute_pair_selection`) |
| closed-shell angles capped at π/4 (the control; since § 4.1 the default) | `psi0_referenced_angles.closed_shell_ucsfs_capped_at_quarter_pi` (removed in § 4.1) |
| phase-convention invariant | `InterleavedDeterminantVector`, `InterleavedReferenceResidual` (merged into the first in § 4.1) |

Flags before § 4.1 (defaults unchanged, so stored runs keep their meaning):
- `--en_csf_angle_reference {closed_shell_reference, previous_round_psi0, previous_round_psi0_capped, closed_shell_reference_capped}`;
  the psi_0 values need `--enforce_spin_symmetry` and sector admission.
- `--en_csf_angle_donor_source {connected_seniority_sectors, round_candidates, round_admitted_candidates}`; the default is the
  original whole-sector donors; `round_candidates` is the method; `round_admitted_candidates` needs D_res admission.
- File tokens `_angleref{psi0,psi0cap,cscap}`, `_donors{cand,adm}`; sqdlab knobs `en_csf_angle_reference`,
  `en_csf_angle_donor_source`, factors `angle_reference`, `angle_donor_source`.

Also in this branch: spin completion vectorized (`utilcsf.spin_complete_determinant_list`; same list, 16.0 → 1.3 s on a 161k-determinant
set). A block-wise warm start for the singlet solve was tried and withdrawn (bug ledger O-24).

Tests: `test_suite/test_psi0_referenced_angles.py` (bit-identity with the original path, the phase control, the invariant, the
two-pass donors and order independence, the bag check, the cap, the cap-all control without the cap rebuilding the cached UCSFs,
O-28 refusal, the sweep driver refusing what main.py refuses, a failed cache write, the file-token maps, end to end on H4 for every
option), `test_suite/test_phase_conventions.py`, spin-completion and spin-targeting tests.
Full suite: 598 passed, 11 failed (O-20: they need sweep data absent from a fresh worktree).

### 4.1 Refactor (2026-10-20): every angle capped, one options module

Owner decisions (2026-10-20): every EN-CSF angle is capped at π/4 in every path, round 1 included, with no CLI option; the cap
applies after the donor mean (the donor table holds the uncapped direct angles); runs under the new rule go to fresh sweep roots;
the fixed reference is called `fixed_reference` (it is whatever `--theta_ref_seniority` / `--theta_ref_hf` select).

- **The cap.** `per_csf_thetas.compute_per_csf_thetas` clips every returned angle, whatever its tier (`clip_to_quarter_pi`), and
  counts the clipped ones (`theta_summary["capped"]`, the `[THETA]` line's `capped=`). The cap is an empirical
  regularizer chosen on the energies (§ 7.3, § 7.5), not a condition of first-order theory: EN gives tan θ = c2/c1, so θ > π/4
  is the first-order prediction whenever |c2| > |c1| (hostile review 2026-10-20). Two pre-existing rules kept (owner,
  2026-10-20): psi_ref's own rows use c2 itself as the angle (then the cap), not arctan(c2); and the donor entries seeded from
  them are capped when formed, before the mean, since c2 is a raw ratio (up to ~2 rad) weighted by |c2| (the two
  orders are not measured at N2 14o; on H6 near equilibrium every own-row |c2| is below π/4, so they agree). The new default is the old cap-all control
  (`closed_shell_reference_capped`) exactly; the psi_0 path is the old `previous_round_psi0_capped` with round 1 capped too.
- **The UCSF cache key** carries `en_csf_angle_cap` instead of `en_csf_selfrow_clip`, so every en-csf entry built before misses.
  `experiments/rebuild_en_csf_ucsf_cache_entries_capped_at_quarter_pi.py` builds the new entries from an old entry's
  `pair_selection.pkl` (minutes instead of hours); new entries keep their pair selection when they are built (also in the
  sweep's warm-up). The rebuild cache stores angles and ⟨U|H|U⟩, not states (it held 13 GB), version 3.
- **One options module**, `en_csf_angle_options.py` (standard library): the values of `--en_csf_angle_reference
  {fixed_reference, previous_round_psi0}` and `--en_csf_angle_donor_source`, a table row per value (what it does, its file
  token), the legacy values and tokens, and `en_csf_angle_option_errors`, the one rule set main.py, the sweep driver
  (`validate_config`) and sqdlab (at study load) call. The driver exits non-zero when a requested cell breaks a rule; sqdlab
  refuses such a study and a declared legacy value.
- **Legacy runs.** Records and file names keep their values: `closed_shell_reference` and `closed_shell_reference_capped` read
  as `fixed_reference`, `previous_round_psi0_capped` (`psi0cap`) as `previous_round_psi0`; the cap rule they ran under is the
  read-only sqdlab knob `en_csf_angle_cap` (`psi_ref_own_rows`, `every_angle` for the cap-all control, `rebuilt_angles` for
  `psi0cap`), from the config field the driver now writes or else from the legacy value. The analysis factor `angle_method` is
  `<reference>__cap_<rule>`. The driver keys runs of different rules apart and refuses a results directory holding en-csf runs
  of another rule. The two studies above now declare current values; this report's psi_0 arms of § 6 are existing data
  (`generate = false`), since they ran without spin targeting.
- Also fixed: an adaptive run without a known `--adaptive_sampling_scorer` is refused before any setup;
  `--export_pair_amplitudes` with psi_0 angles is refused (it would write the round-1 angles); a psi_0 run never computes
  the pair selection itself (it was hours under a lock with the sampling run's workers): it uses the one the UCSF build
  kept in the entry, or refuses to start; the rebuilt tiers reach the run records (`[THETA_REBUILD]`, `theta_tiers_rebuilt`); `--read_only`
  skips every angle rule (it builds no UCSFs).

## 5. Phase 0: shot-free gate (2026-10-18)

`experiments/psi0_referenced_angles_analysis_2026-10-20/phase0_psi0_angles.py`. Round 1 of a seed-{0} run is drawn, its psi_0 gives
new angles, and the rebuilt UCSFs are compared with the cached ones on the same admitted states and the same shots per state (those
of the stored D_res > 1e-6 exact-PT run, replicate 1). Unrotated, HF frame, two Monte Carlo draws. Validated: with the HF
reference the script reproduces the cached angles exactly.

N2 (10e,10o), 2.50 Å (466 states):

| | closed-shell angles | psi_0 angles |
|---|---|---|
| tiers direct / donor / discarded | 58 / 3,223 / 194 | 1,041-1,088 / 2,359-2,406 / 28 |
| FCI weight with p = 0 in admitted states | 4.5e-4 | 1.6e-8 |
| error at 1e6 (mHa) / dimension | 1.31, 1.43 / ~15.8k | **0.91, 0.94** / ~12.5k |
| error at 1e7 (mHa) / dimension | 0.88, 0.91 / ~20.9k | **0.54, 0.60** / ~16.8k |

N2 (10e,14o), window 0-13 (seed {0, 2, 4} at 2.50 Å in the stored run). Error (mHa, two draws) / dimension:

| | shots | closed-shell angles | psi_0, uncapped | psi_0, capped at π/4 |
|---|---|---|---|---|
| FCI weight with p = 0 (1.10 / 1.50 / 2.50 Å) | | 5.2e-5 / 2.3e-4 / 1.8e-3 | 8.9e-6 / 1.9e-5 / 4.8e-5 | same |
| 1.10 Å | 1e7 | 1.00, 0.97 / 88k | 0.66, 0.67 / 69k | |
| 1.50 Å | 1e7 | 2.31, 2.49 / 125k | 3.15, 3.36 / 88k | **1.30, 1.39 / 95k** |
| 2.50 Å | 1e7 | 6.70, 6.40 / 197k | 7.20, 7.08 / 122k | **4.48, 4.45 / 130k** |

Uncapped, psi_0 removes the floor but concentrates the sampling: hundreds of direct angles come out near π/2 (14o, 1e7: 169 / 337
/ 523 above π/4 at 1.10 / 1.50 / 2.50 Å; the closed-shell reference: 7 / 67 / 122) and swap a CSF for its pair partner. Capped, it
is ×0.56 / ×0.68 the closed-shell error at 1e7 with 24-34 % fewer determinants.

## 6. Phase 1: pipeline runs without spin targeting (2026-10-18/19)

`studies/old_adhoc_and_neg/n2_14o_window0-13_psi0_referenced_angles.toml`: D_res > 1e-6, R = 3, exact PT and uniform_sectors, seed {0}, replicates
1-3, whole-sector donors (the method before O-29). Final error after the rotation, ratio psi_0 / fixed closed-shell angles with the
same seed, geometric mean [min, max] over 3 paired replicates:

| exact PT | 1e6 | 1e7 | 1e8 (mHa) |
|---|---|---|---|
| 1.10 Å | 0.92 [0.90, 0.95] | 0.80 [0.79, 0.82] | 0.51 [0.50, 0.53] (0.441 → **0.224**) |
| 1.50 Å | 0.89 [0.83, 0.95] | 0.67 [0.62, 0.75] | 0.43 [0.39, 0.49] (1.024 → **0.439**) |
| 2.50 Å | 0.84 [0.82, 0.87] | 1.06 [1.03, 1.11] | 0.65 [0.64, 0.66] (2.885 → **1.868**) |

- The gain grows with the budget at 1.10 / 1.50 Å; at 2.50 Å it is ×0.83 / 0.84 / 1.06 / 0.65 from 1e5 to 1e8, not monotone.
  2.50 Å stays above chemical accuracy (1.6 mHa) at 1e8.
- Uncapped psi_0 angles (ablation, 1e5-1e7): ×0.90-1.69, mostly worse; capped against uncapped ×0.57-0.93 in every cell.
- uniform_sectors at 1e8: ×0.60 / 0.52 / 0.90. Dimensions within ±6 % at 1e8 with exact PT (uniform_sectors 2.50 Å: −9 %).
- Seed {0} against {0, 2, 4} with fixed angles at 2.50 Å: better at 1e6-1e7, worse at 1e8 (2.885 against 2.690 mHa).
- Caveats: these runs were not spin-targeted (0 non-singlet finals in the 72 capped runs, 2 of 72 in the fixed-angle seed-{0}
  control, but
  the round psi_0 that sets the angles was not checked), and they used the whole-sector donors, some of whose round-3 rows touch
  the bag and are therefore left out of the donor table (§ 3). The spin-targeted rerun (§ 7) replaces them as the method's evidence, so far to 1e7 only.

## 7. Donors, spin targeting, and the 2.50 Å question (2026-10-20)

### 7.1 Donor tables compared offline

`capture_rounds.py` replays the capped 1e7 replicate-1 run at each geometry and captures its round-2 and round-3 rebuild inputs; the
replays reproduce the stored rebuilds (same candidates and tier counts). `count_donor_variants.py` re-tiers the candidates' rows
with four donor tables: the original whole-sector donors; the same cleaned of bag-touching rows plus psi_0's own seniorities; the
round's candidates; the round's admitted candidates.

| | candidates / admitted | admitted rows: direct / donor / discarded | max \|Δθ\| against whole-sector donors: cleaned / candidates / admitted (rad) |
|---|---|---|---|
| 1.10 Å, round 2 | 268 / 198 | 4,088 / 279 / 0 | 0 / 3e-6 / 2e-5 |
| 1.10 Å, round 3 | 1,233 / 636 | 6,869 / 464 / 0 | 0.013 / 0.013 / 0.012 |
| 1.50 Å, round 2 | 277 / 224 | 4,634 / 268 / 0 | 0 / 0 / 3e-5 |
| 1.50 Å, round 3 | 1,319 / 807 | 8,014 / 701 / 0 | 0.006 / 0.011 / 0.012 |
| 2.50 Å, round 2 | 278 / 222 | 4,580 / 280 / 0 | 0 / 6e-5 / 1e-3 |
| 2.50 Å, round 3 | 1,397 / 904 | 8,913 / 506 / 0 | 0.003 / 0.027 / 0.027 |

The tiers are identical under all four tables (every pair finds a donor); a donor angle averages 98-397 entries, so the pool barely
moves it. Rows with c1 = 0 (55-609 per rebuild) all belong to candidates that were not admitted; not guaranteed (the pattern test
can pass a state none of whose determinants couples, and a fixed spin coupling can be orthogonal to H|psi_0>), but not observed.
Cost: the whole-sector donors were ~3/4 of the c1/c2 work, which was ~90 % of the round-3 rebuild; the residual itself takes
18-20 s. This is on fixed captured inputs; the end-to-end effect is § 7.3.

### 7.2 Spin-targeted rerun: setup

`studies/old_adhoc_and_neg/n2_14o_window0-13_psi0_angles_spin_targeted.toml` (declared before any run), 2026-10-20 03:08-06:29, 72 runs, all exit 0.
Every arm `--enforce_spin_symmetry` with between-round spin completion, seed {0}, D_res > 1e-6, R = 3, exact PT and uniform_sectors,
1e5-1e7, replicate 1 (earlier three-replicate spreads were ±5-10 %, so single ratios within ~0.9-1.1 are not resolved). Arms: the
method (psi_0 capped, candidate donors); the control (closed-shell angles, every one capped at π/4); the baseline (closed-shell
angles as cached); the cheaper variant (admitted-candidate donors). Report: `results/n2_14o/window0-13_psi0_angles_spin_targeted/`.

### 7.3 Spin-targeted rerun: results

Final error after the rotation (mHa), exact PT:

| | baseline | cap-all control | psi_0 (method) | psi_0 / baseline | psi_0 / control |
|---|---|---|---|---|---|
| 1.10 Å, 1e6 | 1.091 | 1.089 | 0.981 | 0.90 | 0.90 |
| 1.10 Å, 1e7 | 0.606 | 0.550 | **0.479** | 0.79 | 0.87 |
| 1.50 Å, 1e6 | 2.200 | 1.895 | 1.833 | 0.83 | 0.97 |
| 1.50 Å, 1e7 | 1.442 | 1.136 | **0.908** | 0.63 | 0.80 |
| 2.50 Å, 1e6 | 6.338 | 6.340 | 5.238 | 0.83 | 0.83 |
| 2.50 Å, 1e7 | 3.568 | 3.477 | 3.662 | 1.03 | 1.05 |

- After the rotation the cap alone gives ×0.79-1.01 and the change of reference on top of it ×0.80-0.97 at 1.10 / 1.50 Å and
  ×0.83 at 2.50 Å, 1e6. At 1e5 the ordering is mixed (psi_0 / control ×0.96 / 1.15 / 0.82). Before the rotation the split is
  sharper (below). One replicate: ratios within ~0.9-1.1 are not resolved.
- Before the rotation (exact PT, 1e6 / 1e7): cap alone ×0.72 / 0.56 (1.10 Å), ×0.62 / 0.54 (1.50 Å), ×0.91 / 0.91 (2.50 Å); the
  new reference on top ×0.96 / 0.90, ×1.02 / 0.84, ×0.69 / 0.79.
- uniform_sectors: psi_0 against baseline ×0.90-1.25 at 1.10 / 1.50 Å, ×0.36 / 0.78 / 0.92 at 2.50 Å (1e5 / 1e6 / 1e7). Against
  the cap alone it is worse at 1.50 Å before the rotation (×1.07-1.23), mixed at 1.10 Å (×0.85 / 0.82 / 1.10 at 1e5 / 1e6 /
  1e7), and better at 2.50 Å (×0.38 / 0.65 / 0.72); after the rotation ×1.01-1.22 at 1.10 / 1.50 Å and ×0.36 / 0.78 / 0.92 at
  2.50 Å: with uniform allocation the new reference pays clearly only at 2.50 Å.
- psi_0 angles reach 4-32 % more distinct determinants at the same shots (the control: +0-5 %), so part of the gain may be the
  larger subspace; no matched-dimension comparison is made here.
- All 72 finals are singlets (<S²> ≤ 3e-15). 7 of the method's 36 rebuilds left 1-5 rows at θ = 0.
- The final orbital rotation stopped at its 20-macro-iteration limit unconverged in all 72 runs (`rot_converged = False`), as the
  `analytical_max20` protocol allows; after-rotation numbers are energies after 20 macro iterations.
- Round-3 rebuild: 157-194 s with candidate donors (whole-sector donors: ~690 s).

### 7.4 The cheaper variant

Donors from the admitted candidates only: the candidates are scored first (D_res does not depend on the angles), and only the
admitted ones are rebuilt. Final energies equal the method's to 1 µHa in 16 of 18 cells; the other two are at 2.50 Å and lower
(exact PT 1e6: −48 µHa; uniform_sectors 1e7: −10 µHa). Round 3 rebuilds 638 / 819 / 909 states instead of 1,233 / 1,319 / 1,397,
in 63-103 s (1e7, exact PT; across all cells 619-638 / 796-820 / 889-911 of 1,233-1,401 candidates). With per-state seeding both variants draw from the same random streams and their angles differ little, so their samples
nearly coincide. It works with D_res admission only.

### 7.5 Why no gain at 2.50 Å after the rotation: final state against FCI

`compare_fci_final.py`: the final set S (sampled, spin-completed) and its lowest singlet psi_S, unrotated, against the FCI vector;
the recomputed errors equal the runs' pre-rotation energies to 1 µHa. Exact PT, 1e7:

| | error before / after rotation (mHa) | fidelity / FCI weight in S | missing FCI weight: admitted, unsampled / never admitted / outside every UCSF | error with the admitted-unsampled determinants (weight > 1e-8) added |
|---|---|---|---|---|
| 2.50 Å baseline | 5.77 / 3.57 | 0.99687 / 0.99728 | 2.6e-3 / 4e-5 / 6e-5 | 0.68 |
| 2.50 Å cap-all control | 5.23 / 3.48 | 0.99718 / 0.99757 | 2.3e-3 / 4e-5 / 6e-5 | 0.68 |
| 2.50 Å psi_0 | **4.11** / 3.66 | 0.99853 / 0.99869 | 1.2e-3 / 4e-5 / 6e-5 | 0.69 |
| 1.50 Å baseline | 2.45 / 1.44 | 0.99903 / 0.99911 | 8.6e-4 / 2e-5 / 1e-5 | 0.32 |
| 1.50 Å cap-all control | 1.31 / 1.14 | 0.99959 / 0.99962 | 3.5e-4 / 2e-5 / 1e-5 | 0.32 |
| 1.50 Å psi_0 | **1.11** / 0.91 | 0.99971 / 0.99973 | 2.4e-4 / 2e-5 / 1e-5 | 0.32 |

- **1.50 Å: the cap does most of it.** The cap alone cuts the missing weight in admitted states 8.6e-4 → 3.5e-4, almost all at
  seniority 2 (5.6e-4 → 4.5e-5): uncapped closed-shell angles leave seniority-2 determinants unsampled. The new reference then
  takes it to 2.4e-4, mostly at seniority 6 (9.0e-5 → 1.1e-5) and 4 (2.0e-4 → 1.5e-4), while the seniority-2 part rises again
  (4.5e-5 → 7.5e-5). The rotation recovers 1.0 mHa from the baseline but only 0.18 / 0.20 mHa from the cap-all / psi_0 runs,
  which suggests (untested) that at 1.50 Å it compensates mainly for what the cap fixes.
- **2.50 Å: the reference does most of it.** The cap alone barely moves the missing weight (2.6e-3 → 2.3e-3; its seniority-2
  part 4.5e-4 → 1.6e-4); psi_0 angles halve it (→ 1.2e-3, mostly seniority 4: 1.9e-3 → 6.8e-4) but give back the seniority-2
  part (→ 4.3e-4), ×0.71 in error before the rotation. The 20 rotation steps then recover 2.2 mHa from the baseline, 1.75 from the
  cap-all run and 0.45 mHa from psi_0, all unconverged: the last two steps lower the energy by 17.9 / 16.2 µHa (baseline), 20.7 /
  18.6 µHa (cap-all) and 14.1 / 13.5 µHa (psi_0); a geometric extrapolation leaves ~0.15 / ~0.17 / ~0.31 mHa (a lower bound for
  the baseline, whose step ratio is still rising). Reading, not tested: at 2.50 Å the rotation compensates for the same missing seniority-4 pair moves the new
  reference supplies; a converged rotation, and this comparison in the rotated frame, would test it.
- Most of the remaining (unrotated) error is weight in admitted states that is never drawn: adding it takes every arm to ~0.7 mHa
  at 2.50 Å. The rest is not negligible: adding the never-admitted determinants as well, and those outside every UCSF, takes the
  psi_0 arm from 0.69 to 0.41 mHa (each alone: 4.11 → 4.03 and → 3.97 mHa), so admission and the state set hold ~0.3 mHa at
  2.50 Å ("outside every UCSF" is the CSF-span screen at seniority ≤ 8 and the seniority-8 limit; window 0-13 is the whole space).
- Those states saturate: the psi_0 arm's heaviest missing states are seniority-2 UCSFs with ~470k shots each and 34-44 distinct
  determinants seen of 990.

## 8. Open (extensions, not blockers)

Status 2026-12-13 (indexed in `docs/unsolved/extensions_and_future_plans/README.md`): 0 done; 1 in part, since every study after
2026-11-11 caps at π/5 (bug ledger O-36) and the loop that decides its own shots scores a state 0, and funds it no more, once every
listed determinant is drawn (exact PT scores only unseen determinants); 2 open (O-37); 3 open, not run; 4 superseded, seeds 2-3 ran
2026-10-24 and the later loop's studies are replicated (7 seeds at 10 orbitals, 3 at N2 (10e,14o)); 5 done, admitted-candidate
donors are the only option with ψ0 angles since 2026-11-18 (O-40) and the owner kept them for the final runs (2026-11-23); 6 two
items of O-30 open.

0. **Merge**: done 2026-10-21 (`e9220254` into `sector-admission`, then `6492103e` into `main`; not pushed). The first runs under
   the new default are the end-to-end studies of 2026-10-21 (`studies/n2_14o_window0-13_end_to_end.toml`,
   `studies/fe2s2_10o_end_to_end.toml`, fresh sweep roots; reports `results/n2_14o/window0-13_end_to_end/`,
   `results/fe2s2/end_to_end/`). Their N2 D_res arms reproduce the cap-all control and the method of § 7.2 bit for bit (36 of 36
   cells; `2026-10-21_experiment_inventory.md` row 27).

1. **Saturated UCSFs at 2.50 Å.** Most remaining error is FCI weight that admitted UCSFs give little probability, while their
   shots redraw the same determinants. Levers: how a UCSF spreads probability over its support (the angles, the hard π/4 cap
   against a softer function), and stopping shots on saturated states.
2. **The rotation.** It does not converge in 20 macro iterations; converge it on the 2.50 Å cells, and repeat § 7.5 in the rotated
   frame, to test whether the rotation and the new angles fix the same determinants.
3. **Direct against borrowed angles.** A run with donor rows at θ = 0 would show how much of the gain the donor heuristic carries.
4. **More data.** The spin-targeted result is one replicate to 1e7; 1e8, replicates 2-3 and a matched-dimension comparison would
   settle the cap/reference split and 2.50 Å.
5. **Default donor source.** Candidate donors (owner's choice) or the cheaper admitted-candidate donors (same energies here, D_res
   only).
6. **Engineering** (bug ledger O-30): fixed in § 4.1 except that a kept pair selection is checked against the run's CSF list
   (fingerprint), not against the cached UCSF supports (a mismatch raises at the first admission round), and the memory items
   listed there.

## 9. Reproduce

Scripts: `experiments/psi0_referenced_angles_analysis_2026-10-20/` (README there). Studies: `studies/old_adhoc_and_neg/n2_14o_window0-13_psi0_referenced_angles.toml`
(§ 6), `studies/old_adhoc_and_neg/n2_14o_window0-13_psi0_angles_spin_targeted.toml` (§ 7.2-7.4; launcher `run_spin_targeted_chain.sh`). Data, not
committed: `experiments/N2_14o_sweep_psi0_referenced_angles/` (its `ucsf_cache/` holds the pair selections and rebuilds both studies
use) and `experiments/N2_14o_sweep_psi0_angles_spin_targeted/`. Reports: `results/n2_14o/window0-13_psi0_referenced_angles/`,
`results/n2_14o/window0-13_psi0_angles_spin_targeted/`.

Review history: hostile review 2026-10-19 (3 rounds; fixed the spin-completion memory, the withdrawn warm start, the MP2 supplement
ignored by the rebuild, the cache writes, wrong statements here; raised O-28, O-29 and the cap-all control, all done since).
