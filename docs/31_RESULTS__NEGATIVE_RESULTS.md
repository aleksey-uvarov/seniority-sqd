# Negative, inconclusive and abandoned results

Read this before you repeat an experiment or explain why something did not improve. Each entry gives what was tried, the
regime, the result, the cause (measured or a hypothesis), the test that would refute the verdict, and the evidence.

Checked against `main` at `437cf4b8d` on 2026-12-16. Nothing was re-run. Numbers were checked against their sources where those
are cheap to read; "unchecked" marks a number whose source was not read.

## How to read it

- **Ids** (A1-A21, B1-B19, C1-C6, D1-D11) are permanent; other pages cite them. Gaps are entries moved to the table of removed
  approaches. Bug ids (`O-n`, `R-n`) are entries of `docs/21_CODE__BUG_LEDGER.md`.
- **Labels.** FAILED: no better than the baseline it was meant to beat, in the runs made. INCONCLUSIVE: mixed, underpowered or
  confounded. MIXED: helps in one system, not the other. SUPERSEDED: replaced by newer code or policy, not by a performance
  test. NOT PURSUED: set aside untested. A FAILED label covers the runs made, not the idea.
- **Paths.** `437cf4b8d:<path>` is a page removed in the 2026-12-16 reorganisation (read it with `git show`);
  `docs/investigations/README.md` has one entry per investigation. `investigations-2026-09-30:<path>` is on that tag. "Local
  only" means on the owner's disk, not in git.
- **Stored tables.** "Original-runs table": `results/<system>/old_adhoc_and_neg/previous_data/csv/ablation_tests.csv`
  (`results/h2o/previous_data/...` for H2O). "Re-runs table":
  `results/<system>/old_adhoc_and_neg/important_reruns/csv/<system>_10o10e_fixedsectors_ablation_tests.csv`. Both local only.

## Terms

See the bug ledger's "Terms" (seniority, sector, CSF, UCSF, EN-CSF angle, psi_0, bag, sector admission, exact PT, spin
targeting, b_max). Briefly: a **sector** is all M_s = 0 Slater determinants (SDs) with one set of singly occupied orbitals; a
**UCSF** is a CSF rotated by pair excitations, one per sector; **psi_ref** is the reference of the EN-CSF angles; **psi_0** is
the lowest (singlet, under targeting) eigenvector of H in the sampled SDs; **exact PT** scores a state by the Epstein-Nesbet
second-order energy of its unseen SDs. Also:

- **Approximate scorers**: scores from a state's own samples, with no residual H psi_0: `en_bandit_loo` (deflated PT),
  `en_bandit_block` (block leave-out), `en_bandit_loo_goodturing` (Good-Turing). **Amplitude access**: exact PT weights each
  unseen SD by its true draw probability.
- **Fixed-R loop**: R rounds sharing a fixed budget; W is the window of past rounds an approximate scorer reads, β its
  exploration bonus, u the share drawn uniformly in round 1 (`--first_round_uniform_frac`).
- **Current loop**: rounds stop when a round lowers the energy by less than ε1 (Ha); a sector is admitted when sqrt(D_res), the
  norm of its part of H psi_0 outside the bag, exceeds ε2 (Ha); exact PT allocates; b caps a state's shots per round. The three
  tracked reports use it with spin targeting, π/5 angle caps and the Fermi-distance pair order.
- **CSF window i-j**: only orbitals i-j may be singly occupied. **Rotation**: the orbital rotation after sampling
  (`--pp_rot analytical_max20`). **Fold**: geometric mean of error(level)/error(reference); above 1 is worse.
  **QSENSE** (older pages): the UCSF sampler the method is built on.

## Caveats that apply to almost all numbers

1. **Code regimes.** Exact PT and `en_bandit_loo` used a wrong determinant phase before 2026-09-14 (R-2); the UCSF pair order was
   random before 2026-09-25 (R-1). The original runs predate both fixes; the re-runs (2026-10-01 to 03) follow them.
2. **Spin.** No solve targeted spin before 2026-10-15 (O-2). The re-runs are untargeted; their N2 2.50 Å en-csf and Fe2S2 MP2
   rows include high-spin states (`docs/unsolved/spin_targeting_and_spin_traps.md`).
3. **Angle cap.** Before 2026-10-20 only psi_ref's own angles were capped at π/4 (R-36); then every angle (O-31). π/4 is the code
   default; the current studies pass π/5.
4. **Replicates.** Fixed-R cells have 1-5 (re-runs: N2 5 per geometry, Fe2S2 10 en-csf / 5 MP2); the current-loop grid 7 seeds.
5. **Regenerated tables.** The stored tables were rebuilt (original runs 2026-10-07, re-runs 2026-11-26) with paired tests and
   fewer ablations. Entries quote them; older folds not in them are marked unchecked.
6. **Scope.** A1-A15, B1-B14, C and D1-D5 come from the fixed-R loop; they hold for the current loop only where stated.

---

## A. Adaptive shot allocation

### A1. Approximate deflated-PT scorer (`en_bandit_loo`) against uniform — FAILED on Fe2S2; not on N2

- **Regime.** Fixed-R loop; Fe2S2 (10e,10o), 5 replicates, unrotated; β = 0, W ∈ {1, 3}, R ∈ {3, 9}.
- **Result.** Error (mHa) uniform / exact PT / loo: 0.292 / 0.244 / 0.542 (EN_CSF orbital energies), 2.687 / 1.203 / 2.961
  (FFP), 2.750 / 1.308 / 3.470 (ROHF5). Re-runs: on Fe2S2 uniform beats loo and Good-Turing at every R (scorer/uniform 1.2-2.3),
  only exact PT beats uniform (0.47-0.55); on N2 every adaptive scorer beats uniform (unchecked).
- **Cause (measured).** Zero is absorbing: a state with no shots in a round scores zero and stays unfunded. The score
  c_d²/(1 − c_d²) concentrates shots on few states; scores persist (Spearman 0.74), so it is confidently wrong, not noisy.
- **Test.** An estimator that is not zero after an unfunded round, beating uniform on Fe2S2 at paired seeds. Good-UCB was
  pre-registered, never built (`docs/unsolved/extensions_and_future_plans/2026-10-06_en_bandit_goodturing_ucb.md`).
- **Evidence.** `docs/solved/2026-09-15_adaptive_scorer_gauge_and_approximate_scorers.md`;
  `docs/reference/adaptive_scorer_gauge_and_floors.md` §6; `437cf4b8d:docs/solved/handoff_2026-10-03_rounds_check_and_next_sweeps.md`.

### A2. Approximate block leave-out scorer (`en_bandit_block`) — FAILED

Fe2S2 0.411 against uniform 0.292 mHa (×1.41); FFP ×1.10, ROHF5 ×1.13; 99.6 % zero scores in round 9. Not re-run after the
phase fix. Cause (measured): the leave-out energy lift of a 1-10 SD batch is about 1e-13 Ha at any tolerance, below double
precision. Test: aggregate the lift over larger batches or rounds (not built). Evidence: as A1.

### A3. Tighter eigensolver tolerance to rescue loo and block — FAILED (hypothesis refuted)

Round-9 zero-score fraction identical at tol 1e-8, 1e-10, 1e-12 (loo 0.9844, block 0.9961); one run repeated. Cause
(measured): the "round-off floor" was the phase bug (R-2). Evidence: `docs/reference/adaptive_scorer_gauge_and_floors.md` §1;
`investigations-2026-09-30:docs/old_investigations/adaptive_scorer_investigation_handoff.md`, Result 1 (unchecked).

### A4. Looser tolerance (1e-4 in interior rounds) — FAILED for rotation runs; SUPERSEDED

3 of 24 configurations hit the rotation's variational assertion (O-9) for 753 → 494 s. The coarse/fine schedule (`0e80a8aa`)
gave way to one tolerance (`ce8462eb`) with no measurable effect. Evidence: ledger O-9; A3's handoff, Result 3 (unchecked).

### A5. More rounds in the fixed-R loop — FAILED for loo; MIXED for exact PT and Good-Turing

- **Result** (re-runs table, exploration 0, R = 9 / 12 over R = 3; N2 15 pairs, Fe2S2 10). loo: N2 1.48 / 1.62, Fe2S2 1.35 /
  1.29. Good-Turing: N2 1.25 / 1.42, Fe2S2 0.995 / 1.05. Exact PT: N2 1.09 / 1.09 (p 0.26 / 0.39), Fe2S2 0.857 / 0.848 (10 of
  10 better). With 1/3 of the budget uniform in round 1, R = 9 beats R = 3 on Fe2S2 (exact PT 0.867, 9 of 10; Good-Turing
  0.703, 10 of 10) and is level on N2.
- **Cause (measured).** Not a bug. R = 9 lies on the R = 3 error-against-dimension curve: the loss is a smaller subspace, as
  round 1 is only 1/R of the budget and the absorbing zero leaves 2-8 funded states late. The current loop sets its own rounds.
- **Evidence.** Re-runs table, `rounds`; `437cf4b8d:docs/solved/2026-10-04_exploration_share.md`.

### A6. UCB exploration bonus (β > 0) — FAILED

H2O: β = 0.5, 1 and 2 give the same error, ×5.58 that of β = 0 (9 pairs, q 0.006; original-runs table). Cause (measured): the
bonus (1e-2 to 1e-1) swamps the per-shot reward (about 1e-6 Ha), so allocation becomes inverse-count spreading. Test: a bonus
scaled to the reward (never tried). Evidence: also `investigations-2026-09-30:docs/current_rough_draft.tex`, "Bandit
exploration bonus" (unchecked).

### A7. Window W = 3 against W = 1 — INCONCLUSIVE

Original-runs table: N2 1.04 (16 pairs, q 0.07), Fe2S2 1.01 (6 pairs), H2O 1.04 (q 0.81). Re-runs table, pooled over R:
loo / Good-Turing N2 0.988 / 1.03 (q 0.34), Fe2S2 1.12 / 1.22 (p 0.037). By R: N2 loo 0.80-0.82 at R = 9 and 12, Fe2S2 1.0-1.35.
Cause (hypothesis): a wider window dilutes zero rounds without making either estimator right (`447ad428`); the sign depends on
the system. Evidence: the two tables; A1's handoff.

### A8. Good-Turing singleton scorer (`en_bandit_loo_goodturing`) — FAILED against uniform on Fe2S2; INCONCLUSIVE against loo

Scores from SDs seen exactly once, to break the absorbing zero (`447ad428`). Re-runs: loses to uniform on Fe2S2 at every R (A1).
Against loo on Fe2S2, ×0.65 (5 pairs, p 0.06; unchecked, not in the stored table). Test: Good-UCB (A1). Evidence: as A1, A5.

### A9. `--en_bandit_skip_unfunded` — INCONCLUSIVE

Crossed with W and scorer in the Good-Turing ablation; no conclusion was ever written. The flag remains in `main.py`. Script:
`experiments/Fe2S2_sweep/en_bandit_goodturing_ablation_main_effects.py` (local only; also on tag `investigations-2026-09-30`).

### A10. Amplitude access in exact PT — FAILED to help (unexpected direction)

- **Result.** Access raises the error. Original-runs table: N2 ×1.15 (30 pairs, 0 better, q 3e-4), Fe2S2 ×1.45 (6 pairs, q
  0.05). Re-runs table: N2 en-csf ×1.16 (1 of 15 better), N2 MP2 ×1.34 (0 of 15), Fe2S2 en-csf ×1.27 (0 of 5, p 0.0625, the
  floor at 5 pairs); Fe2S2 MP2 has every run on one energy (O-3).
- **Cause.** Unknown; no interpretation was written.
- **Status.** The method uses exact PT without access since 2026-10-03; O-33 covers what such scores count.

### A11. Allocation from exact-FCI weights or fitted energy priors — SUPERSEDED; removed in `ccb4dcf86` (2026-11-18)

`--clairvoyant` and the exponential and Boltzmann fits needed 9× to 42× more samples than optimal; the fit with the higher R²
allocated worse; early runs had a key-mismatch bug (R-13). Evidence:
`investigations-2026-09-30:notebooks/gamma_universality_N2_stretch_v3.ipynb` (unchecked).

### A13. Two-by-two intruder-safe EN score — NOT PURSUED

Derived in `docs/reference/adaptive_scorer_gauge_and_floors.md` §4; not built, because intruder frequency was never measured.
That section names the measurement.

### A15. Gradual sector growth — INCONCLUSIVE; removed in `36eededbb` (2026-11-18)

Same energy as no growth in a 2-7× smaller space on N2 (10e,14o) (one replicate); worse at R = 3 on N2 10o. Confounded: exact
PT flooded each newly opened sector (32,796 of 33,333 shots in one round). Admission replaced it (A16). Evidence:
`437cf4b8d:docs/solved/2026-10-06_n2_14o_window_floor_and_sector_growth.md`; ledger R-44 to R-46, O-17.

### A16. Sector admission against funding every state from round 1 — FAILED per shot; better at equal dimension

- **Regime.** N2 (10e,14o), window 0-13, 3 replicates, untargeted; then end to end (2026-10-21, targeted, 1 replicate).
  Admission at sqrt(D_res) > 1e-3 Ha.
- **Result.** Never better per shot; at equal dimension 1.7-3× lower error. End to end at 1e7: ×1.17 / 1.11 / 0.97 the error of
  all states from round 1 (1.10 / 1.50 / 2.50 Å). Fe2S2 (10e,10o): all arms 0.28-0.54 mHa from 1e5, no separation.
- **Cause (hypothesis).** Where every state can be built and funded, admission only withholds shots.
- **Test.** A system too large to fund every state at the budget, at equal shots. None was run. Admission is now the method.
- **Evidence.** `437cf4b8d:docs/unsolved/2026-10-21_experiment_inventory.md` rows 25, 29.

### A17. Two-state energy lowering (D_2state) as the admission gate — FAILED; removed in `36eededbb`

N2 (10e,14o): ×1.4-3.5 the D_res error at the same threshold; end to end at 1e7, 2.0 / 4.8 / 15.7 mHa (fixed angles) and
1.7 / 4.4 / 12.0 mHa (psi_0 angles), ×3.3-4.9 the D_res error. Cause (measured): one fixed spin coupling per sector captures
1-5 % of a high-seniority sector's residual. Test: a candidate state with more than one coupling per sector. Evidence:
inventory row 28 (A16).

### A18. A larger uniform round 1 under admission (R = 9, u = 1/3, 1/2) — FAILED

- **Regime.** `en_config` and `residual_norm`; admission at 1e-3 Ha; targeted; N2 (10e,10o) after rotation, Fe2S2 {10}
  unrotated; 1e5-1e7; 3 replicates; readout declared in advance.
- **Result.** u = 1/2 hurts on Fe2S2 (×1.085-1.105, 0 of 18 pairs better) and at N2 2.50 Å (×1.08-1.12, 0 of 18); at 1.10 and
  1.50 Å folds scatter both ways. Not negative: R = 9 at u = 1/3 against R = 3 is ×0.93-0.94 on N2 at 1e6 (17 of 18 better).
- **Cause (hypothesis, untested).** The seed's support saturates (32 distinct SDs from 33,334 round-1 shots at 1.10 Å), so extra
  round-1 shots barely move psi_0 and take budget from adaptive rounds.
- **Evidence.** `experiments/spin_targeted_allocation_scorers_2026-10-16/README.md`, "Round-1 uniform share at R = 9".

### A19. Spin-safe scorers (`en_config`, `residual_norm`) against exact PT — no difference; squared residual norm SUPERSEDED

- **Tried.** Scores that cannot go negative when psi_0 is a targeted singlet that is not the bag's lowest root (O-22).
- **Result.** Fixed-R loop, 3 replicates: exact PT's denominator guard dropped no candidate; `en_config` within 1 % of exact
  PT; residual norm level except N2 2.50 Å (0.95 / 0.92 / 0.88 at 1e5 / 1e6 / 1e7). Current loop, 252 pairs per system:
  squared residual norm over exact PT 1.00-1.01 in final error; on N2 1.05-1.11 at matched dimension; 1.00 on Fe2S2.
- **Decision.** Exact PT allocates; admission uses sqrt(D_res) in Ha (same runs as the squared threshold, 23 of 23 seed pairs).
- **Test.** A case where the guard drops candidates (only the Fe2S2 {0} stress test; `en_config` ×0.85 there at 1e5).
- **Evidence.** A18's README; `experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/final_verdicts_2026-11-22/dropping_the_square_of_the_residual_norm.md`
  (local only); `docs/solved/2026-11-22_final_verdicts_of_the_new_loop.md` §0.

### A20. All of a round's shots to the top-scored state — FAILED; the owner's rule (b to the top state only) INCONCLUSIVE

- **Regime.** Current loop, b = 1e4, ε1 = 1e-5 Ha, admission at 1e-3 to 1e-4 Ha; N2 (10e,10o) 1.10 / 1.50 / 2.50 Å and Fe2S2
  (10e,10o); seed 1 only.
- **Misread rule** (`--all_round_shots_to_highest_scored_state`, a copy of `main.py`): the top state got the whole b_max round
  total, 12-60× exact PT's shots. N2 at 1e-3 Ha after rotation 0.47 / 0.92 / 1.38 mHa (exact PT 0.46 / 0.35 / 0.77); Fe2S2 stuck
  at 0.28 mHa. Cause (measured): only the top score falls each round, so the round total grows.
- **Owner's rule** (`--shots_per_round_policy fixed_shots_to_highest_scored_state_only`, `478fb97d`): every run stops early on
  ε1; N2 2.4-2.7 mHa after rotation, chemical accuracy missed. Cause (hypothesis): one new state per round, so a round's
  lowering is one state's share and drops below ε1 while most admitted states are unsampled.
- **Test.** The owner's rule at ε1 = 1e-6 and 1e-7 Ha; if N2 then reaches chemical accuracy, the stop was the limit.
- **Evidence.** `experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/all_round_shots_to_highest_scored_state_and_residual_norm_cubed_2026-11-24/README.md`
  (local only).

### A21. Sector admission by the sector's PT energy instead of sqrt(D_res) — no difference at matched dimension (one replicate)

- **Tried (2026-11-27).** Admit a sector when sum r_D^2 / (h_DD - E_0) over its determinants (exact PT's formula, every
  determinant weighted alike) exceeds a threshold in Ha. Current loop at the headline's settings (exact PT, ε1 = 1e-12 Ha,
  b = 1e4 N2 / 1e3 Fe2S2, π/5, Fermi order, penalty 1.0 Ha); N2 (10e,10o) 1.10 / 1.50 / 2.50 Å at 1e-5, 1e-4, 1e-3 Ha and
  Fe2S2 (10e,10o) at 1e-8 to 1e-5 Ha, plus 1e-10 Ha (admit every connected sector); seed 1 only. Never merged.
- **Result.** Final error over sqrt(D_res) admission of the same seed at the same final dimension (log-log interpolation in the
  grid's thresholds): ×1.02 / 0.88 / 0.86 at N2 1e-5 Ha; ×1.23 / 1.01 / 0.98 at Fe2S2 1e-5 / 1e-6 / 1e-7 Ha. Higher N2 levels
  stall at 0.9-8.5 mHa (too few sectors). Fe2S2 below 1e-6 Ha passes the headline's 0.095 mHa plateau (1e-7: 0.0089 mHa at
  36k SDs), as sqrt(D_res) at 3.16e-4 Ha does (0.0105 mHa at 35k): the plateau is the threshold, not the score.
- **Cause (measured).** The two scores rank the candidate sectors alike: Spearman 0.94-1.00 in every admitting round over the
  sectors above 1e-12 Ha; a PT threshold's k admitted sectors are 87-100 % of the top k by D_res. A PT threshold is a
  sqrt(D_res) threshold at another value.
- **Test.** N2 (10e,14o) or (22e,16o), where the denominators may spread as widely as D_res: measure the rank agreement on
  one round-2 scoring; run admission arms only if it falls well below 0.9. Seeds 2-7 at 10 orbitals (declared, not run)
  would test the same ranking per seed.
- **Evidence.** local `experiments/pt_energy_sector_admission_2026-11-27/` (README, runs, the code and its patch on
  `0963b9874`, `compare_with_sqrt_dres_admission_at_matched_dimension.py`, `rank_agreement_of_pt_energy_and_dres.py`).

---

## B. Pair-rotation angles and references

### B1. EN-CSF angles at stretched N2 (2.50 Å) — FAILED (wrong spin); fixed by the angle cap and spin targeting

Saddle-point RHF Hamiltonian: 89 triplets, 9 quintets, 2 septets in 100 runs, |⟨SQD|FCI⟩| = 0; stabilized RHF: 100 septets at
11.75 mHa. Cause (measured): psi_ref's own π→π* angles (about 1.37 rad) drain the seniority-0 SD (FCI weight 0.12) to a draw
probability of 2e-10; on stable orbitals zero (`discarded`) angles leave 1,800 seniority-4 SDs with 13 % of the singlet weight
undrawable; no spin targeting existed. Evidence: `docs/solved/2026-09-24_n2_stretched_wrong_spin_and_mp2.md`.

### B2. MP2 angles at 2.50 Å — worked on saddle-point orbitals by luck; FAILED on stable orbitals

Saddle point: 0.29 mHa, a real singlet (no zero-angle tier, π/4 for degenerate pairs). Stable orbitals: a triplet ground state
in the drawable space (2.89 mHa; lowest singlet 63.9 mHa). Evidence: as B1.

### B3. Stabilizing the RHF at 2.50 Å — FAILED (made the problem harder)

The RHF is 253 mHa lower, but the active-space FCI is 30 mHa higher and the aufbau SD's FCI weight falls 0.12 → 0.0001. It fixed
a real bug (R-4). Old and new 1.50 / 2.50 Å FCIDUMPs are different Hamiltonians; never pool them. Evidence: as B1.

### B4. Lowest-diagonal-energy CSF as psi_ref — FAILED at 2.50 Å

|⟨psi_ref|FCI⟩| = 0.9677 / 0.8921 / 0.0017 at 1.10 / 1.50 / 2.50 Å (before `d5f0eabf`); the lowest-⟨H⟩ CSF of a sector often
has zero ground-state weight. No general rule was adopted: studies set the sector by hand (`--theta_ref_seniority`: N2 0, the HF
SD; Fe2S2 10). Alternatives are listed, not compared. Evidence:
`docs/solved/2026-09-23_en_csf_reference_state_and_donor_coverage.md`; `docs/unsolved/pt_angles_reference_choice.md` §4-5.

### B5. Angles read off the exact FCI vector (upper-bound test) — FAILED to beat EN-CSF angles where the reference is good

N2 (10e,10o), 5 seeds, 1e7 shots, mHa. 1.10 Å: EN-CSF 0.80 ± 0.21 against raw FCI angles 1.56 ± 0.39, capped 0.99, joint 1.00.
2.50 Å: uncapped EN-CSF never reaches the singlet; capping psi_ref's own angles at π/4 does from 1e5 (1.33 ± 0.10 at 1e7, capped
FCI angles 0.81). Stable RHF frame: only capped FCI angles reach the singlet (3.95 ± 0.57). Cause (measured): the over-rotation
of B1 limits, not the angle source; the self-row cap went in (`d599f783`). Evidence:
`docs/solved/2026-09-29_oracle_fci_angles_saddle_vs_stable_frames.md`.

### B6. Three-state (3×3) angle formula — NOT PURSUED

Not a strict generalization of the PT2 ratio; it needs an eigenvector selection rule whose obvious candidates fail in the case of
interest. No SQD run. Evidence: `study_amplitudes/three_state_theta_probe.py`; `437cf4b8d:docs/three_state_theta_alternative.tex`.

### B7. `arctan` compression of seeded donor angles — NOT PURSUED

Worked numerically; rejected in favour of the hard cap for consistency. No energy comparison. Evidence:
`investigations-2026-09-30:docs/old_investigations/en_csf_theta_selfref_investigation_handoff.md` §3 (unchecked).

### B11. Angle source in the original runs — INCONCLUSIVE for N2; confounded on Fe2S2

N2: MP2 against en-csf ×1.04 (q 0.84); uniform π/4 ×4.35. Fe2S2: MP2 ×2.54, EN with the aufbau reference ×125, but the Fe2S2 MP2
rows use FFP, ROHF or `broken` orbital energies (C1). Unchecked: not in the stored table. Seed-paired N2 comparison with the
self-row cap: `docs/solved/2026-09-30_paired_allocation_mp2_vs_en_csf_vs_uniform.md`.

### B12. AVO (variationally optimized pair angles) — FAILED to justify its cost (narrow test)

Tried only in small N2 windows: no noticeable difference. Code remains and is tested (`main.ucsfs_from_avo`, `avo_utils.py`), off
in every grid. Evidence: `investigations-2026-09-30:docs/current_rough_draft.tex` (unchecked).

### B13. Other rules for psi_ref's own angles (raw, MP2 amplitude, E0-shifted denominators) — FAILED

The 25 pairs of psi_ref's CSF at N2 2.50 Å, pre-registered rule (a singlet in every seed from 1e5, and beating the π/4 cap beyond
the seed spread at 1e6 and 1e7). No rule passes; the cap stays. Evidence: `docs/solved/2026-09-29_psi_ref_self_row_rule_study.md`.

### B14. EN-CSF discarded (θ = 0) rows set the N2 2.50 Å ceiling — NOT PURSUED (control not run)

Saddle point: 98 of 194 discarded rows hold 88 % of the FCI weight the en-csf support misses, a 0.71 mHa infinite-shot ceiling
(adaptive en-csf at 1e7: 0.82 mHa). N2 (10e,14o) 2.50 Å: adding the SDs of draw probability 0 lowers the 1e7 error 5.75 → 2.47
mHa. Cause (measured): the donor table comes from one canonical placement (`l_pair_ex=False`). Test: `--supplement_en_by_mp2`
or donors from all placements (never run). psi_0-referenced angles leave almost no zero row (B16). Evidence: `docs/solved/PT_angle_investigation_review/CONSOLIDATED_REVIEW.md` A1;
`docs/solved/2026-10-18_psi0_referenced_angles.md` §2.

### B15. Capping only psi_ref's own angles at π/4 — SUPERSEDED (2026-10-20)

Other angles stayed free to π/2 (N2 14o: 7 / 67 / 122 above π/4 at 1.10 / 1.50 / 2.50 Å). Capping every angle lowered the
targeted N2 14o error before rotation at 1e7 ×0.56 / 0.54 / 0.91, one replicate, 0-5 % more SDs. The cap is an empirical
regularizer, not a first-order bound. Evidence: O-31; psi_0 page (B14) §7.3.

### B16. EN-CSF angles referenced to the previous round's psi_0 — INCONCLUSIVE as a gain; adopted

N2 (10e,14o), admission, targeting, one replicate. After rotation at 1e7: ×0.87 / 0.80 / 1.05 against the cap-all control
(1.10 / 1.50 / 2.50 Å); with uniform allocation worse than the cap alone at 1.50 Å. The sets are 4-32 % larger at equal shots.
Cause (hypothesis): part of the gain is the larger set; every rotation is unconverged, and at 2.50 Å the gap is the size of the
unconverged remainder. Test: replicates, matched dimension, a converged rotation. Admission now requires these angles.
Evidence: `docs/solved/2026-10-18_psi0_referenced_angles.md` §7.3-7.5.

### B17. The exact π/4 cap on every angle, on Fe2S2 — INCONCLUSIVE; the current studies pass π/5

At π/4 whole configurations of Fe2S2 UCSFs get zero amplitude by exact cancellation between rotation routes (O-36): 1.04e-3 of
the FCI weight and 0.245 of the 0.459 mHa at R = 3, 1e7. A frozen-allocation screen (one replicate) gives 0.212-0.237 mHa for
random caps in 0.6-1.4 × π/4, 0.214-0.215 for fixed 0.9 × π/4, 0.283-0.287 uncapped. Test: real runs of those caps (never run); π/5 removes
the cancellations (B18). Evidence: `docs/solved/2026-10-30_why_hci_is_smaller.md` §3.6, §5.5;
git cf8677c80 `experiments/but_why_2026-10-29/followup_2026-10-30/cap_variants.py`.

### B18. Choosing the UCSF pair order to lower the error — FAILED under π/5

- **Regime.** R = 3, PT allocation, admission at 1e-3 Ha, targeting; N2 and Fe2S2 (10e,10o) 5 replicates, N2 (10e,14o) 3;
  orders R0, diagonal gap, 2D and 3D subspace, Fermi distance, random (5 seeds).
- **Result.** Paired at 1e6-1e7 every cheap order is ×0.985-1.038 of R0, none consistently better; one random order reaches
  ×1.18-1.23 (N2 10o 1.50 Å). The aim, equal accuracy at lower cost, is met: Fermi distance is the default.
- **Cause (measured).** At π/4 the order matters (diagonal gap ×0.53 on Fe2S2) through the cancellations of O-36; π/5 removes them.
- **Test.** Uncapped angles, or budgets below 1e6. **Evidence.** `docs/solved/2026-11-16_order_of_pair_excitations_in_ucsfs.md` §6, §8.

### B19. θ = 0 instead of a borrowed angle where c1 ≠ 0 and c2 = 0 — FAILED per shot at 1.10 and 1.50 Å; a tie at equal dimension

- **Regime (2026-12-22).** N2 (10e,10o), the SQuAD runs of the grid (exact PT, b = 1e4, admission at 1e-3 Ha, ε1 = 1e-12 Ha,
  π/5, Fermi order, spin penalty 0.2 Ha), 7 paired seeds per geometry. θ = 0 on every row with c1 ≠ 0 and c2 = 0; borrowing
  kept where c1 = 0. The donor tier holds 25 / 15 / 17 % of these runs' angles.
- **Result.** At the end of the runs, with the same shots within 4 %: ×1.28 / 1.27 / 1.01 (1.10 / 1.50 / 2.50 Å; paired t
  2.7 / 2.3 / 0.3; θ = 0 worse in 6, 5, 2 of 7 seeds). At equal dimension ×0.92 / 0.90 / 0.92. The current rule stays.
- **Cause.** The partner of a c2 = 0 row is reached only through that row, so θ = 0 removes it from the support (measured on
  the September arm-F tables: 2.0e-4 / 4.4e-3 / 7.8e-2 of the FCI weight); the same shots find fewer determinants (final
  dimension 5,437 against 5,931 at 1.10 Å). The borrowed value is the second-order ratio t_ia; it tracks FCI at 1.10 Å and
  is no closer than zero at 1.50 and 2.50 Å.
- **Test.** N2 (10e,14o), where 4-7 % of the angles borrow (not run); the two-route second-order ratio as a third arm.
- **Evidence.** local `experiments/supervisor_questions_2026-12-22/` (`borrow_test.csv`, `analyse_borrow.py`, README);
  local `experiments/pt_angle_notes_update_2026-12-21/` (derivation and the comparison with FCI).

---

## C. Orbital energies, orbitals and frames

### C1. MP2 orbital-energy sources for Fe2S2

- **`broken` (closed-shell Fock diagonal) — FAILED.** Every run ends on the S = 5 eigenstate, 15.777 mHa above FCI, no spread
  (O-3). It was still the Fe2S2 MP2 denominator of the re-runs.
- **FCI generalized-Fock proxy (`recompute`) — FAILED, removed.** About 87 % sign agreement with a real sidecar, amplitudes off
  6-9×, at the cost of an FCI (`fcidump_orbene.py` docstring).
- **FFP CASSCF energies — SUPERSEDED by policy.** They need the correlated 1-RDM; a fairness rule, not a performance result
  (`docs/reference/mp2_orbital_energy_policy.md`).
- **ROHF(S = 5) — NOT PURSUED.** Fold against FFP 0.99 (q 0.87; unchecked).

### C2. Orbital frames rotated to concentrate weight in low seniority — INCONCLUSIVE

Original runs: DMRG frame against HF on N2 1.03 (q 0.83); against CASSCF on Fe2S2 1.23 (q 0.03) (unchecked). Cause (measured):
the rotation objective does not concentrate seniority: at N2 1.50 Å it lowers the commutator cost 24 % while ⟨Ω⟩ grows ×4.9. The
N2 rotations start from `HF_other_pi_mixing`, not the `HF` frame they were compared with. Test: the orbital-objective comparison
in `docs/unsolved/README.md`. Evidence: `docs/unsolved/extensions_and_future_plans/2026-10-08_orbital_rotation_objective.md`.

### C3. Orbital rotation after sampling — a gain, not a negative result

Original-runs table: ×0.88 (N2 HF frame), ×0.92 (N2 DMRG frame), ×0.30 (Fe2S2, 5 pairs). Listed because `analytical` gradients
can reach a worse local minimum than `fd` (`--rotation_gradient_method`), and an unconverged rotation depends on SD order (O-37).

### C4. `--freeze_orbitals` CCSD for the Fe2S2 UCJ baseline — FAILED; SUPERSEDED

Non-physical for this system; an RHF re-optimized inside the active space was used, and UCJ states are now rotated into the input
basis (`sqdlab/prepare_ucj.py`). The flag is in `hamiltonians/make_fcidump_and_ccsd.py`. Evidence:
`investigations-2026-09-30:docs/ucj_original_basis.md` (unchecked).

### C5. Damped CCSD retries at N2 2.50 Å — FAILED

On a divergent case they converged to a worse amplitude set (`1d0c236b`); `run_ccsd` warns and does not retry
(`hamiltonians/make_fcidump_and_ccsd.py`).

### C6. RHF-CCSD UCJ as the Fe2S2 baseline — FAILED in the CASSCF basis

- **Result.** |⟨FCI|UCJ⟩|² = 4e-8 to 1.4e-7 with the antiferromagnetic ground state; the seniority-10 sector (91 % of the FCI
  weight) gets 0.4-0.7 % of the probability; 130-170 mHa at 1e4 SDs. `input` on the CASSCF dump is no reference (all 10 electrons
  on one Fe, inverted Fock gap). Broken-symmetry UHF + UCCSD into a spin-unbalanced UCJ works (2.0-2.8 mHa at 1e3-1e4 SDs).
- **Cause (measured).** The CCSD parameters, not the closed-shell ansatz: the RHF SD is nearly orthogonal to the AF state
  (6e-9) and CCSD-seeded layers do not rotate it into the covalent manifold, while an energy-optimized reps = 2 UCJ reaches
  22 mHa at 3,200 SDs. Ruled out: CCSD convergence, MP2 amplitudes, `reps` (10-20 %).
- **Status.** The current Fe2S2 study runs UCJ-SQD in the re-optimized RHF basis
  (`studies/fe2s2_10o_rounds_and_shots_decided_during_the_run_grid.toml`); the page still calls its decisions open. O-71 open.
- **Evidence.** `docs/solved/2026-10-02_ucj_support_and_preparation_report.md` §7, §9.

---

## D. Subspace construction and post-processing

### D1. Seniority sets by chemical intuition (Fe2S2 {8,10}, {6,8,10}) — FAILED to reach chemical accuracy

Against all sectors: {6,8,10} ×1.63, {8,10} ×13.2 (original-runs table; re-runs ×1.81, ×16.1); {8,10} saturates at 3.29 mHa.
Cause (measured): the space's own floor (lowest singlet of H projected on the sectors) is 3.34 / 3.29 mHa for {8,10} (CASSCF /
DMRG frame) and 0.16 / 0.19 mHa for {6,8,10}, which can reach chemical accuracy. At (22e,16o): {10} 46.9, {8,10} 3.25, {6,8,10}
0.10 mHa; seniority ≤ 8 gives 157 mHa because w(Ω = 10) = 0.91. Evidence: `hamiltonians/Fe2S2/FFP/gs_seniority_fe2s2.ipynb` (unchecked).

### D2. Spin splitting (α × β product space) — NOT PURSUED for the method

It always lowers the energy but inflates the dimension, much more for QSENSE than for UCJ; the method's numbers exclude it. UCJ-SQD
baselines use it (`split_spins = [true]` in the current studies). Evidence: `investigations-2026-09-30:docs/current_rough_draft.tex`
(unchecked).

### D3. Spin completion between rounds (`--enrich_between_rounds`) — MIXED; does not fix the 2.50 Å spin problem

It makes each psi_0 spin-pure, not a singlet. Re-runs, R = 9: Fe2S2 0.84 (8 of 10, p 0.0098), W = 3 0.79 (9 of 10); by scorer
(re-runs table) exact PT 0.728, loo 0.852, Good-Turing 0.953. N2 1.07 (p 0.67). At N2 2.50 Å, 1e4-1e5 it worsens the spin trap
(wrong-spin runs of 30 at R = 3: 10 off, 21 on). H2O final-stage completion 0.995. Cause: not established. Evidence: re-runs
table; A1's handoff.

### D4. Uniform sampling of all SDs — a control, not an approach

Kept so controls are not mistaken for abandoned methods. H2O {0,2} against {0,2,4}: fold 136 (original-runs table). Evidence:
`investigations-2026-09-30:experiments/ad_hoc_notebooks/negative_control.ipynb`.

### D5. N2 (10e,14o) with a CSF window: a 35-40 mHa floor — explained; lifted by window 0-13 with the CSF-span screen

- **Result.** Windows 0-9 and 2-11 plateau at 35-40 mHa from 1e6 shots. Window 2-13 has a lower unrotated floor but, after
  rotation at 1e7, 34.5 / 34.6 / 33.7 mHa against 24.0 / 37.6 / 40.9 for 0-9 (1.10 / 1.50 / 2.50 Å).
- **Cause (measured).** The window confines open shells; the sampler gets within about 1 mHa of the best state the window allows.
  Dimension and the rotation cap were ruled out.
- **Fix.** Window 0-13 with the CSF-span screen at 1e-12 (`--csf_span_weight_threshold`, `cfc93f0a`): floor 0.045 / 0.047 /
  0.229 mHa; exact PT 0.54 / 1.09 / 3.58 mHa at 1e7 after rotation (one replicate); HCI 8-19× smaller at equal error. O-21.
- **Evidence.** `437cf4b8d:docs/solved/2026-10-06_n2_14o_window_floor_and_sector_growth.md`, Parts 1, 5, 6.

### D6. Fe2S2 (22e,16o) with an orbital window or a seniority cap — FAILED to reach chemical accuracy

Floors against each carve's own FCI, CASCI / CASSCF carve (mHa): 10, 12, 14 least-occupied natural orbitals 113 / 95, 82 / 71,
23 / 22; all 16 orbitals at seniority ≤ 8 8.7 / 6.9; the localized Fe 3d window 470 (CASCI). Only all 16 orbitals at every
seniority (30,827 states) is exact. The CASCI carve is 141.5 mHa above the (30e,20o) DMRG; the CASSCF carve 9.9 mHa. Cause
(measured): every Fe 3d orbital is singly occupied with probability 0.8-0.99. Evidence:
`experiments/fe2s2_22e16o_windows_2026-10-09/window_floors.csv` (local only); `docs/unsolved/README.md` #10.

### D7. Sector admission on Fe2S2 without spin targeting — FAILED (spin trap); resolved by targeting

Untargeted, every arm stays on the seed UCSF (252 SDs, 15.78 mHa): psi_0 is the S = 5 state, an exact eigenstate that couples to
no configuration with a pair. Targeted: 15.78 → 0.22 mHa. Every untargeted Fe2S2 admission number is trapped. Evidence: A18's README.

### D8. N2 (10e,10o) with a global seniority cap at 6 — FAILED (it set the energy floor)

The lowest root on all SDs of seniority ≤ 6 is 0.340 / 0.163 mHa above FCI at 1.50 / 2.50 Å; adding seniority 8 and 10 gives
0.0004 / 0.0005 mHa. Uncapped (1e7, R = 3, 3 paired replicates, before rotation): 0.451-0.465 → 0.118-0.142 mHa (1.50 Å),
0.555-0.609 → 0.401-0.454 mHa (2.50 Å), 8-17 % more SDs. The cap is a small part of the size gap to HCI (about 5-10 % at 1.50 Å,
extrapolated). Evidence: `docs/solved/2026-10-30_why_hci_is_smaller.md` §5.1.

### D9. "Better SDs than HCI at matched dimension" — FAILED in the tested scope

All 70 cells of N2 and Fe2S2 (10e,10o), 1e4-1e7, R = 3 and 5, noiseless: 0 of 70 beat spin-closed HCI; N2 0 of 46 beat anything
(28 of 34 capped N2 cells are decided by the cap's floor, D8). Fe2S2 wins only against HCI that is not spin-closed and is
spin-broken (⟨S²⟩ ≈ 1.5). Test: beat every rival, spin-closed HCI included, in every replicate. Evidence:
git cf8677c80 `experiments/but_why_2026-10-29/followup_2026-10-30/matched_dimension_deep.py`;
`docs/solved/2026-10-30_why_hci_is_smaller_than_qsense_report.md` §5.9.

### D10. Sampling from the FCI state, or FCI projected on each sector — FAILED to beat spin-closed HCI (upper-bound test)

- **Regime.** N2 (10e,10o) 1.50 / 2.50 Å uncapped and Fe2S2 (10e,10o); R = 3, 5; 3 replicates; noiseless; every arm knows FCI.
- **Result** (R = 3, before rotation, N2 1.50 / N2 2.50 / Fe2S2). Better states cut the error (QSENSE / projected FCI at 1e7,
  both adaptive: 4.0 / 16 / 2.2) but barely the size (SDs at QSENSE's error: 1.04 / 1.27 / 1.34). FCI state over spin-closed
  HCI at equal error: 1.06 and 1.14 SDs on N2. Fe2S2 gives no claim.
- **Cause (measured).** N2 is limited by allocation, Fe2S2 by the admitted sectors. Only water-filling on e_C/|C| per spatial
  configuration, chosen with FCI, beats N2 HCI (889 and 898 SDs against 1,023 and 1,502): selection by another name.
- **Test.** A preparation that needs no FCI and gives nearly flat shot shares over the configurations it keeps.
- **Evidence.** `experiments/sampling_from_fci_and_sector_projected_fci_2026-10-30/README.md`;
  `experiments/optimizing_sampling_wave_functions_with_fci_2026-10-31/`.

### D11. Generators that pick which pool labels admission scores — SUPERSEDED (2026-11-17); bounded draws FAILED

N2 10o and 14o, one seed. A heat-bath screen (1e-4 Ha) and term masks admitted exactly the baseline's labels in 54 of 54 runs;
bounded random draws lost labels (recall 0.17-0.46 at 14o 2.50 Å). The method now builds a sector's state when H psi_0 on the
single and double excitations of the sampled SDs reaches it, with no pool (`afa5079b9`). Kept: integral files carry
symmetry-forbidden integrals as noise (up to 1.9e-7 Ha at 14o 2.50 Å), far below the 1e-3 Ha admission threshold.
Evidence: `437cf4b8d:docs/solved/2026-10-15_candidate_proposals_offline.md`; `experiments/candidate_proposals/` (local only).

---

## E. Tooling approaches abandoned

| approach | label | evidence |
|---|---|---|
| ThreadPoolExecutor for sweeps | SUPERSEDED | 1.73× against 6.11× with joblib-loky (`a2e14989`) |
| Nested multiprocessing in pair selection | FAILED (deadlock) | `select_ia_pairs_parallel.py` docstring |
| PyCI sparse Hamiltonian for the 14o FCI | FAILED (4,008,004 SDs, 109 GB) | `sqdlab/references.py`: PySCF `direct_spin1` above 1e6 SDs |
| `--nparal 15` warm-up at 14o | FAILED (deadlock, twice) | studies use `cores = 6`; O-19 |
| SZ-mode DMRG for 2.50 Å references | FAILED (quintet or septet up to D = 256) | `docs/unsolved/pt_angles_reference_choice.md` §2.3 |
| `fix_spin_` penalties for S > 0 | FAILED ("unphysical results") | `investigations-2026-09-30:docs/n2_stretched_spin_and_mp2_handoff.md` §3 |
| 800-page "atlas" report | SUPERSEDED | `investigations-2026-09-30:sqdlab/PLAN.md` |

## Superseded or removed approaches

| id | approach | why it is gone | evidence |
|---|---|---|---|
| A12 | scorers `product_space_en`, `string_novelty`, `diagonal`, single `en_bandit` | removed as useless, no measurement recorded (`8aa8a0a7`, `ce8462eb`, `0e80a8aa`); names kept for `--read_only` | `main.py`, `--adaptive_sampling_scorer` help |
| A14 | `--exploration` as a uniform slice of every round | defect (R-43): spread over rounds, never tested more round-1 exploration; accepts only 0 since 2026-10-07 | `docs/investigations/README.md` (exploration share) |
| B8 | donor table with `l_pair_ex=True` | angles borrowed from placements outside the sampled space; reverted `d5f0eabf`; energy untested | `docs/unsolved/pt_angles_reference_choice.md` §8 |
| B9 | `--supplement_en_by_mp2` as default | opt-in since `447ad428`, never physically motivated; kept to reproduce old runs; never compared | `main.py` |
| B10 | `--theta_ref_hf` | same output as `--theta_ref_seniority 0` for canonical-HF orbitals after `d5f0eabf` | `main.py`; `test_suite/test_theta_ref_determinant.py` at `3f90238c6` |
| E | round-score metrics (Gini, Spearman), method × shots heat map | dropped by decision, never measured | `investigations-2026-09-30:sqdlab/PLAN.md` |

## Open questions

The former section F is dropped: its items are in `docs/unsolved/README.md` (#1-#12) and the bug ledger; the shot-free metric
(FCI weight of the top-K SDs) is in `docs/unsolved/pt_angles_reference_choice.md` §5. The H2O re-runs
(`studies/old_adhoc_and_neg/h2o_important_reruns.toml`) were declared and never launched.
