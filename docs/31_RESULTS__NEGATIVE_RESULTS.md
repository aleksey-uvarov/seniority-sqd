# Negative, inconclusive and abandoned results

Snapshot: written 2026-09-29, updated 2026-09-30 for `main` (B5, B13 and the caveats), updated 2026-10-06 with the re-runs
(2026-10-01 to 03) and the investigations of 2026-10-02 to 06 (A1, A5, A7, A8, A10, A14, A15, B4, B14, C6, D3, D5, E, F), updated
2026-10-22 with the sector-admission, spin-targeting and psi_0-angle work of 2026-10-09 to 21 (A16-A19, B15, B16, D6, D7; caveats 3
and 6, B14 and C2), updated 2026-10-30 with the HCI comparison (B17, D8, D9), updated 2026-11-17 with the pair-order study (B18). Sources: `docs/`,
`docs/current_rough_draft.tex`, notebooks, `experiments/`, `results/` (sqdlab report regenerated from existing data),
code comments and git history. Every number is quoted from the file named next to it; nothing was re-run for this
document. Paths marked † live on the tag `investigations-2026-09-30`; solved investigations have one page each in
`docs/solved/`, open ones in `docs/unsolved/`.

## Labels

| label | used when |
|---|---|
| **FAILED** | tested, and in the tested scope it did worse than, or no better than, the baseline it was meant to beat |
| **INCONCLUSIVE** | tested, but the evidence is mixed, underpowered, confounded, or not yet analysed |
| **SUPERSEDED** | replaced by a newer implementation or policy; the replacement, not a performance test, ended it |
| **NOT PURSUED** | proposed, derived or prototyped, then set aside without a performance test |

A FAILED label is a statement about the configurations that were run, not proof that the idea cannot work. Each
entry lists its scope and what would be needed to reopen it.

### Caveats that apply to almost all numbers below

1. **Random UCSF pair order.** Before the determinism fix (in effect from 2026-09-25, `970c2eaa`) every UCSF was one random draw
   of the pair order (`docs/21_CODE__BUG_LEDGER.md` R-1). The `results/<system>/previous_data/` reports come from such data; the
   re-runs (`results/{n2,fe2s2}/important_reruns/`, run 2026-10-01 to 03) are after the gauge fix, the UCSF-order fix and the psi_ref
   self-row cap, with per-state seeding. Entries updated 2026-10-06 say which data they quote.
2. **Code regimes.** `en`/`en_bandit_loo` results before 2026-09-14 used the wrong determinant phase (R-2);
   `docs/adaptive_scorer_gauge_and_floors.md` §6 defines regimes A/B/C.
3. **Spin.** Before 2026-10-15 no diagonalization targeted spin (O-2), and the re-runs are untargeted: several conditions end on
   high-spin states (N2 2.50 Å en-csf; Fe2S2 `broken` MP2), and wrong-spin rows are included in every statistic. Singlet targeting
   (`--enforce_spin_symmetry`) exists since 2026-10-15; the entries below say when their runs used it. Everything known is in
   `docs/unsolved/spin_targeting_and_spin_traps.md`.
4. **Replicates.** Most cells of the previous data have 1–5 replicates (re-runs: N2 5 per geometry; Fe2S2 10 for EN-CSF, 5 for MP2); the pilot power analysis (`results/<system>/power/power_table.md`)
   exists because many planned contrasts are underpowered.
5. **Folds** in `results/<system>/csv/ablation_tests.csv` are geometric means of error(level)/error(reference);
   above 1 means the level is worse.
6. **Angle rule.** Runs before 2026-10-20 capped only psi_ref's own en-csf angles at π/4; since then every en-csf angle is capped
   (bug ledger O-31). Entries from A16 on say which rule their runs used.

---

## A. Adaptive shot allocation

### A1. Oracle-free "deflated PT" scorer (`en_bandit_loo`) versus uniform sampling — FAILED

- **Tried.** Estimate each state's per-shot energy gain from its own samples
  (`utils_sample_reallocation_optimized.make_en_bandit_loo_scorer`), reallocate shots proportionally.
- **Evidence.** Fe2S2, 5 replicates, geometric-mean |ΔE| (mHa): EN_CSF uniform 0.292, `en` 0.244, loo 0.542
  (1.85× uniform); FFP 2.687 / 1.203 / 2.961; ROHF5 2.750 / 1.308 / 3.470
  (`docs/old_investigations/adaptive_scorer_investigation_handoff.md`†, "The anomaly"). After the phase fix (regime C) "`loo` loses in
  every cell and regime" (`docs/adaptive_scorer_gauge_and_floors.md` §6). N2 1.10 Å reproduces the failure
  (`notebooks/n2_1_10_adaptive_scorer_investigation.ipynb`†). Current report: loo/en fold 1.22 (N2, q=0.0016),
  2.81 (Fe2S2, n=5), 7.9 (H2O) (`results/*/csv/ablation_tests.csv`, `adaptive_scorers`).
- **Mechanism (measured).** Scores persist (Spearman 0.74), so the estimator is confidently wrong, not noisy; zero
  is an absorbing state; after the fix the score ∝ c_d²/(1−c_d²) concentrates shots on few states
  (`…gauge_and_floors.md` §6, "Why `loo` collapses faster after the fix").
- **Scope.** β=0, exploration=0, adaptation=1.0, W∈{1,3}, R∈{3,9}. The bar is uniform, not `en`: the oracle reads
  the full unseen distribution, which hardware never provides (`…investigation_handoff.md`, "Do not redo").
- **Re-runs (2026-10-01 to 03, after every fix; block not re-run).** Fe2S2: uniform sampling beats both MLE and Good-Turing deflated
  PT at every R (bandit/uniform error 1.2–2.3); only exact PT beats uniform (0.47–0.55) (`docs/solved/handoff_2026-10-03_rounds_check_and_next_sweeps.md`,
  Outcome). N2: every adaptive scorer beats uniform (`docs/manuscript_outdated_items.md`, "New results"). So the label holds for
  Fe2S2 and not for N2.
- **Reopen with.** An estimator that is not zero after an unfunded round, or a nonzero exploration floor (A6, A7). Opened
  2026-10-06 as the Good-UCB scorer (`docs/unsolved/extensions_and_future_plans/2026-10-06_en_bandit_goodturing_ucb.md`, pre-registered, not implemented).

### A2. Oracle-free block leave-out scorer (`en_bandit_block`) versus uniform — FAILED

- **Evidence.** Fe2S2 EN_CSF 0.411 vs uniform 0.292 mHa (1.41×), FFP/ROHF5 1.10×/1.13×
  (`docs/old_investigations/adaptive_scorer_investigation_handoff.md`†); round-9 zero-score fraction 99.6%; allocation oscillates
  between 3.9 and 512 effective states. Report: block/en fold 1.33 (N2), 2.12 (Fe2S2), 7.6 (H2O).
- **Mechanism.** The leave-out energy lift of a 1–10 determinant batch is ~1e-13 Ha at any tolerance
  (table 1b of the same doc): the signal does not exist at double precision at that granularity.
- **Caveat.** EN_CSF block data are still regime A (not re-run; user declined, memory note of 2026-09-15).
- **Reopen with.** Aggregating the lift over larger batches or several rounds (proposed, not implemented).

### A3. Tightening the eigensolver tolerance to rescue loo/block — FAILED (hypothesis refuted)

- **Evidence.** Round-9 zero-score fraction identical at tol 1e-8/1e-10/1e-12 (loo 0.9844, block 0.9961); energies
  agree to 8+ decimals (`docs/old_investigations/adaptive_scorer_investigation_handoff.md`†, Result 1). The "round-off floor" it was
  meant to fix was actually the phase bug (R-2), so the conclusion "tolerance is not the problem" stands with a
  different cause (`…gauge_and_floors.md` §1).
- **Note.** The three tight-tolerance cells are one run repeated, not independent evidence (§6 Caveats).

### A4. Loosening the tolerance (1e-4 interior rounds) to save time — FAILED for rotation runs; SUPERSEDED otherwise

- 3/24 configs at 1e-4/1e-6 hit the rotation routine's variational `AssertionError`; cost saving 753 s → 494 s
  (`…investigation_handoff.md`, Result 3). The coarse/fine schedule itself (1e-4 interior, 1e-8 final, `0e80a8aa`)
  was replaced by one tolerance for all rounds (`ce8462eb`) and "had no measurable effect on en/loo" (A→B null,
  `…gauge_and_floors.md` §6).

### A5. More adaptive rounds for oracle-free scorers — FAILED; for the oracle — mixed

- **Evidence.** loo 9-round/3-round error ratio 1.60, `en` 0.85 (`…investigation_handoff.md`). Draft: "more rounds
  improve performance for the exact scorer, and worsen performance for the approximated scorers"
  (`docs/current_rough_draft.tex:1896`). Report interaction folds (R=9 vs 3): loo 1.45 / block 1.61 (N2),
  2.04 / 1.29 (Fe2S2); main effect for `en` 0.87 (N2), 0.69 (Fe2S2) (`ablation_tests.csv`, `rounds_by_scorer`).
- **Counter-evidence for the oracle.** At N2 2.50 Å, R=27, even the oracle degrades ~12× vs R=3
  (`docs/current_rough_draft.tex:1960-1962`); H2O R=27 main-effect folds are not tested (n=9, NaN p).
- **Explanation offered (not tested).** Per-round batch N/(RS) shrinks, so the Ritz reference and the estimator
  both degrade (`docs/current_rough_draft.tex`, "Rounds help the oracle but hurt the oracle-free scorers").
- **Re-runs and the rounds check (2026-10-03).** Not a bug: shots per round add up, seeds are shared as intended, and uniform
  sampling is flat in R. At exploration 0, R = 9 and 12 are worse than R = 3 for both bandit scorers in both systems and for exact
  PT on N2 (exact PT on Fe2S2: better, fold 0.86); R = 9 sits on or below the R = 3 error-against-dimension curve, so the loss is a
  smaller subspace. Causes: only round 1 is uniform (1/R of the budget); the MLE absorbing zero leaves 2–8 funded states in late
  rounds; the N2 2.50 Å spin trap below ~16k determinants.
- **Round 1 held fixed (2026-10-04/05).** With 1/3 of the budget uniform in round 1 at R = 9 (round 1 identical to R = 3), R = 9 beats
  R = 3 on Fe2S2 (exact PT 0.867, Good-Turing 0.703, q 0.008) and shows no detectable difference on N2 (1.055, 1.035); pooled 0.903,
  p 0.020, Fe2S2-driven, confirmation not independent (`docs/solved/2026-10-04_exploration_share.md`). Whether this becomes
  the headline is the owner's decision (open).
- **Label now.** EXPLAINED for e = 0; mixed (Fe2S2 gain, N2 null) with round 1 fixed.

### A6. UCB exploration bonus (β > 0) — FAILED

- **Evidence.** Every β ∈ {0.5, 1, √2, 2} gives numerically identical error, ~2× worse than β=0; the bonus
  (~1e-2–1e-1) swamps the per-shot reward (~1e-6 Ha), so allocation becomes inverse-count spreading
  (`docs/current_rough_draft.tex`, "Bandit exploration bonus (why β=0)"). H2O report: fold 5.58 for all three β
  levels, q=0.0065 (`results/h2o/previous_data/csv/ablation_tests.csv`, `beta`).
- **NOT PURSUED.** A bonus rescaled to the reward (~1e-6) or normalized terms: "not attempted here" (same section).

### A7. Sliding-window length W=3 versus W=1 — INCONCLUSIVE

Evidence conflicts:
- Draft OLS over N2 and Fe2S2: no test significant after BH (best: block, N2 unrotated, fold 0.88, p_BH 0.26)
  (`docs/current_rough_draft.tex`, "Window-size significance model").
- `notebooks/fe2s2_three_bases_comparison.ipynb`†: "W=1 significantly outperforms W=3 at the high round tier, for
  both bandit scorers".
- Commit `447ad428`: widening W helps "by diluting zero rounds" without making either estimator accurate.
- Current report: N2 fold 0.92 (q=0.004, W=3 better); Fe2S2 0.95 (q=0.25); H2O 0.93 (q=0.36).
Data sets, rotations and code regimes differ between these analyses.
- Re-runs (2026-10-03, W = 3 against 1, EN-CSF): N2 MLE better at W = 3 (0.80–0.82 at R = 9/12); Fe2S2 both bandit scorers worse or
  equal (1.0–1.35) (`handoff_2026-10-03_rounds_check_and_next_sweeps.md`, Outcome). Still INCONCLUSIVE: the sign depends on the system.

### A8. Good–Turing singleton scorer (`en_bandit_loo_goodturing`) — INCONCLUSIVE

- **Tried.** Score off determinants seen exactly once over all cumulative draws, to break the absorbing zero
  (`447ad428`).
- **Evidence.** Versus `en_bandit_loo`: Fe2S2 fold 0.65 (win rate 1.0, n=5, p=0.0625)
  (`results/fe2s2/previous_data/csv/ablation_tests.csv`, `good_turing`). In `results/fe2s2/previous_data/csv/cells.csv` its errors are ≈ loo's
  (about 1 mHa at 1e5 shots), while the uniform EN_CSF baseline of a *different* sweep is 0.36 mHa (unrotated); no
  seed-paired comparison against uniform exists.
- **Not run.** The stable-HF N2 Good–Turing ablation (`docs/n2_stretched_spin_and_mp2_handoff.md`† §2).
- **Re-runs.** On Fe2S2, Good-Turing loses to uniform sampling at every R together with MLE (A1). With 1/3 of the budget in round 1,
  R = 9 Good-Turing beats R = 3 on Fe2S2 (0.703, 10 of 10; A5). Its successor is the Good-UCB scorer (A1, "Reopen with").

### A9. `--en_bandit_skip_unfunded` — INCONCLUSIVE

Crossed with window and scorer in the Good–Turing ablation; analysis script
`experiments/Fe2S2_sweep/en_bandit_goodturing_ablation_main_effects.py`†. No written conclusion found; not declared as
an ablation in `studies/fe2s2.toml`.

### A10. Explicit access to state amplitudes in the `en` oracle — FAILED to help (unexpected direction)

- **Tried.** Weight each unseen determinant by its true sampling probability (default) vs equally
  (`ReoptScorerArgs.explicit_access_to_qsense_amplitudes`, `447ad428`).
- **Evidence.** amp_access=True vs False: fold 1.14 (N2, n=31, q=3e-4), 1.37 (Fe2S2, n=7, q=0.027), i.e. the
  privileged weighting did *worse* (`results/*/csv/ablation_tests.csv`, `amplitude_access`). No interpretation is
  written anywhere in the repo; data are pre-determinism-fix.
- **Re-runs confirm it** (`results/{n2,fe2s2}/important_reruns/csv/ablation_tests.csv`, read 2026-10-06): N2 en-csf fold 1.14
  (15 pairs, amplitude access better in 1 of 15, q = 5e-4), N2 MP2 1.29 (0 of 15, q = 5e-4); Fe2S2 en-csf 1.39 (0 of 5, p = 0.0625, the
  smallest possible at 5 pairs; OLS descriptive). Fe2S2 MP2 is degenerate (every run on one energy, O-3). Still no interpretation.
  Exact PT without amplitude access is the headline variant; with access was dropped for new runs from 2026-10-03.

### A11. Energy-based priors in place of adaptation (clairvoyant, exponential, Boltzmann) — SUPERSEDED

- **Tried.** Allocate shots ∝ 1/p* from exact FCI (`--clairvoyant`), then approximate that with fitted models of
  sector energy (`--approx_clairvoyance_exp`, `--approx_clairvoyance_boltzmann`; `83911cf9`).
- **Evidence.** `notebooks/gamma_universality_N2_stretch_v3.ipynb`†: efficiency (extra samples vs optimal) ~9× for the
  2-parameter exponential, ~11× for a DNN, ~35× Boltzmann, ~42× seniority-aware Boltzmann ("higher R² but worse
  allocation").
- **Status.** Replaced by adaptive sampling from 2026-03 (`fe7cfd4c`); all prior modes off in the recorded grids
  (`docs/current_rough_draft.tex:1564-1567`). The clairvoyant branch carries `# didn't work` (`main.py`) with no
  explanation; early clairvoyant results were also affected by the key-mismatch bug R-13. Whether clairvoyant
  allocation beat uniform after the fix is UNKNOWN from the text sources read here
  (`notebooks/partition_sampling_more_real_numerics.ipynb`†, `clairvoyant_vs_oblivious_figures.ipynb`† hold the plots).

### A12. Removed scorers: `product_space_en`, `string_novelty`, `diagonal`, single `en_bandit` — SUPERSEDED

Removed in `8aa8a0a7` ("removed useless scoreres"), `ce8462eb` (`make_diagonal_scorer`) and `0e80a8aa` (split into
loo/block). No measurement recorded in commit messages or docs; the reason beyond "useless" is UNKNOWN. Results
using them remained in older notebooks (`notebooks/plot_n2.py`†, `plot_fe2s2.py`† style entries).

### A13. Two-by-two intruder-safe EN score — NOT PURSUED

Derived and justified in `docs/adaptive_scorer_gauge_and_floors.md` §4; deliberately not implemented to keep
comparability and because intruder frequency was never measured. The measurement needed is spelled out there.

### A14. `--exploration` as a uniform slice of every round — SUPERSEDED (defect)

The exploration budget was split evenly over the rounds instead of spent in round 1, so the 2026-10-04 narrow exploration grid
never tested more initial exploration (bug ledger R-43). Those data were deleted on 2026-10-06; `--exploration_first_round` replaced
the schedule, and on 2026-10-07 `--exploration` was retired (accepts only 0) in favour of `first_round_uniform_frac`, the only
uniform budget (`docs/solved/plan_2026-10-06_unify_first_round_share.md`, implemented on branch `sector-growth`).

### A15. Gradual sector growth (round 1 on a few seniority sectors, then growing) — INCONCLUSIVE

- **Tried.** `--initial_sectors` with `--sector_expansions` and `--sector_step` (branch `sector-growth`), exact PT and
  uniform over the active sectors (`docs/solved/2026-10-06_n2_14o_window_floor_and_sector_growth.md`, Part 2). Since 2026-10-07 the
  mode is `--gradual_sector_growth` with `--initial_sectors` and `--sector_step`; it grows until every built sector is active, so the
  10o two-expansion cap below can no longer happen (`--sector_expansions` is retired).
- **Evidence.** N2 10o (3 replicates): exact PT with growth is worse at R = 3 (1.25–1.34) and neutral at R = 9; the {0} starts were
  capped at Ω = 4 by the two-expansion schedule. N2 14o (1 replicate, window 0-9): the same energy as no growth, in a 2.4–3.3× smaller
  diagonalized space. Growth with uniform allocation beats non-adaptive uniform (0.30–0.36 on 10o). N2 14o, window 2-13 (2026-10-07,
  R = 3, 1 replicate, 1e5–1e7): again the same energy (growth / no growth 0.96–1.00 in 8 of 9 cells; the ninth, 1.27 at 1.10 Å 1e7, is a
  rotation outlier: identical before the rotation) in a 2–7× smaller space, with both arms 0.7–3 mHa above the window floor at 1e7.
  N2 14o, window 0-13 with the CSF-span screen (2026-10-08, ε₁ = 1e-12, R = 3, 1 replicate, 1e5–1e7; floor 0.05–0.23 mHa, so not
  floor-dominated): the same energy at 1e5–1e6 (0.89–1.00), mixed at 1e7 (1.06 / 1.29 / 1.02 at 1.10 / 1.50 / 2.50 Å; the 1.50 Å gap
  is there before the rotation too), in a 0.36–0.79× smaller space, and lower error at equal dimension.
- **Why inconclusive.** The exact-PT scorer floods a newly opened sector (32,796 of 33,333 shots in one round), so "worse at R = 3" is
  confounded with the scorer; the 14o testbed sat on the window floor in windows 0-9 and 2-13 (D5), and in window 0-13 (no floor) one replicate
  cannot separate the arms at 1e7, where they first differ; the approximate scorers cannot be used under growth
  (bug ledger O-17). The owner deleted the 10o study (TOML, runs, `results/n2/sector_growth`, `sector_growth_analysis.py`,
  `sector_growth_tests.csv`) on 2026-10-06; the 10o numbers are quoted from the investigation page.
- **Reopen with.** A deliberately chosen score for unsampled states (Good-UCB), growth that reaches Ω = 6 on 10o (today's rule always
  does) or a {0, 2} start, a 14o testbed whose floor is far below the differences sought (window 2-13 was not: done 2026-10-07, Part 5); the four-arm R = 9
  window-2-13 design (round-1 share 1/9 against 0.3333) is declared and not run.

### A16. Sector admission against the fixed set of all states — FAILED per shot (better at equal dimension)

- **Tried.** `--sector_admission_scorer support_residual_norm` (D_res, Ha²) with `--gradual_sector_growth` as the envelope: from round 2
  a state not yet admitted joins when its residual norm against the previous round's psi_0 exceeds the threshold
  (`docs/solved/2026-10-14_sector_admission_pilot.md`, `docs/solved/2026-10-15_n2_14o_sector_admission.md`).
- **Evidence.** N2 (10e,14o), window 0-13, three replicates, own-row cap, no spin targeting: at D_res > 1e-6 the error matches
  timetable growth (×1.01-1.05 at 1e7) and never beats the fixed set of all states per shot; at equal dimension it is 10-20 % below
  growth and 1.7-3× below the fixed set (14o report, Summary). End to end (2026-10-21, every angle capped, singlet-targeted, one
  replicate): D_res with fixed angles gives ×1.17 / 1.11 / 0.97 the error of every state from round 1 at 1e7 (1.10 / 1.50 / 2.50 Å;
  `docs/unsolved/2026-10-21_experiment_inventory.md` row 29). Fe2S2 (10e,10o): every end-to-end arm is at 0.28-0.54 mHa from 1e5
  shots on, so that system cannot separate admission from the fixed set (row 25).
- **Scope.** Systems where every state can be built and funded. No system whose full state set is too large to sample at the
  budget has been run.
- **Reopen with.** Such a system, compared at equal shots.

### A17. Two-state energy lowering (D_2state) as the admission gate — FAILED

- **Evidence.** N2 (10e,14o): ×1.4-3.5 the error of D_res at the same threshold; one fixed spin coupling per sector captures only
  1-5 % of a high-seniority sector's residual (14o report, Summary). End to end (2026-10-21, every angle capped, singlet-targeted):
  2.0 / 4.8 / 15.7 mHa (fixed angles) and 1.7 / 4.4 / 12.0 mHa (psi_0 angles) at 1e7, ×3.3-4.9 the D_res error (inventory row 28).
  The pilot already kept it out of the headline: it scores the fixed UCSF and undercounts sectors the UCSF fits poorly.
- **Reopen with.** A candidate state that fits a sector's residual (more than one spin coupling per sector).

### A18. A larger uniform round 1 under admission (R = 9, u = 1/3 and 1/2) — FAILED

- **Tried.** `--first_round_uniform_frac` u ∈ {1/9, 1/3, 1/2} at R = 9 with `en_config` and `residual_norm`, D_res > 1e-6 admission,
  singlet targeting, own-row cap; N2 (10e,10o) after the rotation and Fe2S2 {10} unrotated; 1e5-1e7, 3 replicates; readout declared
  before the runs (`experiments/spin_targeted_allocation_scorers_2026-10-16/README.md`, "Round-1 uniform share at R = 9").
- **Evidence.** No gain from a larger round 1. u = 1/2 hurt on Fe2S2 (×1.085-1.105, 0 of 18 pairs better) and at N2 2.50 Å
  (×1.08-1.12, 0 of 18); at 1.10 and 1.50 Å the folds scatter both ways (×0.92-1.08). Verdict there: keep the even round 1. Not
  negative: R = 9 at u = 1/3 against R = 3 (round 1 identical) is ×0.93-0.94 on N2 at 1e6 (17 of 18 pairs better).

### A19. Spin-safe allocation scorers (`en_config`, `residual_norm`) against exact PT — INCONCLUSIVE (no difference where measured)

- **Tried.** Two allocation scorers that cannot go negative when psi_0 is a targeted singlet that is not the bag's lowest root (bug
  ledger O-22).
- **Evidence.** With targeting and D_res > 1e-6 admission, exact PT's denominator guard dropped no candidate in any Fe2S2 {10}, N2 10o
  and N2 14o run, and `en_config` matches `en` within 1 % there (O-22). The gradient (`residual_norm`) equals EN within a few percent
  at N2 1.10 / 1.50 Å and on Fe2S2, and is lower at N2 (10e,10o) 2.50 Å: 0.95 / 0.92 / 0.88 at 1e5 / 1e6 / 1e7, 8 of 9 pairs,
  descriptive (n = 3, budgets share random streams). Only the Fe2S2 {0} stress test reaches the denominator problem, where `en_config`
  helps (0.85 at 1e5) (scorer study README, "Reading").
- **Why inconclusive.** Three replicates, and the budgets of one replicate share random streams.
- **Update 2026-11-23 (the new loop's factorial grid, 7 seeds, highest-scored policy, 252 pairs per system).** The squared residual norm
  over exact PT:
  - 1.00-1.01 in final error, shots and seeds at chemical accuracy;
  - on N2, worse at matched dimension (1.05-1.11) and at matched shots (1.01-1.03), with intervals above 1;
  - 1.00 on [2Fe-2S].
  
  Source: `experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/final_verdicts_2026-11-22/dropping_the_square_of_the_residual_norm.md`.
  Exact PT is never worse, and the owner dropped the square: exact PT allocates, admission is stated on √D_res in Ha, and
  √D_res > 1e-3 Ha gives the same runs as D_res > 1e-6 Ha² in 23 of 23 seed pairs (`docs/unsolved/2026-11-22_final_verdicts_of_the_new_loop.md`,
  section 0). The squared residual norm as an allocation scorer is SUPERSEDED there. The figures no longer draw it (2026-11-24).

### A20. b_max's whole round total to the highest-scored state (new loop, b = 1e4) — FAILED per shot (one seed, descriptive); a misreading of the owner's rule, SUPERSEDED. The owner's rule (only the top state gets b): INCONCLUSIVE, it stops early at ε1 = 1e-5 Ha

- **Misreading (owner, 2026-11-25).** b is the most shots any state gets in a round, so no state may get more than b. This rule
  gave the top state the whole b_max round total: a median of 10-27 b per round, up to 36.5 b. The owner's rule is
  `--shots_per_round_policy fixed_shots_to_highest_scored_state_only` (main.py since 2026-11-25, committed `478fb97d`, token `btop`): the top state gets
  b, no other state gets any, and the round draws b. Its 12 cells ran on 2026-11-25 (see "The owner's rule" below). The Evidence
  bullet is about the misread rule.
- **Tried.** `--all_round_shots_to_highest_scored_state` in a copy of main.py (2026-11-24). The round total is the
  highest-scored rule's ceil(b Σ_i s_i/s_max) from the exact-PT scores, and all of it is drawn from the top-scored state. Settings:
  N2 (10e,10o) at 1.10 / 1.50 / 2.50 Å and [2Fe-2S] (10e,10o); ε1 = 1e-5 Ha; admission √D_res > 1e-3, 3.16e-4 and 1e-4 Ha;
  replicate 1. Compared with the factorial grid's runs of the same seed.
- **Evidence.**
  - Cost: 12-60× exact PT's shots and 37-80 rounds, for the smallest dimension.
  - N2, error after the rotation at 1e-3 Ha: 0.47 / 0.92 / 1.38 mHa, against exact PT's 0.46 / 0.35 / 0.77 (1.10 / 1.50 / 2.50 Å).
  - [2Fe-2S]: stuck at 10,400 determinants and 0.28 mHa at every admission level. The scored arms reach 0.002-0.011 mHa at the two
    lower levels.
  - Cause: only the top state's score falls each round, so Σ s/s_max, and with it the round total, grows (a median of 10-27 b per
    round).
- **Scope.** One seed, one ε1.
- **The owner's rule (2026-11-25; same 12 cells, main.py itself: its working tree at 13:42, which also held the then-uncommitted stop on the estimated error, not given; O-51).** Exactly 1e4 shots to the one top-scored state in all 504 rounds
  after round 1. Every run stops on ε1 early:
  - N2: 636-1,314 determinants (0.12-0.21× exact PT's), 2.4-2.7 mHa after the rotation (exact PT 0.35-0.77), 0.55-2.0× its shots.
    Chemical accuracy is missed at all three geometries.
  - [2Fe-2S]: 10.4k determinants, 0.27-0.28 mHa, 2.0-3.0× exact PT's shots.
  - Per determinant it is at or below the other arms on [2Fe-2S] and at N2 2.50 Å, and above them at 1.10 Å.
  - Cause: one state per round, nearly always a new one (79 of 140 admitted on [2Fe-2S]; 16-35 of 110-126 on N2). A round's
    energy lowering is then one state's contribution, and it falls below ε1 while most admitted states are unsampled.
    On N2 the stopping round re-drew a state sampled before, and found 0-5 new determinants. Exact PT scores the unseen
    determinants, but |c|² draws rarely reach them.
  - Inconclusive because the stop, not the allocation, may be the limit.
- **Not negative.** The residual norm cubed, admitted at the cubed thresholds (the same sectors), is close to exact PT:
  - [2Fe-2S]: 0.82-0.94× its shots at the same or lower error;
  - N2: 0.67-0.86× its dimension and 0.88-1.9× its error at 1e-3 Ha.

  Uniform (b to every admitted state, |c|² draws within each state) is a control: 10-63× exact PT's shots.
- **Reopen with.**
  - The owner's rule at a smaller ε1 (1e-6, 1e-7 Ha; 12 runs each): if the error keeps falling and N2 reaches chemical accuracy,
    the stop is the limit.
  - Replicates 2-7 to judge the cubed scorer.

  Source: `experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/all_round_shots_to_highest_scored_state_and_residual_norm_cubed_2026-11-24/README.md`.

---

## B. Pair-rotation angles and references

### B1. EN-CSF angles at stretched N2 (2.50 Å) — FAILED (wrong spin state)

- **Evidence.** Original Hamiltonian: 89 triplets, 9 quintets, 2 septets out of 100, |⟨SQD|FCI⟩| = 0; stabilized:
  100 septets at 11.75 mHa (`docs/n2_stretched_spin_and_mp2_handoff.md`† TL;DR). Mechanisms measured: Ω=0 starvation
  by over-rotation (π→π* angles ≈1.37 rad) on the original orbitals; an Ω=4 hole from zero (`discarded`) angles on
  stable orbitals (1800 Ω=4 determinants with 13% of the singlet weight never drawable).
- **Scope.** Single-determinant/sector `psi_ref`; no spin targeting (O-2). At 1.10 and 1.50 Å both MP2 and en-csf
  draw ≥ 99.6% of the FCI weight.
- **Reopen with.** Spin targeting, π/4 for degenerate partner rotations, bounded `psi_ref` angles, a better
  reference (handoff "Recommended next steps").

### B2. MP2 angles at 2.50 Å — worked on the saddle-point orbitals "mostly by luck"; FAILED on stable orbitals

Original Hamiltonian: 0.29 mHa, genuine singlet. Stable orbitals: MP2's drawable space also has a triplet ground
state (2.89 mHa, lowest singlet 63.9 mHa) (`docs/n2_stretched_spin_and_mp2_handoff.md`† TL;DR 3 and §4 table).

### B3. Stabilizing the RHF at 2.50 Å — FAILED to improve (made the problem harder)

RHF −253 mHa lower, but active-space FCI +30 mHa higher and the aufbau determinant's FCI weight 0.12 → 0.0001
(`docs/n2_stretched_spin_and_mp2_handoff.md`† TL;DR 4). This fixed a real bug (R-4); as a route to better results it
made them worse. Whether to use RHF or UHF is an open author question (`docs/unsolved/pt_angles_reference_choice.md` §8).

### B4. Lowest-diagonal-energy CSF as reference — FAILED at 2.50 Å

|⟨psi_ref|FCI⟩| = 0.9677 (1.10 Å), 0.8921 (1.50 Å), 0.0017 (2.50 Å, before `d5f0eabf`)
(`docs/old_investigations/en_csf_theta_selfref_investigation_handoff.md`†). Selecting by ⟨H⟩ instead of overlap "fails: the lowest-⟨H⟩
CSF of a sector often has zero weight in the ground state" (`docs/unsolved/pt_angles_reference_choice.md` §4). Alternatives
(overlap with low-D DMRG, per-CSF self-reference, self-consistent reference from SQD rounds) are listed but not
compared on energy (§5 plan, not built).
**Status 2026-10-06.** The angle rule is settled (the π/4 cap, B5, B13), but no general heuristic for choosing `psi_ref` was adopted:
the code takes the lowest-diagonal-energy CSF of the sector `--theta_ref_seniority` (default Ω_max) from the sampled space, and the
studies set that sector by hand (N2 re-runs `thetaref0`, i.e. the HF determinant; Fe2S2 `thetaref10`). Open; the owner may revisit it.

### B5. Oracle FCI angles (upper-bound experiment) — FAILED to beat the perturbative angles where the reference is good

- **Tried.** Replace en-csf angles by angles read off the exact singlet FCI vector, same CSFs and pairs (arms A-F;
  `docs/solved/2026-09-29_oracle_fci_angles_saddle_vs_stable_frames.md`).
- **Evidence** (5 seeds, mHa): at 1.10 Å and 1e7 shots the perturbative angles (A 0.80 ± 0.21) beat oracle raw
  (B 1.56 ± 0.39), cap (C 0.99) and joint (E 1.00). At 2.50 Å the uncapped perturbative arm never reaches the
  singlet, while capping psi_ref's own angles at π/4 (F) does from 1e5 shots (1.33 ± 0.10 at 1e7 vs C 0.81). In the
  stable-RHF frame only the capped oracle reaches the singlet (1e7 shots, 3.95 ± 0.57).
- **Decision.** The angle source is not what limits the energy where the reference is good; the self-row cap went to
  `main` (`d599f783`). The oracle code is archive-only.

### B13. Alternative rules for psi_ref's own angles (raw, MP2 amplitude, E0-shifted denominators) — FAILED

- **Tried.** For the 25 pairs of the sampled CSF that is psi_ref: raw c2, the MP2 amplitude of the same pair, or
  arctan(V/(E_est − E_Φ')) with E_est = E_HF + MP2 or E_FCI, against the π/4 cap; pre-registered decision rule.
- **Evidence.** No rule passes: none gives a singlet in every seed from 1e5 shots at N2 2.50 Å and beats the cap
  beyond the seed spread at 1e6 and 1e7 (`docs/solved/2026-09-29_psi_ref_self_row_rule_study.md`).
- **Decision.** The cap stays; the rule flags are archive-only.

### B14. en-csf discarded (θ = 0) rows set the N2 2.50 Å ceiling — NOT PURSUED (control not run)

The adversarial review of the PT-angle report (`docs/solved/PT_angle_investigation_review/CONSOLIDATED_REVIEW.md` A1): the discarded rows come
from a donor table built from one canonical placement (`l_pair_ex=False`), and they are not a selection rule. Saddle 2.50 Å: 98 of the
194 discarded rows account for 88 % of the FCI weight that the en-csf support misses, which gives a 0.71 mHa infinite-shot ceiling
(adaptive en-csf at 1e7: 0.82 mHa; MP2 0.23, capped oracle 0.25). Stable 2.50 Å: the 191 discarded rows carry 13 % of the FCI weight.
The control (`--supplement_en_by_mp2` or donors from all placements) was never run, and the N2 re-runs ran without it, so the en-csf
against MP2 comparison at 2.50 Å reflects the discard tier as much as the angle values. Fe2S2 at Ω_ref = 10 has no discarded rows. The
owner considers the angle question closed (the cap); this entry records the caveat.
**Update 2026-10-18 to 20.** The blockers audit measured the same mechanism at N2 (10e,14o) 2.50 Å: 1.8e-3 of the FCI weight sits
on determinants with sampling probability exactly 0, reached only through discarded rows; adding them to the 1e7 set lowers the
unrotated error 5.75 → 2.47 mHa (`docs/solved/2026-10-18_psi0_referenced_angles.md` § 2). psi_0-referenced angles leave almost
no row at θ = 0 (B16).

### B6. Three-state (3×3) angle formula — NOT PURSUED

`docs/three_state_theta_alternative.tex`: not a strict generalization of the PT2 ratio, needs an eigenvector
selection rule whose obvious candidates fail in the case of interest, costs 6 H + 3 overlap elements; "the shipped
implementation stays with the PT2 ratio" (numbers from `study_amplitudes/three_state_theta_probe.py`). No SQD run.

### B7. `arctan` compression of seeded donor angles — NOT PURSUED

"Tried first and works numerically, but was explicitly rejected" in favour of the existing π/4 hard cap, for
consistency (`docs/old_investigations/en_csf_theta_selfref_investigation_handoff.md`† §3). No energy comparison.

### B8. Donor table with `l_pair_ex=True` — SUPERSEDED

Gave full pair coverage (6o/6e: 15/15 pairs in every donor sector vs 9/15 at Ω=0 with `False`, `752b740b`), but
borrowed angles from placements outside the sampled space; reverted in `d5f0eabf`. Energy effect "untested"
(`docs/unsolved/pt_angles_reference_choice.md` §8).

### B9. `--supplement_en_by_mp2` (MP2 angle for rows with no EN signal) — SUPERSEDED

Was the implicit default; made opt-in in `447ad428` as "never physically motivated", kept to reproduce old runs
(`main.py`). No performance comparison recorded.

### B10. `--theta_ref_hf` (literal HF determinant as reference) — SUPERSEDED

Identical output to `--theta_ref_seniority 0` for canonical-HF orbitals after `d5f0eabf`; deprecated
(`docs/old_investigations/en_csf_theta_selfref_investigation_handoff.md`†, "Prior sessions").

### B11. Angle source comparison in the pilot data — mixed (INCONCLUSIVE for N2)

Report folds vs en-csf (`results/*/csv/ablation_tests.csv`, `angle_source`, OLS only, no seed pairs; a seed-paired N2
comparison with the self-row cap is in `docs/solved/2026-09-30_paired_allocation_mp2_vs_en_csf_vs_uniform.md`):
- N2: MP2 1.04 (q=0.84, no difference detected); uniform π/4 4.35 (q=3e-5, worse).
- Fe2S2: MP2 2.54 worse (q=1e-11); EN (Aufbau reference) 125× worse (q=1e-20).
The Fe2S2 MP2 rows use FFP/ROHF/broken orbital energies (C1), so "MP2 worse" there is confounded with the
denominator choice.

### B12. AVO (variationally optimized pair angles) — FAILED to justify its cost (narrow test)

"It wasn't worth it … only tested … in smaller active windows on N2 … no noticeable difference"
(`docs/current_rough_draft.tex:1537`). Code remains and is tested (`main.ucsfs_from_avo`, `avo_utils.py`); off in
every recorded grid.

### B15. Capping only psi_ref's own angles at π/4 — SUPERSEDED (2026-10-20)

The rule of 2026-09-29 (B13, bug ledger R-36) left every other direct angle free up to π/2: the cached N2 (10e,14o) closed-shell
angles had 7 / 67 / 122 above π/4 at 1.10 / 1.50 / 2.50 Å (up to 1.56 rad). Capping every angle lowered the spin-targeted N2 14o
error before the rotation ×0.54-0.72 at 1.10 / 1.50 Å and ×0.91 at 2.50 Å, after the rotation ×0.79-1.00 and ×0.97-1.01, with 0-5 %
more determinants; one replicate (bug ledger O-31; `docs/solved/2026-10-18_psi0_referenced_angles.md` § 7.3). Since 2026-10-20 every
en-csf angle is capped, as an empirical regularizer rather than a first-order bound (owner).

### B16. EN-CSF angles referenced to the previous round's psi_0 — INCONCLUSIVE

- **Tried.** Under admission and singlet targeting, each admission round rebuilds the candidate UCSFs with psi_0 as the reference
  (`--en_csf_angle_reference previous_round_psi0`, donors from the round's candidates; psi_0 page § 3).
- **Evidence.** Spin-targeted, one replicate, 1e5-1e7, exact PT (psi_0 page § 7.3). After the 20-step rotation, at 1e7: ×0.79 / 0.63 /
  1.03 against the closed-shell baseline and ×0.87 / 0.80 / 1.05 against the cap-all control (1.10 / 1.50 / 2.50 Å). Before the
  rotation the new reference adds ×0.90 / 0.84 / 0.79 to the cap at 1e7. With uniform allocation it is worse than the cap alone at
  1.50 Å (×1.07-1.23). The psi_0 sets are 4-32 % larger at equal shots, with no matched-dimension comparison. Uncapped psi_0 angles were
  worse than fixed ones (§ 1). The rotation is unconverged in every run, and at 2.50 Å the after-rotation gap is the size of the
  unconverged remainder (§ 7.5). On Fe2S2 no end-to-end arm separates from another (A16).
- **Reopen with.** Replicates, 1e8, a matched-dimension comparison and a converged rotation (psi_0 page § 8).

### B17. Exact π/4 on every EN-CSF angle, on Fe2S2 — INCONCLUSIVE (states and a frozen-allocation screen only for any other cap)

- **Found.** Fe2S2 states have whole configurations of zero amplitude, from exact cancellation between routes through several rotations (bug ledger O-36). They hold 1.04e-3 of the FCI weight and 0.245 of the 0.459 mHa at R = 3, 1e7; adding them gives 14,594 SDs at 0.213 mHa (`docs/unsolved/2026-10-30_why_hci_is_smaller.md` § 3.6, § 5.5).
- **Tried, states only.** Configurations with p < 1e-20 / p < 1e-4 per shot, of 9,850: as run 399 / 994; fixed 0.99 × π/4 33 / 939; fixed 0.9 × π/4 40 / 460; random per angle in 0.99-1 × π/4 0 / 969; in 0.9-1 × π/4 0 / 553 (`experiments/but_why_2026-10-29/followup_2026-10-30/cap_variants.py`, one replicate, angles clipped after the fact).
- **Tried, frozen-allocation screen, energies.** Replicate 2's own sectors, shots and psi_0, round 1 as run, 1e7 (`docs/unsolved/extensions_and_future_plans/pending_experiments.md` entry 5): Fe2S2 0.459-0.460 mHa as run, 0.212-0.237 for random caps in 0.6-1.4, 0.6-1.0 and 0.9-1.0 × π/4, 0.214-0.215 for fixed 0.9 × π/4, 0.283-0.287 with no cap. The floor on all admitted sectors is 0.212. Raw angles: 67.6 % above π/4, 55.4 % above 1.4 × π/4. Random draws can land near a cancellation on a heavy configuration: one draw reached 2.76 mHa at N2 1.50 Å.
- **Reopen with.** A real run of fixed 0.9 × π/4, random 0.6-1.0 × π/4 and random 0.6-1.4 × π/4, on Fe2S2 and N2 10o without the seniority cap (pending entry 5). O-31's gains are from N2 14o; legacy Fe2S2 runs with the cap on psi_ref's rows only are lower at 1e7 and higher at 1e4 (`docs/unsolved/2026-10-30_why_hci_is_smaller_than_qsense_report.md` § 6). It needs a code change and the owner's decision.

### B18. Choosing the UCSF pair order to lower the error — FAILED under π/5 (no order differs from R0 beyond noise)

- **Scope.** R = 3, |c|² draws, PT shot allocation, D_res > 1e-6 admission, spin targeting; N2 (10e,10o) and Fe2S2 (10e,10o)
  5 replicates, N2 (10e,14o) screened 3; orders R0-exact-fast, diagonal gap, 2D-subspace eigenvalue, Fermi distance, random
  (5 seeds), and the dropped R3b / R3b-ψ₀ (`docs/unsolved/2026-11-16_order_of_pair_excitations_in_ucsfs.md` §6, Appendix D).
- **Found.** Paired at 1e6-1e7, every cheap order is ×0.985-1.038 of the reference; no order wins consistently across cells. A
  single random order can be worse (×1.18-1.23 at N2 10o 1.50 Å). The study's aim was the same accuracy at lower cost, which
  the local orders meet; as an accuracy lever the order does nothing under π/5.
- **Not the same under π/4.** There the diagonal gap halves the Fe2S2 error (×0.53) and random seeds reach ×3.0; both are tied
  to the exact cancellations of bug ledger O-36, which π/5 removes.
- **Tried 2026-11-17: the three-dimensional subspace order** (page §8, λ_min on span{ψ_ref or ψ₀, Φ_b, x}, ties by the
  2D-subspace order). N2 (10e,10o) within R0's noise (paired ×1.015, 0.989-1.043); Fe2S2 (10e,10o) worse: ×1.09-1.11 at
  1e4-1e5 and every replicate above R0 at 1e4-1e6, paired ×1.016 (1.002-1.031); 0.203 mHa at 1e7 like every order. It does
  not reopen this entry.
- **Reopen with.** The uncapped angles, or a budget below 1e6 where single cells differ.

---

## C. Orbital energies, orbitals and frames

### C1. MP2 orbital-energy sources for Fe2S2

- **`broken` (closed-shell Fock diagonal)** — FAILED: every run ends on the S=5 eigenstate, 15.777 mHa above FCI,
  zero replicate spread (`docs/sqdlab_analysis_coverage.md`†; bug ledger O-3). Report fold vs FFP 38.2 (q=3e-19).
  It is nonetheless the declared Fe2S2 MP2 denominator for the re-runs, reported as-is (`sqdlab/PLAN.md`†).
- **FCI generalized-Fock proxy (`recompute`)** — FAILED, removed: ~87% sign agreement with a genuine sidecar and
  amplitude scale off 6–9×, at the cost of an FCI (`fcidump_orbene.py` docstring; `b5916a3a`).
- **FFP CASSCF energies / effective-Fock proxy** — SUPERSEDED by policy: forbidden because they need the correlated
  1-RDM (`docs/mp2_orbital_energy_policy.md`). The draft appendix "Motivation for the effective Fock matrix as
  orbital-energy proxy" still argues for it (`docs/current_rough_draft.tex:2241`). This is a fairness decision, not
  a performance result.
- **ROHF(S=5)** — NOT PURSUED further ("tried but not followed up … deprioritized given time constraints",
  `docs/mp2_orbital_energy_policy.md`). Pilot: fold vs FFP 0.99 (q=0.87), no difference detected.

### C2. Orbital frames rotated to concentrate weight in low seniority (FCI- or DMRG-cost) — INCONCLUSIVE

Report: DMRG frame vs HF, N2 fold 1.03 (q=0.83); DMRG vs CASSCF, Fe2S2 1.23 (q=0.03, n=11)
(`ablation_tests.csv`, `orbital_frame`). `notebooks/n2_three_bases_comparison.ipynb`† was written to test whether the
DMRG-rotated basis is behind the FCI-rotated one at 1.50 Å; its OLS conclusion is not in the markdown.
2026-10-08: the rotation's objective itself does not concentrate seniority: at N2 1.50 Å both the DMRG- and FCI-referenced
rotations lower the commutator cost by 24 % while ⟨Ω⟩ grows ×4.9, and the N2 rotations start from `HF_other_pi_mixing`, not the
`HF` frame they are compared with (`docs/unsolved/extensions_and_future_plans/2026-10-08_orbital_rotation_objective.md`).
2026-10-09: FCI natural orbitals as a frame are not a seniority objective either. Fe2S2 (22e,16o) moves from 87 % at seniority 10
(localized orbitals) to 53 % at seniority 4 and 22 % at 0; N2 (10e,14o) barely changes (`docs/unsolved/README.md` #6).

### C3. Post-sampling orbital rotation — modest gain, not a negative result

Fold 0.88 (N2 HF, analytical_max20), 0.92 (N2 DMRG frame), 0.30 (Fe2S2, n=5). Listed only because `analytical` can
converge to a worse local minimum than `fd` on scattered subspaces (`main.py` help for
`--rotation_gradient_method`; `notebooks/n2_dmrg_rotated.ipynb`†).

### C4. `--freeze_orbitals` CCSD for Fe2S2 UCJ — FAILED

"gives nonphysical results for this system"; re-optimized HF inside the active space was used instead (memory note
`project_fe2s2_ucj_sweep`; `experiments/FeS2/UCJ_SQD_CASSF_ROHF_orbenes/PROVENANCE.md`†). The original CASSCF
ordering with a fixed aufbau reference gave −105.32 Ha and 26 determinants at 1e5 shots
(`docs/ucj_original_basis.md`†). Now SUPERSEDED by rotating the UCJ state into the input basis (`sqdlab/prepare_ucj.py`).

### C6. RHF-CCSD UCJ as the Fe2S2 baseline — FAILED (as a baseline; decision open)

From `docs/unsolved/2026-10-02_ucj_support_and_preparation_report.md`:
- The CCSD-seeded spin-balanced UCJ has full support in principle but overlap |<FCI|UCJ>|² = 4e-8 to 1.4e-7 with the antiferromagnetic
  ground state; it gives the covalent seniority-10 sector (91 % of the FCI weight) 0.4–0.7 % of its probability and the Néel pair
  p ~ 1e-14. In the RHF basis: 130–170 mHa at 1e4 determinants.
- `input` on the CASSCF dump is not a reference (Aufbau determinant with all 10 electrons on one Fe, −105.32 Ha, inverted Fock gap,
  T2 ~ 0); the current `input` + CASSCF curve (3.6 → 0.7 Ha) should not be shown.
- `hf` rotated into the CASSCF basis reaches FCI only by covering the whole space; at equal dimension it is worse than uniform random
  determinants beyond a few thousand (49 against 12 mHa at 40,000, non-split).
- Not the cause: CCSD convergence (a converged level-shifted CCSD gives the same errors), MP2 amplitudes, `reps` (10–20 %; best-reps
  selection is therefore 10–20 % optimistic), one optimized layer (overlap 2e-3).
- What works: broken-symmetry UHF + UCCSD into a spin-unbalanced UCJ (overlap 0.18–0.49; 2.0–2.8 mHa at 1e3–1e4 determinants), or an
  energy-optimized reps = 2 spin-balanced UCJ (22 mHa at 3,200 determinants, not converged).
- Which baseline the manuscript uses (options A–D, report §9) is the owner's decision, open. The two code defects found there are fixed
  (bug ledger R-38, R-39).

### C5. Damped CCSD retries at N2 2.50 Å — FAILED

"damped retries on a genuinely divergent case (stretched N2 at 2.50 Å) converged to a *worse* amplitude set"
(`1d0c236b` body); `run_ccsd` now warns instead of retrying.

---

## D. Subspace construction and post-processing

### D1. Seniority restriction by chemical intuition (Fe2S2 {8,10}, {6,8,10}) — FAILED to reach chemical accuracy

{8,10} saturates at 3.29 mHa from 1e6 shots with any round count, with a much smaller subspace
(`docs/current_rough_draft.tex`, Table `fe2s2-round-scaling` and §"Seniority Sectors Restriction from Chemical
Intuition": "did not quite reach chemical accuracy"). Report folds vs all sectors: {6,8,10} 1.63, {8,10} 13.2
(`ablation_tests.csv`, `seniority_set`). The trade-off is accuracy against dimension; the dimension side is favourable.
Exact floors (2026-10-08, `hamiltonians/Fe2S2/FFP/gs_seniority_fe2s2.ipynb`, lowest singlet of H projected onto the sectors): {8,10}
3.34 mHa (CASSCF frame) / 3.29 mHa (DMRG-rotated frame), so the 3.29 mHa saturation is the space's own floor, not a sampling failure;
{6,8,10} 0.16 / 0.19 mHa, below chemical accuracy, so that set can reach it with enough sampling. Same pattern at (22e,16o): {10} 46.9,
{8,10} 3.25, {6,8,10} 0.10 mHa. Bottom-up caps fail there (Omega <= 8: 157 mHa, since w(Omega=10) = 0.91), and no CSF window smaller than the
full space keeps more than 1 % of the weight (every Fe 3d orbital is singly occupied with probability 0.8-0.99).

### D2. Spin splitting (α×β product space) — NOT PURSUED for reporting

"This always improves energy accuracy" but inflates the dimension, much more for QSENSE than UCJ; excluded from all
reported numbers (`docs/current_rough_draft.tex:1125-1132`). `notebooks/why is spin splitting so good.ipynb` asks
why and stops ("# END Ignore everything below").

### D3. Spin completion between adaptive rounds — FAILED to fix the 2.50 Å spin problem; INCONCLUSIVE otherwise

"does not fix 2.50 Å by itself … It makes each round's ψ0 spin-pure, not a singlet"
(`docs/n2_stretched_spin_and_mp2_handoff.md`† §6; `caf1c0ae`). Planned only as a small robustness check
(`sqdlab/PLAN.md`†). Separately, final-stage spin completion on H2O: fold 1.00 (q=0.65), no difference detected.
**Re-runs (EN-CSF, R = 9; completion on against off):** Fe2S2 n = 10 fold 0.84 (8 of 10, Wilcoxon p = 0.0098, clustered OLS 0.84
[0.76, 0.93]); W = 3: 0.79 (9 of 10, p = 0.006). N2 (15 pairs) 1.07 (p = 0.67), W = 3 1.10 (p = 0.14); at N2 2.50 Å, 1e4–1e5 it worsens
the spin trap (wrong-spin runs out of 30 at R = 3: 10 off, 21 on). Label: mixed (Fe2S2 benefit, no N2 effect, worse N2 spin trap)
(`handoff_2026-10-03_rounds_check_and_next_sweeps.md`, `2026-10-04_main_text_default_configuration.md`).

### D5. N2 (10e,14o) with a CSF window: a 35–40 mHa floor, not lowered by a lower-floor window — lifted by window 0-13 with the CSF-span screen (2026-10-08, one replicate)

The 14o pilot plateaus at 35–40 mHa from 1e6 shots for every CSF window, above chemical accuracy and above CCSD (23 mHa at 1.50 Å).
The floor is the window's confinement of open shells: the sampler reaches the best state the window allows to within ~1 mHa;
dimension and the rotation cap are rejected as causes; the window order depends on the geometry (2-11 beats 0-9 at 2.50 Å)
(`docs/solved/2026-10-06_n2_14o_window_floor_and_sector_growth.md`, Part 1; one replicate, 1.50 Å for the sample-based rows).
Larger windows raise the shots-per-state problem (Part 3, nothing implemented). **A lower floor did not help (2026-10-07, Part 5):**
window 2-13 has a lower unrotated floor than 0-9 (35.5 / 46.6 / 38.9 against 58.9 / 64.8 / 58.7 mHa) and the sampler again reaches it
(0.7–3 mHa above at 1e7), but after the final rotation the errors (34.5 / 34.6 / 33.7 mHa at 1e7, growth arm) are no better than
window 0-9 (24.0 / 37.6 / 40.9; worse at 1.10 Å), because the rotation gains about 2 mHa in 2-13 against 18–36 in 0-9. So the
unrotated window floor does not predict the reported (rotated) error, and the plateau stays at 34–35 mHa. One replicate, R = 3 against
pooled R = 3 and 9; indicative. **Window 0-13 removes it (2026-10-08, Part 6):** open shells in every orbital (seniority ≤ 8, 7,099 states)
with the CSF-span ε₁ screen at 1e-12 (`main.py --csf_span_weight_threshold`; ~75 % of the states have zero weight by point-group symmetry), which
keeps 1,432–1,620 states with a 0.05–0.23 mHa floor. Exact PT then reaches 0.54 / 1.09 / 3.58 mHa at 1e7 after the rotation (no growth;
1.10 / 1.50 / 2.50 Å), 9–60× below windows 0-9 and 2-13 and below chemical accuracy at 1.10 and 1.50 Å; the error falls with the budget
(0.9–5.5 mHa above the screened floor unrotated); 4.4–34× below UCJ-SQD at the same budget, but HCI is 8–19× better at the same
dimension. Cost: 2–2.6 h warm-ups. One replicate, R = 3; the screen is committed (`cfc93f0a`), the run data are local. Whether the 1e-12 cut is resolved by the
eigensolver is bug ledger O-21. Open: 2.50 Å (3.6 mHa at 1e7), replicates, and whether 14o is in the paper.

### D4. Uniform sampling of all determinants (negative control) — control, not an approach

`experiments/ad_hoc_notebooks/negative_control.ipynb`†; H2O senset 0-2 vs 0-2-4 fold 167. Recorded so that the
controls are not mistaken for abandoned methods.

### D6. Fe2S2 (22e,16o) with an orbital window or a seniority cap — FAILED to reach chemical accuracy

Window floors (2026-10-09, against each carve's own FCI): the 10 / 12 / 14 least-occupied natural orbitals miss by 95-113 / 71-82 /
22-23 mHa, all 16 orbitals at seniority ≤ 8 by 7-9 mHa, and the localized Fe 3d window by 470 mHa. Only all 16 orbitals with every
seniority (30,827 states) are exact (`experiments/fe2s2_22e16o_windows_2026-10-09/window_floors.csv`, local; `docs/unsolved/README.md`
#10). The CASCI carve is also 141.5 mHa above the (30e,20o) DMRG, against 9.9 mHa for the singlet CASSCF(22,16) carve.

### D7. Sector admission on Fe2S2 without spin targeting — FAILED (spin trap); resolved by targeting

Without targeting, every admission arm at every threshold and budget stays on the seed UCSF (252 determinants, 15.78 mHa): psi_0 is
the S = 5 state, an exact eigenstate of H that couples to no configuration with a pair (`docs/solved/2026-10-14_sector_admission_pilot.md`
§ 5). With `--enforce_spin_symmetry`, admission leaves the seed: 15.78 → 0.22 mHa
(`experiments/spin_targeted_allocation_scorers_2026-10-16/README.md`, "Reading"). Every untargeted Fe2S2 admission number is trapped.

### D8. N2 (10e,10o) with a global seniority cap at 6 — FAILED (it set the energy floor); headline tested without it on 2026-10-30

No N2 10o run had gone above seniority 6. The lowest root on every SD of seniority ≤ 6 is 0.340 and 0.163 mHa at 1.50 and 2.50 Å, a floor no capped run can pass before the final rotation; adding seniority 8 and 10 to the admitted sectors takes it to 0.0004 and 0.0005 mHa. Headline without the cap (1e7, 3 paired replicates; before rotation): R = 3 0.451-0.465 to 0.118-0.142 mHa and 0.555-0.609 to 0.401-0.454 mHa, with 8-17 % more SDs; R = 5 0.414-0.425 to 0.070-0.080 mHa and 0.323-0.532 to 0.156-0.374 mHa. Admission takes at most 13 of the 46 added sectors. It sets the floor; its share of the size gap is not measured at equal error (3.89-4.13× to 2.64-2.75× at 1.50 Å on one scan, each at its own error and mostly HCI growing at the lower one, about 5-10 % by extrapolation; 2.50 Å 3.6× to 3.6-3.7×): HCI stays smaller at R = 3 (`docs/unsolved/2026-10-30_why_hci_is_smaller.md` § 5.1; `experiments/but_why_2026-10-29/followup_2026-10-30/`). **Scope:** headline only, 1.50 and 2.50 Å, 1e7. Uncapped fixed-sector and uniform arms would keep a fixed-reference floor of 0.229 and 0.549 mHa. At 14o the same cap can cost at most 0.002, 0.011 and 0.034 mHa (`docs/unsolved/2026-10-30_why_hci_is_smaller_than_qsense_report.md` § 5.8). Reruns: `docs/handoff_2026-10-30_n2_no_seniority_cap_reruns.md`.

### D9. "Better determinants than HCI at matched dimension" — FAILED in the tested scope

Tested on all 70 headline cells of N2 and Fe2S2 (10e,10o), 1e4-1e7, R = 3 and 5, against rivals at each cell's own dimension (`experiments/but_why_2026-10-29/followup_2026-10-30/matched_dimension_deep.py`; report § 5.9). The solve space beats spin-closed HCI in 0 of 70 cells and anything in N2 in 0 of 46; N2's error is 3.8-92× plain HCI's capped, 15-58× uncapped. Fe2S2 keeps wins only against HCI that is not pruned, spin-closed or post hoc closed: converged AF runs in 15 of 24 cells, all below that scan's jump to 15,023 SDs, where they are spin-broken (⟨S²⟩ ≈ 1.5) and half even, half odd under spin flip, so at least 0.491 mHa whichever determinants they hold; against runs grown with spin-flip-closed selection the wins are 12 of 24, all of R = 3 and below that run's jump, against post hoc closures 0 or 1 (2026-10-31); growth iterates in 6 of 24; runs seeded from the aufbau determinant in FCIDUMP order (labelled HF, 11.2 Ha above FCI) in 24 of 24, not like for like because QSENSE seeds seniority 10. 28 of the 34 capped N2 cells are decided by the cap's floor alone. **Limits:** pruned and spin-closed rivals come from HCI runs up to 2× larger, so this compares final sets, not cost; 10o only; every state noiseless. **Reopen with:** a run that beats every rival row in every replicate, including spin-closed HCI.

### D10. Sampling from the FCI state, or from FCI projected on the QSENSE sectors — FAILED to beat spin-closed HCI (an upper-bound experiment: every arm knows FCI)

Tested 2026-10-30 to 11-02 on N2 (10e,10o) at 1.50 and 2.50 Å without the seniority cap and on Fe2S2 (10e,10o): R = 3 and 5, 3 replicates, before and after the final orbital rotation, against the recorded QSENSE runs, uniform and adaptive (`experiments/sampling_from_fci_and_sector_projected_fci_2026-10-30/README.md`). The arms draw shots from the FCI state, or from FCI projected on each sector (P_s|FCI⟩ / ‖P_s|FCI⟩‖), either with uniform shots or inside the adaptive pipeline (admission plus exact-PT allocation). The values below are at R = 3, before rotation, ordered N2 1.50 / N2 2.50 / Fe2S2.

- **Better states lower the energy a lot.** Error at 1e7 shots, adaptive QSENSE / adaptive projected FCI = 4.0 / 16 / 2.2.
- **They barely lower the size.** At adaptive QSENSE's own 1e7 error:
  - SDs, adaptive QSENSE / adaptive projected FCI = 1.04 / 1.27 / 1.34;
  - SDs, adaptive QSENSE / FCI state = 1.97 / 2.57 / 1.28.
- **HCI is not beaten**, at the same error:
  - SDs, FCI state / spin-closed HCI = 1.06 and 1.14 in N2. After rotation it is 0.96 at 2.50 Å, so the two are level.
  - SDs, adaptive projected FCI / spin-closed HCI = 2.0–2.3.
  - Fe2S2 gives no claim either way: plain HCI there is spin-broken, and the closed-HCI grid does not reach these sizes.
- **The rotation changes no ordering.**
- **What limits each system.**
  - In N2 it is the shot allocation. Sampling the FCI state is the same law inside each sector, with shots proportional to sector weight.
  - In Fe2S2 it is the admitted sectors. Projected FCI sits on their floor E(A).
- **Only a law chosen with FCI gets below N2 HCI**, at chemical accuracy: 889 and 898 SDs, against 1,023 and 1,502 for plain HCI (`experiments/optimizing_sampling_wave_functions_with_fci_2026-10-31/`). That law is water-filling on e_C/|C| (one value per spatial configuration C), or angles and shots trained together. It is selection by another name: SDs, water-filling / taking configurations outright by e_C/|C| = 0.99–1.003.
- **Limits.**
  - The arms bound what better states could do in this pipeline; none is a method.
  - 10o only, and noiseless.
  - The N2 uniform arms cover Ω ∈ {0,2,4,6} only.
  - Replicates do not pair across arms.
  - Exact PT with amplitude access was not tested.
- **Reopen with:** a preparation that needs no FCI and gives the water-filling law's nearly flat shot shares over the configurations it keeps.

### D11. Generators that pick which pool labels admission scores — SUPERSEDED (2026-11-17); bounded draws FAILED end to end

- **Tried (2026-10-15/16, N2 (10e,10o) and (10e,14o), one seed).** Four generators that decide which labels of the pre-built pool
  get an admission score: every determinant-connected label, a heat-bath screen (max |H_dj c_j| > ε), Hamiltonian-term masks,
  and a bounded number of random draws. Page: `docs/solved/2026-10-15_candidate_proposals_offline.md`.
- **Result.** The heat-bath screen at ε = 1e-4 Ha and the term masks admitted exactly the baseline's labels in all 54 paired runs
  (identical energies) and saved 0.3-13 s of scoring per run. The bounded draws lost admitted labels: recall 0.17-0.46 at 14o
  2.50 Å for 100-300 labels per round.
- **Not in that page (27 later runs, N2 10o, 1e6 shots; read from the stored records by one reader on 2026-11-16, not rechecked).**
  Bounded draws changed the energy: at 1.50 Å, R = 3, +0.231 mHa with 100 labels per round and +0.025 mHa with 300; at R = 9,
  +0.045 and +0.051 mHa; at 2.50 Å, R = 3, +0.014 mHa with 100. No change at 1.10 Å.
- **Why superseded.** Every generator filters a pool built beforehand. The rule the owner chose on 2026-11-17 (H ψ₀ on the single
  and double excitations of the sampled determinants, grouped by label) needs no pool. The code was on branch
  `candidate-proposals`, deleted at the owner's request; patch files are with the run data (`experiments/candidate_proposals/`,
  main folder, not in git).
- **Kept from it.** The integral files carry symmetry-forbidden integrals as noise (about 1e-14 Ha at 10 orbitals, up to 1.9e-7 Ha
  at 14o 2.50 Å), so a rule that takes "nonzero coupling" literally reaches labels coupled only through noise. Their scores are far
  below the 1e-6 Ha² admission threshold, so they cost time and never an admission.

---

## E. Tooling approaches abandoned

| approach | label | evidence |
|---|---|---|
| ThreadPoolExecutor for sweeps | SUPERSEDED | 1.73× vs 6.11× with joblib-loky (`a2e14989`) |
| Nested multiprocessing inside pair selection | FAILED (deadlock) | `ba0f65c2`, `db4e0979`; docstring of `select_ia_pairs_parallel.py` |
| PyCI explicit sparse Hamiltonian for the 14o FCI reference | FAILED (killed at 4,008,004 determinants, 109 GB) | `sqdlab/references.py` uses PySCF `direct_spin1` above 1e6 determinants (`3de808b8`) |
| `--nparal 15` warm-up at 14o | FAILED (forkserver deadlock in the pair selection, twice) | 14o study uses `cores = 6`; bug ledger O-19 |
| SZ-mode DMRG for 2.50 Å references | FAILED (quintet/septet for every seed up to D=256) | `docs/unsolved/pt_angles_reference_choice.md` §2.3; SU2 mode used |
| `fix_spin_` penalties for S>0 spin ladder | FAILED ("unphysical results") | `docs/n2_stretched_spin_and_mp2_handoff.md`† §3 |
| 800-page hash-named "atlas" report | SUPERSEDED | `sqdlab/PLAN.md`† Context; replaced by curated figures |
| Round-score metrics (Gini, Spearman) and method×shots heatmap | NOT PURSUED (dropped by decision) | `sqdlab/PLAN.md`† "Dropped families" |

---

## F. Open questions the repository itself names

- Which reference and which PT to take angles from at stretched geometries (`docs/unsolved/pt_angles_reference_choice.md` §8).
- Whether a shot-free metric (FCI weight captured by top-K determinants) should be built (§5, `[AUTHOR]` note).
- The re-runs ran 2026-10-01 to 03 (`studies/{n2,fe2s2}_important_reruns.toml`; R = 3, 9, 12; N2 5 replicates, Fe2S2 10 EN-CSF / 5 MP2).
  Entries A1, A5, A7, A8, A10 and D3 quote them; the other labels in sections A–D still rest on pre-determinism-fix data.
- Open decisions (owner): the headline configuration (R = 3, or R = 9 with 1/3 of the budget in round 1, which needs a benchmark rerun;
  A5); the Fe2S2 UCJ baseline (C6); a general rule for `psi_ref` (B4).
- Open problems: spin (`docs/unsolved/spin_targeting_and_spin_traps.md`); the Fe2S2 MP2 S = 5 landing (bug ledger O-3); everything at
  14 orbitals (D5, A15); whether an approximate scorer can beat uniform on Fe2S2 (A1, Good-UCB).
- H2O: the re-runs (`studies/old_adhoc_and_neg/h2o_important_reruns.toml`) were declared and never launched.
