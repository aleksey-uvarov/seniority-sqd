# Manuscript tables and figures: what to replace, and with what (updated 2026-10-04; first version 2026-09-29)

**Status 2026-10-22.** Every replacement below comes from the important re-runs (2026-10-01 to 03), which predate sector admission
(2026-10-14), singlet targeting (2026-10-15) and the π/4 cap on every EN-CSF angle (2026-10-20; the re-runs cap only psi_ref's own
rows). They show the method as it was then. Under the current default there are only the one-replicate end-to-end runs of
2026-10-21 (`docs/unsolved/README.md`, page table). Since 2026-10-20 the N2 UCJ-SQD benchmark curve uses split spins on
(`studies/n2_important_reruns.toml`).

**Status 2026-10-25 (owner).** Both important-rerun reports, their `unrotated/` views and the two (10e,10o) end-to-end reports were regenerated;
every file name below now starts with the system and the sector kind, `n2_10o10e_fixedsectors_` or `fe2s2_10o10e_fixedsectors_` here (e.g.
`figures/benchmark/fe2s2_10o10e_fixedsectors_error_vs_shots_headline_en_csf.pdf`, `csv/n2_10o10e_fixedsectors_cells.csv`; the end-to-end reports,
whose headlines admit sectors, use `expandingsectors`). Headline R by the owner's rule (R = 9 only if better than R = 3 in both error and subspace dimension): Fe2S2 R = 9
(x0.82-0.90 error, x0.79-0.99 dimension at 1e4-1e7, 10 seeds), N2 R = 3 (R = 9 smaller but not more accurate: x2.38 / 1.54 at 2.50 A, 1e4 / 1e5).
The Fe2S2 headline draws adaptive sampling on every seniority sector and on the sectors 6, 8, 10 alone, and its UCJ-SQD curve is option A (RHF-CCSD
in the RHF basis, the 2026-10-22 rerun; 138-227 mHa) instead of the CASSCF-basis `input` recipe. Legends: no EN-CSF (the box states it), exact PT
as "PT" in the headline figures, uniform sampling with its Omega.

**Status 2026-10-30.** At risk, nothing edited (`docs/unsolved/2026-10-30_why_hci_is_smaller.md`, `docs/unsolved/2026-10-30_why_hci_is_smaller_than_qsense_report.md` § 7). In `docs/manuscript_numerics_2026-10-27/numerics_revised.tex`: every N2 (10e,10o) number, "allowed global seniorities are $\{0,2,4,6\}$" and "fixed-to-expanding ratio 0.95--1.37" (line 37, caption line 47) change if the no-cap reruns replace them, since the cap set a floor of 0.340 and 0.163 mHa at 1.50 and 2.50 Å and uncapped fixed-sector arms keep a different floor. Fe2S2 "holds a window of its own" against HCI (line 72) is literally true for converged runs only: those are spin-broken below HCI's threshold jump, and growth iterates, pruned and spin-closed HCI are lower at the same size (negative results D9). QSENSE numbers there are after the rotation and HCI is unrotated. Empty Discussion heading: "Why are we not better than HCI?" (`docs/newest_manuscrip.tex:498`); the reports hold the material.

**Status 2026-11-23 (owner: "we should correct that").** Donor wording, for when the figures move to the `*_final_improved_supercharged_*`
studies. `docs/manuscript_numerics_2026-10-27/numerics_revised.tex` says "candidate-pool donors" (line 19, captions lines 47, 63, 88): right for the
2026-10-21 end-to-end runs it shows (`--en_csf_angle_donor_source round_candidates`: every candidate rebuilt each round and donating, admitted or
not), wrong for the final studies, whose ψ₀-referenced states are built at admission and borrow only from the sectors admitted in the same round
(`round_admitted_candidates`, the only option in `main.py` since 2026-11-18, bug ledger O-40). The fixed-sector arms keep the fixed-reference
angles, whose donors are the canonical CSFs of seniorities ref ± 2, ± 4 plus the reference's own rows. The same sentences also state the π/4 cap; the
final studies cap at π/5 (their `label`s). In the appendix on state construction (not in the repository), "states that were included in the latest
round" should read "the sectors admitted at the start of round R", and the [2Fe--2S] reference is the seniority-10 ground state over all 252
determinants (every spin coupling, `--theta_ref_seniority 10`), not one fixed-genealogy CSF; it has no self-reference rows.

Basis: the labels and captions of `docs/current_rough_draft.tex` (line numbers below are of that file), and the regenerated reports of the
re-runs, `results/n2/important_reruns/` and `results/fe2s2/important_reruns/` (`figures/<family>/<name>.pdf`, `tables/<name>.tex`; the same
names under `unrotated/` are the before-rotation view). The previous version of this list (2026-09-29) said which items could not survive; this
one says what replaces each of them.

## What the re-run data are (and how they differ from what the draft describes)

- Systems and frames: N2 (cc-pVDZ, 10e,10o) at 1.10, 1.50 and 2.50 A in the **HF frame**, seniority set Omega = 0-2-4-6 (sectors 8 and 10 are
  left out); Fe2S2 (10e,10o) in the **CASSCF frame**, the full set 0-2-4-6-8-10 and the restricted sets 6-8-10 and 8-10. The orbitals are
  rotated **after sampling** (final analytical rotation, at most 20 macro-iterations); the draft's "DMRG-seniority-rotated" and "local-seniority
  rotated" frames are **not** part of the re-runs. Every caption that says rotated orbitals, R = 4, R = 27, Omega_max = 4, n = 3 or beta > 0 has
  to change, not only its numbers.
- Grid: EN-CSF and MP2 angles; exact PT (without amplitude access; with it only for replicates 1-5 at R = 3 and 9), MLE and Good-Turing deflated
  PT, and uniform sampling; R = 3, 9, 12; bandit window W = 1 and 3 (EN-CSF); CSF completion between rounds off and on (EN-CSF); shots 1e4 to 1e7.
  Replicates: N2 5; Fe2S2 10 for EN-CSF, 5 for MP2. Every run is after the gauge fix (2026-09-14) and the UCSF-order fix (2026-09-25).
- Fe2S2 MP2: every run lands on the same S = 5 energy (15.78 mHa above the reference), so the Fe2S2 MP2 items carry no information; the owner
  does not use the MP2 analyses (every file name carries its angle source, `en_csf` or `mp2`, so they can be skipped).
- **The main-text default configuration (R, W, completion) is not decided yet**: a planned investigation chooses it from the existing
  R x W x completion data (the handoff notes for it are kept outside the repository). The replacement files below are the declared headline (W = 1, completion off, all R). Once the
  default is chosen, the headline declaration changes and these files are regenerated under the same names (with the new W token); captions must
  then state the chosen R, W and completion.
- **Status 2026-10-05 (not yet applied; the owner decides):** at exploration e = 0 the declared rule picks R = 3, W = 1, completion off
  (`docs/unsolved/2026-10-04_main_text_default_configuration.md`). With 25 % of the budget spent uniformly in round 1 (new opt-in
  `exploration_first_round`; round 1 then equals that of R = 3, e = 0), R = 9 beats R = 3, e = 0 on Fe2S2 and shows no detectable
  difference on N2: pooled fold 0.90, p = 0.02 (10 replicates, 1e4 to 1e6; Fe2S2 0.70-0.87 and significant, N2 1.04-1.05 and not
  significant). The confirmation reuses the replicates that selected the setting, so state it as "better on Fe2S2", not as a general gain. See `docs/unsolved/2026-10-04_exploration_share.md`. If R = 9, e = 0.25 in round 1
  becomes the default, the benchmark has to be rerun at that setting first: the files below have no such runs. Captions would then state R = 9,
  W = 1, completion off, one third of the budget uniform in round 1, and the shot budgets and replicates of the rerun.
- **Wording (2026-10-07):** `--exploration` is retired and the round-1 share is `first_round_uniform_frac`, so the manuscript should say
  "R = 9, one third of the budget uniform in round 1" (`first_round_uniform_frac = 1/3`), not "exploration 0.25 spent in round 1"; the two
  are the same schedule (`docs/unsolved/plan_2026-10-06_unify_first_round_share.md`, section 2).

## Replace: item, what replaces it, what the caption must change

Main text = the Results section, L1529-1976 (items at L1594 to L1903); everything from L2061 is an appendix (Extended results L2530,
Multi-Armed Bandit Optimizations L3183, orbital rotation L3428, UCJ reps L2355, computational environment L3769). Which configuration
the main text shows, and which levels move to the appendices, is decided by that default-configuration investigation.

| Draft item (line) | Replacement (report-relative; N2 = `results/n2/important_reruns`, Fe2S2 = `results/fe2s2/important_reruns`) | Caption changes |
|---|---|---|
| N2 convergence placeholders `fig:placeholder` (L1594 shots, L1601 dimension) | N2 `figures/benchmark/error_vs_shots_headline_en_csf_W1`, `error_vs_dimension_en_csf_W1` | HF frame + post-sampling rotation, R = 3/9/12, n = 5; give them real labels |
| `fig:fe2s2-full-sen-shots` (L1629) | Fe2S2 `figures/benchmark/error_vs_shots_headline_en_csf_W1` (headline scorers, uniform in grey) or `error_vs_shots_en_csf_W1` (every scorer) | CASSCF frame, n = 10, R = 3/9/12, uniform baseline |
| `fig:fe2s2-sen-8-10`, `-sen-6-8-10`, `-seniority-restriction` (L1657, and the second copy L2937) | Fe2S2 `figures/ablations/ablation_seniority_set_en_csf_W1_vs_shots` | R = 9, n = 10, all three scorers per panel |
| `fig:fe2s2-dim-*`, `-seniority-dimension-comparison` (L1691, L2959) | Fe2S2 `figures/ablations/ablation_seniority_set_en_csf_W1_vs_dimension` (all sets of one scorer: that ablation figure; the benchmark dimension figure shows the main set only since 2026-10-07) | as above |
| `fig:fe2s2-seniority-full-comparison` (L1725, L2979), rotated against canonical frame | no frame comparison in the re-runs; closest: Fe2S2 `figures/ablations/ablation_rotation_en_csf_mp2_vs_shots` (each run before and after its post-sampling rotation) | a different question; rewrite or drop |
| `tab:fe2s2-rotated-headline` (L1754, L2875) | Fe2S2 `tables/headline_en_csf_W1` | adaptive against UCJ-SQD, both cost axes; CASSCF frame, n = 10, R = 3/9/12 |
| `tab:fe2s2-rotated-scorers` (L1817, L3004) | Fe2S2 `tables/scorers_en_csf_mp2_W1` (errors) and `csv/cells.csv` `mean_dim` (dimensions; the scorer_dimensions table was removed 2026-10-06) | every scorer incl. uniform; drop the MP2 rows |
| `tab:fe2s2-round-scaling` (L1903, L2566), `fig:fe2s2-rounds-forest` (L2619) | Fe2S2 `tables/ablation_rounds_en_csf_W1` (one row group per scorer), `figures/ablations/ablation_rounds_en_csf_W1_vs_shots`/`_vs_dimension` (scorers as curves); fold and p in `tables/ablation_tests` (the forest figure was removed 2026-10-06; its folds are that table) | R = 9 and 12 against 3, per scorer, paired Wilcoxon and clustered OLS |
| `tab:round-scaling` (L2537), `fig:n2-rounds-forest` (L2619) | N2 `tables/ablation_rounds_en_csf_W1`, `figures/ablations/ablation_rounds_en_csf_W1_*`, folds in `tables/ablation_tests` (no forest figure since 2026-10-06) | R = 27 does not exist; R = 3/9/12, Omega <= 6 |
| `tab:n2-dual-axis` (L2665), `fig:n2-convergence` (L2709) | N2 `tables/headline_en_csf_W1`; `figures/benchmark/error_vs_shots_headline_en_csf_W1`, `error_vs_dimension_en_csf_W1` (its exact-PT curve) | Omega_max = 6 (not 4), HF frame, R = 3/9/12 |
| `fig:summary-all` (L2729) | N2 and Fe2S2 `tables/scorers_en_csf_mp2_W1` (the bar figure with the same numbers was removed 2026-10-06) | per system and R, not averaged; W = 1 |
| `fig:n2-sen6-shots`, `fig:n2-sen6-dim` (L2741, L2748) | N2 `figures/benchmark/error_vs_shots_en_csf_W1`, `error_vs_dimension_en_csf_W1` | HF frame, R = 3/9/12, n = 5 |
| `tab:n2-sen6-dual-axis` (L2759) | N2 `tables/headline_en_csf_W1` | as above |
| `tab:n2-sen6-scorers` (L2811), `tab:n2-sen6-dims` (L3087) | N2 `tables/scorers_en_csf_mp2_W1`, dimensions in `csv/cells.csv` (the scorer_dimensions table was removed 2026-10-06) | as above |
| `Fe2S2_rotated_senset*` figures (L2855, L2863) | Fe2S2 `figures/benchmark/error_vs_shots_en_csf_W1`, `error_vs_dimension_en_csf_W1` | second copies of the Fe2S2 section: keep one |
| `Fe2S2_09_per_seniority_nss` placeholder (L3042), `tab:fe2s2-sen810` (L3048) | Fe2S2 `tables/per_seniority_best_en_csf_mp2_W1` | best configuration per seniority set and budget against UCJ-SQD; drop MP2 rows |
| `tab:ols-window-all` (L3320; and the undefined `tab:ols-window-n2-full`, L3328) | N2 and Fe2S2 `tables/ablation_window_en_csf_W1_W3` (scorers as row groups), folds in `tables/ablation_tests`, figures `figures/ablations/ablation_window_*`; Fe2S2 restricted sets: `figures/diagnostics/comparison_bandit_window_restricted_sets_*` | W = 3 against 1, paired; result differs by system (N2 MLE better at W = 3, Fe2S2 both worse) |
| `tab:n2-rotation` (L3692), `fig:orbital_rotations_comparison_shots`/`_dim` (L3737, L3744), Fe2S2 rotated-vs-canonical placeholders (L3752, L3759) | N2/Fe2S2 `tables/ablation_rotation_en_csf_mp2`, `figures/ablations/ablation_rotation_en_csf_mp2_vs_shots` | post-sampling rotation (before against after, the same samples), exact PT without amplitude access, R = 9; not a frame comparison |
| `tab:ucj-reps` (L2357) | N2/Fe2S2 `tables/ucj_reps`, `figures/benchmark/ucj_reps` | per system and frame |
| `tab:software` (L3778) | `tables/software` (regenerate last) | |

## No replacement in the re-run data

| Draft item | Why |
|---|---|
| `tab:h2o-sen4` (L1850) | the H2O re-runs (`studies/old_adhoc_and_neg/h2o_important_reruns.toml`) were declared but never launched |
| `tab:n2-seniority-cutoff` (L3133) | N2 has one seniority set (0-2-4-6); there is no cutoff to compare |
| `tab:beta-collapse`, `fig:beta-collapse` (L3220, L3254) | beta > 0 was not re-run (the re-runs fix beta = 0) |

## New results with no item in the draft yet

- CSF completion between rounds: Fe2S2 `tables/ablation_csf_completion_between_rounds_en_csf_W1` and `_window3_en_csf_W3`, figures under
  `figures/ablations/` (n = 10: fold 0.84, 8 of 10, p = 0.0098; W = 3: 0.79, p = 0.006); N2 no effect.
- Uniform sampling as a baseline in every benchmark figure (Fe2S2 n = 10, N2 n = 5): on Fe2S2 it beats both bandit scorers; on N2 every adaptive
  scorer beats it.
- Amplitude access: `tables/ablation_amplitude_access_en_csf_mp2`, `figures/ablations/ablation_amplitude_access_en_csf_mp2_*` (angle sources as curves).
- Good-Turing against MLE, and the four scorers side by side: `figures/diagnostics/comparison_adaptive_scorers_en_csf_W1_*` (the separate
  Good-Turing comparison was a subset of it and was removed 2026-10-06).
- Diagnostics worth a sentence or a supplement figure: `figures/diagnostics/spin_*` (the N2 2.50 A spin trap below about 16k determinants),
  `round_shares_*` (zero-score and funded states per round), `seniority_shot_share_*`, `runtime_vs_shots_*` (since 2026-10-06 only with `[diagnostics] statistical_and_sampling_figures = true`).

## Not outdated (not sweep results)

`fig:pipeline`, `fig:csf-pair-rotation`, `fig:allocation-lattice`, the algorithm boxes, `tab:casci_crosscheck`, `tab:fe2s2-causal`,
`tab:fe2s2-senweights` (FCI weights; the report also writes `tables/seniority_weights`), and `tab:dmrg-rotation-logs`, `tab:rotation-logs`,
`tab:fci-rotation-logs` (frame optimization; the reports do not regenerate them).

## Defects in the draft independent of data (unchanged)

- Two versions of the Fe2S2 section coexist and share labels: `tab:fe2s2-rotated-headline`, `tab:fe2s2-rotated-scorers`, `tab:fe2s2-round-scaling`,
  `fig:fe2s2-sen-8-10`, `fig:fe2s2-sen-6-8-10`, `fig:fe2s2-seniority-restriction`, `fig:fe2s2-dim-*`, `fig:fe2s2-seniority-dimension-comparison` and
  `fig:fe2s2-seniority-full-comparison` are each defined twice (R = 3, n = 5 at L1594-1917; R = 4, n = 3 at L2565-3010). The replacements above
  serve both copies: keep one section.
- Five figures still have the label `fig:placeholder` and captions "Caption" / "N2 (10e10o)" (L1594, L1601, L3042, L3752, L3759).
- `tab:ols-window-n2-full` is referenced (L3328) and not defined.
