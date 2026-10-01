# Negative, inconclusive and abandoned results

Snapshot: written 2026-09-29, updated 2026-09-30 for `main` (B5, B13 and the caveats). Sources: `docs/`,
`docs/current_rough_draft.tex`, notebooks, `experiments/`, `results/` (sqdlab report regenerated from existing data),
code comments and git history. Every number is quoted from the file named next to it; nothing was re-run for this
document. Paths marked † live on the tag `investigations-2026-09-30`; closed investigations have one page each in
`docs/investigations/`.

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
   of the pair order (`docs/21_CODE__BUG_LEDGER.md` R-1). All sqdlab report numbers come from such data.
2. **Code regimes.** `en`/`en_bandit_loo` results before 2026-09-14 used the wrong determinant phase (R-2);
   `docs/adaptive_scorer_gauge_and_floors.md` §6 defines regimes A/B/C.
3. **Spin.** No diagonalization targets spin (O-2). Several conditions end on high-spin states (N2 2.50 Å en-csf;
   Fe2S2 `broken` MP2).
4. **Replicates.** Most cells have 1–5 replicates; the pilot power analysis (`results/<system>/power/power_table.md`)
   exists because many planned contrasts are underpowered.
5. **Folds** in `results/<system>/csv/ablation_tests.csv` are geometric means of error(level)/error(reference);
   above 1 means the level is worse.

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
- **Reopen with.** An estimator that is not zero after an unfunded round, or a nonzero exploration floor (A6, A7).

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
- `notebooks/fe2s2_three_bases_comparison.ipynb`: "W=1 significantly outperforms W=3 at the high round tier, for
  both bandit scorers".
- Commit `447ad428`: widening W helps "by diluting zero rounds" without making either estimator accurate.
- Current report: N2 fold 0.92 (q=0.004, W=3 better); Fe2S2 0.95 (q=0.25); H2O 0.93 (q=0.36).
Data sets, rotations and code regimes differ between these analyses.

### A8. Good–Turing singleton scorer (`en_bandit_loo_goodturing`) — INCONCLUSIVE

- **Tried.** Score off determinants seen exactly once over all cumulative draws, to break the absorbing zero
  (`447ad428`).
- **Evidence.** Versus `en_bandit_loo`: Fe2S2 fold 0.65 (win rate 1.0, n=5, p=0.0625)
  (`results/fe2s2/previous_data/csv/ablation_tests.csv`, `good_turing`). In `results/fe2s2/previous_data/csv/cells.csv` its errors are ≈ loo's
  (about 1 mHa at 1e5 shots), while the uniform EN_CSF baseline of a *different* sweep is 0.36 mHa (unrotated); no
  seed-paired comparison against uniform exists.
- **Not run.** The stable-HF N2 Good–Turing ablation (`docs/n2_stretched_spin_and_mp2_handoff.md`† §2).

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

### A11. Energy-based priors in place of adaptation (clairvoyant, exponential, Boltzmann) — SUPERSEDED

- **Tried.** Allocate shots ∝ 1/p* from exact FCI (`--clairvoyant`), then approximate that with fitted models of
  sector energy (`--approx_clairvoyance_exp`, `--approx_clairvoyance_boltzmann`; `83911cf9`).
- **Evidence.** `notebooks/gamma_universality_N2_stretch_v3.ipynb`: efficiency (extra samples vs optimal) ~9× for the
  2-parameter exponential, ~11× for a DNN, ~35× Boltzmann, ~42× seniority-aware Boltzmann ("higher R² but worse
  allocation").
- **Status.** Replaced by adaptive sampling from 2026-03 (`fe7cfd4c`); all prior modes off in the recorded grids
  (`docs/current_rough_draft.tex:1564-1567`). The clairvoyant branch carries `# didn't work` (`main.py`) with no
  explanation; early clairvoyant results were also affected by the key-mismatch bug R-13. Whether clairvoyant
  allocation beat uniform after the fix is UNKNOWN from the text sources read here
  (`notebooks/partition_sampling_more_real_numerics.ipynb`, `clairvoyant_vs_oblivious_figures.ipynb` hold the plots).

### A12. Removed scorers: `product_space_en`, `string_novelty`, `diagonal`, single `en_bandit` — SUPERSEDED

Removed in `8aa8a0a7` ("removed useless scoreres"), `ce8462eb` (`make_diagonal_scorer`) and `0e80a8aa` (split into
loo/block). No measurement recorded in commit messages or docs; the reason beyond "useless" is UNKNOWN. Results
using them remain in older notebooks (`notebooks/plot_n2.py`, `plot_fe2s2.py` style entries).

### A13. Two-by-two intruder-safe EN score — NOT PURSUED

Derived and justified in `docs/adaptive_scorer_gauge_and_floors.md` §4; deliberately not implemented to keep
comparability and because intruder frequency was never measured. The measurement needed is spelled out there.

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
made them worse. Whether to use RHF or UHF is an open author question (`docs/pt_angles_reference_choice.md` §8).

### B4. Lowest-diagonal-energy CSF as reference — FAILED at 2.50 Å

|⟨psi_ref|FCI⟩| = 0.9677 (1.10 Å), 0.8921 (1.50 Å), 0.0017 (2.50 Å, before `d5f0eabf`)
(`docs/old_investigations/en_csf_theta_selfref_investigation_handoff.md`†). Selecting by ⟨H⟩ instead of overlap "fails: the lowest-⟨H⟩
CSF of a sector often has zero weight in the ground state" (`docs/pt_angles_reference_choice.md` §4). Alternatives
(overlap with low-D DMRG, per-CSF self-reference, self-consistent reference from SQD rounds) are listed but not
compared on energy (§5 plan, not built).

### B5. Oracle FCI angles (upper-bound experiment) — FAILED to beat the perturbative angles where the reference is good

- **Tried.** Replace en-csf angles by angles read off the exact singlet FCI vector, same CSFs and pairs (arms A-F;
  `docs/investigations/2026-09-29_oracle_fci_angles_saddle_vs_stable_frames.md`).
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
  beyond the seed spread at 1e6 and 1e7 (`docs/investigations/2026-09-29_psi_ref_self_row_rule_study.md`).
- **Decision.** The cap stays; the rule flags are archive-only.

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
(`docs/pt_angles_reference_choice.md` §8).

### B9. `--supplement_en_by_mp2` (MP2 angle for rows with no EN signal) — SUPERSEDED

Was the implicit default; made opt-in in `447ad428` as "never physically motivated", kept to reproduce old runs
(`main.py`). No performance comparison recorded.

### B10. `--theta_ref_hf` (literal HF determinant as reference) — SUPERSEDED

Identical output to `--theta_ref_seniority 0` for canonical-HF orbitals after `d5f0eabf`; deprecated
(`docs/old_investigations/en_csf_theta_selfref_investigation_handoff.md`†, "Prior sessions").

### B11. Angle source comparison in the pilot data — mixed (INCONCLUSIVE for N2)

Report folds vs en-csf (`results/*/csv/ablation_tests.csv`, `angle_source`, OLS only, no seed pairs; a seed-paired N2
comparison with the self-row cap is in `docs/investigations/2026-09-30_paired_allocation_mp2_vs_en_csf_vs_uniform.md`):
- N2: MP2 1.04 (q=0.84, no difference detected); uniform π/4 4.35 (q=3e-5, worse).
- Fe2S2: MP2 2.54 worse (q=1e-11); EN (Aufbau reference) 125× worse (q=1e-20).
The Fe2S2 MP2 rows use FFP/ROHF/broken orbital energies (C1), so "MP2 worse" there is confounded with the
denominator choice.

### B12. AVO (variationally optimized pair angles) — FAILED to justify its cost (narrow test)

"It wasn't worth it … only tested … in smaller active windows on N2 … no noticeable difference"
(`docs/current_rough_draft.tex:1537`). Code remains and is tested (`main.ucsfs_from_avo`, `avo_utils.py`); off in
every recorded grid.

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
(`ablation_tests.csv`, `orbital_frame`). `notebooks/n2_three_bases_comparison.ipynb` was written to test whether the
DMRG-rotated basis is behind the FCI-rotated one at 1.50 Å; its OLS conclusion is not in the markdown.

### C3. Post-sampling orbital rotation — modest gain, not a negative result

Fold 0.88 (N2 HF, analytical_max20), 0.92 (N2 DMRG frame), 0.30 (Fe2S2, n=5). Listed only because `analytical` can
converge to a worse local minimum than `fd` on scattered subspaces (`main.py` help for
`--rotation_gradient_method`; `notebooks/n2_dmrg_rotated.ipynb`).

### C4. `--freeze_orbitals` CCSD for Fe2S2 UCJ — FAILED

"gives nonphysical results for this system"; re-optimized HF inside the active space was used instead (memory note
`project_fe2s2_ucj_sweep`; `experiments/FeS2/UCJ_SQD_CASSF_ROHF_orbenes/PROVENANCE.md`†). The original CASSCF
ordering with a fixed aufbau reference gave −105.32 Ha and 26 determinants at 1e5 shots
(`docs/ucj_original_basis.md`†). Now SUPERSEDED by rotating the UCJ state into the input basis (`sqdlab/prepare_ucj.py`).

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

### D2. Spin splitting (α×β product space) — NOT PURSUED for reporting

"This always improves energy accuracy" but inflates the dimension, much more for QSENSE than UCJ; excluded from all
reported numbers (`docs/current_rough_draft.tex:1125-1132`). `notebooks/why is spin splitting so good.ipynb` asks
why and stops ("# END Ignore everything below").

### D3. Spin completion between adaptive rounds — FAILED to fix the 2.50 Å spin problem; INCONCLUSIVE otherwise

"does not fix 2.50 Å by itself … It makes each round's ψ0 spin-pure, not a singlet"
(`docs/n2_stretched_spin_and_mp2_handoff.md`† §6; `caf1c0ae`). Planned only as a small robustness check
(`sqdlab/PLAN.md`†). Separately, final-stage spin completion on H2O: fold 1.00 (q=0.65), no difference detected.

### D4. Uniform sampling of all determinants (negative control) — control, not an approach

`experiments/ad_hoc_notebooks/negative_control.ipynb`; H2O senset 0-2 vs 0-2-4 fold 167. Recorded so that the
controls are not mistaken for abandoned methods.

---

## E. Tooling approaches abandoned

| approach | label | evidence |
|---|---|---|
| ThreadPoolExecutor for sweeps | SUPERSEDED | 1.73× vs 6.11× with joblib-loky (`a2e14989`) |
| Nested multiprocessing inside pair selection | FAILED (deadlock) | `ba0f65c2`, `db4e0979`; docstring of `select_ia_pairs_parallel.py` |
| SZ-mode DMRG for 2.50 Å references | FAILED (quintet/septet for every seed up to D=256) | `docs/pt_angles_reference_choice.md` §2.3; SU2 mode used |
| `fix_spin_` penalties for S>0 spin ladder | FAILED ("unphysical results") | `docs/n2_stretched_spin_and_mp2_handoff.md`† §3 |
| 800-page hash-named "atlas" report | SUPERSEDED | `sqdlab/PLAN.md`† Context; replaced by curated figures |
| Round-score metrics (Gini, Spearman) and method×shots heatmap | NOT PURSUED (dropped by decision) | `sqdlab/PLAN.md`† "Dropped families" |

---

## F. Open questions the repository itself names

- Which reference and which PT to take angles from at stretched geometries (`docs/pt_angles_reference_choice.md` §8).
- Whether a shot-free metric (FCI weight captured by top-K determinants) should be built (§5, `[AUTHOR]` note).
- The re-runs (declared 2026-09-30 in `studies/{n2,fe2s2}_important_reruns.toml`: en-csf and MP2 angles × exact PT with
  and without amplitude access, MLE and Good-Turing deflated PT; 3 replicates; per-state seeding) are not run yet.
  Until they exist, every FAILED/INCONCLUSIVE label in sections A–D rests on pre-determinism-fix data.
