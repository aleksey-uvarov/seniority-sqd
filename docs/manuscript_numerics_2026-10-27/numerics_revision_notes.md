# Numerics revision notes (2026-10-27)

Draft revised: `~/Downloads/QSENSE_SQD_New_Manuscript-17.pdf`, the newest draft. No newer `.tex` exists in Downloads or the repo
(`docs/newest_manuscrip.tex` is from Oct 22 and its Numerics section is empty), so I rebuilt the Numerics from the PDF text.
Citation keys come from `~/Downloads/references.bib`. Label names come from the Oct 22 source, so check them.

Data: the reports regenerated on 2026-10-27. The `*_fixed_conditions_in_caption` exports have the same `cells.csv`, `headline_comparison.csv`,
`hci.csv` and `replicates.csv` as the boxed exports, byte for byte. No sampling runs and no research-code edits. One offline test was run on 2026-10-28 at your
request: the support-floor projection in §2.

Revision of 2026-10-28, after your comments:
- The UCJ product-space text now states that 𝒜×ℬ ⊆ 𝒰×𝒰.
- The HCI claims were checked point by point.
- The support test confirms the Fe₂S₂ floor.
- The legacy study is kept, for the reason in §3.

Files in this folder:
- `numerics_revised.tex`: Section 5 as a drop-in replacement, with its figures.
- `si_fe2s2_legacy.tex`: SI §9.1 text and figure (the old Fig. 4).
- `numerics_bib_entries.bib`: the 8 keys used, copied verbatim from your `references.bib`.

The two `.tex` files compile cleanly in a stub document: no warnings and no undefined references.

---

## 1. What changed in the new results

| Item | Manuscript-17 | Current exports | Effect on text |
|---|---|---|---|
| N₂ (10o,10e) | fixed, expanding, uniform at 3 replicates, 1e4–1e7 | same (data match Fig. 2) | numbers added; ENPT → PT |
| N₂ (14o,10e) fixed family | R = 3 only, 1 replicate (Fig. 3) | **R = 3 and R = 5**, 1 replicate each, 1e5–1e7 (inventory row 40, finished 10-27 12:57) | Fig. 3 is stale: use the current export; text and caption updated |
| N₂ (14o,10e) expanding, uniform, UCJ | as Fig. 3 | same; 1e8 for expanding R=3/5, uniform, UCJ | numbers added |
| Fe₂S₂ end-to-end (Fig. 5) | expanding, fixed R=3, uniform, UCJ, HCI HF+AF | same | now the only main-text Fe figure |
| Fe₂S₂ important reruns (Fig. 4) | R = 9, 10 replicates, full family and {6,8,10} | same | moved to SI §9.1; the discrepancy is stated in the main text |

## 2. The Fe₂S₂ contradiction: provenance

**The two curves.** Fig. 4's light-blue curve has the legend "adaptive sampling over the seniority sectors Ω ∈ {0,2,4,6,8,10}; shot allocation scorer: PT". Fig. 5's purple
curve has the legend "Fixed sectors Ω ∈ {0,2,4,6,8,10}; shot allocation scorer: PT". In both, "Ω ∈ {0,…,10}" names the allowed *global* seniorities.
The sector family is the 512 local-seniority patterns: 1 + 45 + 210 + 210 + 45 + 1 sectors for Ω = 0, 2, 4, 6, 8, 10, with one seed CSF per sector.
Together they span all 63,504 M_S = 0 determinants of (10o,10e). "Seniority 10" means the single all-open-shell pattern. It is the expanding protocol's
initial sector, and it is not the orbital count.

| | Fig. 4 curve (legacy rule) | Fig. 5 curve (capped rule) |
|---|---|---|
| Report / role | `results/fe2s2/important_reruns`, role `headline` | `results/fe2s2/end_to_end`, role `fixed_sectors` |
| Raw file | `raw/fe2s2_CASSCF_sen0-2-4-6-8-10_angles-en-csf_window1_noenrichrounds_enrich_nosplitspins.csv` | `raw/fe2s2_10o_end_to_end_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_all_states_from_round1.csv` |
| Rows selected | method `en`, amp_access False, rounds 9, pp_rot analytical_max20 (40 rows) | method `en`, rounds 3, pp_rot analytical_max20 (12 rows) |
| Study / run dates | `studies/fe2s2_important_reruns.toml`; runs 2026-10-01 to 03 | `studies/fe2s2_10o_end_to_end.toml`; runs 2026-10-21 (rep 1) and 10-25 (reps 2–3, 1e4) |
| Hamiltonian / E_ref | `hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805`; −116.51718030417177 Ha | identical |
| Orbital frame | CASSCF | CASSCF |
| State family / screening | 512 sectors, 1 seed CSF each; no CSF-span screen; θ tiers 885 direct / 2635 donor | identical tiers; no screen |
| UCSF cache | `experiments/Fe2S2_sweep_important_reruns/ucsf_cache` | `experiments/Fe2S2_sweep_end_to_end_2026-10-21/ucsf_cache` (`ucsf__*e9960717`) |
| **Angle clipping** | **`psi_ref_own_rows`: only ψ_ref's own rows (and the donors seeded from them) capped; other direct angles up to π/2** | **`every_angle`: every angle capped at π/4 (O-31, since 2026-10-20)** |
| Angle reference / donors | fixed reference (`theta_ref` 10), cached donors | the same |
| Rounds / budget | R = 9, even split, round 1 uniform; per-state seeding | R = 3, even split, round 1 uniform; per-state seeding |
| Allocation | exact PT (`en`), no amplitude access | the same |
| Spin | no target; no between-round completion; final completion on; ⟨S²⟩ ≤ 4e-12 in all 160 relevant rows | singlet target (H + λS²); between-round completion; final completion on |
| Final orbital optimization | analytical, 20 macro-iterations (cap reached in every run) | the same |
| Replicates / seeds | 10; seeds of reps 1–3 = 2689948329, 645016387, 3034352549 | 3; the same three seeds |
| Aggregation | sqdlab geometric-mean error, arithmetic-mean dimension | the same code path |
| Matches the manuscript figure? | yes (not stale) | yes (not stale) |

**Values at common budgets** (geometric-mean error in mE_h, mean dimension):

| Shots | Legacy full family, PT R=9 (n=10) | Legacy uniform (n=10) | Capped full family, PT R=3 (n=3) | Capped uniform, targeted (n=3) | Capped expanding (n=3) |
|---|---|---|---|---|---|
| 1e4 | 0.394 / 18.4k | 0.737 / 30.1k | 0.352 / 29.1k | 0.386 / 34.2k | 0.537 / 10.1k |
| 1e5 | 0.179 / 36.1k | 0.318 / 46.8k | 0.303 / 43.2k | 0.307 / 48.1k | 0.409 / 12.2k |
| 1e6 | 0.0433 / 50.9k | 0.131 / 56.0k | 0.290 / 52.8k | 0.291 / 54.8k | 0.452 / 12.9k |
| 1e7 | 0.0142 / 58.3k | 0.0286 / 59.9k | 0.281 / 57.1k | 0.281 / 58.1k | 0.450 / 13.1k |

**Localization.** The curves are different protocols. This is not a mislabel, a stale export or an aggregation error.

- **Round count is not the cause.** The legacy study's own R = 3 cells give 0.0158 mE_h at 1e7, and R = 12 gives 0.0139. The unsolved README records R = 9 against R = 3 as ×0.82–0.90.
- **Between-round completion is not the cause.** The legacy runs with completion on give 0.0121 (R = 3) and 0.0116 mE_h (R = 9) at 1e7.
- **Spin targeting is not the cause.** The capped uniform baseline with and without the singlet target gives identical energies (rep 1, 1e5–1e7: `uniform_baseline_all_states` against `..._spin_targeted_final_solve`). The legacy runs already end on singlets.
- **Both uniform controls show the same 10× gap at 1e7** (0.0286 against 0.281 mE_h). Uniform sampling has no rounds and no allocation, so the gap sits in the sampling states.
- **What remains is the angle rule (and the cache rebuilt with it).** The 10-14 admission pilot reproduced the important reruns' replicate 1 exactly with ΔE = 0 in 18 cells (inventory row 2). So code before the cap reproduces the legacy numbers.
- **Side observation:** the cap helps at the smallest budget. Capped uniform at 1e4 is 0.386 mE_h, against 0.737 for legacy uniform.

**The support test (run 2026-10-28; `support_floor_test.py`, output in `support_floor_test_output.txt`).**

Setup:
- Read the two cached 512-state UCSF entries: capped `…e9960717`, legacy `…9f17d0fd`. These are the `dets.npy`/`coeffs.npy` arrays the runs sample from.
- Keep every spatial configuration in which any state has a determinant with |c| > 1e-14.
- Spin-complete that set (every spin assignment of each configuration, as `--enrich`).
- Find the lowest singlet of H in that span using PySCF `direct_spin1` with a 1 Ha·S² penalty (singlet, ⟨S²⟩ ~ 1e-23).
- Sanity check: the full space returns E_FCI to 1e-10 Ha.

| Cache | Configurations reachable | Span dimension | Lowest singlet − E_FCI |
|---|---|---|---|
| capped (`every_angle`) | 8,778 of 8,953 (175 excluded, all seniority 6) | 60,004 | **0.2783 mE_h** |
| legacy (`psi_ref_own_rows`) | 8,953 of 8,953 | 63,504 | 0.0000 |

- **The floor is confirmed.** The observed capped plateau is 0.281 mE_h after orbital optimization, with 57–58k sampled determinants.
- **Mechanism.** 1,408 of 3,520 angles in the capped entry are at the cap (`theta_summary.capped`). The 94 states with an exactly-zero configuration have only power-of-2 configuration weights (`support_floor_pow2_check.py`; e.g. state 269: four configurations at 1/4, two at 0). That is what all-±π/4 rotations produce: every amplitude is a signed sum of powers of 1/√2, so exact cancellation is possible, and here it happens.
- **The floor does not depend on a probability threshold.** Excluding configurations whose largest |c|² is below 1e-8 or 1e-6 moves the capped floor only to 0.2784 and 0.2798. The same thresholds give 0.0058 and 0.0139 mE_h for the legacy states. The legacy runs' observed 0.014 at 1e7 sits at the 1e-6 level, but that is suggestive only.

**Consequences.**
- (i) The Fig. 4 data were not produced by the rule in Methods Eq. 15. Methods describes the capped rule, and the SI caption now says so.
- (ii) Under the documented (capped) method, the fixed Fe₂S₂ family has a support floor of 0.278 mE_h. Allocation cannot beat it, which is why fixed-family PT and uniform coincide above 1e4 (×0.91 at 1e4, ×0.99–1.00 above). The 1.8–3.0× allocation gain appears only when the support covers the space.
- (iii) The O-31 decision to cap every angle was based on N₂ (14o) evidence, and it removes support here. That is a method decision for you. Methods could mention that pinned angles can cancel configurations.
- (iv) N₂ caches can carry zeros too (O-33 notes zeros from discarded θ = 0 rows in N₂ 14o). The same test on the N₂ caches would show whether any headline curve is heading for a support floor. It is cheap: the (10e,10o) space is 63.5k determinants, though (14o,10e) is 4.0M and needs a sparse solve.

## 3. Fe figure decision

**Main text: one figure** from `results/fe2s2/end_to_end_fixed_conditions_in_caption/figures/benchmark/`, with
`fe2s2_10o10e_fixed_and_expandingsectors_error_vs_shots_headline_en_csf.pdf` as (a) and `..._error_vs_dimension_headline_en_csf.pdf` as (b), side by side.
It already contains the full-family fixed-sector PT curve, the expanding PT curve, uniform, UCJ-SQD, and HCI with HF and AF seeds on the dimension panel.
Every Q-SENSE curve shares one angle rule, one spin treatment, one R and one seed set. **No re-export is needed.**

**SI §9.1:** the legacy study (old Fig. 4) from `results/fe2s2/important_reruns_fixed_conditions_in_caption/figures/benchmark/fe2s2_10o10e_fixedsectors_error_vs_{shots,dimension}_headline_en_csf.pdf`.

**Retained in the main text:** a controlled fixed-vs-expanding-vs-uniform comparison under one construction, the accuracy–dimension trade-off, the UCJ and HCI context,
and an explicit statement of the discrepancy, with the legacy 1e7 numbers and the 1.8–3.0× legacy allocation gain.

**Keep or drop the legacy study? Keep.** The support test shows it is more than "the old implementation". It is the no-floor control: same Hamiltonian,
family and scorer, with states that reach every configuration. Without it, the 0.278 mE_h floor and the absent allocation gain could not be told apart from a
property of the system. It is also the only Fe₂S₂ evidence that allocation matters (1.8–3.0×, 10 replicates). It is kept in condensed form: one main-text
paragraph plus SI §9.1.

**Moved out of main-text figures:**
- The visual of the legacy allocation gain. It has 10 replicates and is the cleanest Fe evidence that allocation can matter.
- The restricted {6,8,10} result: smaller space, sector floor 0.16 mE_h (exact, CASSCF frame), observed 0.17 at 1e7. It illustrates that state availability and allocation are separate levers.
- R = 9.

These moved results are kept in the SI with numbers in the text. Do not merge the curves or quote folds across the two studies.

**Optional cosmetic re-exports (not required):**
1. The SI legend says "adaptive sampling over the seniority sectors…". It could read "…; uncapped angles, R = 9" so it cannot be mistaken for the main-text curve. That needs the experiment `label` in `studies/fe2s2_important_reruns.toml`, then `python -m sqdlab.report studies/fe2s2_important_reruns.toml --compile-tex` and `experiments/manuscript_datapoints_queue_2026-10-26/report_fixed_conditions_in_caption.py`.
2. A single shared legend under the Fe side-by-side pair.

## 4. Numbers used (all from `csv/*_cells.csv` and `*_headline_comparison.csv`; matched shots unless stated)

Every number in the two `.tex` files is printed by `numbers_from_csv.py`, run from the repository root with the standard library only. Its output is in
`numbers_from_csv_output.txt`. None is read off a figure.

**HCI against Q-SENSE, point by point** (a Q-SENSE point is "dominated" when some converged HCI run has both a dimension and an error no larger):
- N₂ (10o,10e): every Q-SENSE point is dominated by HF-seeded HCI.
- N₂ (14o,10e): every point is dominated except expanding R = 5 at 1e8, at 1.10 Å (0.157 mE_h, 191k) and 1.50 Å (0.343, 282k). These lie below the smallest tested HCI threshold (ε = 1e-4: 0.177 at 32k and 0.395 at 51k). This is an endpoint effect, since no lower ε was run.
- Fe₂S₂: the expanding protocol at every budget (10.1k–13.1k determinants, 0.41–0.54 mE_h) is dominated by neither seed. The best AF-HCI of equal or smaller size is 0.888 mE_h at 8.2k, and AF-HCI has no converged run between 8.2k and 15.0k. The best HF-HCI of equal or smaller size is 0.97–1.49 mE_h. Ratios: ×1.65–2.17 (AF), ×2.14–2.78 (HF).
- Fe₂S₂: fixed and uniform at 1e6–1e7 (0.28–0.29 mE_h) are not dominated by HF-HCI, whose lowest tested point is 0.303 at 20k. They are dominated by AF-HCI (0.278 at 15k).

N₂ (10o,10e), R = 3, n = 3 (UCJ n = 5), 1e4–1e7:

| Geometry | Expanding error (mE_h) | Uniform / expanding | Fixed / expanding | UCJ / expanding | Dimension: uniform / expanding; fixed / expanding |
|---|---|---|---|---|---|
| 1.10 Å | 1.91, 0.599, 0.214, 0.0968 | 14.0, 15.4, 16.8, 7.3 | 1.07, 1.02, 1.08, 1.30 | 10.7, 25.8, 63.6, 136 | 3.2–4.5; 2.7–4.2 |
| 1.50 Å | 3.85, 1.31, 0.547, 0.365 | 8.4, 14.5, 7.6, 2.6 | 0.98, 1.08, 1.12, 1.37 | 5.1, 12.8, 29.1, 42.4 | 3.8–4.9; 3.2–4.2 |
| 2.50 Å | 1.75, 1.17, 0.713, 0.450 | 3.4, 1.6, 1.8, 1.9 | 1.07, 0.95, 1.10, 0.99 | 9.7, 8.3, 8.3, 12.2 | 4.6–5.3; 4.1–4.6 |

Uniform / fixed (allocation within the fixed family): 1.10 Å 5.6–15.6, 1.50 Å 1.9–13.45, 2.50 Å 1.7–3.2. Matched accuracy at 1.6 mE_h, interpolated
log–log between budgets (identical to sqdlab `dimension_at_accuracy.csv`): expanding 1,977 / 4,020 / 2,948 determinants, fixed 7,883 / 13,789 / 13,645,
uniform 23,258 / 31,955 / 23,428. Shots to reach it: expanding 1.4e4 / 6.5e4 / 1.7e4, fixed 1.6e4 / 7.4e4 / 2.0e4, uniform 3.1e6 / 4.4e6 / 2.8e5.
UCJ-SQD does not reach it.

N₂ (14o,10e), expanding n = 3 at R = 3/5, uniform n = 3, fixed n = 1, UCJ n = 5:
- Error at 1e8, R = 3 / R = 5 (mE_h): 0.233 / 0.157, 0.455 / 0.343, 1.90 / 1.24. Replicates at 2.50 Å, R = 5: 1.235, 1.297, 1.200.
- Uniform / expanding: 1.7–10.8 up to 1e7; 2.2–5.4 at 1e8.
- UCJ / expanding at 1e8: 82.9, 54.7, 4.3 (R = 3); 123, 72.6, 6.6 (R = 5).
- Fixed / expanding at the same R: 0.93–1.40. Dimension ratio fixed / expanding: 1.25–2.43.
- Matched accuracy at 1.6 mE_h: expanding 41.3k / 42.8k (R = 3 / 5) at 1.10 Å and 94.8k / 108.8k at 1.50 Å; fixed 90.3k / 81.6k and 172k / 154k; uniform 309k (3.0e7 shots) and 427k (8.4e7). At 2.50 Å only expanding R = 5 reaches it (271k, 5.0e7 shots).
- R = 5 / R = 3 at 1e7: expanding 0.82, 0.75, 0.74; fixed 0.95, 0.98, 0.97. At 1e8, expanding 0.671, 0.753, 0.655, with dimensions ×1.08, 1.23, 1.25.

Fe₂S₂, capped end-to-end, n = 3 (UCJ n = 5): see the table in §2.
- UCJ / expanding: 422, 467, 385, 308.
- Uniform / expanding error: 0.72, 0.75, 0.64, 0.62. Dimension: 3.39, 3.95, 4.24, 4.44.
- HCI HF seed: 12,365 dets → 0.969 mE_h; 13,473 → 0.932. AF seed: 15,023 → 0.278; 29,587 → 0.0496.

HCI against Q-SENSE at the endpoints:
- N₂ (10o) 1.10 Å: HCI ε = 1e-4, 4,174 dets → 0.012 mE_h, against 7.4k → 0.097.
- N₂ (14o) 1.10 Å: HCI 31,682 → 0.177, against 191k → 0.157 (R = 5, 1e8).
- HCI dominates Q-SENSE in error against dimension for N₂. For Fe₂S₂, HF-seeded HCI is above the expanding protocol near 12–13k determinants, while AF-seeded HCI is below every Q-SENSE arm.

UCJ-SQD layers and split spins (`*_ucj_variants.csv`): L = 3 is the lowest of L ∈ {1,2,3}, or within 0.9 %, at every system and budget. The α×β product beats unsplit
in 27 of 27 (14o) and 12 of 12 (Fe) cells.

## 5. Change summary

- **Fe₂S₂:** two figures became one matched figure, with shots and dimension side by side. The legacy fixed-family study, including {6,8,10}, moved to SI §9.1 with its angle rule named in the caption. The main text states the discrepancy and its confirmed cause: a support floor of 0.278 mE_h from exact cancellation at the cap.
- **HCI statements now follow the point-by-point check:** HCI dominates for N₂ (10o) and for N₂ (14o) except the two R = 5 / 1e8 endpoints. For Fe₂S₂, the expanding protocol beats both seeds at 10–13k determinants, and AF-HCI wins above 15k.
- **Fe₂S₂ text:** the claim "expansion gives somewhat higher errors than its uniform control" is quantified (1.3–1.6×, at 3.4–4.4× smaller spaces). The text now notes that the capped fixed and uniform arms coincide on a 0.28 mE_h plateau, and that the tested range cannot give a matched-accuracy saving.
- **N₂ (14o):** the fixed control is now "R = 3 and 5, one replicate each". R = 5 effects are compared at matched budgets. Matched-accuracy savings are quoted only where both curves cross 1.6 mE_h.
- **Fold changes:** quantified throughout against UCJ-SQD and against the same-study uniform control. Matched shots and matched accuracy are kept separate, and dimension savings are not called speedups.
- **UCJ-SQD paragraph rewritten:** the equation, the actual circuit (spin-balanced UCJ, L = 3, CCSD-initialized, unoptimized, final orbital rotation from t1; `standard_sqd.py:161`), how it differs from the hardware LUCJ, and the reps evidence. It now states that our 𝒜×ℬ space is contained in the published 𝒰×𝒰 space, so the published recipe can only lower UCJ-SQD energies. Also: CCSD convergence at each geometry, and post-sampling rotation absent as in the published recipe (a protocol difference, not a deficiency).
- **HCI frame corrected:** RHF for N₂, not CASSCF. HCI is labelled as variational, without PT2.
- **D_res is defined explicitly** as ‖Π̂_α Ĥ ψ_ref‖² = (φ^sect/2)², which matches `support_residual_norm` in `utils_sample_reallocation_optimized.py:1048`.
- **Added** the 20-iteration orbital-optimization cap caveat, cc-pVDZ, the PySCF/PyCI/ffsim citations, and the same-seed-across-arms statement. Fixed the "Appendix ??" reference. ENPT → PT. N₂ figures combined as (a) shots over (b) dimension.
- **Kept verbatim:** the Fe Hamiltonian paragraph, with the citations `Li_Chan_2017`, `liChan2017` (FCIDUMP repo) and `Sharma_Sivalingam_Neese_Chan_2014`.

## 6. Square-bracket comments

**In Numerics: resolved and removed.**

| Location | Comment | Action and evidence |
|---|---|---|
| §5, UCJ paragraph | "this produces lower energies and [insert the justification they gave]" | Robledo-Moreno et al., Sci. Adv. 11, eadu9991 (2025), Materials and Methods, "Conservation of spin" (pp. 9–10). They pool the unique strings from both halves into one set 𝒰 and form every pairing, 𝒰×𝒰, so the set is closed under spin inversion, an approximate S² restoration. PySCF's `kernel_fixed_space` diagonalizes in the product of whichever two string lists it is given. Our `standard_sqd.py` (~L247–275) passes the α and β sets separately, which gives 𝒜×ℬ ⊆ 𝒰×𝒰. The two coincide only if 𝒜 = ℬ. At least 138 of 155 stored UCJ dimensions are not perfect squares, so |𝒜| ≠ |ℬ| in those runs and our space is strictly smaller. The text now says so. Energy lowering of 𝒜×ℬ against unsplit: 27/27 and 12/12 cells. |
| §5, UCJ paragraph | "[show UCJ equation]" | Added Eq. `eq:ucj` (the RM Eq. 5 form plus a final orbital rotation from t1, as in ffsim `UCJOpSpinBalanced.from_t_amplitudes`). |
| §5, UCJ paragraph (no brackets, unfinished) | "we 3 circuitc repetitions … 3 repetitions achieved better energies …" | Rewritten with the reps evidence (L = 3 lowest or within 0.9 %). I did not add an SI figure; `*_ucj_reps.pdf` exists in each report if you want one. |
| §5 (broken reference, not brackets) | "Appendix ??" | → `app:state_construction`. |

Legitimate mathematical brackets, left untouched: Eq. 10 E_φ[·]; Eq. 15 clip_[−π/4,π/4][·]; the Discussion's E_{S∼Γ}[·].

**Outside Numerics: not touched, listed for you.**
- §1, p. 1: "The Hilbert space is a big place [citation needed]." This may be deliberate humour; keep it or cut it.
- §6, p. 14: "UCJ, LUCJ, and the variationally optimized related states, [as well as I think the Krylov basis]". Needs a decision on Krylov states and a citation.
- §6.2, p. 15: "[I'm pretty sure SHCI still has a purely greedy heuristic]". Needs verification against Sharma et al. 2017.
- §6.2, p. 15: "[insert a super simple 2 qubit example or something like that]". Open extension, not a blocker.
- Undefined citations rendered "[?]": §6.2 (worst-case order), §6.3 (Tao–Wang–Zuo; Q-SENSE compressed encoding), App. 8.2 (×3). These are missing bib keys, not comments.

### UCJ product space: what Robledo-Moreno et al. actually do (checked 2026-10-28)

- **Paper, Materials and Methods, "Conservation of spin"** (Sci. Adv. 11, eadu9991, pp. 9–10; repo copy `docs/sciadv.adu9991-2.pdf`). The text reads: "we collect √d/2 samples and identify all unique configurations x_u … of length M/2 obtained from x↑(i) and x↓(i) … forming the set U(k) = {x_u}. The size of the set is upper bounded by |U(k)| ≤ √d. From U(k), we obtain the batch set S(k) = {x | x = x_u(i) ⊕ x_u(j) for all x_u(i), x_u(j) ∈ U(k)}."
  - The motivation, given just before this, is their (2e,2o) example: sampling |1001⟩ without |0110⟩ leaves no spin eigenfunction.
  - The bound |U| ≤ √d (√d/2 samples × 2 halves), with |S| = |U|² ≤ d, holds only if both halves feed one set.
- **What a string is.** A string is an occupation pattern of N/2 electrons in M orbitals. With N↑ = N↓ the same pattern can serve as the α part or the β part. Every element of U×U is one β string ⊕ one α string, so there are no "two-α" determinants.
- **PySCF.** `selected_ci.kernel_fixed_space(..., ci_strs=(strs_a, strs_b))` diagonalizes in exactly len(strs_a) × len(strs_b) (checked in pyscf 2.14 source). It does no pooling of its own. Pooling is a choice of which two lists to pass.
- **qiskit-addon-sqd 0.14.0** (wheel source checked):
  - `solve_fermion(open_shell=False)` (the default) documents: "CI strings from the left and right halves of the bitstrings are combined into a single set of unique configurations and used for both the alpha and beta subspaces".
  - The newer `diagonalize_fermionic_hamiltonian(symmetrize_spin=...)` exposes the same merge, but its default is off.
- **Our code.** `standard_sqd.py` passes separate α and β sets (𝒜, ℬ). That corresponds to `open_shell=True` / `symmetrize_spin=False`, not to the paper's recipe.

## 7. Needed outside Numerics (flagged, not edited)

1. **Discussion, first paragraph.** "Adaptive allocation improves accuracy within the tested fixed sampling families" no longer holds for the capped Fe₂S₂ family. Minimal replacement: "Adaptive allocation improves accuracy within the tested N₂ families and within the uncapped [2Fe–2S] family; with every angle capped, the [2Fe–2S] states cannot reach 175 configurations, and adaptive and uniform sampling stop at the same 0.28 mE_h floor."
0. **UCJ-SQD baseline (recommended before submission).** Pass the pooled string set for both spins (`(U, U)` with `U = sorted(set(A) | set(B))`) in `standard_sqd.py`'s split-spin branch, and rerun UCJ-SQD. That is Robledo-Moreno et al.'s construction exactly. The change can only lower UCJ-SQD energies, so the current baseline is slightly handicapped. The size of the effect is unknown, because the sampled strings are not stored in the result CSVs.
2. **Methods §4.2.** Eq. 16 defines φ^sect = 2‖Π̂ĤΨ‖, which has units of E_h, but the text says "units of Ha²" and ε₁ is in Ha². The code admits on D_res = ‖Π̂ĤΨ‖² (Ha²). The Numerics now states the relation explicitly. Either redefine the score in §4.2 or quote the threshold on φ^sect.
3. **Methods Eq. 15 and App. 8.1** describe the capped rule. If the legacy study stays in the SI, App. 8.1 could add one sentence on the earlier own-rows-only rule.
4. **Conclusions.** "shot allocation provides little advantage … suffering from success": for Fe₂S₂ under the capped rule, the lack of advantage coincides with a construction floor, not with exhausted improvement. Consider whether the sentence still says what you mean.
5. **Leftovers:** a stray "Figure" at the end of §3.3, and SI Figs. 8–9 captions ("Enter Caption").

## 8. Caveats

- N₂ (14o) fixed-family curves have one replicate. Statements about them are single-seed.
- The orbital optimization stops at its 20-iteration cap in essentially every run, so reported Q-SENSE energies may not be converged in the orbital step.
- Matched-accuracy numbers come from interpolation between budgets a decade apart.
- Labels assumed from the Oct 22 source: `eq:orbital-step`, `eq:pt-pair-angle`, `eq:sector-residual`, `eq:implementation-unweighted-pt`, `app:state_construction`. Check them against your current Overleaf source.
