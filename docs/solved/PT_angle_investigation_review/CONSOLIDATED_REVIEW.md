# Consolidated adversarial review — `docs/solved/PT_angle_investigation.tex` (2026-10-01)

Three independent reviewers; read-only; no repo file touched; no SQD/driver run launched.
Detail files (every finding has tex line, PDF page, evidence script and suggested replacement text):

- `REVIEW_R1_premises.md` — 27 findings + confirmed list
- `REVIEW_R2_conclusions.md` — 26 findings + action-item table + "what survived"
- `REVIEW_R3_style.md` — top 10, R3-01..73, keep list, cut list (~18–20% saving)

The evidence scripts these reviews cite (paths like `r1/…`, `r2/…`) were written to a session scratch directory. They were not copied into the repo, and that directory does not persist.

Findings that two reviewers reached independently are merged below. Items marked (✓) were re-checked by the coordinator.

---

## A. Findings that change conclusions

### A1. The discarded rows are not a selection rule, and they set F's ceiling (R2-01, R1-04) (✓)
- Saddle 2.50 Å: |C∖F| = 2 462 determinants hold 4.45e-4 of the FCI weight, 88% of what F's support misses. |F∖C| = 24 620 determinants hold 2.3e-5. The difference comes from 98 of en-csf's 194 discarded (θ=0) rows, which the oracle switches on. The ceiling code's only cut is |coef| > 1e-14. That resolves the "ceiling paradox": a larger set that is not a superset can be worse.
- Stable 2.50 Å: F's support holds 0.870 of the FCI weight, C's 0.998. The 191 rows F discards carry 0.130. Two rows dominate at 6.5% each: `2211112000` 6→7 and `2220111100` 2→3. The 2→3 pair lies inside ψref's doubly-occupied set, the exact class C.3 calls "unreachable by construction". Coordinator check: `stable_HF/ceilings.json` maps key `49d59702`→F and `4aaee2d3`→C.
- Cause (R1-04): the donor table is built from one canonical placement (`l_pair_ex=False`, commit d5f0eabf, a documented trade-off). Building it from all placements gives 285/0/241 discarded rows, against 382/194/194 now. The current discarded set includes virtual–virtual pairs.
- F's 0.71 mHa ceiling already binds in the saddle frame: adaptive F at 1e7 is 0.82 mHa, while M reaches 0.23 and C 0.25.
- **Wrong as written:**
  - §5.7 "which CSFs and placements we sample, full stop": F and C use the *same* CSFs and placements.
  - Alg. 2 line 14 and C.3 "real selection rule, not something else to fix".
  - The F-vs-M verdict at 2.50 Å/1e7, which reflects the discard tier, not the angle values.
  - TL;DR "the angles were never the main event". Angle *zeros* matter; angle *values* matter less.
- **Missing control:** F with `--supplement_en_by_mp2` (or all-placement donors) at 2.50 Å, both frames. Fe2S2 at Ω_ref = 10 has no discarded rows, so this is an N2 problem.

### A2. The re-runs have already launched (R1-01) (✓)
- Sec. 8's opener says "Nothing in `studies/*_important_reruns.toml` has launched yet, so items 1 and 2 are cheap NOW". That is false. They ran 2026-10-01 03:40–11:23 (`docs/solved/2026-10-01_fseventsd_memory_and_sweep_pressure.md`):
  - N2: 193 en-csf runs ok and 1 failed per geometry, 193 MP2 runs ok.
  - Fe2S2: 867 runs ok for each angle source.
- Fe2S2 MP2 ran with `orbene="broken"`, so item 2 becomes "label as historical MP2", not "pick before launch".
- N2 en-csf ran with `orbene="sidecar"`, not `diag_h1`.
- The N2 en-csf re-runs had no MP2 supplement (`nosupmp2`), so they carry the A1 floor.
- The working tree (since 15:27) already has unlaunched `enrich_between_rounds = true` arms, so item 1 is partly stale.

### A3. Remark 1 is wrong: signs can interfere (R2-02)
- Pairs {i→a, j→b} and {i→b, j→a} reach the same determinant without any closed chain.
- The builder also applies reverse moves, and its own comment acknowledges the first case.
- R2 fitted a simulator to the cached UCSFs (within 4e-3). At 2.50 Å, swapping F's HF-row signs for the oracle's moves 7% of the sampling probability, with some configurations changing 20×. Random sign flips move up to 53%.
- "Sign agreement is a vanity metric" fails at exactly the geometry where it was used. The effect is small at 1.10 and 1.50 Å.

### A4. "en-csf vs the truth: basically uncorrelated" comes from noise rows (R1-02, R2-04)
- The 0.15/0.03/−0.03 correlations reproduce only over all rows, which are dominated by the oracle-noise rows the previous bullet dismisses.
- On rows with real FCI weight (c1²+c2² > 1e-4):

  | geometry | Pearson (R1) | sign agreement (R1) | weighted correlation (R2) |
  |---|---|---|---|
  | 1.10 Å | 0.92 | ~91% | 0.99 |
  | 1.50 Å | 0.66 | ~80% | 0.94 |
  | 2.50 Å | −0.11 | ~65% | 0.09 |

- The failure is specific to 2.50 Å. Sec. 7 item 3's premise ("they don't correlate with the truth") holds only there.

### A5. The spin trap is structural; the planned first fix (`enrich_between_rounds`) probably makes it worse (R2-06)
- The `en` scorer's numerator is ⟨d|H|ψ0⟩. When ψ0 is a spin eigenstate with S > 0, that numerator is exactly zero for every closed-shell (seniority-0) determinant, because a closed-shell determinant is a pure singlet and H commutes with S².
- With spin completion between rounds, the intermediate roots become exact spin eigenstates, so a triplet round sends exactly zero shots to seniority 0.
- Recommendation: go straight to singlet targeting (spin penalty or multi-root, keeping the singlet) on a spin-complete set. This affects What's next #1 and action item 1.
- (Coordinator note: the argument is sound for spin-pure intermediate roots. Without completion the roots are only approximately pure, so the effect is "nearly zero", which matches Fig. 3.)

## B. Overclaims a reader would act on

| # | Claim | What the data say | Source |
|---|---|---|---|
| B1 | TL;DR "~2× at most" (angle sources) vs "up to 17×" (adaptive) | Angle sources move the error 1.4–3.6× even in all-singlet cells, 6.3× counting spin-trap cells. Adaptive gives up to 19.9× (F), 20.3× (M), 31× (C). At equal total shots, adaptive gains only 0.4–3.3× at 2.50 Å and is *worse* for M at 1e6 and C at 1e5. "Adaptive crushes everything" is false at the geometry that motivated the report. The qualitative point (allocation > angles at 1.10/1.50 Å) survives. | R1-05, R2-05 |
| B2 | "A STARVES the singlet" via HF-determinant amplitude | Incomplete. G1i keeps 0.675 on HF and still gets 0/5 singlets at 1e5, while F keeps 0.024 and gets 5/5. Per pair-excitation level, MP2 angles starve the double/triple pair excitations (0.04 vs 0.36 in FCI). The cap works because its overshoot covers every level. | R2-03 |
| B3 | "Keep the cap … more accurate angles didn't buy better energies" | The cap value was never scanned. Criterion (3) is "at 1.10 Å" but the table shows 1.50 Å. C beats F at 2.50 Å from 1e5 to 1e7: paired, every seed in the same direction, p ≤ 0.0015. | R2-07, R3 top-10 #10 |
| B4 | TL;DR "Capping … fixes it" | Holds only for saddle frame + uniform allocation. The stable frame fails because of A1, and adaptive 2.50 Å fails because of A5. | R2-08, R3 |
| B5 | Alg. 2 donors from Ω_ref−2, −4 | Code uses ±2, ±4 (≥ 0), as Alg. 1 says. The report contradicts itself. | R1-03, R3 |
| B6 | Item 6: the reverse move applies "a sign flip, as it should" | `list_ex_coef *= -1.0` sits inside the per-determinant loop (`utilcsf.py:831`, loop at :800), so the CSF is multiplied by (−1)^(n_dets). Reverse moves on 2- and 6-determinant CSFs get the wrong sign against openfermion's E_ia − E_ai. Latent today (0 reverse rows), but item 6's own to-do would route rows through this branch. | R1-06 (✓) |
| B7 | p.23 "after" split 3158/285, coverage 36/45 | A superseded intermediate state, never flagged. Current main is 3061/382. | R1-04, R3 |

## C. Medium (correct in direction, wrong in detail)
- **A's spin:** arm A is "a triplet in every cell"; at 1e4 shots, 3 of 5 seeds are quintets (R1).
- **Seeding mode not labeled:** p.7/8 vs p.9 numbers differ (2.51 vs 2.67; 6.03 vs 6.45). Both are right: shared random stream vs `--per_state_seeding`. Say so in the captions. Stored F runs went through the deprecated `--theta_ref_hf` path, with identical angles (R1, R3).
- **D.4 eigenvector swapped:** the probe prints (0, −0.316, +0.949), not the report's (0, −0.949, +0.316). The same error is in `docs/three_state_theta_alternative.tex`. Also, "θ3×3 → ϕ as H12 grows" is contradicted by the report's own table (R1, R2).
- **`make_Umat` does not exist:** main's function is `make_and_apply_U_matrix`. The ordering conclusion is correct (R1).
- **B.1 Fock section:**
  - It conflates two functions both named `fcidump_to_utilcsf`.
  - "Exactly twice" is wrong.
  - The code builds the textbook closed-shell Fock; the text's mixed density convention is the problem, not the code.
  - B.2's "Roothaan operator" wording is imprecise (R1, R2).
- **§3 "Every rule is the same formula":** holds for ψref's own rows only. For other rows, en-csf's atan2(c2 sign c1, |c1|) contains no V. MP2's E_est = E_Φ + C_ia is pair-dependent (R2-09).
- **"Moral" (positive c2 ⇒ mostly Φ):** true only when D is large (R2-10).
- **"The oracle is NOT an upper bound":** say "pairwise-FCI angles are not the best finite-shot angles" (R2).
- **"Big oracle angles are mostly NOISE":** only ~40% have |c| < 1e-8. The rest are small but physical, so "negligible weight" is the right word (R2).
- **Statistics:** a 2-SE test with n = 5 is p ≈ 0.12. With Holm correction, 9 of 18 F-vs-M calls survive. The "~40% fewer determinants" claim compares cells at unequal error; use the error-vs-dimension figure instead (R2).
- **Unverified:** "8.1 ± 5.2 mHa" appears nowhere in the repo or on the tag (R1).

## D. Action items (Sec. 8): R2's triage, adjusted for A2

| Item | Verdict | Note |
|---|---|---|
| 1 spin trap | **Necessary** | Rewrite per A5: singlet targeting, not just `enrich_between_rounds`. Note the arms already in the working tree. |
| 2 Fe2S2 MP2 fairness | **Necessary** | Already ran with `broken`, so label it "historical MP2" and draw no angle-source conclusions. |
| 3 count the caps | Hygiene | Export the actual reference-determinant weight; ∏cos² is 8× off for A and does not predict failure (B2). |
| 4 code-aware cache key | Hygiene | A plain source-file hash is enough; the AST version is over-engineered. |
| 5 ceiling-paradox tool | Unnecessary now | A1 already answered it; the follow-up is the supplement-MP2 control. |
| 6 applicability rule | Hygiene, plus the B6 bug | Fix the sign flip before making `pair_is_applicable` direction-aware. |
| 7 oracle utility | Unnecessary unless the oracle returns | |
| 8 per-state seeding default | Hygiene | |
| 9 spin readout | Hygiene | |
| 10 docs | Hygiene | Fix the `make_Umat` name. |
| 11 data hygiene | **Necessary wherever quoted** | The source of 8.1 ± 5.2 is unknown. |
| *missing* | **Necessary** | en-csf discarded rows on N2 (A1): run or document before interpreting the re-runs. |
| *missing* | Recommended | Any Fe2S2 evidence for Part I (all conclusions are N2-only); a cap-value scan; an oracle-sign control (A3); more seeds where t ≈ 2. |

## E. Style (R3; see `r3/REVIEW_R3_style.md` for replacement LaTeX)
1. **The cast is used before it is defined:** ψref, c1/c2, oracle, HF rows, saddle frame and Ω appear in Secs. 2–3. Seniority is only defined in App. C.4. Fix: add a "Cast" box at the end of Sec. 1 or move Alg. 1 up.
2. **Overloaded symbols:**
   - D has 5 meanings (correlation gap, arm D, density, bond dimension, determinant). Rename the gap δ.
   - c1/c2 mean EN coefficients in one place and FCI coefficients in another; write the oracle as C_Φ/C_Φ′.
   - `en` scorer vs EN angles: add a one-line definition of the scorer.
3. **Same cell, different numbers:** give each table caption a provenance line (seeding mode, commit) and use one singlet notation "(n/5)".
4. **TL;DR:** replace per A1, B1 and B4 (draft in R3).
5. **Figures:**
   - Figs. 2, 4, 5, 6, 7 are never `\ref`'d.
   - Figs. 4–5 have duplicate legends, ~4 pt text, and Ha axes while the text uses mHa.
   - Figs. 6–7 (Fe2S2) predate the cap commit.
   - C.1 and C.3 are empty headings followed by `\newpage`.
6. **Duplication:** the rotation identity appears 3×, the algorithm 2× (and they contradict), the reference-overlap table 3×, "searches only the sampled space" 6×. Condense the Part II copies to pointers (author's call; nothing deleted without your say).
7. **Sec. 7 vs Sec. 8:** Sec. 7 items 1, 2 and 6 restate Sec. 8 items 1, 5 and 3; make them pointers. Give every item a "Done when".
8. **Noise asides:** keep the voice but make each aside carry its information (specific rewrites in R3).
9. **Rendering bugs:**
   - `\texttt{--flag}` prints an en dash (13 places), so copy-pasted flags break. Use `-{}-` or a `\cli` macro.
   - `\psiref` contains `\ket`, which renders "⟨|ψref⟩|".
   - The "PRIME AI paper" running header is a template leftover.
   - The orange TODO on p. 24 is still there.
   - Typos, including "doesn0t".
10. **Length:** ~4.5–5 pages can go without losing information; 1.8 pages of that is whitespace plus the Fig. 4–5 legends.

## F. What survived (confirmed by R1 and/or R2)
- **All the core math:**
  - Eqs. 2–4.
  - Lemma 1(i) and 1(ii), the latter checked in explicit second quantization on open-shell CSFs with random spin functions.
  - Proposition 2 (to 4e-14 Ha against the integrals).
  - Eqs. 10–11 and every cell of the c2-weight table, including each "n.p.".
  - Proposition 3 and its dimension counts.
  - The C.2 footnote and the seniority-coupling rules.
  - The MP2 ½ cancellation and the "Looks like a bug, isn't" entries.
  - Appendix D's two objections.
- **Every number re-derived from FCIDUMPs:**
  - FCI energies, overlaps, D, P(Ω) and the Cauchy–Schwarz caps.
  - The 5-row table and the mean |Δsin²θ| table.
  - The ∏cos² table.
  - The tier splits, oracle-noise counts and positive-ratio counts.
  - E_HF + E(2) = −108.334.
- **Every stored SQD, paired and ceiling table cell** (including the F-vs-M verdicts), plus the commit and ledger facts.
- **The A → F fix** in the saddle frame (uniform allocation) is real, and adaptive gains at 1.10 and 1.50 Å are real at equal total shots.
