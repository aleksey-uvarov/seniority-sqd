# Reviewer 2: do the conclusions follow?

Report: "Can we do better? PT coefficients for QSENSE states and my descent into madness". The primary text is `docs/solved/PT_angle_investigation.tex` (cited as `tex:L`), with PDF pages given too. Where the PDF and the .tex disagree, the .tex wins. The only difference I found is that the PDF drops the prime in the θ₂ₓ₂ atan2 formula (p.3). The .tex (L145) is correct.

All scripts and outputs are in `scratchpad/review/r2/`. They are read-only with respect to the repo: no runs, no git operations, and nothing over 1 minute.

| script | what it checks |
|---|---|
| `check_math.py` → `check_math.out` | Prop. 2, Lemma 1 (explicit 2nd quantization, open shell), Eq. 10 numbers, the c2-weight table |
| `check_remark1.py`, `search_order.py`, `sign_test.py` → `sign_test.out` | whether signs matter for the HF UCSF (hard-core-boson simulator, fitted to the cached UCSFs to ≤4e-3) |
| `check_hf_ucsf.py` → `check_hf_ucsf.out` | the actual HF-determinant amplitude in the cached UCSFs (arms A/F/C/M/G1i/...) |
| `hf_levels.py` → `hf_levels.out` | HF UCSF weight by number of pairs excited, against FCI |
| `ceiling_paradox.py` → `ceiling_paradox.out` | F∖C and C∖F supports with their FCI weights, saddle 2.50 Å |
| `ceiling_stable.py` → `ceiling_stable.out`, `ceiling_stable2.out` | the same for the stable frame, plus which rows carry the weight |
| `stats.py` → `stats.out` | paired t-tests, Holm correction, angle-source spread vs allocation gain |
| `dims.py` → `dims.out` | error vs dimension frontier, C against F and M |
| `correlation.out`, `noise.out` | en-csf vs oracle correlation on weighted rows; the size of the "noise" coefficients |

---

## Critical findings

### R2-01 | Critical | Discarded rows set F's ceiling: "the angles were never the main event" and "the problem is which CSFs and placements we sample, full stop" are wrong

**Location.**
- p.1 TL;DR (tex:61)
- p.8 §5.4 "Unsolved: the ceiling paradox" (tex:374)
- p.10 §5.7 (tex:472)
- p.23 C.3, "real selection rule, not something else to fix" (tex:926)
- Alg. 2 line 14, "genuine Slater–Condon disconnection … not an artifact" (tex:910)
- C.4 "The reference isn't the bottleneck" (tex:991)

**The claims.**
- The ceiling paradox is unsolved.
- In the stable frame, "infinite shots, PERFECT angles, and it still misses … the problem is which CSFs and placements we sample, full stop."
- en-csf's discarded rows (θ=0) are a real selection rule.
- The angles and the reference are not the bottleneck.

**The problem.** I resolved the paradox in about 60 lines from the stored UCSF caches and the FCI vector (`ceiling_paradox.py`, `ceiling_stable.py`).

*Saddle frame, 2.50 Å.*
- |F∖C| = 24 620 determinants carry only 2.3e-5 of the FCI weight.
- |C∖F| = 2 462 determinants (all seniority 4 and 6) carry 4.45e-4. That is 88% of everything F's support misses (5.07e-4 against C's 0.85e-4).
- 98 of en-csf's 194 discarded rows (θ=0) are nonzero in C. Their oracle partner weight is Σc₂² = 3.9e-4, and the top C∖F determinants are partners of exactly those rows.
- The ceiling code's only threshold is |coef| > 1e-14 (`oracle_fci_experiment.py: support_of`), so the "threshold" alternative is out.
- There is no paradox: a bigger set that is not a superset can be worse.

*Stable frame, 2.50 Å.* This is the dramatic case.
- F's reachable support holds only 0.8697 of the FCI weight; C's holds 0.9978.
- C∖F carries 0.130 of the FCI weight, all at seniority 4.
- 191 rows that F discards (tier `discarded`, "csf not connected / csf_ia not connected") are nonzero in C and carry Σc₂² = 0.1298.
- Two rows dominate:
  - CSF 2211112000, pair 6→7: c₁ = 0.254, c₂ = −0.254
  - CSF 2220111100, pair 2→3: c₁ = −0.253, c₂ = 0.253

  Each partner holds 6.5% of the ground state. Pair 2→3 has both orbitals inside ψref's doubly-occupied set. That is exactly the class C.3 calls "unreachable by construction … a real selection rule, not something else to fix".

*What the arms differ in.* F and C use the same CSFs and the same placements. The 2.1 mHa ceiling gap and the triplet/singlet flip (A/F a triplet at 4.78 mHa with the singlet 40.9 mHa up; C the singlet at 2.67 mHa) are decided entirely by which rows the angle rule zeroes. The zeros come from ψref (Aufbau, |⟨HF|FCI⟩| = 0.0083 in this frame) being H-disconnected from those CSFs.

At infinite shots, angle magnitudes are irrelevant: only the zero pattern matters (up to the 1e-14 cut). So "PERFECT angles" is the wrong framing. The right one is "en-csf's discard pattern" against "the oracle's nonzero pattern".

*Saddle frame at high budget.* F's ceiling of 0.71 mHa is already binding. Adaptive F at 1e7 is 0.82 mHa (within 0.11 of its floor), while M is 0.23 and C 0.25. F *cannot* reach 0.23. The F-vs-M verdict at 2.50 Å / 1e7 (tex:440) is therefore a property of the discarded tier, not of the angle values.

**Verdict.** WRONG for §5.7 "full stop", for C.3/Alg. 2 "real selection rule / not an artifact", and for C.4 "reference isn't the bottleneck" as a general statement. "Unsolved paradox" is OBSOLETE: it is solved by stored data. The TL;DR "never the main event" is OVERCLAIMED (High on its own; Critical together with the above, because it steers the re-run plan).

**Suggested replacement.**
- §5.4: "Solved: 98 of en-csf's 194 discarded rows are nonzero in the oracle; their partners hold 4.4e-4 of the FCI weight, 88% of what F's support misses. F∖C holds 2e-5."
- §5.7: "In the stable frame, en-csf discards 191 rows (H-disconnected from the near-orthogonal Aufbau ψref) whose partners hold 13% of the FCI weight; that is why A/F is a triplet at infinite shots. C, with the same CSFs, reaches 99.8%."
- C.3 and Alg. 2: change "selection rule" to "disconnection from ψref, a property of the first-order estimator, not of the ground state".
- TL;DR: "the angle *values* move the error by 1.4–3×; the en-csf *zero pattern* sets the infinite-shot floor (0.71 against 0.19 mHa saddle; a triplet against a singlet in the stable frame)".

**Missing control (cheap, needed).** F with `--supplement_en_by_mp2`, or a donor/MP2 fallback for discarded rows, at 2.50 Å, both frames: the ceiling plus uniform 1e6 and 1e7, 5 seeds. Until then the N2 re-runs (`thetaref0_nosupmp2`) bake in a known floor for the en-csf arm.

Note: Fe₂S₂ at Ω_ref = 10 has 0 discarded rows (cache `theta_summary`: 885 direct, 2635 donor), so this is an N₂/Ω_ref=0 problem. Fe₂S₂ is 75% donor instead.

### R2-02 | Critical (math) | Remark 1 is wrong: rotation signs do change sampling probabilities at 2.50 Å

**Location.** p.2 §2.1 Remark 1 (tex:107); also used for "sign agreement is mostly a vanity metric" and for item 3's "Π cos² (up to closed pair chains)".

**The claim.** "Unless pairs form a closed chain (i→a, a→b and i→b), no two products of rotations land on the same determinant, so sampling probabilities are products of cos² and sin² and the signs drop out."

**The problem.**
1. The stated condition is incomplete. The generic interference route is the 4-cycle: {(i,a),(j,b)} and {(i,b),(j,a)} reach the same pair configuration. The HF CSF has all 5×5 occupied→virtual pairs, so every doubly pair-excited configuration has 2 routes, every triple has 6, and so on. The builder itself documents this (`utilcsf.make_pair_ex_space_fast`: "E.g., ([3, 6], [2, 5]) vs ([3, 5], [2, 6])").
2. The builder also applies reverse moves with a sign flip. That creates return paths to Φ (for example (1,5),(2,6),(2,5)ʳᵉᵛ,(1,6)ʳᵉᵛ → HF), so amplitudes are sums of signed products.

**Numerical check (`sign_test.out`).** Seniority 0 is exactly hard-core bosons. I fitted the application order to the cached A/F/M/C UCSFs to max|Δc| ≤ 3.6e-3. Using the HF UCSF at 2.50 Å saddle:
- F with its own signs against F with the same |θ| but oracle signs moves TV = 0.074 of the probability.
- Individual configurations change by up to 20×, for example config 01356 goes from 0.0148 to 0.0008.
- Random sign patterns: median TV 0.077, maximum 0.53.
- At 1.10 and 1.50 Å the effect is ≤ 0.014: the angles are small there.
- With 8 HF pairs sign-disagreeing at 2.50 Å (`angle_checks.md`), the "vanity metric" verdict fails exactly where it was used.
- SQD energy depends on the sampled set only, so signs enter through sampling at finite shots. The ceilings are unaffected.

**Verdict.** WRONG (math).

**Suggested replacement.** "Signs drop out only if no two ordered products of rotations reach the same determinant. With ≥2 occupied and ≥2 virtual pairs on a CSF, 4-cycles ({ia,jb} vs {ib,ja}) and reverse moves make amplitudes signed sums. For the 2.50 Å HF UCSF, flipping to the oracle's signs moves 7% of the probability. Signs are second-order at 1.10/1.50 Å but not at 2.50 Å."

Missing control (cheap): F with |θ_F| and oracle signs on HF rows, uniform 1e5–1e7, 2.50 Å saddle.

---

## High findings

### R2-03 | High | "A STARVES the singlet. Why: … amplitude on the HF determinant" is incomplete; G1i is a counterexample to the stated mechanism

**Location.** p.8 §5.4 bullet 2 (tex:371); TL;DR (tex:61).

**The problem.** A, F and G1i differ *only* in the HF CSF's 25 angles: G1i has capped donor seeding, like A and F.

HF-determinant probability inside the HF UCSF, read from the caches (`check_hf_ucsf.out`):

| arm | HF-det probability |
|---|---|
| A | 9.3e-8 |
| F | 0.024 |
| G1i / M | 0.675 |

Yet at 1e5 shots, G1i gets 0/5 singlets (3.58 mHa, identical to A's triplet energy) and F gets 5/5. Weight by number of pairs excited (`hf_levels.out`):

| | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| FCI (seniority-0 part, normalized) | 0.30 | 0.34 | 0.28 | 0.08 |
| A | 0.000 | 0.0004 | 0.38 | 0.62 |
| F | 0.02 | 0.21 | 0.51 | 0.26 |
| G1i / M | 0.67 | 0.28 | 0.04 | 0.002 |

A starves HF and the single-pair partners. G1i starves the double and triple pair excitations. Both fail at 1e5; F covers every level and succeeds. The stated arithmetic is also off: the actual HF amplitude in A is 3.0e-4, not 9e-4, because of the other 20 pairs and interference. The direction is unaffected.

**Verdict.** OVERCLAIMED (the mechanism is half right).

**Suggested replacement.** "A leaves 1e-7 of the HF UCSF on HF and 4e-4 on single-pair partners (FCI: 0.30 and 0.34). MP2 angles on the same rows (G1i) starve the opposite end (doubles and triples 0.04 against 0.36 in FCI) and also miss the singlet at 1e5. The cap works here because its overshoot spreads HF's UCSF over every pair-excitation level."

### R2-04 | High | "en-csf vs the truth: basically uncorrelated" is driven by negligible-weight rows

**Location.** p.8 §5.4 bullet 4 (tex:373); it motivates What's next #3 (tex:485).

**The problem.** The all-row Pearson correlation (I get 0.075, 0.021, −0.016) and sign agreement (63/52/56%, which reproduce) are dominated by the 62/54/51% of rows where the oracle angle is 0 or comes from coefficients below 1e-3. On rows with oracle weight c₁²+c₂² > 1e-4 (`correlation.out`):

| geometry | rows | Pearson r | weight-weighted r | sign agreement |
|---|---|---|---|---|
| 1.10 Å | 181 | 0.92 | 0.99 | 0.93 |
| 1.50 Å | 221 | 0.66 | 0.94 | 0.80 |
| 2.50 Å | 245 | −0.11 | 0.09 | 0.67 |

At 2.50 Å the poor agreement is driven by the HF π→π* rows, where the cap still has the wrong sign.

**Verdict.** WRONG at 1.10/1.50 Å; SOUND at 2.50 Å.

**Suggested replacement.** "On rows with real FCI weight, en-csf tracks the oracle closely at 1.10 and 1.50 Å (weighted r = 0.99, 0.94) and fails at 2.50 Å (0.09), mainly on HF's own π→π* rows." What's next #3 then needs rewording.

### R2-05 | High | "Adaptive crushes everything" / "up to 17×" against "~2× at most" compares a best-case maximum with a typical value, and the gain fails at 2.50 Å

**Location.** p.1 TL;DR (tex:61); p.9 §5.6 bullet 1 (tex:439).

**The problem (`stats.out`).**

*Allocation gain (uniform ÷ adaptive error, same total shots; I checked the budget is a fair total across the 9 rounds):*
- 1.10 and 1.50 Å: 3.8× to 31×.
- 2.50 Å: 0.42× to 3.3×. Adaptive is *worse* for M at 1e6 (3.33 against 1.40) and for C at 1e5.

*Angle-source spread (max/min among F, M, C per cell):*
- Uniform: 1.44× to 3.04× (2.50 Å, 1e5: M 6.06 against C 2.00).
- Adaptive: up to 6.3× (2.50 Å, 1e6). That cell is spin-trap-confounded.

So "~2× at most" is false as stated. "Crushes" holds at 1.10 and 1.50 Å only, which are not the geometry that motivated the report. Adaptive's 9 intermediate diagonalizations are a classical cost that is not counted.

**Verdict.** OVERCLAIMED.

**Suggested replacement.** "At 1.10 and 1.50 Å, adaptive allocation cuts the error 4–31× at equal shots, while swapping F/M/C moves it 1.4–2.8×. At 2.50 Å adaptive gains are 0.4–3× and are confounded by the spin trap."

### R2-06 | High | The spin-trap mechanism is a selection rule of the en scorer, and the proposed first fix probably cannot work

**Location.** p.10 "Plot twist #3" (tex:446); What's next #1 (tex:483); action item 1 (tex:495).

**The problem.** `make_en_scorer` scores a state by Σ_unseen |⟨d|H|ψ₀⟩|²/(h_dd − E₀). Closed-shell (seniority-0) determinants are pure singlets and H commutes with Ŝ², so if the intermediate root ψ₀ is a triplet, ⟨d|H|ψ₀⟩ = 0. The seniority-0 states score zero and get no shots. Fig. 3 is the signature of a structural lock-in, not a correlation. The report calls this a "best guess"; it is close to a theorem.

The consequence for the plan: with `enrich_between_rounds = true` the bag becomes spin-complete, the roots become exact Ŝ² eigenstates, and a triplet root then gives *exactly* zero to seniority 0. Enrichment alone cannot break the lock-in. It can help only by changing which root is lowest. The diagnostic re-run in What's next #1 is therefore weak, and its "if they recover…" branch is likely to come back negative for the wrong reason.

"So it's a sampling problem, not a root-picking problem" is a false dichotomy. It is a root-picking problem *in the round loop* that causes a sampling problem.

**Verdict.** The mechanism is UNDER-claimed; the plan is MISDIRECTED.

**Suggested replacement.** Go straight to singlet targeting in the round-loop diagonalizer, on a spin-complete bag (enrichment plus the lowest S=0 root, or several roots keeping the singlet). Keep enrich-only as one arm if you like, but predict that it fails. This matters more for Fe₂S₂, whose spin ladder is denser.

### R2-07 | High | "So we keep the cap … here's why it's a good one" is post hoc, and "more accurate angles didn't buy better energies anyway" is contradicted by the report's own data

**Location.** p.8–9 §5.5 (tex:396).

**The problem.**
1. No cap value was ever tested (π/8, π/6, π/3), and π/4 was never put through the pre-registered criteria against alternatives. It won as the incumbent.
2. Per R2-03, the cap works at 2.50 Å *because* it overshoots. F puts 0.51 on double-pair excitations (FCI: 0.28) and 0.02 on HF (FCI: 0.30). That is not "no single pair can steal more than half".
3. The most accurate angles (C, the oracle) *do* beat F at 2.50 Å from 1e5 to 1e7. These are paired differences with every seed in the same direction, p ≤ 0.0015 (`stats.out` rows 39–43). For example, at 1e7: 0.81 against 1.33 mHa.
4. The pre-registered criteria were applied correctly (`selfref_decision.md`). However, the table's last column is 1.50 Å, while criterion (3) is defined at 1.10 Å, where G2 and G2d pass. The table does not show the criterion it claims to test.

**Verdict.** OVERCLAIMED.

**Suggested replacement.** "None of the self-row rules we pre-registered beat the cap. The cap is the incumbent heuristic, and it works at 2.50 Å saddle because it spreads HF's UCSF over every pair-excitation level. No cap value was scanned." Show criterion (3) at 1.10 Å.

### R2-08 | High | TL;DR "Capping them at π/4 fixes it" holds only for the saddle frame with uniform allocation

**Location.** tex:61.

**The problem.**
- Stable frame: F never reaches the singlet at 1e4–1e7 (§5.7). The cause is R2-01.
- Adaptive at 2.50 Å: F has 1/5 singlets at 1e4 and 0/5 at 1e5.
- The triplet in A comes from the self-row. The triplet in F's stable-frame and adaptive runs comes from other causes.

**Verdict.** OVERCLAIMED.

**Suggested replacement.** "Capping fixes the saddle-frame uniform runs; the stable frame (discard pattern) and adaptive 2.50 Å (spin trap) fail for other reasons."

---

## Medium findings

### R2-09 | Medium | §3 "Every rule is the same formula with a different energy" holds only for ψref's own rows

**Location.** tex:137–146.

**The problem.**
- r_EN = c₂ only on ψref's own row.
- For the other >99% of rows, en-csf's θ = atan2(c₂ sign c₁, |c₁|) with c₁, c₂ taken relative to ψref. It does not contain V = ⟨Φ|H|Φ'⟩ at all, so it is not of the form V/(E_est − E_Φ').
- MP2 corresponds to E_est = E_Φ + C_ia, a *pair-dependent* "ground-state energy", so it is not an estimate of E₀ in any consistent sense. Eq. (10) shows this correctly.

**Verdict.** OVERCLAIMED (scope).

**Suggested replacement.** "For ψref's own rows, every self-row rule we tried is r = V/(E_est − E_Φ'). MP2's E_est = E_Φ + C_ia differs per pair."

### R2-10 | Medium | The "Moral" ("positive c₂ ⇒ the right answer is mostly-Φ") is conditional, not general

**Location.** tex:206.

**The problem.** The constraint D ≥ E_Φ − E_low is correct (E₀ ≤ E_low variationally), and I recomputed the table: every entry and every "n.p." reproduces. But "mostly-Φ" follows only when D ≫ the pair's own lowering. At D = E_Φ − E_low (this pair carries all the correlation), BW equals the 2×2 and the partner wins.

**Verdict.** OVERCLAIMED.

**Suggested replacement.** "…means your reference energy is garbage. If the missing correlation D is large compared with this pair's own 2×2 lowering (many pairs share it, as at 2.50 Å), the single-route answer is mostly-Φ."

### R2-11 | Medium | "The oracle is NOT an upper bound"

**Location.** tex:370.

**The problem.**
- Nothing was ever an upper bound here. The intended claim is "FCI pair ratios are not the best angles for finite-shot SQD."
- The evidence at 1.10 Å holds up (paired C−F at 1e6: +1.90 mHa, p = 0.037; B is worse at 1e7: 1.56±0.39 against 0.80±0.21, Welch t ≈ 3.8). It is a single geometry at 1–2 budgets.
- The mechanism ("reaches fewer determinants") is consistent with `dims.out`: C yields fewer distinct determinants per shot. But C's infinite-shot ceiling is *better* (0.051 against 0.098 mHa at 1.10 Å), so this is a finite-shot concentration effect. Say that.

**Verdict.** OVERCLAIMED wording; direction SOUND.

**Suggested replacement.** "Oracle angles are not the best finite-shot angles: at 1.10 Å, 1e6, C is 1.9 mHa worse (p = 0.04, paired). They concentrate shots on fewer determinants even though their infinite-shot ceiling is better."

### R2-12 | Medium | "Big oracle angles are mostly NOISE": about half are noise, half are small but physical

**Location.** tex:372.

**The problem (`noise.out`).** Of the rows with |θ| > π/4 (191, 232, 221):
- 56, 95, 96 have max|c| < 1e-8. That is below the coefficient noise of a conv_tol 1e-13 solve (~3e-7), so these are genuinely noise, probably symmetry zeros leaking past the 1e-10 test.
- 100–130 rows have 1e-5 < max|c| < 1e-3. These are small but real.

**Verdict.** OVERCLAIMED.

**Suggested replacement.** "Mostly negligible: ~40% are at solver-noise level (|c| < 1e-8, above the 1e-10 zero test), the rest are real but carry < 1e-6 weight. Large ratios of tiny coefficients are physically right locally and irrelevant for SQD, and through cos θ they starve Φ."

The noise rows also make arm B partly a noise experiment. This favours raising the zero threshold to ~1e-6 if the oracle returns.

### R2-13 | Medium | The F-vs-M "beyond two standard errors" test with n = 5

**Location.** tex:440.

**The problem.** |t| > 2 at df = 4 is two-sided p ≈ 0.12 per test, over 22 tests. Recomputed paired t-tests (`stats.out`):
- 18 cells pass the 2-SE rule.
- 16 have p < 0.05.
- 9 survive Holm correction.

Calls that do not reach p < 0.05: 1.10 Å uniform 1e4 (p = 0.064) and 1.10 Å adaptive 1e5 (p = 0.073). The overall pattern holds (every seed agrees in direction in most cells): F is better at 1.10 and 1.50 Å, M at 2.50 Å from 1e6. But the 2.50 Å M wins at 1e6 and 1e7 are partly R2-01, F's 0.71 mHa floor.

**Verdict.** OVERCLAIMED in places; SOUND in direction.

**Suggested fix.** Report paired-t p (or the sign test) with the critical value t(4) = 2.78, and state the multiplicity.

### R2-14 | Medium | "What accurate angles DO buy: small subspaces" uses cherry-picked unequal pairs, while a fair analysis is stronger

**Location.** tex:443.

**The problem.** The quoted cells are not at equal error (0.80 against 0.99). A log-interpolated error-vs-dimension frontier (`dims.out`) is more convincing at ≥1e6 shots: at C's dimension, F's error is 2.7–7× larger (for example uniform 1.50 Å, 1e7: C 2.35 against F 13.6 at 19.3k determinants). At low budgets at 1.10 Å, C is *worse* per determinant (adaptive 1e4/1e5: 2.58 against 1.67, 0.63 against 0.33).

**Verdict.** SOUND direction, weak evidence as written.

**Suggested replacement.** Use the frontier comparison and state the low-budget exception. Note that oracle angles do not exist at scale; this is a statement about what an angle objective could buy.

### R2-15 | Medium | §5.3 "beautiful, useless" is not established

**Location.** tex:336.

**The problem.**
- The Cauchy–Schwarz cap at 2.50 Å (0.56) is *larger* than Aufbau's 0.35 overlap, so the bound cannot rule the complement reference out where it matters.
- The overlap actually achieved is not reported, and the complement reference never went through SQD.
- Per R2-01, ψref matters through which rows it H-connects (that decides the discarded tier). A seniority-4 ψref changes that pattern, so its usefulness is an empirical question.
- Prop. 3 itself and the dimension counts are correct.

**Verdict.** UNSUPPORTED.

**Suggested replacement.** "Empty at Ω = 0, 2; at Ω = 4 its overlap is capped at 0.16/0.28/0.56. Not tested in SQD." Report the achieved overlap.

### R2-16 | Medium | Action item 1's fix and "Done when" are under-specified

**Location.** tex:495–498.

**The problem.**
- A penalty λ(Ŝ² − S(S+1)) on a determinant subspace that is not spin-complete uses PŜ²P. Its eigenvalues are not S(S+1), so it only approximately enforces the spin. "A few roots, keep the singlet" likewise needs spin-pure roots.
- Both therefore need a spin-complete bag in the round loop.
- "Every seed ends on the singlet" can be met by root selection on a poor subspace.

**Suggested Done-when.** On a spin-complete bag, the round-loop root is S = 0. The final error and the lowest-singlet error in the subspace are reported, compared with uniform allocation, and ⟨S²⟩ appears in the tables.

### R2-17 | Medium | Item 3 (Π cos²): the quantity is approximate and has no demonstrated predictive value

**Location.** tex:502–514.

**The problem.**
- The actual HF weight in arm A is 9.3e-8, not 7e-7 (8× off) because of interference. In F it is 0.024, not 0.029 (`check_hf_ucsf.out`).
- More importantly, Π cos² does not predict failure. F (0.024) finds the singlet and G1i (0.675) does not (R2-03). "Warn below a threshold you pick" has no basis.

**Suggested fix.** Export the actual reference-determinant weight and the weight per pair-excitation level from the UCSF coefficients (both are already in the cache), not Π cos².

---

## Low findings

- **R2-18 (tex:173).** "goes NEGATIVE for eight pairs. That's the whole disaster." The 2→7 row has a positive EN gap (+0.22) and still gets c₂ = −0.95. The disaster is "the EN gap is short by D for every pair"; sign flips are the extreme case. OVERCLAIMED.
- **R2-19 (tex:173).** "MP2 got lucky. It isn't smart." This is fair: D is a global quantity and C_ia a per-pair integral. At 1.10 Å, |C_ia| − D spans 0.18–0.72 Ha, and in the minimal-basis H₂ dissociation limit C → 0 while D → U/2. Soften to "coincidental at this geometry, with no structural reason". Otherwise SOUND.
- **R2-20 (tex:669).** "exactly twice fcidump_to_utilcsf's V". Not exactly: h is not doubled, only the two-electron part is. Also, the code is not "failing to respect" anything. F = h + 2J − K with D_rr = 2 is simply the wrong formula. The correct total-density form is h + J[P] − ½K[P]. The code is textbook RHF. WRONG framing; the final formula is right.
- **R2-21 (tex:763, 781).** "Roothaan single-matrix operator ½(Fα+Fβ)" is imprecise. Roothaan/Guest–Saunders coupling operators have different closed-open and open-virtual blocks; ½(Fα+Fβ) is only one canonicalization of the diagonal blocks. "Population-weighted average" should be "convex combination with squared eigenvector components as weights" (the math is right).
- **R2-22 (tex:1065).** "θ3×3 → ϕ as H12 grows" is contradicted by its own table: at H12 = 1, θ3×3 = −0.311 and ϕ = +0.687. Say "departs from θ_PT, flipping sign by H12 = 1". Also, the decoupled-case vector in the table, (−0.949, +0.316), does not match the probe's output (−0.316, +0.949). The probe is physically right: E₂ < E₁, so Φ^(ia) dominates.
- **R2-23 (tex:442).** "All-π/4 is a disaster": U is the *best* arm at 1.10 Å uniform 1e7 (0.31 mHa) and adaptive 1e6, and at 1.50 Å adaptive 1e5 and 1e6. "Catches up" understates this; say "wins at the top budgets by brute force (1.8–3× more determinants)".
- **R2-24 (tex:441).** "Chemical accuracy" means the *mean* over 5 seeds is below 1.6 mHa. Say so in words, or use "all seeds < 1.6".
- **R2-25 (tex:446).** "Every adaptive cell that misses the singlet …" is correct as stated, and R2-06 upgrades it. "60–84 mHa" and "54.5 mHa" are internally consistent.
- **R2-26 (tex:336).** "about 0.05 above that" is unclear: above what?

---

## Conclusions that survive (SOUND)

- **Eqs. 2–4.** T|Φ'⟩ = −|Φ⟩ follows for any fermionic ordering once Φ' := ÂΦ (T Φ' = −Â†ÂΦ = −Φ). Checked in explicit 2nd quantization with odd numbers of SOMOs between i and a.
- **Lemma 1(i).** Trivial; correct.
- **Lemma 1(ii).** V = g_iaia ≥ 0 for any CSF or any M_s = 0 spin function with i doubly occupied and a empty. Analytically, E_aiE_ai → 2Â and ½·2 = 1; cross terms between different determinants of Φ are quadruple excitations. Numerically, 3 open-shell cases with random spin functions agree to 1e-10 (`check_math.out`). The sign is gauge-consistent: the rotation itself uses Φ' = ÂΦ. Positivity of (ia|ia) holds.
- **"r < 0 always in the single-route picture" (forward moves).** Correct. For reverse moves with Φ' := TΦ, V = −g. The report correctly limits itself to forward rows.
- **Eq. 5 and θ = arctan c₂ for the self-row.** Correct. θ₂ₓ₂ = ½ atan2(−2V, E_Φ' − E_Φ) is correct in the .tex.
- **Prop. 2.** Algebra verified; residual 4e-14 Ha against the integrals at 1.10 and 2.50 Å. C_ia ranges reproduce (−0.81 to −0.27; −0.74 to −0.47). The sidecar MO energies equal the Fock diagonal to 1e-7. Eight negative EN gaps at 2.50 Å. MP2 lands within −0.17 to +0.10 Ha of BW.
- **The c₂-weight table (p.4).** Every entry and every "n.p." reproduces. The bound D ≥ E_Φ − E_low is valid.
- **Prop. 3 and the dimension counts.** The Cauchy–Schwarz cap is correct.
- **C.2 footnote.** T² = −1 in both directions. Seniority-10 ψref couples only to Ω ≥ 6 (a two-body operator changes Ω by at most 4). Alg. 1's donors at Ω_ref ± 2, ± 4 are consistent with that.
- **B.1 MP2.** Amplitude g/[2(ε_i − ε_a)], pair energy g²/[2(ε_i − ε_a)], and the tbt ½ cancellation are all correct.
- **The A→F triplet fix in the saddle frame, uniform allocation.** Real and large.
- **Infinite-shot ceilings and supports.** They reproduce from `ceilings.json`, and the joint-optimization overlap (0.762 → 0.775) shows the product ansatz isn't the limit.
- **Adaptive ≫ uniform at 1.10 and 1.50 Å.** Shots are equal-budget totals, so this is real.
- **Appendix D.** Objections 1 and 2 are logically right. The "Update" is consistent: the eigenvector rule D recommends reduces to the 2×2 when ψref decouples, which is the >90% case and the worst rule.
- **C.4.** "Spin adaptation is the fix" holds *for the DMRG reference*.
- **The U and D baselines, the "Looks like a bug, isn't" items, and the data-hygiene warning in item 11.**

---

## Action items (Sec. 8) and What's next (Sec. 7)

### Action items

| item | real? | classification | reason / Done-when check |
|---|---|---|---|
| 1 Spin trap in the re-run plan | Yes. Both TOMLs have enrich=false at HEAD; the working tree already adds an UNLAUNCHED enrich=true N₂ block (another session). op.solve(n=1) confirmed. | **Necessary for correctness** of any adaptive 2.50 Å / Fe₂S₂ conclusion | Per R2-06, enrich alone likely won't break the lock-in; do singlet targeting on a spin-complete bag. Done-when per R2-16. |
| 2 Fe₂S₂ MP2 orbene "broken" | Yes (`orbene = "broken"` at HEAD; policy doc says deferred). en-csf's independence from orbene is correct when supplement is off. | **Necessary for correctness** of any Fe₂S₂ angle-source claim | Labelling the arm "historical MP2" is an acceptable fix. |
| 3 Export Π cos² | Real gap | Hygiene | Π cos² is approximate (8× off for A) and not predictive (R2-17). Export the actual reference-determinant weight and the per-level weights instead; drop the threshold warning. |
| 4 Code-aware cache key (AST hash) | Real risk (manual bump history) | Hygiene, and over-engineered as specified | A hash of the raw source bytes, plus storing the hash in the manifest with a warning on mismatch, is enough. AST normalization adds complexity for little gain. A test that editing the angle code changes the key is the right Done-when. |
| 5 Ceiling-paradox tool | The question is real | **Unnecessary as a repo tool** | Answered in ~60 lines from the caches (R2-01). The necessary action is the *science* test: F with `--supplement_en_by_mp2` (or a donor fallback) for discarded rows. |
| 6 Direction-aware pair_is_applicable | Real (builder accepts nocc_i + nocc_a == 2 both ways); latent: 0 reverse rows | Hygiene | An assert for canonical placement in compute_per_csf_thetas is the cheap version. Not needed for upcoming results. |
| 7 Promote oracle gauge conversion; zero threshold | Real | Unnecessary now (oracle archived) | If revived, set the threshold above solver noise (~1e-6), per R2-12. |
| 8 per_state_seeding default | Real | Hygiene | The TOMLs set it, so no current result depends on the default. |
| 9 Spin readout by position | Real fragility; correct today (R-35) | Hygiene | A one-line assert that PyCI's wfn determinant order equals the input order would do. |
| 10 Docs | Real | Hygiene | — |
| 11 The 8.1±5.2 baseline mixes eras | Real | **Necessary** wherever the number is quoted; otherwise hygiene | — |
| **MISSING A** | — | **Necessary** | Discarded-tier fix or control for N₂ en-csf (`--supplement_en_by_mp2` or a donor fallback). The re-runs are `nosupmp2` with Ω_ref = 0, so the en-csf arm carries a 0.71 mHa floor (saddle) and a 13%-weight hole (stable). Either enable it or report the floor as the cause. |
| **MISSING B** | — | Hygiene / diagnostic | Count discarded and donor rows on every run in the result tables (Fe₂S₂ is 75% donor). |

### What's next

| item | classification | comment |
|---|---|---|
| 1 Enrich re-run, then spin targeting | Necessary, but reorder | Do spin targeting on a spin-complete bag directly (R2-06). |
| 2 Kill the ceiling paradox | Done (R2-01) | Replace with "test `--supplement_en_by_mp2` / donor fallback for discarded rows; ceiling plus 1e6/1e7". |
| 3 What does en-csf add over MP2 on donor rows | Right question, wrong premise | The premise "don't correlate with the truth" is false on weighted rows at 1.10/1.50 Å (R2-04). |
| 4 Angle objective for compactness | Research, fine | — |
| 5 Stable frame: smarter CSFs/placements | Premise wrong | The stable-frame failure is the discarded tier (R2-01), not the CSF/placement choice. C reaches 99.8% of the weight with the same CSFs. |
| 6 Fe₂S₂: cap firing and Π cos² | Fine, but incomplete | Also measure donor accuracy, since Fe₂S₂ is 2635/3520 donor rows. |
| **MISSING** | Necessary | Any Fe₂S₂ evidence at all. Every Part I conclusion is from one molecule (N₂/cc-pVDZ 10o10e), so scope the TL;DR as "on N₂". |
| **MISSING** | Diagnostic | A cap-value scan (π/8, π/6, π/4, π/3) at 2.50 Å saddle, uniform 1e5/1e6 (R2-07). |
| **MISSING** | Diagnostic | Sign control: F with oracle signs at 2.50 Å (R2-02). |
| **MISSING** | Hygiene | More seeds (≥10) in the cells where verdicts hinge on t ≈ 2 (R2-13). |
