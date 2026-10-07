# Reviewer 1: premise verification
## "Can we do better? PT coefficients for QSENSE states and my descent into madness"

- **Source reviewed:** `docs/solved/PT_angle_investigation.tex` (snapshot: `r1/report_snapshot.tex`, 1151 lines). The tex and the PDF text agree; no discrepancies found.
- **Locations** are given as PDF page / section / tex line.
- **Scripts and outputs:** all are in `r1/` (abbreviation for `/private/tmp/claude-501/-Users-rodrigo-Desktop-my-repos-seniority-sqd/820281c6-8add-4c19-b457-79a06aab0cb3/scratchpad/review/r1/`).
- **Scope:** nothing in the repo was modified, and no SQD or driver run was launched.

Recomputation scripts:

| script | what it computes |
|---|---|
| `fci_checks.py` → `fci_checks.out` | FCI from the FCIDUMPs (pyscf direct_spin1), with HF-row V, Δ, ε, C_ia, D, all rules, oracle ratios, P(Ω), E(2) and ∏cos² |
| `c2_table.py` | every cell of the p.4 c2 table |
| `hfrows_prodcos.py` | ∏cos²θ from `selfref_rules/hf_rows_*.csv` |
| `agg_results.py` → `agg_saddle.txt` | aggregation of `oracle_fci_angles/{,stable_HF/}results.jsonl` |
| `paired_checks.py` | per-seed spin trap, F-vs-M 2-SE tests, uniform/adaptive and angle-source ratios |
| `oracle_counts.py`, `corr_variants.py` | oracle noise counts, positive-ratio counts, correlation/sign-agreement variants |
| `reverse_sign_test2.py` | sign of the reverse pair excitation in `make_pair_ex_space_fast` |
| `lemma_check.py` | Lemma 1(ii) on open-shell CSFs with the pipeline's own Φ′ |
| `complement_checks.py` | sen-0 sector minus HF |
| `pattern_weights.py` | max per-pattern FCI weight at 2.50 Å |
| `probe.out` | rerun of `study_amplitudes/three_state_theta_probe.py` |

---

## Findings

### R1-01 | Critical | "Nothing has launched yet" is false

**Location:** p.11, Sec. 8 intro (tex l.492): *"Nothing in studies/\*_important_reruns.toml has launched yet, so items 1 and 2 are cheap NOW and expensive later."* Also item 2, l.500: *"pick the denominator before launch"*.

**Claim:** The 2026-09-30 re-runs have not been launched.

**What I found:** They ran on 2026-10-01, before the report was written (tex mtime 15:16).

- `experiments/N2_sweep_important_reruns/` and `experiments/Fe2S2_sweep_important_reruns/` hold about 3,845 files each, written from 03:44 on 2026-10-01, plus `sweep_manifest.jsonl` and `param_sweep_results_*_2026100103.jsonl`.
- Counting `status` over all `param_sweep_results*.jsonl`:

  | system | en-csf | MP2 |
  |---|---|---|
  | N2 (per geometry) | 193 success + 1 failed | 193 success |
  | Fe2S2 | 867 success | 867 success |

- The Fe2S2 MP2 arm ran with `orbene-broken` (directory name), so item 2's "pick the denominator before launch" is already too late.
- The N2 en-csf arm ran with `orbene-sidecar`, not `diag_h1` as at HEAD.
- The repo's own page says the same: `docs/solved/2026-10-01_fseventsd_memory_and_sweep_pressure.md` (*"During studies/{n2,fe2s2}_important_reruns.toml (2026-10-01 03:40 to 11:23) …"*).

**Verdict:** WRONG. The "cheap NOW" urgency of items 1 and 2, and the to-do in item 2, rest on this premise. The user's memory note ("not launched", 2026-09-30) is also out of date.

**Suggested text:** "The main en-csf and MP2 arms of `studies/{n2,fe2s2}_important_reruns.toml` ran on 2026-10-01 (03:40–11:23), with `enrich_between_rounds = false` and, for Fe2S2 MP2, `orbene = "broken"`. Items 1 and 2 now mean additional arms and caveats on those results, not changes before launch."

---

### R1-02 | Critical | "en-csf vs the truth: basically uncorrelated" is driven by rows the report itself calls noise

**Location:** p.8, Sec. 5.4, 4th bullet (tex l.373): *"Correlation 0.15, 0.03, −0.03 (saddle 1.10, 1.50, 2.50 Å), sign agreement 63%, 52%, 56%."* This feeds Sec. 7 item 3 (l.485): *"they don't correlate with the truth."*

**Claim:** en-csf angles are essentially uncorrelated with the oracle at all three geometries.

**What I found:** The numbers reproduce only as Pearson r and sign agreement over every row where both θ are nonzero (n = 1179/1549/1616): r = 0.150/0.034/−0.023 and sign agreement 0.627/0.519/0.555 (`r1/corr_variants.py`, `r1/oracle_counts.py`).

That row set is dominated by oracle "ratio of two nothings" rows. The bullet directly above (l.372) calls exactly those rows NOISE (188/204/185 of the oracle |θ| > π/4 rows have max(|c1|,|c2|) < 1e−3).

Restricting to rows with real FCI weight (c1² + c2² > 1e−4; 181/221/245 rows, the report's own "rows with real weight" set from Sec. 2.2) gives a different picture:

| rows | Pearson r (1.10 / 1.50 / 2.50 Å) | sign agreement |
|---|---|---|
| all weighted rows | **0.92 / 0.66 / −0.11** | 91–93% / 80% / 65–67% |
| donor-tier weighted rows (146/187/211) | 0.56 / 0.28 / −0.15 | 91% / 77% / 67% |

`selfref_rules/angle_checks.md` already reports the weighted sign agreement for the cap rule as 91% / 80% / 65%.

**Verdict:** WRONG as a conclusion (the numbers are reproducible under a contaminated definition). en-csf tracks the truth well at 1.10 Å, moderately at 1.50 Å, and is uncorrelated only at 2.50 Å.

**Suggested text:** "On rows with real FCI weight (c1² + c2² > 10⁻⁴: 181/221/245 rows), r(θ_en-csf, θ_oracle) = 0.92, 0.66, −0.11 and sign agreement 91%, 80%, 65% at 1.10, 1.50, 2.50 Å (donor rows only: r = 0.56, 0.28, −0.15). Over all rows the correlation is ~0, but that is the oracle's noise rows talking." Rewrite Sec. 7 item 3 accordingly.

---

### R1-03 | High | Algorithm 2 states the wrong donor seniorities

**Location:** p.22, Alg. 2 line 10 (tex l.906): *"harvested CSFs of seniority Ωref − 2, Ωref − 4"*.

**Claim:** Donors are harvested from seniorities below the reference only.

**What I found:** `per_csf_thetas.connected_donor_seniorities` returns `{Ωref−4, Ωref−2, Ωref+2, Ωref+4}` filtered to values ≥ 0 (l.522–531).

- For N2 with Ωref = 0 the donors are {2, 4}, which is *Ωref + 2, +4*. Alg. 2 as written would give an empty donor set.
- For Fe2S2 with Ωref = 10 the donors are {6, 8}; 12 and 14 are skipped as unrealisable.
- Algorithm 1 (p.6, l.266, "Ωref ± 2, ± 4") is correct, so the report contradicts itself.

**Verdict:** WRONG.

**Suggested text:** "seniority Ωref ± 2, ± 4 (those ≥ 0 and realisable)".

---

### R1-04 | High | "Discarded = genuine selection rule" is false on current main; p.23's coverage story is from a superseded code state

**Location:**
- p.22, Alg. 2 line 14 (l.910): *"Discarded … a genuine Slater–Condon disconnection (rank > 4, or symmetry-forbidden) … verified to be a real selection rule and not an artifact"*.
- p.23 (l.926): *"before/after the seeding fix … donor 388 → 3158, discarded 3055 → 285. Coverage … 11/45 → 36/45; the remaining 9 are pairs where both i, a sit inside |ψref⟩'s own doubly-occupied set … a real selection rule, not something else to fix."*

**What I found:** On current main, discarded rows exist mainly because the donor table is built with `l_pair_ex=False` (d5f0eabf). `build_donor_theta_table`'s docstring calls this "a deliberate trade" that leaves pairs "with no donor at all". Data from `angle_condition_summary.csv` plus the en_csf and en_csf_prefix CSVs:

| geometry | prefix condition (donors from all placements) | current main | what the difference is |
|---|---|---|---|
| 1.10 Å | 32/3158/285 | 32/3061/382 | the extra 97 rows are the virtual–virtual pairs (6,7), (6,8), (6,9), (7,8), (7,9), which are *not* in ψref's occupied set |
| 1.50 Å | 36/3439/**0** | 36/3245/194 | all 194 discarded rows are new |
| 2.50 Å | 23/3211/241 | 58/3223/194 | the pair sets differ |

`docs/unsolved/pt_angles_reference_choice.md` l.118–121 documents exactly this 3158/285 → 3061/382 shift.

p.23's after-state (3158/285; 36/45) is therefore an intermediate state the report never says was superseded, and the Part I numbers (32/3061/382) contradict it without explanation.

**Verdict:** WRONG for current main. The p.23 numbers are CONFIRMED only as history.

**Suggested text:** For Alg. 2 l.14: "Discarded (θ = 0): no donor for this (i, a) in the canonical-placement donor table. With donors from all placements (pre-d5f0eabf) there were 285/0/241 such rows instead of 382/194/194; the difference is the cost of `l_pair_ex=False`." For p.23, add: "(Superseded by d5f0eabf: 32/3061/382, and the discarded set now also contains the virtual–virtual pairs (6,7)–(7,9).)"

---

### R1-05 | High | The "~2× at most" (angle source) and "up to 17×" (adaptive) headline numbers are both understated

**Location:**
- p.1, TL;DR (l.61): *"swapping angle sources moves the error by ∼2× at most. Adaptive shot allocation moves it by up to 17×."*
- p.9, Sec. 5.6 bullet 1 (l.439): *"The best you can do by swapping angle sources is ∼2×."*

**What I found** (`r1/paired_checks.py` on `allocation_comparison_{cells,seeds}.csv`):

*Angle source (max/min error over F, M, C in one cell):*
- In cells where every seed of all three arms is a singlet:
  - adaptive 1.50 Å 10⁵: M 5.73 vs C 2.03 → **2.8×**
  - adaptive 1.10 Å 10⁵: M 1.44 vs F 0.53 → **2.7×**
  - adaptive 2.50 Å 10⁷: F 0.82 vs M 0.23 → **3.6×**
- Including spin-trap cells: up to **6.3×** (adaptive 2.50 Å 10⁶). The self-ref table's Ab vs F at 2.50 Å 10⁶ is 6.45/1.91 = 3.4×.

*Adaptive gain (uniform/adaptive error, same arm and shots):*
- F: 3.85/0.23 = 16.8× at 10⁶ (this is the quoted 17×), but **19.9×** at 1.10 Å 10⁵ (10.62 → 0.53).
- M: 20.3× (matches the report).
- C: **31×** (1.10 Å 10⁶).

**Verdict:** WRONG as stated. The qualitative conclusion (allocation matters more than angle source) survives.

**Suggested text:** "Swapping angle sources moves the error by up to ~3–4× in cells where every arm finds the singlet; adaptive allocation moves it by up to ~20× (F, M) and 31× (C)."

---

### R1-06 | High | The reverse pair excitation is *not* "a sign flip, as it should" for open-shell CSFs (latent bug)

**Location:** p.11–12, Sec. 8 item 6 (l.524): *"make_pair_ex_space_fast ALSO takes the reverse case … and applies the pair backwards with a sign flip, as it should: T̂ = Â − Â† goes both ways."* Also footnote 3 on p.20.

**What I found:** In `utilcsf.make_pair_ex_space_fast` (l.840–842), `list_ex_coef *= -1.0` sits *inside* the per-determinant loop. The CSF is therefore multiplied by (−1)^(number of determinants), not by −1 once.

`r1/reverse_sign_test2.py` compares against openfermion's (E_ia − E_ai) applied to the CSF:

| case | determinants | fast / T ratio |
|---|---|---|
| forward | any | +1 |
| reverse, closed shell | 1 | +1 |
| reverse, sen-2 | 2 | **−1** |
| reverse, sen-4 | 6 | **−1** |

Today this is harmless:
- There are 0 reverse rows (confirmed: 0 of 3475 at each geometry, both frames).
- en-csf computes c2 against the builder's own Φ′ (`csf_pair_excitation`), so its angles stay self-consistent.

However, item 6's to-do (make applicability direction-aware) would route rows through this branch.

**Verdict:** WRONG description of the code (latent bug).

**Suggested text:** "…applies the pair backwards, but the sign flip is applied once per determinant (`list_ex_coef *= -1` inside the determinant loop), so for open-shell CSFs with an even number of determinants the partner has the sign opposite to T̂ = Â − Â†." Add to the to-do: "fix the flip (hoist it out of the loop) and unit-test the reverse sign against (E_ia − E_ai)."

---

### R1-07 | Medium | Arm A at 2.50 Å is not "a triplet in every cell"

**Location:**
- p.8, Sec. 5.4 bullet 2 (l.371): *"A's ground state at 2.50 Å is a triplet in every cell"*.
- TL;DR l.61: *"that alone trapped everything in a triplet"*.

**What I found** (`results.jsonl`, A at 10⁴): ⟨S²⟩ = [2, 2, 6, 6, 6], i.e. 2 triplets and **3 quintets**. Cells at 10⁵–10⁷ are all triplets.

- Ab (raw everywhere) is quintet or septet in most cells.
- The quoted "lowest singlet 60–84 mHa up" holds as cell means (84.0, 74.8, 71.0, 59.6); individual seeds range 55.5–92.0.
- `docs/investigations/2026-09-29_oracle_fci_angles…md` makes the same "triplet at every budget" error.

**Verdict:** WRONG (minor).

**Suggested text:** "A's ground state at 2.50 Å is never a singlet: a triplet at 10⁵–10⁷ in every seed, and at 10⁴ two triplets and three quintets."

---

### R1-08 | Medium | Appendix D.4 eigenvector table has Φ and Φ^(ia) swapped; "reproduce every number here with the probe" is false

**Location:** p.25, D.4 table (tex l.1111–1114): `v = (+0.000, −0.949, +0.316)` in three rows; and l.1144–1147: *"Reproduce every number here with: python3 study_amplitudes/three_state_theta_probe.py"*.

**What I found:** Rerunning the probe (`r1/probe.out`) prints `(+0.000, −0.316, +0.949)` with θ = −1.24905 for those rows. That is the physically right answer: E₂ = −1.0 < E₁ = −0.6, so the lower 2×2 eigenvector is mostly Φ^(ia).

- The same wrong vector is in `docs/three_state_theta_alternative.tex` l.131–133, which the report copied.
- The D.3 table (H12 sweep) reproduces exactly.

**Verdict:** WRONG.

**Suggested text:** Replace the three vectors with `(+0.000, −0.316, +0.949)` and fix the source .tex too.

---

### R1-09 | Medium | `make_Umat` does not exist; the quoted line is not on main's code path

**Location:**
- p.16, App. A "Apply" (l.640): *"make_Umat does Umat = Umat_1theta @ Umat"*.
- Sec. 8 item 10 (l.538): *"Add: … Û = Ûn ⋯ Û1 (make_Umat)"*.

**What I found:**
- There is no function named `make_Umat`. The quoted line lives in `utilcsf.make_Umat_decomp_genmat` (l.406).
- main's path is `UCSFs_from_pair_amplitudes` → `make_Uvec_full(..., l_use_decomp_genmat=False, ...)` (main.py l.295) → `make_and_apply_U_matrix`, which does `expmat = expmat_one_theta@expmat` (utilcsf l.533).
- The order conclusion is correct: the first pair in `order_by_improvement` order acts first.

**Verdict:** IMPRECISE. The function name is wrong, and the doc to-do would cite a non-existent symbol.

**Suggested text:** "`utilcsf.make_and_apply_U_matrix` (called via `make_Uvec_full` with `l_use_decomp_genmat=False`) does `expmat = expmat_one_theta @ expmat`".

---

### R1-10 | Medium | Appendix B.1 conflates two `fcidump_to_utilcsf` functions and mislabels the code's Fock

**Location:** p.17, B.1 (l.669–682): *"This is exactly twice fcidump_to_utilcsf's actual V = 2*einsum(...) - einsum(...) … the code does not respect the F = h + 2J − K, D_rr = 2 combination as written"*. Also l.725: *"g_transformed = 0.5*g_raw.transpose(0,2,3,1) in fcidump_to_utilcsf"*.

**What I found:**

1. **Two functions share the name.**
   - The Fock-building one is `main.fcidump_to_utilcsf` (main.py l.89–100). Its own docstring says *"DEPRECATED … Unused"*; ledger O-10 says it is used only for `--orbene_source broken`.
   - The `g_raw` one is `fcidump_orbene.fcidump_to_utilcsf`, which builds no Fock at all: orbene comes from the sidecar, `diag_h1` or `broken`.
   - N2 production MP2 uses the sidecar, which equals the closed-shell Fock diagonal to ≤ 1.2e−7 (`r1/fci_checks.out`). So none of the B.1 code check applies to the N2 MP2 runs.
2. **"Exactly twice" is wrong.** h + 4Σg − 2Σg is not twice h + 2Σg − Σg, because h is not doubled.
3. **The code's Fock is the textbook one.** `2*einsum("prqq->pr") − einsum("pqqr->pr")` over the occupied spatial orbitals is the textbook closed-shell F = h + Σᵢ(2Jᵢ − Kᵢ). It is the report's Eq. (25) with D_rr = 2 that is non-standard; with total density the correct form is h + J[D] − ½K[D].

**Verdict:** WRONG (code description). The wording invites a reader to look for a non-existent factor-2 bug.

**Suggested text:** "`main.fcidump_to_utilcsf` (deprecated; `--orbene_source broken` only) builds the standard closed-shell Fock F = h + Σ_{i∈occ}[2(pq|ii) − (pi|iq)]. N2 MP2 runs use the sidecar mo_energy, which equals its diagonal to 1e−7."

---

### R1-11 | Medium | The F (and C) numbers on p.7 and p.9 differ without explanation

**Location:** p.7 table vs p.9 table, and the self-ref table on p.8 (l.384–391).

**What I found:** The values differ between tables:

| cell | p.7/p.8 (oracle runs) | p.9 (paired runs) |
|---|---|---|
| F, 2.50 Å, 10⁵ / 10⁶ / 10⁷ | 2.51 / 1.91 / 1.33 | 2.67 / 1.97 / 1.34 |
| C, 2.50 Å, 10⁵ / 10⁶ | 1.95 / 1.46 | 2.00 / 1.35 |
| F, 1.50 Å, 10⁶ | 6.03 | 6.45 |
| A = F, 1.10 Å, 10⁵ | 10.7 | 10.62 |

Both columns reproduce from their own files. These are different run sets:
- `results.jsonl` is the oracle experiment: seeds 11–55 on the shared RNG stream, without `--per_state_seeding`.
- `paired_*/results.jsonl` uses `--per_state_seeding`.

Also, the stored F arm was run through the deprecated `--theta_ref_hf` path: its logs print `[THETA] direct=7 donor=3086 discarded=382 ref_ndets=1`, not main's 32/3061/382. The angles are identical (README_angle_conditions: max |Δθ| = 0); only the tier labels differ.

**Verdict:** CONFIRMED-but-noteworthy (inconsistency explained by different seeding).

**Suggested text:** Add a sentence: "The Sec. 5.4/5.5 runs used the shared RNG stream; Sec. 5.6 re-ran F and C with `--per_state_seeding`, so their numbers differ slightly. Stored F runs used `--theta_ref_hf`, which gives angles identical to main."

---

### R1-12 | Medium | Sec. 8 item 1 is stale against the working tree

**Location:** p.11, item 1 (l.495–496): *"Both … set enrich_between_rounds = false … To do: add a 2.50 Å adaptive arm with enrich_between_rounds = true for en-csf and MP2."*

**What I found:**
- At HEAD d6909974 the claim is true.
- The working-tree TOMLs (modified 15:27, after the tex at 15:16) already contain "Robustness (UNLAUNCHED)" blocks with `enrich_between_rounds = true` for both en-csf and MP2, at all geometries, in both `n2_` and `fe2s2_important_reruns.toml`.
- The working tree also changed N2 en-csf `orbene` from `diag_h1` to `sidecar`.

**Verdict:** IMPRECISE (snapshot drift).

**Suggested text:** "…(unlaunched robustness arms with `enrich_between_rounds = true` now exist in the working tree)".

---

### R1-13 | Low | ">90% of the angles are BORROWED"

**Location:** p.6, Sec. 4 (l.275).

**What I found:** Donor shares are 3061/3475 = **88.1%** (1.10 Å), 93.4% (1.50 Å) and 92.7% (2.50 Å).

**Verdict:** IMPRECISE.

**Suggested text:** "88–93%".

---

### R1-14 | Low | Alg. 2 l.10 says the donor tier means "Φ, Φ^(ia) aren't coupled to ψref"; the donor weights are mixed

**Location:** p.22, Alg. 2 l.10 (l.906); Alg. 1 l.11 (l.266).

**What I found:**
- 343/351/681 donor rows have |c1| > ε (Φ *is* coupled; only Φ^(ia) is not). The donor tier fires whenever *not both* |c1|, |c2| > ε.
- The donor mean mixes |c1| weights (harvested entries) with |c2| weights (ψref seeds). Alg. 1 l.3 mentions this, but the l.11 formula shows |c1| only.

**Verdict:** IMPRECISE.

**Suggested text:** "Donor: not both c1, c2 nonzero (typically Φ^(ia) is uncoupled) …; weights |c1| for harvested entries, |c2| for ψref's seeded entries."

---

### R1-15 | Low | "MP2 lands within 0.17 Ha of BW for all 25 pairs"

**Location:** p.3 (l.173).

**What I found:** max |2(εa − εi) − (EΦ′ − E0)| = **0.172 Ha** (range −0.172 to +0.102).

**Verdict:** IMPRECISE (borderline).

**Suggested text:** "within 0.18 Ha".

---

### R1-16 | Low | Validation wording

**Location:** p.7 (l.343, l.366).

**What I found:**
- "summed overlap from 0.7620 to 0.7750" is the summed **squared** overlap (`oracle_joint` manifest: `sum_overlap2_ratio` 0.7620, `sum_overlap2_joint` 0.7750).
- "sign test 2×10⁻⁸" is test (c) in validation_report.txt, which is an *argmax* test: max |argmax_t − θ_oracle| = 2.23e−8 / 2.03e−8.
- The validation report covers 1.10 and 2.50 Å only.

**Verdict:** IMPRECISE.

**Suggested text:** "summed squared overlap"; "argmax test 2×10⁻⁸ (1.10, 2.50 Å)".

---

### R1-17 | Low | "sen-0 sector minus HF overlaps 23 of HF's 25 partners, by up to 0.658"

**Location:** p.7, Sec. 5.3 (l.334).

**What I found:** I computed the ground state of H on the 251 closed-shell determinants other than HF at 1.10 Å (`r1/complement_checks.py`):
- Overlaps with HF's 25 partners: 25 nonzero; 22 above 1e−6; 19 above 1e−5.
- Maximum **0.638**, not 0.658.

The tag docstring says "up to 0.66". I could not reproduce 0.658 exactly; the qualitative point stands.

**Verdict:** UNVERIFIABLE as stated (count depends on threshold; max differs).

**Suggested text:** "overlaps nearly all of HF's 25 partners (max ≈ 0.64)", with the threshold stated.

---

### R1-18 | Low | "0.16, 0.28, 0.56 for Ωref = 4, about 0.05 above that"

**Location:** p.7 (l.336).

**What I found:** The caps √P(4) = 0.163 / 0.278 / 0.560 are confirmed from FCI. "About 0.05 above that" is ambiguous: above what? No stored file gives the complement reference's actual overlaps. The "orthogonal to 10⁻¹⁴" claim is also unverified.

**Verdict:** UNVERIFIABLE. Needs the archived complement-reference run (tag `--theta_ref_excludes_sampled_spin_coupling`).

**Suggested text:** State the achieved overlaps explicitly.

---

### R1-19 | Low | Fig. 3 caption: "No singlet ⇔ (almost) no shots at seniority 0"

**Location:** p.10, Fig. 3 caption (l.451) and Plot twist #3 (l.446).

**What I found:**
- For F, M, C, A and D the claim holds: every non-singlet seed has a final-round Ω = 0 fraction ≤ 5.4e−4, and every singlet seed ≥ 0.053.
- **U** breaks it: seed 55 at 10⁴ sends 32.6% to Ω = 0 with no singlet; the U 10⁴ cell mean is 7.1%.

**Verdict:** IMPRECISE.

**Suggested text:** "…for F, M and C (all-π/4 U at 10⁴ is the exception)."

---

### R1-20 | Low | "Same error, ~40% fewer determinants"

**Location:** p.9 (l.443).

**What I found:**
- 18972/29815 → 36% fewer; 18448/29817 → 38% fewer.
- F 0.80 vs C 0.99 at uniform 1.10 Å is not "the same error" (C is 24% worse).

**Verdict:** IMPRECISE.

**Suggested text:** "~35–40% fewer determinants at similar error".

---

### R1-21 | Low | "Angles past π/4 with real weight are rare (1, 6, 12 rows), and here they came from a garbage energy estimate"

**Location:** p.8, Sec. 5.5 (l.397).

**What I found:** The 1/6/12 counts are rows where the **oracle** (FCI) angle exceeds π/4 with real weight (`r1/oracle_counts.py`). Those come from FCI, not from an energy estimate. The "garbage energy estimate" remark applies to en-csf's own > π/4 angles.

**Verdict:** IMPRECISE (conflation).

**Suggested text:** "Real-weight rows whose *true* angle exceeds π/4 are rare (1, 6, 12); en-csf's own > π/4 angles came from a garbage energy estimate."

---

### R1-22 | Low | "Every rule … θ = arctan r"

**Location:** p.3, Sec. 3 (l.138).

**What I found:**
- raw/cap use θ = c2 (or its clip), and MP2 uses θ = r_MP2 (the amplitude itself, no arctan). This matches Part II l.586.
- The mean |Δ sin²θ| table reproduces only with θ = r for those rules and arctan for BW (`r1/fci_checks.py`).

**Verdict:** IMPRECISE.

**Suggested text:** "…then θ = arctan r (raw/cap and MP2 use θ = r directly)".

---

### R1-23 | Low | Appendix A, `prepare_grouped_ia_pair_amplitudes`

**Location:** p.16 (l.621–631).

**What I found:**
- Besides mp2/en-csf and en there is a `uniform` branch.
- Amplitude pruning applies to every source except en-csf (mp2, en and uniform), not "for mp2 only".
- "Exactly degenerate (np.isclose)" means |Δε| ≤ 1e−8 (numpy's default atol).

**Verdict:** IMPRECISE.

**Suggested text:** "…pruned at |amp| < mp2_ampld_thrsh for every source except en-csf…"

---

### R1-24 | Low | Cited notebooks are not on main

**Location:** p.18 (l.791) `RHF_vs_ROHF.ipynb`; p.23 (l.928) `notebooks/on_picking_a_good_reference_state.ipynb`.

**What I found:** Both exist only on tag `investigations-2026-09-30` (`git cat-file -e HEAD:…` fails). Their contents do match the report: spreads 0.0203 / 0.152 / 0.313 Ha; block2 0.5.3; −108.7404; −108.262609; −108.756972; 0.0017 / 0.0020.

**Verdict:** IMPRECISE (location).

**Suggested text:** Prefix both with "(tag investigations-2026-09-30)".

---

### R1-25 | Low | Appendix B.2: the ROHF construction is opt-in

**Location:** p.18 (l.738).

**What I found:** In `fe2s210o10e_for_qsense.py` the fixed-occupation ROHF Fock is used only with `--no-cheating-orbenes`; the default is `mycas.mo_energy`, the correlated CASSCF one. The construction itself (J with nα + nβ, Kσ, Fᶜ = (Fα + Fβ)/2, raw diagonal) matches the code exactly (l.476–496). The docstring does give a reason for Fᶜ ("PySCF's literal ROHF mo_energy"), though not a physical one.

**Verdict:** IMPRECISE.

**Suggested text:** "With `--no-cheating-orbenes` (the default uses CASSCF mo_energy), …".

---

### R1-26 | Low | Investigation pages contradict the corrected report

**Location:** TL;DR l.63 points readers to `docs/investigations/`.

**What I found:**
- `2026-09-23_en_csf_reference_state…md` still gives |⟨ψref|FCI⟩| = **0.0017** at 2.50 Å, from the spin-contaminated root. The report (p.23) has corrected this to 0.0020.
- The oracle page says A is "a triplet at every budget" (see R1-07).

**Verdict:** CONFIRMED-but-noteworthy.

**Suggested text:** Fix the pages or note the corrections.

---

### R1-27 | Unverified | The "8.1±5.2 mHa" baseline (13.3 vs 2.9 mHa)

**Location:** p.12, item 11 (l.543).

**What I found:**
- The number appears nowhere in the repo or the tag (grep); the report's own statement "It isn't in docs/ on main" is consistent with that.
- `HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample-only/n2_2_50/` does hold sample-only runs dated 2026092213/16/17 and 2026092402/03, so the two eras exist.
- The energies would need post-processing (diagonalizing the stored samples), which was not done here.

**Verdict:** UNVERIFIED. Needs a post-processing pass (sqdlab load / pyci diag) over that directory's 10⁶-shot, uniform-allocation cells, split by date.

---

## Confirmed (checked and correct)

### FCI-level numbers (`r1/fci_checks.out`)

- **E_FCI:** −109.04823164 (1.10 Å), −108.92301972 (1.50 Å), −108.75703369 (2.50 Å saddle), −108.72671532 (2.50 Å stable); stable is 30.3 mHa higher.
- **2.50 Å spectrum:** triplet +1.565, quintet +4.984, septet +11.166 mHa, with ⟨S²⟩ = 2, 6, 12.
- **E_ref (HF):** −108.953796, −108.677514, −108.119753.
- **|⟨HF|FCI⟩|:** 0.9677, 0.8921, 0.3496; 0.0083 in the stable frame. 0.3496² = 12.2%.
- **D:** 0.0944, 0.2455, 0.6373 Ha.
- **P(Ω):**
  - 1.10 Å: 0.971 / 0.002 / 0.026
  - 1.50 Å: 0.905 / 0.017 / 0.077
  - 2.50 Å: 0.410 / 0.274 / 0.314
  - stable 2.50 Å: 0.526 / 0.025 / 0.445 / 0.004
  - Ω = 0 + 2 weights: 97%, 92%, 68%. √P(4) = 0.16, 0.28, 0.56.
- **Fock and sidecar:** the sidecar `_mo_energy.npy` equals the closed-shell Fock diagonal to ≤ 1.2e−7 at every geometry and frame; the Fock off-diagonal is ≤ 2.5e−7.
- **HF-row quantities:**
  - V and Eq. (9) diagonals match the pipeline's `hf_rows` to ≤ 5e−7 at all three geometries.
  - C_ia ranges: −0.81…−0.27 (1.10 Å) and −0.74…−0.47 (2.50 Å).
  - MP2 gap too big by 0.176–0.716 Ha at 1.10 Å.
  - EN gap negative for exactly 8 pairs at 2.50 Å.
- **5-row table:** every V, gap, r_EN, r_2×2, r_MP2, r_BW and oracle value, including −0.605, −1.428 and −7.182 for the 2×2 rule.
- **Mean |Δ sin²θ| table, all 18 cells,** including the 2×2 row (0.0010 / 0.0074 / 0.240 / 0.99) and BW+0.3.
- **E(2) and the MP2 angle:** E(2) (diagonal-pair sum) = −0.2146 Ha, so E_HF + E(2) = −108.3343. The MP2 θ for 2→7 is −0.3061.
- **Pattern bound:** no single CSF exceeds 0.35 at 2.50 Å; per-pattern weight maxima are 0.3496 (Ω=0), 0.219 (Ω=2), 0.189 (Ω=4).
- **Lemma 1(ii):** ⟨Φ|H|Φ^(ia)⟩ = (ia|ia) to 6e−17 on 174 sen-2/4/6 rows built with the pipeline's own `csf_pair_excitation`.

### Tables recomputed cell by cell

- **c2 weight table (p.4):** every cell, including all eight "n.p." judgments. The 2×2 lowering E_Φ − E_low exceeds 0.1 Ha exactly in the n.p. rows. The π→π* oracle weight is 0.833.
- **∏cos²θ table:** 0.937/0.937/0.980/0.965; 0.636/0.636/0.932/0.886; 0.029/7.4e−7/0.674/0.361. Five rows at π/4, so 2⁻⁵ = 0.031.
- **Raw HF angles:** four at 1.37 rad and one (2→7) at 0.954. cos⁴(1.37)·cos(0.95) = 9.3e−4.

### Tier splits and oracle statistics

- **Tier splits:** 32/3061/382, 36/3245/194, 58/3223/194 out of 3475 rows. 466 CSFs (1+45+210+210, sen 0–6). 0 reverse rows.
- **Self-ref study:** 2770 of 3223 donor rows change when the rule is pushed into the seeding.
- **Weighted rows and positive ratios:** 181/221/245 weighted rows; positive ratios on 15/46/47 of them, all forward moves on sen-2/4 CSFs.
- **Oracle noise:** |θ| > π/4 on 191/232/221 rows; 188/204/185 of those are noise; 1/6/12 have real weight.
- **Zero test:** fires only when both |c| < 1e−10 (tag code); it zeroes 62.4% of rows at 1.10 Å.

### SQD results

- **Oracle and self-ref tables (p.7–8):** every mean ± sd and singlet count reproduces from `results.jsonl` (sd with ddof=1). Arm-rule pass/fail matches `selfref_decision.md`.
- **Paired table (p.9):** all 66 cells and singlet fractions reproduce.
- **F vs M (2-SE paired) verdicts:** all 22 statements.
- **Chemical-accuracy first budgets:** all statements.
- **Determinant counts:** 29,815 / 18,972 / 29,817 / 18,448.
- **Spin-trap singlet offsets:** 54.5 and 19.1 mHa.
- **Fig. 3 singlet counts.**
- **Ceilings:** 0.71 (52,066), 0.19 (29,908), 13.46 septet (5551), 0.57 (52,072), 0.50 (26,608), 0.098 (50,130), 0.051 (23,668). Joint-overlap figures 0.7620 → 0.7750.
- **Stable frame:** 12.58/12.33/12.14/11.87 (A/F, never singlet), 8.91/6.35/5.97/3.95 (C, singlet only at 10⁷). Ceilings: triplet 4.78 with lowest singlet 40.9; quintets 5.33/4.94; C singlet 2.67; D septet 12.60.
- **Validation report:** HF overlap; sector-weight agreement to ≤ 9.5e−15; the no-gauge sum is 0.643 at 2.50 Å; toy recovery 1.1e−16.

### Code descriptions

- **Algorithm 1** (direct/donor/pool/discarded logic, ε = 1e−12, `clip_to_quarter_pi` on the self-row and seeds, |c2| seed weight, default Ωref = Ωmax, reference builder searches the sampled space).
- **Reference states:** Aufbau 2222200000 at Ωref = 0; Ωmax diagonalizes 42 couplings.
- **Spin coupling:** `list_CSF_prototype[:1]` is the single coupling used.
- **`prepare_mp2_amplitudes_actmo`:** 45 pairs (pool export has 45 rows); degeneracy handling (π/4, Ecorr = −1); the 1e−5 Ha clip with a WARNING.
- **MP2 amplitude:** tbt = ½·g via `0.5*g_raw.transpose(0,2,3,1)`; Ecorr_1pair = g²/[2Δε]. The "4×" claim in the tag's `resolve_selfref_e0_estimate` docstring is wrong, so the report's "isn't a bug" is right.
- **Sorting:** ascending signed amplitude.
- **Stale docstrings:** both stale docstrings in item 10 confirmed.
- **Pair screening:** screen/keep/rank (Ethrsh = 0.0, `IMPROVE_TIE_HA` = 1e−10, ties broken by pair index) and first-ranked-acts-first.
- **`pair_is_applicable`:** forward-only, and its docstring claims parity with `make_pair_ex_space_fast`.
- **`ucsf_cache_key`:** encodes inputs plus the `en_csf_selfrow_clip` field; `CACHE_VERSION = 2`.
- **Spin readout:** `compute_spin_expectation` zips by position; `op.solve(n=1)` in both `make_pyci_diagonalizer` and main; the `[SPIN]` and `[THETA]` lines exist, and so does `spin_info`.
- **Flags and defaults:** `--per_state_seeding` is off on the CLI, requires `--seed`, and is on in every QSENSE experiment block. `supplement_en_by_mp2` is off by default. main refuses a nonzero `mp2_ampld_thrsh` for en-csf.
- **Read-path key:** `_sd_to_decimal` returns the interleaved key. `pyci_to_interleaved_phase` exists.
- **Archived flags:** `--theta_ref_excludes_sampled_spin_coupling`, `--oracle_fci_angles` and `--theta_selfref_rule` exist only on the tag.
- **Rerun TOMLs at HEAD:** `enrich_between_rounds = false` in both; Fe2S2 MP2 `orbene = "broken"`; the policy doc says "deferred pending an approved denominator source".
- **ARCHITECTURE §3.4:** does not state which pair acts first.
- **Fe2S2 ROHF formulas (Eqs. 32–35):** match the code.
- **Three-state probe D.3 table:** reproduces.

### History, commits and ledger

- **Commits:**
  - d599f783: cap; as-before capped seeding, which supports the definitions of arms A and Ab.
  - f270c921: `--per_state_seeding`.
  - 22c2bbba: `diag_h1` deprecated.
  - 970c2eaa: cache v2, R-1.
  - 6efe9a0d: 2026-09-29, R-35, 5 tests.
- **Ledger entries:**
  - R-1: 342/466.
  - R-35: 316/20,293; +0.016 mHa; 13%.
  - R-18: Fe2S2 orbital energies.
  - O-2: open, with the fix as quoted.
  - O-8: encodes inputs; `en_csf_selfrow_clip`.
- **Arm definitions:** A, Ab, F, G1, G1i, G2, G2d, B, C, E, D, M and U all match REPRODUCE.md and the archived docstrings. M uses `--orbene_source sidecar`; G1/G2 use `auto`.
- **Saddle/stable frames:** the 1.10 Å FCIDUMPs are byte-identical; RHF is internally unstable at 1.50 and 2.50 Å.
- **2202220000 history:** E −108.262609, overlap 0.0020 (validation report). The spin-contaminated −108.756972 / 0.0017 appears in the tag notebook.
- **DMRG:** block2 0.5.3 and −108.7404 appear in the tag notebook.
- **Complement dimensions:** 0, 0, 210, 840, 585, 41 (canonical placement) and 0, 0, 4200, 5040, 1170, 41 (all placements) are arithmetically correct, with f(Ω) = 1, 1, 2, 5, 14, 42.
