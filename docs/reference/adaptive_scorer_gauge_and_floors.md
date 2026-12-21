# Adaptive scorers: determinant phase convention, the LOO closed form, and the numerical knobs

*2026-09-14. Code: `utils_sample_reallocation_optimized.py`. Tests: `test_suite/test_determinant_conventions.py` (until 2026-12-20 `test_suite/test_scorer_gauge.py`).*

## TL;DR

1. **Phase-convention bug.** `Helm_between_SDs` orders spin-orbitals interleaved
   (α0 β0 α1 β1 …), while pyci uses the α-string then the β-string. The two
   Hamiltonians differ by a ±1 sign per determinant. The `en` oracle and the old
   `en_bandit_loo` contracted pyci's eigenvector with Helm matrix elements, which
   scrambled the relative signs inside ⟨d|H|ψ0⟩. **This, not float64 round-off,
   is the tolerance-independent `loo` "noise floor"** described in earlier notes.
   Fixed in `make_en_scorer`.
2. **`loo` has a closed form.** q_d = c_d² (h_dd − E0) / (1 − c_d²). No coupling
   sum, no off-diagonal H elements, and no phase dependence. Implemented.
3. **The numerical guards** are now three module-level knobs (`P_MIN`,
   `COEFF_CUTOFF`, `DIV_GUARD`). Guards implied by the variational principle
   became `max(·, 0)`, and one guard that did nothing was deleted.
4. **Intruder candidates in the oracle** (h_ii ≤ E0) are still skipped. The
   2×2 formula that would handle them is explained in §4 but deliberately
   **not** implemented.

**Consequence:** every past `en` and `en_bandit_loo` result used wrong couplings
(`en`) or wrong q_d values (`loo`). `en_bandit_block` only uses energies, so it
was unaffected, but its comparisons against the other two were not. The Fe2S2
data behind the investigation notebook has been re-run (§6): `en` improves
modestly, `en_bandit_loo` still loses to uniform, and no method ranking changed.

---

## 1. The phase-convention mismatch

### What differs

A determinant is a product of creation operators, and its sign depends on the
order they are written in. For determinant d with occupied α orbitals {i} and
β orbitals {j}, going from interleaved order to blocked (α-then-β) order needs
N_d transpositions:

    N_d = Σ_{j ∈ β_occ} #{ i ∈ α_occ : i > j }        D_d = (−1)^{N_d}

So H_helm = D · H_pyci · D, with D diagonal ±1. The spectra are identical, and
only the eigenvector components change sign: c_helm = D · c_pyci. This is
`pyci_to_interleaved_phase(occ_matrix)`.

### Evidence (N2 1.2 Å cc-pVDZ, 10o10e; bag = top 150 FCI determinants)

- Lowest eigenvalue of the Helm-built matrix equals pyci's E0 (−109.0306163205).
- max |H_helm − D H_pyci D| = 2.8e-14, and 41% of determinants have D = −1.
- Residual of the eigenvector, measured with Helm couplings:

  | eigensolver tol | max \|H c − E0 c\|, raw pyci c | same with D·c |
  |---|---|---|
  | 1e-4  | 0.159 Ha | 7.9e-7 |
  | 1e-8  | 0.159 Ha | 2.2e-10 |
  | 1e-12 | 0.159 Ha | 7.1e-14 |

- `en` oracle: for 300 unseen candidates, h_coupling² computed with raw c vs
  D·c had median ratio 0.64 (5th–95th percentile 0.02 to 3.1). 84% were off by
  more than 10%.

### Why it passed for round-off

It doesn't depend on tolerance, and pyci's own `matvec` tracked tolerance
correctly because pyci stays within one convention. Both observations fit a
convention mismatch, and both were read as "a noise floor the solver can't
reach". The magnitude rules round-off out: float64 error on sums of terms of
|E| ≈ 100 Ha is about 1e-13, not 1e-3 to 1e-1.

**This supersedes** the "~6.6e-4 to 1.7e-2 Ha round-off floor in `_sigma_d`"
conclusion in the investigation handoff (`docs/old_investigations/adaptive_scorer_investigation_handoff.md` on the tag
`investigations-2026-09-30`; summary in `docs/solved/2026-09-15_adaptive_scorer_gauge_and_approximate_scorers.md`) and in the
score-floors planning note. The finding that tightening `eigensolver_tol` did
not help still stands. That was the right observation with the wrong cause.

### Where the fix lives, and why

`make_pyci_diagonalizer` still returns pyci's own convention. It is the pyci
adapter, its vector doubles as the next call's warm-start seed, and
`benchmark_parallelizations/bench_reallocation.py` checks that vector against
`sparse_op.matvec`. The conversion happens where the two conventions actually
meet: current residual builders convert their PyCI operator products to the
interleaved convention, and `InterleavedDeterminantVector.from_pyci` converts
vectors used by the angle builder. `make_en_scorer` reads squared couplings
from `round_residual_outside_bag`, shared with sector admission; it no longer
contracts the vector with Helm elements itself. `en_config` and `residual_norm`
use a separate residual pass over the active states' unseen supports. The
closed-form `loo` (§2) only uses c_d², so it needs no conversion. `block` only
uses energies.

Any future code that combines a pyci vector with `Helm_between_SDs` (or other
`utilcsf` matrix elements) must apply `pyci_to_interleaved_phase` too.

### Two related pyci traps

- `sparse_op.get_element(i, j)` returns only the stored triangle. Read
  `get_element(max(i, j), min(i, j))`, or half the off-diagonal elements come
  back as 0 without any warning. In this repo it is only called as `(0, 0)`,
  which is safe.
- `wfn.to_occ_array()` pads the shorter spin row to max(nα, nβ) columns with
  index 0: `fullci_wfn(4, 3, 1)` with β = {2} gives `[2, 0, 0]`. Truncate to
  `[:nα]` / `[:nβ]`; don't deduplicate. `format_fci_as_dataframe` in
  `notebooks/utils_comparing_prob_dist.py` (deleted from `main` on 2026-12-16; on
  tag `investigations-2026-09-30`) got this wrong for nα ≠ nβ.

---

## 2. The deflated-LOO score in closed form

Split |ψ0⟩ = c_d|d⟩ + |φ_d⟩ for a determinant d that is in the bag S. The
deflated EN score was defined as

    q_d = σ̃_d² / [(1 − c_d²)(h_dd − E0)],     σ̃_d = ⟨d|H|ψ0⟩ − c_d h_dd = ⟨d|H|φ_d⟩.

Since ψ0 is the eigenvector of H restricted to S and d ∈ S, ⟨d|H|ψ0⟩ = E0 c_d
exactly. So σ̃_d = −c_d (h_dd − E0), and

    q_d = c_d² (h_dd − E0) / (1 − c_d²).

This equals the energy raise of the normalised deflated state,
⟨φ_d|H|φ_d⟩/⟨φ_d|φ_d⟩ − E0 (expand using ⟨ψ0|H|ψ0⟩ = E0 and ⟨d|H|ψ0⟩ = E0 c_d).
That makes it an **upper bound** on the true leave-one-out lift, because
re-optimising the remaining coefficients can only lower the energy. The block
scorer measures the re-optimised lift directly.

What changed in practice:

- The old `_sigma_d` coupling sum is gone. It did O(|S|) work per candidate and
  was the phase-contaminated quantity.
- The score now depends only on c_d², h_dd and E0.
- With a phase-consistent vector, the explicit sum and the closed form differ
  only by the eigensolver residual. On N2, the median relative difference was
  1.3e-5 at tol 1e-4, 1.8e-9 at 1e-8, and 8.3e-13 at 1e-12.

Two structural facts follow from d ∈ S:

- If E0 is the unrestricted lowest root on S, h_dd ≥ E0 by the variational
  principle. The implementation clamps negative h_dd − E0 with `max(·, 0)`.
  For a singlet-targeted reference this inequality need not hold: a determinant
  can mix spins, so the clamp can remove physical contributions (bug ledger O-22).
- 1 − c_d² → 0 only when d is essentially the whole wavefunction. In that case
  h_dd − E0 → 0 too, q_d is 0/0, and its numerical value is noise. Such a d
  contributes nothing (`DIV_GUARD`). This is the same policy the block scorer
  uses when a state's batch is the entire bag.

---

## 3. The numerical knobs

A single shared epsilon would be wrong. The reason is the direction each kind
of guard fails in:

- A **numerator** cutoff (small coefficient, small coupling) drops terms that
  were small anyway. The error is bounded, and any tiny value is safe.
- A **denominator** guard drops the terms that would have been *largest*
  (V²/Δ as Δ → 0).
- A **sign clamp** from the variational principle is not a threshold at all.
  Setting it to anything other than 0 would hand every state a fake score.

| knob | compares | used in |
|---|---|---|
| `P_MIN = 1e-16` | sampling probability of an unseen determinant | candidate selection (`ReoptScorerArgs.p_min` defaults to it) |
| `COEFF_CUTOFF = 1e-13` | \|c_d′\| of a bag determinant (normalised vector, so ≈ relative to max\|c\|) | angle-reference construction (`psi0_referenced_angles`); not the current `en` residual |
| `DIV_GUARD = 1e-13` | a denominator that should be positive (h_ii − E0, 1 − c_d²) | `en` intruder skip; `loo` d ≈ ψ0 skip |

Since this note (2026-10-22): with `--enforce_spin_symmetry` (2026-10-15) ψ0 is the bag's lowest singlet, which can be an excited
root of the bag, so h_dd ≥ E0 no longer holds for every bag determinant and the variational sign clamp is not guaranteed (bug ledger
O-22). `P_MIN` is applied only with amplitude access; without it every out-of-bag determinant of a state's list counts, zero-amplitude
ones included (O-33).

Historical guard changes (the `en` coupling-sum entries predate the residual-based implementation):

| old | new |
|---|---|
| `loo` `h_coupling_floor` (1e-10) and `en`'s inline 1e-12 (inconsistent) | gone from `loo` (no coupling sum); `en` uses `COEFF_CUTOFF` |
| `loo` `en_denom_floor` (skip if h_dd − E0 < 1e-12) | `max(h_dd − E0, 0)`: variational sign correction |
| `loo` `deflation_norm_floor` (clamp 1 − c_d² at 1e-12) | skip if 1 − c_d² < `DIV_GUARD` (clamping turned 0/0 into noise/1e-12) |
| `block` `en_lift_floor` (0.0) | `max(lift, 0)` |
| `en` inline `h_dd − E0 < 1e-12` | `DIV_GUARD` (see §4) |
| `en` inline `abs(h_coupling) < 1e-15` | deleted: skipped terms contribute ≤ 1e-30/Δ |

None of the removed kwargs were passed by any caller (`main.py` passes only
`window` and `beta`).

---

## 4. Intruder candidates and the 2×2 formula (not implemented)

### The problem

The oracle scores an unseen candidate i by Epstein–Nesbet:

    e_i^EN = V_i² / Δ_i,     V_i = ⟨i|H|ψ0⟩,   Δ_i = h_ii − E0.

For an unseen determinant, Δ_i ≤ 0 is physically possible. It means a low-lying
determinant that the partial bag hasn't picked up yet, which is exactly the
kind the sampler most wants to find. Two regimes misbehave:

- **Δ_i < `DIV_GUARD`:** the candidate is skipped and contributes 0, precisely
  when adding it would lower the energy the most.
- **Δ_i small but positive:** V²/Δ blows up. With V = 1e-2 and Δ = 1e-6, a
  single candidate scores 100 Ha, more than the entire correlation energy, and
  can take over a state's whole allocation.

The guard only cuts off one side of a singularity, so tuning it can't fix both.

### The 2×2 formula

Diagonalise H in the two-dimensional space spanned by {ψ0, i}. These are
orthogonal because i ∉ S:

    [ E0   V_i  ]
    [ V_i  h_ii ]     lowest eigenvalue = E0 + Δ_i/2 − √((Δ_i/2)² + V_i²)

So the energy lowering from adding i alone is

    e_i^2×2 = √((Δ_i/2)² + V_i²) − Δ_i/2.

Properties:

- **Always ≥ 0 and finite for any sign of Δ_i.** No denominator guard is needed.
- **It agrees with EN where EN is valid.** For Δ_i ≫ |V_i|:
  e^2×2 = V²/Δ − V⁴/Δ³ + …, so it sits slightly below EN and differs at relative
  order (V/Δ)².
- **It is bounded.** At Δ_i = 0 it equals |V_i|. For Δ_i < 0 it is ≥ |Δ_i| (at
  least the gain from swapping i in), and it never exceeds
  |V_i| + max(−Δ_i, 0).
- **It is a lower bound** on the energy lowering from adding i to the bag and
  re-diagonalising, because span{ψ0, i} ⊂ span(S ∪ {i}). Two qualifiers: this
  holds for i outside S, and relative to the exact E0 on S (with a converged
  eigensolver the error is second order in the residual). EN is not a bound in
  either direction.

The same 2×2 energy criterion selects determinants in adaptive CI (Schriber &
Evangelista, J. Chem. Phys. 144, 161106 (2016), Eqs. 4–5). That paper cites
degeneracy-corrected second-order perturbation theory as its motivation (DCPT2:
Assfeld, Almlöf & Truhlar, Chem. Phys. Lett. 241, 438 (1995)). DCPT2 itself uses
Møller–Plesset orbital-energy denominators, not the Epstein–Nesbet Δ_i used here.

### Why it isn't in the code yet

- It changes the oracle's values, which would break comparability with every
  earlier `en` run. The phase fix already changes `en`'s numbers, and it's
  cleaner to measure one change at a time.
- Nobody has measured whether intruders matter in production. If candidates
  with Δ_i ≲ |V_i| are rare, EN and 2×2 rank states the same way and the
  change isn't worth it.
- The EN form also appears in the derivation of the bandit scorers. Switching
  the oracle alone makes the oracle-vs-bandit comparison less like-for-like.

### How to decide

On a production-sized run, log per round and per state:

- how many candidates have Δ_i < `DIV_GUARD` (currently skipped);
- how many have Δ_i < |V_i| (where EN and 2×2 differ by more than about 40%);
- the fraction of each state's score that comes from those candidates.

If that fraction is non-negligible, switch. The change is local to the
`make_en_scorer` loop: drop the `DIV_GUARD` skip and replace
`h_coupling**2 / en_denominator` with
`np.sqrt((0.5 * en_denominator) ** 2 + h_coupling ** 2) - 0.5 * en_denominator`.
For large Δ, compute it as `V² / (Δ/2 + √(…))` to avoid cancellation.

---

## 5. Validation

`test_suite/test_scorer_gauge.py` (asymmetric H4/STO-3G, 36 determinants,
self-contained) checked four things. Checks 1-3 are in `test_suite/test_determinant_conventions.py` since 2026-12-20; check 4
(the leave-one-out scorer, no longer in a study) is in `test_scorer_gauge.py` at `3f90238c6`:

1. H_helm = D · H_pyci · D element-wise, D has both signs, and the raw matrices
   differ.
2. D·c from `make_pyci_diagonalizer` is an eigenvector of the Helm matrix to
   1e-8, and raw c is not.
3. `make_en_scorer` matches a reference built only from pyci's matrix and
   vector (no phase helper involved) to 1e-8 relative.
4. `make_en_bandit_loo_scorer` (with β = 0, so the score is Ĝ) matches the
   explicit phase-consistent deflated sum to 1e-8 relative.

The N2 numbers in §1 and §2 come from ad hoc scripts, not the test suite.

## 6. Fe2S2 re-run after the fix (2026-09-14)

### Where the data is, and the three regimes

`experiments/Fe2S2_sweep/` is the live data; every sweep writes there and the investigation
notebook reads it. `experiments/Fe2S2_sweep_pre_phasefix/` holds the results that were moved
out so they could be regenerated (the launchers skip cells that already have results), plus
the notebook's pre-fix outputs and figures. Three code/tolerance regimes are involved:

- **A** (30 Aug, 9 Sep): pre-fix scorers; the per-round solve used 1e-4 on interior rounds
  and 1e-8 on the last.
- **B** (10, 13 Sep): pre-fix scorers; one explicit `--eigensolver_tol` for every round
  (the tolerance and window sweeps).
- **C** (14 Sep): fixed scorers; one tolerance for every round (1e-8 by default).

The fix changes only `en` and `en_bandit_loo`. `en_bandit_block` depends only on the
tolerance scheme (its leave-out solves were 1e-8 in every regime, but it subtracts the
per-round E0), and `uniform` depends on neither.

| dataset | `en`, `loo` | `block` | `uniform` |
|---|---|---|---|
| EN_CSF sample-only (+ pp), 5 reps | live C, archived A | A (not re-run) | 9 Sep |
| MP2-RHF sample-only (+ pp), 5 reps | live C, archived A | C tolerance (re-run by accident, see Caveats), archived A | re-run 14 Sep, archived 30 Aug |
| tolerance sweep, 100k, 1 rep | live C, archived B | B | rotated reference, unchanged |
| window sweep, 10M, 1 rep | live C, archived B | B | rotated reference, unchanged |

### What is compared

- **Reference:** FCI −116.5171803042 Ha (`direct_spin0`, ⟨S²⟩ ≈ 0). A single-root
  `direct_spin1` solve converges here to a spin-contaminated root 4.6 µHa higher
  (−116.5171757371, ⟨S²⟩ = 0.008), because the lowest triplet is only 0.98 mHa above the
  ground state. Numbers quoted before this correction were understated by 4.6 µHa.
- **Energy:** `calculated_ground_state_energy`, the SQD energy after sample enrichment and
  *before* orbital rotation (it equals `rotation_info.E_before`). It is the same quantity
  in every pipeline, including both `uniform` baselines. The per-round `E0` in
  `round_summary_*.csv` is the bag energy before enrichment and is not comparable to it.

### A → B and B → C

EN_CSF, final |ΔE| vs FCI in mHa. A is 5 replicates (mean ± std); B and C are single runs
with different seeds, so read A's spread as the noise scale. "C, 5 reps" is the post-fix
sample-only sweep. Tolerance in B/C: 1e-8 at 100k shots, 1e-10 at 10M.

| cell | method | A | B | C | C, 5 reps | uniform |
|---|---|---|---|---|---|---|
| 100k all_sectors r3 | `en` | 0.369 ± 0.033 | 0.314 | 0.297 | 0.356 ± 0.007 | 0.356 ± 0.035 |
| 100k all_sectors r9 | `en` | 0.325 ± 0.011 | 0.353 | 0.294 | 0.289 ± 0.006 | 0.356 ± 0.035 |
| 100k explicit r3 | `en` | 0.439 ± 0.013 | 0.434 | 0.430 | 0.426 ± 0.012 | 0.399 ± 0.029 |
| 100k explicit r9 | `en` | 0.424 ± 0.019 | 0.376 | 0.414 | 0.385 ± 0.015 | 0.399 ± 0.029 |
| 10M all_sectors r3 | `en` | 0.024 ± 0.004 | 0.027 | 0.022 | 0.028 ± 0.003 | 0.036 ± 0.005 |
| 10M all_sectors r9 | `en` | 0.022 ± 0.004 | 0.020 | 0.021 | 0.022 ± 0.001 | 0.036 ± 0.005 |
| 10M explicit r3 | `en` | 0.182 ± 0.001 | 0.178 | 0.186 | 0.183 ± 0.002 | 0.188 ± 0.003 |
| 10M explicit r9 | `en` | 0.179 ± 0.003 | 0.179 | 0.180 | 0.178 ± 0.001 | 0.188 ± 0.003 |
| 100k all_sectors r3 | `loo` | 0.653 ± 0.111 | 0.551 | 0.659 | 0.729 ± 0.138 | 0.356 ± 0.035 |
| 100k all_sectors r9 | `loo` | 1.103 ± 0.279 | 1.063 | 2.003 | 0.853 ± 0.208 | 0.356 ± 0.035 |
| 100k explicit r3 | `loo` | 0.553 ± 0.039 | 0.531 | 0.527 | 0.542 ± 0.034 | 0.399 ± 0.029 |
| 100k explicit r9 | `loo` | 0.917 ± 0.075 | 0.775 | 0.563 | 0.660 ± 0.078 | 0.399 ± 0.029 |
| 10M all_sectors r3 | `loo` | 0.064 ± 0.028 | 0.048 | 0.126 | 0.065 ± 0.016 | 0.036 ± 0.005 |
| 10M all_sectors r9 | `loo` | 0.113 ± 0.027 | 0.114 | 0.096 | 0.127 ± 0.032 | 0.036 ± 0.005 |
| 10M explicit r3 | `loo` | 0.193 ± 0.005 | 0.193 | 0.226 | 0.204 ± 0.015 | 0.188 ± 0.003 |
| 10M explicit r9 | `loo` | 0.241 ± 0.026 | 0.212 | 0.192 | 0.216 ± 0.025 | 0.188 ± 0.003 |

- **A → B (tolerance scheme only):** no measurable change for either scorer. The B runs
  fall on both sides of A's mean, and the final-round zero-score fraction is identical to
  two decimals. The one place the tolerance scheme did matter is `block`, which subtracts
  the per-round E0: MP2-RHF `block` went from 98% to 74% zero scores.
- **B → C (the fix only):** for `en`, every difference is within run-to-run scatter; for
  `loo`, energies move both ways.
- **A → C, 5 replicates each:** since A → B was null, this mostly reflects the fix. `en`
  improves at 10k–100k shots with 9 rounds (all_sectors: 10k 0.839 ± 0.086 → 0.691 ± 0.051,
  100k 0.325 ± 0.011 → 0.289 ± 0.006; explicit 100k 0.424 ± 0.019 → 0.385 ± 0.015), with no
  significant change at 1M–10M. (There is no B run at 10k to confirm that cell.)
- **Against uniform:** `en` beats uniform at 10M shots in every regime (0.022 vs 0.036
  all_sectors), so that predates the fix; at 100k it is roughly tied. `loo` loses in every
  cell and regime. No method ranking changed.

### Why `loo` collapses faster after the fix

The fixed score cannot produce a zero by itself: q_d = c_d² (h_dd − E0)/(1 − c_d²) > 0
whenever c_d ≠ 0. Exact zeros come from a state that got no shots last round (it has no
new determinants), or from one that has already seen its whole support. What changed is
how concentrated the scores are. The old phase error added noise of similar size to every
state's score; the fixed score scales with c_d²/(1 − c_d²), so the state that reveals a
high-amplitude determinant dwarfs the rest. In one 100k-shot, 3-round run, the top state's
share of the round-2 score went from 32% to 93%, and the number of states given any shots
fell from 94 to 50. Every unfunded state scores 0 next round and stays there. At 9 rounds
this more often drives every state to 0 at once, which makes `adaptive_sample` fall back to
the prior weights; that reset, not a recovery, is why some 9-round runs end with fewer
zeros (100k all_sectors: 0.99 → 0.41 at the final round).

### Caveats

- **EN_CSF `block` is still regime A**, so it is not like-for-like with the C columns.
- **MP2-RHF `block` and `uniform` were re-run as a side effect:** the resume key's fields had
  drifted since August, so no old cell matched. The old files are in the archive (restored
  from `experiments/Fe2S2_sweep.zip`).
- **MP2-RHF pp energies are unusable:** every record, old and new, reports exactly
  −116.501403315 Ha even though the sampled sets differ tenfold. Tracked separately; the
  notebook does not use pp energies.
- **Tolerance sweep:** the tol = 1e-8, 1e-10 and 1e-12 cells are one run repeated (identical
  results), not independent evidence. The 5 failures in the re-run are all at tol = 1e-4
  (the rotation routine's variational assertion).
- **Not re-run:** the five conditions commented out of the notebook's `_COND_LABEL`.
- **Per-cell cost:** `en` unchanged; `loo` 15–40× faster. The sample-only JSONLs also hold
  pp records (`read_only` / `read_from`), so deduplicate by config before comparing timings
  or energies.
