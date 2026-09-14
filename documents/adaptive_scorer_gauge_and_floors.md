# Adaptive scorers: determinant phase convention, the LOO closed form, and the numerical knobs

*2026-09-14. Code: `utils_sample_reallocation_optimized.py`. Tests: `test_suite/test_scorer_gauge.py`.*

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
was unaffected, but its comparisons against the other two were not.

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
conclusion in `docs/adaptive_scorer_investigation_handoff.md` and in the
score-floors planning note. The finding that tightening `eigensolver_tol` did
not help still stands. That was the right observation with the wrong cause.

### Where the fix lives, and why

`make_pyci_diagonalizer` still returns pyci's own convention. It is the pyci
adapter, its vector doubles as the next call's warm-start seed, and
`benchmark_parallelizations/bench_reallocation.py` checks that vector against
`sparse_op.matvec`. The conversion happens where the two conventions actually
meet: `make_en_scorer` multiplies a *copy* of the vector by D before contracting
it with Helm elements. The closed-form `loo` (§2) only uses c_d², so it needs no
conversion. `block` only uses energies.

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
  `notebooks/utils_comparing_prob_dist.py` gets this wrong for nα ≠ nβ
  (tracked as a separate task).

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

- h_dd ≥ E0 always, because h_dd is a Rayleigh quotient on S. A negative
  h_dd − E0 can only be solver noise, so it is clamped with `max(·, 0)`.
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
| `COEFF_CUTOFF = 1e-12` | \|c_d′\| of a bag determinant (normalised vector, so ≈ relative to max\|c\|) | `en` coupling sum |
| `DIV_GUARD = 1e-12` | a denominator that should be positive (h_ii − E0, 1 − c_d²) | `en` intruder skip; `loo` d ≈ ψ0 skip |

What happened to each old guard:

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

- **Δ_i ≤ `DIV_GUARD`:** the candidate is skipped and contributes 0, precisely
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
- **It is a rigorous lower bound** on the energy lowering from adding i to the
  bag and re-diagonalising, because span{ψ0, i} ⊂ span(S ∪ {i}). EN is not a
  bound in either direction.

The same form appears in the literature as degeneracy-corrected second-order
perturbation theory (DCPT2).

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

- how many candidates have Δ_i ≤ `DIV_GUARD` (currently skipped);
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
self-contained) checks four things:

1. H_helm = D · H_pyci · D element-wise, D has both signs, and the raw matrices
   differ.
2. D·c from `make_pyci_diagonalizer` is an eigenvector of the Helm matrix to
   1e-8, and raw c is not.
3. `make_en_scorer` matches a reference built only from pyci's matrix and
   vector (no phase helper involved) to 1e-8 relative.
4. `make_en_bandit_loo_scorer` (with β = 0, so the score is Ĝ) matches the
   explicit phase-consistent deflated sum to 1e-8 relative.

The N2 numbers in §1 and §2 come from ad hoc scripts, not the test suite.

## 6. What needs re-running

- All `en` (oracle) adaptive runs, and any analysis that uses them as the
  reference.
- All `en_bandit_loo` runs, including the frac_zero and anomaly analyses built
  on them.
- `en_bandit_block` numbers are valid, but any "block vs loo / vs en"
  conclusion needs the new `loo` / `en` results.
