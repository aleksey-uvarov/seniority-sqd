# Pair-rotation angles: what broke, why they are hard, and how to choose a reference

**Status 2026-12-16: open, narrower than when written.** The angle rule is settled: every EN-CSF angle is capped (code default pi/4, every study passes
pi/5; `docs/solved/2026-09-29_psi_ref_self_row_rule_study.md`). What stays open is how `psi_ref` is chosen. Today the choice is made by hand per system:
the N2 (10e,10o) and (10e,14o) studies seed the closed-shell Hartree-Fock determinant (`--initial_sectors 0` with `--theta_ref_seniority 0`); the
[2Fe-2S] (10e,10o) study seeds the seniority-10 sector; the (22e,16o) runs seed one antiferromagnetic determinant (`--seed_reference_determinant aaaaa222222bbbbb`).
Since 2026-12-06 `--seed_reference_determinant` and, for fixed sectors, `--theta_ref_determinant` set `psi_ref` from one determinant with E_ref = <ref|H|ref>, so a
dense reference diagonalization is no longer needed (ledger O-55, O-56). No rule for choosing the determinant exists; the strongest lead (section 4) is that a
D = 16 DMRG state ranked CSFs almost like FCI at N2 2.50 A. Related open ledger items: O-23 (angles from noise-level couplings), O-26 (the intruder count is sign-only).
References to `docs/full_rant_on_PT_angles.tex` and `docs/three_state_theta_alternative.tex` below are dead links: the first is on the tag
`investigations-2026-09-30`, the second was deleted on 2026-12-16 (`git show 437cf4b8d:docs/three_state_theta_alternative.tex`; negative results B6).


Written 2026-09-24, after the N2 reference-state investigation of 2026-09-23/24
(`notebooks/on_picking_a_good_reference_state.ipynb`†). Companions:
`docs/solved/2026-09-23_en_csf_reference_state_and_donor_coverage.md` (previous session),
`docs/full_rant_on_PT_angles.tex`†, `docs/three_state_theta_alternative.tex`. Paths marked † live on the tag
`investigations-2026-09-30` (`docs/solved/README.md`); what came of this note is in
`docs/solved/2026-09-29_oracle_fci_angles_saddle_vs_stable_frames.md` and
`docs/solved/2026-09-29_psi_ref_self_row_rule_study.md`.

Every number below was measured on the N2 cc-pVDZ 10o/10e FCIDUMPs at 1.10, 1.50
and 2.50 Å, sampled seniorities 0–6 (466 CSFs, 3475 (CSF, i, a) rows).

---

## TL;DR

- Two bugs were behind the bad 2.50 Å EN-CSF results:
  1. the FCIDUMPs at 1.50 and 2.50 Å were built on an **RHF saddle point**;
  2. the EN-CSF reference `psi_ref` was **searched in a larger CSF space than the
     one we sample**, so at 2.50 Å it was a CSF we never sample.
  Both are fixed (details and status below).
- Fixing bugs does not answer the real question: **how to choose the reference, and
  which perturbation theory (MP2, EN, EN-CSF, ...) to take the angles from.** At
  stretched geometries no single-reference PT is formally justified, so the choice
  has to be made on the downstream figure of merit (subspace quality per shot), not
  on PT arguments.
- New tooling computes every angle scheme on identical rows and compares them:
  `experiments/N2_sweep/n2_pair_amplitude_investigation/generate_angle_conditions.py`
  and `compare_angle_conditions.py`. It reproduces main.py's own exports exactly.

---

## 1. What the angles are for

Each sampled CSF Φ is dressed as U Φ with U = ∏ exp(θ_ia T_ia), where T_ia moves the
electron pair in orbital i to empty orbital a. For one pair,
exp(θ T_ia) Φ = cos θ Φ + sin θ Φ^(ia). The angles therefore set **which
determinants get sampled and how often**; the energy comes afterwards from
diagonalising in the sampled subspace.

So the angle scheme is never judged by "is this the correct PT amplitude", only by
"does it put the shots where the ground state is". Keep this in mind throughout:
a formally wrong angle can sample well, and a formally right one can waste shots.

---

## 2. Bugs fixed

### 2.1 RHF saddle point at 1.50 and 2.50 Å

`make_fcidump_and_ccsd.py` converged RHF and wrote the FCIDUMP even when the
stability analysis flagged an instability (it warned and "proceeded anyway").
At 1.50 and 2.50 Å the RHF was **internally unstable**, i.e. a saddle point, not a
minimum. CCSD then failed to converge at 2.50 Å.

| geometry | E(RHF, as used) | E(RHF, after following the instability) | difference |
|---|---|---|---|
| 1.10 Å | −108.953796 | −108.953796 (already stable) | 0 |
| 1.50 Å | −108.677514 | −108.679013 | −1.5 mHa |
| 2.50 Å | −108.119753 | −108.372849 | **−253 mHa** |

(From `<mol>_scf_provenance.json`, `e_tot_unrepaired` vs `e_tot`; the 2.50 Å value
was also reproduced independently with PySCF by following the internal instability.)

Symptom that exposed it: at 2.50 Å the closed-shell determinant `2202220000`
(pair moved from orbital 2 to orbital 5 in the saddle-point orbitals) has a
**lower** diagonal energy (−108.262609) than the RHF determinant `2222200000`
(−108.119753). That is impossible for a true RHF minimum, which is the lowest
closed-shell determinant over all orbitals. The pair-transfer energy
ΔE = 2(ε_a − ε_i) + J_ii + J_aa − 4 J_ia + 2 K_ia = 0.554 + 0.439 + 0.436 − 1.603 + 0.032
= −0.143 Ha shows why: orbital energies double-count the interaction between the
moved electrons, so "fill the lowest ε" is not a variational statement.

**Fix:** stability repair in `make_fcidump_and_ccsd.py`; new FCIDUMPs in
`hamiltonians/N2_at_different_stretch_distances/10o/minimal_example_no_cheating_orbenes_ensure_local_HF_stability/`
(with `_scf_provenance.json` and `_dm0.npy`).
Caveats:
- At 1.50 and 2.50 Å the repaired RHF is internally stable but still **externally**
  unstable (a lower UHF exists). Whether to stay restricted is a modelling choice.
- Every orbital-dependent quantity changes with the orbitals: seniority sectors,
  `psi_ref`, all angles, CSF overlaps. Nothing computed on the saddle-point
  FCIDUMPs at 1.50/2.50 Å carries over.
- The `make_fcidump_and_ccsd.py` change is `af853509` (on `main` as `4f876aa6`).

### 2.2 `psi_ref` searched outside the sampled CSF space

`utilcsf.generate_CASCI_space` has two flags that fix the two remaining degrees of
freedom once the singly-occupied orbitals are chosen:

| flag | True | False |
|---|---|---|
| `l_pair_ex` | every placement of the doubly-occupied orbitals (DMOs) | only the first (lowest-index) placement |
| `l_single_spin_coupling` | only the first genealogical coupling (↑↑…↓↓) | every spin coupling |

The three call sites disagreed:

| call site | `l_pair_ex` | `l_single_spin_coupling` | before d5f0eabf |
|---|---|---|---|
| sampled CSFs, `main.py` → `CSFs()` | False | True | same |
| `psi_ref`, `build_seniority_reference_state` | False | True (full set at Ω_max) | **True / False** |
| donor table, `build_donor_theta_table` | False | True | **True / True** |

`psi_ref` (lowest diagonal energy) was therefore picked from all 252 seniority-0
placements while only one seniority-0 CSF is ever sampled. At 2.50 Å (saddle
orbitals) it came out as `2202220000`, which:
- is not a sampled CSF, so `compute_per_csf_thetas`' `is_ref_csf` branch never fired;
- has overlap 0.002 with the FCI ground state (the RHF determinant has 0.350);
- is exactly tied in diagonal energy with `2202202000` (degenerate π* pair), so the
  choice was an `argmin` coin flip;
- made the angles break the degeneracy: pairs (3,5) and (4,5) got direct θ ≈ 1.24 rad
  while (3,6) and (4,6) fell to donors.

At seniority 4 (all geometries) `psi_ref`'s occupation was sampled but with a
different spin coupling.

**Fix:** commits `d5f0eabf` and `752b740b`; the flag policy is documented in the
`per_csf_thetas` module docstring. Consequence to keep in mind: with the donor table
now at `l_pair_ex=False`, fewer pairs find a donor, e.g. 1.10 Å goes from
direct 32 / donor 3158 / discarded 285 to 32 / 3061 / 382. The docstring records
this as a deliberate trade (no angles borrowed from outside the sampled space).

Both the flags and the combinatorics matter: searching `psi_ref` over every
placement and coupling is exponential in the active-space size
(C(20,10) = 184,756 seniority-0 candidates for 20e/20o). Restricting it to the
sampled space removes that cost.

### 2.3 Related fixes in the reference-state notebook

Found while computing a DMRG ground state to judge references against:
- **Spin targeting.** SZ-mode DMRG at 2.50 Å converged to the quintet or septet
  (M_S = 0 components; 5 and 11 mHa above the singlet) for every seed, up to D = 256,
  even with a noise schedule and warm starts. SU2 mode with 2S = 0 fixes it (overlap
  with FCI 1.000000 at D = 256). The FCI spectrum at 2.50 Å: singlet −108.757034,
  triplet +1.6 mHa, quintet +5.0 mHa, septet +11.2 mHa.
- **Reported energy.** `driver.dmrg`'s return value is the lowest two-site Davidson
  energy before truncation, not ⟨H⟩ of the final MPS (at 1.50 Å, D = 1 it reported
  −108.7404 for an MPS whose energy is −108.6775). Use ⟨MPS|H|MPS⟩.
- **Point group.** The FCIDUMPs carry `ORBSYM=1,…,1`, so `pg="d2h"` was C1 all along.
  No point group is needed.

---

## 3. Why PT angles are such a headache

1. **PT gives coefficients, not angles.** The rotation needs an angle; turning a
   first-order coefficient into one is a separate choice (raw amplitude, arctan,
   atan2 of a ratio, clipping at π/4), and each choice changes the answer for large
   amplitudes. With several pairs per CSF, U = ∏ exp(θ_I T_I) gives the reference
   weight ∏ cos θ_I, while each θ_I was derived as if it were the only rotation, so
   multi-pair CSFs over-rotate.
2. **Every PT needs a zeroth-order Hamiltonian and a reference.** MP2 needs orbital
   energies (RHF, ROHF, diagonal of H1, generalized Fock ... see `orbene_source`); EN
   needs a basis in which to take the diagonal of H and a reference state. Each is a
   modelling choice with no canonical answer for a multiconfigurational state.
3. **Single-reference PT is only justified when the reference dominates.** At 2.50 Å
   the best single CSF has overlap 0.35 with FCI and the largest seniority sector
   holds 41 % of the weight (P(Ω) = 0.41 / 0.27 / 0.31 for Ω = 0 / 2 / 4). Neither MP2
   nor EN is formally valid there; both are heuristics.
4. **Small and vanishing denominators.** Degenerate orbitals (the π and π* pairs in
   N2) give zero MP2 denominators (hard-coded to π/4 today); near-degenerate CSFs give
   exploding EN ratios (the self-reference singularity, `denominator vanishes`).
5. **A two-body H connects a reference to almost nothing.** Relative to one reference,
   c1 = c2 = 0 exactly for every CSF more than a double excitation away. Most angles
   must therefore be borrowed (donor tier) or dropped (discarded tier), which is a
   heuristic layered on top of the PT.
6. **Everything is basis-dependent.** Seniority, CSFs, `psi_ref` and angles are all
   defined in the canonical RHF orbitals, so a bad SCF solution (section 2.1)
   silently changes every downstream number.
7. **Degeneracies and ties.** Symmetry-equivalent CSFs tie in energy; `argmin` breaks
   the tie arbitrarily and the angles inherit the broken symmetry.
8. **CSF-level quantities depend on the spin-coupling convention.** Diagonal energies,
   c1/c2 and donor angles differ between couplings of the same occupation; using only
   the first coupling is harmless for sampling (it contains every determinant of its
   occupation) but not for anything evaluated per CSF.
9. **Combinatorial traps.** "Search over all candidates" is easy to write and
   exponential to run (section 2.2).
10. **No direct validation.** There is no "correct angle" to test against; only the
    downstream subspace quality says whether a scheme is good.

---

## 4. How to choose a reference, in general

Options in increasing cost. None is established as best for this method; that is
what section 5 is for.

1. **Mean-field determinant (stable RHF/UHF).** Cheap, standard, fine near
   equilibrium; fails when static correlation dominates, i.e. exactly at stretched
   geometries. This is what `en_csf` does today at seniority 0 (fix above).
2. **Best single CSF by overlap with a cheap approximate state** (e.g. low-D SU2
   DMRG). At 2.50 Å a D = 16 DMRG state (overlap 0.94 with FCI) ranked the CSFs almost
   exactly as FCI does. Candidates must stay polynomial (e.g. the sampled CSFs).
   Selecting by diagonal energy instead of overlap fails: the lowest-⟨H⟩ CSF of a
   sector often has zero weight in the ground state (different spatial symmetry).
3. **No global reference: each CSF is its own reference.** θ from the 2×2 problem
   {Φ, Φ^(ia)}, to first order θ = arctan(⟨Φ^(ia)|H|Φ⟩ / (E_Φ − E_Φ^(ia))). Local and
   cheap, removes the "reference nearly orthogonal to the ground state" failure,
   gives a direct angle for almost every row (no donor tier). Blind to the global
   ground state. Implemented as the exploratory `en_selfref` condition.
4. **Self-consistent reference from the SQD rounds.** Use the ground state
   diagonalised in round k as `psi_ref` for the angles of round k+1, as selected-CI
   methods (CIPSI, heat-bath CI) do for their EN corrections. The reference improves
   as the subspace grows and fits the existing adaptive rounds. Cost: ⟨psi_ref|H|X⟩
   for each candidate, manageable if `psi_ref` is truncated.

The same logic applies to **which PT**: MP2 and EN differ only in the zeroth-order
Hamiltonian and in what they are anchored to, and both are heuristics where it
matters. Pick on the figure of merit, not on the formalism.

---

## 5. How to decide: evaluation plan

At 10o/10e FCI is available, so schemes can be compared without shot noise.

- **Shot-free metric.** For each scheme compute the exact probability p(D) the
  sampler assigns to each determinant (from the UCSFs), rank determinants by p(D),
  and report the FCI weight captured by the top-K as a function of K; also the
  variational energy of the top-K subspace. This measures subspace quality directly.
- **Shot-based confirmation.** SQD energy vs shots over replicates (existing sweeps).
- **Schemes:** `zero` (θ = 0) and random angles as baselines; `mp2`; `en`;
  `en_csf_prefix` (old); `en_csf` (new); `en_selfref`; later the self-consistent
  reference (option 4). On both saddle and stable orbitals.
- **Transfer:** check whether the ranking on N2 holds on Fe2S2, where only the energy
  metric is available.

If `zero` or `mp2` wins on the shot-free metric at 2.50 Å, angle *size* matters more
than reference quality, which is worth knowing (and possibly publishing) in itself.

[AUTHOR: decide whether to build the shot-free metric; it needs the UCSF → p(D) step
from `utilcsf` and the FCI vectors from the reference-state notebook.]

---

## 6. Angle comparison so far (angles only, no energies)

Produced by the new scripts (section 7). Mean |θ| over all rows; tiers as
direct / donor / discarded.

| orbitals | geometry | MP2 | EN (Aufbau) | EN-CSF old | EN-CSF new | EN self-ref |
|---|---|---|---|---|---|---|
| saddle | 1.10 Å | 0.062 | 0.028 | 0.067 (32/3158/285) | 0.054 (32/3061/382) | 0.060 |
| saddle | 1.50 Å | 0.057 | 0.063 | 0.199 (36/3439/0) | 0.159 (36/3245/194) | 0.075 |
| saddle | 2.50 Å | 0.090 | 0.259 | 0.332 (23/3211/241) | 0.199 (58/3223/194) | 0.251 |
| stable | 1.50 Å | 0.056 | 0.056 | 0.080 (105/3370/0) | 0.078 (105/3176/194) | 0.081 |
| stable | 2.50 Å | 0.044 | 0.064 | 0.147 (105/3370/0) | 0.132 (105/3176/194) | 0.128 |

(1.10 Å is identical on both orbital sets: RHF was already stable there. EN (Aufbau)
has 2795 rows instead of 3475 because its pool only contains pairs that are
occupied → empty in the Aufbau determinant.)

Observations (descriptive only):
- The stable orbitals shrink every EN-type angle distribution at 2.50 Å
  (EN (Aufbau) 0.259 → 0.064, EN-CSF new 0.199 → 0.132); MP2 stays small throughout.
- The fixes reduce but do not remove large EN-CSF angles: with stable orbitals a
  handful of rows still sit near |θ| = π/2 (max 1.571), i.e. an almost complete
  rotation of the CSF into its pair-excited partner.
- Row by row, EN-CSF usually agrees with MP2 in **sign** (1.10 Å, saddle: 2922 of
  3093 rows with both |θ| > 1e-6), but its large angles do not track MP2: Pearson r
  with MP2 is −0.47 (1.10 Å) and −0.44 (2.50 Å, saddle) for EN-CSF new, and 0.11 on
  stable orbitals at 2.50 Å, driven by a small number of large-|θ| donor rows.
  EN (Aufbau) tracks MP2 closely at 1.10 Å (r = 1.00) and on stable orbitals at
  2.50 Å (r = 0.97), but not on the saddle orbitals at 2.50 Å (r = −0.50). See the
  `theta_vs_mp2_*` figures.
- Consistency check: on the RHF CSF `2222200000` at 1.10 Å, EN (Aufbau), EN-CSF and
  EN self-ref give identical angles (same reference, same formula), and MP2 has the
  same sign on every pair with a smaller magnitude.
- Whether any of these differences matter for the energy is untested (section 5).

---

## 7. Tooling added

In `experiments/N2_sweep/n2_pair_amplitude_investigation/`†:

- `generate_angle_conditions.py` — computes θ for conditions `mp2`, `en`, `en_csf`,
  `en_csf_prefix`, `en_selfref`, `zero` on identical rows, for saddle and/or stable
  orbitals, without importing `main.py`. Writes `angle_conditions/<orbitals>/<condition>/`
  `<orbitals>_<mol>_<condition>.csv` (e.g. `saddle_n2_2_50_oracle_raw.csv`) in main.py's export schema plus a provenance
  `manifest_<mol>.json` (git commit, FCIDUMP hash, tier counts, `psi_ref`).
  `--validate` compares against main.py's own warm-up exports:
  `mp2` (saddle, 3 geometries) and `en_csf` (saddle 3 + stable 2) match exactly
  (same row set, max |Δθ| ≤ 5e-15, no tier mismatches). `en_csf_prefix` reproduces
  the pre-fix tier counts (1.10 Å: 32/3158/285).
- `compare_angle_conditions.py` — box plot + per-condition histograms per
  (orbitals, geometry), paired scatter against a reference condition (default MP2),
  and `angle_condition_summary.csv`. Figures in `angle_condition_figures/`.

The existing `visualize_pair_amplitudes_n2.py` and its outputs are unchanged.

---

## 8. Open questions

- [AUTHOR: RHF or UHF for stretched geometries, given the repaired RHF is still
  externally unstable?]
- [AUTHOR: keep the donor table at `l_pair_ex=False` (fewer donors, no borrowing from
  outside the sampled space) or revert to `True` (more coverage)? The comparison
  above shows the angle-level effect; the energy-level effect is untested.]
- [AUTHOR: which reference option (section 4) to test first on the shot-free metric?]
- [AUTHOR: how will sector weights and CSF overlaps be obtained when the full
  determinant expansion of an MPS is not affordable?]
- [AUTHOR: should a direct angle need couplings above the SCF-noise level? θ uses only
  c2/c1, so couplings of 1e-8 Ha set O(1) angles: N2 2.50 Å HF reference, 24 of 58
  direct angles with |c| < 1e-6 (Brillouin-zero single excitations); Fe2S2, 294 of 885,
  201 of them with |θ| > 0.3 (hostile review 2026-10-15; bug ledger O-23).]
- [AUTHOR: the `[THETA]` line counts intruders since 2026-10-15 (`intruders_direct`,
  `intruders_donor`; per row in `csf_pair_selection.csv`), defined by sign only: a state
  below E_ref. With the default Ω_max reference nearly every angle is flagged, and
  near-degenerate states just above E_ref are not. Keep, rename, or add a
  small-denominator count? (bug ledger O-26)]
- Decided for future ψ0-referenced angles (owner, 2026-10-15): compute a newly admitted
  UCSF's angles from the round's ψ0 and freeze them at admission; keep the π/4 cap; report
  intruders. **Implemented 2026-10-18/19** (`--en_csf_angle_reference previous_round_psi0_capped`, since the 2026-10-20 refactor `previous_round_psi0` with every angle capped,
  branch `psi0-referenced-angles`): capped at π/4 on every rebuilt angle, they cut the N2 14o
  error at 1e8 ×0.51 / ×0.43 / ×0.65 (1.10 / 1.50 / 2.50 Å; not spin-targeted); uncapped they lose.
  The spin-targeted rerun (2026-10-20, to 1e7) splits the gain before the final orbital rotation:
  the cap alone gives most of it at 1.10 / 1.50 Å, the new reference most of it at 2.50 Å. After
  the 20-step rotation the new reference adds ×0.87 / ×0.80 to the cap at 1.10 / 1.50 Å (1e7) and
  nothing at 2.50 Å (×1.03 against the baseline). Results and open questions:
  `docs/solved/2026-10-18_psi0_referenced_angles.md`.
