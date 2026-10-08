# Orbital rotations: the commutator cost does not concentrate seniority (open, 2026-10-08)

Status: **open.** Opened 2026-10-08 from the exact-ground-state seniority notebooks
(`hamiltonians/N2_at_different_stretch_distances/14o/gs_seniority_14o.ipynb` cells 12-13,
`hamiltonians/Fe2S2/FFP/gs_seniority_fe2s2.ipynb`). No rotation was re-run. Every number below is an exact (10e,10o) FCI
quantity in an existing FCIDUMP, from `experiments/orbital_rotation_objective_2026-10-08/commutator_cost.py` (output in
`commutator_cost.txt` next to it, about one minute) or from those notebooks.

## The question

The pre-sampling orbital rotation (manuscript §"Quasi-symmetries and orbital rotations", Eq. `senior-comm-cost`) minimizes

    F(kappa) = sum_i || [H(kappa), s_i] Psi_rot(kappa) ||^2,     s_i = (1 - 2 n_i,up)(1 - 2 n_i,dn) = 1 - 2 Omega_i,

and the draft says (L660): *"When F is small, each Omega_i is an approximate constant of the motion, so the low-seniority
sectors capture a larger fraction of the ground-state weight."* Does lowering F actually move ground-state weight into low
seniority?

## Answer so far: not in general; at N2 1.50 Å it does the opposite

| system | frame | F (Ha², exact) | Σ_i Var(s_i) | ⟨Ω⟩ | w(Ω=0) | w(Ω=2) | w(Ω=4) | w(Ω=6) |
|---|---|---|---|---|---|---|---|---|
| N2 1.10 Å | optimizer start (`10o/minimal_examples`) | 1.141 | 0.436 | 0.111 | 0.968 | 0.008 | 0.024 | 0.000 |
| | study `HF` (`minimal_examples_no_cheating_orbenes`) | 1.139 | 0.435 | 0.111 | 0.971 | 0.002 | 0.026 | 0.000 |
| | DMRG-rotated | 1.121 | 0.438 | 0.112 | 0.963 | 0.017 | 0.019 | 0.000 |
| | FCI-rotated | 1.052 | 0.426 | 0.109 | 0.961 | 0.023 | 0.015 | 0.000 |
| N2 1.50 Å | optimizer start | 2.345 | 1.319 | 0.348 | 0.891 | 0.044 | 0.064 | 0.001 |
| | study `HF` | 2.338 | 1.318 | 0.348 | 0.905 | 0.017 | 0.077 | 0.001 |
| | DMRG-rotated | **1.781** | **4.192** | **1.708** | 0.390 | 0.368 | 0.242 | 0.001 |
| | FCI-rotated | **1.777** | **4.172** | **1.682** | 0.269 | 0.632 | 0.087 | 0.012 |
| N2 2.50 Å | optimizer start | 0.527 | 5.093 | 1.815 | 0.544 | 0.007 | 0.447 | 0.002 |
| | study `HF` | 0.527 | 5.093 | 1.815 | 0.410 | 0.274 | 0.314 | 0.002 |
| | DMRG-rotated | 0.394 | 5.037 | 1.798 | 0.551 | 0.000 | 0.448 | 0.001 |
| | FCI-rotated | 0.394 | 5.037 | 1.798 | 0.551 | 0.000 | 0.448 | 0.001 |
| Fe2S2 | optimizer start (`Fe2S2/fe2s2_10e10o_FCIDUMP`) | 0.177 | 0.836 | 9.785 | 0 | 0 | 0.000 | 0.014 (w₈ 0.079, w₁₀ 0.907) |
| | study `CASSCF` (`FFP/..._20260805`) | 0.177 | 0.836 | 9.785 | same | | | |
| | DMRG- and FCI-rotated | 0.160 | 0.819 | 9.788 | 0 | 0 | 0.000 | 0.014 (w₈ 0.078, w₁₀ 0.908) |

The FCI energy is the same in every frame of a system (checked), so these are the same Hamiltonians in different orbitals.

Downstream, from the N2 notebook (cells 12-13), study `HF` against DMRG-rotated:

| R | Ω≤4 error (mHa) | Ω≤6 error (mHa) | DMRG BD 10 error (mHa), \|⟨DMRG\|FCI⟩\| | DMRG BD 20 error (mHa), \|⟨DMRG\|FCI⟩\| |
|---|---|---|---|---|
| 1.10 Å | 0.335 → 0.283 | 0.051 → 0.034 | 11.3 (0.997) → 11.2 (0.997) | 2.7 (0.9995) → 3.2 (0.9993) |
| 1.50 Å | 2.04 → 2.23 | 0.34 → 0.30 | 35.5 (0.987) → 71.1 (0.973) | 10.6 (0.997) → 20.3 (0.993) |
| 2.50 Å | 2.93 → 1.27 | 0.163 → 0.163 | 114.0 (0.801) → 90.1 (0.810) | 17.2 (0.992) → 3.5 (0.999) |

Fe2S2 (CASSCF → DMRG-rotated): DMRG BD 5 6.94 → 6.93 mHa, BD 10 2.78 → 2.74 mHa; sector weights unchanged.

## What is understood

1. **The optimizer works.** The exact F reproduces the draft's `tab:dmrg-rotation-logs` within the DMRG-reference bias
   (1.50 Å: 2.345 → 1.781 here against 2.342 → 1.777 there; 2.50 Å 0.527 → 0.394 against 0.521 → 0.388; Fe2S2 0.177 → 0.160
   against 0.177 → 0.159), and the DMRG- and FCI-referenced rotations land on the same frame at 1.50 Å, 2.50 Å and Fe2S2. The
   1.50 Å and Fe2S2 result files are attempt 5 of a chain, so their own `cost_before`/`cost_after` (unchanged) describe only
   the last attempt; the chain as a whole lowered F by 24 % and 10 %.
2. **F is not a seniority measure.** For an exact eigenstate, [H, s_i] Ψ₀ = (H − E₀) s_i Ψ₀, so

       F = sum_i sum_{n != 0} (E_n - E_0)^2 |<n| s_i |0>|^2  >=  Delta^2 * sum_i (1 - <s_i>^2),

   with Δ the gap to the lowest state that s_i connects to Ψ₀ (s_i commutes with S², so these are singlets). F bounds the
   parity fluctuation only through the gap: a rotation can lower F by moving the fluctuation onto low-lying states while the
   fluctuation itself grows. That is what happens at 1.50 Å (F −24 %, Σ Var(s_i) ×3.2, ⟨Ω⟩ ×4.9, w(Ω=0) 0.91 → 0.39). And
   Var(s_i) = 4 p_i (1 − p_i) with p_i = ⟨ω_i⟩, which is small when p_i is near 0 *or near 1*, so even the fluctuation does
   not ask for low seniority.
3. **The comparison frame is not the optimizer's start.** All three N2 rotations start from `10o/minimal_examples` (the
   toml's `HF_other_pi_mixing`, per `molpath` in each `_result.json`), but `studies/n2.toml` compares the `DMRG` frame with
   `HF` = `minimal_examples_no_cheating_orbenes`. The two start frames have nearly the same F, Var and ⟨Ω⟩ but different
   sector weights: at 2.50 Å, w(Ω=2) is 0.007 in the start frame and 0.274 in `HF`. Nearly all of the 2.50 Å "rotation" gain over
   `HF` (Ω≤4 error 2.93 → 1.27 mHa, BD 20 17.2 → 3.5 mHa) is already in the start frame; the rotation itself is small
   (‖κ‖ = 0.11).
4. **Fe2S2 does not gain.** The rotation is large (‖κ‖ = 2.08) and the weights do not move: 91 % of the state is Ω = 10, the
   two high-spin d⁵ centres, and both the DMRG- and FCI-referenced rotations leave it there.
5. **N2 1.10 Å** stays as in the draft: the FCI-referenced rotation lowers F more than the DMRG one (−7.8 % against −1.8 %,
   1.052 against 1.121 here), unexplained; the seniority content barely changes either way.
6. **Ω-truncation hardly cares at 1.50 Å.** Ω≤4 already holds 99.7 % of the state in both frames, so the Ω≤4 / Ω≤6 errors
   move by 0.2 / 0.04 mHa. What the 1.50 Å frame does hurt is anything that favours low seniority within that space: low-BD
   DMRG doubles its error, and the rotation moves weight out of Ω = 0 (0.91 → 0.39) into Ω = 2 and 4.

## Consequences for the manuscript

- The sentence at L660 is contradicted by N2 1.50 Å and has to go or be qualified, whatever else is decided.
- 31_RESULTS C2 (rotated frames inconclusive: N2 DMRG vs HF fold 1.03, Fe2S2 DMRG vs CASSCF 1.23) is consistent with this
  page, and item 3 means the N2 part of that comparison partly measures the π-mixing choice, not the rotation.
- The headline results do not use rotated frames (`docs/manuscript_outdated_items.md`: the re-runs use post-sampling rotation
  only), so nothing in the main-text figures depends on this page. The Fock-diagonal benefit in the rotated Fe2S2 frame (draft
  L1452) is independent of it.

## Open questions and next steps

1. **Keep pre-sampling rotations in the paper or not** (owner). If not: rewrite §"Quasi-symmetries", drop the rotation
   appendix or reduce it to this negative result, and add it to 31_RESULTS.
2. **If kept, change the objective before re-running anything.** Re-running with the same F reproduces the same frames (DMRG
   and FCI references already agree). Candidates that ask for what Q-SENSE needs, both cheap to test with exact FCI at 10o:
   Σ_i p_i = ⟨Ω⟩ (one-body and on-site two-body RDM diagonals, the same RDMs the analytic gradient already uses), or the weight
   outside the sampled cap, Σ_{Ω>Ω_max} w_Ω. Test first whether minimizing ⟨Ω⟩ at 1.50 Å lowers the low-BD DMRG and Ω≤4
   errors; that decides whether the idea is worth a DMRG implementation.
3. **Start any re-run from the frame it will be compared with** (`HF` = `minimal_examples_no_cheating_orbenes` for N2), or
   change the comparison to `HF_other_pi_mixing`, so the comparison isolates the rotation.
4. **Do not re-run Fe2S2** (item 4).

## Files

- Rotated FCIDUMPs and their `_result.json` / `_x_opt.txt`:
  `hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_with_orbenes_and_orbital_rotations_dmrg_ref/`,
  `.../10o/minimal_examples_with_orbenes_and_orbital_rotations/` (FCI-referenced),
  `hamiltonians/Fe2S2/with_orbital_rotations_dmrg_ref/`, `hamiltonians/Fe2S2/with_orbital_rotations/` (FCI-referenced).
  Attempts 1-4 of the chained runs are not in this repository (their `x0` paths point to `seniority_oo/` folders that do not
  exist here).
- Rotation code: outside this repository, in `../quasisymmetry` (`optimize_dmrg.py`, `optimize_symmetries.py`,
  `run_seniority_oo_n2_minimal.py`, `run_seniority_oo_fe2s2.py`).
- Older notebooks on the frames: `notebooks/n2_three_bases_comparison.ipynb`, `notebooks/n2_four_way_rotation_comparison.ipynb`,
  `notebooks/fe2s2_three_bases_comparison.ipynb`, `notebooks/fe2s2_CASSCF_four_way_rotation_comparison.ipynb`.
