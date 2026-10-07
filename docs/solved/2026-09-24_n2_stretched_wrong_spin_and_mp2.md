# Stretched N2: the 2.50 A wrong-spin failure, stabilized Hamiltonians, and why MP2 worked (2026-09-24)

**Status: closed.** Outcomes on `main`: the RHF stability repair and the stabilized N2 Hamiltonians
(`4f876aa6`, `hamiltonians/N2_at_different_stretch_distances/10o/minimal_example_no_cheating_orbenes_ensure_local_HF_stability/`),
the spin-enrichment fix (`9dc0bb0d`), <S^2> after rotation (`518d7fd1`) and the psi_ref self-row cap (`d599f783`,
the actual fix of the failure below). Notes on tag `investigations-2026-09-30`:
`docs/n2_stretched_spin_and_mp2_handoff.md`.

## Question
Why are the en-csf SQD energies at N2 2.50 A wrong, and why did MP2 angles work there?

## Findings (measured 2026-09-24)
1. **Every 2.50 A en-csf SQD energy was the wrong spin state.** Saddle-point RHF Hamiltonian, QSENSE amplitude
   ablation: 89 triplets, 9 quintets, 2 septets out of 100, none singlet, |<SQD|FCI>| = 0; the "~2 mHa" error is the
   triplet sitting 1.56 mHa above the singlet. Stabilized Hamiltonian: all 100 septets at 11.75 mHa. The solver
   returns the lowest root of the sampled subspace with no spin targeting, and S = 0..3 span only ~11 mHa.
2. **Mechanism on the saddle-point Hamiltonian: seniority-0 starvation by over-rotation.** psi_ref's own pi->pi* EN
   angles are ~1.37 rad (the pair-excited CSF lies 89 mHa below psi_ref); the rotations drain the RHF determinant
   (FCI weight 0.12) to a draw probability of 2e-10. On the stabilized Hamiltonian instead: a seniority-4 hole from
   zero (`discarded`) angles, 1800 Omega=4 determinants with 13% of the singlet's weight never drawable.
3. **MP2 worked (0.29 mHa, genuine singlet) mostly by luck of the orbitals**: no zero-angle tier, pi/4 for
   degenerate pairs. On stable orbitals MP2's drawable space also has a triplet ground state (2.89 mHa; lowest
   singlet 63.9 mHa).
4. **Stabilizing the RHF made the problem harder**: RHF 253 mHa lower, active-space FCI 30 mHa higher, and the aufbau
   determinant's FCI weight 0.12 -> 0.0001. The old and new 1.50/2.50 A FCIDUMPs are different Hamiltonians; never
   pool them.
5. MP2 UCSF generation was nondeterministic (342 of 466 UCSFs differed by up to 0.12 in |c|): fixed on `main` by the
   deterministic pair order (`970c2eaa`).

## Decision
Report <S^2> next to every energy. The over-rotation was fixed by capping psi_ref's own angles at pi/4 (see the
2026-09-29 pages); spin targeting in the solver remains open (bug ledger O-2).

## Data (not in git)
`experiments/N2_sweep/HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample-only/`,
`experiments/N2_sweep/stable_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample-only/` on the author's disk.
